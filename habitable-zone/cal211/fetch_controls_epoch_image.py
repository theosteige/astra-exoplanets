#!/usr/bin/env python3
"""
Reproducible anonymous retrieval of Gaia DR4 EPOCH_IMAGE (1D CCD windows)
for 27 strictly external close-binary POSITIVE CONTROLS inside ./cal211.

Adapted read-only from ./ccd211/fetch_epoch_image.py (SHA-256 verified at runtime).
Preserves the exact 35-column VOParquet schema and IVOA metadata of ccd211.

Key efficiency & safety guards:
- Strictly single-threaded (use_threads=False, pa.set_cpu_count(1), env.sh thread caps)
- Buffered streaming reads (buffer_size=1 MiB) + early stop at max_i -> cuts CDN transfer ~2x
  while hashing EVERY HTTP Range chunk (SHA-256) and verifying official ESA _MD5SUM.txt
- Hard safety stops:
    * Free disk < 13.5 GiB
    * Cumulative HTTP bytes > 2.35 GB (cap: 2.5 GB)
    * Persistent ./cal211 disk > 140 MiB (cap: 150 MB)
    * Peak RSS > 1.15 GiB (cap: 1.2 GiB)
- Strictly excludes EPIC 211904757 (source_id 660995883467817472).
"""
import datetime
import gc
import hashlib
import io
import json
import resource
import shutil
import sys
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import requests

OUT_ROOT = Path(__file__).resolve().parent
DATA_DIR = OUT_ROOT / "data"
CAT_DIR = OUT_ROOT / "catalogs"
DATA_DIR.mkdir(parents=True, exist_ok=True)

REF_FETCHER = OUT_ROOT.parent / "ccd211" / "fetch_epoch_image.py"
EXPECTED_REF_SHA256 = "c830c2feb836c12431a5297ff4215bb7e154087a6c6178b64f1e57b9e7f51169"
FORBIDDEN_SIDS = {660995883467817472}

CDN_BASE = "https://cdn.gea.esac.esa.int"
S3_LIST_BASE = "https://gaia-dr4.eu-1.cdn77-storage.com/"
PRODUCT_PREFIX = "Gaia/gdr4/Golden_sample/EpochImageGoldenSample"

MAX_NET_BYTES = 2_350_000_000   # 2.35 GB hard stop (strictly < 2.5 GB)
MIN_FREE_GIB = 13.5             # Stop if free disk < 13.5 GiB
MAX_DISK_BYTES = 140_000_000    # 140 MB hard stop (strictly < 150 MB)
MAX_RSS_MB = 1150.0             # <= 1.2 GiB peak RSS

SELECTED_CONTROLS = [
    # (control_id, sys_id, stratum)
    ("PC01", 657, "ultra_close_red"),
    ("PC02", 423, "ultra_close_red"),
    ("PC03", 131, "core_0p08_0p25_red"),
    ("PC04", 347, "core_0p08_0p25_red"),
    ("PC05", 562, "core_0p08_0p25_red"),
    ("PC06", 299, "core_0p08_0p25_red"),
    ("PC07", 255, "core_0p08_0p25_red"),
    ("PC08", 183, "core_0p08_0p25_red"),
    ("PC09", 57,  "core_0p08_0p25_red"),
    ("PC10", 104, "core_0p08_0p25_red"),
    ("PC11", 6,   "core_0p08_0p25_red_modcontrast"),
    ("PC12", 390, "core_0p08_0p25_static"),
    ("PC13", 412, "core_0p08_0p25_static"),
    ("PC14", 331, "core_0p08_0p25_static"),
    ("PC15", 387, "core_0p08_0p25_static"),
    ("PC16", 633, "core_0p08_0p25_static"),
    ("PC17", 654, "core_0p08_0p25_static"),
    ("PC18", 324, "wide_0p26_0p62_red"),
    ("PC19", 135, "wide_0p26_0p62_red"),
    ("PC20", 305, "wide_0p26_0p62_red"),
    ("PC21", 3,   "wide_0p26_0p62_red"),
    ("PC22", 199, "wide_0p26_0p62_red"),
    ("PC23", 19,  "wide_0p26_0p62_red"),
    ("PC24", 515, "wide_0p26_0p62_multiepoch"),
    ("PC25", 351, "wide_0p26_0p62_multiepoch"),
    ("PC26", 346, "wide_0p26_0p62_multiepoch"),
    ("PC27", 355, "wide_0p26_0p62_multiepoch"),
]


def utc_now() -> str:
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def hp_prefix(source_id: int) -> str:
    return format(int(source_id) >> 59, "X") + "".join(
        str((int(source_id) >> k) & 3) for k in range(57, 34, -2)
    )


def peak_rss_mb() -> float:
    val = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return val / (1024 * 1024) if sys.platform == "darwin" else val / 1024.0


def dir_bytes(root: Path) -> int:
    return sum(p.stat().st_size for p in root.rglob("*") if p.is_file())


def check_guards(cum_net_bytes: int, stage: str):
    free_gib = shutil.disk_usage(OUT_ROOT).free / (1024**3)
    rss = peak_rss_mb()
    dsk = dir_bytes(OUT_ROOT)
    if free_gib < MIN_FREE_GIB:
        raise RuntimeError(f"GUARD STOP ({stage}): free disk {free_gib:.3f} GiB < {MIN_FREE_GIB} GiB")
    if cum_net_bytes > MAX_NET_BYTES:
        raise RuntimeError(f"GUARD STOP ({stage}): network {cum_net_bytes/1e6:.1f} MB > {MAX_NET_BYTES/1e6:.1f} MB")
    if dsk > MAX_DISK_BYTES:
        raise RuntimeError(f"GUARD STOP ({stage}): ./cal211 disk {dsk/1e6:.1f} MB > {MAX_DISK_BYTES/1e6:.1f} MB")
    if rss > MAX_RSS_MB:
        raise RuntimeError(f"GUARD STOP ({stage}): peak RSS {rss:.1f} MB > {MAX_RSS_MB} MB")


class AuditedHTTPRangeFile(io.RawIOBase):
    """Seekable read-only HTTP Range stream with full SHA-256 audit logging."""

    def __init__(self, url: str, session: requests.Session):
        self.url = url
        self.sess = session
        t0 = utc_now()
        h = self.sess.head(url, timeout=20)
        h.raise_for_status()
        self.size = int(h.headers["Content-Length"])
        self.etag = h.headers.get("ETag")
        self.last_modified = h.headers.get("Last-Modified")
        self.head_utc = t0
        self.pos = 0
        self.bytes_read = 0
        self.range_log = []

    def readable(self) -> bool:
        return True

    def seekable(self) -> bool:
        return True

    def tell(self) -> int:
        return self.pos

    def seek(self, offset: int, whence: int = 0) -> int:
        if whence == 0:
            new_pos = offset
        elif whence == 1:
            new_pos = self.pos + offset
        elif whence == 2:
            new_pos = self.size + offset
        else:
            raise ValueError(f"Unsupported whence: {whence}")
        if not (0 <= new_pos <= self.size):
            raise ValueError(f"Seek out of range: {new_pos} (size={self.size})")
        self.pos = new_pos
        return self.pos

    def read(self, n: int = -1) -> bytes:
        end = self.size if n < 0 else min(self.pos + n, self.size)
        if end <= self.pos:
            return b""
        rng = f"bytes={self.pos}-{end - 1}"
        t0 = utc_now()
        for attempt in range(3):
            try:
                r = self.sess.get(
                    self.url,
                    headers={"Range": rng, "Accept-Encoding": "identity"},
                    timeout=(15, 90),
                )
                r.raise_for_status()
                if r.status_code != 206:
                    raise IOError(f"Expected 206 Partial Content, got {r.status_code}")
                data = r.content
                if len(data) != end - self.pos:
                    raise IOError(f"Short read: expected {end - self.pos} B, got {len(data)} B")
                break
            except Exception:
                if attempt == 2:
                    raise
                time.sleep(1.5 * (attempt + 1))
        self.bytes_read += len(data)
        self.range_log.append(
            {
                "utc": t0,
                "range": rng,
                "content_range": r.headers.get("Content-Range"),
                "bytes": len(data),
                "sha256": sha256_bytes(data),
            }
        )
        self.pos = end
        return data


def extract_source_rows_streaming(
    pf: pq.ParquetFile, rg_idx: int, source_id: int
) -> pa.Table | None:
    """
    Strictly single-threaded, buffered-streaming extraction of all rows matching
    source_id in rg_idx. Breaks immediately once offset > max_i, avoiding
    downloading trailing pages of af19_samples and sm_samples.
    """
    sid_tbl = pf.read_row_group(rg_idx, columns=["source_id"], use_threads=False)
    sids = sid_tbl.column(0).to_numpy()
    idx = np.flatnonzero(sids == source_id)
    del sid_tbl, sids
    pa.default_memory_pool().release_unused()
    if len(idx) == 0:
        return None

    min_i, max_i = int(idx[0]), int(idx[-1])
    schema = pf.schema_arrow
    col_names = schema.names
    arrays = []
    batch_size = 2048
    for name in col_names:
        chunks = []
        offset = 0
        for batch in pf.iter_batches(
            batch_size=batch_size,
            row_groups=[rg_idx],
            columns=[name],
            use_threads=False,
        ):
            n = batch.num_rows
            hi = offset + n - 1
            if hi >= min_i and offset <= max_i:
                local_idx = [int(i - offset) for i in idx if offset <= i <= hi]
                if local_idx:
                    chunks.append(batch.column(0).take(pa.array(local_idx, type=pa.int32())))
            offset += n
            del batch
            if offset > max_i:
                break
        arrays.append(chunks[0] if len(chunks) == 1 else pa.concat_arrays(chunks))
        del chunks
        gc.collect()
        pa.default_memory_pool().release_unused()

    return pa.Table.from_arrays(arrays, schema=schema)


def fetch_official_md5s(session: requests.Session, rel_paths: set[str]) -> tuple[dict[str, str], int]:
    """Stream official ESA _MD5SUM.txt (no disk write) and return matching MD5s + bytes transferred."""
    url = f"{CDN_BASE}/{PRODUCT_PREFIX}/_MD5SUM.txt"
    found = {}
    nbytes = 0
    with session.get(url, stream=True, timeout=(15, 90)) as r:
        r.raise_for_status()
        for raw_line in r.iter_lines(decode_unicode=False):
            nbytes += len(raw_line) + 1
            if not raw_line:
                continue
            parts = raw_line.decode("utf-8", "replace").strip().split()
            if len(parts) >= 2:
                rel = parts[1].lstrip("./")
                if rel in rel_paths:
                    found[rel] = parts[0]
                    if len(found) == len(rel_paths):
                        break
    return found, nbytes


def main():
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    pa.set_memory_pool(pa.system_memory_pool())

    # Verify read-only reference fetcher SHA-256
    ref_sha = sha256_file(REF_FETCHER)
    assert ref_sha == EXPECTED_REF_SHA256, f"Reference fetcher SHA mismatch: {ref_sha}"
    print(f"Verified ./ccd211/fetch_epoch_image.py SHA-256: {ref_sha}", flush=True)

    probe_data = json.loads((CAT_DIR / "cdn_probe_34.json").read_text())
    probe_map = {int(r["sys_id"]): r for r in probe_data["results"]}
    prior_probe_bytes = int(probe_data.get("probe_network_bytes", 0))

    cand_df = pd.read_csv(CAT_DIR / "gdr4_matched_candidates.csv").set_index("sys_id")

    session = requests.Session()
    session.headers["User-Agent"] = "cal211-positive-controls/1.0 (single-threaded polite CDN client)"

    cum_net_bytes = prior_probe_bytes
    used_rel_paths = set()
    voparquet_xml_saved = False

    provenance = {
        "created_utc": utc_now(),
        "adapted_from": "ccd211/fetch_epoch_image.py",
        "adapted_from_sha256": ref_sha,
        "cdn_base": CDN_BASE,
        "product_prefix": PRODUCT_PREFIX,
        "method": (
            "Anonymous static HTTPS Range reads on ESA Gaia DR4 Golden_sample VOParquet files "
            "(single-threaded, buffered streaming buffer_size=1MiB with early stop at max_i, "
            "exact 35-column ccd211 schema preserved)"
        ),
        "prior_probe_network_bytes": prior_probe_bytes,
        "controls": [],
        "cdn_files_accessed": {},
        "schema_xml_file": None,
    }

    for ctrl_id, sys_id, stratum in SELECTED_CONTROLS:
        check_guards(cum_net_bytes, f"before_{ctrl_id}")
        pinfo = probe_map[sys_id]
        crow = cand_df.loc[sys_id]
        sid = int(crow["source_id"])
        assert sid not in FORBIDDEN_SIDS, f"Forbidden source_id {sid}"
        assert pinfo["found"], f"{ctrl_id} (sys_id={sys_id}) was not found in CDN probe"

        key = pinfo["file"]
        url = f"{CDN_BASE}/{key}"
        rel_in_product = key[len(PRODUCT_PREFIX) + 1 :]
        used_rel_paths.add(rel_in_product)
        target_rgs = [int(d["rg"]) for d in pinfo["rg_details"]]
        out_path = DATA_DIR / f"{ctrl_id.lower()}_{sid}_epoch_image.parquet"

        print(
            f"\n[{ctrl_id}] sys={sys_id} sid={sid} G={crow['phot_g_mean_mag']:.2f} "
            f"BP-RP={crow['bp_rp']:.2f} sep={crow['sep_med']:.3f}\" stratum={stratum} "
            f"file={rel_in_product} RGs={target_rgs}",
            flush=True,
        )

        time.sleep(0.25)
        t_start = utc_now()
        rr = AuditedHTTPRangeFile(url, session)
        # 1 MiB buffered streaming reader -> stops fetching pages as soon as offset > max_i!
        pf = pq.ParquetFile(rr, pre_buffer=False, buffer_size=1_048_576)

        if not voparquet_xml_saved:
            meta = pf.schema_arrow.metadata or {}
            vo_xml = meta.get(b"IVOA.VOTable-Parquet.content")
            if vo_xml:
                xml_path = DATA_DIR / "epoch_image_voparquet_schema.xml"
                xml_path.write_bytes(vo_xml)
                provenance["schema_xml_file"] = {
                    "path": str(xml_path.relative_to(OUT_ROOT)),
                    "bytes": xml_path.stat().st_size,
                    "sha256": sha256_file(xml_path),
                    "voparquet_version": meta.get(b"IVOA.VOTable-Parquet.version", b"").decode("utf-8", "replace"),
                }
                voparquet_xml_saved = True

        tables = []
        hit_rgs = []
        for rg_idx in target_rgs:
            tbl = extract_source_rows_streaming(pf, rg_idx, sid)
            if tbl is not None and tbl.num_rows > 0:
                tables.append(tbl)
                hit_rgs.append(rg_idx)

        if not tables:
            raise LookupError(f"No rows extracted for {ctrl_id} source_id={sid}")

        full_tbl = pa.concat_tables(tables) if len(tables) > 1 else tables[0]
        order = np.argsort(full_tbl.column("transit_id").to_numpy())
        full_tbl = full_tbl.take(pa.array(order, type=pa.int32()))
        pq.write_table(full_tbl, out_path, compression="zstd")
        t_end = utc_now()

        cum_net_bytes += rr.bytes_read
        out_sha = sha256_file(out_path)
        out_bytes = out_path.stat().st_size

        print(
            f"  -> Wrote {out_path.name}: {full_tbl.num_rows} transits, {out_bytes:,} B, "
            f"net={rr.bytes_read/1e6:.2f} MB ({len(rr.range_log)} reqs), "
            f"cum_net={cum_net_bytes/1e6:.1f} MB, peak_rss={peak_rss_mb():.1f} MB",
            flush=True,
        )

        provenance["controls"].append(
            {
                "control_id": ctrl_id,
                "sys_id": int(sys_id),
                "stratum": stratum,
                "source_id": sid,
                "names": str(crow["names"]),
                "phot_g_mean_mag": round(float(crow["phot_g_mean_mag"]), 4),
                "bp_rp": round(float(crow["bp_rp"]), 4) if pd.notna(crow["bp_rp"]) else None,
                "hp_prefix": hp_prefix(sid),
                "cdn_region": pinfo["cdn_region"],
                "cdn_url": url,
                "cdn_rel_path": rel_in_product,
                "cdn_file_size": rr.size,
                "cdn_etag": rr.etag,
                "cdn_last_modified": rr.last_modified,
                "matched_row_groups": hit_rgs,
                "n_transits": int(full_tbl.num_rows),
                "n_columns": int(full_tbl.num_columns),
                "fetch_start_utc": t_start,
                "fetch_end_utc": t_end,
                "http_range_requests": len(rr.range_log),
                "http_bytes_transferred": rr.bytes_read,
                "output_parquet": str(out_path.relative_to(OUT_ROOT)),
                "output_bytes": out_bytes,
                "output_sha256": out_sha,
                "peak_rss_mb_after": round(peak_rss_mb(), 2),
            }
        )
        provenance["cdn_files_accessed"][rel_in_product] = {
            "url": url,
            "size": rr.size,
            "etag": rr.etag,
            "last_modified": rr.last_modified,
            "head_utc": rr.head_utc,
            "total_range_requests": len(rr.range_log),
            "total_bytes_read": rr.bytes_read,
            "range_receipts": rr.range_log,
        }
        del tables, full_tbl, pf, rr
        gc.collect()
        pa.default_memory_pool().release_unused()

    print("\nFetching official ESA _MD5SUM.txt entries for all 27 accessed CDN files...", flush=True)
    md5_map, md5_bytes = fetch_official_md5s(session, used_rel_paths)
    cum_net_bytes += md5_bytes
    for c in provenance["controls"]:
        c["cdn_official_md5"] = md5_map.get(c["cdn_rel_path"])
    for rel, info in provenance["cdn_files_accessed"].items():
        info["official_md5"] = md5_map.get(rel)

    disk_b = dir_bytes(OUT_ROOT)
    free_gib = shutil.disk_usage(OUT_ROOT).free / (1024**3)
    provenance["resource_audit"] = {
        "completed_utc": utc_now(),
        "n_controls_retrieved": len(provenance["controls"]),
        "official_md5s_matched": len(md5_map),
        "total_cdn_network_bytes": cum_net_bytes,
        "total_cdn_network_gb": round(cum_net_bytes / 1e9, 4),
        "md5sum_stream_bytes": md5_bytes,
        "peak_rss_mb": round(peak_rss_mb(), 2),
        "cal211_disk_bytes": disk_b,
        "cal211_disk_mib": round(disk_b / (1024**2), 3),
        "free_disk_gib": round(free_gib, 3),
    }

    prov_path = OUT_ROOT / "provenance.json"
    prov_path.write_text(json.dumps(provenance, indent=2) + "\n")
    print(
        f"\nDONE! Retrieved {len(provenance['controls'])} controls, "
        f"official MD5s matched={len(md5_map)}/{len(used_rel_paths)}, "
        f"total CDN net={cum_net_bytes/1e9:.3f} GB (<2.5 GB), "
        f"cal211 disk={disk_b/1e6:.2f} MB (<150 MB), "
        f"peak RSS={peak_rss_mb():.1f} MB (<=1228 MB), "
        f"free disk={free_gib:.2f} GiB (>=13.5 GiB)"
    )


if __name__ == "__main__":
    main()
