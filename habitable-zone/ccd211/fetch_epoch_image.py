#!/usr/bin/env python3
"""
Reproducible anonymous retrieval of Gaia DR4 EPOCH_IMAGE (1D/2D CCD windows)
from the official ESA Gaia DR4 CDN Golden Sample VOParquet repository
(https://cdn.gea.esac.esa.int/Gaia/gdr4/Golden_sample/EpochImageGoldenSample/).

Design constraints:
- Strictly single-threaded (use_threads=False, env.sh thread caps)
- Low memory (< 0.7 GB RSS): column-by-column row-group extraction + immediate .take()
- Low disk (< 100 MiB inside ./ccd211): writes only matched source rows + metadata/receipts
- Zero ESA DataLink server hammering: uses static CDN HTTP byte-range reads only
- Full cryptographic provenance: SHA-256 of every output file and every HTTP Range chunk,
  plus ESA CDN ETag, Last-Modified, and official _MD5SUM.txt entries.
"""

import argparse
import datetime
import gc
import hashlib
import io
import json
import os
import resource
import shutil
import sys
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import requests

OUT_ROOT = Path(__file__).resolve().parent
DATA_DIR = OUT_ROOT / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

CDN_BASE = "https://cdn.gea.esac.esa.int"
S3_LIST_BASE = "https://gaia-dr4.eu-1.cdn77-storage.com/"
PRODUCT_PREFIX = "Gaia/gdr4/Golden_sample/EpochImageGoldenSample"

REGISTRATION_PATH = Path(
    "astra-exoplanets/habitable-zone/reports/epic211904757/gaia_images/registration.md"
)
EXPECTED_REG_SHA256 = (
    "71173c0dc75eda030941d77c12027e6baf58c8107da3e749235d780bb1463586"
)

DEFAULT_SOURCES = [
    {
        "label": "target_epic211904757",
        "source_id": 660995883467817472,
        "role": "target",
        "phot_g_mean_mag": 14.6598,
        "bp_rp": 2.4038,
        "ruwe": 0.9810,
        "sep_deg": 0.0,
    },
    {
        "label": "comp1_sky_adjacent",
        "source_id": 661185755383916160,
        "role": "comparison_clean_single",
        "phot_g_mean_mag": 14.9847,
        "bp_rp": 2.1334,
        "ruwe": 0.9530,
        "sep_deg": 0.1420,
    },
    {
        "label": "comp2_colour_matched",
        "source_id": 659777074828577024,
        "role": "comparison_clean_single",
        "phot_g_mean_mag": 14.9808,
        "bp_rp": 2.3580,
        "ruwe": 0.9568,
        "sep_deg": 0.9760,
    },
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
    """ESA Gaia DR4 HEALPix base-4 address string matching CDN region= partitioning."""
    return format(int(source_id) >> 59, "X") + "".join(
        str((int(source_id) >> k) & 3) for k in range(57, 34, -2)
    )


def peak_rss_mb() -> float:
    # macOS ru_maxrss is in bytes; Linux is in KiB
    val = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform == "darwin":
        return val / (1024 * 1024)
    return val / 1024.0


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
            raise IOError(
                f"Short read: expected {end - self.pos} B, got {len(data)} B"
            )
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


def list_region_files(session: requests.Session, hp_addr: str) -> tuple[str, list[dict]]:
    """Find the matching CDN region= prefix and list its sorted Parquet files."""
    # Try prefix lengths 7 down to 3 to handle variable-depth HEALPix regions
    ns = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
    for depth in (6, 5, 4, 3):
        reg = hp_addr[:depth]
        prefix = f"{PRODUCT_PREFIX}/data/region={reg}/"
        r = session.get(S3_LIST_BASE, params={"prefix": prefix}, timeout=30)
        r.raise_for_status()
        root = ET.fromstring(r.content)
        entries = []
        for c in root.findall("s3:Contents", ns):
            key = c.find("s3:Key", ns).text
            if key.endswith(".parquet"):
                entries.append(
                    {
                        "key": key,
                        "url": f"{CDN_BASE}/{key}",
                        "size": int(c.find("s3:Size", ns).text),
                        "etag": c.find("s3:ETag", ns).text,
                        "last_modified": c.find("s3:LastModified", ns).text,
                    }
                )
        if entries:
            entries.sort(key=lambda x: x["key"])
            return reg, entries
    raise RuntimeError(f"No CDN EpochImageGoldenSample region found for {hp_addr}")


def fetch_official_md5s(session: requests.Session, rel_paths: set[str]) -> dict[str, str]:
    """Stream _MD5SUM.txt (no disk write) and extract official MD5s for requested paths."""
    url = f"{CDN_BASE}/{PRODUCT_PREFIX}/_MD5SUM.txt"
    found = {}
    with session.get(url, stream=True, timeout=(15, 60)) as r:
        r.raise_for_status()
        for raw_line in r.iter_lines(decode_unicode=True):
            if not raw_line:
                continue
            parts = raw_line.strip().split()
            if len(parts) >= 2:
                rel = parts[1].lstrip("./")
                if rel in rel_paths:
                    found[rel] = parts[0]
                    if len(found) == len(rel_paths):
                        break
    return found


def locate_file_and_rg(
    session: requests.Session, files: list[dict], source_id: int, footer_cache: dict
) -> tuple[dict, pq.ParquetFile, AuditedHTTPRangeFile, list[int]]:
    """Binary-search sorted Parquet files by footer source_id min/max statistics."""

    def get_bounds(finfo: dict):
        url = finfo["url"]
        if url not in footer_cache:
            time.sleep(0.15)
            rr = AuditedHTTPRangeFile(url, session)
            pf = pq.ParquetFile(rr, pre_buffer=False)
            md = pf.metadata
            sid_i = pf.schema.names.index("source_id")
            rg_bounds = []
            for j in range(md.num_row_groups):
                st = md.row_group(j).column(sid_i).statistics
                rg_bounds.append((j, int(st.min), int(st.max), md.row_group(j).num_rows))
            footer_cache[url] = {
                "finfo": finfo,
                "rr": rr,
                "pf": pf,
                "min": min(b[1] for b in rg_bounds),
                "max": max(b[2] for b in rg_bounds),
                "rg_bounds": rg_bounds,
            }
        return footer_cache[url]

    lo, hi = 0, len(files) - 1
    while lo <= hi:
        mid = (lo + hi) // 2
        info = get_bounds(files[mid])
        if source_id < info["min"]:
            hi = mid - 1
        elif source_id > info["max"]:
            lo = mid + 1
        else:
            matching_rgs = [
                j for (j, rmin, rmax, _) in info["rg_bounds"] if rmin <= source_id <= rmax
            ]
            return info["finfo"], info["pf"], info["rr"], matching_rgs

    raise LookupError(f"source_id {source_id} not within region Parquet bounds")


def extract_source_rows_low_mem(
    pf: pq.ParquetFile, rg_idx: int, source_id: int
) -> pa.Table | None:
    """
    Extract all rows matching source_id from a single row group using
    strictly single-threaded, streaming batch reads + memory pool release
    to keep peak RSS well under 0.7 GB.
    """
    sid_tbl = pf.read_row_group(rg_idx, columns=["source_id"], use_threads=False)
    sids = sid_tbl.column(0).to_numpy()
    idx = np.flatnonzero(sids == source_id)
    del sid_tbl, sids
    pa.default_memory_pool().release_unused()
    if len(idx) == 0:
        return None

    idx_set = set(int(i) for i in idx)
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
                local_idx = [i - offset for i in idx if offset <= i <= hi]
                if local_idx:
                    chunks.append(
                        batch.column(0).take(pa.array(local_idx, type=pa.int32()))
                    )
            offset += n
            del batch
            if offset > max_i:
                break
        if len(chunks) == 1:
            arrays.append(chunks[0])
        else:
            arrays.append(pa.concat_arrays(chunks))
        del chunks
        gc.collect()
        pa.default_memory_pool().release_unused()

    out_tbl = pa.Table.from_arrays(arrays, schema=schema)
    return out_tbl


def main():
    # Enforce single-threaded PyArrow execution & system allocator for minimal RSS
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    pa.set_memory_pool(pa.system_memory_pool())
    parser = argparse.ArgumentParser(description="Retrieve Gaia DR4 EPOCH_IMAGE from ESA CDN")
    parser.add_argument(
        "--source-id",
        type=int,
        nargs="*",
        help="Optional override list of Gaia DR4 source_ids (default: target + 2 matched comparisons)",
    )
    args = parser.parse_args()

    # Verify locked protocol read-only
    reg_sha = None
    if REGISTRATION_PATH.is_file():
        reg_sha = sha256_file(REGISTRATION_PATH)
        assert (
            reg_sha == EXPECTED_REG_SHA256
        ), f"Registration SHA-256 mismatch: {reg_sha}"
        print(f"Verified registration.md SHA-256: {reg_sha}")

    if args.source_id:
        sources = [
            {"label": f"source_{sid}", "source_id": sid, "role": "requested"}
            for sid in args.source_id
        ]
    else:
        sources = DEFAULT_SOURCES

    session = requests.Session()
    session.headers["User-Agent"] = "ccd211-archival-fetch/1.0 (single-threaded polite CDN client)"

    region_cache: dict[str, tuple[str, list[dict]]] = {}
    footer_cache: dict[str, dict] = {}
    used_rel_paths: set[str] = set()
    voparquet_xml_saved = False

    provenance = {
        "created_utc": utc_now(),
        "registration_path": str(REGISTRATION_PATH),
        "registration_sha256": reg_sha,
        "cdn_base": CDN_BASE,
        "product_prefix": PRODUCT_PREFIX,
        "method": "Anonymous static HTTPS Range reads on ESA Gaia DR4 Golden_sample VOParquet files (single-threaded, column-by-column)",
        "sources": [],
        "cdn_files_accessed": {},
        "schema_xml_file": None,
    }

    for src in sources:
        sid = int(src["source_id"])
        lbl = src["label"]
        addr = hp_prefix(sid)
        print(f"\n=== Retrieving {lbl} (source_id={sid}, hp={addr}) ===", flush=True)

        # Region lookup (cached by 4-char prefix when applicable)
        reg_key = addr[:4]
        if reg_key not in region_cache:
            reg, files = list_region_files(session, addr)
            region_cache[reg_key] = (reg, files)
            print(f"  CDN region={reg}: {len(files)} Parquet files", flush=True)
        else:
            reg, files = region_cache[reg_key]

        finfo, pf, rr, matching_rgs = locate_file_and_rg(
            session, files, sid, footer_cache
        )
        rel_in_product = finfo["key"][len(PRODUCT_PREFIX) + 1 :]
        used_rel_paths.add(rel_in_product)
        print(
            f"  Matched file: {rel_in_product} (size={finfo['size']:,} B), candidate RGs={matching_rgs}",
            flush=True,
        )

        # Save official embedded IVOA VOTable-Parquet XML metadata once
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
                    "voparquet_version": (
                        meta.get(b"IVOA.VOTable-Parquet.version", b"").decode("utf-8", "replace")
                    ),
                }
                voparquet_xml_saved = True

        tables = []
        hit_rgs = []
        bytes_before = rr.bytes_read
        reqs_before = len(rr.range_log)
        t_start = utc_now()

        for rg_idx in matching_rgs:
            tbl = extract_source_rows_low_mem(pf, rg_idx, sid)
            if tbl is not None and tbl.num_rows > 0:
                tables.append(tbl)
                hit_rgs.append(rg_idx)

        if not tables:
            raise LookupError(f"No rows found for source_id={sid} in {rel_in_product}")

        full_tbl = pa.concat_tables(tables) if len(tables) > 1 else tables[0]
        # Sort deterministically by transit_id
        order = np.argsort(full_tbl.column("transit_id").to_numpy())
        full_tbl = full_tbl.take(pa.array(order, type=pa.int32()))

        out_path = DATA_DIR / f"{lbl}_{sid}_epoch_image.parquet"
        pq.write_table(full_tbl, out_path, compression="zstd")
        t_end = utc_now()

        out_sha = sha256_file(out_path)
        out_bytes = out_path.stat().st_size
        delta_bytes = rr.bytes_read - bytes_before
        delta_reqs = len(rr.range_log) - reqs_before
        print(
            f"  Wrote {out_path.name}: {full_tbl.num_rows} transits, {out_bytes:,} B, "
            f"SHA-256={out_sha[:16]}..., net={delta_bytes/1e6:.2f} MB ({delta_reqs} range reqs), "
            f"peak_rss={peak_rss_mb():.1f} MB",
            flush=True,
        )

        rec = dict(src)
        rec.update(
            {
                "hp_prefix": addr,
                "cdn_region": reg,
                "cdn_url": finfo["url"],
                "cdn_rel_path": rel_in_product,
                "cdn_file_size": finfo["size"],
                "cdn_etag": rr.etag,
                "cdn_last_modified": rr.last_modified,
                "matched_row_groups": hit_rgs,
                "n_transits": int(full_tbl.num_rows),
                "n_columns": int(full_tbl.num_columns),
                "fetch_start_utc": t_start,
                "fetch_end_utc": t_end,
                "http_range_requests_for_source": delta_reqs,
                "http_bytes_transferred_for_source": delta_bytes,
                "output_parquet": str(out_path.relative_to(OUT_ROOT)),
                "output_bytes": out_bytes,
                "output_sha256": out_sha,
                "peak_rss_mb_after": round(peak_rss_mb(), 2),
            }
        )
        provenance["sources"].append(rec)
        del tables, full_tbl
        gc.collect()

    # Fetch official ESA MD5SUM entries for the exact CDN files we touched
    print("\nFetching official ESA _MD5SUM.txt entries for accessed CDN files...", flush=True)
    md5_map = fetch_official_md5s(session, used_rel_paths)
    for src in provenance["sources"]:
        src["cdn_official_md5"] = md5_map.get(src["cdn_rel_path"])

    for url, info in footer_cache.items():
        rr = info["rr"]
        rel_in_product = info["finfo"]["key"][len(PRODUCT_PREFIX) + 1 :]
        provenance["cdn_files_accessed"][rel_in_product] = {
            "url": url,
            "size": rr.size,
            "etag": rr.etag,
            "last_modified": rr.last_modified,
            "official_md5": md5_map.get(rel_in_product),
            "head_utc": rr.head_utc,
            "total_range_requests": len(rr.range_log),
            "total_bytes_read": rr.bytes_read,
            "range_receipts": rr.range_log,
        }

    # Resource audit
    disk_usage_bytes = sum(
        p.stat().st_size for p in OUT_ROOT.rglob("*") if p.is_file()
    )
    free_gb = shutil.disk_usage(OUT_ROOT).free / (1024**3)
    provenance["resource_audit"] = {
        "completed_utc": utc_now(),
        "peak_rss_mb": round(peak_rss_mb(), 2),
        "ccd211_disk_bytes": disk_usage_bytes,
        "ccd211_disk_mib": round(disk_usage_bytes / (1024**2), 3),
        "free_disk_gib": round(free_gb, 3),
    }

    prov_path = OUT_ROOT / "provenance.json"
    prov_path.write_text(json.dumps(provenance, indent=2) + "\n")
    print(f"\nWrote {prov_path} (peak_rss={provenance['resource_audit']['peak_rss_mb']} MB, "
          f"ccd211_disk={provenance['resource_audit']['ccd211_disk_mib']} MiB, "
          f"free_disk={provenance['resource_audit']['free_disk_gib']} GiB)")


if __name__ == "__main__":
    main()
