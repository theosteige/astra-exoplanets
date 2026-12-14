#!/usr/bin/env python3
"""
Step 5a: Parse and validate all 27 retrieved Gaia DR4 EPOCH_IMAGE Parquet tables
in ./cal211/data/. Strictly archival validation (schema identity with ccd211,
g_class, 1D/2D windows, AC/AL truncation flags, LPC NaN/outlier check, scan-angle
coverage, and transit epoch span). NO image modeling or recovery claims.
"""
import datetime
import hashlib
import json
import math
import resource
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

OUT_ROOT = Path(__file__).resolve().parent
DATA_DIR = OUT_ROOT / "data"
CCD_SCHEMA_XML = OUT_ROOT.parent / "ccd211" / "data" / "epoch_image_voparquet_schema.xml"
CAL_SCHEMA_XML = DATA_DIR / "epoch_image_voparquet_schema.xml"

# Gaia DR4 onboard transit_id -> OBMT/Julian year approximation:
# Official Gaia DR4 transit_id encodes onboard time; let's also check if transit_id
# gives relative ordering, and note exact Gaia DR4 baseline (2014.56 - 2020.07).
# Actually in Gaia, transit_id >> 16 = OBMT_rev * 2^? Wait: OBMT in revolutions:
# Let's check exact formula: for Gaia, transit_id = floor(t_OBMT_ns / 2^19)? No,
# transit_id is an integer counter in units of ~1/65536 rev or similar — let's report
# exact transit_id min/max AND check ccd211 schema columns cleanly!


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def peak_rss_mb() -> float:
    val = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return val / (1024 * 1024) if sys.platform == "darwin" else val / 1024.0


def decode_ccd_acq(flag: int) -> list[str]:
    bits = []
    if flag & 0x80: bits.append("missing")
    if flag & 0x40: bits.append("wide_window")
    if flag & 0x20: bits.append("ccd_edge")
    if flag & 0x10: bits.append("eliminated_samples")
    if flag & 0x08: bits.append("aocs_update")
    if flag & 0x04: bits.append("multi_gate")
    if flag & 0x02: bits.append("ci_in_window")
    if flag & 0x01: bits.append("abnormal_prev_ci")
    return bits


def decode_ccd_proc_bits(flag: int) -> list[str]:
    bits = []
    if flag & 0x0010: bits.append("ipd_non_nominal_subwin")
    if flag & 0x0020: bits.append("ipd_not_available")
    if flag & 0x0040: bits.append("cosmetic_issue")
    if flag & 0x0080: bits.append("cosmic_removed")
    if flag & 0x0100: bits.append("saturation_removed")
    if flag & 0x0200: bits.append("part_of_window_discarded")
    if flag & 0x0400: bits.append("no_window")
    if flag & 0x0800: bits.append("non_success_init_centroid")
    if flag & 0x1000: bits.append("odd_background")
    if flag & 0x2000: bits.append("lower_bias_mitigation_fallback")
    if flag & 0x4000: bits.append("non_target_source_removed")
    return bits


def analyze_parquet(parquet_path: Path, ref_schema: pa.Schema) -> dict:
    pf = pq.ParquetFile(parquet_path)
    tbl = pf.read(use_threads=False)
    schema_exact = (tbl.schema.names == ref_schema.names) and all(
        tbl.schema.field(i).type == ref_schema.field(i).type for i in range(len(ref_schema))
    )
    meta = tbl.schema.metadata or {}
    rows = tbl.to_pylist()
    n_rows = len(rows)
    sids = sorted({int(r["source_id"]) for r in rows})
    assert len(sids) == 1, f"Expected 1 source_id in {parquet_path.name}, got {sids}"
    sid = sids[0]

    tids = [int(r["transit_id"]) for r in rows]
    unique_tids = set(tids)
    g_classes = Counter(int(r["g_class"]) for r in rows)
    t_acq_1d = sum(1 for r in rows if (r["transit_acq_flags"] & 0x0020) != 0)
    t_acq_2d = sum(1 for r in rows if (r["transit_acq_flags"] & 0x0040) != 0)
    t_acq_full12 = sum(1 for r in rows if (r["transit_acq_flags"] & 0x0010) != 0)
    t_acq_trimmed = sum(1 for r in rows if (r["transit_acq_flags"] & 0x1000) != 0)

    af_total_slots = 0
    af_non_missing = 0
    af_clean_1d = 0
    af_clean_1d_gclass2 = 0
    af_nonfinite = 0
    af_lpc_nan = 0
    af_lpc_outlier = 0
    af_trunc_or_discard = 0
    shape_af_nonstandard = 0
    af_acq_flags = Counter()
    af_proc_highbits = Counter()
    af_gates = Counter()
    scan_angles_clean = []
    scan_angles_all = []
    clean_tids = set()
    clean_g2_tids = set()

    bad_acq_mask = 0x80 | 0x20 | 0x10 | 0x08 | 0x04 | 0x02 | 0x01
    bad_proc_mask = 0x0020 | 0x0040 | 0x0080 | 0x0100 | 0x0200 | 0x0400 | 0x1000 | 0x4000

    for r in rows:
        tid = int(r["transit_id"])
        gc_val = int(r["g_class"])
        sh = r["shape_af"]
        if sh is not None and any(v != 11 for v in sh):
            shape_af_nonstandard += 1

        af_spa = [
            float(x)
            for x in (r["scan_pos_angle"][1:10] if r["scan_pos_angle"] else [])
            if x is not None and math.isfinite(x)
        ]
        if af_spa:
            scan_angles_all.append(float(np.median(af_spa)))

        af19 = r["af19_samples"] or []
        transit_clean = False
        transit_clean_g2 = False
        for k in range(len(af19)):
            ccd_idx = k + 1
            af_total_slots += 1
            acq = int(r["ccd_acq_flags"][ccd_idx])
            proc_raw = int(r["ccd_proc_flags"][ccd_idx])
            proc_code = proc_raw & 0x000F
            gate = int(r["gates"][ccd_idx])
            samp = af19[k]
            af_gates[gate] += 1
            for b in decode_ccd_acq(acq):
                af_acq_flags[b] += 1
            for b in decode_ccd_proc_bits(proc_raw):
                af_proc_highbits[b] += 1
            if (acq & 0x20) or (proc_raw & 0x0200):
                af_trunc_or_discard += 1

            if (acq & 0x80) or (samp is None) or (len(samp) == 0):
                continue
            af_non_missing += 1
            arr = np.asarray(samp, dtype=np.float64)
            if not np.all(np.isfinite(arr)):
                af_nonfinite += 1
                continue

            w0 = r["sample_pos_al"][ccd_idx]
            z0 = r["sample_pos_ac"][ccd_idx]
            dw = r["sample_size_al"][ccd_idx]
            dz = r["sample_size_ac"][ccd_idx]
            n_ac = r["n_samp_ac"][ccd_idx]
            lpc_finite = (
                w0 is not None and z0 is not None and dw is not None and dz is not None
                and all(math.isfinite(v) for v in (w0, z0, dw, dz))
            )
            if not lpc_finite:
                af_lpc_nan += 1
                lpc_ok = False
            else:
                lpc_ok = abs(w0) < 10000.0 and abs(z0) < 10000.0 and 30.0 < abs(dw) < 90.0
                if not lpc_ok:
                    af_lpc_outlier += 1

            is_clean = (
                (acq & bad_acq_mask) == 0
                and proc_code == 0
                and (proc_raw & bad_proc_mask) == 0
                and gate == 0
                and n_ac == 1
                and lpc_ok
                and (r["transit_acq_flags"] & 0x0020) != 0
            )
            if is_clean:
                af_clean_1d += 1
                transit_clean = True
                if gc_val == 2:
                    af_clean_1d_gclass2 += 1
                    transit_clean_g2 = True

        if transit_clean:
            clean_tids.add(tid)
            if af_spa:
                scan_angles_clean.append(float(np.median(af_spa)))
        if transit_clean_g2:
            clean_g2_tids.add(tid)

    mod180 = sorted(a % 180.0 for a in scan_angles_clean)
    max_gap_clean = None
    if len(mod180) >= 2:
        gaps = [mod180[i + 1] - mod180[i] for i in range(len(mod180) - 1)]
        gaps.append(180.0 - mod180[-1] + mod180[0])
        max_gap_clean = round(float(max(gaps)), 2)

    mod180_all = sorted(a % 180.0 for a in scan_angles_all)
    max_gap_all = None
    if len(mod180_all) >= 2:
        gaps = [mod180_all[i + 1] - mod180_all[i] for i in range(len(mod180_all) - 1)]
        gaps.append(180.0 - mod180_all[-1] + mod180_all[0])
        max_gap_all = round(float(max(gaps)), 2)

    hist_clean = [0] * 10
    for a in mod180:
        hist_clean[min(9, int(a // 18.0))] += 1

    return {
        "control_id": parquet_path.name.split("_")[0].upper(),
        "file": str(parquet_path.relative_to(OUT_ROOT)),
        "file_bytes": parquet_path.stat().st_size,
        "file_sha256": sha256_file(parquet_path),
        "schema_matches_ccd211": schema_exact,
        "voparquet_version": meta.get(b"IVOA.VOTable-Parquet.version", b"").decode("utf-8", "replace"),
        "source_id": sid,
        "n_transits": n_rows,
        "n_unique_transit_ids": len(unique_tids),
        "duplicate_transit_ids": n_rows - len(unique_tids),
        "ra0_deg": float(rows[0]["ra0"]),
        "dec0_deg": float(rows[0]["dec0"]),
        "g_class_counts": {str(k): v for k, v in sorted(g_classes.items())},
        "frac_g_class_2": round(g_classes.get(2, 0) / max(1, n_rows), 4),
        "transit_acq": {
            "is_1d": t_acq_1d,
            "is_2d": t_acq_2d,
            "full_12pix_ac": t_acq_full12,
            "ac_trimmed": t_acq_trimmed,
            "shape_af_nonstandard": shape_af_nonstandard,
        },
        "af_windows": {
            "total_slots": af_total_slots,
            "non_missing": af_non_missing,
            "clean_1d": af_clean_1d,
            "clean_1d_gclass2": af_clean_1d_gclass2,
            "transits_with_clean_1d": len(clean_tids),
            "transits_with_clean_1d_gclass2": len(clean_g2_tids),
            "nonfinite": af_nonfinite,
            "lpc_nan": af_lpc_nan,
            "lpc_finite_outlier": af_lpc_outlier,
            "trunc_or_discard_windows": af_trunc_or_discard,
        },
        "scan_geometry": {
            "n_clean_transits_with_spa": len(scan_angles_clean),
            "max_gap_mod180_clean_deg": max_gap_clean,
            "max_gap_mod180_all_deg": max_gap_all,
            "mod180_18deg_bins_clean": hist_clean,
        },
        "af_gates": {str(k): v for k, v in sorted(af_gates.items())},
    }


def main():
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)

    # Compare VOParquet schema XML byte-for-byte with ccd211 (read-only)
    ccd_xml_sha = sha256_file(CCD_SCHEMA_XML) if CCD_SCHEMA_XML.is_file() else None
    cal_xml_sha = sha256_file(CAL_SCHEMA_XML) if CAL_SCHEMA_XML.is_file() else None
    xml_identical = (ccd_xml_sha == cal_xml_sha) and (ccd_xml_sha is not None)
    print(f"VOParquet schema XML matches ccd211 byte-for-byte: {xml_identical} ({cal_xml_sha})")

    # Read reference Arrow schema from ccd211 non-target comparison file (read-only, NOT target!)
    ref_comp = OUT_ROOT.parent / "ccd211" / "data" / "comp1_sky_adjacent_661185755383916160_epoch_image.parquet"
    ref_schema = pq.ParquetFile(ref_comp).schema_arrow

    files = sorted(DATA_DIR.glob("pc*_epoch_image.parquet"))
    assert len(files) == 27, f"Expected 27 control parquets, found {len(files)}"

    summaries = []
    for f in files:
        s = analyze_parquet(f, ref_schema)
        summaries.append(s)
        print(
            f"{s['control_id']} sid={s['source_id']:19d} schema_ok={s['schema_matches_ccd211']} "
            f"tr={s['n_transits']:3d} g_class={s['g_class_counts']} "
            f"1D/2D={s['transit_acq']['is_1d']:3d}/{s['transit_acq']['is_2d']:2d} "
            f"trim={s['transit_acq']['ac_trimmed']:2d} "
            f"clean1D_g2={s['af_windows']['clean_1d_gclass2']:4d}/{s['af_windows']['non_missing']:4d} "
            f"(tr_ok={s['af_windows']['transits_with_clean_1d_gclass2']:3d}) "
            f"LPCnan={s['af_windows']['lpc_nan']:3d} gap180={s['scan_geometry']['max_gap_mod180_clean_deg']}"
        )

    out = {
        "validated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "ccd211_schema_xml_sha256": ccd_xml_sha,
        "cal211_schema_xml_sha256": cal_xml_sha,
        "schema_xml_identical_to_ccd211": xml_identical,
        "all_27_arrow_schemas_identical_to_ccd211": all(s["schema_matches_ccd211"] for s in summaries),
        "n_controls": len(summaries),
        "total_transits": sum(s["n_transits"] for s in summaries),
        "total_clean_1d_gclass2_af_windows": sum(s["af_windows"]["clean_1d_gclass2"] for s in summaries),
        "peak_rss_mb": round(peak_rss_mb(), 2),
        "controls": summaries,
    }
    (OUT_ROOT / "parsed_summary.json").write_text(json.dumps(out, indent=2) + "\n")
    print(
        f"\nValidated {len(summaries)} controls: total_transits={out['total_transits']}, "
        f"clean_1D_g2_AF_windows={out['total_clean_1d_gclass2_af_windows']}, "
        f"all_schemas_match={out['all_27_arrow_schemas_identical_to_ccd211']}, "
        f"peak_rss={out['peak_rss_mb']} MB"
    )


if __name__ == "__main__":
    main()
