#!/usr/bin/env python3
"""
Parse and validate retrieved Gaia DR4 EPOCH_IMAGE 1D CCD windows inside ./ccd211.
Performs archival parsing, official bitmask/flag decoding, Local Plane Coordinate
(LPC) validation, known-issue screening, scan-angle coverage reporting, and
read-only transit_id cross-check against astrom211 EPOCH_ASTROMETRY (if present).

No image modeling or scientific claims; strictly data verification and documentation.
"""

import csv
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
ASTROM_TARGET_PATH = Path("astrom211/data/target_epoch_astrometry.parquet")

CCD_NAMES = ["SM", "AF1", "AF2", "AF3", "AF4", "AF5", "AF6", "AF7", "AF8", "AF9"]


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
    if flag & 0x80:
        bits.append("missing")
    if flag & 0x40:
        bits.append("wide_window")
    if flag & 0x20:
        bits.append("ccd_edge")
    if flag & 0x10:
        bits.append("eliminated_samples")
    if flag & 0x08:
        bits.append("aocs_update")
    if flag & 0x04:
        bits.append("multi_gate")
    if flag & 0x02:
        bits.append("ci_in_window")
    if flag & 0x01:
        bits.append("abnormal_prev_ci")
    return bits


def decode_ccd_proc_bits(flag: int) -> list[str]:
    bits = []
    if flag & 0x0010:
        bits.append("ipd_non_nominal_subwin")
    if flag & 0x0020:
        bits.append("ipd_not_available")
    if flag & 0x0040:
        bits.append("cosmetic_issue")
    if flag & 0x0080:
        bits.append("cosmic_removed")
    if flag & 0x0100:
        bits.append("saturation_removed")
    if flag & 0x0200:
        bits.append("part_of_window_discarded")
    if flag & 0x0400:
        bits.append("no_window")
    if flag & 0x0800:
        bits.append("non_success_init_centroid")
    if flag & 0x1000:
        bits.append("odd_background")
    if flag & 0x2000:
        bits.append("lower_bias_mitigation_fallback")
    if flag & 0x4000:
        bits.append("non_target_source_removed")
    return bits


def analyze_source(parquet_path: Path, astrom_tids: set[int] | None = None) -> tuple[dict, list[dict]]:
    pf = pq.ParquetFile(parquet_path)
    tbl = pf.read(use_threads=False)
    meta = tbl.schema.metadata or {}
    rows = tbl.to_pylist()
    n_rows = len(rows)

    sids = sorted({r["source_id"] for r in rows})
    assert len(sids) == 1, f"Expected 1 source_id, got {sids}"
    sid = int(sids[0])

    tids = [int(r["transit_id"]) for r in rows]
    unique_tids = set(tids)

    ra0s = [r["ra0"] for r in rows]
    dec0s = [r["dec0"] for r in rows]
    g_classes = Counter(int(r["g_class"]) for r in rows)
    ccd_rows = Counter(int(r["ccd_row"]) for r in rows)
    obj_types = Counter(int(r["object_type"]) for r in rows)
    t_acq_1d = sum(1 for r in rows if (r["transit_acq_flags"] & 0x0020) != 0)
    t_acq_2d = sum(1 for r in rows if (r["transit_acq_flags"] & 0x0040) != 0)
    t_acq_full12 = sum(1 for r in rows if (r["transit_acq_flags"] & 0x0010) != 0)
    t_acq_trimmed = sum(1 for r in rows if (r["transit_acq_flags"] & 0x1000) != 0)
    t_proc_strategy = Counter(int(r["transit_proc_flags"] & 0x000F) for r in rows)

    af_total_slots = 0
    af_non_missing = 0
    af_clean_1d = 0
    af_acq_flag_counts = Counter()
    af_proc_result_counts = Counter()
    af_proc_highbit_counts = Counter()
    af_gate_counts = Counter()
    af_sample_lengths = Counter()
    af_nonfinite_windows = 0
    af_lpc_nan_windows = 0
    af_lpc_finite_outlier_windows = 0
    af_lpc_nan_transits = set()
    af_sample_size_al_vals = []
    af_sample_size_ac_vals = []
    af_peak_electrons = []
    af_sum_electrons = []
    af_bg_vals = []
    af_w0_vals = []
    sm_sample_lengths = Counter()
    shape_af_lengths = Counter()
    shape_af_nonstandard = 0

    scan_angles_deg = []
    clean_transit_ids = set()
    sample_preview_rows = []

    for r in rows:
        tid = int(r["transit_id"])
        row_id = int(r["ccd_row"])
        sm = r["sm_samples"] or []
        sm_sample_lengths[len(sm)] += 1

        sh = r["shape_af"]
        shape_af_lengths[0 if sh is None else len(sh)] += 1
        # Official GDR4 datamodel: value 11 = nominal non-truncated 12-pix AC window (offset=0, height-1=11)
        if sh is not None and any(v != 11 for v in sh):
            shape_af_nonstandard += 1

        af19 = r["af19_samples"] or []
        # Mean scan angle across non-null AF CCDs for this transit
        af_spa = [
            float(x)
            for x in (r["scan_pos_angle"][1:10] if r["scan_pos_angle"] else [])
            if x is not None and math.isfinite(x)
        ]
        if af_spa:
            scan_angles_deg.append(float(np.median(af_spa)))

        transit_has_clean_af = False
        n_af_ccds = len(af19)  # 9 (or 8 for ccd_row == 4)
        for k in range(n_af_ccds):
            ccd_idx = k + 1  # 1..9 -> AF1..AF9
            af_total_slots += 1
            acq = int(r["ccd_acq_flags"][ccd_idx])
            proc_raw = int(r["ccd_proc_flags"][ccd_idx])
            proc_code = proc_raw & 0x000F
            gate = int(r["gates"][ccd_idx])
            samp = af19[k]
            af_gate_counts[gate] += 1
            af_proc_result_counts[proc_code] += 1
            for bname in decode_ccd_acq(acq):
                af_acq_flag_counts[bname] += 1
            for bname in decode_ccd_proc_bits(proc_raw):
                af_proc_highbit_counts[bname] += 1

            is_missing = bool(acq & 0x80) or (samp is None) or (len(samp) == 0)
            if is_missing:
                continue
            af_non_missing += 1
            arr = np.asarray(samp, dtype=np.float64)
            af_sample_lengths[(CCD_NAMES[ccd_idx], len(arr))] += 1

            if not np.all(np.isfinite(arr)):
                af_nonfinite_windows += 1
                continue

            w0 = r["sample_pos_al"][ccd_idx]
            z0 = r["sample_pos_ac"][ccd_idx]
            dw = r["sample_size_al"][ccd_idx]
            dz = r["sample_size_ac"][ccd_idx]
            n_al = r["n_samp_al"][ccd_idx]
            n_ac = r["n_samp_ac"][ccd_idx]
            bg = r["background"][ccd_idx]

            # Distinguish NaN LPCs (attitude-gap transits) vs finite GDR4 outlier excursions (> 10 arcsec)
            lpc_finite = (
                w0 is not None
                and z0 is not None
                and dw is not None
                and dz is not None
                and all(math.isfinite(v) for v in (w0, z0, dw, dz))
            )
            if not lpc_finite:
                af_lpc_nan_windows += 1
                af_lpc_nan_transits.add(tid)
                lpc_ok = False
            else:
                lpc_ok = abs(w0) < 10000.0 and abs(z0) < 10000.0 and 30.0 < abs(dw) < 90.0
                if not lpc_ok:
                    af_lpc_finite_outlier_windows += 1

            # Clean uncorrupted 1D AF window:
            # - no missing/edge/eliminated/aocs/multi-gate/CI acquisition flags
            # - IPD result == 0 (Success) and no cosmetic/cosmic/saturation/discarded/odd-bg/non-target flags
            #   (0x2000 lower_bias_mitigation_fallback is normal for AF1 and allowed)
            # - ungated (gate == 0), 1D (n_ac == 1), finite & non-outlier LPC
            bad_acq_mask = 0x80 | 0x20 | 0x10 | 0x08 | 0x04 | 0x02 | 0x01
            bad_proc_mask = 0x0020 | 0x0040 | 0x0080 | 0x0100 | 0x0200 | 0x0400 | 0x1000 | 0x4000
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
                transit_has_clean_af = True
                af_sample_size_al_vals.append(float(dw))
                af_sample_size_ac_vals.append(float(dz))
                af_w0_vals.append(float(w0))
                af_peak_electrons.append(float(np.max(arr)))
                af_sum_electrons.append(float(np.sum(arr)))
                if bg is not None and math.isfinite(bg):
                    af_bg_vals.append(float(bg))

                # Save a few concrete parsed 1D windows (first 2 clean AF2 windows per source)
                if len(sample_preview_rows) < 2 and ccd_idx == 2:
                    w_coords = [round(float(w0 + i * dw), 3) for i in range(len(arr))]
                    sample_preview_rows.append(
                        {
                            "source_id": sid,
                            "transit_id": tid,
                            "ccd": CCD_NAMES[ccd_idx],
                            "ccd_row": row_id,
                            "g_class": int(r["g_class"]),
                            "scan_pos_angle_deg": round(float(r["scan_pos_angle"][ccd_idx]), 4),
                            "n_samp_al": int(n_al),
                            "n_samp_ac": int(n_ac),
                            "sample_pos_al_mas": round(float(w0), 3),
                            "sample_size_al_mas": round(float(dw), 4),
                            "sample_size_ac_mas": round(float(dz), 3),
                            "background_e_s_pix": round(float(bg), 4) if bg is not None else None,
                            "w_al_mas": w_coords,
                            "samples_e": [round(float(x), 2) for x in arr],
                        }
                    )

        if transit_has_clean_af:
            clean_transit_ids.add(tid)

    # Scan orientation coverage modulo 180 deg (using clean-AF transits with valid scan_pos_angle)
    mod180 = sorted(a % 180.0 for a in scan_angles_deg)
    max_gap_mod180 = None
    if len(mod180) >= 2:
        gaps = [mod180[i + 1] - mod180[i] for i in range(len(mod180) - 1)]
        gaps.append(180.0 - mod180[-1] + mod180[0])
        max_gap_mod180 = round(float(max(gaps)), 2)
    # 18-deg bin histogram across [0, 180)
    hist_bins = [0] * 10
    for a in mod180:
        hist_bins[min(9, int(a // 18.0))] += 1

    # Cross-check with astrom211 epoch_astrometry transit_ids if provided
    astrom_xcheck = None
    if astrom_tids is not None:
        overlap = unique_tids & astrom_tids
        only_img = unique_tids - astrom_tids
        only_ast = astrom_tids - unique_tids
        astrom_xcheck = {
            "epoch_astrometry_unique_transits": len(astrom_tids),
            "epoch_image_unique_transits": len(unique_tids),
            "overlap_transits": len(overlap),
            "only_in_epoch_image": len(only_img),
            "only_in_epoch_astrometry": len(only_ast),
        }

    summary = {
        "file": str(parquet_path.relative_to(OUT_ROOT)),
        "file_bytes": parquet_path.stat().st_size,
        "file_sha256": sha256_file(parquet_path),
        "voparquet_version": meta.get(b"IVOA.VOTable-Parquet.version", b"").decode("utf-8", "replace"),
        "source_id": sid,
        "n_rows": n_rows,
        "n_unique_transit_ids": len(unique_tids),
        "duplicate_transit_ids": n_rows - len(unique_tids),
        "ra0_deg": float(ra0s[0]),
        "dec0_deg": float(dec0s[0]),
        "ra0_dec0_constant": (len(set(ra0s)) == 1 and len(set(dec0s)) == 1),
        "g_class_counts": dict(sorted(g_classes.items())),
        "ccd_row_counts": dict(sorted(ccd_rows.items())),
        "object_type_counts": dict(sorted(obj_types.items())),
        "transit_acq_summary": {
            "is_1d_transits": t_acq_1d,
            "is_2d_transits": t_acq_2d,
            "full_12pix_ac_transits": t_acq_full12,
            "ac_trimmed_transits": t_acq_trimmed,
        },
        "transit_proc_ipd_strategy_counts": dict(sorted(t_proc_strategy.items())),
        "shape_af_lengths": dict(sorted(shape_af_lengths.items())),
        "shape_af_nonstandard_ac_transits": shape_af_nonstandard,
        "sm_sample_lengths": dict(sorted(sm_sample_lengths.items())),
        "af_window_counts": {
            "total_af_ccd_slots": af_total_slots,
            "non_missing_af_windows": af_non_missing,
            "clean_1d_af_windows": af_clean_1d,
            "transits_with_at_least_1_clean_af": len(clean_transit_ids),
            "nonfinite_sample_windows": af_nonfinite_windows,
            "lpc_nan_windows": af_lpc_nan_windows,
            "lpc_nan_transits": len(af_lpc_nan_transits),
            "lpc_finite_outlier_windows": af_lpc_finite_outlier_windows,
        },
        "af_sample_lengths_by_ccd": {
            f"{k[0]}_len{k[1]}": v for k, v in sorted(af_sample_lengths.items())
        },
        "af_ccd_acq_flag_counts": dict(sorted(af_acq_flag_counts.items())),
        "af_ccd_proc_result_counts": dict(sorted(af_proc_result_counts.items())),
        "af_ccd_proc_highbit_counts": dict(sorted(af_proc_highbit_counts.items())),
        "af_gate_counts": dict(sorted(af_gate_counts.items())),
        "clean_af_diagnostics": {
            "median_sample_size_al_mas": round(float(np.median(af_sample_size_al_vals)), 4)
            if af_sample_size_al_vals
            else None,
            "median_sample_size_ac_mas": round(float(np.median(af_sample_size_ac_vals)), 3)
            if af_sample_size_ac_vals
            else None,
            "w0_al_min_med_max_mas": [
                round(float(np.min(af_w0_vals)), 2),
                round(float(np.median(af_w0_vals)), 2),
                round(float(np.max(af_w0_vals)), 2),
            ]
            if af_w0_vals
            else None,
            "peak_sample_e_min_med_max": [
                round(float(np.min(af_peak_electrons)), 1),
                round(float(np.median(af_peak_electrons)), 1),
                round(float(np.max(af_peak_electrons)), 1),
            ]
            if af_peak_electrons
            else None,
            "sum_window_e_min_med_max": [
                round(float(np.min(af_sum_electrons)), 1),
                round(float(np.median(af_sum_electrons)), 1),
                round(float(np.max(af_sum_electrons)), 1),
            ]
            if af_sum_electrons
            else None,
            "median_background_e_s_pix": round(float(np.median(af_bg_vals)), 4)
            if af_bg_vals
            else None,
        },
        "scan_geometry": {
            "n_transits_with_scan_angle": len(scan_angles_deg),
            "scan_angle_min_deg": round(float(min(scan_angles_deg)), 2) if scan_angles_deg else None,
            "scan_angle_max_deg": round(float(max(scan_angles_deg)), 2) if scan_angles_deg else None,
            "max_azimuthal_gap_mod180_deg": max_gap_mod180,
            "mod180_18deg_bin_counts_0_to_180": hist_bins,
        },
        "epoch_astrometry_crosscheck": astrom_xcheck,
    }
    return summary, sample_preview_rows


def main():
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)

    astrom_tids = None
    if ASTROM_TARGET_PATH.is_file():
        atbl = pq.read_table(ASTROM_TARGET_PATH, columns=["transit_id"], use_threads=False)
        astrom_tids = set(int(x) for x in atbl.column(0).to_numpy())

    files = sorted(DATA_DIR.glob("*_epoch_image.parquet"))
    assert files, f"No *_epoch_image.parquet files found in {DATA_DIR}"

    results = {
        "validated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "sources": [],
    }
    all_previews = []

    for f in files:
        xcheck = astrom_tids if "660995883467817472" in f.name else None
        summary, previews = analyze_source(f, xcheck)
        results["sources"].append(summary)
        all_previews.extend(previews)
        print(
            f"{f.name}: sid={summary['source_id']}, transits={summary['n_rows']} "
            f"(unique={summary['n_unique_transit_ids']}), g_class={summary['g_class_counts']}, "
            f"AF_clean_1D={summary['af_window_counts']['clean_1d_af_windows']}/"
            f"{summary['af_window_counts']['non_missing_af_windows']} "
            f"(transits_w_clean_AF={summary['af_window_counts']['transits_with_at_least_1_clean_af']}), "
            f"LPC_nan={summary['af_window_counts']['lpc_nan_windows']} ({summary['af_window_counts']['lpc_nan_transits']} transits), "
            f"LPC_finite_outliers={summary['af_window_counts']['lpc_finite_outlier_windows']}, "
            f"max_gap_mod180={summary['scan_geometry']['max_azimuthal_gap_mod180_deg']} deg"
        )
        if summary["epoch_astrometry_crosscheck"]:
            print("  epoch_astrometry crosscheck:", summary["epoch_astrometry_crosscheck"])

    results["peak_rss_mb"] = round(peak_rss_mb(), 2)
    out_json = OUT_ROOT / "parsed_summary.json"
    out_json.write_text(json.dumps(results, indent=2) + "\n")

    # Save concrete parsed 1D AF2 window samples (coordinate + flux vectors)
    out_csv = OUT_ROOT / "sample_af_windows_preview.csv"
    with open(out_csv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(
            [
                "source_id",
                "transit_id",
                "ccd",
                "ccd_row",
                "g_class",
                "scan_pos_angle_deg",
                "n_samp_al",
                "n_samp_ac",
                "sample_pos_al_mas",
                "sample_size_al_mas",
                "sample_size_ac_mas",
                "background_e_s_pix",
                "sample_index_i",
                "w_al_mas",
                "flux_electrons",
            ]
        )
        for p in all_previews:
            for i, (w_mas, flx) in enumerate(zip(p["w_al_mas"], p["samples_e"])):
                w.writerow(
                    [
                        p["source_id"],
                        p["transit_id"],
                        p["ccd"],
                        p["ccd_row"],
                        p["g_class"],
                        p["scan_pos_angle_deg"],
                        p["n_samp_al"],
                        p["n_samp_ac"],
                        p["sample_pos_al_mas"],
                        p["sample_size_al_mas"],
                        p["sample_size_ac_mas"],
                        p["background_e_s_pix"],
                        i,
                        w_mas,
                        flx,
                    ]
                )

    print(f"\nWrote {out_json} and {out_csv} (peak_rss={results['peak_rss_mb']} MB)")


if __name__ == "__main__":
    main()
