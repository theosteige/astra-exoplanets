#!/usr/bin/env python3
"""Offline replay & cryptographic integrity verifier for ./tess72.

Runs 100% offline using ONLY retained files under ./tess72 and frozen K2 inputs via relative paths.
Verifies:
  1. Stage 1 immutable lock (prediction.json, PROTOCOL_STAGE1.md, protocol_stage1.json)
  2. Reduced TPF data SHA-256 digests against receipts/tpf_fetch_receipts.json
  3. Stage 2 immutable pre-unblinding lock (locked code & blind calibration artifacts)
  4. Re-runs locked unblinded target measurement (and optionally --full blind calibration)
     and verifies exact numerical agreement against saved tables.
  5. Audits resource constraints (<140 MB retained, <0.9 GiB RSS, >=12.5 GiB free disk,
     zero absolute filesystem paths in ./tess72 deliverables).

Usage:
  source ./env.sh && python3 ./tess72/scripts/offline_replay.py
  source ./env.sh && python3 ./tess72/scripts/offline_replay.py --full
"""
import argparse
import datetime
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from tess72_core import (
    TARGET_TC_MED,
    TARGET_TIC,
    TESS72,
    build_spatial_masks,
    build_unit_template,
    extract_flux_series,
    fit_window,
    load_tpf,
    peak_rss_gib,
    sha256_file,
)

RECEIPTS = TESS72 / "receipts"
TABLES = TESS72 / "tables"


def utc_now() -> str:
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def dir_size_bytes(path: Path) -> int:
    return sum(p.stat().st_size for p in path.rglob("*") if p.is_file())


def check_no_absolute_paths() -> list[str]:
    offenders = []
    exts = {".py", ".md", ".json", ".csv", ".txt"}
    needles = ("/" + "Users/", "/" + "home/", "C:" + "\\")
    for p in sorted(TESS72.rglob("*")):
        if not p.is_file() or p.suffix not in exts:
            continue
        txt = p.read_text(encoding="utf-8", errors="ignore")
        if any(n in txt for n in needles):
            offenders.append(p.relative_to(TESS72).as_posix())
    return offenders


def verify_lock(lock_path: Path) -> dict:
    assert lock_path.exists(), f"Missing lock: {lock_path.relative_to(TESS72)}"
    obj = json.loads(lock_path.read_bytes())
    for rel, info in obj["files"].items():
        p = (TESS72 / rel).resolve()
        assert p.exists(), f"Locked file missing: {rel}"
        got = sha256_file(p)
        assert got == info["sha256"], f"SHA mismatch in {lock_path.name} for {rel}: {got} != {info['sha256']}"
    return obj


def main() -> None:
    parser = argparse.ArgumentParser(description="Offline replay & verification of ./tess72.")
    parser.add_argument("--full", action="store_true", help="Also re-run blind calibration script.")
    args = parser.parse_args()

    free_gib = shutil.disk_usage(TESS72).free / (1024.0 ** 3)
    assert free_gib >= 12.5, f"Free disk {free_gib:.3f} GiB < 12.5 GiB"

    # 1. Verify Stage 1 lock
    l1 = verify_lock(RECEIPTS / "stage1_lock.json")
    print(f"[OK] Stage 1 lock verified ({l1['utc']})", flush=True)

    # 2. Verify reduced TPF data files against fetch receipts
    fr = json.loads((RECEIPTS / "tpf_fetch_receipts.json").read_bytes())
    for tic_s, info in fr["tics"].items():
        p = TESS72 / info["reduced_rel_path"]
        assert p.exists(), f"Missing reduced TPF: {info['reduced_rel_path']}"
        assert sha256_file(p) == info["reduced_sha256"], f"Reduced TPF SHA mismatch for TIC {tic_s}"
    print(f"[OK] All {len(fr['tics'])} reduced TPF .npz files verified offline.", flush=True)

    # 3. Verify Stage 2 lock
    l2 = verify_lock(RECEIPTS / "stage2_lock.json")
    assert l2["utc"] > l1["utc"], "Stage 2 timestamp must postdate Stage 1!"
    print(f"[OK] Stage 2 pre-unblinding lock verified ({l2['utc']})", flush=True)

    # 4. Optional full blind calibration replay check (into temp memory check)
    if args.full:
        print("[RUN] Executing blind calibration (--full)...", flush=True)
        subprocess.run([sys.executable, str(TESS72 / "scripts" / "calibrate_blind.py")], check=True)
        # Re-verify Stage 2 calibration tables didn't drift
        for rel in [
            "tables/calibration_model_selection.csv",
            "tables/calibration_controls_at_target_timing.csv",
            "tables/calibration_control_known_planets.csv",
        ]:
            assert sha256_file(TESS72 / rel) == l2["files"][rel]["sha256"], f"Calibration replay drift: {rel}"
        print("[OK] Full blind calibration reproduced identically.", flush=True)

    # 5. Offline numerical replay of all 9 models on TIC 175264879 E_target against saved CSV
    df_saved = pd.read_csv(TABLES / "target_event_all_models.csv")
    tpf = load_tpf(TARGET_TIC, blind_target_event=False)
    masks = build_spatial_masks(tpf)
    t_grid, t_sh, t_full = build_unit_template(TARGET_TC_MED, 0.0013888889, "posterior")

    max_abs_depth_diff = 0.0
    max_abs_se_diff = 0.0
    for _, row in df_saved.iterrows():
        mname = str(row["model"])
        lc = extract_flux_series(tpf, masks, mname)
        ok = lc["q_ok"]
        res = fit_window(
            lc["TIME"][ok], lc["y_ppm"][ok], TARGET_TC_MED, t_grid, t_sh, t_full,
            detrend=lc["detrend"], bkg_coeffs=lc["bkg_coeffs"][ok], qual=lc["QUALITY"][ok],
        )
        assert res is not None, f"Replay failed for {mname}"
        d_diff = abs(res["depth_ppm"] - float(row["depth_ppm"]))
        se_diff = abs(res["se_raw_ppm"] - float(row["se_raw_ppm"]))
        max_abs_depth_diff = max(max_abs_depth_diff, d_diff)
        max_abs_se_diff = max(max_abs_se_diff, se_diff)
        assert d_diff < 1e-6 and se_diff < 1e-6, f"Numerical mismatch for {mname}: d={d_diff}, se={se_diff}"

    print(
        f"[OK] Offline target replay matched all {len(df_saved)} models "
        f"(max|dd|={max_abs_depth_diff:.2e} ppm, max|dse|={max_abs_se_diff:.2e} ppm).",
        flush=True,
    )

    # 6. Audit resource limits & relative-path hygiene
    retained_bytes = dir_size_bytes(TESS72)
    retained_mb = retained_bytes / 1e6
    assert retained_mb < 140.0, f"Retained size {retained_mb:.2f} MB >= 140 MB!"
    rss_gib = peak_rss_gib()
    assert rss_gib < 0.9, f"Peak RSS {rss_gib:.3f} GiB >= 0.9 GiB!"
    abs_offenders = check_no_absolute_paths()
    assert len(abs_offenders) == 0, f"Absolute paths found in: {abs_offenders}"
    print(
        f"[OK] Audits passed: retained={retained_mb:.2f} MB (<140 MB), "
        f"peak_rss={rss_gib:.3f} GiB (<0.9 GiB), free_disk={free_gib:.3f} GiB (>=12.5 GiB), abs_paths=0.",
        flush=True,
    )

    # 7. Write replay receipt manifest (relative paths only)
    deliverables = {}
    for p in sorted(TESS72.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(TESS72).as_posix()
        if rel == "receipts/replay_receipt.json":
            continue
        deliverables[rel] = {"sha256": sha256_file(p), "bytes": p.stat().st_size}

    receipt = {
        "stage": "OFFLINE_REPLAY_VERIFICATION",
        "utc": utc_now(),
        "stage1_lock_utc": l1["utc"],
        "stage2_lock_utc": l2["utc"],
        "full_calibration_replayed": bool(args.full),
        "models_replayed": int(len(df_saved)),
        "max_abs_depth_diff_ppm": max_abs_depth_diff,
        "max_abs_se_diff_ppm": max_abs_se_diff,
        "retained_total_bytes": retained_bytes,
        "retained_total_mb": round(retained_mb, 3),
        "peak_rss_gib": round(rss_gib, 4),
        "free_disk_gib": round(free_gib, 4),
        "absolute_path_violations": abs_offenders,
        "deliverables_count": len(deliverables),
        "deliverables": deliverables,
    }
    (RECEIPTS / "replay_receipt.json").write_bytes(
        (json.dumps(receipt, indent=2, allow_nan=False) + "\n").encode("utf-8")
    )
    print(f"[OK] Wrote receipts/replay_receipt.json ({len(deliverables)} files cataloged).", flush=True)


if __name__ == "__main__":
    main()
