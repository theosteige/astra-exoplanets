#!/usr/bin/env python3
"""Create and seal the immutable Stage 2 Pre-Unblinding Lock.

Verifies Stage 1 lock, TPF fetch receipts, absence of any prior unblinded target outputs,
and SHA-256 stamps locked code, calibration summary, nuisance/noise estimates, and analysis scripts
BEFORE measuring TIC 175264879 inside E_target.

Uses ONLY relative paths.
"""
import datetime
import hashlib
import json
import os
import shutil
import stat
from pathlib import Path

TESS72 = Path(__file__).resolve().parent.parent
RECEIPTS = TESS72 / "receipts"
STAGE1_LOCK = RECEIPTS / "stage1_lock.json"
FETCH_RECEIPTS = RECEIPTS / "tpf_fetch_receipts.json"
STAGE2_LOCK = RECEIPTS / "stage2_lock.json"


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def utc_now() -> str:
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def check_disk_min_gib(min_gib: float = 12.5) -> float:
    free_gib = shutil.disk_usage(TESS72).free / (1024.0 ** 3)
    assert free_gib >= min_gib, f"Free disk {free_gib:.3f} GiB < {min_gib:.1f} GiB!"
    return free_gib


def main() -> None:
    check_disk_min_gib(12.5)
    assert STAGE1_LOCK.exists(), "Missing stage1_lock.json"
    assert FETCH_RECEIPTS.exists(), "Missing tpf_fetch_receipts.json"

    # 1. Verify Stage 1 lock intact
    l1 = json.loads(STAGE1_LOCK.read_bytes())
    for rel, info in l1["files"].items():
        p = (TESS72 / rel).resolve()
        assert p.exists() and sha256_file(p) == info["sha256"], f"Stage 1 mismatch: {rel}"

    # 2. Verify all 6 reduced TPF files match fetch receipts
    fr = json.loads(FETCH_RECEIPTS.read_bytes())
    for tic_s, info in fr["tics"].items():
        p = TESS72 / info["reduced_rel_path"]
        assert p.exists() and sha256_file(p) == info["reduced_sha256"], f"TPF mismatch for {tic_s}"

    # 3. Verify ZERO unblinded target outputs exist yet!
    unblinded_files = list((TESS72 / "tables").glob("target_*")) + list((TESS72 / "tables").glob("signed_*"))
    assert len(unblinded_files) == 0, f"Unblinded files exist before Stage 2 lock: {[p.name for p in unblinded_files]}"

    # 4. Verify calibration summary proves blinding was enforced
    cal = json.loads((TESS72 / "tables" / "calibration_summary.json").read_bytes())
    assert cal["blinded_cadences_verified_nan"] > 400, "Calibration was not verified blinded!"
    assert cal["primary_model_eligible"] is True, "Primary model did not pass Gate 2 eligibility!"

    # 5. Lock code, nuisance/noise estimates, and calibration tables with SHA-256
    files_to_lock = [
        "scripts/tess72_core.py",
        "scripts/calibrate_blind.py",
        "scripts/measure_target_unblinded.py",
        "receipts/stage1_lock.json",
        "receipts/tpf_fetch_receipts.json",
        "tables/calibration_summary.json",
        "tables/calibration_model_selection.csv",
        "tables/calibration_straylight_anatomy.csv",
        "tables/calibration_controls_at_target_timing.csv",
        "tables/calibration_blank_pixels_at_target_timing.csv",
        "tables/calibration_control_known_planets.csv",
        "tables/calibration_primary_injections_power.csv",
    ]

    locked_entries = {}
    for rel in files_to_lock:
        p = TESS72 / rel
        assert p.exists(), f"Missing file to lock in Stage 2: {rel}"
        locked_entries[rel] = {"sha256": sha256_file(p), "bytes": p.stat().st_size}

    stage2_obj = {
        "stage": "STAGE_2_PRE_UNBLINDING_LOCK",
        "utc": utc_now(),
        "stage1_lock_utc": l1["utc"],
        "calibration_utc": cal["utc"],
        "unblinded_target_files_present": 0,
        "locked_primary_model": cal["primary_model_selected"],
        "locked_noise_parameters": cal["locked_noise_parameters"],
        "free_disk_gib_at_lock": round(check_disk_min_gib(12.5), 4),
        "files": locked_entries,
    }
    data = (json.dumps(stage2_obj, indent=2, allow_nan=False) + "\n").encode("utf-8")
    if STAGE2_LOCK.exists():
        if STAGE2_LOCK.read_bytes() == data:
            print("Stage 2 lock already exists and matches identically.")
            return
        raise RuntimeError("Refusing to overwrite existing Stage 2 lock!")
    STAGE2_LOCK.write_bytes(data)
    os.chmod(STAGE2_LOCK, stat.S_IRUSR | stat.S_IRGRP | stat.S_IROTH)
    print(json.dumps(stage2_obj, indent=2))


if __name__ == "__main__":
    main()
