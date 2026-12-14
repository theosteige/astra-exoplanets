"""Step 3 (Pre-Unblinding Cryptographic Freeze):
Freeze ALL pipeline source code, calibration files, cuts, PSF library, noise model,
and blinded control/raw-pixel injection-recovery comparison results with SHA-256
digests into spxl2/FREEZE_MANIFEST.json + spxl2/FREEZE_MANIFEST.sha256
STRICTLY BEFORE ANY EPIC 211904757 CUTOUT OR FLUX IS RETRIEVED.
"""

from __future__ import annotations

import datetime as dt
import hashlib
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spherex_l2_io as io_mod

FILES_TO_FREEZE = [
    # Pre-retrieval locked design
    "spxl2/DESIGN_LOCK.json",
    "spxl2/DESIGN_LOCK.sha256",
    "spxl2/data/permitted_controls_static.csv",
    # Frozen source code (including the unblinding script itself!)
    "spxl2/00_lock_design.py",
    "spxl2/spherex_l2_io.py",
    "spxl2/spherex_epsf_phot.py",
    "spxl2/01_fetch_calibrations_and_controls.py",
    "spxl2/02_calibrate_controls_and_injections.py",
    "spxl2/03_freeze_before_unblinding.py",
    "spxl2/04_unblind_target_and_test.py",
    # Frozen DR1 calibrations & control-only reduced cutout caches
    "spxl2/data/dr1_calibrations.npz",
    "spxl2/data/cohort_a_cutouts.npz",
    "spxl2/data/cohort_b_cutouts.npz",
    "spxl2/data/phase_a_manifest.json",
    "spxl2/data/phase_b_manifest.json",
    # Frozen control calibration, PSF, noise model & blinded raw-pixel injection/recovery results
    "spxl2/results/control_calibration_summary.json",
    "spxl2/results/control_spectra_l2.npz",
    "spxl2/results/raw_pixel_injection_recovery.csv",
    "spxl2/results/frozen_l2_model.npz",
]


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    io_mod.assert_disk_ok()

    # Verify target cutout file does NOT exist yet!
    if os.path.exists("spxl2/data/target_cutouts.npz") or os.path.exists("spxl2/results/target_unblinded_results.json"):
        raise RuntimeError("Target data/results already exist before freeze — refusing to overwrite pre-unblinding freeze!")

    # Verify DESIGN_LOCK integrity
    exp_lock = open("spxl2/DESIGN_LOCK.sha256").read().strip().split()[0]
    act_lock = sha256_file("spxl2/DESIGN_LOCK.json")
    if act_lock != exp_lock:
        raise RuntimeError(f"DESIGN_LOCK.json digest mismatch: {act_lock} != {exp_lock}")

    entries = {}
    for rel in FILES_TO_FREEZE:
        if not os.path.isfile(rel):
            raise FileNotFoundError(f"Required pre-unblinding artifact missing: {rel}")
        entries[rel] = {
            "bytes": int(os.path.getsize(rel)),
            "sha256": sha256_file(rel),
        }

    with open("spxl2/results/control_calibration_summary.json") as f:
        cal_sum = json.load(f)

    utc_now = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    manifest = {
        "schema_version": "spxl2-freeze-1.0",
        "frozen_utc": utc_now,
        "blinding_state": "PRE_UNBLINDING_FROZEN_ZERO_TARGET_CUTOUTS_OR_FLUXES",
        "design_lock_sha256": act_lock,
        "frozen_summary_key_parameters": {
            "primary_joint_psf_method": cal_sum["primary_joint_psf_method"],
            "robustness_joint_psf_methods": cal_sum["robustness_joint_psf_methods"],
            "n_active_channels": cal_sum["n_active_channels"],
            "active_wave_range_um": cal_sum["active_wave_range_um"],
            "cuts_frozen": cal_sum["cuts_frozen"],
            "covariance_model": cal_sum["covariance_model"],
            "n_m2m3_controls": cal_sum["n_m2m3_controls"],
            "n_same_field_km_cal": cal_sum["n_same_field_km_cal"],
            "n_empirical_cool": cal_sum["n_empirical_cool"],
        },
        "frozen_files": entries,
    }

    payload = json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    with open("spxl2/FREEZE_MANIFEST.json", "w") as f:
        f.write(payload)
    digest = hashlib.sha256(payload.encode("utf-8")).hexdigest()
    with open("spxl2/FREEZE_MANIFEST.sha256", "w") as f:
        f.write(f"{digest}  FREEZE_MANIFEST.json\n")

    print(f"Pre-unblinding freeze written at UTC {utc_now}")
    print(f"FREEZE_MANIFEST.json SHA-256: {digest}")
    print(f"Total frozen files verified: {len(entries)}")


if __name__ == "__main__":
    main()
