#!/usr/bin/env python3
"""Create and seal the immutable Stage 1 protocol lock BEFORE any new pixel data fetch.

Uses only relative paths (resolved from ./tess72).
"""
import datetime
import hashlib
import json
import os
import shutil
import stat
import sys
from pathlib import Path

TESS72 = Path(__file__).resolve().parent.parent
ROOT = TESS72.parent
HZ = ROOT / "astra-exoplanets" / "habitable-zone"
PLAN_PATH = HZ / "reports" / "epic211904757" / "external" / "prediction.json"
SEAL_PATH = HZ / "reports" / "epic211904757" / "external" / "prediction.sha256"
PROTO_MD = TESS72 / "PROTOCOL_STAGE1.md"
PROTO_JSON = TESS72 / "protocol_stage1.json"
LOCK_PATH = TESS72 / "receipts" / "stage1_lock.json"


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def utc_now() -> str:
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def check_disk_min_gib(min_gib: float = 12.5) -> float:
    free_gib = shutil.disk_usage(TESS72).free / (1024.0 ** 3)
    if free_gib < min_gib:
        raise RuntimeError(f"Free disk {free_gib:.3f} GiB < {min_gib:.1f} GiB limit; aborting write.")
    return free_gib


def write_immutable(path: Path, data: bytes) -> None:
    check_disk_min_gib(12.5)
    if path.exists():
        if path.read_bytes() == data:
            return
        raise RuntimeError(f"Refusing to overwrite locked file {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    os.chmod(path, stat.S_IRUSR | stat.S_IRGRP | stat.S_IROTH)


def main() -> None:
    assert PROTO_MD.exists(), f"Missing {PROTO_MD}"
    assert PLAN_PATH.exists() and SEAL_PATH.exists(), "Missing frozen prediction.json / .sha256"

    # 1. Verify frozen prediction.json SHA-256 and all 20 constituent hashes
    plan_sha = sha256_file(PLAN_PATH)
    seal_sha = SEAL_PATH.read_text().strip().split()[0]
    assert plan_sha == seal_sha, f"prediction.json SHA mismatch: {plan_sha} != {seal_sha}"
    plan = json.loads(PLAN_PATH.read_bytes())

    verified_inputs = {}
    for rel, expected_h in plan["sha256"].items():
        p = HZ / rel
        if not p.exists():
            p = ROOT / rel
        assert p.exists(), f"Missing input listed in prediction.json: {rel}"
        actual_h = sha256_file(p)
        assert actual_h == expected_h, f"Input hash mismatch for {rel}: {actual_h} != {expected_h}"
        verified_inputs[rel] = actual_h

    # Ensure zero new pixel data exist yet
    data_files = sorted(p.name for p in (TESS72 / "data").glob("*") if not p.name.startswith("."))
    assert len(data_files) == 0, f"Data files already exist before Stage 1 lock: {data_files}"

    # 2. Build structured Stage 1 protocol JSON (strictly relative paths)
    cyc, q025, q16, q50, q84, q975 = plan["s72_event"]
    protocol_obj = {
        "schema_version": "tess72.stage1.v1",
        "locked_utc": utc_now(),
        "non_discovery_clause": (
            "Original S72 q=0 PDC/SAP coverage failure is retained. Raw SAP was briefly examined "
            "previously. Never claim independent detection, discovery, or validation."
        ),
        "frozen_prediction": {
            "relative_path": "../astra-exoplanets/habitable-zone/reports/epic211904757/external/prediction.json",
            "sha256": plan_sha,
            "verified_against_seal": True,
            "prediction_utc": plan["utc"],
            "verified_input_count": len(verified_inputs),
            "posterior_csv_sha256": verified_inputs["k2/findings/secondary/211904757/joint/posterior.csv"],
        },
        "target": {
            "epic": plan["epic"],
            "tic": plan["tic"],
            "gaia": plan["gaia"],
            "ra_deg": plan["ra"],
            "dec_deg": plan["dec"],
            "cycle": cyc,
            "bjd_tdb_quantiles": {"p025": q025, "p16": q16, "p50": q50, "p84": q84, "p975": q975},
            "btjd_median": q50 - 2457000.0,
            "period_d_median": plan["period"][2],
            "k2_depth_ppm_mean": 1002.4495177716442,
            "k2_depth_ppm_sd": 105.5491003627457,
            "teff_k": 3500.0,
            "teff_err_k": 80.0,
            "spoc_crowdsap": 0.85082281,
            "spoc_flfrcsap": 0.65880364,
        },
        "approved_data": {
            "sector": 72,
            "product_primary": "SPOC 120-s Target Pixel File (_tp.fits) via public STScI/MAST S3",
            "product_fallback": "9x9 TESSCut/S3 calibrated FFI cutout for same TIC in S72 only",
            "approved_tics": [175264879, 203214081, 197221381, 184914317, 307809773, 330621494],
            "controls": [
                {"name": c[0], "tic": c[1], "period_d": c[2], "epoch_bjd": c[3], "duration_h": c[4]}
                for c in plan["controls"]
            ],
            "max_network_gb": 1.2,
            "max_retained_mb": 140.0,
            "min_free_disk_gib": 12.5,
            "max_rss_gib": 0.9,
        },
        "blinding_and_splits": {
            "blinded_target_tic": 175264879,
            "blinded_window_btjd": [round(q50 - 2457000.0 - 0.35, 6), round(q50 - 2457000.0 + 0.35, 6)],
            "blinded_half_width_d": 0.35,
            "fit_wing_d": 0.28,
            "in_transit_core_d": 0.10,
            "target_clean_cal_btjd": [3262.60, 3272.70],
            "target_clean_holdout_btjd": [3275.80, 3285.50],
            "target_stray_non_event_btjd": [3274.20, 3275.80],
            "target_phase05_btjd": round(q50 - 2457000.0 + 0.5 * plan["period"][2], 6),
            "control_stray_positive_events": [
                {"name": "G 9-40 b", "tic": 203214081, "cycle": 132, "btjd": 3261.7985824},
                {"name": "K2-264 b", "tic": 184914317, "cycle": 372, "btjd": 3275.072514},
            ],
            "control_known_transit_mask_half_width_d": 0.08,
        },
        "masks_and_eligibility": {
            "allowed_quality_mask": "(QUALITY & ~4096) == 0",
            "min_window_samples": 60,
            "min_left_wing_samples": 25,
            "min_right_wing_samples": 25,
            "min_template_coverage": 0.55,
            "min_projected_coverage": 0.10,
            "wing_sigma_clip_mad": 5.0,
            "wing_sigma_clip_iters": 3,
            "in_transit_clipping": False,
            "min_sky_pixels": 15,
            "sky_star_clip_mad": 3.0,
            "sky_star_clip_iters": 3,
            "apertures": ["A_spoc", "A_core_4pix", "A_psf"],
        },
        "candidate_models": [
            "M0_spoc",
            "M1_const",
            "M2_plane",
            "M2_plane_quad",
            "M3_quad2d",
            "M3_quad2d_quad",
            "M4_plane_bkgreg",
            "M5_psf_plane_quad",
        ],
        "injection_design": {
            "rng_seed": 211904757,
            "psf_matched_grid_ppm": [-20000, -15000, -10000, -5000, -2500, -1000, 1000, 2500, 5000, 10000, 15000, 20000],
            "uniform_flux_grid_ppm": [-10000, -5000, -2500, 2500, 5000, 10000],
            "posterior_draws_symmetric": True,
            "n_posterior_shifts": 200,
        },
        "pass_criteria": {
            "max_injection_fractional_bias_ge5000ppm": 0.15,
            "max_dim_bright_recovery_asymmetry": 0.15,
            "max_abs_median_null_z": 0.35,
            "max_blank_control_abs_z": 3.0,
            "known_clean_control_depth_tol": 0.15,
            "require_stage2_lock_before_unblinding": True,
        },
    }

    proto_bytes = (json.dumps(protocol_obj, indent=2, allow_nan=False) + "\n").encode("utf-8")
    write_immutable(PROTO_JSON, proto_bytes)
    # Also make PROTOCOL_STAGE1.md immutable (read-only)
    os.chmod(PROTO_MD, stat.S_IRUSR | stat.S_IRGRP | stat.S_IROTH)

    lock_receipt = {
        "stage": "STAGE_1_PRE_DATA_FETCH_LOCK",
        "utc": utc_now(),
        "free_disk_gib_at_lock": round(check_disk_min_gib(12.5), 4),
        "new_data_files_present": 0,
        "files": {
            "PROTOCOL_STAGE1.md": {
                "sha256": sha256_file(PROTO_MD),
                "bytes": PROTO_MD.stat().st_size,
            },
            "protocol_stage1.json": {
                "sha256": sha256_file(PROTO_JSON),
                "bytes": PROTO_JSON.stat().st_size,
            },
            "../astra-exoplanets/habitable-zone/reports/epic211904757/external/prediction.json": {
                "sha256": plan_sha,
                "bytes": PLAN_PATH.stat().st_size,
            },
        },
    }
    lock_bytes = (json.dumps(lock_receipt, indent=2, allow_nan=False) + "\n").encode("utf-8")
    write_immutable(LOCK_PATH, lock_bytes)
    print(json.dumps(lock_receipt, indent=2))


if __name__ == "__main__":
    main()
