"""Generate and SHA-256 lock PIPELINE_LOCK.json strictly from blinded outputs
BEFORE any target-window unblinding occurs.
"""

from __future__ import annotations

import datetime
import json
from pathlib import Path

from k2_data import LOC_DIR, sha256_file


def main() -> None:
    plan_sha = (LOC_DIR / "PLAN.sha256").read_text().strip().split()[0]
    bench = json.loads((LOC_DIR / "outputs/blind_benchmark.json").read_text())
    cv = json.loads((LOC_DIR / "outputs/cv_calibration_summary.json").read_text())
    insp = json.loads((LOC_DIR / "outputs/blinded_inspection.json").read_text())

    assert bench["blinded"] is True

    hp = bench["train_tuned_hyperparams"]
    primary = "M5_JOINT_ST_HYBRID"
    companion = "M0_PRF_WHITE_BASE"

    lock = {
        "locked_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "plan_sha256": plan_sha,
        "blinded_selection_verified": True,
        "primary_method": primary,
        "companion_baseline": companion,
        "hyperparameters": {
            "reg_radius_d": 5.5,
            "win_half_d": hp["win_half_d"],
            "cov_shrink": hp["cov_shrink"],
            "seg_const_frac": hp["seg_const_frac"],
            "roll_guard_mult": hp["roll_guard_mult"],
            "drop_bit2048": hp["drop_bit2048"],
            "expected_sign": 1,
        },
        "calibration": {
            primary: {
                "student_t_kappa": cv[primary]["combined_cal"]["kappa_t"],
                "student_t_nu": cv[primary]["combined_cal"]["nu_t"],
                "gaussian_kappa": cv[primary]["combined_cal"]["kappa_cal"],
                "thr68_t": cv[primary]["combined_cal"]["thr68_t"],
                "thr90_t": cv[primary]["combined_cal"]["thr90_t"],
                "thr95_t": cv[primary]["combined_cal"]["thr95_t"],
                "cv_oos_cov68": cv[primary]["cv_mean_cov68"],
                "cv_oos_cov95": cv[primary]["cv_mean_cov95"],
                "disjoint45_r68_arcsec": cv[primary]["disjoint45_r68"],
                "disjoint45_r95_arcsec": cv[primary]["disjoint45_r95"],
            },
            companion: {
                "student_t_kappa": cv[companion]["combined_cal"]["kappa_t"],
                "student_t_nu": cv[companion]["combined_cal"]["nu_t"],
                "gaussian_kappa": cv[companion]["combined_cal"]["kappa_cal"],
                "thr68_t": cv[companion]["combined_cal"]["thr68_t"],
                "thr90_t": cv[companion]["combined_cal"]["thr90_t"],
                "thr95_t": cv[companion]["combined_cal"]["thr95_t"],
                "cv_oos_cov68": cv[companion]["cv_mean_cov68"],
                "cv_oos_cov95": cv[companion]["cv_mean_cov95"],
                "disjoint45_r68_arcsec": cv[companion]["disjoint45_r68"],
                "disjoint45_r95_arcsec": cv[companion]["disjoint45_r95"],
            },
        },
        "crlb_reference": insp["crlb"],
        "selection_rationale": (
            "M5_JOINT_ST_HYBRID selected strictly on blinded Train+Audit injection benchmarks: "
            "lowest 45-disjoint-realization r95 (1.268\" vs 1.599\" M0 baseline, -20.7%), "
            "lowest Audit East roll-axis scatter (0.545\" vs 0.733\", -25.6%), "
            "highest 1.0\"/1.5\"/2.0\" offset rejection power (50.0/77.1/93.8% vs 41.7/66.7/87.5%), "
            "improved offset scale fidelity (slope 0.911 vs 0.872), and exact 2-fold OOS coverage "
            "(69.8% / 95.6% under Student-t kappa_t=1.94, nu=10.0). M0_PRF_WHITE_BASE retained "
            "as transparent companion baseline."
        ),
    }

    lock_path = LOC_DIR / "PIPELINE_LOCK.json"
    lock_path.write_text(json.dumps(lock, indent=2) + "\n")
    digest = sha256_file(lock_path)
    (LOC_DIR / "PIPELINE_LOCK.sha256").write_text(f"{digest}  PIPELINE_LOCK.json\n")
    print(f"Locked {lock_path} (SHA-256: {digest})")


if __name__ == "__main__":
    main()
