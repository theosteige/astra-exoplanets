#!/usr/bin/env python3
"""
Step 07: Generate SHA256-signed UTC Frozen Predictions Lock (SEAL 2) BEFORE opening ANY Epoch 2 data!
Enforces:
  1) Seal 1 SHA-256 verification.
  2) Asserts ZERO Epoch 2 files exist on disk prior to Seal 2 creation.
  3) Strictly separates:
       - PRIMARY_HZ_PROMOTION (candidates passing ALL Seal 1 promotion thresholds -> 0!)
       - TRACK_A_POSITIVE_CONTROL (exact Ep1-derived ephemerides of known planets for blind Ep2 test)
       - TRACK_B_EXPLORATORY_SUBTHRESHOLD_HZ (top 5 cleanest sub-threshold <=10 Me HZ signals locked
         prior to Ep2 opening to test blindly without HARKing)
No personal paths in any output.
"""
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
PROTO_DIR = ROOT / "protocol"
RES_DIR = ROOT / "results"


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_seal1():
    lock_p = PROTO_DIR / "protocol_and_split_lock.json"
    sha_p = PROTO_DIR / "protocol_and_split_lock.sha256"
    expected = sha_p.read_text().strip().split()[0]
    actual = hashlib.sha256(lock_p.read_bytes()).hexdigest()
    assert expected == actual, "Seal 1 SHA-256 mismatch!"
    return json.loads(lock_p.read_bytes()), actual


def main():
    seal2_p = PROTO_DIR / "frozen_predictions_ep1.json"
    seal2_sha = PROTO_DIR / "frozen_predictions_ep1.sha256"
    if seal2_p.exists():
        raise FileExistsError("Seal 2 already exists! Never overwrite frozen predictions.")

    lock, seal1_sha = verify_seal1()

    # Assert ZERO Epoch 2 data files exist anywhere before Seal 2!
    ep2_dir = ROOT / "data/ep2"
    ep2_files = [p for p in ep2_dir.rglob("*") if p.is_file()] if ep2_dir.exists() else []
    assert len(ep2_files) == 0, f"CRITICAL: Ep2 files exist before Seal 2: {ep2_files}"

    pos_df = pd.read_csv(RES_DIR / "ep1_positive_controls_nzp.csv")
    cand_df = pd.read_csv(RES_DIR / "ep1_hz_candidates_nzp.csv")
    l2_vet_p = RES_DIR / "ep1_l2_fits_activity_vetting.csv"

    # Track A: Positive control blind predictions (all known planets with Ep1 dlnL_white >= 1.5, incl. GJ 251 b & c!)
    track_a = []
    for _, r in pos_df[pos_df["dlnl_white_nzp"] >= 1.5].iterrows():
        other_p = [float(x) for x in str(r["other_known_periods"]).split(",") if x and x != "nan"]
        track_a.append({
            "track": "TRACK_A_POSITIVE_CONTROL",
            "cluster_id": int(r["cluster_id"]),
            "best_name": str(r["best_name"]),
            "label": str(r["planet"]),
            "in_hz": bool(r["in_hz"]),
            "T_ref_bjd": 2460000.0,
            "P_pred": float(r["P_nea_d"]),
            "se_P": max(float(r["se_P_est"]), 0.001 * float(r["P_nea_d"])),
            "a_cos": float(r["a_cos"]),
            "b_sin": float(r["b_sin"]),
            "K_pred": float(r["K_ep1_nzp"]),
            "se_K_ep1": float(r["se_K_nzp"]),
            "ep1_dlnl_white": float(r["dlnl_white_nzp"]),
            "ep1_dlnl_gp": float(r["dlnl_gp_nzp"]),
            "other_known_periods": other_p,
        })

    # Track B: Top 5 cleanest sub-threshold <=10 M_earth HZ signals (none passed ALL Seal 1 promotion thresholds!)
    exploratory_specs = [
        (883, "HD 193202", 90.2221, "dlnL_white=9.38 passes, dlnL_gp=4.36 below 5.0; broad peak at 41.4d suggests Prot/harmonic"),
        (177, "G 175-34",  36.8439, "dlnL_gp=6.59 passes, dlnL_white=6.81 below 8.0 and W_cand=0.463 above 0.35"),
        (764, "HD 156985", 161.8831, "dlnL_gp=5.26 passes, dlnL_white=6.57 below 8.0"),
        (612, "HD 116442", 311.8278, "dlnL_gp=6.13 passes, dlnL_white=7.53 below 8.0; K_ratio_sum_mod=1.52 and p_sin_nzp=0.00075"),
        (64,  "HD  10436", 91.0747, "dlnL_gp=5.01 passes, dlnL_white=4.63 below 8.0; broad peak at 21.8d"),
    ]
    track_b = []
    for cid, nm, p_approx, fail_note in exploratory_specs:
        sub = cand_df[(cand_df["cluster_id"] == cid) & (np.abs(cand_df["P_cand_d"] - p_approx) < 2.0)].sort_values("dlnl_white", ascending=False)
        assert len(sub) > 0, f"Missing Ep1 candidate row for {nm} at {p_approx}"
        r = sub.iloc[0]
        track_b.append({
            "track": "TRACK_B_EXPLORATORY_SUBTHRESHOLD_HZ",
            "cluster_id": int(cid),
            "best_name": nm,
            "label": f"{nm}_HZ_{r['P_cand_d']:.2f}d",
            "in_cons_hz": bool(r["in_cons_hz"]),
            "M_sini_Me": float(r["M_sini_Me"]),
            "T_ref_bjd": 2460000.0,
            "P_pred": float(r["P_cand_d"]),
            "se_P": float(r["se_P_est"]),
            "a_cos": float(r["a_cos"]),
            "b_sin": float(r["b_sin"]),
            "K_pred": float(r["K_white_ms"]),
            "se_K_ep1": float(r["se_K_white"]),
            "ep1_dlnl_white": float(r["dlnl_white"]),
            "ep1_dlnl_gp": float(r["dlnl_gp"]),
            "seal1_promotion_status": "NOT_PROMOTED_SUBTHRESHOLD",
            "seal1_caveat": fail_note,
            "other_known_periods": [],
        })

    seal2_obj = {
        "protocol_version": "rv_neid_v1.0",
        "seal_stage": "SEAL_2_FROZEN_EP1_PREDICTIONS_PRE_HOLDOUT",
        "frozen_utc": utc_now(),
        "seal1_sha256": seal1_sha,
        "ep2_files_opened_at_freeze": 0,
        "ep1_artifact_hashes": {
            "ep1_star_summary.csv": sha256_file(RES_DIR / "ep1_star_summary.csv"),
            "ep1_star_summary_nzp.csv": sha256_file(RES_DIR / "ep1_star_summary_nzp.csv"),
            "ep1_positive_controls_nzp.csv": sha256_file(RES_DIR / "ep1_positive_controls_nzp.csv"),
            "ep1_hz_candidates_nzp.csv": sha256_file(RES_DIR / "ep1_hz_candidates_nzp.csv"),
            "ep1_nzp_reference_bank.csv": sha256_file(RES_DIR / "ep1_nzp_reference_bank.csv"),
            "ep1_l2_fits_activity_vetting.csv": sha256_file(l2_vet_p) if l2_vet_p.exists() else None,
        },
        "model_refinement_from_ep1_diagnostics": {
            "finding": "Public NEID DRP v1.5.2/v1.5.3 CCFRVMOD exhibits an archive-wide ~1.5-2.5 m/s instrumental zero-point drift and step across the June 2022 Contreras Fire (MJD ~59800) and late-2023/mid-2024 epochs, plus a ~0.5-1.0 m/s BERV/chromatic annual systematic on several solar-type stars.",
            "correction": "Strictly Leave-One-Star-Out (LOSO) common-mode NZP (20d Gaussian kernel weighted median across quiet non-target reference stars, never crossing MJD 59800) + pre/post-fire era offset. Epoch 2 blind tests will be reported BOTH raw AND LOSO-NZP corrected.",
        },
        "primary_hz_promotions_count": 0,
        "primary_hz_promotions": [],
        "track_a_positive_controls": track_a,
        "track_b_exploratory_subthreshold_hz": track_b,
    }

    raw_json = json.dumps(seal2_obj, indent=2, sort_keys=True) + "\n"
    seal2_p.write_text(raw_json)
    digest = hashlib.sha256(raw_json.encode("utf-8")).hexdigest()
    seal2_sha.write_text(f"{digest}  frozen_predictions_ep1.json\n")
    print(f"=== SEAL 2 FROZEN SUCCESSFULLY ===", flush=True)
    print(f"UTC:    {seal2_obj['frozen_utc']}", flush=True)
    print(f"SHA256: {digest}", flush=True)
    print(f"Primary HZ promotions: 0 | Track A positive controls: {len(track_a)} | Track B exploratory HZ checks: {len(track_b)}", flush=True)


if __name__ == "__main__":
    main()
