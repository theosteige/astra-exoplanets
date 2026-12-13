#!/usr/bin/env python3
"""Verify all 6 cryptographic SHA-256 seals in rv_coord/predictions/ and compile
rv_coord/reports/master_blind_summary.csv across all prongs (A, B, C, D, F, G)."""
import hashlib
import json
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
PRED = ROOT / "predictions"
REPORTS = ROOT / "reports"


def main():
    seals = [
        ("A", "frozen_predictions_prongA.json", "seal_prongA.json", "prongA_blind_holdout_results.csv"),
        ("B", "frozen_predictions_prongB.json", "seal_prongB.json", "prongB_blind_holdout_results.csv"),
        ("C", "frozen_predictions_prongC.json", "seal_prongC.json", "prongC_blind_holdout_results.csv"),
        ("D", "frozen_predictions_prongD.json", "seal_prongD.json", "prongD_blind_holdout_results.csv"),
        ("F", "frozen_predictions_prongF.json", "seal_prongF.json", "prongF_blind_holdout_results.csv"),
        ("G", "frozen_predictions_prongG.json", "seal_prongG.json", "prongG_blind_holdout_results.csv"),
    ]
    print("=== CRYPTOGRAPHIC SHA-256 SEAL VERIFICATION ===")
    seal_rows = []
    all_tests = []
    for prong, pfn, sfn, rfn in seals:
        raw = (PRED / pfn).read_bytes()
        sha = hashlib.sha256(raw).hexdigest()
        s = json.loads((PRED / sfn).read_text())
        assert sha == s["sha256"], f"MISMATCH on Prong {prong}!"
        n_pred = s.get("n_predictions", len(json.loads(raw.decode("utf-8"))["predictions"]))
        print(f"  [OK] Prong {prong}: {sha} | frozen={s['frozen_utc']} | n_pred={n_pred}")
        seal_rows.append({"prong": prong, "file": pfn, "sha256": sha, "frozen_utc": s["frozen_utc"], "n_predictions": n_pred})
        df = pd.read_csv(REPORTS / rfn)
        df.insert(0, "prong", prong)
        # Normalize star column name
        for c in ("main_id", "star_id", "star_name", "Target", "SimbadName"):
            if c in df.columns:
                df["target"] = df[c]
                break
        if "holdout_set" not in df.columns:
            df["holdout_set"] = f"PRONG_{prong}_EP2"
        keep_cols = [c for c in [
            "prong", "tier", "target", "holdout_set", "P_pred", "K_pred", "msini_me", "dlnl_disc",
            "n_hold_nights", "dt_mean_yr", "K_hold_fixed", "se_K_fixed", "z_fixed", "p_fixed_1sided",
            "dlnl_prior_marg", "z_prior_best", "ctrl_z_signflip", "ctrl_z_quad90", "dlnl_fixed_gp"
        ] if c in df.columns]
        all_tests.append(df[keep_cols])

    master = pd.concat(all_tests, ignore_index=True)
    master.to_csv(REPORTS / "master_blind_summary.csv", index=False)
    pd.DataFrame(seal_rows).to_csv(REPORTS / "seal_manifest.csv", index=False)

    print(f"\n=== SUMMARY ACROSS ALL 6 SEALED PRONGS ({len(master)} blind tests) ===")
    for tier_grp, mask in [
        ("Novel Primary/Secondary", master["tier"].str.contains("primary|secondary")),
        ("Negative Controls", master["tier"].str.contains("negative")),
        ("Positive Controls", master["tier"].str.contains("positive")),
    ]:
        sub = master[mask]
        n_pos_pr = int((sub["dlnl_prior_marg"] > 1.0).sum())
        n_z3 = int((sub["z_fixed"] >= 3.0).sum())
        n_zpb35 = int(((sub["dlnl_prior_marg"] > 1.0) & (sub["z_prior_best"] >= 3.5)).sum())
        print(f"  {tier_grp:25s}: n_tests={len(sub):2d} | z_fixed>=3: {n_z3:2d} | dlnL_pr>1 & z_pb>=3.5: {n_zpb35:2d}")
    print(f"Saved {REPORTS / 'master_blind_summary.csv'} and {REPORTS / 'seal_manifest.csv'}")


if __name__ == "__main__":
    main()
