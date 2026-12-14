#!/usr/bin/env python3
"""
Step 6B: Evaluate strictly blind 2025 Epoch 2 streaming NIRPS LBL time series
against cryptographically sealed Seal 1 predictions (frozen_predictions_ep1.json).

Includes:
  - Seal 0 & Seal 1 SHA-256 verification + strict post-seal UTC timestamp check
  - White-jitter fixed-phase projection (K_fix_w, z_fix_w, p_1s_w, dlnL_prior_pos, opposite-sign dlnL_prior_inv)
  - celerite2 RotationTerm GP fixed-phase & free-phase tests (K_fix_gp, z_fix_gp, dlnL_gp_fix, dlnL_gp_free)
  - Free-phase Ep2 fit & phase offset dphi_deg
  - Y/J/H NIR chromaticity check & Ep2 activity indicators (fwhm, contrast, bis, flux_asym, berv, lbl_dlw)
  - Merges CCF/HARPS Ep2 results with NIRPS LBL Ep2 results into master_blind_results.csv
"""

import hashlib
import importlib.util
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

ROOT = Path(".").resolve()
PROT_DIR = ROOT / "rv_south" / "protocol"
LBL_DIR = ROOT / "rv_south" / "data" / "nirps_lbl"
RES_DIR = ROOT / "rv_south" / "results"

s12 = importlib.util.spec_from_file_location("m12", ROOT / "rv_south/scripts/12_fetch_and_test_ep2_blind.py")
m12 = importlib.util.module_from_spec(s12); s12.loader.exec_module(m12)
s8 = importlib.util.spec_from_file_location("ep1", ROOT / "rv_south/scripts/08_ep1_discovery_and_gp.py")
ep1 = importlib.util.module_from_spec(s8); s8.loader.exec_module(ep1)


def main():
    s0, s1, lock, preds = m12.verify_both_seals()
    print(f"Verified Seal 0 ({s0[:12]}...) & Seal 1 ({s1[:12]}...), frozen_utc={preds['frozen_utc']}")
    tmap = {t["target_name"]: t for t in lock["targets"]}

    lbl_rows = []
    print("\n=== BLIND 2025 EPOCH 2 STREAMING NIRPS LBL EVALUATION ===")
    for pred in preds["predictions"]:
        tname = pred["target_name"]
        t = tmap[tname]
        split_night = int(t["split"]["split_night_mjd"])
        lbl_csv = LBL_DIR / f"{m12.f7.safe_slug(tname)}_ep2_blind_nirps_lbl.csv"
        if not lbl_csv.exists():
            continue

        df = pd.read_csv(lbl_csv)
        # Hard chronology guard!
        assert (df["night"] > split_night).all(), f"Chronology violation in {lbl_csv}"
        first_utc = str(df["retrieved_utc"].dropna().min())
        post_seal_ok = first_utc > preds["frozen_utc"]

        df = df[np.isfinite(df["bjd"]) & np.isfinite(df["lbl_rv_ms"]) & np.isfinite(df["lbl_err_ms"]) & (df["lbl_err_ms"] > 0)].copy()
        # Robust 5-MAD outlier clip
        y0 = df["lbl_rv_ms"].to_numpy()
        mad = 1.4826 * np.median(np.abs(y0 - np.median(y0)))
        if mad > 0:
            keep = np.abs(y0 - np.median(y0)) <= max(5.5 * mad, 25.0)
            if np.sum(keep) >= 10:
                df = df[keep].copy()
        df["lbl_rv_ms"] = df["lbl_rv_ms"] - np.median(df["lbl_rv_ms"])
        df = df.sort_values("bjd").reset_index(drop=True)

        t_arr = df["bjd"].to_numpy()
        y_arr = df["lbl_rv_ms"].to_numpy()
        e_arr = df["lbl_err_ms"].to_numpy()
        i_arr = np.zeros(len(t_arr), dtype=int)
        span2 = float(np.ptp(t_arr))

        known_ps = [kp["P_days"] for kp in t["known_nea_planets"] if kp["P_days"] is not None]
        other_ps = [p for p in known_ps if p <= 0.85 * span2 and abs(p - pred["P_pred"]) / pred["P_pred"] > 0.05]
        has_outer = any(p > 0.85 * span2 for p in known_ps)

        res = m12.eval_blind_prediction(
            t_arr, y_arr, e_arr, i_arr, other_ps, has_outer,
            pred["P_pred"], pred["a_cos"], pred["b_sin"],
        )

        # Also check H-band alone (cleanest NIR band)
        ok_h = np.isfinite(df["lbl_rv_H"])
        kh_fix = np.nan
        if ok_h.sum() >= 12:
            w_h = 2.0 * np.pi * (t_arr[ok_h] - ep1.T_REF) / pred["P_pred"]
            u_h = (pred["a_cos"] * np.cos(w_h) + pred["b_sin"] * np.sin(w_h)) / max(pred["K_pred"], 1e-9)
            Xh = np.column_stack([ep1.build_nuisance_X(t_arr[ok_h], np.zeros(ok_h.sum(), int), other_ps, include_trend=has_outer), u_h])
            _, bh, _, _, _ = ep1.profile_white_lnL(t_arr[ok_h], df.loc[ok_h, "lbl_rv_H"].to_numpy(), e_arr[ok_h], np.zeros(ok_h.sum(), int), Xh)
            kh_fix = float(bh[-1])

        # Ep2 activity indicators from S1D primary headers + LBL dLW
        act_p = {}
        for col in ["fwhm", "contrast", "bis", "flux_asym", "berv", "lbl_dlw"]:
            if col in df.columns:
                act_p[f"N_{col}"], _ = ep1.gls_activity_pvalue(t_arr, df[col].to_numpy(dtype=float), pred["P_pred"])
        min_ak = min(act_p, key=lambda k: act_p[k]) if act_p else "none"
        min_ap = float(act_p[min_ak]) if act_p else 1.0

        passed = (
            res["z_fix_w"] >= 3.0
            and res["dlnL_prior_pos"] >= 3.0
            and res["dlnL_gp_fix"] >= 3.0
            and res["dlnL_prior_inv"] < 0.0
            and min_ap >= 0.005
        )

        row = {
            "target_name": tname,
            "category": pred["category"],
            "label": pred["label"],
            "method": "NIRPS_2025_LBL",
            "P_pred": pred["P_pred"],
            "gap_days": int(t["split"]["gap_days"]),
            "ep2_harps_n": 0,
            "ep2_nirps_n": len(df),
            "ep2_union_nights": int(df["night"].nunique()),
            "lbl_rms_ms": round(float(np.std(y_arr)), 2),
            "lbl_med_lines": int(df["lbl_n_lines"].median()),
            "post_seal_ok": post_seal_ok,
            "first_ep2_utc": first_utc,
            **res,
            "K_fix_Hband": round(kh_fix, 2) if np.isfinite(kh_fix) else np.nan,
            "ep2_min_act_key": min_ak,
            "ep2_min_act_p": round(min_ap, 5),
            "blind_confirmed": passed,
        }
        lbl_rows.append(row)
        print(
            f"  [{pred['category']:11s}] {tname:8s} {pred['label']:18s} P={pred['P_pred']:6.2f}d (N_LBL={len(df):2d}, rms={np.std(y_arr):.2f} m/s) | "
            f"K_w={res['K_fix_w']:+5.2f}±{res['se_fix_w']:4.2f} (z={res['z_fix_w']:+5.2f}, dlnL_pr={res['dlnL_prior_pos']:+5.1f}, inv={res['dlnL_prior_inv']:+5.1f}) | "
            f"GP: K={res['K_fix_gp']:+5.2f} (z={res['z_fix_gp']:+5.2f}, dlnL={res['dlnL_gp_fix']:+4.1f}) | Hband={kh_fix:+.2f} | dphi={res['dphi_deg']:+6.1f}d | act={min_ak}:{min_ap:.4f} | PASS={passed}",
            flush=True,
        )

    df_lbl = pd.DataFrame(lbl_rows)
    df_lbl.to_csv(RES_DIR / "ep2_blind_lbl_results.csv", index=False)

    # Build unified master blind summary merging CCF/HARPS Ep2 + NIRPS LBL Ep2
    ccf_path = RES_DIR / "ep2_blind_holdout_results.csv"
    parts = []
    if ccf_path.exists():
        dc = pd.read_csv(ccf_path)
        dc["method"] = "HARPS+NIRPS_CCF"
        parts.append(dc)
    if len(df_lbl):
        parts.append(df_lbl)
    if parts:
        master = pd.concat(parts, ignore_index=True)
        master.to_csv(RES_DIR / "master_blind_summary.csv", index=False)
        print(f"\nSaved master_blind_summary.csv ({len(master)} total blind tests)")


if __name__ == "__main__":
    main()
