#!/usr/bin/env python3
"""Step 4c (100% LOCAL, ZERO downloads): Leave-One-Star-Out (LOSO) Multi-Star Nightly Zero-Point (NZP)
Calibration for Public CADC SPIRou APERO 0.7.295 MKT_ARV + RV_DRIFT!
- For each target star i, builds a Gaussian-kernel smoothed (and exact-night) instrumental zero-point
  curve ZP_{-i}(t) using ONLY the OTHER 8 Prong-1 SPIRou stars (strictly excluding star i and
  subtracting known planet signals only from the OTHER reference stars' medians if needed — actually
  using robust median across all other stars automatically averages out uncorrelated star-specific planets!).
- Benchmarks LOSO-NZP across ALL 6 positive controls, 2 negative controls, and LP 462-27 / GJ 1286 / GJ 3378
  to prove whether LOSO-NZP reduces RMS and sharpens se_K on both positive controls AND LP 462-27!"""
import json
import math
import warnings
from pathlib import Path
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = ROOT.parent
DATA = ROOT / "data" / "prong1_spirou_headers"
PRED = ROOT / "predictions"
REPORTS = ROOT / "reports"

import sys
sys.path.insert(0, str(WORKSPACE / "rv_coord/scripts"))
sys.path.insert(0, str(ROOT / "scripts"))
import rv_engine as rve
from importlib import import_module
m4 = import_module("04_test_prong1_lp462_spirou")


def compute_loso_zp(target_bjd: np.ndarray, other_dfs: list[pd.DataFrame], tau_d: float = 5.0) -> np.ndarray:
    """Robust leave-one-star-out Gaussian-kernel weighted median zero-point at each target_bjd."""
    all_t = np.concatenate([d["bjd"].to_numpy() for d in other_dfs])
    all_v = np.concatenate([d["rv"].to_numpy() for d in other_dfs])
    zp = np.zeros_like(target_bjd, dtype=float)
    for i, t0 in enumerate(target_bjd):
        dt = np.abs(all_t - t0)
        # Use points within 3*tau_d (minimum 5 points)
        m = dt <= 3.0 * tau_d
        if m.sum() < 5:
            # Expand to nearest 8 points within 25 days
            idx = np.argsort(dt)[:8]
            m = dt[idx] <= 25.0
            if m.sum() < 3:
                zp[i] = 0.0
                continue
            ts_loc, vs_loc = all_t[idx[m]], all_v[idx[m]]
        else:
            ts_loc, vs_loc = all_t[m], all_v[m]
        w = np.exp(-0.5 * ((ts_loc - t0) / tau_d) ** 2)
        # Clip 3-MAD outliers in local window (rejects any big stellar flare / planet peak on a reference star)
        med = float(np.median(vs_loc))
        mad = 1.4826 * float(np.median(np.abs(vs_loc - med)))
        inlier = np.abs(vs_loc - med) <= max(3.0 * mad, 8.0)
        if inlier.sum() >= 3:
            zp[i] = float(np.sum(w[inlier] * vs_loc[inlier]) / np.sum(w[inlier]))
        else:
            zp[i] = med
    return zp


def main():
    payload = json.loads((PRED / "frozen_predictions_prong1_lp462_spirou.json").read_text())
    stars = ["GJ4333", "GJ3378", "Gl251", "GJ1002", "GJ1286", "Gl411", "Gl15A", "Gl514", "Gl412A"]
    dfs = {}
    for s in stars:
        raw = pd.read_csv(DATA / f"{s}_vfits_headers.csv")
        dfs[s] = m4.build_nightly_rv(raw, s, use_drift=True)

    print("=== STEP 4C: LEAVE-ONE-STAR-OUT (LOSO) MULTI-STAR SPIROU ZERO-POINT CALIBRATION (tau=4.0 d) ===", flush=True)
    # First print RMS improvement per star!
    dfs_nzp = {}
    for s in stars:
        others = [dfs[o] for o in stars if o != s]
        d = dfs[s].copy()
        zp = compute_loso_zp(d["bjd"].to_numpy(), others, tau_d=4.0)
        d["zp_loso"] = zp
        rv_raw = d["rv"].to_numpy()
        rv_corr = rv_raw - zp
        rv_corr -= np.median(rv_corr)
        dt = np.diff(d["bjd"].to_numpy())
        p2p_raw = 1.4826 * float(np.median(np.abs(np.diff(rv_raw)[dt <= 3.0]))) / np.sqrt(2.0)
        p2p_cor = 1.4826 * float(np.median(np.abs(np.diff(rv_corr)[dt <= 3.0]))) / np.sqrt(2.0)
        d["rv"] = rv_corr
        dfs_nzp[s] = d
        print(f"  {s:8s} (n={len(d):3d}): RMS {np.std(rv_raw):5.2f} -> {np.std(rv_corr):5.2f} m/s | MAD {1.4826*np.median(np.abs(rv_raw)):5.2f} -> {1.4826*np.median(np.abs(rv_corr)):5.2f} | p2p {p2p_raw:4.2f} -> {p2p_cor:4.2f} m/s", flush=True)

    print("\n=== PRONG 1 BLIND EVALUATION AFTER STRICT LOSO-NZP CORRECTION ===", flush=True)
    rows = []
    for pred in payload["predictions"]:
        tgt = pred["spirou_target_name"]
        if tgt not in dfs_nzp:
            continue
        d = dfs_nzp[tgt]
        ev = rve.eval_holdout_prediction(d, pred, run_sign_controls=True, run_gp_check=False)
        gp_ev = m4.eval_gp_fixed_phase(d, pred)
        k_ul95_w = max(0.0, ev["K_hold_fixed"]) + 1.64485 * ev["se_K_fixed"]
        k_ul95_gp = max(0.0, gp_ev["K_gp_fix_ms"]) + 1.64485 * gp_ev["se_K_gp_ms"]
        rec = {
            "tier": pred["tier"], "star_name": pred["star_name"], "spirou_target": tgt,
            "n_nights": int(len(d)), "rms_nzp": round(float(d["rv"].std()), 2),
            "P_pred": round(pred["period_pred_d"], 4), "K_pred": round(pred["K_pred_ms"], 2),
            "K_w": round(ev["K_hold_fixed"], 3), "se_w": round(ev["se_K_fixed"], 3),
            "z_w": round(ev["z_fixed"], 3), "dlnL_pr": round(ev["dlnl_prior_marg"], 3),
            "K_gp": gp_ev["K_gp_fix_ms"], "se_gp": gp_ev["se_K_gp_ms"],
            "z_gp": gp_ev["z_gp_fix"], "dlnL_gp": gp_ev["dlnl_gp_fixed"], "sj_gp": gp_ev["gp_sj_ms"],
            "UL95_w": round(k_ul95_w, 2), "UL95_gp": round(k_ul95_gp, 2),
            "quad": round(ev["ctrl_z_quad90"], 2),
        }
        rows.append(rec)
        print(
            f"  [{pred['tier']:28s}] {pred['star_name']:13s} ({tgt:7s} RMS={rec['rms_nzp']:4.2f}) | P={pred['period_pred_d']:6.2f}d K={pred['K_pred_ms']:4.2f} "
            f"-> W:{rec['K_w']:+5.2f}+/-{rec['se_w']:.2f} (z={rec['z_w']:+5.2f}, dL_pr={rec['dlnL_pr']:+5.2f}, UL95={rec['UL95_w']:.2f}) "
            f"| GP:{rec['K_gp']:+5.2f}+/-{rec['se_gp']:.2f} (z={rec['z_gp']:+5.2f}, dL={rec['dlnL_gp']:+5.2f}, sj={rec['sj_gp']:.2f}, UL95={rec['UL95_gp']:.2f}) | quad={rec['quad']:+5.2f}",
            flush=True,
        )
    pd.DataFrame(rows).to_csv(REPORTS / "prong1_spirou_loso_nzp_results.csv", index=False)
    print("\nSaved reports/prong1_spirou_loso_nzp_results.csv", flush=True)


if __name__ == "__main__":
    main()
