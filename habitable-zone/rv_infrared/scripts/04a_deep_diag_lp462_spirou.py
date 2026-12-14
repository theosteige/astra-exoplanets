#!/usr/bin/env python3
"""Local-only deep diagnostic on GJ 4333 (LP 462-27) using already-retrieved post-seal
CADC SPIRou APERO 0.7.295 headers (181 nights, 772 exposures) + CARMENES DR1 (65 nights).
Computes:
1) Exact GP Hessian se_K and 95%/99% upper limits on K and M sin i at P = 23.4705 d & 25.1624 d
2) Full SPIRou white & GP-whitened periodograms + telemetry periodograms (CCF_FWHM, CCF_CONT, CCF_BIS, BERV, H2O)
3) Injection-recovery sensitivity test in GJ 4333 SPIRou RVs (proving detection power at K = 1.53 m/s!)
4) Post-hoc joint CARMENES + SPIRou GP check (strictly labeled post-hoc, separate from blind holdout)."""
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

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


def main():
    payload = json.loads((PRED / "frozen_predictions_prong1_lp462_spirou.json").read_text())
    pred23 = [p for p in payload["predictions"] if p["tier"] == "primary_lead"][0]
    pred25 = [p for p in payload["predictions"] if p["tier"] == "primary_alias_1yr_prot3"][0]

    raw = pd.read_csv(DATA / "GJ4333_vfits_headers.csv")
    d = m4.build_nightly_rv(raw, "GJ4333", use_drift=True)
    print(f"=== DEEP DIAGNOSTIC: GJ 4333 (LP 462-27) SPIRou APERO 0.7.295 (n={len(d)} nights, {int(d['n_exp'].sum())} exp) ===", flush=True)

    # 1. Exact white + GP fixed-phase evaluation & upper limits
    out = {"n_nights": int(len(d)), "n_exp": int(d["n_exp"].sum()), "span_d": float(d["bjd"].max() - d["bjd"].min()), "tests": {}}
    for tag, pred in [("23.4705d_primary", pred23), ("25.1624d_alias", pred25)]:
        ev = rve.eval_holdout_prediction(d, pred, run_sign_controls=True, run_gp_check=False)
        gp = m4.eval_gp_fixed_phase(d, pred)
        # 95% one-sided upper limit on K under white and GP
        k_ul95_w = max(0.0, ev["K_hold_fixed"]) + 1.64485 * ev["se_K_fixed"]
        k_ul95_gp = max(0.0, gp["K_gp_fix_ms"]) + 1.64485 * gp["se_K_gp_ms"]
        # Tension with predicted K_pred (accounting for discovery se_K_pred too!)
        sig_comb_w = math.hypot(ev["se_K_fixed"], pred["se_K_pred_ms"])
        sig_comb_gp = math.hypot(gp["se_K_gp_ms"], pred["se_K_pred_ms"])
        tension_w = (pred["K_pred_ms"] - ev["K_hold_fixed"]) / ev["se_K_fixed"]
        tension_gp = (pred["K_pred_ms"] - gp["K_gp_fix_ms"]) / gp["se_K_gp_ms"]
        tension_comb_gp = (pred["K_pred_ms"] - gp["K_gp_fix_ms"]) / sig_comb_gp
        m_ul95_gp = rve.rv_amp_to_mearth(k_ul95_gp, pred["period_pred_d"], pred["mass_msun"])
        rec = {
            "white": ev, "gp": gp,
            "K_ul95_white_ms": round(k_ul95_w, 3),
            "K_ul95_gp_ms": round(k_ul95_gp, 3),
            "msini_ul95_gp_me": round(m_ul95_gp, 2),
            "tension_vs_Kpred_white_sigma": round(tension_w, 2),
            "tension_vs_Kpred_gp_sigma": round(tension_gp, 2),
            "tension_combined_gp_sigma": round(tension_comb_gp, 2),
        }
        out["tests"][tag] = rec
        print(f"\n--- {tag} (P={pred['period_pred_d']:.4f} d, K_pred={pred['K_pred_ms']:.2f}+/-{pred['se_K_pred_ms']:.2f} m/s) ---", flush=True)
        print(f"  WHITE: K={ev['K_hold_fixed']:+.3f}+/-{ev['se_K_fixed']:.3f} m/s (z={ev['z_fixed']:+.2f}, p={ev['p_fixed_1sided']:.4f}, dlnL_pr={ev['dlnl_prior_marg']:+.2f}) | UL95={k_ul95_w:.2f} m/s", flush=True)
        print(f"  GP:    K={gp['K_gp_fix_ms']:+.3f}+/-{gp['se_K_gp_ms']:.3f} m/s (z={gp['z_gp_fix']:+.2f}, dlnL_gp={gp['dlnl_gp_fixed']:+.3f}, Prot_gp={gp['gp_prot_d']}d, sj={gp['gp_sj_ms']}m/s)", flush=True)
        print(f"  GP 95% UL: K < {k_ul95_gp:.2f} m/s (M sin i < {m_ul95_gp:.2f} M_earth) | Tension vs K_pred={pred['K_pred_ms']:.2f}: {tension_gp:.2f} sigma (holdout-only), {tension_comb_gp:.2f} sigma (combined)", flush=True)

    # 2. Full SPIRou periodogram (2-200 d) on RV (white & GP) and telemetry (CCF_FWHM, CCF_CONT, CCF_BIS, BERV, H2O)
    t_ref = float(pred23["t_ref_bjd"])
    t_rel = d["bjd"].to_numpy() - t_ref
    y = d["rv"].to_numpy()
    err = d["err"].to_numpy()
    X0 = rve.build_X0(d, t_ref, [])
    gp0 = rve.fit_gp_model(t_rel, y, err, X0, p_rot_hints=(30.0, 75.0, 150.0), maxiter=80)
    freqs = np.linspace(1.0 / 200.0, 1.0 / 2.0, 4000)
    gp_pg = rve.gp_whitened_periodogram(t_rel, y, err, X0, freqs, gp0["params"])
    per_grid = 1.0 / freqs
    top_idx = np.argsort(gp_pg["dlnl_gp"])[::-1]
    top_peaks = []
    for idx in top_idx:
        p = float(per_grid[idx])
        if all(abs(1.0/p - 1.0/tp["P_d"]) > 0.002 for tp in top_peaks):
            k_key = "K_gp" if "K_gp" in gp_pg else ("K" if "K" in gp_pg else None)
            top_peaks.append({"P_d": round(p, 3), "dlnl_gp": round(float(gp_pg["dlnl_gp"][idx]), 2), "K_gp": round(float(gp_pg[k_key][idx]), 2) if k_key else np.nan})
        if len(top_peaks) >= 8:
            break
    out["spirou_rv_gp_top_peaks"] = top_peaks
    print("\n--- Top 8 SPIRou GJ 4333 GP-whitened RV Periodogram Peaks (2-200 d) ---", flush=True)
    for tp in top_peaks:
        print(f"  P={tp['P_d']:7.3f} d | dlnL_GP={tp['dlnl_gp']:5.2f} | K_GP={tp['K_gp']:4.2f} m/s", flush=True)

    # Telemetry strongest peaks in [10, 150] d
    tel_peaks = {}
    pgrid_t = np.linspace(10.0, 150.0, 1401)
    print("\n--- SPIRou Telemetry Periodogram Peaks (10-150 d) ---", flush=True)
    for col in ("ccf_fwhm", "ccf_cont", "ccf_bis", "berv", "tlpeh2o", "rv_drift_kms"):
        sub = d.dropna(subset=[col])
        if len(sub) < 20 or sub[col].std() <= 0:
            continue
        ts = sub["bjd"].to_numpy() - t_ref
        vs = sub[col].to_numpy()
        Xt0 = np.column_stack([np.ones_like(ts), ts / 365.25])
        b0, _, _, _ = np.linalg.lstsq(Xt0, vs, rcond=None)
        rss0 = float(np.sum((vs - Xt0 @ b0)**2))
        bf, bp = 0.0, 0.0
        for pp in pgrid_t:
            om = 2.0 * np.pi / pp
            Xt1 = np.column_stack([Xt0, np.cos(om * ts), np.sin(om * ts)])
            b1, _, _, _ = np.linalg.lstsq(Xt1, vs, rcond=None)
            rss1 = float(np.sum((vs - Xt1 @ b1)**2))
            F = ((rss0 - rss1) / 2.0) / (rss1 / (len(sub) - 4))
            if F > bf:
                bf, bp = F, pp
        pv = float(stats.f.sf(bf, 2, len(sub) - 4))
        tel_peaks[col] = {"peak_P_d": round(bp, 2), "F": round(bf, 2), "p": float(f"{pv:.2e}")}
        print(f"  {col:14s}: peak P={bp:6.2f} d (F={bf:6.2f}, p={pv:.2e})", flush=True)
    out["telemetry_peaks"] = tel_peaks

    # 3. Injection-recovery calibration test at P = 23.4705 d, K = 1.53 m/s (plus K = 2.0, 2.5 m/s)
    print("\n--- Injection-Recovery Test in Actual GJ 4333 SPIRou RVs (P=23.4705 d) ---", flush=True)
    om = 2.0 * np.pi * float(pred23["freq_pred_dinv"])
    u = (pred23["A_pred"] * np.cos(om * t_rel) + pred23["B_pred"] * np.sin(om * t_rel)) / pred23["K_pred_ms"]
    inj = {}
    for k_inj in (1.53, 2.0, 2.5):
        d_inj = d.copy()
        d_inj["rv"] = d["rv"].to_numpy() + k_inj * u
        gp_i = m4.eval_gp_fixed_phase(d_inj, pred23)
        ev_i = rve.eval_holdout_prediction(d_inj, pred23, run_sign_controls=False, run_gp_check=False)
        inj[f"K_{k_inj}"] = {"K_w": round(ev_i["K_hold_fixed"], 2), "z_w": round(ev_i["z_fixed"], 2), "K_gp": gp_i["K_gp_fix_ms"], "se_gp": gp_i["se_K_gp_ms"], "z_gp": gp_i["z_gp_fix"], "dlnl_gp": gp_i["dlnl_gp_fixed"]}
        print(f"  Inject K={k_inj:.2f} m/s -> White: {ev_i['K_hold_fixed']:+.2f}+/-{ev_i['se_K_fixed']:.2f} (z={ev_i['z_fixed']:+.2f}) | GP: {gp_i['K_gp_fix_ms']:+.2f}+/-{gp_i['se_K_gp_ms']:.2f} (z={gp_i['z_gp_fix']:+.2f}, dlnL_GP={gp_i['dlnl_gp_fixed']:+.2f})", flush=True)
    out["injection_recovery"] = inj

    # 4. Post-hoc joint CARMENES + SPIRou GP check (strictly labeled post-hoc!)
    rv_c = pd.read_parquet(WORKSPACE / "rv_neon/data/carmenes_rvs.parquet")
    csub = rv_c[rv_c["object"] == "J23216+172"].dropna(subset=["bjd", "a_rv", "err_a_rv"]).sort_values("bjd")
    med = float(np.median(csub["a_rv"])); mad = 1.4826 * float(np.median(np.abs(csub["a_rv"] - med)))
    csub = csub[np.abs(csub["a_rv"] - med) <= max(5.0 * mad, 30.0)]
    csub["night"] = np.floor(csub["bjd"] - 2400000.0 + 0.5).astype(int)
    crows = []
    for ng, g in csub.groupby("night"):
        w = 1.0 / np.maximum(g["err_a_rv"].to_numpy(), 0.2)**2; ws = float(np.sum(w))
        crows.append({"bjd": float(np.sum(w*g["bjd"])/ws), "rv": float(np.sum(w*g["a_rv"])/ws), "err": float(1/np.sqrt(ws)), "group": "CARMENES"})
    dc = pd.DataFrame(crows)
    dc["rv"] -= dc["rv"].median()
    comb = pd.concat([dc[["bjd", "rv", "err", "group"]], d[["bjd", "rv", "err", "group"]]], ignore_index=True).sort_values("bjd").reset_index(drop=True)
    t_c = comb["bjd"].to_numpy() - t_ref
    Xc0 = rve.build_X0(comb, t_ref, [])
    gp_c0 = rve.fit_gp_model(t_c, comb["rv"].to_numpy(), comb["err"].to_numpy(), Xc0, p_rot_hints=(35.0, 70.0), maxiter=80)
    Xc1 = np.column_stack([Xc0, np.cos(om * t_c), np.sin(om * t_c)])
    gp_c1 = rve.fit_gp_model(t_c, comb["rv"].to_numpy(), comb["err"].to_numpy(), Xc1, p_rot_hints=(gp_c0["period_gp"], 70.0), maxiter=80)
    kc = float(np.hypot(gp_c1["beta"][-2], gp_c1["beta"][-1]))
    dlnl_c = float(gp_c1["ll"] - gp_c0["ll"])
    out["posthoc_joint_carmenes_spirou_gp"] = {
        "n_total": int(len(comb)), "dlnl_gp_joint": round(dlnl_c, 2), "K_gp_joint_ms": round(kc, 2), "Prot_gp_joint_d": round(float(gp_c0["period_gp"]), 2),
        "note": "Post-hoc joint diagnostic only (NOT blind); note SPIRou has higher white jitter than CARMENES VIS so CARMENES still dominates joint weight unless SPIRou LBL is used."
    }
    print(f"\n--- Post-hoc Joint CARMENES+SPIRou GP (n={len(comb)}) ---", flush=True)
    print(f"  dlnL_GP_joint={dlnl_c:.2f}, K_GP_joint={kc:.2f} m/s, Prot_GP={gp_c0['period_gp']:.2f} d (Note: CARMENES err~1.2 vs SPIRou err~2.2 m/s)", flush=True)

    (REPORTS / "lp462_27_spirou_deep_diagnostic.json").write_text(json.dumps(out, indent=2, default=str))
    print("\nSaved reports/lp462_27_spirou_deep_diagnostic.json", flush=True)


if __name__ == "__main__":
    main()
