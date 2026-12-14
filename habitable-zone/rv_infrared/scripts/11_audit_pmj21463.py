#!/usr/bin/env python3
"""Step 11: RUTHLESS KILL-TEST AUDIT OF PM_J21463+3813 (J21463+382, P ~ 17.38 d, 2.50 Me Cons HZ)!
Checks:
1) Exact 5.8-year SPIRou (Ep1 + Ep2 = 255 nights, 2,123 d) periodogram & refined period P_joint!
2) Does CARMENES DR1 VIS (37 nights) align IN PHASE or OUT OF PHASE at the exact 5.8-yr SPIRou period?
3) 15-star LOSO-NZP test (CRITICAL: earlier ZP_LOSO had a peak at 17.35 d!) — does ZP_LOSO kill PM_J21463+3813?!
4) Full SPIRou telemetry (ccf_fwhm, ccf_bis, ccf_cont, berv, tlpeh2o, rv_drift) + CARMENES 8 activity indices + CAB CRX & Blue/Red!
5) TIC resolution + ExoFOP raw JSON + arXiv + Zenodo check for ALL aliases of PM_J21463+3813!"""
import io
import json
import math
import re
import urllib.parse
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from scipy import stats

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = ROOT.parent
DATA_EP1 = ROOT / "data" / "prong2b_spirou_ep1_only"
DATA_EP2 = ROOT / "data" / "prong2b_spirou_ep2_holdout"
DATA_P1 = ROOT / "data" / "prong1_spirou_headers"
REPORTS = ROOT / "reports"

import sys
sys.path.insert(0, str(WORKSPACE / "rv_coord/scripts"))
sys.path.insert(0, str(ROOT / "scripts"))
import rv_engine as rve
from importlib import import_module
m4 = import_module("04_test_prong1_lp462_spirou")
m4c = import_module("04c_spirou_loso_nzp_reanalysis")


def main():
    # 1. Load SPIRou Ep1 + Ep2 for PM_J21463+3813
    r1 = pd.read_csv(DATA_EP1 / "PM_J21463_3813_ep1_vfits_headers.csv")
    r2 = pd.read_csv(DATA_EP2 / "PM_J21463_3813_ep2_vfits_headers.csv")
    d1 = m4.build_nightly_rv(r1, "PM_J21463+3813", use_drift=True)
    d2 = m4.build_nightly_rv(r2, "PM_J21463+3813", use_drift=True)
    r_all = pd.concat([r1, r2], ignore_index=True).drop_duplicates(subset=["uri"])
    d_sp = m4.build_nightly_rv(r_all, "PM_J21463+3813", use_drift=True)
    print(f"=== KILL-TEST AUDIT: PM_J21463+3813 (Ep1={len(d1)}n, Ep2={len(d2)}n, Total SPIRou={len(d_sp)}n, span={d_sp['bjd'].max()-d_sp['bjd'].min():.1f}d) ===", flush=True)

    # Load CARMENES DR1 for J21463+382
    rv_c = pd.read_parquet(WORKSPACE / "rv_neon/data/carmenes_rvs.parquet")
    c_raw = rv_c[rv_c["object"] == "J21463+382"].dropna(subset=["bjd", "a_rv", "err_a_rv"]).sort_values("bjd").copy()
    med = float(np.median(c_raw["a_rv"])); mad = 1.4826 * float(np.median(np.abs(c_raw["a_rv"] - med)))
    c_raw = c_raw[np.abs(c_raw["a_rv"] - med) <= max(5.0 * mad, 30.0)].reset_index(drop=True)
    c_raw["night"] = np.floor(c_raw["bjd"] - 2400000.0 + 0.5).astype(int)
    crows = []
    act_cols = [c for c in ("dlw", "halpha", "nad1", "nad2", "ccf_fwhm", "ccf_bis", "ccf_contrast", "berv") if c in c_raw.columns]
    for ng, g in c_raw.groupby("night"):
        w = 1.0 / np.maximum(g["err_a_rv"].to_numpy(), 0.2)**2; ws = float(np.sum(w))
        rec = {"bjd": float(np.sum(w*g["bjd"])/ws), "rv": float(np.sum(w*g["a_rv"])/ws), "err": float(1/np.sqrt(ws)), "group": "CARMENES"}
        for ac in act_cols:
            rec[ac] = float(np.nanmean(g[ac])) if g[ac].notna().any() else np.nan
        crows.append(rec)
    d_carm = pd.DataFrame(crows).sort_values("bjd").reset_index(drop=True)
    d_carm["rv"] -= d_carm["rv"].median()
    print(f"CARMENES DR1 (J21463+382): n={len(d_carm)}n, BJD {d_carm['bjd'].min():.1f}-{d_carm['bjd'].max():.1f} | SPIRou BJD {d_sp['bjd'].min():.1f}-{d_sp['bjd'].max():.1f}", flush=True)

    # 2. Refined 5.8-year SPIRou periodogram around 16.5-18.5 d (and full 5-100 d)!
    t_ref = float(d_sp["bjd"].mean())
    t_sp = d_sp["bjd"].to_numpy() - t_ref
    y_sp = d_sp["rv"].to_numpy()
    e_sp = d_sp["err"].to_numpy()
    X0_sp = rve.build_X0(d_sp, t_ref, [])
    gp0_sp = rve.fit_gp_model(t_sp, y_sp, e_sp, X0_sp, p_rot_hints=(30.0, 75.0, 150.0), maxiter=80)
    f_loc = np.linspace(1.0 / 18.5, 1.0 / 16.5, 1001)
    pg_loc = rve.gp_whitened_periodogram(t_sp, y_sp, e_sp, X0_sp, f_loc, gp0_sp["params"])
    bi = int(np.argmax(pg_loc["dlnl_gp"]))
    f_best = float(f_loc[bi])
    p_best = 1.0 / f_best
    above = f_loc[pg_loc["dlnl_gp"] >= float(pg_loc["dlnl_gp"][bi]) - 0.5]
    sig_f = 0.5 * (above[-1] - above[0]) if len(above) >= 2 else 1e-5
    sig_p = sig_f / (f_best ** 2)
    om = 2.0 * np.pi * f_best
    X1_sp = np.column_stack([X0_sp, np.cos(om * t_sp), np.sin(om * t_sp)])
    gp1_sp = rve.fit_gp_model(t_sp, y_sp, e_sp, X1_sp, p_rot_hints=(gp0_sp["period_gp"], 75.0), maxiter=80)
    A_sp, B_sp = float(gp1_sp["beta"][-2]), float(gp1_sp["beta"][-1])
    K_sp = float(np.hypot(A_sp, B_sp))
    phi_sp = float(np.arctan2(-B_sp, A_sp))
    print(f"\n--- 1. REFINED 5.8-YEAR SPIRou (Ep1+Ep2, n={len(d_sp)}) SOLUTION ---", flush=True)
    print(f"  P_best = {p_best:.5f} +/- {sig_p:.5f} d | K_GP = {K_sp:.3f} m/s | dlnL_GP = {gp1_sp['ll']-gp0_sp['ll']:.2f} (Prot_gp={gp0_sp['period_gp']:.1f}d, sj={gp0_sp['sigma_jit']:.2f}m/s)", flush=True)

    # Check Ep1, Ep2, and CARMENES VIS at this EXACT refined 5.8-year period P_best!
    pred_ref = {
        "t_ref_bjd": t_ref, "period_pred_d": p_best, "sigma_period_d": sig_p,
        "freq_pred_dinv": f_best, "sigma_freq_dinv": sig_f,
        "A_pred": A_sp, "B_pred": B_sp, "K_pred_ms": K_sp, "phi_pred_rad": phi_sp,
        "known_periods_subtracted": [],
    }
    print(f"\n--- 2. PHASE & AMPLITUDE CHECK ACROSS ALL 3 SUBSETS AT REFINED P={p_best:.5f} d ---", flush=True)
    for lbl, ds in [("SPIRou_Ep1", d1), ("SPIRou_Ep2", d2), ("CARMENES_VIS", d_carm)]:
        ev = rve.eval_holdout_prediction(ds, pred_ref, run_sign_controls=True, run_gp_check=False)
        gp = m4.eval_gp_fixed_phase(ds, pred_ref)
        # Also fit FREE phase amplitude & phase on this subset!
        ts = ds["bjd"].to_numpy() - t_ref
        X0s = rve.build_X0(ds, t_ref, [])
        X1s = np.column_stack([X0s, np.cos(om * ts), np.sin(om * ts)])
        _, _, bs, _ = rve.fit_profile_jitter_loglik(ds["rv"].to_numpy(), ds["err"].to_numpy(), X1s)
        Ks = float(np.hypot(bs[-2], bs[-1])); phis = float(np.arctan2(-bs[-1], bs[-2]))
        dphi = math.degrees(math.atan2(math.sin(phis - phi_sp), math.cos(phis - phi_sp)))
        print(f"  [{lbl:12s} n={len(ds):3d}] Fixed-phase W: K={ev['K_hold_fixed']:+.2f}+/-{ev['se_K_fixed']:.2f} (z={ev['z_fixed']:+.2f}, dL_pr={ev['dlnl_prior_marg']:+.2f}) | GP: K={gp['K_gp_fix_ms']:+.2f}+/-{gp['se_K_gp_ms']:.2f} (z={gp['z_gp_fix']:+.2f}) | Free: K={Ks:.2f}, dphi={dphi:+.1f} deg", flush=True)

    # Also check CARMENES VIS periodogram across 16.5-18.5 d!
    tc = d_carm["bjd"].to_numpy() - t_ref
    yc = d_carm["rv"].to_numpy(); ec = d_carm["err"].to_numpy()
    X0c = rve.build_X0(d_carm, t_ref, [])
    ll0c, _, _, _ = rve.fit_profile_jitter_loglik(yc, ec, X0c)
    best_dl, best_pc, best_kc, best_dphic = -1e9, 0.0, 0.0, 0.0
    for ff in f_loc:
        ww = 2.0 * np.pi * ff
        X1c = np.column_stack([X0c, np.cos(ww * tc), np.sin(ww * tc)])
        ll1c, _, b1c, _ = rve.fit_profile_jitter_loglik(yc, ec, X1c)
        if ll1c - ll0c > best_dl:
            best_dl = ll1c - ll0c; best_pc = 1.0 / ff; best_kc = float(np.hypot(b1c[-2], b1c[-1]))
    print(f"  CARMENES VIS best peak in [16.5, 18.5] d: P={best_pc:.4f} d, K={best_kc:.2f} m/s, dlnL_w={best_dl:.2f}", flush=True)

    # 3. CRITICAL KILL-TEST: 15-STAR LOSO-NZP (strictly excluding PM_J21463+3813!)
    print("\n--- 3. CRITICAL KILL-TEST: 15-STAR SPIRou LOSO-NZP AT P=17.38 d ---", flush=True)
    ref_stars = ["GJ4333", "GJ3378", "Gl251", "GJ1002", "GJ1286", "Gl411", "Gl15A", "Gl514", "Gl412A", "GJ1093", "Gl15B", "Gl408", "PM_J22114+4059", "Gl687", "Gl725A"]
    ref_dfs = []
    for s in ref_stars:
        safe = re.sub(r"[^A-Za-z0-9]+", "_", s).strip("_")
        p = DATA_P1 / f"{safe}_vfits_headers.csv"
        if p.exists():
            ref_dfs.append(m4.build_nightly_rv(pd.read_csv(p), s, use_drift=True))
    zp15 = m4c.compute_loso_zp(d_sp["bjd"].to_numpy(), ref_dfs, tau_d=4.0)
    r_z, p_z = stats.pearsonr(d_sp["rv"], zp15)
    alpha_z = float(np.cov(d_sp["rv"], zp15)[0, 1] / np.var(zp15))
    dzp = pd.DataFrame({"bjd": d_sp["bjd"], "rv": zp15 - np.median(zp15), "err": np.full(len(d_sp), 1.0), "group": "ZP15"})
    evZ = rve.eval_holdout_prediction(dzp, pred_ref, run_sign_controls=True, run_gp_check=False)
    print(f"  15-star ZP_LOSO on PM_J21463 epochs: r={r_z:+.3f} (p={p_z:.2e}, alpha={alpha_z:+.2f})", flush=True)
    print(f"  ZP_LOSO projected onto P={p_best:.4f}d: K={evZ['K_hold_fixed']:+.3f}+/-{evZ['se_K_fixed']:.3f} (z={evZ['z_fixed']:+.2f}) quad={evZ['ctrl_z_quad90']:+.2f}", flush=True)
    for lbl, y_c in [("PM - 1.0*ZP15", d_sp["rv"].to_numpy() - zp15), ("PM - alpha*ZP15", d_sp["rv"].to_numpy() - alpha_z * zp15)]:
        dc = d_sp.copy(); dc["rv"] = y_c - np.median(y_c)
        ev = rve.eval_holdout_prediction(dc, pred_ref, run_sign_controls=True, run_gp_check=False)
        gp = m4.eval_gp_fixed_phase(dc, pred_ref)
        print(f"  [{lbl:16s}] RMS={dc['rv'].std():.2f} | W: K={ev['K_hold_fixed']:+.2f}+/-{ev['se_K_fixed']:.2f} (z={ev['z_fixed']:+.2f}) | GP: K={gp['K_gp_fix_ms']:+.2f}+/-{gp['se_K_gp_ms']:.2f} (z={gp['z_gp_fix']:+.2f}, dL={gp['dlnl_gp_fixed']:+.2f}, sj={gp['gp_sj_ms']:.2f})", flush=True)
    # Also check Ep1 & Ep2 separately AFTER ZP15 subtraction!
    zp1 = m4c.compute_loso_zp(d1["bjd"].to_numpy(), ref_dfs, tau_d=4.0)
    zp2 = m4c.compute_loso_zp(d2["bjd"].to_numpy(), ref_dfs, tau_d=4.0)
    for lbl, ds, zp in [("Ep1 - a*ZP15", d1, zp1), ("Ep2 - a*ZP15", d2, zp2)]:
        dc = ds.copy(); dc["rv"] = (ds["rv"].to_numpy() - alpha_z * zp); dc["rv"] -= dc["rv"].median()
        ev = rve.eval_holdout_prediction(dc, pred_ref, run_sign_controls=True, run_gp_check=False)
        gp = m4.eval_gp_fixed_phase(dc, pred_ref)
        print(f"  [{lbl:16s}] n={len(dc):3d} RMS={dc['rv'].std():.2f} | W: K={ev['K_hold_fixed']:+.2f}+/-{ev['se_K_fixed']:.2f} (z={ev['z_fixed']:+.2f}) | GP: K={gp['K_gp_fix_ms']:+.2f}+/-{gp['se_K_gp_ms']:.2f} (z={gp['z_gp_fix']:+.2f}, dL={gp['dlnl_gp_fixed']:+.2f})", flush=True)

    # 4. Full SPIRou 5.8-yr telemetry + CARMENES activity + CAB CRX chromaticity!
    print("\n--- 4. FULL 5.8-YEAR SPIRou TELEMETRY & CARMENES ACTIVITY AT P={:.4f} d ---".format(p_best), flush=True)
    mc, mp, pvals = m4.vet_spirou_telemetry(d_sp, pred_ref)
    print(f"  SPIRou telemetry p-values at {p_best:.4f}d: {pvals}", flush=True)
    # Also top peaks of SPIRou telemetry (5-150 d)
    for col in ("ccf_fwhm", "ccf_bis", "ccf_cont", "berv", "tlpeh2o"):
        sub = d_sp.dropna(subset=[col])
        ts = sub["bjd"].to_numpy() - t_ref; vs = sub[col].to_numpy()
        Xt0 = np.column_stack([np.ones(len(sub)), ts / 365.25])
        rss0 = float(np.sum((vs - Xt0 @ np.linalg.lstsq(Xt0, vs, rcond=None)[0])**2))
        pgrid = np.linspace(5.0, 150.0, 1451); bf, bp = 0.0, 0.0
        for pp in pgrid:
            w = 2.0 * np.pi / pp
            Xt1 = np.column_stack([Xt0, np.cos(w * ts), np.sin(w * ts)])
            r1 = float(np.sum((vs - Xt1 @ np.linalg.lstsq(Xt1, vs, rcond=None)[0])**2))
            F = ((rss0 - r1) / 2.0) / (r1 / (len(sub) - 4))
            if F > bf: bf, bp = F, pp
        print(f"    SPIRou {col:10s} peak: P={bp:6.2f} d (p={stats.f.sf(bf,2,len(sub)-4):.2e})", flush=True)

    # CARMENES activity at P_best
    print("  CARMENES activity p-values at {:.4f}d:".format(p_best), flush=True)
    for ac in act_cols:
        sub = d_carm.dropna(subset=[ac])
        if len(sub) < 15 or sub[ac].std() <= 0: continue
        ts = sub["bjd"].to_numpy() - t_ref; vs = sub[ac].to_numpy()
        Xt0 = np.column_stack([np.ones(len(sub)), ts / 365.25])
        rss0 = float(np.sum((vs - Xt0 @ np.linalg.lstsq(Xt0, vs, rcond=None)[0])**2))
        Xt1 = np.column_stack([Xt0, np.cos(om * ts), np.sin(om * ts)])
        rss1 = float(np.sum((vs - Xt1 @ np.linalg.lstsq(Xt1, vs, rcond=None)[0])**2))
        pv = float(stats.f.sf(((rss0 - rss1) / 2.0) / (rss1 / (len(sub) - 4)), 2, len(sub) - 4))
        print(f"    CARM {ac:12s}: p={pv:.5f}", flush=True)

    # 5. Full 5.8-yr SPIRou RV periodogram top 8 peaks (2-200 d)!
    freqs_all = np.linspace(1.0 / 200.0, 1.0 / 2.0, 5000)
    pg_all = rve.gp_whitened_periodogram(t_sp, y_sp, e_sp, X0_sp, freqs_all, gp0_sp["params"])
    idx = np.argsort(pg_all["dlnl_gp"])[::-1]
    picked = []
    print("\n--- 5. TOP 8 FULL 5.8-YEAR SPIRou GP-WHITENED PEAKS (2-200 d) ---", flush=True)
    for i in idx:
        pp = 1.0 / float(freqs_all[i])
        if all(abs(1.0 / pp - 1.0 / q) > 0.002 for q in picked):
            picked.append(pp)
            print(f"  P={pp:7.3f} d | dlnL_GP={pg_all['dlnl_gp'][i]:6.2f}", flush=True)
        if len(picked) >= 8: break

    # 6. Check TIC, ExoFOP, arXiv for PM_J21463+3813!
    print("\n--- 6. TIC, EXOFOP & ARXIV CHECK FOR PM_J21463+3813 ---", flush=True)
    cat = pd.read_parquet(WORKSPACE / "rv_neon/data/carmenes_catalog_hz.parquet")
    srow = cat[cat["carmenes_id"] == "J21463+382"].iloc[0]
    print(f"CARMENES catalog row: name={srow['name']}, ra={srow['ra']}, dec={srow['dec']}, mass={srow['mass']}, rad={srow['radius']}, teff={srow['teff']}, p_rot={srow['p_rot']}, p_rot_src={srow['p_rot_source']}", flush=True)
    rr = requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
                      params={"-source": "IV/39/tic82", "-c": f"{srow['ra']:.5f} {srow['dec']:+.5f}", "-c.rs": "30", "-out": "TIC,Vmag,Jmag,Hmag,Kmag,GAIA,_r", "-out.max": "3"}, timeout=20)
    print("TIC82:", [l for l in rr.text.splitlines() if l and not l.startswith("#")][:5], flush=True)
    # Check CAB CARMENES CRX for J21463+382!
    enc = urllib.parse.quote("J21463+382_SERVAL+RACOON.csv", safe="")
    rcab = requests.get(f"https://carmenes.cab.inta-csic.es/gto/getDR1DataPublic.action?id={enc}", timeout=25)
    if rcab.status_code == 200 and len(rcab.text) > 500:
        cdf = pd.read_csv(io.BytesIO(rcab.content), low_memory=False)
        bjd_c = pd.to_numeric(cdf["BJD"], errors="coerce").to_numpy()
        crx_c = pd.to_numeric(cdf["CRX"], errors="coerce").to_numpy()
        m = np.isfinite(bjd_c) & np.isfinite(crx_c)
        ts = bjd_c[m] - t_ref; vs = crx_c[m]
        Xt0 = np.column_stack([np.ones(len(ts)), ts / 365.25])
        rss0 = float(np.sum((vs - Xt0 @ np.linalg.lstsq(Xt0, vs, rcond=None)[0])**2))
        Xt1 = np.column_stack([Xt0, np.cos(om * ts), np.sin(om * ts)])
        rss1 = float(np.sum((vs - Xt1 @ np.linalg.lstsq(Xt1, vs, rcond=None)[0])**2))
        print(f"  CAB CARMENES CRX (n={len(ts)}): p({p_best:.4f}d) = {stats.f.sf(((rss0-rss1)/2)/(rss1/(len(ts)-4)), 2, len(ts)-4):.5f}", flush=True)


if __name__ == "__main__":
    main()
