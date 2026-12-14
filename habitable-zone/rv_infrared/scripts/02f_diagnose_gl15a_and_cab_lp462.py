#!/usr/bin/env python3
"""Step 2f:
1) Diagnose APERO 0.7.295 MKT_ARV vs RV_CORR + drift/BERV/H2O/FWHM/GP on POSITIVE CONTROL Gl15A
   (using already-fetched posctrl_gl15a_spirou_vfits_headers.csv — ZERO GJ 4333 RVs touched!).
2) Audit CAB CARMENES DR1 SERVAL+RACOON.csv (CRX + blue-vs-red order chromaticity) on discovery-only LP 462-27 (J23216+172).
3) Quick check of NEID neidl2 NULL-object rows (verify whether they are solar/calibrations)."""
import io
import json
import urllib.parse
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = ROOT.parent
DATA = ROOT / "data"
REPORTS = ROOT / "reports"

import sys
sys.path.insert(0, str(WORKSPACE / "rv_coord/scripts"))
import rv_engine as rve


def diagnose_gl15a():
    print("=== 1. DIAGNOSE APERO 0.7.295 ON POSITIVE CONTROL Gl15A (GJ 15 A b: 11.44 d, K=1.68 m/s) ===", flush=True)
    ok = pd.read_csv(DATA / "posctrl_gl15a_spirou_vfits_headers.csv")
    ok = ok[ok["version"].astype(str) == "0.7.295"].dropna(subset=["bjd", "mkt_arv_ms"]).copy().reset_index(drop=True)
    pc = json.loads((WORKSPACE / "rv_coord/predictions/frozen_predictions_prongC.json").read_text())
    pred = [p for p in pc["predictions"] if p["carmenes_id"] == "J00183+440"][0]

    # Check correlations of mkt_arv_ms and rv_corr_kms with telemetry
    for rv_name, rv_raw in [
        ("MKT_ARV", ok["mkt_arv_ms"].to_numpy()),
        ("MKT_ARV_minus_RVDRIFT", ok["mkt_arv_ms"].to_numpy() - ok["rv_drift_kms"].fillna(0).to_numpy() * 1000.0),
        ("MKT_ARV_plus_RVDRIFT", ok["mkt_arv_ms"].to_numpy() + ok["rv_drift_kms"].fillna(0).to_numpy() * 1000.0),
        ("MKT_ARV_minus_WFP", ok["mkt_arv_ms"].to_numpy() - ok["wfpdrift_kms"].fillna(0).to_numpy() * 1000.0),
        ("RV_CORR", (ok["rv_corr_kms"].to_numpy() - ok["rv_corr_kms"].median()) * 1000.0),
    ]:
        m = np.isfinite(rv_raw)
        y = rv_raw[m]
        med = np.median(y)
        mad = 1.4826 * np.median(np.abs(y - med))
        k = np.abs(y - med) <= max(5.0 * mad, 40.0)
        sub = ok[m].iloc[k].copy().reset_index(drop=True)
        yv = y[k] - np.median(y[k])
        err = sub["mkt_aerv_ms"].fillna(2.5).clip(1.0, 15.0).to_numpy() if "MKT" in rv_name else np.full(len(sub), 3.0)
        d_ev = pd.DataFrame({
            "bjd": sub["bjd"].to_numpy(), "rv": yv, "err": err, "group": "SPIROU_07295",
            "berv": sub["berv"].to_numpy(), "ccf_fwhm": sub["ccf_fwhm"].to_numpy(),
            "ccf_bis": sub["ccf_bis"].to_numpy(), "ccf_cont": sub["ccf_cont"].to_numpy(),
            "tlpeh2o": sub["tlpeh2o"].to_numpy(), "airmass": sub["airmass"].to_numpy(),
            "rv_drift": sub["rv_drift_kms"].fillna(0).to_numpy() * 1000.0,
        })
        ev = rve.eval_holdout_prediction(d_ev, pred, run_sign_controls=True, run_gp_check=True)
        # Correlations
        corrs = {}
        for c in ["berv", "ccf_fwhm", "ccf_bis", "ccf_cont", "tlpeh2o", "rv_drift"]:
            v = d_ev[c].to_numpy()
            mm = np.isfinite(v)
            if mm.sum() > 20 and np.std(v[mm]) > 0:
                r_c, p_c = stats.pearsonr(yv[mm], v[mm])
                corrs[c] = f"{r_c:+.2f}(p={p_c:.1e})"
        print(
            f"  [{rv_name:22s}] n={len(d_ev):3d} RMS={np.std(yv):5.2f} MAD={1.4826*np.median(np.abs(yv)):5.2f} | "
            f"K={ev['K_hold_fixed']:+5.2f}+/-{ev['se_K_fixed']:.2f} z={ev['z_fixed']:+5.2f} (p={ev['p_fixed_1sided']:.5f}) "
            f"dlnL_pr={ev['dlnl_prior_marg']:+6.2f} GP={ev.get('dlnl_fixed_gp', np.nan):+5.2f} | flip={ev['ctrl_z_signflip']:+5.2f} quad={ev['ctrl_z_quad90']:+5.2f}",
            flush=True,
        )
        print(f"     corrs: {corrs}", flush=True)

        # Also check BERV + H2O + FWHM linear detrending on MKT_ARV
        if rv_name == "MKT_ARV":
            t_ref = float(pred["t_ref_bjd"])
            t_rel = d_ev["bjd"].to_numpy() - t_ref
            om = 2.0 * np.pi * float(pred["freq_pred_dinv"])
            A, B, Kp = float(pred["A_pred"]), float(pred["B_pred"]), float(pred["K_pred_ms"])
            u_sig = (A * np.cos(om * t_rel) + B * np.sin(om * t_rel)) / Kp
            # Design matrix with linear + BERV + sin/cos(1yr) + H2O + FWHM
            X_cov = np.column_stack([
                np.ones(len(d_ev)),
                t_rel / 365.25,
                (d_ev["berv"].fillna(0) - d_ev["berv"].mean()) / max(d_ev["berv"].std(), 1e-6),
                (d_ev["tlpeh2o"].fillna(d_ev["tlpeh2o"].median()) - d_ev["tlpeh2o"].median()),
                (d_ev["ccf_fwhm"].fillna(d_ev["ccf_fwhm"].median()) - d_ev["ccf_fwhm"].median()),
            ])
            ll0, sj0, b0, _ = rve.fit_profile_jitter_loglik(yv, err, X_cov)
            X1 = np.column_stack([X_cov, u_sig])
            ll1, sj1, b1, _ = rve.fit_profile_jitter_loglik(yv, err, X1)
            wt = 1.0 / (err**2 + sj1**2)
            cov1 = np.linalg.pinv((X1 * wt[:, None]).T @ X1)
            se_k = float(np.sqrt(max(cov1[-1, -1], 1e-9)))
            kh = float(b1[-1])
            print(f"     -> MKT_ARV detrended (BERV+H2O+FWHM): sj={sj1:.2f} m/s | K={kh:+.2f}+/-{se_k:.2f} | z={kh/se_k:+.2f} dlnL={ll1-ll0:+.2f}", flush=True)


def audit_cab_lp462():
    print("\n=== 2. CAB CARMENES DR1 CRX & BLUE/RED CHROMATICITY AUDIT FOR LP 462-27 (DISCOVERY-ONLY) ===", flush=True)
    cid = "J23216+172"
    enc = urllib.parse.quote(f"{cid}_SERVAL+RACOON.csv", safe="")
    url = f"https://carmenes.cab.inta-csic.es/gto/getDR1DataPublic.action?id={enc}"
    r = requests.get(url, timeout=30)
    r.raise_for_status()
    df = pd.read_csv(io.BytesIO(r.content), low_memory=False)
    print(f"Fetched CAB CSV: {len(df)} rows, {len(df.columns)} cols", flush=True)
    blue_orders = [f"RVO_{o:03d}" for o in range(88, 119) if f"RVO_{o:03d}" in df.columns and f"E_RVO_{o:03d}" in df.columns]
    red_orders = [f"RVO_{o:03d}" for o in range(58, 88) if f"RVO_{o:03d}" in df.columns and f"E_RVO_{o:03d}" in df.columns]

    def wmean(orders):
        vals = df[orders].to_numpy(dtype=float)
        errs = df[[f"E_{o}" for o in orders]].to_numpy(dtype=float)
        ok = np.isfinite(vals) & np.isfinite(errs) & (errs > 0) & (errs < 200)
        w = np.where(ok, 1.0 / np.maximum(errs, 0.5)**2, 0.0)
        ws = np.sum(w, axis=1)
        m = np.where(ws > 0, np.sum(w * np.where(ok, vals, 0.0), axis=1) / np.maximum(ws, 1e-12), np.nan)
        e = np.where(ws > 0, 1.0 / np.sqrt(np.maximum(ws, 1e-12)), np.nan)
        return m, e

    b_rv, b_err = wmean(blue_orders)
    r_rv, r_err = wmean(red_orders)
    bjd_col = "BJD" if "BJD" in df.columns else [c for c in df.columns if "bjd" in c.lower()][0]
    crx_col = "CRX" if "CRX" in df.columns else next((c for c in df.columns if "crx" in c.lower()), None)
    avc_col = "RV_AVC" if "RV_AVC" in df.columns else next((c for c in df.columns if "avc" in c.lower() or c == "RV"), None)
    print(f"Cols: bjd={bjd_col}, avc={avc_col}, crx={crx_col}, n_blue={len(blue_orders)}, n_red={len(red_orders)}", flush=True)

    bjd = pd.to_numeric(df[bjd_col], errors="coerce").to_numpy()
    t_ref = 2458227.45689818
    t_rel = bjd - t_ref
    p_cand = 23.470498529220148
    om = 2.0 * np.pi / p_cand

    res = {"n_rows": int(len(df)), "crx_col": crx_col}
    for lbl, arr, earr in [
        ("CRX", pd.to_numeric(df[crx_col], errors="coerce").to_numpy() if crx_col else np.full(len(df), np.nan), None),
        ("BLUE_RV", b_rv, b_err),
        ("RED_RV", r_rv, r_err),
        ("BLUE_MINUS_RED", b_rv - r_rv, np.hypot(b_err, r_err)),
    ]:
        m = np.isfinite(bjd) & np.isfinite(arr)
        if earr is not None:
            m &= np.isfinite(earr) & (earr > 0)
        ts, vs = t_rel[m], arr[m] - np.median(arr[m])
        mad = 1.4826 * np.median(np.abs(vs))
        k = np.abs(vs) <= max(5.0 * mad, 30.0)
        ts, vs = ts[k], vs[k]
        X0 = np.column_stack([np.ones_like(ts), ts / 365.25])
        X1 = np.column_stack([X0, np.cos(om * ts), np.sin(om * ts)])
        b0, _, _, _ = np.linalg.lstsq(X0, vs, rcond=None)
        b1, _, _, _ = np.linalg.lstsq(X1, vs, rcond=None)
        rss0, rss1 = float(np.sum((vs - X0 @ b0)**2)), float(np.sum((vs - X1 @ b1)**2))
        df2 = len(ts) - 4
        F = ((rss0 - rss1) / 2.0) / (rss1 / df2)
        pv = float(stats.f.sf(F, 2, df2))
        A, B = float(b1[-2]), float(b1[-1])
        K = float(np.hypot(A, B))
        phi = float(np.arctan2(-B, A))
        res[lbl] = {"n": int(len(ts)), "K": round(K, 3), "A": round(A, 3), "B": round(B, 3), "phi_rad": round(phi, 3), "p_23.47d": round(pv, 5)}
        print(f"  [CAB {lbl:14s}] n={len(ts):2d} | K={K:6.2f} (A={A:+6.2f}, B={B:+6.2f}) | p(23.47d)={pv:.5f}", flush=True)
    # Also check CRX-RV correlation
    if crx_col and avc_col:
        rv_a = pd.to_numeric(df[avc_col], errors="coerce").to_numpy()
        crx_a = pd.to_numeric(df[crx_col], errors="coerce").to_numpy()
        m = np.isfinite(rv_a) & np.isfinite(crx_a)
        r_crx, p_crx = stats.pearsonr(rv_a[m], crx_a[m])
        res["crx_rv_pearson_r"] = round(float(r_crx), 4)
        res["crx_rv_pearson_p"] = round(float(p_crx), 5)
        print(f"  [CAB CRX vs RV] r={r_crx:+.3f}, p={p_crx:.5f}", flush=True)
    return res


def check_neid_null_rows():
    print("\n=== 3. NEID neidl2 NULL-OBJECT BREAKDOWN ===", flush=True)
    q = "SELECT TOP 10 object, qobject, sciobj, obstype, qrad, qdecd, obsdate, program FROM neidl2 WHERE object IS NULL"
    r = requests.get("https://neid.ipac.caltech.edu/TAP/sync", params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=20)
    print(r.text[:500], flush=True)


def main():
    diagnose_gl15a()
    cab = audit_cab_lp462()
    check_neid_null_rows()
    (REPORTS / "lp462_cab_chromatic_audit.json").write_text(json.dumps(cab, indent=2))


if __name__ == "__main__":
    main()
