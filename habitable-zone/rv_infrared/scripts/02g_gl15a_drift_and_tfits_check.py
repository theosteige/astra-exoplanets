#!/usr/bin/env python3
"""Step 2g: Diagnose why Gl15A MKT_ARV has 7.5 m/s RMS (slow instrumental drift vs night-to-night scatter!)
and inspect ONE Gl15A t.fits structure in memory (positive control ONLY — ZERO GJ 4333 RVs touched!)."""
import io
import json
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.io import fits

ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = ROOT.parent
DATA = ROOT / "data"

import sys
sys.path.insert(0, str(WORKSPACE / "rv_coord/scripts"))
import rv_engine as rve


def check_gl15a_timeseries_structure():
    ok = pd.read_csv(DATA / "posctrl_gl15a_spirou_vfits_headers.csv")
    ok = ok[ok["version"].astype(str) == "0.7.295"].dropna(subset=["bjd", "mkt_arv_ms"]).sort_values("bjd").reset_index(drop=True)
    rv_raw = ok["mkt_arv_ms"].to_numpy()
    rv_dr = ok["mkt_arv_ms"].to_numpy() + ok["rv_drift_kms"].fillna(0).to_numpy() * 1000.0
    bjd = ok["bjd"].to_numpy()
    # Check point-to-point consecutive-night scatter (diff / sqrt(2)) vs total RMS!
    dt = np.diff(bjd)
    close = dt <= 3.0
    p2p_raw = 1.4826 * np.median(np.abs(np.diff(rv_raw)[close])) / np.sqrt(2.0)
    p2p_dr = 1.4826 * np.median(np.abs(np.diff(rv_dr)[close])) / np.sqrt(2.0)
    print(f"Gl15A (n={len(ok)} single-exp nights, {close.sum()} pairs dt<=3d):", flush=True)
    print(f"  MKT_ARV:         total RMS={np.std(rv_raw):.2f} m/s | MAD={1.4826*np.median(np.abs(rv_raw-np.median(rv_raw))):.2f} | short-term p2p={p2p_raw:.2f} m/s", flush=True)
    print(f"  MKT_ARV+RVDRIFT: total RMS={np.std(rv_dr):.2f} m/s | MAD={1.4826*np.median(np.abs(rv_dr-np.median(rv_dr))):.2f} | short-term p2p={p2p_dr:.2f} m/s", flush=True)

    # Check if there is a slow GP/drift + check GP whitened precision on GJ 15 A b (11.44d)!
    pc = json.loads((WORKSPACE / "rv_coord/predictions/frozen_predictions_prongC.json").read_text())
    pred = [p for p in pc["predictions"] if p["carmenes_id"] == "J00183+440"][0]
    for name, y0 in [("MKT_ARV", rv_raw), ("MKT_ARV+RVDRIFT", rv_dr)]:
        y = y0 - np.median(y0)
        mad = 1.4826 * np.median(np.abs(y))
        m = np.abs(y) <= max(5.0 * mad, 40.0)
        sub = ok[m].reset_index(drop=True)
        yv = y[m]
        err = sub["mkt_aerv_ms"].fillna(2.5).clip(1.0, 15.0).to_numpy()
        t_ref = float(pred["t_ref_bjd"])
        t_rel = sub["bjd"].to_numpy() - t_ref
        X0 = np.column_stack([np.ones(len(sub)), t_rel / 365.25])
        gp0 = rve.fit_gp_model(t_rel, yv, err, X0, p_rot_hints=(40.0, 100.0, 365.0), maxiter=80)
        om = 2.0 * np.pi * float(pred["freq_pred_dinv"])
        A, B, Kp = float(pred["A_pred"]), float(pred["B_pred"]), float(pred["K_pred_ms"])
        u_sig = (A * np.cos(om * t_rel) + B * np.sin(om * t_rel)) / Kp
        X1 = np.column_stack([X0, u_sig])
        gp1 = rve.fit_gp_model(t_rel, yv, err, X1, p_rot_hints=(gp0["period_gp"], 40.0), maxiter=80)
        # Compute exact GP precision on K_fixed!
        dlnl_gp = gp1["ll"] - gp0["ll"]
        k_gp = float(gp1["beta"][-1])
        # Approximate se_K from dlnL = 0.5 * (K/se)^2
        z_gp = np.sign(k_gp) * np.sqrt(max(2.0 * dlnl_gp, 0.0))
        se_gp = abs(k_gp / z_gp) if abs(z_gp) > 0.1 else np.nan
        print(f"  [{name:15s} GP] gp0_ll={gp0['ll']:.2f} (Prot_gp={gp0['period_gp']:.1f}d, sj_gp={gp0['sigma_jit']:.2f}m/s) -> K_gp={k_gp:+.2f}+/-{se_gp:.2f} m/s | z_gp={z_gp:+.2f} dlnL_gp={dlnl_gp:+.2f}", flush=True)


def inspect_one_gl15a_tfits():
    print("\n=== INSPECT ONE GL15A t.fits STRUCTURE IN MEMORY ===", flush=True)
    url = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/raven/files/cadc:CFHT/2624065t.fits"
    r = requests.get(url, timeout=45)
    r.raise_for_status()
    print(f"Downloaded {len(r.content)/1e6:.2f} MB into memory (NOT saved to disk).", flush=True)
    with fits.open(io.BytesIO(r.content)) as hdul:
        for i, hdu in enumerate(hdul):
            shp = hdu.data.shape if hdu.data is not None else None
            dt = hdu.data.dtype if hdu.data is not None else None
            print(f"  HDU {i}: name={hdu.name:12s} type={type(hdu).__name__:12s} shape={shp} dtype={dt}", flush=True)
        # Check key keywords in HDU 1 (FluxAB)
        h1 = hdul[1].header
        for k in ["BJD", "BERV", "MKT_ARV", "MKT_AERV", "WFPDRIFT", "RV_DRIFT", "VERSION", "TLPEH2O", "SNR35", "SPEMSNR"]:
            if k in h1:
                print(f"    HDU1 {k:10s} = {h1[k]}", flush=True)


if __name__ == "__main__":
    check_gl15a_timeseries_structure()
    inspect_one_gl15a_tfits()
