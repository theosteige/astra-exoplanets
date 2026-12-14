#!/usr/bin/env python3
"""STRICTLY NON-TARGET TEST: Outer-halo masked-wing astrometry for CFH12K saturated stars
with ADC/CDS fold-over craters (masking core r < r_in AND vertical bleed columns |dx| <= 3).
Tests 476857o/69o/81o (1999-02-11, 180s R) and 531862p/70p (2000-05-04, 300s R) purely on
NON-TARGET clean Gaia DR4 saturated stars (3x-15x sat). Target remains 100% masked!
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.ndimage import shift as nd_shift
from scipy.optimize import least_squares

sys.path.insert(0, str(Path("cfh2000/scripts").resolve()))
from importlib import import_module
cal_mod = import_module("06_control_only_audit_and_calibrate")
build_plate_X = cal_mod.build_plate_X
preprocess_raw_overscan = cal_mod.preprocess_raw_overscan


def test_frame(prod: str, cal: dict, r_in: float = 6.5, r_out: float = 16.0, bleed_half_x: int = 3) -> pd.DataFrame:
    fmeta = cal["frames"][prod]
    with fits.open(fmeta["chip_file"]) as hdul:
        img_raw = hdul[1].data.astype(np.float64)
        hdr = hdul[1].header
    img = preprocess_raw_overscan(img_raw, hdr)[0] if fmeta["is_raw_cal1"] else img_raw.copy()
    ny, nx = img.shape
    dx0, dx1, dy0, dy1 = fmeta["datasec_bounds"]
    tx_b, ty_b = fmeta["blind_target_pred_pix"]
    yy_f, xx_f = np.ogrid[:ny, :nx]
    img[(xx_f - tx_b) ** 2 + (yy_f - ty_b) ** 2 <= 75.0 ** 2] = np.nan

    prim = fmeta["primary_calibration"]
    b_xi = np.array(prim["b_xi"], dtype=float)
    b_eta = np.array(prim["b_eta"], dtype=float)
    deg = int(prim["chosen_deg"])
    gain = float(fmeta["gain"])
    sat_eff = float(fmeta["linearity_and_psf_audit"]["sat_eff_adu"])

    lin_df = pd.read_csv(f"cfh2000/results/linearity_controls_{prod}.csv")
    # Build high-SNR extended 41x41 (half=20) empirical halo PSF from bright linear controls (15k-45k ADU)
    half = 20
    grid = np.arange(-half, half + 1)
    yy, xx = np.meshgrid(grid, grid, indexing="ij")
    rr = np.hypot(xx, yy)

    bright_lin = lin_df[(lin_df["peak_raw"] >= 10000) & (lin_df["peak_raw"] <= 46000) & (lin_df["n_sat_pix"] == 0)]
    ext_st = []
    for _, br in bright_lin.iterrows():
        ix, iy = int(br["ix"]), int(br["iy"])
        if not (dx0 + half + 5 <= ix < dx1 - half - 5 and dy0 + half + 5 <= iy < dy1 - half - 5):
            continue
        st = img[iy - half : iy + half + 1, ix - half : ix + half + 1]
        if not np.all(np.isfinite(st)):
            continue
        bg = float(np.median(st[rr >= 16.5]))
        sub = st - bg
        sh = nd_shift(sub, (-float(br["dy_mof"]), -float(br["dx_mof"])), order=3, mode="constant")
        nrm = float(sh[rr <= 6.0].sum())
        if nrm > 0:
            ext_st.append(sh / nrm)
    tmpl = np.median(np.asarray(ext_st), axis=0)
    tmpl = np.where(rr <= 18.0, tmpl, 0.0)
    tmpl /= float(tmpl[rr <= 6.0].sum())

    # Evaluate on ALL saturated non-target clean controls (peak_raw >= 45000 OR pred_flux_lin > 2.5e5)
    # Use x_pred, y_pred (from blind affine) as unbiased stamp center!
    sat_df = lin_df[(lin_df["phot_g_mean_mag"] >= 12.5) & (lin_df["phot_g_mean_mag"] <= 16.5)].copy()
    sat_df["sat_mult"] = sat_df["pred_flux_lin"] / max(float(bright_lin["flux_r6"].max()), 1.0) * (46000.0 / sat_eff)
    sat_df = sat_df[sat_df["sat_mult"] >= 1.5].copy()

    rows = []
    for _, sr in sat_df.iterrows():
        ix = int(round(float(sr["x_pred"])))
        iy = int(round(float(sr["y_pred"])))
        if not (dx0 + half + 10 <= ix < dx1 - half - 10 and dy0 + half + 10 <= iy < dy1 - half - 10):
            continue
        st = img[iy - half : iy + half + 1, ix - half : ix + half + 1]
        if not np.all(np.isfinite(st)):
            continue
        bg = float(np.median(st[(rr >= 17.0) & (np.abs(xx) > bleed_half_x)]))
        bg_rms = max(float(1.4826 * np.median(np.abs(st[(rr >= 17.0) & (np.abs(xx) > bleed_half_x)] - bg))), 1.0)
        sub = st - bg
        # Mask: inner crater r < r_in AND vertical bleed columns |dx| <= bleed_half_x AND any pixel > 35k ADU
        m_fit = (rr >= r_in) & (rr <= r_out) & (np.abs(xx) > bleed_half_x) & (st < 35000.0)
        if m_fit.sum() < 80:
            continue
        sig_p = np.sqrt(bg_rms ** 2 + np.maximum(sub, 0.0) / gain)
        fg = float(sr["pred_flux_lin"])

        def res_fn(p):
            amp, sdx, sdy, b0 = p
            mod = b0 + amp * nd_shift(tmpl, (sdy, sdx), order=3, mode="constant")
            return ((sub - mod) / sig_p)[m_fit]

        sol = least_squares(
            res_fn,
            x0=[fg, float(sr["x_pred"]) - ix, float(sr["y_pred"]) - iy, 0.0],
            bounds=([0.1 * fg, -6.0, -6.0, -500.0], [10.0 * fg, 6.0, 6.0, 500.0]),
            xtol=1e-9, ftol=1e-9, max_nfev=150,
        )
        xw = ix + float(sol.x[1])
        yw = iy + float(sol.x[2])
        X_r = build_plate_X(np.array([xw]), np.array([yw]), deg=deg, bp_rp=np.array([float(sr["bp_rp"])]))[0]
        r_xi = float(X_r @ b_xi) - float(sr["xi_true_mas"])
        r_eta = float(X_r @ b_eta) - float(sr["eta_true_mas"])
        c2 = float(np.sum(sol.fun ** 2) / max(len(sol.fun) - 4, 1))
        rows.append({
            "source_id": int(sr["source_id"]),
            "G_mag": float(sr["phot_g_mean_mag"]),
            "bp_rp": float(sr["bp_rp"]),
            "sat_mult": float(sr["sat_mult"]),
            "res_xi_mas": r_xi,
            "res_eta_mas": r_eta,
            "res_2d_mas": math.hypot(r_xi, r_eta),
            "chi2_red": c2,
            "n_fit": int(m_fit.sum()),
        })
    return pd.DataFrame(rows)


def main() -> None:
    cal = json.loads(Path("cfh2000/results/control_only_calibration.json").read_text())
    for prod in ("476857o", "476869o", "476881o", "531862p", "531870p"):
        df = test_frame(prod, cal, r_in=6.5, r_out=16.0, bleed_half_x=3)
        d_mid = df[(df["sat_mult"] >= 3.0) & (df["sat_mult"] <= 15.0)]
        print(f"\n=== {prod} OUTER-HALO WING FIT (r=6.5..16, |dx|>3): N_all={len(df)}, N(3-15x)={len(d_mid)} ===")
        if len(d_mid) >= 3:
            print(
                f"  3-15x sat: mean=({d_mid['res_xi_mas'].mean():+6.1f},{d_mid['res_eta_mas'].mean():+6.1f}) "
                f"MAD=({1.4826*np.median(np.abs(d_mid['res_xi_mas'])):5.1f},{1.4826*np.median(np.abs(d_mid['res_eta_mas'])):5.1f}) "
                f"RMS=({np.sqrt(np.mean(d_mid['res_xi_mas']**2)):5.1f},{np.sqrt(np.mean(d_mid['res_eta_mas']**2)):5.1f}) mas"
            )
            print(d_mid.sort_values("sat_mult", ascending=False).to_string(index=False))


if __name__ == "__main__":
    main()
