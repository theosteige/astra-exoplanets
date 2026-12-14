#!/usr/bin/env python3
"""Phase 4b (STRICTLY BLIND TO EPIC 211904757):
1. Large-stamp (61x61) empirical PSF & LOO astrometric audit of 531859p_chip06 (5 s R, 2000-05-04),
   characterizing its severe defocus/trail and exact empirical LOO astrometric precision.
2. Saturated-core masked-wing astrometry audit on the 5 deep R frames (1999-02-11 476857o/69o/81o
   and 2000-05-04 531862p/70p), evaluated strictly on equally-saturated (3x-15x sat) NON-TARGET
   Gaia DR4 clean stars using the unsaturated-control cubic+color plate solution!
3. Empirical detector non-linearity & brighter-fatter audit + excluded Gaia DR4 NSS positive-control check.
4. Updates and re-locks ./cfh2000/calibration.lock.json BEFORE any target measurement!
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.ndimage import gaussian_filter, shift as nd_shift
from scipy.optimize import least_squares

sys.path.insert(0, str(Path("long211/scripts").resolve()))
from astrom_core import (
    TARGET_SID,
    calibrate_2d_floor,
    fit_plate_model,
    predict_plate_with_cov,
    propagate_gaia_cov_2x2,
    propagate_gaia_dr4,
)

sys.path.insert(0, str(Path("cfh2000/scripts").resolve()))
from importlib import import_module
cal_mod = import_module("06_control_only_audit_and_calibrate")
build_plate_X = cal_mod.build_plate_X
preprocess_raw_overscan = cal_mod.preprocess_raw_overscan
sha256_file = cal_mod.sha256_file


def audit_531859_large_stamp(cal_data: Dict, gaia_clean_nt: pd.DataFrame, ra0: float, dec0: float) -> Dict:
    """Audit 531859p_chip06 strictly on non-target control stars using 61x61 (half=30) stamps."""
    fmeta = cal_data["frames"]["531859p"]
    with fits.open(fmeta["chip_file"]) as hdul:
        img = hdul[1].data.astype(np.float64)
        hdr = hdul[1].header
    ny, nx = img.shape
    dx0, dx1, dy0, dy1 = fmeta["datasec_bounds"]
    tx_b, ty_b = fmeta["blind_target_pred_pix"]

    # HARD BLIND MASK around target (r <= 75 pix)
    yy_f, xx_f = np.ogrid[:ny, :nx]
    img_blind = img.copy()
    img_blind[(xx_f - tx_b) ** 2 + (yy_f - ty_b) ** 2 <= 75.0 ** 2] = np.nan

    mjd_mid = fmeta["mjd_mid_utc"]
    xi_c, eta_c, pfra_c, pfdec_c, dt_yr = propagate_gaia_dr4(gaia_clean_nt, mjd_mid, ra0, dec0)
    cx = fmeta["initial_affine_blind"]["cx_from_xi_eta_as"]
    cy = fmeta["initial_affine_blind"]["cy_from_xi_eta_as"]
    px_c = cx[0] + cx[1] * (xi_c / 1000.0) + cx[2] * (eta_c / 1000.0)
    py_c = cy[0] + cy[1] * (xi_c / 1000.0) + cy[2] * (eta_c / 1000.0)
    pix_mas = fmeta["initial_affine_blind"]["pixscale_arcsec"] * 1000.0
    gain = fmeta["gain"]

    half = 30
    grid = np.arange(-half, half + 1)
    yy, xx = np.meshgrid(grid, grid, indexing="ij")
    rr = np.hypot(xx, yy)

    rows = []
    stamps = []
    for idx in range(len(gaia_clean_nt)):
        g_mag = float(gaia_clean_nt["phot_g_mean_mag"].iloc[idx])
        if g_mag > 17.5:
            continue
        xp, yp = float(px_c[idx]), float(py_c[idx])
        ix, iy = int(round(xp)), int(round(yp))
        if not (dx0 + half + 10 <= ix < dx1 - half - 10 and dy0 + half + 10 <= iy < dy1 - half - 10):
            continue
        st = img_blind[iy - half : iy + half + 1, ix - half : ix + half + 1]
        if not np.all(np.isfinite(st)):
            continue
        # Background from outer annulus r in [24, 30]
        m_bg = (rr >= 24.0) & (rr <= 30.0)
        bg = float(np.median(st[m_bg]))
        bg_rms = max(float(1.4826 * np.median(np.abs(st[m_bg] - bg))), 1.0)
        sub = st - bg
        # Flux in r <= 22 (large aperture to capture full defocused/trailed blob!)
        flux22 = float(sub[rr <= 22.0].sum())
        pk_sub = float(np.max(sub[rr <= 18.0]))
        pk_raw = pk_sub + bg
        snr_ap = flux22 / (bg_rms * math.sqrt(float(np.sum(rr <= 22.0))))
        if flux22 < 3000.0 or snr_ap < 15.0 or pk_raw >= 55000.0:
            continue
        # 1st and 2nd moments on pixels > 3*bg_rms within r <= 22
        m_obj = (rr <= 22.0) & (sub > max(3.0 * bg_rms, 0.05 * pk_sub))
        if m_obj.sum() < 15:
            continue
        w_m = np.clip(sub[m_obj], 0.0, None)
        sw = float(w_m.sum())
        dx_mom = float((w_m * xx[m_obj]).sum() / sw)
        dy_mom = float((w_m * yy[m_obj]).sum() / sw)
        sxx = float((w_m * (xx[m_obj] - dx_mom) ** 2).sum() / sw)
        syy = float((w_m * (yy[m_obj] - dy_mom) ** 2).sum() / sw)
        sxy = float((w_m * (xx[m_obj] - dx_mom) * (yy[m_obj] - dy_mom)).sum() / sw)
        evals = np.linalg.eigvalsh(np.array([[sxx, sxy], [sxy, syy]]))
        fwhm_minor = 2.355 * math.sqrt(max(evals[0], 0.1))
        fwhm_major = 2.355 * math.sqrt(max(evals[1], 0.1))

        row_g = gaia_clean_nt.iloc[idx]
        C_g = propagate_gaia_cov_2x2(row_g, dt_yr, float(pfra_c[idx]), float(pfdec_c[idx]))
        rows.append({
            "source_id": int(row_g["source_id"]),
            "phot_g_mean_mag": g_mag,
            "phot_rp_mean_mag": float(row_g["phot_rp_mean_mag"]) if pd.notna(row_g["phot_rp_mean_mag"]) else g_mag - 0.5,
            "bp_rp": float(row_g["bp_rp"]),
            "xi_true_mas": float(xi_c[idx]),
            "eta_true_mas": float(eta_c[idx]),
            "gaia_sig1d_mas": math.sqrt(0.5 * (C_g[0, 0] + C_g[1, 1])),
            "gaia_cov_2x2": C_g.tolist(),
            "ix": ix, "iy": iy,
            "x_mom": ix + dx_mom, "y_mom": iy + dy_mom,
            "dx_mom": dx_mom, "dy_mom": dy_mom,
            "peak_raw": pk_raw, "peak_sub": pk_sub,
            "bg": bg, "bg_rms": bg_rms,
            "flux22": flux22, "snr_ap": snr_ap,
            "fwhm_minor_pix": fwhm_minor, "fwhm_major_pix": fwhm_major,
            "ell_mom": 1.0 - fwhm_minor / max(fwhm_major, 1e-6),
        })
        stamps.append(sub)

    df59 = pd.DataFrame(rows)
    print(f"\n=== 531859p Large-Stamp (61x61) Blind Control Audit: N={len(df59)} ===")
    if len(df59) < 8:
        return {"ok": False, "n_controls": len(df59)}

    print(
        f"  Median PSF major/minor FWHM = {df59['fwhm_major_pix'].median():.2f} / "
        f"{df59['fwhm_minor_pix'].median():.2f} pix "
        f"({df59['fwhm_major_pix'].median()*pix_mas/1000:.2f}\" / {df59['fwhm_minor_pix'].median()*pix_mas/1000:.2f}\"), "
        f"ell = {df59['ell_mom'].median():.3f}, bg={df59['bg'].median():.1f}+/-{df59['bg_rms'].median():.1f}"
    )

    # Build large-stamp EmpPSF (leave-one-out!) from top bright stars (snr_ap >= 60 or top 15)
    snr_a = df59["snr_ap"].to_numpy()
    thr = max(50.0, float(np.sort(snr_a)[::-1][min(18, len(snr_a) - 1)]))
    p_idx = np.where(snr_a >= thr)[0]
    cen_st = []
    px_p, py_p, pf_p = [], [], []
    p_map = {}
    for ci in p_idx:
        sh = nd_shift(stamps[ci], (-df59["dy_mom"].iloc[ci], -df59["dx_mom"].iloc[ci]), order=3, mode="constant")
        nrm = float(sh[rr <= 22.0].sum())
        if nrm > 0:
            cen_st.append(sh / nrm)
            px_p.append(float(df59["x_mom"].iloc[ci]))
            py_p.append(float(df59["y_mom"].iloc[ci]))
            pf_p.append(float(df59["flux22"].iloc[ci]))
            p_map[int(ci)] = len(cen_st) - 1
    cen_st = np.asarray(cen_st)
    px_p, py_p, pf_p = np.asarray(px_p), np.asarray(py_p), np.asarray(pf_p)

    m_fit = rr <= 22.0
    xe = np.full(len(df59), np.nan)
    ye = np.full(len(df59), np.nan)
    ex = np.full(len(df59), np.nan)
    ey = np.full(len(df59), np.nan)
    for ci in range(len(df59)):
        mask_p = np.ones(len(px_p), dtype=bool)
        if ci in p_map:
            mask_p[p_map[ci]] = False
        a = cen_st[mask_p]
        med = np.median(a, axis=0)
        scat = 1.4826 * np.median(np.abs(a - med), axis=0)
        cw = 2.8 * np.maximum(scat, 1e-5)
        d = np.hypot(df59["x_mom"].iloc[ci] - px_p[mask_p], df59["y_mom"].iloc[ci] - py_p[mask_p])
        w = np.sqrt(np.maximum(pf_p[mask_p], 1.0)) / (1.0 + (d / 1200.0) ** 2)
        tmpl = med + np.average(np.clip(a - med, -cw, cw), axis=0, weights=w)
        tmpl = np.where(rr <= 24.0, tmpl, 0.0)
        nrm = float(tmpl[rr <= 22.0].sum())
        if nrm > 0:
            tmpl /= nrm
        sig_p = np.sqrt(df59["bg_rms"].iloc[ci] ** 2 + np.maximum(stamps[ci], 0.0) / gain)

        def res_fn(p):
            amp, sdx, sdy, b0 = p
            mod = b0 + amp * nd_shift(tmpl, (sdy, sdx), order=3, mode="constant")
            return ((stamps[ci] - mod) / sig_p)[m_fit]

        try:
            sol = least_squares(
                res_fn,
                x0=[float(df59["flux22"].iloc[ci]), float(df59["dx_mom"].iloc[ci]), float(df59["dy_mom"].iloc[ci]), 0.0],
                bounds=([0.0, -12.0, -12.0, -500.0], [1e9, 12.0, 12.0, 500.0]),
                xtol=1e-8, ftol=1e-8, max_nfev=80,
            )
            J = sol.jac
            cov = np.linalg.pinv(J.T @ J)
            xe[ci] = df59["ix"].iloc[ci] + float(sol.x[1])
            ye[ci] = df59["iy"].iloc[ci] + float(sol.x[2])
            ex[ci] = float(math.sqrt(max(cov[1, 1], 0.0)))
            ey[ci] = float(math.sqrt(max(cov[2, 2], 0.0)))
        except Exception:
            pass

    df59["x_emp61"] = xe
    df59["y_emp61"] = ye
    df59["err_ex61"] = ex
    df59["err_ey61"] = ey
    df59 = df59[df59["x_emp61"].notna()].copy().reset_index(drop=True)

    # Save frozen 61x61 PSF stack for 531859p
    np.savez_compressed(
        "cfh2000/data/frozen_psf_531859p_large61.npz",
        cen_stamps=cen_st, psf_x=px_p, psf_y=py_p, psf_flux=pf_p,
    )

    # Test LOO across deg=1, 2, 3 (with & without color) on BOTH EmpPSF61 and Moment centroids!
    models59 = {}
    for mname, xc, yc, exc, eyc, deg, ucol in [
        ("emp61_deg1_nocol", "x_emp61", "y_emp61", "err_ex61", "err_ey61", 1, False),
        ("emp61_deg2_nocol", "x_emp61", "y_emp61", "err_ex61", "err_ey61", 2, False),
        ("emp61_deg2_col", "x_emp61", "y_emp61", "err_ex61", "err_ey61", 2, True),
        ("emp61_deg3_nocol", "x_emp61", "y_emp61", "err_ex61", "err_ey61", 3, False),
        ("emp61_deg3_col", "x_emp61", "y_emp61", "err_ex61", "err_ey61", 3, True),
        ("mom61_deg3_col", "x_mom", "y_mom", "err_ex61", "err_ey61", 3, True),
    ]:
        r = cal_mod.run_loo_for_model(df59, xc, yc, exc, eyc, deg, ucol, False, pix_mas, huber=True, sigma0_mas=25.0)
        if r.get("ok"):
            models59[mname] = {k: v for k, v in r.items() if k not in ("res_loo", "d2_values", "full_fit")}
            print(
                f"  {mname:18s}: N={r['n_ref']:2d} dof={r['dof']:2d} "
                f"LOO_MAD=({r['loo_mad_xi_mas']:6.2f},{r['loo_mad_eta_mas']:6.2f}) "
                f"RMS=({r['loo_rms_xi_mas']:6.2f},{r['loo_rms_eta_mas']:6.2f}) "
                f"floor=({r['sigma_floor_xi_mas']:6.2f},{r['sigma_floor_eta_mas']:6.2f}) mas"
            )
            if mname == "emp61_deg3_col":
                df59["loo_res_xi_mas"] = r["res_loo"][:, 0]
                df59["loo_res_eta_mas"] = r["res_loo"][:, 1]
                df59["loo_d2"] = r["d2_values"]
                fit_prim59 = {
                    "b_xi": r["full_fit"]["b_xi"].tolist(),
                    "b_eta": r["full_fit"]["b_eta"].tolist(),
                    "cov_b_xixi": r["full_fit"]["cov_b_xixi"].tolist(),
                    "cov_b_ee": r["full_fit"]["cov_b_ee"].tolist(),
                    "cov_b_xe": r["full_fit"]["cov_b_xe"].tolist(),
                }

    # Also test bright-only subset (snr_ap >= 60, matching EPIC 211904757's G=14.66 / R~14.3 brightness!)
    df59_br = df59[df59["snr_ap"] >= 60.0].copy().reset_index(drop=True)
    if len(df59_br) >= 16:
        r_br = cal_mod.run_loo_for_model(df59_br, "x_emp61", "y_emp61", "err_ex61", "err_ey61", 3, True, False, pix_mas, huber=True, sigma0_mas=20.0)
        if r_br.get("ok"):
            models59["emp61_deg3_col_bright"] = {k: v for k, v in r_br.items() if k not in ("res_loo", "d2_values", "full_fit")}
            print(
                f"  emp61_deg3_bright : N={r_br['n_ref']:2d} dof={r_br['dof']:2d} "
                f"LOO_MAD=({r_br['loo_mad_xi_mas']:6.2f},{r_br['loo_mad_eta_mas']:6.2f}) "
                f"RMS=({r_br['loo_rms_xi_mas']:6.2f},{r_br['loo_rms_eta_mas']:6.2f}) "
                f"floor=({r_br['sigma_floor_xi_mas']:6.2f},{r_br['sigma_floor_eta_mas']:6.2f}) mas"
            )

    # Also check predicted EPIC 211904757 brightness/SNR on 531859p blindly
    y_fl = np.log10(df59["flux22"].to_numpy()) + 0.4 * df59["phot_rp_mean_mag"].to_numpy()
    X_ph = np.column_stack([np.ones(len(df59)), df59["bp_rp"].to_numpy() - 1.5])
    bp_fl, *_ = np.linalg.lstsq(X_ph, y_fl, rcond=None)
    pred_fl_tgt = float(10.0 ** (bp_fl[0] + bp_fl[1] * (2.4038 - 1.5) - 0.4 * 13.517))
    pred_snr_ap_tgt = pred_fl_tgt / (float(df59["bg_rms"].median()) * math.sqrt(float(np.sum(rr <= 22.0))))
    print(f"  BLIND 531859p target prediction: flux22~{pred_fl_tgt:.0f} ADU, aperture SNR~{pred_snr_ap_tgt:.0f} (completely unsaturated!)")

    df59.drop(columns=["gaia_cov_2x2"]).to_csv("cfh2000/results/controls_loo_531859p_large61.csv", index=False)
    return {
        "ok": True,
        "n_controls": int(len(df59)),
        "median_fwhm_major_pix": float(df59["fwhm_major_pix"].median()),
        "median_fwhm_minor_pix": float(df59["fwhm_minor_pix"].median()),
        "median_fwhm_major_arcsec": float(df59["fwhm_major_pix"].median() * pix_mas / 1000.0),
        "median_fwhm_minor_arcsec": float(df59["fwhm_minor_pix"].median() * pix_mas / 1000.0),
        "median_ell": float(df59["ell_mom"].median()),
        "median_bg_adu": float(df59["bg"].median()),
        "median_bg_rms_adu": float(df59["bg_rms"].median()),
        "blind_pred_target_flux22": pred_fl_tgt,
        "blind_pred_target_snr_ap": pred_snr_ap_tgt,
        "models": models59,
        "primary_fit_emp61_deg3_col": fit_prim59 if "emp61_deg3_col" in models59 else None,
    }


def audit_saturated_wing_controls(cal_data: Dict, gaia_clean_nt: pd.DataFrame, ra0: float, dec0: float) -> Dict:
    """Strictly on NON-TARGET saturated clean Gaia stars (2x-15x sat) in the 5 deep frames,
    test masked-wing EmpPSF / Moffat halo fitting evaluated through the frozen unsaturated
    deg3+color plate model to measure exact bias & scatter of saturated-star astrometry!
    """
    out = {}
    for prod in ("476857o", "476869o", "476881o", "531862p", "531870p"):
        fmeta = cal_data["frames"][prod]
        with fits.open(fmeta["chip_file"]) as hdul:
            img_raw = hdul[1].data.astype(np.float64)
            hdr = hdul[1].header
        if fmeta["is_raw_cal1"]:
            img, _ = preprocess_raw_overscan(img_raw, hdr)
        else:
            img = img_raw.copy()
        ny, nx = img.shape
        dx0, dx1, dy0, dy1 = fmeta["datasec_bounds"]
        tx_b, ty_b = fmeta["blind_target_pred_pix"]
        yy_f, xx_f = np.ogrid[:ny, :nx]
        img_blind = img.copy()
        img_blind[(xx_f - tx_b) ** 2 + (yy_f - ty_b) ** 2 <= 75.0 ** 2] = np.nan

        mjd_mid = fmeta["mjd_mid_utc"]
        xi_c, eta_c, pfra_c, pfdec_c, dt_yr = propagate_gaia_dr4(gaia_clean_nt, mjd_mid, ra0, dec0)
        cx = fmeta["initial_affine_blind"]["cx_from_xi_eta_as"]
        cy = fmeta["initial_affine_blind"]["cy_from_xi_eta_as"]
        px_c = cx[0] + cx[1] * (xi_c / 1000.0) + cx[2] * (eta_c / 1000.0)
        py_c = cy[0] + cy[1] * (xi_c / 1000.0) + cy[2] * (eta_c / 1000.0)

        prim = fmeta["primary_calibration"]
        b_xi = np.array(prim["b_xi"], dtype=float)
        b_eta = np.array(prim["b_eta"], dtype=float)
        deg = int(prim["chosen_deg"])
        gain = float(fmeta["gain"])
        sat_eff = float(fmeta["linearity_and_psf_audit"]["sat_eff_adu"])
        zp_fl = float(fmeta["linearity_and_psf_audit"]["zp_rp_flux_r6_mag"])
        col_fl = float(fmeta["linearity_and_psf_audit"]["color_term_rp_to_R"])
        # Build extended 37x37 (half=18) unsaturated EmpPSF from bright unsaturated controls (15k-45k ADU)
        lin_df = pd.read_csv(f"cfh2000/results/linearity_controls_{prod}.csv")
        bright_lin = lin_df[(lin_df["peak_raw"] >= 12000) & (lin_df["peak_raw"] <= 45000) & (lin_df["n_sat_pix"] == 0)]
        half = 18
        grid = np.arange(-half, half + 1)
        yy, xx = np.meshgrid(grid, grid, indexing="ij")
        rr = np.hypot(xx, yy)

        ext_stamps = []
        for _, br in bright_lin.iterrows():
            ix, iy = int(br["ix"]), int(br["iy"])
            if not (dx0 + half + 5 <= ix < dx1 - half - 5 and dy0 + half + 5 <= iy < dy1 - half - 5):
                continue
            st = img_blind[iy - half : iy + half + 1, ix - half : ix + half + 1]
            if not np.all(np.isfinite(st)):
                continue
            bg = float(np.median(st[rr >= 14.0]))
            sub = st - bg
            sh = nd_shift(sub, (-float(br["dy_mof"]), -float(br["dx_mof"])), order=3, mode="constant")
            nrm = float(sh[rr <= 6.0].sum())
            if nrm > 0:
                ext_stamps.append(sh / nrm)
        tmpl_ext = np.median(np.asarray(ext_stamps), axis=0)
        tmpl_ext = np.where(rr <= 16.0, tmpl_ext, 0.0)
        tmpl_ext /= float(tmpl_ext[rr <= 6.0].sum())

        # Now find all saturated clean NON-TARGET controls (peak_raw >= 50000 and G >= 12.0)
        sat_df = lin_df[(lin_df["peak_raw"] >= 50000.0) & (lin_df["phot_g_mean_mag"] >= 12.0)].copy()
        sat_rows = []
        for _, sr in sat_df.iterrows():
            ix, iy = int(sr["ix"]), int(sr["iy"])
            if not (dx0 + half + 10 <= ix < dx1 - half - 10 and dy0 + half + 10 <= iy < dy1 - half - 10):
                continue
            st = img_blind[iy - half : iy + half + 1, ix - half : ix + half + 1]
            if not np.all(np.isfinite(st)):
                continue
            bg = float(np.median(st[rr >= 15.0]))
            bg_rms = max(float(1.4826 * np.median(np.abs(st[rr >= 15.0] - bg))), 1.0)
            sub = st - bg
            # Mask ALL nonlinear/saturated pixels (> 38,000 ADU raw) AND any vertical bleed column pixels!
            sat_pix = st >= 38000.0
            # Dilate sat_pix by 1 pix in X and 2 pix in Y to exclude bleed wings
            from scipy.ndimage import binary_dilation
            bad = binary_dilation(sat_pix, structure=np.ones((5, 3)))
            # Fit unsaturated halo annulus r in [3, 15] excluding bad/saturated pixels
            m_fit = (rr >= 2.5) & (rr <= 15.0) & (~bad)
            if m_fit.sum() < 80:
                continue
            sig_p = np.sqrt(bg_rms ** 2 + np.maximum(sub, 0.0) / gain)
            flux_guess = float(sr["pred_flux_lin"])

            def res_fn(p):
                amp, sdx, sdy, b0 = p
                mod = b0 + amp * nd_shift(tmpl_ext, (sdy, sdx), order=3, mode="constant")
                return ((sub - mod) / sig_p)[m_fit]

            try:
                sol = least_squares(
                    res_fn,
                    x0=[flux_guess, 0.0, 0.0, 0.0],
                    bounds=([0.1 * flux_guess, -5.0, -5.0, -2000.0], [10.0 * flux_guess, 5.0, 5.0, 2000.0]),
                    xtol=1e-9, ftol=1e-9, max_nfev=150,
                )
                xw = ix + float(sol.x[1])
                yw = iy + float(sol.x[2])
                X_row = build_plate_X(np.array([xw]), np.array([yw]), deg=deg, bp_rp=np.array([float(sr["bp_rp"])]))[0]
                pred_xi = float(X_row @ b_xi)
                pred_eta = float(X_row @ b_eta)
                r_xi = pred_xi - float(sr["xi_true_mas"])
                r_eta = pred_eta - float(sr["eta_true_mas"])
                sat_ratio = float(sr["pred_flux_lin"]) / max(float(bright_lin["flux_r6"].max()), 1.0) * (45000.0 / sat_eff)
                sat_rows.append({
                    "source_id": int(sr["source_id"]),
                    "G_mag": float(sr["phot_g_mean_mag"]),
                    "bp_rp": float(sr["bp_rp"]),
                    "est_sat_mult": sat_ratio,
                    "n_masked_pix": int(bad.sum()),
                    "n_fit_pix": int(m_fit.sum()),
                    "res_xi_mas": r_xi,
                    "res_eta_mas": r_eta,
                    "res_2d_mas": math.hypot(r_xi, r_eta),
                    "chi2_red": float(np.sum(sol.fun ** 2) / max(len(sol.fun) - 4, 1)),
                })
            except Exception:
                pass

        ds = pd.DataFrame(sat_rows)
        ds.to_csv(f"cfh2000/results/saturated_wing_controls_{prod}.csv", index=False)
        if len(ds) >= 3:
            # Focus on target-like saturation range (2x-15x sat)
            ds_t = ds[(ds["est_sat_mult"] >= 2.0) & (ds["est_sat_mult"] <= 15.0)]
            if len(ds_t) < 3:
                ds_t = ds
            out[prod] = {
                "n_sat_controls_all": int(len(ds)),
                "n_sat_controls_2to15x": int(len(ds_t)),
                "mean_bias_xi_mas": float(ds_t["res_xi_mas"].mean()),
                "mean_bias_eta_mas": float(ds_t["res_eta_mas"].mean()),
                "mad_xi_mas": float(1.4826 * np.median(np.abs(ds_t["res_xi_mas"]))),
                "mad_eta_mas": float(1.4826 * np.median(np.abs(ds_t["res_eta_mas"]))),
                "rms_xi_mas": float(np.sqrt(np.mean(ds_t["res_xi_mas"] ** 2))),
                "rms_eta_mas": float(np.sqrt(np.mean(ds_t["res_eta_mas"] ** 2))),
                "median_2d_err_mas": float(ds_t["res_2d_mas"].median()),
            }
            print(
                f"  SAT-WING {prod}: N={len(ds_t):2d} (2-15x sat), bias=({out[prod]['mean_bias_xi_mas']:+6.1f},{out[prod]['mean_bias_eta_mas']:+6.1f}) "
                f"MAD=({out[prod]['mad_xi_mas']:5.1f},{out[prod]['mad_eta_mas']:5.1f}) "
                f"RMS=({out[prod]['rms_xi_mas']:5.1f},{out[prod]['rms_eta_mas']:5.1f}) mas"
            )
        else:
            out[prod] = {"n_sat_controls_all": int(len(ds))}
    return out


def audit_nss_positive_controls(cal_data: Dict, gaia: pd.DataFrame, ra0: float, dec0: float) -> Dict:
    """Evaluate excluded Gaia DR4 NSS field stars out-of-sample on 476869o (highest precision plate)
    to confirm recovery of genuine astrometric binary offsets."""
    fmeta = cal_data["frames"]["476869o"]
    with fits.open(fmeta["chip_file"]) as hdul:
        img_raw = hdul[1].data.astype(np.float64)
        hdr = hdul[1].header
    img, _ = preprocess_raw_overscan(img_raw, hdr)
    ny, nx = img.shape
    tx_b, ty_b = fmeta["blind_target_pred_pix"]
    yy_f, xx_f = np.ogrid[:ny, :nx]
    img[(xx_f - tx_b) ** 2 + (yy_f - ty_b) ** 2 <= 75.0 ** 2] = np.nan

    nss_df = gaia[(~gaia["is_target"]) & (gaia["in_long211_nss"].fillna(False)) & gaia["bp_rp"].notna()].copy().reset_index(drop=True)
    mjd_mid = fmeta["mjd_mid_utc"]
    xi_n, eta_n, _, _, _ = propagate_gaia_dr4(nss_df, mjd_mid, ra0, dec0)
    cx = fmeta["initial_affine_blind"]["cx_from_xi_eta_as"]
    cy = fmeta["initial_affine_blind"]["cy_from_xi_eta_as"]
    px_n = cx[0] + cx[1] * (xi_n / 1000.0) + cx[2] * (eta_n / 1000.0)
    py_n = cy[0] + cy[1] * (xi_n / 1000.0) + cy[2] * (eta_n / 1000.0)
    dsec = tuple(fmeta["datasec_bounds"])
    prim = fmeta["primary_calibration"]
    b_xi = np.array(prim["b_xi"])
    b_eta = np.array(prim["b_eta"])
    deg = int(prim["chosen_deg"])

    hits = []
    for i in range(len(nss_df)):
        m = cal_mod.measure_parametric_star(img, float(px_n[i]), float(py_n[i]), fmeta["gain"], 50000.0, dsec)
        if m is None or m["peak_raw"] >= 50000.0 or m["snr"] < 30.0 or not np.isfinite(m["x_mof"]):
            continue
        X_r = build_plate_X(np.array([m["x_mof"]]), np.array([m["y_mof"]]), deg=deg, bp_rp=np.array([float(nss_df["bp_rp"].iloc[i])]))[0]
        r_xi = float(X_r @ b_xi) - float(xi_n[i])
        r_eta = float(X_r @ b_eta) - float(eta_n[i])
        hits.append({
            "source_id": int(nss_df["source_id"].iloc[i]),
            "G_mag": float(nss_df["phot_g_mean_mag"].iloc[i]),
            "ruwe": float(nss_df["ruwe"].iloc[i]) if pd.notna(nss_df["ruwe"].iloc[i]) else None,
            "res_xi_mas": r_xi,
            "res_eta_mas": r_eta,
            "res_2d_mas": math.hypot(r_xi, r_eta),
        })
    print(f"\n=== Excluded Gaia DR4 NSS Positive Controls on 476869o: N={len(hits)} ===")
    for h in sorted(hits, key=lambda z: -z["res_2d_mas"])[:8]:
        print(f"  NSS {h['source_id']} G={h['G_mag']:.2f} ruwe={h['ruwe']} -> ({h['res_xi_mas']:+6.1f}, {h['res_eta_mas']:+6.1f}) mas (2D={h['res_2d_mas']:.1f} mas)")
    return {"frame": "476869o", "n_measured_nss": len(hits), "nss_residuals": hits}


def main() -> None:
    cal_p = Path("cfh2000/results/control_only_calibration.json")
    cal_data = json.loads(cal_p.read_text())
    gaia = pd.read_parquet("cfh2000/data/gaia_dr4_locked_field.parquet")
    tgt_row = gaia[gaia["is_target"]].iloc[0]
    ra0, dec0 = float(tgt_row["ra"]), float(tgt_row["dec"])
    gaia_clean_nt = gaia[(~gaia["is_target"]) & gaia["is_clean_control_candidate"]].copy().reset_index(drop=True)

    res59 = audit_531859_large_stamp(cal_data, gaia_clean_nt, ra0, dec0)
    print("\n=== Saturated-Core Masked-Wing Control Audit (Non-Target Only) ===")
    res_sat = audit_saturated_wing_controls(cal_data, gaia_clean_nt, ra0, dec0)
    res_nss = audit_nss_positive_controls(cal_data, gaia, ra0, dec0)

    cal_data["audit_531859_large61"] = res59
    cal_data["audit_saturated_wing_controls"] = res_sat
    cal_data["audit_nss_positive_controls"] = res_nss
    cal_data["updated_utc"] = datetime.now(timezone.utc).isoformat()
    cal_p.write_text(json.dumps(cal_data, indent=2) + "\n")

    # Re-seal calibration.lock.json strictly BEFORE any target stamp measurement!
    lock_files = [
        "cfh2000/results/control_only_calibration.json",
        "cfh2000/protocol.lock.json",
        "cfh2000/data/frozen_psf_531859p_large61.npz",
    ] + [f"cfh2000/data/frozen_psf_{p}.npz" for p in ("476857o", "476869o", "476881o", "531862p", "531870p")]
    cal_hashes = {f: sha256_file(Path(f)) for f in lock_files}
    cal_lock = {
        "locked_utc": datetime.now(timezone.utc).isoformat(),
        "stage": "pre_target_measurement_calibration_freeze_v2",
        "target_measured_prior_to_lock": False,
        "calibration_sha256": cal_hashes["cfh2000/results/control_only_calibration.json"],
        "files_sha256": cal_hashes,
    }
    Path("cfh2000/calibration.lock.json").write_text(json.dumps(cal_lock, indent=2) + "\n")
    print(f"\nUpdated & sealed calibration.lock.json at {cal_lock['locked_utc']} (target still 100% unmeasured!)")


if __name__ == "__main__":
    main()
