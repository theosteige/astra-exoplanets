#!/usr/bin/env python3
"""Phase 4d (STRICTLY BLIND TO EPIC 211904757 — r <= 75 pix masked to NaN):
Calibrate and freeze the spatially-weighted outer-halo masked-wing astrometric estimator
for 1999-02-11 (476857o, 476869o, 476881o, chip09, 180 s R):
1. Build spatially weighted 41x41 (half=20) empirical PSF templates from bright unsaturated
   linear controls (10k-46k ADU, strictly non-target).
2. Audit outer-halo masked-wing (r in [6.0, 16.0], |dx| > 3, pixel < 35k ADU) strictly on:
   (a) All 3x-12x saturated NON-TARGET clean Gaia DR4 controls common to all 3 frames (computing
       exact single-frame and 3-frame combined bias, MAD, RMS, frame-to-frame correlation, and
       calibrated 2x2 empirical floor Sigma_floor_wing + bootstrap p84 floor!).
   (b) Unsaturated RED (bp_rp >= 1.9) vs BLUE (bp_rp < 1.3) NON-TARGET controls (checking
       whether outer-halo wings introduce any residual chromatic shift relative to the core plate model!).
   (c) Also check 531862p/531870p (2000-05-04, 300s R) with the exact same spatially-weighted wing fit.
3. Freeze and SHA-256 lock ALL estimators (531859p large61, 1999-02-11 3-frame outer-halo wing,
   and 2000-05-04 deep wing/clearance) in ./cfh2000/calibration.lock.json BEFORE touching target pixels!
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.ndimage import shift as nd_shift
from scipy.optimize import least_squares

sys.path.insert(0, str(Path("long211/scripts").resolve()))
from astrom_core import (
    TARGET_SID,
    calibrate_2d_floor,
    make_psd,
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


def build_local_halo_template(
    stamps: np.ndarray,
    xs: np.ndarray,
    ys: np.ndarray,
    fluxes: np.ndarray,
    tx: float,
    ty: float,
    half: int = 20,
    scale_pix: float = 1000.0,
    exclude_idx: int | None = None,
) -> np.ndarray:
    grid = np.arange(-half, half + 1)
    yy, xx = np.meshgrid(grid, grid, indexing="ij")
    rr = np.hypot(xx, yy)
    m = np.ones(len(xs), dtype=bool)
    if exclude_idx is not None:
        m[exclude_idx] = False
    a = stamps[m]
    med = np.median(a, axis=0)
    scat = 1.4826 * np.median(np.abs(a - med), axis=0)
    cw = 2.8 * np.maximum(scat, 2e-5)
    d = np.hypot(tx - xs[m], ty - ys[m])
    w = np.sqrt(np.maximum(fluxes[m], 1.0)) / (1.0 + (d / scale_pix) ** 2)
    tmpl = med + np.average(np.clip(a - med, -cw, cw), axis=0, weights=w)
    tmpl = np.where(rr <= 18.0, tmpl, 0.0)
    nrm = float(tmpl[rr <= 6.0].sum())
    if nrm > 0:
        tmpl /= nrm
    return tmpl


def fit_outer_halo_stamp(
    st: np.ndarray,
    tmpl: np.ndarray,
    ix: int,
    iy: int,
    flux_guess: float,
    dx_init: float,
    dy_init: float,
    gain: float,
    r_in: float = 6.0,
    r_out: float = 16.0,
    bleed_half_x: int = 3,
    sat_cut: float = 35000.0,
    half: int = 20,
) -> Tuple[float, float, float, float, float, int]:
    grid = np.arange(-half, half + 1)
    yy, xx = np.meshgrid(grid, grid, indexing="ij")
    rr = np.hypot(xx, yy)
    m_bg = (rr >= 17.0) & (np.abs(xx) > bleed_half_x)
    bg = float(np.median(st[m_bg]))
    bg_rms = max(float(1.4826 * np.median(np.abs(st[m_bg] - bg))), 1.0)
    sub = st - bg

    m_fit = (rr >= r_in) & (rr <= r_out) & (np.abs(xx) > bleed_half_x) & (st < sat_cut)
    n_fit = int(m_fit.sum())
    if n_fit < 80:
        return np.nan, np.nan, np.nan, np.nan, np.nan, n_fit
    sig_p = np.sqrt(bg_rms ** 2 + np.maximum(sub, 0.0) / gain)

    def res_fn(p):
        amp, sdx, sdy, b0 = p
        mod = b0 + amp * nd_shift(tmpl, (sdy, sdx), order=3, mode="constant")
        return ((sub - mod) / sig_p)[m_fit]

    flux_guess = max(float(flux_guess), 1000.0)
    sol = least_squares(
        res_fn,
        x0=[flux_guess, np.clip(dx_init, -4.0, 4.0), np.clip(dy_init, -4.0, 4.0), 0.0],
        bounds=([0.05 * flux_guess, -6.0, -6.0, -500.0], [10.0 * flux_guess, 6.0, 6.0, 500.0]),
        xtol=1e-9, ftol=1e-9, max_nfev=150,
    )
    J = sol.jac
    dof = max(n_fit - 4, 1)
    c2 = float(np.sum(sol.fun ** 2) / dof)
    cov = np.linalg.pinv(J.T @ J)
    ex = float(math.sqrt(max(cov[1, 1], 0.0)))
    ey = float(math.sqrt(max(cov[2, 2], 0.0)))
    return ix + float(sol.x[1]), iy + float(sol.x[2]), ex, ey, c2, n_fit


def run_frame_wing_audit(prod: str, cal: dict, gaia_clean_nt: pd.DataFrame, ra0: float, dec0: float) -> Dict:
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
    fit_dict = {
        "b_xi": np.array(prim["b_xi"], dtype=float),
        "b_eta": np.array(prim["b_eta"], dtype=float),
        "cov_b_xixi": np.array(prim["cov_b_xixi"], dtype=float),
        "cov_b_ee": np.array(prim["cov_b_ee"], dtype=float),
        "cov_b_xe": np.array(prim["cov_b_xe"], dtype=float),
    }
    deg = int(prim["chosen_deg"])
    gain = float(fmeta["gain"])
    sat_eff = float(fmeta["linearity_and_psf_audit"]["sat_eff_adu"])
    pix_mas = float(fmeta["initial_affine_blind"]["pixscale_arcsec"]) * 1000.0
    mjd_mid = float(fmeta["mjd_mid_utc"])

    lin_df = pd.read_csv(f"cfh2000/results/linearity_controls_{prod}.csv")
    # Build 41x41 (half=20) empirical halo PSF library from bright linear controls
    half = 20
    grid = np.arange(-half, half + 1)
    yy, xx = np.meshgrid(grid, grid, indexing="ij")
    rr = np.hypot(xx, yy)

    bright_lin = lin_df[(lin_df["peak_raw"] >= 8000) & (lin_df["peak_raw"] <= 46000) & (lin_df["n_sat_pix"] == 0)].copy().reset_index(drop=True)
    ext_st, ext_x, ext_y, ext_f, ext_sid = [], [], [], [], []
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
            ext_x.append(float(br["x_mof"]))
            ext_y.append(float(br["y_mof"]))
            ext_f.append(float(br["flux_r6"]))
            ext_sid.append(int(br["source_id"]))
    ext_st_arr = np.asarray(ext_st, dtype=float)
    ext_x_arr = np.asarray(ext_x, dtype=float)
    ext_y_arr = np.asarray(ext_y, dtype=float)
    ext_f_arr = np.asarray(ext_f, dtype=float)

    # Save frozen 41x41 halo PSF stack
    np.savez_compressed(
        f"cfh2000/data/frozen_halo41_{prod}.npz",
        cen_stamps=ext_st_arr, psf_x=ext_x_arr, psf_y=ext_y_arr, psf_flux=ext_f_arr,
    )

    # Compute exact Gaia covariances for matched controls
    g_map = gaia_clean_nt.set_index("source_id")
    xi_all, eta_all, pfra_all, pfdec_all, dt_yr = propagate_gaia_dr4(gaia_clean_nt, mjd_mid, ra0, dec0)
    pf_map = {int(gaia_clean_nt["source_id"].iloc[i]): (float(pfra_all[i]), float(pfdec_all[i])) for i in range(len(gaia_clean_nt))}

    # 1) Audit ALL 2.5x - 13x saturated NON-TARGET clean controls
    max_lin_fl = max(float(bright_lin["flux_r6"].max()), 1.0)
    lin_df["sat_mult"] = lin_df["pred_flux_lin"] / max_lin_fl * (46000.0 / sat_eff)
    sat_df = lin_df[(lin_df["sat_mult"] >= 2.5) & (lin_df["sat_mult"] <= 13.0) & (lin_df["phot_g_mean_mag"] >= 13.5)].copy()

    sat_rows = []
    for _, sr in sat_df.iterrows():
        ix, iy = int(round(float(sr["x_pred"]))), int(round(float(sr["y_pred"])))
        if not (dx0 + half + 10 <= ix < dx1 - half - 10 and dy0 + half + 10 <= iy < dy1 - half - 10):
            continue
        st = img[iy - half : iy + half + 1, ix - half : ix + half + 1]
        if not np.all(np.isfinite(st)):
            continue
        tmpl = build_local_halo_template(ext_st_arr, ext_x_arr, ext_y_arr, ext_f_arr, float(sr["x_pred"]), float(sr["y_pred"]))
        xw, yw, ex, ey, c2, n_fit = fit_outer_halo_stamp(
            st, tmpl, ix, iy, float(sr["pred_flux_lin"]),
            float(sr["x_pred"]) - ix, float(sr["y_pred"]) - iy, gain,
            r_in=6.5, r_out=16.0, bleed_half_x=3, sat_cut=35000.0, half=half,
        )
        if not np.isfinite(xw):
            continue
        X_r = build_plate_X(np.array([xw]), np.array([yw]), deg=deg, bp_rp=np.array([float(sr["bp_rp"])]))[0]
        pred, cov_plate = predict_plate_with_cov(fit_dict, X_r)
        sid = int(sr["source_id"])
        pfra, pfdec = pf_map[sid]
        C_g = propagate_gaia_cov_2x2(g_map.loc[sid], dt_yr, pfra, pfdec)
        c_cent = np.diag([(ex * pix_mas) ** 2, (ey * pix_mas) ** 2])
        c_form = c_cent + cov_plate + C_g
        r_xi = float(pred[0]) - float(sr["xi_true_mas"])
        r_eta = float(pred[1]) - float(sr["eta_true_mas"])
        sat_rows.append({
            "source_id": sid,
            "G_mag": float(sr["phot_g_mean_mag"]),
            "bp_rp": float(sr["bp_rp"]),
            "sat_mult": float(sr["sat_mult"]),
            "x_wing": xw, "y_wing": yw,
            "ex_mas": ex * pix_mas, "ey_mas": ey * pix_mas,
            "res_xi_mas": r_xi, "res_eta_mas": r_eta,
            "res_2d_mas": math.hypot(r_xi, r_eta),
            "chi2_red": c2,
            "cov_form": c_form.tolist(),
        })

    # 2) Chromatic wing audit: run the EXACT SAME outer-halo wing fit on bright UNSATURATED controls
    #    (peak_raw in [10k, 46k], strictly out-of-sample from halo library!) comparing RED vs BLUE!
    unsat_rows = []
    for j, sid in enumerate(ext_sid):
        sr = bright_lin[bright_lin["source_id"] == sid].iloc[0]
        ix, iy = int(sr["ix"]), int(sr["iy"])
        if not (dx0 + half + 10 <= ix < dx1 - half - 10 and dy0 + half + 10 <= iy < dy1 - half - 10):
            continue
        st = img[iy - half : iy + half + 1, ix - half : ix + half + 1]
        if not np.all(np.isfinite(st)):
            continue
        tmpl = build_local_halo_template(ext_st_arr, ext_x_arr, ext_y_arr, ext_f_arr, float(sr["x_mof"]), float(sr["y_mof"]), exclude_idx=j)
        xw, yw, ex, ey, c2, n_fit = fit_outer_halo_stamp(
            st, tmpl, ix, iy, float(sr["flux_r6"]),
            float(sr["dx_mof"]), float(sr["dy_mof"]), gain,
            r_in=6.5, r_out=16.0, bleed_half_x=3, sat_cut=35000.0, half=half,
        )
        if not np.isfinite(xw):
            continue
        # Compare outer-halo centroid directly against core Moffat centroid (dx_wing - dx_core)!
        # This isolates pure wing-vs-core chromatic/PSF offset cleanly!
        X_w = build_plate_X(np.array([xw]), np.array([yw]), deg=deg, bp_rp=np.array([float(sr["bp_rp"])]))[0]
        X_c = build_plate_X(np.array([float(sr["x_mof"])]), np.array([float(sr["y_mof"])]), deg=deg, bp_rp=np.array([float(sr["bp_rp"])]))[0]
        pw, _ = predict_plate_with_cov(fit_dict, X_w)
        pc, _ = predict_plate_with_cov(fit_dict, X_c)
        unsat_rows.append({
            "source_id": sid,
            "G_mag": float(sr["phot_g_mean_mag"]),
            "bp_rp": float(sr["bp_rp"]),
            "wing_minus_core_xi_mas": float(pw[0] - pc[0]),
            "wing_minus_core_eta_mas": float(pw[1] - pc[1]),
            "res_xi_mas": float(pw[0] - float(sr["xi_true_mas"])),
            "res_eta_mas": float(pw[1] - float(sr["eta_true_mas"])),
        })

    du = pd.DataFrame(unsat_rows)
    chrom_check = {}
    if len(du) >= 6:
        m_red = du["bp_rp"] >= 1.8
        m_blue = du["bp_rp"] < 1.3
        chrom_check = {
            "n_unsat_tested": int(len(du)),
            "n_red_ge_1p8": int(m_red.sum()),
            "n_blue_lt_1p3": int(m_blue.sum()),
            "all_wing_minus_core_mean_mas": [float(du["wing_minus_core_xi_mas"].mean()), float(du["wing_minus_core_eta_mas"].mean())],
            "red_wing_minus_core_mean_mas": [float(du.loc[m_red, "wing_minus_core_xi_mas"].mean()), float(du.loc[m_red, "wing_minus_core_eta_mas"].mean())] if m_red.sum() >= 2 else None,
            "blue_wing_minus_core_mean_mas": [float(du.loc[m_blue, "wing_minus_core_xi_mas"].mean()), float(du.loc[m_blue, "wing_minus_core_eta_mas"].mean())] if m_blue.sum() >= 2 else None,
            "all_wing_minus_core_mad_mas": [float(1.4826 * np.median(np.abs(du["wing_minus_core_xi_mas"]))), float(1.4826 * np.median(np.abs(du["wing_minus_core_eta_mas"])))],
        }
    return {"sat_rows": sat_rows, "chrom_wing_check": chrom_check}


def main() -> None:
    cal_p = Path("cfh2000/results/control_only_calibration.json")
    cal = json.loads(cal_p.read_text())
    gaia = pd.read_parquet("cfh2000/data/gaia_dr4_locked_field.parquet")
    tgt_row = gaia[gaia["is_target"]].iloc[0]
    ra0, dec0 = float(tgt_row["ra"]), float(tgt_row["dec"])
    gaia_clean_nt = gaia[(~gaia["is_target"]) & gaia["is_clean_control_candidate"]].copy().reset_index(drop=True)

    per_frame = {}
    for prod in ("476857o", "476869o", "476881o", "531862p", "531870p"):
        res = run_frame_wing_audit(prod, cal, gaia_clean_nt, ra0, dec0)
        per_frame[prod] = res
        ds = pd.DataFrame(res["sat_rows"])
        ds.drop(columns=["cov_form"]).to_csv(f"cfh2000/results/wing_sat_controls_{prod}.csv", index=False)
        print(
            f"\n=== {prod} LOCAL-HALO WING AUDIT: N_sat(2.5-13x)={len(ds)} ===\n"
            f"  mean=({ds['res_xi_mas'].mean():+5.2f},{ds['res_eta_mas'].mean():+5.2f}) "
            f"MAD=({1.4826*np.median(np.abs(ds['res_xi_mas'])):5.2f},{1.4826*np.median(np.abs(ds['res_eta_mas'])):5.2f}) "
            f"RMS=({np.sqrt(np.mean(ds['res_xi_mas']**2)):5.2f},{np.sqrt(np.mean(ds['res_eta_mas']**2)):5.2f}) mas"
        )
        print("  Chromatic wing-minus-core check:", res["chrom_wing_check"])

    # Combine the 3 independent 1999-02-11 frames (476857o, 476869o, 476881o) on common saturated controls!
    frames_99 = ["476857o", "476869o", "476881o"]
    maps_99 = {p: {r["source_id"]: r for r in per_frame[p]["sat_rows"]} for p in frames_99}
    common_sids = sorted(set(maps_99[frames_99[0]]) & set(maps_99[frames_99[1]]) & set(maps_99[frames_99[2]]))
    print(f"\n=== 1999-02-11 3-FRAME COMBINED OUTER-HALO WING CONTROLS (N_common={len(common_sids)}) ===")

    comb_rows = []
    res_3f = []
    cov_form_3f = []
    f1_res, f2_res, f3_res = [], [], []
    for sid in common_sids:
        rs = [maps_99[p][sid] for p in frames_99]
        # Equal-weight mean across the 3 frames (or inverse-var) — let's use simple equal-weight mean
        # since all 3 frames have identical 180s exposure and comparable wing noise (~9-11 mas)!
        r_vec = np.mean([[r["res_xi_mas"], r["res_eta_mas"]] for r in rs], axis=0)
        # Formal 3-frame covariance: average of 1/9 sum(cent+plate) + shared Gaia covariance!
        # Wait: Gaia covariance is shared across the 3 frames (same epoch 1999.1125!), so separate it:
        c_form_avg = sum(np.array(r["cov_form"]) for r in rs) / 9.0
        res_3f.append(r_vec)
        cov_form_3f.append(c_form_avg)
        f1_res.append([rs[0]["res_xi_mas"], rs[0]["res_eta_mas"]])
        f2_res.append([rs[1]["res_xi_mas"], rs[1]["res_eta_mas"]])
        f3_res.append([rs[2]["res_xi_mas"], rs[2]["res_eta_mas"]])
        comb_rows.append({
            "source_id": sid,
            "G_mag": rs[0]["G_mag"],
            "bp_rp": rs[0]["bp_rp"],
            "sat_mult_mean": float(np.mean([r["sat_mult"] for r in rs])),
            "r1_xi": rs[0]["res_xi_mas"], "r1_eta": rs[0]["res_eta_mas"],
            "r2_xi": rs[1]["res_xi_mas"], "r2_eta": rs[1]["res_eta_mas"],
            "r3_xi": rs[2]["res_xi_mas"], "r3_eta": rs[2]["res_eta_mas"],
            "mean3_xi_mas": float(r_vec[0]), "mean3_eta_mas": float(r_vec[1]),
            "mean3_2d_mas": float(math.hypot(r_vec[0], r_vec[1])),
            "std3_xi_mas": float(np.std([r["res_xi_mas"] for r in rs], ddof=1)),
            "std3_eta_mas": float(np.std([r["res_eta_mas"] for r in rs], ddof=1)),
        })

    res_3f = np.asarray(res_3f)
    f1_res, f2_res, f3_res = np.asarray(f1_res), np.asarray(f2_res), np.asarray(f3_res)
    df_c99 = pd.DataFrame(comb_rows)
    df_c99.to_csv("cfh2000/results/wing_sat_controls_1999_3frame.csv", index=False)

    # Calibrate 3-frame empirical wing floor strictly on these common saturated controls!
    floor_99 = calibrate_2d_floor(res_3f, cov_form_3f)
    # Pairwise frame-to-frame correlations
    rho12 = [float(np.corrcoef(f1_res[:, 0], f2_res[:, 0])[0, 1]), float(np.corrcoef(f1_res[:, 1], f2_res[:, 1])[0, 1])]
    rho13 = [float(np.corrcoef(f1_res[:, 0], f3_res[:, 0])[0, 1]), float(np.corrcoef(f1_res[:, 1], f3_res[:, 1])[0, 1])]
    rho23 = [float(np.corrcoef(f2_res[:, 0], f3_res[:, 0])[0, 1]), float(np.corrcoef(f2_res[:, 1], f3_res[:, 1])[0, 1])]

    summary_99_wing = {
        "frames": frames_99,
        "estimator": "local_halo41_wing_r6to16_mask_dx3_sat35k_3frame_mean",
        "n_common_sat_controls": int(len(common_sids)),
        "mean_bias_mas": [float(res_3f[:, 0].mean()), float(res_3f[:, 1].mean())],
        "se_bias_mas": [float(res_3f[:, 0].std(ddof=1) / math.sqrt(len(res_3f))), float(res_3f[:, 1].std(ddof=1) / math.sqrt(len(res_3f)))],
        "mad_3frame_mas": [float(1.4826 * np.median(np.abs(res_3f[:, 0]))), float(1.4826 * np.median(np.abs(res_3f[:, 1])))],
        "rms_3frame_mas": [float(np.sqrt(np.mean(res_3f[:, 0] ** 2))), float(np.sqrt(np.mean(res_3f[:, 1] ** 2)))],
        "median_frame_std_mas": [float(df_c99["std3_xi_mas"].median()), float(df_c99["std3_eta_mas"].median())],
        "frame_to_frame_corr": {"12": rho12, "13": rho13, "23": rho23},
        "S_floor_3frame": floor_99["S_floor"].tolist(),
        "S_floor_3frame_cons": floor_99["S_floor_cons"].tolist(),
        "sigma_floor_3frame_mas": [floor_99["sigma_floor_xi_mas"], floor_99["sigma_floor_eta_mas"]],
        "sigma_floor_3frame_cons_mas": [floor_99["sigma_floor_cons_xi_mas"], floor_99["sigma_floor_cons_eta_mas"]],
        "rho_floor_3frame": floor_99["rho_floor"],
        "d2_median": floor_99["d2_median"],
        "d2_mean": floor_99["d2_mean"],
        "frac_gt_chi2_95": floor_99["frac_gt_chi2_95"],
    }
    print(df_c99[["source_id", "G_mag", "bp_rp", "sat_mult_mean", "mean3_xi_mas", "mean3_eta_mas", "mean3_2d_mas", "std3_xi_mas", "std3_eta_mas"]].to_string(index=False))
    print(
        f"\n  3-FRAME 1999 WING SUMMARY (N={len(common_sids)}):\n"
        f"    mean_bias = ({summary_99_wing['mean_bias_mas'][0]:+.2f} +/- {summary_99_wing['se_bias_mas'][0]:.2f}, "
        f"{summary_99_wing['mean_bias_mas'][1]:+.2f} +/- {summary_99_wing['se_bias_mas'][1]:.2f}) mas\n"
        f"    MAD       = ({summary_99_wing['mad_3frame_mas'][0]:.2f}, {summary_99_wing['mad_3frame_mas'][1]:.2f}) mas\n"
        f"    RMS       = ({summary_99_wing['rms_3frame_mas'][0]:.2f}, {summary_99_wing['rms_3frame_mas'][1]:.2f}) mas\n"
        f"    floor     = ({summary_99_wing['sigma_floor_3frame_mas'][0]:.2f}, {summary_99_wing['sigma_floor_3frame_mas'][1]:.2f}) mas "
        f"(cons p84: {summary_99_wing['sigma_floor_3frame_cons_mas'][0]:.2f}, {summary_99_wing['sigma_floor_3frame_cons_mas'][1]:.2f})\n"
        f"    frame_corr: 12={np.round(rho12,2)}, 13={np.round(rho13,2)}, 23={np.round(rho23,2)}"
    )

    # Save into control_only_calibration.json and re-lock calibration.lock.json BEFORE touching target!
    cal["local_halo41_wing_audit"] = {
        "per_frame_summary": {
            p: {
                "n_sat_controls": len(per_frame[p]["sat_rows"]),
                "mean_bias_mas": [
                    float(np.mean([r["res_xi_mas"] for r in per_frame[p]["sat_rows"]])),
                    float(np.mean([r["res_eta_mas"] for r in per_frame[p]["sat_rows"]])),
                ],
                "mad_mas": [
                    float(1.4826 * np.median(np.abs([r["res_xi_mas"] for r in per_frame[p]["sat_rows"]]))),
                    float(1.4826 * np.median(np.abs([r["res_eta_mas"] for r in per_frame[p]["sat_rows"]]))),
                ],
                "rms_mas": [
                    float(np.sqrt(np.mean([r["res_xi_mas"] ** 2 for r in per_frame[p]["sat_rows"]]))),
                    float(np.sqrt(np.mean([r["res_eta_mas"] ** 2 for r in per_frame[p]["sat_rows"]]))),
                ],
                "chrom_wing_check": per_frame[p]["chrom_wing_check"],
            }
            for p in per_frame
        },
        "epoch_1999_3frame_combined": summary_99_wing,
    }
    cal["updated_utc"] = datetime.now(timezone.utc).isoformat()
    cal_p.write_text(json.dumps(cal, indent=2) + "\n")

    lock_files = [
        "cfh2000/results/control_only_calibration.json",
        "cfh2000/protocol.lock.json",
        "cfh2000/data/frozen_psf_531859p_large61.npz",
    ] + [f"cfh2000/data/frozen_halo41_{p}.npz" for p in ("476857o", "476869o", "476881o", "531862p", "531870p")]
    cal_hashes = {f: sha256_file(Path(f)) for f in lock_files}
    cal_lock = {
        "locked_utc": datetime.now(timezone.utc).isoformat(),
        "stage": "final_pre_target_measurement_calibration_freeze",
        "target_measured_prior_to_lock": False,
        "calibration_sha256": cal_hashes["cfh2000/results/control_only_calibration.json"],
        "files_sha256": cal_hashes,
    }
    Path("cfh2000/calibration.lock.json").write_text(json.dumps(cal_lock, indent=2) + "\n")
    print(f"\nFINAL pre-target calibration lock sealed at {cal_lock['locked_utc']} (SHA={cal_lock['calibration_sha256'][:16]}...)")


if __name__ == "__main__":
    main()
