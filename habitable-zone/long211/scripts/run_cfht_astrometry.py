#!/usr/bin/env python3
"""Run frozen CFHT 2007.86 astrometric epoch prediction test tied to Gaia DR4.

Verifies PROTOCOL.md SHA-256 lock prior to running. Performs:
  - Strict exact drop-one LOO calibration on clean non-target field stars
  - Color-matched red M-dwarf control evaluation (BP-RP >= 1.9)
  - 2D chromatic (DCR + lateral color) and distortion characterization
  - Full 2x2 empirical floor and per-frame correlation calibration
  - Target astrometric measurement across primary model and 10 pre-registered variants
  - Joint Gaia DR4 + CFHT covariance export for simulated orbits & likelihood ratios
"""

from __future__ import annotations

import json
import math
import sys
import warnings
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy import stats
from scipy.ndimage import shift as nd_shift
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
from astrom_core import (
    TARGET_SID,
    build_empirical_psf_template,
    build_plate_design,
    calibrate_2d_floor,
    extract_star_stamps_and_parametric,
    fit_empirical_psf_centroid,
    fit_plate_model,
    gaia_6p_cov_matrix,
    make_psd,
    predict_plate_with_cov,
    propagate_gaia_cov_2x2,
    propagate_gaia_dr4,
    sha256_file,
    theoretical_dcr_maunakea_i,
    timing_and_geometry,
    verify_protocol_lock,
)

warnings.filterwarnings("ignore")

ROOT = Path("long211")
RES_DIR = ROOT / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)


def local_plate_jacobian(fit: Dict, x_pix: float, y_pix: float, deg: int, bp_rp: Optional[float], amp_step: bool) -> np.ndarray:
    """Numerical 2x2 Jacobian d(xi, eta)/d(x_pix, y_pix) in mas/pix at (x_pix, y_pix)."""
    eps = 0.01
    x0 = build_plate_design(np.array([x_pix + eps, x_pix - eps]), np.array([y_pix, y_pix]), deg,
                            np.array([bp_rp, bp_rp]) if bp_rp is not None else None, amp_step)
    y0 = build_plate_design(np.array([x_pix, x_pix]), np.array([y_pix + eps, y_pix - eps]), deg,
                            np.array([bp_rp, bp_rp]) if bp_rp is not None else None, amp_step)
    dxi_dx = float((x0[0] @ fit["b_xi"] - x0[1] @ fit["b_xi"]) / (2.0 * eps))
    deta_dx = float((x0[0] @ fit["b_eta"] - x0[1] @ fit["b_eta"]) / (2.0 * eps))
    dxi_dy = float((y0[0] @ fit["b_xi"] - y0[1] @ fit["b_xi"]) / (2.0 * eps))
    deta_dy = float((y0[0] @ fit["b_eta"] - y0[1] @ fit["b_eta"]) / (2.0 * eps))
    return np.array([[dxi_dx, dxi_dy], [deta_dx, deta_dy]], dtype=float)


def centroid_cov_sky(J: np.ndarray, ex_pix: float, ey_pix: float, corr_xy: float = 0.0) -> np.ndarray:
    ex = ex_pix if np.isfinite(ex_pix) and ex_pix > 0 else 0.01
    ey = ey_pix if np.isfinite(ey_pix) and ey_pix > 0 else 0.01
    c = corr_xy if np.isfinite(corr_xy) else 0.0
    C_pix = np.array([[ex * ex, c * ex * ey], [c * ex * ey, ey * ey]], dtype=float)
    return J @ C_pix @ J.T


def load_and_measure_frame(
    exp: int,
    gaia_all: pd.DataFrame,
    trow: pd.Series,
    nss_set: set,
    snr_min: float = 25.0,
) -> Dict:
    """Load CFHT CCD03 frame, verify SHA-256, propagate Gaia DR4, and measure all clean stars + NSS + target."""
    fits_p = Path(f"external_pixels/211904757/cfht/{exp}_0.083333.fits")
    meta_p = fits_p.with_suffix(".json")
    meta = json.loads(meta_p.read_text())
    actual_sha = sha256_file(fits_p)
    assert actual_sha == meta["sha256"], f"SHA mismatch on {fits_p}"

    with fits.open(fits_p, memmap=False) as hdul:
        h0 = hdul[0].header
        h3 = hdul["ccd03"].header
        img = hdul["ccd03"].data.astype(float)

    ny, nx = img.shape
    gain = float(h3["GAIN"])
    mjd_start = float(h0["MJD-OBS"])
    exptime = float(h0["EXPTIME"])
    ra0, dec0 = float(trow["ra"]), float(trow["dec"])

    geom = timing_and_geometry(mjd_start, exptime, ra0, dec0)
    dcr_th = theoretical_dcr_maunakea_i(
        geom["tan_z"],
        pressure_mb=float(h0.get("PRESSURE", 616.1)),
        temp_c=float(h0.get("TEMPERAT", 1.56)),
        rel_humid_pct=float(h0.get("RELHUMID", 7.4)),
    )

    # Propagate all Gaia DR4 sources in 30' box to exact mid-exposure TCB
    xi_all, eta_all, pf_ra_all, pf_dec_all, dt_yr = propagate_gaia_dr4(gaia_all, geom["mjd_mid_utc"], ra0, dec0)
    gaia_f = gaia_all.copy()
    gaia_f["xi_gaia"] = xi_all
    gaia_f["eta_gaia"] = eta_all
    gaia_f["pf_ra"] = pf_ra_all
    gaia_f["pf_dec"] = pf_dec_all

    # Approximate pixel coords via header TAN WCS for footprint selection
    w_wcs = WCS(h3)
    ra_ep = ra0 + (xi_all / 3.6e6) / math.cos(math.radians(dec0))
    dec_ep = dec0 + (eta_all / 3.6e6)
    gx, gy = w_wcs.wcs_world2pix(ra_ep, dec_ep, 0)
    gaia_f["gx0"] = gx
    gaia_f["gy0"] = gy

    # Nearest-neighbor separation in Gaia DR4
    pts_all = np.c_[
        (gaia_f["ra"].to_numpy() - ra0) * math.cos(math.radians(dec0)) * 3600.0,
        (gaia_f["dec"].to_numpy() - dec0) * 3600.0,
    ]
    tree = cKDTree(pts_all)
    gaia_f["nn_sep_arcsec"] = tree.query(pts_all, k=2)[0][:, 1]

    # Propagated 1D Gaia DR4 error at 2007.86
    gaia_f["sig_gaia_1d_mas"] = np.hypot(
        np.hypot(gaia_f["ra_error"].fillna(99.0), abs(dt_yr) * gaia_f["pmra_error"].fillna(99.0)),
        np.hypot(gaia_f["dec_error"].fillna(99.0), abs(dt_yr) * gaia_f["pmdec_error"].fillna(99.0)),
    ) / math.sqrt(2.0)

    gaia_f["is_nss"] = gaia_f["source_id"].isin(nss_set)
    gaia_f["is_target"] = gaia_f["source_id"] == TARGET_SID

    in_ccd = (gx >= 55) & (gx <= nx - 55) & (gy >= 30) & (gy <= ny - 30)
    clean_gaia = (
        in_ccd
        & (~gaia_f["is_target"])
        & (~gaia_f["is_nss"])
        & gaia_f["astrometric_params"].isin([31, 95])
        & (~gaia_f["unreliable_astrometry"].fillna(True))
        & (gaia_f["blended"].fillna(0) == 0)
        & (gaia_f["ruwe"].fillna(99.0) < 1.25)
        & (gaia_f["ipd_frac_multi_peak"].fillna(99) == 0)
        & (gaia_f["astrometric_excess_noise"].fillna(99.0) < 0.5)
        & (gaia_f["sig_gaia_1d_mas"] < 3.0)
        & (gaia_f["nn_sep_arcsec"] > 4.0)
        & gaia_f["bp_rp"].notna()
    )
    nss_cand = (
        in_ccd
        & gaia_f["is_nss"]
        & (~gaia_f["is_target"])
        & gaia_f["astrometric_params"].isin([31, 95])
        & gaia_f["bp_rp"].notna()
        & (gaia_f["sig_gaia_1d_mas"] < 5.0)
    )
    cand = gaia_f[clean_gaia | nss_cand | gaia_f["is_target"]].copy().reset_index(drop=True)
    cand["role"] = np.where(cand["is_target"], "target", np.where(cand["is_nss"], "nss_check", "clean_ref"))

    # Measure parametric centroids & stamps
    meas = extract_star_stamps_and_parametric(img, cand["gx0"].to_numpy(), cand["gy0"].to_numpy(), gain=gain, half=12)
    keep_idx = []
    for i, r in enumerate(meas):
        if r is None or not np.isfinite(r["x_mof"]):
            continue
        if cand["role"].iloc[i] == "target":
            keep_idx.append(i)
            continue
        if r["snr"] >= snr_min and 1.8 <= r["fwhm_m"] <= 4.5:
            keep_idx.append(i)

    sub = cand.iloc[keep_idx].reset_index(drop=True)
    stamps = [meas[i]["stamp_sub"] for i in keep_idx]
    m_df = pd.DataFrame([{k: v for k, v in meas[i].items() if k != "stamp_sub"} for i in keep_idx])
    df = pd.concat([sub, m_df], axis=1)

    # Exact Gaia DR4 2x2 propagated covariance for every retained star
    gaia_covs = [
        propagate_gaia_cov_2x2(df.iloc[i], dt_yr, float(df["pf_ra"].iloc[i]), float(df["pf_dec"].iloc[i]))
        for i in range(len(df))
    ]
    df["gaia_sig_xi"] = [math.sqrt(c[0, 0]) for c in gaia_covs]
    df["gaia_sig_eta"] = [math.sqrt(c[1, 1]) for c in gaia_covs]

    # Build centered flux-normalized stamps for bright clean non-target stars (SNR >= 100) for EmpPSF
    psf_pool_idx = np.where((df["role"] == "clean_ref") & (df["snr"] >= 100.0))[0]
    cen_stamps = np.stack([
        nd_shift(stamps[j] / df["flux"].iloc[j], (-df["dy_mof"].iloc[j], -df["dx_mof"].iloc[j]), order=5, mode="constant")
        for j in psf_pool_idx
    ])
    psf_rx = df["x_mof"].iloc[psf_pool_idx].to_numpy()
    psf_ry = df["y_mof"].iloc[psf_pool_idx].to_numpy()
    psf_rf = df["flux"].iloc[psf_pool_idx].to_numpy()
    pool_pos = {int(idx): k for k, idx in enumerate(psf_pool_idx)}

    # Fit out-of-sample EmpPSF centroid for EVERY star (strictly excluding self if in pool, never including target/NSS!)
    x_psf, y_psf, ex_psf, ey_psf, cxy_psf, chi2_psf = [], [], [], [], [], []
    for i in range(len(df)):
        excl = pool_pos.get(i, None)
        tmpl = build_empirical_psf_template(
            cen_stamps, psf_rx, psf_ry, psf_rf,
            float(df["x_mof"].iloc[i]), float(df["y_mof"].iloc[i]),
            exclude_idx=excl, half=12, scale_pix=1000.0,
        )
        xp, yp, exp_x, exp_y, cxy, chi2r = fit_empirical_psf_centroid(
            stamps[i], tmpl, int(df["ix"].iloc[i]), int(df["iy"].iloc[i]),
            float(df["flux"].iloc[i]), float(df["dx_mof"].iloc[i]), float(df["dy_mof"].iloc[i]),
            float(df["bg_rms"].iloc[i]), gain=gain, half=12,
        )
        x_psf.append(xp); y_psf.append(yp)
        ex_psf.append(exp_x); ey_psf.append(exp_y)
        cxy_psf.append(cxy); chi2_psf.append(chi2r)

    df["x_psf"] = x_psf; df["y_psf"] = y_psf
    df["err_px"] = ex_psf; df["err_py"] = ey_psf
    df["corr_pxy"] = cxy_psf; df["psf_chi2_red"] = chi2_psf

    return {
        "exp": exp,
        "sha256": actual_sha,
        "shape": [ny, nx],
        "gain": gain,
        "airmass": float(h0["AIRMASS"]),
        "pressure_mb": float(h0["PRESSURE"]),
        "temp_c": float(h0["TEMPERAT"]),
        "rel_humid_pct": float(h0["RELHUMID"]),
        "geom": geom,
        "dcr_theory": dcr_th,
        "df": df,
        "gaia_covs": gaia_covs,
        "n_psf_pool": int(len(psf_pool_idx)),
    }


def evaluate_variant(
    f1: Dict,
    f2: Dict,
    name: str,
    cent_mode: str = "psf",
    deg: int = 3,
    use_color: bool = True,
    amp_step: bool = False,
    huber: bool = True,
    snr_cut: float = 40.0,
    ampB_only: bool = False,
) -> Dict:
    """Run exact drop-one LOO calibration & target measurement for a specified variant."""
    xc_map = {
        "psf": ("x_psf", "y_psf", "err_px", "err_py", "corr_pxy"),
        "moffat": ("x_mof", "y_mof", "err_mx", "err_my", None),
        "egauss": ("x_eg", "y_eg", "err_gx", "err_gy", None),
        "wingauss": ("x_win", "y_win", "err_mx", "err_my", None),
    }
    xc, yc, exc, eyc, cxyc = xc_map[cent_mode]

    per_frame = {}
    for fr in (f1, f2):
        df = fr["df"]
        ref_mask = (df["role"] == "clean_ref") & (df["snr"] >= snr_cut) & np.isfinite(df[xc]) & np.isfinite(df[yc])
        if ampB_only:
            ref_mask &= (df[xc] > 1056.0)
        ref_idx = np.where(ref_mask)[0]
        tgt_idx = int(np.where(df["role"] == "target")[0][0])
        nss_idx = np.where((df["role"] == "nss_check") & (df["snr"] >= 25.0) & np.isfinite(df[xc]))[0]

        rx = df[xc].iloc[ref_idx].to_numpy()
        ry = df[yc].iloc[ref_idx].to_numpy()
        rc = df["bp_rp"].iloc[ref_idx].to_numpy() if use_color else None
        rxi = df["xi_gaia"].iloc[ref_idx].to_numpy()
        reta = df["eta_gaia"].iloc[ref_idx].to_numpy()
        rex = df[exc].iloc[ref_idx].to_numpy() * 186.2
        rey = df[eyc].iloc[ref_idx].to_numpy() * 186.2
        rsig_g = df["sig_gaia_1d_mas"].iloc[ref_idx].to_numpy()
        base_w = 1.0 / (0.5 * (rex ** 2 + rey ** 2) + rsig_g ** 2 + 6.0 ** 2)

        X_all = build_plate_design(rx, ry, deg, rc, amp_step)
        full_fit = fit_plate_model(X_all, rxi, reta, base_w, huber=huber)

        # Exact drop-one LOO for every clean reference star in this frame
        loo_rows = []
        loo_res_list = []
        loo_cform_list = []
        loo_ccfht_list = []
        for k_pos, orig_i in enumerate(ref_idx):
            keep = np.ones(len(ref_idx), dtype=bool)
            keep[k_pos] = False
            fit_k = fit_plate_model(X_all[keep], rxi[keep], reta[keep], base_w[keep], huber=huber)
            pred, cov_plate = predict_plate_with_cov(fit_k, X_all[k_pos])
            J = local_plate_jacobian(
                fit_k, float(df[xc].iloc[orig_i]), float(df[yc].iloc[orig_i]),
                deg, float(df["bp_rp"].iloc[orig_i]) if use_color else None, amp_step,
            )
            cxy_val = float(df[cxyc].iloc[orig_i]) if cxyc is not None else 0.0
            cov_cent = centroid_cov_sky(J, float(df[exc].iloc[orig_i]), float(df[eyc].iloc[orig_i]), cxy_val)
            cov_cfht_form = cov_plate + cov_cent
            cov_gaia = fr["gaia_covs"][orig_i]
            cov_form = cov_cfht_form + cov_gaia
            true_v = np.array([float(df["xi_gaia"].iloc[orig_i]), float(df["eta_gaia"].iloc[orig_i])])
            res_v = pred - true_v
            loo_res_list.append(res_v)
            loo_cform_list.append(cov_form)
            loo_ccfht_list.append(cov_cfht_form)
            loo_rows.append({
                "source_id": int(df["source_id"].iloc[orig_i]),
                "phot_g_mean_mag": float(df["phot_g_mean_mag"].iloc[orig_i]),
                "bp_rp": float(df["bp_rp"].iloc[orig_i]),
                "parallax": float(df["parallax"].iloc[orig_i]),
                "ruwe": float(df["ruwe"].iloc[orig_i]),
                "snr": float(df["snr"].iloc[orig_i]),
                "x_pix": float(df[xc].iloc[orig_i]),
                "y_pix": float(df[yc].iloc[orig_i]),
                "res_xi": float(res_v[0]),
                "res_eta": float(res_v[1]),
                "pred_xi": float(pred[0]),
                "pred_eta": float(pred[1]),
                "gaia_xi": float(true_v[0]),
                "gaia_eta": float(true_v[1]),
                "cov_cfht_form": cov_cfht_form,
                "cov_gaia": cov_gaia,
                "cov_form": cov_form,
            })

        # Calibrate single-frame empirical floor strictly on LOO residuals
        cal_1f = calibrate_2d_floor(np.array(loo_res_list), loo_cform_list)

        # Evaluate target strictly out-of-sample (never in ref_idx!)
        xt_row = build_plate_design(
            np.array([float(df[xc].iloc[tgt_idx])]),
            np.array([float(df[yc].iloc[tgt_idx])]),
            deg,
            np.array([float(df["bp_rp"].iloc[tgt_idx])]) if use_color else None,
            amp_step,
        )[0]
        t_pred, t_cov_plate = predict_plate_with_cov(full_fit, xt_row)
        Jt = local_plate_jacobian(
            full_fit, float(df[xc].iloc[tgt_idx]), float(df[yc].iloc[tgt_idx]),
            deg, float(df["bp_rp"].iloc[tgt_idx]) if use_color else None, amp_step,
        )
        t_cxy = float(df[cxyc].iloc[tgt_idx]) if cxyc is not None else 0.0
        t_cov_cent = centroid_cov_sky(Jt, float(df[exc].iloc[tgt_idx]), float(df[eyc].iloc[tgt_idx]), t_cxy)
        t_cov_cfht_form = t_cov_plate + t_cov_cent
        t_cov_gaia = fr["gaia_covs"][tgt_idx]
        t_true = np.array([float(df["xi_gaia"].iloc[tgt_idx]), float(df["eta_gaia"].iloc[tgt_idx])])
        t_res = t_pred - t_true

        # Also evaluate NSS check stars strictly out-of-sample
        nss_out = []
        for ni in nss_idx:
            xn_row = build_plate_design(
                np.array([float(df[xc].iloc[ni])]),
                np.array([float(df[yc].iloc[ni])]),
                deg,
                np.array([float(df["bp_rp"].iloc[ni])]) if use_color else None,
                amp_step,
            )[0]
            np_pred, np_cov_p = predict_plate_with_cov(full_fit, xn_row)
            n_true = np.array([float(df["xi_gaia"].iloc[ni]), float(df["eta_gaia"].iloc[ni])])
            nss_out.append({
                "source_id": int(df["source_id"].iloc[ni]),
                "phot_g_mean_mag": float(df["phot_g_mean_mag"].iloc[ni]),
                "bp_rp": float(df["bp_rp"].iloc[ni]),
                "res_xi": float(np_pred[0] - n_true[0]),
                "res_eta": float(np_pred[1] - n_true[1]),
            })

        # Extract color & amp coefficients with SE if present
        coef_info = {}
        idx_col = X_all.shape[1] - (2 if (use_color and amp_step) else (1 if use_color else 0))
        if use_color:
            coef_info["c_slope_xi"] = float(full_fit["b_xi"][idx_col])
            coef_info["c_slope_xi_se"] = float(math.sqrt(full_fit["cov_b_xixi"][idx_col, idx_col]))
            coef_info["c_slope_eta"] = float(full_fit["b_eta"][idx_col])
            coef_info["c_slope_eta_se"] = float(math.sqrt(full_fit["cov_b_ee"][idx_col, idx_col]))
        if amp_step:
            coef_info["amp_step_xi"] = float(full_fit["b_xi"][-1])
            coef_info["amp_step_xi_se"] = float(math.sqrt(full_fit["cov_b_xixi"][-1, -1]))
            coef_info["amp_step_eta"] = float(full_fit["b_eta"][-1])
            coef_info["amp_step_eta_se"] = float(math.sqrt(full_fit["cov_b_ee"][-1, -1]))

        per_frame[fr["exp"]] = {
            "n_ref": int(len(ref_idx)),
            "dof": int(full_fit["dof"]),
            "coef_info": coef_info,
            "cal_1f": cal_1f,
            "loo_rows": loo_rows,
            "target": {
                "x_pix": float(df[xc].iloc[tgt_idx]),
                "y_pix": float(df[yc].iloc[tgt_idx]),
                "peak": float(df["peak"].iloc[tgt_idx]),
                "snr": float(df["snr"].iloc[tgt_idx]),
                "fwhm_m_arcsec": float(df["fwhm_m"].iloc[tgt_idx] * 0.1862),
                "psf_chi2_red": float(df["psf_chi2_red"].iloc[tgt_idx]),
                "pred_mas": t_pred,
                "gaia_mas": t_true,
                "res_mas": t_res,
                "cov_plate": t_cov_plate,
                "cov_cent": t_cov_cent,
                "cov_cfht_form": t_cov_cfht_form,
                "cov_gaia": t_cov_gaia,
                "cov_1f_tot": t_cov_cfht_form + cal_1f["S_floor"] + t_cov_gaia,
            },
            "nss_checks": nss_out,
        }

    # Combine common LOO controls across BOTH frames (using per-frame inverse-variance weights)
    r1_map = {r["source_id"]: r for r in per_frame[955441]["loo_rows"]}
    r2_map = {r["source_id"]: r for r in per_frame[955442]["loo_rows"]}
    common_sids = sorted(set(r1_map.keys()) & set(r2_map.keys()))

    S1_f = per_frame[955441]["cal_1f"]["S_floor"]
    S2_f = per_frame[955442]["cal_1f"]["S_floor"]

    comb_rows = []
    comb_res = []
    comb_cform = []
    r1_arr, r2_arr = [], []
    for sid in common_sids:
        a, b = r1_map[sid], r2_map[sid]
        C1_w = a["cov_cfht_form"] + S1_f
        C2_w = b["cov_cfht_form"] + S2_f
        P1, P2 = np.linalg.inv(C1_w), np.linalg.inv(C2_w)
        W_sum_inv = np.linalg.inv(P1 + P2)
        W1 = W_sum_inv @ P1
        W2 = W_sum_inv @ P2
        v1 = np.array([a["res_xi"], a["res_eta"]])
        v2 = np.array([b["res_xi"], b["res_eta"]])
        v_comb = W1 @ v1 + W2 @ v2
        # Formal 2-frame CFHT covariance (excluding floor) + shared Gaia DR4 covariance
        C_cfht_form = W1 @ a["cov_cfht_form"] @ W1.T + W2 @ b["cov_cfht_form"] @ W2.T
        C_gaia_avg = 0.5 * (a["cov_gaia"] + b["cov_gaia"])
        C_form_2f = C_cfht_form + C_gaia_avg
        comb_res.append(v_comb)
        comb_cform.append(C_form_2f)
        r1_arr.append(v1)
        r2_arr.append(v2)
        comb_rows.append({
            "source_id": sid,
            "phot_g_mean_mag": a["phot_g_mean_mag"],
            "bp_rp": a["bp_rp"],
            "parallax": a["parallax"],
            "ruwe": a["ruwe"],
            "snr_1": a["snr"],
            "snr_2": b["snr"],
            "x_1": a["x_pix"], "y_1": a["y_pix"],
            "x_2": b["x_pix"], "y_2": b["y_pix"],
            "res1_xi": float(v1[0]), "res1_eta": float(v1[1]),
            "res2_xi": float(v2[0]), "res2_eta": float(v2[1]),
            "res_comb_xi": float(v_comb[0]), "res_comb_eta": float(v_comb[1]),
            "sig_form_xi": float(math.sqrt(C_form_2f[0, 0])),
            "sig_form_eta": float(math.sqrt(C_form_2f[1, 1])),
        })

    comb_res_arr = np.array(comb_res)
    r1_arr = np.array(r1_arr)
    r2_arr = np.array(r2_arr)

    # Calibrate 2-frame empirical floor directly on strict-LOO 2-frame residuals!
    cal_2f = calibrate_2d_floor(comb_res_arr, comb_cform)

    # Compute per-control calibrated Mahalanobis d^2 and add to comb_rows
    for i, row in enumerate(comb_rows):
        C_tot = comb_cform[i] + cal_2f["S_floor"]
        v = comb_res_arr[i]
        d2 = float(v @ np.linalg.inv(C_tot) @ v)
        row["sig_cal_xi"] = float(math.sqrt(C_tot[0, 0]))
        row["sig_cal_eta"] = float(math.sqrt(C_tot[1, 1]))
        row["mahal_d2"] = d2
        row["mahal_sigma"] = math.sqrt(d2)

    # Explicit per-frame repeatability and cross-frame covariance decomposition
    diff_arr = (r1_arr - r2_arr) / math.sqrt(2.0)
    S_uncorr = np.cov(diff_arr.T, ddof=1)
    S_12 = (r1_arr.T @ r2_arr) / len(r1_arr)
    rho_12_xi = float(np.corrcoef(r1_arr[:, 0], r2_arr[:, 0])[0, 1])
    rho_12_eta = float(np.corrcoef(r1_arr[:, 1], r2_arr[:, 1])[0, 1])

    # Color-matched red control subset check (BP-RP >= 1.9)
    red_mask = np.array([r["bp_rp"] >= 1.9 for r in comb_rows])
    red_res = comb_res_arr[red_mask]
    red_d2 = np.array([r["mahal_d2"] for r in comb_rows])[red_mask]
    red_stats = {
        "n_red": int(red_mask.sum()),
        "bprp_min": float(min(r["bp_rp"] for r in comb_rows if r["bp_rp"] >= 1.9)) if red_mask.any() else np.nan,
        "bprp_max": float(max(r["bp_rp"] for r in comb_rows if r["bp_rp"] >= 1.9)) if red_mask.any() else np.nan,
        "mean_xi_mas": float(np.mean(red_res[:, 0])) if red_mask.any() else np.nan,
        "mean_eta_mas": float(np.mean(red_res[:, 1])) if red_mask.any() else np.nan,
        "sem_xi_mas": float(np.std(red_res[:, 0], ddof=1) / math.sqrt(len(red_res))) if len(red_res) > 1 else np.nan,
        "sem_eta_mas": float(np.std(red_res[:, 1], ddof=1) / math.sqrt(len(red_res))) if len(red_res) > 1 else np.nan,
        "median_xi_mas": float(np.median(red_res[:, 0])) if red_mask.any() else np.nan,
        "median_eta_mas": float(np.median(red_res[:, 1])) if red_mask.any() else np.nan,
        "mad_xi_mas": float(1.4826 * np.median(np.abs(red_res[:, 0]))) if red_mask.any() else np.nan,
        "mad_eta_mas": float(1.4826 * np.median(np.abs(red_res[:, 1]))) if red_mask.any() else np.nan,
        "rms_xi_mas": float(math.sqrt(np.mean(red_res[:, 0] ** 2))) if red_mask.any() else np.nan,
        "rms_eta_mas": float(math.sqrt(np.mean(red_res[:, 1] ** 2))) if red_mask.any() else np.nan,
        "mahal_d2_median": float(np.median(red_d2)) if red_mask.any() else np.nan,
        "mahal_d2_mean": float(np.mean(red_d2)) if red_mask.any() else np.nan,
    }

    # Combine Target across both frames identically to controls!
    t1, t2 = per_frame[955441]["target"], per_frame[955442]["target"]
    C1_tw = t1["cov_cfht_form"] + S1_f
    C2_tw = t2["cov_cfht_form"] + S2_f
    P1t, P2t = np.linalg.inv(C1_tw), np.linalg.inv(C2_tw)
    W_t_inv = np.linalg.inv(P1t + P2t)
    W1t = W_t_inv @ P1t
    W2t = W_t_inv @ P2t
    t_res_comb = W1t @ t1["res_mas"] + W2t @ t2["res_mas"]
    t_pred_comb = W1t @ t1["pred_mas"] + W2t @ t2["pred_mas"]
    t_gaia_comb = W1t @ t1["gaia_mas"] + W2t @ t2["gaia_mas"]
    t_cov_cfht_form = W1t @ t1["cov_cfht_form"] @ W1t.T + W2t @ t2["cov_cfht_form"] @ W2t.T
    t_cov_gaia = 0.5 * (t1["cov_gaia"] + t2["cov_gaia"])
    t_cov_C = t_cov_cfht_form + cal_2f["S_floor"]
    t_cov_C_cons = t_cov_cfht_form + cal_2f["S_floor_cons"]
    t_cov_d = t_cov_C + t_cov_gaia
    t_cov_d_cons = t_cov_C_cons + t_cov_gaia

    d2_tgt = float(t_res_comb @ np.linalg.inv(t_cov_d) @ t_res_comb)
    d2_tgt_cons = float(t_res_comb @ np.linalg.inv(t_cov_d_cons) @ t_res_comb)
    p_tgt = float(math.exp(-0.5 * d2_tgt))  # exact survival function of chi2(df=2)
    p_tgt_cons = float(math.exp(-0.5 * d2_tgt_cons))
    emp_pct = float(100.0 * np.mean(cal_2f["d2_values"] <= d2_tgt))

    # Cross-check covariance via explicit per-frame decomposition (Sigma_1, Sigma_2, Sigma_12)
    C_emp_decomp = (
        W1t @ (t1["cov_cfht_form"] + S1_f) @ W1t.T
        + W2t @ (t2["cov_cfht_form"] + S2_f) @ W2t.T
        + W1t @ S_12 @ W2t.T
        + W2t @ S_12.T @ W1t.T
    )
    C_emp_decomp = make_psd(C_emp_decomp, min_eig=1.0)

    return {
        "name": name,
        "config": dict(cent_mode=cent_mode, deg=deg, use_color=use_color, amp_step=amp_step, huber=huber, snr_cut=snr_cut, ampB_only=ampB_only),
        "n_common_controls": int(len(common_sids)),
        "per_frame": per_frame,
        "cal_2f": cal_2f,
        "red_controls": red_stats,
        "repeatability": {
            "diff_sqrt2_mad_xi_mas": float(1.4826 * np.median(np.abs(diff_arr[:, 0]))),
            "diff_sqrt2_mad_eta_mas": float(1.4826 * np.median(np.abs(diff_arr[:, 1]))),
            "diff_sqrt2_rms_xi_mas": float(math.sqrt(np.mean(diff_arr[:, 0] ** 2))),
            "diff_sqrt2_rms_eta_mas": float(math.sqrt(np.mean(diff_arr[:, 1] ** 2))),
            "loo_2f_mad_xi_mas": float(1.4826 * np.median(np.abs(comb_res_arr[:, 0]))),
            "loo_2f_mad_eta_mas": float(1.4826 * np.median(np.abs(comb_res_arr[:, 1]))),
            "loo_2f_rms_xi_mas": float(math.sqrt(np.mean(comb_res_arr[:, 0] ** 2))),
            "loo_2f_rms_eta_mas": float(math.sqrt(np.mean(comb_res_arr[:, 1] ** 2))),
            "rho_frame1_frame2_xi": rho_12_xi,
            "rho_frame1_frame2_eta": rho_12_eta,
            "S_uncorr_mas2": S_uncorr.tolist(),
            "S_12_mas2": S_12.tolist(),
        },
        "target_combined": {
            "epoch_jyr_tcb": 0.5 * (f1["geom"]["epoch_jyr_tcb"] + f2["geom"]["epoch_jyr_tcb"]),
            "dt_yr_from_2017_5": 0.5 * (f1["geom"]["dt_yr_from_2017_5"] + f2["geom"]["dt_yr_from_2017_5"]),
            "w1_matrix": W1t.tolist(),
            "w2_matrix": W2t.tolist(),
            "pred_tan_mas": t_pred_comb.tolist(),
            "gaia6p_tan_mas": t_gaia_comb.tolist(),
            "offset_obs_minus_gaia6p_mas": t_res_comb.tolist(),
            "frame_diff_955441_minus_955442_mas": (t1["res_mas"] - t2["res_mas"]).tolist(),
            "sigma_C_mas": [math.sqrt(t_cov_C[0, 0]), math.sqrt(t_cov_C[1, 1])],
            "rho_C": float(t_cov_C[0, 1] / math.sqrt(t_cov_C[0, 0] * t_cov_C[1, 1])),
            "sigma_d_mas": [math.sqrt(t_cov_d[0, 0]), math.sqrt(t_cov_d[1, 1])],
            "rho_d": float(t_cov_d[0, 1] / math.sqrt(t_cov_d[0, 0] * t_cov_d[1, 1])),
            "sigma_d_cons_mas": [math.sqrt(t_cov_d_cons[0, 0]), math.sqrt(t_cov_d_cons[1, 1])],
            "sigma_decomp_check_mas": [math.sqrt(C_emp_decomp[0, 0]), math.sqrt(C_emp_decomp[1, 1])],
            "cov_cfht_form_mas2": t_cov_cfht_form.tolist(),
            "cov_floor_mas2": cal_2f["S_floor"].tolist(),
            "cov_floor_cons_mas2": cal_2f["S_floor_cons"].tolist(),
            "cov_C_mas2": t_cov_C.tolist(),
            "cov_C_cons_mas2": t_cov_C_cons.tolist(),
            "cov_gaia_prop_mas2": t_cov_gaia.tolist(),
            "cov_d_mas2": t_cov_d.tolist(),
            "cov_d_cons_mas2": t_cov_d_cons.tolist(),
            "cov_decomp_check_mas2": C_emp_decomp.tolist(),
            "mahal_d2": d2_tgt,
            "mahal_sigma": math.sqrt(d2_tgt),
            "p_value_chi2_2": p_tgt,
            "mahal_d2_cons": d2_tgt_cons,
            "mahal_sigma_cons": math.sqrt(d2_tgt_cons),
            "p_value_chi2_2_cons": p_tgt_cons,
            "control_percentile_d2": emp_pct,
        },
        "controls_df": pd.DataFrame(comb_rows),
    }


def build_joint_gaia_cfht_covariance(primary: Dict, f1: Dict, f2: Dict, target_json: Dict) -> Dict:
    """Build exact joint Gaia DR4 (47-transit calibrated & static 6p) + CFHT 2007.86 covariance bundle."""
    tr = pd.read_csv("astrom211/results/target_transits.csv")
    diag = json.loads(Path("astrom211/results/diagnostics_summary.json").read_text())
    sig_floor_g = float(diag["calibration"]["sigma_floor_cal_mas"])

    # Reconstruct exact 47x6 Gaia DR4 transit design matrix matching astrom211/run_diagnostics.py:
    # beta = [d_ra*, d_dec, plx, pmra, pmdec, d_pseudocolour]
    spsi = tr["sin_psi"].to_numpy(dtype=float)
    cpsi = tr["cos_psi"].to_numpy(dtype=float)
    t_yr = tr["t_yr"].to_numpy(dtype=float)
    pf_al = tr["pf_al"].to_numpy(dtype=float)
    cf_al = tr["cf_al"].to_numpy(dtype=float)
    X_G = np.column_stack([spsi, cpsi, pf_al, t_yr * spsi, t_yr * cpsi, cf_al])

    err_raw = tr["err_al"].to_numpy(dtype=float)
    var_cal = err_raw ** 2 + sig_floor_g ** 2
    W_G = 1.0 / var_cal  # diagonal of C_G^{-1}
    XtWX_G = (X_G * W_G[:, None]).T @ X_G
    Sigma_beta_G_cal = np.linalg.inv(XtWX_G)

    # Compare against static GaiaSource 6x6 covariance
    t_ser = pd.Series(target_json)
    Sigma_beta_G_cat = gaia_6p_cov_matrix(t_ser)

    # CFHT 2x6 design matrix X_C mapping Gaia 6p parameters -> (xi_CFHT, eta_CFHT) at 2007.857773
    dt_c = 0.5 * (f1["geom"]["dt_yr_from_2017_5"] + f2["geom"]["dt_yr_from_2017_5"])
    pf_ra_c = 0.5 * (f1["geom"]["parallax_factor_ra"] + f2["geom"]["parallax_factor_ra"])
    pf_dec_c = 0.5 * (f1["geom"]["parallax_factor_dec"] + f2["geom"]["parallax_factor_dec"])
    X_C = np.array([
        [1.0, 0.0, pf_ra_c, dt_c, 0.0, 0.0],
        [0.0, 1.0, pf_dec_c, 0.0, dt_c, 0.0],
    ], dtype=float)

    # Exact 2x47 Gaia orbital absorption projection matrix A_{C|G} = X_C (X_G^T C_G^{-1} X_G)^{-1} X_G^T C_G^{-1}
    A_CG = X_C @ Sigma_beta_G_cal @ (X_G * W_G[:, None]).T  # shape (2, 47)

    cov_gaia_prop_cat = X_C @ Sigma_beta_G_cat @ X_C.T
    cov_gaia_prop_cal = X_C @ Sigma_beta_G_cal @ X_C.T

    tc = primary["target_combined"]
    cov_C = np.array(tc["cov_C_mas2"], dtype=float)
    cov_C_cons = np.array(tc["cov_C_cons_mas2"], dtype=float)
    cov_d_cal = cov_C + cov_gaia_prop_cal
    cov_d_cons_cal = cov_C_cons + cov_gaia_prop_cal

    # Verify Schur complement identity numerically on a synthetic test orbit vector!
    rng = np.random.default_rng(42)
    m_G_test = rng.normal(0.0, 0.5, size=len(tr))
    m_C_test = np.array([8.0, -5.0])
    d_C_obs = np.array(tc["offset_obs_minus_gaia6p_mas"], dtype=float)
    # Gaia null residual vector r_G from target_transits.csv (w_al - X_G beta_hat)
    w_al = tr["w_al"].to_numpy(dtype=float)
    # Note: target_transits.csv may store residuals or raw w_al; fit beta_G directly
    beta_G_hat = Sigma_beta_G_cal @ ((X_G * W_G[:, None]).T @ w_al)
    r_G = w_al - X_G @ beta_G_hat
    # Construct joint synthetic observation vector y_joint = [w_al; X_C @ beta_G_hat + d_C_obs]
    y_C_syn = X_C @ beta_G_hat + d_C_obs
    X_joint = np.vstack([X_G, X_C])
    C_joint_inv = np.zeros((len(tr) + 2, len(tr) + 2), dtype=float)
    C_joint_inv[:len(tr), :len(tr)] = np.diag(W_G)
    C_joint_inv[len(tr):, len(tr):] = np.linalg.inv(cov_C)

    def profile_chi2(y_vec):
        b = np.linalg.solve(X_joint.T @ C_joint_inv @ X_joint, X_joint.T @ C_joint_inv @ y_vec)
        r = y_vec - X_joint @ b
        return float(r @ C_joint_inv @ r)

    y_null = np.concatenate([w_al, y_C_syn])
    m_joint = np.concatenate([m_G_test, m_C_test])
    dchi2_joint_direct = profile_chi2(y_null - m_joint) - profile_chi2(y_null)

    # Factored Schur formula:
    P_G = X_G @ Sigma_beta_G_cal @ (X_G * W_G[:, None]).T
    m_G_perp = m_G_test - P_G @ m_G_test
    dchi2_gaia_only = float((m_G_perp * W_G) @ m_G_perp - 2.0 * (r_G * W_G) @ m_G_perp)
    m_C_given_G = m_C_test - A_CG @ m_G_test
    inv_d = np.linalg.inv(cov_d_cal)
    dchi2_cfht_given_G = float((d_C_obs - m_C_given_G) @ inv_d @ (d_C_obs - m_C_given_G) - d_C_obs @ inv_d @ d_C_obs)
    dchi2_joint_schur = dchi2_gaia_only + dchi2_cfht_given_G
    schur_err = abs(dchi2_joint_direct - dchi2_joint_schur)
    assert schur_err < 1e-10, f"Schur factorization verification failed: diff={schur_err}"

    np.savez_compressed(
        RES_DIR / "joint_covariance_matrices.npz",
        X_G=X_G,
        W_G_diag=W_G,
        Sigma_beta_G_cal=Sigma_beta_G_cal,
        Sigma_beta_G_cat=Sigma_beta_G_cat,
        X_C=X_C,
        A_CG=A_CG,
        d_C_obs_mas=d_C_obs,
        Sigma_C_mas2=cov_C,
        Sigma_C_cons_mas2=cov_C_cons,
        Sigma_Gaia_prop_cat_mas2=cov_gaia_prop_cat,
        Sigma_Gaia_prop_cal_mas2=cov_gaia_prop_cal,
        Sigma_d_mas2=cov_d_cal,
        Sigma_d_cons_mas2=cov_d_cons_cal,
    )

    bundle = {
        "epoch_cfht_jyr_tcb": tc["epoch_jyr_tcb"],
        "dt_yr_from_2017_5": dt_c,
        "parallax_factors_cfht_en": [pf_ra_c, pf_dec_c],
        "gaia_calibrated_transit_floor_mas": sig_floor_g,
        "n_gaia_transits": int(len(tr)),
        "d_C_obs_minus_gaia6p_mas": d_C_obs.tolist(),
        "X_C_2x6": X_C.tolist(),
        "Sigma_C_mas2": cov_C.tolist(),
        "Sigma_C_cons_mas2": cov_C_cons.tolist(),
        "Sigma_Gaia_prop_cat_mas2": cov_gaia_prop_cat.tolist(),
        "Sigma_Gaia_prop_cal_mas2": cov_gaia_prop_cal.tolist(),
        "Sigma_Gaia_prop_cat_sigma_mas": [math.sqrt(cov_gaia_prop_cat[0, 0]), math.sqrt(cov_gaia_prop_cat[1, 1])],
        "Sigma_Gaia_prop_cal_sigma_mas": [math.sqrt(cov_gaia_prop_cal[0, 0]), math.sqrt(cov_gaia_prop_cal[1, 1])],
        "Sigma_d_mas2": cov_d_cal.tolist(),
        "Sigma_d_cons_mas2": cov_d_cons_cal.tolist(),
        "Sigma_d_sigma_mas": [math.sqrt(cov_d_cal[0, 0]), math.sqrt(cov_d_cal[1, 1])],
        "Sigma_d_rho": float(cov_d_cal[0, 1] / math.sqrt(cov_d_cal[0, 0] * cov_d_cal[1, 1])),
        "Sigma_d_cons_sigma_mas": [math.sqrt(cov_d_cons_cal[0, 0]), math.sqrt(cov_d_cons_cal[1, 1])],
        "schur_factorization_verification_abs_err": schur_err,
        "formula_notes": {
            "beta_order": ["d_ra_star_mas", "d_dec_mas", "parallax_mas", "pmra_mas_yr", "pmdec_mas_yr", "d_pseudocolour"],
            "residual_definition": "d_C = (xi_CFHT - xi_Gaia6p, eta_CFHT - eta_Gaia6p) in mas (+East, +North)",
            "orbit_projection": "m_C_given_G(theta) = m_C_iband(theta) - A_CG @ m_G_gband(theta)",
            "joint_dchi2": "dchi2_joint = dchi2_Gaia + (d_C - m_C_given_G)^T Sigma_d^{-1} (d_C - m_C_given_G) - d_C^T Sigma_d^{-1} d_C",
        },
    }
    (RES_DIR / "joint_covariance_bundle.json").write_text(json.dumps(bundle, indent=2) + "\n")
    return bundle


def main():
    lock = verify_protocol_lock(ROOT)
    print(f"Verified PROTOCOL.md SHA-256 lock: {lock['protocol_sha256']}")

    gaia_all = pd.read_parquet(ROOT / "data/gaia_dr4_field_30arcmin.parquet")
    nss_meta = json.loads((ROOT / "data/field_nss_flags.json").read_text())
    nss_set = set(nss_meta["nss_source_ids"])
    target_json = json.loads(Path("astrom211/data/target_gaia_source.json").read_text())
    trow = gaia_all[gaia_all["source_id"] == TARGET_SID].iloc[0]

    print("Measuring CFHT 955441 and 955442 CCD03 frames...")
    f1 = load_and_measure_frame(955441, gaia_all, trow, nss_set, snr_min=25.0)
    f2 = load_and_measure_frame(955442, gaia_all, trow, nss_set, snr_min=25.0)

    # Primary frozen model + 10 pre-registered sensitivity variants
    specs = [
        ("primary_emppsf_deg3_col_huber", dict(cent_mode="psf", deg=3, use_color=True, amp_step=False, huber=True, snr_cut=40.0, ampB_only=False)),
        ("var01_moffat_deg3_col_huber",   dict(cent_mode="moffat", deg=3, use_color=True, amp_step=False, huber=True, snr_cut=40.0, ampB_only=False)),
        ("var02_egauss_deg3_col_huber",   dict(cent_mode="egauss", deg=3, use_color=True, amp_step=False, huber=True, snr_cut=40.0, ampB_only=False)),
        ("var03_wingauss_deg3_col_huber", dict(cent_mode="wingauss", deg=3, use_color=True, amp_step=False, huber=True, snr_cut=40.0, ampB_only=False)),
        ("var04_emppsf_deg2_col_huber",   dict(cent_mode="psf", deg=2, use_color=True, amp_step=False, huber=True, snr_cut=40.0, ampB_only=False)),
        ("var05_emppsf_deg4_col_huber",   dict(cent_mode="psf", deg=4, use_color=True, amp_step=False, huber=True, snr_cut=40.0, ampB_only=False)),
        ("var06_emppsf_deg3_col_amp",     dict(cent_mode="psf", deg=3, use_color=True, amp_step=True, huber=True, snr_cut=40.0, ampB_only=False)),
        ("var07_emppsf_deg3_nocol_huber", dict(cent_mode="psf", deg=3, use_color=False, amp_step=False, huber=True, snr_cut=40.0, ampB_only=False)),
        ("var08_emppsf_deg3_col_wls",     dict(cent_mode="psf", deg=3, use_color=True, amp_step=False, huber=False, snr_cut=40.0, ampB_only=False)),
        ("var09_emppsf_deg3_col_snr25",   dict(cent_mode="psf", deg=3, use_color=True, amp_step=False, huber=True, snr_cut=25.0, ampB_only=False)),
        ("var10_emppsf_deg2_col_ampB",    dict(cent_mode="psf", deg=2, use_color=True, amp_step=False, huber=True, snr_cut=40.0, ampB_only=True)),
    ]

    results = {}
    var_rows = []
    for name, kw in specs:
        res = evaluate_variant(f1, f2, name, **kw)
        results[name] = res
        tc = res["target_combined"]
        rp = res["repeatability"]
        rc = res["red_controls"]
        var_rows.append({
            "variant": name,
            "n_ref_955441": res["per_frame"][955441]["n_ref"],
            "n_ref_955442": res["per_frame"][955442]["n_ref"],
            "n_common": res["n_common_controls"],
            "loo_mad_xi_mas": rp["loo_2f_mad_xi_mas"],
            "loo_mad_eta_mas": rp["loo_2f_mad_eta_mas"],
            "loo_rms_xi_mas": rp["loo_2f_rms_xi_mas"],
            "loo_rms_eta_mas": rp["loo_2f_rms_eta_mas"],
            "red_mean_xi_mas": rc["mean_xi_mas"],
            "red_mean_eta_mas": rc["mean_eta_mas"],
            "floor_xi_mas": res["cal_2f"]["sigma_floor_xi_mas"],
            "floor_eta_mas": res["cal_2f"]["sigma_floor_eta_mas"],
            "tgt_dxi_mas": tc["offset_obs_minus_gaia6p_mas"][0],
            "tgt_deta_mas": tc["offset_obs_minus_gaia6p_mas"][1],
            "tgt_sig_xi_mas": tc["sigma_d_mas"][0],
            "tgt_sig_eta_mas": tc["sigma_d_mas"][1],
            "tgt_rho": tc["rho_d"],
            "tgt_mahal_sigma": tc["mahal_sigma"],
            "tgt_p_value": tc["p_value_chi2_2"],
            "tgt_ctrl_pct": tc["control_percentile_d2"],
            "f1_dxi_mas": float(res["per_frame"][955441]["target"]["res_mas"][0]),
            "f1_deta_mas": float(res["per_frame"][955441]["target"]["res_mas"][1]),
            "f2_dxi_mas": float(res["per_frame"][955442]["target"]["res_mas"][0]),
            "f2_deta_mas": float(res["per_frame"][955442]["target"]["res_mas"][1]),
        })

    primary = results["primary_emppsf_deg3_col_huber"]
    primary["controls_df"].to_csv(RES_DIR / "cfht_controls_loo.csv", index=False, float_format="%.6f")
    vdf = pd.DataFrame(var_rows)
    vdf.to_csv(RES_DIR / "cfht_sensitivity_variants.csv", index=False, float_format="%.6f")

    # Systematics correlation audit on primary LOO controls
    cdf = primary["controls_df"]
    sys_corrs = {}
    for label, vals in [
        ("G_mag", cdf["phot_g_mean_mag"]),
        ("BP_RP", cdf["bp_rp"]),
        ("parallax", cdf["parallax"]),
        ("x_pix_955441", cdf["x_1"]),
        ("y_pix_955441", cdf["y_1"]),
        ("subpix_x_955441", cdf["x_1"] % 1.0),
        ("subpix_y_955441", cdf["y_1"] % 1.0),
    ]:
        r1, p1 = stats.spearmanr(vals, cdf["res_comb_xi"])
        r2, p2 = stats.spearmanr(vals, cdf["res_comb_eta"])
        sys_corrs[label] = {"rho_xi": float(r1), "p_xi": float(p1), "rho_eta": float(r2), "p_eta": float(p2)}

    # Shapiro-Wilk normality check on standardized 1D LOO residuals
    z_xi = cdf["res_comb_xi"].to_numpy() / cdf["sig_cal_xi"].to_numpy()
    z_eta = cdf["res_comb_eta"].to_numpy() / cdf["sig_cal_eta"].to_numpy()
    shapiro_xi = stats.shapiro(z_xi)
    shapiro_eta = stats.shapiro(z_eta)

    # Joint Gaia + CFHT covariance bundle
    joint_bundle = build_joint_gaia_cfht_covariance(primary, f1, f2, target_json)

    # Compact JSON summary (strip large per-star numpy arrays)
    def clean_per_frame(pf: Dict) -> Dict:
        out = {}
        for exp, d in pf.items():
            t = d["target"]
            out[str(exp)] = {
                "n_ref": d["n_ref"],
                "dof": d["dof"],
                "coef_info": d["coef_info"],
                "floor_1f_xi_mas": d["cal_1f"]["sigma_floor_xi_mas"],
                "floor_1f_eta_mas": d["cal_1f"]["sigma_floor_eta_mas"],
                "floor_1f_rho": d["cal_1f"]["rho_floor"],
                "target": {
                    "x_pix": t["x_pix"], "y_pix": t["y_pix"], "peak": t["peak"], "snr": t["snr"],
                    "fwhm_m_arcsec": t["fwhm_m_arcsec"], "psf_chi2_red": t["psf_chi2_red"],
                    "pred_mas": t["pred_mas"].tolist(),
                    "gaia_mas": t["gaia_mas"].tolist(),
                    "res_mas": t["res_mas"].tolist(),
                    "sigma_plate_mas": [math.sqrt(t["cov_plate"][0, 0]), math.sqrt(t["cov_plate"][1, 1])],
                    "sigma_cent_mas": [math.sqrt(t["cov_cent"][0, 0]), math.sqrt(t["cov_cent"][1, 1])],
                    "sigma_1f_tot_mas": [math.sqrt(t["cov_1f_tot"][0, 0]), math.sqrt(t["cov_1f_tot"][1, 1])],
                },
                "nss_checks": d["nss_checks"],
            }
        return out

    summary = {
        "protocol_sha256": lock["protocol_sha256"],
        "frames_metadata": {
            str(fr["exp"]): {
                "sha256": fr["sha256"],
                "shape": fr["shape"],
                "gain": fr["gain"],
                "airmass": fr["airmass"],
                "pressure_mb": fr["pressure_mb"],
                "temp_c": fr["temp_c"],
                "rel_humid_pct": fr["rel_humid_pct"],
                "n_psf_pool": fr["n_psf_pool"],
                "timing_geometry": fr["geom"],
                "dcr_theory": fr["dcr_theory"],
            }
            for fr in (f1, f2)
        },
        "primary": {
            "name": primary["name"],
            "n_common_controls": primary["n_common_controls"],
            "per_frame": clean_per_frame(primary["per_frame"]),
            "floor_2f": {
                "sigma_floor_xi_mas": primary["cal_2f"]["sigma_floor_xi_mas"],
                "sigma_floor_eta_mas": primary["cal_2f"]["sigma_floor_eta_mas"],
                "rho_floor": primary["cal_2f"]["rho_floor"],
                "sigma_floor_cons_xi_mas": primary["cal_2f"]["sigma_floor_cons_xi_mas"],
                "sigma_floor_cons_eta_mas": primary["cal_2f"]["sigma_floor_cons_eta_mas"],
                "p84_boot_scale": primary["cal_2f"]["p84_boot_scale"],
                "d2_median": primary["cal_2f"]["d2_median"],
                "d2_mean": primary["cal_2f"]["d2_mean"],
                "frac_gt_chi2_95": primary["cal_2f"]["frac_gt_chi2_95"],
            },
            "repeatability": primary["repeatability"],
            "red_controls": primary["red_controls"],
            "sys_corrs": sys_corrs,
            "normality": {
                "shapiro_z_xi": {"W": float(shapiro_xi.statistic), "p": float(shapiro_xi.pvalue)},
                "shapiro_z_eta": {"W": float(shapiro_eta.statistic), "p": float(shapiro_eta.pvalue)},
            },
            "target_combined": primary["target_combined"],
        },
        "joint_covariance": joint_bundle,
    }
    (RES_DIR / "cfht_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    # Print crisp console summary
    tc = primary["target_combined"]
    rc = primary["red_controls"]
    print("\n" + "=" * 78)
    print("PRIMARY FROZEN RESULT: CFHT 2007.8578 (955441 + 955442) vs Gaia DR4 6p")
    print("=" * 78)
    print(f"  Common clean LOO controls: N={primary['n_common_controls']} (red BP-RP>=1.9: N={rc['n_red']})")
    print(f"  2-frame LOO MAD = ({primary['repeatability']['loo_2f_mad_xi_mas']:.2f}, {primary['repeatability']['loo_2f_mad_eta_mas']:.2f}) mas, "
          f"RMS = ({primary['repeatability']['loo_2f_rms_xi_mas']:.2f}, {primary['repeatability']['loo_2f_rms_eta_mas']:.2f}) mas")
    print(f"  2-frame empirical floor = ({primary['cal_2f']['sigma_floor_xi_mas']:.2f}, {primary['cal_2f']['sigma_floor_eta_mas']:.2f}) mas (rho={primary['cal_2f']['rho_floor']:+.3f}); "
          f"cons p84 = ({primary['cal_2f']['sigma_floor_cons_xi_mas']:.2f}, {primary['cal_2f']['sigma_floor_cons_eta_mas']:.2f}) mas")
    print(f"  Red controls (N={rc['n_red']}): mean=({rc['mean_xi_mas']:+.2f}+/-{rc['sem_xi_mas']:.2f}, {rc['mean_eta_mas']:+.2f}+/-{rc['sem_eta_mas']:.2f}) mas, "
          f"MAD=({rc['mad_xi_mas']:.2f}, {rc['mad_eta_mas']:.2f}) mas, med d2={rc['mahal_d2_median']:.2f}")
    print(f"  2D color slope 955441: ({primary['per_frame'][955441]['coef_info']['c_slope_xi']:+.2f}+/-{primary['per_frame'][955441]['coef_info']['c_slope_xi_se']:.2f}, "
          f"{primary['per_frame'][955441]['coef_info']['c_slope_eta']:+.2f}+/-{primary['per_frame'][955441]['coef_info']['c_slope_eta_se']:.2f}) mas/mag")
    print(f"  2D color slope 955442: ({primary['per_frame'][955442]['coef_info']['c_slope_xi']:+.2f}+/-{primary['per_frame'][955442]['coef_info']['c_slope_xi_se']:.2f}, "
          f"{primary['per_frame'][955442]['coef_info']['c_slope_eta']:+.2f}+/-{primary['per_frame'][955442]['coef_info']['c_slope_eta_se']:.2f}) mas/mag")
    print(f"\n  EPIC 211904757 (obs - Gaia DR4 6p at 2007.8578 TCB, dt=-9.6422 yr):")
    print(f"    Frame 955441: dRA* = {primary['per_frame'][955441]['target']['res_mas'][0]:+.2f} +/- {math.sqrt(primary['per_frame'][955441]['target']['cov_1f_tot'][0,0]):.2f} mas, "
          f"dDec = {primary['per_frame'][955441]['target']['res_mas'][1]:+.2f} +/- {math.sqrt(primary['per_frame'][955441]['target']['cov_1f_tot'][1,1]):.2f} mas")
    print(f"    Frame 955442: dRA* = {primary['per_frame'][955442]['target']['res_mas'][0]:+.2f} +/- {math.sqrt(primary['per_frame'][955442]['target']['cov_1f_tot'][0,0]):.2f} mas, "
          f"dDec = {primary['per_frame'][955442]['target']['res_mas'][1]:+.2f} +/- {math.sqrt(primary['per_frame'][955442]['target']['cov_1f_tot'][1,1]):.2f} mas")
    print(f"    COMBINED:     dRA* = {tc['offset_obs_minus_gaia6p_mas'][0]:+.2f} +/- {tc['sigma_d_mas'][0]:.2f} mas, "
          f"dDec = {tc['offset_obs_minus_gaia6p_mas'][1]:+.2f} +/- {tc['sigma_d_mas'][1]:.2f} mas (rho={tc['rho_d']:+.3f})")
    print(f"    Mahalanobis:  d2 = {tc['mahal_d2']:.3f} ({tc['mahal_sigma']:.2f} sigma, p = {tc['p_value_chi2_2']:.3f}, {tc['control_percentile_d2']:.1f}th pct of controls)")
    print(f"    Conservative: sigma = ({tc['sigma_d_cons_mas'][0]:.2f}, {tc['sigma_d_cons_mas'][1]:.2f}) mas, Mahalanobis = {tc['mahal_sigma_cons']:.2f} sigma (p = {tc['p_value_chi2_2_cons']:.3f})")
    print(f"    Schur factorization err: {joint_bundle['schur_factorization_verification_abs_err']:.2e}")
    print("\n=== ALL SENSITIVITY VARIANTS ===")
    print(vdf[["variant","n_common","loo_mad_xi_mas","loo_mad_eta_mas","tgt_dxi_mas","tgt_deta_mas","tgt_sig_xi_mas","tgt_sig_eta_mas","tgt_mahal_sigma","tgt_p_value"]].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
