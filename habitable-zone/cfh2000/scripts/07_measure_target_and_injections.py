#!/usr/bin/env python3
"""Phase 5: Target Astrometry Unblinding (Post-Calibration-Lock), Explicit Injection/Binary Checks,
Companion-Pull Power Analysis, and Fixed-Background Star Clearance at 2015.4-2026.0 Sky Positions.

Verifies both protocol.lock.json and calibration.lock.json SHA-256 checksums before reading
EPIC 211904757's target pixels.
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
from scipy.stats import chi2, t as student_t

sys.path.insert(0, str(Path("long211/scripts").resolve()))
from astrom_core import (
    TARGET_SID,
    predict_plate_with_cov,
    propagate_gaia_cov_2x2,
    propagate_gaia_dr4,
)

sys.path.insert(0, str(Path("cfh2000/scripts").resolve()))
from importlib import import_module
cal_mod = import_module("06_control_only_audit_and_calibrate")
wing_mod = import_module("06d_calibrate_and_freeze_wing_estimator")

build_plate_X = cal_mod.build_plate_X
preprocess_raw_overscan = cal_mod.preprocess_raw_overscan
sha256_file = cal_mod.sha256_file
build_local_halo_template = wing_mod.build_local_halo_template
fit_outer_halo_stamp = wing_mod.fit_outer_halo_stamp


def verify_both_locks() -> Tuple[dict, dict]:
    plock = json.loads(Path("cfh2000/protocol.lock.json").read_text())
    assert sha256_file(Path("cfh2000/PROTOCOL.md")) == plock["protocol_sha256"], "PROTOCOL.md hash mismatch!"
    clock = json.loads(Path("cfh2000/calibration.lock.json").read_text())
    assert sha256_file(Path("cfh2000/results/control_only_calibration.json")) == clock["calibration_sha256"], "calibration hash mismatch!"
    assert clock["target_measured_prior_to_lock"] is False, "Calibration lock invalid!"
    return plock, clock


def measure_531859_target(cal: dict, tgt_row: pd.Series, ra0: float, dec0: float) -> dict:
    """Measure EPIC 211904757 on 531859p_chip06 using frozen 61x61 EmpPSF + deg3+color calibration."""
    fmeta = cal["frames"]["531859p"]
    a59 = cal["audit_531859_large61"]
    with fits.open(fmeta["chip_file"]) as hdul:
        img = hdul[1].data.astype(np.float64)
    tx_p, ty_p = fmeta["blind_target_pred_pix"]
    ix, iy = int(round(tx_p)), int(round(ty_p))
    half = 30
    grid = np.arange(-half, half + 1)
    yy, xx = np.meshgrid(grid, grid, indexing="ij")
    rr = np.hypot(xx, yy)

    st = img[iy - half : iy + half + 1, ix - half : ix + half + 1]
    m_bg = (rr >= 24.0) & (rr <= 30.0)
    bg = float(np.median(st[m_bg]))
    bg_rms = max(float(1.4826 * np.median(np.abs(st[m_bg] - bg))), 1.0)
    sub = st - bg
    flux22 = float(sub[rr <= 22.0].sum())
    pk_sub = float(np.max(sub[rr <= 18.0]))
    pk_raw = pk_sub + bg
    snr_ap = flux22 / (bg_rms * math.sqrt(float(np.sum(rr <= 22.0))))
    m_obj = (rr <= 22.0) & (sub > max(3.0 * bg_rms, 0.05 * pk_sub))
    w_m = np.clip(sub[m_obj], 0.0, None)
    sw = float(w_m.sum())
    dx_m = float((w_m * xx[m_obj]).sum() / sw)
    dy_m = float((w_m * yy[m_obj]).sum() / sw)
    sxx = float((w_m * (xx[m_obj] - dx_m) ** 2).sum() / sw)
    syy = float((w_m * (yy[m_obj] - dy_m) ** 2).sum() / sw)
    sxy = float((w_m * (xx[m_obj] - dx_m) * (yy[m_obj] - dy_m)).sum() / sw)
    evals = np.linalg.eigvalsh(np.array([[sxx, sxy], [sxy, syy]]))
    fwhm_min = 2.355 * math.sqrt(max(evals[0], 0.1))
    fwhm_maj = 2.355 * math.sqrt(max(evals[1], 0.1))

    # Load frozen 61x61 PSF stack
    npz = np.load("cfh2000/data/frozen_psf_531859p_large61.npz")
    a = npz["cen_stamps"]
    px_p, py_p, pf_p = npz["psf_x"], npz["psf_y"], npz["psf_flux"]
    med = np.median(a, axis=0)
    scat = 1.4826 * np.median(np.abs(a - med), axis=0)
    cw = 2.8 * np.maximum(scat, 1e-5)
    d = np.hypot(tx_p - px_p, ty_p - py_p)
    w = np.sqrt(np.maximum(pf_p, 1.0)) / (1.0 + (d / 1200.0) ** 2)
    tmpl = med + np.average(np.clip(a - med, -cw, cw), axis=0, weights=w)
    tmpl = np.where(rr <= 24.0, tmpl, 0.0)
    tmpl /= float(tmpl[rr <= 22.0].sum())

    gain = float(fmeta["gain"])
    sig_p = np.sqrt(bg_rms ** 2 + np.maximum(sub, 0.0) / gain)
    m_fit = rr <= 22.0

    def res_fn(p):
        amp, sdx, sdy, b0 = p
        mod = b0 + amp * nd_shift(tmpl, (sdy, sdx), order=3, mode="constant")
        return ((sub - mod) / sig_p)[m_fit]

    sol = least_squares(
        res_fn, x0=[flux22, dx_m, dy_m, 0.0],
        bounds=([0.0, -12.0, -12.0, -500.0], [1e9, 12.0, 12.0, 500.0]),
        xtol=1e-9, ftol=1e-9, max_nfev=150,
    )
    J = sol.jac
    cov_p = np.linalg.pinv(J.T @ J)
    xe, ye = ix + float(sol.x[1]), iy + float(sol.x[2])
    pix_mas = float(fmeta["initial_affine_blind"]["pixscale_arcsec"]) * 1000.0
    ex_mas = math.sqrt(max(cov_p[1, 1], 0.0)) * pix_mas
    ey_mas = math.sqrt(max(cov_p[2, 2], 0.0)) * pix_mas

    # Transform through frozen deg3+color model
    fit59 = {k: np.array(v, dtype=float) for k, v in a59["primary_fit_emp61_deg3_col"].items()}
    X_t = build_plate_X(np.array([xe]), np.array([ye]), deg=3, bp_rp=np.array([float(tgt_row["bp_rp"])]))[0]
    pred, cov_plate = predict_plate_with_cov(fit59, X_t)

    mjd_mid = float(fmeta["mjd_mid_utc"])
    xi_g, eta_g, pfra, pfdec, dt_yr = propagate_gaia_dr4(pd.DataFrame([tgt_row]), mjd_mid, ra0, dec0)
    C_g = propagate_gaia_cov_2x2(tgt_row, dt_yr, float(pfra[0]), float(pfdec[0]))
    S_floor = np.array(a59["models"]["emp61_deg3_col"]["S_floor"], dtype=float)
    C_cfht = np.diag([ex_mas ** 2, ey_mas ** 2]) + cov_plate + S_floor
    C_tot = C_cfht + C_g
    d_vec = np.array([float(pred[0] - xi_g[0]), float(pred[1] - eta_g[0])])
    d2 = float(d_vec @ np.linalg.inv(C_tot) @ d_vec)
    p_val = float(1.0 - chi2.cdf(d2, df=2))

    # Save target stamp for figure
    np.savez_compressed("cfh2000/results/target_stamp_531859p.npz", stamp=st, sub=sub, tmpl=tmpl, bg=bg, x_fit=xe - ix, y_fit=ye - iy)

    return {
        "frame": "531859p_chip06",
        "epoch_jyr_tcb": float(fmeta["epoch_jyr_tcb"]),
        "dt_yr_from_2017_5": float(dt_yr),
        "peak_raw_adu": pk_raw,
        "peak_sub_adu": pk_sub,
        "flux22_adu": flux22,
        "snr_ap": snr_ap,
        "unsaturated": bool(pk_raw < 50000.0),
        "fwhm_major_pix": fwhm_maj,
        "fwhm_minor_pix": fwhm_min,
        "fwhm_major_arcsec": fwhm_maj * pix_mas / 1000.0,
        "fwhm_minor_arcsec": fwhm_min * pix_mas / 1000.0,
        "x_emp61": xe, "y_emp61": ye,
        "delta_ra_star_mas": float(d_vec[0]),
        "delta_dec_mas": float(d_vec[1]),
        "sigma_ra_mas": float(math.sqrt(C_tot[0, 0])),
        "sigma_dec_mas": float(math.sqrt(C_tot[1, 1])),
        "rho": float(C_tot[0, 1] / math.sqrt(C_tot[0, 0] * C_tot[1, 1])),
        "cov_total_mas2": C_tot.tolist(),
        "mahalanobis_d2": d2,
        "mahalanobis_sigma": math.sqrt(d2),
        "p_value_chi2_2": p_val,
        "utility_verdict": "UNUSABLE_FOR_6MAS_GOAL (severe defocus/trail ~4.0x3.1 arcsec; floor 24x63 mas, total sigma ~33x76 mas)",
    }


def measure_deep_target_wing(cal: dict, tgt_row: pd.Series, ra0: float, dec0: float) -> dict:
    """Measure EPIC 211904757 on 1999-02-11 (476857o, 476869o, 476881o) and 2000-05-04
    (531862p, 531870p) using the frozen local-halo41 outer-wing estimator + sensitivity variants."""
    half = 20
    grid = np.arange(-half, half + 1)
    yy, xx = np.meshgrid(grid, grid, indexing="ij")
    rr = np.hypot(xx, yy)

    per_frame = {}
    variants_99 = {}
    for prod in ("476857o", "476869o", "476881o", "531862p", "531870p"):
        fmeta = cal["frames"][prod]
        with fits.open(fmeta["chip_file"]) as hdul:
            img_raw = hdul[1].data.astype(np.float64)
            hdr = hdul[1].header
        img = preprocess_raw_overscan(img_raw, hdr)[0] if fmeta["is_raw_cal1"] else img_raw.copy()
        tx_p, ty_p = fmeta["blind_target_pred_pix"]
        ix, iy = int(round(tx_p)), int(round(ty_p))
        st = img[iy - half : iy + half + 1, ix - half : ix + half + 1]

        # Document saturation / fold-over crater directly in target stamp
        n_ge_50k = int(np.sum(st >= 50000.0))
        n_ge_35k = int(np.sum(st >= 35000.0))
        pk_max = float(np.max(st))
        center_val = float(st[half, half])
        ring_max = float(np.max(st[(rr >= 1.5) & (rr <= 4.5)]))
        has_foldover_crater = bool(ring_max > center_val + 5000.0 and ring_max > 45000.0)

        npz = np.load(f"cfh2000/data/frozen_halo41_{prod}.npz")
        tmpl = build_local_halo_template(npz["cen_stamps"], npz["psf_x"], npz["psf_y"], npz["psf_flux"], tx_p, ty_p)
        gain = float(fmeta["gain"])
        flux_g = float(fmeta["linearity_and_psf_audit"]["blind_predicted_target_flux_r6_adu"])
        pix_mas = float(fmeta["initial_affine_blind"]["pixscale_arcsec"]) * 1000.0

        prim = fmeta["primary_calibration"]
        fit_dict = {k: np.array(prim[k], dtype=float) for k in ("b_xi", "b_eta", "cov_b_xixi", "cov_b_ee", "cov_b_xe")}
        deg = int(prim["chosen_deg"])

        mjd_mid = float(fmeta["mjd_mid_utc"])
        xi_g, eta_g, pfra, pfdec, dt_yr = propagate_gaia_dr4(pd.DataFrame([tgt_row]), mjd_mid, ra0, dec0)
        C_g = propagate_gaia_cov_2x2(tgt_row, dt_yr, float(pfra[0]), float(pfdec[0]))

        # Frozen primary outer-halo wing fit (r=6.5..16, |dx|>3, <35k)
        xw, yw, ex, ey, c2, n_fit = fit_outer_halo_stamp(
            st, tmpl, ix, iy, flux_g, tx_p - ix, ty_p - iy, gain,
            r_in=6.5, r_out=16.0, bleed_half_x=3, sat_cut=35000.0, half=half,
        )
        X_t = build_plate_X(np.array([xw]), np.array([yw]), deg=deg, bp_rp=np.array([float(tgt_row["bp_rp"])]))[0]
        pred, cov_plate = predict_plate_with_cov(fit_dict, X_t)
        d_vec = np.array([float(pred[0] - xi_g[0]), float(pred[1] - eta_g[0])])
        c_cent = np.diag([(ex * pix_mas) ** 2, (ey * pix_mas) ** 2])

        # Save target stamp + fitted outer-halo model for plotting & clearance
        bg_m = (rr >= 17.0) & (np.abs(xx) > 3)
        bg_val = float(np.median(st[bg_m]))
        np.savez_compressed(
            f"cfh2000/results/target_stamp_{prod}.npz",
            stamp=st, sub=st - bg_val, tmpl=tmpl, bg=bg_val,
            x_fit=xw - ix, y_fit=yw - iy, ix=ix, iy=iy,
            tx_gaia=tx_p, ty_gaia=ty_p,
        )

        per_frame[prod] = {
            "epoch_jyr_tcb": float(fmeta["epoch_jyr_tcb"]),
            "dt_yr_from_2017_5": float(dt_yr),
            "peak_max_adu": pk_max,
            "center_pixel_adu": center_val,
            "ring_max_adu": ring_max,
            "has_adc_foldover_crater": has_foldover_crater,
            "n_pix_ge_50k": n_ge_50k,
            "n_pix_ge_35k": n_ge_35k,
            "x_wing": xw, "y_wing": yw,
            "ex_mas": ex * pix_mas, "ey_mas": ey * pix_mas,
            "chi2_red": c2, "n_fit": n_fit,
            "delta_ra_star_mas": float(d_vec[0]),
            "delta_dec_mas": float(d_vec[1]),
            "cov_cent_mas2": c_cent.tolist(),
            "cov_plate_mas2": cov_plate.tolist(),
            "cov_gaia_mas2": C_g.tolist(),
            "parallax_factors": [float(pfra[0]), float(pfdec[0])],
        }

        # Sensitivity variants on the three 1999 frames
        if prod in ("476857o", "476869o", "476881o"):
            for vname, rin, rout, bx in [
                ("rin5p5_rout16_bx3", 5.5, 16.0, 3),
                ("rin6p5_rout16_bx3_primary", 6.5, 16.0, 3),
                ("rin7p5_rout16_bx3", 7.5, 16.0, 3),
                ("rin6p5_rout14_bx3", 6.5, 14.0, 3),
                ("rin6p5_rout18_bx3", 6.5, 18.0, 3),
                ("rin6p5_rout16_bx2", 6.5, 16.0, 2),
                ("rin6p5_rout16_bx4", 6.5, 16.0, 4),
            ]:
                xv, yv, _, _, c2v, _ = fit_outer_halo_stamp(
                    st, tmpl, ix, iy, flux_g, tx_p - ix, ty_p - iy, gain,
                    r_in=rin, r_out=rout, bleed_half_x=bx, sat_cut=35000.0, half=half,
                )
                Xv = build_plate_X(np.array([xv]), np.array([yv]), deg=deg, bp_rp=np.array([float(tgt_row["bp_rp"])]))[0]
                pv, _ = predict_plate_with_cov(fit_dict, Xv)
                variants_99.setdefault(vname, []).append([float(pv[0] - xi_g[0]), float(pv[1] - eta_g[0])])

    # Combine 1999-02-11 3 frames (exact frozen equal-weight 3-frame mean matching control calibration!)
    f99 = ["476857o", "476869o", "476881o"]
    d99_arr = np.array([[per_frame[p]["delta_ra_star_mas"], per_frame[p]["delta_dec_mas"]] for p in f99])
    d99_mean = np.mean(d99_arr, axis=0)
    d99_std = np.std(d99_arr, axis=0, ddof=1)

    w99 = cal["local_halo41_wing_audit"]["epoch_1999_3frame_combined"]
    S_floor = np.array(w99["S_floor_3frame"], dtype=float)
    S_floor_cons = np.array(w99["S_floor_3frame_cons"], dtype=float)
    C_cent_plate_3f = sum(
        np.array(per_frame[p]["cov_cent_mas2"]) + np.array(per_frame[p]["cov_plate_mas2"]) for p in f99
    ) / 9.0
    # Gaia covariance is shared across the 3 frames at 1999.1125
    C_gaia_99 = np.array(per_frame["476869o"]["cov_gaia_mas2"], dtype=float)
    C_cfht_99 = C_cent_plate_3f + S_floor
    C_cfht_99_cons = C_cent_plate_3f + S_floor_cons
    C_tot_99 = C_cfht_99 + C_gaia_99
    C_tot_99_cons = C_cfht_99_cons + C_gaia_99

    d2_99 = float(d99_mean @ np.linalg.inv(C_tot_99) @ d99_mean)
    d2_99_cons = float(d99_mean @ np.linalg.inv(C_tot_99_cons) @ d99_mean)

    # Also compute control-bias-subtracted variant (subtracting control mean_bias (-2.49, -5.96) with its SE covariance!)
    bias_ctrl = np.array(w99["mean_bias_mas"], dtype=float)
    se_ctrl = np.array(w99["se_bias_mas"], dtype=float)
    d99_bcorr = d99_mean - bias_ctrl
    C_tot_99_bcorr = C_tot_99 + np.diag(se_ctrl ** 2)
    d2_99_bcorr = float(d99_bcorr @ np.linalg.inv(C_tot_99_bcorr) @ d99_bcorr)

    # Percentile among the 11 saturated controls
    c99_df = pd.read_csv("cfh2000/results/wing_sat_controls_1999_3frame.csv")
    ctrl_r2d = c99_df["mean3_2d_mas"].to_numpy()
    tgt_r2d = float(math.hypot(d99_mean[0], d99_mean[1]))
    pct_ctrl = float(100.0 * np.mean(ctrl_r2d <= tgt_r2d))

    var_summary = {
        vn: {
            "mean3_ra_mas": float(np.mean([v[0] for v in vals])),
            "mean3_dec_mas": float(np.mean([v[1] for v in vals])),
            "std3_ra_mas": float(np.std([v[0] for v in vals], ddof=1)),
            "std3_dec_mas": float(np.std([v[1] for v in vals], ddof=1)),
        }
        for vn, vals in variants_99.items()
    }

    # Exact Gaia 6p design matrix X_C at epoch 1999.1125 TCB for portable joint covariance bundle
    dt99 = float(np.mean([per_frame[p]["dt_yr_from_2017_5"] for p in f99]))
    pf99 = np.mean([per_frame[p]["parallax_factors"] for p in f99], axis=0)
    X_C_99 = [
        [1.0, 0.0, float(pf99[0]), dt99, 0.0, 0.0],
        [0.0, 1.0, float(pf99[1]), 0.0, dt99, 0.0],
    ]

    return {
        "per_frame": per_frame,
        "epoch_1999_3frame_wing": {
            "epoch_jyr_tcb": float(np.mean([per_frame[p]["epoch_jyr_tcb"] for p in f99])),
            "dt_yr_from_2017_5": dt99,
            "parallax_factors": [float(pf99[0]), float(pf99[1])],
            "delta_ra_star_mas": float(d99_mean[0]),
            "delta_dec_mas": float(d99_mean[1]),
            "frame_std_mas": [float(d99_std[0]), float(d99_std[1])],
            "sigma_total_mas": [float(math.sqrt(C_tot_99[0, 0])), float(math.sqrt(C_tot_99[1, 1]))],
            "rho_total": float(C_tot_99[0, 1] / math.sqrt(C_tot_99[0, 0] * C_tot_99[1, 1])),
            "sigma_total_cons_mas": [float(math.sqrt(C_tot_99_cons[0, 0])), float(math.sqrt(C_tot_99_cons[1, 1]))],
            "cov_cfht_mas2": C_cfht_99.tolist(),
            "cov_cfht_cons_mas2": C_cfht_99_cons.tolist(),
            "cov_gaia_mas2": C_gaia_99.tolist(),
            "cov_total_mas2": C_tot_99.tolist(),
            "cov_total_cons_mas2": C_tot_99_cons.tolist(),
            "X_C_6p": X_C_99,
            "mahalanobis_d2": d2_99,
            "mahalanobis_sigma": math.sqrt(d2_99),
            "p_value_chi2_2": float(1.0 - chi2.cdf(d2_99, df=2)),
            "mahalanobis_sigma_cons": math.sqrt(d2_99_cons),
            "p_value_cons": float(1.0 - chi2.cdf(d2_99_cons, df=2)),
            "percentile_among_11_sat_controls": pct_ctrl,
            "bias_corrected_variant": {
                "control_mean_bias_mas": bias_ctrl.tolist(),
                "delta_bcorr_mas": d99_bcorr.tolist(),
                "sigma_bcorr_mas": [float(math.sqrt(C_tot_99_bcorr[0, 0])), float(math.sqrt(C_tot_99_bcorr[1, 1]))],
                "mahalanobis_sigma": math.sqrt(d2_99_bcorr),
                "p_value_chi2_2": float(1.0 - chi2.cdf(d2_99_bcorr, df=2)),
            },
            "sensitivity_variants": var_summary,
        },
    }


def run_explicit_injection_checks(cal: dict) -> dict:
    """Explicit injection-recovery tests:
    (1) Sub-pixel astrometric shift injection (+5, +10, -20 mas) on linear EmpPSF controls (476869o)
        and on saturated outer-halo wing controls (476869o) to verify unbiased estimator slope.
    (2) Faint bound companion injection (dR = 4, 5, 6 mag at sep = 0.20\", 0.40\", 0.80\") into the
        outer-halo wing estimator to verify actual companion photocenter pull vs theoretical center-of-light!
    """
    prod = "476869o"
    fmeta = cal["frames"][prod]
    with fits.open(fmeta["chip_file"]) as hdul:
        img, _ = preprocess_raw_overscan(hdul[1].data.astype(np.float64), hdul[1].header)
    gain = float(fmeta["gain"])
    pix_mas = float(fmeta["initial_affine_blind"]["pixscale_arcsec"]) * 1000.0

    # Load frozen 41x41 halo library & 10 linear/saturated controls on 476869o
    npz = np.load(f"cfh2000/data/frozen_halo41_{prod}.npz")
    lin_df = pd.read_csv(f"cfh2000/results/linearity_controls_{prod}.csv")
    sat_df = pd.read_csv(f"cfh2000/results/wing_sat_controls_{prod}.csv")

    half = 20
    grid = np.arange(-half, half + 1)
    yy, xx = np.meshgrid(grid, grid, indexing="ij")
    rr = np.hypot(xx, yy)

    # (1) Shift injection on 6 saturated controls (comparing shifted vs unshifted outer-halo fit!)
    shift_tests_mas = [(5.0, 0.0), (0.0, 5.0), (10.0, -10.0), (-20.0, 15.0)]
    shift_res = []
    for dxi_inj, deta_inj in shift_tests_mas:
        dx_inj = dxi_inj / pix_mas
        dy_inj = deta_inj / pix_mas
        errs_x, errs_y = [], []
        for _, sr in sat_df.head(6).iterrows():
            r_lin = lin_df[lin_df["source_id"] == int(sr["source_id"])].iloc[0]
            ix, iy = int(round(float(r_lin["x_pred"]))), int(round(float(r_lin["y_pred"])))
            st = img[iy - half : iy + half + 1, ix - half : ix + half + 1]
            tmpl = build_local_halo_template(npz["cen_stamps"], npz["psf_x"], npz["psf_y"], npz["psf_flux"], float(r_lin["x_pred"]), float(r_lin["y_pred"]))
            x0, y0, _, _, _, _ = fit_outer_halo_stamp(
                st, tmpl, ix, iy, float(r_lin["pred_flux_lin"]), 0.0, 0.0, gain,
                r_in=6.5, r_out=16.0, bleed_half_x=3, sat_cut=35000.0, half=half,
            )
            # Shift stamp by (dy_inj, dx_inj) cleanly (simulating a shifted star on the CCD)
            st_sh = nd_shift(st, (dy_inj, dx_inj), order=3, mode="nearest")
            x1, y1, _, _, _, _ = fit_outer_halo_stamp(
                st_sh, tmpl, ix, iy, float(r_lin["pred_flux_lin"]), dx_inj, dy_inj, gain,
                r_in=6.5, r_out=16.0, bleed_half_x=3, sat_cut=35000.0, half=half,
            )
            errs_x.append((x1 - x0) * pix_mas - dxi_inj)
            errs_y.append((y1 - y0) * pix_mas - deta_inj)
        shift_res.append({
            "injected_mas": [dxi_inj, deta_inj],
            "mean_recovery_err_mas": [float(np.mean(errs_x)), float(np.mean(errs_y))],
            "rms_recovery_err_mas": [float(np.sqrt(np.mean(np.square(errs_x)))), float(np.sqrt(np.mean(np.square(errs_y))))],
        })

    # (2) Companion injection into outer-halo wing estimator: inject a faint companion at PA=90 deg (East, +x)
    #     with flux ratio f = 10^(-0.4 * dR) into a 6x-saturated star (660995677309460224, G=15.09)
    r_ref = lin_df[lin_df["source_id"] == 660995677309460224].iloc[0]
    ix, iy = int(round(float(r_ref["x_pred"]))), int(round(float(r_ref["y_pred"])))
    st0 = img[iy - half : iy + half + 1, ix - half : ix + half + 1].copy()
    tmpl0 = build_local_halo_template(npz["cen_stamps"], npz["psf_x"], npz["psf_y"], npz["psf_flux"], float(r_ref["x_pred"]), float(r_ref["y_pred"]))
    fl0 = float(r_ref["pred_flux_lin"])
    x_base, y_base, _, _, _, _ = fit_outer_halo_stamp(st0, tmpl0, ix, iy, fl0, 0.0, 0.0, gain, r_in=6.5, r_out=16.0, bleed_half_x=3, sat_cut=35000.0, half=half)

    comp_inj = []
    for sep_as in (0.20, 0.40, 0.80, 1.50):
        for dR in (4.0, 5.0, 6.0):
            f_ratio = 10.0 ** (-0.4 * dR)
            dx_c = sep_as * 1000.0 / pix_mas
            # Inject companion at +X (East) using flux-scaled empirical PSF template
            comp_stamp = (fl0 * f_ratio) * nd_shift(tmpl0, (y_base - iy, (x_base - ix) + dx_c), order=3, mode="constant")
            st_inj = st0 + comp_stamp
            x_i, y_i, _, _, _, _ = fit_outer_halo_stamp(st_inj, tmpl0, ix, iy, fl0, 0.0, 0.0, gain, r_in=6.5, r_out=16.0, bleed_half_x=3, sat_cut=35000.0, half=half)
            # Theoretical unresolved center-of-light shift: sep * f / (1 + f)
            col_mas = sep_as * 1000.0 * f_ratio / (1.0 + f_ratio)
            comp_inj.append({
                "sep_arcsec": sep_as,
                "delta_R_mag": dR,
                "flux_ratio": f_ratio,
                "theoretical_col_shift_mas": col_mas,
                "measured_wing_pull_x_mas": float((x_i - x_base) * pix_mas),
                "measured_wing_pull_y_mas": float((y_i - y_base) * pix_mas),
            })

    return {"shift_injection_recovery": shift_res, "companion_wing_pull_injection": comp_inj}


def run_fixed_background_clearance(cal: dict, tgt_row: pd.Series, ra0: float, dec0: float) -> dict:
    """Measure fixed-background star clearance directly at the 2015.4, 2016.06, 2017.5, 2018.2,
    and 2026.0 sky coordinates of EPIC 211904757 in BOTH:
      - 1999-02-11 3x180s R stack (476857o + 476869o + 476881o, 540 s total, 0.64"-0.71" seeing)
      - 2000-05-04 2x300s R stack (531862p + 531870p, 600 s total, 0.67"-0.70" seeing)
    Includes empirical opposite-PA PSF-wing subtraction, Mawet et al. (2014) small-sample 3sigma/5sigma
    limits, and explicit artificial background-star injection-recovery at each future epoch coordinate!
    """
    half = 24
    grid = np.arange(-half, half + 1)
    yy, xx = np.meshgrid(grid, grid, indexing="ij")
    rr = np.hypot(xx, yy)

    # Future sky positions relative to J2017.5 (in arcsec East, North):
    # At epoch t_fut, EPIC 211904757 sits at (pmra*(t_fut - 2017.5), pmdec*(t_fut - 2017.5))!
    # Wait: in a frame taken at t_obs (1999.11 or 2000.34), a STATIONARY background star at the
    # future position (t_fut) sits at vector delta_sky = pos_star(t_fut) - pos_star(t_obs)!
    pmra = float(tgt_row["pmra"]) / 1000.0  # arcsec/yr
    pmdec = float(tgt_row["pmdec"]) / 1000.0  # arcsec/yr
    future_epochs = [
        ("K2_C5_2015.4", 2015.40),
        ("UKIRT_2016.06", 2016.058),
        ("Gaia_DR4_2017.5", 2017.50),
        ("K2_C18_2018.2", 2018.20),
        ("Current_2026.0", 2026.00),
    ]

    results = {}
    for stack_name, prods in [
        ("CFH12K_1999_3x180s_R", ["476857o", "476869o", "476881o"]),
        ("CFH12K_2000_2x300s_R", ["531862p", "531870p"]),
    ]:
        # Co-register the target stamps on a common pixel grid centered on the star's fitted wing position!
        # Also align the empirical PSF templates and calibrate R-band zero point on unsaturated controls.
        aligned_subs = []
        aligned_tmpls = []
        flux_tgt_list = []
        fwhm_list = []
        pix_scales = []
        epochs_tcb = []
        # Determine exact orientation (d_east / dx, d_north / dy) from affine
        f0 = cal["frames"][prods[0]]
        cx0 = f0["initial_affine_blind"]["cx_from_xi_eta_as"]
        cy0 = f0["initial_affine_blind"]["cy_from_xi_eta_as"]
        # Jacobian from (xi_as, eta_as) -> (dx_pix, dy_pix)
        J_sky2pix = np.array([[cx0[1], cx0[2]], [cy0[1], cy0[2]]], dtype=float)

        for p in prods:
            fm = cal["frames"][p]
            with fits.open(fm["chip_file"]) as hdul:
                iraw = hdul[1].data.astype(np.float64)
                hdr = hdul[1].header
            img = preprocess_raw_overscan(iraw, hdr)[0] if fm["is_raw_cal1"] else iraw.copy()
            ts = np.load(f"cfh2000/results/target_stamp_{p}.npz")
            # For 1999 frames use fitted wing center; for 2000 frames (where heavy 11x sat + bad cols
            # degrade wing fit) center on exact inverted deg3+color Gaia DR4 position (accurate to 0.025 pix!)
            if p in ("531862p", "531870p"):
                prim_p = fm["primary_calibration"]
                bx_p = np.array(prim_p["b_xi"], dtype=float)
                be_p = np.array(prim_p["b_eta"], dtype=float)
                deg_p = int(prim_p["chosen_deg"])
                xi_gp, eta_gp, _, _, _ = propagate_gaia_dr4(pd.DataFrame([tgt_row]), float(fm["mjd_mid_utc"]), ra0, dec0)
                def inv_fn(xy):
                    Xr = build_plate_X(np.array([xy[0]]), np.array([xy[1]]), deg=deg_p, bp_rp=np.array([float(tgt_row["bp_rp"])]))[0]
                    return np.array([float(Xr @ bx_p) - float(xi_gp[0]), float(Xr @ be_p) - float(eta_gp[0])])
                sol_inv = least_squares(inv_fn, x0=[float(ts["tx_gaia"]), float(ts["ty_gaia"])])
                xg_exact, yg_exact = float(sol_inv.x[0]), float(sol_inv.x[1])
                ix, iy = int(round(xg_exact)), int(round(yg_exact))
                xf, yf = xg_exact - ix, yg_exact - iy
            else:
                ix, iy = int(ts["ix"]), int(ts["iy"])
                xf, yf = float(ts["x_fit"]), float(ts["y_fit"])
            st = img[iy - half : iy + half + 1, ix - half : ix + half + 1].copy()
            # Replace exact-zero Elixir bad-pixel masks with local radial median so they don't corrupt wings
            m_bg = (rr >= 19.0) & (np.abs(xx) > 4) & (st > 10.0)
            bg = float(np.median(st[m_bg]))
            st_clean = np.where(st <= 1.0, bg, st)
            sub = st_clean - bg
            # Shift so star wing center sits exactly at (0, 0) = (half, half)
            sub_c = nd_shift(sub, (-yf, -xf), order=3, mode="nearest")
            aligned_subs.append(sub_c)

            # Pad 41x41 halo template to 49x49
            t41 = ts["tmpl"]
            t49 = np.zeros((2 * half + 1, 2 * half + 1), dtype=float)
            pad = half - 20
            t49[pad : pad + 41, pad : pad + 41] = t41
            aligned_tmpls.append(t49)
            flux_tgt_list.append(float(fm["linearity_and_psf_audit"]["blind_predicted_target_flux_r6_adu"]))
            fwhm_list.append(float(fm["linearity_and_psf_audit"]["median_fwhm_pix"]))
            pix_scales.append(float(fm["initial_affine_blind"]["pixscale_arcsec"]))
            epochs_tcb.append(float(fm["epoch_jyr_tcb"]))

        # Median/mean stack normalized by each frame's predicted target flux (so flux units = fraction of target!)
        norm_subs = [s / fl for s, fl in zip(aligned_subs, flux_tgt_list)]
        stack_frac = np.mean(norm_subs, axis=0)
        tmpl_stack = np.mean(aligned_tmpls, axis=0)
        # Normalize tmpl_stack to sum=1 inside r<=6
        tmpl_stack /= float(tmpl_stack[rr <= 6.0].sum())
        fwhm_pix = float(np.mean(fwhm_list))
        pix_as = float(np.mean(pix_scales))
        ep_obs = float(np.mean(epochs_tcb))
        r_ap = 0.5 * fwhm_pix  # Mawet et al. 2014 FWHM-diameter aperture (radius = 0.5 * FWHM)

        # Subtract azimuthally-symmetric radial median (masking vertical bleed columns |x| <= 4!)
        rad_prof = np.zeros_like(stack_frac)
        for r_i in range(0, half + 1):
            m_ann = (rr >= max(0.0, r_i - 0.6)) & (rr < r_i + 0.6) & (np.abs(xx) > 4)
            if m_ann.sum() >= 6:
                rad_prof[ (rr >= r_i - 0.5) & (rr < r_i + 0.5) ] = float(np.median(stack_frac[m_ann]))
        resid_rad = stack_frac - rad_prof
        # Also compute 180-deg anti-symmetric residual (stack(x,y) - stack(-x,-y)) which cancels ALL even aberrations!
        resid_opp = stack_frac - stack_frac[::-1, ::-1]
        # Note: in resid_opp, a single point source adds +F at (x,y) and -F at (-x,-y), while symmetric wing cancels cleanly!

        # Aperture flux of unit template inside r_ap
        ap_frac_unit = float(tmpl_stack[rr <= r_ap].sum())

        # Save clearance stack for figure
        np.savez_compressed(
            f"cfh2000/results/clearance_stack_{stack_name}.npz",
            stack_frac=stack_frac, resid_rad=resid_rad, resid_opp=resid_opp,
            tmpl_stack=tmpl_stack, fwhm_pix=fwhm_pix, pix_as=pix_as,
            J_sky2pix=J_sky2pix, ep_obs=ep_obs,
        )

        # Evaluate EVERY future epoch coordinate!
        ep_checks = []
        for label, t_fut in future_epochs:
            d_east_as = pmra * (t_fut - ep_obs)
            d_north_as = pmdec * (t_fut - ep_obs)
            sep_as = math.hypot(d_east_as, d_north_as)
            dxy = J_sky2pix @ np.array([d_east_as, d_north_as])
            dx_p, dy_p = float(dxy[0]), float(dxy[1])
            r_pix = math.hypot(dx_p, dy_p)

            # Measure aperture flux at exact future coordinate in resid_rad
            m_tgt_ap = np.hypot(xx - dx_p, yy - dy_p) <= r_ap
            f_meas_rad = float(resid_rad[m_tgt_ap].sum()) / ap_frac_unit
            # Opposite-PA reference flux at (-dx_p, -dy_p)
            m_opp_ap = np.hypot(xx + dx_p, yy + dy_p) <= r_ap
            f_meas_opp = float((stack_frac[m_tgt_ap].sum() - stack_frac[m_opp_ap].sum()) / ap_frac_unit)

            # Non-overlapping FWHM-diameter reference apertures around the ring at radius r_pix
            # EXCLUDING the target aperture AND the vertical bleed strip |x| <= 4.5!
            n_ring_total = max(int(math.floor(2.0 * math.pi * r_pix / fwhm_pix)), 4)
            pa0 = math.atan2(dy_p, dx_p)
            ref_fluxes = []
            for k in range(1, n_ring_total):
                ang = pa0 + 2.0 * math.pi * k / n_ring_total
                rx_k = r_pix * math.cos(ang)
                ry_k = r_pix * math.sin(ang)
                if abs(rx_k) <= 4.5:  # exclude vertical bleed column!
                    continue
                if abs(rx_k) > half - 3 or abs(ry_k) > half - 3:
                    continue
                m_k = np.hypot(xx - rx_k, yy - ry_k) <= r_ap
                ref_fluxes.append(float(resid_rad[m_k].sum()) / ap_frac_unit)
            ref_fluxes = np.asarray(ref_fluxes, dtype=float)
            n_ref = len(ref_fluxes)
            sig_ring = float(np.std(ref_fluxes, ddof=1)) if n_ref >= 3 else float("nan")
            mean_ring = float(np.mean(ref_fluxes)) if n_ref >= 3 else 0.0
            snr_rad = (f_meas_rad - mean_ring) / (sig_ring * math.sqrt(1.0 + 1.0 / n_ref)) if n_ref >= 3 else float("nan")

            # Mawet et al. (2014) small-sample Student-t factors for FPF(3sigma)=1.35e-3 and FPF(5sigma)=2.87e-7
            nu = max(n_ref - 1, 1)
            tau_3 = float(student_t.ppf(1.0 - 1.3499e-3, df=nu) * math.sqrt(1.0 + 1.0 / n_ref))
            tau_5 = float(student_t.ppf(1.0 - 2.8665e-7, df=nu) * math.sqrt(1.0 + 1.0 / n_ref))
            dR_mawet3 = float(-2.5 * math.log10(max(tau_3 * sig_ring, 1e-9))) if n_ref >= 3 else float("nan")
            dR_mawet5 = float(-2.5 * math.log10(max(tau_5 * sig_ring, 1e-9))) if n_ref >= 3 else float("nan")
            dR_gauss5 = float(-2.5 * math.log10(max(5.0 * sig_ring, 1e-9))) if n_ref >= 3 else float("nan")

            # Explicit artificial background-star injection-recovery directly at (dx_p, dy_p)
            # Testing self-subtraction throughput when re-running radial median subtraction!
            f_inj = max(5.0 * sig_ring, 1e-4)
            st_inj = stack_frac + f_inj * nd_shift(tmpl_stack, (dy_p, dx_p), order=3, mode="constant")
            rp_inj = np.zeros_like(st_inj)
            for r_i in range(0, half + 1):
                m_ann = (rr >= max(0.0, r_i - 0.6)) & (rr < r_i + 0.6) & (np.abs(xx) > 4)
                if m_ann.sum() >= 6:
                    rp_inj[(rr >= r_i - 0.5) & (rr < r_i + 0.5)] = float(np.median(st_inj[m_ann]))
            res_inj = st_inj - rp_inj
            f_rec = float(res_inj[m_tgt_ap].sum()) / ap_frac_unit - f_meas_rad
            throughput = float(np.clip(f_rec / f_inj, 0.1, 1.2))
            dR_mawet3_corr = float(-2.5 * math.log10(max(tau_3 * sig_ring / throughput, 1e-9)))
            dR_mawet5_corr = float(-2.5 * math.log10(max(tau_5 * sig_ring / throughput, 1e-9)))

            # Also check detection of a bright background star if present, and approximate R mag (host R ~ 14.3)
            ep_checks.append({
                "future_epoch_label": label,
                "t_fut": t_fut,
                "pm_sep_arcsec": sep_as,
                "dx_pix": dx_p,
                "dy_pix": dy_p,
                "r_pix": r_pix,
                "outside_bleed_strip_abs_dx_gt_3": bool(abs(dx_p) > 3.0),
                "n_ring_ref_apertures": int(n_ref),
                "flux_frac_rad_sub": f_meas_rad,
                "flux_frac_opp_sub": f_meas_opp,
                "sigma_ring_frac": sig_ring,
                "snr_mawet_rad": snr_rad,
                "throughput": throughput,
                "tau_mawet3": tau_3,
                "tau_mawet5": tau_5,
                "delta_R_gauss5_mag": dR_gauss5,
                "delta_R_mawet3_mag": dR_mawet3_corr,
                "delta_R_mawet5_mag": dR_mawet5_corr,
                "approx_R_limit_mawet5": 14.3 + dR_mawet5_corr,
                "approx_R_limit_mawet3": 14.3 + dR_mawet3_corr,
            })

        # Also check outer blank-sky sensitivity at r = 3.0", 4.0", 5.0" (avoiding bleed strip)
        outer_lim = {}
        for r_as in (2.5, 3.5, 4.5):
            r_p = r_as / pix_as
            n_tot = max(int(math.floor(2.0 * math.pi * r_p / fwhm_pix)), 8)
            rf = []
            for k in range(n_tot):
                ang = 2.0 * math.pi * k / n_tot
                rx_k, ry_k = r_p * math.cos(ang), r_p * math.sin(ang)
                if abs(rx_k) <= 4.5 or abs(rx_k) > half - 3 or abs(ry_k) > half - 3:
                    continue
                rf.append(float(resid_rad[np.hypot(xx - rx_k, yy - ry_k) <= r_ap].sum()) / ap_frac_unit)
            rf = np.asarray(rf)
            sig_r = float(np.std(rf, ddof=1))
            t5 = float(student_t.ppf(1.0 - 2.8665e-7, df=len(rf) - 1) * math.sqrt(1.0 + 1.0 / len(rf)))
            outer_lim[f"{r_as:.1f}arcsec"] = {
                "n_ap": int(len(rf)),
                "delta_R_mawet5_mag": float(-2.5 * math.log10(t5 * sig_r)),
                "approx_R_mag": float(14.3 - 2.5 * math.log10(t5 * sig_r)),
            }

        results[stack_name] = {
            "frames": prods,
            "epoch_obs_tcb": ep_obs,
            "total_exptime_s": float(sum(cal["frames"][p]["exptime_s"] for p in prods)),
            "median_fwhm_arcsec": fwhm_pix * pix_as,
            "pixscale_arcsec": pix_as,
            "future_epoch_clearance": ep_checks,
            "outer_sky_limits": outer_lim,
        }
    return results


def run_companion_pull_power(res_99: dict) -> dict:
    """Assess standalone & incremental astrometric power of 1999.11 CFH12K (-18.39 yr lever)
    for a low-mass stellar companion at d = 79.43 pc with contrast dG > 5 (M2 in [0.08, 0.16] Msun
    around M1 = 0.32 Msun M3V host), comparing:
      (1) Actual calibrated 1999.11 3-frame wing precision (~7.1, 8.2 mas conservative / ~5.7, 6.6 mas nominal)
      (2) The target <6 mas precision goal
      (3) Standalone Gaia DR4 6p + CFHT 2007.86 (./long211: 4.0, 3.8 mas at -9.64 yr)
      (4) Incremental curvature/acceleration power vs Gaia DR4 5-yr epoch astrometry (0.0184, 0.0133 mas/yr^2
          as reported in ./long211/REPORT.md).
    """
    d_pc = 79.43
    m1 = 0.323  # Msun (M3V host, matching long211)
    dt_99 = abs(res_99["dt_yr_from_2017_5"])  # 18.3875 yr
    C_99 = np.array(res_99["cov_total_mas2"], dtype=float)
    C_99_cons = np.array(res_99["cov_total_cons_mas2"], dtype=float)
    sig_99_1d = math.sqrt(0.5 * (C_99[0, 0] + C_99[1, 1]))
    sig_99_cons_1d = math.sqrt(0.5 * (C_99_cons[0, 0] + C_99_cons[1, 1]))

    # Proper motion anomaly ceiling (3sigma) over 18.39 yr:
    pma_1sig_99 = sig_99_1d / dt_99
    pma_3sig_99 = 3.0 * pma_1sig_99
    # Equivalent smooth quadratic acceleration precision: delta_x = 0.5 * a * dt^2 -> sigma_a = 2 * sigma / dt^2
    acc_1sig_99 = 2.0 * sig_99_1d / (dt_99 ** 2)
    acc_1sig_99_cons = 2.0 * sig_99_cons_1d / (dt_99 ** 2)
    acc_1sig_goal6 = 2.0 * 6.0 / (dt_99 ** 2)
    # Compare with long211 CFHT 2007.86 (3.90 mas over 9.642 yr -> 0.0840 mas/yr^2) and Gaia DR4 (~0.0158 mas/yr^2)!
    acc_1sig_long211 = 0.0840
    acc_1sig_gaia_ep = math.sqrt(0.5 * (0.0184 ** 2 + 0.0133 ** 2))  # 0.0161 mas/yr^2

    # Monte Carlo bound companion pull simulation at d = 79.43 pc for dG > 5 (f_light < 0.01 -> f_phot ~ q/(1+q))!
    # For M1 = 0.323 Msun, a companion with dG > 5 has M2 ~ 0.08-0.14 Msun (late M6V-M9V / brown dwarf boundary),
    # or dark remnant/WD! Let's simulate M2 in [0.08, 0.14] Msun (dG > 5 luminous late-M / BD) across semi-major axis bins!
    rng = np.random.default_rng(211904757)
    n_sim = 12000
    a_bins = [(1.0, 3.0), (3.0, 8.0), (8.0, 20.0), (20.0, 50.0), (50.0, 100.0)]
    bin_results = []
    # Exact 2D chi2 3sigma threshold (p = 0.0027 -> chi2_2 = 11.829)
    chi2_3sig = float(chi2.ppf(0.9973002, df=2))
    C_inv_99 = np.linalg.inv(C_99)
    C_inv_cons = np.linalg.inv(C_99_cons)
    C_inv_goal = np.linalg.inv(np.diag([6.0 ** 2, 6.0 ** 2]))
    d_obs = np.array([res_99["delta_ra_star_mas"], res_99["delta_dec_mas"]])
    d2_null_99 = float(d_obs @ C_inv_99 @ d_obs)

    # Approximate Gaia 5-yr linear fit absorption on [2014.9, 2019.9] (5 uniformly spaced epochs centered at 2017.5)
    t_gaia = np.linspace(-2.5, 2.5, 11)
    t_cfh99 = -dt_99

    for a_lo, a_hi in a_bins:
        a_au = 10.0 ** rng.uniform(math.log10(a_lo), math.log10(a_hi), size=n_sim)
        m2 = rng.uniform(0.08, 0.14, size=n_sim)  # low-mass M6-M9 companion with dG > 5
        q = m2 / m1
        # Contrast dG > 5 => flux fraction < 1% => photocenter factor f_phot = q/(1+q) - 0.005
        f_phot = np.maximum(q / (1.0 + q) - 0.005, 0.0)
        p_yr = np.sqrt(a_au ** 3 / (m1 + m2))
        e = rng.uniform(0.0, 0.7, size=n_sim)
        cos_i = rng.uniform(-1.0, 1.0, size=n_sim)
        sin_i = np.sqrt(1.0 - cos_i ** 2)
        om = rng.uniform(0.0, 2.0 * math.pi, size=n_sim)
        Om = rng.uniform(0.0, 2.0 * math.pi, size=n_sim)
        M0 = rng.uniform(0.0, 2.0 * math.pi, size=n_sim)

        # Thiele-Innes constants (in mas for photocenter orbit)
        a_phot_mas = (a_au / d_pc) * 1000.0 * f_phot
        co, so = np.cos(om), np.sin(om)
        cO, sO = np.cos(Om), np.sin(Om)
        A = a_phot_mas * (co * cO - so * sO * cos_i)
        B = a_phot_mas * (co * sO + so * cO * cos_i)
        F = a_phot_mas * (-so * cO - co * sO * cos_i)
        G = a_phot_mas * (-so * sO + co * cO * cos_i)

        def eval_pos(t_yr_scalar: float) -> Tuple[np.ndarray, np.ndarray]:
            M = M0 + 2.0 * math.pi * t_yr_scalar / p_yr
            # 4 Newton steps for Kepler's equation E - e sin E = M
            E = M.copy()
            for _ in range(4):
                E = E - (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
            X_orb = np.cos(E) - e
            Y_orb = np.sqrt(1.0 - e ** 2) * np.sin(E)
            # Standard astrometry: x = North (Dec) = A*X + F*Y, y = East (RA*) = B*X + G*Y
            dec_mas = A * X_orb + F * Y_orb
            ra_mas = B * X_orb + G * Y_orb
            return ra_mas, dec_mas

        # Evaluate at 11 Gaia epochs in [-2.5, +2.5] to fit Gaia's linear (pos + pm) absorption
        ra_g = np.zeros((len(t_gaia), n_sim))
        dec_g = np.zeros((len(t_gaia), n_sim))
        for k, tk in enumerate(t_gaia):
            ra_g[k], dec_g[k] = eval_pos(float(tk))
        # Linear fit y(t) = c0 + c1*t at t_gaia (mean t_gaia = 0!)
        c0_ra = np.mean(ra_g, axis=0)
        c1_ra = np.sum(t_gaia[:, None] * ra_g, axis=0) / np.sum(t_gaia ** 2)
        c0_dec = np.mean(dec_g, axis=0)
        c1_dec = np.sum(t_gaia[:, None] * dec_g, axis=0) / np.sum(t_gaia ** 2)

        # Position at 1999.11 minus Gaia linear prediction!
        ra_99, dec_99 = eval_pos(t_cfh99)
        m_ra = ra_99 - (c0_ra + c1_ra * t_cfh99)
        m_dec = dec_99 - (c0_dec + c1_dec * t_cfh99)

        # Compute 3sigma exclusion fraction (standalone against Gaia 6p linear prediction)
        # Observed likelihood ratio: (d_obs - m)^T C^-1 (d_obs - m) - d_obs^T C^-1 d_obs > chi2_3sig
        # Also compute expected (null d_obs=0) sensitivity m^T C^-1 m > chi2_3sig
        diff_ra = d_obs[0] - m_ra
        diff_dec = d_obs[1] - m_dec
        d2_obs_99 = (
            C_inv_99[0, 0] * diff_ra ** 2
            + 2.0 * C_inv_99[0, 1] * diff_ra * diff_dec
            + C_inv_99[1, 1] * diff_dec ** 2
        )
        d2_exp_99 = (
            C_inv_99[0, 0] * m_ra ** 2
            + 2.0 * C_inv_99[0, 1] * m_ra * m_dec
            + C_inv_99[1, 1] * m_dec ** 2
        )
        d2_exp_cons = (
            C_inv_cons[0, 0] * m_ra ** 2
            + 2.0 * C_inv_cons[0, 1] * m_ra * m_dec
            + C_inv_cons[1, 1] * m_dec ** 2
        )
        d2_exp_goal6 = (m_ra ** 2 + m_dec ** 2) / 36.0

        # Also check fraction detectable by Gaia 5-yr curvature alone (RMS nonlinear residual > 0.15 mas ~ 3sigma Gaia)
        nl_ra = ra_g - (c0_ra[None, :] + c1_ra[None, :] * t_gaia[:, None])
        nl_dec = dec_g - (c0_dec[None, :] + c1_dec[None, :] * t_gaia[:, None])
        gaia_nl_rms = np.sqrt(np.mean(nl_ra ** 2 + nl_dec ** 2, axis=0))
        # Gaia 47-transit AL precision ~ 0.04 mas -> 3sigma curvature detection threshold ~ 0.10 mas RMS
        gaia_det = gaia_nl_rms > 0.10

        cfh_det_99 = (d2_obs_99 - d2_null_99) > chi2_3sig
        cfh_exp_99 = d2_exp_99 > chi2_3sig
        cfh_exp_cons = d2_exp_cons > chi2_3sig
        cfh_exp_goal6 = d2_exp_goal6 > chi2_3sig

        bin_results.append({
            "a_au_bin": f"{a_lo:.0f}-{a_hi:.0f} au",
            "median_signal_mas": float(np.median(np.hypot(m_ra, m_dec))),
            "p90_signal_mas": float(np.quantile(np.hypot(m_ra, m_dec), 0.90)),
            "standalone_excl_obs_99_pct": float(100.0 * np.mean(cfh_det_99)),
            "standalone_sens_nom_99_pct": float(100.0 * np.mean(cfh_exp_99)),
            "standalone_sens_cons_99_pct": float(100.0 * np.mean(cfh_exp_cons)),
            "standalone_sens_goal6mas_pct": float(100.0 * np.mean(cfh_exp_goal6)),
            "gaia5yr_approx_det_pct": float(100.0 * np.mean(gaia_det)),
            "incremental_over_gaia5yr_obs_99_pct": float(100.0 * np.mean(cfh_det_99 & (~gaia_det))),
        })

    return {
        "lever_arm_yr": dt_99,
        "sigma_1d_nom_mas": sig_99_1d,
        "sigma_1d_cons_mas": sig_99_cons_1d,
        "pma_3sigma_ceiling_mas_yr": pma_3sig_99,
        "equiv_1sigma_accel_1999_nom_mas_yr2": acc_1sig_99,
        "equiv_1sigma_accel_1999_cons_mas_yr2": acc_1sig_99_cons,
        "equiv_1sigma_accel_goal6_mas_yr2": acc_1sig_goal6,
        "long211_cfht2007_1sigma_accel_mas_yr2": acc_1sig_long211,
        "gaia_dr4_epoch_1sigma_accel_mas_yr2": acc_1sig_gaia_ep,
        "ratio_accel_1999_vs_gaia_dr4": acc_1sig_99 / acc_1sig_gaia_ep,
        "ratio_accel_1999_vs_cfht2007": acc_1sig_99 / acc_1sig_long211,
        "companion_sim_dG_gt_5": bin_results,
    }


def main() -> None:
    plock, clock = verify_both_locks()
    print(f"Verified BOTH locks: protocol ({plock['locked_utc']}) + calibration ({clock['locked_utc']})")
    cal = json.loads(Path("cfh2000/results/control_only_calibration.json").read_text())
    gaia = pd.read_parquet("cfh2000/data/gaia_dr4_locked_field.parquet")
    tgt_row = gaia[gaia["is_target"]].iloc[0]
    ra0, dec0 = float(tgt_row["ra"]), float(tgt_row["dec"])

    print("\n--- 1. Measuring EPIC 211904757 on 531859p (5 s R, defocused/trailed) ---")
    res_59 = measure_531859_target(cal, tgt_row, ra0, dec0)
    print(json.dumps(res_59, indent=2))

    print("\n--- 2. Measuring EPIC 211904757 on 1999-02-11 (3x180 s R) & 2000-05-04 (2x300 s R) ---")
    res_deep = measure_deep_target_wing(cal, tgt_row, ra0, dec0)
    for p, d in res_deep["per_frame"].items():
        print(
            f"  {p}: crater={d['has_adc_foldover_crater']} max={d['peak_max_adu']:.0f} center={d['center_pixel_adu']:.0f} "
            f"-> d=({d['delta_ra_star_mas']:+6.2f}, {d['delta_dec_mas']:+6.2f}) mas (chi2_red={d['chi2_red']:.2f})"
        )
    e99 = res_deep["epoch_1999_3frame_wing"]
    print(
        f"\n  >>> 1999.1125 3-FRAME COMBINED (obs - Gaia DR4 6p): "
        f"({e99['delta_ra_star_mas']:+.2f} +/- {e99['sigma_total_mas'][0]:.2f}, "
        f"{e99['delta_dec_mas']:+.2f} +/- {e99['sigma_total_mas'][1]:.2f}) mas "
        f"[rho={e99['rho_total']:+.3f}, {e99['mahalanobis_sigma']:.2f}sigma, p={e99['p_value_chi2_2']:.3f}, "
        f"cons={e99['mahalanobis_sigma_cons']:.2f}sigma, pct_ctrl={e99['percentile_among_11_sat_controls']:.1f}%]"
    )
    print("  >>> Bias-corrected variant:", e99["bias_corrected_variant"])

    print("\n--- 3. Explicit Shift & Companion Injection-Recovery Checks ---")
    inj = run_explicit_injection_checks(cal)
    for s in inj["shift_injection_recovery"]:
        print(f"  Shift {s['injected_mas']} mas -> mean err={np.round(s['mean_recovery_err_mas'], 2)}, RMS={np.round(s['rms_recovery_err_mas'], 2)} mas")
    for c in inj["companion_wing_pull_injection"]:
        print(f"  Comp sep={c['sep_arcsec']:.2f}\" dR={c['delta_R_mag']:.0f} -> theory_CoL={c['theoretical_col_shift_mas']:.2f} mas, wing_pull=({c['measured_wing_pull_x_mas']:+.2f}, {c['measured_wing_pull_y_mas']:+.2f}) mas")

    print("\n--- 4. Fixed-Background Clearance at 2015.4-2026.0 Sky Positions ---")
    clr = run_fixed_background_clearance(cal, tgt_row, ra0, dec0)
    for sname, sd in clr.items():
        print(f"  {sname} (epoch={sd['epoch_obs_tcb']:.2f}, FWHM={sd['median_fwhm_arcsec']:.2f}\"):")
        for ep in sd["future_epoch_clearance"]:
            print(
                f"    {ep['future_epoch_label']:16s} sep={ep['pm_sep_arcsec']:.2f}\" (dx={ep['dx_pix']:+.1f},dy={ep['dy_pix']:+.1f}) "
                f"SNR={ep['snr_mawet_rad']:+.2f} T={ep['throughput']:.2f} "
                f"dR(Mawet5)={ep['delta_R_mawet5_mag']:.2f} (R~{ep['approx_R_limit_mawet5']:.1f}), "
                f"dR(Mawet3)={ep['delta_R_mawet3_mag']:.2f} (R~{ep['approx_R_limit_mawet3']:.1f})"
            )
        print("    Outer sky limits:", sd["outer_sky_limits"])

    print("\n--- 5. Companion-Pull Power Assessment (79.43 pc, dG > 5, 18.39 yr lever) ---")
    pwr = run_companion_pull_power(e99)
    print(
        f"  1999.11 1sigma accel = {pwr['equiv_1sigma_accel_1999_nom_mas_yr2']:.4f} mas/yr^2 "
        f"(cons: {pwr['equiv_1sigma_accel_1999_cons_mas_yr2']:.4f}; 6mas goal: {pwr['equiv_1sigma_accel_goal6_mas_yr2']:.4f}; "
        f"CFHT 2007.86: {pwr['long211_cfht2007_1sigma_accel_mas_yr2']:.4f}; Gaia DR4 5yr: {pwr['gaia_dr4_epoch_1sigma_accel_mas_yr2']:.4f})"
    )
    for b in pwr["companion_sim_dG_gt_5"]:
        print(
            f"    {b['a_au_bin']:10s}: med_sig={b['median_signal_mas']:5.1f} mas, "
            f"standalone_obs={b['standalone_excl_obs_99_pct']:5.1f}%, "
            f"sens_nom={b['standalone_sens_nom_99_pct']:5.1f}%, "
            f"sens_goal6={b['standalone_sens_goal6mas_pct']:5.1f}%, "
            f"incr_over_Gaia5yr={b['incremental_over_gaia5yr_obs_99_pct']:5.2f}%"
        )

    bundle = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "protocol_lock_utc": plock["locked_utc"],
        "protocol_sha256": plock["protocol_sha256"],
        "calibration_lock_utc": clock["locked_utc"],
        "calibration_sha256": clock["calibration_sha256"],
        "target_531859p": res_59,
        "target_deep_wings": res_deep,
        "injection_checks": inj,
        "fixed_background_clearance": clr,
        "companion_pull_power": pwr,
    }
    out_p = Path("cfh2000/results/target_measurement_bundle.json")
    out_p.write_text(json.dumps(bundle, indent=2) + "\n")

    # Export portable covariance NPZ + JSON for downstream reuse
    cov_portable = {
        "target_gaia_dr4_source_id": int(TARGET_SID),
        "epoch_1999_jyr_tcb": e99["epoch_jyr_tcb"],
        "dt_yr_from_2017_5": e99["dt_yr_from_2017_5"],
        "residual_obs_minus_gaia6p_mas": [e99["delta_ra_star_mas"], e99["delta_dec_mas"]],
        "cov_cfht_1999_mas2": e99["cov_cfht_mas2"],
        "cov_cfht_1999_cons_mas2": e99["cov_cfht_cons_mas2"],
        "cov_gaia_prop_1999_mas2": e99["cov_gaia_mas2"],
        "cov_total_1999_mas2": e99["cov_total_mas2"],
        "cov_total_1999_cons_mas2": e99["cov_total_cons_mas2"],
        "X_C_6p_1999": e99["X_C_6p"],
        "control_wing_bias_mas": e99["bias_corrected_variant"]["control_mean_bias_mas"],
        "caveat": "Derived from outer-halo masked-wing fitting (r=6.5-16 pix, |dx|>3) on 3x180s R saturated frames with ADC fold-over core; 1sigma=(5.8, 6.7) mas nominal / (7.1, 8.3) mas conservative p84; carries empirical -6.0 mas Dec bias on non-target saturated controls. Do NOT treat as validation or combine blindly with probabilities.",
    }
    Path("cfh2000/results/portable_covariance_1999.json").write_text(json.dumps(cov_portable, indent=2) + "\n")
    np.savez_compressed(
        "cfh2000/results/portable_covariance_1999.npz",
        d_obs=np.array([e99["delta_ra_star_mas"], e99["delta_dec_mas"]]),
        Sigma_C=np.array(e99["cov_cfht_mas2"]),
        Sigma_C_cons=np.array(e99["cov_cfht_cons_mas2"]),
        Sigma_Gaia=np.array(e99["cov_gaia_mas2"]),
        Sigma_d=np.array(e99["cov_total_mas2"]),
        Sigma_d_cons=np.array(e99["cov_total_cons_mas2"]),
        X_C=np.array(e99["X_C_6p"]),
    )
    print(f"\nSaved {out_p} and portable covariance bundle.")


if __name__ == "__main__":
    main()
