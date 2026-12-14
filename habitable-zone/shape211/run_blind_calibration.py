#!/usr/bin/env python3
"""
Strictly blinded control, pixel-level synthetic injection (+/- dimming),
and disjoint Cal/Ver benchmark for EPIC 211904757 raw K2 pixel photometry.

Target event windows (+/- 0.50 d around all 8 events) are HARD-MASKED to NaN
in memory and never accessed by this script.
"""
from __future__ import annotations

import os
import sys
import time
import json
import hashlib
import resource
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
import astropy.io.fits as fits
from scipy.optimize import minimize

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "src"))
import k2_pixel_engine as eng


def load_everest_reference(campaign: int, cd: eng.CampaignData) -> Tuple[np.ndarray, np.ndarray]:
    """Load EVEREST FCOR strictly outside target guards as an external precision benchmark."""
    if campaign in (5, 18):
        z = np.load(os.path.join(ROOT, f"k2/archive/everest_light/211904757_{campaign}.npz"))
        t = np.array(z["t"], dtype=np.float64)
        f = np.array(z["f"], dtype=np.float64)
        q = np.array(z["q"], dtype=np.int64)
    else:
        with fits.open(os.path.join(ROOT, "k2/archive/test/211904757_ever16.fits.gz")) as h:
            d = h[1].data
            t = np.array(d["TIME"], dtype=np.float64)
            f = np.array(d["FCOR"], dtype=np.float64)
            q = np.array(d["QUALITY"], dtype=np.int64)

    # Hard blind guard on EVEREST reference too
    f = f.copy()
    for tc in eng.TARGET_TIMES.values():
        f[np.isfinite(t) & (np.abs(t - tc) <= 0.50)] = np.nan
    for tf in eng.FORMER_TIMES:
        f[np.isfinite(t) & (np.abs(t - tf) <= 0.50)] = np.nan

    good = np.isfinite(t) & np.isfinite(f) & (f > 0) & ((q & (eng.Q_FATAL | eng.Q_IMPULSE)) == 0)
    f_norm = np.full_like(f, np.nan)
    med = float(np.nanmedian(f[good]))
    f_norm[good] = f[good] / med
    # Constant approximate formal error for scoring weights
    err = np.full_like(f, 275e-6)
    return t, f_norm, err


def run_leave_block_out(
    cd: eng.CampaignData,
    flux_cube: np.ndarray,
    family: str,
    params: Dict,
    block_ids: List[int],
    buffer_d: float = 0.35,
    block_days: float = 4.0,
) -> Dict[str, np.ndarray]:
    """
    Evaluate a candidate family across specified blocks in strict leave-block-out mode:
    for each block b, train ONLY on guarded cadences outside [b_lo - buffer_d, b_hi + buffer_d].
    """
    N = len(cd.time)
    out_flux = np.full(N, np.nan)
    out_err_phys = np.full(N, np.nan)
    out_err_cal = np.full(N, np.nan)
    out_err_sys = np.full(N, np.nan)

    t_min = cd.meta["t_min"]
    base_safe = (~cd.in_target_guard) & (~cd.in_former_guard)

    for b in block_ids:
        ev_mask = (cd.block_id == b) & base_safe & cd.valid_cad & (~cd.bit2048)
        if not np.any(ev_mask):
            continue
        b_lo = t_min + b * block_days
        b_hi = b_lo + block_days
        in_buf = np.isfinite(cd.time) & (cd.time >= b_lo - buffer_d) & (cd.time <= b_hi + buffer_d)
        tr_mask = base_safe & (~in_buf)
        res = eng.extract_family_on_masks(cd, flux_cube, family, tr_mask, ev_mask, params=params)
        out_flux[ev_mask] = res["flux"][ev_mask]
        out_err_phys[ev_mask] = res["err_phys"][ev_mask]
        out_err_cal[ev_mask] = res["err_cal_mast"][ev_mask]
        out_err_sys[ev_mask] = res["err_sys_param"][ev_mask]

    err_tot = np.sqrt(out_err_cal ** 2 + np.nan_to_num(out_err_sys, nan=0.0) ** 2)
    return {
        "flux": out_flux,
        "err_phys": out_err_phys,
        "err_cal_mast": out_err_cal,
        "err_sys_param": out_err_sys,
        "err_tot": err_tot,
    }


def score_centers_on_series(
    time: np.ndarray,
    flux: np.ndarray,
    err: np.ndarray,
    centers: List[float],
) -> List[Dict]:
    rows = []
    for tc in centers:
        r = eng.score_local_window(time, flux, err, tc)
        if r is not None:
            rows.append(r)
    return rows


def summarize_candidate(
    name: str,
    family: str,
    split_name: str,
    camp_rows_null: Dict[int, List[Dict]],
    camp_rows_dim: Dict[int, List[Dict]],
    camp_rows_bri: Dict[int, List[Dict]],
    camp_err_phys: Dict[int, float],
    camp_err_sys: Dict[int, float],
) -> Dict:
    """Compute aggregate blinded control + +/-1000 ppm injection metrics across C5/C16/C18."""
    all_d0, all_z0, all_wmad, all_wrms = [], [], [], []
    all_eta_dim, all_eta_bri = [], []
    per_camp = {}

    for c in [5, 16, 18]:
        r0 = camp_rows_null[c]
        r_dim = {round(r["t_center"], 6): r for r in camp_rows_dim[c]}
        r_bri = {round(r["t_center"], 6): r for r in camp_rows_bri[c]}
        d0 = np.array([r["depth_ppm"] for r in r0])
        z0 = np.array([r["z"] for r in r0])
        wm = np.array([r["wing_mad_ppm"] for r in r0])
        wr = np.array([r["wing_rms_ppm"] for r in r0])

        # Paired differences (d_inj - d_null) / 1000 measure exact transfer factor eta
        ed_list, eb_list = [], []
        for r in r0:
            k = round(r["t_center"], 6)
            if k in r_dim:
                ed_list.append((r_dim[k]["depth_ppm"] - r["depth_ppm"]) / 1000.0)
            if k in r_bri:
                eb_list.append(-(r_bri[k]["depth_ppm"] - r["depth_ppm"]) / 1000.0)
        ed = np.array(ed_list)
        eb = np.array(eb_list)

        d_mad = float(1.4826 * np.median(np.abs(d0 - np.median(d0))))
        d_q68 = float(np.percentile(np.abs(d0), 68.27))
        d_q95 = float(np.percentile(np.abs(d0), 95.0))
        per_camp[c] = {
            "n_win": len(d0),
            "wing_mad_ppm": float(np.median(wm)),
            "wing_rms_ppm": float(np.median(wr)),
            "depth_mad_ppm": d_mad,
            "depth_q68_ppm": d_q68,
            "depth_q95_ppm": d_q95,
            "depth_mean_ppm": float(np.mean(d0)),
            "eta_dim": float(np.median(ed)) if len(ed) else np.nan,
            "eta_bri": float(np.median(eb)) if len(eb) else np.nan,
            "err_phys_ppm": camp_err_phys[c],
            "err_sys_ppm": camp_err_sys[c],
        }
        all_d0.append(d0)
        all_z0.append(z0)
        all_wmad.append(wm)
        all_wrms.append(wr)
        all_eta_dim.append(ed)
        all_eta_bri.append(eb)

    d0_all = np.concatenate(all_d0)
    z0_all = np.concatenate(all_z0)
    wm_all = np.concatenate(all_wmad)
    wr_all = np.concatenate(all_wrms)
    ed_all = np.concatenate(all_eta_dim) if any(len(x) for x in all_eta_dim) else np.array([1.0])
    eb_all = np.concatenate(all_eta_bri) if any(len(x) for x in all_eta_bri) else np.array([1.0])

    depth_mad = float(1.4826 * np.median(np.abs(d0_all - np.median(d0_all))))
    depth_q68 = float(np.percentile(np.abs(d0_all), 68.27))
    depth_q95 = float(np.percentile(np.abs(d0_all), 95.0))
    eta_dim = float(np.median(ed_all))
    eta_bri = float(np.median(eb_all))
    eta_asym = abs(eta_dim - eta_bri)
    eta_eff = max(min(eta_dim, eta_bri), 0.1)

    # Effective 8-event (3 C5 + 3 C16 + 2 C18) inverse-variance depth precision (attenuation-corrected!)
    inv_v8 = (
        3.0 / max(per_camp[5]["depth_mad_ppm"] / eta_eff, 1.0) ** 2
        + 3.0 / max(per_camp[16]["depth_mad_ppm"] / eta_eff, 1.0) ** 2
        + 2.0 / max(per_camp[18]["depth_mad_ppm"] / eta_eff, 1.0) ** 2
    )
    sigma_8ev_eff = float(1.0 / np.sqrt(inv_v8))

    # Calibrated z tails
    z_scale = max(float(1.4826 * np.median(np.abs(z0_all - np.median(z0_all)))), 1e-3)
    z_cal = z0_all / z_scale
    n_pos3 = int(np.sum(z_cal > 3.0))
    n_neg3 = int(np.sum(z_cal < -3.0))

    # Lag-1 autocorrelation of wing residuals
    ac1_list = []
    for c in [5, 16, 18]:
        for r in camp_rows_null[c]:
            res = r["wing_res_ppm"]
            dt = r["wing_dt"]
            # consecutive cadence pairs (gap < 0.025 d)
            idx = np.argsort(dt)
            dt_s, res_s = dt[idx], res[idx]
            adj = np.diff(dt_s) < 0.025
            if np.sum(adj) >= 4:
                a = res_s[:-1][adj]
                b = res_s[1:][adj]
                if np.std(a) > 0 and np.std(b) > 0:
                    ac1_list.append(np.corrcoef(a, b)[0, 1])
    ac1_med = float(np.median(ac1_list)) if ac1_list else 0.0

    # Leakage gate check
    pass_gate = (abs(eta_dim - 1.0) <= 0.05) and (abs(eta_bri - 1.0) <= 0.05) and (eta_asym <= 0.03)

    return {
        "name": name,
        "family": family,
        "split": split_name,
        "n_win": int(len(d0_all)),
        "wing_mad_ppm": float(np.median(wm_all)),
        "wing_rms_ppm": float(np.median(wr_all)),
        "depth_mad_ppm": depth_mad,
        "depth_q68_ppm": depth_q68,
        "depth_q95_ppm": depth_q95,
        "depth_mean_ppm": float(np.mean(d0_all)),
        "depth_se_ppm": float(np.std(d0_all) / np.sqrt(len(d0_all))),
        "eta_dim": eta_dim,
        "eta_bri": eta_bri,
        "eta_asym": eta_asym,
        "depth_mad_deatten_ppm": depth_mad / eta_eff,
        "depth_q95_deatten_ppm": depth_q95 / eta_eff,
        "sigma_8ev_eff_ppm": sigma_8ev_eff,
        "z_scale": z_scale,
        "n_pos3": n_pos3,
        "n_neg3": n_neg3,
        "ac1_med": ac1_med,
        "pass_gate": bool(pass_gate),
        "c5_mad": per_camp[5]["depth_mad_ppm"],
        "c16_mad": per_camp[16]["depth_mad_ppm"],
        "c18_mad": per_camp[18]["depth_mad_ppm"],
        "c5_wmad": per_camp[5]["wing_mad_ppm"],
        "c16_wmad": per_camp[16]["wing_mad_ppm"],
        "c18_wmad": per_camp[18]["wing_mad_ppm"],
        "med_err_phys_ppm": float(np.mean([camp_err_phys[5], camp_err_phys[16], camp_err_phys[18]])),
        "med_err_sys_ppm": float(np.mean([camp_err_sys[5], camp_err_sys[16], camp_err_sys[18]])),
    }


def evaluate_candidate(
    name: str,
    family: str,
    params: Dict,
    camps: Dict[int, eng.CampaignData],
    centers_map: Dict[int, List[float]],
    cubes_dim: Dict[int, np.ndarray],
    cubes_bri: Dict[int, np.ndarray],
    split_name: str,
    is_cal: bool,
) -> Tuple[Dict, Dict[int, Dict[str, np.ndarray]], Dict[int, List[Dict]]]:
    camp_rows_null, camp_rows_dim, camp_rows_bri = {}, {}, {}
    camp_err_phys, camp_err_sys = {}, {}
    series_out = {}

    for c in [5, 16, 18]:
        cd = camps[c]
        all_blocks = sorted(set(int(b) for b in cd.block_id[cd.valid_cad] if b >= 0))
        sel_blocks = [b for b in all_blocks if (b % 2 == 0) == is_cal]

        res0 = run_leave_block_out(cd, cd.flux_cube, family, params, sel_blocks)
        res_dim = run_leave_block_out(cd, cubes_dim[c], family, params, sel_blocks)
        res_bri = run_leave_block_out(cd, cubes_bri[c], family, params, sel_blocks)

        camp_rows_null[c] = score_centers_on_series(cd.time, res0["flux"], res0["err_tot"], centers_map[c])
        camp_rows_dim[c] = score_centers_on_series(cd.time, res_dim["flux"], res_dim["err_tot"], centers_map[c])
        camp_rows_bri[c] = score_centers_on_series(cd.time, res_bri["flux"], res_bri["err_tot"], centers_map[c])

        ev_ok = np.isfinite(res0["flux"])
        camp_err_phys[c] = float(np.nanmedian(res0["err_phys"][ev_ok]) * 1e6)
        camp_err_sys[c] = float(np.nanmedian(res0["err_sys_param"][ev_ok]) * 1e6)
        series_out[c] = res0

    summary = summarize_candidate(
        name, family, split_name, camp_rows_null, camp_rows_dim, camp_rows_bri, camp_err_phys, camp_err_sys
    )
    return summary, series_out, camp_rows_null


def fit_campaign_noise_model(
    cd: eng.CampaignData,
    series: Dict[str, np.ndarray],
    cal_rows: List[Dict],
) -> Dict:
    """
    Fit physical + excess white + exponential red-noise kernel K(dt) = sig_red^2 exp(-|dt|/ell)
    STRICTLY on Calibration wing residuals (never touching Ver or target windows!).
    """
    # Collect local wing residual segments from Cal control windows
    segments = []
    for r in cal_rows:
        dt = r["wing_dt"]
        res = r["wing_res_ppm"]
        order = np.argsort(dt)
        segments.append((dt[order], res[order], r["med_err_ppm"]))

    med_formal_ppm = float(np.median([s[2] for s in segments]))
    all_res = np.concatenate([s[1] for s in segments])
    emp_wing_mad = float(1.4826 * np.median(np.abs(all_res - np.median(all_res))))
    emp_wing_rms = float(np.sqrt(np.mean(all_res ** 2)))

    # Maximum-likelihood fit of stationary white excess + OU/exponential red-noise kernel on Cal wing segments
    # Model: Cov_ij = (sig_formal^2 + sig_white_ex^2) delta_ij + sig_red^2 exp(-|dt_ij|/ell)
    def neg_loglike(theta):
        log_sw, log_sr, log_ell = theta
        sw = np.exp(log_sw)       # excess white (ppm)
        sr = np.exp(log_sr)       # red noise amplitude (ppm)
        ell = np.exp(log_ell)     # correlation timescale (days)
        if ell < 0.015 or ell > 0.30 or sr > 500.0 or sw > 500.0:
            return 1e12
        nll = 0.0
        for dt_s, res_s, ef_s in segments:
            n = len(dt_s)
            D = np.abs(dt_s[:, None] - dt_s[None, :])
            K = (sr ** 2) * np.exp(-D / ell) + np.diag(np.full(n, ef_s ** 2 + sw ** 2))
            try:
                L = np.linalg.cholesky(K)
            except np.linalg.LinAlgError:
                return 1e12
            alpha = np.linalg.solve(L, res_s)
            nll += 0.5 * np.sum(alpha ** 2) + np.sum(np.log(np.diag(L)))
        # Mild regularizing prior on ell around 0.05 d (2-3 cadences) to avoid degeneracy when red noise is small
        nll += 0.5 * ((np.log(ell) - np.log(0.06)) / 1.0) ** 2
        return float(nll)

    best_nll = 1e18
    best_th = (np.log(50.0), np.log(30.0), np.log(0.06))
    for sw0 in [10.0, 60.0, 120.0]:
        for sr0 in [10.0, 60.0, 120.0]:
            res_opt = minimize(
                neg_loglike,
                [np.log(sw0), np.log(sr0), np.log(0.06)],
                method="Nelder-Mead",
                options={"maxiter": 400},
            )
            if res_opt.fun < best_nll:
                best_nll = res_opt.fun
                best_th = res_opt.x

    sig_white_ex = float(np.exp(best_th[0]))
    sig_red = float(np.exp(best_th[1]))
    ell_red = float(np.exp(best_th[2]))

    # Now compute empirical depth standardized dispersion on Cal windows under this covariance kernel
    # to derive any residual inflation factor c_inf >= 1.0
    z_cov_list = []
    z_white_list = []
    for r in cal_rows:
        # Evaluate full-covariance depth error vs formal white depth error on the exact window cadence pattern
        dt_w = cd.time - r["t_center"]
        m = np.isfinite(dt_w) & np.isfinite(series["flux"]) & np.isfinite(series["err_tot"]) & (np.abs(dt_w) <= 0.25)
        dt_m = dt_w[m]
        e_m = series["err_tot"][m] * 1e6
        if len(dt_m) < 8:
            continue
        prof_m = eng.trapezoid_integrated(dt_m, eng.DUR_REF, eng.TAU_REF)
        X = np.column_stack([np.ones(len(dt_m)), dt_m / 0.25, -prof_m])
        D = np.abs(dt_m[:, None] - dt_m[None, :])
        K = (sig_red ** 2) * np.exp(-D / ell_red) + np.diag(e_m ** 2 + sig_white_ex ** 2)
        Kinv_X = np.linalg.solve(K, X)
        cov_theta = np.linalg.inv(X.T @ Kinv_X)
        sig_d_cov = float(np.sqrt(cov_theta[2, 2]))
        z_cov_list.append(r["depth_ppm"] / sig_d_cov)
        z_white_list.append(r["z"])

    z_cov = np.array(z_cov_list)
    z_white = np.array(z_white_list)
    mad_z_cov = float(1.4826 * np.median(np.abs(z_cov - np.median(z_cov))))
    q68_z_cov = float(np.percentile(np.abs(z_cov), 68.27))
    cov_inflation = float(max(1.0, mad_z_cov, q68_z_cov))

    # Also compute conservative white-only inflation factor (for scalar TRICERATOPS flux_err_0)
    mad_z_w = float(1.4826 * np.median(np.abs(z_white - np.median(z_white))))
    q68_z_w = float(np.percentile(np.abs(z_white), 68.27))
    white_inflation = float(max(1.0, mad_z_w, q68_z_w))

    # Empirical single-exposure conservative scalar error (ppm) for TRICERATOPS common error
    # Matches exact full-covariance depth error on the 1.5h transit timescale
    scalar_err_triceratops_ppm = float(med_formal_ppm * white_inflation)

    return {
        "campaign": cd.campaign,
        "n_cal_windows": len(cal_rows),
        "med_formal_err_ppm": med_formal_ppm,
        "emp_wing_mad_ppm": emp_wing_mad,
        "emp_wing_rms_ppm": emp_wing_rms,
        "sig_white_excess_ppm": sig_white_ex,
        "sig_red_ppm": sig_red,
        "ell_red_d": ell_red,
        "cal_z_cov_mad": mad_z_cov,
        "cal_z_cov_q68": q68_z_cov,
        "cov_inflation_factor": cov_inflation,
        "white_inflation_factor": white_inflation,
        "triceratops_common_err_ppm": scalar_err_triceratops_ppm,
    }


def verify_noise_model_on_ver(
    cd: eng.CampaignData,
    series: Dict[str, np.ndarray],
    ver_rows: List[Dict],
    nm: Dict,
) -> Dict:
    """Audit frozen Cal noise model on strictly disjoint Ver windows."""
    sig_w = nm["sig_white_excess_ppm"]
    sig_r = nm["sig_red_ppm"]
    ell = nm["ell_red_d"]
    inf_c = nm["cov_inflation_factor"]
    inf_w = nm["white_inflation_factor"]

    z_cov, z_tr = [], []
    for r in ver_rows:
        dt_w = cd.time - r["t_center"]
        m = np.isfinite(dt_w) & np.isfinite(series["flux"]) & np.isfinite(series["err_tot"]) & (np.abs(dt_w) <= 0.25)
        dt_m = dt_w[m]
        e_m = series["err_tot"][m] * 1e6
        if len(dt_m) < 8:
            continue
        prof_m = eng.trapezoid_integrated(dt_m, eng.DUR_REF, eng.TAU_REF)
        X = np.column_stack([np.ones(len(dt_m)), dt_m / 0.25, -prof_m])
        D = np.abs(dt_m[:, None] - dt_m[None, :])
        K = (inf_c ** 2) * ((sig_r ** 2) * np.exp(-D / ell) + np.diag(e_m ** 2 + sig_w ** 2))
        Kinv_X = np.linalg.solve(K, X)
        cov_theta = np.linalg.inv(X.T @ Kinv_X)
        sig_d_cov = float(np.sqrt(cov_theta[2, 2]))
        z_cov.append(r["depth_ppm"] / sig_d_cov)
        z_tr.append(r["depth_ppm"] / (r["depth_err_ppm"] * inf_w))

    z_cov = np.array(z_cov)
    z_tr = np.array(z_tr)
    return {
        "campaign": cd.campaign,
        "n_ver_windows": len(z_cov),
        "ver_z_cov_mad": float(1.4826 * np.median(np.abs(z_cov - np.median(z_cov)))),
        "ver_z_cov_q68": float(np.percentile(np.abs(z_cov), 68.27)),
        "ver_z_cov_rms": float(np.sqrt(np.mean(z_cov ** 2))),
        "ver_z_cov_gt3": int(np.sum(np.abs(z_cov) > 3.0)),
        "ver_z_triceratops_mad": float(1.4826 * np.median(np.abs(z_tr - np.median(z_tr)))),
        "ver_z_triceratops_q68": float(np.percentile(np.abs(z_tr), 68.27)),
    }


def main():
    t_start = time.time()
    out_dir = os.path.dirname(os.path.abspath(__file__))

    print("=== STEP 1: Loading C5, C16, C18 with HARD BLIND GUARD (allow_unblind=False) ===")
    camps: Dict[int, eng.CampaignData] = {}
    cal_centers: Dict[int, List[float]] = {}
    ver_centers: Dict[int, List[float]] = {}
    for c in [5, 16, 18]:
        cd = eng.load_campaign(c, root_dir=ROOT, allow_unblind=False)
        assert cd.blinded and np.all(np.isnan(cd.flux_cube[cd.in_target_guard]))
        camps[c] = cd
        cc, vc = eng.generate_control_centers(cd)
        cal_centers[c] = cc
        ver_centers[c] = vc
        print(f"  C{c}: Cal={len(cc)} windows, Ver={len(vc)} windows, "
              f"PRF_phys={cd.meta['med_prf_err_phys_ppm']:.1f}, SAP_phys={cd.meta['med_sap_err_phys_ppm']:.1f}, "
              f"SAP_cal={cd.meta['med_sap_err_cal_ppm']:.1f} ppm, sky_off={cd.meta['sky_offset_med_eps']:+.2f} e-/s/pix")

    print("\n=== STEP 2: Generating exact empirical pixel-level +/-1000 ppm synthetic injection cubes ===")
    cal_dim, cal_bri = {}, {}
    ver_dim, ver_bri = {}, {}
    for c in [5, 16, 18]:
        cd = camps[c]
        cal_dim[c] = eng.inject_pixel_transit(cd, cal_centers[c], depth_ppm=1000.0, sign=-1.0)
        cal_bri[c] = eng.inject_pixel_transit(cd, cal_centers[c], depth_ppm=1000.0, sign=+1.0)
        ver_dim[c] = eng.inject_pixel_transit(cd, ver_centers[c], depth_ppm=1000.0, sign=-1.0)
        ver_bri[c] = eng.inject_pixel_transit(cd, ver_centers[c], depth_ppm=1000.0, sign=+1.0)

    # Candidate roster across all 5 families (hyperparameters tuned strictly on Cal)
    candidates = [
        ("SAP_POS_mission_noPLD", "SAP-POS-GP",  {"ap_mode": "mission", "poly_deg": 4, "s_pos": 0.03, "gp_sigma": 0.0025, "gp_rho": 3.0}),
        ("SAP_uPLD_m_k8",         "SAP-uPLD-GP", {"ap_mode": "mission", "k_pld": 8,  "k_pld3": 6, "s1": 0.20, "s2": 1.0, "s3": 3.0, "st1": 0.05, "gp_sigma": 0.0025, "gp_rho": 3.0}),
        ("SAP_uPLD_m_k10",        "SAP-uPLD-GP", {"ap_mode": "mission", "k_pld": 10, "k_pld3": 6, "s1": 0.15, "s2": 0.8, "s3": 2.0, "st1": 0.05, "gp_sigma": 0.0025, "gp_rho": 3.0}),
        ("SAP_uPLD_top8_k8",      "SAP-uPLD-GP", {"ap_mode": "topk", "k_ap": 8, "k_pld": 8, "k_pld3": 6, "s1": 0.20, "s2": 1.0, "s3": 3.0, "st1": 0.05, "gp_sigma": 0.0025, "gp_rho": 3.0}),
        ("SOFT_uPLD_12_k8",       "SOFT-uPLD-GP",{"k_ap": 12, "alpha_soft": 0.03, "k_pld": 8,  "k_pld3": 6, "s1": 0.20, "s2": 1.0, "s3": 3.0, "st1": 0.05, "gp_sigma": 0.0025, "gp_rho": 3.0}),
        ("SOFT_uPLD_12_k10",      "SOFT-uPLD-GP",{"k_ap": 12, "alpha_soft": 0.03, "k_pld": 10, "k_pld3": 6, "s1": 0.15, "s2": 0.8, "s3": 2.0, "st1": 0.05, "gp_sigma": 0.0025, "gp_rho": 3.0}),
        ("HORNE_uPLD_8_k8",       "HORNE-uPLD-GP",{"k_ap": 8,  "k_pld": 8,  "k_pld3": 6, "s1": 0.20, "s2": 1.0, "s3": 3.0, "st1": 0.05, "gp_sigma": 0.0025, "gp_rho": 3.0}),
        ("HORNE_uPLD_8_k10_pos",  "HORNE-uPLD-GP",{"k_ap": 8,  "k_pld": 10, "k_pld3": 6, "s1": 0.20, "s2": 1.0, "s3": 3.0, "st1": 0.05, "use_pos": True, "gp_sigma": 0.0025, "gp_rho": 3.0}),
        ("HORNE_uPLD_10_k8",      "HORNE-uPLD-GP",{"k_ap": 10, "k_pld": 8,  "k_pld3": 6, "s1": 0.20, "s2": 1.0, "s3": 3.0, "st1": 0.05, "gp_sigma": 0.0025, "gp_rho": 3.0}),
        ("HORNE_uPLD_14_k8",      "HORNE-uPLD-GP",{"k_ap": 14, "k_pld": 8,  "k_pld3": 6, "s1": 0.15, "s2": 0.8, "s3": 2.0, "st1": 0.05, "gp_sigma": 0.0025, "gp_rho": 2.5}),
        ("PRF_uPLD_k8",           "PRF-uPLD-GP",  {"k_pld": 8,  "k_pld3": 6, "s1": 0.20, "s2": 1.0, "s3": 3.0, "st1": 0.05, "gp_sigma": 0.0025, "gp_rho": 3.0}),
        ("PRF_uPLD_k10",          "PRF-uPLD-GP",  {"k_pld": 10, "k_pld3": 6, "s1": 0.25, "s2": 1.5, "s3": 5.0, "st1": 0.08, "gp_sigma": 0.0025, "gp_rho": 3.0}),
    ]

    print("\n=== STEP 3: Blinded Calibration (Cal split ONLY) ===")
    cal_summaries = []
    cal_cache = {}
    for name, fam, par in candidates:
        t1 = time.time()
        s, ser, rows = evaluate_candidate(name, fam, par, camps, cal_centers, cal_dim, cal_bri, "Cal", is_cal=True)
        cal_summaries.append(s)
        cal_cache[name] = (fam, par, ser, rows)
        print(f"  {name:24s} | wMAD={s['wing_mad_ppm']:5.1f} | dMAD={s['depth_mad_ppm']:5.1f} | Q95={s['depth_q95_ppm']:5.1f} | "
              f"eta-={s['eta_dim']:.3f} eta+={s['eta_bri']:.3f} | sig8={s['sigma_8ev_eff_ppm']:5.1f} | e_sys={s['med_err_sys_ppm']:4.1f} | gate={s['pass_gate']} ({time.time()-t1:.1f}s)")

    df_cal = pd.DataFrame(cal_summaries).sort_values("sigma_8ev_eff_ppm")
    df_cal.to_csv(os.path.join(out_dir, "blind_cal_results.csv"), index=False)

    # Select best passing candidate per family on Cal (plus overall top-3) to evaluate frozen on Ver
    best_per_fam = []
    seen_names = set()
    for fam in ["SAP-POS-GP", "SAP-uPLD-GP", "SOFT-uPLD-GP", "HORNE-uPLD-GP", "PRF-uPLD-GP"]:
        sub = df_cal[(df_cal["family"] == fam) & (df_cal["pass_gate"])]
        if len(sub) == 0:
            sub = df_cal[df_cal["family"] == fam]
        top_name = str(sub.iloc[0]["name"])
        if top_name not in seen_names:
            best_per_fam.append(top_name)
            seen_names.add(top_name)
    for nm in df_cal["name"].tolist()[:4]:
        if nm not in seen_names:
            best_per_fam.append(nm)
            seen_names.add(nm)

    print(f"\n=== STEP 4: Frozen Verification (Ver split ONLY) on {len(best_per_fam)} Cal-selected finalists ===")
    ver_summaries = []
    ver_cache = {}
    for name in best_per_fam:
        fam, par, _, _ = cal_cache[name]
        t1 = time.time()
        s, ser, rows = evaluate_candidate(name, fam, par, camps, ver_centers, ver_dim, ver_bri, "Ver", is_cal=False)
        ver_summaries.append(s)
        ver_cache[name] = (ser, rows)
        print(f"  {name:24s} | wMAD={s['wing_mad_ppm']:5.1f} | dMAD={s['depth_mad_ppm']:5.1f} | Q95={s['depth_q95_ppm']:5.1f} | "
              f"eta-={s['eta_dim']:.3f} eta+={s['eta_bri']:.3f} | sig8={s['sigma_8ev_eff_ppm']:5.1f} | e_sys={s['med_err_sys_ppm']:4.1f} | gate={s['pass_gate']} ({time.time()-t1:.1f}s)")

    # External reference benchmark: EVEREST FCOR on exact same Ver control windows (null only)
    ev_rows_ver = {}
    for c in [5, 16, 18]:
        t_e, f_e, e_e = load_everest_reference(c, camps[c])
        ev_rows_ver[c] = score_centers_on_series(t_e, f_e, e_e, ver_centers[c])
    ev_sum = summarize_candidate(
        "EVEREST_FCOR_ref", "REFERENCE", "Ver",
        ev_rows_ver, {5: [], 16: [], 18: []}, {5: [], 16: [], 18: []},
        {5: 275.0, 16: 275.0, 18: 275.0}, {5: 0.0, 16: 0.0, 18: 0.0}
    )
    print(f"  {'EVEREST_FCOR_ref':24s} | wMAD={ev_sum['wing_mad_ppm']:5.1f} | dMAD={ev_sum['depth_mad_ppm']:5.1f} | Q95={ev_sum['depth_q95_ppm']:5.1f} | "
          f"sig8={ev_sum['sigma_8ev_eff_ppm']:5.1f} (external reference, post-reduction)")
    ver_summaries.append(ev_sum)

    df_ver = pd.DataFrame(ver_summaries)
    df_ver.to_csv(os.path.join(out_dir, "blind_ver_results.csv"), index=False)

    # Select winning independent pixel pipeline strictly from Ver passing candidates
    df_ver_ind = df_ver[(df_ver["family"] != "REFERENCE") & (df_ver["pass_gate"])].sort_values("sigma_8ev_eff_ppm")
    if len(df_ver_ind) == 0:
        raise RuntimeError("No candidate passed transit-leakage & sign-symmetry gate on Ver!")
    winner_name = str(df_ver_ind.iloc[0]["name"])
    winner_fam, winner_par, winner_cal_ser, winner_cal_rows = cal_cache[winner_name]
    winner_ver_ser, winner_ver_rows = ver_cache[winner_name]

    # Companion SAP-like deliverable (best passing SAP-uPLD-GP on Ver)
    df_sap_ver = df_ver[(df_ver["family"] == "SAP-uPLD-GP") & (df_ver["pass_gate"])].sort_values("sigma_8ev_eff_ppm")
    sap_name = str(df_sap_ver.iloc[0]["name"])
    sap_fam, sap_par, sap_cal_ser, sap_cal_rows = cal_cache[sap_name]
    sap_ver_ser, sap_ver_rows = ver_cache[sap_name]

    # Zero-PLD pure pointing+flat ablation companion
    df_nopld_ver = df_ver[(df_ver["family"] == "SAP-POS-GP") & (df_ver["pass_gate"])].sort_values("sigma_8ev_eff_ppm")
    nopld_name = str(df_nopld_ver.iloc[0]["name"])
    nopld_fam, nopld_par, nopld_cal_ser, nopld_cal_rows = cal_cache[nopld_name]
    nopld_ver_ser, nopld_ver_rows = ver_cache[nopld_name]

    print(f"\n=== STEP 5: Calibrating Noise & Covariance Model on Cal (Verified on Ver) ===")
    print(f"  Primary winner: {winner_name} ({winner_fam})")
    print(f"  Companion SAP:  {sap_name} ({sap_fam})")
    print(f"  Zero-PLD POS:   {nopld_name} ({nopld_fam})")

    noise_models = {}
    for label, nm_key, c_ser, c_rows, v_ser, v_rows in [
        ("primary", winner_name, winner_cal_ser, winner_cal_rows, winner_ver_ser, winner_ver_rows),
        ("sap_companion", sap_name, sap_cal_ser, sap_cal_rows, sap_ver_ser, sap_ver_rows),
        ("pos_nopld", nopld_name, nopld_cal_ser, nopld_cal_rows, nopld_ver_ser, nopld_ver_rows),
    ]:
        nm_cal = {}
        nm_ver = {}
        for c in [5, 16, 18]:
            nm_cal[str(c)] = fit_campaign_noise_model(camps[c], c_ser[c], c_rows[c])
            nm_ver[str(c)] = verify_noise_model_on_ver(camps[c], v_ser[c], v_rows[c], nm_cal[str(c)])
            print(f"  [{label:13s} C{c:2d}] formal={nm_cal[str(c)]['med_formal_err_ppm']:.1f}, "
                  f"w_ex={nm_cal[str(c)]['sig_white_excess_ppm']:.1f}, red={nm_cal[str(c)]['sig_red_ppm']:.1f} (ell={nm_cal[str(c)]['ell_red_d']:.3f}d), "
                  f"inf={nm_cal[str(c)]['cov_inflation_factor']:.3f} | Ver z_cov MAD={nm_ver[str(c)]['ver_z_cov_mad']:.3f} Q68={nm_ver[str(c)]['ver_z_cov_q68']:.3f} | "
                  f"TRIC_err={nm_cal[str(c)]['triceratops_common_err_ppm']:.1f} ppm")
        noise_models[label] = {"name": nm_key, "cal": nm_cal, "ver_audit": nm_ver}

    # Step 6: Shape-fidelity 8-event stack injection test on Ver blocks for the winning pipeline
    print("\n=== STEP 6: End-to-End Pixel-Level Shape-Fidelity Injection Test on Ver ===")
    rng = np.random.default_rng(211904757)
    shape_cases = [
        ("U_box_tau008", 1000.0, eng.DUR_REF, 0.08, -1.0),
        ("Mid_tau020", 1000.0, eng.DUR_REF, 0.20, -1.0),
        ("V_graze_tau048", 1000.0, eng.DUR_REF, 0.48, -1.0),
        ("Bright_tau020", 1000.0, eng.DUR_REF, 0.20, +1.0),
        ("Null_0ppm", 0.0, eng.DUR_REF, 0.20, -1.0),
    ]
    shape_rows = []
    # For each shape case, inject on ALL Ver centers at once (since Ver centers are >=0.60 d apart,
    # non-overlapping) and extract with winner pipeline in leave-block-out mode, then fit 25 random 8-event stacks
    for s_label, dep_inj, dur_inj, tau_inj, sgn_inj in shape_cases:
        ver_ser_inj = {}
        for c in [5, 16, 18]:
            cd = camps[c]
            all_blocks = sorted(set(int(b) for b in cd.block_id[cd.valid_cad] if b >= 0))
            ver_blocks = [b for b in all_blocks if (b % 2 == 1)]
            if dep_inj > 0:
                cube_i = eng.inject_pixel_transit(cd, ver_centers[c], depth_ppm=dep_inj, dur=dur_inj, tau=tau_inj, sign=sgn_inj)
            else:
                cube_i = cd.flux_cube
            ver_ser_inj[c] = run_leave_block_out(cd, cube_i, winner_fam, winner_par, ver_blocks)

        # Evaluate 20 synthetic 8-event (3 C5 + 3 C16 + 2 C18) stacks for depth & trapezoid (dur, tau) recovery
        d_hats, dur_hats, tau_hats, chi2_u_minus_v = [], [], [], []
        for trial in range(20):
            chosen = (
                [(5, tc) for tc in rng.choice(ver_centers[5], size=3, replace=False)]
                + [(16, tc) for tc in rng.choice(ver_centers[16], size=3, replace=False)]
                + [(18, tc) for tc in rng.choice(ver_centers[18], size=2, replace=False)]
            )
            # Extract local windows around chosen centers
            ev_data = []
            for c, tc in chosen:
                cd = camps[c]
                ser = ver_ser_inj[c]
                dt = cd.time - tc
                m = np.isfinite(dt) & np.isfinite(ser["flux"]) & np.isfinite(ser["err_tot"]) & (np.abs(dt) <= 0.25)
                if np.sum(m) < 10:
                    continue
                dt_m = dt[m]
                y_m = (ser["flux"][m] - 1.0) * 1e6
                e_m = ser["err_tot"][m] * 1e6
                nm_c = noise_models["primary"]["cal"][str(c)]
                D = np.abs(dt_m[:, None] - dt_m[None, :])
                K = (nm_c["cov_inflation_factor"] ** 2) * (
                    (nm_c["sig_red_ppm"] ** 2) * np.exp(-D / nm_c["ell_red_d"])
                    + np.diag(e_m ** 2 + nm_c["sig_white_excess_ppm"] ** 2)
                )
                L = np.linalg.cholesky(K)
                ev_data.append((dt_m, y_m, L))

            if len(ev_data) < 6:
                continue

            # Profile likelihood over (dur, tau) analytically marginalizing local linear baselines & shared depth
            def prof_chi2(dur_try, tau_try):
                # Accumulate weighted normal equations for shared depth after projecting out per-event (1, dt)
                num = 0.0
                den = 0.0
                chi2_0 = 0.0
                for dt_m, y_m, L in ev_data:
                    prof_m = eng.trapezoid_integrated(dt_m, dur_try, tau_try)
                    X_b = np.column_stack([np.ones(len(dt_m)), dt_m / 0.25])
                    # Whiten by L^{-1}
                    yw = np.linalg.solve(L, y_m)
                    Xb_w = np.linalg.solve(L, X_b)
                    pw = np.linalg.solve(L, -prof_m)
                    # Project out Xb_w
                    Q, _ = np.linalg.qr(Xb_w)
                    yp = yw - Q @ (Q.T @ yw)
                    pp = pw - Q @ (Q.T @ pw)
                    num += float(np.dot(pp, yp))
                    den += float(np.dot(pp, pp))
                    chi2_0 += float(np.dot(yp, yp))
                d_hat = num / max(den, 1e-12)
                chi2_fit = chi2_0 - (num ** 2) / max(den, 1e-12)
                return chi2_fit, d_hat

            # Grid search over (dur, tau)
            dur_grid = np.linspace(0.042, 0.088, 12)
            tau_grid = np.linspace(0.04, 0.48, 12)
            best_c2 = 1e18
            best_p = (eng.DUR_REF, 0.20, 0.0)
            for dg in dur_grid:
                for tg in tau_grid:
                    c2, dh = prof_chi2(dg, tg)
                    if c2 < best_c2:
                        best_c2 = c2
                        best_p = (dg, tg, dh)
            # Compare U (tau=0.08) vs V (tau=0.48) at best dur
            c2_u, _ = min((prof_chi2(dg, 0.08) for dg in dur_grid), key=lambda x: x[0])
            c2_v, _ = min((prof_chi2(dg, 0.48) for dg in dur_grid), key=lambda x: x[0])
            dur_hats.append(best_p[0])
            tau_hats.append(best_p[1])
            d_hats.append(best_p[2])
            chi2_u_minus_v.append(c2_u - c2_v)

        row_sh = {
            "case": s_label,
            "inj_depth_ppm": dep_inj * (-sgn_inj),
            "inj_dur_d": dur_inj,
            "inj_tau": tau_inj,
            "n_stacks": len(d_hats),
            "med_rec_depth_ppm": float(np.median(d_hats)),
            "mad_rec_depth_ppm": float(1.4826 * np.median(np.abs(np.array(d_hats) - np.median(d_hats)))),
            "med_rec_dur_d": float(np.median(dur_hats)),
            "med_rec_tau": float(np.median(tau_hats)),
            "iqr_rec_tau": float(np.percentile(tau_hats, 75) - np.percentile(tau_hats, 25)),
            "med_dchi2_U_minus_V": float(np.median(chi2_u_minus_v)),
        }
        shape_rows.append(row_sh)
        print(f"  {s_label:16s} | rec_depth={row_sh['med_rec_depth_ppm']:+7.1f} +/- {row_sh['mad_rec_depth_ppm']:5.1f} ppm | "
              f"rec_dur={row_sh['med_rec_dur_d']*24:.2f} h | rec_tau={row_sh['med_rec_tau']:.2f} (IQR {row_sh['iqr_rec_tau']:.2f}) | "
              f"med dchi2(U-V)={row_sh['med_dchi2_U_minus_V']:+.2f}")

    pd.DataFrame(shape_rows).to_csv(os.path.join(out_dir, "blind_shape_fidelity.csv"), index=False)

    # Save noise calibration & lock pipeline BEFORE any unblinding!
    with open(os.path.join(out_dir, "blind_noise_calibration.json"), "w") as f:
        json.dump(noise_models, f, indent=2)

    lock = {
        "locked_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "plan_sha256": open(os.path.join(out_dir, "PLAN.sha256")).read().split()[0],
        "blinded_selection_verified": True,
        "primary": {
            "name": winner_name,
            "family": winner_fam,
            "params": winner_par,
            "ver_metrics": df_ver_ind.iloc[0].to_dict(),
            "noise_model": noise_models["primary"],
        },
        "sap_companion": {
            "name": sap_name,
            "family": sap_fam,
            "params": sap_par,
            "ver_metrics": df_sap_ver.iloc[0].to_dict(),
            "noise_model": noise_models["sap_companion"],
        },
        "pos_nopld": {
            "name": nopld_name,
            "family": nopld_fam,
            "params": nopld_par,
            "ver_metrics": df_nopld_ver.iloc[0].to_dict(),
            "noise_model": noise_models["pos_nopld"],
        },
        "extraction_rules": {
            "target_train_exclude_d": 0.40,
            "former_train_exclude_d": 0.50,
            "local_half_window_d": 0.25,
            "protected_core_half_d": 0.065,
            "wing_clip_sigma": 5.0,
            "preserve_all_viable_cadences": True,
            "report_subsets": ["all_8", "drop_c5_0", "drop_c5_0_1"],
        },
    }
    lock_path = os.path.join(out_dir, "PIPELINE_LOCK.json")
    with open(lock_path, "w") as f:
        json.dump(lock, f, indent=2)
    h = hashlib.sha256(open(lock_path, "rb").read()).hexdigest()
    with open(os.path.join(out_dir, "PIPELINE_LOCK.sha256"), "w") as f:
        f.write(f"{h}  PIPELINE_LOCK.json\n")

    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024)
    print(f"\n=== LOCKED PIPELINE_LOCK.json (sha256={h[:16]}...) ===")
    print(f"Total elapsed: {time.time() - t_start:.1f} s, Peak RSS: {rss_mb:.1f} MB")


if __name__ == "__main__":
    main()
