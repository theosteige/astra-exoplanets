"""Core K2 pixel-level localization engine for ./loc211.

Implements:
- Campaign-level OOT empirical calibration (strictly on safe masked cadences):
    * Thruster-reset segmentation (purely from cadence gaps & POS_CORR jumps)
    * 50x-oversampled OOT-focus-calibrated PRF scale (sx, sy) matching both the
      median OOT image and independent high-pass empirical OOT roll gradients
    * Unregularized 2D empirical OOT gradient (for preserved failure mode M2)
    * Within-segment vs across-reset spatio-temporal correlation timescales
- Realistic raw-pixel transit injection (OOT-calibrated PSF & pure 2011 PRF)
- Local 5.5-day robust pointing+time detrending (strictly out-of-window)
- Exact joint spatial+temporal all-pixels covariance with REML marginalization
  of per-pixel local linear baselines and per-cadence uniform sky residuals
- All 7 pre-registered methods (M0..M6)
- Geometry-only profile likelihood ratio separated from depth & significance,
  supporting both comoving offsets and complete fixed-ICRS background paths.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares, minimize

from k2_data import (
    CADENCE_D,
    DURATION_D,
    INGRESS_FRAC,
    CampaignData,
    bg_relative_offset_arcsec,
    transit_shape,
)

METHODS = [
    "M0_PRF_WHITE_BASE",
    "M1_DIAG_COV_FAIL",
    "M2_EMP2D_GRAD_FAIL",
    "M3_HYBRID_WHITE",
    "M4_JOINT_ST_PRF",
    "M5_JOINT_ST_HYBRID",
    "M6_JOINT_ST_ROLLGUARD",
]


def mad_sigma(x: np.ndarray) -> float:
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return 0.0
    med = np.median(x)
    return float(1.4826 * np.median(np.abs(x - med)))


def compute_segments(cadence: np.ndarray, pos: np.ndarray, pos_jump_thresh: float = 0.04) -> np.ndarray:
    """Assign integer thruster-segment IDs purely from cadence gaps and POS_CORR jumps."""
    dc = np.diff(cadence)
    dp = np.hypot(np.diff(pos[:, 0]), np.diff(pos[:, 1]))
    breaks = (dc > 1) | (dp > pos_jump_thresh)
    return np.r_[0, np.cumsum(breaks)].astype(int)


def eval_scaled_prf(
    d: CampaignData,
    grid_core: np.ndarray,
    center_xy: np.ndarray,
    sx: float = 1.0,
    sy: float = 1.0,
) -> np.ndarray:
    """Evaluate C^2-smooth 50x-oversampled Kepler PRF with focus-scale (sx, sy).

    center_xy can have shape (2,) or (..., 2).
    """
    pix = np.asarray(grid_core, dtype=float)  # (Npix, 2)
    cen = np.asarray(center_xy, dtype=float)  # (..., 2)
    dx = (pix[:, 0] - cen[..., 0:1]) * sx
    dy = (pix[:, 1] - cen[..., 1:2]) * sy
    half = 0.5 * (d.prf.grid_data.shape[0] - 1.0)
    cx = dx / d.prf.scale + half
    cy = dy / d.prf.scale + half
    return map_coordinates(d.prf.spline_coeff, [cy, cx], order=3, mode="constant", cval=0.0, prefilter=False)


@dataclass
class CampaignEmpiricalCal:
    """Campaign-level OOT empirical calibration learned strictly from safe cadences."""
    campaign: int
    seg_id: np.ndarray            # (N_cad,) thruster segment IDs
    roll_pix: np.ndarray          # (2,) unit roll vector in detector (col, row)
    xroll_pix: np.ndarray         # (2,) unit cross-roll vector in detector (col, row)
    med_img: np.ndarray           # (N_core,) median sky-subtracted OOT core image (e-/s)
    tot_flux: float               # sum(med_img)
    sky_med: float                # median outer-sky offset (e-/s/pix)
    prf_cen_raw: np.ndarray       # (2,) fitted raw-PRF center on med_img
    prf_cen_cal: np.ndarray       # (2,) fitted focus-scaled PRF center on med_img
    prf_sx: float                 # OOT focus scale along x
    prf_sy: float                 # OOT focus scale along y
    mismatch_raw: float           # relative L2 mismatch of raw 2011 PRF
    mismatch_cal: float           # relative L2 mismatch of OOT-focus-calibrated PRF
    # High-pass within-segment empirical OOT roll gradient (unit-flux normalized, per pix)
    g_emp_roll_norm: np.ndarray   # (N_core,) d(M_norm)/d(u_roll)
    roll_grad_cos_raw: float
    roll_grad_rat_raw: float
    roll_grad_cos_cal: float
    roll_grad_rat_cal: float
    # Unregularized 2D empirical OOT gradients (unit-flux normalized, per pix) for M2_EMP2D_GRAD_FAIL
    g_emp2d_x_norm: np.ndarray    # (N_core,)
    g_emp2d_y_norm: np.ndarray    # (N_core,)
    # Campaign-level masked OOT spatio-temporal noise timescales
    ell_roll_d: float
    alpha_brk_roll: float
    ell_xroll_d: float
    alpha_brk_xroll: float
    ell_mono_d: float


def build_campaign_calibration(
    d: CampaignData,
    exclude_mask: Optional[np.ndarray] = None,
) -> CampaignEmpiricalCal:
    """Estimate campaign-level empirical OOT calibration strictly from safe_train_mask."""
    seg_id = compute_segments(d.cadence, d.pos)
    safe = d.safe_train_mask.copy()
    if exclude_mask is not None:
        safe &= ~exclude_mask
    core = d.in_core36
    grid = d.grid[core]

    sky_med = float(np.nanmedian(d.flux[safe][:, d.outer_sky])) if np.any(d.outer_sky) else 0.0
    F = d.flux[safe][:, core] - sky_med
    E = d.sigma_phys[safe][:, core]
    t = d.time[safe]
    pos = d.pos[safe]
    cad = d.cadence[safe]
    seg_s = seg_id[safe]

    med_img = np.median(F, axis=0)
    tot_flux = float(np.sum(med_img))
    ref_norm = med_img / tot_flux
    pos_med = np.median(pos, axis=0)

    # 1. Fit raw 2011 PRF center (sx=1, sy=1)
    start = d.ref_pix + pos_med
    opt_raw = least_squares(
        lambda p: (
            eval_scaled_prf(d, grid, p, 1.0, 1.0) / np.sum(eval_scaled_prf(d, grid, p, 1.0, 1.0)) - ref_norm
        ) / np.sqrt(np.maximum(ref_norm, 0.004)),
        start,
        bounds=(start - 1.5, start + 1.5),
        max_nfev=200,
    )
    prf_cen_raw = opt_raw.x
    p_raw = eval_scaled_prf(d, grid, prf_cen_raw, 1.0, 1.0)
    mismatch_raw = float(np.linalg.norm(p_raw / np.sum(p_raw) - ref_norm) / np.linalg.norm(ref_norm))

    # 2. Fit OOT-focus-calibrated 50x-oversampled PRF (cx, cy, sx, sy)
    opt_cal = least_squares(
        lambda q: (
            eval_scaled_prf(d, grid, q[:2], q[2], q[3]) / np.sum(eval_scaled_prf(d, grid, q[:2], q[2], q[3])) - ref_norm
        ) / np.sqrt(np.maximum(ref_norm, 0.004)),
        np.array([prf_cen_raw[0], prf_cen_raw[1], 1.0, 1.0]),
        bounds=([prf_cen_raw[0] - 1.0, prf_cen_raw[1] - 1.0, 0.70, 0.70],
                [prf_cen_raw[0] + 1.0, prf_cen_raw[1] + 1.0, 1.35, 1.35]),
        max_nfev=250,
    )
    prf_cen_cal = opt_cal.x[:2]
    prf_sx, prf_sy = float(opt_cal.x[2]), float(opt_cal.x[3])
    p_cal = eval_scaled_prf(d, grid, prf_cen_cal, prf_sx, prf_sy)
    mismatch_cal = float(np.linalg.norm(p_cal / np.sum(p_cal) - ref_norm) / np.linalg.norm(ref_norm))

    # 3. High-pass within-segment empirical OOT roll gradient
    F_norm = F / np.sum(F, axis=1, keepdims=True)
    dpos_list, df_list = [], []
    for lag in (1, 2, 3):
        same = (seg_s[lag:] == seg_s[:-lag]) & ((cad[lag:] - cad[:-lag]) == lag)
        dp = pos[lag:][same] - pos[:-lag][same]
        df = F_norm[lag:][same] - F_norm[:-lag][same]
        rms_df = np.sqrt(np.mean(df ** 2, axis=1))
        ok = rms_df < 5.0 * max(mad_sigma(rms_df), 1e-6)
        dpos_list.append(dp[ok])
        df_list.append(df[ok])
    dpos_all = np.vstack(dpos_list)
    df_all = np.vstack(df_list)

    evals, evecs = np.linalg.eigh(np.cov(dpos_all.T))
    order = np.argsort(evals)[::-1]
    roll_pix = evecs[:, order[0]]
    if roll_pix[0] > 0:
        roll_pix = -roll_pix
    xroll_pix = np.array([-roll_pix[1], roll_pix[0]], dtype=float)

    du_r = dpos_all @ roll_pix
    X_r = np.column_stack([du_r, du_r ** 2])
    w_r = np.ones(len(du_r))
    for _ in range(4):
        coef_r = np.linalg.lstsq(X_r * w_r[:, None], df_all * w_r[:, None], rcond=None)[0]
        res_r = df_all - X_r @ coef_r
        rr = np.sqrt(np.mean(res_r ** 2, axis=1))
        mr = max(mad_sigma(rr), 1e-6)
        w_r = 1.0 / (1.0 + (rr / (3.0 * mr)) ** 4)
    g_emp_roll_norm = coef_r[0]

    # Compare raw and calibrated PRF roll gradients against empirical OOT roll gradient
    eps = 0.02
    g_rx0 = (eval_scaled_prf(d, grid, prf_cen_raw + [eps, 0], 1, 1) - eval_scaled_prf(d, grid, prf_cen_raw - [eps, 0], 1, 1)) / (2 * eps) / np.sum(p_raw)
    g_ry0 = (eval_scaled_prf(d, grid, prf_cen_raw + [0, eps], 1, 1) - eval_scaled_prf(d, grid, prf_cen_raw - [0, eps], 1, 1)) / (2 * eps) / np.sum(p_raw)
    gr_raw = g_rx0 * roll_pix[0] + g_ry0 * roll_pix[1]

    g_rx1 = (eval_scaled_prf(d, grid, prf_cen_cal + [eps, 0], prf_sx, prf_sy) - eval_scaled_prf(d, grid, prf_cen_cal - [eps, 0], prf_sx, prf_sy)) / (2 * eps) / np.sum(p_cal)
    g_ry1 = (eval_scaled_prf(d, grid, prf_cen_cal + [0, eps], prf_sx, prf_sy) - eval_scaled_prf(d, grid, prf_cen_cal - [0, eps], prf_sx, prf_sy)) / (2 * eps) / np.sum(p_cal)
    gr_cal = g_rx1 * roll_pix[0] + g_ry1 * roll_pix[1]
    gxr_cal = g_rx1 * xroll_pix[0] + g_ry1 * xroll_pix[1]

    cos_raw = float(np.dot(gr_raw, g_emp_roll_norm) / (np.linalg.norm(gr_raw) * np.linalg.norm(g_emp_roll_norm)))
    rat_raw = float(np.linalg.norm(g_emp_roll_norm) / np.linalg.norm(gr_raw))
    cos_cal = float(np.dot(gr_cal, g_emp_roll_norm) / (np.linalg.norm(gr_cal) * np.linalg.norm(g_emp_roll_norm)))
    rat_cal = float(np.linalg.norm(g_emp_roll_norm) / np.linalg.norm(gr_cal))

    # 4. Unregularized global 2D empirical OOT gradient (for preserved failure mode M2_EMP2D_GRAD_FAIL)
    dx = pos[:, 0] - pos_med[0]
    dy = pos[:, 1] - pos_med[1]
    tn = (t - np.median(t)) / max(0.5 * (t.max() - t.min()), 1.0)
    X_2d = np.column_stack([
        np.ones(len(t)), dx, dy, dx ** 2, dx * dy, dy ** 2,
        dx ** 3, dx ** 2 * dy, dx * dy ** 2, dy ** 3,
        tn, tn ** 2, tn ** 3,
    ])
    w2 = np.ones(len(t))
    for _ in range(4):
        coef_2d = np.linalg.lstsq(X_2d * w2[:, None], F_norm * w2[:, None], rcond=None)[0]
        res2 = F_norm - X_2d @ coef_2d
        r2 = np.sqrt(np.mean(res2 ** 2, axis=1))
        m2 = max(mad_sigma(r2), 1e-6)
        w2 = 1.0 / (1.0 + (r2 / (3.0 * m2)) ** 4)
    g_emp2d_x_norm = coef_2d[1]
    g_emp2d_y_norm = coef_2d[2]

    # 5. Estimate temporal autocorrelation timescales on masked safe windows
    g_pr = gr_cal * tot_flux
    g_pxr = gxr_cal * tot_flux
    iv = 1.0 / (np.median(E, axis=0) ** 2)
    n_gr = float(np.sum(iv * g_pr ** 2))
    n_gxr = float(np.sum(iv * g_pxr ** 2))
    ap_c = d.in_pipeline_ap[core]

    centers = np.linspace(t.min() + 5.0, t.max() - 5.0, 10)
    pairs = {
        "r_same": {1: [], 2: [], 3: []},
        "r_brk": {1: [], 2: [], 3: []},
        "x_same": {1: [], 2: [], 3: []},
        "x_brk": {1: [], 2: [], 3: []},
        "m_same": {1: [], 2: [], 3: []},
    }
    for tc in centers:
        sel = np.abs(t - tc) < 5.5
        if sel.sum() < 120:
            continue
        tw, Fw, pw, cw, sw = t[sel], F[sel], pos[sel], cad[sel], seg_s[sel]
        dpw = pw - np.median(pw, axis=0)
        _, ev_w = np.linalg.eigh(dpw.T @ dpw)
        uv = dpw @ ev_w
        uv /= np.maximum(0.001, np.std(uv, axis=0))
        u, b = uv[:, 0], uv[:, 1]
        P_leg = np.polynomial.legendre.legvander((tw - tc) / 5.5, 3)
        Xw = np.column_stack([
            P_leg, u, b, b ** 2, b ** 3, b ** 4, u * b, u ** 2,
            (tw - tc) * b, b[:, None] * P_leg[:, 2:4], u[:, None] * P_leg[:, 1:3],
        ])
        kern = (1.0 - ((tw - tc) / 5.5) ** 2) ** 2
        alpha = kern.copy()
        for _ in range(4):
            r = Xw.T * alpha
            Q = np.linalg.solve(r @ Xw + 1e-6 * np.eye(Xw.shape[1]), r)
            Rw = Fw - Xw @ (Q @ Fw)
            tr = Rw[:, ap_c].sum(1)
            sx = max(1e-5, mad_sigma(tr))
            wt = 1.0 / (1.0 + (tr / (3.7 * sx)) ** 4)
            alpha = kern * wt
        gw = (wt > 0.5) & (kern > 0.1)
        s_m = Rw[:, ap_c].sum(1)
        s_r = ((Rw * iv) @ g_pr) / n_gr
        s_x = ((Rw * iv) @ g_pxr) / n_gxr

        imap = {int(cc): i for i, cc in enumerate(cw) if gw[i]}
        for lag in (1, 2, 3):
            for i, cc in enumerate(cw):
                if not gw[i]:
                    continue
                j = imap.get(int(cc) + lag)
                if j is None:
                    continue
                if sw[i] == sw[j]:
                    pairs["r_same"][lag].append((s_r[i], s_r[j]))
                    pairs["x_same"][lag].append((s_x[i], s_x[j]))
                    pairs["m_same"][lag].append((s_m[i], s_m[j]))
                else:
                    pairs["r_brk"][lag].append((s_r[i], s_r[j]))
                    pairs["x_brk"][lag].append((s_x[i], s_x[j]))

    def _fit_ell(pair_dict: Dict[int, list], default_ell: float) -> float:
        rhos = []
        for lag in (1, 2):
            arr = np.asarray(pair_dict[lag])
            if len(arr) > 30:
                c_val = float(np.corrcoef(arr[:, 0], arr[:, 1])[0, 1])
                if 0.05 < c_val < 0.98:
                    rhos.append(-lag * CADENCE_D / math.log(c_val))
        return float(np.clip(np.median(rhos), 0.004, 0.20)) if rhos else default_ell

    def _fit_alpha_brk(same_dict: Dict[int, list], brk_dict: Dict[int, list]) -> float:
        ratios = []
        for lag in (1, 2):
            a_s = np.asarray(same_dict[lag])
            a_b = np.asarray(brk_dict[lag])
            if len(a_s) > 30 and len(a_b) > 25:
                rs = float(np.corrcoef(a_s[:, 0], a_s[:, 1])[0, 1])
                rb = float(np.corrcoef(a_b[:, 0], a_b[:, 1])[0, 1])
                if rs > 0.15:
                    ratios.append(max(0.0, min(1.0, rb / rs)))
        return float(np.clip(np.median(ratios), 0.05, 0.85)) if ratios else 0.25

    return CampaignEmpiricalCal(
        campaign=d.campaign,
        seg_id=seg_id,
        roll_pix=roll_pix,
        xroll_pix=xroll_pix,
        med_img=med_img,
        tot_flux=tot_flux,
        sky_med=sky_med,
        prf_cen_raw=prf_cen_raw,
        prf_cen_cal=prf_cen_cal,
        prf_sx=prf_sx,
        prf_sy=prf_sy,
        mismatch_raw=mismatch_raw,
        mismatch_cal=mismatch_cal,
        g_emp_roll_norm=g_emp_roll_norm,
        roll_grad_cos_raw=cos_raw,
        roll_grad_rat_raw=rat_raw,
        roll_grad_cos_cal=cos_cal,
        roll_grad_rat_cal=rat_cal,
        g_emp2d_x_norm=g_emp2d_x_norm,
        g_emp2d_y_norm=g_emp2d_y_norm,
        ell_roll_d=_fit_ell(pairs["r_same"], 0.045),
        alpha_brk_roll=_fit_alpha_brk(pairs["r_same"], pairs["r_brk"]),
        ell_xroll_d=_fit_ell(pairs["x_same"], 0.035),
        alpha_brk_xroll=_fit_alpha_brk(pairs["x_same"], pairs["x_brk"]),
        ell_mono_d=_fit_ell(pairs["m_same"], 0.012),
    )


def inject_transit_into_raw_pixels(
    d: CampaignData,
    cal: CampaignEmpiricalCal,
    tc: float,
    depth_frac: float,
    offset_sky_arcsec: np.ndarray,
    psf_truth: str = "oot_calibrated",
    half_win_d: float = 0.25,
) -> Tuple[np.ndarray, np.ndarray]:
    """Return (idx, F_core_mod) injecting a synthetic transit directly into raw TPF pixels.

    Positive depth_frac = dimming; negative depth_frac = brightening.
    psf_truth:
      - 'oot_calibrated': scales true local pixel image at r=0, and uses OOT-focus-calibrated
        50x-oversampled PRF (matching true empirical OOT PSF & roll gradient) at r>0.
      - 'pure_prf': uses unbroadened 2011 Kepler PRF (PSF-mismatch stress test).
    """
    core = d.in_core36
    grid = d.grid[core]
    sel = np.abs(d.time - tc) < half_win_d
    idx = np.where(sel)[0]
    F_mod = d.flux[idx][:, core].copy()

    dt = d.time[idx] - tc
    h = transit_shape(dt, DURATION_D, INGRESS_FRAC, CADENCE_D)
    nz = h > 1e-8
    if not np.any(nz):
        return idx, F_mod

    off_pix = np.asarray(offset_sky_arcsec, dtype=float) @ d.wcs_inv.T
    pos_med = np.median(d.pos[d.safe_train_mask], axis=0)

    for k in np.where(nz)[0]:
        i = idx[k]
        tot_i = float(np.sum(F_mod[k] - cal.sky_med))
        if psf_truth == "oot_calibrated":
            if np.hypot(off_pix[0], off_pix[1]) < 1e-9:
                prof = (F_mod[k] - cal.sky_med) / max(tot_i, 1.0)
            else:
                cen_i = cal.prf_cen_cal + (d.pos[i] - pos_med)
                p_val = eval_scaled_prf(d, grid, cen_i + off_pix, cal.prf_sx, cal.prf_sy)
                p0 = float(np.sum(eval_scaled_prf(d, grid, cen_i, cal.prf_sx, cal.prf_sy)))
                prof = p_val / max(p0, 1e-12)
        elif psf_truth == "pure_prf":
            cen_i = cal.prf_cen_raw + (d.pos[i] - pos_med)
            p_val = eval_scaled_prf(d, grid, cen_i + off_pix, 1.0, 1.0)
            p0 = float(np.sum(eval_scaled_prf(d, grid, cen_i, 1.0, 1.0)))
            prof = p_val / max(p0, 1e-12)
        else:
            raise ValueError(f"Unknown psf_truth={psf_truth}")
        F_mod[k] -= depth_frac * h[k] * tot_i * prof

    return idx, F_mod


@dataclass
class EventExtraction:
    """Detrended event sufficient statistics for all methods M0..M6."""
    campaign: int
    cycle: int
    tc: float
    n_win: int
    n_pix: int
    U_s: np.ndarray
    ref_img: np.ndarray
    tot_flux: float
    prf_cen_raw: np.ndarray
    prf_sum_raw: float
    prf_cen_cal: np.ndarray
    prf_sum_cal: float
    prf_sx: float
    prf_sy: float
    wcs_inv: np.ndarray
    grid: np.ndarray
    d_eff: Dict[str, np.ndarray]
    P_eff: Dict[str, np.ndarray]
    emp_ref_mismatch_raw: float
    emp_ref_mismatch_cal: float
    has_reset_in_win: bool
    has_impulse_in_win: bool
    g_emp2d_sky: np.ndarray
    cam_ref: CampaignData


def _sky_orthonormal_basis(n_pix: int) -> np.ndarray:
    u1 = np.ones((n_pix, 1), dtype=float) / math.sqrt(n_pix)
    Q, _ = np.linalg.qr(np.hstack([u1, np.eye(n_pix, n_pix - 1)]))
    return Q[:, 1:]


def _time_orthonormal_basis(dt: np.ndarray, degree: int = 1) -> np.ndarray:
    scale = max(float(np.max(np.abs(dt))), 1e-3)
    B = np.vander(dt / scale, degree + 1, increasing=True)
    Q, _ = np.linalg.qr(B, mode="complete")
    return Q[:, degree + 1:]


def extract_event(
    d: CampaignData,
    cal: CampaignEmpiricalCal,
    tc: float,
    cycle: int = -1,
    injected_override: Optional[Tuple[np.ndarray, np.ndarray]] = None,
    reg_radius_d: float = 5.5,
    win_half_d: float = 0.18,
    cov_shrink: float = 0.10,
    roll_guard_mult: float = 3.0,
    drop_bit2048: bool = True,
    seg_const_frac: float = 0.25,
) -> Optional[EventExtraction]:
    """Run local 5.5-day pointing+time detrending and compute exact sufficient
    statistics (d_eff, P_eff) for all methods M0..M6 on the window centered at tc.
    """
    core = d.in_core36
    grid = d.grid[core]
    n_pix = int(core.sum())
    ap_c = d.in_pipeline_ap[core]

    sel_reg = np.abs(d.time - tc) < reg_radius_d
    idx_reg = np.where(sel_reg)[0]
    if len(idx_reg) < 120:
        return None

    t_reg = d.time[idx_reg]
    pos_reg = d.pos[idx_reg]
    seg_reg = cal.seg_id[idx_reg]
    imp_reg = d.impulse_flag[idx_reg]

    F_reg = d.flux[idx_reg][:, core].copy() - cal.sky_med
    E_reg = d.sigma_phys[idx_reg][:, core].copy()

    if injected_override is not None:
        inj_idx, F_inj = injected_override
        loc_map = {int(g): k for k, g in enumerate(idx_reg)}
        for k_inj, g_idx in enumerate(inj_idx):
            loc_k = loc_map.get(int(g_idx))
            if loc_k is not None:
                F_reg[loc_k] = F_inj[k_inj] - cal.sky_med

    safe_reg = (
        (np.abs(t_reg - tc) > 0.25)
        & (~d.near_target_mask[idx_reg])
        & (~d.near_former_mask[idx_reg])
        & np.isfinite(F_reg).all(axis=1)
        & np.isfinite(E_reg).all(axis=1)
    )
    if safe_reg.sum() < 80:
        return None

    dx_reg = pos_reg - np.median(pos_reg[safe_reg], axis=0)
    _, rot = np.linalg.eigh(dx_reg[safe_reg].T @ dx_reg[safe_reg])
    uv = dx_reg @ rot
    uv /= np.maximum(0.001, np.std(uv[safe_reg], axis=0))
    u, b = uv[:, 0], uv[:, 1]
    P_leg = np.polynomial.legendre.legvander((t_reg - tc) / reg_radius_d, 3)
    X_reg = np.column_stack([
        P_leg, u, b, b ** 2, b ** 3, b ** 4, u * b, u ** 2,
        (t_reg - tc) * b, b[:, None] * P_leg[:, 2:4], u[:, None] * P_leg[:, 1:3],
    ])

    old = safe_reg & (np.abs(b) < 4.5) & (np.abs(u) < 5.0)
    if old.sum() < 60:
        old = safe_reg
    kernel = (1.0 - ((t_reg - tc) / reg_radius_d) ** 2) ** 2
    weight = kernel * old
    alpha = weight.copy()

    F_safe_fill = np.where(np.isfinite(F_reg), F_reg, 0.0)
    reg_eye = 1e-6 * np.eye(X_reg.shape[1])
    for _ in range(6):
        r = X_reg.T * alpha
        N_mat = r @ X_reg + reg_eye
        Q = np.linalg.solve(N_mat, r)
        M_fit = X_reg @ (Q @ F_safe_fill)
        R_reg = F_reg - M_fit
        ap_err = np.sum(R_reg[:, ap_c], axis=1)
        sx_r = max(1e-5, mad_sigma(ap_err[old]))
        fn = np.maximum(1e-6, np.median(np.abs(R_reg[old] - np.median(R_reg[old], axis=0)), axis=0) * 1.4826)
        pchip = np.sqrt(np.mean(np.minimum((np.nan_to_num(R_reg, nan=0.0) / fn) ** 2, 70.0), axis=1))
        wt = 1.0 / (1.0 + (np.nan_to_num(ap_err, nan=0.0) / (3.7 * sx_r)) ** 4) / (1.0 + (pchip / 2.9) ** 4)
        alpha = weight * wt

    hat = np.sum(X_reg * Q.T, axis=1)
    press = R_reg / np.maximum(0.5, 1.0 - hat)[:, None]
    w_cov = alpha / max(float(np.sum(alpha)), 1e-12)
    C_emp = press[old].T @ (w_cov[old, None] * press[old])
    med_E2 = np.median(E_reg[old] ** 2, axis=0)
    C_emp_reg = C_emp + np.diag(0.075 * med_E2) + 1e-7 * np.eye(n_pix)

    # Local evaluation window
    in_win = (np.abs(t_reg - tc) < win_half_d) & np.isfinite(F_reg).all(axis=1) & np.isfinite(E_reg).all(axis=1)
    if in_win.sum() < 7:
        return None

    dt_all = t_reg[in_win] - tc
    ap_w = ap_err[in_win]
    imp_w = imp_reg[in_win]
    core_prot = np.abs(dt_all) < 0.065
    # Clip extreme OOT wing outliers (>4.0 sigma) outside protected core;
    # known MAST bit-2048 impulsive anomalies (cosmic rays/flares) are masked when drop_bit2048=True.
    if drop_bit2048:
        wing_ok = (~imp_w) & (core_prot | (np.abs(ap_w) < 4.0 * sx_r))
    else:
        wing_ok = core_prot | ((np.abs(ap_w) < 4.0 * sx_r) & (~imp_w))
    if wing_ok.sum() < 7:
        wing_ok = np.ones(len(dt_all), dtype=bool)

    idx_w = np.where(in_win)[0][wing_ok]
    dt_w = t_reg[idx_w] - tc
    R_w = R_reg[idx_w]
    M_w = M_fit[idx_w]
    E_w = E_reg[idx_w]
    pos_w = pos_reg[idx_w]
    seg_w = seg_reg[idx_w]
    n_t = len(dt_w)

    h = transit_shape(dt_w, DURATION_D, INGRESS_FRAC, CADENCE_D)
    if h.sum() < 0.35:
        return None

    has_reset = len(np.unique(seg_w)) > 1
    has_impulse = bool(np.any(imp_reg[in_win]))

    B_t = np.column_stack([np.ones(n_t), dt_w / win_half_d])
    q_t = h - B_t @ np.linalg.lstsq(B_t, h, rcond=None)[0]
    qh = float(q_t @ h)
    if qh < 0.09:
        return None
    w_t = q_t / qh

    h_wt = np.maximum(h, 0.0)
    h_wt /= np.sum(h_wt)
    ref_img = h_wt @ M_w
    tot_flux = float(np.sum(ref_img))
    if tot_flux <= 100.0:
        return None
    ref_norm = ref_img / tot_flux
    mean_pos = h_wt @ pos_w

    # Fit raw 2011 PRF center and OOT-focus-calibrated PRF center to event reference image
    start = d.ref_pix + mean_pos
    opt_raw = least_squares(
        lambda p: (
            eval_scaled_prf(d, grid, p, 1.0, 1.0) / np.sum(eval_scaled_prf(d, grid, p, 1.0, 1.0)) - ref_norm
        ) / np.sqrt(np.maximum(ref_norm, 0.004)),
        start,
        bounds=(start - 1.2, start + 1.2),
        max_nfev=120,
    )
    prf_cen_raw = opt_raw.x
    p0_raw = eval_scaled_prf(d, grid, prf_cen_raw, 1.0, 1.0)
    prf_sum_raw = float(np.sum(p0_raw))
    mm_raw = float(np.linalg.norm(p0_raw / prf_sum_raw - ref_norm) / np.linalg.norm(ref_norm))

    opt_cal = least_squares(
        lambda p: (
            eval_scaled_prf(d, grid, p, cal.prf_sx, cal.prf_sy)
            / np.sum(eval_scaled_prf(d, grid, p, cal.prf_sx, cal.prf_sy))
            - ref_norm
        ) / np.sqrt(np.maximum(ref_norm, 0.004)),
        prf_cen_raw,
        bounds=(prf_cen_raw - 0.5, prf_cen_raw + 0.5),
        max_nfev=120,
    )
    prf_cen_cal = opt_cal.x
    p0_cal = eval_scaled_prf(d, grid, prf_cen_cal, cal.prf_sx, cal.prf_sy)
    prf_sum_cal = float(np.sum(p0_cal))
    mm_cal = float(np.linalg.norm(p0_cal / prf_sum_cal - ref_norm) / np.linalg.norm(ref_norm))

    # Spatial derivatives for spatio-temporal pointing-coupling covariance
    eps = 0.02
    g_rx = (eval_scaled_prf(d, grid, prf_cen_raw + [eps, 0], 1, 1) - eval_scaled_prf(d, grid, prf_cen_raw - [eps, 0], 1, 1)) / (2 * eps) / prf_sum_raw
    g_ry = (eval_scaled_prf(d, grid, prf_cen_raw + [0, eps], 1, 1) - eval_scaled_prf(d, grid, prf_cen_raw - [0, eps], 1, 1)) / (2 * eps) / prf_sum_raw
    g_prf_roll_raw = g_rx * cal.roll_pix[0] + g_ry * cal.roll_pix[1]
    g_prf_xroll_raw = g_rx * cal.xroll_pix[0] + g_ry * cal.xroll_pix[1]

    g_cx = (eval_scaled_prf(d, grid, prf_cen_cal + [eps, 0], cal.prf_sx, cal.prf_sy) - eval_scaled_prf(d, grid, prf_cen_cal - [eps, 0], cal.prf_sx, cal.prf_sy)) / (2 * eps) / prf_sum_cal
    g_cy = (eval_scaled_prf(d, grid, prf_cen_cal + [0, eps], cal.prf_sx, cal.prf_sy) - eval_scaled_prf(d, grid, prf_cen_cal - [0, eps], cal.prf_sx, cal.prf_sy)) / (2 * eps) / prf_sum_cal
    g_prf_xroll_cal = g_cx * cal.xroll_pix[0] + g_cy * cal.xroll_pix[1]

    g_emp2d_sky = np.column_stack([cal.g_emp2d_x_norm, cal.g_emp2d_y_norm]) * tot_flux @ d.wcs_inv

    # REML orthonormal projections: U_s eliminates per-cadence uniform sky, U_t eliminates per-pixel linear baseline
    U_s = _sky_orthonormal_basis(n_pix)
    U_t = _time_orthonormal_basis(dt_w, degree=1)
    h_u = U_t.T @ h

    # Collapsed-time sufficient statistics (M0..M3)
    deficit_col = -(w_t @ R_w)
    def_u = U_s.T @ deficit_col
    ww = float(w_t @ w_t)

    d_eff: Dict[str, np.ndarray] = {}
    P_eff: Dict[str, np.ndarray] = {}

    C_m0_u = U_s.T @ (C_emp_reg * ww) @ U_s
    P_m0 = np.linalg.inv(C_m0_u)
    d_m0 = P_m0 @ def_u
    d_eff["M0_PRF_WHITE_BASE"] = d_m0
    P_eff["M0_PRF_WHITE_BASE"] = P_m0
    d_eff["M3_HYBRID_WHITE"] = d_m0
    P_eff["M3_HYBRID_WHITE"] = P_m0
    d_eff["M2_EMP2D_GRAD_FAIL"] = d_m0
    P_eff["M2_EMP2D_GRAD_FAIL"] = P_m0

    C_diag_u = U_s.T @ np.diag(np.median(E_w ** 2, axis=0) * ww) @ U_s
    P_m1 = np.linalg.inv(C_diag_u)
    d_eff["M1_DIAG_COV_FAIL"] = P_m1 @ def_u
    P_eff["M1_DIAG_COV_FAIL"] = P_m1

    # Joint Spatial+Temporal All-Pixels Covariance (M4, M5, M6)
    iv_p = 1.0 / np.maximum(med_E2, 1e-4)

    def _build_st_stats(g_r_norm: np.ndarray, g_xr_norm: np.ndarray, roll_mult: float = 1.0) -> Tuple[np.ndarray, np.ndarray]:
        B_modes = np.column_stack([ref_norm, g_r_norm, g_xr_norm])
        Bw = B_modes * iv_p[:, None]
        BtWB = B_modes.T @ Bw + 1e-12 * np.eye(3)
        C_phys_modes = np.linalg.inv(BtWB)
        rhs = ((press[old] * iv_p[None, :]) @ B_modes).T
        amps_old = np.linalg.solve(BtWB, rhs).T
        var_emp = np.sum(w_cov[old, None] * (amps_old ** 2), axis=0)
        var_corr = np.maximum(0.0, var_emp - np.diag(C_phys_modes))

        m0_u = U_s.T @ B_modes[:, 0]
        gr_u = U_s.T @ B_modes[:, 1]
        gx_u = U_s.T @ B_modes[:, 2]
        C_tot_u = U_s.T @ C_emp_reg @ U_s
        C_tot_u = 0.5 * (C_tot_u + C_tot_u.T)
        C_tot_u = (1.0 - cov_shrink) * C_tot_u + cov_shrink * np.diag(np.diag(C_tot_u))

        C_corr0_u = (
            var_corr[0] * np.outer(m0_u, m0_u)
            + var_corr[1] * np.outer(gr_u, gr_u)
            + var_corr[2] * np.outer(gx_u, gx_u)
        )
        L_tot = np.linalg.cholesky(C_tot_u + 1e-9 * np.eye(C_tot_u.shape[0]))
        M_gen = np.linalg.solve(L_tot, np.linalg.solve(L_tot, C_corr0_u).T)
        max_lam = float(np.max(np.linalg.eigvalsh(0.5 * (M_gen + M_gen.T))))
        scale_c = min(1.0, 0.88 / max(max_lam, 1e-9))
        vc = var_corr * scale_c
        C_white_u = C_tot_u - scale_c * C_corr0_u
        C_white_u = 0.5 * (C_white_u + C_white_u.T)

        dt_mat = np.abs(dt_w[:, None] - dt_w[None, :])
        same_seg = (seg_w[:, None] == seg_w[None, :]).astype(float)

        K_mono = vc[0] * np.exp(-dt_mat / cal.ell_mono_d)
        # Segment-aware roll & cross-roll kernels: within-segment exponential decay
        # + optional segment-constant offset (captures thruster-reset step discontinuities, PSD!)
        # + reduced across-reset shared decay
        f_sc = max(0.0, min(0.8, seg_const_frac))
        f_dyn = 1.0 - f_sc
        K_roll = (roll_mult * vc[1]) * (
            f_sc * same_seg
            + f_dyn * (
                (1.0 - cal.alpha_brk_roll) * same_seg * np.exp(-dt_mat / cal.ell_roll_d)
                + cal.alpha_brk_roll * np.exp(-dt_mat / cal.ell_roll_d)
            )
        )
        K_xroll = vc[2] * (
            f_sc * same_seg
            + f_dyn * (
                (1.0 - cal.alpha_brk_xroll) * same_seg * np.exp(-dt_mat / cal.ell_xroll_d)
                + cal.alpha_brk_xroll * np.exp(-dt_mat / cal.ell_xroll_d)
            )
        )
        if roll_mult > 1.0:
            C_white_u = C_white_u + (roll_mult - 1.0) * max(0.0, var_emp[1] - vc[1]) * np.outer(gr_u, gr_u)

        Kt_mono = U_t.T @ K_mono @ U_t
        Kt_roll = U_t.T @ K_roll @ U_t
        Kt_xroll = U_t.T @ K_xroll @ U_t

        m_t = U_t.shape[1]
        m_p = U_s.shape[1]
        Sigma_u = (
            np.kron(np.eye(m_t), C_white_u)
            + np.kron(Kt_mono, np.outer(m0_u, m0_u))
            + np.kron(Kt_roll, np.outer(gr_u, gr_u))
            + np.kron(Kt_xroll, np.outer(gx_u, gx_u))
        )
        Sigma_u = 0.5 * (Sigma_u + Sigma_u.T)
        L = np.linalg.cholesky(Sigma_u)

        Z_vec = (U_t.T @ (-R_w) @ U_s).reshape(-1)
        y_inv = np.linalg.solve(L.T, np.linalg.solve(L, Z_vec))
        d_st = np.tensordot(h_u, y_inv.reshape(m_t, m_p), axes=([0], [0]))

        H_mat = np.kron(h_u[:, None], np.eye(m_p))
        V_mat = np.linalg.solve(L, H_mat)
        P_st = V_mat.T @ V_mat
        return d_st, P_st

    d_eff["M4_JOINT_ST_PRF"], P_eff["M4_JOINT_ST_PRF"] = _build_st_stats(
        g_prf_roll_raw, g_prf_xroll_raw, roll_mult=1.0
    )
    d_m5, P_m5 = _build_st_stats(cal.g_emp_roll_norm, g_prf_xroll_cal, roll_mult=1.0)
    d_eff["M5_JOINT_ST_HYBRID"], P_eff["M5_JOINT_ST_HYBRID"] = d_m5, P_m5
    d_m6, P_m6 = _build_st_stats(cal.g_emp_roll_norm, g_prf_xroll_cal, roll_mult=roll_guard_mult)
    d_eff["M6_JOINT_ST_ROLLGUARD"], P_eff["M6_JOINT_ST_ROLLGUARD"] = d_m6, P_m6

    return EventExtraction(
        campaign=d.campaign,
        cycle=cycle,
        tc=tc,
        n_win=n_t,
        n_pix=n_pix,
        U_s=U_s,
        ref_img=ref_img,
        tot_flux=tot_flux,
        prf_cen_raw=prf_cen_raw,
        prf_sum_raw=prf_sum_raw,
        prf_cen_cal=prf_cen_cal,
        prf_sum_cal=prf_sum_cal,
        prf_sx=cal.prf_sx,
        prf_sy=cal.prf_sy,
        wcs_inv=d.wcs_inv,
        grid=grid,
        d_eff=d_eff,
        P_eff=P_eff,
        emp_ref_mismatch_raw=mm_raw,
        emp_ref_mismatch_cal=mm_cal,
        has_reset_in_win=has_reset,
        has_impulse_in_win=has_impulse,
        g_emp2d_sky=g_emp2d_sky,
        cam_ref=d,
    )


def spatial_template(ev: EventExtraction, sky_en: np.ndarray, method: str) -> np.ndarray:
    """Evaluate C^2-smooth spatial missing-light template m_e(theta) in e-/s per unit
    fractional target depth for sky offset(s) sky_en of shape (..., 2) [dE, dN] arcsec.
    """
    sky = np.asarray(sky_en, dtype=float)
    off_pix = sky @ ev.wcs_inv.T

    if method in ("M0_PRF_WHITE_BASE", "M1_DIAG_COV_FAIL", "M4_JOINT_ST_PRF"):
        p = eval_scaled_prf(ev.cam_ref, ev.grid, ev.prf_cen_raw + off_pix, 1.0, 1.0)
        return p * (ev.tot_flux / ev.prf_sum_raw)

    if method == "M2_EMP2D_GRAD_FAIL":
        return ev.ref_img + sky[..., 0:1] * ev.g_emp2d_sky[:, 0] + sky[..., 1:2] * ev.g_emp2d_sky[:, 1]

    if method in ("M3_HYBRID_WHITE", "M5_JOINT_ST_HYBRID", "M6_JOINT_ST_ROLLGUARD"):
        p = eval_scaled_prf(ev.cam_ref, ev.grid, ev.prf_cen_cal + off_pix, ev.prf_sx, ev.prf_sy)
        return p * (ev.tot_flux / ev.prf_sum_cal)

    raise ValueError(f"Unknown method: {method}")


def evaluate_score_grid(
    events: Sequence[EventExtraction],
    sky_grid_en: np.ndarray,
    method: str,
    signed_flux: bool = False,
    expected_sign: int = 1,
    free_campaign_flux: bool = False,
    bg_ref_jyear: Optional[float] = None,
    include_parallax: bool = False,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Evaluate profile matched-filter score S(theta), estimated fractional depth f_hat(theta),
    and Fisher info A(theta) across sky_grid_en of shape (M, 2).

    If signed_flux=False, enforces sign consistency expected_sign * B >= 0
    (expected_sign=+1 for dimming, -1 for brightening symmetry tests).
    """
    sky_grid = np.asarray(sky_grid_en, dtype=float)
    M = sky_grid.shape[0]
    sgn = 1.0 if expected_sign >= 0 else -1.0

    if not free_campaign_flux:
        B_tot = np.zeros(M, dtype=float)
        A_tot = np.zeros(M, dtype=float)
        for ev in events:
            if bg_ref_jyear is None:
                sky_e = sky_grid
            else:
                sky_e = bg_relative_offset_arcsec(
                    sky_grid, ev.tc, ref_jyear=bg_ref_jyear, include_parallax=include_parallax
                )
            m_raw = spatial_template(ev, sky_e, method)
            m_u = m_raw @ ev.U_s
            B_tot += m_u @ ev.d_eff[method]
            A_tot += np.einsum("ij,ij->i", m_u, m_u @ ev.P_eff[method])
        A_safe = np.maximum(A_tot, 1e-14)
        if signed_flux:
            S = (B_tot ** 2) / A_safe
            f_hat = B_tot / A_safe
        else:
            B_pos = np.maximum(0.0, sgn * B_tot)
            S = (B_pos ** 2) / A_safe
            f_hat = (sgn * B_pos) / A_safe
        return S, f_hat, A_safe
    else:
        camps = sorted(set(ev.campaign for ev in events))
        S_tot = np.zeros(M, dtype=float)
        A_sum = np.zeros(M, dtype=float)
        B_sum = np.zeros(M, dtype=float)
        for c in camps:
            B_c = np.zeros(M, dtype=float)
            A_c = np.zeros(M, dtype=float)
            for ev in events:
                if ev.campaign != c:
                    continue
                if bg_ref_jyear is None:
                    sky_e = sky_grid
                else:
                    sky_e = bg_relative_offset_arcsec(
                        sky_grid, ev.tc, ref_jyear=bg_ref_jyear, include_parallax=include_parallax
                    )
                m_raw = spatial_template(ev, sky_e, method)
                m_u = m_raw @ ev.U_s
                B_c += m_u @ ev.d_eff[method]
                A_c += np.einsum("ij,ij->i", m_u, m_u @ ev.P_eff[method])
            Ac_s = np.maximum(A_c, 1e-14)
            if signed_flux:
                S_tot += (B_c ** 2) / Ac_s
            else:
                S_tot += (np.maximum(0.0, sgn * B_c) ** 2) / Ac_s
            A_sum += Ac_s
            B_sum += B_c
        return S_tot, B_sum / np.maximum(A_sum, 1e-14), A_sum


def fit_position_mle(
    events: Sequence[EventExtraction],
    method: str,
    signed_flux: bool = False,
    expected_sign: int = 1,
    free_campaign_flux: bool = False,
    bg_ref_jyear: Optional[float] = None,
    include_parallax: bool = False,
    search_radius_arcsec: float = 3.5,
    compute_hessian: bool = True,
) -> Dict[str, float]:
    """Fast vectorized 2-stage coarse+fine grid + tight Nelder-Mead global MLE."""
    # Stage 1: coarse 15x15 grid (0.5" step)
    ax1 = np.linspace(-search_radius_arcsec, search_radius_arcsec, 15)
    gx1, gy1 = np.meshgrid(ax1, ax1)
    pts1 = np.vstack([[[0.0, 0.0]], np.column_stack([gx1.ravel(), gy1.ravel()])])
    S1, f1, A1 = evaluate_score_grid(
        events, pts1, method,
        signed_flux=signed_flux, expected_sign=expected_sign,
        free_campaign_flux=free_campaign_flux, bg_ref_jyear=bg_ref_jyear, include_parallax=include_parallax,
    )
    S0, f0, A0 = float(S1[0]), float(f1[0]), float(A1[0])
    p1 = pts1[int(np.argmax(S1))]

    # Stage 2: fine 9x9 zoom grid around p1 (0.125" step)
    ax2 = np.linspace(-0.50, 0.50, 9)
    gx2, gy2 = np.meshgrid(ax2, ax2)
    pts2 = np.column_stack([p1[0] + gx2.ravel(), p1[1] + gy2.ravel()])
    S2, _, _ = evaluate_score_grid(
        events, pts2, method,
        signed_flux=signed_flux, expected_sign=expected_sign,
        free_campaign_flux=free_campaign_flux, bg_ref_jyear=bg_ref_jyear, include_parallax=include_parallax,
    )
    p0 = pts2[int(np.argmax(S2))].copy()

    # Stage 3: ultra-fine 7x7 zoom (0.025" step) + 2D quadratic peak interpolation (vectorized, fast!)
    ax3 = np.linspace(-0.12, 0.12, 9)
    gx3, gy3 = np.meshgrid(ax3, ax3)
    pts3 = np.column_stack([p0[0] + gx3.ravel(), p0[1] + gy3.ravel()])
    S3, f3, _ = evaluate_score_grid(
        events, pts3, method,
        signed_flux=signed_flux, expected_sign=expected_sign,
        free_campaign_flux=free_campaign_flux, bg_ref_jyear=bg_ref_jyear, include_parallax=include_parallax,
    )
    idx3 = int(np.argmax(S3))
    p_best = pts3[idx3].copy()
    S_best = float(S3[idx3])
    f_best = float(f3[idx3])

    # Quick tight Nelder-Mead polish (only ~20-35 evals from 0.02" simplex)
    def _neg_score(xy: np.ndarray) -> float:
        if abs(xy[0]) > 6.5 or abs(xy[1]) > 6.5:
            return 1e9
        s, _, _ = evaluate_score_grid(
            events, xy[None, :], method,
            signed_flux=signed_flux, expected_sign=expected_sign,
            free_campaign_flux=free_campaign_flux, bg_ref_jyear=bg_ref_jyear, include_parallax=include_parallax,
        )
        return -float(s[0])

    init_simp = np.vstack([p_best, p_best + [0.025, 0.0], p_best + [0.0, 0.025]])
    res = minimize(
        _neg_score, p_best, method="Nelder-Mead",
        options={"initial_simplex": init_simp, "xatol": 1e-3, "fatol": 1e-4, "maxiter": 45},
    )
    if -res.fun > S_best:
        p_best = res.x
        S_b_arr, f_b_arr, _ = evaluate_score_grid(
            events, p_best[None, :], method,
            signed_flux=signed_flux, expected_sign=expected_sign,
            free_campaign_flux=free_campaign_flux, bg_ref_jyear=bg_ref_jyear, include_parallax=include_parallax,
        )
        S_best, f_best = float(S_b_arr[0]), float(f_b_arr[0])

    if S0 > S_best:
        p_best = np.array([0.0, 0.0])
        S_best = S0
        f_best = f0

    sE_f = float("nan")
    sN_f = float("nan")
    if compute_hessian:
        h_step = 0.05
        stencil = np.array([
            p_best,
            p_best + [h_step, 0], p_best - [h_step, 0],
            p_best + [0, h_step], p_best - [0, h_step],
            p_best + [h_step, h_step], p_best + [h_step, -h_step],
            p_best + [-h_step, h_step], p_best + [-h_step, -h_step],
        ])
        Sv, _, _ = evaluate_score_grid(
            events, stencil, method,
            signed_flux=signed_flux, expected_sign=expected_sign,
            free_campaign_flux=free_campaign_flux, bg_ref_jyear=bg_ref_jyear, include_parallax=include_parallax,
        )
        d2_xx = -(Sv[1] - 2 * Sv[0] + Sv[2]) / (h_step ** 2)
        d2_yy = -(Sv[3] - 2 * Sv[0] + Sv[4]) / (h_step ** 2)
        d2_xy = -(Sv[5] - Sv[6] - Sv[7] + Sv[8]) / (4 * h_step ** 2)
        H_info = 0.5 * np.array([[d2_xx, d2_xy], [d2_xy, d2_yy]], dtype=float)
        if np.linalg.eigvalsh(H_info)[0] > 1e-6:
            cov_formal = np.linalg.inv(H_info)
            sE_f = float(math.sqrt(cov_formal[0, 0]))
            sN_f = float(math.sqrt(cov_formal[1, 1]))

    sgn_out = 1.0 if f0 >= 0 else -1.0
    return {
        "east_arcsec": float(p_best[0]),
        "north_arcsec": float(p_best[1]),
        "r_arcsec": float(math.hypot(p_best[0], p_best[1])),
        "S_best": S_best,
        "S_origin": S0,
        "dchi2_origin": max(0.0, S_best - S0),
        "depth_origin_ppm": f0 * 1e6,
        "depth_err_origin_ppm": (1.0 / math.sqrt(A0)) * 1e6,
        "z_origin": sgn_out * math.sqrt(max(0.0, S0)),
        "depth_best_ppm": f_best * 1e6,
        "sigma_E_formal": sE_f,
        "sigma_N_formal": sN_f,
    }
