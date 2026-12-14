"""
Independent physically calibrated K2 pixel photometry engine for EPIC 211904757.

Strictly read-only on archived K2 TPFs (C5, C16, C18) and Kepler 2011265 PRFs.
Enforces hard target-window blinding during all calibration and control stages.
Single-worker deterministic numerical implementation (no side effects).
"""
from __future__ import annotations

import os
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
import astropy.io.fits as fits
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import median_filter
import celerite2
from celerite2 import terms

# ---------------------------------------------------------------------------
# Constants & Reference Ephemeris (never used to tune extraction)
# ---------------------------------------------------------------------------
BJD_OFFSET = 2454833.0
T0_REF = 2308.504583251346       # BKJD
P_REF = 26.671524360371723       # days
DUR_REF = 0.062357633673640125   # days (~1.497 h)
TAU_REF = 0.20647624518203025    # ingress fraction T12/T14
TIMEDEL_K2 = 0.02043359821692    # days (1765.4629 s = 270 * 6.53875143 s)
INT_TIME_FRM = 6.01980290327     # s per frame
FRAMETIM_K2 = 6.538751429414     # s per frame cadence
NUM_FRM_K2 = 270

TARGET_CYCLES = [0, 1, 2, 36, 37, 38, 42, 43]
TARGET_CAMPAIGNS = {0: 5, 1: 5, 2: 5, 36: 16, 37: 16, 38: 16, 42: 18, 43: 18}
TARGET_TIMES = {j: T0_REF + j * P_REF for j in TARGET_CYCLES}

# Separate FORMER 3-event dip signal to mask
FORMER_TIMES = [2318.311, 3301.962, 3453.293]

# Quality bitmasks
Q_FATAL = 1130799        # Standard K2 mission fatal quality bitmask
Q_IMPULSE = 2048         # Impulsive outlier bit (tracked explicitly)
Q_THRUSTER = 1048576     # Thruster fire bit

# Archived Kepler 2011265 PRF barycentric interpolation weights (prf_sources.csv)
PRF_CONFIG = {
    5: {
        "prf_path": "k2/archive/instrument/kplr14.2_2011265_prf.fits",
        "weights": [(5, 0.06378950), (4, 0.71555321), (3, 0.22065730)],
        "x0_init": 3.1721977950092386,
        "y0_init": 2.0749532527671612,
        "module": 14,
        "output": 2,
        "channel": 46,
    },
    16: {
        "prf_path": "k2/archive/instrument/kplr08.4_2011265_prf.fits",
        "weights": [(5, 0.28964534), (4, 0.27559757), (3, 0.43475709)],
        "x0_init": 4.354142121127004,
        "y0_init": 3.107191633640455,
        "module": 8,
        "output": 4,
        "channel": 24,
    },
    18: {
        "prf_path": "k2/archive/instrument/kplr14.2_2011265_prf.fits",
        "weights": [(5, 0.07823701), (4, 0.70669437), (3, 0.21506861)],
        "x0_init": 3.0599161222817477,
        "y0_init": 2.458684097074429,
        "module": 14,
        "output": 2,
        "channel": 46,
    },
}

# ---------------------------------------------------------------------------
# Exposure-Integrated Trapezoid & Smear Quadrature
# ---------------------------------------------------------------------------
_GL15_X, _GL15_W = np.polynomial.legendre.leggauss(15)
_GL15_W = 0.5 * _GL15_W


def trapezoid_instantaneous(dt: np.ndarray, dur: float, tau: float) -> np.ndarray:
    """Unit-depth (0 out of transit, 1 at bottom) symmetric trapezoid."""
    ad = np.abs(dt)
    half = 0.5 * dur
    t_ing = max(min(tau, 0.4999), 1e-5) * dur
    half_flat = max(half - t_ing, 0.0)
    out = np.zeros_like(ad, dtype=np.float64)
    in_flat = ad <= half_flat
    out[in_flat] = 1.0
    in_slope = (ad > half_flat) & (ad < half)
    if np.any(in_slope):
        out[in_slope] = (half - ad[in_slope]) / (half - half_flat)
    return out


def trapezoid_integrated(
    dt: np.ndarray,
    dur: float,
    tau: float,
    exptime: float = TIMEDEL_K2,
    mode: str = "gl15",
) -> np.ndarray:
    """Exposure-integrated unit-depth symmetric trapezoid profile."""
    dt = np.asarray(dt, dtype=np.float64)
    if mode == "gl15":
        sub_edges = np.linspace(-0.5 * exptime, 0.5 * exptime, 4)
        acc = np.zeros_like(dt, dtype=np.float64)
        for a, b in zip(sub_edges[:-1], sub_edges[1:]):
            mid = 0.5 * (a + b)
            hw = 0.5 * (b - a)
            pts = dt[..., None] + mid + hw * _GL15_X
            vals = trapezoid_instantaneous(pts, dur, tau)
            acc += (b - a) / exptime * np.sum(vals * _GL15_W, axis=-1)
        return acc
    elif mode == "comb270":
        frame_centers = (np.arange(NUM_FRM_K2) - 0.5 * (NUM_FRM_K2 - 1)) * (FRAMETIM_K2 / 86400.0)
        gx = np.array([-np.sqrt(3.0 / 5.0), 0.0, np.sqrt(3.0 / 5.0)]) * (0.5 * INT_TIME_FRM / 86400.0)
        gw = np.array([5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0])
        acc = np.zeros_like(dt, dtype=np.float64)
        for fc in frame_centers:
            pts = dt[..., None] + fc + gx
            acc += np.sum(trapezoid_instantaneous(pts, dur, tau) * gw, axis=-1)
        return acc / NUM_FRM_K2
    else:
        raise ValueError(f"Unknown integration mode: {mode}")


# ---------------------------------------------------------------------------
# Kepler 2011265 PRF Interpolator
# ---------------------------------------------------------------------------
class KeplerPRFModel:
    """Interpolated Kepler 2011265 channel PRF with spatial gradients."""

    def __init__(self, campaign: int, root_dir: str = "."):
        cfg = PRF_CONFIG[campaign]
        prf_file = os.path.join(root_dir, cfg["prf_path"])
        with fits.open(prf_file) as hdul:
            prf = np.zeros_like(hdul[1].data, dtype=np.float64)
            for hdu_idx, w in cfg["weights"]:
                prf += w * hdul[hdu_idx].data.astype(np.float64)
        self.grid = (np.arange(prf.shape[0], dtype=np.float64) - 274.5) * 0.02
        self.step = 0.02
        self.prf_raw = prf / (np.sum(prf) / 2500.0)
        dprf_dy, dprf_dx = np.gradient(self.prf_raw, self.step, self.step)
        self._interp = RegularGridInterpolator(
            (self.grid, self.grid), self.prf_raw, bounds_error=False, fill_value=0.0
        )
        self._interp_dx = RegularGridInterpolator(
            (self.grid, self.grid), dprf_dx, bounds_error=False, fill_value=0.0
        )
        self._interp_dy = RegularGridInterpolator(
            (self.grid, self.grid), dprf_dy, bounds_error=False, fill_value=0.0
        )

    def evaluate(
        self, yy: np.ndarray, xx: np.ndarray, xc: float, yc: float, with_grad: bool = False
    ):
        dy = (yy - yc).ravel()
        dx = (xx - xc).ravel()
        pts = np.column_stack([dy, dx])
        p = self._interp(pts).reshape(yy.shape)
        if not with_grad:
            return p
        dp_dxc = -self._interp_dx(pts).reshape(yy.shape)
        dp_dyc = -self._interp_dy(pts).reshape(yy.shape)
        return p, dp_dxc, dp_dyc


# ---------------------------------------------------------------------------
# Campaign TPF Data Container with Hard Blind Guard
# ---------------------------------------------------------------------------
@dataclass
class CampaignData:
    campaign: int
    time: np.ndarray
    cadenceno: np.ndarray
    quality: np.ndarray
    pos_corr1: np.ndarray
    pos_corr2: np.ndarray
    flux_cube: np.ndarray        # (N, ny, nx) e-/s (MAST CAL, NaN in target guard if blinded)
    flux_bkg: np.ndarray         # (N, ny, nx) e-/s
    flux_err: np.ndarray         # (N, ny, nx) e-/s
    flux_bkg_err: np.ndarray     # (N, ny, nx) e-/s
    sky_smooth: np.ndarray       # (N,) e-/s/pix smooth independent local sky residual
    sky_smooth_err: np.ndarray   # (N,) e-/s/pix uncertainty on smooth local sky
    var_phys: np.ndarray         # (N, ny, nx) (e-/s)^2 first-principles photon+read+quant+bkg
    var_cal: np.ndarray          # (N, ny, nx) (e-/s)^2 conservative max(var_phys, flux_err^2)
    aperture_mask: np.ndarray    # (ny, nx) int32
    valid_pix: np.ndarray        # (ny, nx) bool
    mission_ap: np.ndarray       # (ny, nx) bool
    sky_pix: np.ndarray          # (ny, nx) bool
    valid_cad: np.ndarray        # (N,) bool
    bit2048: np.ndarray          # (N,) bool
    thruster_flag: np.ndarray    # (N,) bool
    in_target_guard: np.ndarray  # (N,) bool
    in_former_guard: np.ndarray  # (N,) bool
    block_id: np.ndarray         # (N,) int
    is_cal_block: np.ndarray     # (N,) bool
    meta: Dict
    prf_model: KeplerPRFModel
    x0_ref: float
    y0_ref: float
    med_img: np.ndarray          # (ny, nx) out-of-event median sky-subtracted image
    med_var: np.ndarray          # (ny, nx) out-of-event median var_cal
    emp_model_cube: np.ndarray   # (N, ny, nx) smooth empirical pointing-predicted stellar image (for exact injections)
    prf_x: np.ndarray
    prf_y: np.ndarray
    prf_amp: np.ndarray
    prf_amp_err_phys: np.ndarray
    prf_amp_err_cal: np.ndarray
    blinded: bool


def fit_prf_single_cadence(
    img: np.ndarray,
    inv_var: np.ndarray,
    yy: np.ndarray,
    xx: np.ndarray,
    prf_model: KeplerPRFModel,
    x_init: float,
    y_init: float,
    n_iter: int = 6,
) -> Tuple[float, float, float, float, float]:
    xc, yc = float(x_init), float(y_init)
    y_vec = img
    w = inv_var
    sw = np.sum(w)
    wy = np.sum(w * y_vec)

    for _ in range(n_iter):
        p, dpx, dpy = prf_model.evaluate(yy, xx, xc, yc, with_grad=True)
        sp = np.sum(w * p)
        spp = np.sum(w * p * p)
        det = spp * sw - sp * sp
        if det <= 1e-18:
            return xc, yc, np.nan, np.nan, np.nan
        wpy = np.sum(w * p * y_vec)
        a = (sw * wpy - sp * wy) / det
        b = (spp * wy - sp * wpy) / det
        res = y_vec - (a * p + b)
        J = np.column_stack([p, np.ones_like(p), a * dpx, a * dpy])
        Jw = J * w[:, None]
        H = J.T @ Jw
        g = Jw.T @ res
        try:
            H[2, 2] += 1e-6 * max(H[2, 2], 1.0)
            H[3, 3] += 1e-6 * max(H[3, 3], 1.0)
            step = np.linalg.solve(H, g)
        except np.linalg.LinAlgError:
            break
        dx = float(np.clip(step[2], -0.25, 0.25))
        dy = float(np.clip(step[3], -0.25, 0.25))
        xc += dx
        yc += dy
        if abs(dx) < 1e-5 and abs(dy) < 1e-5:
            break

    p = prf_model.evaluate(yy, xx, xc, yc, with_grad=False)
    sp = np.sum(w * p)
    spp = np.sum(w * p * p)
    det = spp * sw - sp * sp
    if det <= 1e-18:
        return xc, yc, np.nan, np.nan, np.nan
    wpy = np.sum(w * p * y_vec)
    a = (sw * wpy - sp * wy) / det
    b = (spp * wy - sp * wpy) / det
    var_a = sw / det
    return xc, yc, float(a), float(b), float(var_a)


def _poly2d_basis(x: np.ndarray, y: np.ndarray, degree: int) -> np.ndarray:
    cols = []
    for d in range(1, degree + 1):
        for k in range(d + 1):
            cols.append((x ** (d - k)) * (y ** k))
    return np.column_stack(cols) if cols else np.zeros((len(x), 0))


def load_campaign(
    campaign: int,
    root_dir: str = ".",
    allow_unblind: bool = False,
    target_guard_d: float = 0.50,
    former_guard_d: float = 0.50,
    block_days: float = 4.0,
) -> CampaignData:
    """
    Load K2 TPF for EPIC 211904757 with full physical noise model, smooth local sky,
    and archived Kepler 2011265 PRF. If allow_unblind=False, all target-window pixels
    are immediately replaced with NaN in memory.
    """
    tpf_path = os.path.join(root_dir, f"k2/archive/combined/211904757/tpf_{campaign}.fits.gz")
    with fits.open(tpf_path) as hdul:
        d = hdul[1].data
        hdr = hdul[1].header
        time = np.array(d["TIME"], dtype=np.float64)
        cadenceno = np.array(d["CADENCENO"], dtype=np.int64)
        quality = np.array(d["QUALITY"], dtype=np.int64)
        pos_corr1 = np.array(d["POS_CORR1"], dtype=np.float64)
        pos_corr2 = np.array(d["POS_CORR2"], dtype=np.float64)
        flux_cube = np.array(d["FLUX"], dtype=np.float64)
        flux_bkg = np.array(d["FLUX_BKG"], dtype=np.float64)
        flux_err = np.array(d["FLUX_ERR"], dtype=np.float64)
        flux_bkg_err = np.array(d["FLUX_BKG_ERR"], dtype=np.float64)
        aperture_mask = np.array(hdul[2].data, dtype=np.int32)
        meta = {
            "campaign": campaign,
            "keplerid": int(hdr.get("KEPLERID", 211904757)),
            "channel": int(hdr.get("CHANNEL", PRF_CONFIG[campaign]["channel"])),
            "module": int(hdr.get("MODULE", PRF_CONFIG[campaign]["module"])),
            "output": int(hdr.get("OUTPUT", PRF_CONFIG[campaign]["output"])),
            "num_frm": int(hdr["NUM_FRM"]),
            "int_time_s": float(hdr["INT_TIME"]),
            "readtime_s": float(hdr["READTIME"]),
            "frametim_s": float(hdr["FRAMETIM"]),
            "timedel_d": float(hdr["TIMEDEL"]),
            "active_int_s": float(hdr["NUM_FRM"]) * float(hdr["INT_TIME"]),
            "gain": float(hdr["GAIN"]),
            "readnois": float(hdr["READNOIS"]),
            "kepmag": float(hdr.get("KEPMAG", 14.058)),
        }

    N, ny, nx = flux_cube.shape
    in_target_guard = np.zeros(N, dtype=bool)
    for tc in TARGET_TIMES.values():
        in_target_guard |= np.isfinite(time) & (np.abs(time - tc) <= target_guard_d)

    in_former_guard = np.zeros(N, dtype=bool)
    for tf in FORMER_TIMES:
        in_former_guard |= np.isfinite(time) & (np.abs(time - tf) <= former_guard_d)

    # Hard blind guard
    if not allow_unblind:
        flux_cube = flux_cube.copy()
        flux_cube[in_target_guard] = np.nan

    base_good_t = np.isfinite(time) & ((quality & Q_FATAL) == 0) & (~in_target_guard)
    fin_frac = np.mean(np.isfinite(flux_cube[base_good_t]), axis=0)
    valid_pix = (aperture_mask > 0) & (fin_frac > 0.95)
    mission_ap = ((aperture_mask & 2) > 0) & valid_pix

    pix_fin = np.all(np.isfinite(flux_cube[:, valid_pix]), axis=1)
    pc_ok = (
        np.isfinite(pos_corr1)
        & np.isfinite(pos_corr2)
        & (np.abs(pos_corr1) < 3.0)
        & (np.abs(pos_corr2) < 3.0)
    )
    valid_cad = np.isfinite(time) & ((quality & Q_FATAL) == 0) & pix_fin & pc_ok
    bit2048 = (quality & Q_IMPULSE) != 0
    thruster_flag = (quality & Q_THRUSTER) != 0

    # First-principles physical variance per pixel in (e-/s)^2
    tint = meta["active_int_s"]
    nfrm = meta["num_frm"]
    rdn = meta["readnois"]
    gain = meta["gain"]
    tot_rate = np.maximum(np.nan_to_num(flux_cube, nan=0.0) + np.nan_to_num(flux_bkg, nan=0.0), 0.0)
    var_shot = tot_rate / tint
    var_read = (nfrm * rdn * rdn) / (tint * tint)
    var_quant = (nfrm * gain * gain / 12.0) / (tint * tint)
    var_bkg_e = np.nan_to_num(flux_bkg_err, nan=0.0) ** 2
    var_phys = var_shot + var_read + var_quant + var_bkg_e
    var_mast = np.where(np.isfinite(flux_err) & (flux_err > 0), flux_err ** 2, var_phys)
    var_cal = np.maximum(var_phys, var_mast)

    # Disjoint 4-day block partitioning
    t_min = float(np.nanmin(time[np.isfinite(time)]))
    block_id = np.full(N, -1, dtype=np.int64)
    fin_t = np.isfinite(time)
    block_id[fin_t] = np.floor((time[fin_t] - t_min) / block_days).astype(np.int64)
    is_cal_block = (block_id >= 0) & ((block_id % 2) == 0)

    # Reference Kepler PRF on guarded out-of-event median image
    prf_model = KeplerPRFModel(campaign, root_dir=root_dir)
    safe_init = valid_cad & (~bit2048) & (~in_target_guard) & (~in_former_guard)
    med_raw = np.nanmedian(flux_cube[safe_init], axis=0)
    med_var = np.nanmedian(var_cal[safe_init], axis=0)
    yy_full, xx_full = np.mgrid[0:ny, 0:nx]
    yy_v, xx_v = yy_full[valid_pix], xx_full[valid_pix]

    x0_ref, y0_ref, _, _, _ = fit_prf_single_cadence(
        med_raw[valid_pix],
        1.0 / med_var[valid_pix],
        yy_v,
        xx_v,
        prf_model,
        PRF_CONFIG[campaign]["x0_init"],
        PRF_CONFIG[campaign]["y0_init"],
        n_iter=10,
    )
    p_ref = prf_model.evaluate(yy_full, xx_full, x0_ref, y0_ref)
    sky_pix = valid_pix & (p_ref < 1e-3)

    # Smooth independent local sky residual (2-day rolling median on guarded outer sky pixels)
    b_raw = np.nanmedian(flux_cube[:, sky_pix], axis=1)
    ok_b = safe_init & np.isfinite(b_raw)
    b_filt = median_filter(b_raw[ok_b], size=97, mode="nearest")
    sky_smooth = np.interp(np.nan_to_num(time, nan=t_min), time[ok_b], b_filt)
    sky_smooth = np.where(np.isfinite(time), sky_smooth, np.nan)
    b_resid = b_raw[ok_b] - b_filt
    sky_err_scalar = float(1.4826 * np.median(np.abs(b_resid - np.median(b_resid))) / np.sqrt(97.0))
    sky_smooth_err = np.full(N, sky_err_scalar)

    # Out-of-event median sky-subtracted image
    cube_sub_safe = flux_cube[safe_init] - sky_smooth[safe_init, None, None]
    med_img = np.nanmedian(cube_sub_safe, axis=0)

    # Smooth empirical pointing-predicted stellar image (for exact pixel-level transit injections!)
    # Fit degree-3 polynomial in (POS_CORR1, POS_CORR2) to sky-subtracted safe pixels -> noise-free stellar image
    pc1_med = float(np.nanmedian(pos_corr1[safe_init]))
    pc2_med = float(np.nanmedian(pos_corr2[safe_init]))
    pc1_sd = max(float(np.nanstd(pos_corr1[safe_init])), 1e-3)
    pc2_sd = max(float(np.nanstd(pos_corr2[safe_init])), 1e-3)
    xn = (np.nan_to_num(pos_corr1, nan=pc1_med) - pc1_med) / pc1_sd
    yn = (np.nan_to_num(pos_corr2, nan=pc2_med) - pc2_med) / pc2_sd
    Phi_emp = np.column_stack([np.ones(N), _poly2d_basis(xn, yn, 3)])
    Y_safe_v = cube_sub_safe[:, valid_pix]
    C_emp = np.linalg.solve(
        Phi_emp[safe_init].T @ Phi_emp[safe_init] + 2.0 * np.eye(Phi_emp.shape[1]),
        Phi_emp[safe_init].T @ Y_safe_v,
    )
    emp_model_cube = np.zeros((N, ny, nx), dtype=np.float64)
    emp_pred = np.maximum(Phi_emp @ C_emp, 0.0)
    emp_model_cube[:, valid_pix] = emp_pred

    # Per-cadence 2D Kepler PRF fit (for PRF-PHYS family & astrometric centroid check)
    prf_x = np.full(N, np.nan)
    prf_y = np.full(N, np.nan)
    prf_amp = np.full(N, np.nan)
    prf_amp_err_phys = np.full(N, np.nan)
    prf_amp_err_cal = np.full(N, np.nan)

    safe_idx = np.where(safe_init)[0]
    sub_idx = safe_idx[np.linspace(0, len(safe_idx) - 1, min(120, len(safe_idx)), dtype=int)]
    sub_dx, sub_dy = [], []
    for i in sub_idx:
        xi, yi, _, _, _ = fit_prf_single_cadence(
            flux_cube[i, valid_pix] - sky_smooth[i],
            1.0 / var_cal[i, valid_pix],
            yy_v,
            xx_v,
            prf_model,
            x0_ref + (pos_corr1[i] - pc1_med),
            y0_ref + (pos_corr2[i] - pc2_med),
            n_iter=8,
        )
        sub_dx.append(xi - x0_ref)
        sub_dy.append(yi - y0_ref)
    A_pc = np.column_stack([np.ones(len(sub_idx)), pos_corr1[sub_idx] - pc1_med, pos_corr2[sub_idx] - pc2_med])
    cx_pc, *_ = np.linalg.lstsq(A_pc, np.array(sub_dx), rcond=None)
    cy_pc, *_ = np.linalg.lstsq(A_pc, np.array(sub_dy), rcond=None)

    for i in np.where(valid_cad)[0]:
        dp1 = pos_corr1[i] - pc1_med
        dp2 = pos_corr2[i] - pc2_med
        xg = x0_ref + cx_pc[0] + cx_pc[1] * dp1 + cx_pc[2] * dp2
        yg = y0_ref + cy_pc[0] + cy_pc[1] * dp1 + cy_pc[2] * dp2
        iv_cal = 1.0 / var_cal[i, valid_pix]
        xi, yi, ai, _, va_cal = fit_prf_single_cadence(
            flux_cube[i, valid_pix] - sky_smooth[i], iv_cal, yy_v, xx_v, prf_model, xg, yg, n_iter=6
        )
        prf_x[i] = xi
        prf_y[i] = yi
        prf_amp[i] = ai
        prf_amp_err_cal[i] = np.sqrt(max(va_cal, 0.0))
        p = prf_model.evaluate(yy_v, xx_v, xi, yi)
        sw = np.sum(iv_cal)
        sp = np.sum(iv_cal * p)
        spp = np.sum(iv_cal * p * p)
        det = spp * sw - sp * sp
        if det > 1e-18:
            w_a = (sw * iv_cal * p - sp * iv_cal) / det
            prf_amp_err_phys[i] = np.sqrt(np.sum((w_a ** 2) * var_phys[i, valid_pix]))

    # Measure physical photon+read noise floor for mission SAP & optimal Horne
    ap_m_f = np.sum(cube_sub_safe[:, mission_ap], axis=1)
    ap_m_ep = np.sqrt(np.sum(var_phys[safe_init][:, mission_ap], axis=1))
    ap_m_ec = np.sqrt(np.sum(var_cal[safe_init][:, mission_ap], axis=1))

    meta["x0_ref"] = float(x0_ref)
    meta["y0_ref"] = float(y0_ref)
    meta["n_valid_pix"] = int(valid_pix.sum())
    meta["n_mission_ap"] = int(mission_ap.sum())
    meta["n_sky_pix"] = int(sky_pix.sum())
    meta["sky_offset_med_eps"] = float(np.nanmedian(sky_smooth[safe_init]))
    meta["sky_smooth_err_eps"] = sky_err_scalar
    meta["t_min"] = t_min
    meta["t_max"] = float(np.nanmax(time[np.isfinite(time)]))
    meta["med_prf_err_phys_ppm"] = float(np.nanmedian(prf_amp_err_phys[safe_init] / prf_amp[safe_init]) * 1e6)
    meta["med_prf_err_cal_ppm"] = float(np.nanmedian(prf_amp_err_cal[safe_init] / prf_amp[safe_init]) * 1e6)
    meta["med_sap_err_phys_ppm"] = float(np.nanmedian(ap_m_ep / ap_m_f) * 1e6)
    meta["med_sap_err_cal_ppm"] = float(np.nanmedian(ap_m_ec / ap_m_f) * 1e6)
    meta["med_ap_flux_eps"] = float(np.nanmedian(ap_m_f))

    return CampaignData(
        campaign=campaign,
        time=time,
        cadenceno=cadenceno,
        quality=quality,
        pos_corr1=pos_corr1,
        pos_corr2=pos_corr2,
        flux_cube=flux_cube,
        flux_bkg=flux_bkg,
        flux_err=flux_err,
        flux_bkg_err=flux_bkg_err,
        sky_smooth=sky_smooth,
        sky_smooth_err=sky_smooth_err,
        var_phys=var_phys,
        var_cal=var_cal,
        aperture_mask=aperture_mask,
        valid_pix=valid_pix,
        mission_ap=mission_ap,
        sky_pix=sky_pix,
        valid_cad=valid_cad,
        bit2048=bit2048,
        thruster_flag=thruster_flag,
        in_target_guard=in_target_guard,
        in_former_guard=in_former_guard,
        block_id=block_id,
        is_cal_block=is_cal_block,
        meta=meta,
        prf_model=prf_model,
        x0_ref=float(x0_ref),
        y0_ref=float(y0_ref),
        med_img=med_img,
        med_var=med_var,
        emp_model_cube=emp_model_cube,
        prf_x=prf_x,
        prf_y=prf_y,
        prf_amp=prf_amp,
        prf_amp_err_phys=prf_amp_err_phys,
        prf_amp_err_cal=prf_amp_err_cal,
        blinded=not allow_unblind,
    )


# ---------------------------------------------------------------------------
# Exact Pixel-Level Synthetic Transit Injector
# ---------------------------------------------------------------------------
def inject_pixel_transit(
    cd: CampaignData,
    t_centers: List[float],
    depth_ppm: float,
    dur: float = DUR_REF,
    tau: float = TAU_REF,
    sign: float = -1.0,
    profile_fn=None,
) -> np.ndarray:
    """
    Inject a physical transit (sign=-1 for dimming, +1 for brightening) directly
    into the raw calibrated pixel cube using the smooth empirical pointing-predicted
    stellar image emp_model_cube (preserving exact real stellar variability, roll
    noise, and exact 1000.0 ppm fractional depth in every pixel and aperture).
    """
    cube = cd.flux_cube.copy()
    N = len(cd.time)
    delta_t = np.zeros(N, dtype=np.float64)
    for tc in t_centers:
        near = cd.valid_cad & (np.abs(cd.time - tc) < max(2.0 * dur, 0.12))
        if not np.any(near):
            continue
        if profile_fn is None:
            prof = trapezoid_integrated(cd.time[near] - tc, dur, tau)
        else:
            prof = profile_fn(cd.time[near] - tc)
        delta_t[near] += sign * (depth_ppm * 1e-6) * prof

    nz = np.where(np.abs(delta_t) > 1e-12)[0]
    for i in nz:
        cube[i] += delta_t[i] * cd.emp_model_cube[i]
    return cube


# ---------------------------------------------------------------------------
# Fast O(N) celerite2 Matérn-3/2 GP + Ridge Linear Systematics Solver
# ---------------------------------------------------------------------------
def _solve_gp_ridge(
    t_tr: np.ndarray,
    y_tr: np.ndarray,
    yerr_tr: np.ndarray,
    X_tr: np.ndarray,
    X_ev: np.ndarray,
    lam_vec: np.ndarray,
    gp_sigma: float = 0.0025,
    gp_rho: float = 3.0,
    n_clip: int = 2,
    clip_sigma: float = 4.5,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Exact O(N) celerite2 Matérn-3/2 GP + ridge systematics solver:
        y_tr = X_tr w + s(t_tr) + eps,  w ~ N(0, diag(1/lam_vec))
    Returns (sys_ev, C_w, w_hat).
    """
    keep = np.isfinite(y_tr) & np.isfinite(yerr_tr) & np.all(np.isfinite(X_tr), axis=1)
    idx = np.where(keep)[0]
    n_feat = X_tr.shape[1]
    if len(idx) < 30 or n_feat == 0:
        return np.zeros(len(X_ev)), np.zeros((n_feat, n_feat)), np.zeros(n_feat)

    idx = idx[np.argsort(t_tr[idx])]
    kernel = terms.Matern32Term(sigma=gp_sigma, rho=gp_rho)
    w_hat = np.zeros(n_feat)
    Cw = np.zeros((n_feat, n_feat))

    for it in range(n_clip + 1):
        tt, yy, ee, XX = t_tr[idx], y_tr[idx], yerr_tr[idx], X_tr[idx]
        gp = celerite2.GaussianProcess(kernel, mean=0.0)
        gp.compute(tt, yerr=ee)
        Kinv_X = gp.apply_inverse(XX)
        Kinv_y = gp.apply_inverse(yy)
        A = XX.T @ Kinv_X + np.diag(lam_vec)
        rhs = XX.T @ Kinv_y
        try:
            L = np.linalg.cholesky(A)
            w_hat = np.linalg.solve(L.T, np.linalg.solve(L, rhs))
            Linv = np.linalg.solve(L, np.eye(n_feat))
            Cw = Linv.T @ Linv
        except np.linalg.LinAlgError:
            A_reg = A + 1e-6 * np.eye(n_feat)
            w_hat = np.linalg.solve(A_reg, rhs)
            Cw = np.linalg.inv(A_reg)

        if it < n_clip:
            resid_sys = yy - XX @ w_hat
            mu_gp = gp.predict(resid_sys, t=tt, return_cov=False)
            r = resid_sys - mu_gp
            mad = 1.4826 * np.median(np.abs(r - np.median(r)))
            scale = max(mad, float(np.median(ee)))
            good = np.abs(r - np.median(r)) < clip_sigma * scale
            if np.sum(good) < max(30, int(0.80 * len(idx))) or np.all(good):
                break
            idx = idx[good]

    sys_ev = X_ev @ w_hat
    return sys_ev, Cw, w_hat


def _within_window_cal_std(
    time_ev: np.ndarray, X_ev: np.ndarray, Cw: np.ndarray, half_win: float = 0.25
) -> np.ndarray:
    """
    Compute the true local within-window calibration uncertainty per cadence by
    projecting out local linear baseline [1, dt] on +/- half_win from X_ev @ Cw @ X_ev^T.
    (Removes slow campaign-scale DC/drift variance that cancels in local window normalization.)
    """
    M = len(time_ev)
    if M == 0 or Cw.size == 0:
        return np.zeros(M)
    # Fast Cholesky factor of Cw for projection: Z = X_ev @ L_cw  (M, F)
    try:
        L_cw = np.linalg.cholesky(Cw + 1e-18 * np.eye(Cw.shape[0]))
    except np.linalg.LinAlgError:
        eigvals, eigvecs = np.linalg.eigh(Cw)
        L_cw = eigvecs * np.sqrt(np.maximum(eigvals, 0.0))[None, :]
    Z = X_ev @ L_cw
    out_std = np.zeros(M)
    for i in range(M):
        ti = time_ev[i]
        m = np.abs(time_ev - ti) <= half_win
        if np.sum(m) < 4:
            out_std[i] = float(np.sqrt(np.sum(Z[i] ** 2)))
            continue
        dt_l = (time_ev[m] - ti) / half_win
        Xb = np.column_stack([np.ones(np.sum(m)), dt_l])
        Q, _ = np.linalg.qr(Xb)
        Zm = Z[m]
        Z_proj = Zm - Q @ (Q.T @ Zm)
        loc_i = int(np.where(m)[0].tolist().index(i))
        out_std[i] = float(np.sqrt(np.sum(Z_proj[loc_i] ** 2)))
    return out_std


# ---------------------------------------------------------------------------
# Extraction Families (Strictly Out-of-Window Trained, Cleanly Parameterized)
# ---------------------------------------------------------------------------
def _topk_pixel_mask(cd: CampaignData, k: int) -> np.ndarray:
    ny, nx = cd.valid_pix.shape
    order = np.argsort(np.where(cd.valid_pix, cd.med_img, -1e9).ravel())[::-1]
    mask = np.zeros((ny, nx), dtype=bool)
    mask.ravel()[order[:k]] = True
    return mask & cd.valid_pix


def extract_family_on_masks(
    cd: CampaignData,
    flux_cube: np.ndarray,
    family: str,
    train_mask: np.ndarray,
    eval_mask: np.ndarray,
    params: Optional[Dict] = None,
) -> Dict[str, np.ndarray]:
    """
    Train a photometry extraction & flat-calibration model STRICTLY on train_mask,
    predict normalized relative flux + decomposed uncertainties on eval_mask, and
    also return the local calibration covariance inputs (X_ev, Cw) for exact event covariance.

    Families:
      - 'HORNE-uPLD-GP': Inverse-variance Horne optimal pixel weighting + unstandardized
                         flux-invariant 1st/2nd/3rd-order PLD + time drift + GP
      - 'SOFT-uPLD-GP':  Smoothly tapered PRF-weighted aperture + unstandardized PLD + GP
      - 'SAP-uPLD-GP':   Physically calibrated SAP (mission or top-K) + unstandardized PLD + GP
      - 'SAP-POS-GP':    Zero-PLD pure pointing (POS_CORR) + time flat calibration on mission SAP
      - 'PRF-uPLD-GP':   Archived Kepler 2011265 PRF 2x2 profile likelihood + unstandardized PLD + GP
    """
    params = params or {}
    N, ny, nx = flux_cube.shape
    tr = train_mask & cd.valid_cad & (~cd.bit2048)
    ev = eval_mask & cd.valid_cad

    # Clean smooth-sky-subtracted cube with invalid pixels zeroed (no 0*NaN contamination)
    use_sky_sub = params.get("use_sky_sub", True)
    if use_sky_sub:
        cube_sub = np.where(cd.valid_pix[None, :, :], flux_cube - cd.sky_smooth[:, None, None], 0.0)
    else:
        cube_sub = np.where(cd.valid_pix[None, :, :], flux_cube, 0.0)
    var_c_sub = np.where(cd.valid_pix[None, :, :], cd.var_cal, 0.0)
    var_p_sub = np.where(cd.valid_pix[None, :, :], cd.var_phys, 0.0)

    # Step 1: Pixel-weighted raw flux extraction & analytical photon+read+sky variance
    if family in ("SAP-uPLD-GP", "SAP-POS-GP"):
        ap_mode = params.get("ap_mode", "mission")
        if ap_mode == "mission":
            w2d = cd.mission_ap.astype(np.float64)
        else:
            w2d = _topk_pixel_mask(cd, int(params.get("k_ap", 8))).astype(np.float64)
        raw_f = np.sum(cube_sub * w2d[None, :, :], axis=(1, 2))
        n_eff = float(np.sum(w2d))
        raw_err_cal = np.sqrt(np.sum(var_c_sub * (w2d[None, :, :] ** 2), axis=(1, 2)) + (n_eff * cd.sky_smooth_err) ** 2)
        raw_err_phys = np.sqrt(np.sum(var_p_sub * (w2d[None, :, :] ** 2), axis=(1, 2)) + (n_eff * cd.sky_smooth_err) ** 2)

    elif family == "HORNE-uPLD-GP":
        k_ap = int(params.get("k_ap", 8))
        ap_mask = _topk_pixel_mask(cd, k_ap)
        m_pos = np.maximum(cd.med_img, 0.0)
        w2d = np.where(ap_mask & (cd.med_var > 0), m_pos / np.where(cd.med_var > 0, cd.med_var, 1.0), 0.0)
        w2d = w2d / max(float(np.max(w2d)), 1e-12)
        raw_f = np.sum(cube_sub * w2d[None, :, :], axis=(1, 2))
        w_sum = float(np.sum(w2d))
        raw_err_cal = np.sqrt(np.sum(var_c_sub * (w2d[None, :, :] ** 2), axis=(1, 2)) + (w_sum * cd.sky_smooth_err) ** 2)
        raw_err_phys = np.sqrt(np.sum(var_p_sub * (w2d[None, :, :] ** 2), axis=(1, 2)) + (w_sum * cd.sky_smooth_err) ** 2)

    elif family == "SOFT-uPLD-GP":
        k_ap = int(params.get("k_ap", 12))
        alpha_soft = float(params.get("alpha_soft", 0.03))
        ap_mask = _topk_pixel_mask(cd, k_ap)
        m_pos = np.maximum(cd.med_img, 0.0)
        peak = max(float(np.max(m_pos[cd.valid_pix])), 1.0)
        w2d = np.where(ap_mask, m_pos / (m_pos + alpha_soft * peak), 0.0)
        w2d = w2d / max(float(np.max(w2d)), 1e-12)
        raw_f = np.sum(cube_sub * w2d[None, :, :], axis=(1, 2))
        w_sum = float(np.sum(w2d))
        raw_err_cal = np.sqrt(np.sum(var_c_sub * (w2d[None, :, :] ** 2), axis=(1, 2)) + (w_sum * cd.sky_smooth_err) ** 2)
        raw_err_phys = np.sqrt(np.sum(var_p_sub * (w2d[None, :, :] ** 2), axis=(1, 2)) + (w_sum * cd.sky_smooth_err) ** 2)

    elif family == "PRF-uPLD-GP":
        # Archived Kepler 2011265 PRF 2x2 profile likelihood
        if flux_cube is cd.flux_cube:
            raw_f = cd.prf_amp.copy()
            raw_err_cal = cd.prf_amp_err_cal.copy()
            raw_err_phys = cd.prf_amp_err_phys.copy()
        else:
            # Re-evaluate linear PRF amplitude on modified cadences (preserving injected signal!)
            raw_f = cd.prf_amp.copy()
            raw_err_cal = cd.prf_amp_err_cal.copy()
            raw_err_phys = cd.prf_amp_err_phys.copy()
            yy_full, xx_full = np.mgrid[0:ny, 0:nx]
            yy_v, xx_v = yy_full[cd.valid_pix], xx_full[cd.valid_pix]
            diff_max = np.max(np.abs(np.nan_to_num(flux_cube - cd.flux_cube)), axis=(1, 2))
            for i in np.where((diff_max > 1e-9) & (tr | ev))[0]:
                iv_c = 1.0 / cd.var_cal[i, cd.valid_pix]
                xi, yi, ai, _, va_c = fit_prf_single_cadence(
                    flux_cube[i, cd.valid_pix] - cd.sky_smooth[i],
                    iv_c, yy_v, xx_v, cd.prf_model, cd.prf_x[i], cd.prf_y[i], n_iter=5
                )
                raw_f[i] = ai
                raw_err_cal[i] = np.sqrt(max(va_c, 0.0))
    else:
        raise ValueError(f"Unknown family: {family}")

    f_med = float(np.nanmedian(raw_f[tr]))
    y_rel = (raw_f - f_med) / f_med
    err_rel_cal = raw_err_cal / f_med
    err_rel_phys = raw_err_phys / f_med

    # Step 2: Out-of-window flat/pointing/PLD systematics model with GP marginalization
    t_mid = 0.5 * (cd.meta["t_min"] + cd.meta["t_max"])
    t_half = max(0.5 * (cd.meta["t_max"] - cd.meta["t_min"]), 1.0)
    tn = (cd.time - t_mid) / t_half

    X_list = []
    lam_list = []

    if family == "SAP-POS-GP":
        # Pure pointing + slow-time flat calibration (ZERO pixel-ratio PLD)
        pc1 = (cd.pos_corr1 - np.nanmedian(cd.pos_corr1[tr])) / max(float(np.nanstd(cd.pos_corr1[tr])), 1e-3)
        pc2 = (cd.pos_corr2 - np.nanmedian(cd.pos_corr2[tr])) / max(float(np.nanstd(cd.pos_corr2[tr])), 1e-3)
        poly_deg = int(params.get("poly_deg", 4))
        s_pos = float(params.get("s_pos", 0.03))
        Xp = _poly2d_basis(pc1, pc2, poly_deg)
        Xt = np.column_stack([tn * pc1, tn * pc2, tn * pc1 ** 2, tn * pc2 ** 2, tn * pc1 * pc2])
        X_list.extend([Xp, Xt])
        lam_list.extend([np.full(Xp.shape[1], 1.0 / (s_pos ** 2)), np.full(Xt.shape[1], 1.0 / ((0.3 * s_pos) ** 2))])
    else:
        # Unstandardized flux-invariant 1st + 2nd + 3rd order PLD (no faint-pixel noise amplification!)
        k_pld = int(params.get("k_pld", 8))
        k_pld3 = min(int(params.get("k_pld3", 6)), k_pld)
        s1 = float(params.get("s1", 0.20))
        s2 = float(params.get("s2", 1.00))
        s3 = float(params.get("s3", 3.00))
        st1 = float(params.get("st1", 0.05))
        use_pos = bool(params.get("use_pos", False))

        ap_pld = _topk_pixel_mask(cd, k_pld)
        Yp = cube_sub[:, ap_pld]
        denom = np.sum(Yp, axis=1, keepdims=True)
        denom = np.where(np.abs(denom) > 1.0, denom, np.nan)
        P1 = Yp / denom
        Mp = P1.shape[1]
        X1 = P1 - np.nanmean(P1[tr], axis=0)
        X_list.append(X1)
        lam_list.append(np.full(X1.shape[1], 1.0 / (s1 ** 2)))

        if s2 > 0:
            P2 = np.column_stack([P1[:, i] * P1[:, j] for i in range(Mp) for j in range(i, Mp)])
            X2 = P2 - np.nanmean(P2[tr], axis=0)
            X_list.append(X2)
            lam_list.append(np.full(X2.shape[1], 1.0 / (s2 ** 2)))

        if s3 > 0 and k_pld3 >= 2:
            P3 = np.column_stack([
                P1[:, i] * P1[:, j] * P1[:, k]
                for i in range(k_pld3) for j in range(i, k_pld3) for k in range(j, k_pld3)
            ])
            X3 = P3 - np.nanmean(P3[tr], axis=0)
            X_list.append(X3)
            lam_list.append(np.full(X3.shape[1], 1.0 / (s3 ** 2)))

        if st1 > 0:
            Xt1 = X1 * tn[:, None]
            X_list.append(Xt1)
            lam_list.append(np.full(Xt1.shape[1], 1.0 / (st1 ** 2)))

        if use_pos:
            pc1 = (cd.pos_corr1 - np.nanmedian(cd.pos_corr1[tr])) / max(float(np.nanstd(cd.pos_corr1[tr])), 1e-3)
            pc2 = (cd.pos_corr2 - np.nanmedian(cd.pos_corr2[tr])) / max(float(np.nanstd(cd.pos_corr2[tr])), 1e-3)
            Xp = _poly2d_basis(pc1, pc2, 3)
            Xp = Xp - np.nanmean(Xp[tr], axis=0)
            X_list.append(Xp)
            lam_list.append(np.full(Xp.shape[1], 1.0 / (0.02 ** 2)))

    X_full = np.column_stack(X_list)
    lam_vec = np.concatenate(lam_list)

    gp_sigma = float(params.get("gp_sigma", 0.0025))
    gp_rho = float(params.get("gp_rho", 3.0))

    sys_ev, Cw, _ = _solve_gp_ridge(
        cd.time[tr],
        y_rel[tr],
        err_rel_cal[tr],
        X_full[tr],
        X_full[ev],
        lam_vec=lam_vec,
        gp_sigma=gp_sigma,
        gp_rho=gp_rho,
    )

    err_sys_local = _within_window_cal_std(cd.time[ev], X_full[ev], Cw, half_win=0.25)

    flux_out = np.full(N, np.nan)
    err_phot_out = np.full(N, np.nan)
    err_mast_out = np.full(N, np.nan)
    err_cal_out = np.full(N, np.nan)

    flux_out[ev] = 1.0 + (y_rel[ev] - sys_ev)
    err_phot_out[ev] = err_rel_phys[ev]
    err_mast_out[ev] = err_rel_cal[ev]
    err_cal_out[ev] = err_sys_local

    return {
        "flux": flux_out,
        "err_phys": err_phot_out,
        "err_cal_mast": err_mast_out,
        "err_sys_param": err_cal_out,
        "X_ev": X_full[ev],
        "Cw": Cw,
        "ev_mask": ev,
    }


# ---------------------------------------------------------------------------
# Local Window Scoring & Guarded Disjoint Control Generator
# ---------------------------------------------------------------------------
def score_local_window(
    time: np.ndarray,
    flux: np.ndarray,
    err: np.ndarray,
    t_center: float,
    dur: float = DUR_REF,
    tau: float = TAU_REF,
    half_win: float = 0.25,
    core_half: float = 0.065,
    clip_sigma: float = 5.0,
) -> Optional[Dict]:
    dt = time - t_center
    m = np.isfinite(dt) & np.isfinite(flux) & np.isfinite(err) & (err > 0) & (np.abs(dt) <= half_win)
    if np.sum(m) < 8:
        return None

    dt_w = dt[m]
    y_w = (flux[m] - 1.0) * 1e6
    e_w = err[m] * 1e6
    is_wing = np.abs(dt_w) > core_half
    is_core = ~is_wing

    if np.sum(is_wing) < 6 or np.sum(is_core) < 2:
        return None

    x_line = dt_w / half_win
    keep_wing = is_wing.copy()
    for _ in range(2):
        X_b = np.column_stack([np.ones(np.sum(keep_wing)), x_line[keep_wing]])
        w_b = 1.0 / (e_w[keep_wing] ** 2)
        C_b = np.linalg.inv(X_b.T @ (X_b * w_b[:, None]))
        coef = C_b @ (X_b.T @ (w_b * y_w[keep_wing]))
        r_all = y_w - (coef[0] + coef[1] * x_line)
        r_wing = r_all[keep_wing]
        mad = 1.4826 * np.median(np.abs(r_wing - np.median(r_wing)))
        sc = max(mad, 120.0)
        new_keep = is_wing & (np.abs(r_all - np.median(r_wing)) <= clip_sigma * sc)
        if np.sum(new_keep) < 6:
            break
        keep_wing = new_keep

    use = is_core | keep_wing
    dt_u = dt_w[use]
    y_u = y_w[use]
    e_u = e_w[use]
    xl_u = dt_u / half_win
    wing_u = keep_wing[use]

    prof_u = trapezoid_integrated(dt_u, dur, tau)
    support = float(np.sum(prof_u) * TIMEDEL_K2 / dur)
    n_in = int(np.sum(prof_u > 0.2))
    if n_in < 2 or support < 0.40:
        return None

    X_joint = np.column_stack([np.ones(len(dt_u)), xl_u, -prof_u])
    W_u = 1.0 / (e_u ** 2)
    XtWX = X_joint.T @ (X_joint * W_u[:, None])
    try:
        Cov_j = np.linalg.inv(XtWX)
    except np.linalg.LinAlgError:
        return None
    theta = Cov_j @ (X_joint.T @ (W_u * y_u))
    depth_ppm = float(theta[2])
    depth_err_ppm = float(np.sqrt(Cov_j[2, 2]))

    X_wb = np.column_stack([np.ones(np.sum(wing_u)), xl_u[wing_u]])
    w_wb = W_u[wing_u]
    Cov_wb = np.linalg.inv(X_wb.T @ (X_wb * w_wb[:, None]))
    c_wb = Cov_wb @ (X_wb.T @ (w_wb * y_u[wing_u]))
    r_wb = y_u[wing_u] - X_wb @ c_wb
    h_wb = np.einsum("ij,jk,ik->i", X_wb, Cov_wb, X_wb) * w_wb
    r_wb_corr = r_wb / np.sqrt(np.maximum(1.0 - h_wb, 0.1))
    wing_mad_ppm = float(1.4826 * np.median(np.abs(r_wb_corr - np.median(r_wb_corr))))
    wing_rms_ppm = float(np.sqrt(np.mean(r_wb_corr ** 2)))

    return {
        "t_center": float(t_center),
        "depth_ppm": depth_ppm,
        "depth_err_ppm": depth_err_ppm,
        "z": depth_ppm / depth_err_ppm,
        "n_in": n_in,
        "n_wing": int(np.sum(wing_u)),
        "support": support,
        "wing_mad_ppm": wing_mad_ppm,
        "wing_rms_ppm": wing_rms_ppm,
        "med_err_ppm": float(np.median(e_u)),
        "wing_res_ppm": r_wb_corr,
        "wing_dt": dt_u[wing_u],
    }


def generate_control_centers(
    cd: CampaignData,
    spacing_d: float = 0.60,
    guard_radius_d: float = 0.80,
    block_margin_d: float = 0.28,
    block_days: float = 4.0,
) -> Tuple[List[float], List[float]]:
    t_min = cd.meta["t_min"]
    t_max = cd.meta["t_max"]
    guard_all = list(TARGET_TIMES.values()) + list(FORMER_TIMES)

    cal_centers: List[float] = []
    ver_centers: List[float] = []

    n_blocks = int(np.ceil((t_max - t_min) / block_days))
    for b in range(n_blocks):
        b_lo = t_min + b * block_days + block_margin_d
        b_hi = min(t_min + (b + 1) * block_days, t_max) - block_margin_d
        if b_hi <= b_lo:
            continue
        tc = b_lo + 0.10
        while tc <= b_hi:
            if all(abs(tc - tg) >= guard_radius_d for tg in guard_all):
                near = cd.valid_cad & (~cd.bit2048) & (np.abs(cd.time - tc) <= 0.25)
                core = cd.valid_cad & (~cd.bit2048) & (np.abs(cd.time - tc) <= 0.04)
                if np.sum(near) >= 12 and np.sum(core) >= 2:
                    if b % 2 == 0:
                        cal_centers.append(float(tc))
                    else:
                        ver_centers.append(float(tc))
            tc += spacing_d

    return cal_centers, ver_centers
