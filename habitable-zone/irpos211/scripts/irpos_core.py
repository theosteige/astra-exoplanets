#!/usr/bin/env python3
"""Portable core library for irpos211: UKIRT/WFCAM Cam 3 K-band minus Gaia DR4 G-band astrometry.

Zero personal paths; single numerical worker; verifies protocol.lock.json on load.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import sys
import warnings
from pathlib import Path
from typing import Dict, List, Optional, Tuple

os.environ.setdefault("MPLCONFIGDIR", str(Path("irpos211/cache/mpl").resolve()))
warnings.filterwarnings("ignore")

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import least_squares
from scipy.stats import f as f_dist, chi2 as chi2_dist

sys.path.insert(0, str(Path("long211/scripts").resolve()))
sys.path.insert(0, str(Path("wfcam211/scripts").resolve()))
from astrom_core import (
    MAS2RAD,
    TARGET_SID,
    propagate_gaia_cov_2x2,
    propagate_gaia_dr4,
    timing_and_geometry,
)
from wfcam_psf_core import (
    FIT_MASK,
    GAIN_EFF,
    H_SUB,
    PAR_MASKS_FIT,
    UU,
    VV,
    eval_hybrid_val_and_grad,
    fit_single_4sub_hybrid,
    fit_star_moffat_4sub,
    local_jacobian_arcsec_per_pix,
    moffat_val_and_grad,
    predict_hybrid_psf_at,
    prep_substamp_from_full,
    train_hybrid_psf_model,
)

IRPOS_ROOT = Path("irpos211")
TARGET_FITS_PATH = Path("image211/data/exofop_ukirt/211904757I-kc20160122.fits")
TARGET_FITS_EXPECTED_SHA = "92b9db7918669c476895f8e8b4df68c0318b137b2e71b6a369baeeba8b46c9ae"
# Independently verified from SE (660995879171405952) & NE (660995917827555584) in-cutout stars:
TARGET_CUTOUT_ORIGIN = (166, 1463)
TARGET_CUTOUT_PARITY = (0, 1)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_irpos_lock(root: Path = IRPOS_ROOT) -> Dict:
    lock_p = root / "protocol.lock.json"
    proto_p = root / "PROTOCOL.md"
    assert lock_p.exists() and proto_p.exists(), "Missing PROTOCOL.md or protocol.lock.json"
    lock = json.loads(lock_p.read_text())
    actual = sha256_file(proto_p)
    assert actual == lock["protocol_sha256"], f"Protocol hash mismatch: {actual} != {lock['protocol_sha256']}"
    return lock


def load_cam3_context() -> Dict:
    """Load verified Cam 3 WCS, exposure geometry, Gaia DR4 propagated field, and stamps."""
    actual_sha = sha256_file(TARGET_FITS_PATH)
    assert actual_sha == TARGET_FITS_EXPECTED_SHA, f"Target FITS SHA mismatch: {actual_sha}"

    with fits.open(TARGET_FITS_PATH, memmap=False) as hdul:
        h0 = dict(hdul[0].header)
        h1 = dict(hdul[1].header)
        w_cam3 = WCS(hdul[1].header)

    gaia = pd.read_parquet("long211/data/gaia_dr4_field_30arcmin.parquet").copy()
    trow = gaia[gaia["source_id"] == TARGET_SID].iloc[0]
    ra0, dec0 = float(trow["ra"]), float(trow["dec"])
    geom = timing_and_geometry(float(h0["MJD-OBS"]), float(h0["EXP_TIME"]), ra0, dec0)

    xi_all, eta_all, pf_ra, pf_dec, dt_yr = propagate_gaia_dr4(gaia, geom["mjd_mid_utc"], ra0, dec0)
    a0, d0 = math.radians(ra0), math.radians(dec0)
    rc = np.array([math.cos(d0) * math.cos(a0), math.cos(d0) * math.sin(a0), math.sin(d0)])
    pc = np.array([-math.sin(a0), math.cos(a0), 0.0])
    qc = np.array([-math.sin(d0) * math.cos(a0), -math.sin(d0) * math.sin(a0), math.cos(d0)])

    uvec = rc[None, :] + (xi_all * MAS2RAD)[:, None] * pc[None, :] + (eta_all * MAS2RAD)[:, None] * qc[None, :]
    uvec /= np.linalg.norm(uvec, axis=1, keepdims=True)
    dec16 = np.degrees(np.arcsin(np.clip(uvec[:, 2], -1.0, 1.0)))
    ra16 = np.degrees(np.arctan2(uvec[:, 1], uvec[:, 0])) % 360.0
    x_wcs_all, y_wcs_all = w_cam3.world_to_pixel(SkyCoord(ra16 * u.deg, dec16 * u.deg))

    gaia["ra16"] = ra16
    gaia["dec16"] = dec16
    gaia["x_wcs"] = x_wcs_all
    gaia["y_wcs"] = y_wcs_all
    gaia["xi_mas"] = xi_all
    gaia["eta_mas"] = eta_all
    gaia["pf_ra"] = pf_ra
    gaia["pf_dec"] = pf_dec

    stamps = dict(np.load("wfcam211/data/cam3_stamps_121x121_f32.npz"))
    stars_all = pd.read_csv("wfcam211/data/cam3_same_exposure_stars.csv")
    split_df = pd.read_csv("wfcam211/data/clean_train_audit_split.csv")

    return {
        "h0": h0,
        "h1": h1,
        "w_cam3": w_cam3,
        "geom": geom,
        "dt_yr": dt_yr,
        "ra0": ra0,
        "dec0": dec0,
        "rc": rc,
        "pc": pc,
        "qc": qc,
        "gaia": gaia,
        "stamps": stamps,
        "stars_all": stars_all,
        "split_df": split_df,
    }


def match_star_to_gaia(row: pd.Series, gaia: pd.DataFrame) -> pd.Series:
    sc_s = SkyCoord([float(row["ra_2016"])] * u.deg, [float(row["dec_2016"])] * u.deg)
    sc_g = SkyCoord(gaia["ra16"].values * u.deg, gaia["dec16"].values * u.deg)
    idx, sep, _ = sc_s.match_to_catalog_sky(sc_g)
    s_as = float(sep.arcsec[0])
    assert s_as < 0.8, f"Gaia match too far ({s_as:.3f}\") for {row['star_id']}"
    return gaia.iloc[int(idx[0])]


def wcs_pix_to_tan_mas(ctx: Dict, x: np.ndarray, y: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    sc = ctx["w_cam3"].pixel_to_world(x, y).icrs
    ra_r = np.radians(sc.ra.deg)
    dec_r = np.radians(sc.dec.deg)
    uvec = np.stack([np.cos(dec_r) * np.cos(ra_r), np.cos(dec_r) * np.sin(ra_r), np.sin(dec_r)], axis=1)
    den = uvec @ ctx["rc"]
    xi = (uvec @ ctx["pc"]) / den / MAS2RAD
    eta = (uvec @ ctx["qc"]) / den / MAS2RAD
    return xi, eta


def physical_zpn_predict(params: np.ndarray, X: np.ndarray, Y: np.ndarray, ctx: Dict) -> Tuple[np.ndarray, np.ndarray]:
    """Exact Calabretta & Greisen (2002) ZPN optical model (7, 9, or 10 joint parameters)."""
    h1_ref = ctx["h1"]
    npar = len(params)
    crpix1 = float(h1_ref["CRPIX1"]) + (params[7] if npar >= 9 else 0.0)
    crpix2 = float(h1_ref["CRPIX2"]) + (params[8] if npar >= 9 else 0.0)
    dx = (X + 1.0) - crpix1
    dy = (Y + 1.0) - crpix2
    cd11 = float(h1_ref["CD1_1"]) + params[2] * 1e-8
    cd12 = float(h1_ref["CD1_2"]) + params[3] * 1e-8
    cd21 = float(h1_ref["CD2_1"]) + params[4] * 1e-8
    cd22 = float(h1_ref["CD2_2"]) + params[5] * 1e-8
    x_deg = cd11 * dx + cd12 * dy
    y_deg = cd21 * dx + cd22 * dy
    r_rad = np.radians(np.hypot(x_deg, y_deg))
    phi = np.arctan2(x_deg, -y_deg)
    pv3 = float(h1_ref["PV2_3"]) + params[6]
    pv5 = params[9] if npar >= 10 else 0.0
    gamma = r_rad.copy()
    for _ in range(6):
        f = gamma + pv3 * (gamma ** 3) + pv5 * (gamma ** 5) - r_rad
        df = 1.0 + 3.0 * pv3 * (gamma ** 2) + 5.0 * pv5 * (gamma ** 4)
        gamma = gamma - f / df
    theta = 0.5 * math.pi - gamma
    crval1 = math.radians(float(h1_ref["CRVAL1"]) + params[0] / (3.6e6 * math.cos(math.radians(float(h1_ref["CRVAL2"])))))
    crval2 = math.radians(float(h1_ref["CRVAL2"]) + params[1] / 3.6e6)
    st, ct = np.sin(theta), np.cos(theta)
    sd0, cd0 = math.sin(crval2), math.cos(crval2)
    sin_d = st * sd0 - ct * cd0 * np.cos(phi)
    da = np.arctan2(ct * np.sin(phi), st * cd0 + ct * sd0 * np.cos(phi))
    ra = crval1 + da
    dec = np.arcsin(np.clip(sin_d, -1.0, 1.0))
    uvec = np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], axis=1)
    den = uvec @ ctx["rc"]
    xi = (uvec @ ctx["pc"]) / den / MAS2RAD
    eta = (uvec @ ctx["qc"]) / den / MAS2RAD
    return xi, eta


def fit_4sub_hybrid_with_cov(sub: np.ndarray, sky_rms: float, psf_params: Dict):
    res = fit_single_4sub_hybrid(sub, sky_rms, psf_params)
    state = res["state"]
    inv_sig = 1.0 / np.sqrt(sky_rms ** 2 + np.maximum(sub, 0.0) / GAIN_EFF)
    rows_J = []
    for k, pm in enumerate(PAR_MASKS_FIT):
        xk, yk, Ak = state[3 * k], state[3 * k + 1], state[3 * k + 2]
        uk, vk, wk = UU[pm], VV[pm], inv_sig[pm]
        pv, dpx, dpy = eval_hybrid_val_and_grad(uk, vk, xk, yk, psf_params)
        Jk = np.zeros((len(uk), 13), dtype=float)
        Jk[:, 3 * k] = (Ak * dpx) * wk
        Jk[:, 3 * k + 1] = (Ak * dpy) * wk
        Jk[:, 3 * k + 2] = pv * wk
        Jk[:, 12] = wk
        rows_J.append(Jk)
    J_all = np.vstack(rows_J)
    cov13 = np.linalg.pinv(J_all.T @ J_all)
    cx = np.zeros(13); cy = np.zeros(13)
    for k in range(4):
        cx[3 * k] = 0.25
        cy[3 * k + 1] = 0.25
    cov_pix = np.array([
        [cx @ cov13 @ cx, cx @ cov13 @ cy],
        [cy @ cov13 @ cx, cy @ cov13 @ cy],
    ], dtype=float)
    return res, cov13, cov_pix


def fit_4sub_hybrid_fixed_jit(
    sub: np.ndarray,
    sky_rms: float,
    psf_params: Dict,
    px_cut: int,
    py_cut: int,
    px0: int,
    py0: int,
    global_jit: Dict[Tuple[int, int], Tuple[float, float]],
    init_xy: Tuple[float, float] = (0.0, 0.0),
) -> Tuple[float, float, np.ndarray, np.ndarray]:
    """Frozen primary centroid estimator C3_hyb4_fixjit.
    Returns (xc, yc, cov_pix_2x2, full_params_7).
    """
    inv_sig = 1.0 / np.sqrt(sky_rms ** 2 + np.maximum(sub, 0.0) / GAIN_EFF)
    amp0 = float(np.max(sub))
    k_to_off = []
    for oy, ox in [(0, 0), (0, 1), (1, 0), (1, 1)]:
        fp = ((px_cut + ox + px0) % 2, (py_cut + oy + py0) % 2)
        k_to_off.append(global_jit[fp])

    def rf(p):
        xc, yc, A0, A1, A2, A3, b = p
        As = (A0, A1, A2, A3)
        out = []
        for k, pm in enumerate(PAR_MASKS_FIT):
            dxk, dyk = k_to_off[k]
            pv, _, _ = eval_hybrid_val_and_grad(UU[pm], VV[pm], xc + dxk, yc + dyk, psf_params)
            out.append((sub[pm] - (b + As[k] * pv)) * inv_sig[pm])
        return np.concatenate(out)

    sol = least_squares(
        rf,
        [init_xy[0], init_xy[1], amp0, amp0, amp0, amp0, 0.0],
        bounds=([-4.5, -4.5, 0.05 * amp0, 0.05 * amp0, 0.05 * amp0, 0.05 * amp0, -25.0 * sky_rms],
                [4.5, 4.5, 3.5 * amp0, 3.5 * amp0, 3.5 * amp0, 3.5 * amp0, 25.0 * sky_rms]),
        xtol=1e-8, ftol=1e-8, max_nfev=200,
    )
    cov7 = np.linalg.pinv(sol.jac.T @ sol.jac)
    return float(sol.x[0]), float(sol.x[1]), cov7[:2, :2].copy(), sol.x.copy()


def fit_single_naive_moffat(sub: np.ndarray, sky_rms: float) -> Tuple[float, float, np.ndarray]:
    inv_sig = 1.0 / np.sqrt(sky_rms ** 2 + np.maximum(sub, 0.0) / GAIN_EFF)
    amp0 = float(np.max(sub))

    def rf(p):
        A, x0, y0, ax, ay, th, beta, b = p
        val, _, _ = moffat_val_and_grad(UU[FIT_MASK], VV[FIT_MASK], x0, y0, ax, ay, th, beta)
        return (sub[FIT_MASK] - (b + A * val)) * inv_sig[FIT_MASK]

    sol = least_squares(
        rf, [amp0, 0.0, 0.0, 2.5, 2.5, 0.0, 3.5, 0.0],
        bounds=([0.05 * amp0, -4.5, -4.5, 0.8, 0.8, -math.pi, 1.3, -25.0 * sky_rms],
                [3.5 * amp0, 4.5, 4.5, 8.0, 8.0, math.pi, 10.0, 25.0 * sky_rms]),
        xtol=1e-7, ftol=1e-7, max_nfev=300,
    )
    cov = np.linalg.pinv(sol.jac.T @ sol.jac)
    return float(sol.x[1]), float(sol.x[2]), cov[1:3, 1:3].copy()


def pix_cov_to_sky_mas2(ctx: Dict, x_full: float, y_full: float, cov_pix: np.ndarray) -> np.ndarray:
    J_mas = local_jacobian_arcsec_per_pix(ctx["w_cam3"], x_full, y_full) * 1000.0
    return J_mas @ cov_pix @ J_mas.T


def extract_sub_by_cut_parity(state13: np.ndarray, px_cut: int, py_cut: int) -> Dict[Tuple[int, int], Tuple[float, float, float]]:
    dmap = {}
    for k, (oy, ox) in enumerate([(0, 0), (0, 1), (1, 0), (1, 1)]):
        xk, yk, Ak = float(state13[3 * k]), float(state13[3 * k + 1]), float(state13[3 * k + 2])
        dmap[((px_cut + ox) % 2, (py_cut + oy) % 2)] = (Ak, px_cut + xk, py_cut + yk)
    return dmap


def match_parity_and_origin(
    dmap_cut: Dict[Tuple[int, int], Tuple[float, float, float]],
    x_wcs: float,
    y_wcs: float,
    ref_jit: Dict[Tuple[int, int], Tuple[float, float]],
    forced_origin: Optional[Tuple[int, int]] = None,
    forced_parity: Optional[Tuple[int, int]] = None,
) -> Dict:
    xm = float(np.mean([v[1] for v in dmap_cut.values()]))
    ym = float(np.mean([v[2] for v in dmap_cut.values()]))
    jit = {p: (dmap_cut[p][1] - xm, dmap_cut[p][2] - ym) for p in [(0, 0), (1, 0), (0, 1), (1, 1)]}
    scores = []
    for px0 in (0, 1):
        for py0 in (0, 1):
            errs = []
            for cp in [(0, 0), (1, 0), (0, 1), (1, 1)]:
                fp = ((cp[0] + px0) % 2, (cp[1] + py0) % 2)
                errs.extend([jit[cp][0] - ref_jit[fp][0], jit[cp][1] - ref_jit[fp][1]])
            scores.append((float(np.sqrt(np.mean(np.square(errs)))), px0, py0))
    scores.sort()
    best_rms, px0, py0 = scores[0]
    sec_rms = scores[1][0]
    if forced_parity is not None:
        px0, py0 = forced_parity
    if forced_origin is not None:
        X0, Y0 = forced_origin
        assert (X0 % 2, Y0 % 2) == (px0, py0), "Forced origin/parity mismatch!"
    else:
        X0 = int(2 * round((x_wcs - xm - px0) / 2.0) + px0)
        Y0 = int(2 * round((y_wcs - ym - py0) / 2.0) + py0)
    full_sub = {
        ((cp[0] + px0) % 2, (cp[1] + py0) % 2): (dmap_cut[cp][0], X0 + dmap_cut[cp][1], Y0 + dmap_cut[cp][2])
        for cp in [(0, 0), (1, 0), (0, 1), (1, 1)]
    }
    return {
        "px0": px0,
        "py0": py0,
        "X0": X0,
        "Y0": Y0,
        "par_rms_best": best_rms,
        "par_rms_2nd": sec_rms,
        "par_match_best": (scores[0][1], scores[0][2]),
        "X_mean": X0 + xm,
        "Y_mean": Y0 + ym,
        "full_sub": full_sub,
    }


def poly_design_matrix(X: np.ndarray, Y: np.ndarray, deg: int = 2, extra_cols: Optional[List[np.ndarray]] = None) -> np.ndarray:
    xn = (X - 2048.0) / 2048.0
    yn = (Y - 2048.0) / 2048.0
    cols = [np.ones_like(xn)]
    if deg >= 1:
        cols += [xn, yn]
    if deg >= 2:
        cols += [xn ** 2, xn * yn, yn ** 2]
    if deg >= 3:
        cols += [xn ** 3, (xn ** 2) * yn, xn * (yn ** 2), yn ** 3]
    if extra_cols:
        cols += list(extra_cols)
    return np.column_stack(cols)


def fit_plate_wls(
    A: np.ndarray,
    dxi: np.ndarray,
    deta: np.ndarray,
    var_meas_xi: np.ndarray,
    var_meas_eta: np.ndarray,
    floor_xi: float,
    floor_eta: float,
    rho_floor: float = 0.0,
    huber: bool = False,
    ols: bool = False,
) -> Dict:
    """Fit 2D plate polynomial to (dxi, deta) = (gaia - wcs) with WLS/OLS/Huber and exact parameter cov."""
    if ols:
        wx = np.ones_like(dxi)
        wy = np.ones_like(deta)
    else:
        wx = 1.0 / (var_meas_xi + floor_xi ** 2)
        wy = 1.0 / (var_meas_eta + floor_eta ** 2)

    sx, sy = np.sqrt(wx), np.sqrt(wy)
    if huber:
        solx = least_squares(lambda b: (dxi - A @ b) * sx, np.zeros(A.shape[1]), loss="huber", f_scale=1.345)
        soly = least_squares(lambda b: (deta - A @ b) * sy, np.zeros(A.shape[1]), loss="huber", f_scale=1.345)
        bx, by = solx.x, soly.x
    else:
        bx = np.linalg.lstsq(A * sx[:, None], dxi * sx, rcond=None)[0]
        by = np.linalg.lstsq(A * sy[:, None], deta * sy, rcond=None)[0]

    # Exact sandwich / WLS covariance of (bx, by) including cross-axis correlation rho_floor!
    Wx = np.diag(wx)
    Wy = np.diag(wy)
    Gx_inv = np.linalg.inv(A.T @ Wx @ A)
    Gy_inv = np.linalg.inv(A.T @ Wy @ A)
    # True per-star total variance & cross-covariance (mas^2)
    vx = var_meas_xi + floor_xi ** 2
    vy = var_meas_eta + floor_eta ** 2
    vxy = rho_floor * floor_xi * floor_eta * np.ones_like(vx)

    # Sandwich: Cov(bx) = Gx_inv (A^T Wx diag(vx) Wx A) Gx_inv (reduces to Gx_inv when wx=1/vx)
    cov_bx = Gx_inv @ (A.T @ np.diag((wx ** 2) * vx) @ A) @ Gx_inv
    cov_by = Gy_inv @ (A.T @ np.diag((wy ** 2) * vy) @ A) @ Gy_inv
    cov_bxy = Gx_inv @ (A.T @ np.diag(wx * wy * vxy) @ A) @ Gy_inv
    return {"bx": bx, "by": by, "cov_bx": cov_bx, "cov_by": cov_by, "cov_bxy": cov_bxy, "floor": (floor_xi, floor_eta, rho_floor)}


def predict_plate_2x2(plate: Dict, a_row: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Return predicted (dxi, deta) correction and 2x2 plate-model covariance at design row a_row."""
    pred = np.array([float(a_row @ plate["bx"]), float(a_row @ plate["by"])], dtype=float)
    cov_p = np.array([
        [float(a_row @ plate["cov_bx"] @ a_row), float(a_row @ plate["cov_bxy"] @ a_row)],
        [float(a_row @ plate["cov_bxy"] @ a_row), float(a_row @ plate["cov_by"] @ a_row)],
    ], dtype=float)
    return pred, cov_p


def calibrate_loo_floor_and_residuals(
    A: np.ndarray,
    dxi: np.ndarray,
    deta: np.ndarray,
    cov_meas_list: List[np.ndarray],
    huber: bool = False,
    ols: bool = False,
    n_iter: int = 8,
) -> Dict:
    """Iteratively calibrate the 2x2 empirical floor (floor_xi, floor_eta, rho_floor) via strict LOO
    so that mean standardized LOO z_xi^2 = 1.0 and mean z_eta^2 = 1.0 (accounting for exact LOO leverage!).
    Note sign convention: residual r = (obs_UKIRT - pred_Gaia) = (xi_wcs + plate_pred) - xi_gaia = -(dxi - plate_pred).
    """
    n = len(dxi)
    var_mx = np.array([c[0, 0] for c in cov_meas_list], dtype=float)
    var_my = np.array([c[1, 1] for c in cov_meas_list], dtype=float)
    fl_x, fl_y, rho_f = 4.0, 4.0, 0.0

    for _ in range(n_iter):
        rx = np.zeros(n); ry = np.zeros(n)
        cov_plate_loo = []
        for i in range(n):
            m = np.arange(n) != i
            pl = fit_plate_wls(A[m], dxi[m], deta[m], var_mx[m], var_my[m], fl_x, fl_y, rho_f, huber=huber, ols=ols)
            pr, cp = predict_plate_2x2(pl, A[i])
            # UKIRT_calibrated - Gaia = (xi_wcs + pr) - xi_gaia = pr - dxi
            rx[i] = pr[0] - dxi[i]
            ry[i] = pr[1] - deta[i]
            cov_plate_loo.append(cp)

        # Solve 1D monotone equations for fl_x, fl_y so mean(r^2 / (var_m + fl^2 + cp(fl))) = 1.0
        # Using exact scaling of cp ~ (var_m_typ + fl^2) * h_i via bisection
        def solve_axis(r_vec, var_m, axis_idx):
            # Compute raw leverage ratio h_i = cp_ii / (var_m_i + fl_cur^2) approx, or re-evaluate exact
            def mean_z2(fl_cand):
                zs = []
                for i in range(n):
                    m = np.arange(n) != i
                    w_m = np.ones(n - 1) if ols else 1.0 / (var_m[m] + fl_cand ** 2)
                    Ginv = np.linalg.inv(A[m].T @ np.diag(w_m) @ A[m])
                    v_m = var_m[m] + fl_cand ** 2
                    cp_ii = float(A[i] @ (Ginv @ (A[m].T @ np.diag((w_m ** 2) * v_m) @ A[m]) @ Ginv) @ A[i])
                    tot_v = var_m[i] + fl_cand ** 2 + cp_ii
                    zs.append((r_vec[i] ** 2) / tot_v)
                return float(np.mean(zs))
            if mean_z2(0.05) <= 1.0:
                return 0.05
            lo, hi = 0.05, 50.0
            for _ in range(40):
                mid = 0.5 * (lo + hi)
                if mean_z2(mid) > 1.0:
                    lo = mid
                else:
                    hi = mid
            return 0.5 * (lo + hi)

        fl_x = solve_axis(rx, var_mx, 0)
        fl_y = solve_axis(ry, var_my, 1)
        # Standardized LOO residuals -> empirical cross-axis correlation
        zx = np.array([rx[i] / math.sqrt(var_mx[i] + fl_x ** 2 + cov_plate_loo[i][0, 0]) for i in range(n)])
        zy = np.array([ry[i] / math.sqrt(var_my[i] + fl_y ** 2 + cov_plate_loo[i][1, 1]) for i in range(n)])
        rho_f = float(np.clip(np.corrcoef(zx, zy)[0, 1], -0.6, 0.6))

    # Final LOO pass with converged (fl_x, fl_y, rho_f)
    rx = np.zeros(n); ry = np.zeros(n)
    cov_tot_loo = []
    d2_loo = np.zeros(n)
    cov_floor = np.array([[fl_x ** 2, rho_f * fl_x * fl_y], [rho_f * fl_x * fl_y, fl_y ** 2]], dtype=float)
    for i in range(n):
        m = np.arange(n) != i
        pl = fit_plate_wls(A[m], dxi[m], deta[m], var_mx[m], var_my[m], fl_x, fl_y, rho_f, huber=huber, ols=ols)
        pr, cp = predict_plate_2x2(pl, A[i])
        rx[i] = pr[0] - dxi[i]
        ry[i] = pr[1] - deta[i]
        ct = cov_meas_list[i] + cov_floor + cp
        cov_tot_loo.append(ct)
        v = np.array([rx[i], ry[i]])
        d2_loo[i] = float(v @ np.linalg.inv(ct) @ v)

    # Nonparametric bootstrap (2000 draws) on LOO standardized residuals to get p84 conservative floor!
    rng = np.random.default_rng(20261214)
    boot_fx, boot_fy = [], []
    zx_sq = np.array([(rx[i] ** 2) / cov_tot_loo[i][0, 0] for i in range(n)])
    zy_sq = np.array([(ry[i] ** 2) / cov_tot_loo[i][1, 1] for i in range(n)])
    for _ in range(2000):
        bi = rng.integers(0, n, size=n)
        boot_fx.append(fl_x * math.sqrt(max(float(np.mean(zx_sq[bi])), 0.2)))
        boot_fy.append(fl_y * math.sqrt(max(float(np.mean(zy_sq[bi])), 0.2)))
    fl_x_p84 = float(np.percentile(boot_fx, 84.0))
    fl_y_p84 = float(np.percentile(boot_fy, 84.0))

    plate_full = fit_plate_wls(A, dxi, deta, var_mx, var_my, fl_x, fl_y, rho_f, huber=huber, ols=ols)
    return {
        "rx_loo": rx,
        "ry_loo": ry,
        "d2_loo": d2_loo,
        "cov_tot_loo": cov_tot_loo,
        "floor_xi": fl_x,
        "floor_eta": fl_y,
        "rho_floor": rho_f,
        "cov_floor": cov_floor,
        "floor_xi_boot84": fl_x_p84,
        "floor_eta_boot84": fl_y_p84,
        "plate_full": plate_full,
        "rms_loo": (float(np.sqrt(np.mean(rx ** 2))), float(np.sqrt(np.mean(ry ** 2)))),
        "mad_loo": (float(1.4826 * np.median(np.abs(rx))), float(1.4826 * np.median(np.abs(ry)))),
        "median_d2": float(np.median(d2_loo)),
        "mean_d2": float(np.mean(d2_loo)),
        "max_d2": float(np.max(d2_loo)),
    }


def hotelling_t2_crit(alpha: float, dof: int) -> float:
    """Exact 2D Hotelling T^2 critical value for nu=dof degrees of freedom: (2*nu/(nu-1))*F_{2, nu-1}(1-alpha)."""
    return float((2.0 * dof / (dof - 1.0)) * f_dist.ppf(1.0 - alpha, 2, dof - 1))


def hotelling_t2_pval(d2: float, dof: int) -> float:
    fval = d2 * (dof - 1.0) / (2.0 * dof)
    return float(1.0 - f_dist.cdf(fval, 2, dof - 1))
