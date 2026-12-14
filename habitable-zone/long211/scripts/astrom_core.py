#!/usr/bin/env python3
"""Core astrometric propagation, centroiding, plate-model, and covariance routines.

Portable, single-worker, zero private paths. Strictly adheres to ./long211/PROTOCOL.md.
"""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, get_body_barycentric, get_body_barycentric_posvel
from astropy.time import Time
from scipy.ndimage import shift as nd_shift
from scipy.optimize import curve_fit, least_squares

TARGET_SID = 660995883467817472
MAS2RAD = math.pi / (180.0 * 3600.0 * 1000.0)
A_V = 4.740470463533348  # km/s per (au/yr)
JD_J2017_5_TCB = 2457936.875
CFHT_LOC = EarthLocation.from_geodetic(lon=-155.468876 * u.deg, lat=19.8252525 * u.deg, height=4204.0 * u.m)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_protocol_lock(root: Path = Path("long211")) -> Dict:
    lock_p = root / "protocol.lock.json"
    proto_p = root / "PROTOCOL.md"
    assert lock_p.exists() and proto_p.exists(), "Missing PROTOCOL.md or protocol.lock.json"
    lock = json.loads(lock_p.read_text())
    actual = sha256_file(proto_p)
    assert actual == lock["protocol_sha256"], f"Protocol hash mismatch: {actual} != {lock['protocol_sha256']}"
    return lock


def timing_and_geometry(mjd_start_utc: float, exptime_s: float, ra_deg: float, dec_deg: float) -> Dict:
    """Compute exact mid-exposure UTC/TCB, parallax factors, zenith distance, and parallactic vector."""
    mjd_mid_utc = mjd_start_utc + 0.5 * exptime_s / 86400.0
    t_utc = Time(mjd_mid_utc, format="mjd", scale="utc", location=CFHT_LOC)
    t_tcb = t_utc.tcb
    dt_yr = float((t_tcb.jd - JD_J2017_5_TCB) / 365.25)
    t_jyr_tcb = 2017.5 + dt_yr

    re_pos, re_vel = get_body_barycentric_posvel("earth", t_tcb)
    re = re_pos.xyz.to(u.au).value
    ve_kms = re_vel.xyz.to(u.km / u.s).value

    ra_r, dec_r = math.radians(ra_deg), math.radians(dec_deg)
    r_vec = np.array([math.cos(dec_r) * math.cos(ra_r), math.cos(dec_r) * math.sin(ra_r), math.sin(dec_r)])
    p_vec = np.array([-math.sin(ra_r), math.cos(ra_r), 0.0])
    q_vec = np.array([-math.sin(dec_r) * math.cos(ra_r), -math.sin(dec_r) * math.sin(ra_r), math.cos(dec_r)])

    pf_ra = -float(re @ p_vec)
    pf_dec = -float(re @ q_vec)

    lst = t_utc.sidereal_time("apparent").rad
    lat_r = math.radians(19.8252525)
    uz = np.array([math.cos(lat_r) * math.cos(lst), math.cos(lat_r) * math.sin(lst), math.sin(lat_r)])
    sin_alt = float(uz @ r_vec)
    alt = math.asin(max(-1.0, min(1.0, sin_alt)))
    z_rad = 0.5 * math.pi - alt
    z_east = float(uz @ p_vec)
    z_north = float(uz @ q_vec)
    zn = math.hypot(z_east, z_north)
    pa_zenith_deg = math.degrees(math.atan2(z_east, z_north)) % 360.0

    # Differential annual aberration across 4 arcmin radius (~0.00116 rad)
    # Annual aberration k ~ 20.4955", linear across theta is ~ k * theta ~ 24 mas (absorbed in plate scale),
    # quadratic residual ~ 0.5 * k * theta^2 ~ 0.014 mas!
    c_kms = 299792.458
    beta = float(np.linalg.norm(ve_kms) / c_kms)
    aberr_lin_4arcmin_mas = beta * 206265000.0 * math.radians(4.0 / 60.0)
    aberr_quad_4arcmin_mas = 0.5 * beta * 206265000.0 * (math.radians(4.0 / 60.0) ** 2)

    return {
        "mjd_start_utc": mjd_start_utc,
        "exptime_s": exptime_s,
        "mjd_mid_utc": mjd_mid_utc,
        "jd_mid_tcb": float(t_tcb.jd),
        "epoch_jyr_tcb": t_jyr_tcb,
        "dt_yr_from_2017_5": dt_yr,
        "earth_bary_au": [float(x) for x in re],
        "parallax_factor_ra": pf_ra,
        "parallax_factor_dec": pf_dec,
        "zenith_dist_deg": math.degrees(z_rad),
        "sec_z": 1.0 / math.cos(z_rad),
        "tan_z": math.tan(z_rad),
        "pa_zenith_deg": pa_zenith_deg,
        "zenith_unit_en": [z_east / zn, z_north / zn],
        "antizenith_unit_en": [-z_east / zn, -z_north / zn],
        "diff_aberr_linear_4arcmin_mas": aberr_lin_4arcmin_mas,
        "diff_aberr_quad_4arcmin_mas": aberr_quad_4arcmin_mas,
    }


def theoretical_dcr_maunakea_i(
    tan_z: float,
    pressure_mb: float = 616.1,
    temp_c: float = 1.56,
    rel_humid_pct: float = 7.4,
    lam_blue_nm: float = 755.0,
    lam_red_nm: float = 785.0,
) -> Dict:
    """Compute theoretical atmospheric DCR across CFHT i.MP9702 at Mauna Kea (Edlen/Ciddor refractivity)."""
    def refractivity_dry(lam_um: float) -> float:
        # Edlen / Peck & Reeder (1972) standard dry air (1013.25 mb, 15 C = 288.15 K)
        s2 = 1.0 / (lam_um ** 2)
        n_minus_1_std = (8060.51 + 2480990.0 / (132.274 - s2) + 17455.7 / (39.32957 - s2)) * 1e-8
        # Scale to ambient pressure & temperature
        t_k = temp_c + 273.15
        return n_minus_1_std * (pressure_mb / 1013.25) * (288.15 / t_k)

    r_blue = refractivity_dry(lam_blue_nm / 1000.0) * 206265000.0 * tan_z
    r_red = refractivity_dry(lam_red_nm / 1000.0) * 206265000.0 * tan_z
    # Red star refracts LESS toward zenith -> shifts AWAY from zenith by +(r_blue - r_red)
    dcr_mas = r_blue - r_red
    return {
        "r_blue_mas": r_blue,
        "r_red_mas": r_red,
        "dcr_red_minus_blue_antizenith_mas": dcr_mas,
        "lam_blue_nm": lam_blue_nm,
        "lam_red_nm": lam_red_nm,
        "assumed_delta_bprp_mag": 1.6,
        "implied_slope_mas_per_mag": dcr_mas / 1.6,
    }


def propagate_gaia_dr4(
    df: pd.DataFrame, mjd_mid_utc: float, ra0_tan: float, dec0_tan: float
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float]:
    """Rigorous 3D propagation of Gaia DR4 (J2017.5 TCB) to mjd_mid_utc (UTC -> TCB) + annual parallax.

    Returns (xi_mas, eta_mas, pf_ra, pf_dec, dt_yr) in gnomonic tangent plane centered at (ra0_tan, dec0_tan).
    """
    t_tcb = Time(mjd_mid_utc, format="mjd", scale="utc").tcb
    dt_yr = float((t_tcb.jd - JD_J2017_5_TCB) / 365.25)
    re = get_body_barycentric("earth", t_tcb).xyz.to(u.au).value

    ra = np.radians(df["ra"].to_numpy(dtype=float))
    dec = np.radians(df["dec"].to_numpy(dtype=float))
    pmra = df["pmra"].fillna(0.0).to_numpy(dtype=float)
    pmdec = df["pmdec"].fillna(0.0).to_numpy(dtype=float)
    plx = df["parallax"].fillna(0.0).to_numpy(dtype=float)
    if "rv_used_in_astrometry" in df.columns and "radial_velocity" in df.columns:
        rv = df["rv_used_in_astrometry"].combine_first(df["radial_velocity"]).fillna(0.0).to_numpy(dtype=float)
    elif "rv_used_in_astrometry" in df.columns:
        rv = df["rv_used_in_astrometry"].fillna(0.0).to_numpy(dtype=float)
    else:
        rv = np.zeros(len(df), dtype=float)

    ca, sa = np.cos(ra), np.sin(ra)
    cd, sd = np.cos(dec), np.sin(dec)
    r0 = np.stack([cd * ca, cd * sa, sd], axis=1)
    p0 = np.stack([-sa, ca, np.zeros_like(ra)], axis=1)
    q0 = np.stack([-sd * ca, -sd * sa, cd], axis=1)

    pf_ra = -(p0 @ re)
    pf_dec = -(q0 @ re)

    mu_a = pmra * MAS2RAD
    mu_d = pmdec * MAS2RAD
    mu_r = (rv / A_V) * np.maximum(plx, 0.0) * MAS2RAD
    b_vec = r0 * (1.0 + mu_r[:, None] * dt_yr) + (p0 * mu_a[:, None] + q0 * mu_d[:, None]) * dt_yr
    b_norm = np.linalg.norm(b_vec, axis=1, keepdims=True)
    u_bary = b_vec / b_norm
    plx_t = plx / b_norm[:, 0]

    u_app = u_bary - (plx_t * MAS2RAD)[:, None] * re[None, :]
    u_app = u_app / np.linalg.norm(u_app, axis=1, keepdims=True)

    a0, d0 = math.radians(ra0_tan), math.radians(dec0_tan)
    r_c = np.array([math.cos(d0) * math.cos(a0), math.cos(d0) * math.sin(a0), math.sin(d0)])
    p_c = np.array([-math.sin(a0), math.cos(a0), 0.0])
    q_c = np.array([-math.sin(d0) * math.cos(a0), -math.sin(d0) * math.sin(a0), math.cos(d0)])
    denom = u_app @ r_c
    xi_mas = (u_app @ p_c) / denom / MAS2RAD
    eta_mas = (u_app @ q_c) / denom / MAS2RAD
    return xi_mas, eta_mas, pf_ra, pf_dec, dt_yr


def gaia_5p_cov_matrix(row: pd.Series) -> np.ndarray:
    """Build exact 5x5 covariance matrix for (ra*, dec, parallax, pmra, pmdec) in mas / mas/yr."""
    names = ["ra", "dec", "parallax", "pmra", "pmdec"]
    errs = np.array([float(row[f"{n}_error"]) for n in names], dtype=float)
    corr = np.eye(5, dtype=float)
    for i in range(5):
        for j in range(i + 1, 5):
            col = f"{names[i]}_{names[j]}_corr"
            val = row[col] if col in row.index else 0.0
            c = float(val) if (val is not None and np.isfinite(val)) else 0.0
            corr[i, j] = c
            corr[j, i] = c
    return np.outer(errs, errs) * corr


def gaia_6p_cov_matrix(row: pd.Series) -> np.ndarray:
    """Build exact 6x6 covariance matrix for (ra*, dec, parallax, pmra, pmdec, pseudocolour)."""
    names = ["ra", "dec", "parallax", "pmra", "pmdec", "pseudocolour"]
    errs = np.array([float(row[f"{n}_error"]) for n in names], dtype=float)
    corr = np.eye(6, dtype=float)
    for i in range(6):
        for j in range(i + 1, 6):
            col = f"{names[i]}_{names[j]}_corr"
            val = row[col] if col in row.index else 0.0
            c = float(val) if (val is not None and np.isfinite(val)) else 0.0
            corr[i, j] = c
            corr[j, i] = c
    return np.outer(errs, errs) * corr


def propagate_gaia_cov_2x2(row: pd.Series, dt_yr: float, pf_ra: float, pf_dec: float) -> np.ndarray:
    """Propagate Gaia DR4 5p covariance to 2x2 tangent-plane (xi, eta) covariance in mas^2 at epoch t."""
    C5 = gaia_5p_cov_matrix(row)
    # Linearized Jacobian J = d(xi, eta) / d(ra*, dec, plx, pmra, pmdec)
    J = np.array([
        [1.0, 0.0, pf_ra, dt_yr, 0.0],
        [0.0, 1.0, pf_dec, 0.0, dt_yr],
    ], dtype=float)
    return J @ C5 @ J.T


def extract_star_stamps_and_parametric(
    img: np.ndarray,
    xs0: np.ndarray,
    ys0: np.ndarray,
    gain: float = 1.6047,
    half: int = 12,
    search_rad: int = 15,
    x_margin: int = 40,
    y_margin: int = 20,
) -> List[Optional[Dict]]:
    """Locate each star, extract 25x25 stamp, and compute Moffat2D, EllGauss2D, and WinGauss centroids."""
    ny, nx = img.shape
    grid = np.arange(-half, half + 1)
    yy, xx = np.meshgrid(grid, grid, indexing="ij")
    rr0 = np.hypot(xx, yy)
    m_fit = rr0 <= 8.5
    xm, ym = xx[m_fit], yy[m_fit]

    out: List[Optional[Dict]] = []
    for x0, y0 in zip(xs0, ys0):
        ix0, iy0 = int(round(x0)), int(round(y0))
        if ix0 < x_margin or ix0 >= nx - x_margin or iy0 < y_margin or iy0 >= ny - y_margin:
            out.append(None)
            continue
        sy0, sy1 = max(y_margin, iy0 - search_rad), min(ny - y_margin, iy0 + search_rad + 1)
        sx0, sx1 = max(x_margin, ix0 - search_rad), min(nx - x_margin, ix0 + search_rad + 1)
        search = img[sy0:sy1, sx0:sx1]
        if search.size == 0 or not np.any(np.isfinite(search)):
            out.append(None)
            continue
        ry, rx = np.unravel_index(np.nanargmax(search), search.shape)
        ix, iy = sx0 + int(rx), sy0 + int(ry)
        if ix - half < 35 or ix + half >= nx - 35 or iy - half < 15 or iy + half >= ny - 15:
            out.append(None)
            continue
        stamp = img[iy - half : iy + half + 1, ix - half : ix + half + 1].copy()
        if not np.all(np.isfinite(stamp)):
            out.append(None)
            continue

        bg = float(np.median(stamp[rr0 >= 9.0]))
        bg_rms = float(1.4826 * np.median(np.abs(stamp[rr0 >= 9.0] - bg)))
        bg_rms = max(bg_rms, 1.0)
        sub = stamp - bg
        peak = float(stamp[half, half])
        flux = float(sub[rr0 <= 6.0].sum())
        snr = (peak - bg) / bg_rms
        if peak >= 55000.0 or flux <= 500.0:
            out.append(None)
            continue

        # 1. Iterative windowed Gaussian centroid (sigma = 1.5 pix)
        dx_w, dy_w = 0.0, 0.0
        for _ in range(10):
            w = np.exp(-0.5 * ((xx - dx_w) ** 2 + (yy - dy_w) ** 2) / 1.5 ** 2) * sub
            sw = float(w.sum())
            if sw <= 0:
                break
            dx_w = float((w * xx).sum() / sw)
            dy_w = float((w * yy).sum() / sw)

        zm = stamp[m_fit]
        sig_pix = np.sqrt(bg_rms ** 2 + np.maximum(zm - bg, 0.0) / gain)

        # 2. Weighted 2D elliptical Moffat
        x_mof = y_mof = err_mx = err_my = fwhm_m = ell_m = beta_m = np.nan
        dx_m = dy_m = np.nan
        try:
            def m2d(c, amp, xc, yc, ax, ay, th, beta, b0):
                x, y = c
                ct, st = np.cos(th), np.sin(th)
                xr = (x - xc) * ct + (y - yc) * st
                yr = -(x - xc) * st + (y - yc) * ct
                return b0 + amp * (1.0 + (xr / ax) ** 2 + (yr / ay) ** 2) ** (-beta)

            p0 = [max(peak - bg, 50.0), dx_w, dy_w, 1.8, 1.5, 0.2, 3.0, bg]
            bnds = ([0, -4, -4, 0.4, 0.4, -np.pi, 1.2, -1000], [1e6, 4, 4, 8, 8, np.pi, 15.0, 5000])
            popt, pcov = curve_fit(m2d, (xm, ym), zm, p0=p0, sigma=sig_pix, absolute_sigma=True, bounds=bnds, maxfev=8000)
            dx_m, dy_m = float(popt[1]), float(popt[2])
            x_mof, y_mof = ix + dx_m, iy + dy_m
            err_mx, err_my = float(np.sqrt(max(pcov[1, 1], 0.0))), float(np.sqrt(max(pcov[2, 2], 0.0)))
            ax, ay = float(popt[3]), float(popt[4])
            sf = 2.0 * math.sqrt(2.0 ** (1.0 / float(popt[6])) - 1.0)
            fwhm_m = sf * math.sqrt(ax * ay)
            ell_m = 1.0 - min(ax, ay) / max(ax, ay)
            beta_m = float(popt[6])
        except Exception:
            pass

        # 3. Weighted 2D elliptical Gaussian
        x_eg = y_eg = err_gx = err_gy = np.nan
        try:
            def g2d(c, amp, xc, yc, sx, sy, th, b0):
                x, y = c
                ct, st = np.cos(th), np.sin(th)
                xr = (x - xc) * ct + (y - yc) * st
                yr = -(x - xc) * st + (y - yc) * ct
                return b0 + amp * np.exp(-0.5 * ((xr / sx) ** 2 + (yr / sy) ** 2))

            p0 = [max(peak - bg, 50.0), dx_w, dy_w, 1.2, 1.0, 0.2, bg]
            bnds = ([0, -4, -4, 0.4, 0.4, -np.pi, -1000], [1e6, 4, 4, 8, 8, np.pi, 5000])
            popt, pcov = curve_fit(g2d, (xm, ym), zm, p0=p0, sigma=sig_pix, absolute_sigma=True, bounds=bnds, maxfev=8000)
            x_eg, y_eg = ix + float(popt[1]), iy + float(popt[2])
            err_gx, err_gy = float(np.sqrt(max(pcov[1, 1], 0.0))), float(np.sqrt(max(pcov[2, 2], 0.0)))
        except Exception:
            pass

        out.append({
            "ix": ix, "iy": iy, "peak": peak, "bg": bg, "bg_rms": bg_rms, "flux": flux, "snr": snr,
            "x_win": ix + dx_w, "y_win": iy + dy_w,
            "x_mof": x_mof, "y_mof": y_mof, "dx_mof": dx_m, "dy_mof": dy_m,
            "err_mx": err_mx, "err_my": err_my, "fwhm_m": fwhm_m, "ell_m": ell_m, "beta_m": beta_m,
            "x_eg": x_eg, "y_eg": y_eg, "err_gx": err_gx, "err_gy": err_gy,
            "stamp_sub": sub,
        })
    return out


def build_empirical_psf_template(
    cen_stamps: np.ndarray,
    ref_x: np.ndarray,
    ref_y: np.ndarray,
    ref_flux: np.ndarray,
    target_x: float,
    target_y: float,
    exclude_idx: Optional[int] = None,
    half: int = 12,
    scale_pix: float = 1000.0,
) -> np.ndarray:
    """Build out-of-sample spatially weighted empirical PSF template (PROTOCOL Section 5.1)."""
    grid = np.arange(-half, half + 1)
    yy, xx = np.meshgrid(grid, grid, indexing="ij")
    rr = np.hypot(xx, yy)

    mask = np.ones(len(ref_x), dtype=bool)
    if exclude_idx is not None:
        mask[exclude_idx] = False
    a = cen_stamps[mask]
    m = np.median(a, axis=0)
    scatter = 1.4826 * np.median(np.abs(a - m), axis=0)
    clip_w = 2.8 * np.maximum(scatter, 5e-5)
    d = np.hypot(target_x - ref_x[mask], target_y - ref_y[mask])
    w = np.sqrt(np.maximum(ref_flux[mask], 1.0)) / (1.0 + (d / scale_pix) ** 2)
    tmpl = m + np.average(np.clip(a - m, -clip_w, clip_w), axis=0, weights=w)
    tmpl = np.where(rr <= 10.5, tmpl, 0.0)
    norm = float(tmpl[rr <= 6.0].sum())
    if norm > 0:
        tmpl /= norm
    return tmpl


def fit_empirical_psf_centroid(
    stamp_sub: np.ndarray,
    tmpl: np.ndarray,
    ix: int,
    iy: int,
    flux_init: float,
    dx_init: float,
    dy_init: float,
    bg_rms: float,
    gain: float = 1.6047,
    half: int = 12,
) -> Tuple[float, float, float, float, float, float]:
    """Fit (amp, dx, dy, bg) via weighted NLLS over r <= 7.5 pix. Returns (x, y, err_x, err_y, corr_xy, chi2_red)."""
    grid = np.arange(-half, half + 1)
    yy, xx = np.meshgrid(grid, grid, indexing="ij")
    m_fit = np.hypot(xx, yy) <= 7.5
    sig_p = np.sqrt(bg_rms ** 2 + np.maximum(stamp_sub, 0.0) / gain)

    def res_fn(p):
        amp, sdx, sdy, b0 = p
        mod = b0 + amp * nd_shift(tmpl, (sdy, sdx), order=3, mode="constant")
        return ((stamp_sub - mod) / sig_p)[m_fit]

    sol = least_squares(
        res_fn,
        x0=[flux_init, dx_init, dy_init, 0.0],
        bounds=([0.0, -3.5, -3.5, -500.0], [1e9, 3.5, 3.5, 500.0]),
        xtol=1e-10,
        ftol=1e-10,
    )
    J = sol.jac
    dof = max(len(sol.fun) - 4, 1)
    chi2_red = float(np.sum(sol.fun ** 2) / dof)
    cov = np.linalg.pinv(J.T @ J)  # absolute sigma covariance
    ex = float(np.sqrt(max(cov[1, 1], 0.0)))
    ey = float(np.sqrt(max(cov[2, 2], 0.0)))
    cxy = float(cov[1, 2] / max(ex * ey, 1e-12))
    return ix + float(sol.x[1]), iy + float(sol.x[2]), ex, ey, cxy, chi2_red


def build_plate_design(
    x_pix: np.ndarray,
    y_pix: np.ndarray,
    deg: int,
    bp_rp: Optional[np.ndarray] = None,
    amp_step: bool = False,
) -> np.ndarray:
    """Build plate transformation design matrix in normalized detector coords + optional color + amp step."""
    xn = (np.asarray(x_pix, dtype=float) - 1055.0) / 1000.0
    yn = (np.asarray(y_pix, dtype=float) - 1350.0) / 1000.0
    cols = [(xn ** i) * (yn ** j) for i in range(deg + 1) for j in range(deg + 1 - i)]
    if bp_rp is not None:
        cols.append(np.asarray(bp_rp, dtype=float) - 1.5)
    if amp_step:
        cols.append((np.asarray(x_pix, dtype=float) > 1056.0).astype(float))
    return np.column_stack(cols)


def fit_plate_model(
    X: np.ndarray,
    xi_true: np.ndarray,
    eta_true: np.ndarray,
    base_w: np.ndarray,
    huber: bool = True,
    huber_k: float = 2.5,
    n_iter: int = 12,
) -> Dict:
    """Fit 2D plate model (xi, eta) via Huber-IRLS (or pure WLS) and return parameters + sandwich covariance."""
    w = np.asarray(base_w, dtype=float).copy()
    iters = n_iter if huber else 1
    for _ in range(iters):
        sw = np.sqrt(w)
        Xw = X * sw[:, None]
        XtWX_inv = np.linalg.pinv(Xw.T @ Xw)
        b_xi = XtWX_inv @ (Xw.T @ (sw * xi_true))
        b_eta = XtWX_inv @ (Xw.T @ (sw * eta_true))
        r_xi = xi_true - X @ b_xi
        r_eta = eta_true - X @ b_eta
        if huber:
            r2d = np.hypot(r_xi, r_eta)
            scale = max(float(1.4826 * np.median(r2d)), 3.0)
            u_h = r2d / (huber_k * scale)
            hw = np.where(u_h <= 1.0, 1.0, 1.0 / u_h)
            w = np.asarray(base_w, dtype=float) * hw

    # Degrees-of-freedom adjusted HC1 sandwich covariance for (b_xi, b_eta) jointly!
    n, p = X.shape
    dof = max(n - p, 1)
    # Build joint 2p x 2p sandwich covariance so Cov(pred_xi, pred_eta) is exact!
    XtWX_inv = np.linalg.pinv((X * w[:, None]).T @ X)
    # Scores: s_i = w_i * r_i * x_i
    A = XtWX_inv @ (X * w[:, None]).T  # shape (p, n)
    scale_dof = n / dof
    cov_b_xixi = scale_dof * (A * (r_xi ** 2)[None, :]) @ A.T
    cov_b_ee = scale_dof * (A * (r_eta ** 2)[None, :]) @ A.T
    cov_b_xe = scale_dof * (A * (r_xi * r_eta)[None, :]) @ A.T

    return {
        "b_xi": b_xi,
        "b_eta": b_eta,
        "r_xi": r_xi,
        "r_eta": r_eta,
        "w_final": w,
        "cov_b_xixi": cov_b_xixi,
        "cov_b_ee": cov_b_ee,
        "cov_b_xe": cov_b_xe,
        "dof": dof,
    }


def predict_plate_with_cov(fit: Dict, x_row: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Predict (xi, eta) and its 2x2 plate-model covariance at design vector x_row."""
    pred = np.array([float(x_row @ fit["b_xi"]), float(x_row @ fit["b_eta"])], dtype=float)
    c11 = float(x_row @ fit["cov_b_xixi"] @ x_row)
    c22 = float(x_row @ fit["cov_b_ee"] @ x_row)
    c12 = float(x_row @ fit["cov_b_xe"] @ x_row)
    cov = np.array([[c11, c12], [c12, c22]], dtype=float)
    return pred, cov


def make_psd(M: np.ndarray, min_eig: float = 0.0) -> np.ndarray:
    """Symmetrize and project 2x2 matrix onto PSD cone with minimum eigenvalue min_eig."""
    S = 0.5 * (M + M.T)
    vals, vecs = np.linalg.eigh(S)
    vals = np.maximum(vals, min_eig)
    return vecs @ np.diag(vals) @ vecs.T


def calibrate_2d_floor(
    res_2d: np.ndarray,
    cov_form_list: List[np.ndarray],
    target_median_d2: float = 2.0 * math.log(2.0),
) -> Dict:
    """Calibrate 2x2 empirical systematic floor Sigma_floor strictly on LOO residuals.

    Uses Huber-weighted empirical covariance shape S_0 = PSD(S_emp - mean(Sigma_form)),
    scaled by scalar alpha > 0 so median Mahalanobis d^2 equals 2*ln(2) (exact chi2_2 median).
    """
    n = len(res_2d)
    # Robust Huber-weighted 2x2 sample covariance of residuals (centered at 0, since residuals are LOO obs - true)
    r2 = np.hypot(res_2d[:, 0], res_2d[:, 1])
    sc = max(float(1.4826 * np.median(r2)), 2.0)
    u_h = r2 / (2.5 * sc)
    wh = np.where(u_h <= 1.0, 1.0, 1.0 / u_h)
    S_emp = (res_2d.T * wh[None, :]) @ res_2d / np.sum(wh)
    C_form_mean = np.mean(np.stack(cov_form_list, axis=0), axis=0)
    S_excess = make_psd(S_emp - C_form_mean, min_eig=0.25)

    def med_d2(alpha: float) -> float:
        Sf = alpha * S_excess
        d2s = []
        for i in range(n):
            C = cov_form_list[i] + Sf
            d2s.append(float(res_2d[i] @ np.linalg.inv(C) @ res_2d[i]))
        return float(np.median(d2s))

    # Bisection on alpha in [0, 20]
    lo, hi = 0.0, 20.0
    if med_d2(0.0) <= target_median_d2:
        alpha = 0.0
    else:
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if med_d2(mid) > target_median_d2:
                lo = mid
            else:
                hi = mid
        alpha = 0.5 * (lo + hi)

    S_floor = alpha * S_excess
    d2s = np.array([float(res_2d[i] @ np.linalg.inv(cov_form_list[i] + S_floor) @ res_2d[i]) for i in range(n)])
    # Also compute bootstrap p84 inflation factor (2000 resamples) for conservative floor
    rng = np.random.default_rng(211904757)
    boot_scales = []
    for _ in range(2000):
        idx = rng.integers(0, n, size=n)
        m_b = float(np.median(d2s[idx]))
        boot_scales.append(m_b / target_median_d2)
    p84_scale = max(1.0, float(np.quantile(boot_scales, 0.84)))
    S_floor_cons = p84_scale * S_floor

    return {
        "S_emp": S_emp,
        "C_form_mean": C_form_mean,
        "S_floor": S_floor,
        "S_floor_cons": S_floor_cons,
        "alpha": alpha,
        "p84_boot_scale": p84_scale,
        "d2_values": d2s,
        "d2_median": float(np.median(d2s)),
        "d2_mean": float(np.mean(d2s)),
        "frac_gt_chi2_95": float(np.mean(d2s > 5.9914645)),
        "sigma_floor_xi_mas": float(math.sqrt(S_floor[0, 0])),
        "sigma_floor_eta_mas": float(math.sqrt(S_floor[1, 1])),
        "rho_floor": float(S_floor[0, 1] / max(math.sqrt(S_floor[0, 0] * S_floor[1, 1]), 1e-12)),
        "sigma_floor_cons_xi_mas": float(math.sqrt(S_floor_cons[0, 0])),
        "sigma_floor_cons_eta_mas": float(math.sqrt(S_floor_cons[1, 1])),
    }
