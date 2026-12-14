#!/usr/bin/env python3
"""
Core astrometric propagation, parallax, tangent-plane projection, and
leave-one-out same-field reference frame utilities for ./wise211.

All coordinates are ICRS; Gaia DR4 reference epoch is J2017.5 TCB
(JD 2457936.125 = MJD 57935.625).
"""
import numpy as np
import pandas as pd
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
import astropy.units as u

MJD_J2017_5 = 57935.625  # J2017.5 TCB
DAYS_PER_JY = 365.25
MAS_PER_DEG = 3600000.0
RAD_PER_DEG = np.pi / 180.0


def earth_barycentric_au(mjd_array: np.ndarray) -> np.ndarray:
    """
    Return barycentric Earth position vector in AU (ICRS equatorial XYZ),
    shape (N, 3), using astropy's built-in ephemeris (accurate to ~20 km << 1e-4 AU,
    giving < 0.002 mas parallax error even at 100 mas parallax).
    Deduplicates MJDs rounded to 0.01 day for speed.
    """
    mjd = np.asarray(mjd_array, dtype=np.float64)
    # Round to 1e-3 day (~86 s; Earth moves ~2500 km = 1.7e-5 AU -> <0.0002 mas)
    key = np.round(mjd, 3)
    uniq, inv = np.unique(key, return_inverse=True)
    t = Time(uniq, format="mjd", scale="utc")
    pos = get_body_barycentric("earth", t)
    xyz_u = np.column_stack([
        pos.x.to_value(u.au),
        pos.y.to_value(u.au),
        pos.z.to_value(u.au),
    ])
    return xyz_u[inv]


def propagate_gaia_to_mjd(
    ra0_deg,
    dec0_deg,
    pmra_masyr,
    pmdec_masyr,
    parallax_mas,
    mjd,
    include_parallax: bool = True,
    ref_mjd: float = MJD_J2017_5,
):
    """
    Propagate Gaia DR4 ICRS position (ra0, dec0) at ref_mjd to target epoch(s) mjd,
    including linear proper motion in the local normal triad (p, q, r) and exact
    barycentric parallax from Earth (WISE is in LEO: <7000 km -> <0.0006 mas).

    Sign check:
      Apparent direction from observer at r_obs to star at R_* = d * u is:
        u_app = (R_* - r_obs) / |R_* - r_obs| ≈ u - r_obs_perp / d
      Therefore:
        delta_alpha* = -parallax_mas * (r_earth_au . p_hat)
        delta_dec    = -parallax_mas * (r_earth_au . q_hat)
    Returns (ra_pred_deg, dec_pred_deg, plx_ra_mas, plx_dec_mas).
    """
    ra0 = np.asarray(ra0_deg, dtype=np.float64)
    dec0 = np.asarray(dec0_deg, dtype=np.float64)
    pmra = np.asarray(pmra_masyr, dtype=np.float64)
    pmdec = np.asarray(pmdec_masyr, dtype=np.float64)
    plx = np.asarray(parallax_mas, dtype=np.float64)
    mjd_arr = np.asarray(mjd, dtype=np.float64)

    ra0, dec0, pmra, pmdec, plx, mjd_arr = np.broadcast_arrays(
        ra0, dec0, pmra, pmdec, plx, mjd_arr
    )

    dt_yr = (mjd_arr - ref_mjd) / DAYS_PER_JY

    a = ra0 * RAD_PER_DEG
    d = dec0 * RAD_PER_DEG
    sa, ca = np.sin(a), np.cos(a)
    sd, cd = np.sin(d), np.cos(d)

    # Normal triad at (ra0, dec0):
    # p_hat (East), q_hat (North), r_hat (radial)
    px, py, pz = -sa, ca, np.zeros_like(sa)
    qx, qy, qz = -sd * ca, -sd * sa, cd
    rx, ry, rz = cd * ca, cd * sa, sd

    if include_parallax:
        b = earth_barycentric_au(mjd_arr)
        plx_ra_mas = -plx * (b[:, 0] * px + b[:, 1] * py + b[:, 2] * pz)
        plx_dec_mas = -plx * (b[:, 0] * qx + b[:, 1] * qy + b[:, 2] * qz)
    else:
        plx_ra_mas = np.zeros_like(ra0)
        plx_dec_mas = np.zeros_like(dec0)

    # Total tangent-plane displacement in radians
    mas_to_rad = RAD_PER_DEG / MAS_PER_DEG
    xi_rad = (pmra * dt_yr + plx_ra_mas) * mas_to_rad
    eta_rad = (pmdec * dt_yr + plx_dec_mas) * mas_to_rad

    # Exact unit-vector propagation on the sphere
    ux = rx + xi_rad * px + eta_rad * qx
    uy = ry + xi_rad * py + eta_rad * qy
    uz = rz + xi_rad * pz + eta_rad * qz
    norm = np.sqrt(ux * ux + uy * uy + uz * uz)
    ux /= norm
    uy /= norm
    uz /= norm

    dec_pred = np.arcsin(np.clip(uz, -1.0, 1.0)) / RAD_PER_DEG
    ra_pred = (np.arctan2(uy, ux) / RAD_PER_DEG) % 360.0
    return ra_pred, dec_pred, plx_ra_mas, plx_dec_mas


def tangent_offset_mas(ra_obs_deg, dec_obs_deg, ra_ref_deg, dec_ref_deg):
    """
    Compute exact gnomonic tangent-plane offset (dra_star_mas, ddec_mas)
    of (ra_obs, dec_obs) minus (ra_ref, dec_ref) in milliarcseconds.
    """
    a = np.asarray(ra_obs_deg, dtype=np.float64) * RAD_PER_DEG
    d = np.asarray(dec_obs_deg, dtype=np.float64) * RAD_PER_DEG
    a0 = np.asarray(ra_ref_deg, dtype=np.float64) * RAD_PER_DEG
    d0 = np.asarray(dec_ref_deg, dtype=np.float64) * RAD_PER_DEG

    da = a - a0
    sd, cd = np.sin(d), np.cos(d)
    sd0, cd0 = np.sin(d0), np.cos(d0)
    cda = np.cos(da)
    sda = np.sin(da)

    denom = sd0 * sd + cd0 * cd * cda
    xi = (cd * sda) / denom
    eta = (cd0 * sd - sd0 * cd * cda) / denom
    rad_to_mas = MAS_PER_DEG / RAD_PER_DEG
    return xi * rad_to_mas, eta * rad_to_mas


def gaia_prop_error_mas(row, mjd):
    """Propagate Gaia DR4 formal position+PM+parallax uncertainty to mjd (mas)."""
    dt_yr = (np.asarray(mjd, dtype=np.float64) - float(row["ref_epoch"])) / DAYS_PER_JY
    s_ra0 = float(row["ra_error"])
    s_dec0 = float(row["dec_error"])
    s_pmra = float(row["pmra_error"])
    s_pmdec = float(row["pmdec_error"])
    c_ra_pm = float(row.get("ra_pmra_corr", 0.0) or 0.0)
    c_dec_pm = float(row.get("dec_pmdec_corr", 0.0) or 0.0)
    s_plx = float(row.get("parallax_error", 0.0) or 0.0)

    var_ra = s_ra0**2 + (dt_yr * s_pmra)**2 + 2.0 * dt_yr * c_ra_pm * s_ra0 * s_pmra + s_plx**2
    var_dec = s_dec0**2 + (dt_yr * s_pmdec)**2 + 2.0 * dt_yr * c_dec_pm * s_dec0 * s_pmdec + s_plx**2
    return np.sqrt(np.maximum(var_ra, 1e-12)), np.sqrt(np.maximum(var_dec, 1e-12))


def robust_sigma(x):
    """1.4826 * MAD robust scatter estimator."""
    x = np.asarray(x, dtype=np.float64)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return np.nan
    med = np.median(x)
    return 1.4826 * np.median(np.abs(x - med))


def wls_fit_and_loo(X, y, w):
    """
    Weighted least squares with exact analytic leave-one-out residuals and
    prediction variance (including leverage h_i).
    Returns: beta, y_hat, resid_in, resid_loo, h_diag, cov_beta
    """
    X = np.asarray(X, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    w = np.asarray(w, dtype=np.float64)
    n, p = X.shape
    XtW = X.T * w
    M = XtW @ X
    cov_beta = np.linalg.pinv(M)
    beta = cov_beta @ (XtW @ y)
    y_hat = X @ beta
    resid_in = y - y_hat
    # Hat matrix diagonal: h_i = w_i * x_i^T (X^T W X)^-1 x_i
    h_diag = w * np.einsum("ij,jk,ik->i", X, cov_beta, X)
    denom = np.maximum(1.0 - h_diag, 1e-6)
    resid_loo = resid_in / denom
    return beta, y_hat, resid_in, resid_loo, h_diag, cov_beta
