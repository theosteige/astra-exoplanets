#!/usr/bin/env python3
"""Core Keplerian geometry, grazing eclipse physics, proper Gaia RVS line-shape
templates, and exact full-covariance GLS Gram-matrix spectral likelihood engine
for EPIC 211904757 (strictly self-contained inside ./twin211/).
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import cholesky, solve_triangular
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import brentq

# Physical constants (SI / IAU 2015)
C_KMS = 299792.458
G_SI = 6.67430e-11
MSUN_KG = 1.98847e30
RSUN_M = 6.957e8
DAY_S = 86400.0

# Frozen K2 8-event ephemeris anchor (from shape211/exports/triceratops_metadata.json)
BJD_OFFSET = 2454833.0
T0_BKJD_REF = 2308.504583251346
P1_REF = 26.671524360371723
P_BIN_REF = 2.0 * P1_REF  # 53.343048720743446 d
T0_BJD_REF = BJD_OFFSET + T0_BKJD_REF  # 2457141.5045832513 BJD_TDB

WL_MIN_FIT = 847.2
WL_MAX_FIT = 868.8
CAII_VAC_NM = (850.036, 854.444, 866.452)

# Empirical two-component positive-definite Gaia RVS pixel correlation kernels
COV_PARAMS_NOM = dict(a_s=0.64, l_s=0.022, a_m=0.055, l_m=0.90)
COV_PARAMS_HICORR = dict(a_s=0.72, l_s=0.025, a_m=0.090, l_m=1.20)


# =============================================================================
# 1. Exact Keplerian Orbits & Geometric Eclipse Timing / Grazing Physics
# =============================================================================

def solve_kepler(M: np.ndarray, e: float) -> np.ndarray:
    """Solve Kepler's equation E - e*sin(E) = M to <1e-13 rad for e in [0, 0.99)."""
    M_arr = np.mod(np.asarray(M, dtype=np.float64), 2.0 * np.pi)
    if e < 1e-12:
        return M_arr
    # Good initial guess for high e (Danby / Halley)
    E = np.where(M_arr < np.pi, M_arr + 0.85 * e, M_arr - 0.85 * e)
    for _ in range(30):
        sE = np.sin(E)
        cE = np.cos(E)
        f = E - e * sE - M_arr
        fp = 1.0 - e * cE
        fpp = e * sE
        # Halley step
        dE = -f / (fp - 0.5 * f * fpp / fp)
        E += dE
        if np.max(np.abs(dE)) < 1e-13:
            break
    return E


def mean_anomaly_from_true(f: float | np.ndarray, e: float) -> float | np.ndarray:
    """Exact mean anomaly M(f, e) matching src/epic211_eclipse.py."""
    E = 2.0 * np.arctan2(
        np.sqrt(1.0 - e) * np.sin(0.5 * f),
        np.sqrt(1.0 + e) * np.cos(0.5 * f),
    )
    return E - e * np.sin(E)


def deltat_sec_days(e: float, omega_deg: float, p_bin: float = P_BIN_REF) -> float:
    """Exact geometric timing offset (days) of secondary eclipse relative to P_bin/2.

    Matches src/epic211_eclipse.py:deltat(p, e, arg):
      dt_sec = P_bin * [ ((M(3pi/2 - w) - M(pi/2 - w)) mod 2pi) / (2pi) - 0.5 ].
    """
    w = np.radians(omega_deg)
    M1 = mean_anomaly_from_true(0.5 * np.pi - w, e)
    M2 = mean_anomaly_from_true(1.5 * np.pi - w, e)
    return float(p_bin * (((M2 - M1) % (2.0 * np.pi)) / (2.0 * np.pi) - 0.5))


def solve_omega_for_deltat(
    e: float, target_dt_min: float, branch_deg: float = 90.0, p_bin: float = P_BIN_REF
) -> float | None:
    """Solve for exact omega_deg near branch_deg (90 or 270) giving deltat_sec = target_dt_min.

    Returns None if |target_dt_min| exceeds the maximum possible offset at eccentricity e.
    """
    if e < 1e-9:
        return branch_deg if abs(target_dt_min) < 1e-6 else None
    target_d = target_dt_min / 1440.0
    # Check maximum possible offset (at omega = 0 / 180)
    max_dt = abs(deltat_sec_days(e, 0.0, p_bin))
    if abs(target_d) > max_dt - 1e-9:
        return None
    # Monotonic on [branch_deg - 90, branch_deg + 90]
    lo = branch_deg - 89.9999
    hi = branch_deg + 89.9999
    flo = deltat_sec_days(e, lo, p_bin) - target_d
    fhi = deltat_sec_days(e, hi, p_bin) - target_d
    if flo * fhi > 0:
        return None
    w_sol = brentq(lambda w: deltat_sec_days(e, w, p_bin) - target_d, lo, hi, xtol=1e-11)
    return float(w_sol % 360.0)


def mdwarf_radius_rsun(m_msun: float) -> float:
    """Smooth empirical M-dwarf mass-radius relation anchored to physical/comparison.csv:
    0.3224 Msun -> 0.339 Rsun, 0.226 Msun -> 0.261 Rsun (Mann et al. 2015 scaling).
    """
    # Power-law interpolation between (0.226, 0.261) and (0.3224, 0.339)
    # slope = log(0.339/0.261)/log(0.3224/0.226) = 0.7364
    return float(0.339 * (m_msun / 0.3224) ** 0.7364)


def grazing_sin_i(
    m1_msun: float, m2_msun: float, e: float, omega_deg: float,
    b_ref: float = 1.95, p_bin: float = P_BIN_REF
) -> tuple[float, float, float]:
    """Compute conservative grazing sin(i), a/R1, and r_peri/R1.

    Uses the smaller of the two eclipse radii (most conservative = smallest sin i
    consistent with at least one grazing eclipse at b = b_ref).
    """
    a_m = (G_SI * (m1_msun + m2_msun) * MSUN_KG * (p_bin * DAY_S) ** 2 / (4.0 * np.pi**2)) ** (1.0 / 3.0)
    r1_m = mdwarf_radius_rsun(m1_msun) * RSUN_M
    a_over_r1 = a_m / r1_m
    r_peri_over_r1 = a_over_r1 * (1.0 - e)
    sin_w = np.sin(np.radians(omega_deg))
    # Impact parameter at conjunction: b = (a/R1)*cos(i)*(1-e^2)/(1 +/- e*sin(w))
    # For a grazing eclipse at b_ref, cos(i) = b_ref * (1 +/- e*sin(w)) / ((a/R1)*(1-e^2))
    # Conservative (larger cos i -> smaller sin i) uses the eclipse closer to periastron:
    fac = (1.0 + abs(e * sin_w)) / (1.0 - e**2)
    cos_i = min(0.95, b_ref * fac / a_over_r1)
    sin_i = float(np.sqrt(max(0.0, 1.0 - cos_i**2)))
    return sin_i, float(a_over_r1), float(r_peri_over_r1)


def kepler_component_velocities(
    t_bjd: np.ndarray,
    m1_msun: float,
    m2_msun: float,
    e: float,
    omega_deg: float,
    sign: int = +1,
    t0_bjd: float = T0_BJD_REF,
    p_bin: float = P_BIN_REF,
    anchor_midpoint: bool = True,
    b_ref: float = 1.95,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Exact Keplerian radial velocity offsets (v1 - gamma, v2 - gamma) in km/s.

    sign = +1: even K2 cycles (n=0,2,36,38,42) correspond to f = pi/2 - omega
               (negative RV slope of star 1 at T0, matching +K in rvs211 at e=0).
    sign = -1: even K2 cycles correspond to f = 3pi/2 - omega
               (positive RV slope of star 1 at T0, matching -K in rvs211 at e=0).
    When anchor_midpoint=True, shifts the even-cycle reference epoch by -(3/8)*dt_sec
    (the 5-even / 3-odd linear-ephemeris offset) when |dt_sec| < 0.25*P_bin.
    """
    sin_i, _, _ = grazing_sin_i(m1_msun, m2_msun, e, omega_deg, b_ref=b_ref, p_bin=p_bin)
    mtot = (m1_msun + m2_msun) * MSUN_KG
    k_pref = ((2.0 * np.pi * G_SI / (p_bin * DAY_S)) ** (1.0 / 3.0)) * sin_i / (mtot ** (2.0 / 3.0)) / 1000.0
    k1_circ = k_pref * (m2_msun * MSUN_KG)
    k2_circ = k_pref * (m1_msun * MSUN_KG)

    w = np.radians(omega_deg)
    dt_sec = deltat_sec_days(e, omega_deg, p_bin)
    # If sign == +1: f_even = pi/2 - w, secondary is at +dt_sec.
    # If sign == -1: f_even = 3pi/2 - w, secondary is at -dt_sec.
    f_even = (0.5 * np.pi - w) if sign == +1 else (1.5 * np.pi - w)
    t_even = t0_bjd
    if anchor_midpoint and abs(dt_sec) < 0.25 * p_bin:
        t_even = t0_bjd - (3.0 / 8.0) * (dt_sec if sign == +1 else -dt_sec)

    M_even = mean_anomaly_from_true(f_even, e)
    M = M_even + 2.0 * np.pi * (t_bjd - t_even) / p_bin
    E = solve_kepler(M, e)
    cos_f = (np.cos(E) - e) / (1.0 - e * np.cos(E))
    sin_f = (np.sqrt(1.0 - e**2) * np.sin(E)) / (1.0 - e * np.cos(E))
    cos_fw = cos_f * np.cos(w) - sin_f * np.sin(w)
    u = (cos_fw + e * np.cos(w)) / np.sqrt(1.0 - e**2)
    dv1 = k1_circ * u
    dv2 = -k2_circ * u
    return dv1, dv2, sin_i


def limb_darkened_grazing_depth(
    b: float, k_rad: float = 1.0, qL: float = 1.0, u1: float = 0.60, u2: float = 0.30, n_r: int = 200
) -> float:
    """Exact fractional eclipse depth for two spherical stars (radius 1 and k_rad)
    at center separation b, when star 2 (flux ratio qL/(1+qL)) occults star 1 (1/(1+qL)),
    with quadratic limb darkening (u1, u2). Purely geometric diagnostic.
    """
    if b >= 1.0 + k_rad:
        return 0.0
    r = np.linspace(0.5 / n_r, 1.0 - 0.5 / n_r, n_r)
    dr = 1.0 / n_r
    mu = np.sqrt(np.maximum(0.0, 1.0 - r**2))
    I_r = 1.0 - u1 * (1.0 - mu) - u2 * (1.0 - mu) ** 2
    total_flux = np.sum(2.0 * np.pi * r * I_r * dr)
    # Angle of circle of radius r overlapped by circle of radius k_rad at distance b
    # Completely inside occultor: r + b <= k_rad -> phi = pi
    # Completely outside: r + k_rad <= b or b + r <= k_rad (handled)
    cos_phi = np.clip((r**2 + b**2 - k_rad**2) / (2.0 * r * max(b, 1e-12)), -1.0, 1.0)
    phi = np.where(b + r <= k_rad, np.pi, np.where(np.abs(b - r) >= k_rad, 0.0, np.arccos(cos_phi)))
    blocked = np.sum(2.0 * phi * r * I_r * dr)
    return float((blocked / total_flux) * (1.0 / (1.0 + qL)))


def dual_grazing_feasibility(
    e: float,
    omega_deg: float,
    q: float = 1.0,
    qL: float = 1.0,
    depth_target_ppm: float = 1000.0,
    max_depth_ratio: float = 3.0,
    max_single_depth_ppm: float = 5000.0,
) -> dict:
    """Purely geometric check: does ANY inclination allow BOTH primary and secondary
    eclipses to occur as shallow grazing events matching the ~1000 ppm alternating sequence?

    At conjunctions, b_sec / b_pri = (1 + e*sin(w)) / (1 - e*sin(w)).
    """
    sin_w = np.sin(np.radians(omega_deg))
    b_ratio = (1.0 + e * sin_w) / (1.0 - e * sin_w)
    b_ratio_ge1 = max(b_ratio, 1.0 / b_ratio)
    k_rad = q ** 0.7364
    b_contact = 1.0 + k_rad

    # Scan b_apa (larger impact parameter) in [1.70, b_contact - 0.002]
    b_apa_grid = np.linspace(1.75, b_contact - 0.002, 120)
    best_pen = np.inf
    best_pair = (np.nan, np.nan, 0.0, 0.0)
    feasible = False
    for b_apa in b_apa_grid:
        b_peri = b_apa / b_ratio_ge1
        d_apa = limb_darkened_grazing_depth(b_apa, k_rad=k_rad, qL=qL) * 1e6
        d_peri = limb_darkened_grazing_depth(b_peri, k_rad=k_rad, qL=qL) * 1e6
        if d_apa < 200.0:
            continue
        rat = d_peri / max(d_apa, 1e-6)
        pen = abs(np.log(max(d_apa, 1.0) / depth_target_ppm)) + abs(np.log(max(d_peri, 1.0) / depth_target_ppm))
        if pen < best_pen:
            best_pen = pen
            best_pair = (float(b_apa), float(b_peri), float(d_apa), float(d_peri))
        if (rat <= max_depth_ratio) and (d_peri <= max_single_depth_ppm) and (d_apa >= 300.0):
            feasible = True

    return {
        "b_ratio_sec_over_pri": float(b_ratio),
        "b_ratio_apa_over_peri": float(b_ratio_ge1),
        "dual_graze_feasible": bool(feasible),
        "best_b_apa": best_pair[0],
        "best_b_peri": best_pair[1],
        "best_depth_apa_ppm": best_pair[2],
        "best_depth_peri_ppm": best_pair[3],
        "best_depth_ratio": float(best_pair[3] / max(best_pair[2], 1e-3)) if np.isfinite(best_pair[0]) else np.inf,
    }


def pseudo_sync_vsini_kms(e: float, m_msun: float, p_bin: float = P_BIN_REF) -> float:
    """Hut (1981) tidal pseudo-synchronous equatorial velocity (km/s)."""
    num = (1.0 - e**2) ** 1.5 * (1.0 + 3.0 * e**2 + 0.375 * e**4)
    den = 1.0 + 7.5 * e**2 + 5.625 * e**4 + 0.3125 * e**6
    p_ps = p_bin * (num / den)
    r_km = mdwarf_radius_rsun(m_msun) * RSUN_M / 1000.0
    return float(2.0 * np.pi * r_km / (p_ps * DAY_S))


# =============================================================================
# 2. Proper Line-Shape Template Construction
# =============================================================================

def rotation_kernel(vsini_kms: float, dv_kms: float, eps: float = 0.6) -> np.ndarray:
    """Gray (2005) limb-darkened rotational broadening kernel."""
    if vsini_kms <= 0.5:
        return np.array([1.0], dtype=np.float64)
    half_n = int(np.ceil(vsini_kms / dv_kms))
    v = np.arange(-half_n, half_n + 1, dtype=np.float64) * dv_kms
    x = v / vsini_kms
    m = np.abs(x) < 1.0
    k = np.zeros_like(v)
    c1 = 2.0 * (1.0 - eps) / (np.pi * vsini_kms * (1.0 - eps / 3.0))
    c2 = 0.5 * eps / (vsini_kms * (1.0 - eps / 3.0))
    k[m] = c1 * np.sqrt(1.0 - x[m] ** 2) + c2 * (1.0 - x[m] ** 2)
    return k / np.sum(k)


def build_rvs_template(
    wl_hi: np.ndarray,
    fl_m05: np.ndarray,
    fl_m00: np.ndarray,
    feh: float = -0.41,
    R_eff: float = 11500.0,
    vsini_kms: float = 0.0,
    pixel_bin_nm: float = 0.025,
    caii_scale: float = 1.0,
    cool_scale: float = 1.0,
    flatten: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
    """Build metallicity-specific, rotationally & LSF-convolved, pixel-bin-integrated
    Gaia RVS template on a 0.5 km/s log-wavelength grid (838–878 nm).

    caii_scale / cool_scale allow testing cooler-component (3310 K vs 3500 K) Ca II
    triplet vs neutral/TiO line-strength shifts without downloading new grids.
    """
    w00 = float(np.clip((feh + 0.5) / 0.5, 0.0, 1.0))
    fl_hi = (1.0 - w00) * fl_m05 + w00 * fl_m00

    dv = 0.5
    wg = np.exp(np.arange(np.log(838.0), np.log(878.0), dv / C_KMS))
    fg = np.interp(wg, wl_hi, fl_hi)

    # Normalize & flatten BEFORE optional Ca II / cool line-depth scaling
    in_r = (wg >= 846.0) & (wg <= 870.0)
    fg = fg / np.median(fg[in_r])
    if flatten:
        coef = np.polyfit(wg[in_r] - 858.0, fg[in_r], 1)
        fg = fg / np.polyval(coef, wg - 858.0)

    if caii_scale != 1.0 or cool_scale != 1.0:
        is_caii = (
            (np.abs(wg - CAII_VAC_NM[0]) <= 0.6)
            | (np.abs(wg - CAII_VAC_NM[1]) <= 0.6)
            | (np.abs(wg - CAII_VAC_NM[2]) <= 0.6)
        )
        sc_arr = np.where(is_caii, caii_scale, cool_scale)
        fg = 1.0 + sc_arr * (fg - 1.0)

    # 1. Rotational broadening
    if vsini_kms > 0.5:
        fg = np.convolve(fg, rotation_kernel(vsini_kms, dv, eps=0.6), mode="same")

    # 2. Gaussian Gaia RVS instrumental LSF
    sig_kms = (C_KMS / R_eff) / (2.0 * np.sqrt(2.0 * np.log(2.0)))
    fc = gaussian_filter1d(fg, sig_kms / dv, mode="nearest")

    # 3. Finite Gaia RVS 0.025 nm pixel-bin integration (exact fractional boxcar)
    if pixel_bin_nm > 0.0:
        pix_kms = C_KMS * (pixel_bin_nm / 858.0)
        half_w = 0.5 * pix_kms / dv
        idx = np.arange(-int(np.ceil(half_w)), int(np.ceil(half_w)) + 1)
        overlap = np.clip(np.minimum(idx + 0.5, half_w) - np.maximum(idx - 0.5, -half_w), 0.0, 1.0)
        overlap /= np.sum(overlap)
        fc = np.convolve(fc, overlap, mode="same")

    fc = fc / np.median(fc[in_r])
    if flatten:
        coef2 = np.polyfit(wg[in_r] - 858.0, fc[in_r], 1)
        fc = fc / np.polyval(coef2, wg - 858.0)
    return wg, fc


# =============================================================================
# 3. Data Loading & Full-Covariance Whitened Gram-Matrix GLS Engine
# =============================================================================

def load_rvs_dataset(root: Path) -> dict:
    """Load actual 24 Gaia DR4 epoch spectra, mean spectrum, and PHOENIX templates
    strictly from ./rvs211/.
    """
    rvs_dir = root / "rvs211"
    mean_d = json.loads((rvs_dir / "raw" / "bhumi_dr4_rvs_mean.json").read_text())
    ep_d = json.loads((rvs_dir / "raw" / "bhumi_dr4_rvs_epoch_spectra.json").read_text())
    src_d = json.loads((rvs_dir / "raw" / "bhumi_dr4_source.json").read_text())
    ep_csv = pd.read_csv(rvs_dir / "results" / "epoch_rvs_comparison.csv")
    npz = np.load(rvs_dir / "templates" / "phoenix_rvs_templates.npz")

    wl = np.array(mean_d["wavelength"], dtype=np.float64)
    mf = np.array([np.nan if x is None else x for x in mean_d["flux"]], dtype=np.float64)
    me = np.array([np.nan if x is None else x for x in mean_d["flux_error"]], dtype=np.float64)
    F = np.array([[np.nan if x is None else x for x in row] for row in ep_d["flux"]], dtype=np.float64)

    assert len(ep_csv) == 24 and F.shape[0] == 24
    # Verify exact transit_id alignment
    ep_ids = [str(e["transit_id"]) for e in ep_d["epochs"]]
    assert (ep_csv["transit_id"].astype(str).to_numpy() == np.array(ep_ids)).all()

    v0 = float(src_d["radial_velocity"])
    good_mf = np.isfinite(mf)
    mf_bary = np.interp(wl / (1.0 + v0 / C_KMS), wl[good_mf], mf[good_mf], left=np.nan, right=np.nan)

    masks = np.zeros_like(F, dtype=bool)
    sig_emp = np.zeros(24, dtype=np.float64)
    for i in range(24):
        m = np.isfinite(F[i]) & np.isfinite(mf_bary) & (wl >= WL_MIN_FIT) & (wl <= WL_MAX_FIT)
        res = F[i, m] - mf_bary[m]
        s_mad = 1.4826 * np.median(np.abs(res - np.median(res)))
        m2 = m & (np.abs(F[i] - mf_bary) < 4.5 * s_mad)
        masks[i] = m2
        res2 = F[i, m2] - mf_bary[m2]
        sig_emp[i] = float(np.std(res2, ddof=1))

    # Build visit groups (same-day pairs within < 1 day) and yearly groups
    t_bjd = ep_csv["bjd_tdb"].to_numpy(dtype=np.float64)
    visit_group = np.zeros(24, dtype=int)
    gid = 0
    for i in range(1, 24):
        if t_bjd[i] - t_bjd[i - 1] > 1.0:
            gid += 1
        visit_group[i] = gid
    # Yearly groups (calendar year approximate from BJD: 2456658.5 = 2014-01-01)
    year_approx = np.floor(2014.0 + (t_bjd - 2456658.5) / 365.25).astype(int)

    return {
        "wl": wl,
        "mf": mf,
        "me": me,
        "F": F,
        "mf_bary": mf_bary,
        "masks": masks,
        "sig_emp": sig_emp,
        "t_bjd": t_bjd,
        "ep_meta": ep_csv,
        "visit_group": visit_group,
        "year_group": year_approx,
        "v0_gaia": v0,
        "wl_hi": npz["wl_hires_nm"].copy(),
        "fl_3500_m05": npz["t3500_g50_m05_hires"].copy(),
        "fl_3500_m00": npz["t3500_g50_m00_hires"].copy(),
    }


def build_epoch_whitening(
    wl: np.ndarray,
    F: np.ndarray,
    masks: np.ndarray,
    sig_emp: np.ndarray,
    cov_mode: str = "nom",
    poly_deg: int = 1,
    g_diag_scale: float = 1.4551433197583936,
) -> dict:
    """Build per-epoch Cholesky factors L_i, continuum projectors Q_i, and whitened data yp_i.

    cov_mode:
      - 'nom': fitted two-component positive-definite empirical pixel covariance
      - 'hi_corr': conservative inflated-correlation pixel covariance
      - 'diag': diagonal covariance inflated by g_diag_scale (rvs211 traceability)
    """
    n_ep = len(F)
    chols = []
    Qs = []
    yp_list = []
    yy_arr = np.zeros(n_ep, dtype=np.float64)
    w_list = []

    for i in range(n_ep):
        w_i = wl[masks[i]]
        w_list.append(w_i)
        n_i = len(w_i)
        if cov_mode == "diag":
            L_i = np.diag(np.full(n_i, sig_emp[i] * np.sqrt(g_diag_scale), dtype=np.float64))
        else:
            p = COV_PARAMS_NOM if cov_mode == "nom" else COV_PARAMS_HICORR
            dlam = np.abs(w_i[:, None] - w_i[None, :])
            R = (
                (1.0 - p["a_s"] - p["a_m"]) * np.eye(n_i)
                + p["a_s"] * np.exp(-((dlam / p["l_s"]) ** 2))
                + p["a_m"] * np.exp(-dlam / p["l_m"])
            )
            L_i = cholesky((sig_emp[i] ** 2) * R, lower=True)
        chols.append(L_i)

        # Continuum polynomial basis on normalized wavelength x in [-1, 1]
        x = (w_i - 858.0) / 10.0
        B = np.column_stack([x**k for k in range(poly_deg + 1)])
        if cov_mode == "diag":
            inv_s = 1.0 / (sig_emp[i] * np.sqrt(g_diag_scale))
            Bw = B * inv_s
            yw = F[i, masks[i]] * inv_s
        else:
            Bw = solve_triangular(L_i, B, lower=True)
            yw = solve_triangular(L_i, F[i, masks[i]], lower=True)

        Q, _ = np.linalg.qr(Bw)
        yp = yw - Q @ (Q.T @ yw)
        Qs.append(Q)
        yp_list.append(yp)
        yy_arr[i] = float(np.dot(yp, yp))

    return {
        "cov_mode": cov_mode,
        "poly_deg": poly_deg,
        "g_diag_scale": g_diag_scale,
        "w_list": w_list,
        "chols": chols,
        "Qs": Qs,
        "yp_list": yp_list,
        "yy_arr": yy_arr,
    }


class GramGLSEngine:
    """Exact full-covariance GLS evaluator using precomputed per-epoch velocity Gram matrices.

    For any template T(wl), precomputes:
      - b[i, u]    = yp_i . dp_i(v_u)
      - G[i, u, w] = dp_i(v_u) . dp_i(v_w)
    allowing exact O(N_ep) evaluation of full-covariance GLS chi2 for ANY SB2 velocities
    (v1_i, v2_i), flux ratio qL, fixed or globally profiled line-depth contrast alpha,
    and optional per-epoch wavelength zero-point calibration jitter sigma_v_cal!
    """

    def __init__(
        self,
        whitening: dict,
        tw: np.ndarray,
        tf: np.ndarray,
        v_min: float = -240.0,
        v_max: float = 120.0,
        dv: float = 0.5,
        tw2: np.ndarray | None = None,
        tf2: np.ndarray | None = None,
    ):
        self.whitening = whitening
        self.v_grid = np.arange(v_min, v_max + 0.25 * dv, dv, dtype=np.float64)
        self.v_min = float(self.v_grid[0])
        self.dv = float(dv)
        self.nv = len(self.v_grid)
        self.n_ep = len(whitening["w_list"])
        self.yy = whitening["yy_arr"].copy()
        self.same_tpl = (tw2 is None) or (tf2 is None)

        self.b1 = np.empty((self.n_ep, self.nv), dtype=np.float64)
        self.G11 = np.empty((self.n_ep, self.nv, self.nv), dtype=np.float64)
        self.g11_diag = np.empty((self.n_ep, self.nv), dtype=np.float64)
        if not self.same_tpl:
            self.b2 = np.empty((self.n_ep, self.nv), dtype=np.float64)
            self.G22 = np.empty((self.n_ep, self.nv, self.nv), dtype=np.float64)
            self.g22_diag = np.empty((self.n_ep, self.nv), dtype=np.float64)
            self.G12 = np.empty((self.n_ep, self.nv, self.nv), dtype=np.float64)
        else:
            self.b2 = self.b1
            self.G22 = self.G11
            self.g22_diag = self.g11_diag
            self.G12 = self.G11

        cov_mode = whitening["cov_mode"]
        for i in range(self.n_ep):
            w_i = whitening["w_list"][i]
            L_i = whitening["chols"][i]
            Q_i = whitening["Qs"][i]
            yp_i = whitening["yp_list"][i]

            ws = w_i[None, :] / (1.0 + self.v_grid[:, None] / C_KMS)
            D1 = np.interp(ws, tw, tf) - 1.0  # (nv, n_i)
            if cov_mode == "diag":
                Dw1 = D1 / L_i[0, 0]
            else:
                Dw1 = solve_triangular(L_i, D1.T, lower=True).T
            Dp1 = Dw1 - (Dw1 @ Q_i) @ Q_i.T
            self.b1[i] = Dp1 @ yp_i
            self.G11[i] = Dp1 @ Dp1.T
            self.g11_diag[i] = np.diag(self.G11[i])

            if not self.same_tpl:
                D2 = np.interp(ws, tw2, tf2) - 1.0
                if cov_mode == "diag":
                    Dw2 = D2 / L_i[0, 0]
                else:
                    Dw2 = solve_triangular(L_i, D2.T, lower=True).T
                Dp2 = Dw2 - (Dw2 @ Q_i) @ Q_i.T
                self.b2[i] = Dp2 @ yp_i
                self.G22[i] = Dp2 @ Dp2.T
                self.g22_diag[i] = np.diag(self.G22[i])
                self.G12[i] = Dp1 @ Dp2.T

    def _interp_1d(self, arr: np.ndarray, idx_ep: np.ndarray, v: np.ndarray) -> np.ndarray:
        """Linear interpolation on (n_ep, nv) for batched velocities v shape (..., n_ep)."""
        f = np.clip((v - self.v_min) / self.dv, 0.0, self.nv - 1.000001)
        i0 = np.floor(f).astype(np.intp)
        t = f - i0
        return (1.0 - t) * arr[idx_ep, i0] + t * arr[idx_ep, i0 + 1]

    def _interp_2d(self, arr: np.ndarray, idx_ep: np.ndarray, v1: np.ndarray, v2: np.ndarray) -> np.ndarray:
        """Bilinear interpolation on (n_ep, nv, nv) for batched velocities (..., n_ep)."""
        f1 = np.clip((v1 - self.v_min) / self.dv, 0.0, self.nv - 1.000001)
        f2 = np.clip((v2 - self.v_min) / self.dv, 0.0, self.nv - 1.000001)
        i1 = np.floor(f1).astype(np.intp)
        i2 = np.floor(f2).astype(np.intp)
        t1 = f1 - i1
        t2 = f2 - i2
        c00 = arr[idx_ep, i1, i2]
        c01 = arr[idx_ep, i1, i2 + 1]
        c10 = arr[idx_ep, i1 + 1, i2]
        c11 = arr[idx_ep, i1 + 1, i2 + 1]
        return (
            (1.0 - t1) * (1.0 - t2) * c00
            + (1.0 - t1) * t2 * c01
            + t1 * (1.0 - t2) * c10
            + t1 * t2 * c11
        )

    def eval_batch_both(
        self,
        v1: np.ndarray,
        v2: np.ndarray,
        qL: float = 1.0,
        ep_idx: np.ndarray | None = None,
        alpha_bounds: tuple[float, float] = (0.65, 1.35),
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Fast single-pass GLS evaluation returning (chi2_freeA, chi2_fixA, alpha_hat).
        Uses 1D diagonal lookups for G11(v1,v1) and G22(v2,v2) and only one 2D lookup for G12(v1,v2).
        """
        if ep_idx is None:
            ep_idx = np.arange(self.n_ep, dtype=np.intp)
        else:
            ep_idx = np.asarray(ep_idx, dtype=np.intp)

        f1 = 1.0 / (1.0 + qL)
        f2 = qL / (1.0 + qL)
        idx_b = ep_idx[None, :]

        yd1 = self._interp_1d(self.b1, idx_b, v1)
        dd11 = self._interp_1d(self.g11_diag, idx_b, v1)
        if qL > 0.0:
            yd2 = self._interp_1d(self.b2, idx_b, v2)
            dd22 = self._interp_1d(self.g22_diag, idx_b, v2)
            dd12 = self._interp_2d(self.G12, idx_b, v1, v2)
            yd = f1 * yd1 + f2 * yd2
            dd = (f1**2) * dd11 + (f2**2) * dd22 + 2.0 * f1 * f2 * dd12
        else:
            yd = yd1
            dd = dd11

        yy_tot = float(np.sum(self.yy[ep_idx]))
        yd_tot = np.sum(yd, axis=1)
        dd_tot = np.sum(dd, axis=1)

        chi2_fix = yy_tot - 2.0 * yd_tot + dd_tot
        alpha = np.clip(yd_tot / np.maximum(dd_tot, 1e-12), alpha_bounds[0], alpha_bounds[1])
        chi2_free = yy_tot - 2.0 * alpha * yd_tot + (alpha**2) * dd_tot
        return chi2_free, chi2_fix, alpha

    def eval_batch(
        self,
        v1: np.ndarray,
        v2: np.ndarray,
        qL: float = 1.0,
        ep_idx: np.ndarray | None = None,
        free_alpha: bool = True,
        alpha_bounds: tuple[float, float] = (0.65, 1.35),
    ) -> tuple[np.ndarray, np.ndarray]:
        """Evaluate exact full-covariance GLS chi2 for a batch of velocity arrays."""
        c_free, c_fix, alpha = self.eval_batch_both(v1, v2, qL=qL, ep_idx=ep_idx, alpha_bounds=alpha_bounds)
        if free_alpha:
            return c_free, alpha
        return c_fix, np.ones_like(alpha)

    def eval_with_vcal_jitter(
        self,
        v1: np.ndarray,
        v2: np.ndarray,
        qL: float = 1.0,
        sigma_v_cal: float = 1.5,
        ep_idx: np.ndarray | None = None,
        alpha_fixed: float = 1.0,
    ) -> float:
        """Profile per-epoch wavelength zero-point calibration jitter dv_i ~ N(0, sigma_v_cal^2).

        Shifts both components of epoch i together by dv_i and minimizes
        sum_i [ chi2_i(v1_i + dv_i, v2_i + dv_i; alpha_fixed) + (dv_i / sigma_v_cal)^2 ].
        """
        if ep_idx is None:
            ep_idx = np.arange(self.n_ep, dtype=np.intp)
        else:
            ep_idx = np.asarray(ep_idx, dtype=np.intp)
        if sigma_v_cal <= 0.0:
            c, _ = self.eval_batch(v1[None, :], v2[None, :], qL=qL, ep_idx=ep_idx, free_alpha=False)
            return float(c[0])

        dvs = np.linspace(-3.5 * sigma_v_cal, 3.5 * sigma_v_cal, 29)
        pen = (dvs / sigma_v_cal) ** 2  # (29,)
        f1 = 1.0 / (1.0 + qL)
        f2 = qL / (1.0 + qL)
        tot = 0.0
        for k, ei in enumerate(ep_idx):
            e_arr = np.array([ei], dtype=np.intp)
            vv1 = (v1[k] + dvs)[:, None]
            vv2 = (v2[k] + dvs)[:, None]
            yd1 = self._interp_1d(self.b1, e_arr[None, :], vv1)[:, 0]
            if qL > 0.0:
                yd2 = self._interp_1d(self.b2, e_arr[None, :], vv2)[:, 0]
                yd = f1 * yd1 + f2 * yd2
                dd11 = self._interp_2d(self.G11, e_arr[None, :], vv1, vv1)[:, 0]
                dd22 = self._interp_2d(self.G22, e_arr[None, :], vv2, vv2)[:, 0]
                dd12 = self._interp_2d(self.G12, e_arr[None, :], vv1, vv2)[:, 0]
                dd = (f1**2) * dd11 + (f2**2) * dd22 + 2.0 * f1 * f2 * dd12
            else:
                yd = yd1
                dd = self._interp_2d(self.G11, e_arr[None, :], vv1, vv1)[:, 0]
            c_ep = self.yy[ei] - 2.0 * alpha_fixed * yd + (alpha_fixed**2) * dd + pen
            tot += float(np.min(c_ep))
        return tot
