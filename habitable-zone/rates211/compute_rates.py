#!/usr/bin/env python3
"""
Independent Adversarial Literature & Population Study:
Planet Rate Density Envelope for 0.060-0.100 Msun Bound Companions at P = 26.671524 d
Relative to 1-2 Rearth Planets on 0.28-0.36 Msun M Dwarfs.

Reproducible, self-contained calculation using only published peer-reviewed
occurrence summaries, survey sensitivities, and evolutionary/structural models.
No target photometry, spectra, velocities, posterior files, or private data used.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.stats import gamma as gamma_dist

# ---------------------------------------------------------------------------
# Physical constants (IAU 2015 / CODATA)
# ---------------------------------------------------------------------------
G_SI = 6.67430e-11          # m^3 kg^-1 s^-2
M_SUN = 1.98847e30          # kg
R_SUN = 6.957e8             # m
L_SUN = 3.828e26            # W
M_JUP = 1.89813e27          # kg
R_JUP = 7.1492e7            # m (equatorial; 6.9911e7 mean -> 10.973 R_earth)
R_JUP_MEAN = 6.9911e7       # m
M_EARTH = 5.9722e24         # kg
R_EARTH = 6.371e6           # m
AU_M = 1.495978707e11       # m
DAY_S = 86400.0             # s
SIGMA_SB = 5.670374419e-8   # W m^-2 K^-4
S_EARTH_CGS = 1.361e6       # erg s^-1 cm^-2 (1 solar constant)
S_INFL_CGS = 2.0e8          # erg s^-1 cm^-2 (Demory & Seager 2011 threshold)

R_SUN_IN_RE = R_SUN / R_EARTH          # 109.198
R_JUP_IN_RE = R_JUP / R_EARTH          # 11.221 (equatorial; mean = 10.973)
R_JUP_MEAN_IN_RE = R_JUP_MEAN / R_EARTH

P_ORB_D = 26.671524
P_ORB_S = P_ORB_D * DAY_S

RP_EDGES = [0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 16.0, 20.0]


# ---------------------------------------------------------------------------
# 1. TRICERATOPS default planet radius prior (Giacalone et al. 2021, AJ 161, 24)
# ---------------------------------------------------------------------------
def triceratops_rp_bin_stats(edges: list[float], m_star: float = 0.30) -> list[dict]:
    """
    Exact analytical bin probabilities and bin-averaged linear PDF for
    TRICERATOPS's broken power-law planet-radius prior (Giacalone et al. 2021).
    Identical for all M_s <= 0.45 Msun:
      [0.5, 3.0]: p ~ R^0.0
      [3.0, 6.0]: p ~ R^-7.0
      [6.0, 20.0]: p ~ R^-0.5
    For M_s > 0.45 Msun: exponents are (0.0, -4.0, -0.5).
    """
    r_min, r_b1, r_b2, r_max = 0.5, 3.0, 6.0, 20.0
    if m_star <= 0.45:
        p1, p2, p3 = 0.0, -7.0, -0.5
    else:
        p1, p2, p3 = 0.0, -4.0, -0.5

    a1 = (r_b1 ** p1) / (r_b1 ** p2)
    a2 = (r_b2 ** p2) / (r_b2 ** p3)

    def seg_int(lo: float, hi: float, coeff: float, exp: float) -> float:
        if hi <= lo:
            return 0.0
        return coeff * (hi ** (exp + 1.0) - lo ** (exp + 1.0)) / (exp + 1.0)

    def raw_int(lo: float, hi: float) -> float:
        val = 0.0
        val += seg_int(max(lo, r_min), min(hi, r_b1), 1.0, p1)
        val += seg_int(max(lo, r_b1), min(hi, r_b2), a1, p2)
        val += seg_int(max(lo, r_b2), min(hi, r_max), a1 * a2, p3)
        return val

    total = raw_int(r_min, r_max)
    ref_prob = raw_int(1.0, 2.0) / total
    ref_dens = ref_prob / (2.0 - 1.0)

    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        prob = raw_int(lo, hi) / total
        width = hi - lo
        dens = prob / width
        rows.append({
            "bin": f"[{lo:g}, {hi:g}]",
            "r_lo": lo,
            "r_hi": hi,
            "width_re": width,
            "prob": prob,
            "mean_pdf_per_re": dens,
            "density_ratio_vs_1_2": dens / ref_dens,
            "bin_ratio_vs_1_2": prob / ref_prob,
        })
    return rows


# ---------------------------------------------------------------------------
# 2. Evolutionary / Structural Physical Grid for 0.060-0.100 Msun Hosts
#    Benchmark values from BHAC15 (Baraffe et al. 2015, A&A 577, A42),
#    Sonora Bobcat (Marley et al. 2021, ApJ 920, 85), and
#    Chabrier et al. (2023, A&A 671, A119), solar metallicity.
# ---------------------------------------------------------------------------
# Dict[(M_sec_Msun, age_Gyr)] -> (R_sec_Rsun, Teff_K)
EVOL_BENCHMARKS: dict[tuple[float, float], tuple[float, float]] = {
    # 0.060 Msun (~63 M_J, massive brown dwarf below H-burning limit ~0.075 Msun)
    (0.060, 0.03): (0.245, 2860.0),
    (0.060, 0.10): (0.148, 2650.0),
    (0.060, 0.30): (0.112, 2320.0),
    (0.060, 0.50): (0.103, 2110.0),
    (0.060, 0.70): (0.098, 1950.0),
    (0.060, 1.00): (0.094, 1780.0),
    (0.060, 5.00): (0.083, 1180.0),
    (0.060, 10.0): (0.081, 980.0),
    # 0.070 Msun (~73 M_J, transitional BD right below H-burning limit)
    (0.070, 0.03): (0.268, 2930.0),
    (0.070, 0.10): (0.161, 2760.0),
    (0.070, 0.30): (0.118, 2500.0),
    (0.070, 0.50): (0.108, 2360.0),
    (0.070, 0.70): (0.102, 2240.0),
    (0.070, 1.00): (0.097, 2100.0),
    (0.070, 5.00): (0.086, 1550.0),
    (0.070, 10.0): (0.084, 1340.0),
    # 0.075 Msun (~78.5 M_J, hydrogen-burning limit; Chabrier et al. 2023)
    (0.075, 0.03): (0.278, 2960.0),
    (0.075, 0.10): (0.168, 2810.0),
    (0.075, 0.30): (0.123, 2580.0),
    (0.075, 0.50): (0.112, 2460.0),
    (0.075, 0.70): (0.106, 2380.0),
    (0.075, 1.00): (0.101, 2280.0),
    (0.075, 5.00): (0.091, 2000.0),
    (0.075, 10.0): (0.089, 1920.0),
    # 0.080 Msun (~84 M_J, lowest-mass stable main-sequence star, ~M8.5V-M9V)
    (0.080, 0.03): (0.290, 2990.0),
    (0.080, 0.10): (0.175, 2850.0),
    (0.080, 0.30): (0.128, 2650.0),
    (0.080, 0.50): (0.116, 2550.0),
    (0.080, 0.70): (0.111, 2490.0),
    (0.080, 1.00): (0.106, 2440.0),
    (0.080, 5.00): (0.100, 2350.0),
    (0.080, 10.0): (0.100, 2350.0),
    # 0.090 Msun (~M7.5V-M8V)
    (0.090, 0.03): (0.312, 3040.0),
    (0.090, 0.10): (0.190, 2910.0),
    (0.090, 0.30): (0.140, 2760.0),
    (0.090, 0.50): (0.126, 2690.0),
    (0.090, 0.70): (0.120, 2660.0),
    (0.090, 1.00): (0.115, 2640.0),
    (0.090, 5.00): (0.112, 2630.0),
    (0.090, 10.0): (0.112, 2630.0),
    # 0.100 Msun (~M6.5V-M7V)
    (0.100, 0.03): (0.335, 3090.0),
    (0.100, 0.10): (0.205, 2970.0),
    (0.100, 0.30): (0.152, 2850.0),
    (0.100, 0.50): (0.136, 2800.0),
    (0.100, 0.70): (0.129, 2790.0),
    (0.100, 1.00): (0.124, 2780.0),
    (0.100, 5.00): (0.122, 2780.0),
    (0.100, 10.0): (0.122, 2780.0),
}

# Upper envelope of uninflated H/He planet radius (0.5-10 M_J, coreless pure H/He
# hot-start cooling ceiling; Fortney et al. 2007, Thorngren et al. 2016, Marley et al. 2021)
UNINFLATED_PLANET_RMAX_RE: dict[float, float] = {
    0.03: 16.5,  # ~1.47 R_J (young contracting hot-start giant)
    0.10: 14.3,  # ~1.27 R_J
    0.30: 13.3,  # ~1.19 R_J
    0.50: 12.9,  # ~1.15 R_J
    0.70: 12.7,  # ~1.13 R_J
    1.00: 12.5,  # ~1.11 R_J (coreless pure H/He; realistic enriched giant ~11.2-12.0 R_e)
    5.00: 11.9,  # ~1.06 R_J
    10.0: 11.6,  # ~1.03 R_J
}


def eggleton_roche_lobe(q: float) -> float:
    """Eggleton (1983, ApJ 268, 368) effective Roche-lobe radius R_L / a."""
    q13 = q ** (1.0 / 3.0)
    q23 = q13 * q13
    return 0.49 * q23 / (0.6 * q23 + math.log(1.0 + q13))


def holman_wiegert_stype(mu_pert: float, e_bin: float) -> float:
    """
    Holman & Wiegert (1999, AJ 117, 621) critical S-type stability ratio a_c / a_bin.
    mu_pert = M_perturber / (M_host + M_perturber).
    Here host = secondary (0.06-0.10 Msun), perturber = primary (0.28-0.36 Msun).
    """
    return (
        0.464
        - 0.380 * mu_pert
        - 0.631 * e_bin
        + 0.586 * mu_pert * e_bin
        + 0.150 * (e_bin ** 2)
        - 0.198 * mu_pert * (e_bin ** 2)
    )


def compute_physical_grid() -> list[dict]:
    rows = []
    m_prim_ref = 0.32  # midpoint of 0.28-0.36 Msun
    for (m_sec, age_gyr), (r_sec_rsun, teff_k) in sorted(EVOL_BENCHMARKS.items()):
        r_sec_m = r_sec_rsun * R_SUN
        r_sec_re = r_sec_rsun * R_SUN_IN_RE
        l_sec_w = 4.0 * math.pi * (r_sec_m ** 2) * SIGMA_SB * (teff_k ** 4)
        l_sec_lsun = l_sec_w / L_SUN

        # Semi-major axis at P = 26.671524 d (neglecting M_p << M_sec, also note 1 M_J shift ~0.5%)
        a_m = (G_SI * (m_sec * M_SUN) * (P_ORB_S ** 2) / (4.0 * math.pi ** 2)) ** (1.0 / 3.0)
        a_au = a_m / AU_M
        a_over_rsec = a_m / r_sec_m

        # Bolometric irradiation at planet orbit
        flux_w_m2 = l_sec_w / (4.0 * math.pi * a_m ** 2)
        flux_cgs = flux_w_m2 * 1.0e3  # 1 W/m^2 = 1e3 erg s^-1 cm^-2
        flux_searth = flux_cgs / S_EARTH_CGS
        flux_over_infl = flux_cgs / S_INFL_CGS
        teq_k = teff_k * math.sqrt(r_sec_m / (2.0 * a_m))  # zero albedo, full redistribution

        # Fluid Roche limit for a Saturn-density (687 kg/m^3) and Jupiter-density (1326 kg/m^3) planet
        rho_sec = (m_sec * M_SUN) / ((4.0 / 3.0) * math.pi * r_sec_m ** 3)
        a_roche_jup_au = (2.44 * r_sec_m * (rho_sec / 1326.0) ** (1.0 / 3.0)) / AU_M
        a_roche_sat_au = (2.44 * r_sec_m * (rho_sec / 687.0) ** (1.0 / 3.0)) / AU_M
        a_roche_puff_au = (2.44 * r_sec_m * (rho_sec / 100.0) ** (1.0 / 3.0)) / AU_M

        # Eggleton Roche lobe radius for a 1 M_J planet at a_p
        q_1mj = M_JUP / (m_sec * M_SUN)
        r_roche_lobe_1mj_re = eggleton_roche_lobe(q_1mj) * a_m / R_EARTH

        # Holman & Wiegert (1999) minimum binary separation for S-type stability around secondary
        mu_pert = m_prim_ref / (m_prim_ref + m_sec)
        ac_over_abin_e0 = holman_wiegert_stype(mu_pert, 0.0)
        ac_over_abin_e04 = holman_wiegert_stype(mu_pert, 0.4)
        abin_min_e0_au = a_au / ac_over_abin_e0
        abin_min_e04_au = a_au / ac_over_abin_e04

        # Geometric transit probability (for R_p = 1 R_J, non-grazing vs grazing)
        p_geo_point = r_sec_m / a_m
        p_geo_1rj_grazing = (r_sec_m + R_JUP_MEAN) / a_m

        # Circular RV semi-amplitude for 1 M_J and 0.3 M_J at P = 26.67 d
        def rv_k_ms(m_p_kg: float) -> float:
            return (
                (2.0 * math.pi * G_SI / P_ORB_S) ** (1.0 / 3.0)
                * m_p_kg
                / ((m_sec * M_SUN + m_p_kg) ** (2.0 / 3.0))
            )

        k_1mj_ms = rv_k_ms(M_JUP)
        k_03mj_ms = rv_k_ms(0.3 * M_JUP)
        k_10me_ms = rv_k_ms(10.0 * M_EARTH)

        rp_max_re = UNINFLATED_PLANET_RMAX_RE[age_gyr]
        rows.append({
            "m_sec_msun": m_sec,
            "age_gyr": age_gyr,
            "r_sec_rsun": round(r_sec_rsun, 4),
            "r_sec_re": round(r_sec_re, 2),
            "teff_k": round(teff_k, 0),
            "l_sec_lsun": float(f"{l_sec_lsun:.3e}"),
            "a_p_au": round(a_au, 5),
            "a_over_rsec": round(a_over_rsec, 1),
            "flux_cgs": float(f"{flux_cgs:.3e}"),
            "flux_searth": float(f"{flux_searth:.4g}"),
            "flux_over_infl_thresh": float(f"{flux_over_infl:.3e}"),
            "teq_k": round(teq_k, 1),
            "a_roche_jup_au": round(a_roche_jup_au, 5),
            "a_roche_sat_au": round(a_roche_sat_au, 5),
            "a_roche_puff01_au": round(a_roche_puff_au, 5),
            "a_p_over_a_roche_sat": round(a_au / a_roche_sat_au, 1),
            "roche_lobe_1mj_re": round(r_roche_lobe_1mj_re, 1),
            "abin_min_e0_au": round(abin_min_e0_au, 3),
            "abin_min_e04_au": round(abin_min_e04_au, 3),
            "p_geo_point": round(p_geo_point, 5),
            "p_geo_1rj_grazing": round(p_geo_1rj_grazing, 5),
            "k_1mj_ms": round(k_1mj_ms, 1),
            "k_03mj_ms": round(k_03mj_ms, 1),
            "k_10me_ms": round(k_10me_ms, 2),
            "uninflated_rp_max_re": rp_max_re,
            "rp_16_20_exceeds_rsec": bool(16.0 > r_sec_re),
            "rp_16_20_exceeds_uninflated_max": bool(16.0 > rp_max_re),
        })
    return rows


# ---------------------------------------------------------------------------
# 3. Empirical Survey Constraints Catalog & Poisson Sensitivity Calculations
# ---------------------------------------------------------------------------
def poisson_upper_limit(k: int, n_eff: float, conf: float = 0.95) -> float:
    """Exact one-sided Garwood/Poisson upper limit on rate lambda = k / n_eff."""
    if n_eff <= 0:
        return float("inf")
    return float(gamma_dist.ppf(conf, a=k + 1) / n_eff)


def build_survey_constraints() -> list[dict]:
    """
    Published occurrence measurements & upper limits (summary tables only).
    All normalized to dN / dlnP where period width is known, noting exact
    validity domains and extrapolation flags.
    """
    # Compute K2 UCD effective sample size at P = 26.67 d for deep giant transits
    # Sestovic & Demory (2020): 702 UCDs; Sagear et al. (2020): 827 UCDs (overlapping K2 UCD catalog)
    # Typical K2 campaign baseline ~75 d -> 2.8 transits at P=26.67 d -> window completeness ~0.85 for >=2 transits
    # Geometric transit probability for R_sec ~ 0.105 Rsun, a ~ 0.075 AU, R_p ~ 1 R_J:
    # (0.105 Rsun + 0.10 Rsun) / 0.075 AU = 0.205 * 0.00465 / 0.075 = 0.0127 (grazing) or 0.0065 (central)
    p_geo_ucd_central = (0.105 * R_SUN) / (0.075 * AU_M)
    p_geo_ucd_grazing = (0.105 * R_SUN + R_JUP_MEAN) / (0.075 * AU_M)
    n_eff_k2_central = 702.0 * p_geo_ucd_central * 0.85
    n_eff_k2_grazing = 702.0 * p_geo_ucd_grazing * 0.85
    ul95_k2_27d_central = poisson_upper_limit(0, n_eff_k2_central, 0.95)
    ul95_k2_27d_grazing = poisson_upper_limit(0, n_eff_k2_grazing, 0.95)

    # Blake et al. (2010): 59 late-M/L dwarfs, ~200 m/s RV precision, baseline up to several yr.
    # For 1 M_J at P=26.7 d on 0.08 Msun, K ~ 366 m/s (peak-to-peak ~730 m/s), ~3-4 sigma per epoch;
    # for >=2 M_J, K ~ 730 m/s, high completeness (~0.6-0.85 depending on epoch count).
    # Conservative effective sample size N_eff ~ 30-45 for >=1-2 M_J at P < 30 d:
    ul95_blake_1to2mj_cons = poisson_upper_limit(0, 30.0, 0.95)   # 0.0999 (~10%)
    ul95_blake_2mj_nom = poisson_upper_limit(0, 45.0, 0.95)       # 0.0666 (~6.7%)

    return [
        # --- Baseline 0.28-0.36 Msun M-dwarf surveys ---
        {
            "study": "Dressing & Charbonneau (2015)",
            "doi": "10.1088/0004-637X/807/1/45",
            "method": "Transit (Kepler)",
            "role": "Baseline reference",
            "m_star_msun": "0.15-0.60 (med ~0.45)",
            "period_d": "0.5-50 (and HZ ~15-50)",
            "planet_bin": "1.0-2.0 R_earth",
            "reported_rate": "1.02+/-0.09 (P<50d); 0.28-0.45 (HZ)",
            "implied_dN_dlnP": "0.22 (0.5-50d avg) to 0.35 (HZ ~27d)",
            "direct_for_006_010_27d": "No (baseline primary)",
        },
        {
            "study": "Hardegree-Ullman et al. (2019)",
            "doi": "10.3847/1538-3881/ab21d2",
            "method": "Transit (Kepler)",
            "role": "Baseline reference (M3V-M5V)",
            "m_star_msun": "0.15-0.40 (M3V-M5V)",
            "period_d": "0.5-10",
            "planet_bin": "0.5-2.5 R_earth",
            "reported_rate": "M3V: 0.86+1.32/-0.68; M4V: 1.36+2.30/-1.02; comb: 1.19+0.70/-0.49",
            "implied_dN_dlnP": "~0.25-0.40 for 1-2 R_earth (extrapolated to 27d)",
            "direct_for_006_010_27d": "No (baseline primary; P<10d)",
        },
        {
            "study": "Hsu et al. (2020)",
            "doi": "10.1093/mnras/staa2391",
            "method": "Transit ABC (Kepler DR25)",
            "role": "Baseline reference",
            "m_star_msun": "0.15-0.60 (Kepler M)",
            "period_d": "16-32 (direct bin)",
            "planet_bin": "1.0-2.0 R_earth",
            "reported_rate": "~0.20-0.30 in [16,32] d",
            "implied_dN_dlnP": "~0.29-0.43 at P~24d",
            "direct_for_006_010_27d": "No (baseline primary)",
        },
        {
            "study": "Pinamonti et al. (2022)",
            "doi": "10.1051/0004-6361/202142828",
            "method": "RV (HADES/HARPS-N)",
            "role": "Baseline RV cross-check",
            "m_star_msun": "0.30-0.71 (M0-M3)",
            "period_d": "10-100",
            "planet_bin": "1-10 M_earth",
            "reported_rate": "0.85+0.05/-0.19",
            "implied_dN_dlnP": "0.37+0.02/-0.08",
            "direct_for_006_010_27d": "No (baseline primary)",
        },
        {
            "study": "Bonfils et al. (2013)",
            "doi": "10.1051/0004-6361/201014704",
            "method": "RV (HARPS)",
            "role": "Baseline & M-dwarf giants",
            "m_star_msun": "0.10-0.60 (mostly 0.25-0.55)",
            "period_d": "10-100",
            "planet_bin": "1-10 M_earth; 100-1000 M_earth",
            "reported_rate": "0.35+0.45/-0.11 (SE); 0.02+0.03/-0.01 (giants)",
            "implied_dN_dlnP": "0.15 (SE); 0.0087+0.013/-0.004 (giants)",
            "direct_for_006_010_27d": "No (higher M_*)",
        },
        {
            "study": "Sabotta et al. (2021) & Ribas et al. (2023)",
            "doi": "10.1051/0004-6361/202140968; 10.1051/0004-6361/202244879",
            "method": "RV (CARMENES, 71 / 238 M dwarfs)",
            "role": "M<0.34 vs >0.34 mass split",
            "m_star_msun": "0.09-0.65 (split at 0.34)",
            "period_d": "1-1000 (sub-bins 1-10, 10-100)",
            "planet_bin": "1-1000 M_earth; >10 M_earth",
            "reported_rate": "1.44+/-0.20 overall; sharp drop >10 M_earth for M<0.34; HJ <0.03",
            "implied_dN_dlnP": "~0.25-0.35 (SE); <0.01-0.02 (giants for M<0.34)",
            "direct_for_006_010_27d": "Partial (mostly >0.10 Msun)",
        },
        # --- Mid-to-Late M dwarf (0.088-0.30 Msun) adjacent anchors ---
        {
            "study": "Pass et al. (2023)",
            "doi": "10.3847/1538-3881/acd349",
            "method": "RV (TRES/CHIRON/MAROON-X, 200 stars)",
            "role": "Strongest giant-planet UL for 0.1-0.3 Msun",
            "m_star_msun": "0.10-0.30 (vol-complete <15 pc)",
            "period_d": "inside snow line (includes 27d) & beyond",
            "planet_bin": ">1 M_J; 0.3-0.8 M_J (beyond snow line)",
            "reported_rate": "0 detections; <1.5% (95% CL, >1 M_J to snow line); <4.4% (95% CL, 0.3-0.8 M_J)",
            "implied_dN_dlnP": "<0.0033-0.015 (>1 M_J); <0.019-0.044 (0.3-0.8 M_J)",
            "direct_for_006_010_27d": "Adjacent M_* (0.10-0.30), direct P=27d",
        },
        {
            "study": "Bryant et al. (2023)",
            "doi": "10.1093/mnras/stad626",
            "method": "Transit (TESS, 91,306 low-mass stars)",
            "role": "Transiting giant rate in 0.088-0.26 Msun",
            "m_star_msun": "0.088-0.26 (lowest bin); 0.26-0.42",
            "period_d": "P <= 10 (short-period TESS search)",
            "planet_bin": "0.6-2.0 R_J (6.7-22.4 R_earth)",
            "reported_rate": "0.137+/-0.097% (0.088-0.26 Msun); 0.108+/-0.083% (0.26-0.42)",
            "implied_dN_dlnP": "0.00060+/-0.00042 (avg over 1-10d; 95% UL ~0.0014/lnP; x2-5 for 27d)",
            "direct_for_006_010_27d": "Adjacent M_* (0.088-0.26), P<10d extrap",
        },
        {
            "study": "Gan et al. (2023)",
            "doi": "10.3847/1538-3881/ac9b12",
            "method": "Transit (TESS, early M dwarfs)",
            "role": "Hot Jupiter baseline for early M",
            "m_star_msun": "0.45-0.65 (early M)",
            "period_d": "0.8-10",
            "planet_bin": "7-20 R_earth",
            "reported_rate": "0.27+/-0.09%",
            "implied_dN_dlnP": "0.0011+/-0.0004 (P<10d)",
            "direct_for_006_010_27d": "No (higher M_* & P<10d)",
        },
        {
            "study": "Ment & Charbonneau (2023)",
            "doi": "10.3847/1538-3881/acd175",
            "method": "Transit (TESS, 363 mid-to-late M dwarfs)",
            "role": "Terrestrial vs sub-Neptune ratio in 0.1-0.3 Msun",
            "m_star_msun": "0.10-0.30 (med 0.17)",
            "period_d": "0.4-7",
            "planet_bin": ">0.5 R_earth (split at 1.5 R_earth)",
            "reported_rate": "0.61+0.24/-0.19 (>0.5 R_e); ~14:1 terrestrial-to-sub-Neptune ratio",
            "implied_dN_dlnP": "~0.21 (<1.5 R_e); ~0.015 (>1.5 R_e) at P<7d",
            "direct_for_006_010_27d": "Adjacent M_* (0.10-0.30), P<7d extrap",
        },
        # --- Direct UCD / Brown Dwarf (<=0.11 Msun) surveys ---
        {
            "study": "Sestovic & Demory (2020)",
            "doi": "10.1051/0004-6361/202037732",
            "method": "Transit (K2, 702 UCDs)",
            "role": "Direct UCD transit occurrence/UL",
            "m_star_msun": "<=0.11 (Teff < 3000 K)",
            "period_d": "1-20 (plus P=27d sensitivity check)",
            "planet_bin": "1-2, 2-4, 4-6 R_earth; >6 R_earth (implied)",
            "reported_rate": "1-2 R_e: <1.14; 2-4 R_e: 0.20+0.16/-0.11; 4-6 R_e: <0.29 (95% CL, 1-20d)",
            "implied_dN_dlnP": (
                f"4-6 R_e: <0.097/lnP (1-20d avg); direct 27d transit-only 95% UL = "
                f"{ul95_k2_27d_grazing:.2f} (grazing, N_eff={n_eff_k2_grazing:.1f}) to "
                f"{ul95_k2_27d_central:.2f} (central, N_eff={n_eff_k2_central:.1f})"
            ),
            "direct_for_006_010_27d": "Direct M_*, weak N_eff at P=27d",
        },
        {
            "study": "Sagear et al. (2020)",
            "doi": "10.3847/1538-3881/ab9224",
            "method": "Transit (K2, 827 UCDs)",
            "role": "Direct UCD transit null result",
            "m_star_msun": "<=0.11 (M6-L/T)",
            "period_d": "short-period (primarily <10-20d)",
            "planet_bin": "super-Earths to giants",
            "reported_rate": "0 detections; null-prob upper limits",
            "implied_dN_dlnP": "Consistent with Sestovic & Demory (2020); weak at P=27d",
            "direct_for_006_010_27d": "Direct M_*, weak N_eff at P=27d",
        },
        {
            "study": "Tamburo et al. (2022) [PINES]",
            "doi": "10.3847/1538-3881/ac9a52",
            "method": "Transit (PINES NIR + K2, L/T dwarfs)",
            "role": "Direct BD transit null result",
            "m_star_msun": "0.02-0.08 (L/T dwarfs)",
            "period_d": "1-26.3",
            "planet_bin": "0.5-10 R_earth",
            "reported_rate": "0 confirmed planets; strong UL at P<5d, weak at P~26d",
            "implied_dN_dlnP": "Uninformative at P=26.7d alone (low geometric prob)",
            "direct_for_006_010_27d": "Direct M_*, weak N_eff at P=27d",
        },
        {
            "study": "He, Triaud & Gillon (2017)",
            "doi": "10.1093/mnras/stw2391",
            "method": "Transit (Spitzer, 44 BDs)",
            "role": "Direct BD ultra-short-period UL",
            "m_star_msun": "0.02-0.08 (brown dwarfs)",
            "period_d": "<1.28",
            "planet_bin": "0.75-3.25 R_earth",
            "reported_rate": "<67% (0.75-3.25 R_e); <87% (0.75-1.25 R_e)",
            "implied_dN_dlnP": "Zero sensitivity at P=26.7d",
            "direct_for_006_010_27d": "Direct M_*, zero P=27d sensitivity",
        },
        {
            "study": "Dietrich et al. (2023) [EDEN]",
            "doi": "10.3847/1538-3881/acba0b",
            "method": "Transit (ground 1-2m, 22 late-M <15 pc)",
            "role": "Direct late-M transit UL",
            "m_star_msun": "0.08-0.20 (M7-M9)",
            "period_d": "short-period (<10d)",
            "planet_bin": "1-10 R_earth",
            "reported_rate": "0 new detections",
            "implied_dN_dlnP": "Negligible sensitivity at P=26.7d",
            "direct_for_006_010_27d": "Direct M_*, zero P=27d sensitivity",
        },
        {
            "study": "Blake et al. (2010)",
            "doi": "10.1088/0004-637X/723/1/684",
            "method": "RV (Keck/NIRSPEC, 59 late-M/L dwarfs)",
            "role": "Direct UCD/BD RV limit on >=1-2 M_J & tight binaries",
            "m_star_msun": "0.05-0.11 (M8-L6)",
            "period_d": "a < 1 AU (includes P=26.7d, a~0.075 AU)",
            "planet_bin": ">=1-2 M_J planets & tight BD/VLMS binaries",
            "reported_rate": "0 giant planets; tight binary rate 2.5+8.6/-1.6% (a<1 AU)",
            "implied_dN_dlnP": (
                f"Direct 95% UL <= {ul95_blake_2mj_nom:.3f} (N_eff=45) to "
                f"{ul95_blake_1to2mj_cons:.3f} (N_eff=30) for >=1-2 M_J at P<=30d; "
                f"tight BD-binary ~0.005-0.015/lnP"
            ),
            "direct_for_006_010_27d": "YES (direct M_* & direct P=27d for >=1-2 M_J)",
        },
        {
            "study": "Fontanive et al. (2018)",
            "doi": "10.1093/mnras/sty1682",
            "method": "Multiplicity synthesis (cool BDs)",
            "role": "Substellar binary separation peak & close-in tail",
            "m_star_msun": "<0.08 (L/T/Y dwarfs)",
            "period_d": "peak rho_0 = 2.9+0.8/-1.4 AU, sigma_log10=0.21",
            "planet_bin": "Substellar binaries (q > 0.2)",
            "reported_rate": "Binary fraction ~5-10% overall; strongly peaked near 3 AU",
            "implied_dN_dlnP": "Very small close-in tail at 0.075 AU (<0.005/lnP)",
            "direct_for_006_010_27d": "Direct M_* (binary channel, not planets)",
        },
        {
            "study": "Moe & Kratter (2021)",
            "doi": "10.1093/mnras/stab2328",
            "method": "Binary-planet synthesis",
            "role": "Close binary suppression factor S_bin(a_bin)",
            "m_star_msun": "FGK & M binaries",
            "period_d": "S-type close planets",
            "planet_bin": "All close planets",
            "reported_rate": "S_bin=0 (a_bin<=1 AU); 0.15+0.17/-0.12 (a_bin=10 AU); 1.0 (a_bin>=200 AU)",
            "implied_dN_dlnP": "Multiplicative factor S_bin in [0, 1] (1.0 in pessimistic bound)",
            "direct_for_006_010_27d": "Context-dependent (unknown a_bin)",
        },
    ]


# ---------------------------------------------------------------------------
# 4. Rate Density & Adversarial Envelope Synthesis across the 9 Rp Bins
# ---------------------------------------------------------------------------
def build_rate_envelope_table() -> tuple[list[dict], dict]:
    """
    Constructs quantitative rate-density envelopes (planets per star per R_earth
    per unit ln P, evaluated at P = 26.671524 d) for a 0.060-0.100 Msun bound
    companion across Rp bins [0.5, 1, 2, 3, 4, 6, 8, 12, 16, 20] R_earth,
    relative to the baseline 1-2 R_earth rate density on 0.28-0.36 Msun M dwarfs.

    Baseline reference rate density (planets per star per R_earth per ln P at P=26.7 d):
      - Nominal (central): lambda_ref_nom = 0.30 (68% range 0.20-0.45)
        Anchored to Dressing & Charbonneau (2015), Hardegree-Ullman et al. (2019),
        Hsu et al. (2020), Pinamonti et al. (2022), Ribas et al. (2023).
      - Conservative low-end denominator (used for deliberately pessimistic ratios):
        lambda_ref_low = 0.15 (matches lower ~2-sigma bound / Bonfils 2013 lower edge).
    """
    lambda_ref_nom = 0.30
    lambda_ref_lo = 0.15
    lambda_ref_hi = 0.45

    tric_rows = triceratops_rp_bin_stats(RP_EDGES, m_star=0.08)

    # Bin specifications:
    # Each entry specifies INTEGRATED bin rate Gamma_i = dN_i / dlnP (planets / star / ln P)
    # at P = 26.67 d, which is then divided by bin width Delta R_i to obtain mean linear
    # rate density lambda_bar_i = Gamma_i / Delta R_i [planets / star / R_earth / ln P].
    #
    # Four regimes reported for every bin:
    #   1. plausible_med (with plausible_lo, plausible_hi): physically informed field/intermediate
    #      age (t >= 0.5 Gyr) bound-companion planet estimate (includes moderate binary suppression
    #      S_bin ~ 0.4, disk-mass scaling, and uninflated radius physics).
    #   2. pess_tierB_planet: Deliberately pessimistic adversarial upper envelope (95%+ CL),
    #      planet-only, setting S_bin = 1.0 (zero binary suppression), allowing generous
    #      period-extrapolation factors from P<10d -> 27d and non-increasing mass scaling
    #      from 0.10-0.30 Msun -> 0.060-0.100 Msun, for age t >= 0.5 Gyr.
    #   3. pess_tierB_incl_bd_bin: Same as Tier B but ALSO adding the tight substellar/BD
    #      binary fragmentation channel (Blake et al. 2010; Fontanive et al. 2018) into
    #      the degenerate radius bins where 13-90 M_J companions sit at t >= 0.5 Gyr.
    #   4. direct_tierA_ul: Strictly direct-empirical 95% UL using ONLY M_* <= 0.11 Msun
    #      surveys (zero cross-mass extrapolation). None where unidentifiable/unconstrained.
    bin_specs = [
        {
            "r_lo": 0.5, "r_hi": 1.0,
            "regime": "Sub-Earth / terrestrial (TRAPPIST-1 analog)",
            "identifiability": "Weakly constrained (extrap. from P<7d & early/mid M)",
            "plausible_lo": 0.04, "plausible_med": 0.12, "plausible_hi": 0.30,
            "pess_tierB_planet": 0.60,
            "pess_tierB_bd_add": 0.0,
            "direct_tierA_ul": None,
            "direct_tierA_note": "Unconstrained directly (K2/PINES blind to <1 R_e at 27 d)",
            "basis": "Ment & Charbonneau (2023) terrestrial dominance; Burn et al. (2021); Miguel et al. (2020)",
        },
        {
            "r_lo": 1.0, "r_hi": 2.0,
            "regime": "Earth / super-Earth (1-1.5 R_e dominated)",
            "identifiability": "Weakly constrained (K2 UCD <1.14 over 1-20d; TESS P<7d)",
            "plausible_lo": 0.03, "plausible_med": 0.10, "plausible_hi": 0.25,
            "pess_tierB_planet": 0.45,
            "pess_tierB_bd_add": 0.0,
            "direct_tierA_ul": 0.38,
            "direct_tierA_note": "K2 1-20d avg <1.14/ln(20)=0.38 (P-extrap to 27d; direct 27d unconstrained)",
            "basis": "Sestovic & Demory (2020) <1.14 (1-20d); Ment & Charbonneau (2023) drop >1.5 R_e",
        },
        {
            "r_lo": 2.0, "r_hi": 3.0,
            "regime": "Mini-Neptune (sharply depleted on late M)",
            "identifiability": "Moderately constrained (1 K2 UCD detection at short P; TESS 14:1 drop)",
            "plausible_lo": 0.004, "plausible_med": 0.015, "plausible_hi": 0.045,
            "pess_tierB_planet": 0.12,
            "pess_tierB_bd_add": 0.0,
            "direct_tierA_ul": 0.17,
            "direct_tierA_note": "K2 1-20d 2-4 R_e 95% UL ~0.52/ln(20)=0.17 (P-extrap to 27d)",
            "basis": "Sestovic & Demory (2020) 0.20+0.16/-0.11 (2-4 R_e, 1-20d); Ment & Charbonneau (2023)",
        },
        {
            "r_lo": 3.0, "r_hi": 4.0,
            "regime": "Neptune (LHS 3154b analog if volatile-rich)",
            "identifiability": "Weakly constrained (combined with 2-4 R_e in K2; RV M<0.34 drop)",
            "plausible_lo": 0.0008, "plausible_med": 0.0035, "plausible_hi": 0.012,
            "pess_tierB_planet": 0.06,
            "pess_tierB_bd_add": 0.0,
            "direct_tierA_ul": 0.12,
            "direct_tierA_note": "K2 1-20d 2-4 R_e upper portion (P-extrap to 27d)",
            "basis": "Sabotta et al. (2021) >10 M_e paucity at M<0.34; Sestovic & Demory (2020)",
        },
        {
            "r_lo": 4.0, "r_hi": 6.0,
            "regime": "Sub-Saturn (15-80 M_e, least constrained by RV)",
            "identifiability": "Poorly constrained directly at 27d (K2 1-20d <0.29; Pass RV drops <0.3 M_J)",
            "plausible_lo": 0.0002, "plausible_med": 0.0010, "plausible_hi": 0.0040,
            "pess_tierB_planet": 0.050,
            "pess_tierB_bd_add": 0.0,
            "direct_tierA_ul": 0.097,
            "direct_tierA_note": "K2 1-20d <0.29/ln(20)=0.097 (P-extrap; direct 27d transit N_eff~3.5 -> ~0.85)",
            "basis": "Sestovic & Demory (2020) <0.29 (1-20d); Pass et al. (2023) <4.4% (0.3-0.8 M_J); Sabotta (2021)",
        },
        {
            "r_lo": 6.0, "r_hi": 8.0,
            "regime": "Large sub-Saturn / heavy-core Saturn (0.15-0.4 M_J)",
            "identifiability": "Weakly constrained directly; bounded via Pass (2023) & Bryant (2023)",
            "plausible_lo": 0.0001, "plausible_med": 0.0006, "plausible_hi": 0.0025,
            "pess_tierB_planet": 0.030,
            "pess_tierB_bd_add": 0.0,
            "direct_tierA_ul": None,
            "direct_tierA_note": "Unconstrained directly at 27d (Blake RV incomplete <0.5 M_J; K2 N_eff~3.5-7 -> >0.4)",
            "basis": "Pass et al. (2023) <4.4% (0.3-0.8 M_J); Bryant et al. (2023) 0.137%; Thorngren (2016)",
        },
        {
            "r_lo": 8.0, "r_hi": 12.0,
            "regime": "Cold/warm gas giant (0.3-13 M_J; degeneracy pile-up)",
            "identifiability": "Directly bounded by Blake (2010) RV (<=7-10%) & adjacent Pass (2023) (<1.5%)",
            "plausible_lo": 0.00005, "plausible_med": 0.00035, "plausible_hi": 0.0015,
            "pess_tierB_planet": 0.020,
            "pess_tierB_bd_add": 0.020,
            "direct_tierA_ul": 0.100,
            "direct_tierA_note": "Direct M_*<=0.11 & P<=30d RV 95% UL <=0.10 (Blake 2010, N_eff=30, >=1-2 M_J)",
            "basis": "Pass (2023) <1.5%; Bryant (2023) 0.137%; Blake (2010) 0 planets & 2.5% tight BD binaries",
        },
        {
            "r_lo": 12.0, "r_hi": 16.0,
            "regime": "Super-Jovian (>1.07 R_J; exceeds cold H/He ceiling above ~12.9 R_e at >=0.5 Gyr)",
            "identifiability": "Physically truncated at t>=0.5 Gyr (only 12.0-12.9 R_e coreless); age-dependent",
            "plausible_lo": 0.000002, "plausible_med": 0.00003, "plausible_hi": 0.00025,
            "pess_tierB_planet": 0.005,
            "pess_tierB_bd_add": 0.005,
            "direct_tierA_ul": 0.030,
            "direct_tierA_note": "Subset of Blake (2010) <=0.10 allowed in 12-13.5 R_e at t>=0.3 Gyr",
            "basis": "Demory & Seager (2011) S<<2e8; Fortney (2007)/Marley (2021) R_max<=12.9 R_e (t>=0.5 Gyr)",
        },
        {
            "r_lo": 16.0, "r_hi": 20.0,
            "regime": "Extreme radius (>1.43 R_J; >R_sec for t>=0.5 Gyr; UNPHYSICAL for unringed planets)",
            "identifiability": "Physically excluded for unringed planets at t>=0.1 Gyr (unidentifiable if ringed/<30 Myr)",
            "plausible_lo": 0.0, "plausible_med": 0.0, "plausible_hi": 1e-6,
            "pess_tierB_planet": 0.0,
            "pess_tierB_bd_add": 0.0,
            "direct_tierA_ul": None,
            "direct_tierA_note": "Physically forbidden for unringed planets at t>=0.1 Gyr (unidentifiable if ringed/<30 Myr)",
            "basis": "S/S_infl < 1e-3; R_p > R_sec (8.8-13.6 R_e) & R_p > R_max(H/He, >=0.1 Gyr)=14.3 R_e",
        },
    ]

    out_rows = []
    for spec, tric in zip(bin_specs, tric_rows):
        w = spec["r_hi"] - spec["r_lo"]

        # Convert integrated bin rates (per ln P) -> mean linear rate densities (per R_e per ln P)
        pl_lo_d = spec["plausible_lo"] / w
        pl_med_d = spec["plausible_med"] / w
        pl_hi_d = spec["plausible_hi"] / w

        pess_pl_bin = spec["pess_tierB_planet"]
        pess_pl_d = pess_pl_bin / w

        pess_tot_bin = spec["pess_tierB_planet"] + spec["pess_tierB_bd_add"]
        pess_tot_d = pess_tot_bin / w

        dir_bin = spec["direct_tierA_ul"]
        dir_d = (dir_bin / w) if dir_bin is not None else None

        # Ratios relative to baseline 1-2 R_earth on 0.28-0.36 Msun M dwarfs:
        #   Plausible ratio uses lambda_ref_nom = 0.30 (and propagates [0.20, 0.45] in bounds)
        #   Adversarial/pessimistic ratios use lambda_ref_low = 0.15 (maximizes ratio!)
        #   AND we also report ratio vs lambda_ref_nom = 0.30 for direct comparison.
        row = {
            "bin": f"[{spec['r_lo']:g}, {spec['r_hi']:g}]",
            "r_lo": spec["r_lo"],
            "r_hi": spec["r_hi"],
            "width_re": w,
            "regime": spec["regime"],
            "identifiability": spec["identifiability"],
            # TRICERATOPS baseline (M_* <= 0.45 Msun)
            "tric_dens_ratio": tric["density_ratio_vs_1_2"],
            "tric_bin_ratio": tric["bin_ratio_vs_1_2"],
            # Absolute rate density [planets / star / R_e / ln P] at P=26.67 d
            "plausible_dens_lo": pl_lo_d,
            "plausible_dens_med": pl_med_d,
            "plausible_dens_hi": pl_hi_d,
            "pess_tierB_planet_dens": pess_pl_d,
            "pess_tierB_with_bd_dens": pess_tot_d,
            "direct_tierA_ul_dens": dir_d,
            # Absolute bin-integrated rate [planets / star / ln P]
            "plausible_bin_med": spec["plausible_med"],
            "pess_tierB_planet_bin": pess_pl_bin,
            "pess_tierB_with_bd_bin": pess_tot_bin,
            "direct_tierA_ul_bin": dir_bin,
            # Rate-density ratios vs baseline 1-2 R_e on 0.28-0.36 Msun
            "plausible_dens_ratio_lo": pl_lo_d / lambda_ref_hi,
            "plausible_dens_ratio_med": pl_med_d / lambda_ref_nom,
            "plausible_dens_ratio_hi": pl_hi_d / lambda_ref_lo,
            "pess_tierB_planet_dens_ratio_vs_030": pess_pl_d / lambda_ref_nom,
            "pess_tierB_planet_dens_ratio_vs_015": pess_pl_d / lambda_ref_lo,
            "pess_tierB_with_bd_dens_ratio_vs_015": pess_tot_d / lambda_ref_lo,
            "direct_tierA_ul_dens_ratio_vs_015": (dir_d / lambda_ref_lo) if dir_d is not None else None,
            # Bin-integrated rate ratios vs baseline 1-2 R_e (width=1 R_e)
            "plausible_bin_ratio_med": spec["plausible_med"] / lambda_ref_nom,
            "pess_tierB_planet_bin_ratio_vs_015": pess_pl_bin / lambda_ref_lo,
            "pess_tierB_with_bd_bin_ratio_vs_015": pess_tot_bin / lambda_ref_lo,
            # Comparison: TRICERATOPS / Plausible median
            "tric_over_plausible_med": (
                (tric["density_ratio_vs_1_2"] / (pl_med_d / lambda_ref_nom))
                if pl_med_d > 0 else float("inf")
            ),
            "direct_tierA_note": spec["direct_tierA_note"],
            "basis": spec["basis"],
        }
        out_rows.append(row)

    # Aggregate summary blocks: sub-Saturns [4, 8] and Giants [8, 20] and Combined [4, 20]
    def agg(r_lo: float, r_hi: float) -> dict:
        sel = [r for r in out_rows if r["r_lo"] >= r_lo and r["r_hi"] <= r_hi]
        width = r_hi - r_lo
        tric_bin = sum(r["tric_bin_ratio"] for r in sel)
        pl_bin = sum(r["plausible_bin_med"] for r in sel)
        pess_pl_bin = sum(r["pess_tierB_planet_bin"] for r in sel)
        pess_bd_bin = sum(r["pess_tierB_with_bd_bin"] for r in sel)
        return {
            "range_re": f"[{r_lo:g}, {r_hi:g}]",
            "width_re": width,
            "tric_bin_ratio_vs_1_2": tric_bin,
            "tric_mean_dens_ratio_vs_1_2": tric_bin / width,
            "plausible_bin_rate_per_lnP": pl_bin,
            "plausible_bin_ratio_vs_030": pl_bin / lambda_ref_nom,
            "plausible_mean_dens_ratio_vs_030": (pl_bin / width) / lambda_ref_nom,
            "pess_tierB_planet_bin_rate_per_lnP": pess_pl_bin,
            "pess_tierB_planet_bin_ratio_vs_015": pess_pl_bin / lambda_ref_lo,
            "pess_tierB_planet_mean_dens_ratio_vs_015": (pess_pl_bin / width) / lambda_ref_lo,
            "pess_tierB_with_bd_bin_rate_per_lnP": pess_bd_bin,
            "pess_tierB_with_bd_bin_ratio_vs_015": pess_bd_bin / lambda_ref_lo,
            "tric_over_plausible_med": (tric_bin / (pl_bin / lambda_ref_nom)) if pl_bin > 0 else float("inf"),
        }

    summary = {
        "baseline_lambda_ref_nom_per_Re_per_lnP": lambda_ref_nom,
        "baseline_lambda_ref_range_per_Re_per_lnP": [lambda_ref_lo, lambda_ref_hi],
        "p_orb_days": P_ORB_D,
        "aggregates": {
            "sub_saturn_4_8": agg(4.0, 8.0),
            "giant_8_12": agg(8.0, 12.0),
            "super_jovian_12_20": agg(12.0, 20.0),
            "all_giant_6_20": agg(6.0, 20.0),
            "all_large_4_20": agg(4.0, 20.0),
        },
    }
    return out_rows, summary


# ---------------------------------------------------------------------------
# 5. Explicit Extrapolation Uncertainty Audit Table
# ---------------------------------------------------------------------------
def build_extrapolation_audit() -> list[dict]:
    return [
        {
            "axis": "1. Orbital period extrapolation (P < 10 d -> P = 26.67 d)",
            "direction_of_bias": "Warm giants (10-100 d) may be 1.5x-5x more frequent per lnP than hot Jupiters (<10 d); geometric transit prob drops ~3x and survey window completeness drops sharply.",
            "quantified_factor_range": "0.5x to 5.0x on giant dN/dlnP; 1.0x to 2.0x on sub-Neptunes",
            "key_references": "Bryant et al. (2023); Bonfils et al. (2013); Pass et al. (2023); Sestovic & Demory (2020)",
            "treatment_in_envelope": "Included explicit 5x upward margin when scaling Bryant (2023) P<10d rate; cross-checked directly against Pass (2023) & Blake (2010) RV surveys that cover P=26.7d directly.",
        },
        {
            "axis": "2. Host stellar mass extrapolation (0.10-0.45 Msun -> 0.060-0.100 Msun)",
            "direction_of_bias": "Core-accretion giant formation drops steeply with M_* (M_dust ~ M_*^(1.3-1.9); NGPPS predicts ~0 giants <0.3 Msun). Disk instability/fragmentation could introduce a flat or floor population.",
            "quantified_factor_range": "0.01x to 1.0x (plausible core accretion); up to 2.0x (adversarial floor for unknown fragmentation)",
            "key_references": "Pascucci et al. (2016); Burn et al. (2021); Miguel et al. (2020); Mercer & Stamatellos (2020); Pass et al. (2023)",
            "treatment_in_envelope": "Tier A uses zero cross-mass extrapolation (strictly <=0.11 Msun); Tier B assumes non-increasing occurrence below 0.10 Msun with 2x adversarial margin and tracks BD binary channel separately.",
        },
        {
            "axis": "3. Field single stars vs. bound unresolved multiples",
            "direction_of_bias": "Close binaries suppress S-type planets (S_bin=0 for a_bin<=1 AU; 0.15+0.17/-0.12 at 10 AU; ~1 at >=200 AU). Unresolved companion flux dilution shrinks apparent transit depth and biases transit-survey target lists.",
            "quantified_factor_range": "S_bin in [0.0, 1.0] (plausible ~0.15-0.60 if a_bin ~ 5-50 AU; 1.0 if wide unresolved >=100 AU)",
            "key_references": "Moe & Kratter (2021); Holman & Wiegert (1999); Winters et al. (2019)",
            "treatment_in_envelope": "Plausible model uses S_bin ~ 0.4; adversarial Tier A/B bounds set S_bin = 1.0 (zero binary suppression) because binary separation a_bin is unconstrained here.",
        },
        {
            "axis": "4. Converting RV minimum mass (M sin i) to planet radius (R_p)",
            "direction_of_bias": "Sub-Saturn regime (15-100 M_e) spans 4-10 R_e with huge composition/core-mass scatter; above ~0.4 M_J degeneracy flattens R(M) ~ M^(-0.04) so 0.4-70 M_J all pile into ~9-12.5 R_e at cold T_eq.",
            "quantified_factor_range": "Factor ~2x-3x bin-assignment uncertainty across [4,6], [6,8], [8,12] R_e; sin i median correction ~1.15x",
            "key_references": "Chen & Kipping (2017); Otegi et al. (2020); Thorngren et al. (2016); Fortney et al. (2007)",
            "treatment_in_envelope": "Kept [4,6] and [6,8] R_e Tier-B bounds wide (0.05 and 0.03/lnP) to absorb sub-Saturn M-R scatter; explicitly separated degenerate [8,12] R_e planetary vs BD-binary channels.",
        },
        {
            "axis": "5. White dwarf planet constraints (inapplicable proxy)",
            "direction_of_bias": "White dwarfs (e.g., van Sluijs & Van Eylen 2018: HJ <1.5% in K2) share degenerate ~1 R_e radii or giant-planet size ratios, but experienced RGB/AGB engulfment, mass loss, and dynamical scattering.",
            "quantified_factor_range": "N/A — physically non-transferable (excluded from envelope)",
            "key_references": "van Sluijs & Van Eylen (2018)",
            "treatment_in_envelope": "Explicitly excluded as a valid demographic proxy for primordial 0.060-0.100 Msun VLMS/BD companions; cited only to warn against false analogy.",
        },
        {
            "axis": "6. Unsupported / physically truncated radius ranges (R_p > 12.5-13.5 R_e)",
            "direction_of_bias": "At P=26.67 d on 0.06-0.10 Msun, S <= 10^6 erg/s/cm^2 << 2e8 inflation threshold; uninflated H/He planets cannot exceed ~12.9 R_e at t>=0.5 Gyr (or ~14.3 R_e at 0.1 Gyr), and R_p=16-20 R_e exceeds R_sec itself.",
            "quantified_factor_range": "0 for unringed planets at t>=0.1 Gyr in [16,20] R_e; unidentifiable if t<30 Myr or optically thick wide rings",
            "key_references": "Demory & Seager (2011); Fortney et al. (2007); Baraffe et al. (2015); Marley et al. (2021); Chabrier et al. (2023)",
            "treatment_in_envelope": "Truncated unringed t>=0.5 Gyr envelope above 13.5 R_e; flagged [16,20] R_e as physically unsupported unless youth (<30 Myr) or ringed systems are invoked.",
        },
    ]


# ---------------------------------------------------------------------------
# 6. Write outputs & provenance archive
# ---------------------------------------------------------------------------
def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    root = Path(__file__).resolve().parent
    out_dir = root / "outputs"
    prov_dir = root / "provenance"
    out_dir.mkdir(parents=True, exist_ok=True)
    prov_dir.mkdir(parents=True, exist_ok=True)

    tric_low = triceratops_rp_bin_stats(RP_EDGES, m_star=0.08)
    tric_high = triceratops_rp_bin_stats(RP_EDGES, m_star=0.60)
    phys_grid = compute_physical_grid()
    surveys = build_survey_constraints()
    rate_rows, summary = build_rate_envelope_table()
    extrap_audit = build_extrapolation_audit()

    write_csv(out_dir / "triceratops_prior_m_le_045.csv", tric_low)
    write_csv(out_dir / "triceratops_prior_m_gt_045.csv", tric_high)
    write_csv(out_dir / "physical_limits_grid.csv", phys_grid)
    write_csv(out_dir / "survey_constraints.csv", surveys)
    write_csv(out_dir / "rate_envelope_bins.csv", rate_rows)
    write_csv(out_dir / "extrapolation_uncertainties.csv", extrap_audit)

    with (out_dir / "rate_envelope_bins.json").open("w", encoding="utf-8") as f:
        json.dump({"summary": summary, "bins": rate_rows}, f, indent=2)

    with (out_dir / "summary_metrics.json").open("w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    # Print concise stdout verification table
    print("=== TRICERATOPS (M<=0.45) vs PLAUSIBLE vs ADVERSARIAL UPPER ENVELOPE ===")
    print(f"Reference baseline: 1-2 R_e on 0.28-0.36 Msun at P={P_ORB_D} d")
    print("  lambda_ref = 0.30 [0.15, 0.45] planets / star / R_e / ln P\n")
    hdr = (
        f"{'Bin (R_e)':<10} {'TRIC_dR':>9} {'Plaus_dR':>10} {'PessB_pl_dR':>12} "
        f"{'PessB+BD_dR':>12} {'DirA_UL_dR':>11} {'TRIC/Plaus':>11}"
    )
    print(hdr)
    print("-" * len(hdr))
    for r in rate_rows:
        dir_str = f"{r['direct_tierA_ul_dens_ratio_vs_015']:.4f}" if r["direct_tierA_ul_dens_ratio_vs_015"] is not None else "unconstr."
        tp_str = f"{r['tric_over_plausible_med']:.1f}x" if math.isfinite(r["tric_over_plausible_med"]) else "inf"
        print(
            f"{r['bin']:<10} {r['tric_dens_ratio']:>9.5f} {r['plausible_dens_ratio_med']:>10.5f} "
            f"{r['pess_tierB_planet_dens_ratio_vs_015']:>12.5f} "
            f"{r['pess_tierB_with_bd_dens_ratio_vs_015']:>12.5f} "
            f"{dir_str:>11} {tp_str:>11}"
        )

    print("\n=== AGGREGATE BIN-INTEGRATED RATIOS (vs 1-2 R_e reference) ===")
    for k, v in summary["aggregates"].items():
        tp = f"{v['tric_over_plausible_med']:.1f}x" if math.isfinite(v["tric_over_plausible_med"]) else "inf"
        print(
            f"{k:<20} {v['range_re']:<10} TRIC={v['tric_bin_ratio_vs_1_2']:.5f}  "
            f"Plaus={v['plausible_bin_ratio_vs_030']:.5f}  "
            f"PessB_pl(vs0.15)={v['pess_tierB_planet_bin_ratio_vs_015']:.5f}  "
            f"PessB+BD(vs0.15)={v['pess_tierB_with_bd_bin_ratio_vs_015']:.5f}  "
            f"TRIC/Plaus={tp}"
        )

    # Save runtime provenance metadata
    run_meta = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "python_version": sys.version.split()[0],
        "platform": platform.platform(),
        "numpy_version": np.__version__,
        "script": "compute_rates.py",
        "script_sha256": sha256_file(Path(__file__).resolve()),
        "p_orb_days": P_ORB_D,
        "rp_edges_re": RP_EDGES,
    }
    with (prov_dir / "run_metadata.json").open("w", encoding="utf-8") as f:
        json.dump(run_meta, f, indent=2)


if __name__ == "__main__":
    main()
