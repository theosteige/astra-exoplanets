#!/usr/bin/env python3
"""Reproducible stellar-parameter, Kopparapu (2014) Habitable Zone, TTV super-period,
and Gaia DR2/DR3/DR4 astrometric/dynamical consistency calculations for TIC 332477926 / TOI-1754.01."""
import json
import math

# Constants
G_SI = 6.67430e-11
M_SUN = 1.98847e30
M_JUP = 1.89813e27
R_SUN = 6.957e8
AU_M = 1.495978707e11
C_SI = 2.99792458e8
DAY_S = 86400.0
SIGMA_SB = 5.670374419e-8
L_SUN = 3.828e26
TEFF_SUN = 5772.0

# Kopparapu et al. (2014, ApJL 787, L29) Table 1 HZ flux coefficients (1 M_earth for RG)
# S_eff = S_eff_sun + a*T* + b*T*^2 + c*T*^3 + d*T*^4, T* = Teff - 5780 K
KOPPARAPU_2014 = {
    "Recent Venus (Optimistic Inner)":     (1.776,  2.136e-4,  2.533e-8, -1.332e-11, -3.097e-15),
    "Runaway GH 1Me (Conservative Inner)": (1.107,  1.332e-4,  1.580e-8, -8.308e-12, -1.931e-15),
    "Runaway GH 5Me (Super-Earth Inner)":  (1.188,  1.433e-4,  1.707e-8, -8.968e-12, -2.084e-15),
    "Maximum GH (Conservative Outer)":     (0.356,  6.171e-5,  1.698e-9, -3.198e-12, -5.575e-16),
    "Early Mars (Optimistic Outer)":       (0.320,  5.547e-5,  1.526e-9, -2.874e-12, -5.011e-16),
}


def seff_kopparapu(teff, coeffs):
    t = teff - 5780.0
    s0, a, b, c, d = coeffs
    return s0 + a * t + b * t**2 + c * t**3 + d * t**4


def lum_from_r_teff(r_sun, teff):
    return (r_sun ** 2) * ((teff / TEFF_SUN) ** 4)


def period_days(a_au, m_sun):
    return 365.2568983 * math.sqrt((a_au ** 3) / m_sun)


def a_from_period(p_days, m_sun):
    return ((p_days / 365.2568983) ** 2 * m_sun) ** (1.0 / 3.0)


def mann2015_radius(m_ks, feh=0.0):
    # Mann et al. (2015, ApJ 804, 64) Table 1 eq. (5): M_Ks -> R*/R_sun with [Fe/H]
    a, b, c, f = 1.9305, -0.3466, 0.01647, 0.04458
    return (a + b * m_ks + c * (m_ks ** 2)) * (1.0 + f * feh)


def mann2019_mass(m_ks, feh=0.0):
    # Mann et al. (2019, ApJ 871, 63) Table 6 eq. (5): M_Ks -> M*/M_sun (zp=7.5, n=5)
    zp = 7.5
    coeffs = [-0.642, -0.208, -8.43e-4, 7.87e-3, 1.42e-4, -2.13e-4]
    f_coeff = -0.0035
    x = m_ks - zp
    log10_m = sum(ci * (x ** i) for i, ci in enumerate(coeffs))
    return (10.0 ** log10_m) * (1.0 + f_coeff * feh)


def mann2015_bc_k(v_minus_j):
    # Mann et al. (2015) Table 3 BC_K from V-J (valid for 2.2 < V-J < 7.0)
    c = [0.689, 1.272, -0.217, 0.0135]
    return sum(ci * (v_minus_j ** i) for i, ci in enumerate(c))


def main():
    # Observed photometry & Gaia DR4 parallax
    plx_dr4 = 12.296357   # mas (raw DR4)
    plx_dr4_zp = plx_dr4 + 0.058356  # tentative_parallax_bias = -0.058356 mas -> plx_corr = plx - zp
    d_dr4 = 1000.0 / plx_dr4
    d_dr4_zp = 1000.0 / plx_dr4_zp

    ks = 9.657
    jmag = 10.484
    hmag = 9.810
    vmag = 13.261
    g_dr4 = 12.7021
    bprp_dr4 = 1.9186

    m_ks_dr4 = ks - 5.0 * math.log10(d_dr4 / 10.0)
    m_ks_zp = ks - 5.0 * math.log10(d_dr4_zp / 10.0)
    m_g_dr4 = g_dr4 - 5.0 * math.log10(d_dr4 / 10.0)

    r_mann_0 = mann2015_radius(m_ks_dr4, 0.0)
    r_mann_p06 = mann2015_radius(m_ks_dr4, 0.055)
    m_mann_0 = mann2019_mass(m_ks_dr4, 0.0)
    m_mann_p06 = mann2019_mass(m_ks_dr4, 0.055)

    # Bolometric luminosity from M_Ks + BC_K(V-J) (V-J = 2.777)
    vj = vmag - jmag
    bc_k = mann2015_bc_k(vj)
    m_bol = m_ks_dr4 + bc_k
    l_bol_mann = 10.0 ** ((4.74 - m_bol) / 2.5)
    teff_sb_mann = TEFF_SUN * ((l_bol_mann / (r_mann_0 ** 2)) ** 0.25)

    print("=== EMPIRICAL MANN (2015/2019) WITH GAIA DR4 PARALLAX ===")
    print(f"d_DR4 (raw) = {d_dr4:.3f} pc, M_Ks = {m_ks_dr4:.4f}, M_G = {m_g_dr4:.4f}, BP-RP = {bprp_dr4:.4f}, V-J = {vj:.3f}")
    print(f"d_DR4 (ZP-corr) = {d_dr4_zp:.3f} pc, M_Ks = {m_ks_zp:.4f}")
    print(f"Mann+2015 R* ([Fe/H]=0.00): {r_mann_0:.4f} R_sun; ([Fe/H]=+0.055): {r_mann_p06:.4f} R_sun")
    print(f"Mann+2019 M* ([Fe/H]=0.00): {m_mann_0:.4f} M_sun; ([Fe/H]=+0.055): {m_mann_p06:.4f} M_sun")
    print(f"Mann+2015 BC_K(V-J={vj:.3f}) = {bc_k:.3f} -> M_bol = {m_bol:.3f}, L_bol = {l_bol_mann:.5f} L_sun -> Teff(SB) = {teff_sb_mann:.0f} K")

    # Stellar parameter scenarios for Kopparapu (2014) HZ
    scenarios = [
        ("Cifuentes+2025 (CARMENES IX)",         3800.0, 0.5908, 0.6191),
        ("Parc+2025 / HU23 (A&A 703 A8)",        3808.0, 0.5920, 0.5860),
        ("Gaia DR4 GSP-Spec raw (3802 K)+Mann",  3802.0, r_mann_0, m_mann_0),
        ("TIC v8.2 (ExoFOP/NEA)",                3849.0, 0.5933, 0.5826),
        ("TIC v8.2 -1sig Teff (3692 K)",         3692.0, 0.5757, 0.5623),
        ("Birky+2020 (APOGEE M-dwarf)+Mann",     3860.0, r_mann_0, m_mann_0),
        ("Turtelboom+2026 (IRTF/SpeX)+Mann",     3887.0, r_mann_0, m_mann_0),
        ("Gaia DR4 GSP-Spec cal (3923 K)+Mann",  3923.0, r_mann_p06, m_mann_p06),
        ("APOGEE DR17 (3986 K) + Mann R/M",      3985.6, r_mann_0, m_mann_0),
        ("TRES Oct2020 (4000 K) + Mann R/M",     4000.0, r_mann_0, m_mann_0),
        ("TIC v8.2 +1sig Teff (4006 K)",         4006.0, 0.6109, 0.6028),
        ("APOGEE DR16 (4028 K) + Mann R/M",      4028.0, r_mann_0, m_mann_0),
        ("Li+2024 100pc (4122 K) + Mann R/M",    4122.0, r_mann_0, m_mann_0),
        ("TRES Mean (4125 K) + Mann R/M",        4125.0, r_mann_0, m_mann_0),
        ("Gaia DR3 GSP-Phot (4162 K, A0=0.70!)", 4162.0, 0.6202, 0.620),
        ("Gaia DR4 GSP-Phot (4495 K, A0=1.48!)", 4495.0, 0.6352, 0.6619),
    ]

    p_in = 16.2143217
    p_3to1 = 3.0 * p_in
    print("\n=== KOPPARAPU (2014) HZ PERIODS (DAYS) & INSOLATION AT P=48.64 d (3:1) ===")
    hz_out = []
    for name, teff, rstar, mstar in scenarios:
        lum = lum_from_r_teff(rstar, teff)
        a_48 = a_from_period(p_3to1, mstar)
        s_48 = lum / (a_48 ** 2)
        a_16 = a_from_period(p_in, mstar)
        s_16 = lum / (a_16 ** 2)
        row = {"scenario": name, "teff": teff, "rstar": round(rstar, 4), "mstar": round(mstar, 4), "lum": round(lum, 5), "S_16d": round(s_16, 2), "S_48.6d": round(s_48, 3)}
        for hz_name, coeffs in KOPPARAPU_2014.items():
            seff = seff_kopparapu(teff, coeffs)
            a_hz = math.sqrt(lum / seff)
            p_hz = period_days(a_hz, mstar)
            row[hz_name] = {"Seff": round(seff, 3), "a_AU": round(a_hz, 4), "P_d": round(p_hz, 2)}
        hz_out.append(row)
        print(
            f"{name:38s} | L={lum:.4f} | P_RV={row['Recent Venus (Optimistic Inner)']['P_d']:6.2f}d | "
            f"P_RG1={row['Runaway GH 1Me (Conservative Inner)']['P_d']:6.2f}d | "
            f"P_MG={row['Maximum GH (Conservative Outer)']['P_d']:6.2f}d | "
            f"P_EM={row['Early Mars (Optimistic Outer)']['P_d']:6.2f}d | "
            f"S(48.64d)={s_48:.3f} S_e (RV={row['Recent Venus (Optimistic Inner)']['Seff']:.3f})"
        )

    # TTV super-period mapping for P_in = 16.21432 d, P_TTV = 1083 d (and 1100 d)
    print("\n=== TTV SUPER-PERIOD TO PERTURBER PERIOD MAPPING ===")
    for p_ttv in [1083.0, 1100.0]:
        print(f"P_TTV = {p_ttv:.1f} d:")
        for label, j, k in [("3:2 (first-order)", 3, 2), ("2:1 (first-order)", 2, 1), ("3:1 (second-order)", 3, 1), ("4:1 (third-order)", 4, 1)]:
            p_minus = j / (k / p_in + 1.0 / p_ttv)
            p_plus = j / (k / p_in - 1.0 / p_ttv)
            print(f"  Near {label}: exact={j*p_in/k:.3f} d | P_out = {p_minus:.3f} d (inner of MMR) or {p_plus:.3f} d (outer of MMR)")

    # Gaia giant claim (Kiefer et al. 2025: 5.8 MJup at 1.82 AU) astrometric, RV, and LTTE checks
    m_p_jup = 5.8
    a_giant = 1.82
    m_star = 0.5826
    p_giant_d = period_days(a_giant, m_star)
    q_mass = (m_p_jup * M_JUP) / (m_star * M_SUN)
    alpha0_mas = q_mass * a_giant * plx_dr4  # photocenter semi-major axis (mas)
    # RV semi-amplitude K (m/s) for circular edge-on orbit
    k_rv_ms = (2.0 * math.pi * G_SI / (p_giant_d * DAY_S)) ** (1.0 / 3.0) * (m_p_jup * M_JUP) / ((m_star * M_SUN) ** (2.0 / 3.0))
    # LTTE semi-amplitude (seconds and minutes) for edge-on circular orbit
    ltte_s = q_mass * (a_giant * AU_M / C_SI)
    print("\n=== GAIA GIANT CLAIM (5.8 MJup @ 1.82 AU) CONSISTENCY ===")
    print(f"P_giant (M*=0.5826 M_sun) = {p_giant_d:.1f} d ({p_giant_d/365.25:.2f} yr)")
    print(f"Mass ratio q = M_p/M_* = {q_mass:.5f}")
    print(f"Astrometric reflex semi-major axis alpha_0 = {alpha0_mas:.4f} mas (peak-to-peak {2*alpha0_mas:.4f} mas)")
    print(f"  vs Gaia DR4 astrometric_excess_noise = 0.0251 mas, RUWE = 1.0697, sigma5d_max = 0.0099 mas (66 mo = {66*30.4375/p_giant_d:.2f} orbits)")
    print(f"  vs Gaia DR3 astrometric_excess_noise = 0.1068 mas, RUWE = 1.2801 (34 mo = {34*30.4375/p_giant_d:.2f} orbits)")
    print(f"Predicted RV semi-amplitude K*sin(i) = {k_rv_ms:.1f} m/s (peak-to-peak {2*k_rv_ms:.1f} m/s)")
    print(f"Predicted LTTE TTV semi-amplitude = {ltte_s:.2f} s = {ltte_s/60.0:.4f} min (vs ~35-45 min O-C -> ~{40.0/(ltte_s/60.0):.0f}x too small)")

    # Save structured output
    out = {
        "empirical_mann": {
            "d_dr4_raw_pc": round(d_dr4, 4),
            "d_dr4_zp_pc": round(d_dr4_zp, 4),
            "M_Ks_dr4": round(m_ks_dr4, 4),
            "M_G_dr4": round(m_g_dr4, 4),
            "R_mann15_feh0": round(r_mann_0, 4),
            "R_mann15_feh_p055": round(r_mann_p06, 4),
            "M_mann19_feh0": round(m_mann_0, 4),
            "M_mann19_feh_p055": round(m_mann_p06, 4),
            "BC_K_VJ": round(bc_k, 4),
            "L_bol_mann": round(l_bol_mann, 5),
            "Teff_SB_mann": round(teff_sb_mann, 1),
        },
        "kopparapu_2014_scenarios": hz_out,
        "kiefer2025_giant_check": {
            "M_p_Mjup": m_p_jup,
            "a_AU": a_giant,
            "P_days": round(p_giant_d, 1),
            "alpha0_mas": round(alpha0_mas, 4),
            "K_rv_ms_sini": round(k_rv_ms, 1),
            "LTTE_min_sini": round(ltte_s / 60.0, 4),
        },
    }
    with open("./bib1754/receipts/08_stellar_hz_gaia_audit.json", "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
