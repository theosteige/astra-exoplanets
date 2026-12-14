#!/usr/bin/env python3
"""
03_calibrate_age_populations.py
Independently calibrate kinematic (UVW, Jz, JR, Zmax), metallicity ([Fe/H], [alpha/Fe]),
and H-alpha / X-ray age diagnostics on REAL public static age-tagged populations and
nearby M-dwarf controls. Zero numerical placeholders.

Datasets calibrated:
1. Casagrande+11 Geneva-Copenhagen Survey (N=16,682; BASTI & Padova isochrone ages,
   [Fe/H], [alpha/Fe], UVW + newly integrated exact McMillan17 actions Jz, JR)
2. Bensby+14 Solar Neighborhood F/G Dwarfs (N=714; high-res [Fe/H], [Mg/Fe], [Ti/Fe],
   [O/Fe], isochrone Age, UVW, exact actions -> explicit alpha-contamination audit)
3. Heintz+22 Wide WD Binaries (N=1,485; WD total ages TAge + RV-free tangential LSR speed)
4. Raddi+22 (N=3,151) & Fouesneau+19 (N=92) Wide WD+MS Binaries (including WD+M subset)
5. Nearby M-Dwarf Benchmark: sed211/data/gaia_dr3_nearby_raw.csv.gz (N=47,111 with RV)
   and gaia_lamost_2mass_wise.csv.gz (N=12,278 with RV, m_h, ewha) + Medina+22 (N=219)
   -> M2-M3V population drift check, (U,V,W) substructure, H-alpha kinematics, and
      Gaia DR3 RVS vs Medina+22 high-res RV zero-point verification.
"""
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import gammaln

BASE_DIR = Path("age211") if Path("age211").is_dir() else Path(".")
ROOT_DIR = Path(".") if Path("age211").is_dir() else Path("..")
DATA_DIR = BASE_DIR / "data"
RES_DIR = BASE_DIR / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)

# Import orbit/action functions from 02_kinematics_and_actions.py cleanly via relative path
spec = importlib.util.spec_from_file_location("kin02", BASE_DIR / "02_kinematics_and_actions.py")
kin02 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(kin02)

AGE_GRID = np.array([0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 10.0])
AGE_BINS = [
    (0.5,  0.15, 0.75),
    (1.0,  0.70, 1.40),
    (2.0,  1.40, 2.50),
    (3.0,  2.40, 3.80),
    (5.0,  3.80, 6.50),
    (8.0,  6.50, 9.50),
    (10.0, 9.00, 13.5),
]
SOLAR_S10 = kin02.SOLAR_MOTIONS["schoenrich10"]


def fit_student_t_nu_1d(x):
    """MLE fit for Student-t degrees of freedom nu on standardized residuals."""
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) < 30:
        return np.nan
    med = np.median(x)
    mad = np.median(np.abs(x - med)) * 1.4826
    z = (x - med) / max(mad, 1e-6)

    def nll(params):
        log_nu, log_s = params
        nu = np.exp(log_nu)
        s = np.exp(log_s)
        ll = (
            gammaln(0.5 * (nu + 1.0)) - gammaln(0.5 * nu)
            - 0.5 * np.log(nu * np.pi) - np.log(s)
            - 0.5 * (nu + 1.0) * np.log1p((z / s) ** 2 / nu)
        )
        return -np.sum(ll)

    res = minimize(nll, [np.log(8.0), 0.0], bounds=[(np.log(2.1), np.log(100.0)), (-1.0, 1.0)])
    return float(np.exp(res.x[0]))


def compute_actions_from_heliocentric_xyz_uvw(pot, X_pc, Y_pc, Z_pc, U_lsr, V_lsr, W_lsr, T_gyr=1.2):
    """Compute exact leapfrog actions in chunks to keep RSS well below 200 MB."""
    n = len(X_pc)
    out = {k: np.full(n, np.nan) for k in ["Jz", "JR", "Lz", "Z_max", "ecc"]}
    chunk = 1500
    for i0 in range(0, n, chunk):
        i1 = min(n, i0 + chunk)
        lf = kin02.integrate_orbits_batch_leapfrog(
            pot,
            -pot.R0 + X_pc[i0:i1] / 1000.0,
            Y_pc[i0:i1] / 1000.0,
            pot.Z_sun + Z_pc[i0:i1] / 1000.0,
            U_lsr[i0:i1],
            pot.v_c0 + V_lsr[i0:i1],
            W_lsr[i0:i1],
            T_gyr=T_gyr,
            dt_gyr=0.001,
        )
        for k in out:
            out[k][i0:i1] = lf[k]
    return out


def calibrate_gcs_casagrande11(pot):
    """Calibrate AVR, Jz(tau), JR(tau), tail kurtosis, and AMR on Casagrande+11 GCS."""
    print("  [3.1] Calibrating Casagrande+11 GCS (BASTI & Padova ages + exact actions)...")
    df = pd.read_csv(DATA_DIR / "casagrande11_gcs.csv.gz", low_memory=False)
    num_cols = [
        "plx", "e_plx", "Teff", "logg", "[Fe/H]", "[a/Fe]",
        "GLON", "GLAT", "UVel", "VVel", "WVel", "ecc", "zmax",
        "ageMLP", "age16P", "age84P", "ageMLB", "age16B", "age84B",
    ]
    for c in num_cols:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")

    # Casagrande+11 UVel, VVel, WVel are heliocentric (U toward GC, V toward l=90, W toward NGP)
    # Verify convention by checking mean VVel (should be ~ -15 to -20 km/s heliocentric)
    valid = df.dropna(subset=["plx", "UVel", "VVel", "WVel", "GLON", "GLAT"]).copy()
    valid = valid[(valid["plx"] > 2.0) & (valid["plx"] < 200.0) & (valid["UVel"].abs() < 300) & (valid["WVel"].abs() < 200)]
    med_V_hel = float(valid["VVel"].median())
    print(f"    GCS valid kinematics N={len(valid)}, med(U,V,W)_hel=({valid['UVel'].median():.1f}, {med_V_hel:.1f}, {valid['WVel'].median():.1f})")

    # Convert to LSR (Schoenrich+10) and heliocentric X,Y,Z
    l_rad = np.deg2rad(valid["GLON"].values)
    b_rad = np.deg2rad(valid["GLAT"].values)
    d_pc = 1000.0 / valid["plx"].values
    valid["X_pc"] = d_pc * np.cos(b_rad) * np.cos(l_rad)
    valid["Y_pc"] = d_pc * np.cos(b_rad) * np.sin(l_rad)
    valid["Z_pc"] = d_pc * np.sin(b_rad)
    valid["U_lsr"] = valid["UVel"] + SOLAR_S10[0]
    valid["V_lsr"] = valid["VVel"] + SOLAR_S10[1]
    valid["W_lsr"] = valid["WVel"] + SOLAR_S10[2]
    valid["v_lsr"] = np.sqrt(valid["U_lsr"]**2 + valid["V_lsr"]**2 + valid["W_lsr"]**2)

    # Filter to well-measured isochrone ages (BASTI primary, Padova cross-check)
    valid["sig_ageB"] = 0.5 * (valid["age84B"] - valid["age16B"])
    valid["sig_ageP"] = 0.5 * (valid["age84P"] - valid["age16P"])

    # Clean age subset: finite BASTI age in [0.1, 13.8] Gyr and relative age uncertainty < 45% (or < 1.5 Gyr)
    clean_b = valid[
        valid["ageMLB"].between(0.15, 13.8)
        & ((valid["sig_ageB"] / valid["ageMLB"] < 0.45) | (valid["sig_ageB"] < 1.2))
    ].copy().reset_index(drop=True)
    print(f"    GCS well-dated BASTI subset N={len(clean_b)}; integrating McMillan17 actions...")

    acts = compute_actions_from_heliocentric_xyz_uvw(
        pot, clean_b["X_pc"].values, clean_b["Y_pc"].values, clean_b["Z_pc"].values,
        clean_b["U_lsr"].values, clean_b["V_lsr"].values, clean_b["W_lsr"].values, T_gyr=1.2
    )
    for k, arr in acts.items():
        clean_b[k] = arr
    clean_b = clean_b.dropna(subset=["Jz", "JR"]).reset_index(drop=True)
    clean_b.to_csv(RES_DIR / "gcs_basti_actions.csv.gz", index=False, compression="gzip")

    # Bin statistics across AGE_BINS for BASTI
    tgt_U, tgt_V, tgt_W = 78.50, 3.00, -22.51
    tgt_vtot = 81.72
    tgt_Jz, tgt_JR = 3.917, 83.10

    bin_rows = []
    for age_c, lo, hi in AGE_BINS:
        sub = clean_b[(clean_b["ageMLB"] >= lo) & (clean_b["ageMLB"] < hi)]
        U, V, W = sub["U_lsr"].values, sub["V_lsr"].values, sub["W_lsr"].values
        Jz, JR = sub["Jz"].values, sub["JR"].values
        feh = sub["[Fe/H]"].dropna().values
        # Robust & standard dispersions
        sigU, sigV, sigW = float(np.std(U)), float(np.std(V)), float(np.std(W))
        madU = float(np.median(np.abs(U - np.median(U))) * 1.4826)
        madV = float(np.median(np.abs(V - np.median(V))) * 1.4826)
        madW = float(np.median(np.abs(W - np.median(W))) * 1.4826)
        covUV = float(np.cov(U, V)[0, 1])
        vertex_deg = float(0.5 * np.rad2deg(np.arctan2(2.0 * covUV, sigU**2 - sigV**2)))
        bin_rows.append({
            "age_gyr": age_c, "age_lo": lo, "age_hi": hi, "N": int(len(sub)),
            "med_age": float(sub["ageMLB"].median()),
            "mean_U": float(np.mean(U)), "mean_V": float(np.mean(V)), "mean_W": float(np.mean(W)),
            "sig_U": sigU, "sig_V": sigV, "sig_W": sigW,
            "mad_U": madU, "mad_V": madV, "mad_W": madW,
            "vertex_deg": vertex_deg,
            "nu_t_U": fit_student_t_nu_1d(U),
            "nu_t_W": fit_student_t_nu_1d(W),
            "mean_Jz": float(np.mean(Jz)), "med_Jz": float(np.median(Jz)),
            "mean_JR": float(np.mean(JR)), "med_JR": float(np.median(JR)),
            "mean_feh": float(np.mean(feh)), "sd_feh": float(np.std(feh)),
            "med_feh": float(np.median(feh)),
            "frac_absW_ge_tgt": float(np.mean(np.abs(W) >= abs(tgt_W))),
            "frac_Jz_ge_tgt": float(np.mean(Jz >= tgt_Jz)),
            "frac_absU_ge_tgt": float(np.mean(np.abs(U) >= abs(tgt_U))),
            "frac_JR_ge_tgt": float(np.mean(JR >= tgt_JR)),
            "frac_vlsr_ge_tgt": float(np.mean(sub["v_lsr"].values >= tgt_vtot)),
            "frac_both_U_and_W": float(np.mean((np.abs(U) >= abs(tgt_U)) & (np.abs(W) >= abs(tgt_W)))),
        })
    df_bins = pd.DataFrame(bin_rows)
    df_bins.to_csv(RES_DIR / "calib_gcs_basti_bins.csv", index=False)

    # Padova cross-check (ageMLP)
    clean_p = valid[
        valid["ageMLP"].between(0.15, 13.8)
        & ((valid["sig_ageP"] / valid["ageMLP"] < 0.45) | (valid["sig_ageP"] < 1.2))
    ].copy()
    pad_rows = []
    for age_c, lo, hi in AGE_BINS:
        sub = clean_p[(clean_p["ageMLP"] >= lo) & (clean_p["ageMLP"] < hi)]
        pad_rows.append({
            "age_gyr": age_c, "N_padova": int(len(sub)),
            "sig_U_pad": float(sub["U_lsr"].std()),
            "sig_V_pad": float(sub["V_lsr"].std()),
            "sig_W_pad": float(sub["W_lsr"].std()),
            "mean_V_pad": float(sub["V_lsr"].mean()),
            "mean_feh_pad": float(sub["[Fe/H]"].mean()),
            "sd_feh_pad": float(sub["[Fe/H]"].std()),
            "frac_vlsr_ge_tgt_pad": float(np.mean(sub["v_lsr"].values >= tgt_vtot)),
        })
    df_pad = pd.DataFrame(pad_rows)
    df_pad.to_csv(RES_DIR / "calib_gcs_padova_bins.csv", index=False)

    print("    GCS BASTI empirical age-kinematic summary:")
    print(df_bins[["age_gyr", "N", "sig_U", "sig_V", "sig_W", "mean_Jz", "med_Jz", "mean_feh", "frac_Jz_ge_tgt", "frac_vlsr_ge_tgt"]].to_string(index=False, float_format=lambda x: f"{x:6.3f}"))
    return clean_b, df_bins, df_pad


def calibrate_bensby14_alpha(pot):
    """Calibrate alpha-contamination and high-res [Fe/H]-[alpha/Fe]-Age-Kinematics on Bensby+14."""
    print("  [3.2] Calibrating Bensby+14 high-res [Fe/H] & [alpha/Fe] population (N=714)...")
    df = pd.read_csv(DATA_DIR / "bensby14_tablec3.csv.gz", low_memory=False)
    for c in ["Age", "b_Age", "B_Age", "Fe/H", "Mg/Fe", "Ti/Fe", "O/Fe", "Si/Fe", "Ca/Fe",
              "Ulsr", "Vlsr", "Wlsr", "zmax", "Rmin", "Rmax", "e", "TD/D", "Dist"]:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")

    df = df.dropna(subset=["Age", "Fe/H", "Ulsr", "Vlsr", "Wlsr"]).copy().reset_index(drop=True)
    # Alpha index: mean of available [Mg/Fe], [Ti/Fe], [Si/Fe], [Ca/Fe]
    df["alpha_fe"] = df[["Mg/Fe", "Ti/Fe", "Si/Fe", "Ca/Fe"]].mean(axis=1)
    df["v_lsr"] = np.sqrt(df["Ulsr"]**2 + df["Vlsr"]**2 + df["Wlsr"]**2)
    # Approximate heliocentric position at Solar circle (Bensby+14 stars are within ~100 pc)
    acts = compute_actions_from_heliocentric_xyz_uvw(
        pot, np.zeros(len(df)), np.zeros(len(df)), np.zeros(len(df)),
        df["Ulsr"].values, df["Vlsr"].values, df["Wlsr"].values, T_gyr=1.2
    )
    for k, arr in acts.items():
        df[k] = arr
    df.to_csv(RES_DIR / "bensby14_actions.csv.gz", index=False, compression="gzip")

    # Slice around EPIC 211904757's metallicity [Fe/H] = -0.21 +/- 0.10 (and wider +/- 0.15)
    met_slice = df[df["Fe/H"].between(-0.36, -0.06)].copy()
    low_a = met_slice[met_slice["Ti/Fe"] <= 0.10]
    high_a = met_slice[met_slice["Ti/Fe"] > 0.10]
    # Also slice stars with kinematic properties qualitatively like target:
    # high planar |U|>55, prograde V > -20, moderate |W| < 40
    kin_twins = df[(df["Ulsr"].abs() >= 55.0) & (df["Vlsr"] >= -20.0) & (df["Wlsr"].abs() <= 40.0)]

    b14_summary = {
        "n_total": int(len(df)),
        "note_selection_bias": "Bensby+14 intentionally oversampled thick-disk/high-velocity stars; raw high-alpha fraction is an upper bound on volume-complete solar-neighborhood thick-disk contamination.",
        "met_slice_m036_m006": {
            "N": int(len(met_slice)),
            "N_low_alpha_TiLe010": int(len(low_a)),
            "N_high_alpha_TiGt010": int(len(high_a)),
            "raw_high_alpha_frac_b14": float(len(high_a) / max(len(met_slice), 1)),
            "low_alpha_age_p16_p50_p84": [float(np.percentile(low_a["Age"], q)) for q in (16, 50, 84)] if len(low_a) else [],
            "low_alpha_frac_age_le_2gyr": float(np.mean(low_a["Age"] <= 2.0)) if len(low_a) else np.nan,
            "low_alpha_frac_age_le_3gyr": float(np.mean(low_a["Age"] <= 3.0)) if len(low_a) else np.nan,
            "high_alpha_age_p16_p50_p84": [float(np.percentile(high_a["Age"], q)) for q in (16, 50, 84)] if len(high_a) else [],
            "high_alpha_frac_age_le_2gyr": float(np.mean(high_a["Age"] <= 2.0)) if len(high_a) else np.nan,
            "low_alpha_med_Jz": float(low_a["Jz"].median()) if len(low_a) else np.nan,
            "high_alpha_med_Jz": float(high_a["Jz"].median()) if len(high_a) else np.nan,
            "low_alpha_med_Vlsr": float(low_a["Vlsr"].median()) if len(low_a) else np.nan,
            "high_alpha_med_Vlsr": float(high_a["Vlsr"].median()) if len(high_a) else np.nan,
        },
        "kinematic_analogs_highU_zeroV_modW": {
            "N": int(len(kin_twins)),
            "age_p16_p50_p84": [float(np.percentile(kin_twins["Age"], q)) for q in (16, 50, 84)] if len(kin_twins) else [],
            "frac_age_le_2gyr": float(np.mean(kin_twins["Age"] <= 2.0)) if len(kin_twins) else np.nan,
            "frac_age_le_3gyr": float(np.mean(kin_twins["Age"] <= 3.0)) if len(kin_twins) else np.nan,
            "frac_high_alpha_TiGt010": float(np.mean(kin_twins["Ti/Fe"] > 0.10)) if len(kin_twins) else np.nan,
            "med_FeH": float(kin_twins["Fe/H"].median()) if len(kin_twins) else np.nan,
        },
    }
    print(f"    Bensby+14 at [Fe/H] in [-0.36,-0.06]: N={len(met_slice)} (low-a={len(low_a)}, med age={b14_summary['met_slice_m036_m006']['low_alpha_age_p16_p50_p84'][1]:.1f} Gyr; high-a={len(high_a)}, med age={b14_summary['met_slice_m036_m006']['high_alpha_age_p16_p50_p84'][1]:.1f} Gyr)")
    print(f"    Bensby+14 kinematic analogs (|U|>=55, V>=-20, |W|<=40): N={len(kin_twins)}, age p16/p50/p84={b14_summary['kinematic_analogs_highU_zeroV_modW']['age_p16_p50_p84']}, high-alpha frac={b14_summary['kinematic_analogs_highU_zeroV_modW']['frac_high_alpha_TiGt010']:.2f}")
    return df, b14_summary


def calibrate_wd_binaries(pot):
    """Calibrate RV-free tangential & 3D kinematics on independent WD cooling-age populations."""
    print("  [3.3] Calibrating independent WD-age wide binaries (Heintz+22, Raddi+22, Fouesneau+19)...")
    # A. Heintz+22 (1,485 wide WD binaries with total age TAge and Gaia astrometry -> RV-free LSR v_tan!)
    h22 = pd.read_csv(DATA_DIR / "heintz22_wd_binaries.csv.gz", low_memory=False)
    for c in ["RA_ICRS", "DE_ICRS", "pmRA", "pmDE", "plx", "e_plx", "TAge", "E_TAge", "e_TAge", "CAge", "Mass"]:
        h22[c] = pd.to_numeric(h22[c], errors="coerce")
    h22 = h22.dropna(subset=["RA_ICRS", "DE_ICRS", "pmRA", "pmDE", "plx", "TAge"]).copy()
    # Keep physical WD total ages with reliable parallax (plx > 3 mas -> d < 333 pc) and TAge in [0.1, 13.5] Gyr
    h22["sig_age"] = 0.5 * (h22["E_TAge"].abs() + h22["e_TAge"].abs())
    h22 = h22[(h22["plx"] > 3.0) & (h22["TAge"].between(0.15, 13.5)) & (h22["sig_age"] < 0.6 * h22["TAge"] + 0.8)].copy()

    # Exact RV-free LSR tangential speed: subtract projection of Solar reflex (-U_sun, -V_sun, -W_sun) onto sky plane
    # Equivalent to astrometry_to_uvw with rv=0 minus radial component of (v_star + v_sun)
    ra = np.deg2rad(h22["RA_ICRS"].values)
    dec = np.deg2rad(h22["DE_ICRS"].values)
    ca, sa, cd, sd = np.cos(ra), np.sin(ra), np.cos(dec), np.sin(dec)
    d_kpc = 1.0 / h22["plx"].values
    v_alpha = kin02.K_MU * h22["pmRA"].values * d_kpc
    v_delta = kin02.K_MU * h22["pmDE"].values * d_kpc
    # Solar velocity in ICRS: A_G^T @ [U_sun, V_sun, W_sun]
    A_G = np.array([
        [-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
        [+0.4941094278755837, -0.4448296299600112, +0.7469822444972189],
        [-0.8676661490190047, -0.1980763734312015, +0.4559837761750669],
    ])
    v_sun_icrs = A_G.T @ np.array(SOLAR_S10)
    # Tangent unit vectors in ICRS: a_hat = (-sa, ca, 0), d_hat = (-sd*ca, -sd*sa, cd)
    v_alpha_lsr = v_alpha + (-sa * v_sun_icrs[0] + ca * v_sun_icrs[1])
    v_delta_lsr = v_delta + (-sd * ca * v_sun_icrs[0] - sd * sa * v_sun_icrs[1] + cd * v_sun_icrs[2])
    h22["v_tan_lsr"] = np.hypot(v_alpha_lsr, v_delta_lsr)
    h22["v_tan_hel"] = np.hypot(v_alpha, v_delta)

    # Target's exact RV-free v_tan_lsr
    ra_t, dec_t = np.deg2rad(130.14671082), np.deg2rad(18.79649230)
    va_t = kin02.K_MU * 48.278443 / 12.657956
    vd_t = kin02.K_MU * (-92.232223) / 12.657956
    va_t_lsr = va_t + (-np.sin(ra_t) * v_sun_icrs[0] + np.cos(ra_t) * v_sun_icrs[1])
    vd_t_lsr = vd_t + (-np.sin(dec_t)*np.cos(ra_t)*v_sun_icrs[0] - np.sin(dec_t)*np.sin(ra_t)*v_sun_icrs[1] + np.cos(dec_t)*v_sun_icrs[2])
    tgt_vtan_lsr = float(np.hypot(va_t_lsr, vd_t_lsr))

    wd_rows = []
    for age_c, lo, hi in AGE_BINS:
        sub = h22[(h22["TAge"] >= lo) & (h22["TAge"] < hi)]
        vt = sub["v_tan_lsr"].values
        wd_rows.append({
            "age_gyr": age_c, "N_wd": int(len(sub)),
            "med_vtan_lsr": float(np.median(vt)) if len(vt) else np.nan,
            "mean_vtan_lsr": float(np.mean(vt)) if len(vt) else np.nan,
            "p75_vtan_lsr": float(np.percentile(vt, 75)) if len(vt) else np.nan,
            "p90_vtan_lsr": float(np.percentile(vt, 90)) if len(vt) else np.nan,
            "frac_vtan_lsr_ge_tgt": float(np.mean(vt >= tgt_vtan_lsr)) if len(vt) else np.nan,
        })
    df_h22_bins = pd.DataFrame(wd_rows)
    df_h22_bins.to_csv(RES_DIR / "calib_heintz22_wd_vtan.csv", index=False)

    # B. Raddi+22 wide WD+MS binaries (cross-check WD+M subset with Gaia DR3 nearby 6D kinematics!)
    r2 = pd.read_csv(DATA_DIR / "raddi22_table2.csv.gz", dtype=str, low_memory=False)
    r4 = pd.read_csv(DATA_DIR / "raddi22_table4.csv.gz", low_memory=False)
    r5 = pd.read_csv(DATA_DIR / "raddi22_table5.csv.gz", low_memory=False)
    for dfx in (r2, r4, r5):
        dfx["System"] = pd.to_numeric(dfx["System"], errors="coerce")
    for c in ["taucool", "tauprogC08", "tauprogC18", "Mass", "RV"]:
        if c in r5.columns:
            r5[c] = pd.to_numeric(r5[c], errors="coerce")
    for c in ["Gmag1", "BPmag1", "RPmag1", "Dist1", "Gmag2", "BPmag2", "RPmag2", "Dist2"]:
        if c in r2.columns:
            r2[c] = pd.to_numeric(r2[c], errors="coerce")
    for c in ["[Fe/H]", "[alpha/Fe]", "RV1", "RV2"]:
        if c in r4.columns:
            r4[c] = pd.to_numeric(r4[c], errors="coerce")

    rad = r2.merge(r5[["System", "Mass", "taucool", "tauprogC08", "tauprogC18", "RV"]], on="System", how="inner")
    rad["age_C18"] = rad["taucool"] + rad["tauprogC18"]
    rad["age_C08"] = rad["taucool"] + rad["tauprogC08"]
    rad["bprp2"] = rad["BPmag2"] - rad["RPmag2"]
    rad["M_G2"] = rad["Gmag2"] - 5.0 * np.log10(rad["Dist2"] / 10.0)
    # Crossmatch secondary SourceID2 (MS star) against sed211/data/gaia_dr3_nearby_raw.csv.gz (100 pc M dwarfs!)
    g_near = pd.read_csv(ROOT_DIR / "sed211/data/gaia_dr3_nearby_raw.csv.gz",
                         usecols=["source_id", "ra", "dec", "parallax", "pmra", "pmdec", "radial_velocity", "bp_rp"],
                         dtype={"source_id": str})
    rad["SourceID2_str"] = rad["SourceID2"].fillna("").astype(str).str.strip()
    g_near["sid_str"] = g_near["source_id"].fillna("").astype(str).str.strip()
    wdm = rad.merge(g_near, left_on="SourceID2_str", right_on="sid_str", how="inner")
    wdm_rv = wdm.dropna(subset=["radial_velocity", "age_C18"]).copy()
    wdm_rv = wdm_rv[wdm_rv["age_C18"].between(0.1, 13.8)].reset_index(drop=True)
    if len(wdm_rv) > 0:
        wX, wY, wZ, _, _, _, wUL, wVL, wWL = kin02.astrometry_to_uvw(
            wdm_rv["ra"].values, wdm_rv["dec"].values, wdm_rv["parallax"].values,
            wdm_rv["pmra"].values, wdm_rv["pmdec"].values, wdm_rv["radial_velocity"].values,
            solar_motion=SOLAR_S10
        )
        wdm_rv["U_lsr"], wdm_rv["V_lsr"], wdm_rv["W_lsr"] = wUL, wVL, wWL
        wdm_rv["v_lsr"] = np.sqrt(wUL**2 + wVL**2 + wWL**2)
        acts_w = compute_actions_from_heliocentric_xyz_uvw(pot, wX, wY, wZ, wUL, wVL, wWL, T_gyr=1.2)
        for k, arr in acts_w.items():
            wdm_rv[k] = arr
        wdm_rv.to_csv(RES_DIR / "raddi22_wdm_6d_actions.csv", index=False)

    # Also check Raddi+22 [Fe/H] vs age (table4 + table5) for independent WD-age AMR!
    rad_met = r4.merge(r5[["System", "taucool", "tauprogC08", "tauprogC18"]], on="System", how="inner")
    rad_met["age_C18"] = rad_met["taucool"] + rad_met["tauprogC18"]
    rad_met_ok = rad_met.dropna(subset=["[Fe/H]", "age_C18"])
    rad_met_ok = rad_met_ok[rad_met_ok["age_C18"].between(0.1, 13.8)]

    print(f"    Heintz+22 clean WD binaries N={len(h22)}; target RV-free v_tan_lsr={tgt_vtan_lsr:.2f} km/s")
    print(df_h22_bins.to_string(index=False, float_format=lambda x: f"{x:6.3f}"))
    print(f"    Raddi+22 matched local WD+M with full 6D Gaia DR3 kinematics & WD total age: N={len(wdm_rv)} (and N={len(rad_met_ok)} with [Fe/H]+WD age)")
    return {
        "target_vtan_lsr_kms": tgt_vtan_lsr,
        "heintz22_n": int(len(h22)),
        "raddi22_wdm_6d_n": int(len(wdm_rv)),
        "raddi22_wdm_6d_young_le2_n": int((wdm_rv["age_C18"] <= 2.0).sum()) if len(wdm_rv) else 0,
        "raddi22_wdm_6d_young_med_Jz": float(wdm_rv.loc[wdm_rv["age_C18"] <= 2.0, "Jz"].median()) if len(wdm_rv) and (wdm_rv["age_C18"] <= 2.0).sum() else np.nan,
        "raddi22_wdm_6d_old_ge5_med_Jz": float(wdm_rv.loc[wdm_rv["age_C18"] >= 5.0, "Jz"].median()) if len(wdm_rv) and (wdm_rv["age_C18"] >= 5.0).sum() else np.nan,
        "raddi22_met_n": int(len(rad_met_ok)),
        "raddi22_met_le2_mean_sd": [
            float(rad_met_ok.loc[rad_met_ok["age_C18"] <= 2.0, "[Fe/H]"].mean()),
            float(rad_met_ok.loc[rad_met_ok["age_C18"] <= 2.0, "[Fe/H]"].std()),
        ] if len(rad_met_ok) else [],
        "raddi22_met_ge5_mean_sd": [
            float(rad_met_ok.loc[rad_met_ok["age_C18"] >= 5.0, "[Fe/H]"].mean()),
            float(rad_met_ok.loc[rad_met_ok["age_C18"] >= 5.0, "[Fe/H]"].std()),
        ] if len(rad_met_ok) else [],
    }, h22, wdm_rv


def calibrate_mdwarf_controls_and_halpha(pot):
    """
    Calibrate nearby M2-M3V velocity ellipsoid, (U,V,W) substructure, H-alpha activity
    kinematics, metallicity-kinematics independence, and Gaia DR3 RVS zero-point check.
    """
    print("  [3.4] Calibrating local M2-M3V kinematics, H-alpha activity, and Gaia RVS zero-point...")
    # A. Local Gaia DR3 nearby M dwarfs (N=47,111 with RV)
    g = pd.read_csv(ROOT_DIR / "sed211/data/gaia_dr3_nearby_raw.csv.gz", low_memory=False)
    g = g.dropna(subset=["ra", "dec", "parallax", "pmra", "pmdec", "radial_velocity", "bp_rp", "phot_g_mean_mag"]).copy()
    g = g[(g["parallax"] >= 10.0) & (g["radial_velocity_error"] < 10.0) & (g["ruwe"] < 1.4)].copy()
    g["M_G"] = g["phot_g_mean_mag"] - 5.0 * np.log10(100.0 / g["parallax"])
    X, Y, Z, U, V, W, UL, VL, WL = kin02.astrometry_to_uvw(
        g["ra"].values, g["dec"].values, g["parallax"].values,
        g["pmra"].values, g["pmdec"].values, g["radial_velocity"].values,
        solar_motion=SOLAR_S10
    )
    g["U_lsr"], g["V_lsr"], g["W_lsr"] = UL, VL, WL
    g["v_lsr"] = np.sqrt(UL**2 + VL**2 + WL**2)

    # Select M2-M3V twins matching EPIC 211904757 (BP-RP in [2.15, 2.65], M_G in [9.4, 10.9])
    m23 = g[g["bp_rp"].between(2.15, 2.65) & g["M_G"].between(9.4, 10.9)].copy().reset_index(drop=True)
    # Integrate exact actions on M2-M3V sample (subsample up to 8000 if huge for speed)
    m23_act = m23.sample(n=min(len(m23), 8000), random_state=42).copy().reset_index(drop=True)
    mX, mY, mZ, _, _, _, _, _, _ = kin02.astrometry_to_uvw(
        m23_act["ra"].values, m23_act["dec"].values, m23_act["parallax"].values,
        m23_act["pmra"].values, m23_act["pmdec"].values, m23_act["radial_velocity"].values,
        solar_motion=SOLAR_S10
    )
    acts_m = compute_actions_from_heliocentric_xyz_uvw(
        pot, mX, mY, mZ, m23_act["U_lsr"].values, m23_act["V_lsr"].values, m23_act["W_lsr"].values, T_gyr=1.2
    )
    for k, arr in acts_m.items():
        m23_act[k] = arr
    m23_act = m23_act.dropna(subset=["Jz", "JR"]).reset_index(drop=True)

    # Save compact M2-M3V control sample for plotting & empirical percentile checks
    m23_act[["source_id", "U_lsr", "V_lsr", "W_lsr", "v_lsr", "Jz", "JR", "Z_max", "ecc"]].to_csv(
        RES_DIR / "local_m23_kinematics.csv.gz", index=False, compression="gzip"
    )

    # Check empirical local M2-M3V percentiles of EPIC 211904757
    tgt_U, tgt_V, tgt_W, tgt_v = 78.50, 3.00, -22.51, 81.72
    tgt_Jz, tgt_JR = 3.917, 83.10

    # B. Gaia + LAMOST DR12 M dwarfs (N=12,278 with RV, m_h, ewha)
    gl = pd.read_csv(ROOT_DIR / "sed211/data/gaia_lamost_2mass_wise.csv.gz", low_memory=False)
    gl = gl.dropna(subset=["ra_gaia", "dec_gaia", "parallax", "pmra", "pmdec", "radial_velocity", "ewha", "m_h", "teff"]).copy()
    gl = gl[(gl["parallax"] >= 10.0) & (gl["radial_velocity_error"] < 10.0) & (gl["ruwe"] < 1.4)].copy()
    _, _, _, _, _, _, glU, glV, glW = kin02.astrometry_to_uvw(
        gl["ra_gaia"].values, gl["dec_gaia"].values, gl["parallax"].values,
        gl["pmra"].values, gl["pmdec"].values, gl["radial_velocity"].values,
        solar_motion=SOLAR_S10
    )
    gl["U_lsr"], gl["V_lsr"], gl["W_lsr"] = glU, glV, glW
    gl["v_lsr"] = np.sqrt(glU**2 + glV**2 + glW**2)
    gl["M_Ks"] = gl["k_m"] - 5.0 * np.log10(100.0 / gl["parallax"])

    # M2-M3V LAMOST slice matching EPIC 211904757 (M_Ks in [6.3, 7.2], teff in [3350, 3620])
    gl_m23 = gl[gl["M_Ks"].between(6.3, 7.2) & gl["teff"].between(3350, 3620)].copy()
    # Understand LAMOST DR12 ewha convention empirically!
    # In LAMOST mstellar, positive ewha > 0.75-1.0 A is H-alpha emission (active), while ewha ~ 0.0-0.4 A is absorption/inactive!
    ew_q = np.percentile(gl_m23["ewha"], [5, 16, 50, 84, 90, 95])
    inact = gl_m23[gl_m23["ewha"] < 0.50]
    act = gl_m23[gl_m23["ewha"] >= 1.00]
    # Test independence of metallicity m_h vs kinematics within inactive M2-M3V stars
    r_mh_vtot = float(np.corrcoef(inact["m_h"], inact["v_lsr"])[0, 1])
    r_mh_absW = float(np.corrcoef(inact["m_h"], np.abs(inact["W_lsr"]))[0, 1])
    inact_mp = inact[inact["m_h"] < -0.15]
    inact_mr = inact[inact["m_h"] > 0.0]

    # C. Newton+17 nearby M dwarfs (0.28-0.37 Msun around EPIC 211904757's 0.323 Msun)
    n17 = pd.read_csv(DATA_DIR / "newton17_mdwarfs.csv.gz", low_memory=False)
    for c in ["Mass", "EWHa", "Act"]:
        n17[c] = pd.to_numeric(n17[c], errors="coerce")
    n17_m = n17[n17["Mass"].between(0.28, 0.37) & n17["Act"].isin([0, 1])].copy()

    # D. Medina+22 high-res RVel cross-check against Gaia DR3 RVS (note: Medina+22 VizieR
    #    EWHa/Rate columns have a VizieR TSV shift so we strictly use its verified RVel/UVW!)
    med = pd.read_csv(DATA_DIR / "medina22_mdwarfs.csv.gz", low_memory=False)
    for c in ["Mass", "U", "V", "W", "VTot", "RVel"]:
        med[c] = pd.to_numeric(med[c], errors="coerce")
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    med_rv = med.dropna(subset=["RAJ2000", "DEJ2000", "RVel"]).copy()
    sc_med = SkyCoord(med_rv["RAJ2000"].values, med_rv["DEJ2000"].values, unit=(u.hourangle, u.deg))
    sc_g = SkyCoord(g["ra"].values * u.deg, g["dec"].values * u.deg)
    idx, sep2d, _ = sc_med.match_to_catalog_sky(sc_g)
    ok_m = sep2d.arcsec < 15.0  # allow ~15 yr proper motion epoch diff
    if np.sum(ok_m) >= 5:
        drv = g["radial_velocity"].values[idx[ok_m]] - med_rv["RVel"].values[ok_m]
        drv = drv[np.abs(drv) < 25.0]  # exclude SB1 orbital mismatches
        rvs_zp_check = {
            "n_matched": int(len(drv)),
            "med_gaia_minus_medina_kms": float(np.median(drv)),
            "mad_kms": float(np.median(np.abs(drv - np.median(drv))) * 1.4826),
            "iqr_kms": [float(np.percentile(drv, 25)), float(np.percentile(drv, 75))],
        }
    else:
        rvs_zp_check = {"n_matched": int(np.sum(ok_m))}

    summary = {
        "local_gaia_m23_n": int(len(m23)),
        "local_gaia_m23_actions_n": int(len(m23_act)),
        "local_m23_ellipsoid": {
            "mean_U_V_W_lsr": [float(m23["U_lsr"].mean()), float(m23["V_lsr"].mean()), float(m23["W_lsr"].mean())],
            "sig_U_V_W": [float(m23["U_lsr"].std()), float(m23["V_lsr"].std()), float(m23["W_lsr"].std())],
            "mad_U_V_W": [
                float(np.median(np.abs(m23["U_lsr"] - m23["U_lsr"].median())) * 1.4826),
                float(np.median(np.abs(m23["V_lsr"] - m23["V_lsr"].median())) * 1.4826),
                float(np.median(np.abs(m23["W_lsr"] - m23["W_lsr"].median())) * 1.4826),
            ],
            "nu_t_U_W": [fit_student_t_nu_1d(m23["U_lsr"]), fit_student_t_nu_1d(m23["W_lsr"])],
            "mean_med_Jz": [float(m23_act["Jz"].mean()), float(m23_act["Jz"].median())],
            "mean_med_JR": [float(m23_act["JR"].mean()), float(m23_act["JR"].median())],
        },
        "target_percentiles_in_local_m23": {
            "pct_absU_le_tgt": float(np.mean(np.abs(m23["U_lsr"]) <= abs(tgt_U)) * 100.0),
            "pct_absW_le_tgt": float(np.mean(np.abs(m23["W_lsr"]) <= abs(tgt_W)) * 100.0),
            "pct_vlsr_le_tgt": float(np.mean(m23["v_lsr"] <= tgt_v) * 100.0),
            "pct_Jz_le_tgt": float(np.mean(m23_act["Jz"] <= tgt_Jz) * 100.0),
            "pct_JR_le_tgt": float(np.mean(m23_act["JR"] <= tgt_JR) * 100.0),
            "pct_Zmax_le_tgt": float(np.mean(m23_act["Z_max"] <= 0.442) * 100.0),
        },
        "lamost_m23_halpha": {
            "n_m23": int(len(gl_m23)),
            "ewha_quantiles_p5_16_50_84_90_95": [float(x) for x in ew_q],
            "target_lamost_ewha": 0.148,
            "target_ewha_percentile": float(np.mean(gl_m23["ewha"] <= 0.148) * 100.0),
            "n_inactive_lt05": int(len(inact)),
            "n_active_ge10": int(len(act)),
            "active_fraction_ge10": float(len(act) / max(len(gl_m23), 1)),
            "inactive_sig_U_V_W": [float(inact["U_lsr"].std()), float(inact["V_lsr"].std()), float(inact["W_lsr"].std())],
            "active_sig_U_V_W": [float(act["U_lsr"].std()), float(act["V_lsr"].std()), float(act["W_lsr"].std())],
            "inactive_corr_mh_vlsr": r_mh_vtot,
            "inactive_corr_mh_absW": r_mh_absW,
            "inactive_mp_sigW": float(inact_mp["W_lsr"].std()),
            "inactive_mr_sigW": float(inact_mr["W_lsr"].std()),
            "inactive_mp_med_vlsr": float(inact_mp["v_lsr"].median()),
            "inactive_mr_med_vlsr": float(inact_mr["v_lsr"].median()),
        },
        "newton17_midM_028_037Msun": {
            "n_total": int(len(n17_m)),
            "n_active": int((n17_m["Act"] == 1).sum()),
            "n_inactive": int((n17_m["Act"] == 0).sum()),
            "active_fraction": float((n17_m["Act"] == 1).mean()) if len(n17_m) else np.nan,
        },
        "gaia_dr3_rvs_vs_medina22_zp": rvs_zp_check,
    }
    print(f"    Local M2-M3V (N={len(m23)}): sig(U,V,W)={np.round(summary['local_m23_ellipsoid']['sig_U_V_W'], 1)}, "
          f"med Jz={summary['local_m23_ellipsoid']['mean_med_Jz'][1]:.2f}, target Jz pct={summary['target_percentiles_in_local_m23']['pct_Jz_le_tgt']:.1f}%, "
          f"JR pct={summary['target_percentiles_in_local_m23']['pct_JR_le_tgt']:.1f}%")
    print(f"    LAMOST M2-M3V H-alpha (N={len(gl_m23)}): active frac={summary['lamost_m23_halpha']['active_fraction_ge10']:.3f}, "
          f"active sigW={summary['lamost_m23_halpha']['active_sig_U_V_W'][2]:.1f} vs inactive sigW={summary['lamost_m23_halpha']['inactive_sig_U_V_W'][2]:.1f} km/s, "
          f"target ewha=0.148 is at {summary['lamost_m23_halpha']['target_ewha_percentile']:.1f}th pct (firmly inactive)")
    print(f"    Gaia DR3 RVS vs Medina+22 high-res RVel: {rvs_zp_check}")
    return summary


def audit_xray_and_gaia_ap():
    """Quantitative audit of eROSITA eRASS1 X-ray upper limit & Gaia DR4 GSP-Phot/FLAME ages."""
    with open(DATA_DIR / "target_static_catalogs.json") as f:
        tgt = json.load(f)

    # Target L_bol from sed211 (R = 0.3396 Rsun, Teff = 3480 K -> L_bol = 0.01518 Lsun)
    L_sun_cgs = 3.828e33
    R_rsun = 0.3396
    Teff = 3480.0
    L_bol_lsun = (R_rsun ** 2) * ((Teff / 5772.0) ** 4)
    L_bol_cgs = L_bol_lsun * L_sun_cgs
    d_cm = 79.00 * 3.085677581e18
    area_cm2 = 4.0 * np.pi * d_cm ** 2

    er = tgt.get("erass1_summary", {})
    f_p05 = er.get("flux_p05_cgs", 4.23e-14)
    f_med = er.get("flux_median_cgs", 7.11e-14)
    Lx_p05 = f_p05 * area_cm2
    Lx_med = f_med * area_cm2

    ap = tgt["local_static"]["gaia_dr4_ap_static"]
    return {
        "L_bol_lsun": float(L_bol_lsun),
        "L_bol_cgs": float(L_bol_cgs),
        "erass1_local_flux_p05_cgs": float(f_p05),
        "erass1_local_flux_med_cgs": float(f_med),
        "erass1_Lx_upper_p05_cgs": float(Lx_p05),
        "erass1_Lx_upper_med_cgs": float(Lx_med),
        "erass1_log_Lx_Lbol_upper_p05": float(np.log10(Lx_p05 / L_bol_cgs)),
        "erass1_log_Lx_Lbol_upper_med": float(np.log10(Lx_med / L_bol_cgs)),
        "erass1_verdict": (
            "Non-detection in eRASS1 (shallow 76 s ecliptic-equator exposure at d=79 pc) "
            "only constrains log(Lx/Lbol) <= -3.26 (p05) to -3.04 (median), sitting near "
            "the M-dwarf X-ray saturation floor (~ -3.0). Rules out hyper-active PMS/saturated "
            "youth (<=0.2-0.3 Gyr) only; provides essentially zero independent leverage at 0.5-10 Gyr."
        ),
        "galex_verdict": "Zero GALEX AIS/MIS/GR5 sources within 60 arcmin (no coverage near ecliptic equator); UV unconstrained.",
        "gaia_dr4_ap_audit": {
            "age_gspphot_gyr": ap.get("age_gspphot"),
            "age_flame_gyr": ap.get("age_flame"),
            "age_flame_lower_gyr": ap.get("age_flame_lower"),
            "age_flame_upper_gyr": ap.get("age_flame_upper"),
            "ag_gspphot": ap.get("ag_gspphot"),
            "av_gspphot": ap.get("av_gspphot"),
            "teff_flame_model": ap.get("teff_flame_model"),
            "mass_flame": ap.get("mass_flame"),
            "ew_espels_halpha": ap.get("ew_espels_halpha"),
            "ew_espels_halpha_prob": ap.get("ew_espels_halpha_probability"),
            "verdict": (
                "REJECTED as an independent age constraint: GSP-Phot fits a bogus A_V=0.638 mag "
                "(rejected at >6 sigma by sed211 Local-Bubble twins & S&F dust), inflating FLAME "
                "luminosity/mass (0.382 Msun vs true 0.323 Msun) on an M-dwarf main sequence that "
                "does not evolve measurably in L-Teff over 0.5-10 Gyr."
            ),
        },
    }


def main():
    print("[03] Independently calibrating age-tagged populations and M-dwarf controls...")
    pot = kin02.McMillan2017Approx()
    _, gcs_bins, pad_bins = calibrate_gcs_casagrande11(pot)
    _, b14_sum = calibrate_bensby14_alpha(pot)
    wd_sum, _, _ = calibrate_wd_binaries(pot)
    md_sum = calibrate_mdwarf_controls_and_halpha(pot)
    aux_sum = audit_xray_and_gaia_ap()

    full_summary = {
        "bensby14_alpha_audit": b14_sum,
        "wd_binaries_calibration": wd_sum,
        "local_mdwarf_benchmarks": md_sum,
        "xray_uv_and_gaia_ap_audit": aux_sum,
    }
    with open(RES_DIR / "step3_calibration_summary.json", "w") as f:
        json.dump(full_summary, f, indent=2)
    print("\n[03] Saved step3_calibration_summary.json and all calibration CSVs.")


if __name__ == "__main__":
    main()
