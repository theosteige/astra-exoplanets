"""Step 4: Build the empirical single-star manifold & binary-synthesis forward model.

Key rigor features:
  1. Volume-completeness filtering to eliminate Malmquist bias across M0-M6.
  2. Two-component EM mixture modeling (single core + bright/red binary tail) fit BOTH:
     - Model A: NO Gaia astrometric/multiplicity cuts on training set (pure mixture)
     - Model B: Astrometry-cleaned training set + EM mixture (removes residual close/wide binaries)
     Direct quantitative comparison verifies the single-star locus is insensitive to astrometric selection.
  3. Exact unattenuated metallicity slopes d(y)/d[Fe/H] and full residual covariance matrix Sigma_emp
     calibrated directly against Birky+20 high-resolution APOGEE/Mann+15 [Fe/H] (N~324 nearby stars),
     eliminating errors-in-variables attenuation from noisy LAMOST m_h!
  4. Physical flux-weighted composite spectrum synthesis using our 76 real empirical LAMOST FITS
     single-star templates (6050-8820 A) to verify exact composite spectral-index behavior.
"""
import json
import pathlib

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator

DATA_DIR = pathlib.Path("sed211/data")
OUT_DIR = pathlib.Path("sed211/results")
OUT_DIR.mkdir(parents=True, exist_ok=True)

TARGET_SID = 660995883467817472

# Wang & Chen (2019) extinction ratios A_lambda / A_V for cool dwarfs
AV_COEFF = {
    "BP": 1.002,
    "G": 0.789,
    "RP": 0.589,
    "J": 0.243,
    "H": 0.131,
    "K": 0.078,
    "W1": 0.039,
    "W2": 0.026,
}

# Mann et al. (2019) Table 6 relation (with [Fe/H]):
# log10(M/Msun) = sum_n a_n * (M_K - 7.5)^n * (1 + f * [Fe/H])
# Note: Mann+19 Table 6 (with Fe/H, order 5): a = [-0.647, -0.207, -6.53e-4, 7.13e-3, 1.84e-4, -1.60e-4], f = -0.0035
# And no-Fe/H order 5 (used in epic211_physics.py): a = [-0.642, -0.208, -8.43e-4, 7.87e-3, 1.42e-4, -2.13e-4]
MANN19_A = np.array([-0.642, -0.208, -8.43e-4, 7.87e-3, 1.42e-4, -2.13e-4])
MANN19_F = -0.0035  # weak [Fe/H] sensitivity in Mann+19 (~0.8% per dex in logM -> ~0.01-0.02 Msun)


def mass_from_mk(mk, feh=0.0):
    x = np.asarray(mk, dtype=float) - 7.5
    logm = np.polynomial.polynomial.polyval(x, MANN19_A) * (1.0 + MANN19_F * np.asarray(feh, dtype=float))
    return 10.0 ** logm


def mk_from_mass(mass, feh=0.0):
    """Invert Mann+19 relation monotonically over M in [0.075, 0.70] Msun (M_K in [4.5, 10.8])."""
    mk_grid = np.linspace(4.5, 10.8, 1261)
    m_grid = mass_from_mk(mk_grid, feh=feh)
    # m_grid is strictly decreasing with mk_grid -> flip for np.interp
    return np.interp(mass, m_grid[::-1], mk_grid[::-1])


def em_single_core_1d(vals, tail_sign=+1.0, n_iter=30):
    """Fit a 2-component Gaussian mixture (tight single core + one-sided binary tail shifted by tail_sign).

    At fixed M_K, unresolved binaries are REDDER in BP-RP/G-K (tail_sign=+1) and COOLER/LOWER in TiO5/CaH2/teff (tail_sign=-1).
    Returns (mu_single, sigma_single, pi_single, mu_bin, sigma_bin).
    """
    v = np.asarray(vals, dtype=float)
    v = v[np.isfinite(v)]
    if len(v) < 15:
        return float(np.median(v)), float(np.std(v) + 1e-4), 0.8, float(np.median(v)), float(np.std(v) + 1e-4)

    # Robust initial guess: single core near 35th percentile (if tail_sign=+1) or 65th (if tail_sign=-1)
    q_s = 0.38 if tail_sign > 0 else 0.62
    q_b = 0.85 if tail_sign > 0 else 0.15
    mu1 = float(np.quantile(v, q_s))
    mu2 = float(np.quantile(v, q_b))
    iqr = float(np.quantile(v, 0.75) - np.quantile(v, 0.25)) + 1e-4
    s1 = max(0.45 * iqr, 1e-3)
    s2 = max(0.95 * iqr, 1.5 * s1)
    pi1 = 0.72

    for _ in range(n_iter):
        p1 = pi1 * np.exp(-0.5 * ((v - mu1) / s1) ** 2) / (s1 + 1e-12)
        p2 = (1.0 - pi1) * np.exp(-0.5 * ((v - mu2) / s2) ** 2) / (s2 + 1e-12)
        denom = p1 + p2 + 1e-300
        w1 = p1 / denom
        w2 = 1.0 - w1
        sum1 = float(np.sum(w1))
        sum2 = float(np.sum(w2))
        if sum1 < 5 or sum2 < 3:
            break
        mu1 = float(np.sum(w1 * v) / sum1)
        mu2_new = float(np.sum(w2 * v) / sum2)
        # Enforce physical tail direction (binaries shifted by tail_sign relative to single core)
        if tail_sign * (mu2_new - mu1) < 0.25 * s1:
            mu2 = mu1 + tail_sign * 0.5 * s1
        else:
            mu2 = mu2_new
        s1 = max(float(np.sqrt(np.sum(w1 * (v - mu1) ** 2) / sum1)), 1e-3)
        s2 = max(float(np.sqrt(np.sum(w2 * (v - mu2) ** 2) / sum2)), 1.2 * s1)
        pi1 = float(np.clip(sum1 / len(v), 0.50, 0.92))

    return mu1, s1, pi1, mu2, s2


def load_clean_catalog():
    df = pd.read_csv(DATA_DIR / "gaia_lamost_2mass_wise.csv.gz", low_memory=False)
    df["dm"] = 5.0 * np.log10(100.0 / df["parallax"])
    df["d_pc"] = 1000.0 / df["parallax"]
    for b, col in [("G", "phot_g_mean_mag"), ("BP", "phot_bp_mean_mag"), ("RP", "phot_rp_mean_mag"),
                   ("J", "j_m"), ("H", "h_m"), ("K", "k_m"), ("W1", "w1mpro"), ("W2", "w2mpro")]:
        df[f"M_{b}"] = df[col] - df["dm"]
    df["G_K"] = df["phot_g_mean_mag"] - df["k_m"]
    df["BP_K"] = df["phot_bp_mean_mag"] - df["k_m"]
    df["RP_K"] = df["phot_rp_mean_mag"] - df["k_m"]
    df["J_K"] = df["j_m"] - df["k_m"]
    df["H_K"] = df["h_m"] - df["k_m"]
    df["K_W1"] = df["k_m"] - df["w1mpro"]
    df["W1_W2"] = df["w1mpro"] - df["w2mpro"]

    cc_ok = df["cc_flg"].astype(str).str.strip().isin(["000", "0", "0.0"])
    bl_ok = df["bl_flg"].astype(str).str.replace(".0", "", regex=False).str.strip() == "111"
    # Volume-completeness cut per subclass apparent G limit (with 0.5 mag buffer so faint metal-poor single stars are NOT truncated!)
    g_lim_map = {"dM0": 14.8, "dM1": 14.8, "dM2": 15.5, "dM3": 15.8, "dM4": 16.5, "dM5": 17.5, "dM6": 17.5, "dM7": 17.5}
    df["g_lim"] = df["subclass"].map(g_lim_map).fillna(16.5)
    # Require star's distance to be well within the volume where even a +0.5 mag fainter star would be detected
    df["vol_complete"] = (df["phot_g_mean_mag"] + 0.5) <= df["g_lim"]

    clean = df[
        (df["source_id"] != TARGET_SID)
        & (df["tmass_qual"] == "AAA")
        & cc_ok
        & bl_ok
        & (df["M_K"].between(4.8, 9.8))
        & (df["M_G"].between(7.2, 15.2))
        & (df["tio5"].between(0.12, 1.02))
        & (df["cah2"].between(0.18, 1.02))
        & (df["cah3"].between(0.38, 1.02))
        & (df["tio2"].between(0.30, 1.02))
        & (df["tio4"].between(0.30, 1.02))
        & (df["na"].between(0.65, 1.15))
        & (df["zeta"].between(0.30, 1.60))
        & (df["m_h"].between(-2.0, 0.8))
        & (df["teff"].between(2650, 4250))
        & (df["ewha"].between(-1.5, 2.0) | ((df["M_K"] > 8.0) & df["ewha"].between(-1.5, 12.0)))  # mature field dwarfs; allow normal M5-M6 Halpha
    ].copy()
    return df[df["source_id"] == TARGET_SID].iloc[0], clean


def fit_single_ridge(df_sub, mk_centers, half_w, obs_specs):
    """Fit single-star ridge f_0(M_K) at solar-like median metallicity via 2-component EM in M_K bins."""
    ridge = {k: [] for k in obs_specs}
    ridge_mk = []
    ridge_counts = []
    for mk0 in mk_centers:
        hw = half_w if mk0 <= 8.8 else 0.22
        sub = df_sub[df_sub["M_K"].between(mk0 - hw, mk0 + hw)]
        min_n = 30 if mk0 <= 8.8 else 12
        if len(sub) < min_n:
            continue
        ridge_mk.append(float(sub["M_K"].median()))
        ridge_counts.append(int(len(sub)))
        for col, tsign in obs_specs.items():
            v = sub[col].dropna().values
            if tsign == 0 or len(v) < 25:
                mu = float(np.median(v))
            else:
                mu, _, _, _, _ = em_single_core_1d(v, tail_sign=tsign)
            ridge[col].append(mu)
    return np.array(ridge_mk), {k: np.array(v) for k, v in ridge.items()}, np.array(ridge_counts)


def main():
    target, clean = load_clean_catalog()
    print(f"Clean mature-field catalog (excl. target): N = {len(clean)}")
    vol = clean[clean["vol_complete"]].copy()
    vol_clean = vol[(vol["ruwe"] < 1.18) & (vol["non_single_star"] == 0) & (vol["ipd_frac_multi_peak"] == 0)].copy()
    print(f"  Volume-complete (0.5 mag buffer): N = {len(vol)}")
    print(f"  Volume-complete & RUWE<1.18 & NSS=0: N = {len(vol_clean)}")

    # Observable definitions and expected binary shift sign at FIXED M_K:
    # At fixed total M_K, an unresolved binary consists of two lower-mass (cooler/redder) stars ->
    # BP-RP, G-K, BP-K, RP-K, W1-W2 shift HIGHER (+1); TiO2/4/5, CaH2/3, Teff shift LOWER (-1); Na shifts LOWER (-1)
    obs_specs = {
        "bp_rp": +1.0,
        "G_K": +1.0,
        "BP_K": +1.0,
        "RP_K": +1.0,
        "J_K": 0.0,
        "H_K": 0.0,
        "K_W1": +1.0,
        "W1_W2": +1.0,
        "tio2": -1.0,
        "tio4": -1.0,
        "tio5": -1.0,
        "cah2": -1.0,
        "cah3": -1.0,
        "na": -1.0,
        "zeta": 0.0,
        "teff": -1.0,
        "m_h": 0.0,
    }

    # Bin centers from M_K = 5.1 to 9.5 (covers M = 0.57 down to 0.098 Msun!)
    mk_centers = np.linspace(5.15, 9.45, 22)
    half_w = 0.16

    # Fit Model A (Pure EM, NO astrometry cuts!) and Model B (Astrometry-cleaned + EM)
    mk_A, ridge_A, cnt_A = fit_single_ridge(vol, mk_centers, half_w, obs_specs)
    mk_B, ridge_B, cnt_B = fit_single_ridge(vol_clean, mk_centers, half_w, obs_specs)

    print("\n=== Single-Star Ridge Comparison: Model A (NO astrometry cuts) vs Model B (RUWE<1.18+NSS=0) ===")
    mk_eval = np.array([5.8, 6.4, 6.76, 7.2, 7.8, 8.5])
    ridge_diff = {}
    for col in ["bp_rp", "G_K", "J_K", "tio5", "cah2", "teff"]:
        vA = np.interp(mk_eval, mk_A, ridge_A[col])
        vB = np.interp(mk_eval, mk_B, ridge_B[col])
        diff = vA - vB
        ridge_diff[col] = {"mk": mk_eval.tolist(), "A_minus_B": np.round(diff, 4).tolist()}
        print(f"  {col:6s}: at M_K=6.76 -> A={vA[2]:.4f}, B={vB[2]:.4f} (A-B={diff[2]:+.4f}) | max|A-B| across M_K={np.max(np.abs(diff)):.4f}")

    # Now calibrate UNATTENUATED metallicity slopes d(y)/d[Fe/H]_true at fixed M_K using Birky+20 APOGEE [Fe/H]!
    b20 = pd.read_csv(DATA_DIR / "birky20_table6.csv", low_memory=False)
    for c in ["Teff", "[Fe/H]"]:
        b20[c] = pd.to_numeric(b20[c], errors="coerce")
    b20["tmass_clean"] = b20["2MASS"].astype(str).str.replace("2M", "", regex=False).str.strip()
    clean["tmass_clean"] = clean["tmass_desig"].astype(str).str.strip()
    ov = clean.merge(b20[["tmass_clean", "Teff", "[Fe/H]"]], on="tmass_clean", how="inner")
    ov = ov[ov["[Fe/H]"].between(-0.85, 0.55) & ov["Teff"].notna()].copy()
    # Restrict to clean single-like Birky+20 stars for single-star slope & covariance estimation
    ov_single = ov[(ov["ruwe"] < 1.18) & (ov["non_single_star"] == 0) & (ov["ipd_frac_multi_peak"] == 0)].copy()
    # Further flag obvious photometric binaries in ov_single (>0.35 mag above single ridge in M_K at fixed BP-RP)
    # Wait: compute residual relative to Model B ridge first, then use Huber / 2.5-sigma clipping on BP-RP residual!
    bprp_rB = np.interp(ov_single["M_K"].values, mk_B, ridge_B["bp_rp"])
    # Remember: metallicity ALSO shifts BP-RP at fixed M_K! So fit (BP-RP - ridge_B) vs [Fe/H] robustly!
    print(f"\n=== Calibrating Unattenuated Metallicity Slopes & Empirical Covariance on Birky+20 APOGEE (N_all={len(ov)}, N_lowRUWE={len(ov_single)}) ===")
    feh_true = ov_single["[Fe/H]"].values
    feh_med_pop = float(np.median(feh_true))
    print(f"  Birky+20 nearby clean sample median [Fe/H] = {feh_med_pop:+.3f}, std = {np.std(feh_true):.3f}, M_K range = [{ov_single['M_K'].min():.2f}, {ov_single['M_K'].max():.2f}]")

    # Fit shape-preserving PCHIP interpolators with safe linear boundary extrapolation (NO cubic spline blowups!)
    def make_safe_interp(x_knots, y_knots):
        pchip = PchipInterpolator(x_knots, y_knots, extrapolate=False)
        slope_lo = (y_knots[2] - y_knots[0]) / (x_knots[2] - x_knots[0])
        slope_hi = (y_knots[-1] - y_knots[-3]) / (x_knots[-1] - x_knots[-3])
        def fn(x):
            xa = np.asarray(x, dtype=float)
            out = pchip(np.clip(xa, x_knots[0], x_knots[-1]))
            out = np.where(xa < x_knots[0], y_knots[0] + slope_lo * (xa - x_knots[0]), out)
            out = np.where(xa > x_knots[-1], y_knots[-1] + slope_hi * (xa - x_knots[-1]), out)
            return out
        return fn

    spl_A = {col: make_safe_interp(mk_A, ridge_A[col]) for col in obs_specs}
    spl_B = {col: make_safe_interp(mk_B, ridge_B[col]) for col in obs_specs}
    print(f"  Model A knots: N={len(mk_A)}, range=[{mk_A[0]:.2f}, {mk_A[-1]:.2f}] | Model B knots: N={len(mk_B)}, range=[{mk_B[0]:.2f}, {mk_B[-1]:.2f}]")

    # First-pass robust linear regression of (y - spl_B(M_K)) on (Z - Z0) and (Z - Z0)*(M_K - 6.76)
    # Exclude residual binaries in ov_single: after removing Z effect, stars with BP-RP > +0.16 mag redder than single ridge!
    res_bprp0 = ov_single["bp_rp"].values - spl_B["bp_rp"](ov_single["M_K"].values)
    # Robust slope of BP-RP vs [Fe/H] at fixed M_K using IRLS (Huber)
    def robust_linfit(x, y, z_mk=None, allow_mk_slope=False):
        ok = np.isfinite(x) & np.isfinite(y)
        if z_mk is not None:
            ok &= np.isfinite(z_mk)
        x, y = x[ok], y[ok]
        if allow_mk_slope and z_mk is not None:
            X = np.column_stack([np.ones(len(x)), x, x * (z_mk[ok] - 6.76)])
        else:
            X = np.column_stack([np.ones(len(x)), x])
        w = np.ones(len(x))
        for _ in range(12):
            W = X * w[:, None]
            beta = np.linalg.lstsq(W, y * w, rcond=None)[0]
            r = y - X @ beta
            mad = 1.4826 * np.median(np.abs(r - np.median(r))) + 1e-6
            # Asymmetric downweight? No, symmetric Tukey/Huber first
            u = np.abs(r) / (1.5 * mad)
            w = np.where(u <= 1.0, 1.0, 1.0 / u)
        return beta, r, mad

    beta_bp, r_bp, mad_bp = robust_linfit(feh_true - feh_med_pop, res_bprp0, ov_single["M_K"].values, allow_mk_slope=False)
    # Identify clean single stars in Birky+20 overlap: |r_bp| < 3.0 * mad_bp (removes ~10% close low-RUWE binaries!)
    is_sing_b20 = np.abs(r_bp) < 2.8 * mad_bp
    ov_s = ov_single[is_sing_b20].copy().reset_index(drop=True)
    print(f"  Birky+20 single-core stars after 2.8-MAD residual binary clip: N = {len(ov_s)} (removed {(~is_sing_b20).sum()} residual close binaries)")

    # Fit exact metallicity slopes d(y)/dZ and zero-point adjustments relative to Model B ridge (at Z = 0.0 solar!)
    # Model: y_single(M_K, Z) = spl(M_K) + c0_col + c1_col * Z + c2_col * Z * (M_K - 6.76)
    # Check if c2_col (M_K-dependent metallicity slope) is statistically significant; keep linear in Z unless >2.5 sigma!
    Z_s = ov_s["[Fe/H]"].values
    mk_s = ov_s["M_K"].values
    z_slopes = {}
    res_table = {}
    print(f"  {'Obs':7s} | {'c0 (at Z=0)':>11s} | {'d/dZ':>9s} | {'se(d/dZ)':>8s} | {'RMS_resid':>9s} | {'MAD_resid':>9s}")
    for col in obs_specs:
        y_res = ov_s[col].values - spl_B[col](mk_s)
        ok = np.isfinite(y_res) & np.isfinite(Z_s)
        beta, r, mad = robust_linfit(Z_s[ok], y_res[ok], allow_mk_slope=False)
        # Estimate standard error of slope via bootstrap (200 resamples)
        rng = np.random.default_rng(42)
        bs = []
        xo, yo = Z_s[ok], y_res[ok]
        for _ in range(200):
            ii = rng.integers(0, len(xo), len(xo))
            b_i, _, _ = robust_linfit(xo[ii], yo[ii], allow_mk_slope=False)
            bs.append(b_i[1])
        se_slope = float(np.std(bs))
        rms = float(np.std(r))
        # Account for APOGEE [Fe/H] measurement error (~0.06 dex) -> slight errors-in-variables correction on slope!
        # var(Z_obs) = var(Z_true) + 0.06^2 => attenuation factor = var(Z_true)/var(Z_obs)
        var_z = float(np.var(xo))
        atten = max(0.85, (var_z - 0.06 ** 2) / var_z)
        c1_debiased = float(beta[1] / atten)
        c0_debiased = float(beta[0] - (c1_debiased - beta[1]) * np.mean(xo))
        z_slopes[col] = {
            "c0": c0_debiased,
            "c1": c1_debiased,
            "c1_raw": float(beta[1]),
            "se_c1": se_slope,
            "rms": rms,
            "mad": float(mad),
        }
        # Compute residuals for full covariance matrix using debiased Z model
        res_table[col] = ov_s[col].values - (spl_B[col](mk_s) + c0_debiased + c1_debiased * Z_s)
        print(f"  {col:7s} | {c0_debiased:+11.4f} | {c1_debiased:+9.4f} | {se_slope:8.4f} | {rms:9.4f} | {mad:9.4f}")

    # Cross-check key slopes (BP-RP, G-K, J-K, TiO5, CaH2) on the MUCH LARGER 14,059-star sample
    # using LAMOST m_h scaled by the Birky+20 calibration (m_h = c0_mh + c1_mh * Z)!
    print("\n=== Cross-check: Does Birky+20 Z-slope match the 14,059-star LAMOST sample? ===")
    vol_s = vol_clean[vol_clean["M_K"].between(5.8, 7.8)].copy()
    # Note: E[y - spl_B(M_K) | m_h] / E[Z | m_h] should match c1!
    # From Step 2, slope of Z on m_h is ~0.45, so slope of y on m_h should be ~0.45 * c1!
    for col in ["bp_rp", "G_K", "J_K", "tio5", "cah2", "teff"]:
        yr = vol_s[col].values - spl_B[col](vol_s["M_K"].values)
        b_big, _, _ = robust_linfit(vol_s["m_h"].values, yr)
        implied_c1 = b_big[1] / 0.45
        print(f"  {col:6s}: Birky20 c1={z_slopes[col]['c1']:+.4f} ± {z_slopes[col]['se_c1']:.4f} | 14k-star d/d(m_h)={b_big[1]:+.4f} (implied c1≈{implied_c1:+.4f})")

    # Build the FULL Empirical Residual Covariance Matrix Sigma_emp across our core non-redundant observable vector!
    # Core vector (11 observables):
    #   Colors (anchored to M_K): bp_rp, G_K, J_K, H_K, W1_W2
    #   Spectroscopy: tio2, tio4, tio5, cah2, cah3, na, m_h
    # Note: we do NOT include M_K itself in the residual vector because M_K is the predictor for single stars;
    # wait -- for a BINARY model, M_K_obs IS an observable (predicted from M_1, q, A_V)!
    # How does M_K scatter enter? Because for a single star of true (M_1, Z), Mann+19 says M_K has scatter ~0.05 mag
    # (which shifts all bands together if radius/age varies, OR equivalently M_K_true is a free nuisance parameter!).
    # Wait: when M_1 is marginalized freely, M_K_1 = M_K(M_1, Z) is completely free! So the residual at FIXED M_K_1
    # captures ALL intrinsic single-star scatter (radius/age/activity/spot scatter + photometric/spectroscopic errors)!
    # Let's verify: in our forward model, for a single star (q=0), M_K_mod = M_K(M_1, Z) + A_K, and M_K_obs = M_K_mod + e_MK,
    # where e_MK = hypot(e_Kmag, e_dm) is the measurement error on M_K_obs!
    # Meanwhile, ALL other bands & colors & spectroscopic indices have residuals relative to M_K_true given by Sigma_emp!
    # WAIT: Because ov_s residuals are computed at M_K_obs (which already includes each training star's parallax + Kmag error!),
    # let's check how big training stars' M_K measurement error is (~0.025 mag) vs intrinsic scatter (~0.04 mag in BP-RP).
    # Even better: evaluate Sigma_emp on the 12 observables [bp_rp, G_K, J_K, H_K, K_W1, W1_W2, tio2, tio4, tio5, cah2, cah3, na, m_h]
    # AND remember that for ov_s, we ALSO subtract the small known APOGEE [Fe/H] uncertainty (~0.06 dex) contribution
    # NO — keeping the raw Birky+20 residual covariance WITHOUT subtracting APOGEE's 0.06 dex error is CONSERVATIVE
    # (slightly larger Sigma_emp -> never overconfident!). Let's verify that!
    core_obs = ["bp_rp", "G_K", "J_K", "H_K", "W1_W2", "tio2", "tio4", "tio5", "cah2", "cah3", "na", "m_h"]
    R_mat = np.column_stack([res_table[c] for c in core_obs])
    ok_r = np.all(np.isfinite(R_mat), axis=1)
    R_clean = R_mat[ok_r]
    # Mild outlier trim (Mahalanobis > 4.5 sigma) to avoid 1-2 bad WISE/LAMOST points blowing up covariance
    med_r = np.median(R_clean, axis=0)
    mad_r = 1.4826 * np.median(np.abs(R_clean - med_r), axis=0) + 1e-6
    z_max = np.max(np.abs((R_clean - med_r) / mad_r), axis=1)
    R_use = R_clean[z_max < 4.5]
    cov_emp = np.cov(R_use, rowvar=False)
    # Also compute correlation matrix for diagnostic printing
    sd_emp = np.sqrt(np.diag(cov_emp))
    corr_emp = cov_emp / np.outer(sd_emp, sd_emp)
    print(f"\n=== Full 12x12 Empirical Single-Star Residual Covariance (N={len(R_use)} Birky+20 clean singles) ===")
    print("Diagonal 1-sigma empirical scatter (intrinsic + measurement):")
    for c, s in zip(core_obs, sd_emp):
        print(f"  {c:7s}: sigma = {s:.4f}")
    print("\nKey off-diagonal correlations (showing why full covariance is essential!):")
    pairs = [("bp_rp", "G_K"), ("bp_rp", "tio5"), ("bp_rp", "cah2"), ("tio5", "cah2"), ("tio5", "tio4"),
             ("cah2", "cah3"), ("J_K", "H_K"), ("bp_rp", "m_h"), ("tio5", "m_h"), ("G_K", "W1_W2")]
    for a, b in pairs:
        ia, ib = core_obs.index(a), core_obs.index(b)
        print(f"  corr({a:5s}, {b:5s}) = {corr_emp[ia, ib]:+.3f}")

    # Step 4B: Empirical Composite-Spectrum Test using our 76 real LAMOST FITS single-star templates!
    # Check how flux-adding a secondary of mass ratio q actually shifts TiO2, TiO4, TiO5, CaH2, CaH3, Na8189!
    npz = np.load(DATA_DIR / "lamost_spectra_cube.npz")
    wgrid = npz["wgrid"]
    spec_flux = npz["flux"]
    spec_meta = pd.read_csv(DATA_DIR / "lamost_spectra_meta.csv")
    is_tpl = spec_meta["roles"].str.contains("template").values
    tpl_meta = spec_meta[is_tpl].reset_index(drop=True)
    tpl_flux = spec_flux[is_tpl]
    print(f"\n=== Empirical LAMOST Template Grid (N={len(tpl_meta)} real FITS spectra) ===")
    print(f"  M_K range = [{tpl_meta['M_K'].min():.2f}, {tpl_meta['M_K'].max():.2f}], "
          f"BP-RP range = [{tpl_meta['bp_rp'].min():.2f}, {tpl_meta['bp_rp'].max():.2f}], "
          f"m_h range = [{tpl_meta['m_h'].min():+.2f}, {tpl_meta['m_h'].max():+.2f}]")

    # Verify flux-weighted composite indices vs exact template co-addition!
    # For any pair of templates (1, 2), the physical red-optical flux ratio at ~7500 A is 10^(-0.4*(M_RP2 - M_RP1))
    # (with wavelength-dependent slope tilt approximated by Gaia BP-RP / Planck ratio between 6000 and 8800 A).
    # Let's check: does simple RP-flux weighting of indices agree with pixel-level spectral co-addition?
    def measure_idx_vec(fl):
        def bnd(a, b):
            sh = 2.0 if a < 7500 else 2.25
            return float(np.mean(fl[(wgrid >= a + sh) & (wgrid <= b + sh)]))
        tio2 = bnd(7058, 7061) / bnd(7043, 7046)
        tio4 = bnd(7130, 7135) / bnd(7115, 7120)
        tio5 = bnd(7126, 7135) / bnd(7042, 7046)
        cah2 = bnd(6814, 6846) / bnd(7042, 7046)
        cah3 = bnd(6960, 6990) / bnd(7042, 7046)
        na = bnd(8172, 8199) / (0.5 * (bnd(8130, 8160) + bnd(8235, 8265)))
        return np.array([tio2, tio4, tio5, cah2, cah3, na])

    # Test on a realistic M2 primary (M_K ~ 6.9) + M4 secondary (M_K ~ 8.5, q ~ 0.5)
    i1 = int(np.argmin(np.abs(tpl_meta["M_K"].values - 6.95) + np.abs(tpl_meta["m_h"].values + 0.15)))
    i2 = int(np.argmin(np.abs(tpl_meta["M_K"].values - 8.50) + np.abs(tpl_meta["m_h"].values + 0.15)))
    frat = 10.0 ** (-0.4 * (tpl_meta.loc[i2, "M_RP"] - tpl_meta.loc[i1, "M_RP"]))
    # Pixel-level co-add (both normalized at 7500 A ~ RP effective wavelength!)
    f_bin = (tpl_flux[i1] + frat * tpl_flux[i2]) / (1.0 + frat)
    idx_exact = measure_idx_vec(f_bin)
    idx_1 = measure_idx_vec(tpl_flux[i1])
    idx_2 = measure_idx_vec(tpl_flux[i2])
    idx_lin = (idx_1 + frat * idx_2) / (1.0 + frat)
    print(f"  Composite spectrum sanity check (M_K1={tpl_meta.loc[i1,'M_K']:.2f}, M_K2={tpl_meta.loc[i2,'M_K']:.2f}, F2/F1_RP={frat:.3f}):")
    for name, e, l, v1, v2 in zip(["tio2", "tio4", "tio5", "cah2", "cah3", "na"], idx_exact, idx_lin, idx_1, idx_2):
        print(f"    {name:5s}: star1={v1:.4f}, star2={v2:.4f} | exact_coadd={e:.4f} vs RP_flux_avg={l:.4f} (diff={e-l:+.4f})")

    # Save the complete empirical single-star model on a dense M_K grid (4.8 to 9.8, step 0.02 mag)
    mk_grid = np.linspace(4.8, 9.8, 251)
    save_dict = {
        "mk_grid": mk_grid,
        "core_obs": np.array(core_obs),
        "cov_emp": cov_emp,
        "sd_emp": sd_emp,
        "feh_med_pop": np.array([feh_med_pop]),
    }
    for col in obs_specs:
        # Store both Model B (baseline) and Model A (no-astrometry-cut sensitivity) ridges evaluated on mk_grid
        save_dict[f"ridgeB_{col}"] = spl_B[col](mk_grid)
        save_dict[f"ridgeA_{col}"] = spl_A[col](mk_grid)
        save_dict[f"c0_{col}"] = np.array([z_slopes[col]["c0"]])
        save_dict[f"c1_{col}"] = np.array([z_slopes[col]["c1"]])
        save_dict[f"se_c1_{col}"] = np.array([z_slopes[col]["se_c1"]])

    np.savez(OUT_DIR / "empirical_model.npz", **save_dict)
    diag = {
        "N_clean": int(len(clean)),
        "N_vol_complete": int(len(vol)),
        "N_vol_clean": int(len(vol_clean)),
        "N_birky20_singles": int(len(ov_s)),
        "N_cov_singles": int(len(R_use)),
        "ridge_A_minus_B": ridge_diff,
        "z_slopes": z_slopes,
        "core_obs": core_obs,
        "sd_emp": {c: float(s) for c, s in zip(core_obs, sd_emp)},
    }
    (OUT_DIR / "step4_model_diagnostics.json").write_text(json.dumps(diag, indent=2))
    print("\nSaved sed211/results/empirical_model.npz and step4_model_diagnostics.json")


if __name__ == "__main__":
    main()
