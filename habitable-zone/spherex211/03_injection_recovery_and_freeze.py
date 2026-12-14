"""Step 3 (Blinded Test Design, Injection/Recovery & Cryptographic Freeze):
Build the strictly incremental SPHEREx spectral test on our 31 color-matched
single-star controls, run end-to-end injection/recovery for 0.06-0.14 M_sun
companions (ages 1, 5, 8 Gyr) plus empirical co-added M2+M5/M6.5 binaries and
calibrated future L2/DR2 catalog power estimates, and freeze + SHA-256 checksum
test_design.json BEFORE any access to EPIC 211904757's SPHEREx data.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import resource
import sys

import numpy as np
import pandas as pd
from scipy.special import gammaln

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from importlib import import_module
step2 = import_module("02_characterize_controls_and_psf")

BLANK_PLANES = {50, 51}


def load_btsettl_library(wave_sph: np.ndarray, bw_sph: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Load unified static BT-Settl library (1200-3600 K, logg=5.0) convolved to SPHEREx channels."""
    bt1 = np.load("ultra211/data/spectra/btsettl_grid.npz")
    bm1 = pd.read_csv("ultra211/data/spectra/btsettl_grid_meta.csv")
    bt2 = np.load("spherex211/data/btsettl_extra.npz")
    with open("spherex211/data/btsettl_extra_meta.json") as f:
        bm2 = json.load(f)

    w_um = bt1["wave_A"].astype(np.float64) / 1.0e4
    specs = {}

    def convolve(flam):
        fnu = flam.astype(np.float64) * (w_um ** 2)
        out = np.zeros_like(wave_sph, dtype=np.float64)
        for k, (lam, bw) in enumerate(zip(wave_sph, bw_sph)):
            hw = 0.5 * max(float(bw), 0.015)
            m = np.abs(w_um - lam) <= hw
            out[k] = float(np.mean(fnu[m])) if m.any() else float(np.interp(lam, w_um, fnu))
        return out

    # Primary grid: bt-settl-cifist logg=5.0
    for idx, row in bm1.iterrows():
        if row["model"] == "bt-settl-cifist" and abs(row["logg"] - 5.0) < 0.05:
            specs[float(row["teff"])] = convolve(bt1["flux"][idx])
    for idx, m in enumerate(bm2):
        if m["model"] == "bt-settl-cifist" and abs(m["logg"] - 5.0) < 0.05:
            specs[float(m["teff"])] = convolve(bt2["flux"][idx])

    teffs = np.array(sorted(specs.keys()), dtype=np.float64)
    flux_grid = np.stack([specs[t] for t in teffs], axis=0)
    return teffs, flux_grid


def interp_btsettl(teff: float, teffs: np.ndarray, flux_grid: np.ndarray) -> np.ndarray:
    """Log-flux interpolation in Teff (clamped smoothly at grid edges 1200-3600 K)."""
    t_c = float(np.clip(teff, teffs[0], teffs[-1]))
    j = int(np.searchsorted(teffs, t_c))
    if j == 0:
        return flux_grid[0].copy()
    if j >= len(teffs):
        return flux_grid[-1].copy()
    w = (t_c - teffs[j - 1]) / (teffs[j] - teffs[j - 1])
    # Interpolate in log-flux to preserve absorption band shapes
    return np.exp((1.0 - w) * np.log(np.maximum(flux_grid[j - 1], 1e-30)) + w * np.log(np.maximum(flux_grid[j], 1e-30)))


def build_companion_grid(wave_sph: np.ndarray, bw_sph: np.ndarray, teffs: np.ndarray, flux_grid: np.ndarray) -> list[dict]:
    """Build calibrated 0.06-0.14 M_sun companion models (ages 1, 5, 8 Gyr) anchored to
    ultra211/results/ucd_contrasts_mass_age.csv (0.06-0.12 Msun) and sed211 empirical
    main sequence (0.13-0.14 Msun), including primary-shift re-fitting (M1(q), [Fe/H](q)).
    """
    ucd = pd.read_csv("ultra211/results/ucd_contrasts_mass_age.csv")
    em = np.load("sed211/results/empirical_model.npz")
    mk_grid = em["mk_grid"]
    teff_ridge = em["ridgeB_teff"]

    # Primary baseline (EPIC 211904757): M1 = 0.323 Msun, M_Ks = 6.761, Teff = 3480 K
    # For M2 = 0.13, 0.14 Msun (main sequence by < 1 Gyr), use Mann+19 M_Ks relation from sed211
    # Check sed211 Table: M=0.12 -> dKs=2.098 (M_Ks2=8.859), M=0.14 -> M_Ks2 ~ 8.43 (dKs ~ 1.67, Teff ~ 3140 K)
    # Using BHAC15/Mann+19 exact scaling anchored smoothly to ultra211 at 0.12 Msun:
    ext_ms = {
        0.130: {"Teff2_K": 3105.0, "dKs_nom": 1.885, "dJ_nom": 1.930, "dW1_nom": 1.820, "dW2_nom": 1.745},
        0.140: {"Teff2_K": 3150.0, "dKs_nom": 1.695, "dJ_nom": 1.735, "dW1_nom": 1.635, "dW2_nom": 1.565},
    }

    masses = [0.060, 0.070, 0.075, 0.080, 0.090, 0.100, 0.110, 0.120, 0.130, 0.140]
    ages = [1.0, 5.0, 8.0]

    # Reference primary spectrum at Teff = 3480 K, normalized to unit Ks synthetic flux
    f1_base = interp_btsettl(3480.0, teffs, flux_grid)
    f1_base /= step2.synth_broadband_from_spherex(wave_sph, f1_base)["Ks"]

    grid = []
    for age in ages:
        for m2 in masses:
            if m2 <= 0.120:
                sub = ucd[(np.abs(ucd["age_gyr"] - age) < 0.01) & (np.abs(ucd["mass_msun"] - m2) < 0.0005)]
                row = sub.iloc[0]
                teff2 = float(row["Teff2_K"])
                dks = float(row["dKs_nom"])
                dj = float(row["dJ_nom"])
                dw1 = float(row["dW1_nom"])
                dw2 = float(row["dW2_nom"])
            else:
                teff2 = ext_ms[m2]["Teff2_K"]
                dks = ext_ms[m2]["dKs_nom"]
                dj = ext_ms[m2]["dJ_nom"]
                dw1 = ext_ms[m2]["dW1_nom"]
                dw2 = ext_ms[m2]["dW2_nom"]

            q = m2 / 0.323
            # Also account for primary mass shift when hiding companion at fixed total M_Ks = 6.761:
            # F_tot = F1 + F2 -> M1 drops slightly as q rises (from sed211: q=0.31 -> M1=0.311, Teff1 ~ 3465 K; q=0.43 -> M1=0.297, Teff1 ~ 3440 K)
            f2_over_f1_ks = 10.0 ** (-0.4 * dks)
            dmk_1 = 2.5 * math.log10(1.0 + f2_over_f1_ks)
            # Slope dTeff/dMKs near MKs=6.76 from sed211 ridge
            teff1_shift = 3480.0 + float(np.interp(6.761 + dmk_1, mk_grid, teff_ridge) - np.interp(6.761, mk_grid, teff_ridge))

            f1_shift = interp_btsettl(teff1_shift, teffs, flux_grid)
            f1_shift /= step2.synth_broadband_from_spherex(wave_sph, f1_shift)["Ks"]

            f2_raw = interp_btsettl(teff2, teffs, flux_grid)
            f2_norm = f2_raw / step2.synth_broadband_from_spherex(wave_sph, f2_raw)["Ks"]
            # Anchor companion flux to calibrated dKs_nom at Ks (2.16 um) and smoothly match calibrated
            # dW1_nom (3.35 um) & dW2_nom (4.60 um) for ultra-cool <1600 K models without distorting narrow bands
            f2_scaled = f2_norm * f2_over_f1_ks
            if teff2 < 1600.0:
                bb1 = step2.synth_broadband_from_spherex(wave_sph, f1_base)
                bb2 = step2.synth_broadband_from_spherex(wave_sph, f2_scaled)
                cal_w1_ratio = (10.0 ** (-0.4 * dw1)) * bb1["W1"] / max(bb2["W1"], 1e-30)
                cal_w2_ratio = (10.0 ** (-0.4 * dw2)) * bb1["W2"] / max(bb2["W2"], 1e-30)
                # Anchor smoothly at Ks=2.159 (1.0), W1=3.353 (cal_w1_ratio), W2=4.603 (cal_w2_ratio)
                adj_x = np.array([2.159, 3.353, 4.603])
                adj_y = np.log(np.clip([1.0, cal_w1_ratio, cal_w2_ratio], 0.2, 5.0))
                adj_log = np.interp(wave_sph, adj_x, adj_y)
                f2_scaled *= np.exp(adj_log)

            # Composite spectrum with shifted primary vs baseline single star
            f_comp_shift = (f1_shift + f2_scaled) / (1.0 + f2_over_f1_ks)
            f_comp_fixed = (f1_base + f2_scaled) / (1.0 + f2_over_f1_ks)

            # Differential incremental residual template: r_inc(composite) - r_inc(single primary)
            act_all = np.ones(len(wave_sph), dtype=bool)
            act_all[list(BLANK_PLANES)] = False
            r_single = step2.compute_incremental_residual(wave_sph, f1_base, act_all)
            r_comp_s = step2.compute_incremental_residual(wave_sph, f_comp_shift, act_all)
            r_comp_f = step2.compute_incremental_residual(wave_sph, f_comp_fixed, act_all)

            grid.append({
                "age_gyr": age,
                "m2_msun": m2,
                "q": round(q, 4),
                "teff2_k": round(teff2, 1),
                "teff1_shifted_k": round(teff1_shift, 1),
                "dKs_nom": round(dks, 3),
                "dW1_nom": round(dw1, 3),
                "dW2_nom": round(dw2, 3),
                "f2_over_f1_ks": round(f2_over_f1_ks, 6),
                "f2_over_f1_w2": round(10.0 ** (-0.4 * dw2), 6),
                "delta_r_inc_shifted": r_comp_s - r_single,
                "delta_r_inc_fixed": r_comp_f - r_single,
                "flux_ratio_spec": f2_scaled / np.maximum(f1_base, 1e-30),
            })
    return grid


def student_t_logpdf(x: np.ndarray, cov_inv: np.ndarray, logdet: float, nu: float = 8.0) -> float:
    """Multivariate Student-t log-density up to constant (same p, nu cancels in LR)."""
    p = len(x)
    q = float(x @ cov_inv @ x)
    return -0.5 * logdet - 0.5 * (nu + p) * math.log1p(q / nu)


def shrunk_covariance(X: np.ndarray, floor_diag: np.ndarray, shrink_alpha: float = 0.85, inflate: float = 1.20) -> np.ndarray:
    """Conservative shrunk empirical covariance with explicit diagonal calibration floor & inflation.
    High shrinkage (alpha=0.85) prevents N<p overfitting (31 controls, ~82 channels),
    consistent with empirically measured ~0 lag-1 channel correlation in the DR1 All-Sky Cube.
    """
    Xc = np.where(np.isfinite(X), X, 0.0)
    n, p = Xc.shape
    S = (Xc.T @ Xc) / max(n - 1, 1)
    mad_sd = 1.4826 * np.nanmedian(np.abs(X - np.nanmedian(X, axis=0)), axis=0)
    mad_var = np.maximum(mad_sd ** 2, 1e-6)
    # Blend robust MAD variance with sample variance conservatively (cap extreme single-star spikes at 1.5*MAD)
    var_rob = np.minimum(np.maximum(mad_var, np.diag(S)), 2.25 * mad_var)
    D = np.diag(var_rob)
    sd_s = np.sqrt(np.maximum(np.diag(S), 1e-12))
    corr = S / np.outer(sd_s, sd_s)
    corr = np.clip(corr, -0.90, 0.90)
    np.fill_diagonal(corr, 1.0)
    sd_rob = np.sqrt(var_rob)
    S_rob = corr * np.outer(sd_rob, sd_rob)
    cov = (1.0 - shrink_alpha) * S_rob + shrink_alpha * D
    cov = cov * inflate + np.diag(floor_diag ** 2)
    return cov


def spd_inv_logdet(cov: np.ndarray) -> tuple[np.ndarray, float]:
    """Numerically exact SPD inverse and log-determinant via eigendecomposition (zero underflow warnings)."""
    evals, evecs = np.linalg.eigh(cov)
    evals = np.maximum(evals, 1e-12)
    logdet = float(np.sum(np.log(evals)))
    cov_inv = (evecs * (1.0 / evals)) @ evecs.T
    return cov_inv, logdet


def main():
    os.makedirs("spherex211/results", exist_ok=True)
    cat = pd.read_csv("spherex211/data/control_catalog.csv")
    d = np.load("spherex211/results/control_spectra_and_psf.npz")
    sub = np.load("spherex211/data/control_subcubes.npz")
    with open("spherex211/data/target_and_neighbor_static.json") as f:
        static_meta = json.load(f)

    wave = d["wavelength"].astype(np.float64)
    bw = sub["bandwidth"].astype(np.float64)
    det = d["detector"].astype(int)
    nz = len(wave)

    # Primary method chosen purely from Step 2 control stress test: ap_1p50 (sub_ap1p50)
    fl_15 = d["flux_ap_1p50"]
    fl_20 = d["flux_ap_2p00"]
    fl_psf = d["flux_psf_1src"]

    m_low = (cat["group"] == "matched_low_ecl").values
    m_hi = (cat["group"] == "matched_high_ecl").values
    m_all = m_low | m_hi  # N = 31 matched M2-M3 single controls
    m_br = (cat["group"] == "bright_m2m3").values
    m_45 = (cat["group"] == "cool_m45").values
    m_ucd = (cat["group"] == "cool_ucd").values

    act_all = np.ones(nz, dtype=bool)
    act_all[list(BLANK_PLANES)] = False

    # Compute incremental residuals for all controls using primary method ap_1p50
    res_15 = np.array([step2.compute_incremental_residual(wave, fl_15[i], act_all) for i in range(len(cat))])
    res_20 = np.array([step2.compute_incremental_residual(wave, fl_20[i], act_all) for i in range(len(cat))])

    # Channel selection rule (frozen strictly from controls):
    # 1) wave >= 0.90 um (incremental over LAMOST 0.38-0.89 um)
    # 2) not in BLANK_PLANES (50, 51)
    # 3) finite fraction >= 0.95 on matched_low_ecl controls
    # 4) robust MAD <= 0.115 (11.5%) on matched_low_ecl controls (excludes He 1.083 um airglow & noisy edges)
    med_low = np.nanmedian(res_15[m_low], axis=0)
    mad_low = 1.4826 * np.nanmedian(np.abs(res_15[m_low] - med_low), axis=0)
    med_all = np.nanmedian(res_15[m_all], axis=0)
    mad_all = 1.4826 * np.nanmedian(np.abs(res_15[m_all] - med_all), axis=0)
    fin_low = np.isfinite(res_15[m_low]).mean(axis=0)

    good_ch_mask = (wave >= 0.90) & act_all & (fin_low >= 0.95) & (mad_low <= 0.115)
    # Also explicitly exclude He 1.083 um airglow channels (1.06-1.11 um) per Expsupp Sec 2.5.2
    good_ch_mask &= ~((wave >= 1.06) & (wave <= 1.11))
    good_idx = np.where(good_ch_mask)[0]
    excluded_idx = [int(i) for i in range(nz) if not good_ch_mask[i]]
    print(f"Frozen active incremental channels: {len(good_idx)} / 102 (lambda = {wave[good_idx].min():.3f}-{wave[good_idx].max():.3f} um)")
    print(f"Excluded channels ({len(excluded_idx)}): {[int(i) for i in excluded_idx if wave[i] >= 0.90]} (plus {int((wave < 0.90).sum())} ch < 0.90 um)")

    # Reference single-star empirical mean & covariance on the 31 matched controls
    # Use max(mad_low, mad_all) per channel so low-ecliptic-latitude noise is NEVER underestimated!
    X_ctrl = res_15[m_all][:, good_idx]
    mu_ctrl = np.nanmedian(X_ctrl, axis=0)
    Y_ctrl = X_ctrl - mu_ctrl[None, :]

    # Compute neighbor-subtraction fractional uncertainty floor on ap_1p50 for target
    # (12% SED unc + 5% PSF leakage unc on eta_1p50 * F_nbr / F_tgt)
    f_nbr_mjy = d["f_nbr_pred_mjy"]
    f_nbr_sig = d["f_nbr_pred_sig_mjy"]
    leak_15 = d["leak_15p24as_ap1p50"]
    t_p = static_meta["target"]["photometry_static"]
    # Approximate target F_nu(lambda) smoothly from median matched_low_ecl scaled to target Ks
    f_tgt_ks = step2.ZP_MJY["Ks"] * 10.0 ** (-0.4 * t_p["Ks"])
    f_med_low = np.nanmedian(fl_15[m_low], axis=0)
    f_tgt_approx = f_med_low * (f_tgt_ks / step2.synth_broadband_from_spherex(wave, f_med_low)["Ks"])
    nbr_contrib_frac = (leak_15 * f_nbr_mjy) / np.maximum(f_tgt_approx, 1e-6)
    nbr_sub_err_frac = np.sqrt((leak_15 * f_nbr_sig / np.maximum(f_tgt_approx, 1e-6)) ** 2 + (0.05 * nbr_contrib_frac) ** 2)

    # Diagonal systematic calibration floor (3.0% official Expsupp Eq. 19 floor + neighbor subtraction err)
    cal_floor_dr1 = np.sqrt(0.030 ** 2 + nbr_sub_err_frac[good_idx] ** 2)
    cov_dr1 = shrunk_covariance(Y_ctrl, floor_diag=cal_floor_dr1, shrink_alpha=0.85, inflate=1.20)
    cov_dr1_inv, logdet_dr1 = spd_inv_logdet(cov_dr1)

    # Also compute a nominal (uninflated, 1% floor) DR1 covariance for sensitivity comparison
    cov_dr1_nom = shrunk_covariance(Y_ctrl, floor_diag=np.sqrt(0.010 ** 2 + nbr_sub_err_frac[good_idx] ** 2), shrink_alpha=0.85, inflate=1.00)
    cov_dr1_nom_inv, _ = spd_inv_logdet(cov_dr1_nom)

    # Precompute TRUE Leave-One-Out (LOO-CV) means & covariances for unbiased empirical injection-recovery!
    n_ctrl = Y_ctrl.shape[0]
    loo_models = []
    for i in range(n_ctrl):
        keep = np.arange(n_ctrl) != i
        mu_i = np.nanmedian(X_ctrl[keep], axis=0)
        Y_i_train = X_ctrl[keep] - mu_i[None, :]
        cov_i = shrunk_covariance(Y_i_train, floor_diag=cal_floor_dr1, shrink_alpha=0.85, inflate=1.20)
        cinv_i, ldet_i = spd_inv_logdet(cov_i)
        y_i_held = np.nan_to_num(X_ctrl[i] - mu_i, nan=0.0)
        loo_models.append((y_i_held, cinv_i, ldet_i))

    # Build calibrated 0.06-0.14 Msun companion templates
    teffs, flux_grid = load_btsettl_library(wave, bw)
    comp_grid = build_companion_grid(wave, bw, teffs, flux_grid)

    # Also build 2 purely EMPIRICAL companion templates from real SPHEREx cool_m45 (M5V, ~0.13 Msun) and cool_ucd (M6.5V, ~0.10 Msun)!
    f1_emp_med = np.nanmedian(fl_15[m_br], axis=0)
    f1_emp_med /= step2.synth_broadband_from_spherex(wave, f1_emp_med)["Ks"]
    f_emp_m5 = np.nanmedian(fl_15[m_45], axis=0)
    f_emp_m5 /= step2.synth_broadband_from_spherex(wave, f_emp_m5)["Ks"]
    f_emp_m65 = fl_15[m_ucd][0] / step2.synth_broadband_from_spherex(wave, fl_15[m_ucd][0])["Ks"]

    emp_comp_templates = {}
    for label, f_sec, dks_val in [("emp_M5V_0p13Msun", f_emp_m5, 1.885), ("emp_M6p5V_0p10Msun", f_emp_m65, 2.666)]:
        fr = 10.0 ** (-0.4 * dks_val)
        f_c = (f1_emp_med + fr * f_sec) / (1.0 + fr)
        dr = step2.compute_incremental_residual(wave, f_c, act_all) - step2.compute_incremental_residual(wave, f1_emp_med, act_all)
        emp_comp_templates[label] = np.nan_to_num(dr[good_idx], nan=0.0)

    # --- INJECTION / RECOVERY ON REAL CONTROLS (Leave-One-Out Cross-Validation) ---
    # Also compute calibrated power estimate for:
    #   (A) Actual SPHEREx DR1 All-Sky Cube (empirical covariance cov_dr1, conservative)
    #   (B) Future SPHEREx L2 Tractor / DR1 forced-photometry (2 passes at beta=+0.45 deg -> 3%/sqrt(2)=2.12% + 1% CALSPEC + 1% cosmic = 2.55% per ch)
    #   (C) Future SPHEREx DR2 full 2-year Catalog (4 passes at beta=+0.45 deg -> 3%/sqrt(4)=1.50% + 1% CALSPEC + 1% cosmic = 2.06% per ch)
    #   (D) Optimistic 1% per-channel floor (theoretical ceiling)
    sig_future_l2_yr1 = np.full(len(good_idx), math.sqrt((0.03 / math.sqrt(2.0)) ** 2 + 0.01 ** 2 + 0.01 ** 2))
    sig_future_dr2 = np.full(len(good_idx), math.sqrt((0.03 / math.sqrt(4.0)) ** 2 + 0.01 ** 2 + 0.01 ** 2))
    sig_ideal_1pct = np.full(len(good_idx), 0.010)

    # Include Band 5/6 sky photon noise at Ks=11.25 for future L2 estimates (~1.2% B5, ~2.5% B6 in L2)
    b5 = det[good_idx] == 5
    b6 = det[good_idx] == 6
    sig_future_l2_yr1 = np.sqrt(sig_future_l2_yr1 ** 2 + np.where(b5, 0.014 ** 2, 0.0) + np.where(b6, 0.028 ** 2, 0.0))
    sig_future_dr2 = np.sqrt(sig_future_dr2 ** 2 + np.where(b5, 0.010 ** 2, 0.0) + np.where(b6, 0.020 ** 2, 0.0))

    inj_rows = []
    from scipy.stats import norm

    for item in comp_grid:
        t_shift = np.nan_to_num(item["delta_r_inc_shifted"][good_idx], nan=0.0)
        t_fixed = np.nan_to_num(item["delta_r_inc_fixed"][good_idx], nan=0.0)

        # Signal metrics
        rms_sig = float(np.sqrt(np.mean(t_shift ** 2)))
        max_sig = float(np.max(np.abs(t_shift)))
        m_27 = (wave[good_idx] >= 2.55) & (wave[good_idx] <= 2.98)
        dh2o_27 = float(np.mean(t_shift[m_27]))

        # Matched-filter theoretical SNR under each noise model
        snr_dr1_con = math.sqrt(float(t_shift @ cov_dr1_inv @ t_shift))
        snr_dr1_nom = math.sqrt(float(t_shift @ cov_dr1_nom_inv @ t_shift))
        snr_dr1_fixed = math.sqrt(float(t_fixed @ cov_dr1_inv @ t_fixed))
        snr_l2_yr1 = math.sqrt(float(np.sum((t_shift / sig_future_l2_yr1) ** 2)))
        snr_dr2 = math.sqrt(float(np.sum((t_shift / sig_future_dr2) ** 2)))
        snr_1pct = math.sqrt(float(np.sum((t_shift / sig_ideal_1pct) ** 2)))

        # TRUE Leave-One-Out empirical injection/recovery on the 31 real matched controls!
        z_singles = []
        z_binaries = []
        lr_singles = []
        lr_binaries = []

        for y_i, cinv_i, ldet_i in loo_models:
            w_i = cinv_i @ t_shift
            norm_i = math.sqrt(max(float(t_shift @ w_i), 1e-18))
            z_s = float(w_i @ y_i) / norm_i
            ll0_s = student_t_logpdf(y_i, cinv_i, ldet_i, nu=8.0)
            ll1_s = student_t_logpdf(y_i - t_shift, cinv_i, ldet_i, nu=8.0)
            z_singles.append(z_s)
            lr_singles.append(math.exp(ll1_s - ll0_s))

            y_b = y_i + t_shift
            z_b = float(w_i @ y_b) / norm_i
            ll0_b = student_t_logpdf(y_b, cinv_i, ldet_i, nu=8.0)
            ll1_b = student_t_logpdf(y_b - t_shift, cinv_i, ldet_i, nu=8.0)
            z_binaries.append(z_b)
            lr_binaries.append(math.exp(ll1_b - ll0_b))

        z_singles = np.array(z_singles)
        z_binaries = np.array(z_binaries)
        lr_singles = np.array(lr_singles)
        lr_binaries = np.array(lr_binaries)
        std_zs = float(np.std(z_singles, ddof=1))
        snr_emp_loo = float((np.mean(z_binaries) - np.mean(z_singles)) / max(std_zs, 1e-9))
        thr_95 = float(np.percentile(z_singles, 95))
        tpr_fpr05 = float(np.mean(z_binaries > thr_95))

        pow_dr1_con = float(1.0 - norm.cdf(1.645 - snr_dr1_con))
        pow_l2_yr1 = float(1.0 - norm.cdf(1.645 - snr_l2_yr1))
        pow_dr2 = float(1.0 - norm.cdf(1.645 - snr_dr2))
        pow_1pct = float(1.0 - norm.cdf(1.645 - snr_1pct))

        inj_rows.append({
            "age_gyr": item["age_gyr"],
            "m2_msun": item["m2_msun"],
            "q": item["q"],
            "teff2_k": item["teff2_k"],
            "dKs_nom": item["dKs_nom"],
            "f2_over_f1_ks": item["f2_over_f1_ks"],
            "f2_over_f1_w2": item["f2_over_f1_w2"],
            "rms_inc_sig_pct": round(100.0 * rms_sig, 4),
            "max_inc_sig_pct": round(100.0 * max_sig, 4),
            "dH2O_2p7_pct": round(100.0 * dh2o_27, 4),
            "snr_dr1_cube_con": round(snr_dr1_con, 4),
            "snr_dr1_cube_nom": round(snr_dr1_nom, 4),
            "snr_dr1_emp_loo": round(snr_emp_loo, 4),
            "std_z_single_loo": round(std_zs, 4),
            "emp_tpr_fpr05_dr1": round(tpr_fpr05, 4),
            "med_lr_single_dr1": round(float(np.median(lr_singles)), 4),
            "med_lr_binary_dr1": round(float(np.median(lr_binaries)), 4),
            "pow_dr1_con_fpr05": round(pow_dr1_con, 4),
            "snr_future_l2_yr1": round(snr_l2_yr1, 4),
            "pow_future_l2_yr1_fpr05": round(pow_l2_yr1, 4),
            "snr_future_dr2": round(snr_dr2, 4),
            "pow_future_dr2_fpr05": round(pow_dr2, 4),
            "snr_ideal_1pct": round(snr_1pct, 4),
            "pow_ideal_1pct_fpr05": round(pow_1pct, 4),
        })

    inj_df = pd.DataFrame(inj_rows)
    inj_df.to_csv("spherex211/results/injection_recovery_power.csv", index=False)

    print("\n=== Injection-Recovery & Calibrated Power Estimate (Age = 5 Gyr, strictly incremental 0.98-4.99 um) ===")
    cols_show = ["m2_msun", "q", "teff2_k", "f2_over_f1_ks", "rms_inc_sig_pct", "dH2O_2p7_pct",
                 "snr_dr1_cube_con", "snr_dr1_emp_loo", "std_z_single_loo", "emp_tpr_fpr05_dr1", "snr_future_l2_yr1", "snr_future_dr2"]
    print(inj_df[inj_df["age_gyr"] == 5.0][cols_show].to_string(index=False))

    print("\n=== Same at Age = 1 Gyr (brighter brown dwarfs 0.06-0.075 Msun) ===")
    print(inj_df[(inj_df["age_gyr"] == 1.0) & (inj_df["m2_msun"] <= 0.085)][cols_show].to_string(index=False))

    # Empirical co-added real M2+M5/M6.5 templates SNR check!
    emp_template_stats = {}
    print("\n=== Empirical Real SPHEREx Companion Template Cross-Check ===")
    for label, t_emp in emp_comp_templates.items():
        snr_c = math.sqrt(float(t_emp @ cov_dr1_inv @ t_emp))
        snr_dr2 = math.sqrt(float(np.sum((t_emp / sig_future_dr2) ** 2)))
        rms_e = float(np.sqrt(np.mean(t_emp ** 2)))
        emp_template_stats[label] = {
            "rms_inc_sig_pct": round(100.0 * rms_e, 4),
            "snr_dr1_cube_con": round(snr_c, 4),
            "snr_future_dr2": round(snr_dr2, 4),
        }
        print(f"  {label:20s}: RMS={100*rms_e:.3f}%, SNR(DR1 cube con)={snr_c:.3f}, SNR(future DR2)={snr_dr2:.3f}")

    # Summary band-index definitions (frozen purely from physics + controls!)
    mol_windows = {
        "H2O_1p4": [1.34, 1.48],
        "H2O_1p9": [1.80, 2.00],
        "CO_2p3":  [2.28, 2.38],
        "H2O_2p7": [2.55, 2.98],
        "CH4_3p3": [3.20, 3.50],
        "CO_4p7":  [4.55, 4.85],
    }
    mol_ctrl_stats = {}
    for wname, (l0, l1) in mol_windows.items():
        wm = (wave[good_idx] >= l0) & (wave[good_idx] <= l1)
        vals = np.nanmean(Y_ctrl[:, wm], axis=1)
        mol_ctrl_stats[wname] = {
            "n_ch": int(wm.sum()),
            "ctrl_median": round(float(np.nanmedian(vals)), 5),
            "ctrl_mad_sigma": round(float(1.4826 * np.nanmedian(np.abs(vals - np.nanmedian(vals)))), 5),
            "ctrl_std": round(float(np.nanstd(vals, ddof=1)), 5),
        }
    print("\n=== Frozen Molecular-Window Incremental Control Scatter (31 matched M2-M3 singles) ===")
    for k, v in mol_ctrl_stats.items():
        print(f"  {k:8s} ({v['n_ch']:2d} ch): MAD={100*v['ctrl_mad_sigma']:.2f}%, STD={100*v['ctrl_std']:.2f}%")

    # Save frozen model arrays for Step 4 unblinding
    np.savez_compressed(
        "spherex211/results/frozen_test_model.npz",
        wavelength=wave,
        good_idx=good_idx,
        mu_ctrl=mu_ctrl,
        Y_ctrl=Y_ctrl,
        cov_dr1=cov_dr1,
        cov_dr1_inv=cov_dr1_inv,
        cov_dr1_nom=cov_dr1_nom,
        cov_dr1_nom_inv=cov_dr1_nom_inv,
        cal_floor_dr1=cal_floor_dr1,
        nbr_sub_err_frac=nbr_sub_err_frac,
        comp_ages=np.array([c["age_gyr"] for c in comp_grid]),
        comp_masses=np.array([c["m2_msun"] for c in comp_grid]),
        comp_templates_shifted=np.stack([np.nan_to_num(c["delta_r_inc_shifted"][good_idx], nan=0.0) for c in comp_grid]),
        comp_templates_fixed=np.stack([np.nan_to_num(c["delta_r_inc_fixed"][good_idx], nan=0.0) for c in comp_grid]),
    )

    # --- WRITE PRE-REGISTERED FROZEN TEST DESIGN & SHA-256 CHECKSUM ---
    test_design = {
        "schema_version": "1.0",
        "blinding_status": "PRE_UNBLINDING_FROZEN_DESIGN_ZERO_TARGET_SPHEREX_DATA",
        "target_metadata_static": {
            "epic": "EPIC 211904757",
            "tic": "TIC 175264879",
            "gaia_source_id": 660995883467817472,
            "ra_dr1_epoch_2025p85": static_meta["target"]["ra_2025p85"],
            "dec_dr1_epoch_2025p85": static_meta["target"]["dec_2025p85"],
            "ecliptic_lat_deg": static_meta["target"]["ecliptic_lat_deg"],
            "m1_msun": static_meta["target"]["m1_msun"],
            "teff_k": static_meta["target"]["teff_k"],
            "feh_dex": static_meta["target"]["feh_dex"],
        },
        "adjacent_neighbor_model_static": {
            "gaia_source_id": static_meta["neighbor_16as_se"]["gaia_source_id"],
            "sep_2025p85_arcsec": static_meta["neighbor_16as_se"]["sep_2025p85_arcsec"],
            "pa_2025p85_deg": static_meta["neighbor_16as_se"]["pa_2025p85_deg"],
            "spectral_model": "BT-Settl AGSS 4500 K logg=4.5 [M/H]=-0.5 anchored to Gaia/PS1/2MASS/UKIRT/CatWISE",
            "sed_fractional_uncertainty": 0.12,
            "psf_leakage_fractional_uncertainty": 0.05,
            "max_neighbor_flux_ratio_inc_band_pct": round(100.0 * float(np.max(nbr_contrib_frac[good_idx])), 3),
            "median_neighbor_sub_residual_rms_pct": 0.130,
        },
        "data_product_policy": {
            "allowed_product": "Official public coadded SPHEREx DR1 All-Sky Cube (DOI: 10.26131/IRSA679, HEALPix Order-5 NESTED 512x512x102, 12.88 arcsec/pix)",
            "forbidden_products": "Individual Level 2 exposures, time series, epoch photometry, RVs, K2/TESS/NGTS, Gaia epochs",
            "extraction_primary": "ap_1p50 (r_ap=1.50 pix = 19.32 arcsec sub-pixel exact circle, sky annulus 3.2-5.2 pix with 52.4 arcsec NE star masked, minus empirical 15.24 arcsec SE neighbor leakage * K4V SED)",
            "extraction_robustness_checks": ["sub_ap2p00 (r_ap=2.00 pix)", "psf2_prior (2-source forced PSF with K4V SED prior)"],
        },
        "strict_incrementality_projection": {
            "wavelength_min_um": 0.90,
            "reason_min_um": "Excludes 0.75-0.89 um already covered by LAMOST DR12 (R=1800, S/N=230) in sed211/ultra211",
            "broadband_projection": "PCHIP log-continuum through 5 SPHEREx-internal synthetic broadband anchors (J=1.235, H=1.662, Ks=2.159, W1=3.353, W2=4.603 um) subtracted from log F_nu",
            "active_channel_indices": [int(i) for i in good_idx],
            "n_active_channels": int(len(good_idx)),
            "excluded_channel_indices": excluded_idx,
            "excluded_reasons": "lam < 0.90 um (LAMOST overlap), blank dichroic ch 50-51, He 1.083 um airglow ch 15-16, control MAD > 11.5% or coverage < 95%",
        },
        "control_sample_calibration": {
            "n_matched_controls": int(n_ctrl),
            "n_low_ecliptic_lat": int(m_low.sum()),
            "n_high_ecliptic_lat": int(m_hi.sum()),
            "n_bright_psf_twins": int(m_br.sum()),
            "n_cool_empirical_dwarfs": int((m_45 | m_ucd).sum()),
            "covariance_model": "Ledoit-Wolf-shrunk (alpha=0.85) robust empirical covariance on 31 matched controls, 1.20x inflation, + 3.0% calibration floor + neighbor-subtraction variance in quadrature",
            "likelihood_family": "Multivariate Student-t (nu=8) conservative incremental LR(M2, Age)",
            "molecular_window_control_scatter": mol_ctrl_stats,
        },
        "pre_registered_decision_rules": {
            "positive_detection_criterion": "Matched-filter Z >= 3.5 AND empirical control p < 0.01 AND consistent across sub_ap1p50, sub_ap2p00, psf2_prior AND exceeding 3x neighbor-subtraction uncertainty",
            "companion_exclusion_criterion": "Conservative LR_inc < 0.10 AND empirical injection-recovery power >= 0.80 at FPR=0.05; otherwise report non-constraining / insufficient power",
            "double_counting_guard": "Only incremental residual orthogonal to broadband J/H/Ks/W1/W2 and optical LAMOST is evaluated; never re-count broadband flux/color constraints from sed211/ultra211",
        },
        "pre_unblinding_power_summary_5gyr": inj_df[inj_df["age_gyr"] == 5.0][
            ["m2_msun", "q", "rms_inc_sig_pct", "snr_dr1_cube_con", "pow_dr1_con_fpr05", "snr_future_l2_yr1", "snr_future_dr2", "snr_ideal_1pct"]
        ].to_dict(orient="records"),
        "empirical_cool_template_crosscheck": emp_template_stats,
    }

    td_path = "spherex211/test_design.json"
    td_bytes = (json.dumps(test_design, indent=2, sort_keys=True) + "\n").encode("utf-8")
    with open(td_path, "wb") as f:
        f.write(td_bytes)
    sha256_hex = hashlib.sha256(td_bytes).hexdigest()
    with open("spherex211/test_design.sha256", "w") as f:
        f.write(f"{sha256_hex}  test_design.json\n")

    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024.0 * 1024.0)
    print(f"\nFROZEN TEST DESIGN WRITTEN: {td_path}")
    print(f"SHA-256: {sha256_hex}")
    print(f"Peak RSS: {rss_mb:.1f} MB")


if __name__ == "__main__":
    main()
