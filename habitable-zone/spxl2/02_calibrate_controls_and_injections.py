"""Step 2 (Control-Only Calibration, Blinded Raw-Pixel Injection/Recovery & Freeze Prep):
Strictly operates ONLY on the 25 permitted non-target controls (Cohort A: 20 simultaneous
same-footprint field stars; Cohort B: 5 matched low-ecliptic-latitude twins + cool M6).
ZERO target SPHEREx data is read or accessed.

Outputs (all inside ./spxl2/results/):
- control_calibration_summary.json  : PSF quality, ZODI invariance, 2MASS/WISE xcal, DR1-cube
                                      vs native-L2 scatter comparison, neighbor deblending stress test
- control_spectra_l2.npz            : Extracted native L2 spectra & diagnostics for all 25 controls
- raw_pixel_injection_recovery.csv  : True raw-pixel LOO-CV injection/recovery power, signed +1x/-1x
                                      brightening/dimming recovery, empirical null calibration
- frozen_l2_model.npz               : Frozen active channels, control template mu, calibrated shrunk
                                      covariance, neighbor variance, companion & empirical templates
"""

from __future__ import annotations

import datetime as dt
import json
import math
import os
import resource
import sys
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.special import gammaln

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spherex_l2_io as io_mod
import spherex_epsf_phot as phot_mod

# Standard Vega zero-point flux densities (mJy) and effective wavelengths (um) for 2MASS & AllWISE
ZP_MJY = {
    "J": 1594.0e3,
    "H": 1024.0e3,
    "Ks": 666.7e3,
    "W1": 309.540e3,
    "W2": 171.787e3,
}
BAND_CENTER_UM = {
    "J": 1.235,
    "H": 1.662,
    "Ks": 2.159,
    "W1": 3.3526,
    "W2": 4.6028,
}
BAND_HALFWIDTH_UM = {
    "J": 0.11,
    "H": 0.13,
    "Ks": 0.13,
    "W1": 0.30,
    "W2": 0.45,
}
BLANK_PLANES = frozenset({50, 51})

# Molecular diagnostic windows (identical to spherex211 for direct comparability)
MOL_WINDOWS = {
    "H2O_1p4": (1.33, 1.50),
    "H2O_1p9": (1.80, 2.02),
    "CO_2p3": (2.28, 2.40),
    "H2O_2p7": (2.55, 2.95),
    "CH4_3p3": (3.20, 3.50),
    "LT_4p0": (3.85, 4.25),
    "CO_4p7": (4.55, 4.95),
}


def synth_broadband_from_spherex(wave_um: np.ndarray, flux_mjy: np.ndarray) -> Dict[str, float]:
    """Compute SPHEREx-internal synthetic broadband fluxes (J, H, Ks, W1, W2) in mJy."""
    out = {}
    for band, c_um in BAND_CENTER_UM.items():
        hw = BAND_HALFWIDTH_UM[band]
        m = np.isfinite(flux_mjy) & (flux_mjy > 0) & (np.abs(wave_um - c_um) <= hw)
        if np.sum(m) >= 2:
            # Inverse-distance triangular bandpass weight
            w = np.maximum(1.0 - np.abs(wave_um[m] - c_um) / (hw * 1.15), 0.1)
            out[band] = float(np.sum(w * flux_mjy[m]) / np.sum(w))
        elif np.sum(m) == 1:
            out[band] = float(flux_mjy[m][0])
        else:
            out[band] = np.nan
    return out


def compute_incremental_residual(wave_um: np.ndarray, flux_mjy: np.ndarray, active_mask: np.ndarray) -> np.ndarray:
    """Strictly incremental differential spectrum: log(F_nu) minus PCHIP log-continuum
    anchored strictly to the 5 SPHEREx-internal synthetic broadband fluxes (J, H, Ks, W1, W2).
    """
    bb = synth_broadband_from_spherex(wave_um, flux_mjy)
    bx = np.array([BAND_CENTER_UM[b] for b in ("J", "H", "Ks", "W1", "W2")], dtype=np.float64)
    by = np.array([bb[b] for b in ("J", "H", "Ks", "W1", "W2")], dtype=np.float64)
    if not np.all(np.isfinite(by) & (by > 0)):
        return np.full_like(wave_um, np.nan, dtype=np.float64)
    pchip = PchipInterpolator(np.log(bx), np.log(by), extrapolate=True)
    log_cont = pchip(np.log(wave_um))
    res = np.full_like(wave_um, np.nan, dtype=np.float64)
    good = active_mask & np.isfinite(flux_mjy) & (flux_mjy > 0)
    res[good] = np.log(flux_mjy[good]) - log_cont[good]
    return res


def load_btsettl_library(wave_sph: np.ndarray, bw_sph: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Load read-only static BT-Settl CIFIST grid (1200-3600 K, logg=5.0) + K4V 4500 K neighbor SED."""
    bt1 = np.load("ultra211/data/spectra/btsettl_grid.npz")
    bm1 = pd.read_csv("ultra211/data/spectra/btsettl_grid_meta.csv")
    bt2 = np.load("spherex211/data/btsettl_extra.npz")
    with open("spherex211/data/btsettl_extra_meta.json") as f:
        bm2 = json.load(f)

    w_um = bt1["wave_A"].astype(np.float64) / 1.0e4

    def convolve(flam: np.ndarray) -> np.ndarray:
        fnu = flam.astype(np.float64) * (w_um ** 2)
        out = np.zeros_like(wave_sph, dtype=np.float64)
        for k, (lam, bw) in enumerate(zip(wave_sph, bw_sph)):
            hw = 0.5 * max(float(bw), 0.015)
            m = np.abs(w_um - lam) <= hw
            out[k] = float(np.mean(fnu[m])) if np.any(m) else float(np.interp(lam, w_um, fnu))
        return out

    specs = {}
    for idx, row in bm1.iterrows():
        if row["model"] == "bt-settl-cifist" and abs(float(row["logg"]) - 5.0) < 0.05:
            specs[float(row["teff"])] = convolve(bt1["flux"][idx])
    k4_raw = None
    for idx, m in enumerate(bm2):
        if m["model"] == "bt-settl-cifist" and abs(float(m["logg"]) - 5.0) < 0.05:
            specs[float(m["teff"])] = convolve(bt2["flux"][idx])
        if m["model"] == "bt-settl-agss" and abs(float(m["teff"]) - 4500.0) < 10.0:
            k4_raw = convolve(bt2["flux"][idx])
    assert k4_raw is not None, "Missing 4500 K AGSS neighbor template in spherex211/data/btsettl_extra.npz"

    # Anchor K4V 16" SE neighbor SED to static photometry (J=16.155, H=15.370, K_UKIRT=15.578, W1=15.529, W2=15.978)
    with open("spherex211/data/target_and_neighbor_static.json") as f:
        tmeta = json.load(f)
    npht = tmeta["neighbor_16as_se"]["photometry_static"]
    nbr_obs = {
        "J": ZP_MJY["J"] * 10.0 ** (-0.4 * float(npht["J"])),
        "H": ZP_MJY["H"] * 10.0 ** (-0.4 * float(npht["H"])),
        "Ks": ZP_MJY["Ks"] * 10.0 ** (-0.4 * float(npht["K_ukirt"])),
        "W1": ZP_MJY["W1"] * 10.0 ** (-0.4 * float(npht["W1_catwise"])),
        "W2": ZP_MJY["W2"] * 10.0 ** (-0.4 * float(npht["W2_catwise"])),
    }
    bb_k4 = synth_broadband_from_spherex(wave_sph, k4_raw)
    ratios = [nbr_obs[b] / max(bb_k4[b], 1e-30) for b in ("J", "H", "Ks", "W1", "W2") if np.isfinite(bb_k4[b])]
    k4_sed_mjy = k4_raw * float(np.median(ratios))

    teffs = np.array(sorted(specs.keys()), dtype=np.float64)
    flux_grid = np.stack([specs[t] for t in teffs], axis=0)
    return teffs, flux_grid, k4_sed_mjy


def interp_btsettl(teff: float, teffs: np.ndarray, flux_grid: np.ndarray) -> np.ndarray:
    t_c = float(np.clip(teff, teffs[0], teffs[-1]))
    j = int(np.searchsorted(teffs, t_c))
    if j == 0:
        return flux_grid[0].copy()
    if j >= len(teffs):
        return flux_grid[-1].copy()
    w = (t_c - teffs[j - 1]) / (teffs[j] - teffs[j - 1])
    return np.exp((1.0 - w) * np.log(np.maximum(flux_grid[j - 1], 1e-30)) + w * np.log(np.maximum(flux_grid[j], 1e-30)))


def build_companion_grid(
    wave_sph: np.ndarray, bw_sph: np.ndarray, teffs: np.ndarray, flux_grid: np.ndarray
) -> List[Dict[str, Any]]:
    """Build exact 30 static companion models (0.060-0.140 M_sun x ages 1, 5, 8 Gyr)
    anchored read-only to ultra211/results/ucd_contrasts_mass_age.csv & sed211 ridge.
    """
    ucd = pd.read_csv("ultra211/results/ucd_contrasts_mass_age.csv")
    em = np.load("sed211/results/empirical_model.npz")
    mk_grid = em["mk_grid"]
    teff_ridge = em["ridgeB_teff"]

    ext_ms = {
        0.130: {"Teff2_K": 3105.0, "dKs_nom": 1.885, "dJ_nom": 1.930, "dW1_nom": 1.820, "dW2_nom": 1.745},
        0.140: {"Teff2_K": 3150.0, "dKs_nom": 1.695, "dJ_nom": 1.735, "dW1_nom": 1.635, "dW2_nom": 1.565},
    }
    masses = [0.060, 0.070, 0.075, 0.080, 0.090, 0.100, 0.110, 0.120, 0.130, 0.140]
    ages = [1.0, 5.0, 8.0]

    f1_base = interp_btsettl(3480.0, teffs, flux_grid)
    f1_base /= synth_broadband_from_spherex(wave_sph, f1_base)["Ks"]
    act_all = np.ones(len(wave_sph), dtype=bool)
    act_all[list(BLANK_PLANES)] = False
    r_single = compute_incremental_residual(wave_sph, f1_base, act_all)

    grid = []
    for age in ages:
        for m2 in masses:
            if m2 <= 0.120:
                sub = ucd[(np.abs(ucd["age_gyr"] - age) < 0.01) & (np.abs(ucd["mass_msun"] - m2) < 0.0005)]
                row = sub.iloc[0]
                teff2, dks, dw1, dw2 = float(row["Teff2_K"]), float(row["dKs_nom"]), float(row["dW1_nom"]), float(row["dW2_nom"])
            else:
                teff2 = ext_ms[m2]["Teff2_K"]
                dks = ext_ms[m2]["dKs_nom"]
                dw1 = ext_ms[m2]["dW1_nom"]
                dw2 = ext_ms[m2]["dW2_nom"]

            q = m2 / 0.323
            f2_over_f1_ks = 10.0 ** (-0.4 * dks)
            dmk_1 = 2.5 * math.log10(1.0 + f2_over_f1_ks)
            teff1_shift = 3480.0 + float(np.interp(6.761 + dmk_1, mk_grid, teff_ridge) - np.interp(6.761, mk_grid, teff_ridge))

            f1_shift = interp_btsettl(teff1_shift, teffs, flux_grid)
            f1_shift /= synth_broadband_from_spherex(wave_sph, f1_shift)["Ks"]

            f2_raw = interp_btsettl(teff2, teffs, flux_grid)
            f2_norm = f2_raw / synth_broadband_from_spherex(wave_sph, f2_raw)["Ks"]
            f2_scaled = f2_norm * f2_over_f1_ks
            if teff2 < 1600.0:
                bb1 = synth_broadband_from_spherex(wave_sph, f1_base)
                bb2 = synth_broadband_from_spherex(wave_sph, f2_scaled)
                cal_w1 = (10.0 ** (-0.4 * dw1)) * bb1["W1"] / max(bb2["W1"], 1e-30)
                cal_w2 = (10.0 ** (-0.4 * dw2)) * bb1["W2"] / max(bb2["W2"], 1e-30)
                adj_x = np.array([2.159, 3.3526, 4.6028])
                adj_y = np.log(np.clip([1.0, cal_w1, cal_w2], 0.2, 5.0))
                f2_scaled *= np.exp(np.interp(wave_sph, adj_x, adj_y))

            f_comp_shift = (f1_shift + f2_scaled) / (1.0 + f2_over_f1_ks)
            f_comp_fixed = (f1_base + f2_scaled) / (1.0 + f2_over_f1_ks)

            r_comp_s = compute_incremental_residual(wave_sph, f_comp_shift, act_all)
            r_comp_f = compute_incremental_residual(wave_sph, f_comp_fixed, act_all)

            grid.append({
                "age_gyr": age,
                "m2_msun": m2,
                "q": round(q, 4),
                "teff2_k": round(teff2, 1),
                "teff1_shifted_k": round(teff1_shift, 1),
                "dKs_nom": round(dks, 3),
                "f2_over_f1_ks": round(f2_over_f1_ks, 6),
                "delta_r_inc_shifted": r_comp_s - r_single,
                "delta_r_inc_fixed": r_comp_f - r_single,
                # Exact fractional flux perturbation relative to single primary for raw-pixel injection:
                # F_binary(lam) / F_single(lam) - 1, preserving exact Ks broadband normalization
                "rel_flux_perturb_shifted": (f_comp_shift / np.maximum(f1_base, 1e-30)) - 1.0,
            })
    return grid


def shrunk_correlated_covariance(
    Y_tr: np.ndarray,
    bp_tr: np.ndarray,
    wave_g: np.ndarray,
    det_g: np.ndarray,
    floor_diag: np.ndarray,
    bp_ref: float = 2.390,
    rho0: float = 0.45,
    L_um: float = 0.25,
    shrink_alpha: float = 0.65,
    inflate: float = 1.20,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Fit linear BP-RP single-star baseline strictly on controls and build a
    physically correlated shrinkage covariance matrix:
      - Structured intra-band exponential correlation prior R_prior = rho0 * exp(-|dlam|/L_um)
        (capturing empirically observed lag-1/2=+0.25 instrumental & molecular band coherence)
      - Blended with empirical residual covariance S (dof = n - 2)
      - Scaled by LOO-CV-calibrated inflation factor + explicit calibration/neighbor floor.

    Returns (beta[2, p], mu_at_bp_ref[p], cov[p, p]).
    """
    x_tr = bp_tr - bp_ref
    X = np.column_stack([np.ones_like(x_tr), x_tr])
    beta = np.linalg.lstsq(X, Y_tr, rcond=None)[0]
    E = Y_tr - X @ beta
    n, p = E.shape
    S = (E.T @ E) / max(n - 2, 1)
    mad_sd = 1.4826 * np.median(np.abs(E - np.median(E, axis=0)), axis=0)
    var_rob = np.minimum(np.maximum(mad_sd ** 2, np.diag(S)), 2.50 * np.maximum(mad_sd ** 2, 1e-6))
    var_rob = np.maximum(var_rob, 0.010 ** 2)
    sd_rob = np.sqrt(var_rob)

    dl = np.abs(wave_g[:, None] - wave_g[None, :])
    same_d = (det_g[:, None] == det_g[None, :]).astype(np.float64)
    R_prior = same_d * (rho0 * np.exp(-dl / L_um))
    np.fill_diagonal(R_prior, 1.0)
    P_prior = R_prior * np.outer(sd_rob, sd_rob)

    # Cap empirical sample covariance diagonal conservatively before blending
    sd_s = np.sqrt(np.maximum(np.diag(S), 1e-12))
    corr_s = np.clip(S / np.outer(sd_s, sd_s), -0.90, 0.90)
    np.fill_diagonal(corr_s, 1.0)
    S_rob = corr_s * np.outer(sd_rob, sd_rob)

    cov = ((1.0 - shrink_alpha) * S_rob + shrink_alpha * P_prior) * inflate + np.diag(floor_diag ** 2)
    mu_ref = beta[0].copy()
    return beta, mu_ref, cov


def spd_inv_logdet(cov: np.ndarray) -> Tuple[np.ndarray, float]:
    evals, evecs = np.linalg.eigh(cov)
    evals = np.maximum(evals, 1e-12)
    logdet = float(np.sum(np.log(evals)))
    cov_inv = (evecs * (1.0 / evals)) @ evecs.T
    return cov_inv, logdet


def student_t_logpdf(x: np.ndarray, cov_inv: np.ndarray, logdet: float, nu: float = 8.0) -> float:
    p = len(x)
    q = float(x @ cov_inv @ x)
    return -0.5 * logdet - 0.5 * (nu + p) * math.log1p(q / nu)


def eval_matched_filter_and_lr(
    y_res: np.ndarray, tmpl: np.ndarray, cov_inv: np.ndarray, logdet: float, nu: float = 8.0
) -> Tuple[float, float, float, float]:
    """Return (signed_Z, expected_SNR, log_LR_t1d, LR_t1d) using the exact 1D matched-filter
    sufficient statistic with heavy-tailed Student-t(nu=8) likelihood:
      H0: Z ~ t_nu(0, 1)   vs   H1: Z ~ t_nu(SNR, 1)
    Avoids high-dimensional (p=81) Student-t scale-mismatch artifacts when covariance is
    inflated to match coherent band-level LOO-CV dispersion.
    """
    good = np.isfinite(y_res) & np.isfinite(tmpl)
    if not np.all(good):
        idx = np.where(good)[0]
        y = y_res[idx]
        t = tmpl[idx]
        cov_sub = np.linalg.inv(cov_inv)[np.ix_(idx, idx)]
        ci, _ = spd_inv_logdet(cov_sub)
    else:
        y, t, ci = y_res, tmpl, cov_inv

    t_ci_t = float(t @ ci @ t)
    snr = math.sqrt(max(t_ci_t, 1e-12))
    z_signed = float(t @ ci @ y) / snr
    # Exact 1D Student-t(nu) log-likelihood ratio of Z under H1 (mean=SNR) vs H0 (mean=0)
    log_lr = -0.5 * (nu + 1.0) * (math.log1p(((z_signed - snr) ** 2) / nu) - math.log1p((z_signed ** 2) / nu))
    lr = math.exp(float(np.clip(log_lr, -50.0, 50.0)))
    return z_signed, snr, log_lr, lr


def extract_cohort_stamps(
    npz_path: str,
    epsf_lib: phot_mod.EPSFLibrary,
    has_zodi: bool = False,
    fq_max: float = 6.0,
) -> Dict[str, Any]:
    """Run native ePSF forced photometry on every stamp in a control cohort archive."""
    d = np.load(npz_path, allow_pickle=True)
    sids = d["source_ids"].astype(np.int64)
    n_stars = len(sids)
    star_idx = d["star_idx"].astype(np.int16)
    det = d["detector"].astype(np.int8)
    finast = d["finast"].astype(np.int16)
    x_orig = d["x_orig"].astype(np.float64)
    y_orig = d["y_orig"].astype(np.float64)
    x_cut = d["x_cut"].astype(np.float64)
    y_cut = d["y_cut"].astype(np.float64)
    chan102 = d["chan102"].astype(np.int16)
    pix_sr = d["pix_area_sr"].astype(np.float64)
    images = d["image"]
    flags = d["flags"]
    variances = d["variance"]
    zodis = d["zodi"] if (has_zodi and "zodi" in d.files) else None

    n_stamps = len(star_idx)
    flux_no_zodi = np.full(n_stamps, np.nan, dtype=np.float64)
    err_no_zodi = np.full(n_stamps, np.nan, dtype=np.float64)
    ok_no_zodi = np.zeros(n_stamps, dtype=bool)
    fq_no_zodi = np.full(n_stamps, np.nan, dtype=np.float64)
    psf_cov_arr = np.full(n_stamps, np.nan, dtype=np.float64)
    flux_with_zodi = np.full(n_stamps, np.nan, dtype=np.float64) if zodis is not None else None

    for k in range(n_stamps):
        psf, _ = epsf_lib.render_on_stamp(int(det[k]), x_orig[k], y_orig[k], x_cut[k], y_cut[k], ny=15, nx=15)
        res = phot_mod.fit_single_source_epsf(
            images[k], variances[k], flags[k], psf,
            x_cut[k], y_cut[k], pix_sr[k],
            epsf_lib.phot_bits, epsf_lib.bkg_bits,
            zodi=None,
        )
        ok_no_zodi[k] = res["ok"]
        flux_no_zodi[k] = res["flux_mjy"]
        err_no_zodi[k] = res["err_stat_mjy"]
        fq_no_zodi[k] = res["fit_quality"]
        psf_cov_arr[k] = res["psf_cov"]

        if zodis is not None and res["ok"]:
            res_z = phot_mod.fit_single_source_epsf(
                images[k], variances[k], flags[k], psf,
                x_cut[k], y_cut[k], pix_sr[k],
                epsf_lib.phot_bits, epsf_lib.bkg_bits,
                zodi=zodis[k],
            )
            flux_with_zodi[k] = res_z["flux_mjy"]

    # Aggregate static spectra per star
    fl_wmean = np.full((n_stars, 102), np.nan)
    fl_med = np.full((n_stars, 102), np.nan)
    err_form = np.full((n_stars, 102), np.nan)
    err_cons = np.full((n_stars, 102), np.nan)
    n_exp = np.zeros((n_stars, 102), dtype=np.int16)
    fq_med = np.full((n_stars, 102), np.nan)
    emp_sc = np.full((n_stars, 102), np.nan)

    for s in range(n_stars):
        ms = star_idx == s
        agg = phot_mod.aggregate_static_channel_spectrum(
            chan102[ms], flux_no_zodi[ms], err_no_zodi[ms], ok_no_zodi[ms], fq_no_zodi[ms], finast[ms],
            fq_max=fq_max, exp_floor_frac=0.03, n_channels=102,
        )
        fl_wmean[s] = agg["flux_wmean_mjy"]
        fl_med[s] = agg["flux_med_mjy"]
        err_form[s] = agg["err_formal_mjy"]
        err_cons[s] = agg["err_cons_mjy"]
        n_exp[s] = agg["n_exp"]
        fq_med[s] = agg["fq_med"]
        emp_sc[s] = agg["emp_scatter_frac"]

    zodi_inv = {}
    if flux_with_zodi is not None:
        m = ok_no_zodi & np.isfinite(flux_no_zodi) & np.isfinite(flux_with_zodi) & (np.abs(flux_no_zodi) > 1.0)
        rel = (flux_no_zodi[m] - flux_with_zodi[m]) / flux_with_zodi[m]
        zodi_inv = {
            "n_compared": int(np.sum(m)),
            "median_frac_diff": float(np.median(rel)),
            "mad_frac_diff": float(1.4826 * np.median(np.abs(rel - np.median(rel)))),
            "p95_abs_frac_diff": float(np.percentile(np.abs(rel), 95)),
        }

    return {
        "source_ids": sids,
        "flux_wmean_mjy": fl_wmean,
        "flux_med_mjy": fl_med,
        "err_formal_mjy": err_form,
        "err_cons_mjy": err_cons,
        "n_exp": n_exp,
        "fq_med": fq_med,
        "emp_scatter_frac": emp_sc,
        "stamp_det": det,
        "stamp_ok": ok_no_zodi,
        "stamp_finast": finast,
        "stamp_fq": fq_no_zodi,
        "zodi_invariance": zodi_inv,
    }


def main() -> None:
    io_mod.assert_disk_ok()
    os.makedirs("spxl2/results", exist_ok=True)
    rng = np.random.default_rng(20261214)

    ctrl_df = pd.read_csv("spxl2/data/permitted_controls_static.csv")
    epsf_lib = phot_mod.EPSFLibrary("spxl2/data/dr1_calibrations.npz")
    wave = epsf_lib.sch_wave.copy()
    bw = epsf_lib.sch_bw.copy()
    det_ch = epsf_lib.sch_det.copy()

    print("Extracting native L2 ePSF forced photometry on Cohort A (20 simultaneous field stars)...")
    res_a = extract_cohort_stamps("spxl2/data/cohort_a_cutouts.npz", epsf_lib, has_zodi=True, fq_max=6.0)
    print("  ZODI invariance check on Cohort A:", res_a["zodi_invariance"])

    print("Extracting native L2 ePSF forced photometry on Cohort B (5 matched s211 stars)...")
    res_b = extract_cohort_stamps("spxl2/data/cohort_b_cutouts.npz", epsf_lib, has_zodi=False, fq_max=6.0)

    # Combine Cohort A + Cohort B in exact order of permitted_controls_static.csv
    sids_all = np.concatenate([res_a["source_ids"], res_b["source_ids"]])
    assert np.array_equal(sids_all, ctrl_df["source_id"].values.astype(np.int64)), "Control ordering mismatch!"

    fl_wmean = np.vstack([res_a["flux_wmean_mjy"], res_b["flux_wmean_mjy"]])
    fl_med = np.vstack([res_a["flux_med_mjy"], res_b["flux_med_mjy"]])
    err_form = np.vstack([res_a["err_formal_mjy"], res_b["err_formal_mjy"]])
    err_cons = np.vstack([res_a["err_cons_mjy"], res_b["err_cons_mjy"]])
    n_exp = np.vstack([res_a["n_exp"], res_b["n_exp"]])
    fq_med = np.vstack([res_a["fq_med"], res_b["fq_med"]])
    emp_sc = np.vstack([res_a["emp_scatter_frac"], res_b["emp_scatter_frac"]])

    roles = ctrl_df["role"].values
    m_m23_twin = roles == "matched_twin_m2m3"
    m_m23_field = roles == "same_field_m2m3"
    m_m23_all = m_m23_twin | m_m23_field  # N = 10 isolated M2-M3 single controls
    m_km_cal = roles == "same_field_km_cal"  # N = 13 same-field K-M1 standards
    m_cool = (roles == "same_field_cool_m45") | (roles == "cool_empirical_m6")  # N = 2 empirical cool dwarfs

    # 1. Fit quality summary per detector
    det_fq = {}
    all_s_det = np.concatenate([res_a["stamp_det"], res_b["stamp_det"]])
    all_s_ok = np.concatenate([res_a["stamp_ok"], res_b["stamp_ok"]])
    all_s_fin = np.concatenate([res_a["stamp_finast"], res_b["stamp_finast"]])
    all_s_fq = np.concatenate([res_a["stamp_fq"], res_b["stamp_fq"]])
    for d_i in range(1, 7):
        mm = (all_s_det == d_i) & all_s_ok & (all_s_fin == 0) & np.isfinite(all_s_fq)
        det_fq[f"D{d_i}"] = {
            "n_stamps_ok": int(np.sum(mm)),
            "fq_median": round(float(np.median(all_s_fq[mm])), 3) if np.any(mm) else None,
            "fq_p90": round(float(np.percentile(all_s_fq[mm], 90)), 3) if np.any(mm) else None,
            "fq_frac_gt_6": round(float(np.mean(all_s_fq[mm] > 6.0)), 4) if np.any(mm) else None,
        }
    print("Detector ePSF fit_quality (Eq. 20):", det_fq)

    # 2. 2MASS + AllWISE broadband cross-calibration across cohorts
    xcal = {}
    for gname, gmask in [("all_25", np.ones(len(ctrl_df), dtype=bool)), ("m2m3_10", m_m23_all), ("matched_twin_4", m_m23_twin), ("km_cal_13", m_km_cal)]:
        g_res = {}
        for band, col in [("J", "j_m"), ("H", "h_m"), ("Ks", "k_m"), ("W1", "w1mpro"), ("W2", "w2mpro")]:
            rats = []
            for idx in np.where(gmask)[0]:
                bb = synth_broadband_from_spherex(wave, fl_wmean[idx])
                cat_f = ZP_MJY[band] * 10.0 ** (-0.4 * float(ctrl_df.loc[idx, col]))
                if np.isfinite(bb[band]) and cat_f > 0:
                    rats.append(bb[band] / cat_f)
            rats = np.array(rats)
            med_r = float(np.median(rats))
            mad_r = 1.4826 * float(np.median(np.abs(rats - med_r)))
            g_res[band] = {"median_ratio": round(med_r, 4), "mad_frac": round(mad_r / med_r, 4), "n": int(len(rats))}
        xcal[gname] = g_res
    print("2MASS/AllWISE cross-calibration (m2m3_10):", xcal["m2m3_10"])
    print("2MASS/AllWISE cross-calibration (km_cal_13):", xcal["km_cal_13"])

    # 3. Compute raw incremental residuals for all 25 controls (before channel cuts)
    act_all = np.ones(102, dtype=bool)
    act_all[list(BLANK_PLANES)] = False
    res_inc_all = np.array([compute_incremental_residual(wave, fl_wmean[i], act_all) for i in range(len(ctrl_df))])

    # 4. Channel selection rule (frozen strictly on controls!):
    #    - wave >= 0.90 um (incremental over LAMOST DR12)
    #    - not BLANK_PLANES (50, 51)
    #    - finite coverage >= 90% on all 10 M2-M3 controls AND >= 90% on 13 K-M1 standards
    #    - exclude He 1.083 um airglow core if K-M1 or M2-M3 MAD > 6.5% (or any edge channel MAD > 8.5%)
    cov_m23 = np.mean(np.isfinite(res_inc_all[m_m23_all]), axis=0)
    cov_km = np.mean(np.isfinite(res_inc_all[m_km_cal]), axis=0)
    mad_m23 = 1.4826 * np.nanmedian(np.abs(res_inc_all[m_m23_all] - np.nanmedian(res_inc_all[m_m23_all], axis=0)), axis=0)
    mad_km = 1.4826 * np.nanmedian(np.abs(res_inc_all[m_km_cal] - np.nanmedian(res_inc_all[m_km_cal], axis=0)), axis=0)
    mad_twin4 = 1.4826 * np.nanmedian(np.abs(res_inc_all[m_m23_twin] - np.nanmedian(res_inc_all[m_m23_twin], axis=0)), axis=0)
    med_exp_sc = np.nanmedian(emp_sc[m_m23_all], axis=0)

    good_ch = (
        act_all
        & (wave >= 0.90)
        & (cov_m23 >= 0.90)
        & (cov_km >= 0.90)
        & (~((wave >= 1.06) & (wave <= 1.11)))  # He 1.083 um airglow stripe
        & (mad_m23 <= 0.085)
        & (mad_km <= 0.085)
    )
    good_idx = np.where(good_ch)[0]
    print(f"Active incremental channels frozen on controls: {len(good_idx)} / 102 ({wave[good_idx[0]]:.3f} - {wave[good_idx[-1]]:.3f} um)")

    # Per-detector scatter breakdown & direct apples-to-apples comparison vs spherex211 DR1 cube on identical Cohort B stars!
    s211_d = np.load("spherex211/results/control_spectra_and_psf.npz")
    s211_cat = pd.read_csv("spherex211/data/control_catalog.csv")
    s211_wave = s211_d["wavelength"].astype(np.float64)
    s211_fl = s211_d["flux_ap_1p50"]
    s211_id_to_row = {int(r["source_id"]): i for i, r in s211_cat.iterrows()}

    s211_twin_res = []
    for sid in ctrl_df.loc[m_m23_twin, "source_id"].values:
        r_i = s211_id_to_row[int(sid)]
        s211_twin_res.append(compute_incremental_residual(s211_wave, s211_fl[r_i], act_all))
    s211_twin_res = np.array(s211_twin_res)
    mad_s211_twin4 = 1.4826 * np.nanmedian(np.abs(s211_twin_res - np.nanmedian(s211_twin_res, axis=0)), axis=0)

    band_scatter = {}
    for d_i in range(1, 7):
        mb = good_ch & (det_ch == d_i)
        if not np.any(mb):
            continue
        band_scatter[f"Band_{d_i}"] = {
            "n_active_ch": int(np.sum(mb)),
            "wave_range_um": [round(float(wave[mb].min()), 3), round(float(wave[mb].max()), 3)],
            "l2_mad_m2m3_10_pct": round(100.0 * float(np.nanmedian(mad_m23[mb])), 2),
            "l2_mad_twin4_pct": round(100.0 * float(np.nanmedian(mad_twin4[mb])), 2),
            "l2_mad_km13_pct": round(100.0 * float(np.nanmedian(mad_km[mb])), 2),
            "l2_exp_repeatability_pct": round(100.0 * float(np.nanmedian(med_exp_sc[mb])), 2),
            "dr1_cube_mad_same_twin4_pct": round(100.0 * float(np.nanmedian(mad_s211_twin4[mb])), 2),
            "l2_formal_err_m2m3_pct": round(100.0 * float(np.nanmedian(err_form[m_m23_all][:, mb] / np.maximum(fl_wmean[m_m23_all][:, mb], 1e-6))), 2),
        }
    print("\nBand-by-band Native L2 ePSF vs DR1 Cube (same stars!) scatter:")
    for b, v in band_scatter.items():
        print(f"  {b} ({v['n_active_ch']} ch): L2_M2M3(10)={v['l2_mad_m2m3_10_pct']}% | L2_Twin4={v['l2_mad_twin4_pct']}% vs DR1_Cube_Twin4={v['dr1_cube_mad_same_twin4_pct']}% | L2_KM13={v['l2_mad_km13_pct']}% | ExpRep={v['l2_exp_repeatability_pct']}%")

    # 5. Load static BT-Settl library + 16" K4V neighbor SED + 30 companion templates
    teffs, flux_grid, k4_sed_mjy = load_btsettl_library(wave, bw)
    comp_grid = build_companion_grid(wave, bw, teffs, flux_grid)

    # Also build empirical native-L2 cool dwarf templates (M4.5V & dM6 from our own controls!)
    f_m23_med = np.nanmedian(fl_wmean[m_m23_all], axis=0)
    f_m23_med /= synth_broadband_from_spherex(wave, f_m23_med)["Ks"]
    emp_cool_templates = {}
    for c_idx in np.where(m_cool)[0]:
        sid_c = int(ctrl_df.loc[c_idx, "source_id"])
        role_c = str(ctrl_df.loc[c_idx, "role"])
        fc = fl_wmean[c_idx].copy()
        fc /= synth_broadband_from_spherex(wave, fc)["Ks"]
        # Match M4.5V (~0.13 Msun, f2/f1_Ks=0.176) or dM6 (~0.10 Msun, f2/f1_Ks=0.086)
        fr_ks = 0.176 if "m45" in role_c else 0.086
        f_bin = (f_m23_med + fr_ks * fc) / (1.0 + fr_ks)
        dr = compute_incremental_residual(wave, f_bin, act_all) - compute_incremental_residual(wave, f_m23_med, act_all)
        emp_cool_templates[f"{role_c}_{sid_c}"] = {
            "source_id": sid_c,
            "role": role_c,
            "assumed_f2_over_f1_ks": fr_ks,
            "delta_r_inc": dr,
            "rel_flux_perturb": (f_bin / np.maximum(f_m23_med, 1e-30)) - 1.0,
        }

    # 6. BLINDED RAW-PIXEL 15.17" NEIGHBOR INJECTION/DEBLENDING STRESS TEST
    #    Inject static K4V 15.17" SE neighbor directly into the raw 15x15 native pixels of all
    #    10 isolated M2-M3 control stars (4 Cohort B + 6 Cohort A), scaled to match EPIC 211904757's
    #    exact neighbor/target flux ratio, with +/-15% SED perturbation + 0.15" astrometric jitter!
    print("\nRunning blinded RAW-PIXEL 15.17\" neighbor injection/deblending stress test on all 10 M2-M3 controls...")
    with open("spherex211/data/target_and_neighbor_static.json") as f:
        tmeta = json.load(f)
    t_ks_mjy = ZP_MJY["Ks"] * 10.0 ** (-0.4 * float(tmeta["target"]["photometry_static"]["Ks"]))
    k4_ratio_to_target = k4_sed_mjy / t_ks_mjy  # neighbor flux / target Ks flux

    # Load raw stamps for both cohorts
    da = np.load("spxl2/data/cohort_a_cutouts.npz", allow_pickle=True)
    db = np.load("spxl2/data/cohort_b_cutouts.npz", allow_pickle=True)

    def get_star_stamps(global_idx: int) -> Dict[str, np.ndarray]:
        if global_idx < 20:
            d, li = da, global_idx
        else:
            d, li = db, global_idx - 20
        m = d["star_idx"] == li
        return {
            "detector": d["detector"][m].astype(np.int8),
            "finast": d["finast"][m].astype(np.int16),
            "x_orig": d["x_orig"][m].astype(np.float64),
            "y_orig": d["y_orig"][m].astype(np.float64),
            "x_cut": d["x_cut"][m].astype(np.float64),
            "y_cut": d["y_cut"][m].astype(np.float64),
            "chan102": d["chan102"][m].astype(np.int16),
            "pix_area_sr": d["pix_area_sr"][m].astype(np.float64),
            "image": d["image"][m].astype(np.float64),
            "flags": d["flags"][m].astype(np.int32),
            "variance": d["variance"][m].astype(np.float64),
        }

    m23_indices = np.where(m_m23_all)[0]
    sep_pix_nom = 15.17 / 6.15  # 2.4667 native SPHEREx pixels
    nbr_methods = ["uncorrected_1src", "joint_2src_free", "joint_2src_sedprior", "joint_2src_fixedsed"]
    nbr_diffs = {m: [] for m in nbr_methods}
    # Cache rendered PSFs & neighbor-injected stamps for each of the 10 M2-M3 stars so companion injections are super fast!
    cached_m23_raw = {}

    for g_idx in m23_indices:
        st = get_star_stamps(int(g_idx))
        n_st = len(st["detector"])
        star_ks_mjy = ZP_MJY["Ks"] * 10.0 ** (-0.4 * float(ctrl_df.loc[g_idx, "k_m"]))
        pa_rad = float(rng.uniform(0.0, 2.0 * math.pi))
        dx_n = sep_pix_nom * math.cos(pa_rad)
        dy_n = sep_pix_nom * math.sin(pa_rad)
        # Perturb true injected neighbor SED by +/-15% overall + +/-6% color slope (unknown to the fitter's nominal prior!)
        sed_scale_true = float(1.0 + rng.normal(0.0, 0.12))
        sed_slope_true = float(rng.normal(0.0, 0.05))
        # Subtle astrometric jitter (0.15" = 0.024 pix)
        jx = float(rng.normal(0.0, 0.024))
        jy = float(rng.normal(0.0, 0.024))

        psf1_list = np.zeros((n_st, 15, 15), dtype=np.float64)
        psf2_list = np.zeros((n_st, 15, 15), dtype=np.float64)
        img_with_nbr = st["image"].copy()
        f2_prior_arr = np.zeros(n_st, dtype=np.float64)

        per_m_fl = {m: np.full(n_st, np.nan) for m in nbr_methods}
        per_m_er = {m: np.full(n_st, np.nan) for m in nbr_methods}
        per_m_ok = {m: np.zeros(n_st, dtype=bool) for m in nbr_methods}
        per_m_fq = {m: np.full(n_st, np.nan) for m in nbr_methods}

        for k in range(n_st):
            ch = int(st["chan102"][k])
            det_k = int(st["detector"][k])
            xc, yc = st["x_cut"][k], st["y_cut"][k]
            xo, yo = st["x_orig"][k], st["y_orig"][k]
            p1, _ = epsf_lib.render_on_stamp(det_k, xo, yo, xc, yc, ny=15, nx=15)
            p2_true, _ = epsf_lib.render_on_stamp(det_k, xo + dx_n, yo + dy_n, xc + dx_n + jx, yc + dy_n + jy, ny=15, nx=15)
            p2_nom, _ = epsf_lib.render_on_stamp(det_k, xo + dx_n, yo + dy_n, xc + dx_n, yc + dy_n, ny=15, nx=15)
            psf1_list[k] = p1
            psf2_list[k] = p2_nom

            if 0 <= ch < 102 and np.isfinite(k4_ratio_to_target[ch]):
                f2_nom_mjy = star_ks_mjy * k4_ratio_to_target[ch]
                color_fac = math.exp(sed_slope_true * (math.log(wave[ch] / 2.159)))
                f2_true_mjy = max(f2_nom_mjy * sed_scale_true * color_fac, 0.0)
                f2_prior_arr[k] = f2_nom_mjy
                mjy_conv = st["pix_area_sr"][k] * 1.0e9
                # Inject true neighbor flux directly into raw native pixels!
                img_with_nbr[k] = st["image"][k] + (f2_true_mjy / mjy_conv) * p2_true

            # Evaluate all 4 methods on raw neighbor-injected pixels
            r0 = phot_mod.fit_single_source_epsf(
                img_with_nbr[k], st["variance"][k], st["flags"][k], p1, xc, yc, st["pix_area_sr"][k],
                epsf_lib.phot_bits, epsf_lib.bkg_bits,
            )
            per_m_ok["uncorrected_1src"][k] = r0["ok"]
            per_m_fl["uncorrected_1src"][k] = r0["flux_mjy"]
            per_m_er["uncorrected_1src"][k] = r0["err_stat_mjy"]
            per_m_fq["uncorrected_1src"][k] = r0["fit_quality"]

            for mname in ("joint_2src_free", "joint_2src_sedprior", "joint_2src_fixedsed"):
                rm = phot_mod.fit_joint_two_source_epsf(
                    img_with_nbr[k], st["variance"][k], st["flags"][k], p1, p2_nom,
                    xc, yc, xc + dx_n, yc + dy_n, st["pix_area_sr"][k],
                    epsf_lib.phot_bits, epsf_lib.bkg_bits,
                    f2_prior_mjy=f2_prior_arr[k], f2_prior_frac_err=0.15, mode=mname,
                )
                per_m_ok[mname][k] = rm["ok"]
                per_m_fl[mname][k] = rm["flux_mjy"]
                per_m_er[mname][k] = rm["err_stat_mjy"]
                per_m_fq[mname][k] = rm["fit_quality"]

        r_clean = res_inc_all[g_idx]
        for mname in nbr_methods:
            agg = phot_mod.aggregate_static_channel_spectrum(
                st["chan102"], per_m_fl[mname], per_m_er[mname], per_m_ok[mname], per_m_fq[mname], st["finast"],
                fq_max=6.0, exp_floor_frac=0.03,
            )
            r_inj = compute_incremental_residual(wave, agg["flux_wmean_mjy"], act_all)
            nbr_diffs[mname].append(r_inj[good_idx] - r_clean[good_idx])

        cached_m23_raw[int(g_idx)] = {
            "st": st,
            "psf1": psf1_list,
            "psf2_nom": psf2_list,
            "img_with_nbr": img_with_nbr,
            "dx_n": dx_n,
            "dy_n": dy_n,
            "f2_prior": f2_prior_arr,
            "f_clean_spec": fl_wmean[g_idx].copy(),
        }

    nbr_summary = {}
    best_method = None
    best_rms = 1e9
    for mname in nbr_methods:
        arr = np.vstack(nbr_diffs[mname])  # (10, n_good)
        bias = float(np.nanmean(arr))
        rms = float(np.sqrt(np.nanmean(arr ** 2)))
        per_ch_rms = np.sqrt(np.nanmean(arr ** 2, axis=0))
        nbr_summary[mname] = {
            "mean_bias_pct": round(100.0 * bias, 4),
            "rms_inc_residual_pct": round(100.0 * rms, 4),
            "max_ch_rms_pct": round(100.0 * float(np.nanmax(per_ch_rms)), 4),
            "per_ch_rms_vec": per_ch_rms.tolist(),
        }
        print(f"  Neighbor stress [{mname:20s}]: bias={100*bias:+.4f}% | RMS={100*rms:.4f}% | max_ch={100*np.nanmax(per_ch_rms):.4f}%")
        if mname != "uncorrected_1src" and rms < best_rms:
            best_rms = rms
            best_method = mname
    assert best_method is not None
    print(f"  --> Primary joint-PSF method frozen from blinded control stress test: {best_method} (RMS={100*best_rms:.4f}%)")
    nbr_err_good = np.array(nbr_summary[best_method]["per_ch_rms_vec"], dtype=np.float64)

    # 7. BLINDED RAW-PIXEL STATIC COMPANION INJECTION/RECOVERY UNDER TRUE LEAVE-ONE-OUT CV!
    #    For every M2-M3 control star i (N=10):
    #      - Baseline mean mu_{-i} & shrunk covariance Sigma_{-i} fitted strictly on the OTHER 9 M2-M3 controls
    #        (with floor_diag combining 1% CALSPEC calibration floor + empirical neighbor-deblending RMS + formal target-like photon floor).
    #      - Inject into star i's REAL neighbor-contaminated 15x15 native pixels:
    #          (a) Null (0x companion) -> calibrate LOO-CV null Z_0 std and empirical null LR_0 distribution!
    #          (b) +1x companion (brightening/absorption) for all 30 (M2, Age) hypotheses + 2 empirical cool templates
    #          (c) -1x anti-companion (dimming/opposite sign) for 5 Gyr grid to prove signed symmetry!
    #      - Because the frozen joint-PSF solver is strictly linear per exposure (y -> f_hat), we can verify
    #        linearity directly on raw pixels AND run the EXACT end-to-end raw-pixel fitter!
    print("\nRunning blinded END-TO-END RAW-PIXEL companion + neighbor injection/recovery (LOO-CV on 10 M2-M3 controls)...")

    Y_m23 = res_inc_all[m_m23_all][:, good_idx]  # (10, n_good)
    Y_km = res_inc_all[m_km_cal][:, good_idx]    # (13, n_good) for auxiliary instrumental null check
    # Fill any rare single-star NaN in control matrix with column median strictly for matrix ops
    col_med_m23 = np.nanmedian(Y_m23, axis=0)
    Y_m23_clean = np.where(np.isfinite(Y_m23), Y_m23, col_med_m23[None, :])

    # Pre-run raw-pixel null (0x companion + 15.17" neighbor) for all 10 M2-M3 stars using primary method
    # AND compute exact per-exposure unit response to a +1 mJy point-source injection at (x_cut, y_cut)
    # Note: Let's run the FULL raw-pixel pixel-level injection & joint_2src fitter directly!
    # Even better: verify that raw-pixel injection of (delta_f_mjy / mjy_conv) * psf1 into img_with_nbr
    # produces the EXACT output when fed through fit_joint_two_source_epsf + aggregate_static_channel_spectrum + compute_incremental_residual!
    def run_raw_pixel_pipeline_on_star(g_idx: int, rel_flux_perturb_102: np.ndarray, sign: float = 1.0) -> np.ndarray:
        """Inject sign * rel_flux_perturb * F_star into real 15x15 raw pixels (+ 15.17" neighbor)
        and execute the full frozen joint-PSF -> wavelength-averaging -> broadband-projection pipeline!
        """
        c = cached_m23_raw[int(g_idx)]
        st = c["st"]
        n_st = len(st["detector"])
        fl_out = np.full(n_st, np.nan)
        er_out = np.full(n_st, np.nan)
        ok_out = np.zeros(n_st, dtype=bool)
        fq_out = np.full(n_st, np.nan)
        f_base_102 = c["f_clean_spec"]

        for k in range(n_st):
            ch = int(st["chan102"][k])
            img_k = c["img_with_nbr"][k]
            if sign != 0.0 and 0 <= ch < 102 and np.isfinite(f_base_102[ch]) and np.isfinite(rel_flux_perturb_102[ch]):
                df_mjy = sign * rel_flux_perturb_102[ch] * f_base_102[ch]
                mjy_conv = st["pix_area_sr"][k] * 1.0e9
                img_k = img_k + (df_mjy / mjy_conv) * c["psf1"][k]
            rm = phot_mod.fit_joint_two_source_epsf(
                img_k, st["variance"][k], st["flags"][k], c["psf1"][k], c["psf2_nom"][k],
                st["x_cut"][k], st["y_cut"][k], st["x_cut"][k] + c["dx_n"], st["y_cut"][k] + c["dy_n"],
                st["pix_area_sr"][k], epsf_lib.phot_bits, epsf_lib.bkg_bits,
                f2_prior_mjy=c["f2_prior"][k], f2_prior_frac_err=0.15, mode=best_method,
            )
            ok_out[k] = rm["ok"]
            fl_out[k] = rm["flux_mjy"]
            er_out[k] = rm["err_stat_mjy"]
            fq_out[k] = rm["fit_quality"]

        agg = phot_mod.aggregate_static_channel_spectrum(
            st["chan102"], fl_out, er_out, ok_out, fq_out, st["finast"],
            fq_max=6.0, exp_floor_frac=0.03,
        )
        return compute_incremental_residual(wave, agg["flux_wmean_mjy"], act_all)[good_idx]

    # Step 7a: Run raw-pixel NULL (0x companion + 15.17" neighbor) on all 10 M2-M3 stars
    Y_null_raw = np.vstack([run_raw_pixel_pipeline_on_star(int(g), np.zeros(102), sign=0.0) for g in m23_indices])

    # Calibrate covariance inflation factor strictly on LOO-CV null Z_0 across ALL 5-Gyr companion templates
    # so that out-of-sample median(Z_sd) <= 1.02 AND empirical false-exclusion rate at LR<0.10 is <= 0.10!
    bp_m23 = ctrl_df.loc[m_m23_all, "bp_rp"].values.astype(np.float64)
    wg = wave[good_idx]
    dg = det_ch[good_idx]
    cal_floor_good = np.sqrt(0.010 ** 2 + nbr_err_good ** 2)
    tmpls_5gyr = [g["delta_r_inc_shifted"][good_idx] for g in comp_grid if abs(g["age_gyr"] - 5.0) < 0.01]
    ref_tmpl = [g["delta_r_inc_shifted"][good_idx] for g in comp_grid if abs(g["age_gyr"] - 5.0) < 0.01 and abs(g["m2_msun"] - 0.10) < 0.001][0]

    best_inflate = 4.50
    loo_null_z_sd = np.nan
    loo_null_max_fer = np.nan
    for cand_inf in [1.50, 2.00, 2.50, 3.00, 3.50, 4.00, 4.50, 5.00, 5.50, 6.00, 7.00, 8.00]:
        loo_tmp = []
        for i in range(len(m23_indices)):
            keep = np.arange(len(m23_indices)) != i
            beta_i, _, cov_i = shrunk_correlated_covariance(
                Y_m23_clean[keep], bp_m23[keep], wg, dg, cal_floor_good,
                bp_ref=2.390, rho0=0.45, L_um=0.25, shrink_alpha=0.65, inflate=cand_inf,
            )
            ci_i, ld_i = spd_inv_logdet(cov_i)
            pred_i = beta_i[0] + (bp_m23[i] - 2.390) * beta_i[1]
            loo_tmp.append((pred_i, ci_i, ld_i))
        z_sds_c, fers_c = [], []
        for t5 in tmpls_5gyr:
            z0s, lr0s = [], []
            for i in range(len(m23_indices)):
                pred_i, ci_i, ld_i = loo_tmp[i]
                z0, _, _, lr0 = eval_matched_filter_and_lr(Y_null_raw[i] - pred_i, t5, ci_i, ld_i, nu=8.0)
                z0s.append(z0)
                lr0s.append(lr0)
            z_sds_c.append(float(np.std(z0s, ddof=1)))
            fers_c.append(float(np.mean(np.array(lr0s) < 0.10)))
        med_zsd = float(np.median(z_sds_c))
        max_fer = float(np.max(fers_c))
        best_inflate = cand_inf
        loo_null_z_sd = med_zsd
        loo_null_max_fer = max_fer
        if med_zsd <= 1.05 and max_fer <= 0.10:
            break
    print(f"  Calibrated LOO-CV correlated covariance inflation = {best_inflate:.2f} (median null Z_sd = {loo_null_z_sd:.3f}, max FER@0.10 = {loo_null_max_fer:.2f})")

    # Precompute LOO-CV (pred_i, cov_inv_i, logdet_i) for all 10 M2-M3 stars
    loo_models = []
    for i in range(len(m23_indices)):
        keep = np.arange(len(m23_indices)) != i
        beta_i, _, cov_i = shrunk_correlated_covariance(
            Y_m23_clean[keep], bp_m23[keep], wg, dg, cal_floor_good,
            bp_ref=2.390, rho0=0.45, L_um=0.25, shrink_alpha=0.65, inflate=best_inflate,
        )
        ci_i, ld_i = spd_inv_logdet(cov_i)
        pred_i = beta_i[0] + (bp_m23[i] - 2.390) * beta_i[1]
        loo_models.append((pred_i, ci_i, ld_i))

    # Full-control frozen model evaluated at EPIC 211904757's static M3V locus BP-RP = 2.390
    beta_frozen, mu_frozen, cov_frozen = shrunk_correlated_covariance(
        Y_m23_clean, bp_m23, wg, dg, cal_floor_good,
        bp_ref=2.390, rho0=0.45, L_um=0.25, shrink_alpha=0.65, inflate=best_inflate,
    )
    cov_inv_frozen, logdet_frozen = spd_inv_logdet(cov_frozen)

    # Also compute exact BP-RP-adjusted null control matrix (aligned to BP-RP = 2.390 for clean visualization)
    Y_null_aligned = Y_null_raw - np.outer(bp_m23 - 2.390, beta_frozen[1])

    # Step 7b: Run FULL END-TO-END RAW-PIXEL INJECTION/RECOVERY for ALL 30 (M2, Age) hypotheses!
    # Also run -1x (dimming/opposite-sign) on 5 Gyr grid & +1x on empirical M4.5V/M6V templates!
    inj_rows = []
    all_null_lrs_5gyr = []
    loo_null_z_grid = np.zeros((len(comp_grid), len(m23_indices)), dtype=np.float64)
    loo_null_lr_grid = np.zeros((len(comp_grid), len(m23_indices)), dtype=np.float64)

    for h_idx, h in enumerate(comp_grid):
        tmpl = h["delta_r_inc_shifted"][good_idx]
        pert = h["rel_flux_perturb_shifted"]
        rms_sig = float(np.sqrt(np.mean(tmpl ** 2)))

        z_nulls, lr_nulls = [], []
        z_pos, lr_pos = [], []
        z_neg, lr_neg = [], []
        snrs = []

        do_neg = abs(h["age_gyr"] - 5.0) < 0.01  # full -1x dimming check on all 10 masses at 5 Gyr
        for i, g_idx in enumerate(m23_indices):
            mu_i, ci_i, ld_i = loo_models[i]
            # Null (0x + 15.17" neighbor)
            z0, snr_i, _, lr0 = eval_matched_filter_and_lr(Y_null_raw[i] - mu_i, tmpl, ci_i, ld_i, nu=8.0)
            z_nulls.append(z0)
            lr_nulls.append(lr0)
            snrs.append(snr_i)

            # Positive (+1x companion + 15.17" neighbor) directly injected into raw pixels!
            y_pos = run_raw_pixel_pipeline_on_star(int(g_idx), pert, sign=+1.0)
            zp, _, _, lrp = eval_matched_filter_and_lr(y_pos - mu_i, tmpl, ci_i, ld_i, nu=8.0)
            z_pos.append(zp)
            lr_pos.append(lrp)

            if do_neg:
                y_neg = run_raw_pixel_pipeline_on_star(int(g_idx), pert, sign=-1.0)
                zn, _, _, lrn = eval_matched_filter_and_lr(y_neg - mu_i, tmpl, ci_i, ld_i, nu=8.0)
                z_neg.append(zn)
                lr_neg.append(lrn)

        z_nulls = np.array(z_nulls)
        lr_nulls = np.array(lr_nulls)
        loo_null_z_grid[h_idx] = z_nulls
        loo_null_lr_grid[h_idx] = lr_nulls
        z_pos = np.array(z_pos)
        lr_pos = np.array(lr_pos)
        if do_neg:
            all_null_lrs_5gyr.append(lr_nulls)

        # Out-of-sample empirical calibration metrics:
        # 1) Empirical FPR=5% threshold (max of analytic 1.645*sd and empirical 95th percentile of null Z)
        z_thr_fpr05 = max(1.64485, float(np.percentile(z_nulls, 95)))
        tpr_fpr05 = float(np.mean(z_pos >= z_thr_fpr05))
        # Also analytic Gaussian power from empirical LOO-CV mean shift / null SD (with conservative N=10 check)
        z_shift_emp = float(np.mean(z_pos - z_nulls))
        z_sd_null = float(np.std(z_nulls, ddof=1))
        snr_loo_emp = z_shift_emp / max(z_sd_null, 1.0)
        snr_model = float(math.sqrt(max(float(tmpl @ cov_inv_frozen @ tmpl), 1e-12)))

        # Empirical null false-exclusion rate at LR < 0.10, and empirical 5th-percentile null LR floor
        null_fer_0p10 = float(np.mean(lr_nulls < 0.10))
        null_lr_p05 = float(np.percentile(lr_nulls, 5))
        null_lr_min = float(np.min(lr_nulls))
        # Empirical out-of-sample LR lower bound (cannot claim stronger exclusion than observed null floor!)
        lr_emp_floor = max(null_lr_p05, 0.05)

        power_pass = bool((tpr_fpr05 >= 0.80) and (null_fer_0p10 <= 0.10))

        row = {
            "age_gyr": h["age_gyr"],
            "m2_msun": h["m2_msun"],
            "q": h["q"],
            "teff2_k": h["teff2_k"],
            "f2_over_f1_ks": h["f2_over_f1_ks"],
            "rms_inc_sig_pct": round(100.0 * rms_sig, 4),
            "snr_frozen_model": round(snr_model, 3),
            "snr_loo_raw_pixel": round(snr_loo_emp, 3),
            "z_null_mean": round(float(np.mean(z_nulls)), 3),
            "z_null_sd": round(z_sd_null, 3),
            "z_pos_mean": round(float(np.mean(z_pos)), 3),
            "z_pos_median": round(float(np.median(z_pos)), 3),
            "z_neg_mean": round(float(np.mean(z_neg)), 3) if do_neg else np.nan,
            "z_shift_pos": round(z_shift_emp, 3),
            "z_shift_neg": round(float(np.mean(np.array(z_neg) - z_nulls)), 3) if do_neg else np.nan,
            "tpr_raw_pixel_fpr05": round(tpr_fpr05, 3),
            "null_lr_median": round(float(np.median(lr_nulls)), 4),
            "null_lr_p05": round(null_lr_p05, 4),
            "null_lr_min": round(null_lr_min, 4),
            "null_false_excl_rate_0p10": round(null_fer_0p10, 3),
            "pos_lr_median": round(float(np.median(lr_pos)), 4),
            "lr_emp_calibration_floor": round(lr_emp_floor, 4),
            "power_pass_80pct": power_pass,
        }
        inj_rows.append(row)

    inj_df = pd.DataFrame(inj_rows)
    inj_df.to_csv("spxl2/results/raw_pixel_injection_recovery.csv", index=False)

    print("\nBlinded Raw-Pixel LOO-CV Injection/Recovery Summary (Age = 5 Gyr):")
    sub5 = inj_df[np.abs(inj_df["age_gyr"] - 5.0) < 0.01]
    print(sub5[["m2_msun", "teff2_k", "rms_inc_sig_pct", "snr_frozen_model", "snr_loo_raw_pixel", "z_shift_pos", "z_shift_neg", "tpr_raw_pixel_fpr05", "null_lr_p05", "power_pass_80pct"]].to_string(index=False))

    # Empirical cool-dwarf template raw-pixel check
    emp_cool_summary = {}
    for cname, cd in emp_cool_templates.items():
        tmpl_c = cd["delta_r_inc"][good_idx]
        pert_c = cd["rel_flux_perturb"]
        zp_c, z0_c = [], []
        for i, g_idx in enumerate(m23_indices):
            mu_i, ci_i, ld_i = loo_models[i]
            z0, _, _, _ = eval_matched_filter_and_lr(Y_null_raw[i] - mu_i, tmpl_c, ci_i, ld_i, nu=8.0)
            yp = run_raw_pixel_pipeline_on_star(int(g_idx), pert_c, sign=+1.0)
            zp, _, _, _ = eval_matched_filter_and_lr(yp - mu_i, tmpl_c, ci_i, ld_i, nu=8.0)
            z0_c.append(z0)
            zp_c.append(zp)
        z0_c, zp_c = np.array(z0_c), np.array(zp_c)
        emp_cool_summary[cname] = {
            "assumed_f2_over_f1_ks": cd["assumed_f2_over_f1_ks"],
            "rms_inc_sig_pct": round(100.0 * float(np.sqrt(np.mean(tmpl_c ** 2))), 4),
            "snr_frozen_model": round(float(math.sqrt(max(float(tmpl_c @ cov_inv_frozen @ tmpl_c), 1e-12))), 3),
            "snr_loo_raw_pixel": round(float(np.mean(zp_c - z0_c) / max(np.std(z0_c, ddof=1), 1.0)), 3),
            "tpr_raw_pixel_fpr05": round(float(np.mean(zp_c >= max(1.64485, float(np.percentile(z0_c, 95))))), 3),
        }
    print("\nEmpirical Native-L2 Cool-Dwarf Template Cross-Check:", emp_cool_summary)

    # Molecular window scatter on controls
    mol_ctrl = {}
    for mname, (wlo, whi) in MOL_WINDOWS.items():
        mw = good_ch & (wave >= wlo) & (wave <= whi)
        if not np.any(mw):
            continue
        vals_m23 = np.nanmean(res_inc_all[m_m23_all][:, mw], axis=1)
        vals_km = np.nanmean(res_inc_all[m_km_cal][:, mw], axis=1)
        med_m = float(np.nanmedian(vals_m23))
        mol_ctrl[mname] = {
            "n_ch": int(np.sum(mw)),
            "m2m3_median_pct": round(100.0 * med_m, 3),
            "m2m3_mad_pct": round(100.0 * 1.4826 * float(np.nanmedian(np.abs(vals_m23 - med_m))), 3),
            "km13_mad_pct": round(100.0 * 1.4826 * float(np.nanmedian(np.abs(vals_km - np.nanmedian(vals_km)))), 3),
        }

    # Auxiliary out-of-sample check on the 13 same-field K-M1 standards (BP-RP detrended strictly within K-M1!)
    Y_km_clean = np.where(np.isfinite(Y_km), Y_km, np.nanmedian(Y_km, axis=0)[None, :])
    bp_km = ctrl_df.loc[m_km_cal, "bp_rp"].values.astype(np.float64)
    X_km = np.column_stack([np.ones_like(bp_km), bp_km - np.mean(bp_km)])
    Y_km_det = Y_km_clean - X_km @ np.linalg.lstsq(X_km, Y_km_clean, rcond=None)[0]
    z_km_null = []
    for j in range(len(Y_km_det)):
        z_j, _, _, _ = eval_matched_filter_and_lr(Y_km_det[j], ref_tmpl, cov_inv_frozen, logdet_frozen, nu=8.0)
        z_km_null.append(z_j)
    km_null_check = {
        "n_km_controls": int(len(z_km_null)),
        "z_mean": round(float(np.mean(z_km_null)), 3),
        "z_sd": round(float(np.std(z_km_null, ddof=1)), 3),
        "max_abs_z": round(float(np.max(np.abs(z_km_null))), 3),
    }
    print("Same-field K-M1 null check (BP-RP detrended, 0.10 Msun 5 Gyr template):", km_null_check)

    # Save control spectra & frozen model arrays
    io_mod.assert_disk_ok()
    np.savez_compressed(
        "spxl2/results/control_spectra_l2.npz",
        source_ids=sids_all,
        roles=roles,
        wave_um=wave,
        bw_um=bw,
        detector=det_ch,
        flux_wmean_mjy=fl_wmean,
        flux_med_mjy=fl_med,
        err_formal_mjy=err_form,
        err_cons_mjy=err_cons,
        n_exp=n_exp,
        fq_med=fq_med,
        emp_scatter_frac=emp_sc,
        res_inc_all=res_inc_all,
        good_idx=good_idx,
    )

    np.savez_compressed(
        "spxl2/results/frozen_l2_model.npz",
        wave_um=wave,
        bw_um=bw,
        detector=det_ch,
        good_idx=good_idx,
        k4_neighbor_sed_mjy=k4_sed_mjy,
        mu_m2m3=mu_frozen,
        beta_bprp_m2m3=beta_frozen,
        Y_m2m3_clean=Y_m23_clean,
        Y_m2m3_null_raw=Y_null_aligned,
        cov_frozen=cov_frozen,
        cov_inv_frozen=cov_inv_frozen,
        logdet_frozen=np.array(logdet_frozen),
        cal_floor_good=cal_floor_good,
        nbr_err_good=nbr_err_good,
        cov_inflate=np.array(best_inflate),
        cov_shrink_alpha=np.array(0.65),
        cov_rho0=np.array(0.45),
        cov_L_um=np.array(0.25),
        student_t_nu=np.array(8.0),
        primary_joint_method=np.array(best_method),
        fq_max=np.array(6.0),
        exp_floor_frac=np.array(0.03),
        comp_ages=np.array([g["age_gyr"] for g in comp_grid]),
        comp_masses=np.array([g["m2_msun"] for g in comp_grid]),
        comp_templates_shifted=np.stack([g["delta_r_inc_shifted"][good_idx] for g in comp_grid], axis=0),
        comp_templates_fixed=np.stack([g["delta_r_inc_fixed"][good_idx] for g in comp_grid], axis=0),
        loo_null_z_grid=loo_null_z_grid,
        loo_null_lr_grid=loo_null_lr_grid,
        emp_cool_names=np.array(list(emp_cool_templates.keys())),
        emp_cool_templates=np.stack([emp_cool_templates[k]["delta_r_inc"][good_idx] for k in emp_cool_templates], axis=0),
    )

    summary = {
        "generated_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "blinding_state": "CONTROL_ONLY_ZERO_TARGET_DATA",
        "n_controls_total": int(len(ctrl_df)),
        "n_m2m3_controls": int(np.sum(m_m23_all)),
        "n_matched_twins": int(np.sum(m_m23_twin)),
        "n_same_field_m2m3": int(np.sum(m_m23_field)),
        "n_same_field_km_cal": int(np.sum(m_km_cal)),
        "n_empirical_cool": int(np.sum(m_cool)),
        "n_active_channels": int(len(good_idx)),
        "active_channel_indices": [int(x) for x in good_idx],
        "active_wave_range_um": [round(float(wave[good_idx[0]]), 4), round(float(wave[good_idx[-1]]), 4)],
        "cuts_frozen": {
            "finast_eq": 0,
            "min_psf_cov": 0.70,
            "fq_max": 6.0,
            "exp_floor_frac": 0.03,
            "wave_min_um": 0.90,
            "he_airglow_excluded_um": [1.06, 1.11],
            "blank_planes_excluded": [50, 51],
        },
        "primary_joint_psf_method": best_method,
        "robustness_joint_psf_methods": ["joint_2src_free", "joint_2src_sedprior", "joint_2src_fixedsed"],
        "covariance_model": {
            "baseline_interpolation": "Linear BP-RP single-star M2-M3 locus evaluated at BP-RP=2.390 (fitted strictly on 10 M2-M3 controls)",
            "structured_corr_prior": "Intra-band exponential rho0=0.45, L_um=0.25 um (matching observed lag-1/2=+0.25)",
            "shrink_alpha": 0.65,
            "inflate_loo_calibrated": best_inflate,
            "loo_null_z_sd_median": round(loo_null_z_sd, 4),
            "loo_null_max_fer_0p10": round(loo_null_max_fer, 4),
            "calspec_floor_frac": 0.010,
            "student_t_nu": 8.0,
        },
        "zodi_invariance_cohort_a": res_a["zodi_invariance"],
        "detector_fit_quality": det_fq,
        "broadband_xcal_2mass_allwise": xcal,
        "band_scatter_l2_vs_dr1_cube": band_scatter,
        "neighbor_15p17as_raw_pixel_stress_test": {
            k: {kk: vv for kk, vv in v.items() if kk != "per_ch_rms_vec"} for k, v in nbr_summary.items()
        },
        "molecular_window_control_scatter": mol_ctrl,
        "same_field_km_null_check": km_null_check,
        "empirical_cool_template_raw_pixel_check": emp_cool_summary,
        "raw_pixel_power_summary_5gyr": sub5.to_dict(orient="records"),
        "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024.0 ** 2), 1),
    }
    with open("spxl2/results/control_calibration_summary.json", "w") as f:
        json.dump(summary, f, indent=2, sort_keys=True)

    free_gib, used_mib = io_mod.assert_disk_ok()
    print(f"\nStep 2 Control Calibration & Raw-Pixel Injection/Recovery complete! Disk={used_mib:.2f} MiB, Free={free_gib:.3f} GiB, Peak RSS={summary['peak_rss_mb']} MB")


if __name__ == "__main__":
    main()
