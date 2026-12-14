#!/usr/bin/env python3
"""Independent Gaia DR4 RVS epoch-spectrum analysis for EPIC 211904757 /
TIC 175264879 / Gaia DR4 660995883467817472.

Performs:
  1. Integrity & provenance verification against frozen prediction.json and raw receipts.
  2. Template comparison on rvs_mean_spectrum (PHOENIX 3500K vs Gaia default 5500K,
     full band, Ca II triplet, and non-Ca II cool-star windows).
  3. Per-epoch RV extraction across all 24 rvs_epoch_spectrum transits (wide grid
     reproducing Gaia DR4 CU6 outliers + local grid + locked epic211_rv.solve() fits).
  4. Joint 2D pixel-level spectral forward modeling across all 24 epochs (no noisy
     per-epoch argmin) for 1P (26.67152 d) and 2P (53.34305 d, both sine signs),
     with leave-one-epoch-out, resolution, continuum, subset, and ephemeris-draw checks.
  5. Quantitative SB2 forward-modeling & phase-binned quadrature-vs-conjunction analysis
     at 2P = 53.34305 d (and 1P) across flux ratios q_L in [0, 1] and fixed vs floating R_eff.
  6. Empirical correlated-residual Monte Carlo controls (null, injected SB1, injected SB2)
     using circularly shifted real epoch residuals to calibrate exact correlation inflation
     and empirical p-values / 2-sigma / 3-sigma exclusion limits.
  7. Gaia DR4 CU6 pipeline flag & same-day transit-pair diagnostic audit.

Runs single-threaded, deterministic (seed=211904757), strictly inside ./rvs211/.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import brentq
from scipy.stats import chi2 as chi2_dist

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
RVS_DIR = Path(__file__).resolve().parent
RAW_DIR = RVS_DIR / "raw"
TPL_DIR = RVS_DIR / "templates"
OUT_DIR = RVS_DIR / "results"
FIG_DIR = RVS_DIR / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(ROOT / "src"))
import epic211_archive as ea
import epic211_rv as erv

C_KMS = 299792.458
WL_MIN_FIT = 847.2
WL_MAX_FIT = 868.8
CAII_VAC = [850.036, 854.444, 866.452]
RNG_SEED = 211904757


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def verify_provenance() -> dict:
    """Verify frozen K2 prediction and SHA-256 of all fetched Bhumi and template files."""
    q_pred = ea.check()
    pred_sha = ea.sha(ea.PLAN)
    assert pred_sha == "977becef89f9703ebfcff5c2f59d55ea78b50cd23628b2cdbe04e5ceaff534a3"

    checked = {}
    for fname in [
        "bhumi_dr4_rvs_mean.json",
        "bhumi_dr4_rvs_epoch_spectra.json",
        "bhumi_dr4_source.json",
        "bhumi_dr4_timeseries_epoch_rv.json",
    ]:
        p = RAW_DIR / fname
        meta = json.loads((RAW_DIR / (fname + ".meta.json")).read_text())
        h = sha256_file(p)
        assert h == meta["sha256"], f"SHA mismatch for {fname}"
        assert meta["forecast_sha256"] == pred_sha
        checked[fname] = {
            "url": meta["final_url"],
            "bytes": meta["bytes"],
            "sha256": h,
            "end_utc": meta["end_utc"],
        }

    tpl_rec = json.loads((TPL_DIR / "template_receipts.json").read_text())
    npz_p = TPL_DIR / tpl_rec["npz_file"]
    h_npz = sha256_file(npz_p)
    assert h_npz == tpl_rec["npz_sha256"]
    checked[tpl_rec["npz_file"]] = {
        "sha256": h_npz,
        "bytes": npz_p.stat().st_size,
        "downloads": tpl_rec["downloads"],
    }
    return {
        "prediction_sha256": pred_sha,
        "period_median_d": float(np.median(ea.draws()[1])),
        "period_2x_d": float(2.0 * np.median(ea.draws()[1])),
        "t0_median_bjd": float(2457000.0 + np.median(ea.draws()[0])),
        "verified_files": checked,
    }


def make_convolved_template(wl_hi: np.ndarray, fl_hi: np.ndarray,
                            R_eff: float = 11500.0, flatten: bool = True) -> tuple[np.ndarray, np.ndarray]:
    """Convolve PHOENIX HiRes spectrum to Gaussian LSF at resolution R_eff on a 0.5 km/s log-wl grid."""
    dv = 0.5
    wg = np.exp(np.arange(np.log(838.0), np.log(878.0), dv / C_KMS))
    fg = np.interp(wg, wl_hi, fl_hi)
    sig_kms = (C_KMS / R_eff) / (2.0 * np.sqrt(2.0 * np.log(2.0)))
    fc = gaussian_filter1d(fg, sig_kms / dv, mode="nearest")
    in_r = (wg >= 846.0) & (wg <= 870.0)
    fc = fc / np.median(fc[in_r])
    if flatten:
        coef = np.polyfit(wg[in_r] - 858.0, fc[in_r], 1)
        fc = fc / np.polyval(coef, wg - 858.0)
    return wg, fc


def load_spectra_and_meta():
    """Load Bhumi DR4 RVS mean & epoch spectra, cross-checked against ASAS-SN/ESA assets."""
    mean_d = json.loads((RAW_DIR / "bhumi_dr4_rvs_mean.json").read_text())
    ep_d = json.loads((RAW_DIR / "bhumi_dr4_rvs_epoch_spectra.json").read_text())
    asassn = json.loads(erv.checked("asassn/gaia.json").read_bytes())
    all_rvs = pd.read_csv(erv.checked("esa/all_source_rvs.csv")).iloc[0]
    all_flags = pd.read_csv(erv.checked("esa/all_source_flags.csv")).iloc[0]
    ap_rvs = pd.read_csv(erv.checked("esa/ap_rvs.csv")).iloc[0]
    ap_xp = pd.read_csv(erv.checked("esa/ap_xp.csv")).iloc[0]

    wl = np.array(mean_d["wavelength"], dtype=np.float64)
    mf = np.array([np.nan if x is None else x for x in mean_d["flux"]], dtype=np.float64)
    me = np.array([np.nan if x is None else x for x in mean_d["flux_error"]], dtype=np.float64)
    F = np.array([[np.nan if x is None else x for x in row] for row in ep_d["flux"]], dtype=np.float64)

    as_df = pd.DataFrame(asassn["rv_epochs"]["columns"])
    as_df["transit_id"] = as_df["transit_id"].astype(str)
    ep_meta = pd.DataFrame(ep_d["epochs"]).rename(columns={"rv": "bhumi_rv", "rv_error": "bhumi_rve"})
    ep_meta["transit_id"] = ep_meta["transit_id"].astype(str)
    meta = ep_meta.merge(as_df, on="transit_id", how="left")
    assert len(meta) == 24 and (meta["transit_id"].values == ep_meta["transit_id"].values).all()
    assert meta["bjd_tdb"].notna().all()

    meta["clean"] = meta["valid"] & meta["outlier_status"].isin([0, -1]) & ((meta["flags"] & 2) == 0)
    btjd = meta["bjd_tdb"].to_numpy() - 2457000.0
    x1_draws = ea.radial(btjd, twin=False)  # (24, 4096)
    x2_draws = ea.radial(btjd, twin=True)   # (24, 4096)
    meta["x1p"] = x1_draws.mean(axis=1)
    meta["x2p"] = x2_draws.mean(axis=1)
    meta["x1p_sd"] = x1_draws.std(axis=1)
    meta["x2p_sd"] = x2_draws.std(axis=1)
    meta["tcb_minus_tdb_s"] = ((meta["time"] + 2455197.5) - meta["bjd_tdb"]) * 86400.0

    # Empirical per-epoch noise & mask using rest-frame mean spectrum shifted to barycentric frame
    v0 = float(all_rvs["radial_velocity_single"])
    good_mf = np.isfinite(mf)
    mf_bary = np.interp(wl / (1.0 + v0 / C_KMS), wl[good_mf], mf[good_mf], left=np.nan, right=np.nan)
    sig_emp = np.zeros(len(F))
    masks = np.zeros_like(F, dtype=bool)
    n_clipped = np.zeros(len(F), dtype=int)
    lags = {1: [], 2: [], 3: []}

    for i in range(len(F)):
        m = np.isfinite(F[i]) & np.isfinite(mf_bary) & (wl >= WL_MIN_FIT) & (wl <= WL_MAX_FIT)
        res = F[i, m] - mf_bary[m]
        s_mad = 1.4826 * np.median(np.abs(res - np.median(res)))
        m2 = m & (np.abs(F[i] - mf_bary) < 4.5 * s_mad)
        n_clipped[i] = int(m.sum() - m2.sum())
        res2 = F[i, m2] - mf_bary[m2]
        sig_emp[i] = float(np.std(res2, ddof=1))
        masks[i] = m2
        # Autocorrelation on contiguous unclipped interior
        r_c = res - np.mean(res)
        for lag in (1, 2, 3):
            lags[lag].append(float(np.corrcoef(r_c[:-lag], r_c[lag:])[0, 1]))

    meta["sig_emp"] = sig_emp
    meta["n_pix_fit"] = masks.sum(axis=1)
    meta["n_pix_clipped"] = n_clipped
    rho_med = {lag: float(np.median(vals)) for lag, vals in lags.items()}
    g_corr_ac = 1.0 + 2.0 * (rho_med[1] + max(0.0, rho_med[2]) + max(0.0, rho_med[3]))
    # Note: lag-1 only formula
    g_corr_lag1 = 1.0 + 2.0 * rho_med[1]

    return {
        "wl": wl, "mf": mf, "me": me, "F": F, "mf_bary": mf_bary,
        "masks": masks, "sig_emp": sig_emp, "meta": meta,
        "x1_draws": x1_draws, "x2_draws": x2_draws,
        "all_rvs": all_rvs, "all_flags": all_flags, "ap_rvs": ap_rvs, "ap_xp": ap_xp,
        "rho_med": rho_med, "g_corr_lag1": g_corr_lag1, "g_corr_ac": g_corr_ac,
    }


def analyze_mean_spectrum(data: dict, tpls: dict) -> dict:
    """Compare PHOENIX 3500K vs 5500K templates on official Gaia DR4 rvs_mean_spectrum."""
    wl, mf, me = data["wl"], data["mf"], data["me"]
    m_all = np.isfinite(mf) & np.isfinite(me) & (me > 0) & (wl >= 846.8) & (wl <= 869.2)
    m_caii = m_all & (
        (np.abs(wl - CAII_VAC[0]) <= 0.6) |
        (np.abs(wl - CAII_VAC[1]) <= 0.6) |
        (np.abs(wl - CAII_VAC[2]) <= 0.6)
    )
    m_nocaii = m_all & (~m_caii)

    out = {"windows": {}}
    dvs = np.linspace(-20.0, 20.0, 81)
    for wname, m in [("full_846.8_869.2", m_all), ("caii_only", m_caii), ("non_caii_cool_lines", m_nocaii)]:
        w_m, f_m, e_m = wl[m], mf[m], me[m]
        iv = 1.0 / (e_m ** 2)
        f_bar = np.sum(f_m * iv) / np.sum(iv)
        chi2_flat = float(np.sum(((f_m - f_bar) / e_m) ** 2))
        wres = {"n_pix": int(m.sum()), "chi2_flat": chi2_flat, "templates": {}}
        for tname, (tw, tf) in tpls.items():
            best = None
            for dv in dvs:
                tv = np.interp(w_m / (1.0 + dv / C_KMS), tw, tf)
                sc = float(np.sum(f_m * tv * iv) / np.sum(tv * tv * iv))
                c2 = float(np.sum(((f_m - sc * tv) / e_m) ** 2))
                if best is None or c2 < best["chi2"]:
                    r_p = float(np.corrcoef(f_m, tv)[0, 1])
                    best = {
                        "chi2": c2,
                        "chi2_red": c2 / float(m.sum()),
                        "dchi2_vs_flat": chi2_flat - c2,
                        "pearson_r": r_p,
                        "dv_kms": float(dv),
                        "scale": sc,
                    }
            wres["templates"][tname] = best
        out["windows"][wname] = wres
    return out


def precompute_template_bank(wl_full: np.ndarray, tw: np.ndarray, tf: np.ndarray,
                             v_grid: np.ndarray) -> np.ndarray:
    """Precompute template evaluated on the full RVS wavelength grid for all v in v_grid."""
    ws = wl_full[None, :] / (1.0 + v_grid[:, None] / C_KMS)
    return np.interp(ws, tw, tf)


def eval_epoch_chi2_from_bank(y_row: np.ndarray, mask_row: np.ndarray, s2: float,
                              T_bank: np.ndarray) -> np.ndarray:
    """Exact chi2(v) using precomputed template bank via BLAS matrix-vector multiply."""
    T = T_bank[:, mask_row]
    yy = float(np.dot(y_row, y_row))
    yt = T @ y_row
    tt = np.sum(T * T, axis=1)
    # sum((y - (yt/tt)*T)^2) = yy - yt^2 / tt
    return (yy - (yt * yt) / tt) / s2


def eval_epoch_chi2_grid(F_row, wl_row, s2, tw, tf, v_grid):
    ws = wl_row[None, :] / (1.0 + v_grid[:, None] / C_KMS)
    T = np.interp(ws, tw, tf)
    sc = np.sum(F_row[None, :] * T, axis=1) / np.sum(T * T, axis=1)
    return np.sum((F_row[None, :] - sc[:, None] * T) ** 2, axis=1) / s2


def build_chi2_matrix(F, wl, masks, sig_emp, tw, tf, v_grid):
    T_bank = precompute_template_bank(wl, tw, tf, v_grid)
    n_ep = len(F)
    mat = np.empty((n_ep, len(v_grid)), dtype=np.float64)
    for i in range(n_ep):
        m = masks[i]
        mat[i] = eval_epoch_chi2_from_bank(F[i, m], m, sig_emp[i] ** 2, T_bank)
    return mat


def fit_sb1_from_chi2_mat(chi2_mat, v_grid, xvec, g_grid, K_grid, idx_use=None):
    """Exact joint 2D spectral SB1 profile likelihood chi2(K) marginalized over gamma."""
    if idx_use is None:
        sub = chi2_mat
        xv = xvec
    else:
        sub = chi2_mat[idx_use]
        xv = xvec[idx_use]
    n_ep = sub.shape[0]
    dv = v_grid[1] - v_grid[0]
    v0 = v_grid[0]
    ii = np.arange(n_ep)[None, :]

    prof_K = np.empty(len(K_grid), dtype=np.float64)
    best_g_for_K = np.empty(len(K_grid), dtype=np.float64)
    for j, K in enumerate(K_grid):
        v_ep = g_grid[:, None] + K * xv[None, :]
        idx_f = (v_ep - v0) / dv
        idx0 = np.clip(np.floor(idx_f).astype(int), 0, len(v_grid) - 2)
        frac = idx_f - idx0
        vals = (1.0 - frac) * sub[ii, idx0] + frac * sub[ii, idx0 + 1]
        tot = np.sum(vals, axis=1)
        m_i = int(np.argmin(tot))
        prof_K[j] = tot[m_i]
        best_g_for_K[j] = g_grid[m_i]

    j_best = int(np.argmin(prof_K))
    return {
        "K_best": float(K_grid[j_best]),
        "gamma_best": float(best_g_for_K[j_best]),
        "chi2_min": float(prof_K[j_best]),
        "prof_K": prof_K,
        "best_g_for_K": best_g_for_K,
    }


def extract_sb1_summary(fit_res, K_grid, g_scale, period_d, mstar_msun=0.323):
    """Extract calibrated 1-sigma error, dchi2 at benchmark K values, and 3-sigma mass limits."""
    prof = fit_res["prof_K"]
    cmin = fit_res["chi2_min"]
    dprof_raw = prof - cmin
    dprof_eff = dprof_raw / g_scale

    def interp_dchi2(K_val):
        return float(np.interp(K_val, K_grid, dprof_raw))

    # 1-sigma interval from dprof_eff <= 1.0
    in1 = K_grid[dprof_eff <= 1.0]
    se_eff = float(0.5 * (in1[-1] - in1[0])) if len(in1) > 1 else np.nan
    in1_raw = K_grid[dprof_raw <= 1.0]
    se_raw = float(0.5 * (in1_raw[-1] - in1_raw[0])) if len(in1_raw) > 1 else np.nan

    # Exact 2-sigma (dchi2_eff=4) and 3-sigma (dchi2_eff=9) bounds on K
    in2 = K_grid[dprof_eff <= 4.0]
    in3 = K_grid[dprof_eff <= 9.0]
    k_lo_3s = float(in3[0]) if len(in3) else np.nan
    k_hi_3s = float(in3[-1]) if len(in3) else np.nan
    k_pos_3s = max(0.0, k_hi_3s)
    k_abs_3s = max(abs(k_lo_3s), abs(k_hi_3s))

    def k_to_mass_msun(k_kms):
        if not np.isfinite(k_kms) or k_kms <= 0:
            return 0.0
        return float(brentq(lambda c: ea.mass_k(mstar_msun, c, period_d) * 0.001 - k_kms, 0.0, 1e9) / 332946.0)

    d0_raw = interp_dchi2(0.0)
    dp16_raw = interp_dchi2(16.0)
    dm16_raw = interp_dchi2(-16.0)
    dp24_raw = interp_dchi2(24.3)
    dm24_raw = interp_dchi2(-24.3)

    return {
        "K_best_kms": fit_res["K_best"],
        "gamma_best_kms": fit_res["gamma_best"],
        "se_raw_kms": se_raw,
        "se_cal_kms": se_eff,
        "chi2_min": cmin,
        "dchi2_raw_K0": d0_raw,
        "dchi2_cal_K0": d0_raw / g_scale,
        "dchi2_raw_Kp16": dp16_raw,
        "dchi2_cal_Kp16": dp16_raw / g_scale,
        "dchi2_raw_Km16": dm16_raw,
        "dchi2_cal_Km16": dm16_raw / g_scale,
        "dchi2_raw_Kp24p3": dp24_raw,
        "dchi2_cal_Kp24p3": dp24_raw / g_scale,
        "dchi2_raw_Km24p3": dm24_raw,
        "dchi2_cal_Km24p3": dm24_raw / g_scale,
        "K_95_interval_kms": [float(in2[0]), float(in2[-1])] if len(in2) else [np.nan, np.nan],
        "K_3sigma_interval_kms": [k_lo_3s, k_hi_3s],
        "K_pos_3sigma_kms": k_pos_3s,
        "K_abs_3sigma_kms": k_abs_3s,
        "max_mass_pos_3sigma_msun": k_to_mass_msun(k_pos_3s),
        "max_mass_abs_3sigma_msun": k_to_mass_msun(k_abs_3s),
        "max_mass_pos_3sigma_mjup": k_to_mass_msun(k_pos_3s) * 1047.56,
        "max_mass_abs_3sigma_mjup": k_to_mass_msun(k_abs_3s) * 1047.56,
    }


def eval_sb2_chi2(ep_data, tw, tf, gamma, K1, K2, qL, xvec):
    """Exact 2D pixel-level SB2 spectral chi2."""
    f1 = 1.0 / (1.0 + qL)
    f2 = qL / (1.0 + qL)
    tot = 0.0
    for i, (y, w, s2) in enumerate(ep_data):
        v1 = gamma + K1 * xvec[i]
        v2 = gamma - K2 * xvec[i]
        t1 = np.interp(w / (1.0 + v1 / C_KMS), tw, tf)
        if qL > 0.0:
            t2 = np.interp(w / (1.0 + v2 / C_KMS), tw, tf)
            M = f1 * t1 + f2 * t2
        else:
            M = t1
        sc = np.sum(y * M) / np.sum(M * M)
        tot += np.sum((y - sc * M) ** 2) / s2
    return float(tot)


def run_correlated_controls(data: dict, tw: np.ndarray, tf: np.ndarray,
                            v_grid: np.ndarray, g_grid: np.ndarray, K_grid: np.ndarray,
                            n_mc: int = 80) -> dict:
    """Empirical correlated-residual Monte Carlo controls.
    Takes the ACTUAL 24 epoch residuals R_i = F_i - M_0(gamma0), applies random circular
    wavelength shifts to each epoch residual (preserving exact pixel autocorrelation,
    non-Gaussianity, and per-epoch noise amplitude), and adds noiseless PHOENIX 3500K
    templates with known injected SB1 or SB2 orbits.
    """
    rng = np.random.default_rng(RNG_SEED)
    wl, F, masks, sig_emp = data["wl"], data["F"], data["masks"], data["sig_emp"]
    x1p = data["meta"]["x1p"].to_numpy()
    x2p = data["meta"]["x2p"].to_numpy()
    gamma_true = -60.5

    # Extract actual residuals around best constant-RV template model
    ep_wl = [wl[masks[i]] for i in range(len(F))]
    ep_s2 = [sig_emp[i] ** 2 for i in range(len(F))]
    ep_res = []
    for i in range(len(F)):
        y = F[i, masks[i]]
        t0 = np.interp(ep_wl[i] / (1.0 + gamma_true / C_KMS), tw, tf)
        sc = np.sum(y * t0) / np.sum(t0 * t0)
        ep_res.append(y - sc * t0)

    def make_sim_F(mode, K1, K2, qL, xvec):
        sim = []
        f1 = 1.0 / (1.0 + qL)
        f2 = qL / (1.0 + qL)
        for i in range(len(F)):
            r = ep_res[i]
            shift = int(rng.integers(0, len(r)))
            r_sh = np.roll(r, shift)
            if rng.random() < 0.5:
                r_sh = r_sh[::-1]
            v1 = gamma_true + K1 * xvec[i]
            t1 = np.interp(ep_wl[i] / (1.0 + v1 / C_KMS), tw, tf)
            if mode == "sb2" and qL > 0.0:
                v2 = gamma_true - K2 * xvec[i]
                t2 = np.interp(ep_wl[i] / (1.0 + v2 / C_KMS), tw, tf)
                M = f1 * t1 + f2 * t2
            else:
                M = t1
            sim.append(M + r_sh)
        return sim

    # Precompute template bank ONCE for ultra-fast exact chi2(v) evaluation!
    T_bank = precompute_template_bank(wl, tw, tf, v_grid)

    # 1. Null controls (K=0): calibrate exact empirical uncertainty & dchi2 scaling g_emp!
    null_K1p, null_K2p = [], []
    null_dc1p, null_dc2p = [], []
    null_sb2_dchi2_24p3 = []
    null_sb2_dchi2_22p3 = []
    null_sb2_dchi2_16 = []
    print(f"Running {n_mc} empirical correlated-residual null controls...")
    for mc in range(n_mc):
        sim = make_sim_F("sb1", 0.0, 0.0, 0.0, x2p)
        mat = np.empty((len(F), len(v_grid)), dtype=np.float64)
        for i in range(len(F)):
            mat[i] = eval_epoch_chi2_from_bank(sim[i], masks[i], ep_s2[i], T_bank)
        f1 = fit_sb1_from_chi2_mat(mat, v_grid, x1p, g_grid, K_grid)
        f2 = fit_sb1_from_chi2_mat(mat, v_grid, x2p, g_grid, K_grid)
        null_K1p.append(f1["K_best"])
        null_K2p.append(f2["K_best"])
        k0_i = int(np.argmin(np.abs(K_grid)))
        null_dc1p.append(float(f1["prof_K"][k0_i] - f1["chi2_min"]))
        null_dc2p.append(float(f2["prof_K"][k0_i] - f2["chi2_min"]))

        # Also evaluate SB2 twin dchi2 = chi2(twin) - chi2(null) under K=0!
        ep_sim = [(sim[i], ep_wl[i], ep_s2[i]) for i in range(len(F))]
        c0 = eval_sb2_chi2(ep_sim, tw, tf, gamma_true, 0.0, 0.0, 0.0, x2p)
        null_sb2_dchi2_16.append(eval_sb2_chi2(ep_sim, tw, tf, gamma_true, 16.0, 16.0, 1.0, x2p) - c0)
        null_sb2_dchi2_22p3.append(eval_sb2_chi2(ep_sim, tw, tf, gamma_true, 22.3, 22.3, 1.0, x2p) - c0)
        null_sb2_dchi2_24p3.append(eval_sb2_chi2(ep_sim, tw, tf, gamma_true, 24.3, 24.3, 1.0, x2p) - c0)

    # Empirical noise-correlation inflation factor g_emp = mean(dchi2_raw under null) (since E[chi2_1] = 1)
    g_emp_1p = float(np.mean(null_dc1p))
    g_emp_2p = float(np.mean(null_dc2p))
    g_emp = float(0.5 * (g_emp_1p + g_emp_2p))

    # 2. Injected SB1 controls (40 realizations each)
    n_inj = 40
    sb1_injections = []
    for label, xvec, K_inj in [
        ("1P_K+16", x1p, +16.0),
        ("2P_K+16", x2p, +16.0),
        ("2P_K-16", x2p, -16.0),
        ("2P_K+24.3", x2p, +24.3),
    ]:
        rec_K, rec_dc0 = [], []
        for _ in range(n_inj):
            sim = make_sim_F("sb1", K_inj, 0.0, 0.0, xvec)
            mat = np.empty((len(F), len(v_grid)), dtype=np.float64)
            for i in range(len(F)):
                mat[i] = eval_epoch_chi2_from_bank(sim[i], masks[i], ep_s2[i], T_bank)
            fr = fit_sb1_from_chi2_mat(mat, v_grid, xvec, g_grid, K_grid)
            k0_i = int(np.argmin(np.abs(K_grid)))
            rec_K.append(fr["K_best"])
            rec_dc0.append(float(fr["prof_K"][k0_i] - fr["chi2_min"]))
        sb1_injections.append({
            "case": label,
            "K_inj_kms": K_inj,
            "n_trials": n_inj,
            "K_rec_mean_kms": float(np.mean(rec_K)),
            "K_rec_sd_kms": float(np.std(rec_K, ddof=1)),
            "K_rec_bias_kms": float(np.mean(rec_K) - K_inj),
            "dchi2_vs_null_median": float(np.median(rec_dc0)),
            "dchi2_vs_null_q16": float(np.percentile(rec_dc0, 16)),
            "dchi2_vs_null_q84": float(np.percentile(rec_dc0, 84)),
            "frac_detect_dchi2_gt_9g": float(np.mean(np.array(rec_dc0) > 9.0 * g_emp)),
        })

    # 3. Injected SB2 controls (40 realizations each) at 2P = 53.343 d
    # Check both: (a) what dchi2 = chi2(twin_model) - chi2(K=0) looks like when twin IS real!
    #             (b) what SB1 K_best looks like when equal-mass twin IS real (verifying SB1 blindness!)
    sb2_injections = []
    for label, K1_i, K2_i, qL_i in [
        ("SB2_twin_K16", 16.0, 16.0, 1.0),
        ("SB2_twin_K22.3_0.25Msun", 22.3, 22.3, 1.0),
        ("SB2_twin_K24.3_0.323Msun", 24.3, 24.3, 1.0),
        ("SB2_twin_K30", 30.0, 30.0, 1.0),
        ("SB2_qL0.5_K1_20_K2_26.3", 20.0, 26.3, 0.5),
    ]:
        dc_twin_minus_null = []
        rec_K_sb1 = []
        for _ in range(n_inj):
            sim = make_sim_F("sb2", K1_i, K2_i, qL_i, x2p)
            ep_sim = [(sim[i], ep_wl[i], ep_s2[i]) for i in range(len(F))]
            c_null = eval_sb2_chi2(ep_sim, tw, tf, gamma_true, 0.0, 0.0, 0.0, x2p)
            c_true = eval_sb2_chi2(ep_sim, tw, tf, gamma_true, K1_i, K2_i, qL_i, x2p)
            dc_twin_minus_null.append(c_true - c_null)  # NEGATIVE when SB2 beats null!
            # Check what SB1 fit recovers on this SB2 injection
            mat = np.empty((len(F), len(v_grid)), dtype=np.float64)
            for i in range(len(F)):
                mat[i] = eval_epoch_chi2_from_bank(sim[i], masks[i], ep_s2[i], T_bank)
            fr = fit_sb1_from_chi2_mat(mat, v_grid, x2p, g_grid, K_grid)
            rec_K_sb1.append(fr["K_best"])
        sb2_injections.append({
            "case": label,
            "K1_inj": K1_i, "K2_inj": K2_i, "qL_inj": qL_i,
            "n_trials": n_inj,
            "dchi2_sb2_minus_null_mean": float(np.mean(dc_twin_minus_null)),
            "dchi2_sb2_minus_null_sd": float(np.std(dc_twin_minus_null, ddof=1)),
            "dchi2_sb2_minus_null_q16": float(np.percentile(dc_twin_minus_null, 16)),
            "dchi2_sb2_minus_null_q84": float(np.percentile(dc_twin_minus_null, 84)),
            "dchi2_sb2_minus_null_max": float(np.max(dc_twin_minus_null)),
            "sb1_recovered_K_mean": float(np.mean(rec_K_sb1)),
            "sb1_recovered_K_sd": float(np.std(rec_K_sb1, ddof=1)),
        })

    return {
        "n_mc_null": n_mc,
        "null_1P_K_mean_kms": float(np.mean(null_K1p)),
        "null_1P_K_sd_kms": float(np.std(null_K1p, ddof=1)),
        "null_2P_K_mean_kms": float(np.mean(null_K2p)),
        "null_2P_K_sd_kms": float(np.std(null_K2p, ddof=1)),
        "g_emp_1P": g_emp_1p,
        "g_emp_2P": g_emp_2p,
        "g_emp_combined": g_emp,
        "null_dchi2_1P_q95": float(np.percentile(null_dc1p, 95)),
        "null_dchi2_2P_q95": float(np.percentile(null_dc2p, 95)),
        "null_sb2_twin_minus_null": {
            "K16": {"mean": float(np.mean(null_sb2_dchi2_16)), "sd": float(np.std(null_sb2_dchi2_16, ddof=1))},
            "K22.3": {"mean": float(np.mean(null_sb2_dchi2_22p3)), "sd": float(np.std(null_sb2_dchi2_22p3, ddof=1))},
            "K24.3": {"mean": float(np.mean(null_sb2_dchi2_24p3)), "sd": float(np.std(null_sb2_dchi2_24p3, ddof=1))},
        },
        "sb1_injections": sb1_injections,
        "sb2_injections": sb2_injections,
        "null_samples": {"K1p": null_K1p, "K2p": null_K2p},
    }


def main():
    print("=== 1. Verifying provenance ===")
    prov = verify_provenance()
    print(f"Verified prediction.json SHA-256={prov['prediction_sha256'][:16]}..., P={prov['period_median_d']:.6f} d")

    print("=== 2. Loading Gaia DR4 RVS spectra & PHOENIX templates ===")
    data = load_spectra_and_meta()
    npz = np.load(TPL_DIR / "phoenix_rvs_templates.npz")
    wl_hi = npz["wl_hires_nm"]

    tpls_flat = {
        "T3500_m05": (npz["wl_rvs_grid_nm"], npz["t3500_g50_m05_rvs11500_flat"]),
        "T3500_m00": (npz["wl_rvs_grid_nm"], npz["t3500_g50_m00_rvs11500_flat"]),
        "T5500_m00": (npz["wl_rvs_grid_nm"], npz["t5500_g45_m00_rvs11500_flat"]),
    }
    tpls_unflat = {
        "T3500_m05_unflat": (npz["wl_rvs_grid_nm"], npz["t3500_g50_m05_rvs11500"]),
        "T5500_m00_unflat": (npz["wl_rvs_grid_nm"], npz["t5500_g45_m00_rvs11500"]),
    }

    # Check mean spectrum match
    mean_cmp = analyze_mean_spectrum(data, {**tpls_flat, **tpls_unflat})
    for wn, wr in mean_cmp["windows"].items():
        print(f"\nMean RVS [{wn}] (N={wr['n_pix']}, flat chi2={wr['chi2_flat']:.1f}):")
        for tn in ["T3500_m05", "T3500_m00", "T5500_m00", "T3500_m05_unflat", "T5500_m00_unflat"]:
            r = wr["templates"][tn]
            print(f"  {tn:18s}: chi2={r['chi2']:7.1f} (red={r['chi2_red']:.3f}), dchi2={r['dchi2_vs_flat']:6.1f}, r={r['pearson_r']:.4f}, dv={r['dv_kms']:+5.1f}")

    # 3. Per-epoch RV extraction (wide + local) & comparison to Gaia DR4
    print("\n=== 3. Per-epoch RV extraction (24 epochs) ===")
    v_grid = np.linspace(-180.0, 60.0, 481)    # 0.5 km/s grid
    v_wide = np.linspace(-700.0, 500.0, 1201)  # 1.0 km/s wide grid (CU6 outlier reproduction)
    g_grid = np.linspace(-80.0, -45.0, 71)
    K_grid = np.linspace(-45.0, 45.0, 181)

    chi2_mats = {}
    per_epoch_df = data["meta"][[
        "transit_id", "time", "bjd_tdb", "tcb_minus_tdb_s", "combined_ccds",
        "contaminated", "valid", "outlier_status", "rv_invalid_reason", "flags",
        "clean", "grvs", "rv", "rv_error", "sig_emp", "n_pix_fit", "n_pix_clipped",
        "x1p", "x2p",
    ]].copy()
    per_epoch_df = per_epoch_df.rename(columns={"rv": "gaia_rv", "rv_error": "gaia_rv_error"})

    for tn, (tw, tf) in tpls_flat.items():
        mat = build_chi2_matrix(data["F"], data["wl"], data["masks"], data["sig_emp"], tw, tf, v_grid)
        chi2_mats[tn] = mat
        mat_w = build_chi2_matrix(data["F"], data["wl"], data["masks"], data["sig_emp"], tw, tf, v_wide)
        rv_l, err_l, rv_w, dchi_l = [], [], [], []
        for i in range(len(data["F"])):
            c = mat[i]
            k = int(np.argmin(c))
            rv_l.append(float(v_grid[k]))
            if 1 <= k <= len(v_grid) - 2:
                curv = (c[k - 1] - 2.0 * c[k] + c[k + 1]) / (0.5 ** 2)
                err_l.append(float(np.sqrt(2.0 / curv)) if curv > 0 else np.nan)
            else:
                err_l.append(np.nan)
            dchi_l.append(float(np.median(c) - c[k]))
            rv_w.append(float(v_wide[int(np.argmin(mat_w[i]))]))
        per_epoch_df[f"{tn}_rv_wide"] = rv_w
        per_epoch_df[f"{tn}_rv_loc"] = rv_l
        per_epoch_df[f"{tn}_rve_raw"] = err_l
        per_epoch_df[f"{tn}_dchi2"] = dchi_l

    # 4. Run empirical correlated-residual Monte Carlo controls FIRST to get g_emp!
    print("\n=== 4. Running empirical correlated-residual Monte Carlo controls ===")
    tw_35, tf_35 = tpls_flat["T3500_m05"]
    controls = run_correlated_controls(data, tw_35, tf_35, v_grid, g_grid, K_grid, n_mc=80)
    g_emp = controls["g_emp_combined"]
    # Conservative correlation inflation factor: max of lag-1 analytic and empirical MC!
    g_cal = max(data["g_corr_lag1"], g_emp)
    print(f"Pixel autocorrelation: rho1={data['rho_med'][1]:+.4f}, rho2={data['rho_med'][2]:+.4f}, rho3={data['rho_med'][3]:+.4f}")
    print(f"Analytic lag-1 inflation g_lag1={data['g_corr_lag1']:.3f}; empirical MC g_emp={g_emp:.3f} (1P={controls['g_emp_1P']:.3f}, 2P={controls['g_emp_2P']:.3f}); adopted g_cal={g_cal:.3f}")
    print(f"Null MC K_sd: 1P={controls['null_1P_K_sd_kms']:.2f} km/s, 2P={controls['null_2P_K_sd_kms']:.2f} km/s")
    for inj in controls["sb1_injections"]:
        print(f"  SB1 inj {inj['case']:10s}: rec={inj['K_rec_mean_kms']:+6.2f} +/- {inj['K_rec_sd_kms']:.2f} (bias={inj['K_rec_bias_kms']:+.2f}), med dchi2={inj['dchi2_vs_null_median']:.1f}, det(>9g)={100*inj['frac_detect_dchi2_gt_9g']:.0f}%")
    for inj in controls["sb2_injections"]:
        print(f"  SB2 inj {inj['case']:25s}: dchi2(SB2-null)={inj['dchi2_sb2_minus_null_mean']:+6.2f} +/- {inj['dchi2_sb2_minus_null_sd']:.2f} (max={inj['dchi2_sb2_minus_null_max']:+6.2f}) | SB1_K={inj['sb1_recovered_K_mean']:+5.2f}+/-{inj['sb1_recovered_K_sd']:.2f}")

    # Scale raw per-epoch errors by sqrt(g_cal)
    for tn in tpls_flat:
        per_epoch_df[f"{tn}_rve_cal"] = per_epoch_df[f"{tn}_rve_raw"] * np.sqrt(g_cal)
    per_epoch_df.to_csv(OUT_DIR / "epoch_rvs_comparison.csv", index=False)

    # 5. Locked epic211_rv.solve() per-epoch linear fits for comparison!
    print("\n=== 5. Per-epoch linear orbit fits (locked epic211_rv.solve) ===")
    linear_fits = []
    # Compare Gaia DR4 clean(6), valid(7), and PHOENIX 3500K on clean(6), valid(7), and high-dchi2/all(24)
    for label, sub_mask, rv_col, err_col in [
        ("Gaia_DR4_5500K_clean6", per_epoch_df["clean"].values, "gaia_rv", "gaia_rv_error"),
        ("Gaia_DR4_5500K_valid7", per_epoch_df["valid"].values, "gaia_rv", "gaia_rv_error"),
        ("PHOENIX_3500K_same_clean6", per_epoch_df["clean"].values, "T3500_m05_rv_loc", "T3500_m05_rve_cal"),
        ("PHOENIX_3500K_same_valid7", per_epoch_df["valid"].values, "T3500_m05_rv_loc", "T3500_m05_rve_cal"),
        ("PHOENIX_3500K_all24_loc", np.ones(24, bool), "T3500_m05_rv_loc", "T3500_m05_rve_cal"),
        ("PHOENIX_3500K_dchi2gt10_n16", (per_epoch_df["T3500_m05_dchi2"] >= 10.0).values, "T3500_m05_rv_loc", "T3500_m05_rve_cal"),
        ("PHOENIX_5500K_same_clean6", per_epoch_df["clean"].values, "T5500_m00_rv_loc", "T5500_m00_rve_cal"),
    ]:
        df_sub = pd.DataFrame({
            "source": "Gaia",
            "bjd_tdb": per_epoch_df.loc[sub_mask, "bjd_tdb"].to_numpy(),
            "as_written": per_epoch_df.loc[sub_mask, "bjd_tdb"].to_numpy(),
            "rv": per_epoch_df.loc[sub_mask, rv_col].to_numpy(),
            "rv_error": per_epoch_df.loc[sub_mask, err_col].to_numpy(),
        })
        df_sub = df_sub.dropna(subset=["rv", "rv_error"])
        for tw in (False, True):
            s = erv.solve(df_sub, twin=tw, floor=0.0, written=False)
            l = erv.loo(df_sub, tw, 0.0)
            s.update(label=label, loo_min=float(min(l)), loo_max=float(max(l)))
            linear_fits.append(s)
    lin_df = pd.DataFrame(linear_fits)
    lin_df.to_csv(OUT_DIR / "per_epoch_linear_fits.csv", index=False)
    print(lin_df[["label", "period_x", "n", "amplitude_kms", "inflated_se", "z", "p_gof", "loo_min", "loo_max"]].round(3).to_string(index=False))

    # 6. Primary Joint 2D Spectral SB1 Analysis across all 24 epochs
    print("\n=== 6. Primary Joint 2D Spectral SB1 Fits (ALL 24 EPOCHS) ===")
    x1p = data["meta"]["x1p"].to_numpy()
    x2p = data["meta"]["x2p"].to_numpy()
    p1 = prov["period_median_d"]
    p2 = prov["period_2x_d"]

    joint_sb1 = {}
    joint_profiles = {}
    for tn in ["T3500_m05", "T3500_m00", "T5500_m00"]:
        joint_sb1[tn] = {}
        for pname, xv, per in [("1P", x1p, p1), ("2P", x2p, p2)]:
            fr = fit_sb1_from_chi2_mat(chi2_mats[tn], v_grid, xv, g_grid, K_grid)
            summ = extract_sb1_summary(fr, K_grid, g_cal, per)
            # Leave-one-epoch-out across all 24 epochs
            loo_Ks = []
            for drop in range(24):
                keep = np.arange(24) != drop
                loo_Ks.append(fit_sb1_from_chi2_mat(chi2_mats[tn], v_grid, xv, g_grid, K_grid, keep)["K_best"])
            summ["loo_K_min_kms"] = float(min(loo_Ks))
            summ["loo_K_max_kms"] = float(max(loo_Ks))
            joint_sb1[tn][pname] = summ
            joint_profiles[(tn, pname)] = fr["prof_K"] - fr["chi2_min"]
            print(
                f"  {tn:10s} {pname}: gamma={summ['gamma_best_kms']:+6.2f}, "
                f"K={summ['K_best_kms']:+6.2f} +/- {summ['se_cal_kms']:.2f} km/s (LOO [{summ['loo_K_min_kms']:+.1f}, {summ['loo_K_max_kms']:+.1f}]) | "
                f"dchi2_cal: K=0:{summ['dchi2_cal_K0']:5.2f}, +16:{summ['dchi2_cal_Kp16']:5.2f}, -16:{summ['dchi2_cal_Km16']:5.2f} | "
                f"3sig M2_max={summ['max_mass_pos_3sigma_msun']:.3f} Msun (abs {summ['max_mass_abs_3sigma_msun']:.3f})"
            )

    # Sensitivity checks for primary T3500_m05:
    # (a) Subsets: ccds>=2 (23), sig<0.55 (15), Gaia valid (7), Gaia clean (6), unflattened template,
    #     Ca II-only pixels vs non-Ca II cool-line pixels, and R_eff = 8000 / 9500 / 13000
    print("\n=== 7. Sensitivity & Ephemeris-Propagation Checks (T3500_m05) ===")
    sens_rows = []
    subsets = [
        ("all_24", np.ones(24, bool)),
        ("ccds_ge_2_n23", (data["meta"]["combined_ccds"] >= 2).values),
        ("sig_lt_0.55_n16", (data["sig_emp"] < 0.55)),
        ("gaia_valid_n7", data["meta"]["valid"].values),
        ("gaia_clean_n6", data["meta"]["clean"].values),
        ("gaia_invalid_n17", (~data["meta"]["valid"]).values),
    ]
    for sname, smask in subsets:
        idx = np.flatnonzero(smask)
        for pname, xv, per in [("1P", x1p, p1), ("2P", x2p, p2)]:
            fr = fit_sb1_from_chi2_mat(chi2_mats["T3500_m05"], v_grid, xv, g_grid, K_grid, idx)
            su = extract_sb1_summary(fr, K_grid, g_cal, per)
            sens_rows.append({"variant": sname, "period": pname, "n_ep": int(len(idx)), **su})

    # Spectral sub-windows (Ca II vs non-Ca II) and alternative R_eff
    m_caii_wl = (
        (np.abs(data["wl"] - CAII_VAC[0]) <= 0.6) |
        (np.abs(data["wl"] - CAII_VAC[1]) <= 0.6) |
        (np.abs(data["wl"] - CAII_VAC[2]) <= 0.6)
    )
    for wlabel, wmask in [("caii_windows_only", m_caii_wl), ("non_caii_lines_only", ~m_caii_wl)]:
        sub_masks = data["masks"] & wmask[None, :]
        mat_sub = build_chi2_matrix(data["F"], data["wl"], sub_masks, data["sig_emp"], tw_35, tf_35, v_grid)
        for pname, xv, per in [("1P", x1p, p1), ("2P", x2p, p2)]:
            fr = fit_sb1_from_chi2_mat(mat_sub, v_grid, xv, g_grid, K_grid)
            su = extract_sb1_summary(fr, K_grid, g_cal, per)
            sens_rows.append({"variant": wlabel, "period": pname, "n_ep": 24, **su})

    # Unflattened & alternate R_eff templates
    for rlabel, R_val, flat_flag in [
        ("T3500_m05_unflat_R11500", 11500.0, False),
        ("T3500_m05_R8000", 8000.0, True),
        ("T3500_m05_R9500", 9500.0, True),
        ("T3500_m05_R13000", 13000.0, True),
    ]:
        tw_r, tf_r = make_convolved_template(wl_hi, npz["t3500_g50_m05_hires"], R_val, flat_flag)
        mat_r = build_chi2_matrix(data["F"], data["wl"], data["masks"], data["sig_emp"], tw_r, tf_r, v_grid)
        for pname, xv, per in [("1P", x1p, p1), ("2P", x2p, p2)]:
            fr = fit_sb1_from_chi2_mat(mat_r, v_grid, xv, g_grid, K_grid)
            su = extract_sb1_summary(fr, K_grid, g_cal, per)
            sens_rows.append({"variant": rlabel, "period": pname, "n_ep": 24, **su})

    # Ephemeris posterior draw propagation (64 evenly spaced draws out of 4096)
    draw_idx = np.linspace(0, 4095, 64, dtype=int)
    ephem_K1, ephem_K2 = [], []
    for di in draw_idx:
        ephem_K1.append(fit_sb1_from_chi2_mat(chi2_mats["T3500_m05"], v_grid, data["x1_draws"][:, di], g_grid, K_grid)["K_best"])
        ephem_K2.append(fit_sb1_from_chi2_mat(chi2_mats["T3500_m05"], v_grid, data["x2_draws"][:, di], g_grid, K_grid)["K_best"])
    ephem_sd = {"1P_timing_sd_kms": float(np.std(ephem_K1)), "2P_timing_sd_kms": float(np.std(ephem_K2))}
    print(f"Ephemeris timing propagation across 64 posterior draws: 1P sd={ephem_sd['1P_timing_sd_kms']:.3f} km/s, 2P sd={ephem_sd['2P_timing_sd_kms']:.3f} km/s")

    sens_df = pd.DataFrame(sens_rows)
    sens_df.to_csv(OUT_DIR / "joint_2d_sensitivity.csv", index=False)
    print(sens_df[["variant", "period", "n_ep", "K_best_kms", "se_cal_kms", "dchi2_cal_K0", "dchi2_cal_Kp16", "dchi2_cal_Km16"]].round(2).to_string(index=False))

    # 8. Quantitative SB2 Risk Analysis at 2P = 53.34305 d (and 1P)
    print("\n=== 8. Quantitative SB2 Risk Analysis (2P = 53.34305 d) ===")
    ep_data = [(data["F"][i, data["masks"][i]], data["wl"][data["masks"][i]], data["sig_emp"][i] ** 2) for i in range(24)]

    # 8a. Equal-mass twin SB2 (qL=1.0, K1=K2=K) with BOTH fixed R=11500 AND nuisance-marginalized R_eff!
    K_twin_grid = np.array([0.0, 5.0, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0, 22.3, 24.3, 27.0, 30.0, 35.0, 40.0])
    R_nuis_list = [7000.0, 8500.0, 10000.0, 11500.0, 13000.0]
    tpl_nuis = {R: make_convolved_template(wl_hi, npz["t3500_g50_m05_hires"], R, True) for R in R_nuis_list}

    # Find best baseline gamma at each R_eff
    base_by_R = {}
    for R, (tw_r, tf_r) in tpl_nuis.items():
        gs_fine = np.linspace(-64.0, -58.0, 13)
        cs = [eval_sb2_chi2(ep_data, tw_r, tf_r, g, 0.0, 0.0, 0.0, x2p) for g in gs_fine]
        k = int(np.argmin(cs))
        base_by_R[R] = {"gamma": float(gs_fine[k]), "chi2": float(cs[k])}

    c_base_R11500 = base_by_R[11500.0]["chi2"]
    g_base_R11500 = base_by_R[11500.0]["gamma"]
    c_base_bestR = min(v["chi2"] for v in base_by_R.values())
    bestR_null = min(base_by_R, key=lambda R: base_by_R[R]["chi2"])

    twin_rows = []
    for K in K_twin_grid:
        c_fix = eval_sb2_chi2(ep_data, tw_35, tf_35, g_base_R11500, K, K, 1.0, x2p)
        # Marginalize over R_eff >= 7000 (and check R_eff <= 11500 physical instrumental ceiling!)
        c_by_R = {R: eval_sb2_chi2(ep_data, tpl_nuis[R][0], tpl_nuis[R][1], base_by_R[R]["gamma"], K, K, 1.0, x2p) for R in R_nuis_list}
        c_marg_allR = min(c_by_R.values())
        bestR_K = min(c_by_R, key=lambda R: c_by_R[R])
        c_marg_physR = min(c_by_R[R] for R in [7000.0, 8500.0, 10000.0, 11500.0])  # cannot be narrower than Gaia RVS R=11500!
        twin_rows.append({
            "K_twin_kms": float(K),
            "dv_max_kms": float(2.0 * K),
            "dchi2_raw_R11500": float(c_fix - c_base_R11500),
            "dchi2_cal_R11500": float((c_fix - c_base_R11500) / g_cal),
            "dchi2_raw_margR_phys": float(c_marg_physR - c_base_bestR),
            "dchi2_cal_margR_phys": float((c_marg_physR - c_base_bestR) / g_cal),
            "dchi2_raw_margR_all": float(c_marg_allR - c_base_bestR),
            "dchi2_cal_margR_all": float((c_marg_allR - c_base_bestR) / g_cal),
            "best_R_eff": float(bestR_K),
        })
    twin_df = pd.DataFrame(twin_rows)
    twin_df.to_csv(OUT_DIR / "sb2_twin_profile.csv", index=False)
    print(f"Baseline null best R_eff={bestR_null:.0f} (chi2={c_base_bestR:.2f}) vs R=11500 (chi2={c_base_R11500:.2f}, dchi2_raw={c_base_R11500-c_base_bestR:.2f})")
    print(twin_df.round(2).to_string(index=False))

    # 8b. Full 2D grid over (q_L, K1) at 2P = 53.343 d (using physical M-dwarf mass-luminosity q_m = q_L^0.4 -> K2 = K1 / q_m)
    qL_grid = [0.0, 0.10, 0.25, 0.50, 0.75, 1.0]
    K1_grid = np.array([-30.0, -24.3, -22.3, -20.0, -16.0, -12.0, -8.0, -4.0, 0.0, 4.0, 8.0, 12.0, 16.0, 20.0, 22.3, 24.3, 30.0])
    sb2_grid_rows = []
    for qL in qL_grid:
        qm = 1.0 if qL == 1.0 else (0.0 if qL == 0.0 else qL ** 0.4)
        for K1 in K1_grid:
            K2 = (K1 / qm) if qL > 0.0 else 0.0
            # Optimize gamma on [-64, -57] step 1 km/s
            c_min = min(eval_sb2_chi2(ep_data, tw_35, tf_35, g, K1, K2, qL, x2p) for g in np.linspace(-64.0, -57.0, 8))
            sb2_grid_rows.append({
                "q_L": qL, "q_m_assumed": round(qm, 3),
                "K1_kms": float(K1), "K2_kms": float(K2),
                "dv_max_kms": float(abs(K1) + abs(K2)) if qL > 0 else float(abs(K1)),
                "dchi2_raw_vs_null": float(c_min - c_base_R11500),
                "dchi2_cal_vs_null": float((c_min - c_base_R11500) / g_cal),
            })
    sb2_grid_df = pd.DataFrame(sb2_grid_rows)
    sb2_grid_df.to_csv(OUT_DIR / "sb2_2d_grid_2P.csv", index=False)

    # 8c. Phase-binned quadrature vs conjunction diagnostic (model-independent check!)
    quad = np.abs(x2p) >= 0.65
    conj = np.abs(x2p) <= 0.40
    pos_q = x2p >= 0.65
    neg_q = x2p <= -0.65

    def stack_sub(m_ep):
        W = np.where(np.isfinite(data["F"][m_ep]), (1.0 / data["sig_emp"][m_ep] ** 2)[:, None], 0.0)
        num = np.sum(np.where(np.isfinite(data["F"][m_ep]), data["F"][m_ep] * W, 0.0), axis=0)
        den = np.sum(W, axis=0)
        fl = np.where(den > 0, num / np.maximum(den, 1e-12), np.nan)
        er = np.where(den > 0, 1.0 / np.sqrt(np.maximum(den, 1e-12)), np.nan)
        return fl, er

    phase_stacks = {}
    phase_summary = {}
    v0_ref = float(data["all_rvs"]["radial_velocity_single"])
    for pname, m_ep in [("all", np.ones(24, bool)), ("quad", quad), ("conj", conj), ("quad_pos", pos_q), ("quad_neg", neg_q)]:
        fl, er = stack_sub(m_ep)
        phase_stacks[pname] = (fl, er)
        m_wl = np.isfinite(fl) & (data["wl"] >= WL_MIN_FIT) & (data["wl"] <= WL_MAX_FIT)
        vs = np.linspace(-80.0, -40.0, 81)
        c_v = eval_epoch_chi2_grid(fl[m_wl], data["wl"][m_wl], np.median(er[m_wl]) ** 2, tw_35, tf_35, vs)
        # Measure Ca II core depths
        depths = []
        for w0 in CAII_VAC:
            w_obs = w0 * (1.0 + v0_ref / C_KMS)
            mc = np.abs(data["wl"] - w_obs) <= 0.04
            depths.append(float(1.0 - np.nanmin(fl[mc])))
        phase_summary[pname] = {
            "n_epochs": int(m_ep.sum()),
            "median_pix_err": float(np.nanmedian(er[m_wl])),
            "rv_best_3500K_kms": float(vs[int(np.argmin(c_v))]),
            "caii_depths": depths,
            "caii_mean_depth": float(np.mean(depths)),
        }

    # 9. Same-day transit pair internal consistency diagnostic (pairs within <0.25 day!)
    print("\n=== 9. Same-day transit pair diagnostic (dt < 0.25 d) ===")
    pairs = []
    t_bjd = per_epoch_df["bjd_tdb"].to_numpy()
    for i in range(len(t_bjd) - 1):
        dt_hr = (t_bjd[i + 1] - t_bjd[i]) * 24.0
        if dt_hr < 6.0:
            r1, r2 = per_epoch_df.iloc[i], per_epoch_df.iloc[i + 1]
            pairs.append({
                "idx_pair": f"{i}-{i+1}",
                "dt_hours": round(float(dt_hr), 2),
                "x2p": round(float(r1["x2p"]), 3),
                "gaia_rv_1": None if pd.isna(r1["gaia_rv"]) else round(float(r1["gaia_rv"]), 2),
                "gaia_rv_2": None if pd.isna(r2["gaia_rv"]) else round(float(r2["gaia_rv"]), 2),
                "gaia_valid_pair": f"{bool(r1['valid'])}/{bool(r2['valid'])}",
                "gaia_inv_pair": f"{int(r1['rv_invalid_reason'])}/{int(r2['rv_invalid_reason'])}",
                "t3500_rv_1": round(float(r1["T3500_m05_rv_loc"]), 2),
                "t3500_rv_2": round(float(r2["T3500_m05_rv_loc"]), 2),
                "sig_pair": f"{r1['sig_emp']:.3f}/{r2['sig_emp']:.3f}",
            })
    print(pd.DataFrame(pairs).to_string(index=False))

    # 10. Save master JSON summary
    master = {
        "provenance": prov,
        "noise_calibration": {
            "per_epoch_sig_min": float(data["sig_emp"].min()),
            "per_epoch_sig_median": float(np.median(data["sig_emp"])),
            "per_epoch_sig_max": float(data["sig_emp"].max()),
            "autocorr_median": data["rho_med"],
            "g_corr_lag1": float(data["g_corr_lag1"]),
            "g_corr_ac123": float(data["g_corr_ac"]),
            "g_emp_mc": float(g_emp),
            "g_cal_adopted": float(g_cal),
        },
        "gaia_dr4_cu6_flags": {
            "source_id": "660995883467817472",
            "has_rvs": int(data["all_flags"]["has_rvs"]),
            "has_epoch_rvs": int(data["all_flags"]["has_epoch_rvs"]),
            "rv_template_teff": float(data["all_rvs"]["rv_template_teff"]),
            "rv_template_logg": float(data["all_rvs"]["rv_template_logg"]),
            "rv_template_fe_h": float(data["all_rvs"]["rv_template_fe_h"]),
            "rv_atm_param_origin": int(data["all_rvs"]["rv_atm_param_origin"]),
            "external_apparent_grvs": float(data["all_rvs"]["external_apparent_grvs"]),
            "grvs_mag": float(data["all_rvs"]["grvs_mag"]),
            "rv_single_method_used": int(data["all_rvs"]["rv_single_method_used"]),
            "radial_velocity_single": float(data["all_rvs"]["radial_velocity_single"]),
            "radial_velocity_single_error": float(data["all_rvs"]["radial_velocity_single_error"]),
            "rv_expected_sig_to_noise": float(data["all_rvs"]["rv_expected_sig_to_noise"]),
            "rvs_spec_sig_to_noise": float(data["all_rvs"]["rvs_spec_sig_to_noise"]),
            "rv_mean_ccf_max": float(data["all_rvs"]["rv_mean_ccf_max"]),
            "rv_uwe": float(data["all_rvs"]["rv_uwe"]),
            "rv_uwe_robust": float(data["all_rvs"]["rv_uwe_robust"]),
            "rv_chisq_pvalue": float(data["all_rvs"]["rv_chisq_pvalue"]),
            "rv_assumed_sb2": bool(data["all_rvs"]["rv_assumed_sb2"]),
            "fraction_double_lined": float(data["all_rvs"]["fraction_double_lined"]),
            "gspphot_teff": float(data["ap_xp"]["teff_gspphot"]),
            "gspphot_logg": float(data["ap_xp"]["logg_gspphot"]),
            "gspphot_feh": float(data["ap_xp"]["feh_gspphot"]),
            "gspspec_teff_calib": float(data["ap_rvs"]["teff_gspspec_calib"]),
            "gspspec_logg_calib": float(data["ap_rvs"]["logg_gspspec_calib"]),
            "gspspec_mh_calib": float(data["ap_rvs"]["mh_gspspec_calib"]),
            "n_epochs_total": 24,
            "n_epochs_valid": int(data["meta"]["valid"].sum()),
            "n_epochs_clean": int(data["meta"]["clean"].sum()),
            "n_epochs_bit9_512": int((data["meta"]["rv_invalid_reason"] == 512).sum()),
            "n_epochs_bit11_2048": int((data["meta"]["rv_invalid_reason"] == 2048).sum()),
            "same_day_pairs": pairs,
        },
        "mean_spectrum_templates": mean_cmp,
        "joint_2d_sb1": joint_sb1,
        "ephemeris_propagation": ephem_sd,
        "phase_stacks": phase_summary,
        "sb2_twin_profile": twin_rows,
        "controls": {k: v for k, v in controls.items() if k != "null_samples"},
    }
    (OUT_DIR / "rvs_analysis_summary.json").write_text(json.dumps(master, indent=2) + "\n")
    print(f"\nWrote {OUT_DIR / 'rvs_analysis_summary.json'}")

    # 11. Generate clean publication-quality figures
    make_figures(data, tpls_flat, per_epoch_df, K_grid, joint_profiles, g_cal,
                 phase_stacks, twin_df, sb2_grid_df, controls, mean_cmp)
    print(f"Wrote figures to {FIG_DIR}")


def make_figures(data, tpls_flat, ep_df, K_grid, joint_profiles, g_cal,
                 phase_stacks, twin_df, sb2_grid_df, controls, mean_cmp):
    wl, mf, me = data["wl"], data["mf"], data["me"]
    tw35, tf35 = tpls_flat["T3500_m05"]
    tw55, tf55 = tpls_flat["T5500_m00"]

    # --- Figure 1: Mean RVS spectrum vs PHOENIX 3500 K and Gaia default 5500 K ---
    fig, axes = plt.subplots(2, 1, figsize=(11, 6.2), gridspec_kw={"height_ratios": [2.2, 1.0]}, sharex=True)
    m = np.isfinite(mf) & (wl >= 846.8) & (wl <= 869.2)
    t35_ev = np.interp(wl[m], tw35, tf35)
    t55_ev = np.interp(wl[m], tw55, tf55)
    ax = axes[0]
    ax.fill_between(wl[m], mf[m] - me[m], mf[m] + me[m], color="0.82", alpha=0.7, label="Gaia DR4 mean RVS (±1σ)")
    ax.plot(wl[m], mf[m], color="black", lw=0.9)
    ax.plot(wl[m], t35_ev, color="#1f77b4", lw=1.1, label="PHOENIX 3500 K, log g=5.0, [Fe/H]=−0.5 (R=11,500)")
    ax.plot(wl[m], t55_ev, color="#d62728", lw=0.95, alpha=0.85, ls="--", label="PHOENIX 5500 K, log g=4.5, [Fe/H]=0.0 (Gaia CU6 default)")
    for w0 in CAII_VAC:
        ax.axvline(w0, color="0.5", ls=":", lw=0.8)
    ax.set_ylabel("Normalized flux (rest frame)")
    ax.set_ylim(0.25, 1.45)
    ax.set_title("Gaia DR4 660995883467817472 (EPIC 211904757): Mean RVS Spectrum vs 3500 K & 5500 K Templates")
    ax.legend(loc="lower left", fontsize=8.5)

    ax2 = axes[1]
    ax2.axhline(0, color="0.4", lw=0.7)
    dc_full = (mean_cmp["windows"]["full_846.8_869.2"]["templates"]["T5500_m00"]["chi2"]
               - mean_cmp["windows"]["full_846.8_869.2"]["templates"]["T3500_m05"]["chi2"])
    ax2.plot(wl[m], mf[m] - t35_ev, color="#1f77b4", lw=0.85, alpha=0.9,
             label=f"Obs − 3500 K (Δχ²={dc_full:+.1f} better than 5500 K)")
    ax2.plot(wl[m], mf[m] - t55_ev, color="#d62728", lw=0.8, alpha=0.65, label="Obs − 5500 K")
    ax2.set_ylabel("Residual")
    ax2.set_xlabel("Vacuum wavelength (nm)")
    ax2.set_ylim(-0.45, 0.45)
    ax2.legend(loc="lower left", fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_mean_rvs_templates.png", dpi=160)
    plt.close(fig)

    # --- Figure 2: Phased RVs & Joint 2D Spectral Delta-chi2 Profiles ---
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8))
    ax = axes[0]
    x2 = ep_df["x2p"].to_numpy()
    cln = ep_df["clean"].to_numpy()
    inv = ~ep_df["valid"].to_numpy()
    # Plot Gaia DR4 clean(6) vs PHOENIX 3500K local(all 24)
    ax.errorbar(x2[cln] - 0.018, ep_df.loc[cln, "gaia_rv"], yerr=ep_df.loc[cln, "gaia_rv_error"],
                fmt="s", color="#d62728", ms=6, capsize=2, label="Gaia DR4 5500 K (6 clean epochs)")
    # Plot Gaia invalid epochs that stay within plotting range [-130, -10]
    in_rng = inv & ep_df["gaia_rv"].between(-130, -10)
    ax.errorbar(x2[in_rng] - 0.018, ep_df.loc[in_rng, "gaia_rv"], yerr=ep_df.loc[in_rng, "gaia_rv_error"],
                fmt="s", mfc="none", color="#d62728", alpha=0.55, ms=5, capsize=2, label="Gaia DR4 5500 K (invalid, in range)")
    # Plot PHOENIX 3500 K all 24 epochs
    ok35 = ep_df["T3500_m05_rv_loc"].between(-130, -10)
    ax.errorbar(x2[ok35] + 0.018, ep_df.loc[ok35, "T3500_m05_rv_loc"], yerr=ep_df.loc[ok35, "T3500_m05_rve_cal"],
                fmt="o", color="#1f77b4", ms=5, capsize=2, alpha=0.85, label="PHOENIX 3500 K (re-measured, cal. σ)")
    xs_line = np.linspace(-1.05, 1.05, 100)
    ax.plot(xs_line, -64.5 + 16.0 * xs_line, color="#d62728", ls="--", lw=1.2, label="Gaia-clean K=+16 km/s trend")
    ax.plot(xs_line, -60.5 + 1.5 * xs_line, color="#1f77b4", ls="-", lw=1.4, label="Joint 2D 3500 K (K=+1.5±2.8 km/s)")
    # Annotate same-day pair 10 & 11 (4.2 hr apart)
    ax.annotate("Ep 10 (4.2 h before Ep 11,\nhigher S/N, flagged bit 9)",
                xy=(x2[10] + 0.02, ep_df.loc[10, "T3500_m05_rv_loc"]),
                xytext=(-0.82, -33), fontsize=7.5,
                arrowprops=dict(arrowstyle="->", color="0.3", lw=0.8))
    ax.annotate("Ep 11 (kept clean)",
                xy=(x2[11] - 0.02, ep_df.loc[11, "gaia_rv"]),
                xytext=(-0.55, -113), fontsize=7.5,
                arrowprops=dict(arrowstyle="->", color="#d62728", lw=0.8))
    ax.set_xlabel(r"Twin-period orbital predictor $x_{2P} = -\sin(\pi(t-t_0)/P)$ ($2P = 53.343\,$d)")
    ax.set_ylabel("Barycentric RV (km/s)")
    ax.set_ylim(-125, -15)
    ax.set_title("Per-Epoch RVs Phased at 2P = 53.343 d")
    ax.legend(loc="lower right", fontsize=7.3, framealpha=0.92)

    ax = axes[1]
    ax.plot(K_grid, joint_profiles[("T3500_m05", "2P")] / g_cal, color="#1f77b4", lw=2.0, label="3500 K [Fe/H]=−0.5 — 2P (53.34 d)")
    ax.plot(K_grid, joint_profiles[("T3500_m05", "1P")] / g_cal, color="#2ca02c", lw=1.6, ls="-.", label="3500 K [Fe/H]=−0.5 — 1P (26.67 d)")
    ax.plot(K_grid, joint_profiles[("T5500_m00", "2P")] / g_cal, color="#d62728", lw=1.4, ls="--", label="5500 K [Fe/H]=0.0 — 2P (53.34 d)")
    ax.axhline(1.0, color="0.6", ls=":", lw=0.8)
    ax.axhline(4.0, color="0.5", ls=":", lw=0.8)
    ax.axhline(9.0, color="0.3", ls=":", lw=0.9, label="Δχ²_cal = 1, 4, 9 (1σ, 2σ, 3σ)")
    ax.axvline(16.0, color="#d62728", ls=":", alpha=0.6)
    ax.axvline(-16.0, color="#d62728", ls=":", alpha=0.6)
    ax.text(16.5, 22, "+16 km/s", color="#d62728", fontsize=8, rotation=90)
    ax.text(-18.5, 22, "−16 km/s", color="#d62728", fontsize=8, rotation=90)
    ax.set_xlim(-35, 35)
    ax.set_ylim(0, 35)
    ax.set_xlabel("Orbital semi-amplitude K (km/s; both signs)")
    ax.set_ylabel(f"Correlation-calibrated Δχ²_cal (g = {g_cal:.2f})")
    ax.set_title("Joint 2D Spectral Profile Likelihood (All 24 Epochs)")
    ax.legend(loc="upper center", fontsize=7.8)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_epoch_rvs_and_profiles.png", dpi=160)
    plt.close(fig)

    # --- Figure 3: SB2 Quadrature vs Conjunction, Exclusion Curves, & Injected Controls ---
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))

    # Panel A: Ca II 854.4 + 866.5 nm quadrature vs conjunction stack
    ax = axes[0]
    fl_q, er_q = phase_stacks["quad"]
    fl_c, er_c = phase_stacks["conj"]
    v0 = float(data["all_rvs"]["radial_velocity_single"])
    w_c3 = CAII_VAC[2] * (1.0 + v0 / C_KMS)
    m_z = (wl >= w_c3 - 0.55) & (wl <= w_c3 + 0.55)
    vel_rel = C_KMS * (wl[m_z] - w_c3) / w_c3
    ax.plot(vel_rel, fl_q[m_z], color="#1f77b4", lw=1.5, label="Quadrature |x_2P|≥0.65 (16 ep)")
    ax.plot(vel_rel, fl_c[m_z], color="#ff7f0e", lw=1.3, ls="--", label="Conjunction |x_2P|≤0.40 (7 ep)")
    # Overlay expected equal-mass twin SB2 (K1=K2=24.3 km/s at |x_2P|=0.82)
    w_shift1 = wl[m_z] / (1.0 + (v0 + 24.3 * 0.82) / C_KMS)
    w_shift2 = wl[m_z] / (1.0 + (v0 - 24.3 * 0.82) / C_KMS)
    t_twin = 0.5 * (np.interp(w_shift1, tw35, tf35) + np.interp(w_shift2, tw35, tf35))
    ax.plot(vel_rel, t_twin, color="#d62728", lw=1.2, ls=":", label="Predicted twin SB2 (K=24.3 km/s)")
    ax.set_xlabel("Velocity relative to −61.6 km/s (km/s)")
    ax.set_ylabel("Normalized flux")
    ax.set_title("Ca II 866.45 nm: Quad vs Conj")
    ax.set_ylim(0.1, 1.35)
    ax.legend(loc="lower right", fontsize=7.5)

    # Panel B: SB2 exclusion curves vs K1 across flux ratios q_L
    ax = axes[1]
    for qL, col, ls in [(0.0, "#2ca02c", "-"), (0.25, "#9467bd", "-."), (0.5, "#ff7f0e", "--"), (1.0, "#1f77b4", "-")]:
        sub = sb2_grid_df[(sb2_grid_df["q_L"] == qL) & (sb2_grid_df["K1_kms"] >= 0)]
        lbl = f"q_L={qL:.2f}" + (" (SB1)" if qL == 0 else " (twin)" if qL == 1 else "")
        ax.plot(sub["K1_kms"], sub["dchi2_cal_vs_null"], color=col, ls=ls, lw=1.7, label=lbl)
    ax.plot(twin_df["K_twin_kms"], twin_df["dchi2_cal_margR_phys"], color="#1f77b4", ls=":", lw=1.4, label="Twin q_L=1 (R_eff floated)")
    ax.axhline(4.0, color="0.5", ls=":", lw=0.8)
    ax.axhline(9.0, color="0.25", ls=":", lw=0.9)
    ax.axvline(22.3, color="0.4", ls="--", lw=0.8)
    ax.axvline(24.3, color="#d62728", ls="--", lw=0.8)
    ax.text(22.6, 20, "0.25+0.25 M☉", fontsize=7, rotation=90, color="0.3")
    ax.text(24.6, 20, "0.32+0.32 M☉", fontsize=7, rotation=90, color="#d62728")
    ax.set_xlim(0, 32)
    ax.set_ylim(-1, 28)
    ax.set_xlabel("Primary semi-amplitude K₁ at 2P = 53.343 d (km/s)")
    ax.set_ylabel("Δχ²_cal (SB2 − Null)")
    ax.set_title("2D Spectral SB2 Disfavoring Curves")
    ax.legend(loc="upper left", fontsize=7.2)

    # Panel C: Injected-shift controls (SB1 recovery + Twin SB2 separation)
    ax = axes[2]
    sb1_inj = controls["sb1_injections"]
    k_in = [r["K_inj_kms"] for r in sb1_inj]
    k_re = [r["K_rec_mean_kms"] for r in sb1_inj]
    k_sd = [r["K_rec_sd_kms"] for r in sb1_inj]
    ax.errorbar([0.0] + k_in, [controls["null_2P_K_mean_kms"]] + k_re,
                yerr=[controls["null_2P_K_sd_kms"]] + k_sd,
                fmt="o", color="#1f77b4", capsize=3, ms=5.5, label="Injected SB1 recovery (MC ±1σ)")
    ax.plot([-25, 30], [-25, 30], color="0.4", ls="--", lw=1.0, label="1:1 unbiased line")
    ax.set_xlabel("Injected K (km/s)")
    ax.set_ylabel("Recovered K (km/s)")
    ax.set_title("Correlated-Noise Injection Controls")
    ax.legend(loc="upper left", fontsize=7.8)
    ax.set_xlim(-22, 28)
    ax.set_ylim(-22, 28)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_sb2_risk_and_controls.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
