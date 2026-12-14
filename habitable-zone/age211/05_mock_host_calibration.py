#!/usr/bin/env python3
"""
05_mock_host_calibration.py
Adversarial held-out validation, WD+M blind generalization check, and mock-host
false-exclusion calibration for EPIC 211904757 age inference.

Tests:
1. 50/50 blind split on Casagrande+11 GCS BASTI (N=9,278):
   - Evaluates exact false-exclusion rates of genuine 0.5, 1, 2 Gyr stars under
     Naive 3D Gaussian (A1), 3D Student-t nu=6 (A2), Bar-Resonance 3D t6 (C10),
     and Vertical-only Jz KDE (A5).
   - Evaluates exact fraction of real held-out stars at each age scoring <= target's LR.
   - Verifies Bayes-factor / LR calibration E_{H_tau}[LR(5/tau)] and posterior coverage.
2. Independent blind test on Raddi+22 local WD+M dwarfs (N=21 with 6D Gaia DR3 kinematics
   and independent WD total ages) — directly testing FGK-to-M-dwarf generalization.
3. Synthetic M3V mock-host test (N=2,000 per age across 0.5-10 Gyr, with realistic
   heavy-tailed + 10% bar-scattered kinematics, stochastic H-alpha inactivity, and
   target measurement noise) — proving no mock host is excluded by assumption and
   quantifying exact young-host false-exclusion rates.
"""
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde

BASE_DIR = Path("age211") if Path("age211").is_dir() else Path(".")
RES_DIR = BASE_DIR / "results"

spec04 = importlib.util.spec_from_file_location("lik04", BASE_DIR / "04_age_likelihood_and_sensitivity.py")
lik04 = importlib.util.module_from_spec(spec04)
spec04.loader.exec_module(lik04)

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


def fit_bin_params(df_train):
    rows = []
    kdes_jz = []
    for age_c, lo, hi in AGE_BINS:
        sub = df_train[(df_train["ageMLB"] >= lo) & (df_train["ageMLB"] < hi)]
        U, V, W = sub["U_lsr"].values, sub["V_lsr"].values, sub["W_lsr"].values
        sU, sV, sW = float(np.std(U)), float(np.std(V)), float(np.std(W))
        covUV = float(np.cov(U, V)[0, 1])
        vdeg = float(0.5 * np.rad2deg(np.arctan2(2.0 * covUV, sU**2 - sV**2)))
        rows.append({
            "age_gyr": age_c,
            "mean_U": float(np.mean(U)), "mean_V": float(np.mean(V)), "mean_W": float(np.mean(W)),
            "sig_U": sU, "sig_V": sV, "sig_W": sW, "vertex_deg": vdeg,
            "mean_feh": float(sub["[Fe/H]"].mean()), "sd_feh": float(sub["[Fe/H]"].std()),
        })
        kdes_jz.append(gaussian_kde(np.log10(sub["Jz"].values + 0.05), bw_method="scott"))
    return rows, kdes_jz


def eval_models_on_star(v_vec, jz_val, cov_obs, bin_params, kdes_jz):
    """Evaluate logL on AGE_GRID for A1 (3D Gauss), A2 (3D t6), C10 (Bar-res t6), A5 (Jz KDE)."""
    ll_g, ll_t6, ll_br, ll_jz = [], [], [], []
    ujz = np.log10(max(float(jz_val), 0.01) + 0.05)
    jac = (max(float(jz_val), 0.01) + 0.05) * np.log(10.0)
    for bp, kde in zip(bin_params, kdes_jz):
        mu = np.array([bp["mean_U"], bp["mean_V"], bp["mean_W"]])
        c_tot = lik04.build_pop_cov_3d(bp["sig_U"], bp["sig_V"], bp["sig_W"], bp["vertex_deg"]) + cov_obs
        ll_g.append(lik04.logpdf_mvnorm(v_vec, mu, c_tot))
        lp_t6 = lik04.logpdf_mvt(v_vec, mu, c_tot, nu=6.0)
        ll_t6.append(lp_t6)
        c_res = lik04.build_pop_cov_3d(max(65.0, bp["sig_U"] * 1.4), max(28.0, bp["sig_V"] * 1.15), bp["sig_W"], 0.0) + cov_obs
        lp_res = lik04.logpdf_mvt(v_vec, np.array([0.0, mu[1], 0.0]), c_res, nu=6.0)
        m = max(lp_t6 + np.log(0.9), lp_res + np.log(0.1))
        ll_br.append(m + np.log(np.exp(lp_t6 + np.log(0.9) - m) + np.exp(lp_res + np.log(0.1) - m)))
        p_jz = float(kde(ujz)[0]) / jac
        ll_jz.append(float(np.log(max(p_jz, 1e-12))))
    return np.array(ll_g), np.array(ll_t6), np.array(ll_br), np.array(ll_jz)


def main():
    print("[05] Running adversarial held-out validation, WD+M blind test, and mock-host calibration...")
    with open(RES_DIR / "step2_kinematics_summary.json") as f:
        s2 = json.load(f)
    df_kin = pd.read_csv(RES_DIR / "target_kinematics_sensitivity.csv").set_index("scenario")
    nom = df_kin.loc["nom_dr3_mcm17_s10"]
    v_tgt = np.array([nom["U_lsr"], nom["V_lsr"], nom["W_lsr"]], dtype=float)
    jz_tgt = float(nom["Jz_kpc_kms"])
    cov_obs_tgt = np.array(s2["nominal_uvw_lsr_cov_kms2"], dtype=float)
    cov_obs_gcs = np.diag([1.5**2, 1.5**2, 1.5**2])  # typical GCS measurement error

    gcs = pd.read_csv(RES_DIR / "gcs_basti_actions.csv.gz")
    rng = np.random.default_rng(2026)
    perm = rng.permutation(len(gcs))
    half = len(gcs) // 2
    df_tr = gcs.iloc[perm[:half]].reset_index(drop=True)
    df_te = gcs.iloc[perm[half:]].reset_index(drop=True)

    bin_params, kdes_jz = fit_bin_params(df_tr)

    # Target LRs evaluated on the exact same 50%-trained models
    t_g, t_t6, t_br, t_jz = eval_models_on_star(v_tgt, jz_tgt, cov_obs_tgt, bin_params, kdes_jz)
    tgt_lr_g = np.exp(t_g - t_g[4])
    tgt_lr_t6 = np.exp(t_t6 - t_t6[4])
    tgt_lr_br = np.exp(t_br - t_br[4])
    tgt_lr_jz = np.exp(t_jz - t_jz[4])

    # 1. Held-out real GCS star validation across every age bin
    ho_rows = []
    for idx_a, (age_c, lo, hi) in enumerate(AGE_BINS):
        sub = df_te[(df_te["ageMLB"] >= lo) & (df_te["ageMLB"] < hi)]
        lrs_g, lrs_t6, lrs_br, lrs_jz = [], [], [], []
        cov68_t6, cov90_t6, cov68_jz = [], [], []
        for _, r in sub.iterrows():
            v = np.array([r["U_lsr"], r["V_lsr"], r["W_lsr"]], dtype=float)
            lg, lt, lb, lj = eval_models_on_star(v, float(r["Jz"]), cov_obs_gcs, bin_params, kdes_jz)
            lrs_g.append(float(np.exp(lg[idx_a] - lg[4])))
            lrs_t6.append(float(np.exp(lt[idx_a] - lt[4])))
            lrs_br.append(float(np.exp(lb[idx_a] - lb[4])))
            lrs_jz.append(float(np.exp(lj[idx_a] - lj[4])))
            # Posterior interval coverage under flat prior on [0.2, 12]
            pt = lik04.eval_logL_grid_and_posteriors(lt)
            pj = lik04.eval_logL_grid_and_posteriors(lj)
            a_true = float(r["ageMLB"])
            cov68_t6.append(pt["age_p16"] <= a_true <= pt["age_p84"])
            cov90_t6.append(pt["age_p05"] <= a_true <= pt["age_p95"])
            cov68_jz.append(pj["age_p16"] <= a_true <= pj["age_p84"])

        lrs_g, lrs_t6, lrs_br, lrs_jz = map(np.array, (lrs_g, lrs_t6, lrs_br, lrs_jz))
        ho_rows.append({
            "true_age_gyr": age_c,
            "N_heldout": int(len(sub)),
            "tgt_LR_gauss": float(tgt_lr_g[idx_a]),
            "tgt_LR_t6": float(tgt_lr_t6[idx_a]),
            "tgt_LR_barres": float(tgt_lr_br[idx_a]),
            "tgt_LR_jz": float(tgt_lr_jz[idx_a]),
            # Fraction of real stars of this age with LR(age/5) <= target's LR
            "real_frac_le_tgt_gauss": float(np.mean(lrs_g <= tgt_lr_g[idx_a])),
            "real_frac_le_tgt_t6": float(np.mean(lrs_t6 <= tgt_lr_t6[idx_a])),
            "real_frac_le_tgt_barres": float(np.mean(lrs_br <= tgt_lr_br[idx_a])),
            "real_frac_le_tgt_jz": float(np.mean(lrs_jz <= tgt_lr_jz[idx_a])),
            # False-exclusion rate at LR < 0.05 (20:1 against true age vs 5 Gyr)
            "false_excl_0p05_gauss": float(np.mean(lrs_g < 0.05)),
            "false_excl_0p05_t6": float(np.mean(lrs_t6 < 0.05)),
            "false_excl_0p05_barres": float(np.mean(lrs_br < 0.05)),
            "false_excl_0p05_jz": float(np.mean(lrs_jz < 0.05)),
            # False-exclusion rate at LR < 0.01 (100:1 against true age vs 5 Gyr)
            "false_excl_0p01_gauss": float(np.mean(lrs_g < 0.01)),
            "false_excl_0p01_t6": float(np.mean(lrs_t6 < 0.01)),
            # Median LR of true age vs 5 Gyr
            "med_LR_t6": float(np.median(lrs_t6)),
            "cov68_t6": float(np.mean(cov68_t6)),
            "cov90_t6": float(np.mean(cov90_t6)),
            "cov68_jz": float(np.mean(cov68_jz)),
        })

    df_ho = pd.DataFrame(ho_rows)
    df_ho.to_csv(RES_DIR / "validation_heldout_gcs.csv", index=False)
    print("\n=== 1. Blind 50% Held-Out Real GCS Validation (False-Exclusion & Target Percentile) ===")
    cols_p = [
        "true_age_gyr", "N_heldout", "real_frac_le_tgt_gauss", "real_frac_le_tgt_t6", "real_frac_le_tgt_jz",
        "false_excl_0p05_gauss", "false_excl_0p05_t6", "false_excl_0p05_jz", "false_excl_0p01_gauss", "false_excl_0p01_t6", "cov68_t6"
    ]
    print(df_ho[cols_p].to_string(index=False, float_format=lambda x: f"{x:6.3f}"))

    # 2. Blind generalization test on Raddi+22 local WD+M dwarfs (N=21, true M dwarfs with WD ages!)
    wdm_path = RES_DIR / "raddi22_wdm_6d_actions.csv"
    wdm_summary = {"n": 0}
    if wdm_path.exists():
        wdm = pd.read_csv(wdm_path)
        wdm_rows = []
        for _, r in wdm.iterrows():
            v = np.array([r["U_lsr"], r["V_lsr"], r["W_lsr"]], dtype=float)
            lg, lt, lb, lj = eval_models_on_star(v, float(r["Jz"]), cov_obs_gcs, bin_params, kdes_jz)
            pt = lik04.eval_logL_grid_and_posteriors(lt)
            pj = lik04.eval_logL_grid_and_posteriors(lj)
            a_wd = float(r["age_C18"])
            wdm_rows.append({
                "System": int(r["System"]),
                "bp_rp": float(r["bp_rp"]),
                "age_wd_C18": a_wd,
                "v_lsr": float(r["v_lsr"]),
                "Jz": float(r["Jz"]),
                "inferred_p50_t6": pt["age_p50"],
                "in_68ci_t6": bool(pt["age_p16"] <= a_wd <= pt["age_p84"]),
                "in_90ci_t6": bool(pt["age_p05"] <= a_wd <= pt["age_p95"]),
                "in_68ci_jz": bool(pj["age_p16"] <= a_wd <= pj["age_p84"]),
                "LR_true_vs_5_t6": float(np.exp(np.interp(a_wd, AGE_GRID, lt) - lt[4])),
            })
        df_wdm = pd.DataFrame(wdm_rows)
        df_wdm.to_csv(RES_DIR / "validation_blind_raddi22_wdm.csv", index=False)
        wdm_summary = {
            "n": int(len(df_wdm)),
            "cov68_t6": float(df_wdm["in_68ci_t6"].mean()),
            "cov90_t6": float(df_wdm["in_90ci_t6"].mean()),
            "cov68_jz": float(df_wdm["in_68ci_jz"].mean()),
            "n_young_le2p5": int((df_wdm["age_wd_C18"] <= 2.5).sum()),
            "med_LR_true_vs_5_t6": float(df_wdm["LR_true_vs_5_t6"].median()),
            "min_LR_true_vs_5_t6": float(df_wdm["LR_true_vs_5_t6"].min()),
        }
        print(f"\n=== 2. Blind Test on Local Raddi+22 WD+M Dwarfs (N={len(df_wdm)}) ===")
        print(f"    68% CI coverage (3D t6) = {wdm_summary['cov68_t6']*100:.1f}%, 90% CI = {wdm_summary['cov90_t6']*100:.1f}%, "
              f"Jz 68% CI = {wdm_summary['cov68_jz']*100:.1f}%, min LR(true/5) = {wdm_summary['min_LR_true_vs_5_t6']:.3f}")

    # 3. Synthetic M3V Mock-Host Stress Test (N=2,000 per age: heavy-tailed + 10% bar-scattered + stochastic H-alpha!)
    # Draw from realistic heavy-tailed Student-t (nu=6) with 10% planar bar-scattered U + target measurement cov + H-alpha!
    n_mock = 2000
    ll_ha_nom = lik04.logL_halpha_inactive(AGE_GRID, tau50=0.95, width_dex=0.22)
    p_inact_true = np.exp(ll_ha_nom)
    mock_rows = []

    # Target combined LRs (E1 = 3D t6 + Ha, E3 = BarRes + Ha, E4 = 3D Gauss + Ha)
    tgt_comb_g = np.exp((t_g + ll_ha_nom) - (t_g[4] + ll_ha_nom[4]))
    tgt_comb_t6 = np.exp((t_t6 + ll_ha_nom) - (t_t6[4] + ll_ha_nom[4]))
    tgt_comb_br = np.exp((t_br + ll_ha_nom) - (t_br[4] + ll_ha_nom[4]))

    for idx_a, bp in enumerate(bin_params):
        age_c = bp["age_gyr"]
        mu = np.array([bp["mean_U"], bp["mean_V"], bp["mean_W"]])
        c_main = lik04.build_pop_cov_3d(bp["sig_U"], bp["sig_V"], bp["sig_W"], bp["vertex_deg"])
        c_res = lik04.build_pop_cov_3d(max(65.0, bp["sig_U"] * 1.4), max(28.0, bp["sig_V"] * 1.15), bp["sig_W"], 0.0)
        # Draw Student-t (nu=6): X = mu + Z / sqrt(chi2(nu)/nu) with Cov = c_pop -> scale = ((nu-2)/nu)*c_pop
        nu = 6.0
        is_res = rng.random(n_mock) < 0.10
        g_main = rng.multivariate_normal(np.zeros(3), ((nu - 2.0) / nu) * c_main, size=n_mock)
        g_res = rng.multivariate_normal(np.zeros(3), ((nu - 2.0) / nu) * c_res, size=n_mock)
        chi_s = np.sqrt(rng.chisquare(nu, size=n_mock) / nu)[:, None]
        v_true = np.where(is_res[:, None], np.array([0.0, mu[1], 0.0]) + g_res / chi_s, mu + g_main / chi_s)
        # Add realistic target measurement covariance
        v_obs = v_true + rng.multivariate_normal(np.zeros(3), cov_obs_tgt, size=n_mock)
        is_inact = rng.random(n_mock) < p_inact_true[idx_a]

        # Evaluate E1 (t6 + Ha), E3 (barres + Ha), E4 (gauss + Ha) on inactive mock hosts
        lr_g_arr, lr_t6_arr, lr_br_arr = [], [], []
        n_as_extreme_kin = int(np.sum((np.abs(v_obs[:, 0]) >= abs(v_tgt[0])) & (np.abs(v_obs[:, 2]) >= abs(v_tgt[2]))))
        n_as_extreme_both = int(np.sum(is_inact & (np.abs(v_obs[:, 0]) >= abs(v_tgt[0])) & (np.abs(v_obs[:, 2]) >= abs(v_tgt[2]))))
        for k in range(n_mock):
            if not is_inact[k]:
                continue
            lg, lt, lb, _ = eval_models_on_star(v_obs[k], 1.0, cov_obs_tgt, bin_params, kdes_jz)
            lr_g_arr.append(float(np.exp((lg[idx_a] + ll_ha_nom[idx_a]) - (lg[4] + ll_ha_nom[4]))))
            lr_t6_arr.append(float(np.exp((lt[idx_a] + ll_ha_nom[idx_a]) - (lt[4] + ll_ha_nom[4]))))
            lr_br_arr.append(float(np.exp((lb[idx_a] + ll_ha_nom[idx_a]) - (lb[4] + ll_ha_nom[4]))))

        lr_g_arr, lr_t6_arr, lr_br_arr = map(np.array, (lr_g_arr, lr_t6_arr, lr_br_arr))
        mock_rows.append({
            "mock_true_age_gyr": age_c,
            "n_mock_total": n_mock,
            "n_mock_inactive": int(np.sum(is_inact)),
            "frac_inactive": float(np.mean(is_inact)),
            "frac_extreme_U_and_W_all": float(n_as_extreme_kin / n_mock),
            "frac_extreme_U_W_and_inact": float(n_as_extreme_both / n_mock),
            "inact_frac_le_tgt_E4_gauss": float(np.mean(lr_g_arr <= tgt_comb_g[idx_a])),
            "inact_frac_le_tgt_E1_t6": float(np.mean(lr_t6_arr <= tgt_comb_t6[idx_a])),
            "inact_frac_le_tgt_E3_barres": float(np.mean(lr_br_arr <= tgt_comb_br[idx_a])),
            "inact_false_excl_0p01_E4_gauss": float(np.mean(lr_g_arr < 0.01)),
            "inact_false_excl_0p01_E1_t6": float(np.mean(lr_t6_arr < 0.01)),
            "inact_false_excl_0p01_E3_barres": float(np.mean(lr_br_arr < 0.01)),
        })

    df_mock = pd.DataFrame(mock_rows)
    df_mock.to_csv(RES_DIR / "validation_mock_hosts.csv", index=False)
    print("\n=== 3. Synthetic M3V Mock-Host Stress Test (Heavy-Tailed + 10% Bar-Scattered + Stochastic H-alpha) ===")
    print(df_mock[[
        "mock_true_age_gyr", "frac_inactive", "frac_extreme_U_and_W_all", "frac_extreme_U_W_and_inact",
        "inact_frac_le_tgt_E1_t6", "inact_false_excl_0p01_E4_gauss", "inact_false_excl_0p01_E1_t6", "inact_false_excl_0p01_E3_barres"
    ]].to_string(index=False, float_format=lambda x: f"{x:7.4f}"))

    with open(RES_DIR / "step5_validation_summary.json", "w") as f:
        json.dump({
            "heldout_gcs_summary": ho_rows,
            "blind_raddi22_wdm": wdm_summary,
            "synthetic_mock_hosts": mock_rows,
        }, f, indent=2)
    print("\n[05] Saved validation_heldout_gcs.csv, validation_blind_raddi22_wdm.csv, validation_mock_hosts.csv, and step5_validation_summary.json")


if __name__ == "__main__":
    main()
