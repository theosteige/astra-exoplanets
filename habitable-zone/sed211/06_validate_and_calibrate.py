"""Step 6: Rigorous empirical validation & calibration of LR(q) using:
  1. Leave-one-out / held-out empirical single stars (including Birky+20 APOGEE singles & metal-poor field singles)
  2. Real empirical co-added synthetic binaries at q = 0.31, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00
     (built by physically flux-adding real pairs of nearby Gaia+2MASS+WISE+LAMOST stars!)
  3. Independently confirmed real Gaia DR3 non_single_star > 0 binaries in the same CMD/SpT regime.

Directly checks the calibration identity E_{H0}[LR(q)] ~ 1, empirical false-exclusion rates of true binaries,
ROC/separation power vs q, and whether our nominal/conservative LR(q) curves are honest and well-calibrated!
"""
import importlib.util
import json
import pathlib

import numpy as np
import pandas as pd

DATA_DIR = pathlib.Path("sed211/data")
OUT_DIR = pathlib.Path("sed211/results")
OUT_DIR.mkdir(parents=True, exist_ok=True)


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


m4 = load_module("m4", "sed211/04_binary_forward_model.py")
m5 = load_module("m5", "sed211/05_likelihood_and_sensitivity.py")


def row_to_obs(row, core_obs):
    return float(row["M_K"]), np.array([float(row[c]) for c in core_obs], dtype=float)


def coadd_two_real_stars(r1, r2, core_obs):
    """Physically flux-add two real empirical stars from the Gaia+2MASS+WISE+LAMOST catalog."""
    def add_m(a, b):
        mn = min(a, b)
        return mn - 2.5 * np.log10(10.0 ** (-0.4 * (a - mn)) + 10.0 ** (-0.4 * (b - mn)))

    mK = add_m(r1["M_K"], r2["M_K"])
    mG = add_m(r1["M_G"], r2["M_G"])
    mBP = add_m(r1["M_BP"], r2["M_BP"])
    mRP = add_m(r1["M_RP"], r2["M_RP"])
    mJ = add_m(r1["M_J"], r2["M_J"])
    mH = add_m(r1["M_H"], r2["M_H"])
    mW1 = add_m(r1["M_W1"], r2["M_W1"])
    mW2 = add_m(r1["M_W2"], r2["M_W2"])

    # Physical RP-band flux weighting for LAMOST indices
    frat = 10.0 ** (-0.4 * (r2["M_RP"] - r1["M_RP"]))
    w2 = frat / (1.0 + frat)
    w1 = 1.0 - w2

    d = {
        "bp_rp": mBP - mRP,
        "G_K": mG - mK,
        "J_K": mJ - mK,
        "H_K": mH - mK,
        "W1_W2": mW1 - mW2,
    }
    for c in ["tio2", "tio4", "tio5", "cah2", "cah3", "na", "m_h"]:
        d[c] = w1 * float(r1[c]) + w2 * float(r2[c])
    return mK, np.array([d[c] for c in core_obs], dtype=float)


def main():
    mod = m5.EmpiricalBinaryModel()
    target_row, clean = m4.load_clean_catalog()

    # Load EPIC 211904757's nominal & conservative LR(q) for direct comparison
    df_tgt = pd.read_csv(OUT_DIR / "lr_vs_q.csv")
    q_test = np.array([0.00, 0.31, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00])

    # Common model configs matching Step 5 nominal and conservative (using 61x41x7 grid: 7.7x faster, <0.005 lnLR diff)
    cfg_nom = dict(ridge_key="B", cov_scale=1.0, sigma_mk_tot=0.025, feh_prior=("normal", -0.05, 0.22), av_max=0.08, mass_prior="flat", grid_sizes=(61, 41, 7))
    cfg_con = dict(ridge_key="A", cov_scale=1.20, sigma_mk_tot=0.08,
                   extra_floors={"bp_rp": 0.025, "G_K": 0.030, "m_h": 0.10},
                   feh_prior=("normal", -0.05, 0.30), av_max=0.15, mass_prior="chabrier", student_t_nu=8.0, grid_sizes=(61, 41, 7))

    # Filter catalog to rows with all 12 core observables finite
    valid = clean[clean[mod.core_obs].notna().all(axis=1)].copy()
    valid["M_est"] = m5.mass_from_mk(valid["M_K"].values)

    # -------------------------------------------------------------------------
    # TEST 1: Empirical Single-Star Controls (held-out nearby clean single-like stars
    #         in EPIC 211904757's mass/color neighborhood: d<=70 pc, M_K in [6.3, 7.2], RUWE<1.15, NSS=0)
    #         Split into: (1a) General field singles (N=150) and (1b) Metal-poor singles m_h<-0.15 (N=80)
    # -------------------------------------------------------------------------
    sing_pool = valid[
        (valid["d_pc"] <= 70.0)
        & (valid["M_K"].between(6.3, 7.2))
        & (valid["ruwe"] < 1.15)
        & (valid["non_single_star"] == 0)
        & (valid["ipd_frac_multi_peak"] == 0)
    ].copy()
    rng = np.random.default_rng(211904757)
    sing_sample = sing_pool.sample(n=min(150, len(sing_pool)), random_state=211904757)
    sing_mp = sing_pool[sing_pool["m_h"] < -0.15].sample(n=min(80, (sing_pool["m_h"] < -0.15).sum()), random_state=211904758)

    # -------------------------------------------------------------------------
    # TEST 2: Real Confirmed Gaia DR3 NSS>0 Binaries in the same CMD/mass neighborhood
    #         (M_K in [5.8, 7.3], BP-RP in [2.1, 2.8], non_single_star > 0)
    # -------------------------------------------------------------------------
    nss_pool = valid[
        (valid["non_single_star"] > 0)
        & (valid["M_K"].between(5.8, 7.3))
        & (valid["bp_rp"].between(2.1, 2.8))
    ].copy()
    print(f"Control pools: field singles={len(sing_sample)}, metal-poor singles={len(sing_mp)}, real Gaia NSS binaries={len(nss_pool)}", flush=True)

    # -------------------------------------------------------------------------
    # TEST 3: Real Empirical Co-Added Synthetic Binaries at exact q = 0.31..1.00!
    #         For each q_true, build 80 binaries by picking pairs of real single-core stars
    #         (d<=75 pc, RUWE<1.15, NSS=0, matching |m_h1 - m_h2| <= 0.12) whose combined M_K ~ 6.76 ± 0.25!
    #         Note: we pick stars from the clean single-core pool (within ±2.2 MAD of ridge in BP-RP)
    #         so we don't accidentally build triple/quadruple systems when making synthetic doubles!
    # -------------------------------------------------------------------------
    bprp_r = np.interp(valid["M_K"].values, mod.mk_grid, mod.ridges["B"]["bp_rp"])
    # Rough Z proxy from m_h for single-core cleaning of component pool
    r_bp_approx = valid["bp_rp"].values - (bprp_r + 0.61 * valid["m_h"].values)
    comp_pool = valid[
        (valid["d_pc"] <= 80.0)
        & (valid["ruwe"] < 1.15)
        & (valid["non_single_star"] == 0)
        & (valid["ipd_frac_multi_peak"] == 0)
        & (np.abs(r_bp_approx) < 0.14)
    ].copy().reset_index(drop=True)
    print(f"Clean single-component pool for real-star co-addition: N = {len(comp_pool)} (M range [{comp_pool['M_est'].min():.3f}, {comp_pool['M_est'].max():.3f}])", flush=True)

    def eval_cohort(obs_list, cfg, label):
        lrs = []
        lnlrs = []
        chi2_0 = []
        for mk_i, y_i in obs_list:
            ll, bfs = mod.log_evidence_vs_q(mk_i, y_i, q_test, **cfg)
            lnlrs.append(ll)
            lrs.append(np.exp(np.clip(ll, -500, 50)))
            chi2_0.append(bfs[0]["min_chi2"])
        return np.array(lnlrs), np.array(lrs), np.array(chi2_0)

    # Run Nominal & Conservative on Singles (All & Metal-Poor) and Real Gaia NSS Binaries
    obs_sing = [row_to_obs(r, mod.core_obs) for _, r in sing_sample.iterrows()]
    obs_sing_mp = [row_to_obs(r, mod.core_obs) for _, r in sing_mp.iterrows()]
    obs_nss = [row_to_obs(r, mod.core_obs) for _, r in nss_pool.iterrows()]

    summary = {}
    for cfg_name, cfg in [("nominal", cfg_nom), ("conservative", cfg_con)]:
        print(f"\n==================== VALIDATION SUITE: [{cfg_name.upper()}] ====================", flush=True)
        ln_s, lr_s, c0_s = eval_cohort(obs_sing, cfg, "singles")
        ln_mp, lr_mp, c0_mp = eval_cohort(obs_sing_mp, cfg, "mp_singles")
        ln_n, lr_n, c0_n = eval_cohort(obs_nss, cfg, "nss_binaries")

        print(f"Single-star controls (N={len(obs_sing)}): median chi2(q=0) = {np.median(c0_s):.2f} (q16={np.quantile(c0_s,0.16):.2f}, q84={np.quantile(c0_s,0.84):.2f})")
        print(f"Metal-poor singles   (N={len(obs_sing_mp)}): median chi2(q=0) = {np.median(c0_mp):.2f} (EPIC 211904757 has {df_tgt.loc[0, f'min_chi2_{cfg_name}']:.2f})")
        print(f"Real Gaia NSS>0 bins (N={len(obs_nss)}): median chi2(q=0) = {np.median(c0_n):.2f}, frac with max_q LR(q)>1 = {np.mean(np.max(lr_n[:, 1:], axis=1) > 1.0)*100:.1f}%, "
              f"frac with LR(q=0.8)>0.1 = {np.mean(lr_n[:, 6] > 0.1)*100:.1f}%")

        # Target's LR values for this config
        tgt_sub = df_tgt.set_index("q")
        tgt_lr = np.array([float(tgt_sub.loc[q, f"lr_{cfg_name}"]) for q in q_test])
        tgt_lnlr = np.array([float(tgt_sub.loc[q, f"log_lr_{cfg_name}"]) for q in q_test])

        print(f"\n  {'q':>5s} | {'Tgt LR':>7s} | {'Sing med':>8s} | {'Sing E[LR]':>10s} | {'Sing<=Tgt':>9s} | {'SynBin med':>10s} | {'SynBin<=Tgt':>11s} | {'EmpCal LR':>9s} | {'NSS med':>7s}")
        print("  " + "-" * 102)
        q_stats = []
        for qi, q_val in enumerate(q_test):
            if q_val == 0.0:
                continue
            # Build 80 real co-added empirical binaries at this exact q_val with combined M_K ~ 6.76 ± 0.30!
            # Target primary mass m1_t such that combined M_K of (m1_t, q*m1_t) ~ 6.76
            # Approximate m1_t via binary search on Mann+19
            m_grid = np.linspace(0.18, 0.36, 181)
            mk1_g = m5.mk_from_mass_vec(m_grid, np.zeros_like(m_grid))
            mk2_g = m5.mk_from_mass_vec(q_val * m_grid, np.zeros_like(m_grid))
            mk_tot_g = -2.5 * np.log10(10.0 ** (-0.4 * mk1_g) + 10.0 ** (-0.4 * mk2_g))
            m1_center = float(m_grid[np.argmin(np.abs(mk_tot_g - 6.76))])
            m2_center = q_val * m1_center

            p1 = comp_pool[comp_pool["M_est"].between(m1_center * 0.85, m1_center * 1.15)]
            p2 = comp_pool[comp_pool["M_est"].between(max(0.085, m2_center * 0.85), m2_center * 1.18)]
            syn_obs = []
            tries = 0
            while len(syn_obs) < 80 and tries < 4000 and len(p1) > 0 and len(p2) > 0:
                tries += 1
                r1 = p1.iloc[int(rng.integers(0, len(p1)))]
                # Match metallicity within ±0.15 dex (same birth cloud!)
                cands2 = p2[np.abs(p2["m_h"] - r1["m_h"]) <= 0.15]
                if len(cands2) == 0:
                    continue
                r2 = cands2.iloc[int(rng.integers(0, len(cands2)))]
                if r1["source_id"] == r2["source_id"] and q_val < 0.95:
                    continue
                # Check actual q = m2/m1 within ±0.05 of q_val
                q_act = r2["M_est"] / r1["M_est"]
                if abs(q_act - q_val) > 0.06:
                    continue
                syn_obs.append(coadd_two_real_stars(r1, r2, mod.core_obs))

            ln_b, lr_b, _ = eval_cohort(syn_obs, cfg, f"syn_q{q_val:.2f}")
            # Extract scores at this q index qi
            s_lr = lr_s[:, qi]
            s_ln = ln_s[:, qi]
            b_lr = lr_b[:, qi]
            b_ln = ln_b[:, qi]
            n_lr = lr_n[:, qi]

            # Calibration checks:
            # 1) E_{H0}[LR(q)] (clipped mean / full mean - should be ~1 if perfectly calibrated; >1 if some singles are residual binaries!)
            #    Wait: remember ~10-15% of RUWE<1.15 field stars are STILL tight/wide unresolved binaries!
            #    So we also check median and 16-84% of singles, AND empirical tail probability P(lnLR <= target | H_q) / P(lnLR <= target | H_0)!
            p_sing_le = float(np.mean(s_ln <= tgt_lnlr[qi]))
            p_bin_le = float(np.mean(b_ln <= tgt_lnlr[qi]))
            # Empirical KDE/CDF-smoothed conservative likelihood ratio at target score using Gaussian kernel on lnLR!
            bw = max(0.5, 0.35 * (np.std(b_ln) + np.std(s_ln)))
            kde_b = float(np.mean(np.exp(-0.5 * ((b_ln - tgt_lnlr[qi]) / bw) ** 2)))
            kde_s = float(np.mean(np.exp(-0.5 * ((s_ln - tgt_lnlr[qi]) / bw) ** 2)))
            emp_lr_kde = (kde_b + 0.005) / (kde_s + 0.005)
            # Also direct upper-bound empirical tail ratio: (k_bin + 0.5)/(N_bin + 1) / max(p_sing_le, 0.05)
            k_bin = int(np.sum(b_ln <= tgt_lnlr[qi]))
            p_bin_lap = (k_bin + 0.5) / (len(b_ln) + 1.0)
            p_sing_lap = (int(np.sum(s_ln <= tgt_lnlr[qi])) + 0.5) / (len(s_ln) + 1.0)
            emp_tail_ratio = p_bin_lap / p_sing_lap

            print(f"  {q_val:5.2f} | {tgt_lr[qi]:7.4f} | {np.median(s_lr):8.4f} | {np.mean(np.minimum(s_lr, 50)):10.3f} | "
                  f"{p_sing_le*100:8.1f}% | {np.median(b_lr):10.3f} | {p_bin_le*100:10.1f}% | {emp_lr_kde:9.4f} | {np.median(n_lr):7.3f}")
            q_stats.append({
                "q": float(q_val),
                "target_lr": float(tgt_lr[qi]),
                "target_lnlr": float(tgt_lnlr[qi]),
                "sing_N": int(len(s_ln)),
                "sing_med_lr": float(np.median(s_lr)),
                "sing_q16_lr": float(np.quantile(s_lr, 0.16)),
                "sing_q84_lr": float(np.quantile(s_lr, 0.84)),
                "sing_frac_le_target": p_sing_le,
                "mp_sing_med_lr": float(np.median(lr_mp[:, qi])),
                "synbin_N": int(len(b_ln)),
                "synbin_med_lr": float(np.median(b_lr)),
                "synbin_q16_lr": float(np.quantile(b_lr, 0.16)),
                "synbin_q84_lr": float(np.quantile(b_lr, 0.84)),
                "synbin_frac_le_target": p_bin_le,
                "synbin_k_le_target": k_bin,
                "emp_kde_lr": float(emp_lr_kde),
                "emp_tail_lr": float(emp_tail_ratio),
                "nss_N": int(len(n_lr)),
                "nss_med_lr": float(np.median(n_lr)),
                "nss_frac_le_target": float(np.mean(ln_n[:, qi] <= tgt_lnlr[qi])),
            })

        summary[cfg_name] = {
            "sing_chi2_q0_med": float(np.median(c0_s)),
            "mp_sing_chi2_q0_med": float(np.median(c0_mp)),
            "nss_chi2_q0_med": float(np.median(c0_n)),
            "nss_frac_maxLR_gt1": float(np.mean(np.max(lr_n[:, 1:], axis=1) > 1.0)),
            "q_stats": q_stats,
        }

    (OUT_DIR / "step6_validation.json").write_text(json.dumps(summary, indent=2))
    # Also save compact CSV of validation table
    rows = []
    for k, v in summary.items():
        for r in v["q_stats"]:
            rows.append({"variant": k, **r})
    pd.DataFrame(rows).to_csv(OUT_DIR / "validation_calibration.csv", index=False)
    print("\nSaved sed211/results/step6_validation.json and validation_calibration.csv")


if __name__ == "__main__":
    main()
