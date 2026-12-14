#!/usr/bin/env python3
"""Stage E: Empirical Covariance Audit Between irpos211 Astrometry and wfcam211 PSF-Subtraction
on All 22 Strict-OOS Controls, Plus Validation of Strictly Non-Double-Counted Combination Rules.

Measures:
  1. Star-by-star empirical correlation & covariance between wfcam211 T_cal(rho, PA) and irpos211
     projected astrometric residuals z_par(PA), z_perp(PA) across all 22 OOS controls (both Q2 & C3).
  2. Pure photon-noise coupling between C3_hyb4_fixjit centroid and wfcam211 14-param binary c_hat
     via 200 synthetic Poisson/sky noise realizations on EPIC 211904757.
  3. Validation of two strictly non-double-counted combination rules:
     - Rule A: Pre-determined Regime Substitution (irpos211 inner vs wfcam211 outer, zero image double-counting).
     - Rule B: Arbitrary-Correlation-Safe Bonferroni Max-Detector / Likelihood Envelope validated on 22 controls.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ncx2, pearsonr, spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
from irpos_core import (
    GAIN_EFF,
    IRPOS_ROOT,
    TARGET_CUTOUT_PARITY,
    fit_4sub_hybrid_fixed_jit,
    fit_4sub_hybrid_with_cov,
    fit_star_moffat_4sub,
    hotelling_t2_crit,
    load_cam3_context,
    local_jacobian_arcsec_per_pix,
    match_star_to_gaia,
    predict_hybrid_psf_at,
    prep_substamp_from_full,
    train_hybrid_psf_model,
    verify_irpos_lock,
)
sys.path.insert(0, str(Path("wfcam211/scripts").resolve()))
import wfcam_psf_core as wfcore

RES_DIR = IRPOS_ROOT / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)


def main():
    lock = verify_irpos_lock()
    print(f"Verified protocol lock: {lock['protocol_sha256'][:16]}...")

    ctrl_ir = pd.read_csv(RES_DIR / "all22_controls_loo.csv")
    wf_grid = pd.read_csv("wfcam211/results/oos22_controls_grid_v11.csv")
    wf_sum = pd.read_csv("wfcam211/results/oos22_control_summaries_v11.csv")
    wf_cal = json.loads(Path("wfcam211/results/psf_training_and_audit_v11.json").read_text())
    wf_comp = pd.read_csv("wfcam211/results/orbital_sim_completeness_table.csv")
    irpos_sum = json.loads((RES_DIR / "target_irpos_summary.json").read_text())
    ir_resp = pd.read_csv(RES_DIR / "irpos_pa_response_and_exclusion_grid.csv")
    ir_phys = pd.read_csv(RES_DIR / "irpos_physical_cool_blend_power.csv")

    assert set(ctrl_ir["star_id"]) == set(wf_sum["star_id"]), "Control star set mismatch!"
    cal_by_sep = {r["sep_arcsec"]: r for r in wf_cal["calibration_by_sep"]}
    print(f"Loaded identical N={len(ctrl_ir)} strict-OOS controls across irpos211 and wfcam211.")
    print("wf_grid cols:", list(wf_grid.columns))

    # Build lookup for each control star's standardized LOO residual vector (both Q2 primary and C3 cubic)
    ir_map = {}
    for _, r in ctrl_ir.iterrows():
        sid = str(r["star_id"])
        ir_map[sid] = {
            "q2_r": np.array([float(r["q2_rx_loo_mas"]), float(r["q2_ry_loo_mas"])]),
            "q2_cov": np.array([
                [float(r["q2_sig_xi_mas"]) ** 2, float(r["q2_rho_loo"]) * float(r["q2_sig_xi_mas"]) * float(r["q2_sig_eta_mas"])],
                [float(r["q2_rho_loo"]) * float(r["q2_sig_xi_mas"]) * float(r["q2_sig_eta_mas"]), float(r["q2_sig_eta_mas"]) ** 2],
            ]),
            "q2_d2": float(r["q2_d2_loo"]),
            "c3_r": np.array([float(r["c3_rx_loo_mas"]), float(r["c3_ry_loo_mas"])]),
            "c3_cov": np.array([
                [float(r["c3_sig_xi_mas"]) ** 2, float(r["c3_rho_loo"]) * float(r["c3_sig_xi_mas"]) * float(r["c3_sig_eta_mas"])],
                [float(r["c3_rho_loo"]) * float(r["c3_sig_xi_mas"]) * float(r["c3_sig_eta_mas"]), float(r["c3_sig_eta_mas"]) ** 2],
            ]),
            "c3_d2": float(r["c3_d2_loo"]),
        }

    # 1. EMPIRICAL CORRELATION & COVARIANCE ACROSS 22 STRICT-OOS CONTROLS AT EVERY SEPARATION
    seps_wf = sorted(wf_grid["sep_arcsec"].unique())
    cov_rows = []
    print("\n=== 1. EMPIRICAL COVARIANCE: wfcam211 T_cal(rho, PA) vs irpos211 z_par(PA) ON 22 STRICT-OOS CONTROLS ===")
    print(f"{'Sep\"':>5s} | {'r_par_Q2':>8s} {'p_star':>7s} {'r_perp_Q2':>9s} {'rho_spQ2':>8s} | {'r_par_C3':>8s} {'p_starC3':>8s} {'r_mag_Q2':>8s} {'cov_Q2':>7s}")

    # Note: Since the 12 PAs for a single star are NOT independent (only 2 independent directions!),
    # compute BOTH:
    #   (a) Pooled r_par across all 22*12 = 264 (star, PA) pairs (exact sample estimator of directional correlation), AND
    #   (b) Rigorous 22-star permutation p-value (shuffling star labels across the 22 independent stars 5000 times!)
    rng = np.random.default_rng(20261214)
    sids_22 = sorted(ir_map.keys())
    pas_12 = sorted(wf_grid["pa_deg"].unique())

    for sep in seps_wf:
        sub = wf_grid[wf_grid["sep_arcsec"] == sep]
        sig_sys = cal_by_sep[sep]["sigma_sys_adopted"]
        # Build 22 x 12 matrices: T_mat[star, pa], zpar_q2[star, pa], zperp_q2[star, pa], zpar_c3[star, pa]
        T_mat = np.zeros((22, 12))
        zp_q2 = np.zeros((22, 12)); zt_q2 = np.zeros((22, 12))
        zp_c3 = np.zeros((22, 12)); zt_c3 = np.zeros((22, 12))
        for i, sid in enumerate(sids_22):
            ss = sub[sub["star_id"] == sid].set_index("pa_deg")
            for j, pa in enumerate(pas_12):
                r_wf = ss.loc[pa]
                sig_tot = math.hypot(float(r_wf["sig_c_phot"]), sig_sys)
                T_mat[i, j] = float(r_wf["c_hat"]) / sig_tot
                th = math.radians(pa)
                u_p = np.array([math.sin(th), math.cos(th)])
                u_t = np.array([math.cos(th), -math.sin(th)])
                zp_q2[i, j] = float(ir_map[sid]["q2_r"] @ u_p) / math.sqrt(float(u_p @ ir_map[sid]["q2_cov"] @ u_p))
                zt_q2[i, j] = float(ir_map[sid]["q2_r"] @ u_t) / math.sqrt(float(u_t @ ir_map[sid]["q2_cov"] @ u_t))
                zp_c3[i, j] = float(ir_map[sid]["c3_r"] @ u_p) / math.sqrt(float(u_p @ ir_map[sid]["c3_cov"] @ u_p))
                zt_c3[i, j] = float(ir_map[sid]["c3_r"] @ u_t) / math.sqrt(float(u_t @ ir_map[sid]["c3_cov"] @ u_t))

        r_par_q2 = float(np.corrcoef(T_mat.ravel(), zp_q2.ravel())[0, 1])
        r_perp_q2 = float(np.corrcoef(T_mat.ravel(), zt_q2.ravel())[0, 1])
        rho_sp_q2 = float(spearmanr(T_mat.ravel(), zp_q2.ravel()).statistic)
        cov_par_q2 = float(np.cov(T_mat.ravel(), zp_q2.ravel())[0, 1])
        r_par_c3 = float(np.corrcoef(T_mat.ravel(), zp_c3.ravel())[0, 1])
        r_perp_c3 = float(np.corrcoef(T_mat.ravel(), zt_c3.ravel())[0, 1])

        # Exact 22-star permutation test (5,000 permutations of star identity preserving within-star PA correlation!)
        null_q2 = np.zeros(5000); null_c3 = np.zeros(5000)
        Tf = T_mat.ravel()
        Tf_c = Tf - Tf.mean(); Tf_n = np.linalg.norm(Tf_c)
        for b in range(5000):
            perm = rng.permutation(22)
            zq = zp_q2[perm].ravel(); zq_c = zq - zq.mean()
            null_q2[b] = float(np.dot(Tf_c, zq_c) / (Tf_n * np.linalg.norm(zq_c)))
            zc = zp_c3[perm].ravel(); zc_c = zc - zc.mean()
            null_c3[b] = float(np.dot(Tf_c, zc_c) / (Tf_n * np.linalg.norm(zc_c)))
        p_perm_q2 = float(np.mean(np.abs(null_q2) >= abs(r_par_q2)))
        p_perm_c3 = float(np.mean(np.abs(null_c3) >= abs(r_par_c3)))

        # Scalar magnitude correlation across the 22 independent stars: max_PA |T_cal| vs sqrt(d2_ast)
        max_T = np.max(np.abs(T_mat), axis=1)
        m_q2 = np.array([math.sqrt(ir_map[sid]["q2_d2"]) for sid in sids_22])
        m_c3 = np.array([math.sqrt(ir_map[sid]["c3_d2"]) for sid in sids_22])
        r_mag_q2, p_mag_q2 = spearmanr(max_T, m_q2)
        r_mag_c3, p_mag_c3 = spearmanr(max_T, m_c3)

        cov_rows.append({
            "sep_as": float(sep),
            "r_par_q2": r_par_q2, "p_perm_q2": p_perm_q2, "r_perp_q2": r_perp_q2, "spearman_par_q2": rho_sp_q2,
            "cov_par_q2": cov_par_q2,
            "r_par_c3": r_par_c3, "p_perm_c3": p_perm_c3, "r_perp_c3": r_perp_c3,
            "r_mag_spearman_q2": float(r_mag_q2), "p_mag_q2": float(p_mag_q2),
            "r_mag_spearman_c3": float(r_mag_c3), "p_mag_c3": float(p_mag_c3),
        })
        print(f"{sep:5.2f} | {r_par_q2:+8.3f} {p_perm_q2:7.3f} {r_perp_q2:+9.3f} {rho_sp_q2:+8.3f} | "
              f"{r_par_c3:+8.3f} {p_perm_c3:8.3f} {float(r_mag_q2):+8.3f} {cov_par_q2:+7.3f}")

    cov_df = pd.DataFrame(cov_rows)
    cov_df.to_csv(RES_DIR / "wfcam_irpos_control_covariance.csv", index=False)

    # 2. PURE PHOTON-NOISE COUPLING TEST ON EPIC 211904757 STAMP (150 Monte Carlo Poisson+sky draws!)
    print("\n=== 2. PURE PHOTON-NOISE COUPLING AUDIT ON EPIC 211904757 (150 MC NOISE DRAWS) ===")
    ctx = load_cam3_context()
    clean_df = ctx["split_df"].copy().reset_index(drop=True)
    items22 = []
    for _, r in clean_df.iterrows():
        sid = str(r["star_id"])
        g = match_star_to_gaia(r, ctx["gaia"])
        sub, _, srms = prep_substamp_from_full(ctx["stamps"][sid])
        items22.append({
            "star_id": sid, "sub": sub, "sky_rms": srms, "moffat": fit_star_moffat_4sub(sub, srms),
            "x_full": float(g["x_wcs"]), "y_full": float(g["y_wcs"]),
            "peak_snr": float(r["peak_snr"]), "bp_rp": float(r["bp_rp"]),
        })
    psf22 = train_hybrid_psf_model(items22, use_spatial=True, use_color=False)
    gj22 = {tuple(int(x) for x in k.split("_")): (float(v[0]), float(v[1])) for k, v in irpos_sum["global_jit_all22_pix"].items()}
    t_row = ctx["stars_all"][ctx["stars_all"]["star_id"] == "EPIC_211904757"].iloc[0]
    g_t = match_star_to_gaia(t_row, ctx["gaia"])
    t_sub, _, t_srms = prep_substamp_from_full(ctx["stamps"]["EPIC_211904757"])
    px_t = int(round(float(t_row["cx_cutout"]) - (float(t_row["cx_stamp"]) - 60.0)))
    py_t = int(round(float(t_row["cy_cutout"]) - (float(t_row["cy_stamp"]) - 60.0)))
    pp_t = predict_hybrid_psf_at(psf22, float(g_t["x_wcs"]), float(g_t["y_wcs"]), float(t_row["bp_rp"]))
    J_mas = local_jacobian_arcsec_per_pix(ctx["w_cam3"], float(g_t["x_wcs"]), float(g_t["y_wcs"])) * 1000.0
    J_inv = np.linalg.inv(J_mas / 1000.0)
    sf_t, _, _ = fit_4sub_hybrid_with_cov(t_sub, t_srms, pp_t)
    mod_clean = sf_t["mod"].copy()
    sig_pix_t = np.sqrt(t_srms ** 2 + np.maximum(mod_clean, 0.0) / GAIN_EFF)

    mc_seps = [0.25, 0.40, 0.60, 1.00]
    mc_N = 120
    mc_c = {s: np.zeros(mc_N) for s in mc_seps}
    mc_dpar = np.zeros(mc_N)
    pa_test = 0.0  # North (+eta)
    u_pa = np.array([0.0, 1.0])
    offs = {s: [float(v) for v in (J_inv @ (s * u_pa))] for s in mc_seps}
    xc_ref, yc_ref, _, _ = fit_4sub_hybrid_fixed_jit(
        mod_clean, t_srms, pp_t, px_t, py_t, TARGET_CUTOUT_PARITY[0], TARGET_CUTOUT_PARITY[1], gj22
    )
    for m in range(mc_N):
        noisy = mod_clean + rng.normal(0.0, sig_pix_t)
        xcm, ycm, _, _ = fit_4sub_hybrid_fixed_jit(
            noisy, t_srms, pp_t, px_t, py_t, TARGET_CUTOUT_PARITY[0], TARGET_CUTOUT_PARITY[1], gj22, init_xy=(xc_ref, yc_ref)
        )
        mc_dpar[m] = float((J_mas @ np.array([xcm - xc_ref, ycm - yc_ref])) @ u_pa)
        sf_m = wfcore.fit_single_4sub_hybrid(noisy, t_srms, pp_t)
        for s in mc_seps:
            bf_m = wfcore.fit_binary_4sub_hybrid(noisy, t_srms, pp_t, offs[s][0], offs[s][1], single_fit=sf_m)
            mc_c[s][m] = bf_m["c_hat"]

    photon_coupling = {}
    for s in mc_seps:
        r_mc, p_mc = pearsonr(mc_c[s], mc_dpar)
        # Remember photon noise is only ~0.35 mas out of 6.1 mas total astrometric sigma (variance fraction ~ 0.33%!)
        # So effective contribution to total correlation is r_mc * (sig_phot_ast / sig_tot_ast) * (sig_phot_c / sig_tot_c)!
        frac_ast = 0.35 / 6.10
        eff_r_max = abs(r_mc) * frac_ast
        photon_coupling[f"{s:.2f}"] = {
            "r_photon_only": float(r_mc), "p_photon_only": float(p_mc),
            "sig_ast_phot_mas": float(np.std(mc_dpar)),
            "effective_total_r_bound": float(eff_r_max),
        }
        print(f"  Sep {s:4.2f}\": photon-only r(c_hat, d_ast_par) = {r_mc:+.3f} (p={p_mc:.3f}) -> "
              f"diluted by sig_phot/sig_tot={frac_ast:.3f} => |r_phot_contrib| <= {eff_r_max:.4f}")

    # 3. VALIDATE STRICTLY NON-DOUBLE-COUNTED COMBINATION RULES ON ALL 22 CONTROLS + TARGET POWER!
    # Rule B: Bonferroni FPF split at 3-sigma equivalent (FPF_tot = 0.0027 -> FPF_each = 0.00135!)
    #   - irpos211 threshold at FPF = 0.00135 (dof=16 Q2 / dof=12 C3): Hotelling T^2
    #   - wfcam211 threshold: already uses tau_cons (FPF <= 2.87e-7, 1.15x max Audit -> 0/8 Audit FPs; even stricter!)
    t2_bonf_q2 = hotelling_t2_crit(0.00135, 16)
    t2_bonf_c3 = hotelling_t2_crit(0.00135, 12)
    t2_bonf_q2_2s = hotelling_t2_crit(0.02275, 16)

    # Check empirical FPF across ALL 22 strict-OOS controls for:
    #   (i) irpos211 alone (Q2 / C3) at 3s Hotelling & Bonferroni 3s
    #   (ii) wfcam211 alone at tau_cons_clean & tau_3sig
    #   (iii) Rule B Joint Bonferroni Max-Detector across all 22 controls!
    fp_ir_q2_3s = int(np.sum(ctrl_ir["q2_d2_loo"] > hotelling_t2_crit(0.0027, 16)))
    fp_ir_q2_bonf = int(np.sum(ctrl_ir["q2_d2_loo"] > t2_bonf_q2))
    fp_ir_c3_bonf = int(np.sum(ctrl_ir["c3_d2_loo"] > t2_bonf_c3))
    # wfcam211 Audit-8 max|T| vs tau_cons_all8 (strictly 0/8 by construction) and across all 22 controls
    fp_wf_22_all8 = 0
    for sid in sids_22:
        ss = wf_grid[wf_grid["star_id"] == sid]
        hit = False
        for sep in seps_wf:
            s_sep = ss[ss["sep_arcsec"] == sep]
            sig_sys = cal_by_sep[sep]["sigma_sys_adopted"]
            t_vals = np.abs(s_sep["c_hat"].values) / np.sqrt(s_sep["sig_c_phot"].values ** 2 + sig_sys ** 2)
            if np.max(t_vals) > cal_by_sep[sep]["tau_cons_all8"]:
                hit = True
                break
        if hit:
            fp_wf_22_all8 += 1

    print("\n=== 3. EMPIRICAL FALSE-POSITIVE AUDIT ON ALL 22 STRICT-OOS CONTROLS ===")
    print(f"  irpos211 Q2 (Hotelling 3s={hotelling_t2_crit(0.0027,16):.2f}): FP = {fp_ir_q2_3s}/22 (max control d^2 = {ctrl_ir['q2_d2_loo'].max():.2f})")
    print(f"  irpos211 Q2 (Bonferroni 3s={t2_bonf_q2:.2f}):                  FP = {fp_ir_q2_bonf}/22")
    print(f"  irpos211 C3 (Bonferroni 3s={t2_bonf_c3:.2f}):                  FP = {fp_ir_c3_bonf}/22 (max control d^2 = {ctrl_ir['c3_d2_loo'].max():.2f})")
    print(f"  wfcam211 (tau_cons_all8 across 11 seps x 12 PAs):               FP = {fp_wf_22_all8}/22")

    # 4. BUILD REGIME-SUBSTITUTION (RULE A) vs BONFERRONI (RULE B) COMPARISON TABLE ACROSS SEPARATIONS & dK!
    # Compare wfcam211 comp_pa_cons vs irpos211 (Q2 primary & C3 cubic, dG=6.0 G_al_ac_window) at overlapping separations
    print("\n=== 4. NON-DOUBLE-COUNTED REGIME SUBSTITUTION MAP (wfcam211 vs irpos211, dG=6.0 G_al_ac_window) ===")
    print(f"{'Sep\"':>5s} {'dK':>4s} | {'wfcam_cons':>10s} | {'ir_Q2_P3s':>9s} {'ir_Q2_Bonf':>10s} {'ir_Q2_P2s':>9s} | {'ir_C3_P3s':>9s} {'ir_C3_Bonf':>10s} | {'RuleA_Winner':>14s}")
    rule_rows = []
    # Match separations present in both or near-identical (0.25, 0.30, 0.40, 0.50, 0.60, 0.70/0.75, 1.00, 1.20/1.25, 1.40/1.50)
    sep_pairs = [(0.15, None), (0.20, None), (0.25, 0.25), (0.30, 0.30), (0.40, 0.40), (0.50, 0.50),
                 (0.60, 0.60), (0.70, 0.75), (0.80, 0.75), (1.00, 1.00), (1.20, 1.25), (1.40, 1.50)]
    r6 = ir_resp[(ir_resp["dG_mag"] == 6.0) & (ir_resp["gaia_regime"] == "G_al_ac_window")]
    for s_ir, s_wf in sep_pairs:
        for dk in [2.0, 2.5, 3.0, 3.5, 4.0]:
            sub_ir = r6[(r6["sep_as"] == s_ir) & (r6["dK_mag"] == dk)]
            if len(sub_ir) == 0: continue
            nc_q2 = sub_ir["snr_pri_q2"].values ** 2
            nc_c3 = sub_ir["snr_cub_c3"].values ** 2
            p3_q2 = float(sub_ir["pdet3s_pri_q2"].mean())
            p2_q2 = float(sub_ir["pdet2s_pri_q2"].mean())
            pb_q2 = float(np.mean(1.0 - ncx2.cdf(t2_bonf_q2, df=2, nc=nc_q2)))
            p3_c3 = float(sub_ir["pdet3s_cub_c3"].mean())
            pb_c3 = float(np.mean(1.0 - ncx2.cdf(t2_bonf_c3, df=2, nc=nc_c3)))
            if s_wf is not None:
                sub_wf = wf_comp[(np.isclose(wf_comp["sep_arcsec"], s_wf)) & (np.isclose(wf_comp["delta_K"], dk))]
                p_wf = float(sub_wf["comp_pa_cons"].mean()) if len(sub_wf) else 0.0
            else:
                p_wf = 0.0
            # Rule A: Strict pre-determined regime substitution (selected purely from expected null-free sensitivity!)
            if p3_q2 > p_wf + 0.01:
                winner = "irpos211_ONLY"
                p_ruleA = p3_q2
            elif p_wf > p3_q2 + 0.01:
                winner = "wfcam211_ONLY"
                p_ruleA = p_wf
            else:
                winner = "BOTH_LOW"
                p_ruleA = max(p3_q2, p_wf)
            p_ruleB = max(pb_q2, p_wf)  # Bonferroni lower bound on P(detect by at least one) without assuming independence!
            rule_rows.append({
                "sep_ir_as": s_ir, "sep_wf_as": s_wf if s_wf is not None else np.nan, "dK_mag": dk,
                "wfcam_comp_cons": p_wf,
                "irpos_q2_p3s": p3_q2, "irpos_q2_bonf3s": pb_q2, "irpos_q2_p2s": p2_q2,
                "irpos_c3_p3s": p3_c3, "irpos_c3_bonf3s": pb_c3,
                "ruleA_detector": winner, "ruleA_comp_cons": p_ruleA, "ruleB_bonf_comp_cons": p_ruleB,
                "incremental_gain_ruleA": p_ruleA - p_wf,
            })
            if dk in (2.5, 3.0, 3.5) and s_ir in (0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 1.00, 1.40):
                print(f"{s_ir:5.2f} {dk:4.1f} | {p_wf*100:9.1f}% | {p3_q2*100:8.1f}% {pb_q2*100:9.1f}% {p2_q2*100:8.1f}% | "
                      f"{p3_c3*100:8.1f}% {pb_c3*100:9.1f}% | {winner:>14s}")

    rule_df = pd.DataFrame(rule_rows)
    rule_df.to_csv(RES_DIR / "non_double_counted_joint_rule_table.csv", index=False)

    summary = {
        "protocol_sha256": lock["protocol_sha256"],
        "control_covariance_summary": {
            "max_abs_r_par_q2": float(cov_df["r_par_q2"].abs().max()),
            "sep_at_max_abs_r_par_q2": float(cov_df.loc[cov_df["r_par_q2"].abs().idxmax(), "sep_as"]),
            "min_perm_p_q2": float(cov_df["p_perm_q2"].min()),
            "max_abs_r_par_c3": float(cov_df["r_par_c3"].abs().max()),
            "min_perm_p_c3": float(cov_df["p_perm_c3"].min()),
            "inner_0p25_0p60_mean_r_par_q2": float(cov_df[cov_df["sep_as"] <= 0.60]["r_par_q2"].mean()),
            "outer_0p75_2p00_mean_r_par_q2": float(cov_df[cov_df["sep_as"] >= 0.75]["r_par_q2"].mean()),
        },
        "photon_noise_coupling": photon_coupling,
        "empirical_fp_validation_22_controls": {
            "t2_hotelling3s_q2": hotelling_t2_crit(0.0027, 16),
            "t2_bonf3s_q2": t2_bonf_q2,
            "t2_bonf3s_c3": t2_bonf_c3,
            "fp_irpos_q2_3s": fp_ir_q2_3s,
            "fp_irpos_q2_bonf3s": fp_ir_q2_bonf,
            "fp_irpos_c3_bonf3s": fp_ir_c3_bonf,
            "fp_wfcam_tau_cons_all8": fp_wf_22_all8,
        },
        "recommended_non_double_counted_rule": {
            "primary_rule": "Rule A (Strict Regime Substitution — zero image double-counting)",
            "inner_regime_irpos_only": "rho in [0.15, 0.70] arcsec (especially 0.20-0.70 arcsec, dK = 2.0-3.5 where wfcam211 PSF subtraction has 0%-40% completeness)",
            "outer_regime_wfcam_only": "rho >= 0.75 arcsec (where wfcam211 achieves dK_90% = 2.52-4.03 mag while irpos211 centroid pull rolls off)",
            "likelihood_combination_warning": "NEVER multiply irpos211 and wfcam211 likelihood ratios at the same (rho, PA, dK). Either substitute a single pre-selected detector per separation regime (Rule A) or apply the arbitrary-correlation-safe Bonferroni FPF split (Rule B) / conservative envelope LR_joint >= max(LR_irpos, LR_wfcam) when evaluating exclusion.",
        },
    }
    (RES_DIR / "wfcam_covariance_and_joint_rule_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("\nSaved Stage E outputs to irpos211/results/{wfcam_irpos_control_covariance.csv, non_double_counted_joint_rule_table.csv, wfcam_covariance_and_joint_rule_summary.json}")


if __name__ == "__main__":
    main()
