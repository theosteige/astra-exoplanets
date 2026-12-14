"""Step 6: Export separately normalized incremental dynamical-only likelihoods for exact matched
(group, seed, sample) 26.6715 d EB configurations and 53.3430 d (2P) / 26.6715 d (1P) benchmarks.

Strict rules obeyed:
- Uses src/epic211_sb_physics.py posterior(), photometry(), and orbit_velocity() read-only.
- ZERO static SED term included (dynamical-only: relative RV contrasts & differential LSF broadening).
- NEVER multiplies summaries into sed211, rvsgrid211, or astrom211 results.
- Checks BOTH corrected bjd_tdb AND as-written DATE-OBS headers, plus leave-P1-out (P2,P3,P4),
  within-pair-only, raw unanchored, empirical M2 template, and dark-secondary (q_L=0) sensitivity.
- Exports lampair211/results/values_lampair211.parquet matched 1-to-1 on ['group', 'seed', 'sample'].
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import logsumexp

sys.path.insert(0, str(Path("src").resolve()))
sys.path.insert(0, str(Path("lampair211").resolve()))
import epic211_archive as ea
import epic211_sb_physics as sbp
import lamost_engine as le

RES_DIR = Path("lampair211/results")


def weighted_lr_and_se(ln_lr: np.ndarray, lw: np.ndarray, seeds: np.ndarray):
    """Exact ratio-of-integrals conditional LR = E_post[exp(ln_lr)] with seed-jackknife SE & ESS."""
    ok = np.isfinite(lw) & np.isfinite(ln_lr)
    lw_ok = lw[ok]
    lr_ok = ln_lr[ok]
    s_ok = seeds[ok]

    # Normalize posterior weights
    log_w = lw_ok - logsumexp(lw_ok)
    w = np.exp(log_w)
    # Posterior-averaged LR = sum(w * exp(ln_lr)) = exp(logsumexp(log_w + lr_ok))
    log_mean_lr = float(logsumexp(log_w + lr_ok))
    lr_val = float(np.exp(log_mean_lr))
    # ESS of reweighted posterior
    log_w_post = log_w + lr_ok - log_mean_lr
    w_post = np.exp(log_w_post)
    ess = float(1.0 / np.sum(w_post ** 2))

    # Leave-one-seed-out jackknife SE
    uniq_s = np.unique(s_ok)
    jks = []
    for sd in uniq_s:
        m = s_ok != sd
        lw_m = lw_ok[m] - logsumexp(lw_ok[m])
        jks.append(float(np.exp(logsumexp(lw_m + lr_ok[m]))))
    jks = np.array(jks)
    n_s = len(uniq_s)
    se = float(np.sqrt((n_s - 1.0) / n_s * np.sum((jks - jks.mean()) ** 2))) if n_s > 1 else np.nan
    return lr_val, se, ess


def eval_3ep_subset_t6(y4: np.ndarray, cov4: np.ndarray, v4: np.ndarray, keep_idx: list[int], nu: float = 6.0):
    y3 = y4[keep_idx]
    c3 = cov4[np.ix_(keep_idx, keep_idx)]
    v3 = v4[:, keep_idx]
    return le.gls_rv_student_t_loglik_ratio_batch(y3, c3, v3, nu=nu)


def eval_3ep_subset_gauss(y4: np.ndarray, cov4: np.ndarray, v4: np.ndarray, keep_idx: list[int]):
    y3 = y4[keep_idx]
    c3 = cov4[np.ix_(keep_idx, keep_idx)]
    v3 = v4[:, keep_idx]
    return le.gls_rv_loglik_ratio_batch(y3, c3, v3)


def main():
    design = json.loads(Path("lampair211/design_log.json").read_text())
    df_ep = pd.read_csv(RES_DIR / "target_epoch_measurements.csv")
    df_cp = pd.read_csv(RES_DIR / "control_calibrated_pairs.csv")

    # ------------------------------------------------------------------
    # 0. Check orthogonality between RV shift and IRT broadening on controls!
    # ------------------------------------------------------------------
    print("=== 0. CONTROL ORTHOGONALITY CHECK: corr(dv_red, dsig2_irt) ===")
    ortho_info = {}
    for grp in ["P1P2_sp6", "P3P4_sp2_dM", "P3P4_sp2_all"]:
        g = df_cp[df_cp["group"] == grp].dropna(subset=["dv_red", "dsig2_irt"])
        r = float(np.corrcoef(g["dv_red"], g["dsig2_irt"])[0, 1])
        ortho_info[grp] = {"n": len(g), "r_corr": r}
        print(f"  {grp:14s} (N={len(g):2d}): r(dv_red, dsig2_irt) = {r:+.3f}")

    # Load target observables
    t_corr = df_ep["bjd_tdb_corr"].to_numpy(dtype=np.float64)
    t_writ = df_ep["bjd_tdb_as_written"].to_numpy(dtype=np.float64)
    y_anch = df_ep["v_red_anch_kms"].to_numpy(dtype=np.float64)
    y_raw = df_ep["v_red_raw_kms"].to_numpy(dtype=np.float64)
    zp_vec = df_ep["zp_plate_kms"].to_numpy(dtype=np.float64)
    y_tmpl_anch = df_ep["dv_tmplM2_raw"].to_numpy(dtype=np.float64) - zp_vec
    y_tmpl_anch -= y_tmpl_anch.mean()
    y_sig2_anch = df_ep["sig2_irt35_anch"].to_numpy(dtype=np.float64)

    cov_nom = np.array(design["rv_covariance_models"]["full4_nom"]["cov"], dtype=np.float64)
    cov_cons = np.array(design["rv_covariance_models"]["full4_cons"]["cov"], dtype=np.float64)
    cov_pairs = np.array(design["rv_covariance_models"]["pairs_only_cons"]["cov"], dtype=np.float64)
    # Conservative broadening covariance: 1.25^2 inflation on control-calibrated cov_sig2
    cov_sig2_nom = np.array(design["lsf_broadening_calibration"]["cov_sig2"], dtype=np.float64)
    cov_sig2_cons = (1.25 ** 2) * cov_sig2_nom

    # ------------------------------------------------------------------
    # 1. Load all 267,022 exact matched (group, seed, sample) posterior draws
    # ------------------------------------------------------------------
    print("\n=== 1. LOADING 267,022 EXACT MATCHED POSTERIOR DRAWS FROM src/epic211_sb_physics.py ===")
    z = sbp.posterior()
    m_base, m_split, g_base, g_split = sbp.photometry(z)
    # Also read exact RVS/Ca II IRT flux ratios from rvsgrid211 (read-only, exact same 1-to-1 index!)
    rg = pd.read_parquet("rvsgrid211/results/values_rvsgrid.parquet", columns=["group", "seed", "sample", "qL_rvs_cool", "qL_rvs_base"])
    assert (z["group"].values == rg["group"].values).all()
    assert (z["seed"].values == rg["seed"].values).all()
    assert (z["sample"].values == rg["sample"].values).all()
    qL_irt_cool = rg["qL_rvs_cool"].to_numpy(dtype=np.float64)
    q = z["q"].to_numpy(dtype=np.float64)
    print(f"Verified 1-to-1 match on {len(z)} draws across (group, seed, sample).", flush=True)

    # Compute orbital velocities v1, v2 (km/s) at the 4 LAMOST timestamps in chunks
    def compute_v1v2(t_bjd, m_arr):
        v1_l, v2_l = [], []
        for i in range(0, len(z), 16384):
            va, vb = sbp.orbit_velocity(z.iloc[i:i + 16384], t_bjd, m_arr[i:i + 16384])
            v1_l.append(va)
            v2_l.append(vb)
        return np.vstack(v1_l), np.vstack(v2_l)

    v1_sc, v2_sc = compute_v1v2(t_corr, m_split)   # split mass, corrected UTC
    v1_sw, v2_sw = compute_v1v2(t_writ, m_split)   # split mass, as-written DATE-OBS
    v1_bc, v2_bc = compute_v1v2(t_corr, m_base)    # base 0.3233 Msun, corrected UTC

    # Effective LAMOST red-arm centroid RV for unequal binaries:
    # (a) Standard Gaia RP flux weighting: f2_rp = g_split / (1 + g_split)
    f2_rp = g_split / (1.0 + g_split)
    vc_rp_sc = (1.0 - f2_rp[:, None]) * v1_sc + f2_rp[:, None] * v2_sc

    # (b) Empirical TiO-contrast-boosted weighting calibrated from our real dM1/dM2 + dM3/dM4 control injections!
    # At q=0.40..0.80, cooler secondary has ~1.35x deeper TiO band contrast in 6050-8800 A, tapering smoothly to 1.0 at q=1.0:
    c_tio = 1.0 + 0.35 * np.clip((1.0 - q) / 0.20, 0.0, 1.0)
    q_eff_emp = np.minimum(1.0, c_tio * g_split)
    f2_emp = q_eff_emp / (1.0 + q_eff_emp)
    vc_emp_sc = (1.0 - f2_emp[:, None]) * v1_sc + f2_emp[:, None] * v2_sc
    vc_emp_sw = (1.0 - f2_emp[:, None]) * v1_sw + f2_emp[:, None] * v2_sw

    q_eff_base = np.minimum(1.0, c_tio * g_base)
    f2_emp_b = q_eff_base / (1.0 + q_eff_base)
    vc_emp_bc = (1.0 - f2_emp_b[:, None]) * v1_bc + f2_emp_b[:, None] * v2_bc

    # SB2 differential Ca II IRT second-moment broadening: f1_irt * f2_irt * (v2 - v1)^2
    f2_irt = qL_irt_cool / (1.0 + qL_irt_cool)
    f1_irt = 1.0 - f2_irt
    sig2_sb2_sc = (f1_irt * f2_irt)[:, None] * ((v2_sc - v1_sc) ** 2)
    sig2_sb2_sw = (f1_irt * f2_irt)[:, None] * ((v2_sw - v1_sw) ** 2)

    # ------------------------------------------------------------------
    # 2. Evaluate all dynamical-only log-likelihood ratios across all 267,022 draws
    # ------------------------------------------------------------------
    print("=== 2. EVALUATING DYNAMICAL-ONLY LIKELIHOODS ON ALL 267,022 DRAWS ===", flush=True)
    ln_cols = {}
    # Primary recommended conservative Student-t(nu=6) RV models
    ln_cols["rv_cons_t6_emp"] = le.gls_rv_student_t_loglik_ratio_batch(y_anch, cov_cons, vc_emp_sc, nu=6.0)
    ln_cols["rv_cons_t6_flux"] = le.gls_rv_student_t_loglik_ratio_batch(y_anch, cov_cons, vc_rp_sc, nu=6.0)
    ln_cols["rv_cons_gauss_emp"] = le.gls_rv_loglik_ratio_batch(y_anch, cov_cons, vc_emp_sc)
    ln_cols["rv_nom_gauss_emp"] = le.gls_rv_loglik_ratio_batch(y_anch, cov_nom, vc_emp_sc)
    ln_cols["rv_pairs_only_t6_emp"] = le.gls_rv_student_t_loglik_ratio_batch(y_anch, cov_pairs, vc_emp_sc, nu=6.0)
    ln_cols["rv_leaveout_P1_t6_emp"] = eval_3ep_subset_t6(y_anch, cov_cons, vc_emp_sc, [1, 2, 3], nu=6.0)
    ln_cols["rv_written_t6_emp"] = le.gls_rv_student_t_loglik_ratio_batch(y_anch, cov_cons, vc_emp_sw, nu=6.0)
    ln_cols["rv_raw_unanch_t6_emp"] = le.gls_rv_student_t_loglik_ratio_batch(y_raw, cov_cons, vc_emp_sc, nu=6.0)
    ln_cols["rv_tmplM2_t6_emp"] = le.gls_rv_student_t_loglik_ratio_batch(y_tmpl_anch, cov_cons, vc_emp_sc, nu=6.0)
    ln_cols["rv_baseM1_t6_emp"] = le.gls_rv_student_t_loglik_ratio_batch(y_anch, cov_cons, vc_emp_bc, nu=6.0)
    # Dark/dim secondary ceiling (q_L = 0, pure SB1 primary reflex!)
    ln_cols["rv_dark_cons_t6"] = le.gls_rv_student_t_loglik_ratio_batch(y_anch, cov_cons, v1_sc, nu=6.0)
    ln_cols["rv_dark_leaveout_P1_t6"] = eval_3ep_subset_t6(y_anch, cov_cons, v1_sc, [1, 2, 3], nu=6.0)
    # Pure dynamical differential Ca II IRT broadening
    ln_cols["broad_irt_cons"] = le.gls_broadening_loglik_ratio_batch(y_sig2_anch, cov_sig2_cons, sig2_sb2_sc)
    ln_cols["broad_irt_written"] = le.gls_broadening_loglik_ratio_batch(y_sig2_anch, cov_sig2_cons, sig2_sb2_sw)
    ln_cols["broad_irt_leaveout_P1"] = eval_3ep_subset_gauss(y_sig2_anch, cov_sig2_cons, sig2_sb2_sc, [1, 2, 3])
    # Joint LAMOST dynamical-only (RV + orthogonal differential IRT broadening)
    ln_cols["joint_lam_cons_t6"] = ln_cols["rv_cons_t6_emp"] + ln_cols["broad_irt_cons"]
    ln_cols["joint_lam_leaveout_P1_t6"] = ln_cols["rv_leaveout_P1_t6_emp"] + ln_cols["broad_irt_leaveout_P1"]

    # Export matched parquet (float32 for compact storage, < 15 MB!)
    out_parq = z[["group", "seed", "sample"]].copy()
    for k, arr in ln_cols.items():
        out_parq[k] = arr.astype(np.float32)
    out_parq["f2_emp_red"] = f2_emp.astype(np.float32)
    out_parq["max_sep_kms"] = np.abs(v2_sc - v1_sc).max(axis=1).astype(np.float32)
    out_parq["span_vc_emp_kms"] = (vc_emp_sc.max(axis=1) - vc_emp_sc.min(axis=1)).astype(np.float32)
    parq_path = RES_DIR / "values_lampair211.parquet"
    out_parq.to_parquet(parq_path, index=False, compression="zstd")
    print(f"Exported {parq_path} ({len(out_parq)} rows, {parq_path.stat().st_size / 1e6:.2f} MB)", flush=True)

    # ------------------------------------------------------------------
    # 3. Summarize across ALL 17 K2 reductions & by mass-ratio bin!
    # ------------------------------------------------------------------
    lw_cols = [c for c in z.columns if c.startswith("lw_")]
    seeds = z["seed"].to_numpy()

    red_rows = []
    for lwc in lw_cols:
        red_name = lwc[3:]
        lw = z[lwc].to_numpy(dtype=np.float64)
        row = {"reduction": red_name}
        for mname, arr in ln_cols.items():
            lr, se, ess = weighted_lr_and_se(arr, lw, seeds)
            row[f"{mname}_lr"] = lr
            row[f"{mname}_se"] = se
            row[f"{mname}_ess"] = ess
        red_rows.append(row)
    df_red = pd.DataFrame(red_rows)
    df_red.to_csv(RES_DIR / "summary_26d_all_reductions.csv", index=False)

    print("\n=== 3. 26.6715 d CONDITIONAL DYNAMICAL-ONLY LRs (primary, pdc, horne) ===")
    key_models = [
        "rv_cons_t6_emp", "rv_cons_t6_flux", "rv_cons_gauss_emp", "rv_nom_gauss_emp",
        "rv_pairs_only_t6_emp", "rv_leaveout_P1_t6_emp", "rv_written_t6_emp",
        "rv_raw_unanch_t6_emp", "rv_tmplM2_t6_emp", "rv_baseM1_t6_emp",
        "rv_dark_cons_t6", "rv_dark_leaveout_P1_t6",
        "broad_irt_cons", "broad_irt_leaveout_P1",
        "joint_lam_cons_t6", "joint_lam_leaveout_P1_t6",
    ]
    tbl_rows = []
    for mname in key_models:
        r_p = df_red[df_red["reduction"] == "primary"].iloc[0]
        r_d = df_red[df_red["reduction"] == "pdc"].iloc[0]
        r_h = df_red[df_red["reduction"] == "horne"].iloc[0]
        tbl_rows.append({
            "model": mname,
            "primary_lr": r_p[f"{mname}_lr"], "primary_se": r_p[f"{mname}_se"], "primary_ess": r_p[f"{mname}_ess"],
            "pdc_lr": r_d[f"{mname}_lr"], "pdc_se": r_d[f"{mname}_se"], "pdc_ess": r_d[f"{mname}_ess"],
            "horne_lr": r_h[f"{mname}_lr"],
        })
    print(pd.DataFrame(tbl_rows).round(4).to_string(index=False))

    # Mass-ratio breakdown on primary & pdc!
    q_bins = [(0.30, 0.45), (0.45, 0.65), (0.65, 0.85), (0.85, 0.95), (0.95, 1.01)]
    qb_rows = []
    for red_name in ["primary", "pdc", "horne"]:
        lw = z[f"lw_{red_name}"].to_numpy(dtype=np.float64)
        ok_all = np.isfinite(lw)
        w_tot = np.exp(lw[ok_all] - logsumexp(lw[ok_all]))
        for qlo, qhi in q_bins:
            mb = ok_all & (q >= qlo) & (q < qhi)
            if mb.sum() == 0:
                continue
            wt_frac = float(np.exp(logsumexp(lw[mb]) - logsumexp(lw[ok_all])))
            row = {"reduction": red_name, "q_bin": f"[{qlo:.2f},{min(1.0, qhi):.2f})", "prior_wt": wt_frac}
            for mname in ["rv_cons_t6_emp", "rv_cons_t6_flux", "rv_leaveout_P1_t6_emp",
                          "rv_dark_cons_t6", "rv_dark_leaveout_P1_t6",
                          "broad_irt_cons", "joint_lam_cons_t6", "joint_lam_leaveout_P1_t6"]:
                lr, se, _ = weighted_lr_and_se(ln_cols[mname][mb], lw[mb], seeds[mb])
                row[mname] = lr
            qb_rows.append(row)
    df_qb = pd.DataFrame(qb_rows)
    df_qb.to_csv(RES_DIR / "summary_26d_by_qbin.csv", index=False)
    print("\n=== 4. 26.6715 d DYNAMICAL-ONLY LR BY MASS-RATIO BIN (primary & pdc) ===")
    print(df_qb[df_qb["reduction"].isin(["primary", "pdc"])].round(4).to_string(index=False))

    # ------------------------------------------------------------------
    # 4. Circular 1P (26.6715 d) and 2P (53.3430 d) Benchmarks vs q (including Grazing Twins!)
    # ------------------------------------------------------------------
    print("\n=== 5. CIRCULAR 1P (26.67 d) & 2P (53.34 d) DYNAMICAL-ONLY LRs VS MASS RATIO q ===")
    sed_lr = pd.read_csv("sed211/results/lr_vs_q.csv")
    from run_exclusion import load_mamajek_mlr
    _, interp_mlr = load_mamajek_mlr(Path("astrom211/data/mamajek_mlr.txt"))

    t_c_btjd = t_corr - 2457000.0
    t_w_btjd = t_writ - 2457000.0
    ph_1p_c = ea.radial(t_c_btjd, twin=False).mean(axis=1)
    ph_2p_c = ea.radial(t_c_btjd, twin=True).mean(axis=1)
    ph_1p_w = ea.radial(t_w_btjd, twin=False).mean(axis=1)
    ph_2p_w = ea.radial(t_w_btjd, twin=True).mean(axis=1)

    G_SI = 6.67430e-11
    MSUN = 1.98847e30
    bench_rows = []
    q_grid = [0.20, 0.31, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00]
    for per_tag, P_d, ph_c, ph_w, sym_sign in [
        ("1P_26.67d", 26.67152436, ph_1p_c, ph_1p_w, False),
        ("2P_53.34d", 53.34304872, ph_2p_c, ph_2p_w, True),
    ]:
        for qv in q_grid:
            m1_s = float(np.interp(qv, sed_lr["q"], sed_lr["post_M1_mean_conservative"]))
            m2_s = qv * m1_s
            # Total orbital velocity amplitude (km/s) for edge-on (sin i = 1) circular orbit
            v_tot = ((2.0 * np.pi * G_SI * MSUN * (m1_s + m2_s) / (86400.0 * P_d)) ** (1.0 / 3.0)) / 1000.0
            K1 = v_tot * (qv / (1.0 + qv))
            K2 = v_tot * (1.0 / (1.0 + qv))
            # Flux ratio in Gaia RP (close to LAMOST red arm)
            g_rp = float(10.0 ** (-0.4 * (interp_mlr(np.log10(max(0.075, m2_s))) - interp_mlr(np.log10(m1_s))))) if m2_s >= 0.075 else 0.0
            c_t = 1.0 + 0.35 * np.clip((1.0 - qv) / 0.20, 0.0, 1.0)
            q_eff = min(1.0, c_t * g_rp)
            f2_e = q_eff / (1.0 + q_eff)
            f2_f = g_rp / (1.0 + g_rp)

            def eval_circ(ph, f2_use, cov_m, y_use, keep=None):
                # v1(t) = K1 * ph(t), v2(t) = -K2 * ph(t)
                vc_pos = ((1.0 - f2_use) * K1 - f2_use * K2) * ph
                if sym_sign:
                    # For 2P twin either star could be eclipsed at T0 -> equal mixture of +vc and -vc!
                    vm = np.vstack([vc_pos, -vc_pos])
                    if keep is not None:
                        lrs = eval_3ep_subset_t6(y_use, cov_m, vm, keep, nu=6.0)
                    else:
                        lrs = le.gls_rv_student_t_loglik_ratio_batch(y_use, cov_m, vm, nu=6.0)
                    return float(np.exp(logsumexp(lrs) - np.log(2.0)))
                else:
                    vm = vc_pos[None, :]
                    if keep is not None:
                        lrs = eval_3ep_subset_t6(y_use, cov_m, vm, keep, nu=6.0)
                    else:
                        lrs = le.gls_rv_student_t_loglik_ratio_batch(y_use, cov_m, vm, nu=6.0)
                    return float(np.exp(lrs[0]))

            # Differential broadening at circular phases (independent of RV sign!)
            sig2_sb2_c = (f2_f * (1.0 - f2_f)) * ((K1 + K2) * ph_c) ** 2
            lr_broad = float(np.exp(le.gls_broadening_loglik_ratio_batch(y_sig2_anch, cov_sig2_cons, sig2_sb2_c[None, :])[0]))
            lr_broad_noP1 = float(np.exp(eval_3ep_subset_gauss(y_sig2_anch, cov_sig2_cons, sig2_sb2_c[None, :], [1, 2, 3])[0]))

            K_cent_emp = (1.0 - f2_e) * K1 - f2_e * K2
            bench_rows.append({
                "period": per_tag, "q": qv, "m1_msun": m1_s, "m2_msun": m2_s,
                "K1_kms": K1, "K2_kms": K2, "K_cent_emp_kms": K_cent_emp,
                "max_sep_kms": float((K1 + K2) * np.max(np.abs(ph_c))),
                "max_sig2_sb2": float(sig2_sb2_c.max()),
                "lr_rv_emp_corr": eval_circ(ph_c, f2_e, cov_cons, y_anch),
                "lr_rv_emp_writ": eval_circ(ph_w, f2_e, cov_cons, y_anch),
                "lr_rv_emp_noP1": eval_circ(ph_c, f2_e, cov_cons, y_anch, keep=[1, 2, 3]),
                "lr_rv_flux_corr": eval_circ(ph_c, f2_f, cov_cons, y_anch),
                "lr_rv_dark_corr": eval_circ(ph_c, 0.0, cov_cons, y_anch),
                "lr_rv_dark_noP1": eval_circ(ph_c, 0.0, cov_cons, y_anch, keep=[1, 2, 3]),
                "lr_broad_corr": lr_broad,
                "lr_broad_noP1": lr_broad_noP1,
                "lr_joint_emp_corr": eval_circ(ph_c, f2_e, cov_cons, y_anch) * lr_broad,
            })
    df_bench = pd.DataFrame(bench_rows)
    df_bench.to_csv(RES_DIR / "circular_1p_2p_benchmarks.csv", index=False)
    print(df_bench[["period", "q", "K1_kms", "K_cent_emp_kms", "max_sep_kms", "lr_rv_emp_corr", "lr_rv_emp_noP1", "lr_rv_dark_corr", "lr_broad_corr", "lr_joint_emp_corr"]].round(3).to_string(index=False))

    # ------------------------------------------------------------------
    # 5. Control Power & Null Percentile Check for 26.67 d Conditional LRs
    # ------------------------------------------------------------------
    print("\n=== 6. EMPIRICAL CONTROL-QUAD NULL & INJECTION POWER FOR 26.67 d CONDITIONAL LRs ===")
    # Evaluate rv_cons_t6_emp and rv_dark_cons_t6 on 200 genuine-control null quads + 200 injected true 26.67d draws!
    p12_df = df_cp[df_cp["group"] == "P1P2_sp6"].dropna(subset=["dv_red"]).reset_index(drop=True)
    p34_df = df_cp[df_cp["group"] == "P3P4_sp2_dM"].dropna(subset=["dv_red"]).reset_index(drop=True)
    cross_df = df_cp[df_cp["group"] == "P2P3_cross"].dropna(subset=["dv_red"]).reset_index(drop=True)
    d12 = design["plate_rv_pair_diagnostics"]["d12_sp6_med"]
    d34 = design["plate_rv_pair_diagnostics"]["d34_sp2_dM_med"]
    d23 = design["plate_rv_pair_diagnostics"]["d23_consensus"]

    # Sample 4000 high-weight draws from primary & pdc to evaluate fast exact conditional LR across 200 control quads
    rng = np.random.default_rng(211904757)
    power_rows = []
    for red_name in ["primary", "pdc"]:
        lw = z[f"lw_{red_name}"].to_numpy(dtype=np.float64)
        ok = np.isfinite(lw)
        idx_ok = np.flatnonzero(ok)
        w = np.exp(lw[ok] - logsumexp(lw[ok]))
        sub_i = rng.choice(idx_ok, size=4000, replace=True, p=w)
        vc_sub = vc_emp_sc[sub_i]
        v1_sub = v1_sc[sub_i]
        obs_emp = float(df_red[df_red["reduction"] == red_name].iloc[0]["rv_cons_t6_emp_lr"])
        obs_dark = float(df_red[df_red["reduction"] == red_name].iloc[0]["rv_dark_cons_t6_lr"])

        null_emp, null_dark = [], []
        inj_emp, inj_dark = [], []
        for k in range(200):
            e12 = float(p12_df.iloc[rng.integers(0, len(p12_df))]["dv_red"]) - d12
            e34 = float(p34_df.iloc[rng.integers(0, len(p34_df))]["dv_red"]) - d34
            ecr = float(cross_df.iloc[rng.integers(0, len(cross_df))]["dv_red"]) - d23
            y_n = np.array([-0.5 * e12, 0.5 * e12, 0.5 * e12 + ecr, 0.5 * e12 + ecr + e34])
            y_n -= y_n.mean()
            null_emp.append(float(np.mean(np.exp(le.gls_rv_student_t_loglik_ratio_batch(y_n, cov_cons, vc_sub, nu=6.0)))))
            null_dark.append(float(np.mean(np.exp(le.gls_rv_student_t_loglik_ratio_batch(y_n, cov_cons, v1_sub, nu=6.0)))))

            # Inject a true posterior binary draw onto y_n!
            j_true = rng.integers(0, len(sub_i))
            y_ie = y_n + vc_sub[j_true]
            y_id = y_n + v1_sub[j_true]
            inj_emp.append(float(np.mean(np.exp(le.gls_rv_student_t_loglik_ratio_batch(y_ie, cov_cons, vc_sub, nu=6.0)))))
            inj_dark.append(float(np.mean(np.exp(le.gls_rv_student_t_loglik_ratio_batch(y_id, cov_cons, v1_sub, nu=6.0)))))

        for mode_label, obs_v, n_arr, i_arr in [
            ("luminous_emp_tio", obs_emp, np.array(null_emp), np.array(inj_emp)),
            ("dark_secondary_qL0", obs_dark, np.array(null_dark), np.array(inj_dark)),
        ]:
            power_rows.append({
                "reduction": red_name, "mode": mode_label,
                "obs_lr": obs_v,
                "null_med_lr": float(np.median(n_arr)),
                "null_mean_lr": float(np.mean(n_arr)),
                "obs_null_pct": float(100.0 * np.mean(n_arr <= obs_v)),
                "inj_med_lr": float(np.median(i_arr)),
                "inj_frac_gt1": float(np.mean(i_arr > 1.0)),
                "inj_frac_le_obs": float(np.mean(i_arr <= obs_v)),
            })
    df_pow = pd.DataFrame(power_rows)
    df_pow.to_csv(RES_DIR / "control_26d_power_calibration.csv", index=False)
    print(df_pow.round(4).to_string(index=False))

    # Save orthogonality check
    (RES_DIR / "step6_meta.json").write_text(json.dumps({
        "orthogonality_controls": ortho_info,
        "parquet_rows": int(len(out_parq)),
        "parquet_bytes": int(parq_path.stat().st_size),
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()
