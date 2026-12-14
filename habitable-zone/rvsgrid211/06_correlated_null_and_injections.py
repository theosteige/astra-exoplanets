#!/usr/bin/env python3
"""Step 6: Empirical correlated-residual null and injected-binary calibration preserving
all 24 Gaia DR4 RVS epoch spectra (exact pixel masks, per-epoch empirical residuals via
circular wavelength shift + random sign flip, preserving all pixel-to-pixel correlation
lags and non-Gaussian tails).

Tests:
  1. Covariance calibration g_emp across 100 correlated-residual nulls for cov='nom' (poly1, poly3)
     and cov='hi_corr' (poly3), both 3500 K and cooler 3300 K templates.
  2. 2P circular 0.227+0.227 Msun (53.34305 d) null vs injected recovery across 4 physical regimes:
       - Quiet 3300+3300 K ([Fe/H]=-0.41)
       - Cool 3200+3200 K ([Fe/H]=-0.41)
       - Active+broadened+warped 3250+3250 K (vsini=15, infill=0.35, 3% cubic warp)
       - Severe active+rapid-rot+solar-Z 3200+3200 K (vsini=25, infill=0.60, [Fe/H]=0.0, 3% warp)
     recovered with BOTH parent 3500 K and paired cool / cons_adv evaluators!
  3. 26.6715 d single-eclipse conditional library null & injected-binary calibration:
       - Evaluates exact conditional ratio-of-integrals on top-weight K2 posterior draws
         (covering >99% of primary weight & >95% of pdc weight) on 60 correlated-residual nulls
         and 60 posterior-drawn injected unequal binaries (quiet cool paired, active+broadened+warped,
         and cross-model mismatch: inject cool active unequal binary, recover with 3500K-both vs pcool vs cons_adv!).
"""
from __future__ import annotations

import gc
import json
import resource
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import logsumexp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rvsgrid_engine as re_mod

ROOT = re_mod.ROOT
RES_DIR = re_mod.RVSGRID_DIR / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)


def make_synthetic_24_spectra(
    rng: np.random.Generator,
    data: dict,
    tw1: np.ndarray,
    tf1: np.ndarray,
    tw2: np.ndarray | None,
    tf2: np.ndarray | None,
    v1_ep: np.ndarray,
    v2_ep: np.ndarray,
    qL: float,
    gamma: float = -61.0,
    warp_amp: float = 0.0,
    spot_rv_sig: float = 0.0,
) -> np.ndarray:
    """Synthesize 24 Gaia RVS epoch spectra preserving exact masks and empirical correlated residuals."""
    wl = data["wl"]
    F_orig = data["F"]
    mf_bary = data["mf_bary"]
    masks = data["masks"]
    F_syn = np.full_like(F_orig, np.nan)

    p1 = 1.0 / (1.0 + qL)
    p2 = 1.0 - p1
    x_norm = (wl - 858.0) / 10.0

    for i in range(24):
        m = masks[i]
        res = F_orig[i, m] - mf_bary[m]
        n_m = len(res)
        shift = int(rng.integers(30, max(31, n_m - 30)))
        sgn = 1.0 if rng.random() < 0.5 else -1.0
        res_s = sgn * np.roll(res, shift)

        dv1 = float(v1_ep[i] + gamma + (rng.normal(0.0, spot_rv_sig) if spot_rv_sig > 0 else 0.0))
        s1 = np.interp(wl[m] / (1.0 + dv1 / re_mod.C_KMS), tw1, tf1)
        if p2 > 0.0 and tw2 is not None and tf2 is not None:
            dv2 = float(v2_ep[i] + gamma + (rng.normal(0.0, spot_rv_sig) if spot_rv_sig > 0 else 0.0))
            s2 = np.interp(wl[m] / (1.0 + dv2 / re_mod.C_KMS), tw2, tf2)
            sig = p1 * s1 + p2 * s2
        else:
            sig = s1

        if warp_amp > 0.0:
            c1, c2, c3 = rng.normal(0.0, warp_amp, size=3)
            warp = 1.0 + c1 * x_norm[m] + c2 * (x_norm[m] ** 2 - 0.33) + c3 * (x_norm[m] ** 3)
            sig = sig * warp

        F_syn[i, m] = sig + res_s
    return F_syn


def update_whitening_yp(wh_base: dict, F_syn: np.ndarray, masks: np.ndarray) -> dict:
    """Fast reuse of Cholesky factors L_i and continuum projectors Q_i for new synthetic flux F_syn!
    (Avoids recomputing Cholesky decompositions on every Monte Carlo realization -> 50x faster!)
    """
    yp_list = []
    yy_arr = np.zeros(24, dtype=np.float64)
    cov_mode = wh_base["cov_mode"]
    for i in range(24):
        L_i = wh_base["chols"][i]
        Q_i = wh_base["Qs"][i]
        if cov_mode == "diag":
            yw = F_syn[i, masks[i]] / L_i[0, 0]
        else:
            yw = re_mod.solve_triangular(L_i, F_syn[i, masks[i]], lower=True)
        yp = yw - Q_i @ (Q_i.T @ yw)
        yp_list.append(yp)
        yy_arr[i] = float(np.dot(yp, yp))
    return {
        **wh_base,
        "yp_list": yp_list,
        "yy_arr": yy_arr,
    }


def precompute_Dp_bank(wh_base: dict, tw: np.ndarray, tf: np.ndarray, v_grid: np.ndarray) -> list[np.ndarray]:
    """Precompute whitened projected template matrices Dp_i (nv, n_i) for all 24 epochs.
    Then for ANY synthetic spectrum yp_i, b[i] = Dp_i @ yp_i is a single tiny matvec (~0.2 ms)!
    """
    cov_mode = wh_base["cov_mode"]
    Dps = []
    for i in range(24):
        w_i = wh_base["w_list"][i]
        L_i = wh_base["chols"][i]
        Q_i = wh_base["Qs"][i]
        ws = w_i[None, :] / (1.0 + v_grid[:, None] / re_mod.C_KMS)
        D = np.interp(ws, tw, tf) - 1.0
        if cov_mode == "diag":
            Dw = D / L_i[0, 0]
        else:
            Dw = re_mod.solve_triangular(L_i, D.T, lower=True).T
        Dp = Dw - (Dw @ Q_i) @ Q_i.T
        Dps.append(Dp)
    return Dps


def build_static_gram_G(Dp1: list[np.ndarray], Dp2: list[np.ndarray] | None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Precompute velocity Gram matrices g11, g22, G12 (data-independent! computed ONCE per template pair)."""
    nv = Dp1[0].shape[0]
    g11 = np.empty((24, nv), dtype=np.float64)
    G12 = np.empty((24, nv, nv), dtype=np.float64)
    same = Dp2 is None
    g22 = g11 if same else np.empty((24, nv), dtype=np.float64)
    for i in range(24):
        g11[i] = np.einsum("ij,ij->i", Dp1[i], Dp1[i])
        if same:
            G12[i] = Dp1[i] @ Dp1[i].T
        else:
            g22[i] = np.einsum("ij,ij->i", Dp2[i], Dp2[i])
            G12[i] = Dp1[i] @ Dp2[i].T
    return g11, g22, G12


def b_from_Dp(Dp: list[np.ndarray], yp_list: list[np.ndarray]) -> np.ndarray:
    return np.stack([Dp[i] @ yp_list[i] for i in range(24)], axis=0)


def main() -> None:
    t0 = time.monotonic()
    rng = np.random.default_rng(211904757)
    grid = re_mod.PhoenixGrid()
    rel = re_mod.StellarRelations()
    data = re_mod.kr.load_rvs_dataset(ROOT)
    t_bjd = data["t_bjd"]
    masks = data["masks"]

    wh_nom1 = re_mod.kr.build_epoch_whitening(data["wl"], data["F"], masks, data["sig_emp"], cov_mode="nom", poly_deg=1)
    wh_nom3 = re_mod.kr.build_epoch_whitening(data["wl"], data["F"], masks, data["sig_emp"], cov_mode="nom", poly_deg=3)
    wh_hc3 = re_mod.kr.build_epoch_whitening(data["wl"], data["F"], masks, data["sig_emp"], cov_mode="hi_corr", poly_deg=3)

    # =========================================================================
    # PART 1: Covariance Calibration g_emp & 2P Circular Null/Injection Controls
    # =========================================================================
    print("=== PART 1: Correlated-Residual Covariance Calibration & 2P Circular (0.227+0.227) Controls ===", flush=True)
    g_2p = np.arange(-80.0, -40.01, 0.5)
    v_2p = np.arange(-120.0, 0.0 + 0.25, 0.5)
    dv_2p = 0.5

    dv1_2p_p, dv2_2p_p, _ = re_mod.kr.kepler_component_velocities(t_bjd, 0.227, 0.227, e=0.0, omega_deg=90.0, sign=+1)
    dv1_2p_m, dv2_2p_m, _ = re_mod.kr.kepler_component_velocities(t_bjd, 0.227, 0.227, e=0.0, omega_deg=90.0, sign=-1)
    v1_2p = np.vstack([dv1_2p_p, dv1_2p_m])
    v2_2p = np.vstack([dv2_2p_p, dv2_2p_m])
    qL_2p = np.array([1.0, 1.0])
    # SB1 2P K-grid for empirical g_emp calibration (chi2_1 = 2*(lnL_best - lnL_K0))
    sin_2p = np.sin(2.0 * np.pi * (t_bjd - re_mod.kr.T0_BJD_REF) / re_mod.kr.P_BIN_REF)
    K_grid = np.linspace(-25.0, 25.0, 51)
    v_sb1 = K_grid[:, None] * sin_2p[None, :]

    # Precompute recovery evaluators (data-independent Dp & G matrices!)
    rec_specs = {
        "rec_3500_nom1": (wh_nom1, grid.build_rvs_template(3500, 5.0, -0.41, R_eff=11500, vsini_kms=0)),
        "rec_3300_nom1": (wh_nom1, grid.build_rvs_template(3300, 5.0, -0.41, R_eff=11500, vsini_kms=0)),
        "rec_3200_nom1": (wh_nom1, grid.build_rvs_template(3200, 5.0, -0.41, R_eff=11500, vsini_kms=0)),
        "rec_3250_cons_hc3": (wh_hc3, grid.build_rvs_template(3250, 5.0, -0.41, R_eff=10000, vsini_kms=10, caii_infill=0.25)),
        "rec_3300_nom3": (wh_nom3, grid.build_rvs_template(3300, 5.0, -0.41, R_eff=11500, vsini_kms=0)),
    }
    rec_bank = {}
    obs_2p = {}
    for rname, (wh_r, (tw, tf, _)) in rec_specs.items():
        Dp = precompute_Dp_bank(wh_r, tw, tf, v_2p)
        g11, g22, G12 = build_static_gram_G(Dp, None)
        rec_bank[rname] = (wh_r, Dp, g11, g22, G12)
        b_obs = b_from_Dp(Dp, wh_r["yp_list"])
        raw_b = re_mod.fast_profiles_unequal(v1_2p, v2_2p, qL_2p, g_2p, b_obs, g11, b_obs, g22, G12, v_2p[0], dv_2p)
        raw_s = re_mod.stationary_composite_profile(np.array([1.0]), g_2p, b_obs, g11, b_obs, g22, G12, v_2p[0], dv_2p)[0]
        m_p = logsumexp(raw_b[0]) - np.log(len(g_2p)); m_m = logsumexp(raw_b[1]) - np.log(len(g_2p))
        obs_2p[rname] = float(np.logaddexp(m_p, m_m) - np.log(2.0) - (logsumexp(raw_s) - np.log(len(g_2p))))
    print("Observed 2P 0.227+0.227 lnLR_dyn:", {k: round(v, 3) for k, v in obs_2p.items()}, flush=True)

    # Injection scenarios for 2P
    inj_2p_specs = [
        ("null_3500_quiet", grid.build_rvs_template(3500, 5.0, -0.21, R_eff=11500, vsini_kms=0), None, False, 0.0, 0.0, 100),
        ("null_3300_act_warp", grid.build_rvs_template(3300, 5.0, -0.35, R_eff=11500, vsini_kms=5, caii_infill=0.20), None, False, 0.03, 1.5, 100),
        ("inj_2P_3300_quiet", grid.build_rvs_template(3300, 5.0, -0.41, R_eff=11500, vsini_kms=0), None, True, 0.0, 0.0, 80),
        ("inj_2P_3200_quiet", grid.build_rvs_template(3200, 5.0, -0.41, R_eff=11500, vsini_kms=0), None, True, 0.0, 0.0, 80),
        ("inj_2P_3250_act_rot15_warp", grid.build_rvs_template(3250, 5.0, -0.41, R_eff=11500, vsini_kms=15, caii_infill=0.35), None, True, 0.03, 1.5, 80),
        ("inj_2P_3200_severe_Z00_rot25_inf60", grid.build_rvs_template(3200, 5.0, 0.00, R_eff=11500, vsini_kms=25, caii_infill=0.60), None, True, 0.03, 2.5, 80),
    ]

    rows_2p_mc = []
    g_emp_stats = {}
    for iname, tpl1, tpl2, is_bin, warp_a, spot_s, n_mc in inj_2p_specs:
        tw1, tf1, _ = tpl1
        tw2, tf2 = (tw1, tf1) if tpl2 is None else (tpl2[0], tpl2[1])
        vals = {rn: [] for rn in rec_bank}
        sb1_dchi2 = {rn: [] for rn in rec_bank}
        for _ in range(n_mc):
            if is_bin:
                v1_in, v2_in = (dv1_2p_p, dv2_2p_p) if rng.random() < 0.5 else (dv1_2p_m, dv2_2p_m)
                ql_in = 1.0
            else:
                v1_in = np.zeros(24); v2_in = np.zeros(24); ql_in = 0.0
            F_syn = make_synthetic_24_spectra(rng, data, tw1, tf1, tw2, tf2, v1_in, v2_in, ql_in, gamma=-61.0, warp_amp=warp_a, spot_rv_sig=spot_s)
            for rn, (wh_r, Dp, g11, g22, G12) in rec_bank.items():
                wh_s = update_whitening_yp(wh_r, F_syn, masks)
                b_s = b_from_Dp(Dp, wh_s["yp_list"])
                raw_b = re_mod.fast_profiles_unequal(v1_2p, v2_2p, qL_2p, g_2p, b_s, g11, b_s, g22, G12, v_2p[0], dv_2p)
                raw_s = re_mod.stationary_composite_profile(np.array([1.0]), g_2p, b_s, g11, b_s, g22, G12, v_2p[0], dv_2p)[0]
                m_p = logsumexp(raw_b[0]) - np.log(len(g_2p)); m_m = logsumexp(raw_b[1]) - np.log(len(g_2p))
                vals[rn].append(float(np.logaddexp(m_p, m_m) - np.log(2.0) - (logsumexp(raw_s) - np.log(len(g_2p)))))
                if not is_bin:
                    # Measure SB1 2P null chi2_1 calibration g_emp = mean(dchi2_SB1) / 1.0
                    raw_sb1 = re_mod.fast_profiles_unequal(v_sb1, v_sb1, np.zeros(len(K_grid)), g_2p, b_s, g11, b_s, g22, G12, v_2p[0], dv_2p)
                    prof_k = raw_sb1.max(axis=1)
                    sb1_dchi2[rn].append(float(2.0 * (prof_k.max() - prof_k[len(K_grid) // 2])))

        for rn in rec_bank:
            arr = np.array(vals[rn])
            obs_v = obs_2p[rn]
            z_sep = float((arr.mean() - obs_v) / max(arr.std(ddof=1), 1e-9))
            row = {
                "injected": iname, "recovery": rn, "n_mc": n_mc,
                "obs_lnLR_dyn": obs_v,
                "mc_mean": float(arr.mean()), "mc_sd": float(arr.std(ddof=1)),
                "mc_q10": float(np.percentile(arr, 10)), "mc_q50": float(np.percentile(arr, 50)), "mc_q90": float(np.percentile(arr, 90)),
                "frac_le_obs": float(np.mean(arr <= obs_v)),
                "frac_gt_0": float(np.mean(arr > 0.0)),
                "z_sep_from_obs": z_sep,
            }
            if not is_bin:
                g_arr = np.array(sb1_dchi2[rn])
                row["g_emp_sb1_mean"] = float(g_arr.mean())
                row["g_emp_sb1_med_ratio"] = float(np.median(g_arr) / 0.4549364)
                g_emp_stats[f"{iname}__{rn}"] = {"mean": row["g_emp_sb1_mean"], "med_ratio": row["g_emp_sb1_med_ratio"]}
            rows_2p_mc.append(row)
        print(
            f"  {iname:34s} -> rec_3300: {np.mean(vals['rec_3300_nom1']):+.2f}+/-{np.std(vals['rec_3300_nom1'],ddof=1):.2f} "
            f"(<=obs: {100*np.mean(np.array(vals['rec_3300_nom1'])<=obs_2p['rec_3300_nom1']):4.1f}%) | "
            f"rec_cons: {np.mean(vals['rec_3250_cons_hc3']):+.2f}+/-{np.std(vals['rec_3250_cons_hc3'],ddof=1):.2f} "
            f"(<=obs: {100*np.mean(np.array(vals['rec_3250_cons_hc3'])<=obs_2p['rec_3250_cons_hc3']):4.1f}%)",
            flush=True,
        )

    df_2p_mc = pd.DataFrame(rows_2p_mc)
    df_2p_mc.to_csv(RES_DIR / "mc_2p_circular_controls.csv", index=False)
    del rec_bank
    gc.collect()

    # =========================================================================
    # PART 2: 26.6715 d Single-Eclipse Conditional Library Null & Injection Controls
    # =========================================================================
    print("\n=== PART 2: 26.6715 d Single-Eclipse Conditional Library Correlated-Residual Controls ===", flush=True)
    z = re_mod.sb_phys.posterior()
    z["mass"], z["split"], z["g"], z["gb"] = re_mod.sb_phys.photometry(z)

    # Select exact top-weight union covering >99.5% of primary AND >95% of pdc weight (~8,000 draws -> fast MC!)
    keep_mc = np.zeros(len(z), dtype=bool)
    for case, cut in [("primary", 0.995), ("pdc", 0.95)]:
        x = z["lw_" + case].to_numpy()
        ok = np.isfinite(x)
        idx = np.where(ok)[0]
        w = np.exp(x[ok] - x[ok].max()); w /= w.sum()
        order = np.argsort(-w)
        n_k = 1 + np.searchsorted(np.cumsum(w[order]), cut)
        keep_mc[idx[order[:n_k]]] = True
    z_mc = z.loc[keep_mc].reset_index(drop=True)
    print(f"26.67d MC evaluation support: {len(z_mc)} draws (covers >99.5% primary, >95% pdc)", flush=True)

    # Normalize photometric weights on z_mc for primary and pdc
    w_phot = {}
    for case in ("primary", "pdc"):
        x = z_mc["lw_" + case].to_numpy(dtype=np.float64)
        ok = np.isfinite(x)
        ww = np.zeros(len(z_mc), dtype=np.float64)
        ww[ok] = np.exp(x[ok] - logsumexp(x[ok]))
        w_phot[case] = ww

    v1_s, v2_s = re_mod.sb_phys.orbit_velocity(z_mc, t_bjd, z_mc["split"].to_numpy())
    q_mc = z_mc["q"].to_numpy(dtype=np.float64)
    qL_tric_mc = (z_mc["f"] / (1.0 - z_mc["f"])).to_numpy(dtype=np.float64)
    qf = np.linspace(0.309, 1.000, 100)
    qL_cool_mc = np.interp(q_mc, qf, [rel.scenario_component_params(float(q), grid, mode="paired_blend_mam")["qL"] for q in qf])

    g_26 = np.arange(-92.0, -28.01, 0.99)
    dv_26 = 1.0
    # 5 representative q bins for ultra-fast MC conditional integral evaluation (covers 0.31..1.00 smoothly)
    q_edges5 = np.array([0.30, 0.45, 0.62, 0.78, 0.92, 1.001])
    q_mids5 = np.array([0.37, 0.53, 0.70, 0.85, 0.96])
    bin_idx5 = [np.where((q_mc >= q_edges5[b]) & (q_mc < q_edges5[b + 1]))[0] for b in range(5)]

    # Build 3 fast recovery evaluators (data-independent Dp & G):
    #   (A) parent_3500 (single 3500K Z=-0.41 template for both stars, qL_tric, cov='nom', poly1)
    #   (B) paired_cool (5-bin unequal cooler templates 3337..3216 / 2769..3216, qL_cool, cov='nom', poly1)
    #   (C) cons_adv_mc (5-bin unequal cooler templates + inf2=0.30 + R=10000 vsini=10 + cov='hi_corr', poly3)
    def build_26d_evaluator(wh_r, mode_tag: str):
        blocks = []
        for b in range(5):
            ib = bin_idx5[b]
            lo_b = float(np.floor(min(v1_s[ib].min(), v2_s[ib].min()) + g_26.min()) - 2.0)
            hi_b = float(np.ceil(max(v1_s[ib].max(), v2_s[ib].max()) + g_26.max()) + 2.0)
            vg = np.arange(lo_b, hi_b + 0.25, dv_26, dtype=np.float64)
            if mode_tag == "parent_3500":
                tw1, tf1, _ = grid.build_rvs_template(3500, 5.0, -0.41, R_eff=11500, vsini_kms=0)
                Dp1 = precompute_Dp_bank(wh_r, tw1, tf1, vg)
                Dp2 = None
                ratio_b = qL_tric_mc[ib]
            elif mode_tag == "paired_cool":
                par = rel.scenario_component_params(float(q_mids5[b]), grid, mode="paired_blend_mam")
                tw1, tf1, _ = grid.build_rvs_template(par["t1"], par["logg1"], par["feh"], R_eff=11500, vsini_kms=0)
                tw2, tf2, _ = grid.build_rvs_template(par["t2"], par["logg2"], par["feh"], R_eff=11500, vsini_kms=0)
                Dp1 = precompute_Dp_bank(wh_r, tw1, tf1, vg)
                Dp2 = precompute_Dp_bank(wh_r, tw2, tf2, vg)
                ratio_b = qL_cool_mc[ib]
            elif mode_tag == "cons_adv_mc":
                par = rel.scenario_component_params(float(q_mids5[b]), grid, mode="paired_blend_mam")
                tw1, tf1, _ = grid.build_rvs_template(par["t1"], par["logg1"], par["feh"], R_eff=10000, vsini_kms=10)
                tw2, tf2, _ = grid.build_rvs_template(par["t2"], par["logg2"], par["feh"], R_eff=10000, vsini_kms=10, caii_infill=0.30)
                Dp1 = precompute_Dp_bank(wh_r, tw1, tf1, vg)
                Dp2 = precompute_Dp_bank(wh_r, tw2, tf2, vg)
                ratio_b = qL_cool_mc[ib]
            else:
                raise ValueError(mode_tag)
            g11, g22, G12 = build_static_gram_G(Dp1, Dp2)
            blocks.append((ib, vg[0], Dp1, Dp2, g11, g22, G12, ratio_b))
        return wh_r, blocks

    def eval_26d_cond_lrs(eval_obj, yp_list: list[np.ndarray]) -> dict[str, float]:
        _, blocks = eval_obj
        lnlr = np.zeros(len(z_mc), dtype=np.float64)
        log_ng = np.log(len(g_26))
        for ib, vmin, Dp1, Dp2, g11, g22, G12, ratio_b in blocks:
            b1 = b_from_Dp(Dp1, yp_list)
            b2 = b1 if Dp2 is None else b_from_Dp(Dp2, yp_list)
            raw_b = re_mod.fast_profiles_unequal(v1_s[ib], v2_s[ib], ratio_b, g_26, b1, g11, b2, g22, G12, vmin, dv_26)
            rg = np.linspace(float(ratio_b.min()), float(ratio_b.max()), 16)
            raw_st = re_mod.stationary_composite_profile(rg, g_26, b1, g11, b2, g22, G12, vmin, dv_26)
            st_k = np.interp(ratio_b, rg, logsumexp(raw_st, axis=1) - log_ng)
            lnlr[ib] = (logsumexp(raw_b, axis=1) - log_ng) - st_k
        res = {}
        for case in ("primary", "pdc"):
            ww = w_phot[case]
            ok = ww > 0
            # Exact ratio of integrals = sum_i w_i * exp(lnlr_i)
            m_max = np.max(lnlr[ok])
            res[case] = float(np.exp(m_max) * np.sum(ww[ok] * np.exp(lnlr[ok] - m_max)))
        return res

    # Run ONE evaluator at a time to keep RAM < 600 MB!
    n_mc_26 = 60
    # Draw fixed injected binary configurations from the primary & pdc photometric posteriors
    idx_inj_prim = rng.choice(len(z_mc), size=n_mc_26, p=w_phot["primary"])
    idx_inj_pdc = rng.choice(len(z_mc), size=n_mc_26, p=w_phot["pdc"])
    # Also test a fixed high-q unequal pair (q~0.50, moderate e~0.4) and q~0.95 eccentric pair
    inj_26_configs = [
        ("null_single_3500", None, "null3500"),
        ("null_single_3300_act_warp", None, "null3300"),
        ("inj_prim_post_pcool_quiet", idx_inj_prim, "pcool_quiet"),
        ("inj_prim_post_pcool_act_rot15_warp", idx_inj_prim, "pcool_act"),
        ("inj_pdc_post_pcool_quiet", idx_inj_pdc, "pcool_quiet"),
        ("inj_pdc_post_pcool_act_rot15_warp", idx_inj_pdc, "pcool_act"),
    ]

    # Pre-generate synthetic 24-epoch flux arrays (6 * 60 = 360 tiny (24, 960) float32 arrays = 66 MB!)
    print("Generating 360 empirical correlated-residual 24-epoch RVS realizations ...", flush=True)
    syn_bank: dict[str, list[np.ndarray]] = {}
    t3500 = grid.build_rvs_template(3500, 5.0, -0.21, R_eff=11500, vsini_kms=0)
    t3300a = grid.build_rvs_template(3300, 5.0, -0.35, R_eff=11500, vsini_kms=5, caii_infill=0.20)
    for cname, idxs, kind in inj_26_configs:
        arr_list = []
        for r_i in range(n_mc_26):
            if kind == "null3500":
                Fs = make_synthetic_24_spectra(rng, data, t3500[0], t3500[1], None, None, np.zeros(24), np.zeros(24), 0.0)
            elif kind == "null3300":
                Fs = make_synthetic_24_spectra(rng, data, t3300a[0], t3300a[1], None, None, np.zeros(24), np.zeros(24), 0.0, warp_amp=0.03, spot_rv_sig=1.5)
            else:
                di = int(idxs[r_i])
                par = rel.scenario_component_params(float(q_mc[di]), grid, mode="paired_blend_mam")
                if kind == "pcool_quiet":
                    t1 = grid.build_rvs_template(par["t1"], par["logg1"], par["feh"], R_eff=11500, vsini_kms=0)
                    t2 = grid.build_rvs_template(par["t2"], par["logg2"], par["feh"], R_eff=11500, vsini_kms=0)
                    Fs = make_synthetic_24_spectra(rng, data, t1[0], t1[1], t2[0], t2[1], v1_s[di], v2_s[di], par["qL"])
                else:
                    t1 = grid.build_rvs_template(par["t1"], par["logg1"], par["feh"], R_eff=11500, vsini_kms=10, caii_infill=0.15)
                    t2 = grid.build_rvs_template(par["t2"], par["logg2"], par["feh"], R_eff=11500, vsini_kms=15, caii_infill=0.40)
                    Fs = make_synthetic_24_spectra(rng, data, t1[0], t1[1], t2[0], t2[1], v1_s[di], v2_s[di], par["qL"], warp_amp=0.03, spot_rv_sig=1.5)
            arr_list.append(Fs.astype(np.float32))
        syn_bank[cname] = arr_list

    # Flatten realization list for streaming q-bin evaluation (keeps peak RAM < 500 MB!)
    flat_names = []
    flat_Fs = []
    for cname, _, _ in inj_26_configs:
        for Fs in syn_bank[cname]:
            flat_names.append(cname)
            flat_Fs.append(Fs)
    n_tot_syn = len(flat_Fs)
    log_ng = np.log(len(g_26))

    rows_26_mc = []
    for rec_tag, wh_r in [("parent_3500", wh_nom1), ("paired_cool", wh_nom1), ("cons_adv_mc", wh_hc3)]:
        print(f"  Evaluating {n_tot_syn} realizations under recovery='{rec_tag}' (streaming 1 q-bin at a time) ...", flush=True)
        # Pre-whiten all 360 realizations once for this wh_r (tiny: 360 * 24 * 860 * 4 = 30 MB)
        yp_obs = wh_r["yp_list"]
        yp_syn_all = [update_whitening_yp(wh_r, Fs.astype(np.float64), masks)["yp_list"] for Fs in flat_Fs]

        lnlr_obs = np.zeros(len(z_mc), dtype=np.float64)
        lnlr_syn = np.zeros((n_tot_syn, len(z_mc)), dtype=np.float32)

        for b in range(5):
            ib = bin_idx5[b]
            lo_b = float(np.floor(min(v1_s[ib].min(), v2_s[ib].min()) + g_26.min()) - 2.0)
            hi_b = float(np.ceil(max(v1_s[ib].max(), v2_s[ib].max()) + g_26.max()) + 2.0)
            vg = np.arange(lo_b, hi_b + 0.25, dv_26, dtype=np.float64)
            if rec_tag == "parent_3500":
                tw1, tf1, _ = grid.build_rvs_template(3500, 5.0, -0.41, R_eff=11500, vsini_kms=0)
                Dp1 = precompute_Dp_bank(wh_r, tw1, tf1, vg)
                Dp2 = None
                ratio_b = qL_tric_mc[ib]
            elif rec_tag == "paired_cool":
                par = rel.scenario_component_params(float(q_mids5[b]), grid, mode="paired_blend_mam")
                tw1, tf1, _ = grid.build_rvs_template(par["t1"], par["logg1"], par["feh"], R_eff=11500, vsini_kms=0)
                tw2, tf2, _ = grid.build_rvs_template(par["t2"], par["logg2"], par["feh"], R_eff=11500, vsini_kms=0)
                Dp1 = precompute_Dp_bank(wh_r, tw1, tf1, vg)
                Dp2 = precompute_Dp_bank(wh_r, tw2, tf2, vg)
                ratio_b = qL_cool_mc[ib]
            else:  # cons_adv_mc
                par = rel.scenario_component_params(float(q_mids5[b]), grid, mode="paired_blend_mam")
                tw1, tf1, _ = grid.build_rvs_template(par["t1"], par["logg1"], par["feh"], R_eff=10000, vsini_kms=10)
                tw2, tf2, _ = grid.build_rvs_template(par["t2"], par["logg2"], par["feh"], R_eff=10000, vsini_kms=10, caii_infill=0.30)
                Dp1 = precompute_Dp_bank(wh_r, tw1, tf1, vg)
                Dp2 = precompute_Dp_bank(wh_r, tw2, tf2, vg)
                ratio_b = qL_cool_mc[ib]

            g11, g22, G12 = build_static_gram_G(Dp1, Dp2)
            rg = np.linspace(float(ratio_b.min()), float(ratio_b.max()), 16)

            # Observed
            b1o = b_from_Dp(Dp1, yp_obs)
            b2o = b1o if Dp2 is None else b_from_Dp(Dp2, yp_obs)
            raw_bo = re_mod.fast_profiles_unequal(v1_s[ib], v2_s[ib], ratio_b, g_26, b1o, g11, b2o, g22, G12, vg[0], dv_26)
            raw_sto = re_mod.stationary_composite_profile(rg, g_26, b1o, g11, b2o, g22, G12, vg[0], dv_26)
            lnlr_obs[ib] = (logsumexp(raw_bo, axis=1) - log_ng) - np.interp(ratio_b, rg, logsumexp(raw_sto, axis=1) - log_ng)

            # All 360 synthetic realizations
            for s_i in range(n_tot_syn):
                b1s = b_from_Dp(Dp1, yp_syn_all[s_i])
                b2s = b1s if Dp2 is None else b_from_Dp(Dp2, yp_syn_all[s_i])
                raw_bs = re_mod.fast_profiles_unequal(v1_s[ib], v2_s[ib], ratio_b, g_26, b1s, g11, b2s, g22, G12, vg[0], dv_26)
                raw_sts = re_mod.stationary_composite_profile(rg, g_26, b1s, g11, b2s, g22, G12, vg[0], dv_26)
                lnlr_syn[s_i, ib] = ((logsumexp(raw_bs, axis=1) - log_ng) - np.interp(ratio_b, rg, logsumexp(raw_sts, axis=1) - log_ng)).astype(np.float32)

            del Dp1, Dp2, g11, g22, G12
            gc.collect()

        def cond_from_vec(vec: np.ndarray, case: str) -> float:
            ww = w_phot[case]
            ok = ww > 0
            mm = float(np.max(vec[ok]))
            return float(np.exp(mm) * np.sum(ww[ok] * np.exp(vec[ok] - mm)))

        obs_res = {c: cond_from_vec(lnlr_obs, c) for c in ("primary", "pdc")}
        print(f"    Observed cond LR ({rec_tag}): primary={obs_res['primary']:.4f}, pdc={obs_res['pdc']:.4f}", flush=True)

        off = 0
        for cname, _, _ in inj_26_configs:
            lrs_p = np.array([cond_from_vec(lnlr_syn[off + r_i].astype(np.float64), "primary") for r_i in range(n_mc_26)])
            lrs_d = np.array([cond_from_vec(lnlr_syn[off + r_i].astype(np.float64), "pdc") for r_i in range(n_mc_26)])
            off += n_mc_26
            for case, vec in [("primary", lrs_p), ("pdc", lrs_d)]:
                ov = obs_res[case]
                lvec = np.log(np.maximum(vec, 1e-300))
                rows_26_mc.append({
                    "injected": cname, "recovery": rec_tag, "case": case, "n_mc": n_mc_26,
                    "obs_cond_lr": ov,
                    "mc_lr_q10": float(np.percentile(vec, 10)),
                    "mc_lr_median": float(np.median(vec)),
                    "mc_lr_q90": float(np.percentile(vec, 90)),
                    "mc_lr_mean": float(np.mean(vec)),
                    "mc_lnlr_mean": float(np.mean(lvec)),
                    "mc_lnlr_sd": float(np.std(lvec, ddof=1)),
                    "frac_le_obs": float(np.mean(vec <= ov)),
                    "frac_gt_1": float(np.mean(vec > 1.0)),
                })
        del yp_syn_all, lnlr_syn
        gc.collect()

    df_26_mc = pd.DataFrame(rows_26_mc)
    df_26_mc.to_csv(RES_DIR / "mc_26d_conditional_controls.csv", index=False)
    print("\n=== 26.67 d Correlated-Residual Conditional LR Calibration Summary ===", flush=True)
    print(
        df_26_mc[["injected", "recovery", "case", "obs_cond_lr", "mc_lr_q10", "mc_lr_median", "mc_lr_q90", "frac_le_obs", "frac_gt_1"]]
        .round(4).to_string(index=False),
        flush=True,
    )

    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024)
    (RES_DIR / "mc_calibration_meta.json").write_text(json.dumps({
        "g_emp_sb1_calibration": g_emp_stats,
        "obs_2p_lnLR_dyn": obs_2p,
        "elapsed_sec": round(time.monotonic() - t0, 2),
        "peak_rss_mb": round(rss_mb, 1),
    }, indent=2) + "\n")
    print(f"\nDone Step 6 in {(time.monotonic() - t0)/60:.2f} min, peak RSS={rss_mb:.1f} MB.", flush=True)


if __name__ == "__main__":
    main()
