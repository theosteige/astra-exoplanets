#!/usr/bin/env python3
"""Step 4b: Single-factor adversarial ablation sweep (~35 isolated perturbations) and
19 visit-group / 6 yearly-group leave-out stability audit for the 26.6715 d single-eclipse
library, evaluated on the validated eps=1e-3 high-weight union subset (154,028 draws,
<0.42% max error across all 17 reductions, <0.01% on primary, 0.1% on pdc).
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
from importlib import import_module

step4 = import_module("04_run_26d_paired_and_adversarial")

ROOT = re_mod.ROOT
RES_DIR = re_mod.RVSGRID_DIR / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)


def build_subset_mask(z: pd.DataFrame, eps: float = 1e-3) -> np.ndarray:
    lw_cols = [c for c in z.columns if c.startswith("lw_")]
    keep = np.zeros(len(z), dtype=bool)
    for c in lw_cols:
        x = z[c].to_numpy()
        ok = np.isfinite(x)
        idx = np.where(ok)[0]
        w = np.exp(x[ok] - x[ok].max()); w /= w.sum()
        order = np.argsort(-w)
        n_k = 1 + np.searchsorted(np.cumsum(w[order]), 1.0 - eps)
        keep[idx[order[:n_k]]] = True
    return keep


def eval_single_point_subset(
    z_sub: pd.DataFrame,
    v1_sub: np.ndarray,
    v2_sub: np.ndarray,
    ratio_sub: np.ndarray,
    wh: dict,
    grid: re_mod.PhoenixGrid,
    rel: re_mod.StellarRelations,
    g_grid: np.ndarray,
    mode: str,
    R_eff: float = 11500.0,
    vs1: float = 0.0,
    vs2: float = 0.0,
    feh_override: float | None = None,
    flatten: bool = True,
    caii_scale: float = 1.0,
    cool_scale: float = 1.0,
    infill1: float = 0.0,
    infill2: float = 0.0,
    alpha2_bounds: tuple[float, float] | None = None,
    ep_idx: np.ndarray | None = None,
    logg_shift: float = 0.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Fast single-(R,vsini) 10-knot linear-interpolated evaluator returning (lnLR_dyn, lnLR_vsT1)."""
    q_arr = z_sub["q"].to_numpy(dtype=np.float64)
    q_knots = step4.Q_KNOTS
    k_lo = np.clip(np.searchsorted(q_knots, q_arr, side="right") - 1, 0, len(q_knots) - 2)
    w_hi = np.clip((q_arr - q_knots[k_lo]) / (q_knots[k_lo + 1] - q_knots[k_lo]), 0.0, 1.0)
    w_lo = 1.0 - w_hi

    v1_use = v1_sub if ep_idx is None else np.ascontiguousarray(v1_sub[:, ep_idx])
    v2_use = v2_sub if ep_idx is None else np.ascontiguousarray(v2_sub[:, ep_idx])
    is_dark = float(np.max(ratio_sub)) <= 0.0
    log_ng = np.log(len(g_grid))

    bm = np.zeros(len(z_sub), dtype=np.float64)
    sm = np.zeros(len(z_sub), dtype=np.float64)
    tm = np.zeros(len(z_sub), dtype=np.float64)

    for k, qk in enumerate(q_knots):
        idx_k = np.where((k_lo == k) | (k_lo + 1 == k))[0]
        if len(idx_k) == 0:
            continue
        par = rel.scenario_component_params(float(qk), grid, mode=mode, feh_override=feh_override)
        lg1 = float(np.clip(par["logg1"] + logg_shift, 4.5, 5.5))
        lg2 = float(np.clip(par["logg2"] + logg_shift, 4.5, 5.5))
        lo_k = float(np.floor(min(v1_use[idx_k].min(), v2_use[idx_k].min()) + g_grid.min()) - 2.0)
        hi_k = float(np.ceil(max(v1_use[idx_k].max(), v2_use[idx_k].max()) + g_grid.max()) + 2.0)

        tw1, tf1, _ = grid.build_rvs_template(
            par["t1"], lg1, par["feh"], R_eff=R_eff, vsini_kms=vs1, flatten=flatten,
            caii_scale=caii_scale, cool_scale=cool_scale, caii_infill=infill1,
        )
        if is_dark:
            tw2, tf2 = None, None
        else:
            same = (abs(par["t1"] - par["t2"]) < 1e-6 and abs(lg1 - lg2) < 1e-6 and abs(vs1 - vs2) < 1e-6 and abs(infill1 - infill2) < 1e-6)
            if same:
                tw2, tf2 = None, None
            else:
                tw2, tf2, _ = grid.build_rvs_template(
                    par["t2"], lg2, par["feh"], R_eff=R_eff, vsini_kms=vs2, flatten=flatten,
                    caii_scale=caii_scale, cool_scale=cool_scale, caii_infill=infill2,
                )
        gr = re_mod.build_gram_unequal(wh, tw1, tf1, tw2, tf2, lo_k, hi_k, dv=1.0, ep_idx=ep_idx)
        if alpha2_bounds is None or is_dark:
            raw_b = re_mod.fast_profiles_unequal(
                v1_use[idx_k], v2_use[idx_k], ratio_sub[idx_k], g_grid,
                gr["b1"], gr["g11"], gr["b2"], gr["g22"], gr["G12"], gr["v_min"], 1.0,
            )
        else:
            raw_b = re_mod.fast_profiles_unequal_alpha2(
                v1_use[idx_k], v2_use[idx_k], ratio_sub[idx_k], g_grid,
                gr["b1"], gr["g11"], gr["b2"], gr["g22"], gr["G12"], gr["v_min"], 1.0,
                0.65, 1.35, alpha2_bounds[0], alpha2_bounds[1],
            )
        if is_dark:
            s0 = re_mod.stationary_composite_profile(np.zeros(1), g_grid, gr["b1"], gr["g11"], gr["b2"], gr["g22"], gr["G12"], gr["v_min"], 1.0)[0]
            st_k = np.full(len(idx_k), float(logsumexp(s0) - log_ng))
            t1_val = float(logsumexp(s0) - log_ng)
        else:
            r_sub = ratio_sub[idx_k]
            rg = np.linspace(float(r_sub.min()), float(r_sub.max()), 32)
            raw_st = re_mod.stationary_composite_profile(
                rg, g_grid, gr["b1"], gr["g11"], gr["b2"], gr["g22"], gr["G12"], gr["v_min"], 1.0, alpha2_bounds=alpha2_bounds
            )
            st_k = np.interp(r_sub, rg, logsumexp(raw_st, axis=1) - log_ng)
            s_t1 = re_mod.stationary_composite_profile(np.zeros(1), g_grid, gr["b1"], gr["g11"], gr["b2"], gr["g22"], gr["G12"], gr["v_min"], 1.0)[0]
            t1_val = float(logsumexp(s_t1) - log_ng)

        b_k = logsumexp(raw_b, axis=1) - log_ng
        wt_k = np.where(k_lo[idx_k] == k, w_lo[idx_k], w_hi[idx_k])
        bm[idx_k] += wt_k * b_k
        sm[idx_k] += wt_k * st_k
        tm[idx_k] += wt_k * t1_val
        del gr, raw_b
    return bm - sm, bm - tm


def main() -> None:
    t0 = time.monotonic()
    grid = re_mod.PhoenixGrid()
    rel = re_mod.StellarRelations()
    data = re_mod.kr.load_rvs_dataset(ROOT)
    refs = re_mod.load_alternating_refs()
    g_grid = np.arange(-92.0, -28.01, 0.99)

    z = re_mod.sb_phys.posterior()
    z["mass"], z["split"], z["g"], z["gb"] = re_mod.sb_phys.photometry(z)
    keep = build_subset_mask(z, eps=1e-3)
    z_sub = z.loc[keep].reset_index(drop=True)
    print(f"Validated subset (eps=1e-3): {len(z_sub)} / {len(z)} draws ({100*keep.mean():.1f}%)", flush=True)

    # Precompute velocities on subset
    v1_b, v2_b = re_mod.sb_phys.orbit_velocity(z_sub, data["t_bjd"], z_sub["mass"].to_numpy())
    v1_s, v2_s = re_mod.sb_phys.orbit_velocity(z_sub, data["t_bjd"], z_sub["split"].to_numpy())
    q_sub = z_sub["q"].to_numpy(dtype=np.float64)
    qL_tric = (z_sub["f"] / (1.0 - z_sub["f"])).to_numpy(dtype=np.float64)
    qL_base_phx = step4.precompute_per_draw_qL(q_sub, rel, grid, "paired_base", flux_mode="phoenix_rvs")
    qL_base_rp = step4.precompute_per_draw_qL(q_sub, rel, grid, "paired_base", flux_mode="emp_rp")
    qL_cool_phx = step4.precompute_per_draw_qL(q_sub, rel, grid, "paired_blend_mam", flux_mode="phoenix_rvs")
    qL_cool_rp = step4.precompute_per_draw_qL(q_sub, rel, grid, "paired_blend_mam", flux_mode="emp_rp")
    qL_cool_2x = np.minimum(1.0, 2.0 * qL_cool_phx)
    qL_zero = np.zeros_like(q_sub)

    wh_map = {
        ("nom", 1): re_mod.kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="nom", poly_deg=1),
        ("nom", 2): re_mod.kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="nom", poly_deg=2),
        ("nom", 3): re_mod.kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="nom", poly_deg=3),
        ("nom", 4): re_mod.kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="nom", poly_deg=4),
        ("hi_corr", 1): re_mod.kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="hi_corr", poly_deg=1),
        ("diag", 1): re_mod.kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="diag", poly_deg=1),
    }

    # Helper to summarize on full z using subset_mask=keep
    key_cases = ["primary", "pdc", "horne", "sff", "noise"]
    def summarize_sub(vec_sub: np.ndarray) -> dict:
        full_vec = np.zeros(len(z), dtype=np.float64)
        full_vec[keep] = vec_sub
        tab = re_mod.summarize_conditional_lr(z, full_vec, refs, cases=key_cases, subset_mask=keep).set_index("case")
        return {
            f"{c}_lr": float(tab.loc[c, "cond_lr"]) for c in key_cases
        } | {
            "primary_se": float(tab.loc["primary", "cond_se"]),
            "primary_ess": float(tab.loc["primary", "ess"]),
            "pdc_se": float(tab.loc["pdc", "cond_se"]),
            "pdc_ess": float(tab.loc["pdc", "ess"]),
        }

    # 1. Single-factor ablation table (each anchored at R=11500, vsini=0 unless varied)
    print("\n=== 1. Single-Factor Adversarial Ablation Sweep (R=11500 baseline) ===", flush=True)
    ablation_specs = [
        # (name, category, mass_kind, mode, qL_vec, cov, pdeg, R, vs1, vs2, feh_ov, flat, cs, ks, i1, i2, a2b, lg_sh)
        ("base_paired_phxRVS", "flux_and_teff", "base", "paired_base", qL_base_phx, "nom", 1, 11500, 0, 0, None, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        ("base_paired_empRP", "flux_and_teff", "base", "paired_base", qL_base_rp, "nom", 1, 11500, 0, 0, None, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        ("base_paired_tricF", "flux_and_teff", "base", "paired_base", qL_tric, "nom", 1, 11500, 0, 0, None, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        ("base_dark_qL0", "flux_and_teff", "base", "paired_base", qL_zero, "nom", 1, 11500, 0, 0, None, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        ("cool_paired_phxRVS_REF", "flux_and_teff", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 0, 0, None, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        ("cool_paired_empRP", "flux_and_teff", "split", "paired_blend_mam", qL_cool_rp, "nom", 1, 11500, 0, 0, None, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        ("cool_paired_tricF", "flux_and_teff", "split", "paired_blend_mam", qL_tric, "nom", 1, 11500, 0, 0, None, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        ("cool_paired_bright2x", "flux_and_teff", "split", "paired_blend_mam", qL_cool_2x, "nom", 1, 11500, 0, 0, None, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        ("cool_dark_qL0", "flux_and_teff", "split", "paired_blend_mam", qL_zero, "nom", 1, 11500, 0, 0, None, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        ("cool3200_phxRVS", "flux_and_teff", "split", "paired_cool3200", qL_cool_phx, "nom", 1, 11500, 0, 0, None, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        # Broadband continuum nuisance
        ("cool_poly2", "continuum", "split", "paired_blend_mam", qL_cool_phx, "nom", 2, 11500, 0, 0, None, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        ("cool_poly3", "continuum", "split", "paired_blend_mam", qL_cool_phx, "nom", 3, 11500, 0, 0, None, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        ("cool_poly4", "continuum", "split", "paired_blend_mam", qL_cool_phx, "nom", 4, 11500, 0, 0, None, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        ("cool_unflat_poly1", "continuum", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 0, 0, None, False, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        ("cool_unflat_poly3", "continuum", "split", "paired_blend_mam", qL_cool_phx, "nom", 3, 11500, 0, 0, None, False, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        # Covariance
        ("cool_cov_hicorr", "covariance", "split", "paired_blend_mam", qL_cool_phx, "hi_corr", 1, 11500, 0, 0, None, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        ("cool_cov_diag1455", "covariance", "split", "paired_blend_mam", qL_cool_phx, "diag", 1, 11500, 0, 0, None, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        # Resolution & rotation
        ("cool_R8500", "broadening", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 8500, 0, 0, None, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        ("cool_vsini10", "broadening", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 10, 10, None, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        ("cool_vsini20", "broadening", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 20, 20, None, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        ("cool_vsini25", "broadening", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 25, 25, None, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        ("cool_vsini30", "broadening", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 30, 30, None, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        ("cool_diffrot_0_25", "broadening", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 0, 25, None, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        ("cool_diffrot_10_30", "broadening", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 10, 30, None, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        # Mid-M Chromospheric Ca II Core Infill Activity
        ("cool_inf2_030", "activity", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 0, 0, None, True, 1.0, 1.0, 0.0, 0.3, None, 0.0),
        ("cool_inf2_060", "activity", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 0, 0, None, True, 1.0, 1.0, 0.0, 0.6, None, 0.0),
        ("cool_inf2_100", "activity", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 0, 0, None, True, 1.0, 1.0, 0.0, 1.0, None, 0.0),
        ("cool_infBoth_030", "activity", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 0, 0, None, True, 1.0, 1.0, 0.3, 0.3, None, 0.0),
        ("cool_infBoth_060", "activity", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 0, 0, None, True, 1.0, 1.0, 0.6, 0.6, None, 0.0),
        ("cool_infBoth_080", "activity", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 0, 0, None, True, 1.0, 1.0, 0.8, 0.8, None, 0.0),
        # Variable line ratios & independent alpha2
        ("cool_caii07_cool13", "line_ratio", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 0, 0, None, True, 0.7, 1.3, 0.0, 0.0, None, 0.0),
        ("cool_caii13_cool07", "line_ratio", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 0, 0, None, True, 1.3, 0.7, 0.0, 0.0, None, 0.0),
        ("cool_caii05_cool15", "line_ratio", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 0, 0, None, True, 0.5, 1.5, 0.0, 0.0, None, 0.0),
        ("cool_caii10_cool00_TiO_off", "line_ratio", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 0, 0, None, True, 1.0, 0.0, 0.0, 0.0, None, 0.0),
        ("cool_caii10_cool05_TiO_half", "line_ratio", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 0, 0, None, True, 1.0, 0.5, 0.0, 0.0, None, 0.0),
        ("cool_alpha2_030_170", "line_ratio", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 0, 0, None, True, 1.0, 1.0, 0.0, 0.0, (0.30, 1.70), 0.0),
        ("cool_alpha2_000_170", "line_ratio", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 0, 0, None, True, 1.0, 1.0, 0.0, 0.0, (0.00, 1.70), 0.0),
        # Metallicity & logg extremes
        ("cool_feh_m10", "atmosphere", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 0, 0, -1.0, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        ("cool_feh_m05", "atmosphere", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 0, 0, -0.5, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        ("cool_feh_000", "atmosphere", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 0, 0, 0.0, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        ("cool_feh_p05", "atmosphere", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 0, 0, +0.5, True, 1.0, 1.0, 0.0, 0.0, None, 0.0),
        ("cool_logg_minus05", "atmosphere", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 0, 0, None, True, 1.0, 1.0, 0.0, 0.0, None, -0.5),
        ("cool_logg_plus05", "atmosphere", "split", "paired_blend_mam", qL_cool_phx, "nom", 1, 11500, 0, 0, None, True, 1.0, 1.0, 0.0, 0.0, None, +0.5),
    ]

    abl_rows = []
    for idx, (nm, cat, mkind, mode, qlv, cov, pdeg, R_e, vs1, vs2, fov, flat, cs, ks, i1, i2, a2b, lgsh) in enumerate(ablation_specs, 1):
        v1u, v2u = (v1_b, v2_b) if mkind == "base" else (v1_s, v2_s)
        dyn_v, t1_v = eval_single_point_subset(
            z_sub, v1u, v2u, qlv, wh_map[(cov, pdeg)], grid, rel, g_grid, mode,
            R_eff=R_e, vs1=vs1, vs2=vs2, feh_override=fov, flatten=flat,
            caii_scale=cs, cool_scale=ks, infill1=i1, infill2=i2, alpha2_bounds=a2b, logg_shift=lgsh,
        )
        sd = summarize_sub(dyn_v)
        st = summarize_sub(t1_v)
        row = {
            "variant": nm, "category": cat,
            "primary_dyn_lr": sd["primary_lr"], "primary_dyn_se": sd["primary_se"], "primary_dyn_ess": sd["primary_ess"],
            "pdc_dyn_lr": sd["pdc_lr"], "pdc_dyn_se": sd["pdc_se"], "pdc_dyn_ess": sd["pdc_ess"],
            "horne_dyn_lr": sd["horne_lr"], "sff_dyn_lr": sd["sff_lr"], "noise_dyn_lr": sd["noise_lr"],
            "primary_vsT1_lr": st["primary_lr"], "pdc_vsT1_lr": st["pdc_lr"],
        }
        abl_rows.append(row)
        print(
            f"[{idx:02d}/{len(ablation_specs)}] {nm:24s} | prim_dyn={row['primary_dyn_lr']:.4f} "
            f"(vsT1={row['primary_vsT1_lr']:.4f}) | pdc_dyn={row['pdc_dyn_lr']:.4f} | horne={row['horne_dyn_lr']:.4f}",
            flush=True,
        )
    df_abl = pd.DataFrame(abl_rows)
    df_abl.to_csv(RES_DIR / "ablation_26d_single_factors.csv", index=False)

    # 2. Fast epoch-sliced 19 Visit-group & 6 Yearly-group Leave-Out for 26.67 d (pcool, R=11500, vsini=0)
    print("\n=== 2. 26.67 d Visit-Group (19) & Yearly-Group (6) Leave-Out (pcool) ===", flush=True)
    # Build the 10 q-knot Gram matrices ONCE and slice epochs for all 25 LOO drops!
    q_knots = step4.Q_KNOTS
    k_lo = np.clip(np.searchsorted(q_knots, q_sub, side="right") - 1, 0, len(q_knots) - 2)
    w_hi = np.clip((q_sub - q_knots[k_lo]) / (q_knots[k_lo + 1] - q_knots[k_lo]), 0.0, 1.0)
    w_lo = 1.0 - w_hi
    log_ng = np.log(len(g_grid))
    loo_specs = [("visit", int(gv), np.where(data["visit_group"] != gv)[0]) for gv in np.unique(data["visit_group"])] + \
                [("year", int(gv), np.where(data["year_group"] != gv)[0]) for gv in np.unique(data["year_group"])]
    bm_loo = np.zeros((len(loo_specs), len(z_sub)), dtype=np.float64)
    sm_loo = np.zeros((len(loo_specs), len(z_sub)), dtype=np.float64)
    for k, qk in enumerate(q_knots):
        idx_k = np.where((k_lo == k) | (k_lo + 1 == k))[0]
        par = rel.scenario_component_params(float(qk), grid, mode="paired_blend_mam")
        lo_k = float(np.floor(min(v1_s[idx_k].min(), v2_s[idx_k].min()) + g_grid.min()) - 2.0)
        hi_k = float(np.ceil(max(v1_s[idx_k].max(), v2_s[idx_k].max()) + g_grid.max()) + 2.0)
        tw1, tf1, _ = grid.build_rvs_template(par["t1"], par["logg1"], par["feh"], R_eff=11500.0)
        same = abs(par["t1"] - par["t2"]) < 1e-6 and abs(par["logg1"] - par["logg2"]) < 1e-6
        tw2, tf2 = (None, None) if same else grid.build_rvs_template(par["t2"], par["logg2"], par["feh"], R_eff=11500.0)[:2]
        gr = re_mod.build_gram_unequal(wh_map[("nom", 1)], tw1, tf1, tw2, tf2, lo_k, hi_k, dv=1.0)
        r_sub = qL_cool_phx[idx_k]
        rg = np.linspace(float(r_sub.min()), float(r_sub.max()), 24)
        wt_k = np.where(k_lo[idx_k] == k, w_lo[idx_k], w_hi[idx_k])
        for li, (_, _, ep_keep) in enumerate(loo_specs):
            b1k = np.ascontiguousarray(gr["b1"][ep_keep])
            g1k = np.ascontiguousarray(gr["g11"][ep_keep])
            b2k = b1k if same else np.ascontiguousarray(gr["b2"][ep_keep])
            g2k = g1k if same else np.ascontiguousarray(gr["g22"][ep_keep])
            G12k = np.ascontiguousarray(gr["G12"][ep_keep])
            v1k = np.ascontiguousarray(v1_s[idx_k][:, ep_keep])
            v2k = np.ascontiguousarray(v2_s[idx_k][:, ep_keep])
            rb = re_mod.fast_profiles_unequal(v1k, v2k, r_sub, g_grid, b1k, g1k, b2k, g2k, G12k, gr["v_min"], 1.0)
            rs = re_mod.stationary_composite_profile(rg, g_grid, b1k, g1k, b2k, g2k, G12k, gr["v_min"], 1.0)
            bm_loo[li, idx_k] += wt_k * (logsumexp(rb, axis=1) - log_ng)
            sm_loo[li, idx_k] += wt_k * np.interp(r_sub, rg, logsumexp(rs, axis=1) - log_ng)
        del gr

    loo_rows = []
    for li, (gtype, gval, ep_keep) in enumerate(loo_specs):
        sd = summarize_sub(bm_loo[li] - sm_loo[li])
        loo_rows.append({
            "group_type": gtype, "dropped_group": gval, "n_epochs_kept": int(len(ep_keep)),
            "primary_dyn_lr": sd["primary_lr"], "pdc_dyn_lr": sd["pdc_lr"], "horne_dyn_lr": sd["horne_lr"],
        })
    df_loo = pd.DataFrame(loo_rows)
    df_loo.to_csv(RES_DIR / "leaveout_26d_pcool.csv", index=False)
    for gtype in ("visit", "year"):
        sub = df_loo[df_loo["group_type"] == gtype]
        ip = int(sub["primary_dyn_lr"].idxmax())
        id_ = int(sub["pdc_dyn_lr"].idxmax())
        print(
            f"26.67d {gtype:5s} LOO | primary LR in [{sub['primary_dyn_lr'].min():.4f}, {sub['primary_dyn_lr'].max():.4f}] "
            f"(weakest drop={int(sub.loc[ip,'dropped_group'])}) | "
            f"pdc LR in [{sub['pdc_dyn_lr'].min():.4f}, {sub['pdc_dyn_lr'].max():.4f}] "
            f"(weakest drop={int(sub.loc[id_,'dropped_group'])})",
            flush=True,
        )

    # 3. Per-epoch spot/activity RV jitter stress test (reusing the 10 q-knot Gram matrices once!)
    print("\n=== 3. Per-Epoch Differential Starspot/Activity RV Jitter Test (pcool) ===", flush=True)
    rng = np.random.default_rng(211904757)
    sig_vals = (1.5, 2.5, 4.0)
    n_rep = 8
    dvs = [(sv, rng.normal(0.0, sv, size=(n_rep, 1, 24)), rng.normal(0.0, sv, size=(n_rep, 1, 24))) for sv in sig_vals]
    bm_jit = np.zeros((len(sig_vals), n_rep, len(z_sub)), dtype=np.float64)
    sm_jit = np.zeros(len(z_sub), dtype=np.float64)
    for k, qk in enumerate(q_knots):
        idx_k = np.where((k_lo == k) | (k_lo + 1 == k))[0]
        par = rel.scenario_component_params(float(qk), grid, mode="paired_blend_mam")
        lo_k = float(np.floor(min(v1_s[idx_k].min(), v2_s[idx_k].min()) + g_grid.min()) - 18.0)
        hi_k = float(np.ceil(max(v1_s[idx_k].max(), v2_s[idx_k].max()) + g_grid.max()) + 18.0)
        tw1, tf1, _ = grid.build_rvs_template(par["t1"], par["logg1"], par["feh"], R_eff=11500.0)
        same = abs(par["t1"] - par["t2"]) < 1e-6 and abs(par["logg1"] - par["logg2"]) < 1e-6
        tw2, tf2 = (None, None) if same else grid.build_rvs_template(par["t2"], par["logg2"], par["feh"], R_eff=11500.0)[:2]
        gr = re_mod.build_gram_unequal(wh_map[("nom", 1)], tw1, tf1, tw2, tf2, lo_k, hi_k, dv=1.0)
        r_sub = qL_cool_phx[idx_k]
        rg = np.linspace(float(r_sub.min()), float(r_sub.max()), 24)
        rs = re_mod.stationary_composite_profile(rg, g_grid, gr["b1"], gr["g11"], gr["b2"], gr["g22"], gr["G12"], gr["v_min"], 1.0)
        wt_k = np.where(k_lo[idx_k] == k, w_lo[idx_k], w_hi[idx_k])
        sm_jit[idx_k] += wt_k * np.interp(r_sub, rg, logsumexp(rs, axis=1) - log_ng)
        for si, (_, d1, d2) in enumerate(dvs):
            for rep in range(n_rep):
                rb = re_mod.fast_profiles_unequal(
                    v1_s[idx_k] + d1[rep], v2_s[idx_k] + d2[rep], r_sub, g_grid,
                    gr["b1"], gr["g11"], gr["b2"], gr["g22"], gr["G12"], gr["v_min"], 1.0,
                )
                bm_jit[si, rep, idx_k] += wt_k * (logsumexp(rb, axis=1) - log_ng)
        del gr

    jit_rows = []
    for si, (sig_v, _, _) in enumerate(dvs):
        lrs_p, lrs_d = [], []
        for rep in range(n_rep):
            sd = summarize_sub(bm_jit[si, rep] - sm_jit)
            lrs_p.append(sd["primary_lr"]); lrs_d.append(sd["pdc_lr"])
        jit_rows.append({
            "sigma_spot_rv_kms": sig_v, "n_reps": n_rep,
            "primary_lr_mean": float(np.mean(lrs_p)), "primary_lr_max": float(np.max(lrs_p)),
            "pdc_lr_mean": float(np.mean(lrs_d)), "pdc_lr_max": float(np.max(lrs_d)),
        })
        print(
            f"sigma_spot={sig_v:.1f} km/s: primary mean={np.mean(lrs_p):.4f} (max={np.max(lrs_p):.4f}) | "
            f"pdc mean={np.mean(lrs_d):.4f} (max={np.max(lrs_d):.4f})",
            flush=True,
        )
    pd.DataFrame(jit_rows).to_csv(RES_DIR / "jitter_26d_pcool.csv", index=False)

    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024)
    print(f"\nDone Step 4b in {(time.monotonic() - t0)/60:.2f} min, peak RSS={rss_mb:.1f} MB.", flush=True)


if __name__ == "__main__":
    main()
