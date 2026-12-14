#!/usr/bin/env python3
"""Step 2: Physical audit of PHOENIX-ACES M-dwarf RVS templates (2600-3600 K),
RVS-band flux ratios vs TRICERATOPS/Mamajek, and static single-star vs composite
spectral fits on the 24 Gaia DR4 RVS epoch spectra of EPIC 211904757.

This explicitly isolates static spectral shape preference (which overlaps static SED/LAMOST)
from time-varying dynamical orbital information.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import logsumexp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rvsgrid_engine as re_mod

ROOT = re_mod.ROOT
OUT_DIR = re_mod.RVSGRID_DIR
RES_DIR = OUT_DIR / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)


def measure_template_features(wg: np.ndarray, fc: np.ndarray) -> dict:
    """Measure Ca II triplet depth/EW and non-Ca II cool-line RMS on 847.2-868.8 nm."""
    m_fit = (wg >= re_mod.WL_MIN_FIT) & (wg <= re_mod.WL_MAX_FIT)
    is_caii = np.zeros_like(wg, dtype=bool)
    depths = []
    ews_nm = []
    for lam0 in re_mod.CAII_VAC_NM:
        win = np.abs(wg - lam0) <= 0.6
        core = np.abs(wg - lam0) <= 0.06
        is_caii |= win
        depths.append(float(1.0 - np.min(fc[core])))
        # Equivalent width in nm (trapezoid of 1 - fc over +/- 0.6 nm)
        ews_nm.append(float(np.trapezoid(1.0 - fc[win], wg[win])))
    non_caii = m_fit & (~is_caii)
    return {
        "caii_mean_depth": float(np.mean(depths)),
        "caii_ew_total_nm": float(np.sum(ews_nm)),
        "non_caii_rms": float(np.std(fc[non_caii] - 1.0)),
        "full_rms": float(np.std(fc[m_fit] - 1.0)),
    }


def main() -> None:
    grid = re_mod.PhoenixGrid()
    rel = re_mod.StellarRelations()
    data = re_mod.kr.load_rvs_dataset(ROOT)
    wh_p1 = re_mod.kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="nom", poly_deg=1)
    wh_p2 = re_mod.kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="nom", poly_deg=2)
    wh_p3 = re_mod.kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="nom", poly_deg=3)
    g_grid = np.arange(-92.0, -28.01, 0.99)

    # 1. Single-star static fit across the entire downloaded PHOENIX grid
    print("=== 1. Static single-star Gaia RVS fits across PHOENIX-ACES grid ===", flush=True)
    ref_tw, ref_tf, _ = grid.build_rvs_template(3500.0, 5.0, -0.21, R_eff=11500.0, vsini_kms=0.0, flatten=True)
    ref_hd1, _ = re_mod.eval_single_star_profile(wh_p1, ref_tw, ref_tf, g_grid)
    ref_hd2, _ = re_mod.eval_single_star_profile(wh_p2, ref_tw, ref_tf, g_grid)
    ref_hd3, _ = re_mod.eval_single_star_profile(wh_p3, ref_tw, ref_tf, g_grid)
    ref_marg1 = float(logsumexp(ref_hd1) - np.log(len(g_grid)))
    ref_marg2 = float(logsumexp(ref_hd2) - np.log(len(g_grid)))
    ref_marg3 = float(logsumexp(ref_hd3) - np.log(len(g_grid)))

    single_rows = []
    for _, crow in grid.catalog.iterrows():
        teff = float(crow["teff"])
        logg = float(crow["logg"])
        feh = float(crow["feh"])
        for flatten in (True, False):
            tw, tf, fl_rvs = grid.build_rvs_template(teff, logg, feh, R_eff=11500.0, vsini_kms=0.0, flatten=flatten)
            feats = measure_template_features(tw, tf)
            hd1, a1 = re_mod.eval_single_star_profile(wh_p1, tw, tf, g_grid)
            hd2, _ = re_mod.eval_single_star_profile(wh_p2, tw, tf, g_grid)
            hd3, _ = re_mod.eval_single_star_profile(wh_p3, tw, tf, g_grid)
            jmax = int(np.argmax(hd1))
            single_rows.append({
                "key": crow["key"],
                "teff": teff,
                "logg": logg,
                "feh": feh,
                "flatten": flatten,
                "mean_flux_rvs": fl_rvs,
                "slope_per_10nm": float(crow["slope_per_10nm"]),
                **feats,
                "gamma_best": float(g_grid[jmax]),
                "alpha_best": float(a1[jmax]),
                "half_dchi2_max_p1": float(hd1[jmax]),
                "lnL_marg_p1_vs_3500m021": float(logsumexp(hd1) - np.log(len(g_grid)) - ref_marg1),
                "lnL_marg_p2_vs_3500m021": float(logsumexp(hd2) - np.log(len(g_grid)) - ref_marg2),
                "lnL_marg_p3_vs_3500m021": float(logsumexp(hd3) - np.log(len(g_grid)) - ref_marg3),
            })
    df_single = pd.DataFrame(single_rows)
    df_single.to_csv(RES_DIR / "static_phoenix_single_fits.csv", index=False)

    sub = df_single[(df_single["logg"] == 5.0) & (df_single["flatten"]) & (df_single["feh"].isin([-0.5, 0.0]))]
    print(
        sub[["teff", "feh", "caii_mean_depth", "caii_ew_total_nm", "non_caii_rms", "alpha_best", "gamma_best",
             "half_dchi2_max_p1", "lnL_marg_p1_vs_3500m021", "lnL_marg_p3_vs_3500m021"]].round(3).to_string(index=False),
        flush=True,
    )

    print("\n--- Check logg and extreme [Fe/H] static effects (flatten=True, R=11500) ---", flush=True)
    sub2 = df_single[(df_single["flatten"]) & (df_single["teff"].isin([3000, 3200, 3300, 3400, 3500]))]
    print(
        sub2[["teff", "logg", "feh", "caii_mean_depth", "non_caii_rms", "alpha_best", "lnL_marg_p1_vs_3500m021"]]
        .sort_values(["teff", "feh", "logg"]).round(3).to_string(index=False),
        flush=True,
    )

    # 2. Check Ca II activity infill effect on template features and static fit
    print("\n=== 2. Mid-M Chromospheric Ca II Core Infill Effect (3300 K & 3500 K, [Fe/H]=-0.35) ===", flush=True)
    act_rows = []
    for teff in (3500.0, 3300.0, 3100.0, 2900.0):
        for infill in (0.0, 0.2, 0.4, 0.6, 0.8, 1.0):
            tw, tf, _ = grid.build_rvs_template(teff, 5.0, -0.35, R_eff=11500.0, vsini_kms=0.0, caii_infill=infill)
            feats = measure_template_features(tw, tf)
            hd1, a1 = re_mod.eval_single_star_profile(wh_p1, tw, tf, g_grid)
            jmax = int(np.argmax(hd1))
            act_rows.append({
                "teff": teff, "caii_infill": infill, **feats,
                "alpha_best": float(a1[jmax]),
                "lnL_marg_p1_vs_3500m021": float(logsumexp(hd1) - np.log(len(g_grid)) - ref_marg1),
            })
    df_act = pd.DataFrame(act_rows)
    df_act.to_csv(RES_DIR / "activity_infill_audit.csv", index=False)
    print(df_act[df_act["teff"].isin([3500.0, 3300.0, 2900.0])].round(3).to_string(index=False), flush=True)

    # 3. Component parameter & RVS flux-ratio table across q for all 4 scenarios + static composite vs single
    print("\n=== 3. Scenario Component Relations & Static Composite vs Single-Star Mismatch ===", flush=True)
    z_post = re_mod.sb_phys.posterior()
    z_post["mass"], z_post["split"], z_post["g"], z_post["gb"] = re_mod.sb_phys.photometry(z_post)
    q_nodes = np.array([0.31, 0.36, 0.42, 0.48, 0.54, 0.60, 0.66, 0.72, 0.78, 0.84, 0.90, 0.95, 1.00])
    comp_rows = []
    for mode in ("paired_base", "paired_blend", "paired_blend_mam", "paired_cool3200"):
        for q in q_nodes:
            par = rel.scenario_component_params(q, grid, mode=mode)
            # Compare against posterior TRICERATOPS f/(1-f) and Mamajek g/gb near q
            near = z_post[np.abs(z_post["q"] - q) < 0.015]
            qL_tric = float(np.median(near["f"] / (1.0 - near["f"]))) if len(near) else np.nan
            qL_g = float(np.median(near["g"])) if len(near) else np.nan
            qL_gb = float(np.median(near["gb"])) if len(near) else np.nan

            # Build stationary composite template (v1=v2=0) and compare static fit vs T1 single & ref 3500K
            tw1, tf1, _ = grid.build_rvs_template(par["t1"], par["logg1"], par["feh"], R_eff=11500.0, flatten=True)
            tw2, tf2, _ = grid.build_rvs_template(par["t2"], par["logg2"], par["feh"], R_eff=11500.0, flatten=True)
            w1 = 1.0 / (1.0 + par["qL"])
            w2 = par["qL"] / (1.0 + par["qL"])
            tf_comp = w1 * tf1 + w2 * tf2
            hd_comp, _ = re_mod.eval_single_star_profile(wh_p1, tw1, tf_comp, g_grid)
            hd_t1, _ = re_mod.eval_single_star_profile(wh_p1, tw1, tf1, g_grid)
            marg_comp = float(logsumexp(hd_comp) - np.log(len(g_grid)))
            marg_t1 = float(logsumexp(hd_t1) - np.log(len(g_grid)))
            comp_rows.append({
                "mode": mode,
                **par,
                "qL_tric": qL_tric,
                "qL_mam_G": qL_g,
                "qL_mam_Gb": qL_gb,
                "static_lnLR_comp_vs_T1": marg_comp - marg_t1,
                "static_lnLR_comp_vs_3500m021": marg_comp - ref_marg1,
                "static_lnLR_T1_vs_3500m021": marg_t1 - ref_marg1,
            })
    df_comp = pd.DataFrame(comp_rows)
    df_comp.to_csv(RES_DIR / "scenario_component_relations.csv", index=False)
    for mode in ("paired_base", "paired_blend", "paired_blend_mam", "paired_cool3200"):
        print(f"\n--- {mode} ---", flush=True)
        sm = df_comp[(df_comp["mode"] == mode) & (df_comp["q"].isin([0.31, 0.42, 0.54, 0.66, 0.78, 0.90, 1.00]))]
        print(
            sm[["q", "m1", "m2", "t1", "t2", "logg1", "logg2", "feh", "qL_phoenix_rvs", "qL_emp_rp", "qL_tric",
                "static_lnLR_comp_vs_T1", "static_lnLR_comp_vs_3500m021"]].round(3).to_string(index=False),
            flush=True,
        )

    # 4. Also check marginalized single-star null across T0 in [3200..3600] K, [Fe/H] in [-0.5, -0.25, 0.0]
    null_margs = []
    for t0 in (3200.0, 3300.0, 3400.0, 3500.0, 3600.0):
        for z0 in (-0.5, -0.25, 0.0):
            tw, tf, _ = grid.build_rvs_template(t0, 5.0, z0, R_eff=11500.0, flatten=True)
            hd, _ = re_mod.eval_single_star_profile(wh_p1, tw, tf, g_grid)
            null_margs.append(float(logsumexp(hd) - np.log(len(g_grid))))
    null_marg_all = float(logsumexp(null_margs) - np.log(len(null_margs)))
    print(
        f"\nSingle-star null (R=11500, vsini=0): ref(3500,-0.21)={ref_marg1:.4f}, "
        f"marg(3200..3600, Z=-0.5..0.0)={null_marg_all:.4f} (diff={null_marg_all - ref_marg1:+.4f}), "
        f"max={max(null_margs):.4f} (diff={max(null_margs) - ref_marg1:+.4f})",
        flush=True,
    )


if __name__ == "__main__":
    main()
