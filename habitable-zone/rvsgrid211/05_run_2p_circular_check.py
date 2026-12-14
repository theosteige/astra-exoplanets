#!/usr/bin/env python3
"""Step 5: Secondary check — 2P = 53.34305 d q-near-unity circular binary
(0.227+0.227 Msun primary benchmark, plus 0.234+0.234, 0.233+0.221 q=0.95, 0.323+0.323, 0.18+0.18)
using ACTUAL cooler PHOENIX-ACES templates (3100-3500 K), separating pure dynamical evidence
from static spectral mismatch, and running a full adversarial failure & leave-out sweep.
"""
from __future__ import annotations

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


def eval_2p_config(
    wh: dict,
    grid: re_mod.PhoenixGrid,
    t_bjd: np.ndarray,
    g_grid: np.ndarray,
    m1: float,
    m2: float,
    t1: float,
    t2: float,
    lg1: float,
    lg2: float,
    feh: float,
    qL: float,
    nuis_list: list[tuple[float, float, float]],
    flatten: bool = True,
    caii_scale: float = 1.0,
    cool_scale: float = 1.0,
    infill1: float = 0.0,
    infill2: float = 0.0,
    alpha2_bounds: tuple[float, float] | None = None,
    dv: float = 0.5,
    return_per_nuis: bool = False,
) -> dict:
    """Evaluate 2P circular binary across nuis_list = [(R_eff, vsini1, vsini2), ...]."""
    dv1_p, dv2_p, _ = re_mod.kr.kepler_component_velocities(
        t_bjd, m1, m2, e=0.0, omega_deg=90.0, sign=+1, p_bin=re_mod.kr.P_BIN_REF
    )
    dv1_m, dv2_m, _ = re_mod.kr.kepler_component_velocities(
        t_bjd, m1, m2, e=0.0, omega_deg=90.0, sign=-1, p_bin=re_mod.kr.P_BIN_REF
    )
    v1_arr = np.vstack([dv1_p, dv1_m])
    v2_arr = np.vstack([dv2_p, dv2_m])
    ratio_arr = np.array([qL, qL], dtype=np.float64)

    lo = float(np.floor(min(v1_arr.min(), v2_arr.min()) + g_grid.min()) - 2.0)
    hi = float(np.ceil(max(v1_arr.max(), v2_arr.max()) + g_grid.max()) + 2.0)

    bin_margs, stat_margs, t1_margs = [], [], []
    bin_profs, stat_profs = [], []

    for R_eff, vs1, vs2 in nuis_list:
        tw1, tf1, _ = grid.build_rvs_template(
            t1, lg1, feh, R_eff=R_eff, vsini_kms=vs1, flatten=flatten,
            caii_scale=caii_scale, cool_scale=cool_scale, caii_infill=infill1,
        )
        same_tpl = (
            abs(t1 - t2) < 1e-6 and abs(lg1 - lg2) < 1e-6 and abs(vs1 - vs2) < 1e-6 and abs(infill1 - infill2) < 1e-6
        )
        if same_tpl:
            tw2, tf2 = None, None
        else:
            tw2, tf2, _ = grid.build_rvs_template(
                t2, lg2, feh, R_eff=R_eff, vsini_kms=vs2, flatten=flatten,
                caii_scale=caii_scale, cool_scale=cool_scale, caii_infill=infill2,
            )
        gr = re_mod.build_gram_unequal(wh, tw1, tf1, tw2, tf2, lo, hi, dv=dv)
        if alpha2_bounds is None:
            raw_b = re_mod.fast_profiles_unequal(
                v1_arr, v2_arr, ratio_arr, g_grid, gr["b1"], gr["g11"], gr["b2"], gr["g22"], gr["G12"], gr["v_min"], dv
            )
        else:
            raw_b = re_mod.fast_profiles_unequal_alpha2(
                v1_arr, v2_arr, ratio_arr, g_grid, gr["b1"], gr["g11"], gr["b2"], gr["g22"], gr["G12"],
                gr["v_min"], dv, 0.65, 1.35, alpha2_bounds[0], alpha2_bounds[1],
            )
        raw_st = re_mod.stationary_composite_profile(
            np.array([qL]), g_grid, gr["b1"], gr["g11"], gr["b2"], gr["g22"], gr["G12"],
            gr["v_min"], dv, alpha2_bounds=alpha2_bounds,
        )[0]
        raw_t1 = re_mod.stationary_composite_profile(
            np.zeros(1), g_grid, gr["b1"], gr["g11"], gr["b2"], gr["g22"], gr["G12"], gr["v_min"], dv
        )[0]
        del gr

        log_ng = np.log(len(g_grid))
        m_p = float(logsumexp(raw_b[0]) - log_ng)
        m_m = float(logsumexp(raw_b[1]) - log_ng)
        bin_margs.append(float(np.logaddexp(m_p, m_m) - np.log(2.0)))
        stat_margs.append(float(logsumexp(raw_st) - log_ng))
        t1_margs.append(float(logsumexp(raw_t1) - log_ng))
        bin_profs.append(float(max(raw_b[0].max(), raw_b[1].max())))
        stat_profs.append(float(raw_st.max()))

    bm_arr = np.array(bin_margs); sm_arr = np.array(stat_margs); tm_arr = np.array(t1_margs)
    bp_arr = np.array(bin_profs); sp_arr = np.array(stat_profs)
    bin_m = float(logsumexp(bm_arr) - np.log(len(nuis_list)))
    stat_m = float(logsumexp(sm_arr) - np.log(len(nuis_list)))
    t1_m = float(logsumexp(tm_arr) - np.log(len(nuis_list)))

    out = {
        "lnL_bin_marg": bin_m,
        "lnL_stat_marg": stat_m,
        "lnL_t1_marg": t1_m,
        "lnLR_dyn_marg": bin_m - stat_m,
        "LR_dyn_marg": float(np.exp(bin_m - stat_m)),
        "lnLR_vsT1_marg": bin_m - t1_m,
        "LR_vsT1_marg": float(np.exp(bin_m - t1_m)),
        "lnLR_dyn_prof": float(bp_arr.max() - sp_arr.max()),
        "LR_dyn_prof": float(np.exp(bp_arr.max() - sp_arr.max())),
        "K1_kms": float(np.max(np.abs(dv1_p))),
        "K2_kms": float(np.max(np.abs(dv2_p))),
    }
    if return_per_nuis:
        out["bm_arr"] = bm_arr
        out["sm_arr"] = sm_arr
        out["tm_arr"] = tm_arr
        out["bp_arr"] = bp_arr
        out["sp_arr"] = sp_arr
    return out


def main() -> None:
    t0 = time.monotonic()
    grid = re_mod.PhoenixGrid()
    data = re_mod.kr.load_rvs_dataset(ROOT)
    t_bjd = data["t_bjd"]
    g_grid = np.arange(-80.0, -40.01, 0.5)

    wh_map = {
        ("nom", 1): re_mod.kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="nom", poly_deg=1),
        ("nom", 2): re_mod.kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="nom", poly_deg=2),
        ("nom", 3): re_mod.kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="nom", poly_deg=3),
        ("nom", 4): re_mod.kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="nom", poly_deg=4),
        ("hi_corr", 1): re_mod.kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="hi_corr", poly_deg=1),
        ("hi_corr", 3): re_mod.kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="hi_corr", poly_deg=3),
        ("diag", 1): re_mod.kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="diag", poly_deg=1),
    }

    nuis_nom = [(R, v, v) for R in (8500.0, 10000.0, 11500.0, 12500.0) for v in (0.0, 10.0)]
    nuis_rot = [(R, v, v) for R in (8500.0, 10000.0, 11500.0, 12500.0) for v in (0.0, 10.0, 25.0)]
    wide_rot = np.array([v > 10.0 for (_, v, _) in nuis_rot], dtype=bool)

    # Compute single-star reference null once on nuis_rot
    ref_3500_arr = []
    ref_all_arr = []
    log_ng = np.log(len(g_grid))
    for R_eff, vs, _ in nuis_rot:
        tw, tf, _ = grid.build_rvs_template(3500.0, 5.0, -0.21, R_eff=R_eff, vsini_kms=vs)
        hd, _ = re_mod.eval_single_star_profile(wh_map[("nom", 1)], tw, tf, g_grid)
        ref_3500_arr.append(float(logsumexp(hd) - log_ng))
        vals = []
        for t0_s in (3200.0, 3300.0, 3400.0, 3500.0, 3600.0):
            for z0_s in (-0.5, -0.25, 0.0):
                tws, tfs, _ = grid.build_rvs_template(t0_s, 5.0, z0_s, R_eff=R_eff, vsini_kms=vs)
                hds, _ = re_mod.eval_single_star_profile(wh_map[("nom", 1)], tws, tfs, g_grid)
                vals.append(float(logsumexp(hds) - log_ng))
        ref_all_arr.append(float(logsumexp(vals) - np.log(len(vals))))
    ref_3500_arr = np.array(ref_3500_arr)
    ref_all_arr = np.array(ref_all_arr)
    ref_nom_3500 = float(logsumexp(ref_3500_arr[~wide_rot]) - np.log((~wide_rot).sum()))
    ref_nom_marg = float(logsumexp(ref_all_arr[~wide_rot]) - np.log((~wide_rot).sum()))

    # -------------------------------------------------------------------------
    # 1. Atmosphere grid sweep (single pass on nuis_rot -> extracts both nom and rot!)
    # -------------------------------------------------------------------------
    print("=== 1. 2P Circular 0.227+0.227 Msun: Actual PHOENIX Atmosphere Grid ===", flush=True)
    atm_rows = []
    for teff in (3100.0, 3200.0, 3300.0, 3400.0, 3500.0):
        for feh in (-1.0, -0.5, -0.41, -0.21, 0.0, +0.5):
            if feh in (-1.0, +0.5) and teff == 3100.0:
                continue
            r = eval_2p_config(wh_map[("nom", 1)], grid, t_bjd, g_grid, 0.227, 0.227, teff, teff, 5.0, 5.0, feh, 1.0, nuis_rot, return_per_nuis=True)
            bm_nom = float(logsumexp(r["bm_arr"][~wide_rot]) - np.log((~wide_rot).sum()))
            sm_nom = float(logsumexp(r["sm_arr"][~wide_rot]) - np.log((~wide_rot).sum()))
            atm_rows.append({
                "teff": teff, "logg": 5.0, "feh": feh,
                "lnLR_dyn_nom": bm_nom - sm_nom,
                "LR_dyn_nom": float(np.exp(bm_nom - sm_nom)),
                "lnLR_dyn_rot": r["lnLR_dyn_marg"],
                "LR_dyn_rot": r["LR_dyn_marg"],
                "lnLR_static_vs_marg0": sm_nom - ref_nom_marg,
                "lnLR_total_vs_marg0": bm_nom - ref_nom_marg,
                "LR_total_vs_marg0": float(np.exp(bm_nom - ref_nom_marg)),
                "lnLR_total_vs_3500m021": bm_nom - ref_nom_3500,
            })
    df_atm = pd.DataFrame(atm_rows)
    df_atm.to_csv(RES_DIR / "twop_circular_atmosphere_grid.csv", index=False)
    print(
        df_atm[df_atm["feh"].isin([-0.5, -0.41, -0.21, 0.0])]
        .sort_values(["feh", "teff"]).round(4).to_string(index=False),
        flush=True,
    )

    # -------------------------------------------------------------------------
    # 2. Comprehensive Adversarial Stress Suite for 2P Circular (0.227+0.227 & neighbors)
    # -------------------------------------------------------------------------
    print("\n=== 2. 2P Circular Adversarial Stress & Failure Suite ===", flush=True)
    stress_specs = [
        ("0227_T3500_Z-041_nom_twin211ref", 0.227, 0.227, 3500, 3500, 5.0, 5.0, -0.41, 1.0, "nom", 1, nuis_nom, True, 1.0, 1.0, 0.0, 0.0, None),
        ("0227_T3300_Z-041_nom", 0.227, 0.227, 3300, 3300, 5.0, 5.0, -0.41, 1.0, "nom", 1, nuis_nom, True, 1.0, 1.0, 0.0, 0.0, None),
        ("0227_T3200_Z-041_nom", 0.227, 0.227, 3200, 3200, 5.0, 5.0, -0.41, 1.0, "nom", 1, nuis_nom, True, 1.0, 1.0, 0.0, 0.0, None),
        ("0227_T3200_Z-041_rot25", 0.227, 0.227, 3200, 3200, 5.0, 5.0, -0.41, 1.0, "nom", 1, nuis_rot, True, 1.0, 1.0, 0.0, 0.0, None),
        ("0227_T3300_Z-041_rot25", 0.227, 0.227, 3300, 3300, 5.0, 5.0, -0.41, 1.0, "nom", 1, nuis_rot, True, 1.0, 1.0, 0.0, 0.0, None),
        ("0227_T3300_Z000_nom", 0.227, 0.227, 3300, 3300, 5.0, 5.0, 0.00, 1.0, "nom", 1, nuis_nom, True, 1.0, 1.0, 0.0, 0.0, None),
        ("0227_T3200_Z000_nom", 0.227, 0.227, 3200, 3200, 5.0, 5.0, 0.00, 1.0, "nom", 1, nuis_nom, True, 1.0, 1.0, 0.0, 0.0, None),
        ("0227_T3200_Z-100_nom", 0.227, 0.227, 3200, 3200, 5.0, 5.0, -1.00, 1.0, "nom", 1, nuis_nom, True, 1.0, 1.0, 0.0, 0.0, None),
        ("0227_T3300_logg45_nom", 0.227, 0.227, 3300, 3300, 4.5, 4.5, -0.41, 1.0, "nom", 1, nuis_nom, True, 1.0, 1.0, 0.0, 0.0, None),
        ("0227_T3200_logg55_nom", 0.227, 0.227, 3200, 3200, 5.5, 5.5, -0.41, 1.0, "nom", 1, nuis_nom, True, 1.0, 1.0, 0.0, 0.0, None),
        ("0227_T3300_poly2_nom", 0.227, 0.227, 3300, 3300, 5.0, 5.0, -0.41, 1.0, "nom", 2, nuis_nom, True, 1.0, 1.0, 0.0, 0.0, None),
        ("0227_T3300_poly3_nom", 0.227, 0.227, 3300, 3300, 5.0, 5.0, -0.41, 1.0, "nom", 3, nuis_nom, True, 1.0, 1.0, 0.0, 0.0, None),
        ("0227_T3300_poly4_nom", 0.227, 0.227, 3300, 3300, 5.0, 5.0, -0.41, 1.0, "nom", 4, nuis_nom, True, 1.0, 1.0, 0.0, 0.0, None),
        ("0227_T3200_unflat_poly3", 0.227, 0.227, 3200, 3200, 5.0, 5.0, -0.41, 1.0, "nom", 3, nuis_nom, False, 1.0, 1.0, 0.0, 0.0, None),
        ("0227_T3300_hicorr_nom", 0.227, 0.227, 3300, 3300, 5.0, 5.0, -0.41, 1.0, "hi_corr", 1, nuis_nom, True, 1.0, 1.0, 0.0, 0.0, None),
        ("0227_T3300_diag1455_nom", 0.227, 0.227, 3300, 3300, 5.0, 5.0, -0.41, 1.0, "diag", 1, nuis_nom, True, 1.0, 1.0, 0.0, 0.0, None),
        ("0227_T3300_vsini20_fixR", 0.227, 0.227, 3300, 3300, 5.0, 5.0, -0.41, 1.0, "nom", 1, [(11500.0, 20.0, 20.0)], True, 1.0, 1.0, 0.0, 0.0, None),
        ("0227_T3300_vsini30_fixR", 0.227, 0.227, 3300, 3300, 5.0, 5.0, -0.41, 1.0, "nom", 1, [(11500.0, 30.0, 30.0)], True, 1.0, 1.0, 0.0, 0.0, None),
        ("0227_T3300_diffrot_0_25", 0.227, 0.227, 3300, 3300, 5.0, 5.0, -0.41, 1.0, "nom", 1, [(11500.0, 0.0, 25.0)], True, 1.0, 1.0, 0.0, 0.0, None),
        ("0227_T3300_infill20_both", 0.227, 0.227, 3300, 3300, 5.0, 5.0, -0.41, 1.0, "nom", 1, nuis_nom, True, 1.0, 1.0, 0.2, 0.2, None),
        ("0227_T3300_infill40_both", 0.227, 0.227, 3300, 3300, 5.0, 5.0, -0.41, 1.0, "nom", 1, nuis_nom, True, 1.0, 1.0, 0.4, 0.4, None),
        ("0227_T3300_infill60_both", 0.227, 0.227, 3300, 3300, 5.0, 5.0, -0.41, 1.0, "nom", 1, nuis_nom, True, 1.0, 1.0, 0.6, 0.6, None),
        ("0227_T3300_infill80_both", 0.227, 0.227, 3300, 3300, 5.0, 5.0, -0.41, 1.0, "nom", 1, nuis_nom, True, 1.0, 1.0, 0.8, 0.8, None),
        ("0227_T3300_infill_asym_0_60", 0.227, 0.227, 3300, 3300, 5.0, 5.0, -0.41, 1.0, "nom", 1, nuis_nom, True, 1.0, 1.0, 0.0, 0.6, None),
        ("0227_T3300_caii07_cool13", 0.227, 0.227, 3300, 3300, 5.0, 5.0, -0.41, 1.0, "nom", 1, nuis_nom, True, 0.7, 1.3, 0.0, 0.0, None),
        ("0227_T3300_caii13_cool07", 0.227, 0.227, 3300, 3300, 5.0, 5.0, -0.41, 1.0, "nom", 1, nuis_nom, True, 1.3, 0.7, 0.0, 0.0, None),
        ("0227_T3300_free_alpha2", 0.227, 0.227, 3300, 3300, 5.0, 5.0, -0.41, 1.0, "nom", 1, nuis_nom, True, 1.0, 1.0, 0.0, 0.0, (0.30, 1.70)),
        ("0227_CONS_ADV_T3250_p3_hc_rot25_inf25", 0.227, 0.227, 3250, 3250, 5.0, 5.0, -0.41, 1.0, "hi_corr", 3, nuis_rot, True, 1.0, 1.0, 0.25, 0.25, None),
        ("0227_FAIL_T3200_Z00_p3_hc_rot25_inf50", 0.227, 0.227, 3200, 3200, 5.0, 5.0, 0.00, 1.0, "hi_corr", 3, nuis_rot, False, 0.85, 1.15, 0.50, 0.50, None),
        ("0234_T3300_Z-037_nom", 0.234, 0.234, 3300, 3300, 5.0, 5.0, -0.37, 1.0, "nom", 1, nuis_nom, True, 1.0, 1.0, 0.0, 0.0, None),
        ("0233_0221_q095_paired_nom", 0.233, 0.221, 3310, 3250, 4.95, 5.00, -0.40, 0.84, "nom", 1, nuis_nom, True, 1.0, 1.0, 0.0, 0.0, None),
        ("0323_T3460_Z-021_nom", 0.323, 0.323, 3460, 3460, 4.90, 4.90, -0.21, 1.0, "nom", 1, nuis_nom, True, 1.0, 1.0, 0.0, 0.0, None),
        ("0180_T3150_Z-041_floor_nom", 0.180, 0.180, 3150, 3150, 5.05, 5.05, -0.41, 1.0, "nom", 1, nuis_nom, True, 1.0, 1.0, 0.0, 0.0, None),
    ]

    stress_rows = []
    for (lbl, m1, m2, t1, t2, lg1, lg2, feh, qL, cov, pdeg, nuis, flat, cs, ks, i1, i2, a2b) in stress_specs:
        r = eval_2p_config(
            wh_map[(cov, pdeg)], grid, t_bjd, g_grid, m1, m2, t1, t2, lg1, lg2, feh, qL,
            nuis, flatten=flat, caii_scale=cs, cool_scale=ks, infill1=i1, infill2=i2, alpha2_bounds=a2b,
        )
        stress_rows.append({
            "variant": lbl, "m1": m1, "m2": m2, "t1": t1, "t2": t2, "feh": feh, "qL": qL,
            "cov": cov, "poly_deg": pdeg, "infill1": i1, "infill2": i2,
            "K1_kms": r["K1_kms"],
            "lnLR_dyn_marg": r["lnLR_dyn_marg"], "LR_dyn_marg": r["LR_dyn_marg"],
            "lnLR_dyn_prof": r["lnLR_dyn_prof"], "LR_dyn_prof": r["LR_dyn_prof"],
            "lnLR_vsT1_marg": r["lnLR_vsT1_marg"],
        })
    df_stress = pd.DataFrame(stress_rows)
    df_stress.to_csv(RES_DIR / "twop_circular_adversarial_suite.csv", index=False)
    print(
        df_stress[["variant", "K1_kms", "lnLR_dyn_marg", "LR_dyn_marg", "lnLR_dyn_prof", "lnLR_vsT1_marg"]]
        .round(4).to_string(index=False),
        flush=True,
    )

    # -------------------------------------------------------------------------
    # 3. Fast Epoch-Sliced Visit-Group (19) & Yearly-Group (6) Leave-Out
    # -------------------------------------------------------------------------
    print("\n=== 3. 2P Circular Visit-Group & Yearly-Group Leave-Out (T=3500, 3300, 3200 K) ===", flush=True)
    dv1_p, dv2_p, _ = re_mod.kr.kepler_component_velocities(t_bjd, 0.227, 0.227, e=0.0, omega_deg=90.0, sign=+1)
    dv1_m, dv2_m, _ = re_mod.kr.kepler_component_velocities(t_bjd, 0.227, 0.227, e=0.0, omega_deg=90.0, sign=-1)
    v1_all = np.vstack([dv1_p, dv1_m]); v2_all = np.vstack([dv2_p, dv2_m])
    lo_l = float(np.floor(min(v1_all.min(), v2_all.min()) + g_grid.min()) - 2.0)
    hi_l = float(np.ceil(max(v1_all.max(), v2_all.max()) + g_grid.max()) + 2.0)

    loo_rows = []
    for teff in (3500.0, 3300.0, 3200.0):
        # Build the 8 Gram matrices ONCE per Teff and slice epochs for all 25 LOO subsets!
        grams = []
        for R_eff, vs, _ in nuis_nom:
            tw, tf, _ = grid.build_rvs_template(teff, 5.0, -0.41, R_eff=R_eff, vsini_kms=vs)
            grams.append(re_mod.build_gram_unequal(wh_map[("nom", 1)], tw, tf, None, None, lo_l, hi_l, dv=0.5))
        for gtype, gvec in [("visit", data["visit_group"]), ("year", data["year_group"])]:
            for gval in np.unique(gvec):
                keep = np.where(gvec != gval)[0]
                v1_k = np.ascontiguousarray(v1_all[:, keep])
                v2_k = np.ascontiguousarray(v2_all[:, keep])
                bms, sms = [], []
                for gr in grams:
                    b1k = np.ascontiguousarray(gr["b1"][keep])
                    g1k = np.ascontiguousarray(gr["g11"][keep])
                    G1k = np.ascontiguousarray(gr["G12"][keep])
                    rb = re_mod.fast_profiles_unequal(v1_k, v2_k, np.array([1.0, 1.0]), g_grid, b1k, g1k, b1k, g1k, G1k, gr["v_min"], 0.5)
                    rs = re_mod.stationary_composite_profile(np.array([1.0]), g_grid, b1k, g1k, b1k, g1k, G1k, gr["v_min"], 0.5)[0]
                    mp = logsumexp(rb[0]) - log_ng; mm = logsumexp(rb[1]) - log_ng
                    bms.append(float(np.logaddexp(mp, mm) - np.log(2.0)))
                    sms.append(float(logsumexp(rs) - log_ng))
                lnlr = float(logsumexp(bms) - logsumexp(sms))
                loo_rows.append({
                    "teff": teff, "group_type": gtype, "dropped_group": int(gval),
                    "n_kept": int(len(keep)), "lnLR_dyn_nom": lnlr, "LR_dyn_nom": float(np.exp(lnlr)),
                })
        del grams
    df_loo = pd.DataFrame(loo_rows)
    df_loo.to_csv(RES_DIR / "twop_circular_leaveout.csv", index=False)
    for teff in (3500.0, 3300.0, 3200.0):
        for gtype in ("visit", "year"):
            sub = df_loo[(df_loo["teff"] == teff) & (df_loo["group_type"] == gtype)]
            iw = int(sub["lnLR_dyn_nom"].idxmax())
            print(
                f"T={teff:.0f}K {gtype:5s} LOO: lnLR_dyn in [{sub['lnLR_dyn_nom'].min():+.3f}, {sub['lnLR_dyn_nom'].max():+.3f}] "
                f"(LR in [{sub['LR_dyn_nom'].min():.4f}, {sub['LR_dyn_nom'].max():.4f}], weakest drop={int(sub.loc[iw,'dropped_group'])})",
                flush=True,
            )

    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024)
    print(f"\nDone 2P secondary check in {time.monotonic() - t0:.1f}s, peak RSS={rss_mb:.1f} MB.", flush=True)


if __name__ == "__main__":
    main()
