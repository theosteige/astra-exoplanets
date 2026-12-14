#!/usr/bin/env python3
"""Step 4: Full-library (ALL 267,022 matched (group,seed,sample) draws) paired unequal-template
PHOENIX-ACES Gaia DR4 RVS spectral likelihood ratios, conservative envelopes, and adversarial
failure variants for the 26.6715 d single-eclipse binary library.

Outputs:
  - results/values_rvsgrid.parquet (all 267,022 rows, matched 1-to-1 on (group,seed,sample))
  - results/summary_26d_all_reductions.csv (exact ratio-of-integrals across all 17 reductions,
      with seed-jackknife SE, LOO min/max, ESS, largest weight, q/e posterior means)
  - results/summary_26d_by_qbin.csv (breakdown by q bin for primary, pdc, horne, sff)
  - results/qknot_interp_validation.json (validation of 10-knot linear interpolation accuracy)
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

# 10 non-uniform q knots (denser at low q where T2(q) changes fastest) for exact linear interpolation
Q_KNOTS = np.array([0.309, 0.35, 0.40, 0.46, 0.54, 0.63, 0.73, 0.83, 0.92, 1.00], dtype=np.float64)


def precompute_per_draw_qL(q_arr: np.ndarray, rel: re_mod.StellarRelations, grid: re_mod.PhoenixGrid, mode: str,
                           feh_override: float | None = None, flux_mode: str = "phoenix_rvs") -> np.ndarray:
    """Evaluate exact smooth qL(q) on a fine 100-point grid and interpolate to all 267,022 draws."""
    qf = np.linspace(0.309, 1.000, 100)
    qlf = np.array([rel.scenario_component_params(float(q), grid, mode=mode, feh_override=feh_override, flux_mode=flux_mode)["qL"] for q in qf])
    return np.interp(q_arr, qf, qlf)


def eval_scenario_qknots(
    z: pd.DataFrame,
    v1: np.ndarray,
    v2: np.ndarray,
    ratio_draw: np.ndarray,
    wh: dict,
    grid: re_mod.PhoenixGrid,
    rel: re_mod.StellarRelations,
    g_grid: np.ndarray,
    mode: str,
    nuis_list: list[tuple[float, float, float]],  # (R_eff, vsini1, vsini2)
    wide_mask: np.ndarray,
    feh_override: float | None = None,
    flatten: bool = True,
    caii_scale: float = 1.0,
    cool_scale: float = 1.0,
    infill1: float = 0.0,
    infill2: float = 0.0,
    alpha2_bounds: tuple[float, float] | None = None,
    ref_single_marg: np.ndarray | None = None,  # shape (len(nuis_list),)
    dv: float = 1.0,
) -> dict[str, np.ndarray]:
    """Evaluate all 267,022 draws using 10-knot linear interpolation in q for templates (T1, T2)
    while using EXACT per-draw velocities (v1, v2) and EXACT per-draw flux ratio ratio_draw!

    At each nuisance point n in nuis_list, computes for every draw i:
      - bin_marg[n, i]: log-mean over gamma of moving binary likelihood
      - stat_marg[n, i]: log-mean over gamma of stationary IDENTICAL composite (v1=v2=gamma)
      - t1_marg[n, i]: log-mean over gamma of single star at primary template T1(q_i)
      - bin_prof[n, i], stat_prof[n, i]: profiled maxima over gamma
    """
    n_draws = len(z)
    n_nuis = len(nuis_list)
    q_arr = z["q"].to_numpy(dtype=np.float64)

    # Precompute knot indices & interpolation weights for each draw
    # Draw with q in [Q_KNOTS[k], Q_KNOTS[k+1]] uses knots k and k+1 with weights (1-w, w)
    k_lo = np.clip(np.searchsorted(Q_KNOTS, q_arr, side="right") - 1, 0, len(Q_KNOTS) - 2)
    w_hi = np.clip((q_arr - Q_KNOTS[k_lo]) / (Q_KNOTS[k_lo + 1] - Q_KNOTS[k_lo]), 0.0, 1.0)
    w_lo = 1.0 - w_hi

    # Indices of draws that touch each knot k (either as k_lo == k or k_lo + 1 == k)
    knot_draws = []
    knot_vbounds = []
    for k in range(len(Q_KNOTS)):
        idx_k = np.where((k_lo == k) | (k_lo + 1 == k))[0]
        knot_draws.append(idx_k)
        lo_k = float(np.floor(min(v1[idx_k].min(), v2[idx_k].min()) + g_grid.min()) - 2.0)
        hi_k = float(np.ceil(max(v1[idx_k].max(), v2[idx_k].max()) + g_grid.max()) + 2.0)
        knot_vbounds.append((lo_k, hi_k))

    knot_params = [rel.scenario_component_params(float(qk), grid, mode=mode, feh_override=feh_override) for qk in Q_KNOTS]
    is_dark = float(np.max(ratio_draw)) <= 0.0

    bin_marg = np.zeros((n_nuis, n_draws), dtype=np.float64)
    stat_marg = np.zeros((n_nuis, n_draws), dtype=np.float64)
    t1_marg = np.zeros((n_nuis, n_draws), dtype=np.float64)
    bin_prof = np.zeros((n_nuis, n_draws), dtype=np.float64)
    stat_prof = np.zeros((n_nuis, n_draws), dtype=np.float64)
    edge_any = np.zeros(n_draws, dtype=bool)
    log_ng = np.log(len(g_grid))

    for ni, (R_eff, vs1, vs2) in enumerate(nuis_list):
        t_n = time.monotonic()
        # Accumulators across knots for this nuisance point
        bm = np.zeros(n_draws, dtype=np.float64)
        sm = np.zeros(n_draws, dtype=np.float64)
        tm = np.zeros(n_draws, dtype=np.float64)
        bp = np.zeros(n_draws, dtype=np.float64)
        sp = np.zeros(n_draws, dtype=np.float64)

        for k, par in enumerate(knot_params):
            idx_k = knot_draws[k]
            if len(idx_k) == 0:
                continue
            lo_k, hi_k = knot_vbounds[k]
            tw1, tf1, _ = grid.build_rvs_template(
                par["t1"], par["logg1"], par["feh"], R_eff=R_eff, vsini_kms=vs1, flatten=flatten,
                caii_scale=caii_scale, cool_scale=cool_scale, caii_infill=infill1,
            )
            if is_dark:
                tw2, tf2 = None, None
            else:
                same_tpl = (
                    abs(par["t1"] - par["t2"]) < 1e-6
                    and abs(par["logg1"] - par["logg2"]) < 1e-6
                    and abs(vs1 - vs2) < 1e-6
                    and abs(infill1 - infill2) < 1e-6
                )
                if same_tpl:
                    tw2, tf2 = None, None
                else:
                    tw2, tf2, _ = grid.build_rvs_template(
                        par["t2"], par["logg2"], par["feh"], R_eff=R_eff, vsini_kms=vs2, flatten=flatten,
                        caii_scale=caii_scale, cool_scale=cool_scale, caii_infill=infill2,
                    )

            gr = re_mod.build_gram_unequal(wh, tw1, tf1, tw2, tf2, lo_k, hi_k, dv=dv)
            if alpha2_bounds is None or is_dark:
                raw_b = re_mod.fast_profiles_unequal(
                    v1[idx_k], v2[idx_k], ratio_draw[idx_k], g_grid,
                    gr["b1"], gr["g11"], gr["b2"], gr["g22"], gr["G12"], gr["v_min"], dv,
                )
            else:
                raw_b = re_mod.fast_profiles_unequal_alpha2(
                    v1[idx_k], v2[idx_k], ratio_draw[idx_k], g_grid,
                    gr["b1"], gr["g11"], gr["b2"], gr["g22"], gr["G12"], gr["v_min"], dv,
                    0.65, 1.35, alpha2_bounds[0], alpha2_bounds[1],
                )

            # Fast stationary composite evaluated on a 64-point qL grid in this knot's ratio range
            # (exact to <1e-5 since stationary composite is a smooth 1D function of qL!)
            if is_dark:
                s0 = re_mod.stationary_composite_profile(
                    np.zeros(1), g_grid, gr["b1"], gr["g11"], gr["b2"], gr["g22"], gr["G12"], gr["v_min"], dv
                )[0]
                st_m_k = np.full(len(idx_k), float(logsumexp(s0) - log_ng))
                st_p_k = np.full(len(idx_k), float(s0.max()))
                t1_m_val = float(logsumexp(s0) - log_ng)
            else:
                r_sub = ratio_draw[idx_k]
                r_grid = np.linspace(float(r_sub.min()), float(r_sub.max()), 32)
                raw_st_g = re_mod.stationary_composite_profile(
                    r_grid, g_grid, gr["b1"], gr["g11"], gr["b2"], gr["g22"], gr["G12"], gr["v_min"], dv,
                    alpha2_bounds=alpha2_bounds,
                )
                st_m_g = logsumexp(raw_st_g, axis=1) - log_ng
                st_p_g = raw_st_g.max(axis=1)
                st_m_k = np.interp(r_sub, r_grid, st_m_g)
                st_p_k = np.interp(r_sub, r_grid, st_p_g)
                s_t1 = re_mod.stationary_composite_profile(
                    np.zeros(1), g_grid, gr["b1"], gr["g11"], gr["b2"], gr["g22"], gr["G12"], gr["v_min"], dv
                )[0]
                t1_m_val = float(logsumexp(s_t1) - log_ng)

            b_m_k = logsumexp(raw_b, axis=1) - log_ng
            b_p_k = raw_b.max(axis=1)
            am = np.argmax(raw_b, axis=1)
            edge_any[idx_k] |= (am == 0) | (am == len(g_grid) - 1)

            # Weight contribution of knot k to each draw in idx_k
            wt_k = np.where(k_lo[idx_k] == k, w_lo[idx_k], w_hi[idx_k])
            bm[idx_k] += wt_k * b_m_k
            sm[idx_k] += wt_k * st_m_k
            tm[idx_k] += wt_k * t1_m_val
            bp[idx_k] += wt_k * b_p_k
            sp[idx_k] += wt_k * st_p_k

            del gr, raw_b

        bin_marg[ni] = bm
        stat_marg[ni] = sm
        t1_marg[ni] = tm
        bin_prof[ni] = bp
        stat_prof[ni] = sp
        print(f"    nuis {ni+1:02d}/{n_nuis} (R={R_eff:.0f}, vs={vs1:.0f}/{vs2:.0f}): {time.monotonic()-t_n:.1f}s", flush=True)

    out: dict[str, np.ndarray] = {"edge": edge_any}
    for tag, sel in [("nom", ~wide_mask), ("rot", np.ones(n_nuis, dtype=bool))]:
        if not np.any(sel):
            continue
        # Marginalize binary and matched null over the exact same nuisance prior
        b_m = logsumexp(bin_marg[sel], axis=0) - np.log(sel.sum())
        s_m = logsumexp(stat_marg[sel], axis=0) - np.log(sel.sum())
        t1_m = logsumexp(t1_marg[sel], axis=0) - np.log(sel.sum())
        out[f"dyn_{tag}"] = (b_m - s_m).astype(np.float32)
        out[f"vsT1_{tag}"] = (b_m - t1_m).astype(np.float32)
        out[f"dyn_prof_{tag}"] = (bin_prof[sel].max(axis=0) - stat_prof[sel].max(axis=0)).astype(np.float32)
        if ref_single_marg is not None:
            r_m = float(logsumexp(ref_single_marg[sel]) - np.log(sel.sum()))
            out[f"vsRef_{tag}"] = (b_m - r_m).astype(np.float32)
    gc.collect()
    return out


def validate_qknot_interp(z: pd.DataFrame, data: dict, wh: dict, grid: re_mod.PhoenixGrid, rel: re_mod.StellarRelations, g_grid: np.ndarray) -> dict:
    """Validate 10-knot linear interpolation against exact draw-by-draw templates on 24 draws across q."""
    rng = np.random.default_rng(211904757)
    pick = []
    for k in range(len(Q_KNOTS) - 1):
        cand = np.where((z["q"] >= Q_KNOTS[k]) & (z["q"] < Q_KNOTS[k + 1]) & np.isfinite(z["lw_primary"]))[0]
        pick.extend(rng.choice(cand, size=2, replace=False).tolist())
    ap = z.iloc[pick].reset_index(drop=True)
    v1_p, v2_p = re_mod.sb_phys.orbit_velocity(ap, data["t_bjd"], ap["split"].to_numpy())
    r_p = precompute_per_draw_qL(ap["q"].to_numpy(), rel, grid, mode="paired_blend_mam")

    # 10-knot linear interpolation
    nuis1 = [(11500.0, 0.0, 0.0)]
    interp_res = eval_scenario_qknots(
        ap, v1_p, v2_p, r_p, wh, grid, rel, g_grid, mode="paired_blend_mam",
        nuis_list=nuis1, wide_mask=np.array([False]),
    )

    # Exact per-draw templates
    lo_p = float(np.floor(min(v1_p.min(), v2_p.min()) + g_grid.min()) - 2.0)
    hi_p = float(np.ceil(max(v1_p.max(), v2_p.max()) + g_grid.max()) + 2.0)
    ex_dyn = np.zeros(len(ap))
    ex_t1 = np.zeros(len(ap))
    for i in range(len(ap)):
        par = rel.scenario_component_params(float(ap["q"].iloc[i]), grid, mode="paired_blend_mam")
        tw1, tf1, _ = grid.build_rvs_template(par["t1"], par["logg1"], par["feh"], R_eff=11500.0)
        tw2, tf2, _ = grid.build_rvs_template(par["t2"], par["logg2"], par["feh"], R_eff=11500.0)
        gr = re_mod.build_gram_unequal(wh, tw1, tf1, tw2, tf2, lo_p, hi_p, dv=1.0)
        rv = np.array([par["qL"]])
        rb = re_mod.fast_profiles_unequal(v1_p[i:i+1], v2_p[i:i+1], rv, g_grid, gr["b1"], gr["g11"], gr["b2"], gr["g22"], gr["G12"], gr["v_min"], 1.0)[0]
        rs = re_mod.stationary_composite_profile(rv, g_grid, gr["b1"], gr["g11"], gr["b2"], gr["g22"], gr["G12"], gr["v_min"], 1.0)[0]
        rt = re_mod.stationary_composite_profile(np.zeros(1), g_grid, gr["b1"], gr["g11"], gr["b2"], gr["g22"], gr["G12"], gr["v_min"], 1.0)[0]
        ex_dyn[i] = float(logsumexp(rb) - logsumexp(rs))
        ex_t1[i] = float(logsumexp(rb) - logsumexp(rt))
        del gr

    ed = interp_res["dyn_nom"] - ex_dyn
    et = interp_res["vsT1_nom"] - ex_t1
    out = {
        "n_test_draws": len(ap),
        "n_q_knots": len(Q_KNOTS),
        "dyn_rms": float(np.sqrt(np.mean(ed ** 2))),
        "dyn_max_abs": float(np.max(np.abs(ed))),
        "dyn_mean": float(np.mean(ed)),
        "vsT1_rms": float(np.sqrt(np.mean(et ** 2))),
        "vsT1_max_abs": float(np.max(np.abs(et))),
        "vsT1_mean": float(np.mean(et)),
    }
    print(
        f"10-knot linear interp validation (N={len(ap)}): "
        f"dyn RMS={out['dyn_rms']:.4f} (max={out['dyn_max_abs']:.4f}), "
        f"vsT1 RMS={out['vsT1_rms']:.4f} (max={out['vsT1_max_abs']:.4f})",
        flush=True,
    )
    return out


def compute_ref_single_marg(wh: dict, grid: re_mod.PhoenixGrid, g_grid: np.ndarray, nuis_list: list[tuple[float, float, float]]) -> np.ndarray:
    """Single-star reference marginal log-likelihood averaged over T0 in [3200..3600 K], [Fe/H] in [-0.5,-0.25,0.0]."""
    out = np.zeros(len(nuis_list), dtype=np.float64)
    log_ng = np.log(len(g_grid))
    for ni, (R_eff, vs1, _) in enumerate(nuis_list):
        vals = []
        for t0 in (3200.0, 3300.0, 3400.0, 3500.0, 3600.0):
            for z0 in (-0.5, -0.25, 0.0):
                tw, tf, _ = grid.build_rvs_template(t0, 5.0, z0, R_eff=R_eff, vsini_kms=vs1, flatten=True)
                hd, _ = re_mod.eval_single_star_profile(wh, tw, tf, g_grid)
                vals.append(float(logsumexp(hd) - log_ng))
        out[ni] = float(logsumexp(vals) - np.log(len(vals)))
    return out


def main() -> None:
    t0 = time.monotonic()
    grid = re_mod.PhoenixGrid()
    rel = re_mod.StellarRelations()
    data = re_mod.kr.load_rvs_dataset(ROOT)
    refs = re_mod.load_alternating_refs()
    g_grid = np.arange(-92.0, -28.01, 0.99)

    z = re_mod.sb_phys.posterior()
    z["mass"], z["split"], z["g"], z["gb"] = re_mod.sb_phys.photometry(z)
    print(f"Loaded posterior(): {z.shape}", flush=True)

    # Precompute exact orbital velocities for base (M1=0.3233) and blend (M1=split(q))
    v1_base, v2_base = [], []
    v1_split, v2_split = [], []
    for i in range(0, len(z), 4096):
        a = z.iloc[i:i + 4096]
        va, vb = re_mod.sb_phys.orbit_velocity(a, data["t_bjd"], a["mass"].to_numpy())
        v1_base.append(va); v2_base.append(vb)
        vc, vd = re_mod.sb_phys.orbit_velocity(a, data["t_bjd"], a["split"].to_numpy())
        v1_split.append(vc); v2_split.append(vd)
    v1_base = np.vstack(v1_base); v2_base = np.vstack(v2_base)
    v1_split = np.vstack(v1_split); v2_split = np.vstack(v2_split)

    wh_nom_p1 = re_mod.kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="nom", poly_deg=1)
    wh_hc_p3 = re_mod.kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="hi_corr", poly_deg=3)
    wh_diag_p1 = re_mod.kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="diag", poly_deg=1)

    # Validate 10-knot linear interpolation first
    val_qknot = validate_qknot_interp(z, data, wh_nom_p1, grid, rel, g_grid)
    (RES_DIR / "qknot_interp_validation.json").write_text(json.dumps(val_qknot, indent=2) + "\n")

    nuis_12 = [(R, v, v) for R in (8500.0, 10000.0, 11500.0, 12500.0) for v in (0.0, 10.0, 25.0)]
    wide_12 = np.array([v > 10.0 for (_, v, _) in nuis_12], dtype=bool)
    nuis_act = [(R, v, max(v, 20.0)) for R in (8500.0, 10000.0, 11500.0, 12500.0) for v in (0.0, 10.0, 25.0)]
    wide_act = np.array([v > 10.0 for (_, v, _) in nuis_act], dtype=bool)
    nuis_metal = [(R, v, v) for R in (8500.0, 10000.0, 11500.0, 12500.0) for v in (0.0, 10.0, 25.0, 30.0)]
    wide_metal = np.array([v > 10.0 for (_, v, _) in nuis_metal], dtype=bool)

    ref_nom_p1 = compute_ref_single_marg(wh_nom_p1, grid, g_grid, nuis_12)
    q_arr = z["q"].to_numpy(dtype=np.float64)

    cols: dict[str, np.ndarray] = {}
    qL_base = precompute_per_draw_qL(q_arr, rel, grid, "paired_base")
    qL_blend = precompute_per_draw_qL(q_arr, rel, grid, "paired_blend")
    qL_cool = precompute_per_draw_qL(q_arr, rel, grid, "paired_blend_mam")
    qL_3200 = precompute_per_draw_qL(q_arr, rel, grid, "paired_cool3200")
    cols["qL_rvs_base"] = qL_base.astype(np.float32)
    cols["qL_rvs_cool"] = qL_cool.astype(np.float32)

    edge_all = np.zeros(len(z), dtype=bool)

    # 1. paired_base (M1=0.3233, T1=3460 K, cooler T2, [Fe/H]=-0.21)
    print("\n[1/9] paired_base (M1=0.3233, T1=3460K, cooler T2) ...", flush=True)
    r = eval_scenario_qknots(z, v1_base, v2_base, qL_base, wh_nom_p1, grid, rel, g_grid, "paired_base", nuis_12, wide_12, ref_single_marg=ref_nom_p1)
    cols["pbase_dyn_nom"] = r["dyn_nom"]; cols["pbase_dyn_rot"] = r["dyn_rot"]
    cols["pbase_vsT1_nom"] = r["vsT1_nom"]; cols["pbase_vsT1_rot"] = r["vsT1_rot"]
    cols["pbase_vsRef_nom"] = r["vsRef_nom"]; edge_all |= r["edge"]

    # 2. paired_blend (M1=split(q), metal-poor sed211 Teff ~3500K, cooler T2)
    print("\n[2/9] paired_blend (M1=split, metal-poor sed211 T1~3500K, cooler T2) ...", flush=True)
    r = eval_scenario_qknots(z, v1_split, v2_split, qL_blend, wh_nom_p1, grid, rel, g_grid, "paired_blend", nuis_12, wide_12, ref_single_marg=ref_nom_p1)
    cols["pblend_dyn_nom"] = r["dyn_nom"]; cols["pblend_dyn_rot"] = r["dyn_rot"]
    cols["pblend_vsT1_nom"] = r["vsT1_nom"]; cols["pblend_vsRef_nom"] = r["vsRef_nom"]; edge_all |= r["edge"]

    # 3. paired_blend_mam (M1=split(q), flux-conserving COOLER primary 3337->3216K, T2 2769->3216K)
    print("\n[3/9] paired_blend_mam / pcool (M1=split, cooler primary 3337->3216K) ...", flush=True)
    r = eval_scenario_qknots(z, v1_split, v2_split, qL_cool, wh_nom_p1, grid, rel, g_grid, "paired_blend_mam", nuis_12, wide_12, ref_single_marg=ref_nom_p1)
    cols["pcool_dyn_nom"] = r["dyn_nom"]; cols["pcool_dyn_rot"] = r["dyn_rot"]
    cols["pcool_vsT1_nom"] = r["vsT1_nom"]; cols["pcool_vsRef_nom"] = r["vsRef_nom"]; edge_all |= r["edge"]

    # 4. paired_cool3200 (extreme cooler primary 3300->3200K, T2 2670->3200K, [Fe/H]=-0.35)
    print("\n[4/9] paired_cool3200 (extreme cool primary 3300->3200K) ...", flush=True)
    r = eval_scenario_qknots(z, v1_split, v2_split, qL_3200, wh_nom_p1, grid, rel, g_grid, "paired_cool3200", nuis_12, wide_12, ref_single_marg=ref_nom_p1)
    cols["p3200_dyn_nom"] = r["dyn_nom"]; cols["p3200_dyn_rot"] = r["dyn_rot"]
    cols["p3200_vsT1_nom"] = r["vsT1_nom"]; cols["p3200_vsRef_nom"] = r["vsRef_nom"]; edge_all |= r["edge"]

    # 5. cons_adv: Conservative adversarial envelope (pcool, poly_deg=3, cov_hi_corr, secondary CaII infill=0.30, full R & vsini<=25)
    print("\n[5/9] cons_adv (conservative envelope: pcool + poly3 + hi_corr + inf2=0.30 + rot25) ...", flush=True)
    r = eval_scenario_qknots(z, v1_split, v2_split, qL_cool, wh_hc_p3, grid, rel, g_grid, "paired_blend_mam", nuis_12, wide_12, infill2=0.30)
    cols["cons_adv_dyn"] = r["dyn_rot"]; cols["cons_adv_vsT1"] = r["vsT1_rot"]
    cols["cons_adv_prof"] = r["dyn_prof_rot"]; edge_all |= r["edge"]

    # 6. fail_act: Severe activity + variable line-ratio + differential rotation failure mode
    print("\n[6/9] fail_act (severe activity inf1=0.25/inf2=0.70 + alpha2 free + diff-rot + poly3 + hi_corr) ...", flush=True)
    r = eval_scenario_qknots(
        z, v1_split, v2_split, qL_cool, wh_hc_p3, grid, rel, g_grid, "paired_blend_mam",
        nuis_act, wide_act, infill1=0.25, infill2=0.70, alpha2_bounds=(0.30, 1.70),
    )
    cols["fail_act_dyn"] = r["dyn_rot"]; cols["fail_act_vsT1"] = r["vsT1_rot"]; edge_all |= r["edge"]

    # 7. fail_dark: Complete secondary line-erasure / dark-secondary failure mode (qL=0, M1=split, pcool, poly3, hi_corr)
    print("\n[7/9] fail_dark (dark secondary qL=0, pure SB1 primary reflex at M1=split, poly3 + hi_corr) ...", flush=True)
    r = eval_scenario_qknots(z, v1_split, v2_split, np.zeros_like(qL_cool), wh_hc_p3, grid, rel, g_grid, "paired_blend_mam", nuis_12, wide_12)
    cols["fail_dark_dyn"] = r["dyn_rot"]; edge_all |= r["edge"]

    # 8. fail_metal: Metal-rich [Fe/H]=0.0 + unflattened TiO slope + poly3 + hi_corr + vsini<=30
    print("\n[8/9] fail_metal (pcool [Fe/H]=0.0 + unflattened TiO + poly3 + hi_corr + rot30) ...", flush=True)
    qL_cool_z0 = precompute_per_draw_qL(q_arr, rel, grid, "paired_blend_mam", feh_override=0.0)
    r = eval_scenario_qknots(
        z, v1_split, v2_split, qL_cool_z0, wh_hc_p3, grid, rel, g_grid, "paired_blend_mam",
        nuis_metal, wide_metal, feh_override=0.0, flatten=False,
    )
    cols["fail_metal_dyn"] = r["dyn_rot"]; edge_all |= r["edge"]

    # 9. fail_diag: Diagonal covariance with rvs211 g_cal=1.455 inflation on pcool + rot25
    print("\n[9/9] fail_diag (diagonal cov g_cal=1.455 on pcool + rot25) ...", flush=True)
    r = eval_scenario_qknots(z, v1_split, v2_split, qL_cool, wh_diag_p1, grid, rel, g_grid, "paired_blend_mam", nuis_12, wide_12)
    cols["fail_diag_dyn"] = r["dyn_rot"]; edge_all |= r["edge"]

    cols["edge_any"] = edge_all

    # Save matched per-draw parquet table (1-to-1 with epic211_sb_physics.posterior())
    out_df = pd.concat([z[["group", "seed", "sample"]].reset_index(drop=True), pd.DataFrame(cols)], axis=1)
    pq_path = RES_DIR / "values_rvsgrid.parquet"
    out_df.to_parquet(pq_path, index=False, compression="zstd")
    print(f"\nSaved {pq_path} ({pq_path.stat().st_size / 1e6:.2f} MB), edge_any count={int(edge_all.sum())}", flush=True)

    # Also include saved 3500K-both parent references (values_base & values_blend) in the summary comparison!
    vb = pd.read_parquet(ROOT / "external_pixels/211904757/eb_joint/values_base.parquet")
    vl = pd.read_parquet(ROOT / "external_pixels/211904757/eb_joint/values_blend.parquet")
    eval_cols = [
        ("parent_3500_base_nom", vb["spec_base_nom"].to_numpy()),
        ("parent_3500_blend_nom", vl["spec_blend_nom"].to_numpy()),
        ("parent_3500_blend_rot", vl["spec_blend_rot"].to_numpy()),
    ] + [(k, cols[k].astype(np.float64)) for k in cols if k not in ("qL_rvs_base", "qL_rvs_cool", "edge_any")]

    all_rows = []
    qbin_rows = []
    key_cases = ["primary", "pdc", "horne", "sff"]
    q_bins = [(0.30, 0.45), (0.45, 0.65), (0.65, 0.85), (0.85, 0.95), (0.95, 1.001)]
    for mname, vec in eval_cols:
        tab = re_mod.summarize_conditional_lr(z, vec, refs)
        tab.insert(0, "model", mname)
        all_rows.append(tab)
        # q-bin breakdown for key cases
        for case in key_cases:
            x = z["lw_" + case].to_numpy(dtype=np.float64)
            ok = np.isfinite(x)
            for qlo, qhi in q_bins:
                sel = ok & (q_arr >= qlo) & (q_arr < qhi)
                if not np.any(sel):
                    continue
                xg = x[sel]; add = vec[sel]
                # Conditional LR strictly inside this q-bin!
                ln_num = float(logsumexp(xg + add))
                ln_den = float(logsumexp(xg))
                w_phot = np.exp(xg - ln_den)
                w_post = np.exp((xg + add) - ln_num)
                qbin_rows.append({
                    "model": mname, "case": case, "q_lo": qlo, "q_hi": min(1.0, qhi),
                    "n_draws": int(sel.sum()),
                    "phot_mass_frac": float(np.exp(ln_den - logsumexp(x[ok]))),
                    "cond_lr_in_qbin": float(np.exp(ln_num - ln_den)),
                    "ln_cond_lr_in_qbin": float(ln_num - ln_den),
                    "ess_post": float(1.0 / np.sum(w_post * w_post)),
                })

    df_all = pd.concat(all_rows, ignore_index=True)
    df_all.to_csv(RES_DIR / "summary_26d_all_reductions.csv", index=False)
    df_qbin = pd.DataFrame(qbin_rows)
    df_qbin.to_csv(RES_DIR / "summary_26d_by_qbin.csv", index=False)

    print("\n=== SUMMARY: Conditional Spectral LR on primary & pdc (ALL 267,022 draws) ===", flush=True)
    piv_p = df_all[df_all["case"] == "primary"].set_index("model")
    piv_d = df_all[df_all["case"] == "pdc"].set_index("model")
    piv_h = df_all[df_all["case"] == "horne"].set_index("model")
    disp = pd.DataFrame({
        "primary_LR": piv_p["cond_lr"], "primary_SE": piv_p["cond_se"], "primary_ESS": piv_p["ess"],
        "pdc_LR": piv_d["cond_lr"], "pdc_SE": piv_d["cond_se"], "pdc_ESS": piv_d["ess"],
        "horne_LR": piv_h["cond_lr"], "horne_ESS": piv_h["ess"],
    })
    print(disp.round(4).to_string(), flush=True)

    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024)
    print(f"\nDone Step 4 in {(time.monotonic() - t0)/60:.2f} min, peak RSS={rss_mb:.1f} MB.", flush=True)


if __name__ == "__main__":
    main()
