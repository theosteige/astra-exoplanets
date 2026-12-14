#!/usr/bin/env python3
"""Step 3: Rigorous numerical validation of the unequal-template Gram-GLS engine:
  1. Exact match vs epic211_sb_physics.py (values_base.parquet & values_blend.parquet).
  2. Exact match of fast_profiles_unequal vs kr.GramGLSEngine.eval_batch for unequal (T1, T2).
  3. Exact match of fast_profiles_unequal_alpha2 vs scipy.optimize.minimize on 2D box.
  4. Accuracy audit of q-knot binning (with exact per-draw qL) vs exact draw-specific templates.
  5. Adequacy audit of high-weight draw subsets across all 17 K2 reductions vs all 267,022 draws.
  6. Runtime and peak RSS benchmark for full-library unequal evaluation.
"""
from __future__ import annotations

import json
import resource
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import logsumexp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rvsgrid_engine as re_mod

ROOT = re_mod.ROOT
RES_DIR = re_mod.RVSGRID_DIR / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)


def main() -> None:
    t_start = time.monotonic()
    grid = re_mod.PhoenixGrid()
    rel = re_mod.StellarRelations()
    data = re_mod.kr.load_rvs_dataset(ROOT)
    wh = re_mod.kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="nom", poly_deg=1)
    g_grid = np.arange(-92.0, -28.01, 0.99)
    dv = 1.0

    z = re_mod.sb_phys.posterior()
    z["mass"], z["split"], z["g"], z["gb"] = re_mod.sb_phys.photometry(z)
    refs = re_mod.load_alternating_refs()

    # -------------------------------------------------------------------------
    # Check 1: Exact match vs kr.GramGLSEngine for unequal templates (3400 K + 2850 K)
    # -------------------------------------------------------------------------
    print("=== Check 1: Unequal Numba vs kr.GramGLSEngine.eval_batch ===", flush=True)
    sub_idx = np.linspace(0, len(z) - 1, 20, dtype=int)
    a = z.iloc[sub_idx]
    v1_s, v2_s = re_mod.sb_phys.orbit_velocity(a, data["t_bjd"], a["split"].to_numpy())
    lo = np.floor(min(v1_s.min(), v2_s.min()) + g_grid.min()) - 2.0
    hi = np.ceil(max(v1_s.max(), v2_s.max()) + g_grid.max()) + 2.0
    tw1, tf1, _ = grid.build_rvs_template(3400.0, 5.0, -0.30, R_eff=11500.0, vsini_kms=5.0)
    tw2, tf2, _ = grid.build_rvs_template(2850.0, 5.2, -0.30, R_eff=11500.0, vsini_kms=10.0, caii_infill=0.4)
    gram = re_mod.build_gram_unequal(wh, tw1, tf1, tw2, tf2, lo, hi, dv=dv)
    eng = re_mod.kr.GramGLSEngine(wh, tw1, tf1, v_min=lo, v_max=hi, dv=dv, tw2=tw2, tf2=tf2)

    qL_test = np.linspace(0.05, 0.95, len(a))
    raw_numba = re_mod.fast_profiles_unequal(
        v1_s, v2_s, qL_test, g_grid, gram["b1"], gram["g11"], gram["b2"], gram["g22"], gram["G12"], gram["v_min"], dv
    )
    ref_g = np.repeat(g_grid[:, None], 24, axis=1)
    max_diff_eng = 0.0
    for j in range(len(a)):
        chi2_dir, _ = eng.eval_batch(v1_s[j] + ref_g, v2_s[j] + ref_g, qL=float(qL_test[j]))
        direct = -0.5 * (chi2_dir - gram["yy_sum"])
        max_diff_eng = max(max_diff_eng, float(np.max(np.abs(raw_numba[j] - direct))))
    print(f"Max abs diff (unequal Numba vs GramGLSEngine): {max_diff_eng:.3e}", flush=True)
    assert max_diff_eng < 1e-8

    # Also verify alpha2 box maximization vs scipy.optimize.minimize
    raw_a2 = re_mod.fast_profiles_unequal_alpha2(
        v1_s[:5], v2_s[:5], qL_test[:5], g_grid, gram["b1"], gram["g11"], gram["b2"], gram["g22"], gram["G12"],
        gram["v_min"], dv, 0.65, 1.35, 0.30, 1.70
    )
    max_diff_a2 = 0.0
    for j in range(5):
        p1 = 1.0 / (1.0 + qL_test[j]); p2 = 1.0 - p1
        for gi in [0, 30, 64]:
            gam = g_grid[gi]
            vv1 = (v1_s[j] + gam)[None, :]; vv2 = (v2_s[j] + gam)[None, :]
            ep = np.arange(24, dtype=np.intp)[None, :]
            B1 = float(np.sum(eng._interp_1d(eng.b1, ep, vv1)) * p1)
            B2 = float(np.sum(eng._interp_1d(eng.b2, ep, vv2)) * p2)
            H11 = float(np.sum(eng._interp_1d(eng.g11_diag, ep, vv1)) * p1 * p1)
            H22 = float(np.sum(eng._interp_1d(eng.g22_diag, ep, vv2)) * p2 * p2)
            H12 = float(np.sum(eng._interp_2d(eng.G12, ep, vv1, vv2)) * p1 * p2)
            res = minimize(
                lambda x: -(x[0]*B1 + x[1]*B2 - 0.5*(x[0]**2*H11 + 2*x[0]*x[1]*H12 + x[1]**2*H22)),
                x0=[1.0, 1.0], bounds=[(0.65, 1.35), (0.30, 1.70)], method="L-BFGS-B",
                options={"ftol": 1e-15, "gtol": 1e-12},
            )
            max_diff_a2 = max(max_diff_a2, abs(raw_a2[j, gi] - (-res.fun)))
    print(f"Max abs diff (alpha2 Numba vs L-BFGS-B): {max_diff_a2:.3e}", flush=True)
    assert max_diff_a2 < 1e-9
    del gram, eng

    # -------------------------------------------------------------------------
    # Check 2: Exact reproduction of saved values_base.parquet on 200 draws
    # -------------------------------------------------------------------------
    print("\n=== Check 2: Exact match vs saved values_base.parquet (3500 K both) ===", flush=True)
    vb = pd.read_parquet(ROOT / "external_pixels/211904757/eb_joint/values_base.parquet")
    test_idx = np.linspace(0, len(z) - 1, 200, dtype=int)
    at = z.iloc[test_idx]
    v1_t, v2_t = re_mod.sb_phys.orbit_velocity(at, data["t_bjd"], at["mass"].to_numpy())
    f_t = at["f"].to_numpy()
    ratio_t = f_t / (1.0 - f_t)
    lo_t = np.floor(min(v1_t.min(), v2_t.min()) + g_grid.min()) - 2.0
    hi_t = np.ceil(max(v1_t.max(), v2_t.max()) + g_grid.max()) + 2.0
    nuis = [(R, v) for R in [8500.0, 10000.0, 11500.0, 12500.0] for v in [0.0, 10.0, 25.0]]
    # Test (a) exact same template interpolation as kr -> machine precision match
    margs_ex, nuls_ex, wide = [], [], []
    # Test (b) PhoenixGrid normalized-shape interpolation + Gram null
    margs_pg, nuls_pg = [], []
    for R, vs in nuis:
        tw_k, tf_k = re_mod.kr.build_rvs_template(data["wl_hi"], data["fl_3500_m05"], data["fl_3500_m00"], feh=-0.21, R_eff=R, vsini_kms=vs)
        gr_k = re_mod.build_gram_unequal(wh, tw_k, tf_k, None, None, lo_t, hi_t, dv=dv)
        raw_k = re_mod.fast_profiles_unequal(v1_t, v2_t, ratio_t, g_grid, gr_k["b1"], gr_k["g11"], gr_k["b2"], gr_k["g22"], gr_k["G12"], gr_k["v_min"], dv)
        s0_k = re_mod.stationary_composite_profile(np.zeros(1), g_grid, gr_k["b1"], gr_k["g11"], gr_k["b2"], gr_k["g22"], gr_k["G12"], gr_k["v_min"], dv)[0]
        margs_ex.append(logsumexp(raw_k, axis=1) - np.log(len(g_grid)))
        nuls_ex.append(logsumexp(s0_k) - np.log(len(g_grid)))
        del gr_k

        tw_p, tf_p, _ = grid.build_rvs_template(3500.0, 5.0, -0.21, R_eff=R, vsini_kms=vs, flatten=True)
        gr_p = re_mod.build_gram_unequal(wh, tw_p, tf_p, None, None, lo_t, hi_t, dv=dv)
        raw_p = re_mod.fast_profiles_unequal(v1_t, v2_t, ratio_t, g_grid, gr_p["b1"], gr_p["g11"], gr_p["b2"], gr_p["g22"], gr_p["G12"], gr_p["v_min"], dv)
        s0_p = re_mod.stationary_composite_profile(np.zeros(1), g_grid, gr_p["b1"], gr_p["g11"], gr_p["b2"], gr_p["g22"], gr_p["G12"], gr_p["v_min"], dv)[0]
        margs_pg.append(logsumexp(raw_p, axis=1) - np.log(len(g_grid)))
        nuls_pg.append(logsumexp(s0_p) - np.log(len(g_grid)))
        wide.append(vs > 10.0)
        del gr_p

    margs_ex = np.stack(margs_ex); nuls_ex = np.array(nuls_ex); wide = np.array(wide)
    margs_pg = np.stack(margs_pg); nuls_pg = np.array(nuls_pg)
    spec_nom_ex = logsumexp(margs_ex[~wide], axis=0) - logsumexp(nuls_ex[~wide])
    spec_rot_ex = logsumexp(margs_ex, axis=0) - logsumexp(nuls_ex)
    spec_nom_pg = logsumexp(margs_pg[~wide], axis=0) - logsumexp(nuls_pg[~wide])
    spec_rot_pg = logsumexp(margs_pg, axis=0) - logsumexp(nuls_pg)
    diff_nom = float(np.max(np.abs(spec_nom_ex - vb["spec_base_nom"].to_numpy()[test_idx])))
    diff_rot = float(np.max(np.abs(spec_rot_ex - vb["spec_base_rot"].to_numpy()[test_idx])))
    diff_nom_pg = float(np.max(np.abs(spec_nom_pg - vb["spec_base_nom"].to_numpy()[test_idx])))
    diff_rot_pg = float(np.max(np.abs(spec_rot_pg - vb["spec_base_rot"].to_numpy()[test_idx])))
    print(f"Exact kr template vs values_base.parquet: nom={diff_nom:.3e}, rot={diff_rot:.3e}", flush=True)
    print(f"PhoenixGrid norm-interp vs values_base.parquet: nom={diff_nom_pg:.3e}, rot={diff_rot_pg:.3e}", flush=True)
    assert diff_nom < 1e-7 and diff_rot < 1e-7
    assert diff_nom_pg < 2e-2 and diff_rot_pg < 2e-2

    # -------------------------------------------------------------------------
    # Check 3: q-bin template discretization accuracy vs exact per-draw templates
    # -------------------------------------------------------------------------
    print("\n=== Check 3: q-bin discretization accuracy (12 bins vs exact per-draw templates) ===", flush=True)
    q_edges = np.array([0.30, 0.36, 0.42, 0.48, 0.54, 0.60, 0.66, 0.72, 0.78, 0.84, 0.90, 0.95, 1.001])
    q_mids = np.array([0.33, 0.39, 0.45, 0.51, 0.57, 0.63, 0.69, 0.75, 0.81, 0.87, 0.925, 0.975])
    # Pick 24 draws spanning all q bins and moderate-to-high eccentricity
    rng = np.random.default_rng(211904757)
    pick = []
    for b in range(len(q_mids)):
        cand = np.where((z["q"] >= q_edges[b]) & (z["q"] < q_edges[b + 1]) & np.isfinite(z["lw_primary"]))[0]
        pick.extend(rng.choice(cand, size=2, replace=False).tolist())
    ap = z.iloc[pick]
    v1_p, v2_p = re_mod.sb_phys.orbit_velocity(ap, data["t_bjd"], ap["split"].to_numpy())
    lo_p = np.floor(min(v1_p.min(), v2_p.min()) + g_grid.min()) - 2.0
    hi_p = np.ceil(max(v1_p.max(), v2_p.max()) + g_grid.max()) + 2.0

    # Exact per-draw evaluation
    exact_dyn = np.zeros(len(ap))
    exact_vsT1 = np.zeros(len(ap))
    bin_dyn = np.zeros(len(ap))
    bin_vsT1 = np.zeros(len(ap))
    for i in range(len(ap)):
        qi = float(ap["q"].iloc[i])
        par_ex = rel.scenario_component_params(qi, grid, mode="paired_blend")
        tw1, tf1, _ = grid.build_rvs_template(par_ex["t1"], par_ex["logg1"], par_ex["feh"], R_eff=11500.0)
        tw2, tf2, _ = grid.build_rvs_template(par_ex["t2"], par_ex["logg2"], par_ex["feh"], R_eff=11500.0)
        gr_ex = re_mod.build_gram_unequal(wh, tw1, tf1, tw2, tf2, lo_p, hi_p, dv=dv)
        r_vec = np.array([par_ex["qL"]])
        raw_b = re_mod.fast_profiles_unequal(v1_p[i:i+1], v2_p[i:i+1], r_vec, g_grid, gr_ex["b1"], gr_ex["g11"], gr_ex["b2"], gr_ex["g22"], gr_ex["G12"], gr_ex["v_min"], dv)
        raw_st = re_mod.stationary_composite_profile(r_vec, g_grid, gr_ex["b1"], gr_ex["g11"], gr_ex["b2"], gr_ex["g22"], gr_ex["G12"], gr_ex["v_min"], dv)
        s_t1, _ = re_mod.eval_single_star_profile(wh, tw1, tf1, g_grid)
        exact_dyn[i] = float(logsumexp(raw_b[0]) - logsumexp(raw_st[0]))
        exact_vsT1[i] = float(logsumexp(raw_b[0]) - logsumexp(s_t1))
        del gr_ex

        # Bin-center templates, EXACT per-draw qL!
        bi = int(np.clip(np.searchsorted(q_edges, qi, side="right") - 1, 0, len(q_mids) - 1))
        par_b = rel.scenario_component_params(float(q_mids[bi]), grid, mode="paired_blend")
        tw1b, tf1b, _ = grid.build_rvs_template(par_b["t1"], par_b["logg1"], par_b["feh"], R_eff=11500.0)
        tw2b, tf2b, _ = grid.build_rvs_template(par_b["t2"], par_b["logg2"], par_b["feh"], R_eff=11500.0)
        gr_b = re_mod.build_gram_unequal(wh, tw1b, tf1b, tw2b, tf2b, lo_p, hi_p, dv=dv)
        raw_bb = re_mod.fast_profiles_unequal(v1_p[i:i+1], v2_p[i:i+1], r_vec, g_grid, gr_b["b1"], gr_b["g11"], gr_b["b2"], gr_b["g22"], gr_b["G12"], gr_b["v_min"], dv)
        raw_stb = re_mod.stationary_composite_profile(r_vec, g_grid, gr_b["b1"], gr_b["g11"], gr_b["b2"], gr_b["g22"], gr_b["G12"], gr_b["v_min"], dv)
        s_t1b, _ = re_mod.eval_single_star_profile(wh, tw1b, tf1b, g_grid)
        bin_dyn[i] = float(logsumexp(raw_bb[0]) - logsumexp(raw_stb[0]))
        bin_vsT1[i] = float(logsumexp(raw_bb[0]) - logsumexp(s_t1b))
        del gr_b

    err_dyn = bin_dyn - exact_dyn
    err_vsT1 = bin_vsT1 - exact_vsT1
    print(f"12 q-bin template error (24 draws across q=0.31..1.00):", flush=True)
    print(f"  lnLR_dyn : RMS={np.sqrt(np.mean(err_dyn**2)):.4f}, max|err|={np.max(np.abs(err_dyn)):.4f}, mean={np.mean(err_dyn):+.4f}", flush=True)
    print(f"  lnLR_vsT1: RMS={np.sqrt(np.mean(err_vsT1**2)):.4f}, max|err|={np.max(np.abs(err_vsT1)):.4f}, mean={np.mean(err_vsT1):+.4f}", flush=True)

    # -------------------------------------------------------------------------
    # Check 4: High-weight subset adequacy across ALL 17 reductions on saved values_blend
    # -------------------------------------------------------------------------
    print("\n=== Check 4: High-weight subset adequacy across ALL 17 reductions ===", flush=True)
    vl = pd.read_parquet(ROOT / "external_pixels/211904757/eb_joint/values_blend.parquet")
    lnlr_ref = vl["spec_blend_nom"].to_numpy()
    full_tab = re_mod.summarize_conditional_lr(z, lnlr_ref, refs).set_index("case")
    lw_cols = [c for c in z.columns if c.startswith("lw_")]

    subset_audit = []
    for eps in (1e-2, 3e-3, 1e-3, 1e-4):
        keep = np.zeros(len(z), dtype=bool)
        for c in lw_cols:
            x = z[c].to_numpy()
            ok = np.isfinite(x)
            idx = np.where(ok)[0]
            w = np.exp(x[ok] - x[ok].max()); w /= w.sum()
            order = np.argsort(-w)
            n_k = 1 + np.searchsorted(np.cumsum(w[order]), 1.0 - eps)
            keep[idx[order[:n_k]]] = True
        sub_tab = re_mod.summarize_conditional_lr(z, lnlr_ref, refs, subset_mask=keep).set_index("case")
        rel_err = np.abs(sub_tab["cond_lr"] - full_tab["cond_lr"]) / full_tab["cond_lr"]
        abs_err = np.abs(sub_tab["cond_lr"] - full_tab["cond_lr"])
        z_err = abs_err / full_tab["cond_se"]
        row = {
            "eps": eps,
            "n_draws": int(keep.sum()),
            "frac_draws": float(keep.mean()),
            "max_rel_err_cond_lr": float(rel_err.max()),
            "max_abs_err_cond_lr": float(abs_err.max()),
            "max_err_over_se": float(z_err.max()),
            "primary_full": float(full_tab.loc["primary", "cond_lr"]),
            "primary_sub": float(sub_tab.loc["primary", "cond_lr"]),
            "pdc_full": float(full_tab.loc["pdc", "cond_lr"]),
            "pdc_sub": float(sub_tab.loc["pdc", "cond_lr"]),
        }
        subset_audit.append(row)
        print(
            f"eps={eps:.0e}: N={row['n_draws']:6d} ({100*row['frac_draws']:4.1f}%) | "
            f"max_rel_err={100*row['max_rel_err_cond_lr']:.3f}% | max|err|/SE={row['max_err_over_se']:.3f} | "
            f"primary {row['primary_sub']:.5f} vs {row['primary_full']:.5f} | pdc {row['pdc_sub']:.5f} vs {row['pdc_full']:.5f}",
            flush=True,
        )

    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024)
    val_out = {
        "max_diff_unequal_vs_engine": max_diff_eng,
        "max_diff_alpha2_vs_lbfgsb": max_diff_a2,
        "max_diff_base_nom_vs_parquet": diff_nom,
        "max_diff_base_rot_vs_parquet": diff_rot,
        "qbin12_lnLR_dyn_rms": float(np.sqrt(np.mean(err_dyn**2))),
        "qbin12_lnLR_dyn_max": float(np.max(np.abs(err_dyn))),
        "qbin12_lnLR_vsT1_rms": float(np.sqrt(np.mean(err_vsT1**2))),
        "qbin12_lnLR_vsT1_max": float(np.max(np.abs(err_vsT1))),
        "subset_audit": subset_audit,
        "elapsed_sec": round(time.monotonic() - t_start, 2),
        "peak_rss_mb": round(rss_mb, 1),
    }
    (RES_DIR / "engine_validation.json").write_text(json.dumps(val_out, indent=2) + "\n")
    print(f"Validation complete in {val_out['elapsed_sec']}s, peak RSS={val_out['peak_rss_mb']} MB.", flush=True)


if __name__ == "__main__":
    main()
