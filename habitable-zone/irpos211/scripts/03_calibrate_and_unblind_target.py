#!/usr/bin/env python3
"""Stage C: Final All-22 Plate Calibration, Target Unblinding & 13-Variant Signed Sensitivity Matrix.

Verifies protocol.lock.json before touching EPIC 211904757. Exports all 22 strict-LOO controls,
target UKIRT K minus Gaia DR4 G offset + full 2x2 covariances, and all pre-registered sensitivity variants.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.stats import chi2 as chi2_dist, shapiro, spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
from irpos_core import (
    IRPOS_ROOT,
    TARGET_CUTOUT_ORIGIN,
    TARGET_CUTOUT_PARITY,
    calibrate_loo_floor_and_residuals,
    extract_sub_by_cut_parity,
    fit_4sub_hybrid_fixed_jit,
    fit_4sub_hybrid_with_cov,
    fit_plate_wls,
    fit_single_naive_moffat,
    fit_star_moffat_4sub,
    hotelling_t2_crit,
    hotelling_t2_pval,
    load_cam3_context,
    match_parity_and_origin,
    match_star_to_gaia,
    physical_zpn_predict,
    pix_cov_to_sky_mas2,
    poly_design_matrix,
    predict_hybrid_psf_at,
    predict_plate_2x2,
    prep_substamp_from_full,
    propagate_gaia_cov_2x2,
    train_hybrid_psf_model,
    verify_irpos_lock,
    wcs_pix_to_tan_mas,
)

RES_DIR = IRPOS_ROOT / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)


def build_star_item(row: pd.Series, ctx: dict) -> dict:
    sid = str(row["star_id"])
    g = match_star_to_gaia(row, ctx["gaia"])
    sub, sky, sky_rms = prep_substamp_from_full(ctx["stamps"][sid])
    mof4 = fit_star_moffat_4sub(sub, sky_rms)
    px_cut = int(round(float(row["cx_cutout"]) - (float(row["cx_stamp"]) - 60.0)))
    py_cut = int(round(float(row["cy_cutout"]) - (float(row["cy_stamp"]) - 60.0)))
    gcov = propagate_gaia_cov_2x2(g, ctx["dt_yr"], float(g["pf_ra"]), float(g["pf_dec"]))
    return {
        "star_id": sid,
        "split": str(row["split"]) if "split" in row.index else "TARGET",
        "role_source": str(row["role_source"]),
        "parent_cutout_epic": int(row["parent_cutout_epic"]),
        "source_id": int(g["source_id"]),
        "sub": sub,
        "sky": sky,
        "sky_rms": sky_rms,
        "moffat": mof4,
        "x_full": float(g["x_wcs"]),
        "y_full": float(g["y_wcs"]),
        "r_opt_pix": float(row["r_opt_pix"]),
        "xi_gaia": float(g["xi_mas"]),
        "eta_gaia": float(g["eta_mas"]),
        "gaia_cov": gcov,
        "peak_snr": float(row["peak_snr"]),
        "bp_rp": float(row["bp_rp"]),
        "j_minus_k": float(row["j_minus_k"]),
        "kmag_2mass": float(row["kmag_2mass"]),
        "gmag": float(row["gmag"]),
        "px_cut": px_cut,
        "py_cut": py_cut,
    }


def eval_variant(
    name: str,
    ref_items: list[dict],
    tgt_item: dict,
    ctx: dict,
    x_key: str,
    y_key: str,
    cov_key: str,
    deg: int = 2,
    color_key: str | None = None,
    huber: bool = False,
    ols: bool = False,
    floor_override: tuple[float, float, float] | None = None,
) -> tuple[dict, dict]:
    X = np.array([it[x_key] for it in ref_items], dtype=float)
    Y = np.array([it[y_key] for it in ref_items], dtype=float)
    xig = np.array([it["xi_gaia"] for it in ref_items], dtype=float)
    etag = np.array([it["eta_gaia"] for it in ref_items], dtype=float)
    xiw, etaw = wcs_pix_to_tan_mas(ctx, X, Y)
    dxi, deta = xig - xiw, etag - etaw
    covs = [it[cov_key] for it in ref_items]

    extra = None
    extra_t = None
    if color_key == "bp_rp":
        extra = [np.array([it["bp_rp"] - 1.5 for it in ref_items], dtype=float)]
        extra_t = [np.array([tgt_item["bp_rp"] - 1.5], dtype=float)]
    elif color_key == "j_minus_k":
        extra = [np.array([it["j_minus_k"] - 0.6 for it in ref_items], dtype=float)]
        extra_t = [np.array([tgt_item["j_minus_k"] - 0.6], dtype=float)]

    A = poly_design_matrix(X, Y, deg=deg, extra_cols=extra)
    cal = calibrate_loo_floor_and_residuals(A, dxi, deta, covs, huber=huber, ols=ols)

    if floor_override is not None:
        fx, fy, rf = floor_override
        var_mx = np.array([c[0, 0] for c in covs], dtype=float)
        var_my = np.array([c[1, 1] for c in covs], dtype=float)
        plate = fit_plate_wls(A, dxi, deta, var_mx, var_my, fx, fy, rf, huber=huber, ols=ols)
        cov_floor = np.array([[fx ** 2, rf * fx * fy], [rf * fx * fy, fy ** 2]], dtype=float)
    else:
        fx, fy, rf = cal["floor_xi"], cal["floor_eta"], cal["rho_floor"]
        plate = cal["plate_full"]
        cov_floor = cal["cov_floor"]

    # Evaluate target
    Xt = np.array([tgt_item[x_key]], dtype=float)
    Yt = np.array([tgt_item[y_key]], dtype=float)
    xiw_t, etaw_t = wcs_pix_to_tan_mas(ctx, Xt, Yt)
    at = poly_design_matrix(Xt, Yt, deg=deg, extra_cols=extra_t)[0]
    pr_t, cov_plate_t = predict_plate_2x2(plate, at)
    # Signed K minus Gaia offset: (xi_UKIRT_cal - xi_Gaia)
    d_xi = float(xiw_t[0] + pr_t[0] - tgt_item["xi_gaia"])
    d_eta = float(etaw_t[0] + pr_t[1] - tgt_item["eta_gaia"])
    cov_tot = tgt_item[cov_key] + cov_floor + cov_plate_t
    v = np.array([d_xi, d_eta])
    d2 = float(v @ np.linalg.inv(cov_tot) @ v)
    dof = len(ref_items) - A.shape[1]
    sig_x, sig_y = math.sqrt(cov_tot[0, 0]), math.sqrt(cov_tot[1, 1])
    rho_tot = float(cov_tot[0, 1] / (sig_x * sig_y))
    row = {
        "variant": name,
        "n_ref": len(ref_items),
        "p_per_axis": A.shape[1],
        "dof": dof,
        "loo_rms_xi_mas": cal["rms_loo"][0],
        "loo_rms_eta_mas": cal["rms_loo"][1],
        "loo_mad_xi_mas": cal["mad_loo"][0],
        "loo_mad_eta_mas": cal["mad_loo"][1],
        "floor_xi_mas": fx,
        "floor_eta_mas": fy,
        "rho_floor": rf,
        "d_xi_mas": d_xi,
        "d_eta_mas": d_eta,
        "amp_mas": math.hypot(d_xi, d_eta),
        "pa_deg": math.degrees(math.atan2(d_xi, d_eta)) % 360.0,
        "sig_xi_mas": sig_x,
        "sig_eta_mas": sig_y,
        "rho_tot": rho_tot,
        "sig_plate_xi_mas": math.sqrt(cov_plate_t[0, 0]),
        "sig_plate_eta_mas": math.sqrt(cov_plate_t[1, 1]),
        "d2": d2,
        "mahal_sig": math.sqrt(d2),
        "p_chi2": float(1.0 - chi2_dist.cdf(d2, df=2)),
        "p_hotelling": hotelling_t2_pval(d2, dof=dof),
        "ctrl_pct_le_target": float(100.0 * np.mean(cal["d2_loo"] <= d2)),
        "ctrl_max_d2": cal["max_d2"],
        "cov_tot_mas2": cov_tot.tolist(),
        "cov_plate_mas2": cov_plate_t.tolist(),
        "cov_floor_mas2": cov_floor.tolist(),
    }
    return row, cal


def main():
    lock = verify_irpos_lock()
    print(f"Verified protocol lock: {lock['protocol_sha256'][:16]}...")
    ctx = load_cam3_context()

    # Load Stage B Audit summary for Audit-floor record
    stageB = json.loads((RES_DIR / "stageB_audit_summary.json").read_text())

    clean_df = ctx["split_df"].copy().reset_index(drop=True)
    assert len(clean_df) == 22
    tgt_row = ctx["stars_all"][ctx["stars_all"]["star_id"] == "EPIC_211904757"].iloc[0]

    items = [build_star_item(r, ctx) for _, r in clean_df.iterrows()]
    tgt = build_star_item(tgt_row, ctx)

    # 1. Strict 22-star LOO Hybrid v1.1 PSF & 4-sublattice extraction for all 22 controls
    for i, it in enumerate(items):
        others = [x for j, x in enumerate(items) if j != i]
        mod_loo = train_hybrid_psf_model(others, use_spatial=True, use_color=False)
        it["psf_loo"] = predict_hybrid_psf_at(mod_loo, it["x_full"], it["y_full"], it["bp_rp"])
        hres, _, cov_pix_free = fit_4sub_hybrid_with_cov(it["sub"], it["sky_rms"], it["psf_loo"])
        it["dmap_cut"] = extract_sub_by_cut_parity(hres["state"], it["px_cut"], it["py_cut"])
        it["cov_free_mas2"] = pix_cov_to_sky_mas2(ctx, it["x_full"], it["y_full"], cov_pix_free) + it["gaia_cov"]
        # Moffat 4-sub and naive Moffat
        xm_n, ym_n, cov_nm = fit_single_naive_moffat(it["sub"], it["sky_rms"])
        it["naive_mof_xy"] = (xm_n, ym_n)
        it["cov_nm_mas2"] = pix_cov_to_sky_mas2(ctx, it["x_full"], it["y_full"], cov_nm) + it["gaia_cov"]

    # Anchor parity to EPIC_211905604 (X0=0 exact) -> Train-14 linear unwrap helper -> unwrap all 22
    anc = [x for x in items if x["star_id"] == "EPIC_211905604"][0]
    xma = float(np.mean([v[1] for v in anc["dmap_cut"].values()]))
    ym_a = float(np.mean([v[2] for v in anc["dmap_cut"].values()]))
    aj = {p: (anc["dmap_cut"][p][1] - xma, anc["dmap_cut"][p][2] - ym_a) for p in [(0, 0), (1, 0), (0, 1), (1, 1)]}
    tr_items = [x for x in items if x["split"] == "TRAIN"]
    for it in tr_items:
        it.update(match_parity_and_origin(it["dmap_cut"], it["x_full"], it["y_full"], aj))
    A1_tr = poly_design_matrix(np.array([it["x_full"] for it in tr_items]), np.array([it["y_full"] for it in tr_items]), deg=1)
    bx_unw = np.linalg.lstsq(A1_tr, np.array([it["X_mean"] - it["x_full"] for it in tr_items]), rcond=None)[0]
    by_unw = np.linalg.lstsq(A1_tr, np.array([it["Y_mean"] - it["y_full"] for it in tr_items]), rcond=None)[0]
    gj14 = {
        fp: (
            float(np.median([o["full_sub"][fp][1] - o["X_mean"] for o in tr_items])),
            float(np.median([o["full_sub"][fp][2] - o["Y_mean"] for o in tr_items])),
        )
        for fp in [(0, 0), (1, 0), (0, 1), (1, 1)]
    }

    for it in items:
        a1 = poly_design_matrix(np.array([it["x_full"]]), np.array([it["y_full"]]), deg=1)[0]
        it.update(match_parity_and_origin(it["dmap_cut"], it["x_full"] + float(a1 @ bx_unw), it["y_full"] + float(a1 @ by_unw), gj14))

    # Strict 22-star LOO C3_hyb4_fixjit centroids + Moffat-4 mean + Naive Moffat
    for i, it in enumerate(items):
        others = [x for j, x in enumerate(items) if j != i]
        gj_loo = {
            fp: (
                float(np.median([o["full_sub"][fp][1] - o["X_mean"] for o in others])),
                float(np.median([o["full_sub"][fp][2] - o["Y_mean"] for o in others])),
            )
            for fp in [(0, 0), (1, 0), (0, 1), (1, 1)]
        }
        xc, yc, cov_pix, _ = fit_4sub_hybrid_fixed_jit(
            it["sub"], it["sky_rms"], it["psf_loo"], it["px_cut"], it["py_cut"], it["px0"], it["py0"], gj_loo
        )
        it["X_c3"] = it["X0"] + it["px_cut"] + xc
        it["Y_c3"] = it["Y0"] + it["py_cut"] + yc
        it["cov_c3_mas2"] = pix_cov_to_sky_mas2(ctx, it["x_full"], it["y_full"], cov_pix) + it["gaia_cov"]
        it["X_free"] = it["X_mean"]
        it["Y_free"] = it["Y_mean"]
        it["X_mof4"] = it["X0"] + it["px_cut"] + float(np.mean([sf[1] for sf in it["moffat"]["sub_fits"]]))
        it["Y_mof4"] = it["Y0"] + it["py_cut"] + float(np.mean([sf[2] for sf in it["moffat"]["sub_fits"]]))
        it["X_nmof"] = it["X0"] + it["px_cut"] + it["naive_mof_xy"][0]
        it["Y_nmof"] = it["Y0"] + it["py_cut"] + it["naive_mof_xy"][1]

    # 2. Full 22-star PSF & global jitter template -> UNBLIND TARGET EPIC 211904757!
    psf_model_22 = train_hybrid_psf_model(items, use_spatial=True, use_color=False)
    gj22 = {
        fp: (
            float(np.median([o["full_sub"][fp][1] - o["X_mean"] for o in items])),
            float(np.median([o["full_sub"][fp][2] - o["Y_mean"] for o in items])),
        )
        for fp in [(0, 0), (1, 0), (0, 1), (1, 1)]
    }
    psf_t = predict_hybrid_psf_at(psf_model_22, tgt["x_full"], tgt["y_full"], tgt["bp_rp"])
    hres_t, _, cov_pix_free_t = fit_4sub_hybrid_with_cov(tgt["sub"], tgt["sky_rms"], psf_t)
    dmap_t = extract_sub_by_cut_parity(hres_t["state"], tgt["px_cut"], tgt["py_cut"])
    # Independently check target's OWN parity match vs locked SE/NE origin (166, 1463) & parity (0, 1)!
    a1_t = poly_design_matrix(np.array([tgt["x_full"]]), np.array([tgt["y_full"]]), deg=1)[0]
    pm_self_t = match_parity_and_origin(dmap_t, tgt["x_full"] + float(a1_t @ bx_unw), tgt["y_full"] + float(a1_t @ by_unw), gj22)
    pm_locked_t = match_parity_and_origin(
        dmap_t, tgt["x_full"], tgt["y_full"], gj22,
        forced_origin=TARGET_CUTOUT_ORIGIN, forced_parity=TARGET_CUTOUT_PARITY,
    )
    print("\n=== TARGET CUTOUT ORIGIN & PARITY SELF-CONSISTENCY CHECK ===")
    print(f"  SE/NE-locked origin: {TARGET_CUTOUT_ORIGIN}, parity: {TARGET_CUTOUT_PARITY}")
    print(f"  Target self-matched: ({pm_self_t['X0']}, {pm_self_t['Y0']}), parity: ({pm_self_t['px0']}, {pm_self_t['py0']}) "
          f"[rms_best={pm_self_t['par_rms_best']:.4f} vs 2nd={pm_self_t['par_rms_2nd']:.4f}]")
    assert (pm_self_t["X0"], pm_self_t["Y0"]) == TARGET_CUTOUT_ORIGIN, "Target origin mismatch!"
    assert (pm_self_t["px0"], pm_self_t["py0"]) == TARGET_CUTOUT_PARITY, "Target parity mismatch!"

    tgt.update(pm_locked_t)
    xc_t, yc_t, cov_pix_t, _ = fit_4sub_hybrid_fixed_jit(
        tgt["sub"], tgt["sky_rms"], psf_t, tgt["px_cut"], tgt["py_cut"], tgt["px0"], tgt["py0"], gj22
    )
    tgt["X_c3"] = tgt["X0"] + tgt["px_cut"] + xc_t
    tgt["Y_c3"] = tgt["Y0"] + tgt["py_cut"] + yc_t
    tgt["cov_phot_c3_mas2"] = pix_cov_to_sky_mas2(ctx, tgt["x_full"], tgt["y_full"], cov_pix_t)
    tgt["cov_c3_mas2"] = tgt["cov_phot_c3_mas2"] + tgt["gaia_cov"]
    tgt["X_free"], tgt["Y_free"] = tgt["X_mean"], tgt["Y_mean"]
    tgt["cov_free_mas2"] = pix_cov_to_sky_mas2(ctx, tgt["x_full"], tgt["y_full"], cov_pix_free_t) + tgt["gaia_cov"]
    tgt["X_mof4"] = tgt["X0"] + tgt["px_cut"] + float(np.mean([sf[1] for sf in tgt["moffat"]["sub_fits"]]))
    tgt["Y_mof4"] = tgt["Y0"] + tgt["py_cut"] + float(np.mean([sf[2] for sf in tgt["moffat"]["sub_fits"]]))
    xm_nt, ym_nt, cov_nmt = fit_single_naive_moffat(tgt["sub"], tgt["sky_rms"])
    tgt["X_nmof"], tgt["Y_nmof"] = tgt["X0"] + tgt["px_cut"] + xm_nt, tgt["Y0"] + tgt["py_cut"] + ym_nt
    tgt["cov_nm_mas2"] = pix_cov_to_sky_mas2(ctx, tgt["x_full"], tgt["y_full"], cov_nmt) + tgt["gaia_cov"]

    # 3. Evaluate Primary + All Pre-Registered Sensitivity Variants!
    variants = []
    v0, cal_v0 = eval_variant("V0_primary_all22", items, tgt, ctx, "X_c3", "Y_c3", "cov_c3_mas2", deg=2)
    variants.append(v0)

    # V0b: Conservative boot84 floor on All-22 P2_quad
    v0b, _ = eval_variant(
        "V0b_primary_cons_boot84", items, tgt, ctx, "X_c3", "Y_c3", "cov_c3_mas2", deg=2,
        floor_override=(cal_v0["floor_xi_boot84"], cal_v0["floor_eta_boot84"], cal_v0["rho_floor"]),
    )
    variants.append(v0b)

    # V1: Frozen Train-14 only (zero Audit stars in plate; re-evaluate target using Train-14 PSF & jitter too!)
    psf_14 = train_hybrid_psf_model(tr_items, use_spatial=True, use_color=False)
    psf_t14 = predict_hybrid_psf_at(psf_14, tgt["x_full"], tgt["y_full"], tgt["bp_rp"])
    xc_t14, yc_t14, cp_t14, _ = fit_4sub_hybrid_fixed_jit(
        tgt["sub"], tgt["sky_rms"], psf_t14, tgt["px_cut"], tgt["py_cut"], tgt["px0"], tgt["py0"], gj14
    )
    tgt14 = dict(tgt)
    tgt14["X_c3"], tgt14["Y_c3"] = tgt["X0"] + tgt["px_cut"] + xc_t14, tgt["Y0"] + tgt["py_cut"] + yc_t14
    tgt14["cov_c3_mas2"] = pix_cov_to_sky_mas2(ctx, tgt["x_full"], tgt["y_full"], cp_t14) + tgt["gaia_cov"]
    v1, cal_v1 = eval_variant("V1_train14_only", tr_items, tgt14, ctx, "X_c3", "Y_c3", "cov_c3_mas2", deg=2)
    variants.append(v1)

    # V2: Physical ZPN9 optical model on All-22
    X22 = np.array([it["X_c3"] for it in items]); Y22 = np.array([it["Y_c3"] for it in items])
    xig22 = np.array([it["xi_gaia"] for it in items]); etag22 = np.array([it["eta_gaia"] for it in items])
    rx_z9, ry_z9 = np.zeros(22), np.zeros(22)
    for i in range(22):
        m = np.arange(22) != i
        s9 = least_squares(lambda p: np.concatenate([xig22[m]-physical_zpn_predict(p,X22[m],Y22[m],ctx)[0], etag22[m]-physical_zpn_predict(p,X22[m],Y22[m],ctx)[1]]),
                           np.zeros(9), method="trf", x_scale="jac", xtol=1e-12, ftol=1e-12)
        xp, yp = physical_zpn_predict(s9.x, X22[i:i+1], Y22[i:i+1], ctx)
        rx_z9[i], ry_z9[i] = xp[0] - xig22[i], yp[0] - etag22[i]
    s9_full = least_squares(lambda p: np.concatenate([xig22-physical_zpn_predict(p,X22,Y22,ctx)[0], etag22-physical_zpn_predict(p,X22,Y22,ctx)[1]]),
                            np.zeros(9), method="trf", x_scale="jac", xtol=1e-12, ftol=1e-12)
    xp_t9, yp_t9 = physical_zpn_predict(s9_full.x, np.array([tgt["X_c3"]]), np.array([tgt["Y_c3"]]), ctx)
    d_xi_z9, d_eta_z9 = float(xp_t9[0] - tgt["xi_gaia"]), float(yp_t9[0] - tgt["eta_gaia"])
    rms_z9 = (float(np.sqrt(np.mean(rx_z9**2))), float(np.sqrt(np.mean(ry_z9**2))))
    d2_z9 = (d_xi_z9 / rms_z9[0])**2 + (d_eta_z9 / rms_z9[1])**2
    variants.append({
        "variant": "V2_zpn9_phys", "n_ref": 22, "p_per_axis": 4.5, "dof": 35,
        "loo_rms_xi_mas": rms_z9[0], "loo_rms_eta_mas": rms_z9[1],
        "loo_mad_xi_mas": float(1.4826*np.median(np.abs(rx_z9))), "loo_mad_eta_mas": float(1.4826*np.median(np.abs(ry_z9))),
        "floor_xi_mas": rms_z9[0], "floor_eta_mas": rms_z9[1], "rho_floor": 0.0,
        "d_xi_mas": d_xi_z9, "d_eta_mas": d_eta_z9, "amp_mas": math.hypot(d_xi_z9, d_eta_z9),
        "pa_deg": math.degrees(math.atan2(d_xi_z9, d_eta_z9)) % 360.0,
        "sig_xi_mas": rms_z9[0], "sig_eta_mas": rms_z9[1], "rho_tot": 0.0,
        "sig_plate_xi_mas": np.nan, "sig_plate_eta_mas": np.nan,
        "d2": d2_z9, "mahal_sig": math.sqrt(d2_z9),
        "p_chi2": float(1.0 - chi2_dist.cdf(d2_z9, df=2)), "p_hotelling": hotelling_t2_pval(d2_z9, dof=17),
        "ctrl_pct_le_target": float(100.0 * np.mean((rx_z9/rms_z9[0])**2 + (ry_z9/rms_z9[1])**2 <= d2_z9)),
        "ctrl_max_d2": float(np.max((rx_z9/rms_z9[0])**2 + (ry_z9/rms_z9[1])**2)),
        "cov_tot_mas2": [[rms_z9[0]**2, 0.0], [0.0, rms_z9[1]**2]],
        "cov_plate_mas2": [[np.nan, np.nan], [np.nan, np.nan]],
        "cov_floor_mas2": [[rms_z9[0]**2, 0.0], [0.0, rms_z9[1]**2]],
    })

    # V3: Cubic P3_cub on All-22 (captures 4-quadrant cubic distortion!) + V3b conservative boot84
    v3, cal_v3 = eval_variant("V3_poly3_cub", items, tgt, ctx, "X_c3", "Y_c3", "cov_c3_mas2", deg=3)
    variants.append(v3)
    v3b, _ = eval_variant(
        "V3b_poly3_cub_boot84", items, tgt, ctx, "X_c3", "Y_c3", "cov_c3_mas2", deg=3,
        floor_override=(cal_v3["floor_xi_boot84"], cal_v3["floor_eta_boot84"], cal_v3["rho_floor"]),
    )
    variants.append(v3b)

    # V4 & V5: Color terms (BP-RP and J-K) on P2_quad (and P3_cub+bprp!)
    v4, _ = eval_variant("V4_quad_bprp", items, tgt, ctx, "X_c3", "Y_c3", "cov_c3_mas2", deg=2, color_key="bp_rp")
    v5, _ = eval_variant("V5_quad_jmk", items, tgt, ctx, "X_c3", "Y_c3", "cov_c3_mas2", deg=2, color_key="j_minus_k")
    v4c, _ = eval_variant("V4b_cub_bprp", items, tgt, ctx, "X_c3", "Y_c3", "cov_c3_mas2", deg=3, color_key="bp_rp")
    variants.extend([v4, v5, v4c])

    # V6, V7, V8: Alternative centroid estimators
    v6, _ = eval_variant("V6_hyb4_free", items, tgt, ctx, "X_free", "Y_free", "cov_free_mas2", deg=2)
    v7, _ = eval_variant("V7_mof4_free", items, tgt, ctx, "X_mof4", "Y_mof4", "cov_free_mas2", deg=2)
    v8, _ = eval_variant("V8_naive_mof", items, tgt, ctx, "X_nmof", "Y_nmof", "cov_nm_mas2", deg=2)
    variants.extend([v6, v7, v8])

    # V9 & V10: Weighting variants (OLS, Huber-WLS)
    v9, _ = eval_variant("V9_ols_equal", items, tgt, ctx, "X_c3", "Y_c3", "cov_c3_mas2", deg=2, ols=True)
    v10, _ = eval_variant("V10_huber_wls", items, tgt, ctx, "X_c3", "Y_c3", "cov_c3_mas2", deg=2, huber=True)
    variants.extend([v9, v10])

    # V11: Leave-all-x<500-out edge extrapolation test (N=18 interior stars only!)
    in_items = [it for it in items if it["x_full"] >= 500.0]
    v11, _ = eval_variant("V11_leave_xlt500_out", in_items, tgt, ctx, "X_c3", "Y_c3", "cov_c3_mas2", deg=2)
    variants.append(v11)

    # V12: Leave far-SE corner star FIELD_659477354830726272 out (N=21, diagnostic for corner distortion sensitivity)
    no_se_items = [it for it in items if it["star_id"] != "FIELD_659477354830726272"]
    v12, _ = eval_variant("V12_no_se_corner_N21", no_se_items, tgt, ctx, "X_c3", "Y_c3", "cov_c3_mas2", deg=2)
    variants.append(v12)

    vdf = pd.DataFrame(variants)
    print("\n=== STAGE C: EPIC 211904757 UKIRT K MINUS GAIA DR4 G OFFSET & SENSITIVITY MATRIX ===")
    cols_show = ["variant", "n_ref", "dof", "floor_xi_mas", "floor_eta_mas", "d_xi_mas", "d_eta_mas",
                 "sig_xi_mas", "sig_eta_mas", "mahal_sig", "p_chi2", "p_hotelling", "ctrl_pct_le_target"]
    print(vdf[cols_show].to_string(index=False))

    # 4. Systematics & Normality Audit on All-22 LOO Controls (both P2_quad and P3_cub!)
    sys_audit = {}
    for mlabel, cal in [("P2_quad_all22", cal_v0), ("P3_cub_all22", cal_v3)]:
        zx = np.array([cal["rx_loo"][i] / math.sqrt(cal["cov_tot_loo"][i][0, 0]) for i in range(22)])
        zy = np.array([cal["ry_loo"][i] / math.sqrt(cal["cov_tot_loo"][i][1, 1]) for i in range(22)])
        sw_x = shapiro(zx); sw_y = shapiro(zy)
        sp_checks = {}
        vars_dict = {
            "x_full": np.array([it["x_full"] for it in items]),
            "y_full": np.array([it["y_full"] for it in items]),
            "r_opt_pix": np.array([it["r_opt_pix"] for it in items]),
            "bp_rp": np.array([it["bp_rp"] for it in items]),
            "j_minus_k": np.array([it["j_minus_k"] for it in items]),
            "peak_snr": np.array([it["peak_snr"] for it in items]),
            "x_mod2": np.array([it["X_c3"] % 2.0 for it in items]),
            "y_mod2": np.array([it["Y_c3"] % 2.0 for it in items]),
            "x_mod1": np.array([it["X_c3"] % 1.0 for it in items]),
            "y_mod1": np.array([it["Y_c3"] % 1.0 for it in items]),
        }
        for k, arr in vars_dict.items():
            r1, p1 = spearmanr(arr, zx); r2, p2 = spearmanr(arr, zy)
            sp_checks[k] = {"r_xi": float(r1), "p_xi": float(p1), "r_eta": float(r2), "p_eta": float(p2)}
        # Red M-dwarf subset (BP-RP >= 2.1, N=7)
        red_m = np.array([it["bp_rp"] >= 2.1 for it in items])
        sys_audit[mlabel] = {
            "shapiro_xi": {"W": float(sw_x.statistic), "p": float(sw_x.pvalue)},
            "shapiro_eta": {"W": float(sw_y.statistic), "p": float(sw_y.pvalue)},
            "red_mdwarf_N": int(red_m.sum()),
            "red_mdwarf_mean_mas": [float(np.mean(cal["rx_loo"][red_m])), float(np.mean(cal["ry_loo"][red_m]))],
            "red_mdwarf_rms_mas": [float(np.sqrt(np.mean(cal["rx_loo"][red_m]**2))), float(np.sqrt(np.mean(cal["ry_loo"][red_m]**2)))],
            "red_mdwarf_median_d2": float(np.median(cal["d2_loo"][red_m])),
            "spearman": sp_checks,
        }
        print(f"\n=== ALL-22 LOO SYSTEMATICS & NORMALITY AUDIT ({mlabel}) ===")
        print(f"  Shapiro-Wilk standardized LOO: xi W={sw_x.statistic:.4f} (p={sw_x.pvalue:.3f}) | eta W={sw_y.statistic:.4f} (p={sw_y.pvalue:.3f})")
        print(f"  Red M-dwarfs (N={red_m.sum()}, BP-RP>=2.1): mean=({sys_audit[mlabel]['red_mdwarf_mean_mas'][0]:+.2f}, "
              f"{sys_audit[mlabel]['red_mdwarf_mean_mas'][1]:+.2f}) mas, RMS=({sys_audit[mlabel]['red_mdwarf_rms_mas'][0]:.2f}, "
              f"{sys_audit[mlabel]['red_mdwarf_rms_mas'][1]:.2f}) mas, med_d2={sys_audit[mlabel]['red_mdwarf_median_d2']:.2f}")
        min_p = min(min(d["p_xi"], d["p_eta"]) for d in sp_checks.values())
        print(f"  Spearman checks across 10 covariates: min p = {min_p:.3f}")
        for k, d in sp_checks.items():
            if d["p_xi"] < 0.15 or d["p_eta"] < 0.15 or k in ("bp_rp", "j_minus_k", "x_mod2", "y_mod2"):
                print(f"    vs {k:10s}: xi r={d['r_xi']:+.3f} (p={d['p_xi']:.3f}) | eta r={d['r_eta']:+.3f} (p={d['p_eta']:.3f})")

    # 5. Export All-22 LOO table, Sensitivity Matrix, and Target Summary JSON
    ctrl_rows = []
    for i, it in enumerate(items):
        ct2 = cal_v0["cov_tot_loo"][i]
        ct3 = cal_v3["cov_tot_loo"][i]
        ctrl_rows.append({
            "star_id": it["star_id"],
            "split": it["split"],
            "source_id": it["source_id"],
            "x_full": it["x_full"],
            "y_full": it["y_full"],
            "r_opt_pix": it["r_opt_pix"],
            "bp_rp": it["bp_rp"],
            "j_minus_k": it["j_minus_k"],
            "kmag_2mass": it["kmag_2mass"],
            "peak_snr": it["peak_snr"],
            "X0": it["X0"],
            "Y0": it["Y0"],
            "px0": it["px0"],
            "py0": it["py0"],
            "X_c3": it["X_c3"],
            "Y_c3": it["Y_c3"],
            "q2_rx_loo_mas": cal_v0["rx_loo"][i],
            "q2_ry_loo_mas": cal_v0["ry_loo"][i],
            "q2_sig_xi_mas": math.sqrt(ct2[0, 0]),
            "q2_sig_eta_mas": math.sqrt(ct2[1, 1]),
            "q2_rho_loo": ct2[0, 1] / math.sqrt(ct2[0, 0] * ct2[1, 1]),
            "q2_d2_loo": cal_v0["d2_loo"][i],
            "c3_rx_loo_mas": cal_v3["rx_loo"][i],
            "c3_ry_loo_mas": cal_v3["ry_loo"][i],
            "c3_sig_xi_mas": math.sqrt(ct3[0, 0]),
            "c3_sig_eta_mas": math.sqrt(ct3[1, 1]),
            "c3_rho_loo": ct3[0, 1] / math.sqrt(ct3[0, 0] * ct3[1, 1]),
            "c3_d2_loo": cal_v3["d2_loo"][i],
        })
    pd.DataFrame(ctrl_rows).to_csv(RES_DIR / "all22_controls_loo.csv", index=False)
    vdf.drop(columns=["cov_tot_mas2", "cov_plate_mas2", "cov_floor_mas2"]).to_csv(
        RES_DIR / "target_sensitivity_variants.csv", index=False
    )

    # Save exact target & calibration bundle (including global jitter and PSF params for injection recovery!)
    summary = {
        "protocol_sha256": lock["protocol_sha256"],
        "epoch_jyr_tcb": ctx["geom"]["epoch_jyr_tcb"],
        "dt_yr_from_2017_5": ctx["geom"]["dt_yr_from_2017_5"],
        "zenith_dist_deg": ctx["geom"]["zenith_dist_deg"],
        "target_cutout_origin": list(TARGET_CUTOUT_ORIGIN),
        "target_cutout_parity": list(TARGET_CUTOUT_PARITY),
        "target_self_parity_check": {
            "X0": pm_self_t["X0"], "Y0": pm_self_t["Y0"],
            "px0": pm_self_t["px0"], "py0": pm_self_t["py0"],
            "par_rms_best": pm_self_t["par_rms_best"], "par_rms_2nd": pm_self_t["par_rms_2nd"],
        },
        "target_error_budget_mas": {
            "photon_c3": [math.sqrt(tgt["cov_phot_c3_mas2"][0, 0]), math.sqrt(tgt["cov_phot_c3_mas2"][1, 1])],
            "gaia_dr4_prop": [math.sqrt(tgt["gaia_cov"][0, 0]), math.sqrt(tgt["gaia_cov"][1, 1])],
            "primary_q2_floor": [cal_v0["floor_xi"], cal_v0["floor_eta"]],
            "primary_q2_plate": [v0["sig_plate_xi_mas"], v0["sig_plate_eta_mas"]],
            "primary_q2_total": [v0["sig_xi_mas"], v0["sig_eta_mas"]],
            "primary_q2_boot84_total": [v0b["sig_xi_mas"], v0b["sig_eta_mas"]],
            "cubic_c3_floor": [cal_v3["floor_xi"], cal_v3["floor_eta"]],
            "cubic_c3_plate": [v3["sig_plate_xi_mas"], v3["sig_plate_eta_mas"]],
            "cubic_c3_total": [v3["sig_xi_mas"], v3["sig_eta_mas"]],
            "cubic_c3_boot84_total": [v3b["sig_xi_mas"], v3b["sig_eta_mas"]],
        },
        "primary_all22_q2": v0,
        "primary_all22_q2_cons_boot84": v0b,
        "cubic_all22_c3": v3,
        "cubic_all22_c3_cons_boot84": v3b,
        "train14_only": v1,
        "hotelling_thresholds": {
            "dof16_2sig_fpf0455": hotelling_t2_crit(0.0455, 16),
            "dof16_3sig_fpf0027": hotelling_t2_crit(0.0027, 16),
            "dof12_2sig_fpf0455": hotelling_t2_crit(0.0455, 12),
            "dof12_3sig_fpf0027": hotelling_t2_crit(0.0027, 12),
            "chi2_2sig": float(chi2_dist.ppf(1.0 - 0.0455, df=2)),
            "chi2_3sig": float(chi2_dist.ppf(1.0 - 0.0027, df=2)),
            "ctrl_cons_q2_1p15max": max(hotelling_t2_crit(0.0027, 16), 1.15 * cal_v0["max_d2"]),
            "ctrl_cons_c3_1p15max": max(hotelling_t2_crit(0.0027, 12), 1.15 * cal_v3["max_d2"]),
        },
        "global_jit_all22_pix": {f"{k[0]}_{k[1]}": list(v) for k, v in gj22.items()},
        "systematics_audit": sys_audit,
        "stageB_audit_ref": stageB["blind_audit8"],
    }
    (RES_DIR / "target_irpos_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("\nSaved Stage C results to irpos211/results/{all22_controls_loo.csv, target_sensitivity_variants.csv, target_irpos_summary.json}")


if __name__ == "__main__":
    main()
