#!/usr/bin/env python3
"""Stage B: Blind Out-of-Sample Evaluation on 8 Held-Out Audit Stars & Positive Controls.

Strictly verifies protocol.lock.json. Trains ONLY on the 14 frozen TRAIN stars and evaluates
with ZERO refitting on the 8 unseen AUDIT stars, 3 Gaia-resolved binaries, 4 high-RUWE/NSS stars,
and the in-cutout SE field star 660995879171405952. Target EPIC 211904757 is NEVER accessed.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
import astropy.units as u
from scipy.stats import chi2 as chi2_dist, shapiro

sys.path.insert(0, str(Path(__file__).resolve().parent))
from irpos_core import (
    IRPOS_ROOT,
    TARGET_CUTOUT_ORIGIN,
    TARGET_CUTOUT_PARITY,
    TARGET_FITS_PATH,
    calibrate_loo_floor_and_residuals,
    extract_sub_by_cut_parity,
    fit_4sub_hybrid_fixed_jit,
    fit_4sub_hybrid_with_cov,
    fit_star_moffat_4sub,
    hotelling_t2_crit,
    hotelling_t2_pval,
    load_cam3_context,
    match_parity_and_origin,
    match_star_to_gaia,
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


def build_star_record(row: pd.Series, ctx: dict) -> dict:
    sid = str(row["star_id"])
    assert sid != "EPIC_211904757", "BLINDING VIOLATION: Target accessed in Stage B!"
    g = match_star_to_gaia(row, ctx["gaia"])
    sub, sky, sky_rms = prep_substamp_from_full(ctx["stamps"][sid])
    mof4 = fit_star_moffat_4sub(sub, sky_rms)
    px_cut = int(round(float(row["cx_cutout"]) - (float(row["cx_stamp"]) - 60.0)))
    py_cut = int(round(float(row["cy_cutout"]) - (float(row["cy_stamp"]) - 60.0)))
    gcov = propagate_gaia_cov_2x2(g, ctx["dt_yr"], float(g["pf_ra"]), float(g["pf_dec"]))
    return {
        "star_id": sid,
        "role_source": str(row["role_source"]),
        "parent_cutout_epic": int(row["parent_cutout_epic"]),
        "source_id": int(g["source_id"]),
        "sub": sub,
        "sky": sky,
        "sky_rms": sky_rms,
        "moffat": mof4,
        "x_full": float(g["x_wcs"]),
        "y_full": float(g["y_wcs"]),
        "xi_gaia": float(g["xi_mas"]),
        "eta_gaia": float(g["eta_mas"]),
        "gaia_cov": gcov,
        "peak_snr": float(row["peak_snr"]),
        "bp_rp": float(row["bp_rp"]) if pd.notna(row["bp_rp"]) else 1.5,
        "j_minus_k": float(row["j_minus_k"]) if pd.notna(row["j_minus_k"]) else 0.6,
        "kmag_2mass": float(row["kmag_2mass"]) if pd.notna(row["kmag_2mass"]) else np.nan,
        "gmag": float(row["gmag"]) if pd.notna(row["gmag"]) else np.nan,
        "ruwe": float(row["ruwe"]) if pd.notna(row["ruwe"]) else np.nan,
        "nn_gaia_sep_as": float(row["nn_gaia_sep_as"]) if pd.notna(row["nn_gaia_sep_as"]) else np.nan,
        "px_cut": px_cut,
        "py_cut": py_cut,
    }


def main():
    lock = verify_irpos_lock()
    print(f"Verified protocol lock: {lock['protocol_sha256'][:16]}...")
    ctx = load_cam3_context()

    split_df = ctx["split_df"]
    train_df = split_df[split_df["split"] == "TRAIN"].copy().reset_index(drop=True)
    audit_df = split_df[split_df["split"] == "AUDIT"].copy().reset_index(drop=True)
    assert len(train_df) == 14 and len(audit_df) == 8

    # 1. Build Train items & strict Train-LOO Hybrid v1.1 + global jitter template
    train_items = [build_star_record(r, ctx) for _, r in train_df.iterrows()]
    for i, it in enumerate(train_items):
        others = [x for j, x in enumerate(train_items) if j != i]
        mod_loo = train_hybrid_psf_model(others, use_spatial=True, use_color=False)
        it["psf_loo"] = predict_hybrid_psf_at(mod_loo, it["x_full"], it["y_full"], it["bp_rp"])
        hres, _, _ = fit_4sub_hybrid_with_cov(it["sub"], it["sky_rms"], it["psf_loo"])
        it["dmap_cut"] = extract_sub_by_cut_parity(hres["state"], it["px_cut"], it["py_cut"])

    # Anchor parity to EPIC_211905604 (X0_cut = 0 KNOWN from NAXIS1 = 382)
    anc = [x for x in train_items if x["star_id"] == "EPIC_211905604"][0]
    xm_a = float(np.mean([v[1] for v in anc["dmap_cut"].values()]))
    ym_a = float(np.mean([v[2] for v in anc["dmap_cut"].values()]))
    anc_jit = {p: (anc["dmap_cut"][p][1] - xm_a, anc["dmap_cut"][p][2] - ym_a) for p in [(0, 0), (1, 0), (0, 1), (1, 1)]}

    for it in train_items:
        pm = match_parity_and_origin(it["dmap_cut"], it["x_full"], it["y_full"], anc_jit)
        it.update(pm)

    # Full Train-14 global jitter template (median across all 14 Train stars)
    global_jit_train14 = {
        fp: (
            float(np.median([o["full_sub"][fp][1] - o["X_mean"] for o in train_items])),
            float(np.median([o["full_sub"][fp][2] - o["Y_mean"] for o in train_items])),
        )
        for fp in [(0, 0), (1, 0), (0, 1), (1, 1)]
    }

    # Strict Train-LOO C3_hyb4_fixjit centroids
    for i, it in enumerate(train_items):
        others = [x for j, x in enumerate(train_items) if j != i]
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
        it["cov_phot_mas2"] = pix_cov_to_sky_mas2(ctx, it["x_full"], it["y_full"], cov_pix)
        it["cov_meas_mas2"] = it["cov_phot_mas2"] + it["gaia_cov"]

    # Calibrate Train-14 P2_quad plate & LOO empirical floor
    X_tr = np.array([it["X_c3"] for it in train_items])
    Y_tr = np.array([it["Y_c3"] for it in train_items])
    xi_w_tr, eta_w_tr = wcs_pix_to_tan_mas(ctx, X_tr, Y_tr)
    dxi_tr = np.array([it["xi_gaia"] for it in train_items]) - xi_w_tr
    deta_tr = np.array([it["eta_gaia"] for it in train_items]) - eta_w_tr
    A_tr = poly_design_matrix(X_tr, Y_tr, deg=2)
    cal_tr = calibrate_loo_floor_and_residuals(A_tr, dxi_tr, deta_tr, [it["cov_meas_mas2"] for it in train_items])

    print("\n=== TRAIN-14 STRICT LOO CALIBRATION (C3_hyb4_fixjit + P2_quad WLS, dof=8) ===")
    print(f"  Train-14 LOO RMS: ({cal_tr['rms_loo'][0]:.2f}, {cal_tr['rms_loo'][1]:.2f}) mas | "
          f"MAD: ({cal_tr['mad_loo'][0]:.2f}, {cal_tr['mad_loo'][1]:.2f}) mas")
    print(f"  Calibrated Train-14 floor: ({cal_tr['floor_xi']:.2f}, {cal_tr['floor_eta']:.2f}) mas, rho={cal_tr['rho_floor']:+.3f} "
          f"| boot84=({cal_tr['floor_xi_boot84']:.2f}, {cal_tr['floor_eta_boot84']:.2f}) mas")
    print(f"  Train-14 LOO d^2: median={cal_tr['median_d2']:.2f} (nom 1.39), mean={cal_tr['mean_d2']:.2f} (nom 2.00), max={cal_tr['max_d2']:.2f}")

    # Fit Train-14 linear pixel-shift model purely for safe plate-guided mod-2 integer unwrapping
    # (prevents -2 pix wrap in the SE quadrant where raw header x_wcs drifts past -1.0 pix!)
    A1_tr_unw = poly_design_matrix(
        np.array([it["x_full"] for it in train_items]),
        np.array([it["y_full"] for it in train_items]),
        deg=1,
    )
    bx_unw = np.linalg.lstsq(A1_tr_unw, np.array([it["X_mean"] - it["x_full"] for it in train_items]), rcond=None)[0]
    by_unw = np.linalg.lstsq(A1_tr_unw, np.array([it["Y_mean"] - it["y_full"] for it in train_items]), rcond=None)[0]

    # Train full Hybrid v1.1 PSF on all 14 Train stars for blind Audit & Positive evaluation
    psf_model_tr14 = train_hybrid_psf_model(train_items, use_spatial=True, use_color=False)

    # 2. BLIND EVALUATION ON 8 HELD-OUT AUDIT STARS (ZERO REFITTING!)
    audit_items = [build_star_record(r, ctx) for _, r in audit_df.iterrows()]
    audit_rows = []
    for it in audit_items:
        psf_p = predict_hybrid_psf_at(psf_model_tr14, it["x_full"], it["y_full"], it["bp_rp"])
        hres, _, _ = fit_4sub_hybrid_with_cov(it["sub"], it["sky_rms"], psf_p)
        dmap_cut = extract_sub_by_cut_parity(hres["state"], it["px_cut"], it["py_cut"])
        a1_u = poly_design_matrix(np.array([it["x_full"]]), np.array([it["y_full"]]), deg=1)[0]
        x_pred_pix = it["x_full"] + float(a1_u @ bx_unw)
        y_pred_pix = it["y_full"] + float(a1_u @ by_unw)
        pm = match_parity_and_origin(dmap_cut, x_pred_pix, y_pred_pix, global_jit_train14)
        it.update(pm)
        xc, yc, cov_pix, _ = fit_4sub_hybrid_fixed_jit(
            it["sub"], it["sky_rms"], psf_p, it["px_cut"], it["py_cut"], it["px0"], it["py0"], global_jit_train14
        )
        Xc = it["X0"] + it["px_cut"] + xc
        Yc = it["Y0"] + it["py_cut"] + yc
        cov_phot = pix_cov_to_sky_mas2(ctx, it["x_full"], it["y_full"], cov_pix)
        cov_meas = cov_phot + it["gaia_cov"]
        xi_w, eta_w = wcs_pix_to_tan_mas(ctx, np.array([Xc]), np.array([Yc]))
        a_row = poly_design_matrix(np.array([Xc]), np.array([Yc]), deg=2)[0]
        pr, cov_plate = predict_plate_2x2(cal_tr["plate_full"], a_row)
        # Signed offset: UKIRT_K_cal - Gaia_G
        d_xi = float(xi_w[0] + pr[0] - it["xi_gaia"])
        d_eta = float(eta_w[0] + pr[1] - it["eta_gaia"])
        cov_tot = cov_meas + cal_tr["cov_floor"] + cov_plate
        v = np.array([d_xi, d_eta])
        d2 = float(v @ np.linalg.inv(cov_tot) @ v)
        audit_rows.append({
            "star_id": it["star_id"],
            "source_id": it["source_id"],
            "x_full": it["x_full"],
            "y_full": it["y_full"],
            "bp_rp": it["bp_rp"],
            "peak_snr": it["peak_snr"],
            "X0": it["X0"],
            "Y0": it["Y0"],
            "px0": it["px0"],
            "py0": it["py0"],
            "par_rms_best": it["par_rms_best"],
            "par_rms_2nd": it["par_rms_2nd"],
            "d_xi_mas": d_xi,
            "d_eta_mas": d_eta,
            "sig_xi_mas": math.sqrt(cov_tot[0, 0]),
            "sig_eta_mas": math.sqrt(cov_tot[1, 1]),
            "sig_phot_xi": math.sqrt(cov_phot[0, 0]),
            "sig_plate_xi": math.sqrt(cov_plate[0, 0]),
            "sig_plate_eta": math.sqrt(cov_plate[1, 1]),
            "d2_tr14": d2,
            "mahal_sig": math.sqrt(d2),
            "p_hotelling_dof8": hotelling_t2_pval(d2, dof=8),
            "var_nonfloor_xi": cov_meas[0, 0] + cov_plate[0, 0],
            "var_nonfloor_eta": cov_meas[1, 1] + cov_plate[1, 1],
        })

    aud_df = pd.DataFrame(audit_rows)
    aud_rms_x = float(np.sqrt(np.mean(aud_df["d_xi_mas"] ** 2)))
    aud_rms_y = float(np.sqrt(np.mean(aud_df["d_eta_mas"] ** 2)))
    aud_mad_x = float(1.4826 * np.median(np.abs(aud_df["d_xi_mas"])))
    aud_mad_y = float(1.4826 * np.median(np.abs(aud_df["d_eta_mas"])))

    # Empirical Audit-8 required floor: solve mean(r^2 / (var_nonfloor + fl^2)) = 1.0
    def solve_audit_floor(r_arr, v_nf):
        if np.mean((r_arr ** 2) / np.maximum(v_nf, 1e-6)) <= 1.0:
            return 0.05
        lo, hi = 0.05, 50.0
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            if np.mean((r_arr ** 2) / (v_nf + mid ** 2)) > 1.0:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    fl_aud_x = solve_audit_floor(aud_df["d_xi_mas"].values, aud_df["var_nonfloor_xi"].values)
    fl_aud_y = solve_audit_floor(aud_df["d_eta_mas"].values, aud_df["var_nonfloor_eta"].values)

    print("\n=== STAGE B: BLIND HELD-OUT AUDIT RESULTS (N=8 UNSEEN STARS, ZERO REFITTING) ===")
    print(aud_df[["star_id", "x_full", "y_full", "bp_rp", "peak_snr", "par_rms_best", "par_rms_2nd",
                  "d_xi_mas", "d_eta_mas", "sig_xi_mas", "sig_eta_mas", "mahal_sig"]].to_string(index=False))
    print(f"  Audit-8 RMS: ({aud_rms_x:.2f}, {aud_rms_y:.2f}) mas | MAD: ({aud_mad_x:.2f}, {aud_mad_y:.2f}) mas")
    print(f"  Audit-8 mean bias: ({aud_df['d_xi_mas'].mean():+.2f} +/- {aud_df['d_xi_mas'].std(ddof=1)/math.sqrt(8):.2f}, "
          f"{aud_df['d_eta_mas'].mean():+.2f} +/- {aud_df['d_eta_mas'].std(ddof=1)/math.sqrt(8):.2f}) mas")
    print(f"  Audit-8 d^2 (using Train-14 floor): median={aud_df['d2_tr14'].median():.2f} (nom 1.39), "
          f"mean={aud_df['d2_tr14'].mean():.2f} (nom 2.00), max={aud_df['d2_tr14'].max():.2f} ({math.sqrt(aud_df['d2_tr14'].max()):.2f} sig)")
    print(f"  Audit-8 empirical required floor: ({fl_aud_x:.2f}, {fl_aud_y:.2f}) mas (vs Train-14: ({cal_tr['floor_xi']:.2f}, {cal_tr['floor_eta']:.2f}) mas)")
    # Red M-dwarf Audit subset
    aud_red = aud_df[aud_df["bp_rp"] >= 2.1]
    print(f"  Audit Red M-dwarfs (N={len(aud_red)}, BP-RP>=2.1): RMS=({np.sqrt(np.mean(aud_red['d_xi_mas']**2)):.2f}, "
          f"{np.sqrt(np.mean(aud_red['d_eta_mas']**2)):.2f}) mas | mean=({aud_red['d_xi_mas'].mean():+.2f}, {aud_red['d_eta_mas'].mean():+.2f}) mas")

    # 3. POSITIVE CONTROLS: 3 Gaia-Resolved Binaries + 4 High-RUWE / NSS Unsaturated Stars
    pos_ids = [
        "EPIC_211901735",          # 0.28" Gaia binary
        "EPIC_211892816",          # 0.81" Gaia binary
        "EPIC_211900225",          # 1.93" Gaia binary
        "EPIC_211900755",          # ruwe=5.83, nn=3.78"
        "FIELD_660995780388671488",# ruwe=2.93
        "FIELD_659494191102486912",# g4_nss=True (same cutout as 211901735!)
        "FIELD_660995642949720832",# g4_nss=True (same cutout as 211902425!)
    ]
    stars_all = ctx["stars_all"]
    gaia = ctx["gaia"]
    pos_rows = []
    # Also check known parent cutout origins from Train/Audit for shared-cutout positive controls!
    known_cut_origins = {}
    for it in train_items + audit_items:
        known_cut_origins[it["parent_cutout_epic"]] = ((it["X0"], it["Y0"]), (it["px0"], it["py0"]))

    print("\n=== POSITIVE CONTROLS: KNOWN GAIA-RESOLVED BINARIES & NSS/HIGH-RUWE STARS (BLIND TRAIN-14 MODEL) ===")
    for pid in pos_ids:
        row = stars_all[stars_all["star_id"] == pid].iloc[0]
        it = build_star_record(row, ctx)
        psf_p = predict_hybrid_psf_at(psf_model_tr14, it["x_full"], it["y_full"], it["bp_rp"])
        hres, _, _ = fit_4sub_hybrid_with_cov(it["sub"], it["sky_rms"], psf_p)
        dmap_cut = extract_sub_by_cut_parity(hres["state"], it["px_cut"], it["py_cut"])
        # Use shared cutout origin if another clean star is in the EXACT same cutout (e.g. 211901735 has 4 clean field stars!)
        fo, fp_forced = known_cut_origins.get(it["parent_cutout_epic"], (None, None))
        a1_u = poly_design_matrix(np.array([it["x_full"]]), np.array([it["y_full"]]), deg=1)[0]
        pm = match_parity_and_origin(
            dmap_cut, it["x_full"] + float(a1_u @ bx_unw), it["y_full"] + float(a1_u @ by_unw),
            global_jit_train14, forced_origin=fo, forced_parity=fp_forced
        )
        it.update(pm)
        xc, yc, cov_pix, _ = fit_4sub_hybrid_fixed_jit(
            it["sub"], it["sky_rms"], psf_p, it["px_cut"], it["py_cut"], it["px0"], it["py0"], global_jit_train14
        )
        Xc = it["X0"] + it["px_cut"] + xc
        Yc = it["Y0"] + it["py_cut"] + yc
        cov_phot = pix_cov_to_sky_mas2(ctx, it["x_full"], it["y_full"], cov_pix)
        cov_meas = cov_phot + (it["gaia_cov"] if np.all(np.isfinite(it["gaia_cov"])) else np.zeros((2, 2)))
        xi_w, eta_w = wcs_pix_to_tan_mas(ctx, np.array([Xc]), np.array([Yc]))
        a_row = poly_design_matrix(np.array([Xc]), np.array([Yc]), deg=2)[0]
        pr, cov_plate = predict_plate_2x2(cal_tr["plate_full"], a_row)
        d_xi = float(xi_w[0] + pr[0] - it["xi_gaia"])
        d_eta = float(eta_w[0] + pr[1] - it["eta_gaia"])
        cov_tot = cov_meas + cal_tr["cov_floor"] + cov_plate
        v = np.array([d_xi, d_eta])
        d2 = float(v @ np.linalg.inv(cov_tot) @ v)
        obs_sep_mas = math.hypot(d_xi, d_eta)
        obs_pa_deg = math.degrees(math.atan2(d_xi, d_eta)) % 360.0

        # Find nearest Gaia DR4 neighbor vector for resolved binaries!
        g_self = gaia[gaia["source_id"] == it["source_id"]].iloc[0]
        others_g = gaia[gaia["source_id"] != it["source_id"]]
        dxi_nn = others_g["xi_mas"].values - float(g_self["xi_mas"])
        deta_nn = others_g["eta_mas"].values - float(g_self["eta_mas"])
        seps_nn = np.hypot(dxi_nn, deta_nn)
        j_nn = int(np.argmin(seps_nn))
        nn_row = others_g.iloc[j_nn]
        nn_sep_as = float(seps_nn[j_nn] / 1000.0)
        nn_pa_deg = math.degrees(math.atan2(float(dxi_nn[j_nn]), float(deta_nn[j_nn]))) % 360.0
        nn_dg = float(nn_row["phot_g_mean_mag"] - g_self["phot_g_mean_mag"]) if pd.notna(nn_row["phot_g_mean_mag"]) else np.nan
        pa_diff = abs(((obs_pa_deg - nn_pa_deg + 180.0) % 360.0) - 180.0) if nn_sep_as < 5.0 else np.nan

        pos_rows.append({
            "star_id": pid,
            "source_id": it["source_id"],
            "origin_source": "SHARED_CLEAN_CUTOUT" if fo is not None else "SELF_PARITY",
            "nn_sep_as": nn_sep_as,
            "nn_pa_deg": nn_pa_deg,
            "nn_dG_mag": nn_dg,
            "ruwe": it["ruwe"],
            "peak_snr": it["peak_snr"],
            "d_xi_mas": d_xi,
            "d_eta_mas": d_eta,
            "obs_amp_mas": obs_sep_mas,
            "obs_pa_deg": obs_pa_deg,
            "pa_align_diff_deg": pa_diff,
            "sig_xi_mas": math.sqrt(cov_tot[0, 0]),
            "sig_eta_mas": math.sqrt(cov_tot[1, 1]),
            "mahal_sig": math.sqrt(d2),
        })
        print(f"  {pid:24s} ({'SHARED' if fo else 'SELF  '}): nn={nn_sep_as:5.2f}\" PA={nn_pa_deg:5.1f} dG={nn_dg:+5.2f} | "
              f"K-G=({d_xi:+7.1f},{d_eta:+7.1f}) mas ({obs_sep_mas:6.1f} mas, PA={obs_pa_deg:5.1f} deg, {math.sqrt(d2):5.1f} sig) | dPA={pa_diff}")

    # 4. In-Cutout Target-Frame SE Star 660995879171405952 (16.2" from Target, Target Masked!)
    with fits.open(TARGET_FITS_PATH, memmap=False) as hdul:
        tgt_img = hdul[1].data.astype(np.float64)
    tgt_img[228 - 30 : 228 + 31, 231 - 30 : 231 + 31] = np.nan
    g_se = gaia[gaia["source_id"] == 660995879171405952].iloc[0]
    x_se0, y_se0 = int(round(float(g_se["x_wcs"]) - TARGET_CUTOUT_ORIGIN[0])), int(round(float(g_se["y_wcs"]) - TARGET_CUTOUT_ORIGIN[1]))
    box = tgt_img[y_se0 - 6 : y_se0 + 7, x_se0 - 6 : x_se0 + 7]
    ry, rx = np.unravel_index(int(np.nanargmax(box)), box.shape)
    px_se, py_se = x_se0 - 6 + rx, y_se0 - 6 + ry
    se_stamp = tgt_img[py_se - 60 : py_se + 61, px_se - 60 : px_se + 61]
    sub_se, sky_se, sky_rms_se = prep_substamp_from_full(se_stamp)
    psf_se = predict_hybrid_psf_at(psf_model_tr14, float(g_se["x_wcs"]), float(g_se["y_wcs"]), float(g_se["bp_rp"]))
    xc_se, yc_se, cov_pix_se, _ = fit_4sub_hybrid_fixed_jit(
        sub_se, sky_rms_se, psf_se, px_se, py_se, TARGET_CUTOUT_PARITY[0], TARGET_CUTOUT_PARITY[1], global_jit_train14
    )
    X_se, Y_se = TARGET_CUTOUT_ORIGIN[0] + px_se + xc_se, TARGET_CUTOUT_ORIGIN[1] + py_se + yc_se
    cov_phot_se = pix_cov_to_sky_mas2(ctx, float(g_se["x_wcs"]), float(g_se["y_wcs"]), cov_pix_se)
    cov_gaia_se = propagate_gaia_cov_2x2(g_se, ctx["dt_yr"], float(g_se["pf_ra"]), float(g_se["pf_dec"]))
    xi_w_se, eta_w_se = wcs_pix_to_tan_mas(ctx, np.array([X_se]), np.array([Y_se]))
    a_se = poly_design_matrix(np.array([X_se]), np.array([Y_se]), deg=2)[0]
    pr_se, cov_plate_se = predict_plate_2x2(cal_tr["plate_full"], a_se)
    d_xi_se = float(xi_w_se[0] + pr_se[0] - float(g_se["xi_mas"]))
    d_eta_se = float(eta_w_se[0] + pr_se[1] - float(g_se["eta_mas"]))
    cov_tot_se = cov_phot_se + cov_gaia_se + cal_tr["cov_floor"] + cov_plate_se
    d2_se = float(np.array([d_xi_se, d_eta_se]) @ np.linalg.inv(cov_tot_se) @ np.array([d_xi_se, d_eta_se]))
    print(f"\n=== LOCAL IN-CUTOUT SE STAR 660995879171405952 (16.2\" from Target, Target Masked!) ===")
    print(f"  K-G = ({d_xi_se:+.2f} +/- {math.sqrt(cov_tot_se[0,0]):.2f}, {d_eta_se:+.2f} +/- {math.sqrt(cov_tot_se[1,1]):.2f}) mas "
          f"({math.sqrt(d2_se):.2f} sig; phot=({math.sqrt(cov_phot_se[0,0]):.2f},{math.sqrt(cov_phot_se[1,1]):.2f}) mas)")

    # Save Stage B outputs
    aud_df.to_csv(RES_DIR / "stageB_blind_audit8.csv", index=False)
    pd.DataFrame(pos_rows).to_csv(RES_DIR / "stageB_positive_controls.csv", index=False)
    summary = {
        "protocol_sha256": lock["protocol_sha256"],
        "train14_loo": {
            "rms_mas": list(cal_tr["rms_loo"]),
            "mad_mas": list(cal_tr["mad_loo"]),
            "floor_mas": [cal_tr["floor_xi"], cal_tr["floor_eta"]],
            "rho_floor": cal_tr["rho_floor"],
            "floor_boot84_mas": [cal_tr["floor_xi_boot84"], cal_tr["floor_eta_boot84"]],
            "median_d2": cal_tr["median_d2"],
            "mean_d2": cal_tr["mean_d2"],
            "max_d2": cal_tr["max_d2"],
        },
        "blind_audit8": {
            "rms_mas": [aud_rms_x, aud_rms_y],
            "mad_mas": [aud_mad_x, aud_mad_y],
            "mean_bias_mas": [float(aud_df["d_xi_mas"].mean()), float(aud_df["d_eta_mas"].mean())],
            "median_d2_tr14": float(aud_df["d2_tr14"].median()),
            "mean_d2_tr14": float(aud_df["d2_tr14"].mean()),
            "max_d2_tr14": float(aud_df["d2_tr14"].max()),
            "audit8_required_floor_mas": [fl_aud_x, fl_aud_y],
            "red_mdwarf_rms_mas": [float(np.sqrt(np.mean(aud_red["d_xi_mas"] ** 2))), float(np.sqrt(np.mean(aud_red["d_eta_mas"] ** 2)))],
        },
        "target_cutout_se_neighbor": {
            "source_id": 660995879171405952,
            "d_xi_mas": d_xi_se,
            "d_eta_mas": d_eta_se,
            "sig_xi_mas": math.sqrt(cov_tot_se[0, 0]),
            "sig_eta_mas": math.sqrt(cov_tot_se[1, 1]),
            "mahal_sig": math.sqrt(d2_se),
        },
    }
    (RES_DIR / "stageB_audit_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("\nSaved Stage B results to irpos211/results/stageB_*.{csv,json}")


if __name__ == "__main__":
    main()
