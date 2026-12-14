#!/usr/bin/env python3
"""Phase 4: Stage 2 Pre-Unblinding Execution on TIC 175264879 E_target.

REQUIRES verified Stage 1 lock AND Stage 2 lock (including SHA-256 verification of this
exact script, tess72_core.py, and calibration_summary.json) BEFORE unblinding E_target.

Uses ONLY relative paths. Never claims independent detection or validation.
"""
import datetime
import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

from tess72_core import (
    TARGET_TC_MED,
    TARGET_TIC,
    TESS72,
    bandpass_flux_ratio_scaling,
    build_spatial_masks,
    build_unit_template,
    evaluate_shifts,
    extract_flux_series,
    fit_window,
    inject_pixel_event,
    load_draws,
    load_tpf,
    mad,
    peak_rss_gib,
    sha256_file,
)

RECEIPTS_DIR = TESS72 / "receipts"
TABLES_DIR = TESS72 / "tables"
STAGE1_LOCK = RECEIPTS_DIR / "stage1_lock.json"
STAGE2_LOCK = RECEIPTS_DIR / "stage2_lock.json"

ALL_MODELS = [
    "M0_spoc",
    "M1_const",
    "M2_plane",
    "M2_plane_quad",
    "M3_quad2d",
    "M3_quad2d_quad",
    "M4_plane_bkgreg",
    "M5_psf_plane_quad",
    "M2_core_quad",
]
POSTERIOR_VARIANTS = ["posterior", "quadratic", "robust", "unclipped", "sff", "pdc"]


def utc_now() -> str:
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def check_disk_min_gib(min_gib: float = 12.5) -> float:
    free_gib = shutil.disk_usage(TESS72).free / (1024.0 ** 3)
    assert free_gib >= min_gib, f"Free disk {free_gib:.3f} GiB < {min_gib:.1f} GiB!"
    return free_gib


def verify_both_locks() -> tuple[dict, dict]:
    assert STAGE1_LOCK.exists(), "Stage 1 lock missing!"
    assert STAGE2_LOCK.exists(), "Stage 2 lock missing! Must lock before unblinding."
    l1 = json.loads(STAGE1_LOCK.read_bytes())
    l2 = json.loads(STAGE2_LOCK.read_bytes())

    for rel, info in l1["files"].items():
        p = (TESS72 / rel).resolve()
        assert p.exists(), f"Stage 1 locked file missing: {rel}"
        assert sha256_file(p) == info["sha256"], f"Stage 1 SHA mismatch: {rel}"

    for rel, info in l2["files"].items():
        p = (TESS72 / rel).resolve()
        assert p.exists(), f"Stage 2 locked file missing: {rel}"
        assert sha256_file(p) == info["sha256"], f"Stage 2 SHA mismatch: {rel}"

    assert l2["utc"] > l1["utc"], "Stage 2 lock timestamp must postdate Stage 1 lock!"
    return l1, l2


def main() -> None:
    check_disk_min_gib(12.5)
    l1, l2 = verify_both_locks()
    run_start = utc_now()
    assert run_start >= l2["utc"], "Unblinded run timestamp must not precede Stage 2 lock!"

    cal_summary = json.loads((TABLES_DIR / "calibration_summary.json").read_bytes())
    df_sel = pd.read_csv(TABLES_DIR / "calibration_model_selection.csv")
    primary_model = str(cal_summary["primary_model_selected"])
    locked_params = cal_summary["locked_noise_parameters"]
    crowdsap = float(locked_params["target_spoc_crowdsap"])
    k2_depth_mean = 1002.4495177716442
    k2_depth_sd = 105.5491003627457
    ex = 0.0013888888888889

    print(f"Verified Stage 1 ({l1['utc']}) and Stage 2 ({l2['utc']}) locks.", flush=True)
    print(f"Unblinding TIC {TARGET_TIC} E_target with locked primary model: {primary_model}", flush=True)

    # Load unblinded target TPF
    tpf = load_tpf(TARGET_TIC, blind_target_event=False)
    assert tpf["blinded_count"] == 0
    masks = build_spatial_masks(tpf)
    t_grid, t_sh, t_full = build_unit_template(TARGET_TC_MED, ex, "posterior")

    # Non-event shift grids for empirical tail p-values
    shifts_clean = np.concatenate([np.arange(3263.00, 3272.30, 0.04), np.arange(3276.10, 3285.10, 0.04)])
    shifts_stray = np.arange(3274.52, 3275.60, 0.02)

    # =========================================================================
    # 1. Measure Target Event Across Primary + All Diagnostic Models
    # =========================================================================
    model_results = []
    primary_lc = None
    primary_res = None

    for mname in ALL_MODELS:
        lc = extract_flux_series(tpf, masks, mname)
        ok = lc["q_ok"]
        t_arr, y_arr, q_arr, bw_arr = lc["TIME"][ok], lc["y_ppm"][ok], lc["QUALITY"][ok], lc["bkg_coeffs"][ok]
        res = fit_window(
            t_arr, y_arr, TARGET_TC_MED, t_grid, t_sh, t_full,
            detrend=lc["detrend"], bkg_coeffs=bw_arr, qual=q_arr,
        )
        sel_r = df_sel[df_sel["model"] == mname].iloc[0]
        sc_cal = float(sel_r["combined_scale"])

        # Empirical null shift distributions on clean and Orbit 2 straylight
        clean_sh = evaluate_shifts(lc, shifts_clean, t_grid, t_sh, t_full)
        stray_sh = evaluate_shifts(lc, shifts_stray, t_grid, t_sh, t_full)
        zc = np.array([r["z_raw"] for r in clean_sh], dtype=np.float64)
        zs = np.array([r["z_raw"] for r in stray_sh], dtype=np.float64)

        if res is not None:
            err_cal_raw = res["se_raw_ppm"] * sc_cal
            z_cal = res["depth_ppm"] / err_cal_raw
            d_corr = res["depth_ppm"] / crowdsap
            err_cal_corr = err_cal_raw / crowdsap
            p_dip_clean = float((1 + np.sum(zc >= res["z_raw"])) / (1.0 + len(zc)))
            p_bright_clean = float((1 + np.sum(zc <= res["z_raw"])) / (1.0 + len(zc)))
            p_dip_stray = float((1 + np.sum(zs >= res["z_raw"])) / (1.0 + len(zs)))
            p_bright_stray = float((1 + np.sum(zs <= res["z_raw"])) / (1.0 + len(zs)))

            row = {
                "model": mname,
                "is_primary": bool(mname == primary_model),
                "usable": True,
                **res,
                "locked_scale_cal": sc_cal,
                "err_cal_raw_ppm": err_cal_raw,
                "z_cal": z_cal,
                "crowdsap": crowdsap,
                "depth_corr_ppm": d_corr,
                "err_cal_corr_ppm": err_cal_corr,
                "n_clean_shifts": len(zc),
                "p_dip_clean": p_dip_clean,
                "p_bright_clean": p_bright_clean,
                "n_stray_shifts": len(zs),
                "p_dip_stray": p_dip_stray,
                "p_bright_stray": p_bright_stray,
                "upper95_corr_ppm": d_corr + 1.6448536269514722 * err_cal_corr,
                "upper99_corr_ppm": d_corr + 2.3263478740408408 * err_cal_corr,
                "lower95_corr_ppm": d_corr - 1.6448536269514722 * err_cal_corr,
            }
            model_results.append(row)
            if mname == primary_model:
                primary_lc = lc
                primary_res = row
            print(
                f"  [TARGET E_target] {mname:18s}: d_raw={res['depth_ppm']:+8.1f} +- {err_cal_raw:6.1f} ppm "
                f"(d_corr={d_corr:+8.1f} +- {err_cal_corr:6.1f}), z_cal={z_cal:+.2f}, "
                f"p_dip_stray={p_dip_stray:.3f}, p_bright_stray={p_bright_stray:.3f}",
                flush=True,
            )

    # =========================================================================
    # 2. Target Event Straylight / Background Conditions & Transition Diagnostic
    # =========================================================================
    lc_m2 = extract_flux_series(tpf, masks, "M2_plane")
    ok2 = lc_m2["q_ok"]
    t2 = lc_m2["TIME"][ok2]
    q2 = lc_m2["QUALITY"][ok2]
    bc2 = lc_m2["bkg_coeffs"][ok2]
    spoc_b2 = np.nanmedian(tpf["FLUX_BKG"][ok2][:, masks["a_spoc"]], axis=1)
    in_win = np.abs(t2 - TARGET_TC_MED) <= 0.28
    in_core = np.abs(t2 - TARGET_TC_MED) <= 0.10
    win_q4096 = in_win & ((q2 & 4096) != 0)
    win_q0 = in_win & (q2 == 0)

    # Step diagnostic across the q=4096 -> q=0 boundary (~BTJD 3262.192) on primary light curve
    okp = primary_lc["q_ok"]
    tp, yp, qp = primary_lc["TIME"][okp], primary_lc["y_ppm"][okp], primary_lc["QUALITY"][okp]
    pre_bound = (tp >= 3262.11) & (tp < 3262.193) & ((qp & 4096) != 0)
    post_bound = (tp >= 3262.193) & (tp <= 3262.28) & (qp == 0)
    boundary_step_ppm = float(np.median(yp[post_bound]) - np.median(yp[pre_bound])) if (pre_bound.any() and post_bound.any()) else np.nan
    boundary_step_se = float(np.hypot(mad(yp[pre_bound]) / np.sqrt(pre_bound.sum()), mad(yp[post_bound]) / np.sqrt(post_bound.sum()))) if (pre_bound.any() and post_bound.any()) else np.nan

    # Diagnostic q=4096-only sub-window (x in [-0.28, +0.119], i.e. before q=4096->q=0 transition)
    q4096_only_res = None
    m_4096 = (qp & 4096) != 0
    if m_4096.sum() >= 60:
        q4096_only_res = fit_window(
            tp[m_4096], yp[m_4096], TARGET_TC_MED, t_grid, t_sh, t_full,
            detrend=primary_lc["detrend"], bkg_coeffs=primary_lc["bkg_coeffs"][okp][m_4096],
            qual=qp[m_4096],
        )

    event_environment = {
        "window_btjd": [TARGET_TC_MED - 0.28, TARGET_TC_MED + 0.28],
        "n_win_valid": int(in_win.sum()),
        "n_win_q4096": int(win_q4096.sum()),
        "n_win_q0": int(win_q0.sum()),
        "n_core_valid": int(in_core.sum()),
        "n_core_q4096": int((in_core & ((q2 & 4096) != 0)).sum()),
        "sky_med_win_eps_pix": float(np.nanmedian(bc2[in_win, 0])),
        "sky_max_win_eps_pix": float(np.nanmax(bc2[in_win, 0])),
        "sky_med_core_eps_pix": float(np.nanmedian(bc2[in_core, 0])),
        "grad_med_win_eps": float(np.nanmedian(np.hypot(bc2[in_win, 1], bc2[in_win, 2]))),
        "grad_max_win_eps": float(np.nanmax(np.hypot(bc2[in_win, 1], bc2[in_win, 2]))),
        "spoc_minus_m2_med_win_eps_pix": float(np.nanmedian(spoc_b2[in_win] - bc2[in_win, 0])),
        "boundary_q4096_to_q0_step_ppm": boundary_step_ppm,
        "boundary_step_se_ppm": boundary_step_se,
        "q4096_only_subwindow_usable": q4096_only_res is not None,
        "q4096_only_subwindow_result": q4096_only_res,
    }

    # =========================================================================
    # 3. Target Blank-Pixel Control Apertures INSIDE E_target (BTJD 3262.0730)
    # =========================================================================
    target_blank_rows = []
    for mname in [primary_model, "M2_plane_quad", "M0_spoc"]:
        sc_m = float(df_sel.loc[df_sel["model"] == mname, "combined_scale"].iloc[0])
        for pidx, bp in enumerate(masks["blank_patches"]):
            sky_loo = masks["b_sky"] & (~bp)
            lc_b = extract_flux_series(
                tpf, masks, mname,
                aperture_override=bp, sky_override=sky_loo,
                normalize_by_med=masks["f_star_med"],
            )
            okb = lc_b["q_ok"]
            rb = fit_window(
                lc_b["TIME"][okb], lc_b["y_ppm"][okb], TARGET_TC_MED, t_grid, t_sh, t_full,
                detrend=lc_b["detrend"], bkg_coeffs=lc_b["bkg_coeffs"][okb], qual=lc_b["QUALITY"][okb],
            )
            if rb is not None:
                target_blank_rows.append({
                    "tic": TARGET_TIC,
                    "model": mname,
                    "patch_id": pidx,
                    **rb,
                    "locked_scale_cal": sc_m,
                    "err_cal_ppm": rb["se_raw_ppm"] * sc_m,
                    "z_cal": rb["z_raw"] / sc_m,
                })

    # =========================================================================
    # 4. Sensitivity to K2 Posterior Variants (quadratic, robust, unclipped, sff, pdc)
    # =========================================================================
    variant_rows = []
    for vname in POSTERIOR_VARIANTS:
        v_grid, v_sh, v_full = build_unit_template(TARGET_TC_MED, ex, vname)
        for mname in [primary_model, "M2_plane_quad"]:
            lc = primary_lc if mname == primary_model else extract_flux_series(tpf, masks, mname)
            ok = lc["q_ok"]
            sc_m = float(df_sel.loc[df_sel["model"] == mname, "combined_scale"].iloc[0])
            rv = fit_window(
                lc["TIME"][ok], lc["y_ppm"][ok], TARGET_TC_MED, v_grid, v_sh, v_full,
                detrend=lc["detrend"], bkg_coeffs=lc["bkg_coeffs"][ok], qual=lc["QUALITY"][ok],
            )
            if rv is not None:
                variant_rows.append({
                    "variant": vname,
                    "model": mname,
                    **rv,
                    "err_cal_raw_ppm": rv["se_raw_ppm"] * sc_m,
                    "z_cal": rv["z_raw"] / sc_m,
                    "depth_corr_ppm": rv["depth_ppm"] / crowdsap,
                    "err_cal_corr_ppm": (rv["se_raw_ppm"] * sc_m) / crowdsap,
                })

    # =========================================================================
    # 5. Per-Pixel Line-of-Sight Localization Inside A_spoc (In-Minus-Out)
    # =========================================================================
    # Subtract M2_plane background per pixel on the E_target window, fit quadratic baseline + template to each pixel!
    l_ev, h_ev = np.searchsorted(tpf["TIME"], [TARGET_TC_MED - 0.35, TARGET_TC_MED + 0.35])
    sub_f = tpf["F_TOT"][l_ev:h_ev]
    sub_t = tpf["TIME"][l_ev:h_ev]
    sub_q = tpf["QUALITY"][l_ev:h_ev]
    from tess72_core import fit_2d_background_cube
    bkg_ev, _ = fit_2d_background_cube(sub_f, masks["b_sky"], masks["a_spoc"], masks["x_norm"], masks["y_norm"], order=1)
    ap_coords = np.argwhere(masks["a_spoc"])
    pixel_rows = []
    ok_ev = ((sub_q & ~4096) == 0) & np.isfinite(sub_t) & np.all(np.isfinite(sub_f[:, masks["a_spoc"]]), axis=1)
    for k_pix, (r_idx, c_idx) in enumerate(ap_coords):
        pix_sub = sub_f[ok_ev, r_idx, c_idx].astype(np.float64) - bkg_ev[ok_ev, k_pix] + primary_lc["b_ped"][k_pix]
        # Express in target-aperture-equivalent ppm: (pix_sub / f_star_med) * 1e6
        pix_ppm = (pix_sub / masks["f_star_med"]) * 1.0e6
        rp = fit_window(sub_t[ok_ev], pix_ppm, TARGET_TC_MED, t_grid, t_sh, t_full, detrend="quad", qual=sub_q[ok_ev])
        if rp is not None:
            pixel_rows.append({
                "row": int(r_idx),
                "col": int(c_idx),
                "clean_flux_eps": float(masks["m_clean"][r_idx, c_idx]),
                "w_psf": float(masks["w_psf"][r_idx, c_idx]),
                "depth_equiv_ppm": rp["depth_ppm"],
                "se_equiv_ppm": rp["se_raw_ppm"],
                "z_raw": rp["z_raw"],
            })

    # =========================================================================
    # 6. Symmetric Pixel-Level Injections DIRECTLY AT E_target (PSF & Uniform)
    # =========================================================================
    ev_inj_rows = []
    sc_p = float(primary_res["locked_scale_cal"])
    masks_inj = {**masks, "b_ped_override": primary_lc["b_ped"]}
    sub_tpf_ev = {
        **tpf,
        "TIME": tpf["TIME"][l_ev:h_ev],
        "QUALITY": tpf["QUALITY"][l_ev:h_ev],
        "FLUX": tpf["FLUX"][l_ev:h_ev],
        "FLUX_BKG": tpf["FLUX_BKG"][l_ev:h_ev],
        "F_TOT": tpf["F_TOT"][l_ev:h_ev],
    }
    for smode, amps in [
        ("psf", [-20000.0, -15000.0, -10000.0, -5000.0, -2500.0, 2500.0, 5000.0, 10000.0, 15000.0, 20000.0]),
        ("uniform", [-10000.0, -5000.0, 5000.0, 10000.0]),
    ]:
        for d_true in amps:
            d_raw = d_true * crowdsap
            f_inj = inject_pixel_event(
                sub_tpf_ev["F_TOT"], sub_tpf_ev["TIME"], ex, masks, TARGET_TC_MED,
                0.06236, 0.2065, d_raw, spatial_mode=smode, template_grid_sh=(t_grid, t_sh),
            )
            flux_inj = (f_inj - sub_tpf_ev["FLUX_BKG"]).astype(np.float32)
            lc_inj = extract_flux_series(
                sub_tpf_ev, masks_inj, primary_model,
                f_tot_override=f_inj, flux_override=flux_inj, normalize_by_med=primary_lc["ref_med"],
            )
            lc_inj["y_ppm"] = lc_inj["y_ppm"] - 1.0e6
            oki = lc_inj["q_ok"]
            ri = fit_window(
                lc_inj["TIME"][oki], lc_inj["y_ppm"][oki], TARGET_TC_MED, t_grid, t_sh, t_full,
                detrend=lc_inj["detrend"], bkg_coeffs=lc_inj["bkg_coeffs"][oki], qual=lc_inj["QUALITY"][oki],
            )
            if ri is not None:
                gain = ri["depth_ppm"] - primary_res["depth_ppm"]
                ev_inj_rows.append({
                    "model": primary_model,
                    "spatial_mode": smode,
                    "depth_true_ppm": d_true,
                    "depth_raw_ppm": d_raw,
                    "injected_depth_raw_ppm": ri["depth_ppm"],
                    "gain_raw_ppm": gain,
                    "gain_ratio": gain / d_raw,
                    "injected_z_cal": ri["z_raw"] / sc_p,
                })

    # =========================================================================
    # 7. Color / Bandpass & Cooler Secondary Star Dilution Bounds
    # =========================================================================
    d_t = float(primary_res["depth_corr_ppm"])
    sig_t = float(primary_res["err_cal_corr_ppm"])
    # Monte Carlo ratio R_TK = delta_T / delta_K2 (100,000 draws, fixed seed)
    rng = np.random.default_rng(211904757)
    dt_draws = rng.normal(d_t, sig_t, 100000)
    dk_draws = rng.normal(k2_depth_mean, k2_depth_sd, 100000)
    dk_draws = np.clip(dk_draws, 200.0, None)
    rtk_draws = dt_draws / dk_draws

    r_tk_summary = {
        "delta_T_corr_ppm": d_t,
        "sigma_T_corr_ppm": sig_t,
        "delta_K2_ppm": k2_depth_mean,
        "sigma_K2_ppm": k2_depth_sd,
        "R_TK_point": d_t / k2_depth_mean,
        "R_TK_p025": float(np.quantile(rtk_draws, 0.025)),
        "R_TK_p05": float(np.quantile(rtk_draws, 0.05)),
        "R_TK_p16": float(np.quantile(rtk_draws, 0.16)),
        "R_TK_p50": float(np.quantile(rtk_draws, 0.50)),
        "R_TK_p84": float(np.quantile(rtk_draws, 0.84)),
        "R_TK_p95": float(np.quantile(rtk_draws, 0.95)),
        "R_TK_p975": float(np.quantile(rtk_draws, 0.975)),
        "R_TK_p99": float(np.quantile(rtk_draws, 0.99)),
        "delta_T_upper95_ppm": float(np.quantile(dt_draws, 0.95)),
        "delta_T_upper99_ppm": float(np.quantile(dt_draws, 0.99)),
        "delta_T_lower95_ppm": float(np.quantile(dt_draws, 0.05)),
        "delta_T_two_sided_95_ppm": [float(np.quantile(dt_draws, 0.025)), float(np.quantile(dt_draws, 0.975))],
    }

    color_rows = []
    for teff_b in [1800, 2000, 2200, 2400, 2600, 2800, 3000, 3200, 3400]:
        ft_over_fk = bandpass_flux_ratio_scaling(3500.0, float(teff_b))
        ft_over_fk_lo = bandpass_flux_ratio_scaling(3420.0, float(teff_b))
        ft_over_fk_hi = bandpass_flux_ratio_scaling(3580.0, float(teff_b))
        for f_k in [0.005, 0.01, 0.02, 0.05, 0.10, 0.25, 0.50, 1.00]:
            f_t = f_k * ft_over_fk
            # Scenario A: transit/eclipse occurs on cooler bound secondary B
            r_tk_sec = (f_t / (1.0 + f_t)) / (f_k / (1.0 + f_k))
            d_t_pred_sec = k2_depth_mean * r_tk_sec
            sig_pred_sec = k2_depth_sd * r_tk_sec
            d_true_b = k2_depth_mean * (1.0 + f_k) / f_k
            z_tension_sec = (d_t_pred_sec - d_t) / np.hypot(sig_t, sig_pred_sec)

            # Scenario B: transit occurs on primary A, diluted by cooler bound secondary B
            r_tk_pri = (1.0 + f_k) / (1.0 + f_t)
            d_t_pred_pri = k2_depth_mean * r_tk_pri
            sig_pred_pri = k2_depth_sd * r_tk_pri
            z_tension_pri = (d_t_pred_pri - d_t) / np.hypot(sig_t, sig_pred_pri)

            color_rows.append({
                "teff_primary_k": 3500.0,
                "teff_secondary_k": float(teff_b),
                "fT_over_fK_planck": ft_over_fk,
                "fT_over_fK_3420K": ft_over_fk_lo,
                "fT_over_fK_3580K": ft_over_fk_hi,
                "f_K_sec_over_pri": f_k,
                "f_T_sec_over_pri": f_t,
                "sec_host_undiluted_depth_ppm": d_true_b,
                "sec_host_physical_le100pct": bool(d_true_b <= 1.0e6),
                "sec_host_R_TK": r_tk_sec,
                "sec_host_pred_delta_T_ppm": d_t_pred_sec,
                "sec_host_tension_z": float(z_tension_sec),
                "sec_host_excluded_95pct_1sided": bool(z_tension_sec >= 1.6448536269514722),
                "sec_host_excluded_99pct_1sided": bool(z_tension_sec >= 2.3263478740408408),
                "pri_diluted_R_TK": r_tk_pri,
                "pri_diluted_pred_delta_T_ppm": d_t_pred_pri,
                "pri_diluted_tension_z": float(z_tension_pri),
            })

    # =========================================================================
    # 8. Build Master Signed Comparison Table
    # =========================================================================
    df_ctrl_tm = pd.read_csv(TABLES_DIR / "calibration_controls_at_target_timing.csv")
    df_ctrl_bt = pd.read_csv(TABLES_DIR / "calibration_blank_pixels_at_target_timing.csv")
    df_ctrl_pl = pd.read_csv(TABLES_DIR / "calibration_control_known_planets.csv")
    df_p05 = pd.read_csv(TABLES_DIR / "calibration_target_phase05_diagnostic.csv")

    signed_rows = []
    # Target E_target (primary + key diagnostics)
    for m_show in [primary_model, "M2_plane_quad", "M0_spoc"]:
        r = next(x for x in model_results if x["model"] == m_show)
        signed_rows.append({
            "group": "target_event",
            "label": f"TIC 175264879 E_target ({m_show})",
            "tic": TARGET_TIC,
            "cam_ccd": "2/2",
            "tc_btjd": TARGET_TC_MED,
            "model": m_show,
            "n_q4096_in": r["n_q4096_in"],
            "depth_raw_ppm": r["depth_ppm"],
            "err_cal_raw_ppm": r["err_cal_raw_ppm"],
            "z_cal": r["z_cal"],
            "depth_corr_ppm": r["depth_corr_ppm"],
            "err_cal_corr_ppm": r["err_cal_corr_ppm"],
        })
    # Target blank pixels inside E_target (primary model)
    tb_p = [r for r in target_blank_rows if r["model"] == primary_model]
    for r in tb_p:
        signed_rows.append({
            "group": "target_blank_at_tc",
            "label": f"TIC 175264879 blank patch {r['patch_id']}",
            "tic": TARGET_TIC,
            "cam_ccd": "2/2",
            "tc_btjd": TARGET_TC_MED,
            "model": primary_model,
            "n_q4096_in": r["n_q4096_in"],
            "depth_raw_ppm": r["depth_ppm"],
            "err_cal_raw_ppm": r["err_cal_ppm"],
            "z_cal": r["z_cal"],
            "depth_corr_ppm": np.nan,
            "err_cal_corr_ppm": np.nan,
        })
    # Target Phase 0.5 (Orbit 2 straylight exit analog)
    p05_p = df_p05[df_p05["model"] == primary_model].iloc[0]
    signed_rows.append({
        "group": "target_phase05_orb2",
        "label": "TIC 175264879 Phase 0.5 (Orb2 straylight exit)",
        "tic": TARGET_TIC,
        "cam_ccd": "2/2",
        "tc_btjd": float(p05_p["tc"]),
        "model": primary_model,
        "n_q4096_in": int(p05_p["n_q4096_in"]),
        "depth_raw_ppm": float(p05_p["depth_ppm"]),
        "err_cal_raw_ppm": float(p05_p["se_raw_ppm"] * sc_p),
        "z_cal": float(p05_p["z_raw"] / sc_p),
        "depth_corr_ppm": float(p05_p["depth_ppm"] / crowdsap),
        "err_cal_corr_ppm": float((p05_p["se_raw_ppm"] * sc_p) / crowdsap),
    })
    # Control stars at exact target timing BTJD 3262.0730 (primary model)
    for _, r in df_ctrl_tm[df_ctrl_tm["model"] == primary_model].iterrows():
        signed_rows.append({
            "group": "control_at_target_tc",
            "label": f"Control TIC {int(r['tic'])} at target timing",
            "tic": int(r["tic"]),
            "cam_ccd": f"{int(r['cam'])}/{int(r['ccd'])}",
            "tc_btjd": float(r["tc"]),
            "model": primary_model,
            "n_q4096_in": int(r["n_q4096_in"]),
            "depth_raw_ppm": float(r["depth_ppm"]),
            "err_cal_raw_ppm": float(r["err_cal_ppm"]),
            "z_cal": float(r["z_cal"]),
            "depth_corr_ppm": np.nan,
            "err_cal_corr_ppm": np.nan,
        })
    # Real known-planet positive control in Orbit 1 q=4096 (G 9-40 b cycle 132) vs clean
    g9_p = df_ctrl_pl[(df_ctrl_pl["planet"] == "G 9-40 b") & (df_ctrl_pl["model"] == primary_model)]
    g9_132 = g9_p[g9_p["cycle"] == 132].iloc[0]
    g9_cl = g9_p[g9_p["cycle"].isin([133, 135, 136])]
    w_cl = 1.0 / (g9_cl["se_raw_ppm"].values ** 2)
    signed_rows.append({
        "group": "positive_control_q4096",
        "label": "G 9-40 b cycle 132 (real transit in Orb1 q=4096)",
        "tic": 203214081,
        "cam_ccd": "2/2",
        "tc_btjd": float(g9_132["tc"]),
        "model": primary_model,
        "n_q4096_in": int(g9_132["n_q4096_in"]),
        "depth_raw_ppm": float(g9_132["depth_ppm"]),
        "err_cal_raw_ppm": float(g9_132["se_raw_ppm"] * 1.14479),
        "z_cal": float(g9_132["z_raw"] / 1.14479),
        "depth_corr_ppm": float(g9_132["depth_ppm"] / 0.98890114),
        "err_cal_corr_ppm": float((g9_132["se_raw_ppm"] * 1.14479) / 0.98890114),
    })
    signed_rows.append({
        "group": "positive_control_q0",
        "label": "G 9-40 b cycles 133,135,136 (real transits q=0)",
        "tic": 203214081,
        "cam_ccd": "2/2",
        "tc_btjd": float(g9_cl["tc"].mean()),
        "model": primary_model,
        "n_q4096_in": 0,
        "depth_raw_ppm": float(np.average(g9_cl["depth_ppm"].values, weights=w_cl)),
        "err_cal_raw_ppm": float(1.0 / np.sqrt(w_cl.sum())),
        "z_cal": float(np.average(g9_cl["depth_ppm"].values, weights=w_cl) * np.sqrt(w_cl.sum())),
        "depth_corr_ppm": float(np.average(g9_cl["depth_ppm"].values, weights=w_cl) / 0.98890114),
        "err_cal_corr_ppm": float((1.0 / np.sqrt(w_cl.sum())) / 0.98890114),
    })

    # Write all unblinded tables
    check_disk_min_gib(12.5)
    pd.DataFrame(model_results).to_csv(TABLES_DIR / "target_event_all_models.csv", index=False)
    pd.DataFrame(target_blank_rows).to_csv(TABLES_DIR / "target_event_blank_pixels.csv", index=False)
    pd.DataFrame(variant_rows).to_csv(TABLES_DIR / "target_event_posterior_variants.csv", index=False)
    pd.DataFrame(pixel_rows).to_csv(TABLES_DIR / "target_event_per_pixel_localization.csv", index=False)
    pd.DataFrame(ev_inj_rows).to_csv(TABLES_DIR / "target_event_injections.csv", index=False)
    pd.DataFrame(color_rows).to_csv(TABLES_DIR / "target_color_dilution_bounds.csv", index=False)
    pd.DataFrame(signed_rows).to_csv(TABLES_DIR / "signed_comparison_summary.csv", index=False)

    # Write unblinded summary & execution receipt
    unblinded_summary = {
        "stage": "STAGE_3_UNBLINDED_MEASUREMENT",
        "run_start_utc": run_start,
        "run_end_utc": utc_now(),
        "stage1_lock_utc": l1["utc"],
        "stage2_lock_utc": l2["utc"],
        "stage1_protocol_sha256": l1["files"]["protocol_stage1.json"]["sha256"],
        "stage2_lock_sha256": sha256_file(STAGE2_LOCK),
        "non_discovery_statement": (
            "Original SPOC S72 q=0 PDC/SAP coverage failure is retained. "
            "No independent detection, discovery, or validation is claimed."
        ),
        "primary_model": primary_model,
        "primary_result": primary_res,
        "event_environment": event_environment,
        "target_blank_primary_summary": {
            "n_patches": len(tb_p),
            "depths_ppm": [round(r["depth_ppm"], 1) for r in tb_p],
            "z_cals": [round(r["z_cal"], 3) for r in tb_p],
            "max_abs_z_cal": float(max(abs(r["z_cal"]) for r in tb_p)) if tb_p else np.nan,
            "median_depth_ppm": float(np.median([r["depth_ppm"] for r in tb_p])) if tb_p else np.nan,
        },
        "color_ratio_summary": r_tk_summary,
        "peak_rss_gib": round(peak_rss_gib(), 4),
        "free_disk_gib": round(check_disk_min_gib(12.5), 4),
    }
    (TABLES_DIR / "target_unblinded_summary.json").write_bytes(
        (json.dumps(unblinded_summary, indent=2, allow_nan=False) + "\n").encode("utf-8")
    )
    print("\n=== UNBLINDED PRIMARY RESULT SUMMARY ===", flush=True)
    print(json.dumps({
        "primary_model": primary_model,
        "depth_raw_ppm": round(primary_res["depth_ppm"], 1),
        "err_cal_raw_ppm": round(primary_res["err_cal_raw_ppm"], 1),
        "z_cal": round(primary_res["z_cal"], 3),
        "depth_corr_ppm": round(primary_res["depth_corr_ppm"], 1),
        "err_cal_corr_ppm": round(primary_res["err_cal_corr_ppm"], 1),
        "upper95_corr_ppm": round(primary_res["upper95_corr_ppm"], 1),
        "upper99_corr_ppm": round(primary_res["upper99_corr_ppm"], 1),
        "R_TK_p50": round(r_tk_summary["R_TK_p50"], 2),
        "R_TK_p95": round(r_tk_summary["R_TK_p95"], 2),
        "R_TK_p99": round(r_tk_summary["R_TK_p99"], 2),
        "target_blank_max_abs_z_cal": round(unblinded_summary["target_blank_primary_summary"]["max_abs_z_cal"], 3),
    }, indent=2), flush=True)


if __name__ == "__main__":
    main()
