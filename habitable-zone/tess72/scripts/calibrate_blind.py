#!/usr/bin/env python3
"""Phase 2: Blind calibration on control stars and target non-event windows.

STRICTLY BLINDED to TIC 175264879 inside E_target (BTJD [3261.723033, 3262.423033]).
Benchmarks all 8 candidate models + diagnostic core aperture, evaluates real known-planet
positive controls (in q=0 and q=4096), timing-matched BTJD 3262.0730 controls, blank-pixel
apertures, and symmetric pixel-level dimming/brightening injections (PSF-matched & uniform).

Outputs calibration tables to ./tess72/tables/calibration_*.csv and summary JSON.
Uses ONLY relative paths.
"""
import datetime
import gc
import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

from tess72_core import (
    CONTROLS,
    TARGET_TC_MED,
    TARGET_TIC,
    TESS72,
    build_spatial_masks,
    build_unit_template,
    evaluate_shifts,
    extract_flux_series,
    fit_window,
    inject_pixel_event,
    known_transit_times_for_tic,
    load_draws,
    load_tpf,
    mad,
    peak_rss_gib,
)

TABLES_DIR = TESS72 / "tables"
CANDIDATE_MODELS = [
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


def utc_now() -> str:
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def check_disk_min_gib(min_gib: float = 12.5) -> float:
    free_gib = shutil.disk_usage(TESS72).free / (1024.0 ** 3)
    assert free_gib >= min_gib, f"Free disk {free_gib:.3f} GiB < {min_gib:.1f} GiB!"
    return free_gib


def summarize_shifts(rows: list[dict]) -> dict:
    if not rows:
        return {"n": 0, "med_z": np.nan, "mad_z": np.nan, "std_z": np.nan, "scale": np.nan,
                "med_se": np.nan, "err_cal": np.nan, "med_depth": np.nan, "max_dip_z": np.nan, "max_bright_z": np.nan}
    z = np.array([r["z_raw"] for r in rows], dtype=np.float64)
    se = np.array([r["se_raw_ppm"] for r in rows], dtype=np.float64)
    d = np.array([r["depth_ppm"] for r in rows], dtype=np.float64)
    sc = float(max(1.0, mad(z), float(np.std(z))))
    med_se = float(np.median(se))
    return {
        "n": len(rows),
        "med_z": float(np.median(z)),
        "mad_z": float(mad(z)),
        "std_z": float(np.std(z)),
        "scale": sc,
        "med_se": med_se,
        "err_cal": med_se * sc,
        "med_depth": float(np.median(d)),
        "mad_depth": float(mad(d)),
        "max_dip_z": float(np.max(z) / sc),
        "max_bright_z": float(-np.min(z) / sc),
    }


def main() -> None:
    check_disk_min_gib(12.5)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    ex = 0.0013888888888889

    # Build target posterior template once
    t_grid, t_sh, t_full = build_unit_template(TARGET_TC_MED, ex, "posterior")

    # =========================================================================
    # 1. TARGET STAR (TIC 175264879) — STRICTLY BLINDED INSIDE E_target!
    # =========================================================================
    print("=== [1] Loading TIC 175264879 (BLINDED inside E_target) ===", flush=True)
    tpf_t = load_tpf(TARGET_TIC, blind_target_event=True)
    assert tpf_t["blinded_count"] > 400, f"Blinding failed! count={tpf_t['blinded_count']}"
    # Double-check zero finite values inside blinded window
    bm = np.isfinite(tpf_t["TIME"]) & (np.abs(tpf_t["TIME"] - TARGET_TC_MED) <= 0.35)
    assert not np.any(np.isfinite(tpf_t["F_TOT"][bm])), "BLINDING VIOLATION!"
    print(f"  Verified strict blinding: {tpf_t['blinded_count']} cadences in E_target set to NaN.", flush=True)

    masks_t = build_spatial_masks(tpf_t)
    print(
        f"  Target masks: n_ap={masks_t['n_ap']}, n_sky={masks_t['n_sky']}, "
        f"n_blank_patches={len(masks_t['blank_patches'])}, f_star_med={masks_t['f_star_med']:.1f} e-/s, "
        f"halo_ratio={masks_t['halo_pos_flux_ratio']:.3f}",
        flush=True,
    )

    # Background / straylight anatomy on target (Orbit 2 straylight vs Orbit 1 clean)
    lc_m2_t = extract_flux_series(tpf_t, masks_t, "M2_plane")
    t_ok = lc_m2_t["q_ok"]
    t_clean_m = t_ok & (lc_m2_t["QUALITY"] == 0) & (lc_m2_t["TIME"] >= 3262.60) & (lc_m2_t["TIME"] <= 3272.70)
    t_stray_m = t_ok & ((lc_m2_t["QUALITY"] & 4096) != 0) & (lc_m2_t["TIME"] >= 3274.20) & (lc_m2_t["TIME"] <= 3275.80)
    bc = lc_m2_t["bkg_coeffs"]
    spoc_b = np.nanmedian(tpf_t["FLUX_BKG"][:, masks_t["a_spoc"]], axis=1)
    stray_anatomy = [{
        "tic": TARGET_TIC,
        "role": "target_non_event_orb2",
        "cam": tpf_t["meta"]["CAMERA"],
        "ccd": tpf_t["meta"]["CCD"],
        "tmag": tpf_t["meta"]["TESSMAG"],
        "f_star_med_eps": masks_t["f_star_med"],
        "n_ap": masks_t["n_ap"],
        "n_sky": masks_t["n_sky"],
        "clean_bkg_med_eps_pix": float(np.nanmedian(bc[t_clean_m, 0])),
        "stray_bkg_med_eps_pix": float(np.nanmedian(bc[t_stray_m, 0])),
        "stray_bkg_max_eps_pix": float(np.nanmax(bc[t_stray_m, 0])),
        "clean_grad_med_eps": float(np.nanmedian(np.hypot(bc[t_clean_m, 1], bc[t_clean_m, 2]))),
        "stray_grad_med_eps": float(np.nanmedian(np.hypot(bc[t_stray_m, 1], bc[t_stray_m, 2]))),
        "stray_grad_max_eps": float(np.nanmax(np.hypot(bc[t_stray_m, 1], bc[t_stray_m, 2]))),
        "stray_spoc_minus_m2_med_eps_pix": float(np.nanmedian(spoc_b[t_stray_m] - bc[t_stray_m, 0])),
        "stray_spoc_minus_m2_mad_eps_pix": float(mad(spoc_b[t_stray_m] - bc[t_stray_m, 0])),
    }]

    # Shift grids for target non-event splits
    shifts_clean_cal = np.arange(3263.00, 3272.30, 0.04)
    shifts_clean_hold = np.arange(3276.10, 3285.10, 0.04)
    # Orbit 2 straylight non-event (pure straylight core + exit transition excluding exact phase 0.5 +-0.10)
    shifts_stray_core = np.arange(3274.52, 3275.14, 0.02)
    shifts_stray_exit = np.arange(3275.16, 3275.60, 0.02)  # spans q=4096->q=0 transition like Orbit 1!
    shifts_stray_all = np.concatenate([shifts_stray_core, shifts_stray_exit])

    target_model_rows = []
    for mname in CANDIDATE_MODELS:
        lc = extract_flux_series(tpf_t, masks_t, mname)
        r_cc = summarize_shifts(evaluate_shifts(lc, shifts_clean_cal, t_grid, t_sh, t_full))
        r_ch = summarize_shifts(evaluate_shifts(lc, shifts_clean_hold, t_grid, t_sh, t_full))
        r_sc = summarize_shifts(evaluate_shifts(lc, shifts_stray_core, t_grid, t_sh, t_full))
        r_se = summarize_shifts(evaluate_shifts(lc, shifts_stray_exit, t_grid, t_sh, t_full))
        r_sa = summarize_shifts(evaluate_shifts(lc, shifts_stray_all, t_grid, t_sh, t_full))

        # Target blank-pixel patches in Orbit 2 straylight (strictly non-event!)
        blank_zs = []
        blank_ds = []
        for bp in masks_t["blank_patches"]:
            sky_loo = masks_t["b_sky"] & (~bp)
            lc_b = extract_flux_series(
                tpf_t, masks_t, mname,
                aperture_override=bp, sky_override=sky_loo,
                normalize_by_med=masks_t["f_star_med"],
            )
            br = evaluate_shifts(lc_b, shifts_stray_all, t_grid, t_sh, t_full)
            blank_zs.extend([x["z_raw"] for x in br])
            blank_ds.extend([x["depth_ppm"] for x in br])

        row = {
            "model": mname,
            "clean_cal_n": r_cc["n"],
            "clean_cal_se": r_cc["med_se"],
            "clean_cal_scale": r_cc["scale"],
            "clean_cal_err_cal": r_cc["err_cal"],
            "clean_cal_med_z": r_cc["med_z"],
            "clean_hold_n": r_ch["n"],
            "clean_hold_se": r_ch["med_se"],
            "clean_hold_scale": r_ch["scale"],
            "clean_hold_err_cal": r_ch["err_cal"],
            "clean_hold_med_z": r_ch["med_z"],
            "stray_core_n": r_sc["n"],
            "stray_core_se": r_sc["med_se"],
            "stray_core_scale": r_sc["scale"],
            "stray_core_err_cal": r_sc["err_cal"],
            "stray_core_med_z": r_sc["med_z"],
            "stray_exit_n": r_se["n"],
            "stray_exit_se": r_se["med_se"],
            "stray_exit_scale": r_se["scale"],
            "stray_exit_err_cal": r_se["err_cal"],
            "stray_exit_med_z": r_se["med_z"],
            "stray_all_n": r_sa["n"],
            "stray_all_se": r_sa["med_se"],
            "stray_all_scale": r_sa["scale"],
            "stray_all_err_cal": r_sa["err_cal"],
            "stray_all_med_z": r_sa["med_z"],
            "stray_blank_n": len(blank_zs),
            "stray_blank_med_d": float(np.median(blank_ds)) if blank_ds else np.nan,
            "stray_blank_mad_d": float(mad(blank_ds)) if blank_ds else np.nan,
            "stray_blank_scale_z": float(max(1.0, mad(blank_zs), np.std(blank_zs))) if blank_zs else np.nan,
        }
        target_model_rows.append(row)
        print(
            f"  [TARGET BLIND] {mname:18s}: clean_hold_err={r_ch['err_cal']:7.1f} (sc={r_ch['scale']:.2f}), "
            f"stray_all_err={r_sa['err_cal']:7.1f} (sc={r_sa['scale']:.2f}, med_z={r_sa['med_z']:+.2f}), "
            f"stray_exit_err={r_se['err_cal']:7.1f} (med_z={r_se['med_z']:+.2f}), "
            f"blank_mad_d={row['stray_blank_mad_d']:6.1f}",
            flush=True,
        )

    # Phase 0.5 diagnostic on target (BTJD 3275.4088) — logged separately as non-transit check
    phase05_tc = TARGET_TC_MED + 0.5 * 26.671524360371727
    phase05_rows = []
    for mname in CANDIDATE_MODELS:
        lc = extract_flux_series(tpf_t, masks_t, mname)
        ok = lc["q_ok"]
        res = fit_window(
            lc["TIME"][ok], lc["y_ppm"][ok], phase05_tc, t_grid, t_sh, t_full,
            detrend=lc["detrend"], bkg_coeffs=lc["bkg_coeffs"][ok], qual=lc["QUALITY"][ok],
        )
        if res:
            phase05_rows.append({"model": mname, **res})

    del tpf_t, lc_m2_t
    gc.collect()

    # =========================================================================
    # 2. CONTROL STARS — Timing-Matched BTJD 3262.0730, Straylight Shifts,
    #    Blank Pixels, and Real Known-Planet Transits (q=0 and q=4096!)
    # =========================================================================
    print("\n=== [2] Evaluating 5 Control Stars (same-CCD & off-CCD) ===", flush=True)
    control_tics = [203214081, 197221381, 184914317, 307809773, 330621494]
    ctrl_timing_rows = []
    ctrl_blank_timing_rows = []
    ctrl_stray_shift_rows = []
    ctrl_planet_rows = []

    for ctic in control_tics:
        tpf_c = load_tpf(ctic, blind_target_event=True)
        masks_c = build_spatial_masks(tpf_c)
        meta_c = tpf_c["meta"]
        known_ev = known_transit_times_for_tic(ctic, float(np.nanmin(tpf_c["TIME"])), float(np.nanmax(tpf_c["TIME"])))
        mask_iv = [(tc - 0.08, tc + 0.08) for _, _, tc in known_ev]

        # Background anatomy at BTJD 3262.0730 +- 0.28 d
        lc_m2_c = extract_flux_series(tpf_c, masks_c, "M2_plane")
        ok_c = lc_m2_c["q_ok"]
        c_clean = ok_c & (lc_m2_c["QUALITY"] == 0) & (lc_m2_c["TIME"] >= 3262.60) & (lc_m2_c["TIME"] <= 3272.70)
        c_win = ok_c & (np.abs(lc_m2_c["TIME"] - TARGET_TC_MED) <= 0.28)
        c_stray = ok_c & ((lc_m2_c["QUALITY"] & 4096) != 0)
        bc_c = lc_m2_c["bkg_coeffs"]
        spoc_bc = np.nanmedian(tpf_c["FLUX_BKG"][:, masks_c["a_spoc"]], axis=1)
        stray_anatomy.append({
            "tic": ctic,
            "role": f"control_cam{meta_c['CAMERA']}_ccd{meta_c['CCD']}_at_target_win",
            "cam": meta_c["CAMERA"],
            "ccd": meta_c["CCD"],
            "tmag": meta_c["TESSMAG"],
            "f_star_med_eps": masks_c["f_star_med"],
            "n_ap": masks_c["n_ap"],
            "n_sky": masks_c["n_sky"],
            "clean_bkg_med_eps_pix": float(np.nanmedian(bc_c[c_clean, 0])) if c_clean.any() else np.nan,
            "stray_bkg_med_eps_pix": float(np.nanmedian(bc_c[c_win, 0])) if c_win.any() else np.nan,
            "stray_bkg_max_eps_pix": float(np.nanmax(bc_c[c_win, 0])) if c_win.any() else np.nan,
            "clean_grad_med_eps": float(np.nanmedian(np.hypot(bc_c[c_clean, 1], bc_c[c_clean, 2]))) if c_clean.any() else np.nan,
            "stray_grad_med_eps": float(np.nanmedian(np.hypot(bc_c[c_win, 1], bc_c[c_win, 2]))) if c_win.any() else np.nan,
            "stray_grad_max_eps": float(np.nanmax(np.hypot(bc_c[c_win, 1], bc_c[c_win, 2]))) if c_win.any() else np.nan,
            "stray_spoc_minus_m2_med_eps_pix": float(np.nanmedian(spoc_bc[c_win] - bc_c[c_win, 0])) if c_win.any() else np.nan,
            "stray_spoc_minus_m2_mad_eps_pix": float(mad(spoc_bc[c_win] - bc_c[c_win, 0])) if c_win.any() else np.nan,
        })

        # Non-event straylight shift grid for Cam 2 CCD 2 & Cam 3 controls
        # Include Orbit 1 straylight [3261.50, 3262.30] + Orbit 2 straylight [3274.50, 3275.60]
        c_stray_shifts = np.concatenate([
            np.arange(3261.50, 3262.32, 0.02),
            np.arange(3274.50, 3275.62, 0.02),
        ])
        # Exclude centers within 0.12 d of any known control transit
        keep_cs = np.ones(len(c_stray_shifts), dtype=bool)
        for _, _, ktc in known_ev:
            keep_cs &= np.abs(c_stray_shifts - ktc) > 0.12
        c_stray_shifts = c_stray_shifts[keep_cs]

        c_clean_shifts = np.arange(3263.00, 3272.20, 0.08)
        keep_cc = np.ones(len(c_clean_shifts), dtype=bool)
        for _, _, ktc in known_ev:
            keep_cc &= np.abs(c_clean_shifts - ktc) > 0.12
        c_clean_shifts = c_clean_shifts[keep_cc]

        for mname in CANDIDATE_MODELS:
            lc = extract_flux_series(tpf_c, masks_c, mname)
            ok = lc["q_ok"]
            t_arr, y_arr, q_arr, bw_arr = lc["TIME"][ok], lc["y_ppm"][ok], lc["QUALITY"][ok], lc["bkg_coeffs"][ok]

            # A. Exact timing-matched null test at TARGET_TC_MED (BTJD 3262.073033)
            res_tm = fit_window(
                t_arr, y_arr, TARGET_TC_MED, t_grid, t_sh, t_full,
                detrend=lc["detrend"], bkg_coeffs=bw_arr, mask_intervals=mask_iv, qual=q_arr,
            )
            # Clean and straylight shift scales on this control star
            s_clean = summarize_shifts(evaluate_shifts(lc, c_clean_shifts, t_grid, t_sh, t_full, mask_intervals=mask_iv))
            s_stray = summarize_shifts(evaluate_shifts(lc, c_stray_shifts, t_grid, t_sh, t_full, mask_intervals=mask_iv))
            sc_use = float(max(1.0, np.nan_to_num(s_clean["scale"], nan=1.0), np.nan_to_num(s_stray["scale"], nan=1.0)))

            if res_tm is not None:
                ctrl_timing_rows.append({
                    "tic": ctic,
                    "cam": meta_c["CAMERA"],
                    "ccd": meta_c["CCD"],
                    "tmag": meta_c["TESSMAG"],
                    "model": mname,
                    **res_tm,
                    "scale_cal": sc_use,
                    "err_cal_ppm": res_tm["se_raw_ppm"] * sc_use,
                    "z_cal": res_tm["z_raw"] / sc_use,
                })

            ctrl_stray_shift_rows.append({
                "tic": ctic,
                "cam": meta_c["CAMERA"],
                "ccd": meta_c["CCD"],
                "tmag": meta_c["TESSMAG"],
                "model": mname,
                "clean_n": s_clean["n"],
                "clean_se": s_clean["med_se"],
                "clean_scale": s_clean["scale"],
                "clean_err_cal": s_clean["err_cal"],
                "stray_n": s_stray["n"],
                "stray_se": s_stray["med_se"],
                "stray_scale": s_stray["scale"],
                "stray_err_cal": s_stray["err_cal"],
                "stray_med_z": s_stray["med_z"],
                "stray_med_d": s_stray["med_depth"],
            })

            # B. Blank-pixel control apertures at EXACT target timing BTJD 3262.073033
            for pidx, bp in enumerate(masks_c["blank_patches"]):
                sky_loo = masks_c["b_sky"] & (~bp)
                lc_b = extract_flux_series(
                    tpf_c, masks_c, mname,
                    aperture_override=bp, sky_override=sky_loo,
                    normalize_by_med=masks_c["f_star_med"],
                )
                okb = lc_b["q_ok"]
                res_b = fit_window(
                    lc_b["TIME"][okb], lc_b["y_ppm"][okb], TARGET_TC_MED, t_grid, t_sh, t_full,
                    detrend=lc_b["detrend"], bkg_coeffs=lc_b["bkg_coeffs"][okb], qual=lc_b["QUALITY"][okb],
                )
                if res_b is not None:
                    ctrl_blank_timing_rows.append({
                        "tic": ctic,
                        "cam": meta_c["CAMERA"],
                        "ccd": meta_c["CCD"],
                        "model": mname,
                        "patch_id": pidx,
                        **res_b,
                    })

            # C. Real known-planet positive controls (q=0 AND q=4096!)
            for pname, c_tic_p, per_p, ep_bjd, dur_h in CONTROLS:
                if c_tic_p != ctic:
                    continue
                p_grid, p_sh, p_full = build_unit_template(ep_bjd - 2457000.0, ex, pname)
                for ename, cyc, ktc in known_ev:
                    if ename != pname:
                        continue
                    # Mask OTHER planet's transits if multi-planet (HD 260655 b/c)
                    other_iv = [(otc - 0.08, otc + 0.08) for oname, _, otc in known_ev if oname != pname]
                    res_p = fit_window(
                        t_arr, y_arr, ktc, p_grid, p_sh, p_full,
                        detrend=lc["detrend"], bkg_coeffs=bw_arr, mask_intervals=other_iv, qual=q_arr,
                    )
                    if res_p is not None:
                        ctrl_planet_rows.append({
                            "planet": pname,
                            "tic": ctic,
                            "cam": meta_c["CAMERA"],
                            "ccd": meta_c["CCD"],
                            "cycle": cyc,
                            "model": mname,
                            "in_straylight": bool(res_p["n_q4096_in"] > 0),
                            **res_p,
                        })

        print(f"  Completed control TIC {ctic} (Cam {meta_c['CAMERA']} CCD {meta_c['CCD']}, T={meta_c['TESSMAG']:.2f}), rss={peak_rss_gib():.3f} GiB", flush=True)
        del tpf_c, lc_m2_c
        gc.collect()

    # Print key control summaries (G 9-40 b cycle 132 in q=4096 vs clean, and timing-matched Cam2 CCD2!)
    df_pl = pd.DataFrame(ctrl_planet_rows)
    df_tm = pd.DataFrame(ctrl_timing_rows)
    df_bt = pd.DataFrame(ctrl_blank_timing_rows)
    df_cs = pd.DataFrame(ctrl_stray_shift_rows)
    df_tg = pd.DataFrame(target_model_rows)

    print("\n=== G 9-40 b (Cam 2 CCD 2) Real Transit Recovery: q=4096 cycle 132 vs q=0 mean ===", flush=True)
    g9 = df_pl[df_pl["planet"] == "G 9-40 b"]
    for mname in CANDIDATE_MODELS:
        sub = g9[g9["model"] == mname]
        c132 = sub[sub["cycle"] == 132]
        clean_sub = sub[sub["cycle"].isin([133, 135, 136])]
        w = 1.0 / (clean_sub["se_raw_ppm"].values ** 2)
        d_clean = float(np.average(clean_sub["depth_ppm"].values, weights=w))
        se_clean = float(1.0 / np.sqrt(np.sum(w)))
        if len(c132):
            r = c132.iloc[0]
            print(
                f"  {mname:18s}: c132(q=4096)={r['depth_ppm']:7.1f} +- {r['se_raw_ppm']:5.1f} (z={r['z_raw']:+5.2f}) | "
                f"clean(c133,135,136)={d_clean:7.1f} +- {se_clean:5.1f} | ratio={r['depth_ppm']/d_clean:.2f}",
                flush=True,
            )

    print("\n=== Cam 2 CCD 2 Timing-Matched Controls at BTJD 3262.073033 ===", flush=True)
    tm_c2 = df_tm[(df_tm["cam"] == 2) & (df_tm["ccd"] == 2)]
    for mname in CANDIDATE_MODELS:
        sub = tm_c2[tm_c2["model"] == mname]
        bsub = df_bt[(df_bt["cam"] == 2) & (df_bt["ccd"] == 2) & (df_bt["model"] == mname)]
        max_z_star = float(np.max(np.abs(sub["z_cal"]))) if len(sub) else np.nan
        max_z_blank = float(np.max(np.abs(bsub["z_raw"]))) if len(bsub) else np.nan
        med_z_star = float(np.median(sub["z_cal"])) if len(sub) else np.nan
        print(
            f"  {mname:18s}: stars_n={len(sub)}, med_z_cal={med_z_star:+.2f}, max|z_cal|={max_z_star:.2f} | "
            f"blank_n={len(bsub)}, max|z_blank|={max_z_blank:.2f}, med_d_blank={bsub['depth_ppm'].median() if len(bsub) else np.nan:+.1f} ppm",
            flush=True,
        )

    # =========================================================================
    # 3. SYMMETRIC PIXEL-LEVEL INJECTIONS ON TARGET NON-EVENT (BLIND TO E_target)
    #    Test all top models on Orbit 2 straylight + Clean holdout!
    # =========================================================================
    print("\n=== [3] Symmetric Pixel-Level Injections (Target Non-Event Straylight & Clean Holdout) ===", flush=True)
    tpf_t = load_tpf(TARGET_TIC, blind_target_event=True)
    masks_t = build_spatial_masks(tpf_t)
    crowdsap_t = float(tpf_t["meta"]["CROWDSAP"])
    z_post = load_draws("posterior")
    med_dur = float(np.median(z_post[2]))
    med_ing = float(np.median(z_post[3]))

    # Pre-compute uninjected baseline depths on selected shift centers for each candidate model
    # Use 24 straylight centers across Orbit 2 straylight + exit transition (BTJD 3274.54..3275.56)
    # and 24 clean holdout centers across Orbit 2 clean (BTJD 3276.40..3284.80)
    inj_stray_tcs = np.linspace(3274.54, 3275.56, 24)
    inj_clean_tcs = np.linspace(3276.40, 3284.80, 24)

    # First check unbiasedness & symmetry across ALL 8 main models at +-5000 ppm & +-10000 ppm (PSF-matched)
    # on Orbit 2 straylight to feed into our locked Blind Model Selection Rule!
    model_inj_rows = []
    for mname in CANDIDATE_MODELS:
        lc0 = extract_flux_series(tpf_t, masks_t, mname)
        ok0 = lc0["q_ok"]
        base_stray = {}
        for tc in inj_stray_tcs:
            r0 = fit_window(
                lc0["TIME"][ok0], lc0["y_ppm"][ok0], float(tc), t_grid, t_sh, t_full,
                detrend=lc0["detrend"], bkg_coeffs=lc0["bkg_coeffs"][ok0], qual=lc0["QUALITY"][ok0],
            )
            if r0 is not None:
                base_stray[float(tc)] = r0

        # Scale from target Orbit 2 straylight shifts for this model
        sc_m = float(df_tg.loc[df_tg["model"] == mname, "stray_all_scale"].iloc[0])
        for depth_true in (-10000.0, -5000.0, 5000.0, 10000.0):
            depth_raw = depth_true * crowdsap_t
            gains = []
            z_cals = []
            # Inject all 24 centers separated by ~0.044 d? Wait: 0.044 d < 2*0.28 d, so injecting all at once would overlap wings!
            # Inject 6 non-overlapping sets of 4 centers (spaced >= 0.70 d apart) OR inject per window!
            # Even faster: inject only on a local +-0.40 d slice around each tc, run background fit on ONLY that slice!
            masks_inj = {**masks_t, "b_ped_override": lc0["b_ped"]}
            for tc, r0 in base_stray.items():
                l_sl, h_sl = np.searchsorted(tpf_t["TIME"], [tc - 0.35, tc + 0.35])
                sub_tpf = {
                    **tpf_t,
                    "TIME": tpf_t["TIME"][l_sl:h_sl],
                    "QUALITY": tpf_t["QUALITY"][l_sl:h_sl],
                    "FLUX": tpf_t["FLUX"][l_sl:h_sl],
                    "FLUX_BKG": tpf_t["FLUX_BKG"][l_sl:h_sl],
                    "F_TOT": tpf_t["F_TOT"][l_sl:h_sl],
                }
                f_inj = inject_pixel_event(
                    sub_tpf["F_TOT"], sub_tpf["TIME"], ex, masks_t, tc, med_dur, med_ing, depth_raw,
                    spatial_mode="psf", template_grid_sh=(t_grid, t_sh),
                )
                flux_inj = (f_inj - sub_tpf["FLUX_BKG"]).astype(np.float32)
                lc_inj = extract_flux_series(
                    sub_tpf, masks_inj, mname,
                    f_tot_override=f_inj, flux_override=flux_inj,
                    normalize_by_med=lc0["ref_med"],
                )
                # Adjust y_ppm offset: normalize_by_med returns raw/ref*1e6; subtract 1e6 for (raw/ref-1)*1e6
                lc_inj["y_ppm"] = lc_inj["y_ppm"] - 1.0e6
                oki = lc_inj["q_ok"]
                ri = fit_window(
                    lc_inj["TIME"][oki], lc_inj["y_ppm"][oki], tc, t_grid, t_sh, t_full,
                    detrend=lc_inj["detrend"], bkg_coeffs=lc_inj["bkg_coeffs"][oki], qual=lc_inj["QUALITY"][oki],
                )
                if ri is not None:
                    gains.append(ri["depth_ppm"] - r0["depth_ppm"])
                    z_cals.append(ri["z_raw"] / sc_m)

            gains = np.asarray(gains)
            z_cals = np.asarray(z_cals)
            sign = 1.0 if depth_true > 0 else -1.0
            model_inj_rows.append({
                "model": mname,
                "split": "target_orb2_straylight",
                "spatial_mode": "psf",
                "depth_true_ppm": depth_true,
                "depth_raw_ppm": depth_raw,
                "n": len(gains),
                "mean_gain_raw_ppm": float(np.mean(gains)),
                "median_gain_raw_ppm": float(np.median(gains)),
                "gain_ratio": float(np.mean(gains) / depth_raw),
                "frac_bias": float(np.mean(gains) / depth_raw - 1.0),
                "recovery_3sig": float(np.mean(sign * z_cals >= 3.0)),
                "median_signed_z_cal": float(np.median(sign * z_cals)),
            })

    df_minj = pd.DataFrame(model_inj_rows)
    print("\n=== Blind Model Selection Summary (Target Orbit 2 Straylight + Cam 2 CCD 2 Controls) ===", flush=True)
    selection_rows = []
    for mname in CANDIDATE_MODELS:
        tg_r = df_tg[df_tg["model"] == mname].iloc[0]
        inj_sub = df_minj[df_minj["model"] == mname]
        max_abs_bias = float(np.max(np.abs(inj_sub["frac_bias"])))
        # Dimming vs brightening recovery asymmetry at 5000 & 10000 ppm
        asym_list = []
        for amp in (5000.0, 10000.0):
            rp = float(inj_sub[inj_sub["depth_true_ppm"] == amp]["recovery_3sig"].iloc[0])
            rm = float(inj_sub[inj_sub["depth_true_ppm"] == -amp]["recovery_3sig"].iloc[0])
            asym_list.append(abs(rp - rm))
        max_asym = float(max(asym_list))

        # Cam 2 CCD 2 control blank max |z| at target timing & straylight median err_cal across Cam 2 CCD 2 controls
        bsub = df_bt[(df_bt["cam"] == 2) & (df_bt["ccd"] == 2) & (df_bt["model"] == mname)]
        tm_sub = df_tm[(df_tm["cam"] == 2) & (df_tm["ccd"] == 2) & (df_tm["model"] == mname)]
        cs_sub = df_cs[(df_cs["cam"] == 2) & (df_cs["ccd"] == 2) & (df_cs["model"] == mname)]

        max_blank_z = float(np.max(np.abs(bsub["z_raw"]))) if len(bsub) else np.nan
        max_ctrl_star_z = float(np.max(np.abs(tm_sub["z_cal"]))) if len(tm_sub) else np.nan
        med_ctrl_stray_scale = float(np.median(cs_sub["stray_scale"])) if len(cs_sub) else np.nan

        # Combined conservative scale from target clean_hold, target stray_all, and Cam 2 CCD 2 straylight controls
        comb_scale = float(max(1.0, tg_r["clean_hold_scale"], tg_r["stray_all_scale"], med_ctrl_stray_scale))
        stray_err_cal_comb = float(tg_r["stray_all_se"] * comb_scale)

        passes_bias = max_abs_bias <= 0.15
        passes_asym = max_asym <= 0.15
        passes_med_z = abs(float(tg_r["stray_all_med_z"])) <= 0.35
        passes_blank = max_blank_z < 3.0
        eligible_primary = (mname != "M2_core_quad") and passes_bias and passes_asym and passes_med_z and passes_blank

        sel = {
            "model": mname,
            "clean_hold_err_cal": float(tg_r["clean_hold_err_cal"]),
            "stray_all_se": float(tg_r["stray_all_se"]),
            "stray_all_scale": float(tg_r["stray_all_scale"]),
            "stray_all_err_cal": float(tg_r["stray_all_err_cal"]),
            "stray_all_med_z": float(tg_r["stray_all_med_z"]),
            "ctrl_c2_med_stray_scale": med_ctrl_stray_scale,
            "combined_scale": comb_scale,
            "combined_stray_err_cal": stray_err_cal_comb,
            "max_inj_abs_frac_bias": max_abs_bias,
            "max_dim_bright_asym": max_asym,
            "c2_blank_max_abs_z_at_tc": max_blank_z,
            "c2_ctrl_star_max_abs_z_at_tc": max_ctrl_star_z,
            "passes_bias": passes_bias,
            "passes_asym": passes_asym,
            "passes_med_z": passes_med_z,
            "passes_blank": passes_blank,
            "eligible_primary": eligible_primary,
        }
        selection_rows.append(sel)
        print(
            f"  {mname:18s}: stray_err={sel['stray_all_err_cal']:7.1f} comb_err={stray_err_cal_comb:7.1f} "
            f"bias={max_abs_bias:.3f} asym={max_asym:.3f} med_z={sel['stray_all_med_z']:+.2f} "
            f"blank_max|z|={max_blank_z:.2f} ctrl_max|z|={max_ctrl_star_z:.2f} ELIG={eligible_primary}",
            flush=True,
        )

    df_sel = pd.DataFrame(selection_rows)
    elig = df_sel[df_sel["eligible_primary"]]
    if len(elig) > 0:
        primary_row = elig.sort_values("combined_stray_err_cal").iloc[0]
    else:
        # Fallback to lowest combined_stray_err_cal among non-core models and flag calibration warning
        primary_row = df_sel[df_sel["model"] != "M2_core_quad"].sort_values("combined_stray_err_cal").iloc[0]
    primary_model = str(primary_row["model"])
    print(f"\n>>> BLIND-SELECTED PRIMARY MODEL: {primary_model} (eligible={bool(primary_row['eligible_primary'])}) <<<", flush=True)

    # =========================================================================
    # 4. FULL POWER & SYMMETRIC INJECTION CURVE FOR PRIMARY MODEL
    #    (PSF-matched grid, Uniform-flux grid, and Posterior-draw +- injections)
    # =========================================================================
    print(f"\n=== [4] Full Symmetric Injection Grid & Power Curve for {primary_model} ===", flush=True)
    lc_p = extract_flux_series(tpf_t, masks_t, primary_model)
    ok_p = lc_p["q_ok"]
    sc_primary = float(primary_row["combined_scale"])

    # Gather base uninjected fits on 24 straylight + 24 clean holdout centers
    base_by_split = {}
    for sname, tcs in [("target_orb2_straylight", inj_stray_tcs), ("target_orb2_clean_holdout", inj_clean_tcs)]:
        bmap = {}
        for tc in tcs:
            r0 = fit_window(
                lc_p["TIME"][ok_p], lc_p["y_ppm"][ok_p], float(tc), t_grid, t_sh, t_full,
                detrend=lc_p["detrend"], bkg_coeffs=lc_p["bkg_coeffs"][ok_p], qual=lc_p["QUALITY"][ok_p],
            )
            if r0 is not None:
                bmap[float(tc)] = r0
        base_by_split[sname] = bmap

    full_inj_rows = []
    masks_inj_p = {**masks_t, "b_ped_override": lc_p["b_ped"]}
    # 4a. Matched-template PSF grid, Matched-template Uniform-flux grid, and Sharp-trapezoid PSF check
    grids = [
        ("matched_psf", "psf", (t_grid, t_sh), [-20000.0, -15000.0, -10000.0, -5000.0, -2500.0, -1000.0, 1000.0, 2500.0, 5000.0, 10000.0, 15000.0, 20000.0]),
        ("uniform_flux", "uniform", (t_grid, t_sh), [-10000.0, -5000.0, -2500.0, 2500.0, 5000.0, 10000.0]),
        ("sharp_trapezoid_psf", "psf", None, [-10000.0, -5000.0, 5000.0, 10000.0]),
    ]
    for itype, smode, tmpl_opt, amps in grids:
        for sname, bmap in base_by_split.items():
            for d_true in amps:
                d_raw = d_true * crowdsap_t
                gains, z_cals, z_raws = [], [], []
                for tc, r0 in bmap.items():
                    l_sl, h_sl = np.searchsorted(tpf_t["TIME"], [tc - 0.35, tc + 0.35])
                    sub_tpf = {
                        **tpf_t,
                        "TIME": tpf_t["TIME"][l_sl:h_sl],
                        "QUALITY": tpf_t["QUALITY"][l_sl:h_sl],
                        "FLUX": tpf_t["FLUX"][l_sl:h_sl],
                        "FLUX_BKG": tpf_t["FLUX_BKG"][l_sl:h_sl],
                        "F_TOT": tpf_t["F_TOT"][l_sl:h_sl],
                    }
                    f_inj = inject_pixel_event(
                        sub_tpf["F_TOT"], sub_tpf["TIME"], ex, masks_t, tc, med_dur, med_ing, d_raw,
                        spatial_mode=smode, template_grid_sh=tmpl_opt,
                    )
                    flux_inj = (f_inj - sub_tpf["FLUX_BKG"]).astype(np.float32)
                    lc_inj = extract_flux_series(
                        sub_tpf, masks_inj_p, primary_model,
                        f_tot_override=f_inj, flux_override=flux_inj,
                        normalize_by_med=lc_p["ref_med"],
                    )
                    lc_inj["y_ppm"] = lc_inj["y_ppm"] - 1.0e6
                    oki = lc_inj["q_ok"]
                    ri = fit_window(
                        lc_inj["TIME"][oki], lc_inj["y_ppm"][oki], tc, t_grid, t_sh, t_full,
                        detrend=lc_inj["detrend"], bkg_coeffs=lc_inj["bkg_coeffs"][oki], qual=lc_inj["QUALITY"][oki],
                    )
                    if ri is not None:
                        gains.append(ri["depth_ppm"] - r0["depth_ppm"])
                        z_raws.append(ri["z_raw"])
                        z_cals.append(ri["z_raw"] / sc_primary)
                gains = np.asarray(gains)
                z_cals = np.asarray(z_cals)
                sign = 1.0 if d_true > 0 else -1.0
                full_inj_rows.append({
                    "model": primary_model,
                    "split": sname,
                    "injection_type": itype,
                    "spatial_mode": smode,
                    "depth_true_ppm": d_true,
                    "depth_raw_ppm": d_raw,
                    "n": len(gains),
                    "mean_gain_raw_ppm": float(np.mean(gains)),
                    "median_gain_raw_ppm": float(np.median(gains)),
                    "gain_ratio": float(np.mean(gains) / d_raw),
                    "frac_bias": float(np.mean(gains) / d_raw - 1.0),
                    "power_2sig": float(np.mean(sign * z_cals >= 2.0)),
                    "power_3sig": float(np.mean(sign * z_cals >= 3.0)),
                    "median_signed_z_cal": float(np.median(sign * z_cals)),
                })

    # 4b. Posterior-draw matched symmetric (+ and -) injections (100 clean + 50 straylight draws)
    rng = np.random.default_rng(211904757)
    for sname, tcs_pool in [
        ("target_orb2_straylight", np.linspace(3274.52, 3275.56, 50)),
        ("target_orb2_clean_holdout", np.linspace(3276.20, 3285.00, 100)),
    ]:
        draw_inds = rng.choice(4096, len(tcs_pool), replace=False)
        for sign_lbl, sign in [("dimming_plus", 1.0), ("brightening_minus", -1.0)]:
            gains, z_cals, inj_raws = [], [], []
            for tc, kdraw in zip(tcs_pool, draw_inds):
                r0 = fit_window(
                    lc_p["TIME"][ok_p], lc_p["y_ppm"][ok_p], float(tc), t_grid, t_sh, t_full,
                    detrend=lc_p["detrend"], bkg_coeffs=lc_p["bkg_coeffs"][ok_p], qual=lc_p["QUALITY"][ok_p],
                )
                if r0 is None:
                    continue
                e0, pr, dur_k, frac_k, dep_k = z_post[:, kdraw]
                # Preserve exact posterior timing jitter around tc for cycle 117
                dt_timing = (e0 + 117.0 * pr) - TARGET_TC_MED
                d_raw = sign * float(dep_k) * crowdsap_t
                l_sl, h_sl = np.searchsorted(tpf_t["TIME"], [tc - 0.35, tc + 0.35])
                sub_tpf = {
                    **tpf_t,
                    "TIME": tpf_t["TIME"][l_sl:h_sl],
                    "QUALITY": tpf_t["QUALITY"][l_sl:h_sl],
                    "FLUX": tpf_t["FLUX"][l_sl:h_sl],
                    "FLUX_BKG": tpf_t["FLUX_BKG"][l_sl:h_sl],
                    "F_TOT": tpf_t["F_TOT"][l_sl:h_sl],
                }
                f_inj = inject_pixel_event(
                    sub_tpf["F_TOT"], sub_tpf["TIME"], ex, masks_t,
                    float(tc + dt_timing), float(dur_k), float(frac_k), d_raw, spatial_mode="psf",
                )
                flux_inj = (f_inj - sub_tpf["FLUX_BKG"]).astype(np.float32)
                lc_inj = extract_flux_series(
                    sub_tpf, masks_inj_p, primary_model,
                    f_tot_override=f_inj, flux_override=flux_inj,
                    normalize_by_med=lc_p["ref_med"],
                )
                lc_inj["y_ppm"] = lc_inj["y_ppm"] - 1.0e6
                oki = lc_inj["q_ok"]
                ri = fit_window(
                    lc_inj["TIME"][oki], lc_inj["y_ppm"][oki], float(tc), t_grid, t_sh, t_full,
                    detrend=lc_inj["detrend"], bkg_coeffs=lc_inj["bkg_coeffs"][oki], qual=lc_inj["QUALITY"][oki],
                )
                if ri is not None:
                    gains.append(ri["depth_ppm"] - r0["depth_ppm"])
                    z_cals.append(ri["z_raw"] / sc_primary)
                    inj_raws.append(d_raw)
            gains = np.asarray(gains)
            z_cals = np.asarray(z_cals)
            inj_raws = np.asarray(inj_raws)
            full_inj_rows.append({
                "model": primary_model,
                "split": sname,
                "injection_type": f"posterior_draws_{sign_lbl}",
                "spatial_mode": "psf",
                "depth_true_ppm": float(sign * np.mean(np.abs(inj_raws)) / crowdsap_t),
                "depth_raw_ppm": float(np.mean(inj_raws)),
                "n": len(gains),
                "mean_gain_raw_ppm": float(np.mean(gains)),
                "median_gain_raw_ppm": float(np.median(gains)),
                "gain_ratio": float(np.mean(gains) / np.mean(inj_raws)),
                "frac_bias": float(np.mean(gains) / np.mean(inj_raws) - 1.0),
                "power_2sig": float(np.mean(sign * z_cals >= 2.0)),
                "power_3sig": float(np.mean(sign * z_cals >= 3.0)),
                "median_signed_z_cal": float(np.median(sign * z_cals)),
            })

    # Write all calibration tables
    check_disk_min_gib(12.5)
    pd.DataFrame(stray_anatomy).to_csv(TABLES_DIR / "calibration_straylight_anatomy.csv", index=False)
    df_tg.to_csv(TABLES_DIR / "calibration_target_non_event_models.csv", index=False)
    df_sel.to_csv(TABLES_DIR / "calibration_model_selection.csv", index=False)
    df_tm.to_csv(TABLES_DIR / "calibration_controls_at_target_timing.csv", index=False)
    df_bt.to_csv(TABLES_DIR / "calibration_blank_pixels_at_target_timing.csv", index=False)
    df_cs.to_csv(TABLES_DIR / "calibration_controls_straylight_shifts.csv", index=False)
    df_pl.to_csv(TABLES_DIR / "calibration_control_known_planets.csv", index=False)
    df_minj.to_csv(TABLES_DIR / "calibration_model_benchmark_injections.csv", index=False)
    pd.DataFrame(full_inj_rows).to_csv(TABLES_DIR / "calibration_primary_injections_power.csv", index=False)
    pd.DataFrame(phase05_rows).to_csv(TABLES_DIR / "calibration_target_phase05_diagnostic.csv", index=False)

    # Save calibration summary JSON (to be locked in Stage 2!)
    cal_summary = {
        "stage": "PHASE_2_BLIND_CALIBRATION",
        "utc": utc_now(),
        "blinded_target_tic": TARGET_TIC,
        "blinded_cadences_verified_nan": int(tpf_t["blinded_count"]),
        "primary_model_selected": primary_model,
        "primary_model_eligible": bool(primary_row["eligible_primary"]),
        "locked_noise_parameters": {
            "primary_model": primary_model,
            "target_spoc_crowdsap": crowdsap_t,
            "target_clean_hold_scale": float(primary_row["clean_hold_scale"]) if "clean_hold_scale" in primary_row else float(df_tg.loc[df_tg["model"] == primary_model, "clean_hold_scale"].iloc[0]),
            "target_stray_all_scale": float(primary_row["stray_all_scale"]),
            "c2_controls_med_stray_scale": float(primary_row["ctrl_c2_med_stray_scale"]),
            "locked_scale_cal": sc_primary,
            "target_stray_med_se_raw_ppm": float(primary_row["stray_all_se"]),
            "target_stray_expected_err_cal_raw_ppm": float(primary_row["combined_stray_err_cal"]),
            "target_stray_expected_err_cal_corr_ppm": float(primary_row["combined_stray_err_cal"] / crowdsap_t),
            "c2_blank_max_abs_z_at_tc": float(primary_row["c2_blank_max_abs_z_at_tc"]),
            "c2_ctrl_star_max_abs_z_at_tc": float(primary_row["c2_ctrl_star_max_abs_z_at_tc"]),
        },
        "peak_rss_gib": round(peak_rss_gib(), 4),
        "free_disk_gib": round(check_disk_min_gib(12.5), 4),
    }
    (TABLES_DIR / "calibration_summary.json").write_bytes(
        (json.dumps(cal_summary, indent=2, allow_nan=False) + "\n").encode("utf-8")
    )
    print("\n=== Full Primary Injection Power Summary ===", flush=True)
    df_fi = pd.DataFrame(full_inj_rows)
    for _, r in df_fi.iterrows():
        print(
            f"  {r['split']:25s} {r['injection_type']:26s} d_true={r['depth_true_ppm']:+8.0f} "
            f"gain/inj={r['gain_ratio']:+.3f} pow3={r['power_3sig']:.2f} med_z={r['median_signed_z_cal']:+.2f}",
            flush=True,
        )
    print(f"\nCalibration DONE. peak_rss={cal_summary['peak_rss_gib']:.3f} GiB, free_disk={cal_summary['free_disk_gib']:.3f} GiB", flush=True)


if __name__ == "__main__":
    main()
