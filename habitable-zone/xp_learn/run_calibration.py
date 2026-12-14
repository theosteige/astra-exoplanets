"""Run Leave-Star-Out calibration strictly on the 93 `cal_dev` learn stars and freeze model.

NEVER accesses `holdout_learn`, `audit`, or target rows.
"""
from __future__ import annotations

import json
import math
import os
import resource
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta as beta_dist

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import xp_detector as xd

OUT_DIR = HERE / "outputs"


def quantiles(arr: np.ndarray) -> dict:
    a = np.asarray(arr, dtype=np.float64)
    a = a[np.isfinite(a)]
    qs = [0.0, 0.01, 0.05, 0.16, 0.50, 0.84, 0.95, 0.99, 1.0]
    names = ["min", "q01", "q05", "q16", "med", "q84", "q95", "q99", "max"]
    return {k: float(v) for k, v in zip(names, np.quantile(a, qs))}


def clopper_upper95(k: int, n: int) -> float:
    return float(beta_dist.ppf(0.95, k + 1, n - k)) if k < n else 1.0


def synthetic_orbit_track(t_days: np.ndarray, rho0: float, pa0_deg: float, dpa_deg: float = 45.0, drho_frac: float = 0.25):
    """Smooth Keplerian-like arc over the 5.5-year DR4 baseline (t ~ 1720..3630 d)."""
    u = (t_days - 2675.0) / 950.0  # roughly [-1, +1]
    rho_t = np.clip(rho0 * (1.0 + drho_frac * 0.5 * (u**2 - 0.33)), 35.0, 550.0)
    pa_t = (pa0_deg + 0.5 * dpa_deg * u) % 360.0
    return rho_t, pa_t


def main() -> None:
    t_start = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    print("=== STEP 1: Load verified `cal_dev` split ONLY (93 stars) ===", flush=True)
    cal_meta, xp_df, im_df = xd.load_learn_tables("cal_dev")
    libs = xd.load_static_template_libraries()
    assert len(cal_meta) == 93, f"Expected 93 cal_dev stars, got {len(cal_meta)}"

    raw_by_band = {}
    fit_by_band = {}
    disp_by_band = {}
    disp_diag = {}
    for band in ("rp", "bp"):
        raw = xd.extract_star_transits(xp_df, im_df, cal_meta, band=band)
        disp_p, diag = xd.fit_dispersion_from_cal_stars(raw, libs, band=band)
        fits = {}
        for sid, rows in raw.items():
            f = xd.prepare_star(rows, band=band)
            if f is not None:
                fits[sid] = f
        raw_by_band[band] = raw
        fit_by_band[band] = fits
        disp_by_band[band] = disp_p
        disp_diag[band] = diag
        print(
            f"  Band {band.upper()}: extracted={len(raw)}/93, clean_fit={len(fits)}/93, "
            f"disp={np.round(disp_p, 4).tolist()}, rms={diag['rms_by_bin']}",
            flush=True,
        )

    # ------------------------------------------------------------------
    # STEP 2: 5-Fold Leave-Star-Out (LSO) Calibration on `cal_dev`
    # ------------------------------------------------------------------
    print("\n=== STEP 2: 5-Fold LSO Null Calibration on 93 `cal_dev` stars ===", flush=True)
    sids_rp = sorted(fit_by_band["rp"].keys())
    fold_of = {sid: i % 5 for i, sid in enumerate(sids_rp)}

    lso_models = {"rp": {}, "bp": {}}
    for band in ("rp", "bp"):
        for fold in range(5):
            train_fits = {sid: st for sid, st in fit_by_band[band].items() if fold_of.get(sid, -1) != fold}
            lso_models[band][fold] = xd.fit_calibration_model(train_fits, disp_by_band[band], libs, band=band)
        print(
            f"  LSO {band.upper()} fold (sig_du, rho1, kappa):",
            [(round(m["sig_du"], 4), round(m["rho1"], 3), round(m["kappa"], 3)) for m in lso_models[band].values()],
            flush=True,
        )

    # Evaluate 2D null maps AND directional fixed-path null distributions (strictly out-of-fold!)
    null_2d_tables = {}
    null_dir_tables = {}
    null_summary = {}

    dir_rhos = [40.0, 80.0, 120.0, 200.0, 300.0, 400.0, 500.0]
    dir_pas = [15.0, 75.0, 135.0, 195.0, 255.0, 315.0]  # 42 fixed directional test points per star

    for band in ("rp", "bp"):
        for mode in ("shape", "anchored"):
            key = f"{band}_{mode}"
            t1 = time.time()
            map_rows = []
            dir_rows = []
            for sid in sorted(fit_by_band[band].keys()):
                mod = lso_models[band][fold_of[sid]]
                ws = xd.build_star_workspace(fit_by_band[band][sid], mod, mode=mode)
                mdf = xd.score_workspace_map(ws)
                map_rows.append(xd.summarize_map(mdf, ws, thr_emp=4.5, half_thr_emp=2.0))
                # Fixed directional test points (no 2D look-elsewhere)
                for rho in dir_rhos:
                    for pa in dir_pas:
                        sc = xd.score_workspace_path(ws, rho, pa)
                        dir_rows.append(
                            dict(
                                sid=sid, rho=rho, pa=pa,
                                z_emp=sc["z_emp"], z_model=sc["z_model"],
                                z_early_emp=sc["z_early_emp"], z_late_emp=sc["z_late_emp"],
                                z_early_model=sc["z_early_model"], z_late_model=sc["z_late_model"],
                                r_hat=sc["r_hat"],
                            )
                        )
            df_2d = pd.DataFrame(map_rows)
            df_dir = pd.DataFrame(dir_rows)
            null_2d_tables[key] = df_2d
            null_dir_tables[key] = df_dir
            df_2d.to_csv(OUT_DIR / f"cal_lso_null_2d_{key}.csv", index=False, float_format="%.6g")

            # Summarize null tails for both 2D map and 1D directional path
            n_stars = len(df_2d)
            dir_pos35 = (df_dir["z_emp"] >= 3.5) & (df_dir["z_early_emp"] >= 1.0) & (df_dir["z_late_emp"] >= 1.0)
            dir_neg35 = (df_dir["z_emp"] <= -3.5) & (df_dir["z_early_emp"] <= -1.0) & (df_dir["z_late_emp"] <= -1.0)
            dir_pos30 = (df_dir["z_emp"] >= 3.0) & (df_dir["z_early_emp"] >= 1.0) & (df_dir["z_late_emp"] >= 1.0)
            dir_neg30 = (df_dir["z_emp"] <= -3.0) & (df_dir["z_early_emp"] <= -1.0) & (df_dir["z_late_emp"] <= -1.0)

            s_info = dict(
                n_stars=n_stars,
                map_2d=dict(
                    max_z_emp=quantiles(df_2d["max_z_emp"]),
                    min_z_emp=quantiles(df_2d["min_z_emp"]),
                    std_z_emp=quantiles(df_2d["std_z_emp"]),
                    max_z_model=quantiles(df_2d["max_z_model"]),
                    min_z_model=quantiles(df_2d["min_z_model"]),
                    chi_med=quantiles(df_2d["chi_med"]),
                    cons_counts_emp={
                        str(thr): dict(
                            pos=int((df_2d["pos_cons_emp"] >= thr).sum()),
                            neg=int((df_2d["neg_cons_emp"] <= -thr).sum()),
                            pos_upper95=clopper_upper95(int((df_2d["pos_cons_emp"] >= thr).sum()), n_stars),
                            neg_upper95=clopper_upper95(int((df_2d["neg_cons_emp"] <= -thr).sum()), n_stars),
                        )
                        for thr in (3.5, 4.0, 4.5, 5.0)
                    },
                    cons_counts_model={
                        str(thr): dict(
                            pos=int((df_2d["pos_cons_model"] >= thr).sum()),
                            neg=int((df_2d["neg_cons_model"] <= -thr).sum()),
                        )
                        for thr in (4.5, 5.0, 6.0)
                    },
                ),
                directional_1d=dict(
                    n_evals=len(df_dir),
                    z_emp=quantiles(df_dir["z_emp"]),
                    z_model=quantiles(df_dir["z_model"]),
                    pass_3p0_emp=dict(
                        pos_frac=float(dir_pos30.mean()),
                        neg_frac=float(dir_neg30.mean()),
                        pos_stars=int(df_dir.loc[dir_pos30, "sid"].nunique()),
                        neg_stars=int(df_dir.loc[dir_neg30, "sid"].nunique()),
                    ),
                    pass_3p5_emp=dict(
                        pos_frac=float(dir_pos35.mean()),
                        neg_frac=float(dir_neg35.mean()),
                        pos_stars=int(df_dir.loc[dir_pos35, "sid"].nunique()),
                        neg_stars=int(df_dir.loc[dir_neg35, "sid"].nunique()),
                    ),
                ),
            )
            null_summary[key] = s_info
            print(
                f"  [{key:11s}] ({time.time()-t1:4.1f}s) 2D Z_emp q05/med/q95/max: "
                f"pos={s_info['map_2d']['max_z_emp']['q95']:+.2f}/{s_info['map_2d']['max_z_emp']['max']:+.2f} "
                f"neg={s_info['map_2d']['min_z_emp']['q05']:+.2f}/{s_info['map_2d']['min_z_emp']['min']:+.2f} "
                f"| cons>=4.5 pos={s_info['map_2d']['cons_counts_emp']['4.5']['pos']}/93 "
                f"neg={s_info['map_2d']['cons_counts_emp']['4.5']['neg']}/93 "
                f"| 1D Z_emp q01/q99={s_info['directional_1d']['z_emp']['q01']:+.2f}/{s_info['directional_1d']['z_emp']['q99']:+.2f} "
                f"| 1D>=3.5 pos={s_info['directional_1d']['pass_3p5_emp']['pos_frac']:.4f} "
                f"neg={s_info['directional_1d']['pass_3p5_emp']['neg_frac']:.4f}",
                flush=True,
            )

    # ------------------------------------------------------------------
    # STEP 3: Non-Linear Raw-Flux Injection/Recovery Grid on `cal_dev`
    # ------------------------------------------------------------------
    print("\n=== STEP 3: Non-Linear Injection/Recovery Grid on 18 Stratified `cal_dev` Stars ===", flush=True)
    # Stratified 18 cal_dev stars across G magnitude (13.49..15.95)
    sub_meta = cal_meta.loc[sids_rp].sort_values("phot_g_mean_mag")
    inj_sids = sub_meta.iloc[np.linspace(0, len(sub_meta) - 1, 18, dtype=int)].index.tolist()
    print(f"  Selected 18 cal_dev stars, G=[{cal_meta.loc[inj_sids,'phot_g_mean_mag'].min():.2f}, {cal_meta.loc[inj_sids,'phot_g_mean_mag'].max():.2f}]", flush=True)

    # Precompute clean directional baselines for the 18 stars
    grid_rhos = [40.0, 60.0, 80.0, 100.0, 120.0, 150.0, 200.0, 300.0, 400.0, 500.0]
    grid_dgs = [2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 7.5]
    rng = np.random.default_rng(2026121401)

    grid_rows = []
    t2 = time.time()
    for j, sid in enumerate(inj_sids):
        mod_rp = lso_models["rp"][fold_of[sid]]
        pa_inj = float((41.0 * j + 17.5) % 360.0)
        pa_test = float((pa_inj - 2.5) % 360.0)  # realistic 2.5-deg off-grid PA offset
        ws_clean_sh = xd.build_star_workspace(fit_by_band["rp"][sid], mod_rp, mode="shape")
        ws_clean_an = xd.build_star_workspace(fit_by_band["rp"][sid], mod_rp, mode="anchored")

        for rho in grid_rhos:
            c_sh = xd.score_workspace_path(ws_clean_sh, rho, pa_test)
            c_an = xd.score_workspace_path(ws_clean_an, rho, pa_test)
            for dG in grid_dgs:
                props = xd.coeval_companion_props(dG, libs, host_bprp=cal_meta.loc[sid, "bp_rp"])
                for sign in (+1, -1):
                    inj_raw = xd.inject_companion_raw(
                        raw_by_band["rp"][sid], fit_by_band["rp"][sid], disp_by_band["rp"], libs,
                        rho_mas=rho, pa_deg=pa_inj, dG=dG, band="rp", sign=sign,
                        astrom_pull="none", template_source="btsettl", rng=rng,
                    )
                    sfit_i = xd.prepare_star(inj_raw, band="rp")
                    if sfit_i is None:
                        continue
                    ws_sh = xd.build_star_workspace(sfit_i, mod_rp, mode="shape")
                    ws_an = xd.build_star_workspace(sfit_i, mod_rp, mode="anchored")
                    r_sh = xd.score_workspace_path(ws_sh, rho, pa_test)
                    r_an = xd.score_workspace_path(ws_an, rho, pa_test)
                    grid_rows.append(
                        dict(
                            sid=sid, gmag=float(cal_meta.loc[sid, "phot_g_mean_mag"]),
                            col=float(cal_meta.loc[sid, "bp_rp"]), rho=rho, dG=dG,
                            dRP=props["dRP"], dBP=props["dBP"], teff2=props["teff2"],
                            sign=sign,
                            clean_sh_ze=c_sh["z_emp"], clean_an_ze=c_an["z_emp"],
                            sh_ze=r_sh["z_emp"], sh_zm=r_sh["z_model"],
                            sh_e0=r_sh["z_early_emp"], sh_e1=r_sh["z_late_emp"],
                            sh_rhat=r_sh["r_hat"],
                            an_ze=r_an["z_emp"], an_zm=r_an["z_model"],
                            an_e0=r_an["z_early_emp"], an_e1=r_an["z_late_emp"],
                            an_rhat=r_an["r_hat"],
                            lin_snr_sh=props["rRP"] * math.sqrt(c_sh["B"]),
                            lin_snr_an=props["rRP"] * math.sqrt(c_an["B"]),
                        )
                    )
        if (j + 1) % 6 == 0:
            print(f"  Injection grid progress: {j+1}/18 stars ({len(grid_rows)} trials, {time.time()-t2:.1f}s)", flush=True)

    df_grid = pd.DataFrame(grid_rows)
    df_grid.to_csv(OUT_DIR / "cal_lso_inject_grid.csv.gz", index=False, float_format="%.6g", compression={"method": "gzip", "mtime": 0})

    # Compute signed hit rates for directional (Z>=3.5 & halves>=1.0) and 2D-equivalent (Z>=4.5 & halves>=2.0)
    for prefix in ("sh", "an"):
        sg = df_grid["sign"].to_numpy()
        df_grid[f"{prefix}_hit_1d"] = (sg * df_grid[f"{prefix}_ze"] >= 3.5) & (sg * df_grid[f"{prefix}_e0"] >= 1.0) & (sg * df_grid[f"{prefix}_e1"] >= 1.0)
        df_grid[f"{prefix}_hit_2d"] = (sg * df_grid[f"{prefix}_ze"] >= 4.5) & (sg * df_grid[f"{prefix}_e0"] >= 2.0) & (sg * df_grid[f"{prefix}_e1"] >= 2.0)
        df_grid[f"{prefix}_resp"] = sg * (df_grid[f"{prefix}_ze"] - df_grid[f"clean_{prefix}_ze"])

    grid_agg = (
        df_grid.groupby(["rho", "dG", "sign"])
        .agg(
            n=("sh_ze", "size"),
            dRP=("dRP", "median"),
            sh_ze_med=("sh_ze", lambda s: float(np.median(s))),
            sh_resp_med=("sh_resp", "median"),
            sh_hit_1d=("sh_hit_1d", "mean"),
            sh_hit_2d=("sh_hit_2d", "mean"),
            an_ze_med=("an_ze", lambda s: float(np.median(s))),
            an_resp_med=("an_resp", "median"),
            an_hit_1d=("an_hit_1d", "mean"),
            an_hit_2d=("an_hit_2d", "mean"),
            lin_snr_sh=("lin_snr_sh", "median"),
        )
        .reset_index()
    )
    grid_agg.to_csv(OUT_DIR / "cal_lso_inject_summary.csv", index=False, float_format="%.5g")

    # ------------------------------------------------------------------
    # STEP 4: Projection & Processing Attenuation Stress Suite + BP Control
    # ------------------------------------------------------------------
    print("\n=== STEP 4: Projection & Processing Attenuation Stress Suite (18 `cal_dev` stars) ===", flush=True)
    stress_cases = [
        ("base", dict(astrom_pull="none", template_source="btsettl", age_gyr=5.0, contrast_variant="nom", ac_sigma=200.0, photpipe_mask_sigma=None, pa_off=2.5, orbit=False)),
        ("astrom_pull_resolved", dict(astrom_pull="resolved", template_source="btsettl", age_gyr=5.0, contrast_variant="nom", ac_sigma=200.0, photpipe_mask_sigma=None, pa_off=2.5, orbit=False)),
        ("astrom_pull_full", dict(astrom_pull="full", template_source="btsettl", age_gyr=5.0, contrast_variant="nom", ac_sigma=200.0, photpipe_mask_sigma=None, pa_off=2.5, orbit=False)),
        ("template_pyhammer", dict(astrom_pull="none", template_source="pyhammer", age_gyr=5.0, contrast_variant="nom", ac_sigma=200.0, photpipe_mask_sigma=None, pa_off=2.5, orbit=False)),
        ("faint_8gyr_adv", dict(astrom_pull="none", template_source="btsettl", age_gyr=8.0, contrast_variant="adv_faint", ac_sigma=200.0, photpipe_mask_sigma=None, pa_off=2.5, orbit=False)),
        ("photpipe_mask_4sig", dict(astrom_pull="none", template_source="btsettl", age_gyr=5.0, contrast_variant="nom", ac_sigma=200.0, photpipe_mask_sigma=4.0, pa_off=2.5, orbit=False)),
        ("ac280_pa5deg", dict(astrom_pull="none", template_source="btsettl", age_gyr=5.0, contrast_variant="nom", ac_sigma=280.0, photpipe_mask_sigma=None, pa_off=5.0, orbit=False)),
        ("orbital_arc_45deg", dict(astrom_pull="resolved", template_source="btsettl", age_gyr=5.0, contrast_variant="nom", ac_sigma=200.0, photpipe_mask_sigma=None, pa_off=2.5, orbit=True)),
    ]
    stress_rhos = [40.0, 80.0, 120.0, 200.0, 300.0, 400.0, 500.0]
    stress_dgs = [3.0, 4.5, 6.0, 7.0]
    stress_rows = []
    t3 = time.time()

    for case_name, kw in stress_cases:
        for j, sid in enumerate(inj_sids):
            mod_rp = lso_models["rp"][fold_of[sid]]
            pa_inj = float((53.0 * j + 11.0) % 360.0)
            pa_test = float((pa_inj - kw["pa_off"]) % 360.0)
            t_raw = np.array([x["t"] for x in raw_by_band["rp"][sid]])
            for rho in stress_rhos:
                if kw["orbit"]:
                    r_inj, p_inj = synthetic_orbit_track(t_raw, rho, pa_inj)
                else:
                    r_inj, p_inj = rho, pa_inj
                for dG in stress_dgs:
                    inj_raw = xd.inject_companion_raw(
                        raw_by_band["rp"][sid], fit_by_band["rp"][sid], disp_by_band["rp"], libs,
                        rho_mas=r_inj, pa_deg=p_inj, dG=dG, band="rp", sign=+1,
                        astrom_pull=kw["astrom_pull"], template_source=kw["template_source"],
                        age_gyr=kw["age_gyr"], contrast_variant=kw["contrast_variant"],
                        ac_sigma=kw["ac_sigma"], photpipe_mask_sigma=kw["photpipe_mask_sigma"], rng=rng,
                    )
                    sfit_i = xd.prepare_star(inj_raw, band="rp")
                    if sfit_i is None:
                        continue
                    ws_sh = xd.build_star_workspace(sfit_i, mod_rp, mode="shape")
                    ws_an = xd.build_star_workspace(sfit_i, mod_rp, mode="anchored")
                    if kw["orbit"]:
                        r_ev, p_ev = synthetic_orbit_track(ws_sh["t"], rho, pa_test)
                    else:
                        r_ev, p_ev = rho, pa_test
                    r_sh = xd.score_workspace_path(ws_sh, r_ev, p_ev)
                    r_an = xd.score_workspace_path(ws_an, r_ev, p_ev)
                    stress_rows.append(
                        dict(
                            case=case_name, sid=sid, rho=rho, dG=dG,
                            sh_ze=r_sh["z_emp"], sh_hit_1d=(r_sh["z_emp"] >= 3.5) and (r_sh["z_early_emp"] >= 1.0) and (r_sh["z_late_emp"] >= 1.0),
                            sh_hit_2d=(r_sh["z_emp"] >= 4.5) and (r_sh["z_early_emp"] >= 2.0) and (r_sh["z_late_emp"] >= 2.0),
                            an_ze=r_an["z_emp"], an_hit_1d=(r_an["z_emp"] >= 3.5) and (r_an["z_early_emp"] >= 1.0) and (r_an["z_late_emp"] >= 1.0),
                            an_hit_2d=(r_an["z_emp"] >= 4.5) and (r_an["z_early_emp"] >= 2.0) and (r_an["z_late_emp"] >= 2.0),
                        )
                    )
        print(f"  Stress case `{case_name:22s}` done ({time.time()-t3:.1f}s)", flush=True)

    df_stress = pd.DataFrame(stress_rows)
    stress_agg = (
        df_stress.groupby(["case", "rho", "dG"])
        .agg(
            n=("sh_ze", "size"),
            sh_ze_med=("sh_ze", "median"),
            sh_hit_1d=("sh_hit_1d", "mean"),
            sh_hit_2d=("sh_hit_2d", "mean"),
            an_ze_med=("an_ze", "median"),
            an_hit_1d=("an_hit_1d", "mean"),
            an_hit_2d=("an_hit_2d", "mean"),
        )
        .reset_index()
    )
    stress_agg.to_csv(OUT_DIR / "cal_lso_attenuation_stress.csv", index=False, float_format="%.5g")

    # BP Chromatic Consistency & Negative Control Check on 18 cal_dev stars
    bp_ctrl_rows = []
    for j, sid in enumerate(inj_sids):
        if sid not in fit_by_band["bp"]:
            continue
        mod_bp = lso_models["bp"][fold_of[sid]]
        pa_inj = float((41.0 * j + 17.5) % 360.0)
        pa_test = float((pa_inj - 2.5) % 360.0)
        for rho in [80.0, 120.0, 300.0, 500.0]:
            for dG in [2.0, 3.0, 5.0, 6.0]:
                inj_bp = xd.inject_companion_raw(
                    raw_by_band["bp"][sid], fit_by_band["bp"][sid], disp_by_band["bp"], libs,
                    rho_mas=rho, pa_deg=pa_inj, dG=dG, band="bp", sign=+1,
                    astrom_pull="resolved", template_source="btsettl", rng=rng,
                )
                sfit_bp = xd.prepare_star(inj_bp, band="bp")
                if sfit_bp is None:
                    continue
                ws_bp = xd.build_star_workspace(sfit_bp, mod_bp, mode="shape")
                r_bp = xd.score_workspace_path(ws_bp, rho, pa_test)
                bp_ctrl_rows.append(
                    dict(
                        sid=sid, rho=rho, dG=dG,
                        bp_ze=r_bp["z_emp"],
                        bp_hit_1d=(r_bp["z_emp"] >= 3.5) and (r_bp["z_early_emp"] >= 1.0) and (r_bp["z_late_emp"] >= 1.0),
                    )
                )
    df_bp_ctrl = pd.DataFrame(bp_ctrl_rows)
    bp_ctrl_agg = df_bp_ctrl.groupby(["rho", "dG"]).agg(n=("bp_ze", "size"), bp_ze_med=("bp_ze", "median"), bp_hit_1d=("bp_hit_1d", "mean")).reset_index()
    bp_ctrl_agg.to_csv(OUT_DIR / "cal_lso_bp_chromatic.csv", index=False, float_format="%.5g")

    # ------------------------------------------------------------------
    # STEP 5: Fit & Freeze Final Models on ALL 93 `cal_dev` Stars
    # ------------------------------------------------------------------
    print("\n=== STEP 5: Freeze Calibrated Models (93 `cal_dev` stars, ZERO `holdout_learn`) ===", flush=True)
    frozen_models = {
        band: xd.fit_calibration_model(fit_by_band[band], disp_by_band[band], libs, band=band)
        for band in ("rp", "bp")
    }
    # Lock empirical thresholds purely from cal_dev LSO null tails:
    # - 2D blind map: |Z_emp| >= 4.5 AND both early & late halves >= 2.0 (cal_dev FPR <= 1/93 = 1.1%)
    # - 1D specified orbital path: |Z_emp| >= 3.5 AND both early & late halves >= 1.0 (cal_dev FPR < 0.2%)
    thresholds = {
        "rp_shape": dict(map_z_emp=4.5, map_half_emp=2.0, path_z_emp=3.5, path_half_emp=1.0, role="primary"),
        "rp_anchored": dict(map_z_emp=4.5, map_half_emp=2.0, path_z_emp=3.5, path_half_emp=1.0, role="secondary_comparison"),
        "bp_shape": dict(map_z_emp=4.5, map_half_emp=2.0, path_z_emp=3.5, path_half_emp=1.0, role="chromatic_control"),
        "bp_anchored": dict(map_z_emp=4.5, map_half_emp=2.0, path_z_emp=3.5, path_half_emp=1.0, role="chromatic_control"),
    }
    model_metadata = dict(
        version="xp_detector_v1",
        plan_lock_sha256=xd.PLAN_LOCK_SHA256,
        cal_split="cal_dev",
        cal_dev_stars=len(cal_meta),
        cal_dev_source_ids=sorted(map(int, cal_meta.index.tolist())),
        dispersion_fit=disp_diag,
    )
    model_path = OUT_DIR / "frozen_xp_model.npz"
    xd.save_frozen_model(model_path, frozen_models, thresholds, model_metadata)

    # Write lock file before holdout evaluation!
    lock_items = [HERE / "xp_detector.py", model_path]
    lock_txt = "".join(f"{xd.sha256_file(p)}  {p.relative_to(HERE)}\n" for p in lock_items)
    (OUT_DIR / "frozen_model.sha256").write_text(lock_txt)

    # Save complete calibration summary JSON
    max_rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024.0 * 1024.0)
    cal_summary = dict(
        cal_dev_n_stars=len(cal_meta),
        dispersion=disp_diag,
        frozen_band_params={
            b: {k: v for k, v in m.items() if k in ("sig_du", "rho1", "kappa", "canonical_teff", "n_cal_stars", "n_cal_transits")}
            for b, m in frozen_models.items()
        },
        thresholds=thresholds,
        lso_null=null_summary,
        frozen_model_sha256=xd.sha256_file(model_path),
        detector_py_sha256=xd.sha256_file(HERE / "xp_detector.py"),
        runtime_s=round(time.time() - t_start, 2),
        max_rss_mb=round(max_rss_mb, 1),
    )
    (OUT_DIR / "cal_dev_summary.json").write_text(json.dumps(cal_summary, indent=2) + "\n")

    print(f"\nFrozen model saved: {model_path} ({model_path.stat().st_size/1024:.1f} KB)")
    print(f"Max RSS: {max_rss_mb:.1f} MB | Total runtime: {time.time()-t_start:.1f}s", flush=True)


if __name__ == "__main__":
    main()
