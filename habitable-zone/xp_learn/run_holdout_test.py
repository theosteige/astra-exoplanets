"""Evaluate the FROZEN XP companion detector on the untouched 63 `holdout_learn` stars.

Strictly verifies `outputs/frozen_model.sha256` BEFORE loading any `holdout_learn` rows.
NEVER accesses `audit` (87 stars) or target (EPIC 211904757).
"""
from __future__ import annotations

import json
import math
import resource
import sys
import time
from pathlib import Path
from typing import Dict, Tuple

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
    u = (t_days - 2675.0) / 950.0
    rho_t = np.clip(rho0 * (1.0 + drho_frac * 0.5 * (u**2 - 0.33)), 35.0, 550.0)
    pa_t = (pa0_deg + 0.5 * dpa_deg * u) % 360.0
    return rho_t, pa_t


def verify_frozen_lock() -> Tuple[Path, Dict[str, str]]:
    lock_path = OUT_DIR / "frozen_model.sha256"
    assert lock_path.is_file(), f"Missing frozen lock: {lock_path}"
    verified = {}
    for line in lock_path.read_text().splitlines():
        digest, rel = line.split(maxsplit=1)
        p = HERE / rel
        assert p.is_file(), f"Locked file missing: {p}"
        actual = xd.sha256_file(p)
        assert actual == digest, f"Lock SHA-256 mismatch for {rel}: {actual} != {digest}"
        verified[rel] = digest
    return OUT_DIR / "frozen_xp_model.npz", verified


def main() -> None:
    t_start = time.time()
    print("=== STEP 1: Verify frozen detector lock BEFORE opening `holdout_learn` ===", flush=True)
    model_path, locked_hashes = verify_frozen_lock()
    models, thresholds, model_meta = xd.load_frozen_model(model_path)
    cal_sids = set(model_meta["cal_dev_source_ids"])
    print("  Verified locked hashes:", locked_hashes, flush=True)

    print("\n=== STEP 2: Load untouched `holdout_learn` split (63 stars) ===", flush=True)
    hold_meta, xp_df, im_df = xd.load_learn_tables("holdout_learn")
    libs = xd.load_static_template_libraries()
    assert len(hold_meta) == 63, f"Expected 63 holdout_learn stars, got {len(hold_meta)}"
    assert set(hold_meta.index.tolist()).isdisjoint(cal_sids), "Overlap between cal_dev and holdout_learn!"

    # Build synthetic unaltered orbital trajectories per star to test turnkey `apply_frozen_detector`
    trajectories = {}
    for j, sid in enumerate(sorted(hold_meta.index.tolist())):
        tracks = []
        for k, rho0 in enumerate([80.0, 200.0, 350.0, 480.0]):
            pa0 = float((67.0 * j + 89.0 * k + 23.0) % 360.0)
            tracks.append(
                dict(
                    name=f"orbit_{int(rho0)}mas",
                    rho_fn=lambda t, r0=rho0, p0=pa0: synthetic_orbit_track(t, r0, p0)[0],
                    pa_fn=lambda t, r0=rho0, p0=pa0: synthetic_orbit_track(t, r0, p0)[1],
                )
            )
        trajectories[int(sid)] = tracks

    print("\n=== STEP 3: Run Frozen Turnkey Detector (`apply_frozen_detector`) on 63 Unaltered Holdout Stars ===", flush=True)
    t1 = time.time()
    applied = xd.apply_frozen_detector(
        model_path=model_path,
        xp_df=xp_df,
        im_df=im_df,
        meta_df=hold_meta,
        modes=("shape", "anchored"),
        bands=("rp", "bp"),
        trajectories=trajectories,
    )
    print(f"  Turnkey evaluation finished in {time.time()-t1:.1f}s", flush=True)

    # Also compute 42 fixed directional evaluations per holdout star for 1D null calibration check
    raw_by_band = {b: xd.extract_star_transits(xp_df, im_df, hold_meta, band=b) for b in ("rp", "bp")}
    fit_by_band = {}
    for b in ("rp", "bp"):
        fits = {}
        for sid, rows in raw_by_band[b].items():
            f = xd.prepare_star(rows, band=b)
            if f is not None:
                fits[sid] = f
        fit_by_band[b] = fits

    dir_rhos = [40.0, 80.0, 120.0, 200.0, 300.0, 400.0, 500.0]
    dir_pas = [15.0, 75.0, 135.0, 195.0, 255.0, 315.0]
    hold_null_summary = {}

    for band in ("rp", "bp"):
        for mode in ("shape", "anchored"):
            key = f"{band}_{mode}"
            df_2d = applied["maps"][key]
            df_orb = applied["paths"][key]
            df_2d.to_csv(OUT_DIR / f"holdout_null_2d_{key}.csv", index=False, float_format="%.6g")
            df_orb.to_csv(OUT_DIR / f"holdout_null_orbits_{key}.csv", index=False, float_format="%.6g")

            dir_rows = []
            for sid in sorted(fit_by_band[band].keys()):
                ws = xd.build_star_workspace(fit_by_band[band][sid], models[band], mode=mode)
                for rho in dir_rhos:
                    for pa in dir_pas:
                        sc = xd.score_workspace_path(ws, rho, pa)
                        dir_rows.append(
                            dict(
                                sid=sid, rho=rho, pa=pa,
                                z_emp=sc["z_emp"], z_model=sc["z_model"],
                                z_early_emp=sc["z_early_emp"], z_late_emp=sc["z_late_emp"],
                            )
                        )
            df_dir = pd.DataFrame(dir_rows)
            n_stars = len(df_2d)
            d_p35 = (df_dir["z_emp"] >= 3.5) & (df_dir["z_early_emp"] >= 1.0) & (df_dir["z_late_emp"] >= 1.0)
            d_n35 = (df_dir["z_emp"] <= -3.5) & (df_dir["z_early_emp"] <= -1.0) & (df_dir["z_late_emp"] <= -1.0)
            o_p35 = (df_orb["z_emp"] >= 3.5) & (df_orb["z_early_emp"] >= 1.0) & (df_orb["z_late_emp"] >= 1.0)
            o_n35 = (df_orb["z_emp"] <= -3.5) & (df_orb["z_early_emp"] <= -1.0) & (df_orb["z_late_emp"] <= -1.0)

            s_info = dict(
                n_stars=n_stars,
                coverage_frac=float(n_stars / len(hold_meta)),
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
                ),
                directional_1d=dict(
                    n_evals=len(df_dir),
                    z_emp=quantiles(df_dir["z_emp"]),
                    z_model=quantiles(df_dir["z_model"]),
                    pass_3p5_emp=dict(
                        pos_frac=float(d_p35.mean()),
                        neg_frac=float(d_n35.mean()),
                        pos_stars=int(df_dir.loc[d_p35, "sid"].nunique()),
                        neg_stars=int(df_dir.loc[d_n35, "sid"].nunique()),
                    ),
                ),
                orbits_unaltered=dict(
                    n_tracks=len(df_orb),
                    z_emp=quantiles(df_orb["z_emp"]),
                    pass_3p5_pos=int(o_p35.sum()),
                    pass_3p5_neg=int(o_n35.sum()),
                ),
            )
            hold_null_summary[key] = s_info
            print(
                f"  [{key:11s}] Holdout N={n_stars}/63 | 2D Z_emp q95/max: "
                f"pos={s_info['map_2d']['max_z_emp']['q95']:+.2f}/{s_info['map_2d']['max_z_emp']['max']:+.2f} "
                f"neg={s_info['map_2d']['min_z_emp']['q05']:+.2f}/{s_info['map_2d']['min_z_emp']['min']:+.2f} "
                f"| cons>=4.5 pos={s_info['map_2d']['cons_counts_emp']['4.5']['pos']}/{n_stars} "
                f"neg={s_info['map_2d']['cons_counts_emp']['4.5']['neg']}/{n_stars} "
                f"| 1D>=3.5 pos={s_info['directional_1d']['pass_3p5_emp']['pos_frac']:.4f} "
                f"neg={s_info['directional_1d']['pass_3p5_emp']['neg_frac']:.4f} "
                f"| orbits pos={s_info['orbits_unaltered']['pass_3p5_pos']}/{len(df_orb)} "
                f"neg={s_info['orbits_unaltered']['pass_3p5_neg']}/{len(df_orb)}",
                flush=True,
            )

    # ------------------------------------------------------------------
    # STEP 4: Out-of-Sample Non-Linear Injection/Recovery on Holdout Stars
    # ------------------------------------------------------------------
    print("\n=== STEP 4: Out-of-Sample Injection/Recovery on 18 Stratified `holdout_learn` Stars ===", flush=True)
    sids_rp = sorted(fit_by_band["rp"].keys())
    sub_meta = hold_meta.loc[sids_rp].sort_values("phot_g_mean_mag")
    inj_sids = sub_meta.iloc[np.linspace(0, len(sub_meta) - 1, 18, dtype=int)].index.tolist()
    rng = np.random.default_rng(2026121499)

    grid_rhos = [40.0, 60.0, 80.0, 100.0, 120.0, 150.0, 200.0, 300.0, 400.0, 500.0]
    grid_dgs = [2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 7.5]
    mod_rp = models["rp"]
    disp_rp = mod_rp["disp_params"]

    t2 = time.time()
    grid_rows = []
    for j, sid in enumerate(inj_sids):
        pa_inj = float((47.0 * j + 29.5) % 360.0)
        pa_test = float((pa_inj - 2.5) % 360.0)
        ws_c_sh = xd.build_star_workspace(fit_by_band["rp"][sid], mod_rp, mode="shape")
        ws_c_an = xd.build_star_workspace(fit_by_band["rp"][sid], mod_rp, mode="anchored")
        for rho in grid_rhos:
            c_sh = xd.score_workspace_path(ws_c_sh, rho, pa_test)
            c_an = xd.score_workspace_path(ws_c_an, rho, pa_test)
            for dG in grid_dgs:
                props = xd.coeval_companion_props(dG, libs, host_bprp=hold_meta.loc[sid, "bp_rp"])
                for sign in (+1, -1):
                    inj_raw = xd.inject_companion_raw(
                        raw_by_band["rp"][sid], fit_by_band["rp"][sid], disp_rp, libs,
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
                            sid=sid, gmag=float(hold_meta.loc[sid, "phot_g_mean_mag"]),
                            col=float(hold_meta.loc[sid, "bp_rp"]), rho=rho, dG=dG,
                            dRP=props["dRP"], dBP=props["dBP"], sign=sign,
                            clean_sh_ze=c_sh["z_emp"], clean_an_ze=c_an["z_emp"],
                            sh_ze=r_sh["z_emp"], sh_e0=r_sh["z_early_emp"], sh_e1=r_sh["z_late_emp"],
                            an_ze=r_an["z_emp"], an_e0=r_an["z_early_emp"], an_e1=r_an["z_late_emp"],
                        )
                    )
        if (j + 1) % 6 == 0:
            print(f"  Holdout injection grid: {j+1}/18 stars ({len(grid_rows)} trials, {time.time()-t2:.1f}s)", flush=True)

    df_grid = pd.DataFrame(grid_rows)
    df_grid.to_csv(OUT_DIR / "holdout_inject_grid.csv.gz", index=False, float_format="%.6g", compression={"method": "gzip", "mtime": 0})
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
        )
        .reset_index()
    )
    grid_agg.to_csv(OUT_DIR / "holdout_inject_summary.csv", index=False, float_format="%.5g")

    # Key out-of-sample attenuation stress tests on holdout stars (including orbital tracks!)
    stress_cases = [
        ("base", dict(astrom_pull="none", template_source="btsettl", age_gyr=5.0, contrast_variant="nom", ac_sigma=200.0, photpipe_mask_sigma=None, orbit=False)),
        ("astrom_pull_resolved", dict(astrom_pull="resolved", template_source="btsettl", age_gyr=5.0, contrast_variant="nom", ac_sigma=200.0, photpipe_mask_sigma=None, orbit=False)),
        ("template_pyhammer", dict(astrom_pull="none", template_source="pyhammer", age_gyr=5.0, contrast_variant="nom", ac_sigma=200.0, photpipe_mask_sigma=None, orbit=False)),
        ("faint_8gyr_adv", dict(astrom_pull="none", template_source="btsettl", age_gyr=8.0, contrast_variant="adv_faint", ac_sigma=200.0, photpipe_mask_sigma=None, orbit=False)),
        ("photpipe_mask_4sig", dict(astrom_pull="none", template_source="btsettl", age_gyr=5.0, contrast_variant="nom", ac_sigma=200.0, photpipe_mask_sigma=4.0, orbit=False)),
        ("orbital_arc_45deg", dict(astrom_pull="resolved", template_source="btsettl", age_gyr=5.0, contrast_variant="nom", ac_sigma=200.0, photpipe_mask_sigma=None, orbit=True)),
    ]
    stress_rows = []
    for case_name, kw in stress_cases:
        for j, sid in enumerate(inj_sids):
            pa_inj = float((59.0 * j + 13.0) % 360.0)
            pa_test = float((pa_inj - 2.5) % 360.0)
            t_raw = np.array([x["t"] for x in raw_by_band["rp"][sid]])
            for rho in [80.0, 200.0, 300.0, 400.0, 500.0]:
                r_inj, p_inj = synthetic_orbit_track(t_raw, rho, pa_inj) if kw["orbit"] else (rho, pa_inj)
                for dG in [3.0, 4.5, 6.0]:
                    inj_raw = xd.inject_companion_raw(
                        raw_by_band["rp"][sid], fit_by_band["rp"][sid], disp_rp, libs,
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
                    r_ev, p_ev = synthetic_orbit_track(ws_sh["t"], rho, pa_test) if kw["orbit"] else (rho, pa_test)
                    r_sh = xd.score_workspace_path(ws_sh, r_ev, p_ev)
                    r_an = xd.score_workspace_path(ws_an, r_ev, p_ev)
                    stress_rows.append(
                        dict(
                            case=case_name, sid=sid, rho=rho, dG=dG,
                            sh_ze=r_sh["z_emp"],
                            sh_hit_1d=(r_sh["z_emp"] >= 3.5) and (r_sh["z_early_emp"] >= 1.0) and (r_sh["z_late_emp"] >= 1.0),
                            an_ze=r_an["z_emp"],
                            an_hit_1d=(r_an["z_emp"] >= 3.5) and (r_an["z_early_emp"] >= 1.0) and (r_an["z_late_emp"] >= 1.0),
                        )
                    )
    df_stress = pd.DataFrame(stress_rows)
    stress_agg = df_stress.groupby(["case", "rho", "dG"]).agg(
        n=("sh_ze", "size"), sh_ze_med=("sh_ze", "median"), sh_hit_1d=("sh_hit_1d", "mean"),
        an_ze_med=("an_ze", "median"), an_hit_1d=("an_hit_1d", "mean"),
    ).reset_index()
    stress_agg.to_csv(OUT_DIR / "holdout_attenuation_stress.csv", index=False, float_format="%.5g")

    # Explicit holdout calibration criteria check (predefined, no forcing)
    rp_sh_null = hold_null_summary["rp_shape"]
    rp_an_null = hold_null_summary["rp_anchored"]
    criteria = dict(
        rp_coverage_ge_90pct=bool(rp_sh_null["coverage_frac"] >= 0.90),
        rp_shape_2d_pos_fpr_le_5pct=bool(rp_sh_null["map_2d"]["cons_counts_emp"]["4.5"]["pos"] <= 0.05 * rp_sh_null["n_stars"]),
        rp_shape_2d_neg_fpr_le_5pct=bool(rp_sh_null["map_2d"]["cons_counts_emp"]["4.5"]["neg"] <= 0.05 * rp_sh_null["n_stars"]),
        rp_anchored_2d_pos_fpr_le_5pct=bool(rp_an_null["map_2d"]["cons_counts_emp"]["4.5"]["pos"] <= 0.05 * rp_an_null["n_stars"]),
        rp_anchored_2d_neg_fpr_le_5pct=bool(rp_an_null["map_2d"]["cons_counts_emp"]["4.5"]["neg"] <= 0.05 * rp_an_null["n_stars"]),
        rp_shape_1d_pos_fpr_le_1pct=bool(rp_sh_null["directional_1d"]["pass_3p5_emp"]["pos_frac"] <= 0.01),
        rp_shape_1d_neg_fpr_le_1pct=bool(rp_sh_null["directional_1d"]["pass_3p5_emp"]["neg_frac"] <= 0.01),
        rp_shape_orbits_fpr_le_2pct=bool(max(rp_sh_null["orbits_unaltered"]["pass_3p5_pos"], rp_sh_null["orbits_unaltered"]["pass_3p5_neg"]) <= 0.02 * rp_sh_null["orbits_unaltered"]["n_tracks"]),
    )

    max_rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024.0 * 1024.0)
    hold_summary = dict(
        verified_lock_hashes=locked_hashes,
        holdout_learn_n_stars=len(hold_meta),
        holdout_null=hold_null_summary,
        calibration_criteria=criteria,
        all_negative_control_criteria_passed=bool(all(criteria.values())),
        runtime_s=round(time.time() - t_start, 2),
        max_rss_mb=round(max_rss_mb, 1),
    )
    (OUT_DIR / "holdout_learn_summary.json").write_text(json.dumps(hold_summary, indent=2) + "\n")
    print("\n=== HOLDOUT CALIBRATION CRITERIA ===", flush=True)
    print(json.dumps(criteria, indent=2), flush=True)
    print(f"Max RSS: {max_rss_mb:.1f} MB | Runtime: {time.time()-t_start:.1f}s", flush=True)


if __name__ == "__main__":
    main()
