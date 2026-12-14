#!/usr/bin/env python3
"""Step 3: Calibrate spbin on independent field M2-M3 stars, Gaia NSS binaries, and spxl2 controls.

Evaluates:
  1. Calibration split (N=50 matched field M2-M3 singles) across profile-q grid & mode ablations
  2. Independent held-out test split (N=50 matched field M2-M3 singles)
  3. Independently confirmed Gaia DR3 non_single_star > 0 M2-M3 binaries (N=35)
  4. Local spxl2 coadded-SPHEREx + XP controls (N=14) with & without SPHEREx attached

Strictly excludes target EPIC 211904757 (660995883467817472).
Preserves ALL domain/convergence failures explicitly.
"""

from __future__ import annotations

import json
import resource
import time
from pathlib import Path

import numpy as np
import pandas as pd

from spbin_loader import load_spbin, sha256_file

OUT = Path(__file__).resolve().parent
DATA_DIR = OUT / "data"
RES_DIR = OUT / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)

TARGET_SID = 660995883467817472
Q_PROFILE_GRID = [0.20, 0.25, 0.28, 0.30, 0.31, 0.35, 0.40, 0.45, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00]


def mann19_mass_from_mk(mk: np.ndarray, feh: np.ndarray | None = None) -> np.ndarray:
    """Mann et al. (2019) Table 6 empirical M_Ks -> Mass (Msun), with optional [Fe/H]."""
    # Coefficients for n=5, zp=7.5 (Mann+19 Table 6, matching sed211)
    a = np.array([-0.642, -0.208, -8.43e-4, 7.87e-3, 1.42e-4, -2.13e-4])
    x = np.asarray(mk, float) - 7.5
    logm = sum(a[k] * (x**k) for k in range(len(a)))
    if feh is not None:
        f = np.where(np.isfinite(feh), np.clip(feh, -0.6, 0.4), 0.0)
        logm = logm + (-0.0035 * f)  # tiny Mann+19 metallicity coefficient (-0.0035 dex/dex)
    return 10.0**logm


def classify_component_domain(model, mass: float, age_gyr: float, feh: float) -> str:
    """Return BOX0_VALIDATED, BOX1_SPARSE_UNVALIDATED, or UNSUPPORTED for a component."""
    b0 = np.asarray(model.summary["prediction_domain_boxes"][0], float)
    b1 = np.asarray(model.summary["prediction_domain_boxes"][1], float)
    labs, _ = model._track([mass], age_gyr=age_gyr, feh=feh)
    lab = labs[0]
    if not np.all(np.isfinite(lab)):
        return "BELOW_PARSEC_MMIN"
    if np.all((lab >= b0[:, 0]) & (lab <= b0[:, 1])):
        return "BOX0_VALIDATED"
    if np.all((lab >= b1[:, 0]) & (lab <= b1[:, 1])):
        return "BOX1_SPARSE_UNVALIDATED"
    return "DOMAIN_GAP_UNSUPPORTED"


def make_sed(mods, arrs, idx: int, include_spx: str = "none"):
    """Build spbin.SED from field_seds.npz row idx."""
    SED = mods["data"].SED
    fl = arrs["flux"][idx].copy()
    er = arrs["error"][idx].copy()
    mk = arrs["mask"][idx].copy()
    spx_act = arrs["spx_active_mask"]
    if include_spx == "none":
        mk[66:] = False
    elif include_spx == "d1d4_active":
        # Exact wavelength-aligned D1-D4 (channels 0..67 of SPHEREx) intersected with spxl2 active mask
        keep = np.zeros(102, dtype=bool)
        keep[:68] = spx_act[:68]
        mk[66:] &= keep
    elif include_spx == "all_active81":
        mk[66:] &= spx_act
    elif include_spx == "all_102":
        pass
    else:
        raise ValueError(include_spx)

    meta = {"phot_g_mean_mag": float(arrs["phot_g_mean_mag"][idx])}
    return SED(
        flux=fl, error=er, mask=mk,
        parallax_mas=float(arrs["parallax_mas"][idx]),
        parallax_error_mas=float(arrs["parallax_error_mas"][idx]),
        source_id=str(int(arrs["source_id"][idx])),
        metadata=meta,
    )


def fit_star_full_profile(mods, model, sed, q_grid, *, age_gyr=5.0, feh=None, use_wise=False, extinction=0.0):
    """Fit single, free-q binary, and fixed-q profile; preserve every failure."""
    fit_fn = mods["fit"].fit
    out = {"source_id": int(sed.source_id), "n_fit": int(sed.fit_mask(use_wise=use_wise).sum())}
    try:
        rs = fit_fn(sed, kind="single", model=model, age_gyr=age_gyr, feh=feh,
                    use_wise=use_wise, extinction=extinction)
        out.update({
            "single_ok": True,
            "single_obj": rs["objective"],
            "single_chi2": rs["chi2"],
            "single_m1": rs["m1"],
            "single_feh": rs["feh"],
            "single_age": rs["age_gyr"],
            "single_conv": rs["converged"],
            "single_at_bounds": "|".join(rs["at_bounds"]),
            "single_prim_dom": classify_component_domain(model, rs["m1"], rs["age_gyr"], rs["feh"]),
            "single_flux": rs["flux"],
            "single_mask": rs["mask"],
        })
    except Exception as exc:
        out.update({"single_ok": False, "single_err": str(exc)})
        return out, []

    try:
        rb = fit_fn(sed, kind="binary", model=model, age_gyr=age_gyr, feh=feh, q=None,
                    use_wise=use_wise, extinction=extinction)
        out.update({
            "free_ok": True,
            "free_obj": rb["objective"],
            "free_chi2": rb["chi2"],
            "free_delta": rs["objective"] - rb["objective"],
            "free_m1": rb["m1"],
            "free_m2": rb["m2"],
            "free_q": rb["q"],
            "free_feh": rb["feh"],
            "free_conv": rb["converged"],
            "free_at_bounds": "|".join(rb["at_bounds"]),
            "free_sec_dom": classify_component_domain(model, rb["m2"], rb["age_gyr"], rb["feh"]),
        })
    except Exception as exc:
        out.update({"free_ok": False, "free_err": str(exc), "free_delta": np.nan})

    prof_rows = []
    for q in q_grid:
        try:
            rq = fit_fn(sed, kind="binary", model=model, age_gyr=age_gyr, feh=feh, q=q,
                        use_wise=use_wise, extinction=extinction)
            sec_dom = classify_component_domain(model, rq["m2"], rq["age_gyr"], rq["feh"])
            prof_rows.append({
                "source_id": int(sed.source_id),
                "q": float(q),
                "ok": True,
                "obj": rq["objective"],
                "chi2": rq["chi2"],
                "delta_prof": rs["objective"] - rq["objective"],
                "m1": rq["m1"],
                "m2": rq["m2"],
                "feh": rq["feh"],
                "converged": rq["converged"],
                "at_bounds": "|".join(rq["at_bounds"]),
                "sec_domain": sec_dom,
                "err": "",
            })
        except Exception as exc:
            prof_rows.append({
                "source_id": int(sed.source_id),
                "q": float(q),
                "ok": False,
                "obj": np.nan,
                "chi2": np.nan,
                "delta_prof": np.nan,
                "m1": np.nan,
                "m2": np.nan,
                "feh": np.nan,
                "converged": False,
                "at_bounds": "",
                "sec_domain": "NO_SUPPORT",
                "err": str(exc),
            })
    return out, prof_rows


def main():
    t0 = time.perf_counter()
    mods = load_spbin()
    model = mods["model"].StellarModel()

    arrs = np.load(DATA_DIR / "field_seds.npz", allow_pickle=False)
    sids = arrs["source_id"]
    assert TARGET_SID not in set(sids.tolist()), "Target leaked into field_seds.npz!"
    splits = arrs["split"]
    pools = arrs["pool"]

    # Indices of valid XP stars per split
    xp_ok = arrs["mask"][:, :61].sum(axis=1) >= 55
    phot_ok = arrs["mask"][:, 61:64].all(axis=1)
    good = xp_ok & phot_ok

    summary_rows = []
    profile_rows = []
    residual_stack_cal = []
    residual_stack_test = []

    # 1. Calibration + Held-out test singles + NSS binaries (default: age=5, feh=None, use_wise=False, E=0)
    run_splits = ["calibration", "heldout_test", "nss_binary_test"]
    for sp_name in run_splits:
        idxs = np.where(good & (splits == sp_name))[0]
        print(f"\n=== Fitting split '{sp_name}' (N={len(idxs)}) ===", flush=True)
        q_grid = Q_PROFILE_GRID if sp_name != "nss_binary_test" else [0.31, 0.40, 0.50, 0.60, 0.80, 1.00]
        for k, idx in enumerate(idxs):
            sed = make_sed(mods, arrs, int(idx), include_spx="none")
            res, profs = fit_star_full_profile(mods, model, sed, q_grid, age_gyr=5.0, feh=None,
                                               use_wise=False, extinction=0.0)
            res["split"] = str(splits[idx])
            res["pool"] = str(pools[idx])
            res["G_mag"] = float(arrs["phot_g_mean_mag"][idx])
            res["bp_rp"] = float(arrs["bp_rp"][idx])
            res["M_Ks"] = float(arrs["M_Ks"][idx])
            res["teff_lamost"] = float(arrs["teff_lamost"][idx])
            res["mh_lamost"] = float(arrs["mh_lamost"][idx])
            res["M_mann19"] = float(mann19_mass_from_mk(arrs["M_Ks"][idx], arrs["mh_lamost"][idx]))

            if res.get("single_ok"):
                sflux = res.pop("single_flux")
                smask = res.pop("single_mask")
                rel_res = np.full(66, np.nan)
                valid66 = smask[:66] & (sflux[:66] > 0)
                rel_res[valid66] = (sed.flux[:66][valid66] - sflux[:66][valid66]) / sflux[:66][valid66]
                if sp_name == "calibration":
                    residual_stack_cal.append(rel_res)
                elif sp_name == "heldout_test":
                    residual_stack_test.append(rel_res)
            summary_rows.append(res)
            for pr in profs:
                pr["split"] = str(splits[idx])
                pr["pool"] = str(pools[idx])
                profile_rows.append(pr)

            if (k + 1) % 10 == 0 or (k + 1) == len(idxs):
                print(f"  {sp_name}: {k+1}/{len(idxs)} ({time.perf_counter()-t0:.1f}s)", flush=True)

    df_sum = pd.DataFrame(summary_rows)
    df_prof = pd.DataFrame(profile_rows)
    df_sum.to_csv(RES_DIR / "field_single_free_fits.csv", index=False)
    df_prof.to_csv(RES_DIR / "field_profile_q_fits.csv", index=False)

    # 2. Mode ablations on Calibration singles (first 25 stratified across mp/solar)
    print("\n=== Running mode ablations on calibration subset (N=24) ===", flush=True)
    cal_idxs = np.where(good & (splits == "calibration"))[0]
    cal_mp = [i for i in cal_idxs if pools[i] == "matched_single_mp"][:12]
    cal_sol = [i for i in cal_idxs if pools[i] == "matched_single_solar"][:12]
    abl_idxs = cal_mp + cal_sol
    abl_rows = []
    abl_modes = [
        ("default_xp_jhks", dict(age_gyr=5.0, feh=None, use_wise=False, extinction=0.0)),
        ("with_wise_w1w2", dict(age_gyr=5.0, feh=None, use_wise=True, extinction=0.0)),
        ("fixed_ext_0015", dict(age_gyr=5.0, feh=None, use_wise=False, extinction=0.015)),
        ("free_age_and_feh", dict(age_gyr=None, feh=None, use_wise=False, extinction=0.0)),
        ("fixed_feh_lamost", dict(age_gyr=5.0, feh="lamost", use_wise=False, extinction=0.0)),
        ("age_1gyr", dict(age_gyr=1.0, feh=None, use_wise=False, extinction=0.0)),
        ("age_8gyr", dict(age_gyr=8.0, feh=None, use_wise=False, extinction=0.0)),
    ]
    for mode_name, cfg in abl_modes:
        for idx in abl_idxs:
            sed = make_sed(mods, arrs, int(idx), include_spx="none")
            kw = dict(cfg)
            if kw["feh"] == "lamost":
                mh_v = float(arrs["mh_lamost"][idx])
                kw["feh"] = float(np.clip(mh_v, -0.95, 0.45)) if np.isfinite(mh_v) else 0.0
            res, profs = fit_star_full_profile(mods, model, sed, [0.31, 0.40, 0.50, 0.70, 1.00], **kw)
            res.pop("single_flux", None)
            res.pop("single_mask", None)
            row = {
                "mode": mode_name,
                "source_id": int(arrs["source_id"][idx]),
                "pool": str(pools[idx]),
                "M_Ks": float(arrs["M_Ks"][idx]),
                "mh_lamost": float(arrs["mh_lamost"][idx]),
                "single_ok": res.get("single_ok", False),
                "single_chi2": res.get("single_chi2", np.nan),
                "n_fit": res.get("n_fit", 0),
                "single_m1": res.get("single_m1", np.nan),
                "single_feh": res.get("single_feh", np.nan),
                "free_delta": res.get("free_delta", np.nan),
                "free_q": res.get("free_q", np.nan),
            }
            for pr in profs:
                row[f"dprof_q{int(round(pr['q']*100)):03d}"] = pr["delta_prof"]
            abl_rows.append(row)
        print(f"  ablation {mode_name} done ({time.perf_counter()-t0:.1f}s)", flush=True)
    pd.DataFrame(abl_rows).to_csv(RES_DIR / "calibration_mode_ablations.csv", index=False)

    # 3. Local spxl2 coadded-SPHEREx + XP control benchmark
    print("\n=== Running spxl2 coadded-SPHEREx + XP control benchmark ===", flush=True)
    spx_idxs = np.where(good & (splits == "spxl2_control"))[0]
    spx_rows = []
    spx_resid_rows = []
    for idx in spx_idxs:
        sid = int(arrs["source_id"][idx])
        for spx_mode, use_wise in [
            ("none", False),
            ("d1d4_active", False),
            ("all_active81", False),
            ("all_active81", True),
        ]:
            sed = make_sed(mods, arrs, int(idx), include_spx=spx_mode)
            res, profs = fit_star_full_profile(mods, model, sed, [0.31, 0.40, 0.50, 0.70, 1.00],
                                               age_gyr=5.0, feh=None, use_wise=use_wise, extinction=0.0)
            sflux = res.pop("single_flux", None)
            smask = res.pop("single_mask", None)
            spx_med_bias = np.nan
            spx_mad_frac = np.nan
            if sflux is not None and spx_mode != "none":
                s_ok = smask[66:] & (sflux[66:] > 0)
                if s_ok.any():
                    rr = (sed.flux[66:][s_ok] - sflux[66:][s_ok]) / sflux[66:][s_ok]
                    spx_med_bias = float(np.median(rr))
                    spx_mad_frac = float(1.4826 * np.median(np.abs(rr - np.median(rr))))
                    if spx_mode == "all_active81" and not use_wise:
                        spx_resid_rows.append({
                            "source_id": sid, "pool": str(pools[idx]),
                            "n_spx": int(s_ok.sum()),
                            "spx_med_bias_pct": 100.0 * spx_med_bias,
                            "spx_mad_pct": 100.0 * spx_mad_frac,
                        })
            row = {
                "source_id": sid,
                "pool": str(pools[idx]),
                "spx_mode": spx_mode,
                "use_wise": use_wise,
                "n_fit": res.get("n_fit", 0),
                "single_ok": res.get("single_ok", False),
                "single_chi2": res.get("single_chi2", np.nan),
                "chi2_per_n": res.get("single_chi2", np.nan) / max(res.get("n_fit", 1), 1),
                "single_m1": res.get("single_m1", np.nan),
                "single_feh": res.get("single_feh", np.nan),
                "free_delta": res.get("free_delta", np.nan),
                "free_q": res.get("free_q", np.nan),
                "spx_med_bias_pct": 100.0 * spx_med_bias if np.isfinite(spx_med_bias) else np.nan,
                "spx_mad_pct": 100.0 * spx_mad_frac if np.isfinite(spx_mad_frac) else np.nan,
            }
            for pr in profs:
                row[f"dprof_q{int(round(pr['q']*100)):03d}"] = pr["delta_prof"]
            spx_rows.append(row)
    pd.DataFrame(spx_rows).to_csv(RES_DIR / "spxl2_control_spbin_benchmark.csv", index=False)

    # Save per-channel residual curves for calibration & held-out singles
    res_cal = np.array(residual_stack_cal)
    res_test = np.array(residual_stack_test)
    np.savez_compressed(
        RES_DIR / "field_single_residuals.npz",
        wavelength_um_66=arrs["wavelength_um"][:66],
        res_cal=res_cal,
        res_test=res_test,
    )

    # Print comprehensive calibration summary
    summary = {}
    for sp_name in ["calibration", "heldout_test", "nss_binary_test"]:
        sub = df_sum[df_sum["split"] == sp_name]
        ok = sub[sub["single_ok"] == True]
        chi2_n = ok["single_chi2"] / ok["n_fit"]
        dm = ok["single_m1"] - ok["M_mann19"]
        dfeh = ok["single_feh"] - ok["mh_lamost"]
        dd = ok["free_delta"].dropna()
        summary[sp_name] = {
            "N_total": int(len(sub)),
            "N_single_ok": int(len(ok)),
            "chi2_per_n_med": float(np.median(chi2_n)),
            "chi2_per_n_p90": float(np.percentile(chi2_n, 90)),
            "m1_minus_mann19_med": float(np.nanmedian(dm)),
            "m1_minus_mann19_mad": float(1.4826 * np.nanmedian(np.abs(dm - np.nanmedian(dm)))),
            "feh_spbin_minus_lamost_med": float(np.nanmedian(dfeh)),
            "feh_spbin_minus_lamost_mad": float(1.4826 * np.nanmedian(np.abs(dfeh - np.nanmedian(dfeh)))),
            "free_delta_med": float(np.median(dd)),
            "free_delta_p90": float(np.percentile(dd, 90)),
            "free_delta_p95": float(np.percentile(dd, 95)),
            "frac_free_delta_gt_2": float(np.mean(dd > 2.0)),
            "frac_free_delta_gt_4": float(np.mean(dd > 4.0)),
            "frac_free_delta_gt_10": float(np.mean(dd > 10.0)),
        }

    # Bright vs target-like faint check on calibration+test singles
    all_sing = df_sum[df_sum["split"].isin(["calibration", "heldout_test"]) & (df_sum["single_ok"] == True)]
    for label, cond in [("bright_G_lt_14", all_sing["G_mag"] < 14.0), ("faint_G_ge_14", all_sing["G_mag"] >= 14.0)]:
        s = all_sing[cond]
        summary[label] = {
            "N": int(len(s)),
            "chi2_per_n_med": float(np.median(s["single_chi2"] / s["n_fit"])),
            "free_delta_med": float(np.median(s["free_delta"].dropna())),
            "free_delta_p90": float(np.percentile(s["free_delta"].dropna(), 90)),
        }

    # Profile-q summary on calibration & held-out singles
    q_stats = []
    for q in Q_PROFILE_GRID:
        row_q = {"q": q}
        for sp_name in ["calibration", "heldout_test"]:
            sub = df_prof[(df_prof["split"] == sp_name) & (np.isclose(df_prof["q"], q))]
            n_tot = len(sub)
            n_ok = int(sub["ok"].sum())
            n_b0 = int((sub["sec_domain"] == "BOX0_VALIDATED").sum())
            n_b1 = int((sub["sec_domain"] == "BOX1_SPARSE_UNVALIDATED").sum())
            dp = sub.loc[sub["ok"] == True, "delta_prof"].values
            row_q[f"{sp_name}_n_ok"] = n_ok
            row_q[f"{sp_name}_n_box0"] = n_b0
            row_q[f"{sp_name}_n_box1"] = n_b1
            row_q[f"{sp_name}_med_dprof"] = float(np.median(dp)) if len(dp) else np.nan
            row_q[f"{sp_name}_p16_dprof"] = float(np.percentile(dp, 16)) if len(dp) else np.nan
            row_q[f"{sp_name}_p84_dprof"] = float(np.percentile(dp, 84)) if len(dp) else np.nan
            row_q[f"{sp_name}_raw_E_LR"] = float(np.mean(np.exp(0.5 * np.clip(dp, -50, 50)))) if len(dp) else np.nan
        q_stats.append(row_q)
    pd.DataFrame(q_stats).to_csv(RES_DIR / "field_singles_profile_summary.csv", index=False)
    summary["peak_rss_mb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024), 1)
    summary["elapsed_s"] = round(time.perf_counter() - t0, 1)

    with open(RES_DIR / "step3_field_calibration_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print("\n=== Step 3 Field Calibration Summary ===")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
