#!/usr/bin/env python3
"""Step 4: Real empirical co-added binary injections, synthetic companion injections,
out-of-sample calibration, and cryptographic pre-unblinding freeze.

Strictly excludes EPIC 211904757 (660995883467817472).
All calibration fits use ONLY the 'calibration' split; all power, ROC, and LR
calibration metrics are evaluated strictly out-of-sample on 'heldout_test'.
Writes FROZEN_PROTOCOL.json and FROZEN_PROTOCOL.sha256 before target unblinding.
"""

from __future__ import annotations

import hashlib
import json
import resource
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde

from spbin_loader import load_spbin, sha256_file
from importlib import import_module

OUT = Path(__file__).resolve().parent
ROOT = OUT.parent
DATA_DIR = OUT / "data"
RES_DIR = OUT / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)

TARGET_SID = 660995883467817472
Q_COADD_GRID = [0.28, 0.31, 0.35, 0.40, 0.45, 0.50, 0.60, 0.70, 0.85, 1.00]
Q_SYNTH_GRID = [0.20, 0.25, 0.28, 0.31, 0.35, 0.40, 0.45, 0.50, 0.60, 0.80]


def mann19_mass_from_mk(mk: np.ndarray, feh: np.ndarray | None = None) -> np.ndarray:
    a = np.array([-0.642, -0.208, -8.43e-4, 7.87e-3, 1.42e-4, -2.13e-4])
    x = np.asarray(mk, float) - 7.5
    logm = sum(a[k] * (x**k) for k in range(len(a)))
    if feh is not None:
        f = np.where(np.isfinite(feh), np.clip(feh, -0.6, 0.4), 0.0)
        logm = logm + (-0.0035 * f)
    return 10.0**logm


def classify_component_domain(model, mass: float, age_gyr: float, feh: float) -> str:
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


def build_coadd_sed(mods, arrs, idx1: int, idx2: int, target_ks_app: float,
                    med_frac_err_66: np.ndarray, rng: np.random.Generator):
    """Physically flux-sum two real stars at a common distance yielding apparent Ks = target_ks_app.

    Preserves the exact physical parallax <-> absolute flux relation with zero arbitrary luminosity shift.
    Adds realistic G~14.6 photon noise floor if native donor errors are smaller than target-like errors.
    """
    SED = mods["data"].SED
    plx1 = float(arrs["parallax_mas"][idx1])
    plx2 = float(arrs["parallax_mas"][idx2])
    # Convert observed fluxes to absolute 10 pc fluxes
    s1 = (100.0 / plx1) ** 2
    s2 = (100.0 / plx2) ** 2
    f1_10 = arrs["flux"][idx1, :66] * s1
    e1_10 = arrs["error"][idx1, :66] * s1
    f2_10 = arrs["flux"][idx2, :66] * s2
    e2_10 = arrs["error"][idx2, :66] * s2
    m_ok = arrs["mask"][idx1, :66] & arrs["mask"][idx2, :66]

    f_tot_10 = f1_10 + f2_10
    e_tot_10 = np.sqrt(e1_10**2 + e2_10**2)

    # Combined M_Ks from the two real stars
    mk1 = float(arrs["M_Ks"][idx1])
    mk2 = float(arrs["M_Ks"][idx2])
    mk_tot = -2.5 * np.log10(10.0 ** (-0.4 * mk1) + 10.0 ** (-0.4 * mk2))

    # Place pair at exact distance giving apparent Ks = target_ks_app (~11.25, matching G~14.6 M2-M3 S/N)
    d_obs_pc = 10.0 * 10.0 ** (0.2 * (target_ks_app - mk_tot))
    plx_obs = 1000.0 / d_obs_pc
    scale_obs = (plx_obs / 100.0) ** 2

    f_obs = f_tot_10 * scale_obs
    e_prop = e_tot_10 * scale_obs

    # Target-like fractional noise floor (from non-target G>=14.3 field M2-M3 singles)
    e_floor = np.abs(f_obs) * med_frac_err_66
    extra_var = np.maximum(0.0, e_floor**2 - e_prop**2)
    f_noisy = f_obs + rng.normal(0.0, np.sqrt(extra_var))
    e_final = np.sqrt(e_prop**2 + extra_var)

    fl168 = np.full(168, np.nan)
    er168 = np.full(168, np.nan)
    mk168 = np.zeros(168, dtype=bool)
    fl168[:66] = f_noisy
    er168[:66] = e_final
    mk168[:66] = m_ok & np.isfinite(f_noisy) & np.isfinite(e_final) & (e_final > 0)

    sed = SED(
        flux=fl168, error=er168, mask=mk168,
        parallax_mas=float(plx_obs),
        parallax_error_mas=0.031,
        source_id=f"coadd_{int(arrs['source_id'][idx1])}_{int(arrs['source_id'][idx2])}",
        metadata={"phot_g_mean_mag": 14.6, "mk_tot": float(mk_tot)},
    )
    return sed, mk_tot, plx_obs


def build_ucd_companion_flux_ratio(wave_um_66: np.ndarray, m2_msun: float) -> np.ndarray:
    """Build empirically calibrated 5 Gyr F2/F1 flux-ratio curve on 66 channels from ultra211 + blackbody/BT-Settl."""
    ucd = pd.read_csv(ROOT / "ultra211/results/ucd_contrasts_mass_age.csv")
    sub = ucd[(ucd["age_gyr"] == 5.0)].sort_values("mass_msun")
    # Interpolate calibrated delta-mags at m2_msun
    def interp_col(col):
        return float(np.interp(m2_msun, sub["mass_msun"].values, sub[col].values))

    teff2 = interp_col("Teff2_K")
    dG = interp_col("dG_nom")
    dRP = interp_col("dRP_nom")
    dJ = interp_col("dJ_nom")
    dH = interp_col("dH_nom")
    dKs = interp_col("dKs_nom")
    dW1 = interp_col("dW1_nom")
    dW2 = interp_col("dW2_nom")

    # Broadband flux ratios F2/F1 at J, H, Ks, W1, W2
    ratios = np.zeros(66, dtype=float)
    ratios[61] = 10.0 ** (-0.4 * dJ)
    ratios[62] = 10.0 ** (-0.4 * dH)
    ratios[63] = 10.0 ** (-0.4 * dKs)
    ratios[64] = 10.0 ** (-0.4 * dW1)
    ratios[65] = 10.0 ** (-0.4 * dW2)

    # Smooth optical XP flux ratio anchored to calibrated dG (0.62 um), dRP (0.77 um), dJ (1.235 um)
    # Using Planck ratio slope B_lam(Teff2)/B_lam(3480 K) normalized to match dRP at 0.77 um and dG at 0.62 um
    h = 6.62607015e-34
    c = 2.99792458e8
    kB = 1.380649e-23
    def planck(w_um, T):
        w = w_um * 1e-6
        x = np.clip(h * c / (w * kB * T), 1e-3, 500.0)
        return 1.0 / (w**5 * (np.exp(x) - 1.0))

    w_xp = wave_um_66[:61]
    bb_ratio = planck(w_xp, teff2) / planck(w_xp, 3480.0)
    # Normalize to exact calibrated dRP at 0.772 um (index 38)
    r_rp = 10.0 ** (-0.4 * dRP)
    bb_at_rp = planck(0.772, teff2) / planck(0.772, 3480.0)
    ratios[:61] = r_rp * (bb_ratio / bb_at_rp)
    return ratios


def roc_auc_and_tpr(null_scores: np.ndarray, alt_scores: np.ndarray):
    """Compute ROC AUC and TPR at FPR=5% and FPR=10% (higher score = more binary-like)."""
    null_scores = null_scores[np.isfinite(null_scores)]
    alt_scores = alt_scores[np.isfinite(alt_scores)]
    if len(null_scores) < 5 or len(alt_scores) < 5:
        return np.nan, np.nan, np.nan, np.nan, np.nan
    # Exact Mann-Whitney U AUC
    diff = alt_scores[:, None] - null_scores[None, :]
    auc = float(np.mean(diff > 0) + 0.5 * np.mean(diff == 0))
    thr05 = float(np.percentile(null_scores, 95))
    thr10 = float(np.percentile(null_scores, 90))
    tpr05 = float(np.mean(alt_scores > thr05))
    tpr10 = float(np.mean(alt_scores > thr10))
    med_null = float(np.median(null_scores))
    frac_alt_le_med_null = float(np.mean(alt_scores <= med_null))
    return auc, tpr05, tpr10, thr05, frac_alt_le_med_null


def kde_lr_evaluator(cal_null: np.ndarray, cal_alt: np.ndarray):
    """Build regularized 1D KDE LR(x) = p(x|alt)/p(x|null) strictly from calibration split.

    Uses robust MAD scale (immune to domain-gap wall spikes at -500/+1000) with 1.35x
    Silverman factor and finite-sample Laplace floor to prevent tail extrapolation.
    """
    cn = cal_null[np.isfinite(cal_null)]
    ca = cal_alt[np.isfinite(cal_alt)]
    if len(cn) < 8 or len(ca) < 8:
        return None
    # Clip extreme wall spikes only for robust KDE density support (raw values preserved in CSVs)
    cn_c = np.clip(cn, -60.0, 60.0)
    ca_c = np.clip(ca, -60.0, 60.0)
    mad_n = float(1.4826 * np.median(np.abs(cn_c - np.median(cn_c))))
    mad_a = float(1.4826 * np.median(np.abs(ca_c - np.median(ca_c))))
    std_n = float(np.std(cn_c, ddof=1))
    std_a = float(np.std(ca_c, ddof=1))
    sig_n = min(mad_n, std_n) if mad_n > 0.2 else std_n
    sig_a = min(mad_a, std_a) if mad_a > 0.2 else std_a
    bw_n = max(sig_n * (len(cn_c) ** (-0.2)) * 1.35, 1.0)
    bw_a = max(sig_a * (len(ca_c) ** (-0.2)) * 1.35, 1.0)
    floor_lr = 1.0 / (len(ca_c) + 2.0)
    ceil_lr = float(len(cn_c) + 2.0)

    def eval_lr(x):
        xv = np.clip(np.atleast_1d(np.asarray(x, float)), -60.0, 60.0)
        pn = np.mean(np.exp(-0.5 * ((xv[:, None] - cn_c[None, :]) / bw_n) ** 2), axis=1) / (bw_n * np.sqrt(2 * np.pi))
        pa = np.mean(np.exp(-0.5 * ((xv[:, None] - ca_c[None, :]) / bw_a) ** 2), axis=1) / (bw_a * np.sqrt(2 * np.pi))
        span = max(float(np.max(np.r_[cn_c, ca_c]) - np.min(np.r_[cn_c, ca_c])), 4.0)
        eps_n = 0.5 / (len(cn_c) * span)
        eps_a = 0.5 / (len(ca_c) * span)
        lr = (pa + eps_a) / (pn + eps_n)
        lr = np.clip(lr, floor_lr, ceil_lr)
        return lr if np.ndim(x) > 0 else float(lr[0])

    meta = {
        "n_cal_null": int(len(cn_c)),
        "n_cal_alt": int(len(ca_c)),
        "bw_null": round(bw_n, 4),
        "bw_alt": round(bw_a, 4),
        "floor_lr": round(floor_lr, 5),
        "ceil_lr": round(ceil_lr, 2),
        "cal_null_samples": [round(float(v), 5) for v in cn_c],
        "cal_alt_samples": [round(float(v), 5) for v in ca_c],
    }
    return eval_lr, meta


def main():
    t0 = time.perf_counter()
    mods = load_spbin()
    model = mods["model"].StellarModel()
    fit_fn = mods["fit"].fit

    arrs = np.load(DATA_DIR / "field_seds.npz", allow_pickle=False)
    sids = arrs["source_id"]
    assert TARGET_SID not in set(sids.tolist()), "Target leaked into field_seds.npz!"
    splits = arrs["split"]
    pools = arrs["pool"]
    xp_ok = (arrs["mask"][:, :61].sum(axis=1) >= 55) & arrs["mask"][:, 61:64].all(axis=1)

    # Compute empirical masses for all stars
    m_emp = mann19_mass_from_mk(arrs["M_Ks"], arrs["mh_lamost"])
    # Target-like fractional error curve from non-target G >= 14.3 M2-M3 singles
    faint_sing = np.where(xp_ok & np.isin(splits, ["calibration", "heldout_test"]) & (arrs["phot_g_mean_mag"] >= 14.3))[0]
    frac_errs = arrs["error"][faint_sing, :66] / np.maximum(np.abs(arrs["flux"][faint_sing, :66]), 1e-30)
    med_frac_err_66 = np.nanmedian(frac_errs, axis=0)
    med_frac_err_66 = np.where(np.isfinite(med_frac_err_66), med_frac_err_66, 0.02)

    # Partition secondary donors strictly into disjoint cal_donors and test_donors
    sec_idxs = np.where(xp_ok & (splits == "secondary_donor"))[0]
    sec_sorted = sec_idxs[np.argsort(arrs["M_Ks"][sec_idxs])]
    cal_sec = sec_sorted[0::2]
    test_sec = sec_sorted[1::2]

    cal_prim_pool = np.where(xp_ok & (splits == "calibration"))[0]
    test_prim_pool = np.where(xp_ok & (splits == "heldout_test"))[0]
    # For high q (0.6-1.0), primaries themselves can also pair with slightly fainter primaries in the SAME split
    cal_all_donors = np.concatenate([cal_sec, cal_prim_pool[arrs["M_Ks"][cal_prim_pool] >= 6.80]])
    test_all_donors = np.concatenate([test_sec, test_prim_pool[arrs["M_Ks"][test_prim_pool] >= 6.80]])

    # ------------------------------------------------------------------
    # PART 1: Real Empirical Co-Added Binaries (disjoint cal vs test)
    # ------------------------------------------------------------------
    coadd_csv = RES_DIR / "empirical_coadd_injections.csv"
    if coadd_csv.exists():
        df_coadd = pd.read_csv(coadd_csv)
        print(f"=== Part 1: Reusing completed empirical_coadd_injections.csv (N={len(df_coadd)}) ===", flush=True)
    else:
        print("=== Part 1: Real Empirical Co-Added Companion Injections ===", flush=True)
        rng = np.random.default_rng(20261214)
        coadd_rows = []
        for split_label, prim_pool, sec_pool, n_per_q in [
            ("calibration", cal_prim_pool, cal_all_donors, 22),
            ("heldout_test", test_prim_pool, test_all_donors, 22),
        ]:
            ext_prim = np.unique(np.concatenate([prim_pool, sec_pool[arrs["M_Ks"][sec_pool] <= 7.80]]))
            for q_tgt in Q_COADD_GRID:
                cands = []
                for i1 in ext_prim:
                    for i2 in sec_pool:
                        if i1 == i2:
                            continue
                        q_emp = float(m_emp[i2] / m_emp[i1])
                        if abs(q_emp - q_tgt) > 0.045:
                            continue
                        mk_tot = -2.5 * np.log10(10.0 ** (-0.4 * arrs["M_Ks"][i1]) + 10.0 ** (-0.4 * arrs["M_Ks"][i2]))
                        if not (6.15 <= mk_tot <= 7.30):
                            continue
                        mh1, mh2 = arrs["mh_lamost"][i1], arrs["mh_lamost"][i2]
                        if np.isfinite(mh1) and np.isfinite(mh2) and abs(mh1 - mh2) > 0.25:
                            continue
                        cands.append((abs(mk_tot - 6.761) + 5.0 * abs(q_emp - q_tgt), int(i1), int(i2), q_emp, mk_tot))
                cands.sort(key=lambda x: x[0])
                chosen = []
                used_p1 = {}
                for score, i1, i2, q_emp, mk_tot in cands:
                    if used_p1.get(i1, 0) >= 3:
                        continue
                    chosen.append((i1, i2, q_emp, mk_tot))
                    used_p1[i1] = used_p1.get(i1, 0) + 1
                    if len(chosen) >= n_per_q:
                        break
                for k_pair, (i1, i2, q_emp, mk_tot) in enumerate(chosen):
                    sed_pair, mk_actual, plx_obs = build_coadd_sed(mods, arrs, i1, i2, 11.249, med_frac_err_66, rng)
                    row = {
                        "split": split_label, "q_target": float(q_tgt), "q_emp": round(q_emp, 4),
                        "m1_emp": round(float(m_emp[i1]), 4), "m2_emp": round(float(m_emp[i2]), 4),
                        "mk_tot": round(mk_actual, 4), "prim_sid": int(sids[i1]), "sec_sid": int(sids[i2]),
                    }
                    try:
                        rs = fit_fn(sed_pair, kind="single", model=model, age_gyr=5.0, feh=None, use_wise=False, extinction=0.0)
                        row.update({"single_ok": True, "single_obj": rs["objective"], "single_chi2": rs["chi2"],
                                    "single_m1": rs["m1"], "single_feh": rs["feh"]})
                    except Exception as exc:
                        row.update({"single_ok": False, "err": str(exc)})
                        coadd_rows.append(row)
                        continue
                    try:
                        rb = fit_fn(sed_pair, kind="binary", model=model, age_gyr=5.0, feh=None, q=None, use_wise=False, extinction=0.0)
                        row.update({"free_ok": True, "free_delta": rs["objective"] - rb["objective"],
                                    "free_q": rb["q"], "free_m1": rb["m1"], "free_feh": rb["feh"]})
                    except Exception:
                        row.update({"free_ok": False, "free_delta": np.nan})
                    try:
                        rq = fit_fn(sed_pair, kind="binary", model=model, age_gyr=5.0, feh=None, q=q_tgt, use_wise=False, extinction=0.0)
                        row.update({"qfix_ok": True, "delta_prof": rs["objective"] - rq["objective"],
                                    "qfix_m1": rq["m1"], "qfix_m2": rq["m2"], "qfix_feh": rq["feh"],
                                    "sec_domain": classify_component_domain(model, rq["m2"], 5.0, rq["feh"])})
                    except Exception:
                        row.update({"qfix_ok": False, "delta_prof": np.nan, "sec_domain": "NO_SUPPORT"})
                    coadd_rows.append(row)
                print(f"  coadd {split_label:12s} q={q_tgt:.2f}: n_pairs={len(chosen)} ({time.perf_counter()-t0:.1f}s)", flush=True)
        df_coadd = pd.DataFrame(coadd_rows)
        df_coadd.to_csv(coadd_csv, index=False)

    # ------------------------------------------------------------------
    # PART 2: Synthetic Companion Injections onto Real Held-Out Singles
    # ------------------------------------------------------------------
    synth_csv = RES_DIR / "synthetic_companion_injections.csv"
    if synth_csv.exists():
        df_synth = pd.read_csv(synth_csv)
        print(f"\n=== Part 2: Reusing completed synthetic_companion_injections.csv (N={len(df_synth)}) ===", flush=True)
    else:
        print("\n=== Part 2: Synthetic Model & UCD Companion Injections on Held-Out Singles ===", flush=True)
        df_sing_fits = pd.read_csv(RES_DIR / "field_single_free_fits.csv")
        sing_map = df_sing_fits.set_index("source_id").to_dict("index")
        test_mp = [i for i in test_prim_pool if pools[i] == "matched_single_mp"][:10]
        test_sol = [i for i in test_prim_pool if pools[i] == "matched_single_solar"][:10]
        inj_prim_idxs = test_mp + test_sol

        synth_rows = []
        SED = mods["data"].SED
        w66 = arrs["wavelength_um"][:66]

        for q_inj in Q_SYNTH_GRID:
            for idx in inj_prim_idxs:
                sid = int(sids[idx])
                srec = sing_map.get(sid)
                if not srec or not srec.get("single_ok"):
                    continue
                plx = float(arrs["parallax_mas"][idx])
                scale = (plx / 100.0) ** 2
                m1_fit = float(srec["single_m1"])
                feh_fit = float(srec["single_feh"])

                m2_val = m1_fit * q_inj
                pred2 = model.evaluate(m2_val, q=0.0, age_gyr=5.0, feh=feh_fit)
                if pred2 is not None:
                    f2_obs = pred2["flux_10pc"][:66] * scale
                    fl = arrs["flux"][idx].copy()
                    er = arrs["error"][idx].copy()
                    mk = arrs["mask"][idx].copy()
                    mk[66:] = False
                    fl[:66] = fl[:66] + f2_obs
                    sed_inj = SED(fl, er, mk, plx, float(arrs["parallax_error_mas"][idx]),
                                  f"syn_jcaps_{sid}_{q_inj:.2f}", {"phot_g_mean_mag": float(arrs["phot_g_mean_mag"][idx])})
                    try:
                        rs = fit_fn(sed_inj, kind="single", model=model, age_gyr=5.0, feh=None, use_wise=False, extinction=0.0)
                        rb = fit_fn(sed_inj, kind="binary", model=model, age_gyr=5.0, feh=None, q=None, use_wise=False, extinction=0.0)
                        try:
                            rq = fit_fn(sed_inj, kind="binary", model=model, age_gyr=5.0, feh=None, q=q_inj, use_wise=False, extinction=0.0)
                            dp = rs["objective"] - rq["objective"]
                            sdom = classify_component_domain(model, rq["m2"], 5.0, rq["feh"])
                        except Exception:
                            dp = np.nan
                            sdom = "NO_SUPPORT"
                        synth_rows.append({
                            "inj_type": "spbin_jcaps_model", "source_id": sid, "q_inj": q_inj,
                            "m2_inj": round(m2_val, 4), "inj_supported": True,
                            "free_delta": rs["objective"] - rb["objective"], "free_q": rb["q"],
                            "delta_prof": dp, "sec_domain": sdom,
                        })
                    except Exception as exc:
                        synth_rows.append({
                            "inj_type": "spbin_jcaps_model", "source_id": sid, "q_inj": q_inj,
                            "m2_inj": round(m2_val, 4), "inj_supported": True,
                            "free_delta": np.nan, "free_q": np.nan, "delta_prof": np.nan, "sec_domain": f"ERR:{exc}",
                        })
                else:
                    synth_rows.append({
                        "inj_type": "spbin_jcaps_model", "source_id": sid, "q_inj": q_inj,
                        "m2_inj": round(m2_val, 4), "inj_supported": False,
                        "free_delta": np.nan, "free_q": np.nan, "delta_prof": np.nan, "sec_domain": "INJ_UNSUPPORTED",
                    })

                if q_inj in (0.20, 0.25, 0.28, 0.31):
                    m2_ucd = 0.323 * q_inj
                    ratio66 = build_ucd_companion_flux_ratio(w66, m2_ucd)
                    fl = arrs["flux"][idx].copy()
                    er = arrs["error"][idx].copy()
                    mk = arrs["mask"][idx].copy()
                    mk[66:] = False
                    fl[:66] = fl[:66] * (1.0 + ratio66)
                    sed_ucd = SED(fl, er, mk, plx, float(arrs["parallax_error_mas"][idx]),
                                  f"syn_ucd_{sid}_{q_inj:.2f}", {"phot_g_mean_mag": float(arrs["phot_g_mean_mag"][idx])})
                    try:
                        rs = fit_fn(sed_ucd, kind="single", model=model, age_gyr=5.0, feh=None, use_wise=False, extinction=0.0)
                        rb = fit_fn(sed_ucd, kind="binary", model=model, age_gyr=5.0, feh=None, q=None, use_wise=False, extinction=0.0)
                        dp = np.nan
                        sdom = "NO_SUPPORT"
                        try:
                            rq = fit_fn(sed_ucd, kind="binary", model=model, age_gyr=5.0, feh=None, q=q_inj, use_wise=False, extinction=0.0)
                            dp = rs["objective"] - rq["objective"]
                            sdom = classify_component_domain(model, rq["m2"], 5.0, rq["feh"])
                        except Exception:
                            pass
                        synth_rows.append({
                            "inj_type": "ultra211_ucd_5gyr", "source_id": sid, "q_inj": q_inj,
                            "m2_inj": round(m2_ucd, 4), "inj_supported": True,
                            "free_delta": rs["objective"] - rb["objective"], "free_q": rb["q"],
                            "delta_prof": dp, "sec_domain": sdom,
                        })
                    except Exception as exc:
                        synth_rows.append({
                            "inj_type": "ultra211_ucd_5gyr", "source_id": sid, "q_inj": q_inj,
                            "m2_inj": round(m2_ucd, 4), "inj_supported": True,
                            "free_delta": np.nan, "free_q": np.nan, "delta_prof": np.nan, "sec_domain": f"ERR:{exc}",
                        })
            print(f"  synth q={q_inj:.2f} done ({time.perf_counter()-t0:.1f}s)", flush=True)

        df_synth = pd.DataFrame(synth_rows)
        df_synth.to_csv(synth_csv, index=False)

    # ------------------------------------------------------------------
    # PART 3: Out-of-Sample Empirical Calibration & Pre-Unblinding Freeze
    # ------------------------------------------------------------------
    print("\n=== Part 3: Out-of-Sample Empirical Calibration (Cal -> Held-Out Test) ===", flush=True)
    df_prof = pd.read_csv(RES_DIR / "field_profile_q_fits.csv")

    cal_summary_rows = []
    frozen_kde_models = {}

    for q in [0.20, 0.25, 0.28, 0.31, 0.35, 0.40, 0.45, 0.50, 0.60, 0.70, 0.85, 1.00]:
        # Note: field_profile_q_fits has q=0.80, 0.90; for q=0.85 map nearest (0.80/0.90 avg) if exact absent
        def get_sing_dp(sp_name, q_val):
            sub = df_prof[(df_prof["split"] == sp_name) & (np.isclose(df_prof["q"], q_val))]
            if len(sub) == 0 and np.isclose(q_val, 0.85):
                s1 = df_prof[(df_prof["split"] == sp_name) & (np.isclose(df_prof["q"], 0.80))].set_index("source_id")
                s2 = df_prof[(df_prof["split"] == sp_name) & (np.isclose(df_prof["q"], 0.90))].set_index("source_id")
                both = s1.index.intersection(s2.index)
                dp = 0.5 * (s1.loc[both, "delta_prof"].values + s2.loc[both, "delta_prof"].values)
                ok = s1.loc[both, "ok"].values & s2.loc[both, "ok"].values
                b0 = (s1.loc[both, "sec_domain"].values == "BOX0_VALIDATED") & (s2.loc[both, "sec_domain"].values == "BOX0_VALIDATED")
                return dp[ok], float(np.mean(ok)), float(np.mean(b0))
            ok = sub["ok"].values.astype(bool)
            b0 = (sub["sec_domain"].values == "BOX0_VALIDATED")
            return sub.loc[ok, "delta_prof"].values, float(np.mean(ok)) if len(sub) else 0.0, float(np.mean(b0)) if len(sub) else 0.0

        cal_null, cal_ok_frac, cal_b0_frac = get_sing_dp("calibration", q)
        test_null, test_ok_frac, test_b0_frac = get_sing_dp("heldout_test", q)

        cal_alt_sub = df_coadd[(df_coadd["split"] == "calibration") & (np.isclose(df_coadd["q_target"], q)) & (df_coadd["qfix_ok"] == True)]
        test_alt_sub = df_coadd[(df_coadd["split"] == "heldout_test") & (np.isclose(df_coadd["q_target"], q)) & (df_coadd["qfix_ok"] == True)]
        cal_alt = cal_alt_sub["delta_prof"].values
        test_alt = test_alt_sub["delta_prof"].values

        # Domain gate classification (strictly pre-registered before target)
        if q < 0.28 or test_ok_frac < 0.50:
            domain_gate = "UNSUPPORTED_BELOW_PARSEC"
        elif test_b0_frac < 0.80:
            domain_gate = "UNVALIDATED_BOX1_OR_GAP"
        else:
            domain_gate = "VALIDATED_BOX0"

        auc, tpr05, tpr10, thr05, frac_alt_le_med = roc_auc_and_tpr(test_null, test_alt)

        # Raw uncalibrated exp(0.5 * delta_prof) calibration metrics on heldout_test singles
        raw_lr_null = np.exp(0.5 * np.clip(test_null, -50, 50)) if len(test_null) else np.array([])
        raw_E_H0 = float(np.mean(raw_lr_null)) if len(raw_lr_null) else np.nan
        raw_fer_01 = float(np.mean(raw_lr_null < 0.10)) if len(raw_lr_null) else np.nan

        # Empirically calibrated KDE LR fitted on calibration split, evaluated out-of-sample on heldout_test
        kde_pack = kde_lr_evaluator(cal_null, cal_alt)
        cal_E_H0 = np.nan
        cal_fer_01 = np.nan
        cal_med_lr_null = np.nan
        cal_med_lr_alt = np.nan
        if kde_pack is not None:
            eval_lr, meta = kde_pack
            frozen_kde_models[f"{q:.2f}"] = meta
            if len(test_null):
                lr_n = eval_lr(test_null)
                cal_E_H0 = float(np.mean(lr_n))
                cal_fer_01 = float(np.mean(lr_n < 0.10))
                cal_med_lr_null = float(np.median(lr_n))
            if len(test_alt):
                lr_a = eval_lr(test_alt)
                cal_med_lr_alt = float(np.median(lr_a))

        # Synthetic injection metrics on heldout_test
        syn_j = df_synth[(df_synth["inj_type"] == "spbin_jcaps_model") & (np.isclose(df_synth["q_inj"], q))]["delta_prof"].dropna().values
        syn_j_auc, syn_j_tpr05, _, _, _ = roc_auc_and_tpr(test_null, syn_j)
        syn_u_dp = df_synth[(df_synth["inj_type"] == "ultra211_ucd_5gyr") & (np.isclose(df_synth["q_inj"], q))]["delta_prof"].dropna().values
        syn_u_auc, syn_u_tpr05, _, _, _ = roc_auc_and_tpr(test_null, syn_u_dp)
        syn_u = df_synth[(df_synth["inj_type"] == "ultra211_ucd_5gyr") & (np.isclose(df_synth["q_inj"], q))]["free_delta"].dropna().values

        cal_summary_rows.append({
            "q": q,
            "domain_gate": domain_gate,
            "test_sing_ok_frac": round(test_ok_frac, 3),
            "test_sing_box0_frac": round(test_b0_frac, 3),
            "test_sing_wall_lt_m30_frac": round(float(np.mean(test_null < -30.0)), 3) if len(test_null) else np.nan,
            "n_test_sing": int(len(test_null)),
            "n_test_coadd": int(len(test_alt)),
            "test_sing_med_dprof": round(float(np.median(test_null)), 3) if len(test_null) else np.nan,
            "test_coadd_med_dprof": round(float(np.median(test_alt)), 3) if len(test_alt) else np.nan,
            "coadd_roc_auc": round(auc, 4) if np.isfinite(auc) else np.nan,
            "coadd_tpr_fpr05": round(tpr05, 3) if np.isfinite(tpr05) else np.nan,
            "coadd_tpr_fpr10": round(tpr10, 3) if np.isfinite(tpr10) else np.nan,
            "coadd_frac_le_med_sing": round(frac_alt_le_med, 3) if np.isfinite(frac_alt_le_med) else np.nan,
            "thr_dprof_fpr05": round(thr05, 3) if np.isfinite(thr05) else np.nan,
            "raw_E_H0_LR": round(raw_E_H0, 3) if np.isfinite(raw_E_H0) else np.nan,
            "raw_sing_fer_lt010": round(raw_fer_01, 3) if np.isfinite(raw_fer_01) else np.nan,
            "emp_kde_E_H0_LR": round(cal_E_H0, 3) if np.isfinite(cal_E_H0) else np.nan,
            "emp_kde_sing_fer_lt010": round(cal_fer_01, 3) if np.isfinite(cal_fer_01) else np.nan,
            "emp_kde_med_LR_sing": round(cal_med_lr_null, 4) if np.isfinite(cal_med_lr_null) else np.nan,
            "emp_kde_med_LR_coadd": round(cal_med_lr_alt, 4) if np.isfinite(cal_med_lr_alt) else np.nan,
            "synth_jcaps_auc": round(syn_j_auc, 4) if np.isfinite(syn_j_auc) else np.nan,
            "synth_jcaps_tpr_fpr05": round(syn_j_tpr05, 3) if np.isfinite(syn_j_tpr05) else np.nan,
            "synth_ucd_auc": round(syn_u_auc, 4) if np.isfinite(syn_u_auc) else np.nan,
            "synth_ucd_tpr_fpr05": round(syn_u_tpr05, 3) if np.isfinite(syn_u_tpr05) else np.nan,
            "synth_ucd_med_free_delta": round(float(np.median(syn_u)), 3) if len(syn_u) else np.nan,
        })

    df_cal = pd.DataFrame(cal_summary_rows)
    df_cal.to_csv(RES_DIR / "out_of_sample_calibration_table.csv", index=False)
    print("\nOut-of-sample calibration table:")
    print(df_cal[["q", "domain_gate", "test_sing_box0_frac", "test_sing_med_dprof", "test_coadd_med_dprof",
                  "coadd_roc_auc", "coadd_tpr_fpr05", "raw_E_H0_LR", "emp_kde_E_H0_LR", "emp_kde_med_LR_sing", "emp_kde_med_LR_coadd"]].to_string(index=False))

    # Build and cryptographically freeze FROZEN_PROTOCOL.json BEFORE target unblinding
    frozen = {
        "protocol_version": "spbin211-v1.0-pre-unblinding",
        "utc_frozen": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "target_source_id_blinded_at_freeze": TARGET_SID,
        "spbin_commit": "ce08f605d1de841789b3d954049132b3f380cf87",
        "primary_fit_configuration": {
            "channels": "XP61 (VizieR I/355/xpsample 392-992 nm) + Gaia-linked 2MASS J/H/Ks (64 ch)",
            "age_gyr": 5.0,
            "feh": None,
            "use_wise": False,
            "extinction": 0.0,
            "fit_parallax": False,
            "rationale": (
                "Matches spbin default cool-dwarf configuration (W1/W2 held out by default; "
                "E=0 for d=79 pc high-|b| star; age=5 Gyr for Halpha-inactive mature M2V; "
                "free [M/H] to avoid catastrophic PARSEC-vs-LAMOST zero-point mismatch). "
                "Ablations (W1/W2, E=0.015, E free, age=1/8/free, fixed LAMOST feh, and "
                "local coadded spxl2 SPHEREx D1-D4 & active81) are run strictly as sensitivity checks."
            ),
        },
        "q_profile_grid": [0.20, 0.25, 0.28, 0.30, 0.31, 0.35, 0.40, 0.45, 0.50, 0.60, 0.70, 0.80, 0.85, 0.90, 1.00],
        "validity_gates": {
            "no_extrapolation_below_parsec": "q <= 0.25 (M2 < 0.090 Msun) -> UNSUPPORTED_BELOW_PARSEC; report NO_SUPPORT",
            "box1_and_domain_gap_rule": "q where heldout_test box0 fraction < 0.80 (q=0.28-0.37) -> UNVALIDATED_BOX1_OR_GAP; report transparently, no calibrated exclusion claim",
            "validated_box0_rule": "q >= 0.40 where heldout_test box0 fraction >= 0.80 -> VALIDATED_BOX0; apply frozen out-of-sample KDE LR mapping",
            "power_gate_for_exclusion_claim": "Out-of-sample empirical co-added binary TPR@FPR=5% >= 0.80 required for strong exclusion claim",
            "non_multiplication_policy": "NEVER multiply spbin LR with sed211/ultra211 or spxl2; Gaia XP overlaps LAMOST/Gaia BP/RP, 2MASS/WISE are identical, and coadded spxl2 SPHEREx is identical.",
        },
        "frozen_kde_calibration_models": frozen_kde_models,
        "input_artifact_sha256": {
            "spbin211/spbin_loader.py": sha256_file(OUT / "spbin_loader.py"),
            "spbin211/01_audit_model_and_select_samples.py": sha256_file(OUT / "01_audit_model_and_select_samples.py"),
            "spbin211/02_fetch_field_xp_spectra.py": sha256_file(OUT / "02_fetch_field_xp_spectra.py"),
            "spbin211/03_calibrate_field_stars.py": sha256_file(OUT / "03_calibrate_field_stars.py"),
            "spbin211/04_injection_recovery_and_freeze.py": sha256_file(OUT / "04_injection_recovery_and_freeze.py"),
            "spbin211/data/field_seds.npz": sha256_file(DATA_DIR / "field_seds.npz"),
            "spbin211/results/model_domain_audit.csv": sha256_file(RES_DIR / "model_domain_audit.csv"),
            "spbin211/results/field_single_free_fits.csv": sha256_file(RES_DIR / "field_single_free_fits.csv"),
            "spbin211/results/field_profile_q_fits.csv": sha256_file(RES_DIR / "field_profile_q_fits.csv"),
            "spbin211/results/empirical_coadd_injections.csv": sha256_file(RES_DIR / "empirical_coadd_injections.csv"),
            "spbin211/results/synthetic_companion_injections.csv": sha256_file(RES_DIR / "synthetic_companion_injections.csv"),
            "spbin211/results/out_of_sample_calibration_table.csv": sha256_file(RES_DIR / "out_of_sample_calibration_table.csv"),
        },
        "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024), 1),
        "elapsed_s": round(time.perf_counter() - t0, 1),
    }

    freeze_path = OUT / "FROZEN_PROTOCOL.json"
    freeze_path.write_text(json.dumps(frozen, indent=2) + "\n")
    freeze_sha = sha256_file(freeze_path)
    (OUT / "FROZEN_PROTOCOL.sha256").write_text(f"{freeze_sha}  FROZEN_PROTOCOL.json\n")
    print(f"\nFROZEN_PROTOCOL.json written! SHA-256 = {freeze_sha}")


if __name__ == "__main__":
    main()
