#!/usr/bin/env python3
"""Prong 2B: Strictly HARPS-only discovery search (ESO QI 416 harps.parquet, 2003-2016)
on 28 unsearched M & K dwarfs with >=20 HARPS nights and >=12 unretrieved DACE ESPRESSO
nights. Performs HARPS CCF vetting (FWHM, BIS, contrast, BERV, half-split, LOO-3),
checks NEA known planets, and writes a SHA-256 sealed prediction file BEFORE any
ESPRESSO RV is ever downloaded."""
import datetime
import hashlib
import json
import math
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.optimize import minimize_scalar
from scipy.stats import f as f_dist

warnings.filterwarnings("ignore")

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module
s02 = import_module("02_carmenes_search")

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
REPORTS = ROOT / "reports"
PRED = ROOT / "predictions"
PRIOR = (Path(__import__('os').environ.get('PREV','previous')) / '')

T_REF_BJD = 2458000.0


def stellar_from_mk(M_K: float, sp_type: str):
    """Mann+2019 / Pecaut&Mamajek empirical M_K -> (Mass_Msun, Rad_Rsun, Teff_K)."""
    mk_tab = np.array([2.5, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0, 8.5, 9.0, 9.5])
    m_tab  = np.array([1.02, 0.85, 0.76, 0.66, 0.57, 0.49, 0.41, 0.34, 0.27, 0.21, 0.16, 0.13, 0.11, 0.095])
    r_tab  = np.array([1.00, 0.82, 0.74, 0.65, 0.56, 0.49, 0.41, 0.35, 0.28, 0.23, 0.19, 0.16, 0.14, 0.12])
    t_tab  = np.array([5750, 5050, 4650, 4250, 3900, 3680, 3500, 3370, 3250, 3130, 3020, 2900, 2780, 2650])
    if not np.isfinite(M_K):
        # fallback from spectral type (e.g. BD-17 588A = M3.5V)
        if "M3" in str(sp_type):
            return 0.26, 0.27, 3300.0
        if "K2" in str(sp_type):
            return 0.78, 0.75, 4900.0
        return 0.45, 0.45, 3600.0
    return (
        float(np.interp(M_K, mk_tab, m_tab)),
        float(np.interp(M_K, mk_tab, r_tab)),
        float(np.interp(M_K, mk_tab, t_tab)),
    )


def kopparapu_opt_hz(mass, rad, teff):
    tc = np.clip(teff, 2600.0, 7200.0)
    ts = tc - 5780.0
    lum = (rad**2) * ((teff / 5778.0)**4)
    s_rv = 1.776 + 2.136e-4 * ts + 2.533e-8 * ts**2 - 1.332e-11 * ts**3 - 3.097e-15 * ts**4
    s_em = 0.320 + 5.547e-5 * ts + 1.526e-9 * ts**2 - 2.874e-12 * ts**3 - 5.011e-16 * ts**4
    p_in = 365.25636 * (np.sqrt(lum / s_rv) ** 1.5) / np.sqrt(mass)
    p_out = 365.25636 * (np.sqrt(lum / s_em) ** 1.5) / np.sqrt(mass)
    return float(p_in), float(p_out)


def clean_harps_star(df: pd.DataFrame) -> pd.DataFrame:
    d = df.copy()
    d = d[np.isfinite(d["drs_bjd"]) & np.isfinite(d["drs_ccf_rvc"]) & np.isfinite(d["drs_dvrms"]) & (d["drs_dvrms"] > 0)].copy()
    if len(d) < 15:
        return pd.DataFrame()
    # HARPS RV is in km/s in ESO QI 416? Check units!
    # drs_ccf_rvc is in km/s, drs_dvrms is in m/s! Verify dynamically:
    rv_raw = d["drs_ccf_rvc"].to_numpy(dtype=float)
    err_raw = d["drs_dvrms"].to_numpy(dtype=float)
    # If std(rv_raw) < 0.5 and median(err_raw) > 0.1 -> rv is in km/s, err is in m/s!
    if np.median(err_raw) > 0.1 and np.std(rv_raw) < 0.5:
        d["rv_ms"] = (rv_raw - np.median(rv_raw)) * 1000.0
        d["err_ms"] = err_raw
    elif np.median(err_raw) < 0.05:
        d["rv_ms"] = (rv_raw - np.median(rv_raw)) * 1000.0
        d["err_ms"] = err_raw * 1000.0
    else:
        d["rv_ms"] = rv_raw - np.median(rv_raw)
        d["err_ms"] = err_raw

    # Split HARPS pre/post May 2015 fiber upgrade (BJD 2457170) + ins_mode + mask!
    d["fiber"] = np.where(d["drs_bjd"] < 2457170.0, "H03", "H15")
    d["group"] = d["fiber"] + "|" + d["ins_mode"].fillna("").astype(str) + "|" + d["drs_mask"].fillna("").astype(str)
    gc = d["group"].value_counts()
    d = d[d["group"].isin(gc[gc >= 4].index)].copy()
    if len(d) < 15:
        return pd.DataFrame()

    # Clip extreme error & 5-MAD RV outliers per group
    parts = []
    for grp, g in d.groupby("group"):
        g = g.copy()
        med_e = float(g["err_ms"].median())
        g = g[g["err_ms"] <= max(20.0, 5.0 * med_e)].copy()
        for _ in range(2):
            med = float(g["rv_ms"].median())
            mad = 1.4826 * float(np.median(np.abs(g["rv_ms"] - med)))
            g = g[np.abs(g["rv_ms"] - med) <= 5.0 * max(mad, 3.0 * med_e, 10.0)].copy()
        if len(g) >= 4:
            parts.append(g)
    if not parts:
        return pd.DataFrame()
    d = pd.concat(parts, ignore_index=True)

    d["night"] = np.floor(d["drs_bjd"]).astype(np.int64)
    rows = []
    for (grp, night), g in d.groupby(["group", "night"], sort=True):
        w = 1.0 / (g["err_ms"].to_numpy() ** 2)
        wsum = np.sum(w)
        rec = {
            "group": grp, "night": night, "n_exp": len(g),
            "bjd": float(np.sum(w * g["drs_bjd"].to_numpy()) / wsum),
            "rv": float(np.sum(w * g["rv_ms"].to_numpy()) / wsum),
            "err": float(1.0 / np.sqrt(wsum)),
        }
        for col in ["drs_ccf_fwhm", "drs_bis_span", "drs_ccf_contrast", "drs_berv"]:
            vals = g[col].dropna().to_numpy()
            rec[col] = float(np.mean(vals)) if len(vals) else np.nan
        rows.append(rec)
    return pd.DataFrame(rows).sort_values("bjd").reset_index(drop=True)


def build_harps_X0(d: pd.DataFrame, t_ref: float, known_periods: list, extra_cols=None) -> np.ndarray:
    t_rel = d["bjd"].to_numpy() - t_ref
    span = max(float(np.ptp(t_rel)), 1.0)
    cols = [(d["group"].to_numpy() == grp).astype(float) for grp in sorted(d["group"].unique())]
    if span > 60.0:
        cols.append(t_rel / span)
    for kp in known_periods:
        if kp is not None and kp > 0 and kp < 2.0 * span:
            om = 2.0 * np.pi / kp
            cols.append(np.cos(om * t_rel))
            cols.append(np.sin(om * t_rel))
    if extra_cols:
        for c in extra_cols:
            v = d[c].to_numpy(dtype=float)
            v = np.where(np.isfinite(v), v, np.nanmedian(v))
            if np.std(v) > 0:
                cols.append((v - np.mean(v)) / np.std(v))
    return np.column_stack(cols)


def vet_harps_peak(d: pd.DataFrame, t_ref: float, known_p: list, freq: float, ll0: float, sj0: float):
    t_rel = d["bjd"].to_numpy() - t_ref
    y = d["rv"].to_numpy()
    err = d["err"].to_numpy()
    span = float(np.ptp(t_rel))
    X0 = build_harps_X0(d, t_ref, known_p)
    om = 2.0 * np.pi * freq
    X1 = np.column_stack([X0, np.cos(om * t_rel), np.sin(om * t_rel)])
    ll1, sj1, beta1, _ = s02.fit_profile_jitter_loglik(y, err, X1)
    dlnl_jit = ll1 - ll0
    a1, b1 = float(beta1[-2]), float(beta1[-1])
    K1 = math.hypot(a1, b1)

    # CCF indicator periodogram p-value at freq (+- 1.5/span)
    ind_p = {}
    f_loc = np.linspace(max(1e-4, freq - 1.5 / span), freq + 1.5 / span, 21)
    for c in ["drs_ccf_fwhm", "drs_bis_span", "drs_ccf_contrast", "drs_berv"]:
        sub = d.dropna(subset=[c]).copy()
        vc = sub["group"].value_counts()
        sub = sub[sub["group"].isin(vc[vc >= 4].index)].copy()
        if len(sub) < sub["group"].nunique() + 8 or sub[c].std() <= 0:
            continue
        ts = sub["bjd"].to_numpy() - t_ref
        vs = sub[c].to_numpy()
        X0a = build_harps_X0(sub, t_ref, [])
        res_a = s02.vectorized_gls(ts, vs, np.ones_like(vs) * np.std(vs), X0a, f_loc, 0.0)
        if res_a is not None:
            ind_p[c] = float(f_dist.sf(float(np.max(res_a["f_stat"])), 2, res_a["nu1"]))
    min_c = min(ind_p, key=ind_p.get) if ind_p else ""
    min_p = ind_p[min_c] if min_c else 1.0

    # CCF linear detrending
    det_cols = [c for c in ["drs_ccf_fwhm", "drs_bis_span", "drs_ccf_contrast"] if d[c].notna().sum() >= 0.8 * len(d)]
    dlnl_det = np.nan
    if det_cols and len(d) > X0.shape[1] + len(det_cols) + 6:
        X0d = build_harps_X0(d, t_ref, known_p, extra_cols=det_cols)
        X1d = np.column_stack([X0d, np.cos(om * t_rel), np.sin(om * t_rel)])
        l0d, _, _, _ = s02.fit_profile_jitter_loglik(y, err, X0d)
        l1d, _, _, _ = s02.fit_profile_jitter_loglik(y, err, X1d)
        dlnl_det = float(l1d - l0d)

    # Half-split coherence
    mid = len(d) // 2
    half_cos = np.nan
    if mid >= X0.shape[1] + 4 and (len(d) - mid) >= X0.shape[1] + 4:
        _, _, _, _, p1 = s02.fit_fixed_freq(t_rel[:mid], y[:mid], err[:mid], X0[:mid], freq, sj1)
        _, _, _, _, p2 = s02.fit_fixed_freq(t_rel[mid:], y[mid:], err[mid:], X0[mid:], freq, sj1)
        half_cos = float(math.cos(p1 - p2))

    # LOO-3 robustness
    idx_keep = np.argsort(np.abs(y - np.median(y)))[:-3]
    l0l, _, _, _ = s02.fit_profile_jitter_loglik(y[idx_keep], err[idx_keep], X0[idx_keep])
    l1l, _, _, _ = s02.fit_profile_jitter_loglik(y[idx_keep], err[idx_keep], X1[idx_keep])
    dlnl_loo3 = float(l1l - l0l)

    return {
        "K_ms": K1, "dlnl_jit": dlnl_jit, "dlnl_detrend": dlnl_det, "dlnl_loo3": dlnl_loo3,
        "min_ccf_col": min_c, "min_ccf_p": min_p, "half_cos_dphi": half_cos, "sj0": sj0, "sj1": sj1,
    }


def refine_harps_pred(d: pd.DataFrame, known_p: list, P_init: float):
    t_bjd = d["bjd"].to_numpy()
    t_rel = t_bjd - T_REF_BJD
    span = float(np.ptp(t_bjd))
    y = d["rv"].to_numpy()
    err = d["err"].to_numpy()
    X0 = build_harps_X0(d, T_REF_BJD, known_p)
    ll0, sj0, _, _ = s02.fit_profile_jitter_loglik(y, err, X0)

    f0 = 1.0 / P_init
    f_grid = np.linspace(max(1e-4, f0 - 1.2 / span), f0 + 1.2 / span, 61)
    best_ll, best_f = -np.inf, f0
    for fg in f_grid:
        om = 2.0 * np.pi * fg
        Xg = np.column_stack([X0, np.cos(om * t_rel), np.sin(om * t_rel)])
        llg, _, _, _ = s02.fit_profile_jitter_loglik(y, err, Xg)
        if llg > best_ll:
            best_ll, best_f = llg, float(fg)

    def nll(fv):
        om = 2.0 * np.pi * fv
        Xg = np.column_stack([X0, np.cos(om * t_rel), np.sin(om * t_rel)])
        llg, _, _, _ = s02.fit_profile_jitter_loglik(y, err, Xg)
        return -llg

    step = 0.15 / span
    opt = minimize_scalar(nll, bounds=(max(1e-5, best_f - step), best_f + step), method="bounded")
    f_best = float(opt.x)
    om = 2.0 * np.pi * f_best
    X1 = np.column_stack([X0, np.cos(om * t_rel), np.sin(om * t_rel)])
    ll1, sj1, beta1, _ = s02.fit_profile_jitter_loglik(y, err, X1)

    h = max(1e-6, 0.02 / span)
    d2 = (-nll(f_best + h) - 2.0 * ll1 - nll(f_best - h)) / (h ** 2)
    sigma_f = float(1.0 / math.sqrt(max(-d2, 1e-12))) if d2 < 0 else float(0.25 / span)
    sigma_f = min(sigma_f, 0.5 / span)
    P_best = 1.0 / f_best
    sigma_P = sigma_f / (f_best ** 2)

    var = err**2 + sj1**2
    Xw = X1 / np.sqrt(var)[:, None]
    cov = np.linalg.pinv(Xw.T @ Xw)
    a_cos, b_sin = float(beta1[-2]), float(beta1[-1])
    K = math.hypot(a_cos, b_sin)
    c_ab = cov[-2:, -2:]
    g = np.array([a_cos / max(K, 1e-9), b_sin / max(K, 1e-9)])
    se_K = float(math.sqrt(max(float(g @ c_ab @ g), 1e-12)))
    phi_rad = math.atan2(b_sin, a_cos)

    return {
        "n_harps_nights": int(len(d)),
        "carmenes_bjd_mean": float(t_bjd.mean()),  # field name reused by eval_holdout_prediction anchor
        "harps_bjd_min": float(t_bjd.min()),
        "harps_bjd_max": float(t_bjd.max()),
        "harps_span_days": span,
        "t_ref_bjd": T_REF_BJD,
        "freq_pred_dinv": f_best,
        "sigma_freq_dinv": sigma_f,
        "period_pred_d": P_best,
        "sigma_period_d": sigma_P,
        "a_cos_ms": a_cos,
        "b_sin_ms": b_sin,
        "K_pred_ms": K,
        "se_K_ms": se_K,
        "phi_rad": phi_rad,
        "dlnl_harps": float(ll1 - ll0),
    }


def main():
    t0 = time.time()
    harps = pd.read_parquet(PRIOR / "data/rv/harps.parquet", columns=[
        "main_id_simbad", "sp_type_simbad", "ra_simbad", "dec_simbad",
        "plx_simbad", "Vmag_simbad", "Kmag_simbad", "ins_mode", "drs_mask",
        "drs_bjd", "drs_ccf_rvc", "drs_dvrms", "drs_ccf_fwhm", "drs_bis_span",
        "drs_ccf_contrast", "drs_berv"
    ])
    hg = harps.dropna(subset=["main_id_simbad", "ra_simbad", "dec_simbad", "drs_bjd"]).groupby("main_id_simbad", as_index=False).agg(
        n_harps_nights=("drs_bjd", lambda s: np.floor(s).nunique()),
        sp_type=("sp_type_simbad", "first"),
        ra=("ra_simbad", "median"),
        dec=("dec_simbad", "median"),
        plx=("plx_simbad", "median"),
        Kmag=("Kmag_simbad", "median"),
    )

    esp = pd.read_parquet(DATA / "dace_espresso_targets.parquet")
    esp = esp[esp["target_name"].fillna("").str.strip() != ""].reset_index(drop=True)
    c_h = SkyCoord(hg["ra"].to_numpy()*u.deg, hg["dec"].to_numpy()*u.deg)
    c_e = SkyCoord(esp["ra_deg"].to_numpy()*u.deg, esp["dec_deg"].to_numpy()*u.deg)
    idx, sep2d, _ = c_e.match_to_catalog_sky(c_h)
    esp["main_id"] = [hg.iloc[j]["main_id_simbad"] if s < 90 else "" for j, s in zip(idx, sep2d.arcsec)]
    esp["sp_type"] = [hg.iloc[j]["sp_type"] if s < 90 else "" for j, s in zip(idx, sep2d.arcsec)]
    esp["n_harps"] = [int(hg.iloc[j]["n_harps_nights"]) if s < 90 else 0 for j, s in zip(idx, sep2d.arcsec)]
    esp["plx"] = [hg.iloc[j]["plx"] if s < 90 else np.nan for j, s in zip(idx, sep2d.arcsec)]
    esp["Kmag"] = [hg.iloc[j]["Kmag"] if s < 90 else np.nan for j, s in zip(idx, sep2d.arcsec)]

    prt = pd.read_csv(PRIOR / "results/rv_targets.csv")
    c_p = SkyCoord(prt["ra16"].fillna(prt["ra"]).to_numpy()*u.deg, prt["dec16"].fillna(prt["dec"]).to_numpy()*u.deg)
    _, sep_p, _ = c_e.match_to_catalog_sky(c_p)
    esp["in_prior_557"] = sep_p.arcsec < 90.0

    esp["M_K"] = esp["Kmag"] + 5.0 * np.log10(np.maximum(esp["plx"].fillna(0), 1e-3) / 100.0)
    sp = esp["sp_type"].fillna("").astype(str)
    # Select all M dwarfs + late-K dwarfs (M_K >= 3.8 or sp M/K) NOT in prior 557, >=20 HARPS nights, >=12 ESPRESSO nights
    pool = esp[(~esp["in_prior_557"]) & (esp["n_harps"] >= 20) & (
        sp.str.match(r"^M[0-9]|^dM|^K[2-9]", case=False) | ((esp["M_K"] >= 4.0) & (esp["M_K"] <= 11.5))
    )].copy().reset_index(drop=True)
    print(f"Prong 2 unsearched HARPS->ESPRESSO M/K dwarf pool: {len(pool)} stars", flush=True)

    nea = pd.read_parquet(DATA / "nea_planets.parquet").dropna(subset=["ra", "dec"]).reset_index(drop=True)
    c_nea = SkyCoord(nea["ra"].to_numpy()*u.deg, nea["dec"].to_numpy()*u.deg)

    # Search HARPS HZ on all 28 stars!
    all_peaks = []
    frozen_preds = []
    for r in pool.itertuples():
        mass, rad, teff = stellar_from_mk(r.M_K, r.sp_type)
        p_in, p_out = kopparapu_opt_hz(mass, rad, teff)
        d = clean_harps_star(harps[harps["main_id_simbad"] == r.main_id])
        if len(d) < 20:
            continue
        t_ref = float(d["bjd"].mean())
        t_rel = d["bjd"].to_numpy() - t_ref
        span = float(np.ptp(t_rel))
        if span < max(30.0, p_in * 1.5):
            continue

        # Known NEA planets (<120" match to catch high-PM stars like Barnard/Proxima/Kapteyn!)
        sc = SkyCoord(r.ra_deg * u.deg, r.dec_deg * u.deg)
        hits = np.where(sc.separation(c_nea).arcsec < 120.0)[0]
        known_p = sorted(set(float(nea.iloc[h]["pl_orbper"]) for h in hits if pd.notna(nea.iloc[h]["pl_orbper"]) and float(nea.iloc[h]["pl_orbper"]) < 1.8 * span))

        # Check positive controls on Proxima Centauri (11.186 d) and Ross 128 (9.866 d) and HD 85512 (58.43 d)
        for ctrl_name, ctrl_p in [("Proxima Centauri", 11.186), ("Ross 128", 9.866), ("HD 85512", 58.43)]:
            if r.target_name == ctrl_name:
                other_p = [kp for kp in known_p if abs(kp - ctrl_p) / ctrl_p > 0.05]
                fit_c = refine_harps_pred(d, other_p, ctrl_p)
                ms_c = s02.rv_amp_to_mearth(fit_c["K_pred_ms"], fit_c["period_pred_d"], mass)
                frozen_preds.append({
                    "target_name": r.target_name, "main_id": r.main_id, "sp_type": r.sp_type,
                    "ra_j2000": float(r.ra_deg), "dec_j2000": float(r.dec_deg),
                    "mass_msun": mass, "p_hz_in_opt": p_in, "p_hz_out_opt": p_out,
                    "n_esp_nights": int(r.n_esp_nights),
                    "tier": "positive_control", "note": f"Known planet control P~{ctrl_p}d",
                    "known_periods_subtracted": other_p, "msini_pred_me": float(ms_c),
                    **fit_c,
                })
                print(f"  [CTRL] {r.target_name:18s} P={fit_c['period_pred_d']:7.3f}d K={fit_c['K_pred_ms']:4.2f} m/s dlnL={fit_c['dlnl_harps']:6.2f}", flush=True)

        # Novel HZ search after subtracting ALL known NEA planets
        X0 = build_harps_X0(d, t_ref, known_p)
        if len(d) <= X0.shape[1] + 6:
            continue
        y = d["rv"].to_numpy()
        err = d["err"].to_numpy()
        ll0, sj0, _, _ = s02.fit_profile_jitter_loglik(y, err, X0)

        p_lo = max(2.0, p_in * 0.90)
        p_hi = min(p_out * 1.10, 0.85 * span)
        if p_hi <= p_lo * 1.05:
            continue
        df_step = 1.0 / (10.0 * span)
        freqs = np.arange(1.0 / p_hi, 1.0 / p_lo, df_step)
        res = s02.vectorized_gls(t_rel, y, err, X0, freqs, sj0)
        if res is None:
            continue

        order = np.argsort(res["power"])[::-1]
        picked = []
        for idx_f in order:
            fk = float(freqs[idx_f])
            if any(abs(fk - fp) < 1.8 / span for fp in picked):
                continue
            pk = 1.0 / fk
            zk = float(res["power"][idx_f])
            fap_hz = s02.baluev_fap(zk, float(freqs.max() - freqs.min()), span, len(d), X0.shape[1])
            if fap_hz > 0.25 and res["dlnl_t"][idx_f] < 6.5:
                break
            picked.append(fk)
            vet = vet_harps_peak(d, t_ref, known_p, fk, ll0, sj0)
            msini = s02.rv_amp_to_mearth(vet["K_ms"], pk, mass)
            kflag = s02.is_known_or_alias(pk, span, known_p)
            in_opt = (p_in <= pk <= p_out)
            rec = {
                "target_name": r.target_name, "main_id": r.main_id, "sp_type": r.sp_type,
                "ra_deg": r.ra_deg, "dec_deg": r.dec_deg, "mass": mass, "teff": teff,
                "p_hz_in_opt": p_in, "p_hz_out_opt": p_out, "n_harps": len(d), "n_esp": int(r.n_esp_nights),
                "span_d": span, "P_cand": pk, "in_opt_hz": in_opt, "msini_me": msini,
                "fap_hz": fap_hz, "known_flag": kflag, "known_p": json.dumps(known_p),
                **vet,
            }
            all_peaks.append(rec)

            # Freeze clean novel HZ peaks!
            if (in_opt and kflag == "" and msini <= 10.0 and vet["dlnl_jit"] >= 7.0
                    and vet["dlnl_loo3"] >= 5.0 and vet["min_ccf_p"] >= 1e-3
                    and (pd.isna(vet["dlnl_detrend"]) or vet["dlnl_detrend"] >= 5.5)
                    and (pd.isna(vet["half_cos_dphi"]) or vet["half_cos_dphi"] >= 0.4)):
                fit = refine_harps_pred(d, known_p, pk)
                ms_f = s02.rv_amp_to_mearth(fit["K_pred_ms"], fit["period_pred_d"], mass)
                tier = "primary_clean" if ms_f <= 10.0 and vet["min_ccf_p"] >= 0.005 else "secondary_caution"
                frozen_preds.append({
                    "target_name": r.target_name, "main_id": r.main_id, "sp_type": r.sp_type,
                    "ra_j2000": float(r.ra_deg), "dec_j2000": float(r.dec_deg),
                    "mass_msun": mass, "p_hz_in_opt": p_in, "p_hz_out_opt": p_out,
                    "n_esp_nights": int(r.n_esp_nights),
                    "tier": tier,
                    "note": f"HARPS-only discovery (n={len(d)}, ccf_p={vet['min_ccf_p']:.4f} on {vet['min_ccf_col']}, det_dlnL={vet['dlnl_detrend']:.1f})",
                    "known_periods_subtracted": known_p, "msini_pred_me": float(ms_f),
                    **fit,
                })
                print(f"  [FROZEN {tier:17s}] {r.target_name:18s} P={fit['period_pred_d']:7.3f}+/-{fit['sigma_period_d']:5.3f}d K={fit['K_pred_ms']:4.2f} m/s ({ms_f:4.2f} Me) dlnL={fit['dlnl_harps']:5.2f} ccf_p={vet['min_ccf_p']:.4f}", flush=True)
            if len(picked) >= 3:
                break

    ap_df = pd.DataFrame(all_peaks).sort_values("dlnl_jit", ascending=False) if all_peaks else pd.DataFrame()
    ap_df.to_csv(REPORTS / "prong2_harps_hz_peaks.csv", index=False)
    print(f"\nProng 2 HARPS search done in {time.time()-t0:.1f}s -> {len(ap_df)} raw HZ peaks, {len(frozen_preds)} frozen predictions (incl. controls)")

    payload = {
        "protocol_version": "rv_neon_prong2_harps_to_espresso_v1",
        "frozen_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "discovery_dataset": "ESO QI 416 HARPS RV Catalog (harps.parquet, 2003-2016) on M/K dwarfs excluded from prior 557-star search",
        "holdout_rule": "Strictly disjoint DACE public ESPRESSO18/ESPRESSO19 RVs + CCF controls (2018-2024). Zero ESPRESSO RVs accessed prior to seal.",
        "sign_convention": "v_pred(t) = a_cos * cos(2*pi*(t - t_ref_bjd)/P) + b_sin * sin(2*pi*(t - t_ref_bjd)/P), t in BJD TDB, v in m/s.",
        "predictions": frozen_preds,
    }
    raw = json.dumps(payload, indent=2).encode("utf-8")
    p_out = PRED / "frozen_predictions_prong2.json"
    p_out.write_bytes(raw)
    sha = hashlib.sha256(raw).hexdigest()
    (PRED / "seal_prong2.json").write_text(json.dumps({"file": str(p_out), "sha256": sha, "frozen_utc": payload["frozen_utc"], "n": len(frozen_preds)}, indent=2) + "\n")
    (PRED / "seal_prong2.sha256").write_text(f"{sha}  frozen_predictions_prong2.json\n")
    print(f"\n=== PRONG 2 CRYPTOGRAPHIC SEAL WRITTEN ===")
    print(f"SHA256: {sha}")
    print(f"UTC:    {payload['frozen_utc']}")


if __name__ == "__main__":
    main()
