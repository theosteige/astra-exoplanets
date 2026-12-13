#!/usr/bin/env python3
"""Prong A: Systematic GP-enhanced (celerite2 RotationTerm + white-noise) habitable-zone
RV discovery search on ALL unsearched M & K dwarfs (mass <= 0.85 Msun) with strictly
disjoint, unretrieved archival holdouts:
  - Pool A1: HARPS (ESO QI 416) / CLS / CARMENES -> Disjoint ESPRESSO (2018-2026, >=12 nights)
  - Pool A2: HARPS pre-2021 (BJD < 2459215) -> Disjoint ESO Phase 3 HARPS (2021-2026, >=15 nights)

STRICT BLINDNESS:
  - Excludes ALL 557 prior-searched stars, ALL 242 prior later_eso stars, and ALL
    rv_neon-retrieved holdout stars for novel discovery!
  - NEVER accesses ANY ESPRESSO RV or ANY post-2021 ESO HARPS RV in this script!
  - Writes lockfile rv_coord/locks/prongA_pool_lock.json and candidate table
    rv_coord/reports/prongA_discovery_peaks.csv BEFORE any novelty vetting or seal."""
import json
import math
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.stats import f as f_dist

warnings.filterwarnings("ignore")

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import rv_engine as rve

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
REPORTS = ROOT / "reports"
LOCKS = ROOT / "locks"
PRIOR = Path(__import__('os').environ['PREV'])
RV_NEON = Path(__file__).resolve().parent.parent.parent / "rv_neon"

HARPS_SPLIT_BJD = 2459215.5  # 2021-01-01 00:00 UTC (strictly separates Pool A2 discovery vs 2021-2026 holdout!)

# Recent 2024-2026 published planets on high-PM / famous stars to guarantee complete subtraction
EXTRA_KNOWN_PLANETS = {
    "Barnard": [2.3402, 3.1533, 4.1244, 6.7392],   # Gonzalez Hernandez+2024, Basant+2025
    "HD  33793": [],                                # Kapteyn's Star (known disputed/rotation 48.6d & 121.5d; check rotation!)
    "L   98-59": [2.253114, 3.6906764, 7.450729, 12.8278, 23.064],
    "G 158-27": [10.3465, 21.202],                  # GJ 1002 b, c
    "Teegarden": [4.90634, 11.416, 26.13],          # Teegarden's Star b, c, d (Dreizler+2024)
    "HD 204961": [3657.0],                          # GJ 832 b
    "CD-45  5378": [0.3219225, 11.5301, 34.369],    # GJ 367 b, c, d (Goffo+2023)
    "CD-47   399": [2.8531, 12.73],                 # GJ 3090 b, c
    "HD 156384C": [7.2004, 28.14, 91.61],           # GJ 667 C b, c, d/e/f/g
    "BD-07  4003": [3.1490, 5.3686, 12.914],        # GJ 581 e, b, c
    "HD 197481": [8.463, 18.859, 12.742],           # AU Mic b, c, d
    "HD 108236": [3.79596, 6.20345, 14.1756, 19.5917, 29.5411],
    "BD-05  5715": [1924.0, 5520.0],                # GJ 849 b, c
    "L  675-81": [695.66, 6739.0],                  # GJ 317 b, c
}


def norm_id(s: str) -> str:
    return "".join(ch for ch in str(s).lower() if ch.isalnum())


def clean_harps_qi416(df: pd.DataFrame, max_bjd: float = None) -> pd.DataFrame:
    d = df.copy()
    if max_bjd is not None:
        d = d[d["drs_bjd"] < max_bjd].copy()
    d = d[
        np.isfinite(d["drs_bjd"]) & np.isfinite(d["drs_ccf_rvc"]) & np.isfinite(d["drs_dvrms"])
        & (d["drs_dvrms"] > 0) & (d["drs_dvrms"] < 500.0)
        & (np.abs(d["drs_ccf_rvc"]) < 500.0) & (d["drs_ccf_rvc"] != 0.0)
    ].copy()
    if len(d) < 15:
        return pd.DataFrame()
    # AUDIT FIX: ESO QI 416 harps.parquet ALWAYS stores drs_ccf_rvc in km/s and drs_dvrms in m/s!
    # Do NOT use std(rv_raw) heuristic (which broke whenever a single sentinel/outlier existed!).
    d["rv_ms"] = (d["drs_ccf_rvc"].to_numpy(dtype=float) - float(d["drs_ccf_rvc"].median())) * 1000.0
    d["err_ms"] = d["drs_dvrms"].to_numpy(dtype=float)

    d["fiber"] = np.where(d["drs_bjd"] < 2457170.0, "H03", "H15")
    d["group"] = d["fiber"] + "|" + d["ins_mode"].fillna("").astype(str) + "|" + d["drs_mask"].fillna("").astype(str)
    gc = d["group"].value_counts()
    d = d[d["group"].isin(gc[gc >= 4].index)].copy()
    if len(d) < 15:
        return pd.DataFrame()

    parts = []
    for grp, g in d.groupby("group"):
        g = g.copy()
        med_e = float(g["err_ms"].median())
        g = g[g["err_ms"] <= max(20.0, 5.0 * med_e)].copy()
        if len(g) < 4:
            continue
        med0 = float(g["rv_ms"].median())
        g = g[np.abs(g["rv_ms"] - med0) <= 200.0].copy()
        for _ in range(2):
            if len(g) < 4:
                break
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
        for col, out_c in [("drs_ccf_fwhm", "ccf_fwhm"), ("drs_bis_span", "ccf_bispan"),
                           ("drs_ccf_contrast", "ccf_contrast"), ("drs_berv", "berv")]:
            vals = g[col].dropna().to_numpy()
            rec[out_c] = float(np.mean(vals)) if len(vals) else np.nan
        rows.append(rec)
    return pd.DataFrame(rows).sort_values("bjd").reset_index(drop=True)


def get_known_periods(ra: float, dec: float, star_names: list, nea: pd.DataFrame, sc_nea: SkyCoord, span: float) -> list:
    sc = SkyCoord(ra * u.deg, dec * u.deg)
    seps = sc.separation(sc_nea).arcsec
    hits = np.where(seps < 150.0)[0]
    periods = []
    for h in hits:
        p = nea.iloc[h]["pl_orbper"]
        if pd.notna(p) and float(p) > 0:
            periods.append(float(p))
    # Also match by normalized name + extra recent catalog
    joined = " ".join(str(x) for x in star_names if x)
    for key, plist in EXTRA_KNOWN_PLANETS.items():
        if norm_id(key) in norm_id(joined):
            periods.extend(plist)
    # Deduplicate periods within 1%
    out = []
    for p in sorted(periods):
        if p < 2.0 * span and not any(abs(p - q) / q < 0.01 for q in out):
            out.append(p)
    return out


def vet_discovery_peak(d: pd.DataFrame, t_ref: float, known_p: list, freq: float,
                       ll0: float, sj0: float, gp0: dict = None):
    t_rel = d["bjd"].to_numpy() - t_ref
    y = d["rv"].to_numpy()
    err = d["err"].to_numpy()
    span = float(np.ptp(t_rel))
    X0 = rve.build_X0(d, t_ref, known_p)
    om = 2.0 * np.pi * freq
    X1 = np.column_stack([X0, np.cos(om * t_rel), np.sin(om * t_rel)])
    ll1, sj1, beta1, _ = rve.fit_profile_jitter_loglik(y, err, X1)
    dlnl_jit = float(ll1 - ll0)
    a1, b1 = float(beta1[-2]), float(beta1[-1])
    K1 = math.hypot(a1, b1)

    # CCF indicator periodogram check (+- 1.5/span)
    ind_p = {}
    f_loc = np.linspace(max(1e-4, freq - 1.5 / span), freq + 1.5 / span, 21)
    for c in ["ccf_fwhm", "ccf_bispan", "ccf_contrast", "berv"]:
        if c not in d.columns:
            continue
        sub = d.dropna(subset=[c]).copy()
        vc = sub["group"].value_counts()
        sub = sub[sub["group"].isin(vc[vc >= 4].index)].copy()
        if len(sub) < sub["group"].nunique() + 8 or sub[c].std() <= 0:
            continue
        ts = sub["bjd"].to_numpy() - t_ref
        vs = sub[c].to_numpy()
        X0a = rve.build_X0(sub, t_ref, [])
        res_a = rve.vectorized_gls(ts, vs, np.ones_like(vs) * np.std(vs), X0a, f_loc, 0.0)
        if res_a is not None:
            ind_p[c] = float(f_dist.sf(float(np.max(res_a["f_stat"])), 2, res_a["nu1"]))
    min_c = min(ind_p, key=ind_p.get) if ind_p else ""
    min_p = ind_p[min_c] if min_c else 1.0

    # Linear CCF detrending
    det_cols = [c for c in ["ccf_fwhm", "ccf_bispan", "ccf_contrast"] if c in d.columns and d[c].notna().sum() >= 0.8 * len(d)]
    dlnl_det = np.nan
    if det_cols and len(d) > X0.shape[1] + len(det_cols) + 6:
        X0d = rve.build_X0(d, t_ref, known_p, extra_cols=det_cols)
        X1d = np.column_stack([X0d, np.cos(om * t_rel), np.sin(om * t_rel)])
        l0d, _, _, _ = rve.fit_profile_jitter_loglik(y, err, X0d)
        l1d, _, _, _ = rve.fit_profile_jitter_loglik(y, err, X1d)
        dlnl_det = float(l1d - l0d)

    # Full GP-reoptimized dlnL_GP (re-optimizes celerite2 RotationTerm jointly with planet!)
    dlnl_gp = np.nan
    K_gp = np.nan
    if gp0 is not None and np.isfinite(gp0["ll"]):
        try:
            gp1 = rve.fit_gp_model(t_rel, y, err, X1, p_rot_hints=(gp0["period_gp"],), maxiter=60)
            dlnl_gp = float(gp1["ll"] - gp0["ll"])
            K_gp = float(math.hypot(gp1["beta"][-2], gp1["beta"][-1]))
        except Exception:
            pass

    # Half-split coherence
    mid = len(d) // 2
    half_cos = np.nan
    if mid >= X0.shape[1] + 4 and (len(d) - mid) >= X0.shape[1] + 4:
        _, _, _, _, p1 = rve.fit_fixed_freq(t_rel[:mid], y[:mid], err[:mid], X0[:mid], freq, sj1)
        _, _, _, _, p2 = rve.fit_fixed_freq(t_rel[mid:], y[mid:], err[mid:], X0[mid:], freq, sj1)
        half_cos = float(math.cos(p1 - p2))

    # LOO-3 robustness
    idx_keep = np.argsort(np.abs(y - np.median(y)))[:-3]
    l0l, _, _, _ = rve.fit_profile_jitter_loglik(y[idx_keep], err[idx_keep], X0[idx_keep])
    l1l, _, _, _ = rve.fit_profile_jitter_loglik(y[idx_keep], err[idx_keep], X1[idx_keep])
    dlnl_loo3 = float(l1l - l0l)

    return {
        "K_ms": K1, "K_gp_ms": K_gp, "dlnl_jit": dlnl_jit, "dlnl_detrend": dlnl_det,
        "dlnl_gp": dlnl_gp, "dlnl_loo3": dlnl_loo3, "min_ccf_col": min_c,
        "min_ccf_p": min_p, "half_cos_dphi": half_cos, "sj0": sj0, "sj1": sj1,
        "win_f": rve.spectral_window(t_rel, freq),
    }


def main():
    t0 = time.time()
    eso_esp = pd.read_parquet(DATA / "eso_p3_espresso_enriched.parquet")
    eso_hp = pd.read_parquet(DATA / "eso_p3_harps_post2017_enriched.parquet")
    dace_esp = pd.read_parquet(DATA / "dace_espresso_coord_clusters.parquet")

    # Build unified, strictly UNSEARCHED Pool A (A1: HARPS->ESPRESSO, A2: HARPS pre-2021 -> HARPS 2021-2026)
    def unsearched(df):
        return df[(~df["in_prior_557"]) & (~df["in_prior_later_eso"]) & (~df["in_rv_neon_retrieved"])].copy()

    ue = unsearched(eso_esp)
    uh = unsearched(eso_hp)

    # Pool A1: mass <= 0.85, n_harps_qi416 >= 20, n_nights (ESPRESSO) >= 12
    p_a1 = ue[(ue["mass_est"] <= 0.85) & (ue["n_harps_qi416"] >= 20) & (ue["n_nights"] >= 12)].copy()
    p_a1["pool"] = "A1_HARPS_to_ESPRESSO"
    p_a1["n_esp_hold"] = p_a1["n_nights"]
    p_a1["n_harps21_hold"] = p_a1["n_eso_harps_post2017"]

    # Pool A2: mass <= 0.85, n_harps_qi416 >= 25, n_post2021 (HARPS 2021-2026) >= 15
    p_a2 = uh[(uh["mass_est"] <= 0.85) & (uh["n_harps_qi416"] >= 25) & (uh["n_post2021"] >= 15)].copy()
    p_a2["pool"] = "A2_HARPSpre21_to_HARPSpost21"
    p_a2["n_esp_hold"] = p_a2["n_eso_esp_nights"]
    p_a2["n_harps21_hold"] = p_a2["n_post2021"]

    # Combine unique stars by harps_main_id (prefer A1 tag if in both, record both holdout counts!)
    keep_c = ["harps_main_id", "eso_target", "ra_deg", "dec_deg", "mass_est", "rad_est", "teff_est",
              "p_hz_in_opt", "p_hz_in_cons", "p_hz_out_cons", "p_hz_out_opt",
              "n_harps_qi416", "n_esp_hold", "n_harps21_hold", "n_cls_nights", "n_carm_rv", "pool"]
    comb = pd.concat([p_a1[keep_c], p_a2[keep_c]], ignore_index=True)
    # Aggregate if star is in both A1 & A2
    stars = comb.groupby("harps_main_id", as_index=False).agg({
        "eso_target": "first", "ra_deg": "first", "dec_deg": "first",
        "mass_est": "first", "rad_est": "first", "teff_est": "first",
        "p_hz_in_opt": "first", "p_hz_in_cons": "first", "p_hz_out_cons": "first", "p_hz_out_opt": "first",
        "n_harps_qi416": "max", "n_esp_hold": "max", "n_harps21_hold": "max",
        "n_cls_nights": "max", "n_carm_rv": "max",
        "pool": lambda s: "+".join(sorted(set(s))),
    }).sort_values(["n_esp_hold", "n_harps21_hold"], ascending=False).reset_index(drop=True)

    # Write strict pool lockfile BEFORE reading any RVs!
    lock = {
        "pool_name": "ProngA_Unsearched_HARPS_to_ESPRESSO_and_HARPS21",
        "n_unique_stars": int(len(stars)),
        "strict_exclusions": "in_prior_557==False & in_prior_later_eso==False & in_rv_neon_retrieved==False",
        "harps_a2_split_bjd": HARPS_SPLIT_BJD,
        "stars": stars[["harps_main_id", "eso_target", "mass_est", "n_harps_qi416", "n_esp_hold", "n_harps21_hold", "pool"]].to_dict(orient="records"),
    }
    (LOCKS / "prongA_pool_lock.json").write_text(json.dumps(lock, indent=2))
    print(f"Locked Prong A pool: {len(stars)} unique unsearched M/K dwarfs (A1={len(p_a1)}, A2={len(p_a2)})", flush=True)

    # Load discovery-ONLY HARPS QI 416 table and NEA known planets
    harps = pd.read_parquet(PRIOR / "data/rv/harps.parquet", columns=[
        "main_id_simbad", "ins_mode", "drs_mask", "drs_bjd", "drs_ccf_rvc",
        "drs_dvrms", "drs_ccf_fwhm", "drs_bis_span", "drs_ccf_contrast", "drs_berv"
    ])
    nea = pd.read_parquet(RV_NEON / "data/nea_planets.parquet").dropna(subset=["ra", "dec"]).reset_index(drop=True)
    sc_nea = SkyCoord(nea["ra"].to_numpy() * u.deg, nea["dec"].to_numpy() * u.deg)

    all_peaks = []
    for idx_s, s in enumerate(stars.itertuples()):
        # If star only has HARPSpost21 holdout (no ESPRESSO holdout), strictly cut discovery at BJD < 2459215.5!
        # If star has ESPRESSO holdout, we STILL cut at BJD < 2459215.5 if it ALSO has HARPSpost21 holdout,
        # so BOTH ESPRESSO and HARPS 2021-2026 remain 100% blind holdouts!
        max_bjd = HARPS_SPLIT_BJD if s.n_harps21_hold >= 12 else None
        d = clean_harps_qi416(harps[harps["main_id_simbad"] == s.harps_main_id], max_bjd=max_bjd)
        if len(d) < 20:
            continue
        t_ref = float(d["bjd"].mean())
        t_rel = d["bjd"].to_numpy() - t_ref
        span = float(np.ptp(t_rel))
        if span < max(30.0, s.p_hz_in_opt * 1.4):
            continue

        known_p = get_known_periods(s.ra_deg, s.dec_deg, [s.harps_main_id, s.eso_target], nea, sc_nea, span)
        X0 = rve.build_X0(d, t_ref, known_p)
        if len(d) <= X0.shape[1] + 6:
            continue
        y = d["rv"].to_numpy()
        err = d["err"].to_numpy()
        ll0, sj0, _, _ = rve.fit_profile_jitter_loglik(y, err, X0)

        p_lo = max(2.0, s.p_hz_in_opt * 0.90)
        p_hi = min(s.p_hz_out_opt * 1.10, 0.85 * span)
        if p_hi <= p_lo * 1.05:
            continue
        df_step = 1.0 / (10.0 * span)
        freqs = np.arange(1.0 / p_hi, 1.0 / p_lo, df_step)

        # 1) White-noise GLS periodogram
        res_w = rve.vectorized_gls(t_rel, y, err, X0, freqs, sj0)
        if res_w is None:
            continue

        # 2) GP-whitened GLS periodogram (celerite2 RotationTerm) when n>=30 and sj0>=1.8 m/s!
        gp0 = None
        res_gp = None
        if len(d) >= 30 and sj0 >= 1.8:
            try:
                gp0 = rve.fit_gp_model(t_rel, y, err, X0, p_rot_hints=(15.0, 40.0, 90.0), maxiter=60)
                if gp0["ll"] > ll0 + 2.5:  # GP meaningfully improves null fit!
                    res_gp = rve.gp_whitened_periodogram(t_rel, y, err, X0, freqs, gp0["params"])
            except Exception:
                gp0 = None

        # Collect top candidate frequencies from BOTH white-noise GLS and GP-whitened GLS!
        cand_freqs = []
        # Top 3 white peaks
        order_w = np.argsort(res_w["dlnl_t"])[::-1]
        for ii in order_w:
            fk = float(freqs[ii])
            if any(abs(fk - fp) < 1.8 / span for fp, _ in cand_freqs):
                continue
            if res_w["dlnl_t"][ii] < 6.5:
                break
            cand_freqs.append((fk, "white"))
            if len(cand_freqs) >= 3:
                break
        # Top 2 GP-discovered peaks
        if res_gp is not None:
            order_g = np.argsort(res_gp["dlnl_gp"])[::-1]
            n_g = 0
            for ii in order_g:
                fk = float(freqs[ii])
                if any(abs(fk - fp) < 1.8 / span for fp, _ in cand_freqs):
                    continue
                if res_gp["dlnl_gp"][ii] < 7.0:
                    break
                cand_freqs.append((fk, "gp_rot"))
                n_g += 1
                if n_g >= 2:
                    break

        for fk, src_mode in cand_freqs:
            pk = 1.0 / fk
            ii = int(np.argmin(np.abs(freqs - fk)))
            zk = float(res_w["power"][ii])
            fap_hz = rve.baluev_fap(zk, float(freqs.max() - freqs.min()), span, len(d), X0.shape[1])
            vet = vet_discovery_peak(d, t_ref, known_p, fk, ll0, sj0, gp0=gp0)
            k_eff = vet["K_gp_ms"] if (src_mode == "gp_rot" and np.isfinite(vet["K_gp_ms"])) else vet["K_ms"]
            msini = rve.rv_amp_to_mearth(k_eff, pk, s.mass_est)
            kflag = rve.is_known_or_alias(pk, span, known_p)
            aflag = rve.check_common_alias(pk)
            in_opt = (s.p_hz_in_opt <= pk <= s.p_hz_out_opt)
            in_cons = (s.p_hz_in_cons <= pk <= s.p_hz_out_cons)
            rec = {
                "harps_main_id": s.harps_main_id, "eso_target": s.eso_target, "pool": s.pool,
                "ra_deg": s.ra_deg, "dec_deg": s.dec_deg, "mass": s.mass_est, "teff": s.teff_est,
                "p_hz_in_opt": s.p_hz_in_opt, "p_hz_out_opt": s.p_hz_out_opt,
                "n_disc_nights": len(d), "disc_span_d": span, "disc_bjd_max": float(d["bjd"].max()),
                "n_esp_hold": int(s.n_esp_hold), "n_harps21_hold": int(s.n_harps21_hold),
                "src_mode": src_mode, "P_cand": pk, "in_opt_hz": in_opt, "in_cons_hz": in_cons,
                "msini_me": msini, "fap_hz": fap_hz, "known_flag": kflag, "alias_flag": aflag,
                "known_p": json.dumps(known_p),
                "gp_per": gp0["period_gp"] if gp0 else np.nan,
                "gp_sig": gp0["sigma_gp"] if gp0 else np.nan,
                "gp_dlnl_null": (gp0["ll"] - ll0) if gp0 else np.nan,
                **vet,
            }
            all_peaks.append(rec)
            if in_opt and kflag == "" and aflag == "" and msini <= 10.0 and (vet["dlnl_jit"] >= 7.0 or (np.isfinite(vet["dlnl_gp"]) and vet["dlnl_gp"] >= 7.0)):
                print(
                    f"  [{src_mode:6s}] {s.harps_main_id:14s} ({s.eso_target:12s}) n={len(d):3d} H_esp={s.n_esp_hold:3d} H21={s.n_harps21_hold:3d} "
                    f"| P={pk:7.2f}d ({'CONS' if in_cons else 'OPT '}) M={msini:4.2f}Me K={k_eff:4.2f} "
                    f"| dlnL_w={vet['dlnl_jit']:5.1f} det={vet['dlnl_detrend']:5.1f} GP={vet['dlnl_gp']:5.1f} loo3={vet['dlnl_loo3']:5.1f} "
                    f"| ccf_p={vet['min_ccf_p']:.4f}({vet['min_ccf_col']}) cos={vet['half_cos_dphi']:+.2f}",
                    flush=True,
                )

    df_out = pd.DataFrame(all_peaks)
    if len(df_out):
        df_out["score"] = np.nanmax(np.column_stack([df_out["dlnl_jit"].fillna(0), df_out["dlnl_gp"].fillna(0)]), axis=1)
        df_out = df_out.sort_values("score", ascending=False).reset_index(drop=True)
    df_out.to_csv(REPORTS / "prongA_discovery_peaks.csv", index=False)
    print(f"\nProng A discovery finished in {time.time()-t0:.1f}s -> {len(df_out)} HZ peaks across {len(stars)} unsearched M/K dwarfs!", flush=True)


if __name__ == "__main__":
    main()
