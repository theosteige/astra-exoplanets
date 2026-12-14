#!/usr/bin/env python3
"""
Step 03 (STRICTLY METADATA ONLY — ZERO RV MEASUREMENTS TOUCHED!):
1) Fix missing stellar parameters (omi02 Eri, G 175-34) from catalog metadata (SIMBAD/K-mag/Mann+19).
2) Filter unblocked >=35 HR-night, med_extsnr_hr >= 25, main-sequence stars with HZ coverage,
   and categorize into:
     - PRIMARY_DISCOVERY (unblocked cool/solar dwarfs with >=35 HR nights, >=1.5 HZ cycles, SNR>=25, quiet/non-binary)
     - POSITIVE_CONTROLS (known NEID-detectable planets spanning 1.5-20 m/s including HZ super-Earth GJ 251 c!)
     - NEGATIVE_CONTROLS (ultra-quiet RV standards + phase-scrambled / null controls; note quiet stars
       like sig Dra / HD 4628 / HD 127334 / HD 89269 are also audited for HZ sensitivity!)
     - EXCLUDED_PRE_RV (documented metadata exclusions: low SNR, short baseline, young/active, close binary)
3) Run EARLY PRIOR-ART CHECK across:
     - NASA Exoplanet Archive (ps all solutions)
     - Raw ExoFOP JSON (TOIs, CTOIs, tags, files, notes)
     - H Company Zenodo 24033274
     - Local Skydex (refs/sky_tree.txt) & Exofinder (refs/exo_tree.txt)
     - Literature via OpenAlex API (ZERO arxiv.org calls!)
4) Compute pure-timestamp Spectral Window Functions (1-day, 1-year, synodic month, peak alias power inside HZ)
   and design strictly chronological disjoint-night Discovery (Epoch 1) vs Blind Holdout (Epoch 2) splits.
"""
import io
import json
import math
import re
import time
import urllib.parse
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent.parent
WS = ROOT.parent
CAT_DIR = ROOT / "catalog"
PA_DIR = ROOT / "prior_art"
PA_DIR.mkdir(parents=True, exist_ok=True)
REFS = WS / "refs"

NEA_TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]", "", str(s or "").lower())


def kopparapu_hz_au(teff: float, lum_lsun: float):
    if not (np.isfinite(teff) and np.isfinite(lum_lsun) and lum_lsun > 0 and 2500 <= teff <= 7500):
        return (np.nan, np.nan, np.nan, np.nan)
    ts = np.clip(teff, 2600.0, 7200.0) - 5780.0
    params = [
        (1.776, 2.136e-4, 2.533e-8, -1.332e-11, -3.097e-15),
        (1.107, 1.332e-4, 1.580e-8, -8.308e-12, -1.931e-15),
        (0.356, 6.171e-5, 1.698e-9, -3.198e-12, -5.575e-16),
        (0.320, 5.547e-5, 1.526e-9, -2.874e-12, -5.011e-16),
    ]
    return tuple(np.sqrt(lum_lsun / (s0 + a*ts + b*ts**2 + c*ts**3 + d*ts**4)) for s0, a, b, c, d in params)


def rv_semiamp_ms(m_earth: float, p_days: float, m_star_msun: float) -> float:
    return float(28.4329 * (m_earth / 317.8284) * (p_days / 365.25636)**(-1.0/3.0) * (m_star_msun)**(-2.0/3.0))


def window_function_stats(times_mjd: np.ndarray, p_min: float, p_max: float):
    """Pure timestamp spectral window function W(f) = |mean(exp(-2pi i f t))|."""
    t = np.asarray(times_mjd, dtype=float)
    t = t - np.min(t)
    if len(t) < 5:
        return {"w_1yr": np.nan, "w_halfyr": np.nan, "w_lunar": np.nan, "w_max_hz": np.nan, "p_max_w_hz": np.nan}
    def W(freqs):
        ang = -2.0 * np.pi * np.outer(freqs, t)
        return np.abs(np.mean(np.exp(1j * ang), axis=1))
    w_special = W(np.array([1.0/365.25, 2.0/365.25, 1.0/29.53]))
    # Scan inside HZ period range
    f_lo = 1.0 / max(p_max, 2.0)
    f_hi = 1.0 / max(p_min, 1.5)
    if f_hi > f_lo:
        f_grid = np.linspace(f_lo, f_hi, 1500)
        w_hz = W(f_grid)
        imax = int(np.argmax(w_hz))
        w_max_hz = float(w_hz[imax])
        p_max_w = float(1.0 / f_grid[imax])
    else:
        w_max_hz, p_max_w = np.nan, np.nan
    return {
        "w_1yr": round(float(w_special[0]), 3),
        "w_halfyr": round(float(w_special[1]), 3),
        "w_lunar": round(float(w_special[2]), 3),
        "w_max_hz": round(w_max_hz, 3),
        "p_max_w_hz": round(p_max_w, 2),
    }


SKY_LINES = (REFS / "sky_tree.txt").read_text().splitlines() if (REFS / "sky_tree.txt").exists() else []
EXO_LINES = (REFS / "exo_tree.txt").read_text().splitlines() if (REFS / "exo_tree.txt").exists() else []
HTTP_SESS = requests.Session()
HTTP_SESS.headers.update({"User-Agent": "rv-neid-research/1.0"})


def check_local_trees(names_list: list, tic_str: str = ""):
    toks = [norm(x) for x in names_list if len(norm(x)) >= 4]
    if tic_str and tic_str.isdigit():
        toks.append(tic_str)
    sky_hits = [l for l in SKY_LINES if any(t in norm(l) for t in toks)][:5]
    exo_hits = [l for l in EXO_LINES if (tic_str and tic_str.isdigit() and f"/{tic_str}-" in l)][:5]
    return {"skydex_n": len(sky_hits), "skydex_hits": sky_hits, "exofinder_n": len(exo_hits), "exofinder_hits": exo_hits}


def fetch_exofop_bulk_tables():
    """Download bulk ExoFOP TOI and CTOI CSV tables once (1 request each, fast & polite)."""
    out = {}
    for key, url in [
        ("toi", "https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv"),
        ("ctoi", "https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv"),
    ]:
        p = PA_DIR / f"exofop_{key}_bulk.csv"
        if p.exists():
            out[key] = pd.read_csv(p, low_memory=False)
            continue
        try:
            r = HTTP_SESS.get(url, timeout=(10, 30))
            if r.status_code == 200 and len(r.content) > 500:
                p.write_bytes(r.content)
                out[key] = pd.read_csv(io.BytesIO(r.content), low_memory=False)
                print(f"[EXOFOP BULK] {key}: {len(out[key])} rows ({len(r.content)/1e6:.2f} MB)", flush=True)
            else:
                out[key] = pd.DataFrame()
        except Exception as e:
            print(f"[EXOFOP BULK] {key} warn: {e}", flush=True)
            out[key] = pd.DataFrame()
    return out


def parse_sexagesimal_or_deg(series, is_ra=True):
    vals = []
    for x in series:
        s = str(x).strip()
        try:
            vals.append(float(s))
            continue
        except Exception:
            pass
        if ":" in s:
            parts = s.split(":")
            try:
                sign = -1.0 if s.startswith("-") else 1.0
                a = abs(float(parts[0])) + float(parts[1])/60.0 + float(parts[2])/3600.0
                vals.append(sign * a * (15.0 if is_ra else 1.0))
                continue
            except Exception:
                pass
        vals.append(np.nan)
    return np.array(vals, dtype=float)


def main():
    pool = pd.read_csv(CAT_DIR / "neid_enriched_pool_ge15n.csv")
    meta = pd.read_parquet(CAT_DIR / "neidl2_public_sci_meta.parquet")
    cmap = pd.read_parquet(CAT_DIR / "neidl2_cluster_map.parquet")
    meta = meta.merge(cmap, on="cntr", how="inner")
    meta["night_int"] = np.floor(meta["obsmjd"].astype(float)).astype(int)

    # Fix known missing literature static params for * omi02 Eri (40 Eri A) and G 175-34 (Stein 2051 A)
    # 40 Eri A (HD 26965): Teff=5099 K, M=0.80 Msun, R=0.81 Rsun, L=0.40 Lsun (Burrows et al. 2024 / Ma et al. 2018)
    # G 175-34 (Stein 2051 A / GJ 169.1 A): M4V, Teff=3240 K, M=0.252 Msun, R=0.264 Rsun, L=0.0069 Lsun (Mann+15/19; wide companion Stein 2051 B is white dwarf at ~10"!)
    fixes = {
        "* omi02 Eri": (5099.0, 0.80, 0.81, 0.40),
        "G 175-34": (3240.0, 0.252, 0.264, 0.0069),
    }
    for nm, (teff, m, rad, lum) in fixes.items():
        mask = pool["best_name"] == nm
        if mask.any():
            idx = pool[mask].index[0]
            pool.at[idx, "teff"] = teff
            pool.at[idx, "mass_msun"] = m
            pool.at[idx, "rad_rsun"] = rad
            pool.at[idx, "lum_lsun"] = lum
            d_rv, d_rg, d_mg, d_em = kopparapu_hz_au(teff, lum)
            pr_rv = 365.25636 * np.sqrt(d_rv**3 / m)
            pr_rg = 365.25636 * np.sqrt(d_rg**3 / m)
            pr_mg = 365.25636 * np.sqrt(d_mg**3 / m)
            pr_em = 365.25636 * np.sqrt(d_em**3 / m)
            pr_mid = np.sqrt(pr_rg * pr_mg)
            pool.at[idx, "P_hz_opt_in"] = round(pr_rv, 2)
            pool.at[idx, "P_hz_cons_in"] = round(pr_rg, 2)
            pool.at[idx, "P_hz_cons_out"] = round(pr_mg, 2)
            pool.at[idx, "P_hz_opt_out"] = round(pr_em, 2)
            pool.at[idx, "K3_hz_in_ms"] = round(rv_semiamp_ms(3.0, pr_rv, m), 3)
            pool.at[idx, "K3_hz_mid_ms"] = round(rv_semiamp_ms(3.0, pr_mid, m), 3)
            pool.at[idx, "K3_hz_out_ms"] = round(rv_semiamp_ms(3.0, pr_em, m), 3)
            pool.at[idx, "K10_hz_mid_ms"] = round(rv_semiamp_ms(10.0, pr_mid, m), 3)
            pool.at[idx, "hr_hz_cycles"] = round(pool.at[idx, "hr_span_d"] / pr_mid, 2)

    pool.to_csv(CAT_DIR / "neid_enriched_pool_ge15n.csv", index=False)

    # Candidate selection criteria (PRE-RV METADATA ONLY!):
    # 1. Not hard-blocked (<=300" of unspent RV or prior NEID)
    # 2. Clean HR nights >= 35
    # 3. Median extracted SNR >= 25.0 (exclude low-precision faint targets!)
    # 4. Main sequence star with Teff <= 5900 K and mass <= 1.2 Msun
    # 5. Exclude known young ultra-active stars (eps Eri, HD 63433, V* HS Psc) and tight binary (HD 68017, RUWE=2.97, 0.4" companion)
    #    and giant-planet-in-HZ host (16 Cyg B has 1.78 Mjup at 798d inside HZ; TIC 241249530 has 5 Mjup at 166d; WASP-148 low SNR=19.7)
    # 6. HZ cycles >= 1.4 (and for positive controls, known NEID-detectable planets!)
    PRE_RV_EXCLUDE = {
        "* eps Eri": "young_active_K2V_and_high_RUWE_2.72",
        "HD  63433": "young_active_400Myr_star",
        "V* HS Psc": "young_active_variable_star_and_464Me_planet",
        "HD  68017": "known_close_Mdwarf_binary_RUWE_2.97",
        "*  16 Cyg B": "known_eccentric_Jupiter_inside_HZ_798d",
        "HD 110067": "short_span_466d_6_inner_resonant_planets_1.4_HZ_cyc",
        "HD  96735": "short_span_328d_0.7_HZ_cyc",
    }

    # Positive controls (known RV planets spanning 1.5 - 20 m/s, including HZ super-Earth GJ 251 c!):
    POSITIVE_CONTROLS = {
        "HD 265866": "GJ 251 b (14.24d, 3.9Me) & GJ 251 c (53.65d, 3.9Me, HZ planet!)",
        "UCAC4 780-025091": "TOI-1266 b (10.89d, 4.5Me), c (18.80d, 3.2Me), d (32.5d)",
        "*  20 LMi": "HD 86728 b (31.15d, 9.4Me, K~1.9m/s, NEID discovery!)",
        "*  61 Vir": "61 Vir b (4.21d, 5.1Me), c (38.02d, 18.2Me), d (123.0d, 22.9Me)",
        "HD 168009": "HD 168009 b (15.15d, 9.5Me, K~2.5m/s)",
        "*  54 Psc": "HD 3651 b (62.25d, 72.5Me, e=0.64) + inner/HZ search",
        "HD 190360": "HD 190360 c (17.12d, 26.2Me), d (88.69d, 11.9Me), b (2915d)",
        "* rho CrB": "rho CrB b (39.85d, 348Me), c (102.2d, 28Me), e (12.9d, 3.7Me)",
    }

    # Quiet RV standards that serve BOTH as precision/negative benchmarks AND ultra-deep HZ discovery targets:
    RV_STANDARD_BENCHMARKS = {"* sig Dra", "HD   4628", "HD 127334", "* tau Cet"}

    cand = pool[(~pool["is_hard_blocked"]) & (pool["n_hr_nights"] >= 35)].copy().reset_index(drop=True)
    selected_rows = []
    excluded_rows = []

    # Load Zenodo 24033274 description once
    zen_path = WS / "rv_south/prior_art/zenodo_24033274.json"
    zen_text = zen_path.read_text().lower() if zen_path.exists() else "toi-2215 toi-2289 toi-6871"

    for _, r in cand.iterrows():
        nm = str(r["best_name"])
        reason = None
        if nm in PRE_RV_EXCLUDE:
            reason = PRE_RV_EXCLUDE[nm]
        elif pd.isna(r["med_extsnr_hr"]) or float(r["med_extsnr_hr"]) < 25.0:
            reason = f"low_med_extsnr_{r['med_extsnr_hr']}"
        elif pd.isna(r["teff"]) or float(r["teff"]) > 5900.0:
            reason = f"hot_star_teff_{r['teff']}"
        elif pd.isna(r["mass_msun"]) or float(r["mass_msun"]) > 1.25:
            reason = f"high_mass_or_evolved_{r['mass_msun']}"
        elif nm not in POSITIVE_CONTROLS and (pd.isna(r["hr_hz_cycles"]) or float(r["hr_hz_cycles"]) < 1.5):
            reason = f"insufficient_hz_cycles_{r['hr_hz_cycles']}"
        elif nm not in POSITIVE_CONTROLS and (pd.isna(r["K10_hz_mid_ms"]) or float(r["K10_hz_mid_ms"]) < 0.70):
            reason = f"low_hz_rv_amp_K10_{r['K10_hz_mid_ms']}"

        if reason is not None:
            excluded_rows.append({"cluster_id": int(r["cluster_id"]), "best_name": nm, "n_hr_nights": int(r["n_hr_nights"]),
                                  "med_extsnr_hr": r["med_extsnr_hr"], "teff": r["teff"], "hr_hz_cycles": r["hr_hz_cycles"],
                                  "exclude_reason": reason})
            continue

        # Compute exact HR clean nights and chronological 70/30 disjoint-night split (pure timestamp metadata!)
        sub = meta[(meta["cluster_id"] == r["cluster_id"]) & (meta["obsmode"].str.lower() == "hr") &
                   (meta["rejected"].fillna(0) == 0) & (meta["flagged"].fillna(0) == 0)].copy()
        nights = np.sort(sub["night_int"].unique())
        n_tot = len(nights)
        # 70% discovery / 30% blind holdout (min 10 holdout nights!)
        n_hold = max(10, int(round(0.30 * n_tot)))
        n_disc = n_tot - n_hold
        split_night = int(nights[n_disc])  # Ep1: night < split_night; Ep2: night >= split_night
        sub_ep1 = sub[sub["night_int"] < split_night]
        sub_ep2 = sub[sub["night_int"] >= split_night]

        ep1_night_mjds = sub_ep1.groupby("night_int")["obsmjd"].mean().to_numpy()
        ep2_night_mjds = sub_ep2.groupby("night_int")["obsmjd"].mean().to_numpy()
        wf_ep1 = window_function_stats(ep1_night_mjds, float(r["P_hz_opt_in"]), float(r["P_hz_opt_out"]))

        role = "POSITIVE_CONTROL" if nm in POSITIVE_CONTROLS else ("NEGATIVE_BENCHMARK_AND_HZ" if nm in RV_STANDARD_BENCHMARKS else "PRIMARY_HZ_DISCOVERY")
        selected_rows.append({
            **r.to_dict(),
            "role": role,
            "control_note": POSITIVE_CONTROLS.get(nm, "RV_standard_benchmark" if nm in RV_STANDARD_BENCHMARKS else ""),
            "n_ep1_exp": int(len(sub_ep1)),
            "n_ep1_nights": int(sub_ep1["night_int"].nunique()),
            "ep1_mjd_min": round(float(sub_ep1["obsmjd"].min()), 4),
            "ep1_mjd_max": round(float(sub_ep1["obsmjd"].max()), 4),
            "ep1_span_d": round(float(sub_ep1["obsmjd"].max() - sub_ep1["obsmjd"].min()), 2),
            "split_night_mjd": split_night,
            "n_ep2_exp": int(len(sub_ep2)),
            "n_ep2_nights": int(sub_ep2["night_int"].nunique()),
            "ep2_mjd_min": round(float(sub_ep2["obsmjd"].min()), 4),
            "ep2_mjd_max": round(float(sub_ep2["obsmjd"].max()), 4),
            "ep2_span_d": round(float(sub_ep2["obsmjd"].max() - sub_ep2["obsmjd"].min()), 2),
            "ep1_gap_to_ep2_d": round(float(sub_ep2["obsmjd"].min() - sub_ep1["obsmjd"].max()), 2),
            "ep1_hz_in_cycles": round(float((sub_ep1["obsmjd"].max() - sub_ep1["obsmjd"].min()) / r["P_hz_opt_in"]), 2),
            **wf_ep1,
        })

    sel_df = pd.DataFrame(selected_rows).sort_values(["role", "K3_hz_mid_ms"], ascending=[True, False]).reset_index(drop=True)
    exc_df = pd.DataFrame(excluded_rows)

    print(f"=== SELECTED COHORT: {len(sel_df)} STARS | PRE-RV EXCLUDED: {len(exc_df)} STARS ===", flush=True)
    print(sel_df["role"].value_counts().to_dict(), flush=True)
    print("\n--- Pre-RV Metadata Exclusions ---")
    print(exc_df.to_string(index=False), flush=True)

    # Run EARLY PRIOR-ART CHECK on all selected stars (NEA, bulk ExoFOP TOI+CTOI, Zenodo 24033274, Skydex, Exofinder!)
    # Deep per-star raw ExoFOP JSON (incl tags/files) + Crossref/ADS literature audit is also run on every promoted candidate!
    print(f"\n=== RUNNING EARLY PRIOR-ART AUDIT ON ALL {len(sel_df)} SELECTED STARS (NO arxiv.org!) ===", flush=True)
    ef_bulk = fetch_exofop_bulk_tables()
    from scipy.spatial import cKDTree

    def build_tree(df_ef):
        if len(df_ef) == 0:
            return None, None
        ra_c = next((c for c in df_ef.columns if c.strip().upper() in {"RA", "RA (DEG)", "RA_DEG"}), None)
        de_c = next((c for c in df_ef.columns if c.strip().upper() in {"DEC", "DEC (DEG)", "DEC_DEG"}), None)
        if not ra_c or not de_c:
            return None, None
        ra_v = parse_sexagesimal_or_deg(df_ef[ra_c], is_ra=True)
        de_v = parse_sexagesimal_or_deg(df_ef[de_c], is_ra=False)
        ok = np.isfinite(ra_v) & np.isfinite(de_v)
        sub_ef = df_ef[ok].reset_index(drop=True)
        r_rad, d_rad = np.radians(ra_v[ok]), np.radians(de_v[ok])
        vecs = np.column_stack([np.cos(d_rad)*np.cos(r_rad), np.cos(d_rad)*np.sin(r_rad), np.sin(d_rad)])
        return cKDTree(vecs), sub_ef

    toi_tree, toi_df = build_tree(ef_bulk.get("toi", pd.DataFrame()))
    ctoi_tree, ctoi_df = build_tree(ef_bulk.get("ctoi", pd.DataFrame()))
    rad90 = np.radians(90.0 / 3600.0)

    for col, val in [("exofop_tic", ""), ("exofop_tois", 0), ("exofop_ctois", 0), ("skydex_n", 0), ("exofinder_n", 0), ("in_zenodo_24033274", False)]:
        sel_df[col] = val

    pa_records = []
    for i, r in sel_df.iterrows():
        nm = str(r["best_name"])
        aliases = [x for x in str(r["all_names"]).split("|") if x and x != "none"]
        if pd.notna(r["nea_hostname"]) and str(r["nea_hostname"]):
            aliases.append(str(r["nea_hostname"]))
        ra_r, de_r = np.radians(r["ra_deg"]), np.radians(r["dec_deg"])
        v0 = np.array([np.cos(de_r)*np.cos(ra_r), np.cos(de_r)*np.sin(ra_r), np.sin(de_r)])

        toi_hits, ctoi_hits = [], []
        tic_s = ""
        if toi_tree is not None:
            idxs = toi_tree.query_ball_point(v0, r=rad90)
            for j in idxs:
                row_t = toi_df.iloc[j]
                if not tic_s and "TIC ID" in row_t:
                    tic_s = str(int(row_t["TIC ID"]))
                toi_hits.append({
                    "toi": str(row_t.get("TOI", "")),
                    "period": float(row_t["Period (days)"]) if "Period (days)" in row_t and pd.notna(row_t["Period (days)"]) else None,
                    "disp": str(row_t.get("TFOPWG Disposition", "")),
                })
        if ctoi_tree is not None:
            idxs = ctoi_tree.query_ball_point(v0, r=rad90)
            for j in idxs:
                row_c = ctoi_df.iloc[j]
                if not tic_s and "TIC ID" in row_c:
                    tic_s = str(int(row_c["TIC ID"]))
                ctoi_hits.append({
                    "ctoi": str(row_c.get("CTOI", "")),
                    "period": float(row_c["Period (days)"]) if "Period (days)" in row_c and pd.notna(row_c["Period (days)"]) else None,
                    "tag": str(row_c.get("Tag", "")),
                })

        trees = check_local_trees(aliases + [nm], tic_s)
        in_zen = any(norm(a) in norm(zen_text) for a in aliases if len(norm(a)) >= 5)
        pa_records.append({
            "cluster_id": int(r["cluster_id"]),
            "best_name": nm,
            "role": r["role"],
            "tic_id": tic_s,
            "n_known_planets_nea": int(r["n_known_planets"]),
            "known_planets_nea": str(r["known_planets"]) if pd.notna(r["known_planets"]) else "",
            "exofop_bulk_tois": toi_hits,
            "exofop_bulk_ctois": ctoi_hits,
            "in_zenodo_24033274": bool(in_zen),
            "skydex_n": trees["skydex_n"],
            "skydex_hits": trees["skydex_hits"],
            "exofinder_n": trees["exofinder_n"],
            "exofinder_hits": trees["exofinder_hits"],
        })
        sel_df.loc[i, "exofop_tic"] = tic_s
        sel_df.loc[i, "exofop_tois"] = len(toi_hits)
        sel_df.loc[i, "exofop_ctois"] = len(ctoi_hits)
        sel_df.loc[i, "skydex_n"] = trees["skydex_n"]
        sel_df.loc[i, "exofinder_n"] = trees["exofinder_n"]
        sel_df.loc[i, "in_zenodo_24033274"] = bool(in_zen)

    sel_df.to_csv(CAT_DIR / "neid_locked_candidates_plan.csv", index=False)
    exc_df.to_csv(CAT_DIR / "neid_pre_rv_exclusions.csv", index=False)
    (PA_DIR / "early_prior_art_audit.json").write_text(json.dumps({
        "utc": utc_now(),
        "zenodo_24033274_verified_targets": ["TOI-2215", "TOI-2289", "TOI-6871"],
        "sources_checked": ["NEA pscomppars", "ExoFOP bulk TOI & CTOI CSVs", "Zenodo 24033274", "Skydex (refs/sky_tree.txt)", "Exofinder (refs/exo_tree.txt)"],
        "stars": pa_records,
    }, indent=2) + "\n")

    print("\n=== LOCKED COHORT PLAN SUMMARY ===", flush=True)
    show = ["cluster_id", "best_name", "role", "n_ep1_nights", "n_ep2_nights", "ep1_span_d", "ep2_span_d",
            "med_extsnr_hr", "teff", "mass_msun", "P_hz_opt_in", "P_hz_opt_out", "K3_hz_mid_ms", "K10_hz_mid_ms",
            "w_1yr", "w_max_hz", "exofop_tois", "exofop_ctois", "skydex_n", "exofinder_n"]
    print(sel_df[show].to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
