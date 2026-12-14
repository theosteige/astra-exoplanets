#!/usr/bin/env python3
"""
Fast, polite batched Gaia DR4 static catalog cross-match for high-yield speckle/AO surveys.
Uses:
  (1) Direct source_id IN (...) lookup for surveys providing Gaia IDs (POKEMON, Lamman+ 2020)
  (2) Batched 20-cone OR CONTAINS queries for all other high-yield faint/red/K2/Kepler/TESS surveys
  (3) Single source_id IN (...) lookup on gaiadr4.all_source_flags
Static metadata ONLY (no time series, no EPIC 211904757).
"""
import io
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

OUT_ROOT = Path(__file__).resolve().parent
CAT_DIR = OUT_ROOT / "catalogs"
FORBIDDEN_SIDS = {660995883467817472}
TAP_URL = "https://gea.esac.esa.int/tap-server/tap/sync"

SELECT_COLS = """
  g.source_id, g.ra, g.dec,
  g.phot_g_mean_mag, g.bp_rp, g.phot_bp_mean_mag, g.phot_rp_mean_mag,
  g.parallax, g.parallax_error, g.pmra, g.pmdec, g.ruwe,
  g.astrometric_excess_noise,
  g.ipd_gof_harmonic_amplitude, g.ipd_gof_harmonic_phase,
  g.ipd_frac_multi_peak, g.ipd_frac_odd_win,
  g.astrometric_matched_transits, g.visibility_periods_used,
  g.phot_g_n_obs
"""

HIGH_YIELD_SURVEYS = {
    "Clark2024_POKEMON",
    "Vrijmoet2022_SOAR",
    "Lamman2020_RoboAO",
    "Colton2021_KOI",
    "Furlan2017_KFOP",
    "Kraus2016_NIRC2",
    "Ziegler2017_RoboAO",
    "Baranec2016_RoboAO",
    "Baranec2016_NIRC2",
    "Ziegler2020_SOAR_TESS",
    "Ziegler2021_SOAR_TESS",
    "Howell2021_NESSI_TESS",
    "Lester2021_Gemini_TESS",
}


def query_tap(sess: requests.Session, adql: str, timeout: int = 90) -> pd.DataFrame:
    r = sess.post(
        TAP_URL,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
        timeout=timeout,
    )
    if r.status_code != 200:
        raise RuntimeError(f"TAP HTTP {r.status_code}: {r.text[:400]}")
    return pd.read_csv(io.BytesIO(r.content))


def extract_kp(notes_series):
    for s in notes_series.dropna():
        m = re.search(r"Kp=([0-9.]+)", str(s))
        if m:
            return float(m.group(1))
    return np.nan


def main():
    df = pd.read_csv(CAT_DIR / "ground_speckle_ao_raw.csv", low_memory=False)
    print("Raw rows by survey:")
    print(df["survey"].value_counts().to_string())

    # Filter to high-yield faint/red/exoplanet-FOP surveys (excluding bright HIP-only Tokovinin/Horch for now;
    # we can always add Horch if needed, though Horch is mostly bright HIP/WDS stars)
    sub_raw = df[df["survey"].isin(HIGH_YIELD_SURVEYS)].copy()

    # Build system summary
    sys_rows = []
    for sid, grp in sub_raw.groupby("sys_id"):
        ghs = [
            int(float(x))
            for x in grp["gaia_hint"].dropna().unique()
            if str(x).strip() not in ("", "--", "nan") and str(x).strip().replace(".", "").isdigit()
        ]
        kp = extract_kp(grp["notes"])
        sys_rows.append(
            {
                "sys_id": int(sid),
                "ra_deg": float(grp["ra_deg"].median()),
                "dec_deg": float(grp["dec_deg"].median()),
                "n_meas": int(len(grp)),
                "n_surveys": int(grp["survey"].nunique()),
                "surveys": ";".join(sorted(set(grp["survey"]))),
                "names": ";".join(sorted(set(grp["target_name"].astype(str)))[:3]),
                "sep_med": float(grp["sep_arcsec"].median()),
                "dmag_med": float(grp["dmag"].median()) if grp["dmag"].notna().any() else np.nan,
                "ep_min": float(grp["epoch_yr"].min()) if grp["epoch_yr"].notna().any() else np.nan,
                "ep_max": float(grp["epoch_yr"].max()) if grp["epoch_yr"].notna().any() else np.nan,
                "gaia_hint": ghs[0] if ghs else None,
                "kp_hint": kp,
            }
        )
    sys_df = pd.DataFrame(sys_rows)
    # Pre-filter known bright KOIs (Kp < 12.5 or Kp > 16.5) to save TAP queries
    before_kp = len(sys_df)
    sys_df = sys_df[
        sys_df["kp_hint"].isna() | sys_df["kp_hint"].between(12.5, 16.5)
    ].copy().reset_index(drop=True)
    print(f"\nHigh-yield systems: {before_kp} -> {len(sys_df)} after Kp 12.5-16.5 pre-filter", flush=True)

    sess = requests.Session()
    sess.headers["User-Agent"] = "cal211-research/1.0 (single-threaded polite archival client)"

    all_g = []

    # 1. Direct source_id lookup for systems with gaia_hint
    hint_sids = sorted(sys_df["gaia_hint"].dropna().astype(int).unique().tolist())
    print(f"Step 1: Direct source_id IN lookup for {len(hint_sids)} systems with Gaia ID hints...", flush=True)
    if hint_sids:
        for i in range(0, len(hint_sids), 250):
            chunk = ",".join(str(x) for x in hint_sids[i : i + 250])
            q = f"SELECT {SELECT_COLS} FROM gaiadr4.gaia_source AS g WHERE g.source_id IN ({chunk})"
            time.sleep(0.3)
            cdf = query_tap(sess, q)
            all_g.append(cdf)
            print(f"  source_id batch {i}: {len(cdf)} matched directly in GDR4", flush=True)

    # 2. Spatial OR-CONTAINS lookup for systems without direct GDR4 hit
    matched_hints = set(pd.concat(all_g)["source_id"].astype(int)) if all_g else set()
    need_cone = sys_df[~sys_df["gaia_hint"].isin(matched_hints)].reset_index(drop=True)
    print(f"Step 2: Batched spatial OR-CONTAINS for {len(need_cone)} remaining systems (20/query)...", flush=True)
    batch_sz = 20
    for i in range(0, len(need_cone), batch_sz):
        sub = need_cone.iloc[i : i + batch_sz]
        conds = [
            f"1=CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', {r.ra_deg:.6f}, {r.dec_deg:.6f}, 0.0028))"
            for r in sub.itertuples()
        ]
        q = f"SELECT {SELECT_COLS} FROM gaiadr4.gaia_source AS g WHERE (" + " OR ".join(conds) + ") AND g.phot_g_mean_mag BETWEEN 12.8 AND 16.3"
        time.sleep(0.35)
        try:
            cdf = query_tap(sess, q, timeout=90)
            all_g.append(cdf)
            if (i // batch_sz) % 5 == 0 or i + batch_sz >= len(need_cone):
                print(f"  cone batch {i:4d}-{i+len(sub)-1:4d}: +{len(cdf)} GDR4 rows", flush=True)
        except Exception as e:
            print(f"  cone batch {i} ERR: {e} — retrying in 2 sub-batches of 10", flush=True)
            for j in range(0, len(sub), 10):
                sub2 = sub.iloc[j : j + 10]
                conds2 = [
                    f"1=CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', {r.ra_deg:.6f}, {r.dec_deg:.6f}, 0.0028))"
                    for r in sub2.itertuples()
                ]
                q2 = f"SELECT {SELECT_COLS} FROM gaiadr4.gaia_source AS g WHERE (" + " OR ".join(conds2) + ") AND g.phot_g_mean_mag BETWEEN 12.8 AND 16.3"
                time.sleep(0.5)
                all_g.append(query_tap(sess, q2, timeout=90))

    gdf = pd.concat(all_g, ignore_index=True).drop_duplicates("source_id")
    gdf = gdf[~gdf["source_id"].isin(FORBIDDEN_SIDS)].copy()
    print(f"Unique GDR4 candidate stars retrieved: {len(gdf)}", flush=True)

    # 3. Fetch gaiadr4.all_source_flags for all retrieved source_ids in G=12.8-16.3
    gdf_rng = gdf[gdf["phot_g_mean_mag"].between(12.8, 16.3)].copy()
    sids = sorted(gdf_rng["source_id"].astype(int).unique().tolist())
    print(f"Step 3: Fetching all_source_flags for {len(sids)} stars in G=12.8-16.3...", flush=True)
    fchunks = []
    for i in range(0, len(sids), 350):
        chunk = ",".join(str(x) for x in sids[i : i + 350])
        q = f"SELECT source_id, non_single_star, has_epoch_image, has_epoch_astrometry, has_residual_image FROM gaiadr4.all_source_flags WHERE source_id IN ({chunk})"
        time.sleep(0.3)
        fchunks.append(query_tap(sess, q))
    fdf = pd.concat(fchunks, ignore_index=True) if fchunks else pd.DataFrame()
    gdf_rng = gdf_rng.merge(fdf, on="source_id", how="left")
    gdf_rng.to_csv(CAT_DIR / "gdr4_pool_raw.csv", index=False)

    # 4. Match each sys_df row to nearest GDR4 star (checking both J2017.5 and PM-propagated J2000!)
    g_ra = gdf_rng["ra"].values
    g_dec = gdf_rng["dec"].values
    g_pmra = gdf_rng["pmra"].fillna(0.0).values
    g_pmdec = gdf_rng["pmdec"].fillna(0.0).values
    cosd = np.cos(np.deg2rad(g_dec))
    g_ra2000 = g_ra - (g_pmra * 17.5 / 3.6e6) / cosd
    g_dec2000 = g_dec - (g_pmdec * 17.5 / 3.6e6)

    matched_rows = []
    for r in sys_df.itertuples():
        # Check direct gaia_hint match first
        d1 = np.hypot((g_ra - r.ra_deg) * np.cos(np.deg2rad(r.dec_deg)), g_dec - r.dec_deg) * 3600.0
        d2 = np.hypot((g_ra2000 - r.ra_deg) * np.cos(np.deg2rad(r.dec_deg)), g_dec2000 - r.dec_deg) * 3600.0
        dmin = np.minimum(d1, d2)
        idx = int(np.argmin(dmin))
        if dmin[idx] < 2.5:
            grow = gdf_rng.iloc[idx].to_dict()
            # Also count if a second Gaia DR4 star exists within 2.5" of this primary!
            d_self = np.hypot((g_ra - grow["ra"]) * np.cos(np.deg2rad(grow["dec"])), g_dec - grow["dec"]) * 3600.0
            n_g_close = int(np.sum((d_self > 0.01) & (d_self < 2.5)))
            rec = r._asdict()
            rec.pop("Index", None)
            rec.update(grow)
            rec["xmatch_best_arcsec"] = round(float(dmin[idx]), 4)
            rec["xmatch_j2017_arcsec"] = round(float(d1[idx]), 4)
            rec["xmatch_j2000_arcsec"] = round(float(d2[idx]), 4)
            rec["n_gdr4_neighbors_2p5arcsec_in_pool"] = n_g_close
            matched_rows.append(rec)

    mdf = pd.DataFrame(matched_rows)
    mdf_all = mdf[mdf["phot_g_mean_mag"].between(13.1, 15.95)].copy()
    mdf_all.to_csv(CAT_DIR / "gdr4_matched_all_G13p1_15p95.csv", index=False)

    good = mdf_all[mdf_all["has_epoch_image"] == True].copy()
    good.to_csv(CAT_DIR / "gdr4_matched_candidates.csv", index=False)

    print(f"\n=== FINAL CROSS-MATCH SUMMARY ===")
    print(f"Matched systems in G=13.1-15.95: {len(mdf_all)}")
    print("  has_epoch_image counts:", mdf_all["has_epoch_image"].value_counts(dropna=False).to_dict())
    print(f"  With has_epoch_image=True: {len(good)}")
    print(f"  Red (bp_rp >= 1.5): {(good['bp_rp'] >= 1.5).sum()}, Very red (bp_rp >= 2.0): {(good['bp_rp'] >= 2.0).sum()}")
    print(f"  Key zone (sep 0.08-0.25\" & dmag 1-5): {((good['sep_med'].between(0.08, 0.25)) & (good['dmag_med'].between(1.0, 5.0))).sum()}")
    print(f"  Key zone & red (bp_rp >= 1.5): {((good['sep_med'].between(0.08, 0.25)) & (good['dmag_med'].between(1.0, 5.0)) & (good['bp_rp'] >= 1.5)).sum()}")
    print(f"  Multi-meas (>=2 ground meas): {(good['n_meas'] >= 2).sum()}")
    print(f"  Zero odd windows (ipd_frac_odd_win == 0): {(good['ipd_frac_odd_win'] == 0).sum()}")
    print("\nBreakdown by surveys (top 15 combinations):")
    print(good["surveys"].value_counts().head(15).to_string())


if __name__ == "__main__":
    main()
