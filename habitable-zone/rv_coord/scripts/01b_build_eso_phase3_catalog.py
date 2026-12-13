#!/usr/bin/env python3
"""Step 1b: Strictly METADATA-ONLY complete ESO Phase 3 public inventory for:
  1) ESPRESSO (all 25,667 public spectra through 2026-04, catching 2024-2026 beyond DACE!)
  2) HARPS post-2017 (all 100,943 public spectra MJD >= 57754 through 2026-12!)
Coordinate-clusters both, merges with DACE ESPRESSO catalog, Gaia nearby, ESO QI 416 HARPS,
CARMENES DR1, CLS, NEA, and strict prior-accessed exclusion ledger.
ZERO RV values retrieved here."""
import io
import time
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.spatial import cKDTree

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module
s01 = import_module("01_build_dace_coord_catalog")

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
REPORTS = ROOT / "reports"
PRIOR = Path(__import__('os').environ['PREV'])
RV_NEON = Path(__file__).resolve().parent.parent.parent / "rv_neon"
ESO_TAP = "https://archive.eso.org/tap_obs/sync"


def eso_tap_csv(query: str, timeout: int = 120) -> pd.DataFrame:
    r = requests.post(
        ESO_TAP,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "MAXREC": "200000", "QUERY": query},
        timeout=timeout,
    )
    r.raise_for_status()
    return pd.read_csv(io.BytesIO(r.content), low_memory=False)


def fetch_eso_espresso_meta() -> pd.DataFrame:
    out = DATA / "eso_p3_espresso_meta.parquet"
    if out.exists():
        df = pd.read_parquet(out)
        if len(df) >= 25000:
            print(f"Loaded cached {out}: {len(df)} rows", flush=True)
            return df
    t0 = time.time()
    frames = []
    for m0 in range(58350, 61500, 365):
        m1 = m0 + 365
        q = (
            "SELECT target_name, s_ra, s_dec, t_min, t_exptime, obs_release_date, obs_publisher_did "
            "FROM ivoa.ObsCore "
            "WHERE instrument_name = 'ESPRESSO' AND dataproduct_type = 'spectrum' AND calib_level >= 2 "
            f"AND t_min >= {m0} AND t_min < {m1} "
            "AND (obs_release_date IS NULL OR obs_release_date <= '2026-12-13')"
        )
        sub = eso_tap_csv(q, timeout=120)
        if len(sub):
            frames.append(sub)
    df = pd.concat(frames, ignore_index=True).drop_duplicates(subset=["obs_publisher_did"])
    df.to_parquet(out, index=False)
    print(f"Fetched COMPLETE ESO Phase 3 ESPRESSO metadata: {len(df)} rows in {time.time()-t0:.1f}s (MJD {df['t_min'].min():.1f}..{df['t_min'].max():.1f})", flush=True)
    return df


def fetch_eso_harps_post2017_meta() -> pd.DataFrame:
    out = DATA / "eso_p3_harps_post2017_meta.parquet"
    if out.exists():
        df = pd.read_parquet(out)
        if len(df) >= 100000:
            print(f"Loaded cached {out}: {len(df)} rows", flush=True)
            return df
    t0 = time.time()
    frames = []
    for m0 in range(57754, 61500, 365):
        m1 = m0 + 365
        q = (
            "SELECT target_name, s_ra, s_dec, t_min, t_exptime, obs_release_date, obs_publisher_did "
            "FROM ivoa.ObsCore "
            "WHERE instrument_name = 'HARPS' AND dataproduct_type = 'spectrum' AND calib_level >= 2 "
            f"AND t_min >= {m0} AND t_min < {m1} "
            "AND (obs_release_date IS NULL OR obs_release_date <= '2026-12-13')"
        )
        sub = eso_tap_csv(q, timeout=120)
        print(f"  ESO P3 HARPS [{m0},{m1}): {len(sub)} rows", flush=True)
        if len(sub):
            frames.append(sub)
    df = pd.concat(frames, ignore_index=True).drop_duplicates(subset=["obs_publisher_did"])
    df.to_parquet(out, index=False)
    print(f"Fetched COMPLETE ESO Phase 3 HARPS post-2017 metadata: {len(df)} rows in {time.time()-t0:.1f}s", flush=True)
    return df


def cluster_eso_table(df: pd.DataFrame, min_nights: int = 8, mjd_floor: float = 0.0) -> pd.DataFrame:
    d = df[np.isfinite(df["s_ra"]) & np.isfinite(df["s_dec"]) & np.isfinite(df["t_min"])].copy()
    d = d[d["t_min"] >= mjd_floor].copy()
    d["night"] = np.floor(d["t_min"] + 0.5).astype(np.int64)
    d["ra_r"] = np.round(d["s_ra"], 3)
    d["dec_r"] = np.round(d["s_dec"], 3)
    pts = d[["ra_r", "dec_r"]].drop_duplicates().reset_index(drop=True)
    pts["cid"] = s01.cluster_sky_coords(pts["ra_r"].to_numpy(), pts["dec_r"].to_numpy(), radius_arcsec=60.0)
    d = d.merge(pts, on=["ra_r", "dec_r"], how="left")

    rows = []
    for cid, g in d.groupby("cid"):
        nn = int(g["night"].nunique())
        if nn < min_nights:
            continue
        ra_m = float(g["s_ra"].median())
        dec_m = float(g["s_dec"].median())
        cosd = max(np.cos(np.deg2rad(dec_m)), 0.1)
        if float(np.max(np.hypot((g["s_ra"] - ra_m) * cosd, g["s_dec"] - dec_m))) > 0.05:
            continue
        tn = g["target_name"].fillna("").astype(str).str.strip()
        tn_m = str(tn[tn != ""].mode().iloc[0]) if len(tn[tn != ""]) else ""
        nights_sorted = np.sort(g["night"].unique())
        n_post2024 = int(np.sum(nights_sorted >= 60310))  # >= 2024-01-01
        n_post2021 = int(np.sum(nights_sorted >= 59215))  # >= 2021-01-01
        rows.append({
            "eso_cid": int(cid),
            "eso_target": tn_m,
            "ra_deg": ra_m,
            "dec_deg": dec_m,
            "n_spec": int(len(g)),
            "n_nights": nn,
            "n_post2021": n_post2021,
            "n_post2024": n_post2024,
            "mjd_min": float(g["t_min"].min()),
            "mjd_max": float(g["t_min"].max()),
            "span_d": float(g["t_min"].max() - g["t_min"].min()),
        })
    return pd.DataFrame(rows).sort_values("n_nights", ascending=False).reset_index(drop=True)


def main():
    esp_raw = fetch_eso_espresso_meta()
    esp_cl = cluster_eso_table(esp_raw, min_nights=8, mjd_floor=58390.0)
    print(f"ESO Phase 3 ESPRESSO clusters (>=8 nights): {len(esp_cl)} (with >=10 post-2024 nights: {(esp_cl['n_post2024']>=10).sum()})", flush=True)

    harps_raw = fetch_eso_harps_post2017_meta()
    harps_cl = cluster_eso_table(harps_raw, min_nights=10, mjd_floor=57754.0)
    print(f"ESO Phase 3 HARPS post-2017 clusters (>=10 nights): {len(harps_cl)} (with >=20 nights: {(harps_cl['n_nights']>=20).sum()})", flush=True)

    # Enrich ESO ESPRESSO clusters via s01's full catalog + audit pipeline!
    esp_cl["target_name"] = esp_cl["eso_target"]
    esp_cl["is_anonymous"] = False
    esp_cl["target_catname"] = esp_cl["eso_target"]
    esp_cl["n_esp_nights"] = esp_cl["n_nights"]
    esp_cl["esp_span_d"] = esp_cl["span_d"]
    esp_cl["sp_type_dace"] = ""
    esp_cl["mag_v_dace"] = np.nan
    esp_full = s01.enrich_and_audit(esp_cl)

    # Cross-match ESO Phase 3 ESPRESSO against DACE ESPRESSO to see BRAND NEW 2024-2026 ESPRESSO targets!
    dace_cl = pd.read_parquet(DATA / "dace_espresso_coord_clusters.parquet")
    sc_e = SkyCoord(esp_full["ra_deg"].to_numpy() * u.deg, esp_full["dec_deg"].to_numpy() * u.deg)
    sc_d = SkyCoord(dace_cl["ra_deg"].to_numpy() * u.deg, dace_cl["dec_deg"].to_numpy() * u.deg)
    idx, sep, _ = sc_e.match_to_catalog_sky(sc_d)
    esp_full["n_dace_esp_nights"] = [int(dace_cl.iloc[j]["n_esp_nights"]) if s < 60.0 else 0 for j, s in zip(idx, sep.arcsec)]
    esp_full["dace_esp_mjd_max"] = [float(dace_cl.iloc[j]["esp_mjd_max"]) if s < 60.0 else np.nan for j, s in zip(idx, sep.arcsec)]

    # Cross-match ESO Phase 3 HARPS post-2017 counts onto ESO ESPRESSO clusters too!
    sc_hp = SkyCoord(harps_cl["ra_deg"].to_numpy() * u.deg, harps_cl["dec_deg"].to_numpy() * u.deg)
    idx, sep, _ = sc_e.match_to_catalog_sky(sc_hp)
    esp_full["n_eso_harps_post2017"] = [int(harps_cl.iloc[j]["n_nights"]) if s < 60.0 else 0 for j, s in zip(idx, sep.arcsec)]
    esp_full.to_parquet(DATA / "eso_p3_espresso_enriched.parquet", index=False)
    esp_full.to_csv(REPORTS / "eso_p3_espresso_inventory.csv", index=False)

    # Also build the UNSEARCHED HARPS QI416 (2003-2016) -> ESO Phase 3 HARPS (2017-2026) population!
    harps_cl["target_name"] = harps_cl["eso_target"]
    harps_cl["is_anonymous"] = False
    harps_cl["target_catname"] = harps_cl["eso_target"]
    harps_cl["n_esp_nights"] = 0
    harps_cl["esp_span_d"] = 0.0
    harps_cl["sp_type_dace"] = ""
    harps_cl["mag_v_dace"] = np.nan
    harps_full = s01.enrich_and_audit(harps_cl)
    # Add ESO ESPRESSO counts onto HARPS post-2017 clusters
    idx, sep, _ = SkyCoord(harps_full["ra_deg"].to_numpy()*u.deg, harps_full["dec_deg"].to_numpy()*u.deg).match_to_catalog_sky(sc_e)
    harps_full["n_eso_esp_nights"] = [int(esp_full.iloc[j]["n_nights"]) if s < 60.0 else 0 for j, s in zip(idx, sep.arcsec)]
    harps_full.to_parquet(DATA / "eso_p3_harps_post2017_enriched.parquet", index=False)

    # Report brand-new discoveries of available pools!
    u_esp = esp_full[(~esp_full["in_prior_557"]) & (~esp_full["in_prior_later_eso"]) & (~esp_full["in_rv_neon_retrieved"])]
    new_in_eso = u_esp[(u_esp["mass_est"] <= 0.85) & (u_esp["n_nights"] >= 15) & (u_esp["n_nights"] > u_esp["n_dace_esp_nights"] + 10)]
    print(f"\n=== ESO PHASE 3 ESPRESSO STARS WITH >=10 NEW NIGHTS BEYOND DACE (unsearched M/K, mass<=0.85): {len(new_in_eso)} ===", flush=True)
    if len(new_in_eso):
        print(new_in_eso[["eso_target", "mass_est", "teff_est", "n_dace_esp_nights", "n_nights", "n_post2024", "n_harps_qi416", "n_eso_harps_post2017", "n_carm_rv", "n_nea_planets", "mjd_max"]].head(35).to_string(index=False), flush=True)

    # Report unsearched M/K dwarfs with >=25 HARPS QI416 (2003-2016) AND >=20 ESO P3 HARPS (2017-2026)
    u_hp = harps_full[(~harps_full["in_prior_557"]) & (~harps_full["in_prior_later_eso"]) & (~harps_full["in_rv_neon_retrieved"])]
    pop_h2h = u_hp[(u_hp["mass_est"] <= 0.85) & (u_hp["n_harps_qi416"] >= 25) & (u_hp["n_nights"] >= 20)]
    print(f"\n=== POPULATION 3: UNSEARCHED M/K DWARFS WITH >=25 HARPS(2003-2016) + >=20 HARPS(2017-2026): {len(pop_h2h)} ===", flush=True)
    if len(pop_h2h):
        print(pop_h2h[["eso_target", "harps_main_id", "mass_est", "teff_est", "p_hz_in_opt", "p_hz_out_opt", "n_harps_qi416", "n_nights", "n_eso_esp_nights", "n_carm_rv", "n_nea_planets", "mjd_max"]].head(40).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
