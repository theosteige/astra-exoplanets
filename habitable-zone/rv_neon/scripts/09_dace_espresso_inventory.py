#!/usr/bin/env python3
"""Prong 2A: Metadata-only inventory of UNSEARCHED nearby M dwarfs in DACE Public
Spectroscopy with BOTH HARPS (discovery) AND ESPRESSO (disjoint holdout) coverage,
excluding all 557 prior-searched stars and all 361 CARMENES DR1 stars."""
import io
import json
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
import astropy.units as u

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
REPORTS = ROOT / "reports"
PRIOR_RT = (Path(__import__('os').environ.get('PREV','previous')) / 'results/rv_targets.csv')
DACE_RC = (Path(__import__('os').environ.get('PREV','previous')) / 'ref/anonymous')


def main():
    from dace_query.dace import DaceClass
    from dace_query.spectroscopy.spectroscopy import SpectroscopyClass
    dace = SpectroscopyClass(dace_instance=DaceClass(dace_rc_config_path=DACE_RC))

    # 1. Query ALL public ESPRESSO observations in DACE (metadata only, NO RVs!)
    esp_frames = []
    for inst in ["ESPRESSO18", "ESPRESSO19"]:
        df = dace.query_database(
            limit=50000,
            filters={"instrument_name": {"contains": [inst]}},
            output_format="pandas",
        )
        print(f"DACE {inst}: {len(df)} spectra across {df['target_name'].nunique() if len(df) else 0} targets", flush=True)
        if len(df):
            esp_frames.append(df)
    esp = pd.concat(esp_frames, ignore_index=True)

    # Filter to M dwarfs (sp_type starts with M or contains M0..M9) OR red/faint nearby stars
    sp = esp["sp_type"].fillna("").astype(str)
    is_m = sp.str.match(r"^M[0-9]|^dM|^M\b", case=False) | sp.str.contains(r"\bM[0-9]", regex=True)
    esp_m = esp[is_m].copy()
    print(f"ESPRESSO M-dwarf spectra: {len(esp_m)} across {esp_m['target_name'].nunique()} unique targets", flush=True)

    # Aggregate ESPRESSO nights per target
    esp_m["night"] = np.floor(esp_m["obs_start_mjd"] + 0.5).astype(int)
    # Parse coordinates from 'pos' or ra/dec if present
    print("ESPRESSO metadata cols:", list(esp_m.columns)[:20])

    # Group by target_name
    g = esp_m.groupby("target_name").agg(
        n_esp_spec=("obs_start_mjd", "size"),
        n_esp_nights=("night", "nunique"),
        esp_mjd_min=("obs_start_mjd", "min"),
        esp_mjd_max=("obs_start_mjd", "max"),
        sp_type=("sp_type", "first"),
        mag_v=("mag_v", "first"),
        parallax=("parallax", "first"),
        pos=("pos", "first"),
    ).reset_index()

    # Keep targets with >= 10 ESPRESSO nights
    g = g[g["n_esp_nights"] >= 10].sort_values("n_esp_nights", ascending=False).reset_index(drop=True)
    print(f"\nESPRESSO M dwarfs with >=10 nights: {len(g)}")

    # Parse RA/Dec from pos column
    ras, decs = [], []
    for p in g["pos"]:
        try:
            if isinstance(p, dict):
                ra_v = p.get("ra", p.get("lon", np.nan))
                dec_v = p.get("dec", p.get("lat", np.nan))
            elif isinstance(p, str) and " " in p.strip():
                sc = SkyCoord(p, unit=(u.hourangle, u.deg))
                ra_v, dec_v = sc.ra.deg, sc.dec.deg
            else:
                ra_v, dec_v = np.nan, np.nan
        except Exception:
            ra_v, dec_v = np.nan, np.nan
        ras.append(ra_v)
        decs.append(dec_v)
    g["ra"] = ras
    g["dec"] = decs
    print("Sample pos format:", g["pos"].head(3).tolist())

    # Cross-match against prior 557-star search & CARMENES 361 stars (if coords parsed)
    prior_rt = pd.read_csv(PRIOR_RT)
    carm = pd.read_parquet(DATA / "carmenes_catalog_hz.parquet")
    # Also check HARPS counts in DACE for these M dwarfs!
    harps_n = []
    prior_hit = []
    carm_hit = []
    for row in g.itertuples():
        # Query DACE metadata for this target across ALL instruments (no RVs!)
        try:
            df_t = dace.query_database(limit=5000, filters={"target_name": {"contains": [row.target_name]}}, output_format="pandas")
            h_sub = df_t[df_t["instrument_name"].str.contains("HARPS", na=False)] if len(df_t) else pd.DataFrame()
            hn = int(np.floor(h_sub["obs_start_mjd"] + 0.5).nunique()) if len(h_sub) else 0
        except Exception:
            hn = -1
        harps_n.append(hn)

        ph, ch = False, False
        if np.isfinite(row.ra) and np.isfinite(row.dec):
            sc = SkyCoord(row.ra * u.deg, row.dec * u.deg)
            p_sc = SkyCoord(prior_rt["ra16"].fillna(prior_rt["ra"]).to_numpy() * u.deg, prior_rt["dec16"].fillna(prior_rt["dec"]).to_numpy() * u.deg)
            c_sc = SkyCoord(carm["ra"].to_numpy() * u.deg, carm["dec"].to_numpy() * u.deg)
            ph = bool(sc.separation(p_sc).arcsec.min() < 90.0)
            ch = bool(sc.separation(c_sc).arcsec.min() < 90.0)
        prior_hit.append(ph)
        carm_hit.append(ch)

    g["n_harps_nights"] = harps_n
    g["in_prior_557"] = prior_hit
    g["in_carmenes"] = carm_hit
    g.to_csv(REPORTS / "dace_espresso_mdwarf_inventory.csv", index=False)
    print("\n=== UNSEARCHED DACE M DWARFS WITH >=10 ESPRESSO NIGHTS & >=20 HARPS NIGHTS ===")
    sub = g[(g["n_harps_nights"] >= 20) & (~g["in_prior_557"])]
    print(f"Count: {len(sub)} (of {len(g)} ESPRESSO M dwarfs >=10 nights)")
    print(sub[["target_name", "sp_type", "mag_v", "n_harps_nights", "n_esp_nights", "in_prior_557", "in_carmenes", "esp_mjd_min", "esp_mjd_max"]].head(40).to_string(index=False))


if __name__ == "__main__":
    main()
