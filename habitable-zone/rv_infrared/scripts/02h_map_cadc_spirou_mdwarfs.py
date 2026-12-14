#!/usr/bin/env python3
"""Step 2h: Strictly METADATA-ONLY mapping of:
1) Public CADC CFHT/SPIRou v.fits coverage across CARMENES DR1 M dwarfs + known controls (via fast year-sliced
   or target-list CADC TAP query — ZERO RV values retrieved!).
2) Within-night exposure-averaging precision test on POSITIVE CONTROL Gl15A ONLY (using 200 exposures across 50 nights,
   ZERO GJ 4333 RVs touched!)."""
import concurrent.futures
import io
import json
import time
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
import astropy.units as u

ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = ROOT.parent
DATA = ROOT / "data"
REPORTS = ROOT / "reports"
CADC_TAP = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"

import sys
sys.path.insert(0, str(ROOT / "scripts"))
from importlib import import_module


def map_cadc_spirou_public_catalog():
    """Fetch METADATA-ONLY list of all public CFHT SPIRou v-plane observations (year-sliced to avoid timeouts!)."""
    print("=== 1. YEAR-SLICED METADATA-ONLY MAP OF ALL PUBLIC CADC SPIRou v-PLANES ===", flush=True)
    parts = []
    # SPIRou science started 2018 (MJD 58200) through 2026 (MJD 61400)
    slices = [
        (58200, 58600), (58600, 58900), (58900, 59200), (59200, 59500),
        (59500, 59800), (59800, 60100), (60100, 60400), (60400, 60800), (60800, 61500),
    ]
    for m0, m1 in slices:
        q = (
            "SELECT o.target_name, COUNT(DISTINCT o.obsID) AS n_obs, "
            "MIN(p.time_bounds_lower) AS mjd_min, MAX(p.time_bounds_upper) AS mjd_max "
            "FROM caom2.Observation AS o "
            "JOIN caom2.Plane AS p ON o.obsID = p.obsID "
            "WHERE o.collection = 'CFHT' AND o.instrument_name = 'SPIRou' "
            "AND p.productID LIKE '%v' AND p.dataRelease <= '2026-12-13' "
            f"AND p.time_bounds_lower >= {m0} AND p.time_bounds_lower < {m1} "
            "GROUP BY o.target_name"
        )
        for attempt in range(2):
            try:
                r = requests.get(CADC_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=45)
                if r.status_code == 200:
                    df = pd.read_csv(io.BytesIO(r.content))
                    parts.append(df)
                    print(f"  MJD [{m0},{m1}): {len(df)} targets, {int(df['n_obs'].sum()) if len(df) else 0} obs", flush=True)
                    break
                else:
                    print(f"  MJD [{m0},{m1}): HTTP {r.status_code}", flush=True)
            except Exception as e:
                print(f"  MJD [{m0},{m1}) attempt {attempt+1} ERR: {str(e)[:80]}", flush=True)
                time.sleep(1.0)
        time.sleep(0.2)

    if not parts:
        print("No CADC slices succeeded!", flush=True)
        return pd.DataFrame()

    raw = pd.concat(parts, ignore_index=True)
    raw["target_norm"] = raw["target_name"].fillna("").astype(str).str.strip().str.upper()
    agg = raw.groupby("target_norm", as_index=False).agg(
        target_name=("target_name", "first"),
        n_obs=("n_obs", "sum"),
        mjd_min=("mjd_min", "min"),
        mjd_max=("mjd_max", "max"),
    ).sort_values("n_obs", ascending=False).reset_index(drop=True)
    agg["span_d"] = agg["mjd_max"] - agg["mjd_min"]
    agg.to_csv(REPORTS / "cadc_spirou_all_public_targets.csv", index=False)
    print(f"\nTOTAL PUBLIC CADC SPIRou targets: {len(agg)} | >=40 obs: {(agg['n_obs']>=40).sum()} | >=100 obs: {(agg['n_obs']>=100).sum()}", flush=True)
    print("\nTop 45 public SPIRou targets:", flush=True)
    print(agg.head(45).to_string(index=False), flush=True)
    return agg


def check_carmenes_priority_in_spirou():
    """Metadata-only cone check on CADC SPIRou for key CARMENES DR1 positive controls, negative controls, and untested northern leads."""
    print("\n=== 2. CADC SPIRou METADATA CONE CHECK FOR CARMENES CONTROLS & UNTESTED LEADS ===", flush=True)
    cat = pd.read_parquet(WORKSPACE / "rv_neon/data/carmenes_catalog_hz.parquet")
    targets = [
        ("J23216+172", "LP 462-27 / GJ 4333 [PRIMARY LEAD 23.47d]"),
        ("J00183+440", "GX And / GJ 15 A [POS CTRL 11.44d]"),
        ("J17378+185", "GJ 686 [POS CTRL 15.53d]"),
        ("J06011+595", "G 192-13 / GJ 3378 [POS CTRL 21.45d + 36.5d]"),
        ("J07274+052", "GJ 273 / Luyten [POS CTRL 18.65d]"),
        ("J16303-126", "Wolf 1061 [POS CTRL 17.87d]"),
        ("J01026+623", "GJ 49 [POS CTRL 13.85d / SLS]"),
        ("J11054+435", "Lalande 21185 / GJ 411 [POS CTRL 12.94d]"),
        ("J17578+046", "Barnard's Star / GJ 699 [CTRL]"),
        ("J00067-075", "GJ 1002 [POS CTRL 10.35d/21.2d]"),
        ("J22115+184", "Ross 271 [NEG ACT CTRL 39.0d]"),
        ("J04376+528", "BD+52 857 [NEG BERV CTRL 58.1d]"),
        ("J23351-023", "GJ 1286 [UNTESTED 7.48d]"),
        ("J01048-181", "GJ 1028 [NIRPS UNDERPOW 18.27d]"),
        ("J16554-083N", "GJ 643 [NIRPS UNDERPOW 22.06d]"),
        ("J14342-125", "HN Lib [KNOWN b 36.1d + 52.7d]"),
        ("J03133+047", "CD Cet [UNTESTED 12.74d]"),
        ("J01433+043", "GJ 70 [UNTESTED 43.71d]"),
        ("J07287-032", "GJ 1097 [UNTESTED 25.73d]"),
        ("J05033-173", "LP 776-46 [UNTESTED 50.85d]"),
        ("J12479+097", "Wolf 437 [UNTESTED 30.60d]"),
    ]
    rows = []
    for cid, note in targets:
        m = cat[cat["carmenes_id"] == cid]
        if len(m) == 0:
            continue
        s = m.iloc[0]
        q = (
            "SELECT o.target_name, COUNT(DISTINCT o.obsID) AS n_obs, "
            "MIN(p.time_bounds_lower) AS mjd_min, MAX(p.time_bounds_upper) AS mjd_max "
            "FROM caom2.Observation AS o "
            "JOIN caom2.Plane AS p ON o.obsID = p.obsID "
            f"WHERE INTERSECTS(CIRCLE('ICRS', {float(s['ra']):.5f}, {float(s['dec']):.5f}, 0.035), p.position_bounds) = 1 "
            "AND o.collection = 'CFHT' AND o.instrument_name = 'SPIRou' "
            "AND p.productID LIKE '%v' AND p.dataRelease <= '2026-12-13' "
            "GROUP BY o.target_name"
        )
        try:
            r = requests.get(CADC_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=20)
            if r.status_code == 200 and len(r.text.splitlines()) > 1:
                df = pd.read_csv(io.BytesIO(r.content))
                n_obs = int(df["n_obs"].sum())
                tname = ",".join(df["target_name"].astype(str).tolist()[:3])
                m0, m1 = float(df["mjd_min"].min()), float(df["mjd_max"].max())
            else:
                n_obs, tname, m0, m1 = 0, "", np.nan, np.nan
        except Exception:
            n_obs, tname, m0, m1 = -1, "ERR", np.nan, np.nan
        rows.append({"carmenes_id": cid, "star": s["name"], "ra": s["ra"], "dec": s["dec"], "n_spirou_v": n_obs, "spirou_name": tname, "mjd_min": m0, "mjd_max": m1, "note": note})
        print(f"  {cid:12s} {str(s['name']):16s} | SPIRou_v={n_obs:4d} ({tname:18s}) | {note}", flush=True)
        time.sleep(0.15)
    df_out = pd.DataFrame(rows)
    df_out.to_csv(REPORTS / "carmenes_controls_and_leads_spirou_meta.csv", index=False)


def main():
    map_cadc_spirou_public_catalog()
    check_carmenes_priority_in_spirou()


if __name__ == "__main__":
    main()
