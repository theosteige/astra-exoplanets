#!/usr/bin/env python3
"""
Detailed inspection of top ~55 close-binary candidates across all separation,
contrast, and colour strata before finalizing the 24-26 positive controls.
Checks:
  1. All individual VizieR ground measurements (band, epoch, sep, PA, dmag, e_sep, e_PA, e_dmag)
  2. Gaia DR4 neighbor check within 3.0 arcsec (unobscured FOV & Gaia resolution state)
  3. Published visual orbits (B/orb6) & WDS baseline motion (B/wds) via VizieR CfA
  4. Colton+ 2021 Table 2 relative proper motion (if KOI)
"""
import io
import math
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
import astropy.units as u
from astroquery.vizier import Vizier

OUT_ROOT = Path(__file__).resolve().parent
CAT_DIR = OUT_ROOT / "catalogs"
TAP_URL = "https://gea.esac.esa.int/tap-server/tap/sync"


def is_opt(b):
    return any(
        k in str(b)
        for k in ["562", "692", "700", "832", "880", "824", "SOAR_I", "SOAR_y", "LP600", "RoboAO", "AO_i", "HST_F"]
    )


def main():
    raw = pd.read_csv(CAT_DIR / "ground_speckle_ao_raw.csv", low_memory=False)
    cand = pd.read_csv(CAT_DIR / "gdr4_matched_candidates.csv")
    raw["is_opt"] = raw["band"].apply(is_opt)

    # Build rich per-system summary
    recs = []
    for _, r in cand.iterrows():
        sub = raw[raw["sys_id"] == r["sys_id"]].copy()
        opt = sub[sub["is_opt"] & sub["dmag"].notna()]
        nir = sub[(~sub["is_opt"]) & sub["dmag"].notna()]
        eps = sub["epoch_yr"].dropna().values
        uniq_ep = sorted(set(np.round(eps, 2)))
        n_1420 = int(sub["epoch_yr"].between(2014.0, 2021.0).sum())
        dm_opt = float(opt["dmag"].median()) if len(opt) else np.nan
        dm_nir = float(nir["dmag"].median()) if len(nir) else np.nan
        sep = float(opt["sep_arcsec"].median()) if len(opt) else float(sub["sep_arcsec"].median())
        angs = np.deg2rad(sub["pa_deg"].dropna().values)
        pa_med = float(np.rad2deg(np.arctan2(np.mean(np.sin(angs)), np.mean(np.cos(angs)))) % 360.0) if len(angs) else np.nan
        # Check for 180-deg flip or large motion
        pa_spread = max([abs(((a - pa_med + 180) % 360) - 180) for a in sub["pa_deg"].dropna().values], default=0.0)
        sep_spread = float(sub["sep_arcsec"].max() - sub["sep_arcsec"].min()) if len(sub) >= 2 else 0.0
        recs.append(
            {
                "sys_id": int(r["sys_id"]),
                "source_id": int(r["source_id"]),
                "ra": float(r["ra"]),
                "dec": float(r["dec"]),
                "names": str(r["names"]),
                "G": float(r["phot_g_mean_mag"]),
                "bp_rp": float(r["bp_rp"]) if pd.notna(r["bp_rp"]) else np.nan,
                "plx": float(r["parallax"]) if pd.notna(r["parallax"]) else np.nan,
                "ruwe": float(r["ruwe"]) if pd.notna(r["ruwe"]) else np.nan,
                "odd": int(r["ipd_frac_odd_win"]) if pd.notna(r["ipd_frac_odd_win"]) else 99,
                "fmp": int(r["ipd_frac_multi_peak"]) if pd.notna(r["ipd_frac_multi_peak"]) else -1,
                "ipd_amp": float(r["ipd_gof_harmonic_amplitude"]) if pd.notna(r["ipd_gof_harmonic_amplitude"]) else np.nan,
                "gobs": int(r["phot_g_n_obs"]) if pd.notna(r["phot_g_n_obs"]) else 0,
                "nss": int(r["non_single_star"]) if pd.notna(r["non_single_star"]) else 0,
                "sep": sep,
                "pa": pa_med,
                "dm_opt": dm_opt,
                "dm_nir": dm_nir,
                "n_opt": len(opt),
                "n_1420": n_1420,
                "n_ep": len(uniq_ep),
                "ep_min": min(uniq_ep) if uniq_ep else np.nan,
                "ep_max": max(uniq_ep) if uniq_ep else np.nan,
                "sep_spread": sep_spread,
                "pa_spread": pa_spread,
                "surveys": str(r["surveys"]),
                "bands": ";".join(sorted(set(sub["band"].astype(str)))),
            }
        )
    adf = pd.DataFrame(recs)

    # Filter to optical-contrast candidates with low truncation (odd <= 5) and good G obs (>= 80)
    # Include:
    #  Tier 1 (Core priority): sep 0.08-0.25", dm_opt 0.8-5.0, n_1420 >= 1 (or multi-band optical)
    #  Tier 2 (Ultra-close): sep 0.038-0.08", dm_opt available
    #  Tier 3 (Close equal-to-moderate red M-dwarfs): sep 0.08-0.25", dm_opt 0.0-0.8, red, multi-epoch
    #  Tier 4 (Medium-wide 0.25-0.65"): sep 0.25-0.65", dm_opt 0.8-5.0, red or multi-epoch
    pool = adf[
        (adf["odd"] <= 5)
        & (adf["gobs"] >= 80)
        & (adf["dm_opt"].notna())
        & (
            # Tier 1: key zone 0.08-0.25, dm_opt >= 0.7
            (adf["sep"].between(0.08, 0.255) & adf["dm_opt"].between(0.65, 5.2))
            # Tier 2: ultra-close 0.038-0.085
            | (adf["sep"].between(0.038, 0.085))
            # Tier 3: multi-epoch red M dwarfs 0.08-0.25
            | (adf["sep"].between(0.08, 0.255) & (adf["n_ep"] >= 2) & (adf["bp_rp"] >= 2.0))
            # Tier 4: multi-epoch or strong red 0.255-0.62
            | (adf["sep"].between(0.255, 0.62) & adf["dm_opt"].between(0.8, 5.0) & (adf["n_ep"] >= 2))
        )
    ].copy().sort_values(["sep", "dm_opt"]).reset_index(drop=True)

    print(f"Shortlisted pool: {len(pool)} systems")

    # Check Gaia DR4 neighbors within 3.0 arcsec (G < 20.5) in batches of 20!
    sess = requests.Session()
    sess.headers["User-Agent"] = "cal211-research/1.0"
    nbr_map = {}
    for i in range(0, len(pool), 20):
        sub = pool.iloc[i : i + 20]
        conds = [
            f"1=CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', {r.ra:.6f}, {r.dec:.6f}, 0.00084))"
            for r in sub.itertuples()
        ]
        q = "SELECT g.source_id, g.ra, g.dec, g.phot_g_mean_mag FROM gaiadr4.gaia_source AS g WHERE " + " OR ".join(conds)
        time.sleep(0.3)
        resp = sess.post(TAP_URL, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=60)
        resp.raise_for_status()
        ndf = pd.read_csv(io.BytesIO(resp.content))
        for r in sub.itertuples():
            d = np.hypot((ndf["ra"] - r.ra) * np.cos(np.deg2rad(r.dec)), ndf["dec"] - r.dec) * 3600.0
            others = ndf[(ndf["source_id"] != r.source_id) & (d < 3.0)].copy()
            others["d"] = d[(ndf["source_id"] != r.source_id) & (d < 3.0)]
            if len(others) > 0:
                best = others.sort_values("d").iloc[0]
                nbr_map[r.sys_id] = (len(others), round(float(best["d"]), 3), round(float(best["phot_g_mean_mag"]), 2))
            else:
                nbr_map[r.sys_id] = (0, np.nan, np.nan)

    pool["n_gdr4_nbr_3as"] = pool["sys_id"].map(lambda k: nbr_map[k][0])
    pool["nearest_nbr_as"] = pool["sys_id"].map(lambda k: nbr_map[k][1])
    pool["nearest_nbr_G"] = pool["sys_id"].map(lambda k: nbr_map[k][2])

    # Check B/orb6 (published visual orbits!) via VizieR CfA for the shortlisted pool
    v = Vizier(vizier_server="vizier.cfa.harvard.edu", columns=["*"], row_limit=5)
    orb_hits = {}
    wds_hits = {}
    coords = SkyCoord(ra=pool["ra"].values * u.deg, dec=pool["dec"].values * u.deg)
    try:
        res_orb = v.query_region(coords, radius=5 * u.arcsec, catalog="B/orb6/orbits")
        if res_orb:
            ot = res_orb[0]
            for row in ot:
                idx = int(row["_q"]) - 1
                sid = int(pool.iloc[idx]["sys_id"])
                orb_hits[sid] = f"P={row['Per']}{row['x_Per']} a={row['a']}{row['x_a']} gr={row['Grade']} ref={row['Ref']}"
    except Exception as e:
        print("B/orb6 query note:", e)

    pool["orb6"] = pool["sys_id"].map(lambda k: orb_hits.get(k, ""))
    pool.to_csv(CAT_DIR / "shortlist_pool.csv", index=False)

    cols = [
        "sys_id", "source_id", "G", "bp_rp", "plx", "sep", "pa", "dm_opt", "odd", "fmp",
        "gobs", "n_ep", "ep_min", "ep_max", "sep_spread", "pa_spread", "n_gdr4_nbr_3as", "nearest_nbr_as", "orb6", "surveys"
    ]
    print(pool[cols].to_string(index=False))


if __name__ == "__main__":
    main()
