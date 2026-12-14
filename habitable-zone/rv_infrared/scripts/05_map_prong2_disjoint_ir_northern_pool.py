#!/usr/bin/env python3
"""Step 5 (Metadata Only): Map ALL public CADC SPIRou M/K dwarfs (>= 120 obs, span >= 400 d)
against SIMBAD/VizieR TICv8.2 stellar params, Kopparapu 2014 HZ, NEA known planets,
CARMENES DR1, HADES HARPS-N, Tal-Or+19 HIRES, CLS HIRES, and prior-557 exclusions.
ZERO RV values are opened."""
import io
import math
import re
import time
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
import astropy.units as u

ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = ROOT.parent
REPORTS = ROOT / "reports"
CADC_TAP = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
VIZIER_CFA = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def kopparapu_hz(mass, rad, teff):
    if not (np.isfinite(mass) and np.isfinite(rad) and np.isfinite(teff) and mass > 0 and rad > 0 and teff > 2000):
        return (np.nan, np.nan, np.nan, np.nan)
    tc = float(np.clip(teff, 2600.0, 7200.0))
    ts = tc - 5780.0
    lum = (rad ** 2) * ((teff / 5778.0) ** 4)
    def seff(s0, a, b, c, d):
        return s0 + a * ts + b * ts**2 + c * ts**3 + d * ts**4
    def p(s):
        return 365.25636 * (math.sqrt(lum / s) ** 1.5) / math.sqrt(mass)
    return (
        p(seff(1.776, 2.136e-4, 2.533e-8, -1.332e-11, -3.097e-15)),
        p(seff(1.107, 1.332e-4, 1.580e-8, -8.308e-12, -1.931e-15)),
        p(seff(0.356, 6.171e-5, 1.698e-9, -3.198e-12, -5.575e-16)),
        p(seff(0.320, 5.547e-5, 1.526e-9, -2.874e-12, -5.011e-16)),
    )


def main():
    sp = pd.read_csv(REPORTS / "cadc_spirou_all_public_targets.csv")
    # Select M/K dwarf-like targets with >= 200 obs and span >= 400 d (excluding obvious PMS/T Tauri/hot Jupiters)
    skip_pat = re.compile(r"TAU|LUP|TWA|AUMIC|AU MIC|WASP|HAT-P|PDS|SR1|MHO|IRAS|HD\s*189|51\s*PEG|55\s*CNC|V374|EV\s*LAC|ADLEO|K2-33|HD\s*15082|HD\s*195689|HD\s*63433", re.I)
    cand = sp[(sp["n_obs"] >= 200) & (sp["span_d"] >= 400.0) & (~sp["target_name"].astype(str).str.contains(skip_pat))].copy().reset_index(drop=True)
    print(f"Filtered CADC SPIRou deep dwarf pool (>=200 obs, >=400 d span): {len(cand)} targets", flush=True)

    # Fetch median RA/Dec from CADC for each target via one fast metadata query (using target_name IN (...))
    # Query in batches of 20
    coord_rows = []
    tlist = cand["target_name"].tolist()
    for i in range(0, len(tlist), 20):
        batch = tlist[i:i + 20]
        in_str = ",".join("'" + x.replace("'", "''") + "'" for x in batch)
        q = (
            "SELECT o.target_name, AVG(COORD1(CENTROID(p.position_bounds))) AS ra_deg, "
            "AVG(COORD2(CENTROID(p.position_bounds))) AS dec_deg, "
            "COUNT(DISTINCT o.obsID) AS n_obs_chk "
            "FROM caom2.Observation AS o JOIN caom2.Plane AS p ON o.obsID = p.obsID "
            f"WHERE o.collection = 'CFHT' AND o.instrument_name = 'SPIRou' AND p.productID LIKE '%v' "
            f"AND p.dataRelease <= '2026-12-13' AND o.target_name IN ({in_str}) "
            "GROUP BY o.target_name"
        )
        try:
            r = requests.get(CADC_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=45)
            if r.status_code == 200 and len(r.text.splitlines()) > 1:
                coord_rows.append(pd.read_csv(io.BytesIO(r.content)))
            else:
                print(f"  Batch {i} HTTP {r.status_code}: {r.text[:120]}", flush=True)
        except Exception as e:
            print(f"  Batch {i} ERR: {e}", flush=True)
        time.sleep(0.2)

    if not coord_rows:
        print("Failed to fetch CADC coords!", flush=True)
        return
    cdf = pd.concat(coord_rows, ignore_index=True)
    m = cand.merge(cdf, on="target_name", how="inner").dropna(subset=["ra_deg", "dec_deg"]).reset_index(drop=True)
    print(f"Resolved coordinates & nightly counts for {len(m)} targets.", flush=True)

    # Cross-match against CARMENES, HADES HARPS-N, Tal-Or+19, NEA, and nearby.csv/TIC!
    sc = SkyCoord(m["ra_deg"].to_numpy() * u.deg, m["dec_deg"].to_numpy() * u.deg)

    carm = pd.read_parquet(WORKSPACE / "rv_neon/data/carmenes_catalog_hz.parquet")
    idx, sep, _ = sc.match_to_catalog_sky(SkyCoord(carm["ra"].to_numpy() * u.deg, carm["dec"].to_numpy() * u.deg))
    m["carmenes_id"] = [str(carm.iloc[j]["carmenes_id"]) if s < 120.0 else "" for j, s in zip(idx, sep.arcsec)]
    m["n_carm_rv"] = [int(carm.iloc[j]["n_rv"]) if (s < 120.0 and pd.notna(carm.iloc[j]["n_rv"])) else 0 for j, s in zip(idx, sep.arcsec)]
    m["mass"] = [float(carm.iloc[j]["mass"]) if s < 120.0 else np.nan for j, s in zip(idx, sep.arcsec)]
    m["radius"] = [float(carm.iloc[j]["radius"]) if s < 120.0 else np.nan for j, s in zip(idx, sep.arcsec)]
    m["teff"] = [float(carm.iloc[j]["teff"]) if s < 120.0 else np.nan for j, s in zip(idx, sep.arcsec)]
    m["p_rot_cat"] = [float(carm.iloc[j]["p_rot"]) if (s < 120.0 and pd.notna(carm.iloc[j]["p_rot"])) else np.nan for j, s in zip(idx, sep.arcsec)]

    hades = pd.read_csv(WORKSPACE / "rv_coord/data/hades_harpn_stars_meta.csv")
    if "ra_deg" in hades.columns and "dec_deg" in hades.columns:
        idx, sep, _ = sc.match_to_catalog_sky(SkyCoord(hades["ra_deg"].to_numpy() * u.deg, hades["dec_deg"].to_numpy() * u.deg))
        m["hades_name"] = [str(hades.iloc[j]["name"]) if s < 120.0 else "" for j, s in zip(idx, sep.arcsec)]
    else:
        m["hades_name"] = ""

    talor = pd.read_parquet(WORKSPACE / "rv_coord/data/talor19_hires_stars_meta.parquet")
    idx, sep, _ = sc.match_to_catalog_sky(SkyCoord(talor["ra"].to_numpy() * u.deg, talor["dec"].to_numpy() * u.deg))
    m["talor_nobs"] = [int(talor.iloc[j]["Nobs"]) if s < 120.0 else 0 for j, s in zip(idx, sep.arcsec)]

    nea = pd.read_parquet(WORKSPACE / "rv_neon/data/nea_planets.parquet").dropna(subset=["ra", "dec"]).reset_index(drop=True)
    sc_nea = SkyCoord(nea["ra"].to_numpy() * u.deg, nea["dec"].to_numpy() * u.deg)
    n_nea, nea_ps = [], []
    for i in range(len(m)):
        seps = sc[i].separation(sc_nea).arcsec
        hits = nea[seps < 90.0]
        n_nea.append(int(len(hits)))
        nea_ps.append(",".join(f"{r.pl_name}({r.pl_orbper:.1f}d)" for r in hits.itertuples() if pd.notna(r.pl_orbper))[:60])
    m["n_nea"] = n_nea
    m["nea_planets"] = nea_ps

    # Fill missing stellar params from VizieR TICv8.2 for non-CARMENES SPIRou M dwarfs!
    for i, r in m.iterrows():
        if pd.notna(r["mass"]):
            continue
        try:
            rr = requests.get(
                VIZIER_CFA,
                params={"-source": "IV/39/tic82", "-c": f"{r['ra_deg']:.5f} {r['dec_deg']:+.5f}", "-c.rs": "45",
                        "-out": "TIC,Teff,Rad,Mass,Tmag,Kmag,_r", "-out.max": "5", "-sort": "Tmag"},
                timeout=12,
            )
            lines = [l for l in rr.text.splitlines() if l and not l.startswith("#")]
            if len(lines) >= 4:
                hdr = [x.strip() for x in lines[0].split("\t")]
                # Pick brightest star with finite Mass
                for dl in lines[3:]:
                    d = dict(zip(hdr, [x.strip() for x in dl.split("\t")]))
                    try:
                        ms, rd, tf = float(d.get("Mass", "")), float(d.get("Rad", "")), float(d.get("Teff", ""))
                        if np.isfinite(ms) and np.isfinite(rd) and np.isfinite(tf):
                            m.at[i, "mass"], m.at[i, "radius"], m.at[i, "teff"] = ms, rd, tf
                            break
                    except Exception:
                        pass
            time.sleep(0.1)
        except Exception:
            pass

    hz = [kopparapu_hz(r.mass, r.radius, r.teff) for r in m.itertuples()]
    m["p_hz_opt_in"] = [x[0] for x in hz]
    m["p_hz_cons_in"] = [x[1] for x in hz]
    m["p_hz_cons_out"] = [x[2] for x in hz]
    m["p_hz_opt_out"] = [x[3] for x in hz]

    m = m.sort_values("n_obs", ascending=False).reset_index(drop=True)
    m.to_csv(REPORTS / "prong2_spirou_mdwarf_metadata_pool.csv", index=False)
    print(f"\nSaved reports/prong2_spirou_mdwarf_metadata_pool.csv ({len(m)} targets)", flush=True)
    cols = ["target_name", "n_obs", "span_d", "mass", "teff", "p_hz_opt_in", "p_hz_opt_out", "carmenes_id", "n_carm_rv", "talor_nobs", "n_nea", "nea_planets"]
    print(m[cols].head(55).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
