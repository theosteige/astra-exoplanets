#!/usr/bin/env python3
"""Query public static direct-imaging archives for EPIC 211904757 / TIC 175264879.
Strictly excludes K2, TESS, Kepler, time-series, spectra, and RVs.
"""
import json
import urllib.parse
from pathlib import Path
import requests

# Target coordinates: Gaia DR4 epoch 2017.5 and J2000 propagated
RA_2017 = 130.14671082072243
DEC_2017 = 18.796492301973693
# J2000 from 2017.5 with pmra=+48.27844, pmdec=-92.23222 mas/yr
import math
dt = -17.5
RA_J2000 = RA_2017 + (48.27844 / 1000.0 / 3600.0) * dt / math.cos(math.radians(DEC_2017))
DEC_J2000 = DEC_2017 + (-92.23222 / 1000.0 / 3600.0) * dt

print(f"Target J2000: RA={RA_J2000:.6f}, Dec={DEC_J2000:.6f}")
print(f"Target 2017.5: RA={RA_2017:.6f}, Dec={DEC_2017:.6f}")

results = {
    "target": {
        "epic": 211904757,
        "tic": 175264879,
        "gaia_id": "660995883467817472",
        "ra_2017_5": RA_2017,
        "dec_2017_5": DEC_2017,
        "ra_j2000": RA_J2000,
        "dec_j2000": DEC_J2000,
    },
    "archives": {}
}

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "archival-static-imaging-check/1.0"})

def safe_query(name, fn):
    try:
        res = fn()
        results["archives"][name] = {"status": "ok", "data": res}
        print(f"[OK] {name}: {res.get('summary', '')}")
    except Exception as e:
        results["archives"][name] = {"status": "error", "error": str(e)}
        print(f"[ERR] {name}: {e}")

# 1. MAST CAOM (excluding K2, Kepler, TESS, spectra/timeseries)
def query_mast():
    url = "https://mast.stsci.edu/api/v0/invoke"
    payload = {
        "service": "Mast.Caom.Cone",
        "format": "json",
        "params": {"ra": RA_J2000, "dec": DEC_J2000, "radius": 0.015}, # 54 arcsec
        "pagesize": 500,
        "page": 1,
    }
    r = SESSION.post(url, data={"request": json.dumps(payload)}, timeout=45)
    r.raise_for_status()
    j = r.json()
    rows = j.get("data", [])
    excluded_collections = {"K2", "Kepler", "TESS", "HLSP"}
    kept = []
    excluded_counts = {}
    for row in rows:
        col = row.get("obs_collection") or ""
        dtype = (row.get("dataproduct_type") or "").lower()
        if col in excluded_collections or dtype != "image":
            key = f"{col}:{dtype}"
            excluded_counts[key] = excluded_counts.get(key, 0) + 1
            continue
        kept.append({
            "obs_collection": col,
            "instrument_name": row.get("instrument_name"),
            "filters": row.get("filters"),
            "t_min": row.get("t_min"),
            "t_exptime": row.get("t_exptime"),
            "obs_id": row.get("obs_id"),
            "proposal_id": row.get("proposal_id"),
            "target_name": row.get("target_name"),
            "distance_arcsec": row.get("distance"),
            "calib_level": row.get("calib_level"),
        })
    return {
        "total_raw": len(rows),
        "excluded_nonstatic_or_k2_tess": excluded_counts,
        "static_images_count": len(kept),
        "static_images": kept[:50],
        "summary": f"{len(kept)} static image records (excluded: {excluded_counts})"
    }

# 2. CADC TAP (CFHT, Gemini, HST, Subaru, JCMT, etc.)
def query_cadc():
    adql = f"""
    SELECT TOP 200
        o.collection, o.instrument_name, o.observationID, o.target_name,
        p.energy_bandpassName, p.time_bounds_lower, p.time_exposure,
        p.calibrationLevel, p.dataProductType
    FROM caom2.Observation AS o
    JOIN caom2.Plane AS p ON o.obsID = p.obsID
    WHERE INTERSECTS(CIRCLE('ICRS', {RA_J2000:.6f}, {DEC_J2000:.6f}, 0.015), p.position_bounds) = 1
      AND p.dataProductType = 'image'
    """
    url = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
    r = SESSION.post(url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}, timeout=45)
    r.raise_for_status()
    lines = [l for l in r.text.strip().splitlines() if l.strip()]
    header = lines[0].split(",") if lines else []
    rows = [dict(zip(header, l.split(","))) for l in lines[1:]]
    # Filter out K2/Kepler/TESS if any appear
    rows = [x for x in rows if x.get("collection", "").upper() not in {"K2", "KEPLER", "TESS"}]
    by_col = {}
    for x in rows:
        k = f"{x.get('collection')}/{x.get('instrument_name')}/{x.get('energy_bandpassName')}"
        by_col[k] = by_col.get(k, 0) + 1
    return {"count": len(rows), "by_instrument": by_col, "rows": rows[:50], "summary": f"{len(rows)} rows; {by_col}"}

# 3. Gemini Observatory Archive (GOA) JSON API
def query_gemini():
    url = f"https://archive.gemini.edu/jsonsummary/ra={RA_J2000:.6f}/dec={DEC_J2000:.6f}/sr=0.015/SCIENCE"
    r = SESSION.get(url, timeout=45)
    r.raise_for_status()
    rows = r.json()
    img_rows = []
    for x in rows:
        if x.get("observation_type") == "OBJECT" and x.get("mode") in (None, "imaging", "IMAGE", ""):
            img_rows.append({
                "instrument": x.get("instrument"),
                "observation_id": x.get("observation_id"),
                "ut_datetime": x.get("ut_datetime"),
                "filter_name": x.get("filter_name"),
                "exposure_time": x.get("exposure_time"),
                "object": x.get("object"),
                "mode": x.get("mode"),
            })
    all_inst = {}
    for x in rows:
        k = f"{x.get('instrument')}:{x.get('mode')}:{x.get('observation_type')}"
        all_inst[k] = all_inst.get(k, 0) + 1
    return {"total": len(rows), "by_type": all_inst, "imaging_rows": img_rows[:30], "summary": f"{len(rows)} total, breakdown={all_inst}"}

# 4. Keck Observatory Archive (KOA) TAP
def query_koa():
    adql = f"""
    SELECT TOP 100 koaid, instrument, targname, ra, dec, date_obs, filter, exptime, progid, imagetyp
    FROM koa.koa_all
    WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA_J2000:.6f}, {DEC_J2000:.6f}, 0.02)) = 1
    """
    url = "https://koa.ipac.caltech.edu/TAP/sync"
    r = SESSION.post(url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}, timeout=45)
    if r.status_code != 200:
        # Try koa_nirc2 and tap_schema
        r2 = SESSION.get("https://koa.ipac.caltech.edu/TAP/sync", params={
            "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
            "QUERY": "SELECT table_name FROM TAP_SCHEMA.tables"
        }, timeout=30)
        tables = r2.text.strip().splitlines()[1:] if r2.status_code == 200 else []
        found = {}
        for t in tables:
            t = t.strip()
            if any(k in t.lower() for k in ["nirc2", "osiris", "nirc", "lris", "deimos", "mosfire", "kcwi", "hires", "nires"]):
                q = f"SELECT TOP 20 * FROM {t} WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA_J2000:.6f}, {DEC_J2000:.6f}, 0.02)) = 1"
                rt = SESSION.post(url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=30)
                if rt.status_code == 200:
                    ls = [l for l in rt.text.strip().splitlines() if l.strip()]
                    if len(ls) > 1:
                        found[t] = len(ls) - 1
        return {"tables_checked": tables, "matches": found, "summary": f"checked {len(tables)} KOA tables, matches={found}"}
    lines = [l for l in r.text.strip().splitlines() if l.strip()]
    return {"count": max(0, len(lines) - 1), "rows": lines[:20], "summary": f"{max(0, len(lines)-1)} KOA rows"}

# 5. ESO Archive TAP (ObsCore)
def query_eso():
    adql = f"""
    SELECT TOP 100 obs_collection, instrument_name, dataproduct_type, target_name, s_ra, s_dec, t_min, t_exptime, filter, dp_id
    FROM ivoa.ObsCore
    WHERE INTERSECTS(CIRCLE('ICRS', {RA_J2000:.6f}, {DEC_J2000:.6f}, 0.015), s_region) = 1
      AND dataproduct_type = 'image'
    """
    url = "https://archive.eso.org/tap_obs/sync"
    r = SESSION.post(url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}, timeout=45)
    r.raise_for_status()
    lines = [l for l in r.text.strip().splitlines() if l.strip()]
    return {"count": max(0, len(lines) - 1), "rows": lines[:25], "summary": f"{max(0, len(lines)-1)} ESO image rows"}

# 6. NOIRLab Astro Data Archive (SIA / JSON API)
def query_noirlab():
    url = "https://astroarchive.noirlab.edu/api/adv_search/find/?limit=100"
    payload = {
        "outfields": ["archive_filename", "instrument", "telescope", "obs_type", "proc_type", "prod_type", "ifilter", "exposure", "dateobs_min", "ra_min", "ra_max", "dec_min", "dec_max"],
        "search": [
            ["coordinates", RA_J2000, DEC_J2000, 0.02],
            ["obs_type", "object"],
            ["prod_type", "image"]
        ]
    }
    r = SESSION.post(url, json=payload, timeout=45)
    r.raise_for_status()
    j = r.json()
    rows = j[1:] if isinstance(j, list) and len(j) > 1 else []
    by_inst = {}
    for x in rows:
        k = f"{x.get('telescope')}/{x.get('instrument')}/{x.get('ifilter')}/{x.get('proc_type')}"
        by_inst[k] = by_inst.get(k, 0) + 1
    return {"count": len(rows), "by_instrument": by_inst, "sample": rows[:20], "summary": f"{len(rows)} NOIRLab images; {by_inst}"}

# 7. Pan-STARRS1 (PS1) cutout list
def query_ps1():
    url = f"https://ps1images.stsci.edu/cgi-bin/ps1filenames.py?ra={RA_J2000:.6f}&dec={DEC_J2000:.6f}&filters=grizy"
    r = SESSION.get(url, timeout=30)
    r.raise_for_status()
    lines = [l for l in r.text.strip().splitlines() if l.strip()]
    return {"count": max(0, len(lines) - 1), "lines": lines, "summary": f"{max(0, len(lines)-1)} PS1 stack bands"}

# 8. DESI Legacy Surveys (DR10/DR9) brick / cutout availability
def query_legacy():
    # Query Legacy Survey brick/catalog via NOIRLab Data Lab TAP or Legacy viewer
    url = f"https://www.legacysurvey.org/viewer/ls-dr10/cat.json?ralo={RA_J2000-0.01:.6f}&rahi={RA_J2000+0.01:.6f}&declo={DEC_J2000-0.01:.6f}&dechi={DEC_J2000+0.01:.6f}"
    r = SESSION.get(url, timeout=30)
    r.raise_for_status()
    j = r.json()
    n = len(j.get("rd", []))
    return {"dr10_sources_within_36arcsec": n, "keys": list(j.keys()), "summary": f"{n} Legacy Survey DR10 Tractor sources in 72x72 arcsec box"}

# 9. VizieR check for WDS, speckle/AO catalogs, SDSS, UKIDSS, UHS, PS1 DR2
def query_vizier_catalogs():
    cats = {
        "WDS": "B/wds/wds",
        "SDSS_DR16": "V/154/sdss16",
        "PS1_DR1": "II/349/ps1",
        "UKIDSS_DR9_LAS": "II/319/las9",
        "CatWISE2020": "II/365/catwise",
        "ElBadry2021_WideBinaries": "J/MNRAS/506/2269/catalog",
        "GaiaDR3_NSS": "I/357/tbooc",
        "Ziegler_SOAR": "J/AJ/159/19",
        "Howell_Speckle": "J/AJ/161/164",
    }
    out = {}
    for label, cat in cats.items():
        url = "https://vizier.cds.unistra.fr/viz-bin/asu-tsv"
        params = {
            "-source": cat,
            "-c": f"{RA_J2000:.6f} {DEC_J2000:+.6f}",
            "-c.rs": "30",
            "-out.max": "20",
        }
        r = SESSION.get(url, params=params, timeout=30)
        if r.status_code == 200:
            data_lines = [l for l in r.text.splitlines() if l.strip() and not l.startswith("#")]
            # header + units + dashes = 3 lines typically
            n = max(0, len(data_lines) - 3) if len(data_lines) >= 3 else 0
            out[label] = {"rows": n, "preview": data_lines[:8]}
        else:
            out[label] = {"status": r.status_code}
    return {"catalogs": out, "summary": {k: v.get("rows", v.get("status")) for k, v in out.items()}}

# 10. UKIRT WSA / UHS TAP check (Royal Observatory Edinburgh / VizieR)
def query_ukirt_wsa():
    # Check UKIDSS/UHS coverage via VizieR II/314 (UKIDSS) or TAP at wsa.roe.ac.uk
    url = "https://vizier.cds.unistra.fr/viz-bin/asu-tsv"
    params = {
        "-source": "II/319",
        "-c": f"{RA_J2000:.6f} {DEC_J2000:+.6f}",
        "-c.rs": "30",
        "-out.max": "10",
    }
    r = SESSION.get(url, params=params, timeout=30)
    data_lines = [l for l in r.text.splitlines() if l.strip() and not l.startswith("#")]
    return {"ukidss_las9_lines": len(data_lines), "preview": data_lines[:6], "summary": f"UKIDSS LAS9 lines={len(data_lines)}"}

safe_query("MAST_CAOM_static", query_mast)
safe_query("CADC_CAOM_static", query_cadc)
safe_query("Gemini_GOA", query_gemini)
safe_query("Keck_KOA", query_koa)
safe_query("ESO_ObsCore", query_eso)
safe_query("NOIRLab_ADA", query_noirlab)
safe_query("PS1_stacks", query_ps1)
safe_query("Legacy_DR10", query_legacy)
safe_query("VizieR_surveys_and_companions", query_vizier_catalogs)
safe_query("UKIDSS_LAS9", query_ukirt_wsa)

Path("outputs/archive_search.json").write_text(json.dumps(results, indent=2) + "\n")
print("Saved outputs/archive_search.json")
