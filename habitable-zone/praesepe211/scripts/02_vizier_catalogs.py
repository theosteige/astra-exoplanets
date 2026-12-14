"""Query VizieR (CfA mirror) for catalog presence and survey metadata around EPIC 211904757.

Strictly metadata only:
- Catalog presence list (catalog IDs, titles, row counts within 5 arcsec) without photometric samples.
- Explicit checks on Kovacs+14 (J/MNRAS/442/2081), Pepper+08 (J/AJ/135/907), Agueros+11 (J/ApJ/740/L19),
  Douglas+14/17, MEarth catalogs, Monitor catalogs, Praesepe surveys, and high-res AO/speckle catalogs.
- Also fetches VizieR ReadMe/table metadata for Kovacs+14 and other key Praesepe survey catalogs.
"""

import os
import re
import sys
from datetime import datetime, timezone

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from net_guard import rate_limited_request, save_json, get_total_bytes

RA_J2000 = 130.146463
DEC_J2000 = 18.796941
COORD_STR = f"{RA_J2000:.6f} +{DEC_J2000:.6f}"
OUT_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "02_vizier_catalogs.json")

VIZIER_BASE = "https://vizier.cfa.harvard.edu/viz-bin"


def vizier_catalog_presence(coord: str, radius_arcsec: float = 5.0) -> list[dict]:
    """Use VizieR -meta / asu-tsv with -out.form=mini or Votable metadata to get matching catalog list only."""
    # -out=_r alone with -out.max=1 returns ONLY the angular separation (no photometry!) per matching table!
    url = f"{VIZIER_BASE}/asu-tsv"
    params = {
        "-c": coord,
        "-c.rs": str(radius_arcsec),
        "-out": "_r",
        "-out.max": "1",
    }
    resp = rate_limited_request("GET", url, params=params, timeout=45)
    resp.raise_for_status()
    catalogs = []
    cur = None
    for ln in resp.text.splitlines():
        if ln.startswith("#RESOURCE="):
            if cur and cur.get("matched"):
                catalogs.append(cur)
            cur = {"resource": ln.split("=", 1)[1].strip(), "title": "", "table": "", "table_desc": "", "sep_arcsec": None, "matched": False}
        elif cur is not None:
            if ln.startswith("#Title:"):
                cur["title"] = ln.split(":", 1)[1].strip()
            elif ln.startswith("#Name:"):
                cur["table"] = ln.split(":", 1)[1].strip()
            elif ln.startswith("#Table "):
                cur["table_desc"] = ln.strip()
            elif not ln.startswith("#") and ln.strip() and not ln.startswith("_r") and not ln.startswith("arcsec") and not ln.startswith("---"):
                val = ln.strip().split("\t")[0].strip()
                try:
                    cur["sep_arcsec"] = float(val)
                    cur["matched"] = True
                except ValueError:
                    pass
    if cur and cur.get("matched"):
        catalogs.append(cur)
    return catalogs


def check_specific_catalog(cat_id: str, radius_arcsec: float = 15.0) -> dict:
    """Check if target is in a specific VizieR catalog (returns ONLY _r and ID-like metadata, no fluxes)."""
    # First get ReadMe/table list metadata via -meta
    meta_resp = rate_limited_request(
        "GET",
        f"{VIZIER_BASE}/asu-tsv",
        params={"-source": cat_id, "-meta": "", "-out.max": "1"},
        timeout=30,
    )
    tables = []
    title = ""
    for ln in meta_resp.text.splitlines():
        if ln.startswith("#Title:") and not title:
            title = ln.split(":", 1)[1].strip()
        if ln.startswith("#Name:"):
            tables.append(ln.split(":", 1)[1].strip())

    # Cone search returning ONLY _r (angular distance) and _RAJ2000,_DEJ2000 -> zero photometric data!
    cone_resp = rate_limited_request(
        "GET",
        f"{VIZIER_BASE}/asu-tsv",
        params={
            "-source": cat_id,
            "-c": COORD_STR,
            "-c.rs": str(radius_arcsec),
            "-out": "_r,_RAJ2000,_DEJ2000",
            "-out.max": "5",
        },
        timeout=30,
    )
    hits = []
    cur_table = ""
    for ln in cone_resp.text.splitlines():
        if ln.startswith("#Name:"):
            cur_table = ln.split(":", 1)[1].strip()
        elif not ln.startswith("#") and ln.strip():
            parts = [p.strip() for p in ln.split("\t")]
            if len(parts) >= 3:
                try:
                    hits.append({
                        "table": cur_table,
                        "sep_arcsec": float(parts[0]),
                        "ra_j2000": float(parts[1]),
                        "dec_j2000": float(parts[2]),
                    })
                except ValueError:
                    pass
    return {
        "catalog": cat_id,
        "title": title,
        "tables": tables,
        "radius_arcsec": radius_arcsec,
        "hit_count": len(hits),
        "hits": hits,
    }


def fetch_vizier_readme(cat_id: str) -> dict:
    """Fetch VizieR ReadMe file (pure survey/table documentation metadata, no data rows)."""
    url = f"https://vizier.cfa.harvard.edu/ftp/cats/{cat_id}/ReadMe"
    resp = rate_limited_request("GET", url, timeout=30)
    if resp.status_code == 200:
        # Keep first 6000 chars of documentation header & byte-by-byte table descriptions
        return {"url": url, "status": 200, "length": len(resp.text), "excerpt": resp.text[:6000]}
    return {"url": url, "status": resp.status_code}


def search_vizier_catalog_index(keywords: str) -> list[dict]:
    """Search VizieR catalog metadata index by keywords (returns catalog IDs and titles only)."""
    url = f"{VIZIER_BASE}/asu-tsv"
    params = {"-meta.all": "", "-words": keywords, "-out.max": "30"}
    resp = rate_limited_request("GET", url, params=params, timeout=30)
    cats = []
    cur = {}
    for ln in resp.text.splitlines():
        if ln.startswith("#Name:"):
            if cur:
                cats.append(cur)
            cur = {"name": ln.split(":", 1)[1].strip(), "title": ""}
        elif ln.startswith("#Title:") and cur:
            cur["title"] = ln.split(":", 1)[1].strip()
    if cur:
        cats.append(cur)
    return cats[:40]


def main():
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target_coord_j2000": COORD_STR,
        "all_catalogs_within_5arcsec": [],
        "specific_survey_checks": {},
        "readmes": {},
        "keyword_catalog_index": {},
    }

    print("1. Querying all VizieR catalogs within 5 arcsec (sep only, no photometry)...")
    try:
        cats = vizier_catalog_presence(COORD_STR, radius_arcsec=5.0)
        out["all_catalogs_within_5arcsec"] = cats
        print(f"   Found {len(cats)} VizieR catalog tables with entries within 5 arcsec.")
    except Exception as e:
        out["all_catalogs_within_5arcsec_error"] = str(e)
        print("   Error:", e)

    # Specific targeted catalogs (Praesepe time-series, HATNet, KELT, PTF, MEarth, Monitor, AO/Speckle)
    specific_cats = [
        "J/MNRAS/442/2081",  # Kovacs+14 HATNet Praesepe
        "J/AJ/135/907",      # Pepper+08 KELT-North Praesepe
        "J/ApJ/740/L19",     # Agueros+11 PTF Praesepe
        "J/ApJ/795/161",     # Douglas+14 Praesepe rotation (PTF/SWASP/etc.)
        "J/ApJ/842/83",      # Douglas+17 Praesepe K2/PTF
        "J/ApJ/839/92",      # Rebull+17 Praesepe K2
        "J/ApJ/821/93",      # Newton+16 MEarth rotation
        "J/ApJ/834/85",      # Newton+17 MEarth
        "J/AJ/156/217",      # Newton+18 MEarth-South
        "J/AJ/134/2340",     # Kraus & Hillenbrand 2007 Praesepe
        "J/MNRAS/426/3419",  # Boudreault+12 UKIDSS Praesepe
        "J/MNRAS/413/2218",  # Delorme+11 SuperWASP Praesepe/Hyades rotation
        "J/AJ/142/23",       # Scholz+11 Praesepe rotation
        "J/AJ/153/66",       # Ziegler+17 Robo-AO
        "J/AJ/155/161",      # Ziegler+18 Robo-AO
        "J/AJ/159/19",       # Ziegler+20 SOAR speckle
        "J/AJ/153/71",       # Furlan+17 Kepler/K2 high-res imaging
        "J/AJ/156/259",      # Matson+18 K2 speckle
        "J/AJ/158/113",      # Dressing+19 K2 high-res
        "J/AJ/161/164",      # Howell+21 speckle
        "J/ApJ/791/35",      # Law+14 Robo-AO
        "II/349",            # Pan-STARRS DR1 catalog presence (via VizieR, NOT MAST)
        "J/MNRAS/448/3032",  # Possible Praesepe/HAT/WASP
        "J/ApJ/799/180",     # HATNet / Praesepe
    ]

    print("2. Checking specific survey catalogs (15 arcsec cone, coords/sep only)...")
    for cid in specific_cats:
        try:
            res = check_specific_catalog(cid, radius_arcsec=15.0)
            out["specific_survey_checks"][cid] = res
            status_str = f"HIT ({res['hit_count']})" if res["hit_count"] else "no hit"
            print(f"   {cid:18s} -> {status_str:10s} | {res['title'][:70]}")
        except Exception as e:
            out["specific_survey_checks"][cid] = {"error": str(e)}
            print(f"   {cid:18s} -> ERROR: {e}")

    print("3. Fetching VizieR ReadMe metadata for key Praesepe time-series catalogs...")
    for cid in ("J/MNRAS/442/2081", "J/AJ/135/907", "J/ApJ/740/L19", "J/MNRAS/413/2218", "J/ApJ/821/93"):
        try:
            out["readmes"][cid] = fetch_vizier_readme(cid)
            print(f"   ReadMe {cid}: status={out['readmes'][cid].get('status')} len={out['readmes'][cid].get('length', 0)}")
        except Exception as e:
            out["readmes"][cid] = {"error": str(e)}

    print("4. Searching VizieR catalog metadata index for Praesepe/Monitor/HAT/WASP/KELT/PTF/MEarth...")
    for kw in ("Praesepe HATNet", "Praesepe Monitor", "Praesepe KELT", "Praesepe PTF", "Praesepe WASP", "Praesepe variability"):
        try:
            out["keyword_catalog_index"][kw] = search_vizier_catalog_index(kw)
            print(f"   keyword '{kw}': {len(out['keyword_catalog_index'][kw])} catalog matches")
        except Exception as e:
            out["keyword_catalog_index"][kw] = {"error": str(e)}

    out["network_bytes_this_script"] = get_total_bytes()
    sha = save_json(OUT_PATH, out)
    print(f"Saved {OUT_PATH} (sha256={sha}, net_bytes={get_total_bytes()})")


if __name__ == "__main__":
    main()
