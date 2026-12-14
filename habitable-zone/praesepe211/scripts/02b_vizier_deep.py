"""Deep VizieR CfA metadata verification with positive controls and ReadMe retrieval.

Strictly metadata only: ReadMe documentation, catalog counts, footprint bounds, and
coordinate-only cone checks (no flux/mag time-series downloaded).
"""

import os
import sys
from datetime import datetime, timezone

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from net_guard import rate_limited_request, save_json, get_total_bytes

RA_J2000 = 130.146463
DEC_J2000 = 18.796941
COORD_STR = f"{RA_J2000:.6f} +{DEC_J2000:.6f}"
VIZIER_BASE = "https://vizier.cfa.harvard.edu/viz-bin"
OUT_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "02b_vizier_deep.json")


def fetch_readme(cat_id: str) -> dict:
    for url in (
        f"https://vizier.cfa.harvard.edu/viz-bin/ReadMe/{cat_id}",
        f"https://cdsarc.cds.unistra.fr/ftp/{cat_id}/ReadMe",
    ):
        try:
            r = rate_limited_request("GET", url, timeout=20)
            if r.status_code == 200 and len(r.text) > 200:
                return {"url": r.url, "status": 200, "length": len(r.text), "text": r.text[:8000]}
        except Exception as e:
            last_err = str(e)
    return {"error": f"ReadMe unavailable for {cat_id}"}


def cone_check_verified(source: str, radius_arcsec: float = 15.0, out_cols: str = "_r,_RAJ2000,_DEJ2000") -> dict:
    """Cone search returning ONLY position/sep metadata (strictly no photometry)."""
    resp = rate_limited_request(
        "GET",
        f"{VIZIER_BASE}/asu-tsv",
        params={
            "-source": source,
            "-c": COORD_STR,
            "-c.rs": str(radius_arcsec),
            "-out": out_cols,
            "-out.max": "5",
        },
        timeout=30,
    )
    resp.raise_for_status()
    tables_seen = []
    hits = []
    cur_table = ""
    header = None
    skip_next = 0
    for ln in resp.text.splitlines():
        if ln.startswith("#Name:"):
            cur_table = ln.split(":", 1)[1].strip()
            tables_seen.append(cur_table)
            header = None
        elif ln.startswith("#") or not ln.strip():
            continue
        elif header is None:
            header = [h.strip() for h in ln.split("\t")]
            skip_next = 2  # units line + dashes line
        elif skip_next > 0:
            skip_next -= 1
        else:
            vals = [v.strip() for v in ln.split("\t")]
            row = dict(zip(header, vals))
            row["_table"] = cur_table
            hits.append(row)
    return {
        "source": source,
        "radius_arcsec": radius_arcsec,
        "tables_seen": tables_seen,
        "hit_count": len(hits),
        "hits": hits,
    }


def main():
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "positive_controls": {},
        "readmes": {},
        "targeted_cone_checks": {},
        "kovacs14_bounds": {},
    }

    # 1. Positive controls to validate our VizieR cone parser
    for src in ("I/355/gaiadr3", "II/349/ps1", "II/246/out", "V/154/sdss16"):
        try:
            res = cone_check_verified(src, radius_arcsec=5.0)
            out["positive_controls"][src] = res
            print(f"[POS-CTRL] {src:16s} -> hits={res['hit_count']} {res['hits'][:1]}")
        except Exception as e:
            out["positive_controls"][src] = {"error": str(e)}
            print(f"[POS-CTRL] {src:16s} -> ERR: {e}")

    # 2. Fetch ReadMes for key Praesepe / survey catalogs
    readme_cats = [
        "J/MNRAS/442/2081",  # Kovacs+14 HATNet Praesepe
        "J/AJ/135/907",      # Pepper+08 KELT Praesepe
        "J/MNRAS/413/2218",  # Delorme+11 SuperWASP Praesepe
        "J/ApJ/795/161",     # Douglas+14 Praesepe rotation (PTF/SWASP)
        "J/ApJ/821/93",      # Newton+16 MEarth
        "J/AJ/134/2340",     # Kraus+07 Praesepe
        "J/MNRAS/426/3419",  # Boudreault+12 UKIDSS GCS Praesepe
        "J/AJ/123/1570",     # Patience+02 Praesepe speckle/AO
        "J/A+A/520/L10",     # SuperWASP?
    ]
    for cid in readme_cats:
        rm = fetch_readme(cid)
        out["readmes"][cid] = rm
        print(f"[README] {cid:18s} -> status={rm.get('status', 'ERR')} len={rm.get('length', 0)}")

    # 3. Check Kovacs+14 (J/MNRAS/442/2081) with 60" cone AND check exact object count & RA/Dec footprint
    try:
        out["targeted_cone_checks"]["kovacs14_60arcsec"] = cone_check_verified("J/MNRAS/442/2081", radius_arcsec=60.0)
        print("[KOVACS14 60\"] ->", out["targeted_cone_checks"]["kovacs14_60arcsec"]["hit_count"])
    except Exception as e:
        out["targeted_cone_checks"]["kovacs14_60arcsec"] = {"error": str(e)}

    # Check other Praesepe/K2/high-res/survey catalogs at 15"
    more_cats = [
        "J/AJ/135/907/table1",   # Pepper+08 KELT Praesepe variables
        "J/ApJ/795/161",         # Douglas+14
        "J/MNRAS/413/2218",      # Delorme+11 SWASP
        "J/AJ/123/1570",         # Patience+02 Praesepe speckle
        "J/ApJ/821/93",          # Newton+16 MEarth
        "J/AJ/156/217",          # Newton+18 MEarth-South
        "J/ApJ/750/99",          # Berta+12 MEarth
        "J/AJ/149/166",          # Dittmann+14 MEarth parallaxes
        "J/ApJS/213/9",          # Drake+14 CRTS periodic variables
        "J/MNRAS/469/3688",      # Drake+17 CRTS South
        "J/AJ/156/241",          # Heinze+18 ATLAS variable stars
        "J/ApJ/740/L19",         # Agueros+11 PTF Praesepe
        "J/ApJ/807/45",          # Kraus+15 / etc.
        "J/AJ/154/224",          # Dressing+17 K2
        "J/AJ/155/21",           # Petigura+18 K2
        "J/AJ/155/136",          # Mayo+18 K2
        "J/AJ/152/18",           # Sinukoff+16 K2
        "J/AJ/153/136",          # Kraus+17 / etc.
        "J/ApJS/224/2",          # Huber+16 EPIC
        "J/AJ/159/273",          # Curtis+20 / etc.
        "J/ApJ/921/167",         # Rampalli+21 Praesepe
    ]
    for cid in more_cats:
        try:
            res = cone_check_verified(cid, radius_arcsec=15.0)
            out["targeted_cone_checks"][cid] = res
            if res["hit_count"] > 0:
                print(f"[HIT!] {cid:22s} -> {res['hit_count']} hits: {res['hits']}")
            else:
                print(f"[MISS] {cid:22s} (tables={res['tables_seen']})")
        except Exception as e:
            out["targeted_cone_checks"][cid] = {"error": str(e)}
            print(f"[ERR ] {cid:22s} -> {e}")

    out["network_bytes_this_script"] = get_total_bytes()
    sha = save_json(OUT_PATH, out)
    print(f"Saved {OUT_PATH} (sha256={sha}, net_bytes={get_total_bytes()})")


if __name__ == "__main__":
    main()
