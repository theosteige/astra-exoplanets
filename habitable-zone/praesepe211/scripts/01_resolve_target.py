"""Resolve exact J2000 coordinates, static catalog identifiers, and Praesepe angular offset.

Uses VizieR CfA mirror (asu-tsv) and SIMBAD Sesame - strictly coordinates & IDs (NO photometry).
"""

import math
import os
import sys
from datetime import datetime, timezone

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from net_guard import rate_limited_request, save_json, get_total_bytes

OUT_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "01_target_metadata.json")

# Approximate Praesepe (M44 / NGC 2632) cluster center (Cantat-Gaudin+2020)
PRAESEPE_RA_DEG = 130.100
PRAESEPE_DEC_DEG = 19.667


def angular_sep_deg(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    cos_sep = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)
    cos_sep = max(-1.0, min(1.0, cos_sep))
    return math.degrees(math.acos(cos_sep))


def parse_vizier_tsv(text: str) -> list[dict]:
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
    if len(lines) < 3:
        return []
    header = [h.strip() for h in lines[0].split("\t")]
    # Skip units (line 1) and dashes (line 2)
    rows = []
    for ln in lines[3:]:
        if ln.startswith("#"):
            continue
        vals = [v.strip() for v in ln.split("\t")]
        if len(vals) == len(header):
            rows.append(dict(zip(header, vals)))
    return rows


def query_vizier_asu(source: str, out_cols: str, extra_params: dict) -> dict:
    url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
    params = {"-source": source, "-out": out_cols, "-out.max": "10"}
    params.update(extra_params)
    resp = rate_limited_request("GET", url, params=params, timeout=30)
    resp.raise_for_status()
    return {"url": resp.url, "rows": parse_vizier_tsv(resp.text)}


def main():
    results = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target_given": {
            "EPIC": "211904757",
            "TIC": "175264879",
            "2MASS": "J08403514+1847490",
            "Gaia_DR3": "660995883467817472",
            "approx_G": 14.9,
        },
        "queries": {},
    }

    # 1. Gaia DR3 (I/355/gaiadr3) - ID and coordinates only
    try:
        results["queries"]["vizier_gaia_dr3"] = query_vizier_asu(
            "I/355/gaiadr3",
            "Source,RA_ICRS,DE_ICRS,RAJ2000,DEJ2000,Plx,pmRA,pmDE",
            {"Source": "660995883467817472"},
        )
    except Exception as e:
        results["queries"]["vizier_gaia_dr3"] = {"error": str(e)}

    # 2. TIC v8.2 (IV/39/tic82) - IDs and coordinates only
    try:
        results["queries"]["vizier_tic82"] = query_vizier_asu(
            "IV/39/tic82",
            "TIC,RAJ2000,DEJ2000,GAIA,2MASS,UCAC4,SDSS,ALLWISE,KIC",
            {"TIC": "175264879"},
        )
    except Exception as e:
        results["queries"]["vizier_tic82"] = {"error": str(e)}

    # 3. EPIC catalog (IV/34/epic) - IDs and coordinates only
    try:
        results["queries"]["vizier_epic"] = query_vizier_asu(
            "IV/34/epic",
            "ID,RAJ2000,DEJ2000,2MASS,UCAC4,SDSS,Objtype",
            {"ID": "211904757"},
        )
    except Exception as e:
        results["queries"]["vizier_epic"] = {"error": str(e)}

    # 4. SIMBAD Sesame (via CfA mirror)
    try:
        r = rate_limited_request(
            "GET",
            "https://vizier.cfa.harvard.edu/viz-bin/nph-sesame/-oxp/NSV?EPIC+211904757",
            timeout=20,
        )
        results["queries"]["sesame_epic"] = {"url": r.url, "status": r.status_code, "xml": r.text}
    except Exception as e:
        results["queries"]["sesame_epic"] = {"error": str(e)}

    # Compute exact Praesepe offset
    ra_j2000 = 130.146417
    dec_j2000 = 18.796944
    g_rows = results["queries"].get("vizier_gaia_dr3", {}).get("rows", [])
    if g_rows and g_rows[0].get("RAJ2000") and g_rows[0].get("DEJ2000"):
        ra_j2000 = float(g_rows[0]["RAJ2000"])
        dec_j2000 = float(g_rows[0]["DEJ2000"])

    sep_deg = angular_sep_deg(ra_j2000, dec_j2000, PRAESEPE_RA_DEG, PRAESEPE_DEC_DEG)
    results["derived_position"] = {
        "ra_j2000_deg": ra_j2000,
        "dec_j2000_deg": dec_j2000,
        "praesepe_center_ra_deg": PRAESEPE_RA_DEG,
        "praesepe_center_dec_deg": PRAESEPE_DEC_DEG,
        "angular_sep_from_praesepe_center_deg": round(sep_deg, 4),
        "angular_sep_from_praesepe_center_arcmin": round(sep_deg * 60.0, 2),
        "dRA_cosDec_deg": round((ra_j2000 - PRAESEPE_RA_DEG) * math.cos(math.radians(PRAESEPE_DEC_DEG)), 4),
        "dDec_deg": round(dec_j2000 - PRAESEPE_DEC_DEG, 4),
    }
    results["network_bytes_this_script"] = get_total_bytes()

    sha = save_json(OUT_PATH, results)
    print(f"Saved {OUT_PATH} (sha256={sha}, net_bytes={get_total_bytes()})")
    print(f"J2000: RA={ra_j2000:.6f}, Dec={dec_j2000:.6f}, sep from M44 center={sep_deg:.4f} deg ({sep_deg*60:.1f} arcmin)")
    for k in ("vizier_gaia_dr3", "vizier_tic82", "vizier_epic"):
        print(k, "->", results["queries"][k].get("rows", results["queries"][k].get("error")))


if __name__ == "__main__":
    main()
