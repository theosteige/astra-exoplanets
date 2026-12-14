"""Query metadata for HATNet (Kovacs+14 & hatnet.org), SuperWASP (CERIT), KELT/Exoplanet Archive TAP,
MEarth public index, IRSA TAP (PTF/iPTF exposure metadata), and KOA (Keck metadata).

Strictly METADATA ONLY: no light curves, no observation-level fluxes/mags, no images/pixels.
"""

import os
import re
import sys
from datetime import datetime, timezone

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from net_guard import rate_limited_request, save_json, get_total_bytes

RA = 130.146463
DEC = 18.796941
OUT_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "03a_surveys_and_irsa.json")


def tap_query(endpoint: str, adql: str, fmt: str = "json") -> dict:
    resp = rate_limited_request(
        "POST",
        endpoint,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": fmt, "QUERY": adql},
        timeout=45,
    )
    resp.raise_for_status()
    if fmt == "json":
        return resp.json()
    return {"text": resp.text}


def main():
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target_j2000": {"ra_deg": RA, "dec_deg": DEC},
        "kovacs14_metadata": {},
        "cerit_superwasp": {},
        "exoplanet_archive_tap": {},
        "irsa_ptf_metadata": {},
        "koa_keck_metadata": {},
        "hatnet_web_index": {},
        "mearth_web_index": {},
    }

    # 1. Kovacs+14 (J/MNRAS/442/2081) full table metadata & spatial coverage (NO light curves!)
    print("1. Querying VizieR metadata & nearest entry for Kovacs+14 (J/MNRAS/442/2081)...")
    try:
        r_meta = rate_limited_request(
            "GET",
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
            params={"-source": "J/MNRAS/442/2081", "-meta.all": "", "-out.max": "1"},
            timeout=30,
        )
        # Keep only comment/metadata lines
        meta_lines = [ln for ln in r_meta.text.splitlines() if ln.startswith("#")]
        # Nearest 5 stars in J/MNRAS/442/2081 within 60 arcmin (ONLY _r, _RAJ2000, _DEJ2000, HAT/2MASS ID - no mags/LCs)
        r_near = rate_limited_request(
            "GET",
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
            params={
                "-source": "J/MNRAS/442/2081/table2",
                "-c": f"{RA:.6f} +{DEC:.6f}",
                "-c.rm": "60",
                "-out": "_r,_RAJ2000,_DEJ2000",
                "-sort": "_r",
                "-out.max": "5",
            },
            timeout=30,
        )
        # Also try generic J/MNRAS/442/2081 nearest 5
        r_near_all = rate_limited_request(
            "GET",
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
            params={
                "-source": "J/MNRAS/442/2081",
                "-c": f"{RA:.6f} +{DEC:.6f}",
                "-c.rm": "60",
                "-out": "_r,_RAJ2000,_DEJ2000",
                "-sort": "_r",
                "-out.max": "5",
            },
            timeout=30,
        )
        out["kovacs14_metadata"] = {
            "meta_lines": meta_lines[:150],
            "nearest_within_60arcmin_raw": r_near_all.text[:2500],
        }
        print(f"   Kovacs+14 meta lines: {len(meta_lines)}")
    except Exception as e:
        out["kovacs14_metadata"] = {"error": str(e)}
        print("   ERR:", e)

    # 2. CERIT SuperWASP DR1 search page (metadata table ONLY - never downloading light curve FITS/CSV)
    print("2. Querying CERIT SuperWASP DR1 object search metadata...")
    try:
        r_wasp = rate_limited_request(
            "GET",
            "https://wasp.cerit-sc.cz/search",
            params={"ra": f"{RA:.6f}", "dec": f"{DEC:.6f}", "radius": "0.02", "radiusUnit": "deg", "limit": "10"},
            timeout=30,
        )
        # Strip scripts/styles and parse table cells cleanly
        html = r_wasp.text
        rows = re.findall(r"<tr[^>]*>(.*?)</tr>", html, flags=re.S | re.I)
        parsed_rows = []
        for tr in rows:
            cells = [re.sub(r"<[^>]+>", "", c).strip() for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", tr, flags=re.S | re.I)]
            if cells:
                parsed_rows.append(cells)
        # Extract any 1SWASP IDs mentioned
        swasp_ids = sorted(set(re.findall(r"1SWASP\s+J[0-9]{6}\.[0-9]{2}[+-][0-9]{6}\.[0-9]", html)))
        out["cerit_superwasp"] = {
            "url": r_wasp.url,
            "status": r_wasp.status_code,
            "swasp_ids_within_72arcsec": swasp_ids,
            "parsed_table_rows": parsed_rows[:25],
        }
        print(f"   CERIT SuperWASP: {len(swasp_ids)} IDs within 72 arcsec -> {swasp_ids}")
    except Exception as e:
        out["cerit_superwasp"] = {"error": str(e)}
        print("   ERR:", e)

    # 3. NASA Exoplanet Archive TAP: discover time-series metadata tables (KELT, SuperWASP, HATNet, TrES, XO, etc.)
    print("3. Querying NASA Exoplanet Archive TAP_SCHEMA for time-series survey tables...")
    NEA_TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
    try:
        tbls = tap_query(
            NEA_TAP,
            "SELECT table_name, description FROM TAP_SCHEMA.tables "
            "WHERE LOWER(table_name) LIKE '%kelt%' OR LOWER(table_name) LIKE '%wasp%' "
            "OR LOWER(table_name) LIKE '%hat%' OR LOWER(table_name) LIKE '%tres%' "
            "OR LOWER(table_name) LIKE '%xo%' OR LOWER(table_name) LIKE '%ts%' "
            "OR LOWER(description) LIKE '%time series%' OR LOWER(description) LIKE '%light curve%'",
            fmt="csv",
        )
        out["exoplanet_archive_tap"]["tables_csv"] = tbls["text"]
        print("   NEA TAP tables found:\n" + tbls["text"][:1000])
    except Exception as e:
        out["exoplanet_archive_tap"]["tables_error"] = str(e)
        print("   ERR:", e)

    # 4. IRSA TAP: discover PTF/iPTF/Palomar/KOA tables and query PTF exposure metadata
    print("4. Querying IRSA TAP_SCHEMA for PTF/iPTF/Palomar/ZTF exposure metadata tables...")
    IRSA_TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
    try:
        irsa_tbls = tap_query(
            IRSA_TAP,
            "SELECT table_name, description FROM TAP_SCHEMA.tables "
            "WHERE LOWER(table_name) LIKE 'ptf%' OR LOWER(table_name) LIKE 'iptf%' "
            "OR LOWER(table_name) LIKE '%praesepe%' OR LOWER(table_name) LIKE 'palomar%'",
            fmt="csv",
        )
        out["irsa_ptf_metadata"]["tables_csv"] = irsa_tbls["text"]
        print("   IRSA PTF tables:\n" + irsa_tbls["text"][:1000])
    except Exception as e:
        out["irsa_ptf_metadata"]["tables_error"] = str(e)
        print("   ERR:", e)

    # Query PTF level 1 image/exposure metadata covering target (metadata ONLY: count, dates, filters, seeing, exptime, pid)
    try:
        ptf_cols = tap_query(
            IRSA_TAP,
            "SELECT column_name, description FROM TAP_SCHEMA.columns WHERE table_name = 'ptf_level1'",
            fmt="csv",
        )
        out["irsa_ptf_metadata"]["ptf_level1_columns"] = ptf_cols["text"][:3000]
    except Exception as e:
        out["irsa_ptf_metadata"]["ptf_level1_columns_error"] = str(e)

    try:
        # Spatial containment check on ptf_level1 image footprints (ra1..ra4 / dec1..dec4 or polygon)
        # First check using CONTAINS(POINT('ICRS', ra, dec), poly) or center within 0.35 deg (PTF CCD is ~0.36x0.72 deg)
        ptf_summary = tap_query(
            IRSA_TAP,
            f"SELECT filter, fid, COUNT(*) AS n_exposures, MIN(obsdate) AS min_date, MAX(obsdate) AS max_date, "
            f"MIN(exptime) AS min_exp, MAX(exptime) AS max_exp, AVG(fwhmsex) AS avg_fwhm_pix, AVG(limitmag) AS avg_limmag "
            f"FROM ptf_level1 "
            f"WHERE CONTAINS(POINT('ICRS', {RA}, {DEC}), POLYGON('ICRS', ra1, dec1, ra2, dec2, ra3, dec3, ra4, dec4)) = 1 "
            f"GROUP BY filter, fid",
            fmt="csv",
        )
        out["irsa_ptf_metadata"]["ptf_level1_summary_by_filter"] = ptf_summary["text"]
        print("   PTF Level 1 exposures covering target:\n" + ptf_summary["text"])
    except Exception as e:
        out["irsa_ptf_metadata"]["ptf_level1_summary_error"] = str(e)
        print("   PTF Level 1 summary err:", e)

    # 5. KOA (Keck Observatory Archive) TAP check for Keck AO / imaging / observations metadata
    print("5. Probing KOA (Keck Observatory Archive) TAP...")
    KOA_TAP = "https://koa.ipac.caltech.edu/TAP/sync"
    try:
        koa_tbls = tap_query(
            KOA_TAP,
            "SELECT table_name, description FROM TAP_SCHEMA.tables WHERE table_name LIKE 'koa%'",
            fmt="csv",
        )
        out["koa_keck_metadata"]["tables_csv"] = koa_tbls["text"][:2000]
        print("   KOA tables:\n" + koa_tbls["text"][:600])
        # Check KOA public observation metadata within 60 arcsec (strictly exposure metadata, no files/spectra/images)
        koa_obs = tap_query(
            KOA_TAP,
            f"SELECT koaid, instrument, imagetyp, targname, date_obs, elaptime, filter, dispunit, propint "
            f"FROM koa_nirc2 WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, 0.02)) = 1",
            fmt="csv",
        )
        out["koa_keck_metadata"]["nirc2_within_72arcsec"] = koa_obs["text"]
        print("   KOA NIRC2:\n" + koa_obs["text"][:400])
    except Exception as e:
        out["koa_keck_metadata"]["error"] = str(e)
        print("   KOA err:", e)

    # 6. HATNet public website index links
    print("6. Checking hatnet.org and MEarth index links...")
    try:
        r_hat = rate_limited_request("GET", "https://hatnet.org/", timeout=20)
        links = sorted(set(re.findall(r'href=["\']([^"\']+)["\']', r_hat.text)))
        out["hatnet_web_index"] = {"url": r_hat.url, "status": r_hat.status_code, "links": links[:80]}
        # Also check hatnet.org/data/ or /planets/ or /lcs/
        for sub in ("data/", "data/lcs.html", "pages/data.html"):
            try:
                rs = rate_limited_request("GET", f"https://hatnet.org/{sub}", timeout=15)
                out["hatnet_web_index"][sub] = {"status": rs.status_code, "preview": rs.text[:1500]}
            except Exception as e2:
                out["hatnet_web_index"][sub] = {"error": str(e2)}
    except Exception as e:
        out["hatnet_web_index"] = {"error": str(e)}

    # 7. MEarth public website redirect & DR index
    try:
        r_me = rate_limited_request("GET", "https://lweb.cfa.harvard.edu/MEarth/", timeout=20)
        out["mearth_web_index"]["root"] = {"url": r_me.url, "text": r_me.text[:1000]}
        m = re.search(r'url=([^"\'\s>]+)', r_me.text, flags=re.I)
        if m:
            nxt = m.group(1)
            if not nxt.startswith("http"):
                nxt = "https://lweb.cfa.harvard.edu/MEarth/" + nxt.lstrip("/")
            r_me2 = rate_limited_request("GET", nxt, timeout=20)
            links_me = sorted(set(re.findall(r'href=["\']([^"\']+)["\']', r_me2.text)))
            out["mearth_web_index"]["landing"] = {"url": r_me2.url, "status": r_me2.status_code, "links": links_me[:80]}
            print(f"   MEarth landing: {r_me2.url} ({len(links_me)} links)")
    except Exception as e:
        out["mearth_web_index"]["error"] = str(e)

    out["network_bytes_this_script"] = get_total_bytes()
    sha = save_json(OUT_PATH, out)
    print(f"Saved {OUT_PATH} (sha256={sha}, net_bytes={get_total_bytes()})")


if __name__ == "__main__":
    main()
