"""Deep metadata drill-down on discovered holdings and survey release indices:
1. LCOGT Science Archive: full pagination of public RLEVEL=91 (and RLEVEL=0 summary) frames covering target
2. CADC NOAO deduplicated unique exposures (DECam, NEWFIRM, WIYN Mosaic, KPNO CCD) + Gemini GJ316.1 verification
3. ING / CASU archive proper form query (INT WFC / WHT / JKT)
4. ESO WFCAM complete epoch & filter metadata (all WFCAM epochs within 0.15 deg)
5. HATNet / HATSouth / MEarth / CRTS / ATLAS public documentation & release index metadata
6. VizieR Pan-STARRS DR1 epoch-count metadata (Nd only, no mags; via VizieR CfA, NOT MAST)
7. Crossref API literature metadata check for Monitor project Praesepe, Kovacs+14, Pepper+08, Agueros+11, Delorme+11, Mann+17 (K2-101)

Strictly METADATA ONLY: no light curves, no flux/mag samples, no pixels/images, no spectra/RVs.
"""

import math
import os
import re
import sys
from collections import defaultdict
from datetime import datetime, timezone

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from net_guard import rate_limited_request, save_json, get_total_bytes

RA = 130.146463
DEC = 18.796941
OUT_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "04_deep_drill_and_indices.json")


def tap_csv(endpoint: str, adql: str, timeout: int = 45) -> str:
    try:
        resp = rate_limited_request(
            "POST",
            endpoint,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
            timeout=timeout,
        )
        if resp.status_code != 200:
            return f"HTTP {resp.status_code}: {resp.text[:500]}"
        return resp.text
    except Exception as e:
        return f"EXC: {e}"


def ang_sep_arcmin(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    c = max(-1.0, min(1.0, math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)))
    return math.degrees(math.acos(c)) * 60.0


def main():
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target_j2000": {"ra_deg": RA, "dec_deg": DEC},
        "lcogt_full": {},
        "cadc_dedup_noao_gemini": {},
        "ing_casu_query": {},
        "eso_wfcam_all": {},
        "survey_indices": {},
        "vizier_ps1_meta": {},
        "crossref_literature": {},
    }

    # --- 1. LCOGT Science Archive full metadata pagination (RLEVEL=91 reduced science frames) ---
    print("1. Paginating LCOGT Science Archive public reduced frames (RLEVEL=91) covering target...")
    try:
        url = "https://archive-api.lco.global/frames/"
        params = {
            "covers": f"POINT({RA} {DEC})",
            "OBSTYPE": "EXPOSE",
            "RLEVEL": "91",
            "public": "true",
            "limit": "200",
        }
        all_frames = []
        pages = 0
        next_url = url
        while next_url and pages < 20:
            if pages == 0:
                r = rate_limited_request("GET", next_url, params=params, timeout=30)
            else:
                r = rate_limited_request("GET", next_url, timeout=30)
            r.raise_for_status()
            j = r.json()
            res = j.get("results", [])
            for fr in res:
                all_frames.append({
                    "id": fr.get("id"),
                    "basename": fr.get("basename"),
                    "SITEID": fr.get("SITEID"),
                    "TELID": fr.get("TELID"),
                    "INSTRUME": fr.get("INSTRUME"),
                    "OBJECT": fr.get("OBJECT"),
                    "FILTER": fr.get("FILTER"),
                    "EXPTIME": fr.get("EXPTIME"),
                    "DATE_OBS": fr.get("DATE_OBS"),
                    "PROPID": fr.get("PROPID"),
                    "RLEVEL": fr.get("RLEVEL"),
                })
            next_url = j.get("next")
            pages += 1
            print(f"   LCOGT page {pages}: +{len(res)} frames (total={len(all_frames)}, next={bool(next_url)})")
            if not res:
                break

        # Summarize by PROPID, OBJECT, TELID, FILTER, EXPTIME
        groups = {}
        by_night = defaultdict(lambda: {"count": 0, "first": None, "last": None, "sites": set(), "filters": set(), "exptimes": set(), "objects": set()})
        for fr in all_frames:
            k = f"{fr['PROPID']}|{fr['OBJECT']}|{fr['TELID']}|{fr['FILTER']}|{fr['EXPTIME']}"
            g = groups.setdefault(k, {"count": 0, "sites": set(), "instruments": set(), "min_date": None, "max_date": None, "nights": set()})
            g["count"] += 1
            if fr["SITEID"]:
                g["sites"].add(fr["SITEID"])
            if fr["INSTRUME"]:
                g["instruments"].add(fr["INSTRUME"])
            d = fr["DATE_OBS"] or ""
            if d:
                if g["min_date"] is None or d < g["min_date"]:
                    g["min_date"] = d
                if g["max_date"] is None or d > g["max_date"]:
                    g["max_date"] = d
                night = d[:10]
                g["nights"].add(night)
                bn = by_night[night]
                bn["count"] += 1
                if bn["first"] is None or d < bn["first"]:
                    bn["first"] = d
                if bn["last"] is None or d > bn["last"]:
                    bn["last"] = d
                if fr["SITEID"]:
                    bn["sites"].add(fr["SITEID"])
                if fr["FILTER"]:
                    bn["filters"].add(fr["FILTER"])
                if fr["EXPTIME"] is not None:
                    bn["exptimes"].add(fr["EXPTIME"])
                if fr["OBJECT"]:
                    bn["objects"].add(fr["OBJECT"])

        for k, g in groups.items():
            g["sites"] = sorted(g["sites"])
            g["instruments"] = sorted(g["instruments"])
            g["n_nights"] = len(g["nights"])
            del g["nights"]

        night_list = []
        for night in sorted(by_night.keys()):
            bn = by_night[night]
            night_list.append({
                "ut_date": night,
                "n_frames": bn["count"],
                "first_obs": bn["first"],
                "last_obs": bn["last"],
                "sites": sorted(bn["sites"]),
                "filters": sorted(bn["filters"]),
                "exptimes": sorted(bn["exptimes"]),
                "objects": sorted(bn["objects"]),
            })

        out["lcogt_full"] = {
            "total_rlevel91_frames": len(all_frames),
            "pages_fetched": pages,
            "truncated": bool(next_url),
            "groups": groups,
            "by_ut_date": night_list,
            "sample_first_5": all_frames[:5],
            "sample_last_5": all_frames[-5:],
        }
        print(f"   LCOGT TOTAL RLEVEL=91 frames: {len(all_frames)} across {len(night_list)} UT dates!")
        for k, g in groups.items():
            print(f"     {k}: n={g['count']} nights={g['n_nights']} {g['min_date']}..{g['max_date']} sites={g['sites']}")
    except Exception as e:
        out["lcogt_full"] = {"error": str(e)}
        print("   LCOGT err:", e)

    # Also check K2-101 coordinates via VizieR/Sesame so we know exact separation from EPIC 211904757
    try:
        r_k101 = rate_limited_request("GET", "https://vizier.cfa.harvard.edu/viz-bin/nph-sesame/-oxp/NSV?K2-101", timeout=20)
        m_ra = re.search(r"<jradeg>([0-9.\-+]+)</jradeg>", r_k101.text)
        m_de = re.search(r"<jdedeg>([0-9.\-+]+)</jdedeg>", r_k101.text)
        if m_ra and m_de:
            k_ra, k_de = float(m_ra.group(1)), float(m_de.group(1))
            out["lcogt_full"]["k2_101_j2000"] = {
                "ra_deg": k_ra,
                "dec_deg": k_de,
                "sep_from_epic211904757_arcmin": round(ang_sep_arcmin(RA, DEC, k_ra, k_de), 2),
            }
            print(f"   K2-101 coords: ({k_ra:.5f}, {k_de:.5f}), sep = {out['lcogt_full']['k2_101_j2000']['sep_from_epic211904757_arcmin']} arcmin")
    except Exception as e:
        out["lcogt_full"]["k2_101_error"] = str(e)

    # --- 2. CADC NOAO deduplicated unique exposures & Gemini GJ316.1 verification ---
    CADC_TAP = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
    print("2. Deduplicating CADC NOAO exposures & verifying Gemini IGRINS-2 GJ316.1...")
    out["cadc_dedup_noao_gemini"]["noao_unique_timestamps"] = tap_csv(
        CADC_TAP,
        f"SELECT o.instrument_name, o.proposal_id, o.proposal_pi, p.energy_bandpassName, "
        f"COUNT(DISTINCT p.time_bounds_lower) AS n_unique_exposures, "
        f"COUNT(*) AS n_files, "
        f"MIN(p.time_bounds_lower) AS min_mjd, MAX(p.time_bounds_lower) AS max_mjd "
        f"FROM caom2.Observation AS o JOIN caom2.Plane AS p ON o.obsID = p.obsID "
        f"WHERE INTERSECTS(CIRCLE('ICRS', {RA}, {DEC}, 0.002), p.position_bounds) = 1 "
        f"AND o.collection = 'NOAO' "
        f"GROUP BY o.instrument_name, o.proposal_id, o.proposal_pi, p.energy_bandpassName "
        f"ORDER BY o.instrument_name, min_mjd",
    )
    print("   CADC NOAO unique exposures:\n" + out["cadc_dedup_noao_gemini"]["noao_unique_timestamps"][:1500])

    # Resolve GJ 316.1 via Sesame to verify why Gemini IGRINS-2 appeared in CADC
    try:
        r_gj = rate_limited_request("GET", "https://vizier.cfa.harvard.edu/viz-bin/nph-sesame/-oxp/NSV?GJ+316.1", timeout=20)
        m_ra = re.search(r"<jradeg>([0-9.\-+]+)</jradeg>", r_gj.text)
        m_de = re.search(r"<jdedeg>([0-9.\-+]+)</jdedeg>", r_gj.text)
        if m_ra and m_de:
            g_ra, g_de = float(m_ra.group(1)), float(m_de.group(1))
            out["cadc_dedup_noao_gemini"]["gj316_1_sesame"] = {
                "ra_deg": g_ra,
                "dec_deg": g_de,
                "sep_from_target_arcmin": round(ang_sep_arcmin(RA, DEC, g_ra, g_de), 2),
            }
            print(f"   GJ 316.1 Sesame: ({g_ra:.5f}, {g_de:.5f}), sep={out['cadc_dedup_noao_gemini']['gj316_1_sesame']['sep_from_target_arcmin']} arcmin")
    except Exception as e:
        out["cadc_dedup_noao_gemini"]["gj316_1_error"] = str(e)

    # Also check CADC Gemini position_bounds string for IGRINS-2
    out["cadc_dedup_noao_gemini"]["gemini_bounds"] = tap_csv(
        CADC_TAP,
        f"SELECT TOP 5 o.observationID, o.instrument_name, o.target_name, o.proposal_id, p.position_bounds, p.position_sampleSize "
        f"FROM caom2.Observation AS o JOIN caom2.Plane AS p ON o.obsID = p.obsID "
        f"WHERE INTERSECTS(CIRCLE('ICRS', {RA}, {DEC}, 0.002), p.position_bounds) = 1 "
        f"AND o.collection = 'GEMINI'",
    )

    # --- 3. ING / CASU Archive proper query (INT WFC / WHT / JKT) ---
    print("3. Querying ING/CASU archive (INT/WHT/JKT) with exact form field names...")
    try:
        r_ing = rate_limited_request(
            "POST",
            "http://casu.ast.cam.ac.uk/casuadc/ingarch/query",
            data={
                "coordinates": "08 40 35.15 +18 47 49.0",
                "radius": "15",  # 15 arcmin because INT WFC FOV is 34'x34'
                "telescope": "",
                "instrument": "",
                "waveband": "",
                "objname": "",
                "nightobs": "",
                "pattref": "",
                "runno": "",
            },
            timeout=30,
        )
        out["ing_casu_query"]["status"] = r_ing.status_code
        rows = re.findall(r"<tr[^>]*>(.*?)</tr>", r_ing.text, flags=re.S | re.I)
        parsed = []
        for tr in rows:
            cells = [re.sub(r"<[^>]+>", "", c).strip() for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", tr, flags=re.S | re.I)]
            if cells and len(cells) >= 4:
                parsed.append(cells)
        out["ing_casu_query"]["n_table_rows"] = len(parsed)
        out["ing_casu_query"]["rows_sample"] = parsed[:40]
        print(f"   ING/CASU rows (15' radius): {len(parsed)}")
        for r in parsed[:8]:
            print("    ", r[:10])
    except Exception as e:
        out["ing_casu_query"]["error"] = str(e)
        print("   ING/CASU err:", e)

    # --- 4. ESO TAP WFCAM complete epoch & filter metadata (within 0.15 deg = 9', WFCAM chip is 13.6'x13.6') ---
    ESO_TAP = "https://archive.eso.org/tap_obs/sync"
    print("4. Querying ESO Archive dbo.raw for all WFCAM/VLT/VISTA/VST epochs within 0.15 deg...")
    out["eso_wfcam_all"]["summary_by_inst_prog_date"] = tap_csv(
        ESO_TAP,
        f"SELECT instrument, prog_id, dp_tech, filter_path, COUNT(*) AS n_frames, "
        f"MIN(date_obs) AS min_date, MAX(date_obs) AS max_date, "
        f"MIN(exposure) AS min_exp, MAX(exposure) AS max_exp "
        f"FROM dbo.raw "
        f"WHERE ra BETWEEN {RA-0.15} AND {RA+0.15} AND dec BETWEEN {DEC-0.15} AND {DEC+0.15} "
        f"AND dp_cat = 'SCIENCE' "
        f"GROUP BY instrument, prog_id, dp_tech, filter_path",
        timeout=45,
    )
    print("   ESO dbo.raw 0.15deg summary:\n" + out["eso_wfcam_all"]["summary_by_inst_prog_date"][:1200])

    # --- 5. Public survey indices: HATNet NEA doc, HATSouth, MEarth DRs, CRTS DR2, ATLAS ---
    print("5. Fetching public survey documentation/index pages (HATNet, HATSouth, MEarth, CRTS, ATLAS)...")
    doc_urls = {
        "hatnet_operations": "https://hatnet.org/operations.html",
        "hatnet_discovery_lcs": "https://hatnet.org/planets/discovery-hatlcs.html",
        "hatsouth_home": "https://hatsouth.org/",
        "nea_hatnet_doc": "https://exoplanetarchive.ipac.caltech.edu/docs/HATNetData.html",
        "nea_kelt_doc": "https://exoplanetarchive.ipac.caltech.edu/docs/KELT.html",
        "nea_superwasp_doc": "https://exoplanetarchive.ipac.caltech.edu/docs/SuperWASP.html",
        "mearth_dr_index": "https://lweb.cfa.harvard.edu/MEarth/Data.html",
        "crts_dr2_doc": "http://nesssi.cacr.caltech.edu/DataRelease/",
        "atlas_forcedphot_doc": "https://fallingstar-data.com/forcedphot/",
    }
    for name, url in doc_urls.items():
        try:
            r = rate_limited_request("GET", url, timeout=20)
            # Strip HTML tags for concise readable metadata excerpt
            txt = re.sub(r"<script[^>]*>.*?</script>", " ", r.text, flags=re.S | re.I)
            txt = re.sub(r"<style[^>]*>.*?</style>", " ", txt, flags=re.S | re.I)
            txt = re.sub(r"<[^>]+>", " ", txt)
            txt = re.sub(r"\s+", " ", txt).strip()
            links = sorted(set(re.findall(r'href=["\']([^"\']+)["\']', r.text)))
            out["survey_indices"][name] = {
                "url": r.url,
                "status": r.status_code,
                "text_excerpt": txt[:2500],
                "links_sample": links[:40],
            }
            print(f"   [DOC {r.status_code}] {name}: {len(txt)} chars")
        except Exception as e:
            out["survey_indices"][name] = {"url": url, "error": str(e)}
            print(f"   [DOC ERR] {name}: {e}")

    # --- 6. VizieR Pan-STARRS DR1 (II/349/ps1) epoch-count metadata ONLY (no mags; via VizieR CfA, NOT MAST) ---
    print("6. Checking VizieR II/349/ps1 static detection/epoch-count metadata (10\" cone, NO mags)...")
    try:
        r_ps = rate_limited_request(
            "GET",
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
            params={
                "-source": "II/349/ps1",
                "-c": f"{RA:.6f} +{DEC:.6f}",
                "-c.rs": "10",
                "-out": "_r,objID,RAJ2000,DEJ2000,Epoch,Ns,Nd,gN,rN,iN,zN,yN",
                "-out.max": "5",
            },
            timeout=30,
        )
        out["vizier_ps1_meta"] = {"url": r_ps.url, "status": r_ps.status_code, "raw": r_ps.text[:2500]}
        print("   VizieR PS1:\n" + "\n".join([l for l in r_ps.text.splitlines() if not l.startswith("#")][:8]))
    except Exception as e:
        out["vizier_ps1_meta"] = {"error": str(e)}

    # --- 7. Crossref API literature metadata check (Monitor project, Praesepe campaigns, K2-101) ---
    print("7. Querying Crossref API metadata for Monitor project & Praesepe ground surveys...")
    crossref_queries = {
        "monitor_project_clusters": "Monitor project open cluster transits Aigrain Irwin",
        "monitor_praesepe": "Monitor project Praesepe",
        "kovacs2014_hatnet_praesepe": "A search for transiting planets in Praesepe HATNet Kovacs 2014",
        "pepper2008_kelt_praesepe": "KELT Praesepe Pepper 2008",
        "agueros2011_ptf_praesepe": "Palomar Transient Factory Open Cluster Survey Praesepe Agueros",
        "delorme2011_wasp_praesepe": "SuperWASP Praesepe Delorme 2011",
        "mann2017_k2_101": "Zodiacal Exoplanets in Time K2-101 Praesepe Mann",
    }
    for key, q in crossref_queries.items():
        try:
            rc = rate_limited_request(
                "GET",
                "https://api.crossref.org/works",
                params={"query": q, "rows": "3", "select": "DOI,title,published-print,container-title,author"},
                timeout=20,
            )
            rc.raise_for_status()
            items = rc.json().get("message", {}).get("items", [])
            cleaned = []
            for it in items:
                authors = [a.get("family", "") for a in it.get("author", [])[:4]]
                cleaned.append({
                    "DOI": it.get("DOI"),
                    "title": it.get("title", [""])[0] if it.get("title") else "",
                    "journal": it.get("container-title", [""])[0] if it.get("container-title") else "",
                    "year": it.get("published-print", {}).get("date-parts", [[None]])[0][0],
                    "authors": authors,
                })
            out["crossref_literature"][key] = cleaned
        except Exception as e:
            out["crossref_literature"][key] = {"error": str(e)}

    out["network_bytes_this_script"] = get_total_bytes()
    sha = save_json(OUT_PATH, out)
    print(f"Saved {OUT_PATH} (sha256={sha}, net_bytes={get_total_bytes()})")


if __name__ == "__main__":
    main()
