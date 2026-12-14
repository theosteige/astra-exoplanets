"""Detailed metadata-only queries (resilient try/except per archive):
1. IRSA PTF/iPTF (ptf.ptf_procimg & ptf.ptf_refims) full campaign + per-night cadence metadata
2. NASA Exoplanet Archive TAP: SuperWASP DR1 & KELT exact sky coverage/fields near Praesepe
3. CERIT SuperWASP DR1 wide radius check (verify Praesepe gap in DR1)
4. ESO TAP (indexed s_ra/s_dec box on ivoa.ObsCore & dbo.raw)
5. CADC TAP: detailed Subaru HSC/Suprime-Cam, NOAO DECam/NEWFIRM/Mosaic, Gemini verification
6. NOIRLab Astro Data Archive (/api/advsearch/fasearch/)
7. LCOGT Science Archive public metadata API (archive-api.lco.global)
8. ING / CASU archive metadata query (INT WFC / WHT / JKT)

Strictly METADATA ONLY: no light curves, no flux/mag samples, no pixels/images, no spectra/RVs.
"""

import os
import re
import sys
from datetime import datetime, timezone

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from net_guard import rate_limited_request, save_json, get_total_bytes

RA = 130.146463
DEC = 18.796941
OUT_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "03c_detailed_archives.json")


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


def main():
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target_j2000": {"ra_deg": RA, "dec_deg": DEC},
        "irsa_ptf_detail": {},
        "nea_detail": {},
        "cerit_wasp_wide": {},
        "eso_detail": {},
        "cadc_detail": {},
        "noirlab_fasearch": {},
        "lcogt_archive": {},
        "ing_casu": {},
    }

    # --- 1. IRSA PTF/iPTF detailed exposure metadata ---
    IRSA_TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
    print("1. Querying IRSA PTF/iPTF ptf.ptf_procimg full campaign & per-night cadence metadata...")
    out["irsa_ptf_detail"]["by_field_filter_pi"] = tap_csv(
        IRSA_TAP,
        f"SELECT ptffield, ccdid, fid, filter, ptfprpi, ptfpid, "
        f"COUNT(*) AS n_frames, COUNT(DISTINCT nid) AS n_nights, "
        f"MIN(obsdate) AS min_obsdate, MAX(obsdate) AS max_obsdate, "
        f"MIN(obsmjd) AS min_mjd, MAX(obsmjd) AS max_mjd, "
        f"MIN(exptime) AS min_exp, MAX(exptime) AS max_exp, "
        f"AVG(seeing) AS mean_seeing_arcsec, MIN(seeing) AS min_seeing_arcsec, MAX(seeing) AS max_seeing_arcsec, "
        f"SUM(CASE WHEN photcalflag=1 THEN 1 ELSE 0 END) AS n_photcal "
        f"FROM ptf.ptf_procimg "
        f"WHERE CONTAINS(POINT('ICRS', {RA}, {DEC}), POLYGON('ICRS', ra1, dec1, ra2, dec2, ra3, dec3, ra4, dec4)) = 1 "
        f"GROUP BY ptffield, ccdid, fid, filter, ptfprpi, ptfpid "
        f"ORDER BY n_frames DESC",
        timeout=60,
    )
    # Per-night breakdown (pure timestamp/count/seeing metadata, no fluxes)
    out["irsa_ptf_detail"]["per_night_summary"] = tap_csv(
        IRSA_TAP,
        f"SELECT nid, ptffield, filter, ptfpid, COUNT(*) AS n_frames, "
        f"MIN(obsdate) AS first_obs, MAX(obsdate) AS last_obs, "
        f"MIN(obsmjd) AS min_mjd, MAX(obsmjd) AS max_mjd, "
        f"AVG(exptime) AS avg_exp, AVG(seeing) AS avg_seeing "
        f"FROM ptf.ptf_procimg "
        f"WHERE CONTAINS(POINT('ICRS', {RA}, {DEC}), POLYGON('ICRS', ra1, dec1, ra2, dec2, ra3, dec3, ra4, dec4)) = 1 "
        f"GROUP BY nid, ptffield, filter, ptfpid "
        f"ORDER BY min_mjd",
        timeout=60,
    )
    p_lines = out["irsa_ptf_detail"]["by_field_filter_pi"].splitlines()
    n_lines = out["irsa_ptf_detail"]["per_night_summary"].splitlines()
    print(f"   PTF groups: {max(0, len(p_lines)-1)}, per-night rows: {max(0, len(n_lines)-1)}")

    # --- 2. NASA Exoplanet Archive TAP: SuperWASP DR1 & KELT exact fields/coverage ---
    NEA_TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
    print("2. Querying NASA Exoplanet Archive TAP (SuperWASP & KELT coverage)...")
    out["nea_detail"]["superwasp_60arcsec"] = tap_csv(
        NEA_TAP,
        f"SELECT sourceid, ra, dec, npts, obsstart, obsstop, tile "
        f"FROM superwasptimeseries "
        f"WHERE ra BETWEEN {RA-0.018} AND {RA+0.018} AND dec BETWEEN {DEC-0.017} AND {DEC+0.017}",
    )
    out["nea_detail"]["superwasp_5deg_count"] = tap_csv(
        NEA_TAP,
        f"SELECT COUNT(*) AS n_stars, MIN(dec) AS min_dec, MAX(dec) AS max_dec "
        f"FROM superwasptimeseries "
        f"WHERE ra BETWEEN {RA-2.5} AND {RA+2.5} AND dec BETWEEN {DEC-2.5} AND {DEC+2.5}",
    )
    out["nea_detail"]["kelt_all_fields_bounds"] = tap_csv(
        NEA_TAP,
        "SELECT kelt_field, COUNT(*) AS n_stars, MIN(ra) AS min_ra, MAX(ra) AS max_ra, "
        "MIN(dec) AS min_dec, MAX(dec) AS max_dec, MIN(kelt_mag) AS min_mag, MAX(kelt_mag) AS max_mag "
        "FROM kelttimeseries "
        "GROUP BY kelt_field ORDER BY kelt_field",
    )
    print("   NEA SuperWASP 5deg box:", out["nea_detail"]["superwasp_5deg_count"].strip())
    print("   NEA KELT fields count:", max(0, len(out["nea_detail"]["kelt_all_fields_bounds"].splitlines()) - 1))

    # --- 3. CERIT SuperWASP DR1 wider radius check (0.5 deg & 2 deg) ---
    print("3. Checking CERIT SuperWASP DR1 at 0.5 deg & 2.0 deg radius (Praesepe DR1 gap check)...")
    for rad in ("0.5", "2.0"):
        try:
            rw = rate_limited_request(
                "GET",
                "https://wasp.cerit-sc.cz/search",
                params={"ra": f"{RA:.6f}", "dec": f"{DEC:.6f}", "radius": rad, "radiusUnit": "deg", "limit": "5"},
                timeout=25,
            )
            ids = sorted(set(re.findall(r"1SWASP\s+J[0-9]{6}\.[0-9]{2}[+-][0-9]{6}\.[0-9]", rw.text)))
            out["cerit_wasp_wide"][f"radius_{rad}deg"] = {"status": rw.status_code, "sample_ids": ids, "n_found_in_page": len(ids)}
            print(f"   CERIT radius={rad} deg: {len(ids)} sample IDs -> {ids[:3]}")
        except Exception as e:
            out["cerit_wasp_wide"][f"radius_{rad}deg"] = {"error": str(e)}

    # --- 4. ESO TAP using indexed s_ra/s_dec bounding box ---
    ESO_TAP = "https://archive.eso.org/tap_obs/sync"
    print("4. Querying ESO Archive TAP (indexed s_ra/s_dec box)...")
    out["eso_detail"]["obscore_box"] = tap_csv(
        ESO_TAP,
        f"SELECT TOP 50 obs_collection, instrument_name, dp_id, dataproduct_type, calib_level, "
        f"t_min, t_max, t_exptime, em_min, em_max, s_resolution, proposal_id, s_ra, s_dec "
        f"FROM ivoa.ObsCore "
        f"WHERE s_ra BETWEEN {RA-0.05} AND {RA+0.05} AND s_dec BETWEEN {DEC-0.05} AND {DEC+0.05}",
        timeout=30,
    )
    out["eso_detail"]["raw_science_box"] = tap_csv(
        ESO_TAP,
        f"SELECT TOP 50 dp_id, instrument, dp_cat, dp_type, dp_tech, date_obs, exposure, filter_path, prog_id, object, ra, dec "
        f"FROM dbo.raw "
        f"WHERE ra BETWEEN {RA-0.05} AND {RA+0.05} AND dec BETWEEN {DEC-0.05} AND {DEC+0.05} AND dp_cat = 'SCIENCE'",
        timeout=30,
    )
    print("   ESO ObsCore box:", out["eso_detail"]["obscore_box"].strip()[:300])
    print("   ESO raw box:", out["eso_detail"]["raw_science_box"].strip()[:300])

    # --- 5. CADC TAP detailed check: Subaru HSC/Suprime-Cam, NOAO, Gemini target coords ---
    CADC_TAP = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
    print("5. Querying CADC TAP detailed Subaru, NOAO, and Gemini metadata...")
    out["cadc_detail"]["subaru_all"] = tap_csv(
        CADC_TAP,
        f"SELECT TOP 150 o.collection, o.instrument_name, o.observationID, o.proposal_id, o.target_name, "
        f"p.energy_bandpassName, p.time_bounds_lower, p.time_exposure, p.calibrationLevel, p.dataProductType, "
        f"p.position_sampleSize, p.dataRelease "
        f"FROM caom2.Observation AS o JOIN caom2.Plane AS p ON o.obsID = p.obsID "
        f"WHERE INTERSECTS(CIRCLE('ICRS', {RA}, {DEC}, 0.002), p.position_bounds) = 1 "
        f"AND o.collection IN ('SUBARU', 'SUBARUCADC') "
        f"ORDER BY o.instrument_name, p.time_bounds_lower",
        timeout=45,
    )
    out["cadc_detail"]["gemini_verify"] = tap_csv(
        CADC_TAP,
        f"SELECT TOP 20 o.collection, o.instrument_name, o.observationID, o.proposal_id, o.proposal_pi, "
        f"o.target_name, o.target_position_coordinates_cval1 AS targ_ra, o.target_position_coordinates_cval2 AS targ_dec, "
        f"p.time_bounds_lower, p.time_exposure, p.position_bounds "
        f"FROM caom2.Observation AS o JOIN caom2.Plane AS p ON o.obsID = p.obsID "
        f"WHERE INTERSECTS(CIRCLE('ICRS', {RA}, {DEC}, 0.002), p.position_bounds) = 1 "
        f"AND o.collection = 'GEMINI'",
        timeout=45,
    )
    out["cadc_detail"]["noao_sample"] = tap_csv(
        CADC_TAP,
        f"SELECT TOP 80 o.instrument_name, o.proposal_id, o.proposal_pi, o.target_name, "
        f"o.observationID, p.energy_bandpassName, p.time_bounds_lower, p.time_exposure, p.calibrationLevel "
        f"FROM caom2.Observation AS o JOIN caom2.Plane AS p ON o.obsID = p.obsID "
        f"WHERE INTERSECTS(CIRCLE('ICRS', {RA}, {DEC}, 0.002), p.position_bounds) = 1 "
        f"AND o.collection = 'NOAO' "
        f"ORDER BY o.instrument_name, p.time_bounds_lower",
        timeout=45,
    )
    print("   CADC Subaru rows:", max(0, len(out["cadc_detail"]["subaru_all"].splitlines()) - 1))
    print("   CADC Gemini verify:\n" + out["cadc_detail"]["gemini_verify"][:400])
    print("   CADC NOAO sample rows:", max(0, len(out["cadc_detail"]["noao_sample"].splitlines()) - 1))

    # --- 6. NOIRLab Astro Data Archive (/api/advsearch/fasearch/) ---
    print("6. Querying NOIRLab Astro Data Archive (/api/advsearch/fasearch/)...")
    try:
        payload = {
            "outfields": [
                "archive_filename", "instrument", "telescope", "date_obs", "exposure",
                "ifilter", "proc_type", "prod_type", "seeing", "proposal", "release_date", "obs_type", "ra_center", "dec_center"
            ],
            "search": [
                ["coordinates", [RA, DEC], 0.003],
                ["obs_type", "object"],
            ],
        }
        r_nl = rate_limited_request(
            "POST",
            "https://astroarchive.noirlab.edu/api/advsearch/fasearch/?limit=1000",
            json=payload,
            timeout=60,
        )
        out["noirlab_fasearch"]["status"] = r_nl.status_code
        if r_nl.status_code == 200:
            data_nl = r_nl.json()
            rows_nl = data_nl[1:] if isinstance(data_nl, list) and len(data_nl) > 1 else []
            out["noirlab_fasearch"]["total_rows"] = len(rows_nl)
            summary = {}
            for r in rows_nl:
                key = f"{r.get('telescope')}|{r.get('instrument')}|{r.get('proc_type')}|{r.get('prod_type')}|{r.get('ifilter')}"
                s = summary.setdefault(key, {"count": 0, "min_date": None, "max_date": None, "exptimes": set(), "proposals": set(), "seeings": []})
                s["count"] += 1
                d = r.get("date_obs")
                if d:
                    if s["min_date"] is None or d < s["min_date"]:
                        s["min_date"] = d
                    if s["max_date"] is None or d > s["max_date"]:
                        s["max_date"] = d
                if r.get("exposure") is not None:
                    s["exptimes"].add(round(float(r["exposure"]), 1))
                if r.get("proposal"):
                    s["proposals"].add(r["proposal"])
                if r.get("seeing") is not None:
                    try:
                        s["seeings"].append(float(r["seeing"]))
                    except Exception:
                        pass
            for k, v in summary.items():
                v["exptimes"] = sorted(v["exptimes"])[:15]
                v["proposals"] = sorted(v["proposals"])[:15]
                v["median_seeing"] = round(sorted(v["seeings"])[len(v["seeings"]) // 2], 3) if v["seeings"] else None
                v["min_seeing"] = round(min(v["seeings"]), 3) if v["seeings"] else None
                del v["seeings"]
            out["noirlab_fasearch"]["summary"] = summary
            out["noirlab_fasearch"]["sample_rows"] = rows_nl[:15]
            print(f"   NOIRLab fasearch: {len(rows_nl)} rows, {len(summary)} groups")
            for k, v in list(summary.items())[:15]:
                print(f"     {k}: n={v['count']} dates={v['min_date']}..{v['max_date']} exp={v['exptimes']} med_see={v['median_seeing']}")
        else:
            out["noirlab_fasearch"]["preview"] = r_nl.text[:400]
            print(f"   NOIRLab fasearch status={r_nl.status_code}: {r_nl.text[:200]}")
    except Exception as e:
        out["noirlab_fasearch"]["error"] = str(e)
        print("   NOIRLab fasearch err:", e)

    # --- 7. LCOGT Science Archive public metadata API ---
    print("7. Querying LCOGT Science Archive public metadata API...")
    try:
        r_lco = rate_limited_request(
            "GET",
            "https://archive-api.lco.global/frames/",
            params={
                "covers": f"POINT({RA} {DEC})",
                "OBSTYPE": "EXPOSE",
                "public": "true",
                "limit": "50",
            },
            timeout=30,
        )
        out["lcogt_archive"]["status"] = r_lco.status_code
        if r_lco.status_code == 200:
            j = r_lco.json()
            out["lcogt_archive"]["count"] = j.get("count")
            safe_frames = []
            for fr in j.get("results", [])[:30]:
                safe_frames.append({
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
            out["lcogt_archive"]["sample_metadata"] = safe_frames
            print(f"   LCOGT public frames covering target: {j.get('count')}")
        else:
            out["lcogt_archive"]["preview"] = r_lco.text[:300]
            print(f"   LCOGT status={r_lco.status_code}")
    except Exception as e:
        out["lcogt_archive"]["error"] = str(e)
        print("   LCOGT err:", e)

    # --- 8. ING / CASU Archive (INT WFC / WHT / JKT) metadata query ---
    print("8. Querying ING/CASU archive metadata...")
    try:
        r_ing = rate_limited_request("GET", "http://casu.ast.cam.ac.uk/casuadc/ingarch/query", timeout=20)
        inputs = re.findall(r'<input[^>]+name=["\']([^"\']+)["\']', r_ing.text, flags=re.I)
        selects = re.findall(r'<select[^>]+name=["\']([^"\']+)["\']', r_ing.text, flags=re.I)
        out["ing_casu"]["form_fields"] = {"inputs": sorted(set(inputs)), "selects": sorted(set(selects))}
        r_ing_q = rate_limited_request(
            "POST",
            "http://casu.ast.cam.ac.uk/casuadc/ingarch/query",
            data={
                "coords": "08 40 35.15 +18 47 49.0",
                "box": "2",
                "obstype": "TARGET",
                "action": "Query",
            },
            timeout=30,
        )
        out["ing_casu"]["query_status"] = r_ing_q.status_code
        rows_ing = re.findall(r"<tr[^>]*>(.*?)</tr>", r_ing_q.text, flags=re.S | re.I)
        parsed_ing = []
        for tr in rows_ing[:40]:
            cells = [re.sub(r"<[^>]+>", "", c).strip() for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", tr, flags=re.S | re.I)]
            if cells and any(cells):
                parsed_ing.append(cells)
        out["ing_casu"]["parsed_rows"] = parsed_ing
        print(f"   ING/CASU status={r_ing_q.status_code}, rows={len(parsed_ing)}")
    except Exception as e:
        out["ing_casu"]["error"] = str(e)
        print("   ING/CASU err:", e)

    out["network_bytes_this_script"] = get_total_bytes()
    sha = save_json(OUT_PATH, out)
    print(f"Saved {OUT_PATH} (sha256={sha}, net_bytes={get_total_bytes()})")


if __name__ == "__main__":
    main()
