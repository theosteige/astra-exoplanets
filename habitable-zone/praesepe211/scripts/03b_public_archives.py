"""Query public ground archive metadata endpoints:
- IRSA TAP: PTF/iPTF Level 1 & Level 2 exposure metadata (ptf.ptf_procimg, ptf.ptf_refims, ptf_objects counts only)
- NASA Exoplanet Archive TAP: all tables, SuperWASP & KELT metadata (ID/coords/npts/span only)
- CADC TAP: CFHT, Gemini, UKIRT, etc. caom2 exposure metadata
- NOIRLab Astro Data Archive & Data Lab TAP: DECam, Mayall/Bok/WIYN/SOAR/Gemini exposure metadata
- ESO TAP: VLT, VISTA, VST, La Silla 2.2m exposure metadata
- KOA TAP: Keck NIRC2/OSIRIS/LRIS/MOSFIRE/DEIMOS/HIRES/etc. exposure metadata
- SDSS DR18 SkyServer: imaging frame metadata (run/camcol/field/MJD/seeing only)

Strictly METADATA ONLY: NO light curves, NO flux/mag time-series, NO pixels/images, NO spectra/RVs.
"""

import json
import os
import sys
from datetime import datetime, timezone

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from net_guard import rate_limited_request, save_json, get_total_bytes

RA = 130.146463
DEC = 18.796941
OUT_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "03b_public_archives.json")


def tap_csv(endpoint: str, adql: str, timeout: int = 45) -> str:
    resp = rate_limited_request(
        "POST",
        endpoint,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
        timeout=timeout,
    )
    resp.raise_for_status()
    return resp.text


def main():
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target_j2000": {"ra_deg": RA, "dec_deg": DEC},
        "irsa_ptf": {},
        "nea_surveys": {},
        "cadc": {},
        "noirlab": {},
        "eso": {},
        "koa_keck": {},
        "sdss_frames": {},
    }

    # --- 1. IRSA TAP: PTF/iPTF image & exposure metadata ---
    IRSA_TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
    print("1. Querying IRSA TAP for PTF/iPTF exposure metadata...")
    try:
        cols_proc = tap_csv(
            IRSA_TAP,
            "SELECT column_name, datatype, description FROM TAP_SCHEMA.columns WHERE table_name = 'ptf.ptf_procimg'",
        )
        out["irsa_ptf"]["procimg_columns"] = cols_proc
        # Query PTF Level 1 frames covering the exact target sky coordinate (metadata ONLY)
        ptf_summary = tap_csv(
            IRSA_TAP,
            f"SELECT filter, fid, ptf_field, ccdid, COUNT(*) AS n_frames, "
            f"MIN(obsdate) AS min_obsdate, MAX(obsdate) AS max_obsdate, "
            f"MIN(exptime) AS min_exp, MAX(exptime) AS max_exp, "
            f"AVG(fwhmsex) AS mean_fwhm_pix, AVG(lmtmg) AS mean_limmag, "
            f"MIN(obsmjd) AS min_mjd, MAX(obsmjd) AS max_mjd "
            f"FROM ptf.ptf_procimg "
            f"WHERE CONTAINS(POINT('ICRS', {RA}, {DEC}), POLYGON('ICRS', ra1, dec1, ra2, dec2, ra3, dec3, ra4, dec4)) = 1 "
            f"GROUP BY filter, fid, ptf_field, ccdid",
            timeout=60,
        )
        out["irsa_ptf"]["procimg_summary_by_field_filter"] = ptf_summary
        print("   PTF procimg summary:\n" + ptf_summary[:1200])
    except Exception as e:
        out["irsa_ptf"]["procimg_error"] = str(e)
        print("   PTF procimg err:", e)

    # Try simpler column subset if lmtmg/fwhmsex name differs
    if "procimg_error" in out["irsa_ptf"] or "ERROR" in out["irsa_ptf"].get("procimg_summary_by_field_filter", ""):
        try:
            # Parse actual column names from procimg_columns
            col_lines = [ln.split(",")[0].strip().strip('"') for ln in out["irsa_ptf"].get("procimg_columns", "").splitlines()[1:] if ln.strip()]
            out["irsa_ptf"]["procimg_colname_list"] = col_lines
            print("   PTF procimg cols:", col_lines[:35])
            ptf_basic = tap_csv(
                IRSA_TAP,
                f"SELECT fid, ptffield, ccdid, COUNT(*) AS n_frames, MIN(obsdate) AS min_obs, MAX(obsdate) AS max_obs, "
                f"MIN(exptime) AS min_exp, MAX(exptime) AS max_exp, AVG(fwhmsex) AS avg_fwhm, AVG(limitmag) AS avg_limmag "
                f"FROM ptf.ptf_procimg "
                f"WHERE CONTAINS(POINT('ICRS', {RA}, {DEC}), POLYGON('ICRS', ra1, dec1, ra2, dec2, ra3, dec3, ra4, dec4)) = 1 "
                f"GROUP BY fid, ptffield, ccdid",
                timeout=60,
            )
            out["irsa_ptf"]["procimg_summary_basic"] = ptf_basic
            print("   PTF procimg basic:\n" + ptf_basic[:1200])
        except Exception as e2:
            out["irsa_ptf"]["procimg_basic_error"] = str(e2)
            print("   PTF procimg basic err:", e2)

    # Also check PTF Objects table columns & count metadata ONLY (no mag/flux!)
    try:
        cols_obj = tap_csv(
            IRSA_TAP,
            "SELECT column_name, description FROM TAP_SCHEMA.columns WHERE table_name = 'ptf_objects'",
        )
        out["irsa_ptf"]["ptf_objects_columns"] = cols_obj[:2500]
        ptf_obj_meta = tap_csv(
            IRSA_TAP,
            f"SELECT oid, ra, dec, fid, ngoodobs, nobs, transient_flag "
            f"FROM ptf_objects "
            f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, 0.003)) = 1",
            timeout=45,
        )
        out["irsa_ptf"]["ptf_objects_within_10arcsec"] = ptf_obj_meta
        print("   PTF objects within 10\":\n" + ptf_obj_meta[:600])
    except Exception as e:
        out["irsa_ptf"]["ptf_objects_error"] = str(e)
        print("   PTF objects err:", e)

    # --- 2. NASA Exoplanet Archive TAP: full table list + SuperWASP & KELT metadata ---
    NEA_TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
    print("2. Querying NASA Exoplanet Archive TAP (SuperWASP, KELT, all tables)...")
    try:
        all_nea = tap_csv(NEA_TAP, "SELECT table_name, description FROM TAP_SCHEMA.tables")
        out["nea_surveys"]["all_tables_csv"] = all_nea
        sw_cols = tap_csv(NEA_TAP, "SELECT column_name, description FROM TAP_SCHEMA.columns WHERE table_name = 'superwasptimeseries'")
        out["nea_surveys"]["superwasp_columns"] = sw_cols
        kelt_cols = tap_csv(NEA_TAP, "SELECT column_name, description FROM TAP_SCHEMA.columns WHERE table_name = 'kelttimeseries'")
        out["nea_surveys"]["kelt_columns"] = kelt_cols
        # Check SuperWASP within 60 arcsec AND within 15 arcmin (footprint check), metadata cols only
        sw_hit = tap_csv(
            NEA_TAP,
            f"SELECT TOP 10 sourceid, ra, dec, npts, obsstart, obsstop, tile "
            f"FROM superwasptimeseries "
            f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, 0.017)) = 1",
        )
        out["nea_surveys"]["superwasp_within_60arcsec"] = sw_hit
        print("   NEA SuperWASP within 60\":\n" + sw_hit[:400])
    except Exception as e:
        out["nea_surveys"]["error"] = str(e)
        print("   NEA err:", e)

    try:
        # Check KELT within 60 arcsec AND within 1 deg (footprint check) using only non-photometric columns
        kelt_hit = tap_csv(
            NEA_TAP,
            f"SELECT TOP 10 kelt_sourceid, ra, dec, kelt_field, kelt_orientation, npts, obsstart, obsstop "
            f"FROM kelttimeseries "
            f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, 0.017)) = 1",
        )
        out["nea_surveys"]["kelt_within_60arcsec"] = kelt_hit
        kelt_near = tap_csv(
            NEA_TAP,
            f"SELECT TOP 5 kelt_sourceid, ra, dec, kelt_field, kelt_orientation, npts, obsstart, obsstop "
            f"FROM kelttimeseries "
            f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, 0.5)) = 1",
        )
        out["nea_surveys"]["kelt_footprint_30arcmin"] = kelt_near
        print("   NEA KELT within 60\":\n" + kelt_hit[:400])
        print("   NEA KELT within 30':\n" + kelt_near[:400])
    except Exception as e:
        out["nea_surveys"]["kelt_error"] = str(e)
        print("   NEA KELT err:", e)

    # --- 3. CADC TAP: CFHT, Gemini, UKIRT, Subaru, etc. ---
    CADC_TAP = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
    print("3. Querying CADC TAP (CFHT, Gemini, etc.)...")
    try:
        # Summary by collection, instrument, proposal, bandpass, calibrationLevel
        cadc_summary = tap_csv(
            CADC_TAP,
            f"SELECT o.collection, o.instrument_name, o.proposal_id, p.energy_bandpassName, p.dataProductType, "
            f"COUNT(DISTINCT o.observationID) AS n_obs, "
            f"MIN(p.time_bounds_lower) AS min_mjd, MAX(p.time_bounds_upper) AS max_mjd, "
            f"MIN(p.time_exposure) AS min_exp, MAX(p.time_exposure) AS max_exp, "
            f"MIN(p.position_sampleSize) AS min_pixscale_deg "
            f"FROM caom2.Observation AS o JOIN caom2.Plane AS p ON o.obsID = p.obsID "
            f"WHERE INTERSECTS(CIRCLE('ICRS', {RA}, {DEC}, 0.002), p.position_bounds) = 1 "
            f"AND o.collection NOT IN ('HST', 'JWST', 'TESS', 'KEPLER', 'K2', 'GALEX', 'WISE', 'NEOWISE', 'SPITZER', 'HERSCHEL', 'CHANDRA', 'XMM', 'IRIS', 'DSS') "
            f"GROUP BY o.collection, o.instrument_name, o.proposal_id, p.energy_bandpassName, p.dataProductType",
            timeout=60,
        )
        out["cadc"]["summary_ground"] = cadc_summary
        print("   CADC ground summary:\n" + cadc_summary[:1500])

        # Also list individual CFHT / GEMINI / SUBARU / UKIRT observation IDs (up to 100 rows, metadata only)
        cadc_list = tap_csv(
            CADC_TAP,
            f"SELECT TOP 150 o.collection, o.instrument_name, o.observationID, o.proposal_id, o.proposal_pi, "
            f"o.target_name, p.energy_bandpassName, p.time_bounds_lower, p.time_exposure, p.calibrationLevel, p.dataRelease "
            f"FROM caom2.Observation AS o JOIN caom2.Plane AS p ON o.obsID = p.obsID "
            f"WHERE INTERSECTS(CIRCLE('ICRS', {RA}, {DEC}, 0.002), p.position_bounds) = 1 "
            f"AND o.collection IN ('CFHT', 'GEMINI', 'SUBARU', 'UKIRT', 'JCMT', 'DAO', 'MEGAPIPE', 'CFHTTERAPIX', 'OMM', 'BASS') "
            f"AND p.calibrationLevel >= 1 "
            f"ORDER BY o.collection, p.time_bounds_lower",
            timeout=60,
        )
        out["cadc"]["individual_obs_sample"] = cadc_list
    except Exception as e:
        out["cadc"]["error"] = str(e)
        print("   CADC err:", e)

    # --- 4. NOIRLab Astro Data Archive (DECam, Blanco, Mayall, Bok, WIYN, SOAR, Gemini) ---
    print("4. Querying NOIRLab Astro Data Archive (POST advsearch metadata)...")
    try:
        payload = {
            "outfields": [
                "archive_filename", "instrument", "telescope", "date_obs", "exposure",
                "ifilter", "proc_type", "prod_type", "seeing", "proposal", "release_date", "obs_type", "ra_center", "dec_center"
            ],
            "search": [
                ["coordinates", [RA, DEC], 0.002],
                ["obs_type", "object"],
            ],
        }
        r_nl = rate_limited_request(
            "POST",
            "https://astroarchive.noirlab.edu/api/advsearch/find/?limit=500",
            json=payload,
            timeout=45,
        )
        out["noirlab"]["astroarchive_status"] = r_nl.status_code
        if r_nl.status_code == 200:
            data_nl = r_nl.json()
            out["noirlab"]["astroarchive_count"] = len(data_nl) - 1 if isinstance(data_nl, list) and data_nl else 0
            # Summarize by telescope, instrument, proc_type, filter
            rows_nl = data_nl[1:] if isinstance(data_nl, list) and len(data_nl) > 1 else []
            summary_nl = {}
            for r in rows_nl:
                key = f"{r.get('telescope')}|{r.get('instrument')}|{r.get('proc_type')}|{r.get('prod_type')}|{r.get('ifilter')}"
                s = summary_nl.setdefault(key, {"count": 0, "min_date": None, "max_date": None, "exptimes": set(), "proposals": set(), "seeings": []})
                s["count"] += 1
                d = r.get("date_obs")
                if d:
                    if s["min_date"] is None or d < s["min_date"]:
                        s["min_date"] = d
                    if s["max_date"] is None or d > s["max_date"]:
                        s["max_date"] = d
                if r.get("exposure") is not None:
                    s["exptimes"].add(r.get("exposure"))
                if r.get("proposal"):
                    s["proposals"].add(r.get("proposal"))
                if r.get("seeing") is not None:
                    s["seeings"].append(r.get("seeing"))
            # Convert sets to lists
            for k, v in summary_nl.items():
                v["exptimes"] = sorted(v["exptimes"])[:10]
                v["proposals"] = sorted(v["proposals"])[:10]
                v["median_seeing"] = sorted(v["seeings"])[len(v["seeings"])//2] if v["seeings"] else None
                del v["seeings"]
            out["noirlab"]["astroarchive_summary"] = summary_nl
            out["noirlab"]["sample_rows"] = rows_nl[:20]
            print(f"   NOIRLab AstroArchive: {len(rows_nl)} object files; groups={len(summary_nl)}")
            for k, v in list(summary_nl.items())[:15]:
                print(f"     {k}: n={v['count']} dates={v['min_date']}..{v['max_date']} exp={v['exptimes']}")
        else:
            out["noirlab"]["astroarchive_preview"] = r_nl.text[:500]
            print(f"   NOIRLab AstroArchive status={r_nl.status_code}: {r_nl.text[:250]}")
    except Exception as e:
        out["noirlab"]["astroarchive_error"] = str(e)
        print("   NOIRLab AstroArchive err:", e)

    # Also check NOIRLab Data Lab NSC DR2 exposure coverage (metadata ONLY: nsc_dr2.exposure)
    try:
        nsc_exp = tap_csv(
            "https://datalab.noirlab.edu/tap/sync",
            f"SELECT instrument, filter, COUNT(*) AS n_exp, MIN(mjd) AS min_mjd, MAX(mjd) AS max_mjd, "
            f"MIN(exptime) AS min_exptime, MAX(exptime) AS max_exptime, AVG(fwhm) AS mean_fwhm_arcsec "
            f"FROM nsc_dr2.exposure "
            f"WHERE q3c_radial_query(ra, dec, {RA}, {DEC}, 1.2) "
            f"GROUP BY instrument, filter",
            timeout=45,
        )
        out["noirlab"]["nsc_dr2_exposures_within_1p2deg"] = nsc_exp
        print("   NOIRLab NSC DR2 exposures within 1.2 deg:\n" + nsc_exp[:600])
    except Exception as e:
        out["noirlab"]["nsc_dr2_error"] = str(e)
        print("   NOIRLab NSC DR2 err:", e)

    # --- 5. ESO TAP (VLT, VISTA, VST, La Silla 2.2m WFI, NTT, etc.) ---
    ESO_TAP = "https://archive.eso.org/tap_obs/sync"
    print("5. Querying ESO Archive TAP (ivoa.ObsCore)...")
    try:
        eso_res = tap_csv(
            ESO_TAP,
            f"SELECT TOP 100 obs_collection, instrument_name, dp_id, dataproduct_type, calib_level, "
            f"t_min, t_max, t_exptime, em_min, em_max, s_resolution, proposal_id, ob_id "
            f"FROM ivoa.ObsCore "
            f"WHERE INTERSECTS(s_region, CIRCLE('ICRS', {RA}, {DEC}, 0.005)) = 1",
            timeout=45,
        )
        out["eso"]["obscore_within_18arcsec"] = eso_res
        # Also query raw frames in dbo.raw if available
        eso_raw = tap_csv(
            ESO_TAP,
            f"SELECT TOP 100 dp_id, instrument, dp_cat, dp_type, dp_tech, date_obs, exposure, filter_path, prog_id, object "
            f"FROM dbo.raw "
            f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, 0.05)) = 1 "
            f"AND dp_cat = 'SCIENCE'",
            timeout=45,
        )
        out["eso"]["raw_science_within_3arcmin"] = eso_raw
        print("   ESO ObsCore:\n" + eso_res[:600])
        print("   ESO raw:\n" + eso_raw[:600])
    except Exception as e:
        out["eso"]["error"] = str(e)
        print("   ESO err:", e)

    # --- 6. KOA (Keck Observatory Archive) TAP ---
    KOA_TAP = "https://koa.ipac.caltech.edu/TAP/sync"
    print("6. Querying KOA TAP (Keck instruments)...")
    try:
        # Get column names of koa_nirc2 first
        n2_cols = tap_csv(KOA_TAP, "SELECT column_name FROM TAP_SCHEMA.columns WHERE table_name = 'koa_nirc2'")
        out["koa_keck"]["nirc2_columns"] = [c.strip().strip('"') for c in n2_cols.splitlines()[1:] if c.strip()]
        # Check ALL major Keck imaging/AO/spectrograph tables within 60 arcsec (cone radius 0.017 deg)
        for tbl in ("koa_nirc2", "koa_osiris", "koa_nirc", "koa_lris", "koa_mosfire", "koa_deimos", "koa_hires", "koa_esi", "koa_nirspec", "koa_nires", "koa_kcwi", "koa_kpf"):
            try:
                res = tap_csv(
                    KOA_TAP,
                    f"SELECT COUNT(*) AS n_obs FROM {tbl} WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, 0.017)) = 1",
                    timeout=30,
                )
                out["koa_keck"][tbl] = res.strip()
                if not res.strip().endswith("\n0") and not res.strip().endswith("0"):
                    print(f"   KOA {tbl}: {res.strip()}")
            except Exception as ek:
                out["koa_keck"][tbl] = f"ERR: {ek}"
        print("   KOA counts:", {k: v.splitlines()[-1] if isinstance(v, str) else v for k, v in out["koa_keck"].items() if k.startswith("koa_")})
    except Exception as e:
        out["koa_keck"]["error"] = str(e)
        print("   KOA err:", e)

    # --- 7. SDSS DR18 SkyServer imaging frame metadata (run/camcol/field/MJD/seeing ONLY) ---
    print("7. Querying SDSS DR18 SkyServer imaging frame metadata...")
    try:
        sql = (
            f"SELECT f.run, f.rerun, f.camcol, f.field, f.mjd_u, f.mjd_g, f.mjd_r, f.mjd_i, f.mjd_z, "
            f"f.psfWidth_r, f.score, f.quality, f.raMin, f.raMax, f.decMin, f.decMax "
            f"FROM Field AS f "
            f"WHERE {RA} BETWEEN f.raMin AND f.raMax AND {DEC} BETWEEN f.decMin AND f.decMax"
        )
        r_sdss = rate_limited_request(
            "GET",
            "https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch",
            params={"cmd": sql, "format": "json"},
            timeout=30,
        )
        r_sdss.raise_for_status()
        out["sdss_frames"] = r_sdss.json()
        rows_s = out["sdss_frames"][0]["Rows"] if out["sdss_frames"] else []
        print(f"   SDSS DR18 fields covering target: {len(rows_s)}")
        for row in rows_s[:10]:
            print("    ", row)
    except Exception as e:
        out["sdss_frames"] = {"error": str(e)}
        print("   SDSS err:", e)

    out["network_bytes_this_script"] = get_total_bytes()
    sha = save_json(OUT_PATH, out)
    print(f"Saved {OUT_PATH} (sha256={sha}, net_bytes={get_total_bytes()})")


if __name__ == "__main__":
    main()
