#!/usr/bin/env python3
"""
Step 1: Query static astronomical image archives and static source catalogs
for EPIC 212609826 / TIC 178927572 / Gaia DR4 3623596635563322112.

STRICT BLINDING: Static images, static imaging metadata, and static source
catalogs ONLY. Zero epoch photometry/astrometry/images, zero spectra/RVs,
zero light curves. Strictly sequential requests (1 active connection).
"""
import hashlib
import json
import os
import sys
import time
import urllib.parse
from datetime import datetime, timezone
from pathlib import Path
import requests

BASE_DIR = Path(__file__).resolve().parent.parent
RAW_DIR = BASE_DIR / "raw_data" / "catalogs"
RAW_DIR.mkdir(parents=True, exist_ok=True)
RECEIPTS_PATH = BASE_DIR / "results" / "catalog_query_receipts.json"
RECEIPTS_PATH.parent.mkdir(parents=True, exist_ok=True)

RA = 199.67311737220714
DEC = -10.367396820388777
GAIA_ID = 3623596635563322112

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "EPIC212609826-StaticImagingAudit/1.0"})

receipts = []


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def fetch_and_save(name: str, url: str, out_rel: str, params=None, method="GET", data=None, timeout=60):
    out_path = RAW_DIR / out_rel
    out_path.parent.mkdir(parents=True, exist_ok=True)
    t0 = datetime.now(timezone.utc).isoformat()
    rec = {
        "name": name,
        "url": url,
        "method": method,
        "params": params,
        "timestamp_utc": t0,
        "output_rel": str(out_path.relative_to(BASE_DIR)),
    }
    try:
        if method == "GET":
            r = SESSION.get(url, params=params, timeout=timeout)
        else:
            r = SESSION.post(url, data=data, params=params, timeout=timeout)
        rec["final_url"] = r.url
        rec["status_code"] = r.status_code
        rec["content_type"] = r.headers.get("Content-Type", "")
        raw = r.content
        rec["bytes"] = len(raw)
        rec["sha256"] = sha256_bytes(raw)
        out_path.write_bytes(raw)
        rec["ok"] = (200 <= r.status_code < 300)
        print(f"[{r.status_code}] {name:42s} -> {len(raw):8d} bytes | {rec['output_rel']}")
    except Exception as e:
        rec["ok"] = False
        rec["error"] = repr(e)
        print(f"[ERR] {name:42s} -> {e}")
    receipts.append(rec)
    time.sleep(0.25)
    return rec


def main():
    # 1. Gaia DR4 static gaia_source (30 arcsec and 240 arcsec) + gaia_source_environment
    gaia_tap = "https://gea.esac.esa.int/tap-server/tap/sync"
    q_gaia_30 = (
        "SELECT source_id, designation, ref_epoch, ra, dec, ra_error, dec_error, "
        "parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, "
        "astrometric_n_obs_al, astrometric_n_good_obs_al, astrometric_gof_al, "
        "astrometric_chi2_al, astrometric_excess_noise, astrometric_excess_noise_sig, "
        "astrometric_params_solved, ruwe, visibility_periods_used, "
        "ipd_gof_harmonic_amplitude, ipd_gof_harmonic_phase, ipd_frac_multi_peak, ipd_frac_odd_win, "
        "duplicated_source, phot_g_n_obs, phot_g_mean_flux, phot_g_mean_flux_error, phot_g_mean_mag, "
        "phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, phot_bp_rp_excess_factor, "
        "DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', 199.67311737220714, -10.367396820388777))*3600.0 AS sep_arcsec "
        "FROM gaiadr4.gaia_source "
        "WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 199.67311737220714, -10.367396820388777, 0.008333333)) "
        "ORDER BY sep_arcsec ASC"
    )
    fetch_and_save("gaia_dr4_static_30arcsec", gaia_tap, "gaia_dr4_static_30arcsec.csv",
                   params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_gaia_30})

    q_gaia_240 = (
        "SELECT source_id, ra, dec, pmra, pmdec, parallax, ruwe, "
        "phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, "
        "ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, astrometric_excess_noise, "
        "DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', 199.67311737220714, -10.367396820388777))*3600.0 AS sep_arcsec "
        "FROM gaiadr4.gaia_source "
        "WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 199.67311737220714, -10.367396820388777, 0.066666667)) "
        "ORDER BY sep_arcsec ASC"
    )
    fetch_and_save("gaia_dr4_static_240arcsec", gaia_tap, "gaia_dr4_static_240arcsec.csv",
                   params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_gaia_240})

    q_gaia_env_cone = (
        "SELECT TOP 200 * FROM gaiadr4.gaia_source_environment "
        "WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 199.67311737220714, -10.367396820388777, 0.05))"
    )
    fetch_and_save("gaia_dr4_environment_180arcsec", gaia_tap, "gaia_dr4_environment_180arcsec.csv",
                   params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_gaia_env_cone})

    q_gaia_env_target = (
        f"SELECT TOP 50 * FROM gaiadr4.gaia_source_environment "
        f"WHERE parent_source_id={GAIA_ID} OR source_id={GAIA_ID}"
    )
    fetch_and_save("gaia_dr4_environment_target", gaia_tap, "gaia_dr4_environment_target.csv",
                   params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_gaia_env_target})

    # Gaia DR4 nearby M-dwarf CMD comparison sample (static photometry & parallax only)
    q_gaia_cmd = (
        "SELECT TOP 2500 source_id, parallax, parallax_error, phot_g_mean_mag, "
        "phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, ruwe, ipd_frac_multi_peak "
        "FROM gaiadr4.gaia_source "
        "WHERE parallax > 12.0 AND parallax_over_error > 25.0 "
        "AND bp_rp BETWEEN 2.5 AND 3.6 "
        "AND ruwe < 1.15 AND ipd_frac_multi_peak = 0 "
        "AND phot_bp_rp_excess_factor < 1.6"
    )
    fetch_and_save("gaia_dr4_nearby_mdwarf_cmd", gaia_tap, "gaia_dr4_nearby_mdwarf_cmd.csv",
                   params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_gaia_cmd},
                   timeout=90)

    # 2. ESO Archive TAP (static images ONLY)
    eso_tap = "https://archive.eso.org/tap_obs/sync"
    q_eso_obs = (
        "SELECT TOP 200 obs_collection, instrument_name, dataproduct_type, filter, "
        "t_min, t_max, t_exptime, s_ra, s_dec, s_resolution, em_min, em_max, "
        "dp_id, access_url, obs_title, proposal_id "
        "FROM ivoa.obscore "
        "WHERE dataproduct_type = 'image' "
        "AND INTERSECTS(s_region, CIRCLE('ICRS', 199.67311737220714, -10.367396820388777, 0.008333333)) = 1"
    )
    fetch_and_save("eso_obscore_images_30arcsec", eso_tap, "eso_obscore_images_30arcsec.csv",
                   params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_eso_obs})

    q_eso_raw = (
        "SELECT TOP 200 dp_id, instrument, dp_cat, dp_type, dp_tech, filter_path, "
        "date_obs, exposure, ra, dec, prog_id, ob_name "
        "FROM dbo.raw "
        "WHERE dp_cat = 'SCIENCE' AND dp_tech NOT LIKE '%SPECTR%' AND dp_tech NOT LIKE '%IFU%' "
        "AND 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 199.67311737220714, -10.367396820388777, 0.15))"
    )
    fetch_and_save("eso_raw_imaging_9arcmin", eso_tap, "eso_raw_imaging_9arcmin.csv",
                   params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_eso_raw})

    # 3. CADC TAP (HST, JWST, CFHT, Gemini, Subaru, UKIRT, etc. - static images ONLY)
    cadc_tap = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
    q_cadc = (
        "SELECT TOP 200 obs_collection, instrument_name, dataproduct_type, obs_id, "
        "t_min, t_max, t_exptime, s_ra, s_dec, em_min, em_max, proposal_id, access_url "
        "FROM ivoa.ObsCore "
        "WHERE dataproduct_type = 'image' "
        "AND INTERSECTS(s_region, CIRCLE('ICRS', 199.67311737220714, -10.367396820388777, 0.008333333)) = 1"
    )
    fetch_and_save("cadc_obscore_images_30arcsec", cadc_tap, "cadc_obscore_images_30arcsec.csv",
                   params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_cadc})

    # 4. Gemini Observatory Archive JSON summary (metadata only)
    fetch_and_save(
        "gemini_archive_30arcsec",
        f"https://archive.gemini.edu/jsonsummary/ra={RA:.6f}/dec={DEC:.6f}/sr=30s/NotFail",
        "gemini_archive_30arcsec.json",
    )

    # 5. Keck Observatory Archive (KOA TAP - imaging metadata only)
    koa_tap = "https://koa.ipac.caltech.edu/TAP/sync"
    q_koa = (
        "SELECT TOP 100 koaid, instrument, imagetyp, disp, filter, ra, dec, utdatetime, exptime "
        "FROM koa_nirc2 "
        "WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 199.67311737220714, -10.367396820388777, 0.05))"
    )
    fetch_and_save("koa_nirc2_180arcsec", koa_tap, "koa_nirc2_180arcsec.csv",
                   params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_koa})

    # 6. Legacy Survey DR10 (DECaLS) Tractor catalog & CCD metadata via NOIRLab TAP + Viewer API
    datalab_tap = "https://datalab.noirlab.edu/tap/sync"
    q_ls10 = (
        "SELECT ls_id, brickname, objid, type, ra, dec, "
        "mag_g, mag_r, mag_i, mag_z, flux_g, flux_r, flux_i, flux_z, "
        "flux_ivar_g, flux_ivar_r, flux_ivar_i, flux_ivar_z, "
        "nobs_g, nobs_r, nobs_i, nobs_z, "
        "psfsize_g, psfsize_r, psfsize_i, psfsize_z, "
        "psfdepth_g, psfdepth_r, psfdepth_i, psfdepth_z, "
        "dchisq_1, dchisq_2, dchisq_3, dchisq_4, dchisq_5, "
        "rchisq_g, rchisq_r, rchisq_i, rchisq_z, "
        "fracflux_g, fracflux_r, fracflux_i, fracflux_z, "
        "allmask_g, allmask_r, allmask_i, allmask_z, "
        "any_mask_g, gaia_phot_g_mean_mag, ref_id "
        "FROM ls_dr10.tractor "
        "WHERE q3c_radial_query(ra, dec, 199.67311737220714, -10.367396820388777, 0.008333333)"
    )
    # Simpler column list without any_mask_g typo risk:
    q_ls10 = (
        "SELECT ls_id, brickname, objid, type, ra, dec, "
        "mag_g, mag_r, mag_i, mag_z, flux_g, flux_r, flux_i, flux_z, "
        "nobs_g, nobs_r, nobs_i, nobs_z, "
        "psfsize_g, psfsize_r, psfsize_i, psfsize_z, "
        "psfdepth_g, psfdepth_r, psfdepth_i, psfdepth_z, "
        "dchisq_1, dchisq_2, dchisq_3, dchisq_4, dchisq_5, "
        "rchisq_g, rchisq_r, rchisq_i, rchisq_z, "
        "fracflux_g, fracflux_r, fracflux_i, fracflux_z, "
        "allmask_g, allmask_r, allmask_i, allmask_z, ref_id "
        "FROM ls_dr10.tractor "
        "WHERE q3c_radial_query(ra, dec, 199.67311737220714, -10.367396820388777, 0.008333333)"
    )
    fetch_and_save("ls_dr10_tractor_30arcsec", datalab_tap, "ls_dr10_tractor_30arcsec.csv",
                   params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_ls10})

    # Legacy Survey Viewer CCD list at target
    fetch_and_save(
        "legacysurvey_dr10_ccds",
        f"https://www.legacysurvey.org/viewer/exposures/?ra={RA:.6f}&dec={DEC:.6f}&layer=ls-dr10",
        "legacysurvey_dr10_exposures.html",
    )

    # 7. Pan-STARRS1 filenames (stacks & warps) and DR2 stack/mean catalogs
    fetch_and_save(
        "ps1_filenames_stacks",
        "https://ps1images.stsci.edu/cgi-bin/ps1filenames.py",
        "ps1_filenames_stacks.txt",
        params={"ra": RA, "dec": DEC, "filters": "grizy", "type": "stack"},
    )
    fetch_and_save(
        "ps1_filenames_warps",
        "https://ps1images.stsci.edu/cgi-bin/ps1filenames.py",
        "ps1_filenames_warps.txt",
        params={"ra": RA, "dec": DEC, "filters": "grizy", "type": "warp"},
    )
    fetch_and_save(
        "ps1_dr2_mean_30arcsec",
        "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv",
        "ps1_dr2_mean_30arcsec.csv",
        params={"ra": RA, "dec": DEC, "radius": 30.0 / 3600.0},
    )
    fetch_and_save(
        "ps1_dr2_stack_30arcsec",
        "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/stack.csv",
        "ps1_dr2_stack_30arcsec.csv",
        params={"ra": RA, "dec": DEC, "radius": 30.0 / 3600.0},
    )

    # 8. SkyMapper DR4 SIAP & TAP catalog
    fetch_and_save(
        "skymapper_dr4_siap",
        "https://api.skymapper.nci.org.au/public/siap/dr4/query",
        "skymapper_dr4_siap.xml",
        params={"POS": f"{RA:.6f},{DEC:.6f}", "SIZE": "0.02", "FORMAT": "image/fits", "INTERSECT": "COVERS"},
    )
    fetch_and_save(
        "skymapper_dr4_cone_30arcsec",
        "https://api.skymapper.nci.org.au/public/tap/sync",
        "skymapper_dr4_cone_30arcsec.csv",
        params={
            "REQUEST": "doQuery",
            "LANG": "ADQL",
            "FORMAT": "csv",
            "QUERY": (
                "SELECT TOP 100 object_id, raj2000, dej2000, ngood, class_star, "
                "u_psf, g_psf, r_psf, i_psf, z_psf, g_petro, r_petro, i_petro, z_petro, "
                "flags, flags_psf "
                "FROM dr4.master "
                "WHERE 1=CONTAINS(POINT('ICRS', raj2000, dej2000), "
                "CIRCLE('ICRS', 199.67311737220714, -10.367396820388777, 0.008333333))"
            ),
        },
    )

    # 9. SDSS DR17 SkyServer coverage check
    fetch_and_save(
        "sdss_dr17_coverage_check",
        "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/RadialSearch",
        "sdss_dr17_coverage_check.json",
        params={"ra": RA, "dec": DEC, "radius": 1.0, "format": "json"},
    )

    # 10. VizieR static neighbor catalogs (VST-ATLAS DR4, VHS DR5, UKIDSS, WDS, Speckle/AO)
    viz_tap = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"
    viz_queries = {
        "vizier_vst_atlas4_30arcsec": (
            'SELECT TOP 100 * FROM "II/385/vst_atlas4" '
            'WHERE 1=CONTAINS(POINT(\'ICRS\', RAJ2000, DEJ2000), CIRCLE(\'ICRS\', 199.67311737220714, -10.367396820388777, 0.008333333))'
        ),
        "vizier_vhs_dr5_30arcsec": (
            'SELECT TOP 100 * FROM "II/367/vhs_dr5" '
            'WHERE 1=CONTAINS(POINT(\'ICRS\', RAJ2000, DEJ2000), CIRCLE(\'ICRS\', 199.67311737220714, -10.367396820388777, 0.008333333))'
        ),
        "vizier_wds_120arcsec": (
            'SELECT TOP 50 * FROM "B/wds/wds" '
            'WHERE 1=CONTAINS(POINT(\'ICRS\', RAJ2000, DEJ2000), CIRCLE(\'ICRS\', 199.67311737220714, -10.367396820388777, 0.033333333))'
        ),
        "vizier_int4_speckle_120arcsec": (
            'SELECT TOP 50 * FROM "B/int4/int4" '
            'WHERE 1=CONTAINS(POINT(\'ICRS\', RAJ2000, DEJ2000), CIRCLE(\'ICRS\', 199.67311737220714, -10.367396820388777, 0.033333333))'
        ),
        "vizier_elbadry_wb_120arcsec": (
            'SELECT TOP 50 * FROM "J/MNRAS/506/2269/catalog" '
            'WHERE 1=CONTAINS(POINT(\'ICRS\', RA1deg, DE1deg), CIRCLE(\'ICRS\', 199.67311737220714, -10.367396820388777, 0.033333333)) '
            'OR 1=CONTAINS(POINT(\'ICRS\', RA2deg, DE2deg), CIRCLE(\'ICRS\', 199.67311737220714, -10.367396820388777, 0.033333333))'
        ),
    }
    for name, q in viz_queries.items():
        fetch_and_save(name, viz_tap, f"{name}.csv",
                       params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q})

    # 11. IRSA 2MASS Atlas image inventory (SIA)
    fetch_and_save(
        "irsa_2mass_sia",
        "https://irsa.ipac.caltech.edu/ibe/sia/twomass/allsky/allsky",
        "irsa_2mass_sia.xml",
        params={"POS": f"{RA:.6f},{DEC:.6f}", "SIZE": "0.01"},
    )

    RECEIPTS_PATH.write_text(json.dumps(receipts, indent=2))
    print(f"\nSaved {len(receipts)} query receipts to {RECEIPTS_PATH.relative_to(BASE_DIR)}")


if __name__ == "__main__":
    main()
