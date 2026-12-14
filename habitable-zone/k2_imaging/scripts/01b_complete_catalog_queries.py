#!/usr/bin/env python3
"""
Step 1b: Complete remaining static catalog & imaging-archive metadata queries
(fixing transient 503s and archive-specific ADQL column names; switching VizieR
to CfA mirror). Static catalogs & static imaging metadata ONLY.
"""
import hashlib
import json
import time
from datetime import datetime, timezone
from pathlib import Path
import requests

BASE_DIR = Path(__file__).resolve().parent.parent
RAW_DIR = BASE_DIR / "raw_data" / "catalogs"
RAW_DIR.mkdir(parents=True, exist_ok=True)
RECEIPTS_PATH = BASE_DIR / "results" / "catalog_query_receipts_part2.json"

RA = 199.67311737220714
DEC = -10.367396820388777
GAIA_ID = 3623596635563322112

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "EPIC212609826-StaticImagingAudit/1.0"})

receipts = []


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def fetch_and_save(name: str, url: str, out_rel: str, params=None, timeout=45, retries=3):
    out_path = RAW_DIR / out_rel
    out_path.parent.mkdir(parents=True, exist_ok=True)
    rec = {
        "name": name,
        "url": url,
        "params": params,
        "output_rel": str(out_path.relative_to(BASE_DIR)),
    }
    for attempt in range(1, retries + 1):
        rec["timestamp_utc"] = datetime.now(timezone.utc).isoformat()
        try:
            r = SESSION.get(url, params=params, timeout=timeout)
            rec["final_url"] = r.url
            rec["status_code"] = r.status_code
            rec["content_type"] = r.headers.get("Content-Type", "")
            raw = r.content
            if r.status_code == 503 and attempt < retries:
                print(f"[503 retry {attempt}/{retries}] {name}")
                time.sleep(3.0 * attempt)
                continue
            rec["bytes"] = len(raw)
            rec["sha256"] = sha256_bytes(raw)
            out_path.write_bytes(raw)
            rec["ok"] = (200 <= r.status_code < 300)
            print(f"[{r.status_code}] {name:42s} -> {len(raw):8d} bytes | {rec['output_rel']}")
            break
        except Exception as e:
            rec["ok"] = False
            rec["error"] = repr(e)
            if attempt < retries:
                time.sleep(2.0 * attempt)
                continue
            print(f"[ERR] {name:42s} -> {e}")
    receipts.append(rec)
    time.sleep(0.3)
    return rec


def main():
    # 1. Gaia DR4 static gaia_source (retry on 503; verified DR4 columns only)
    gaia_tap = "https://gea.esac.esa.int/tap-server/tap/sync"
    q_gaia_30 = (
        "SELECT source_id, designation, ref_epoch, ra, dec, ra_error, dec_error, "
        "parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, "
        "astrometric_n_obs_al, astrometric_n_good_obs_al, astrometric_gof_al, "
        "astrometric_chi2_al, astrometric_excess_noise, astrometric_excess_noise_sig, "
        "astrometric_params_solved, ruwe, visibility_periods_used, "
        "ipd_gof_harmonic_amplitude, ipd_gof_harmonic_phase, ipd_frac_multi_peak, ipd_frac_odd_win, "
        "duplicated_source, phot_g_n_obs, phot_g_mean_flux, phot_g_mean_flux_error, phot_g_mean_mag, "
        "phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, "
        "DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', 199.67311737220714, -10.367396820388777))*3600.0 AS sep_arcsec "
        "FROM gaiadr4.gaia_source "
        "WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 199.67311737220714, -10.367396820388777, 0.008333333)) "
        "ORDER BY sep_arcsec ASC"
    )
    fetch_and_save("gaia_dr4_static_30arcsec", gaia_tap, "gaia_dr4_static_30arcsec.csv",
                   params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_gaia_30}, retries=4)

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
                   params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_gaia_240}, retries=4)

    q_gaia_cmd = (
        "SELECT TOP 2000 source_id, parallax, parallax_error, phot_g_mean_mag, "
        "phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, ruwe, ipd_frac_multi_peak "
        "FROM gaiadr4.gaia_source "
        "WHERE parallax > 12.0 AND parallax_over_error > 25.0 "
        "AND bp_rp BETWEEN 2.5 AND 3.6 "
        "AND ruwe < 1.15 AND ipd_frac_multi_peak = 0"
    )
    fetch_and_save("gaia_dr4_nearby_mdwarf_cmd", gaia_tap, "gaia_dr4_nearby_mdwarf_cmd.csv",
                   params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_gaia_cmd},
                   timeout=90, retries=4)

    # Check how gaia_source_environment works on a wider patch (1 deg) to confirm table semantics
    q_gaia_env_sample = (
        "SELECT TOP 10 * FROM gaiadr4.gaia_source_environment "
        "WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 199.67311737220714, -10.367396820388777, 0.5))"
    )
    fetch_and_save("gaia_dr4_environment_sample_30arcmin", gaia_tap, "gaia_dr4_environment_sample_30arcmin.csv",
                   params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_gaia_env_sample}, retries=3)

    # 2. ESO dbo.raw imaging check (bounding box, non-spectral)
    eso_tap = "https://archive.eso.org/tap_obs/sync"
    q_eso_raw = (
        "SELECT TOP 200 dp_id, instrument, dp_cat, dp_type, dp_tech, filter_path, "
        "date_obs, exposure, ra, dec, prog_id, ob_name "
        "FROM dbo.raw "
        "WHERE dp_cat = 'SCIENCE' AND dp_tech NOT LIKE '%SPECTR%' AND dp_tech NOT LIKE '%IFU%' "
        f"AND ra BETWEEN {RA - 0.05:.6f} AND {RA + 0.05:.6f} "
        f"AND dec BETWEEN {DEC - 0.05:.6f} AND {DEC + 0.05:.6f}"
    )
    fetch_and_save("eso_raw_imaging_3arcmin", eso_tap, "eso_raw_imaging_3arcmin.csv",
                   params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_eso_raw})

    # 3. CADC ObsCore (HST, JWST, CFHT, Gemini, Subaru, UKIRT, etc. - static images only)
    cadc_tap = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
    q_cadc = (
        "SELECT TOP 200 obs_collection, instrument_name, dataproduct_type, obs_id, "
        "t_min, t_max, t_exptime, s_ra, s_dec, em_min, em_max, access_url "
        "FROM ivoa.ObsCore "
        "WHERE dataproduct_type = 'image' "
        "AND INTERSECTS(s_region, CIRCLE('ICRS', 199.67311737220714, -10.367396820388777, 0.008333333)) = 1"
    )
    fetch_and_save("cadc_obscore_images_30arcsec", cadc_tap, "cadc_obscore_images_30arcsec.csv",
                   params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_cadc})

    # 4. KOA NIRC2 / OSIRIS / NIRC imaging metadata check
    koa_tap = "https://koa.ipac.caltech.edu/TAP/sync"
    q_koa = (
        "SELECT TOP 50 koaid, instrument, imagetyp, ra, dec, utdatetime "
        "FROM koa_nirc2 "
        "WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 199.67311737220714, -10.367396820388777, 0.05))"
    )
    fetch_and_save("koa_nirc2_180arcsec", koa_tap, "koa_nirc2_180arcsec.csv",
                   params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_koa})

    # 5. Legacy Survey DR10 Tractor static catalog via viewer JSON API
    d = 30.0 / 3600.0
    fetch_and_save(
        "legacysurvey_dr10_tractor_json_30arcsec",
        "https://www.legacysurvey.org/viewer/ls-dr10/cat.json",
        "legacysurvey_dr10_tractor_30arcsec.json",
        params={"ralo": RA - d, "rahi": RA + d, "declo": DEC - d, "dechi": DEC + d},
    )

    # 6. SDSS DR17 SQL coverage check
    fetch_and_save(
        "sdss_dr17_sql_coverage",
        "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch",
        "sdss_dr17_sql_coverage.csv",
        params={
            "cmd": f"SELECT TOP 10 objID, ra, dec, r FROM PhotoObjAll WHERE ra BETWEEN {RA-0.02:.5f} AND {RA+0.02:.5f} AND dec BETWEEN {DEC-0.02:.5f} AND {DEC+0.02:.5f}",
            "format": "csv",
        },
    )

    # 7. VizieR via CfA mirror (fast & reliable)
    viz_cfa = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
    viz_cats = [
        ("vizier_cfa_vst_atlas4_30arcsec", "II/385/vst_atlas4", 30),
        ("vizier_cfa_vhs_dr5_30arcsec", "II/367/vhs_dr5", 30),
        ("vizier_cfa_ukidss_las9_30arcsec", "II/319/las9", 30),
        ("vizier_cfa_wds_120arcsec", "B/wds/wds", 120),
        ("vizier_cfa_int4_120arcsec", "B/int4/int4", 120),
        ("vizier_cfa_elbadry_wb_120arcsec", "J/MNRAS/506/2269/catalog", 120),
        ("vizier_cfa_robao_k2_120arcsec", "J/AJ/156/83/table3", 120),
        ("vizier_cfa_soar_120arcsec", "J/AJ/159/19/table2", 120),
        ("vizier_cfa_2mass_30arcsec", "II/246/out", 30),
        ("vizier_cfa_allwise_30arcsec", "II/328/allwise", 30),
    ]
    for name, src, rs in viz_cats:
        fetch_and_save(
            name,
            viz_cfa,
            f"{name}.tsv",
            params={"-source": src, "-c": f"{RA:.7f} {DEC:.7f}", "-c.rs": str(rs), "-out.max": "100"},
        )

    # 8. IRSA 2MASS SIA
    fetch_and_save(
        "irsa_2mass_sia",
        "https://irsa.ipac.caltech.edu/ibe/sia/twomass/allsky/allsky",
        "irsa_2mass_sia.xml",
        params={"POS": f"{RA:.6f},{DEC:.6f}", "SIZE": "0.01"},
    )

    # 9. ESO Datalink XML for top-resolution VST-ATLAS and VHS images (to discover SODA cutout URLs)
    eso_best = [
        ("eso_dl_vst_z_056", "ADP.2019-04-29T06:50:23.272"),
        ("eso_dl_vst_i_058", "ADP.2019-04-26T08:20:36.261"),
        ("eso_dl_vst_r_067", "ADP.2019-04-29T06:50:29.196"),
        ("eso_dl_vst_g_106", "ADP.2019-04-29T06:50:23.048"),
        ("eso_dl_vhs_ks_081", "ADP.2014-10-22T14:06:17.753"),
        ("eso_dl_vhs_h_081", "ADP.2014-10-22T14:12:50.487"),
        ("eso_dl_vhs_j_090", "ADP.2014-10-22T14:05:54.367"),
    ]
    for name, dpid in eso_best:
        fetch_and_save(
            name,
            "https://archive.eso.org/datalink/links",
            f"{name}.xml",
            params={"ID": f"ivo://eso.org/ID?{dpid}"},
        )

    RECEIPTS_PATH.write_text(json.dumps(receipts, indent=2))
    print(f"\nSaved {len(receipts)} receipts to {RECEIPTS_PATH.relative_to(BASE_DIR)}")


if __name__ == "__main__":
    main()
