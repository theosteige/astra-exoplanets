#!/usr/bin/env python3
"""Second-pass archival verification: KOA (fixed), Gemini/CADC, VizieR (CfA),
Legacy Survey DR10, NOIRLab Data Lab, UKIRT/UHS/UKIDSS, Gaia DR3/DR4 catalog metadata,
and Subaru SMOKA/CADC check. Strictly static imaging & catalog metadata only.
"""
import json
import math
from pathlib import Path
import requests

RA_2017 = 130.14671082072243
DEC_2017 = 18.796492301973693
dt = -17.5
RA_J2000 = RA_2017 + (48.27844 / 1000.0 / 3600.0) * dt / math.cos(math.radians(DEC_2017))
DEC_J2000 = DEC_2017 + (-92.23222 / 1000.0 / 3600.0) * dt

S = requests.Session()
S.headers.update({"User-Agent": "Mozilla/5.0 (compatible; archival-imaging-research/1.0)"})

out = {}

# 1. Keck KOA clean query
def check_koa():
    url = "https://koa.ipac.caltech.edu/TAP/sync"
    tables = ["koa_nirc2", "koa_nirc", "koa_osiris", "koa_lris", "koa_mosfire", "koa_deimos", "koa_kcwi", "koa_guider"]
    res = {}
    for t in tables:
        q = f"SELECT TOP 20 koaid, targname, ra, dec, utdate FROM {t} WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA_J2000:.6f}, {DEC_J2000:.6f}, 0.03)) = 1"
        r = S.post(url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=30)
        if r.status_code == 200:
            lines = [l for l in r.text.strip().splitlines() if l.strip()]
            res[t] = {"status": 200, "rows": max(0, len(lines) - 1), "sample": lines[:5]}
        else:
            res[t] = {"status": r.status_code, "msg": r.text[:200]}
    return res

# 2. CADC broader check (any dataProductType=image within 1 arcmin, plus check Gemini/CFHT/HST/Subaru details)
def check_cadc_detail():
    url = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
    adql = f"""
    SELECT TOP 100
        o.collection, o.instrument_name, o.observationID, o.target_name,
        p.energy_bandpassName, p.time_bounds_lower, p.time_exposure,
        p.calibrationLevel, p.dataProductType,
        COORD1(CENTROID(p.position_bounds)) AS ra_c,
        COORD2(CENTROID(p.position_bounds)) AS dec_c
    FROM caom2.Observation AS o
    JOIN caom2.Plane AS p ON o.obsID = p.obsID
    WHERE INTERSECTS(CIRCLE('ICRS', {RA_J2000:.6f}, {DEC_J2000:.6f}, 0.02), p.position_bounds) = 1
      AND o.collection IN ('CFHT', 'CFHTMEGAPIPE', 'HST', 'HSTHLA', 'JWST', 'GEMINI', 'SUBARUCADC', 'UKIRT', 'HLA')
    """
    r = S.post(url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}, timeout=45)
    r.raise_for_status()
    lines = [l for l in r.text.strip().splitlines() if l.strip()]
    return {"status": 200, "rows": max(0, len(lines) - 1), "lines": lines[:40]}

# 3. Gemini GOA check via archive.gemini.edu/jsonsummary with proper syntax
def check_gemini_goa():
    # GOA expects sr=60arcsec or ra=.../dec=.../sr=...
    urls = [
        f"https://archive.gemini.edu/jsonsummary/ra={RA_J2000:.5f}/dec={DEC_J2000:.5f}/sr=60arcsec",
        f"https://archive.gemini.edu/jsonfilelist/ra={RA_J2000:.5f}/dec={DEC_J2000:.5f}/sr=60arcsec",
    ]
    res = {}
    for u in urls:
        try:
            r = S.get(u, timeout=30)
            res[u] = {"status": r.status_code, "len": len(r.text), "preview": r.text[:400]}
        except Exception as e:
            res[u] = {"error": str(e)}
    return res

# 4. VizieR (CfA mirror) for catalogs
def check_vizier():
    base = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
    cats = {
        "WDS": "B/wds/wds",
        "SDSS_DR16": "V/154/sdss16",
        "PS1_DR1": "II/349/ps1",
        "UKIDSS_DR9_LAS": "II/319/las9",
        "CatWISE2020": "II/365/catwise",
        "ElBadry2021_WB": "J/MNRAS/506/2269/catalog",
        "GaiaDR3_NSS_tbooc": "I/357/tbooc",
        "GaiaDR3_NSS_tbosb1": "I/357/tbosb1",
        "GaiaDR3_NSS_tboeb": "I/357/tboeb",
        "Ziegler2020_SOAR": "J/AJ/159/19",
        "Ziegler2021_SOAR": "J/AJ/162/192",
        "Howell2021_Speckle": "J/AJ/161/164",
        "Furlan2017_Kepler": "J/AJ/153/71",
        "Dressing2019_K2": "J/AJ/158/87",
        "Matson2018_K2": "J/AJ/156/31",
        "Kraus2016_KOI": "J/AJ/152/8",
        "USNO_B1": "I/284/out",
        "LSPM_North": "I/298/lspm_n",
        "DESI_LS_DR8_DR9_check": "VII/292",
    }
    res = {}
    for name, cat in cats.items():
        try:
            r = S.get(base, params={
                "-source": cat,
                "-c": f"{RA_J2000:.6f} {DEC_J2000:+.6f}",
                "-c.rs": "30",
                "-out.max": "20",
            }, timeout=30)
            if r.status_code == 200:
                lines = [l for l in r.text.splitlines() if l.strip() and not l.startswith("#")]
                # Find data rows after dashed separator line
                sep_idx = [i for i, l in enumerate(lines) if set(l.replace("\t", "").strip()) <= {"-"}]
                n = len(lines) - sep_idx[-1] - 1 if sep_idx else 0
                res[name] = {"rows": n, "preview": lines[:min(len(lines), 8)]}
            else:
                res[name] = {"status": r.status_code}
        except Exception as e:
            res[name] = {"error": str(e)}
    return res

# 5. NOIRLab Data Lab TAP for Legacy Survey DR10 Tractor & NSC DR2
def check_datalab():
    url = "https://datalab.noirlab.edu/tap/sync"
    res = {}
    queries = {
        "ls_dr10_tractor": f"""
            SELECT TOP 50 ls_id, ra, dec, type, flux_g, flux_r, flux_i, flux_z,
                   mag_g, mag_r, mag_i, mag_z, psfsize_g, psfsize_r, psfsize_i, psfsize_z,
                   nobs_g, nobs_r, nobs_i, nobs_z, maskbits, fitbits, dchisq_psf, dchisq_rex, dchisq_dev, dchisq_exp,
                   gaia_phot_g_mean_mag, ref_id, brickname
            FROM ls_dr10.tractor
            WHERE q3c_radial_query(ra, dec, {RA_J2000:.6f}, {DEC_J2000:.6f}, 0.01)
        """,
        "nsc_dr2_object": f"""
            SELECT TOP 50 id, ra, dec, pmra, pmdec, class_star, fwhm, gmag, rmag, imag, zmag, ndet
            FROM nsc_dr2.object
            WHERE q3c_radial_query(ra, dec, {RA_J2000:.6f}, {DEC_J2000:.6f}, 0.01)
        """
    }
    for name, q in queries.items():
        try:
            r = S.post(url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=45)
            if r.status_code == 200:
                lines = [l for l in r.text.strip().splitlines() if l.strip()]
                res[name] = {"rows": max(0, len(lines) - 1), "lines": lines[:25]}
            else:
                res[name] = {"status": r.status_code, "msg": r.text[:300]}
        except Exception as e:
            res[name] = {"error": str(e)}
    return res

# 6. Gaia ESA TAP: full DR3 and DR4 catalog metadata ONLY (no epoch data!)
def check_gaia_metadata():
    url = "https://gea.esac.esa.int/tap-server/tap/sync"
    res = {}
    q_dr3 = """
    SELECT source_id, ref_epoch, ra, dec, parallax, parallax_error, pmra, pmdec,
           astrometric_n_good_obs_al, astrometric_gof_al, astrometric_chi2_al,
           astrometric_excess_noise, astrometric_excess_noise_sig, astrometric_params_solved,
           astrometric_sigma5d_max, ruwe,
           ipd_gof_harmonic_amplitude, ipd_gof_harmonic_phase, ipd_frac_multi_peak, ipd_frac_odd_win,
           duplicated_source, non_single_star,
           phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, phot_bp_rp_excess_factor
    FROM gaiadr3.gaia_source
    WHERE source_id = 660995883467817472
    """
    q_dr4 = """
    SELECT source_id, ref_epoch, ra, dec, parallax, parallax_error, pmra, pmdec,
           astrometric_n_good_obs_al, astrometric_gof_al, astrometric_chi2_al,
           astrometric_excess_noise, astrometric_excess_noise_sig, astrometric_params_solved,
           astrometric_sigma5d_max, ruwe,
           ipd_gof_harmonic_amplitude, ipd_gof_harmonic_phase, ipd_frac_multi_peak, ipd_frac_odd_win,
           duplicated_source, non_single_star,
           phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, phot_bp_rp_excess_factor,
           unreliable_astrometry, unreliable_g_photometry
    FROM gaiadr4.gaia_source
    WHERE source_id = 660995883467817472
    """
    for label, q in [("gaia_dr3_target", q_dr3), ("gaia_dr4_target", q_dr4)]:
        try:
            r = S.post(url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=30)
            if r.status_code == 200:
                lines = [l for l in r.text.strip().splitlines() if l.strip()]
                if len(lines) >= 2:
                    res[label] = dict(zip(lines[0].split(","), lines[1].split(",")))
                else:
                    res[label] = {"rows": 0}
            else:
                res[label] = {"status": r.status_code, "msg": r.text[:300]}
        except Exception as e:
            res[label] = {"error": str(e)}
    # Also check gaiadr4 tables for NSS / environment
    for tbl in ["gaiadr4.nss_two_body_orbit", "gaiadr4.nss_acceleration_astro", "gaiadr4.nss_non_linear_spectro", "gaiadr3.nss_two_body_orbit", "gaiadr3.nss_acceleration_astro"]:
        try:
            q = f"SELECT TOP 5 * FROM {tbl} WHERE source_id = 660995883467817472"
            r = S.post(url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=20)
            if r.status_code == 200:
                lines = [l for l in r.text.strip().splitlines() if l.strip()]
                res[tbl] = {"rows": max(0, len(lines) - 1), "lines": lines[:3]}
            else:
                res[tbl] = {"status": r.status_code}
        except Exception as e:
            res[tbl] = {"error": str(e)}
    return res

# 7. Check UKIRT WSA / UHS TAP (Royal Observatory Edinburgh)
def check_wsa():
    # Check UHS DR2 / UKIDSS LAS via VizieR or WFAU TAP
    res = {}
    for label, url in [
        ("WFAU_UHS_TAP", "http://wsa.roe.ac.uk:8080/wsa/TAP/sync"),
    ]:
        try:
            q = "SELECT TOP 50 table_name FROM TAP_SCHEMA.tables"
            r = S.get(url, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=20)
            res[label] = {"status": r.status_code, "preview": r.text[:400]}
        except Exception as e:
            res[label] = {"error": str(e)}
    return res

for name, fn in [
    ("KOA_clean", check_koa),
    ("CADC_detail", check_cadc_detail),
    ("Gemini_GOA", check_gemini_goa),
    ("VizieR_CfA", check_vizier),
    ("NOIRLab_DataLab", check_datalab),
    ("Gaia_DR3_DR4_meta", check_gaia_metadata),
    ("UKIRT_WSA", check_wsa),
]:
    try:
        out[name] = fn()
        print(f"[OK] {name}")
    except Exception as e:
        out[name] = {"error": str(e)}
        print(f"[ERR] {name}: {e}")

Path("outputs/archive_search_part2.json").write_text(json.dumps(out, indent=2) + "\n")
print("Saved outputs/archive_search_part2.json")
