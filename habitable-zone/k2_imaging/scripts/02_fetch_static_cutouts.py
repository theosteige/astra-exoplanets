#!/usr/bin/env python3
"""
Step 2: Complete final static archive metadata checks and retrieve the highest
angular-resolution public static FITS cutouts for EPIC 212609826.

Datasets retrieved (static images only; strictly sequential; <200 MB cap):
  1. ESO VST-ATLAS OmegaCAM (0.214"/pix): z (0.56"), i (0.58"), r (0.67"), g (1.06") via ESO SODA
  2. ESO VISTA/VHS VIRCAM (0.34"/pix): Ks (0.81"), H (0.81"), J (0.90") via ESO SODA
  3. Legacy Survey DR10 / DECaLS DECam (0.262"/pix): g, r, i, z static coadd FITS
  4. Pan-STARRS1 (0.25"/pix): g, r, i, z, y stack FITS cutouts
  5. SkyMapper DR4 (0.50"/pix): best-seeing i, z, r, g cutouts from SIAP
  6. 2MASS Atlas (1.0"/pix): J, H, Ks cutouts via IRSA
  7. STScI DSS / POSS-I (~1954.4) & POSS-II (~1990s): poss1_red, poss1_blue, poss2ukstu_red, poss2ukstu_ir

NO time-series, NO light curves, NO spectra, NO RVs, NO Gaia epoch data.
"""
import hashlib
import json
import re
import time
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path
import requests

BASE_DIR = Path(__file__).resolve().parent.parent
CAT_DIR = BASE_DIR / "raw_data" / "catalogs"
CUT_DIR = BASE_DIR / "raw_data" / "cutouts"
CUT_DIR.mkdir(parents=True, exist_ok=True)
RECEIPTS_PATH = BASE_DIR / "results" / "cutout_download_receipts.json"

RA = 199.67311737220714
DEC = -10.367396820388777

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "EPIC212609826-StaticImagingAudit/1.0"})

receipts = []


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def fetch_and_save(name: str, url: str, out_path: Path, params=None, timeout=90, retries=3):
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
            if r.status_code in (502, 503, 504) and attempt < retries:
                print(f"[{r.status_code} retry {attempt}/{retries}] {name}")
                time.sleep(3.0 * attempt)
                continue
            rec["bytes"] = len(raw)
            rec["sha256"] = sha256_bytes(raw)
            out_path.write_bytes(raw)
            rec["ok"] = (200 <= r.status_code < 300)
            mb = len(raw) / (1024 * 1024)
            print(f"[{r.status_code}] {name:38s} -> {mb:6.2f} MB ({len(raw):9d} B) | {rec['output_rel']}")
            break
        except Exception as e:
            rec["ok"] = False
            rec["error"] = repr(e)
            if attempt < retries:
                time.sleep(2.0 * attempt)
                continue
            print(f"[ERR] {name:38s} -> {e}")
    receipts.append(rec)
    time.sleep(0.35)
    return rec


def main():
    # --- A. Final 4 static metadata cleanups ---
    # A1. Gaia DR4 static 30" (valid DR4 static columns only; no epoch/RV/spectra)
    gaia_tap = "https://gea.esac.esa.int/tap-server/tap/sync"
    q_gaia_30 = (
        "SELECT source_id, designation, ref_epoch, ra, dec, ra_error, dec_error, "
        "parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, "
        "astrometric_n_obs_al, astrometric_n_good_obs_al, astrometric_gof_al, "
        "astrometric_chi2_al, astrometric_excess_noise, ruwe, visibility_periods_used, "
        "ipd_gof_harmonic_amplitude, ipd_gof_harmonic_phase, ipd_frac_multi_peak, ipd_frac_odd_win, "
        "phot_g_n_obs, phot_g_mean_flux, phot_g_mean_flux_error, phot_g_mean_mag, "
        "phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, "
        "DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', 199.67311737220714, -10.367396820388777))*3600.0 AS sep_arcsec "
        "FROM gaiadr4.gaia_source "
        "WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 199.67311737220714, -10.367396820388777, 0.008333333)) "
        "ORDER BY sep_arcsec ASC"
    )
    fetch_and_save("gaia_dr4_static_30arcsec_fixed", gaia_tap, CAT_DIR / "gaia_dr4_static_30arcsec_fixed.csv",
                   params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_gaia_30}, retries=4)

    # A2. CADC ObsCore non-TESS/K2/KEPLER static images within 30" (checks HST, JWST, CFHT, Gemini, Subaru, UKIRT, VLASS)
    cadc_tap = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
    q_cadc_hi = (
        "SELECT TOP 200 obs_collection, instrument_name, dataproduct_type, obs_id, "
        "t_min, t_max, t_exptime, s_ra, s_dec, em_min, em_max "
        "FROM ivoa.ObsCore "
        "WHERE dataproduct_type = 'image' "
        "AND obs_collection NOT IN ('TESS', 'K2', 'KEPLER') "
        "AND INTERSECTS(s_region, CIRCLE('ICRS', 199.67311737220714, -10.367396820388777, 0.008333333)) = 1"
    )
    fetch_and_save("cadc_obscore_non_tess_30arcsec", cadc_tap, CAT_DIR / "cadc_obscore_non_tess_30arcsec.csv",
                   params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_cadc_hi})

    # A3. KOA NIRC2 check (SELECT TOP 20 * to avoid column-name guess)
    koa_tap = "https://koa.ipac.caltech.edu/TAP/sync"
    q_koa = (
        "SELECT TOP 20 * FROM koa_nirc2 "
        "WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 199.67311737220714, -10.367396820388777, 0.05))"
    )
    fetch_and_save("koa_nirc2_180arcsec_fixed", koa_tap, CAT_DIR / "koa_nirc2_180arcsec_fixed.csv",
                   params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_koa})

    # A4. Legacy Survey DR10 Tractor via NOIRLab TAP retry (static catalog only)
    datalab_tap = "https://datalab.noirlab.edu/tap/sync"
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
    fetch_and_save("ls_dr10_tractor_30arcsec_retry", datalab_tap, CAT_DIR / "ls_dr10_tractor_30arcsec_retry.csv",
                   params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_ls10}, timeout=60, retries=2)

    # --- B. ESO SODA high-resolution cutouts: VST-ATLAS (0.56"-1.06") and VISTA/VHS (0.81"-0.90") ---
    eso_soda = "https://dataportal.eso.org/dataPortal/soda/sync"
    eso_cutouts = [
        ("vst_atlas_z_056", "ADP.2019-04-29T06:50:23.272", 0.032),
        ("vst_atlas_i_058", "ADP.2019-04-26T08:20:36.261", 0.032),
        ("vst_atlas_r_067", "ADP.2019-04-29T06:50:29.196", 0.032),
        ("vst_atlas_g_106", "ADP.2019-04-29T06:50:23.048", 0.032),
        ("vhs_ks_081", "ADP.2014-10-22T14:06:17.753", 0.038),
        ("vhs_h_081", "ADP.2014-10-22T14:12:50.487", 0.038),
        ("vhs_j_090", "ADP.2014-10-22T14:05:54.367", 0.038),
    ]
    for cname, dpid, rad_deg in eso_cutouts:
        fetch_and_save(
            cname,
            eso_soda,
            CUT_DIR / "eso" / f"{cname}.fits",
            params={"ID": f"ivo://eso.org/ID?{dpid}", "CIRCLE": f"{RA:.7f} {DEC:.7f} {rad_deg:.4f}"},
            timeout=120,
        )

    # --- C. Legacy Survey DR10 (DECaLS) static coadd FITS cutout (g, r, i, z; 0.262"/pix, 800x800 = 3.5'x3.5') ---
    fetch_and_save(
        "ls_dr10_coadd_griz",
        "https://www.legacysurvey.org/viewer/fits-cutout",
        CUT_DIR / "decals" / "ls_dr10_coadd_griz.fits",
        params={
            "ra": f"{RA:.7f}",
            "dec": f"{DEC:.7f}",
            "size": "800",
            "layer": "ls-dr10",
            "pixscale": "0.262",
            "bands": "griz",
        },
        timeout=120,
    )
    # Also fetch LS DR10 model and residual images for direct Tractor diagnostic verification
    fetch_and_save(
        "ls_dr10_model_griz",
        "https://www.legacysurvey.org/viewer/fits-cutout",
        CUT_DIR / "decals" / "ls_dr10_model_griz.fits",
        params={
            "ra": f"{RA:.7f}",
            "dec": f"{DEC:.7f}",
            "size": "200",
            "layer": "ls-dr10-model",
            "pixscale": "0.262",
            "bands": "griz",
        },
        timeout=90,
    )
    fetch_and_save(
        "ls_dr10_resid_griz",
        "https://www.legacysurvey.org/viewer/fits-cutout",
        CUT_DIR / "decals" / "ls_dr10_resid_griz.fits",
        params={
            "ra": f"{RA:.7f}",
            "dec": f"{DEC:.7f}",
            "size": "200",
            "layer": "ls-dr10-resid",
            "pixscale": "0.262",
            "bands": "griz",
        },
        timeout=90,
    )

    # --- D. Pan-STARRS1 stack FITS cutouts (g, r, i, z, y; 0.25"/pix, 840x840 = 3.5'x3.5') ---
    ps1_stack_lines = (CAT_DIR / "ps1_filenames_stacks.txt").read_text().splitlines()
    for line in ps1_stack_lines[1:]:
        parts = line.split()
        if len(parts) < 8:
            continue
        filt = parts[4]
        fname = parts[7]
        fetch_and_save(
            f"ps1_stack_{filt}",
            "https://ps1images.stsci.edu/cgi-bin/fitscut.cgi",
            CUT_DIR / "ps1" / f"ps1_stack_{filt}.fits",
            params={
                "red": fname,
                "x": f"{RA:.7f}",
                "y": f"{DEC:.7f}",
                "size": "840",
                "wcs": "1",
                "format": "fits",
            },
            timeout=90,
        )

    # --- E. SkyMapper DR4 best-seeing cutouts from SIAP XML ---
    sm_xml = (CAT_DIR / "skymapper_dr4_siap.xml").read_text()
    root = ET.fromstring(sm_xml)
    ns = {"v": "http://www.ivoa.net/xml/VOTable/v1.3"}
    fields = [f.attrib.get("name", "") for f in root.findall(".//v:FIELD", ns)]
    if not fields:
        fields = [f.attrib.get("name", "") for f in root.iter() if f.tag.endswith("FIELD")]
    rows = []
    for tr in root.iter():
        if tr.tag.endswith("TR"):
            vals = [(td.text or "").strip() for td in tr]
            if len(vals) == len(fields):
                rows.append(dict(zip(fields, vals)))
    # Pick sharpest PSF per band (g, r, i, z) among main images
    best_sm = {}
    for row in rows:
        band = row.get("band", "")
        if band not in ("g", "r", "i", "z"):
            continue
        if row.get("image_type", "") not in ("main", ""):
            continue
        url = row.get("get_fits", "")
        if not url:
            continue
        try:
            fwhm = float(row.get("psf_fwhm", "99"))
        except ValueError:
            fwhm = 99.0
        if band not in best_sm or fwhm < best_sm[band][0]:
            best_sm[band] = (fwhm, url, row)
    for band in ("i", "z", "r", "g"):
        if band in best_sm:
            fwhm, url, row = best_sm[band]
            # Request 3' cutout if SIAP URL supports SIZE
            fetch_and_save(
                f"skymapper_dr4_{band}_fwhm{fwhm:.2f}",
                url,
                CUT_DIR / "skymapper" / f"skymapper_dr4_{band}.fits",
                timeout=90,
            )

    # --- F. 2MASS Atlas cutouts (J, H, Ks) from IRSA SIA XML ---
    tm_xml = (CAT_DIR / "irsa_2mass_sia.xml").read_text()
    root2 = ET.fromstring(tm_xml)
    f2 = [f.attrib.get("name", "") for f in root2.iter() if f.tag.endswith("FIELD")]
    seen_2m = set()
    for tr in root2.iter():
        if tr.tag.endswith("TR"):
            vals = [(td.text or "").strip() for td in tr]
            if len(vals) == len(f2):
                row = dict(zip(f2, vals))
                band = row.get("band", "").lower()
                url = row.get("download", "")
                if band in ("j", "h", "k") and band not in seen_2m and url:
                    seen_2m.add(band)
                    # IRSA 2MASS cutout via center + size params
                    sep = "&" if "?" in url else "?"
                    cut_url = f"{url}{sep}center={RA:.6f},{DEC:.6f}deg&size=240arcsec&gzip=0"
                    fetch_and_save(
                        f"twomass_{band}",
                        cut_url,
                        CUT_DIR / "twomass" / f"twomass_{band}.fits",
                        timeout=90,
                    )

    # --- G. STScI DSS / POSS-I (~1954.4) & POSS-II (~1990s) archival FITS cutouts ---
    dss_surveys = [
        ("dss_poss1_red", "poss1_red"),
        ("dss_poss1_blue", "poss1_blue"),
        ("dss_poss2_red", "poss2ukstu_red"),
        ("dss_poss2_ir", "poss2ukstu_ir"),
    ]
    for name, surv in dss_surveys:
        fetch_and_save(
            name,
            "https://archive.stsci.edu/cgi-bin/dss_search",
            CUT_DIR / "dss" / f"{name}.fits",
            params={
                "v": surv,
                "r": f"{RA:.6f}",
                "d": f"{DEC:.6f}",
                "e": "J2000",
                "h": "5.0",
                "w": "5.0",
                "f": "fits",
                "c": "none",
                "fov": "NONE",
            },
            timeout=90,
        )

    RECEIPTS_PATH.write_text(json.dumps(receipts, indent=2))
    total_bytes = sum(r.get("bytes", 0) for r in receipts if r.get("ok"))
    print(f"\nDone! Saved {len(receipts)} receipts. Total downloaded this step: {total_bytes/1024/1024:.2f} MB")


if __name__ == "__main__":
    main()
