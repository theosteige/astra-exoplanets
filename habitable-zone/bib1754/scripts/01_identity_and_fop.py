#!/usr/bin/env python3
"""Fetch metadata-only receipts for TIC 332477926 / TOI-1754.01 from SIMBAD, NEA, ExoFOP, and Gaia DR3."""
import json
import os
import urllib.parse
import urllib.request
from datetime import datetime, timezone

OUT = "./bib1754/receipts"
os.makedirs(OUT, exist_ok=True)

HEADERS = {"User-Agent": "bib1754-metadata-audit/1.0"}


def fetch_url(url, dest_path, timeout=45):
    req = urllib.request.Request(url, headers=HEADERS)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = resp.read()
            status = resp.status
        with open(dest_path, "wb") as f:
            f.write(data)
        return {"url": url, "dest": dest_path, "status": status, "bytes": len(data), "ok": True}
    except Exception as e:
        return {"url": url, "dest": dest_path, "error": str(e), "ok": False}


def tap_get(base_url, adql, fmt="json"):
    params = urllib.parse.urlencode({
        "REQUEST": "doQuery",
        "LANG": "ADQL",
        "FORMAT": fmt,
        "QUERY": adql,
    })
    return f"{base_url}?{params}"


def main():
    log = {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "calls": []}

    # 1. ExoFOP-TESS target metadata JSON (metadata only: tags, stellar/planet params, notes, obs summaries, upload descriptions)
    exofop_url = "https://exofop.ipac.caltech.edu/tess/target.php?id=332477926&json"
    log["calls"].append(fetch_url(exofop_url, f"{OUT}/exofop_tic332477926.json"))

    # 2. NASA Exoplanet Archive TAP: TOI, PS, PSCompPars
    nea_base = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
    q_toi = "SELECT * FROM toi WHERE tid = 332477926 OR toipfx = 1754"
    log["calls"].append(fetch_url(tap_get(nea_base, q_toi, "json"), f"{OUT}/nea_toi.json"))

    q_ps = "SELECT * FROM ps WHERE tic_id = 'TIC 332477926' OR pl_name LIKE '%1754%' OR hostname LIKE '%1754%'"
    log["calls"].append(fetch_url(tap_get(nea_base, q_ps, "json"), f"{OUT}/nea_ps.json"))

    q_pscomp = "SELECT * FROM pscomppars WHERE tic_id = 'TIC 332477926' OR pl_name LIKE '%1754%' OR hostname LIKE '%1754%'"
    log["calls"].append(fetch_url(tap_get(nea_base, q_pscomp, "json"), f"{OUT}/nea_pscomppars.json"))

    # 3. SIMBAD TAP: basic, identifiers, bibliography, measurements summary
    simbad_base = "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"
    q_sim_basic = (
        "SELECT b.oid, b.main_id, b.ra, b.dec, b.otype, b.sp_type, b.plx_value, b.plx_err, "
        "b.pmra, b.pmdec, b.rvz_radvel, b.rvz_err, b.nbref "
        "FROM basic AS b "
        "WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', 265.59431, 57.447771, 0.015)) = 1"
    )
    log["calls"].append(fetch_url(tap_get(simbad_base, q_sim_basic, "json"), f"{OUT}/simbad_cone.json"))

    q_sim_ident = (
        "SELECT i.oidref, i.id "
        "FROM ident AS i JOIN basic AS b ON i.oidref = b.oid "
        "WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', 265.59431, 57.447771, 0.005)) = 1"
    )
    log["calls"].append(fetch_url(tap_get(simbad_base, q_sim_ident, "json"), f"{OUT}/simbad_idents.json"))

    q_sim_bib = (
        "SELECT r.bibcode, r.year, r.journal, r.title, r.doi "
        "FROM basic AS b JOIN has_ref AS hr ON b.oid = hr.oidref JOIN ref AS r ON hr.oidbibref = r.oidbib "
        "WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', 265.59431, 57.447771, 0.005)) = 1 "
        "ORDER BY r.year DESC"
    )
    log["calls"].append(fetch_url(tap_get(simbad_base, q_sim_bib, "json"), f"{OUT}/simbad_bib.json"))

    q_sim_flux = (
        "SELECT f.oidref, f.filter, f.flux, f.flux_err, f.flux_bibcode "
        "FROM flux AS f JOIN basic AS b ON f.oidref = b.oid "
        "WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', 265.59431, 57.447771, 0.005)) = 1"
    )
    log["calls"].append(fetch_url(tap_get(simbad_base, q_sim_flux, "json"), f"{OUT}/simbad_flux.json"))

    # 4. Gaia DR3 TAP: gaia_source within 30 arcsec, plus NSS tables
    gaia_base = "https://gea.esac.esa.int/tap-server/tap/sync"
    q_gaia = (
        "SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, "
        "ruwe, astrometric_excess_noise, astrometric_excess_noise_sig, ipd_gof_harmonic_amplitude, "
        "ipd_frac_multi_peak, ipd_frac_odd_win, non_single_star, phot_g_mean_mag, phot_bp_mean_mag, "
        "phot_rp_mean_mag, bp_rp, radial_velocity, radial_velocity_error, rv_nb_transits, "
        "rv_amplitude_robust, rv_chisq_pvalue, teff_gspphot, logg_gspphot, mh_gspphot, "
        "distance_gspphot, azero_gspphot, has_xp_continuous, has_rvs, has_epoch_photometry, has_epoch_rv "
        "FROM gaiadr3.gaia_source "
        "WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 265.59431, 57.447771, 0.01))"
    )
    log["calls"].append(fetch_url(tap_get(gaia_base, q_gaia, "json"), f"{OUT}/gaia_dr3_cone.json"))

    with open(f"{OUT}/01_fetch_log.json", "w") as f:
        json.dump(log, f, indent=2)

    for c in log["calls"]:
        print(c["ok"], c.get("status", c.get("error")), c.get("bytes", 0), c["dest"])


if __name__ == "__main__":
    main()
