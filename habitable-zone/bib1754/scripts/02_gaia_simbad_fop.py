#!/usr/bin/env python3
"""Check Gaia TAP schemas/tables (DR3 + DR4 NSS/astrometry/params) and SIMBAD TAP for TIC 332477926."""
import json
import os
import urllib.parse
import urllib.request

OUT = "./bib1754/receipts"
HEADERS = {"User-Agent": "bib1754-metadata-audit/1.0"}
SOURCE_ID = 1422202558064520576


def fetch(url, dest, timeout=45):
    req = urllib.request.Request(url, headers=HEADERS)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            data = r.read()
            status = r.status
        with open(dest, "wb") as f:
            f.write(data)
        return True, status, len(data)
    except Exception as e:
        return False, str(e), 0


def tap_url(base, adql, fmt="json"):
    return base + "?" + urllib.parse.urlencode({
        "REQUEST": "doQuery",
        "LANG": "ADQL",
        "FORMAT": fmt,
        "QUERY": adql,
    })


def main():
    gaia = "https://gea.esac.esa.int/tap-server/tap/sync"

    # 1. List Gaia TAP tables matching dr4 or nss or exoplanet
    q_tables = (
        "SELECT schema_name, table_name FROM tap_schema.tables "
        "WHERE schema_name LIKE '%dr4%' OR table_name LIKE '%nss%' OR table_name LIKE '%exoplanet%' "
        "OR table_name LIKE '%astrophysical%' OR schema_name = 'gaiadr4'"
    )
    print("gaia_tables:", fetch(tap_url(gaia, q_tables), f"{OUT}/gaia_tap_tables.json"))

    # 2. Check Gaia DR3 astrophysical_parameters and NSS tables for source_id
    for tbl in [
        "gaiadr3.astrophysical_parameters",
        "gaiadr3.astrophysical_parameters_supp",
        "gaiadr3.nss_two_body_orbit",
        "gaiadr3.nss_acceleration_astro",
        "gaiadr3.nss_non_linear_spectro",
        "gaiadr3.nss_vim_fl",
    ]:
        q = f"SELECT * FROM {tbl} WHERE source_id = {SOURCE_ID}"
        fn = tbl.replace(".", "_")
        print(fn, fetch(tap_url(gaia, q), f"{OUT}/{fn}.json"))

    # 3. Check Gaia DR2 for comparison (proper motion anomaly / DR2-DR3)
    q_dr2 = (
        "SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, "
        "astrometric_excess_noise, astrometric_excess_noise_sig, phot_g_mean_mag, bp_rp, "
        "radial_velocity, radial_velocity_error, teff_val, radius_val, lum_val "
        f"FROM gaiadr2.gaia_source WHERE source_id = {SOURCE_ID}"
    )
    print("gaia_dr2:", fetch(tap_url(gaia, q_dr2), f"{OUT}/gaia_dr2_source.json"))

    # 4. SIMBAD TAP (correct URL: simbad.cds.unistra.fr/simbad/sim-tap/sync or simbad.u-strasbg.fr)
    # Test SIMBAD TAP endpoints
    for sim_base in [
        "https://simbad.cds.unistra.fr/simbad/sim-tap/sync",
        "https://simbad.u-strasbg.fr/simbad/sim-tap/sync",
        "http://simbad.cds.unistra.fr/simbad/sim-tap/sync",
    ]:
        q_s = "SELECT main_id, ra, dec, otype, sp_type, nbref FROM basic WHERE oid IN (SELECT oidref FROM ident WHERE id = 'TIC 332477926' OR id = 'Gaia DR3 1422202558064520576' OR id = '2MASS J17422264+5726521')"
        res = fetch(tap_url(sim_base, q_s), f"{OUT}/simbad_test.json")
        print("simbad_test", sim_base, res)
        if res[0]:
            # Fetch full idents and bibs
            q_id = "SELECT id FROM ident WHERE oidref IN (SELECT oidref FROM ident WHERE id = 'TIC 332477926' OR id = 'Gaia DR3 1422202558064520576' OR id = '2MASS J17422264+5726521')"
            print("simbad_idents:", fetch(tap_url(sim_base, q_id), f"{OUT}/simbad_idents.json"))
            q_bib = (
                "SELECT r.bibcode, r.year, r.journal, r.title, r.doi "
                "FROM has_ref hr JOIN ref r ON hr.oidbibref = r.oidbib "
                "WHERE hr.oidref IN (SELECT oidref FROM ident WHERE id = 'TIC 332477926' OR id = 'Gaia DR3 1422202558064520576' OR id = '2MASS J17422264+5726521') "
                "ORDER BY r.year DESC"
            )
            print("simbad_bib:", fetch(tap_url(sim_base, q_bib), f"{OUT}/simbad_bib.json"))
            break

    # 5. Also fetch ExoFOP target HTML page (metadata/notes/tags only — does NOT download data files!)
    exofop_html = "https://exofop.ipac.caltech.edu/tess/target.php?id=332477926"
    print("exofop_html:", fetch(exofop_html, f"{OUT}/exofop_tic332477926.html"))


if __name__ == "__main__":
    main()
