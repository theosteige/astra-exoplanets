#!/usr/bin/env python3
"""Query Gaia DR4 summary/orbit/exoplanet/astrophysical metadata (NO epoch time series!), Exoplanet.eu, and ExoFOP notes."""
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

    # 1. Gaia DR4 summary/metadata tables ONLY (NO epoch photometry/RV/astrometry time-series!)
    dr4_tables = [
        "gaiadr4.gaia_source",
        "gaiadr4.gaia_exoplanet_candidates",
        "gaiadr4.nss_two_body_orbit",
        "gaiadr4.nss_two_body_orbit_supp",
        "gaiadr4.nss_masses",
        "gaiadr4.nss_masses_supp",
        "gaiadr4.nss_acceleration_astro",
        "gaiadr4.nss_acceleration_astro_supp",
        "gaiadr4.nss_multiple_orbits",
        "gaiadr4.nss_multiple_orbits_supp",
        "gaiadr4.nss_multiplicity",
        "gaiadr4.nss_non_linear_spectro",
        "gaiadr4.nss_resolved_pair",
        "gaiadr4.nss_resolved_pair_supp",
        "gaiadr4.nss_vim_fl",
        "gaiadr4.rv_combined_orbital_solutions",
        "gaiadr4.rvs_two_body_orbit",
        "gaiadr4.ap_xp",
        "gaiadr4.ap_xp_supp",
        "gaiadr4.ap_rvs",
        "gaiadr4.ap_chem",
        "gaiadr4.ap_class",
        "gaiadr4.vari_summary",
        "gaiadr4.vari_rotation_modulation",
        "gaiadr4.vari_planetary_transit",
        "gaiadr4.vari_rad_vel_statistics",
        "gaiadr4.spurious_signal",
        "gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0",
        "gaiadr4.nss_orbital_alternative_validation_criteria_k2_a0",
        "gaiadr4.nss_orbital_alternative_validation_criteria_k1_a23",
    ]
    for tbl in dr4_tables:
        q = f"SELECT * FROM {tbl} WHERE source_id = {SOURCE_ID}"
        fn = tbl.replace(".", "_")
        ok, st, n = fetch(tap_url(gaia, q), f"{OUT}/{fn}.json")
        rows = 0
        if ok:
            try:
                rows = len(json.load(open(f"{OUT}/{fn}.json")).get("data", []))
            except Exception:
                rows = -1
        print(f"{fn}: ok={ok} status={st} bytes={n} rows={rows}")

    # 2. Exoplanet.eu TAP query (VOParis EPN-TAP)
    eu_tap = "http://voparis-tap-planeto.obspm.fr/tap/sync"
    q_eu = "SELECT * FROM exoplanet.epn_core WHERE target_name LIKE '%1754%' OR alt_target_name LIKE '%1754%' OR alt_target_name LIKE '%332477926%' OR alt_target_name LIKE '%1422202558064520576%'"
    print("exoplanet_eu_tap:", fetch(tap_url(eu_tap, q_eu), f"{OUT}/exoplanet_eu_tap.json"))

    # Also try exoplanet.eu direct catalog search / page
    for slug in ["toi_1754_c", "toi_1754_b", "toi_1754_01"]:
        url = f"https://exoplanet.eu/catalog/{slug}/"
        print(f"exoplanet_eu_{slug}:", fetch(url, f"{OUT}/exoplanet_eu_{slug}.html"))

    # 3. ExoFOP Observing Notes page (metadata text only)
    obsnotes_url = "https://exofop.ipac.caltech.edu/tess/edit_obsnotes.php?id=332477926"
    print("exofop_obsnotes:", fetch(obsnotes_url, f"{OUT}/exofop_obsnotes.html"))


if __name__ == "__main__":
    main()
