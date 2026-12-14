#!/usr/bin/env python3
"""Close out remaining archival metadata checks: NEID (obs metadata only, no RV values),
CADC (CFHT/Gemini-N), MAST CAOM (HST/JWST/GALEX/TESS), NOIRLab (WIYN/Gemini),
and key SIMBAD-linked VizieR stellar/multiplicity/imaging catalogs (NO timing tables!)."""
import json
import os
import urllib.parse
import urllib.request

OUT = "./bib1754/receipts"
os.makedirs(OUT, exist_ok=True)
HEADERS = {"User-Agent": "bib1754-metadata-audit/1.0"}
RA = 265.59431
DEC = 57.447771


def fetch(url, dest, data=None, timeout=25, extra_headers=None):
    hdrs = dict(HEADERS)
    if extra_headers:
        hdrs.update(extra_headers)
    req = urllib.request.Request(url, data=data, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            body = r.read()
            status = r.status
        with open(dest, "wb") as f:
            f.write(body)
        return True, status, len(body)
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
    log = {}

    # 1. NEID Archive TAP: OBSERVATION METADATA ONLY (no RV columns!)
    neid = "https://neid.ipac.caltech.edu/TAP/sync"
    q_neid = (
        "SELECT obsdate, nightdate, object, qobject, program, piname, exptime, obsmode, obstype, datalvl, qrad, qdecd "
        "FROM neidl2_all "
        f"WHERE (qrad BETWEEN {RA-0.02} AND {RA+0.02} AND qdecd BETWEEN {DEC-0.02} AND {DEC+0.02}) "
        "OR object LIKE '%1754%' OR qobject LIKE '%1754%' OR object LIKE '%332477926%' OR qobject LIKE '%332477926%'"
    )
    log["neid_l2_all_meta"] = fetch(tap_url(neid, q_neid), f"{OUT}/neid_l2_all_meta.json")

    q_neid0 = (
        "SELECT obsdate, nightdate, object, qobject, program, piname, exptime, obsmode, obstype, datalvl, qrad, qdecd "
        "FROM neidl0 "
        f"WHERE (qrad BETWEEN {RA-0.02} AND {RA+0.02} AND qdecd BETWEEN {DEC-0.02} AND {DEC+0.02}) "
        "OR object LIKE '%1754%' OR qobject LIKE '%1754%' OR object LIKE '%332477926%' OR qobject LIKE '%332477926%'"
    )
    log["neid_l0_meta"] = fetch(tap_url(neid, q_neid0), f"{OUT}/neid_l0_meta.json")

    # 2. CADC ObsCore TAP: bounding-box query (CFHT SPIRou/ESPaDOnS, Gemini-N MAROON-X/'Alopeke, etc.)
    cadc = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
    q_cadc = (
        "SELECT obs_collection, instrument_name, target_name, s_ra, s_dec, t_min, t_max, t_exptime, "
        "dataproduct_type, obs_id, proposal_id, proposal_pi, data_rights, obs_release_date "
        "FROM ivoa.ObsCore "
        f"WHERE s_ra BETWEEN {RA-0.015} AND {RA+0.015} AND s_dec BETWEEN {DEC-0.015} AND {DEC+0.015}"
    )
    log["cadc_obscore_box"] = fetch(tap_url(cadc, q_cadc), f"{OUT}/cadc_obscore_box.json")

    # 3. MAST CAOM Filtered (fast bounding box for HST/JWST/GALEX/TESS/PS1/etc.)
    mast_req = {
        "service": "Mast.Caom.Filtered",
        "params": {
            "columns": "obs_collection,instrument_name,obs_id,target_name,t_min,t_max,t_exptime,filters,proposal_id,proposal_pi,dataproduct_type,calib_level",
            "filters": [
                {"paramName": "s_ra", "values": [{"min": RA - 0.005, "max": RA + 0.005}]},
                {"paramName": "s_dec", "values": [{"min": DEC - 0.005, "max": DEC + 0.005}]},
            ],
        },
        "format": "json",
        "pagesize": 500,
    }
    mast_body = urllib.parse.urlencode({"request": json.dumps(mast_req)}).encode()
    log["mast_caom_box"] = fetch(
        "https://mast.stsci.edu/api/v0/invoke",
        f"{OUT}/mast_caom_box.json",
        data=mast_body,
        timeout=35,
        extra_headers={"Content-Type": "application/x-www-form-urlencoded"},
    )

    # 4. NOIRLab Astro Data Archive (tight box)
    noir_payload = json.dumps({
        "outfields": [
            "archive_filename", "caldat", "date_obs", "exposure", "ifilter", "instrument",
            "obs_type", "proc_type", "prod_type", "proposal", "ra_center", "dec_center",
            "release_date", "telescope", "object"
        ],
        "search": [
            ["ra_center", RA - 0.008, RA + 0.008],
            ["dec_center", DEC - 0.008, DEC + 0.008],
        ],
    }).encode()
    log["noirlab_tight"] = fetch(
        "https://astroarchive.noirlab.edu/api/adv_search/find/?limit=200",
        f"{OUT}/noirlab_tight.json",
        data=noir_payload,
        timeout=25,
        extra_headers={"Content-Type": "application/json"},
    )

    # 5. Harvard VizieR mirror: specific stellar/multiplicity/imaging catalogs from SIMBAD (NO timing tables!)
    viz_asu = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
    for label, cat in [
        ("viz_turtelboom26", "J/AJ/172/121"),
        ("viz_matson25", "J/AJ/169/76"),
        ("viz_lillobox24", "J/A+A/686/A232"),
        ("viz_cifuentes25", "J/A+A/693/A228"),
        ("viz_zhang23", "J/ApJS/264/17"),
        ("viz_kaltenegger21", "J/AJ/161/233"),
        ("viz_lester24", "J/AJ/167/74"),
        ("viz_birky20", "J/ApJ/892/31"),
        ("viz_li24_100pc", "J/MNRAS/533/395"),
        ("viz_parc25", "J/A+A/703/A8"),
    ]:
        url = viz_asu + "?" + urllib.parse.urlencode({
            "-source": cat,
            "-c": f"{RA} +{DEC}",
            "-c.rs": "10",
            "-out.max": "10",
        })
        log[label] = fetch(url, f"{OUT}/{label}.tsv", timeout=20)

    # 6. Check Gaia DR4 vari_summary one more time with clean query
    gaia = "https://gea.esac.esa.int/tap-server/tap/sync"
    q_vs = "SELECT * FROM gaiadr4.vari_summary WHERE source_id = 1422202558064520576"
    log["gaiadr4_vari_summary"] = fetch(tap_url(gaia, q_vs), f"{OUT}/gaiadr4_vari_summary.json", timeout=25)

    # 7. Check DACE / Geneva public RV availability metadata (if public REST exists) & SOPHIE
    log["sophie_check"] = fetch(
        f"http://atlas.obs-hp.fr/sophie/sophie.cgi?n=sophie&c=o&o=TOI-1754",
        f"{OUT}/sophie_check.html",
        timeout=15,
    )

    with open(f"{OUT}/09_fetch_log.json", "w") as f:
        json.dump(log, f, indent=2)
    for k, v in log.items():
        print(f"{k}: {v}")


if __name__ == "__main__":
    main()
