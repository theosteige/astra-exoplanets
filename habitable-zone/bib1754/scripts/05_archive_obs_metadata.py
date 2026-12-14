#!/usr/bin/env python3
"""Query public astronomical archives for OBSERVATION METADATA ONLY around TIC 332477926 (RA=265.59431, Dec=+57.447771).
NO light curves, spectra, images, RV time series, or transit times are downloaded."""
import json
import os
import urllib.parse
import urllib.request

OUT = "./bib1754/receipts"
os.makedirs(OUT, exist_ok=True)
HEADERS = {"User-Agent": "bib1754-metadata-audit/1.0"}
RA = 265.59431
DEC = 57.447771


def fetch(url, dest, data=None, timeout=45, extra_headers=None):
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

    # 1. MAST CAOM Cone (metadata only: obs_collection, instrument, proposals, TESS sectors, HST/JWST/GALEX/etc.)
    mast_req = {
        "service": "Mast.Caom.Cone",
        "params": {"ra": RA, "dec": DEC, "radius": 0.006},
        "format": "json",
        "pagesize": 1000,
        "removenullcolumns": True,
    }
    mast_body = urllib.parse.urlencode({"request": json.dumps(mast_req)}).encode()
    log["mast_caom"] = fetch(
        "https://mast.stsci.edu/api/v0/invoke",
        f"{OUT}/mast_caom_cone.json",
        data=mast_body,
        extra_headers={"Content-Type": "application/x-www-form-urlencoded"},
    )

    # 2. MAST TIC v8.2 catalog record (stellar params & flags)
    tic_req = {
        "service": "Mast.Catalogs.Filtered.Tic",
        "params": {"columns": "*", "filters": [{"paramName": "ID", "values": ["332477926"]}]},
        "format": "json",
    }
    tic_body = urllib.parse.urlencode({"request": json.dumps(tic_req)}).encode()
    log["mast_tic82"] = fetch(
        "https://mast.stsci.edu/api/v0/invoke",
        f"{OUT}/mast_tic82.json",
        data=tic_body,
        extra_headers={"Content-Type": "application/x-www-form-urlencoded"},
    )

    # 3. CADC ObsCore TAP (CFHT SPIRou/ESPaDOnS, Gemini-N MAROON-X/'Alopeke, etc. - metadata only)
    cadc_base = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
    q_cadc = (
        "SELECT obs_collection, instrument_name, target_name, s_ra, s_dec, t_min, t_max, t_exptime, "
        "em_min, em_max, dataproduct_type, obs_id, proposal_id, proposal_pi, data_rights, obs_release_date "
        "FROM ivoa.ObsCore "
        f"WHERE CONTAINS(POINT('ICRS', s_ra, s_dec), CIRCLE('ICRS', {RA}, {DEC}, 0.01)) = 1"
    )
    log["cadc_obscore"] = fetch(tap_url(cadc_base, q_cadc, "json"), f"{OUT}/cadc_obscore.json")

    # 4. KOA (Keck Observatory Archive) TAP (HIRES, KPF, NIRC2, etc. - metadata only)
    koa_base = "https://koa.ipac.caltech.edu/TAP/sync"
    q_koa_tbls = "SELECT table_name FROM tap_schema.tables"
    log["koa_tables"] = fetch(tap_url(koa_base, q_koa_tbls, "json"), f"{OUT}/koa_tables.json")
    for tbl in ["koa_hires", "koa_kpf", "koa_nirc2", "koa_nirspec", "koa_osiris"]:
        q_k = (
            f"SELECT * FROM {tbl} "
            f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, 0.015)) = 1"
        )
        log[f"koa_{tbl}"] = fetch(tap_url(koa_base, q_k, "json"), f"{OUT}/{tbl}.json")

    # 5. NEID Archive (NExScI) TAP (if available)
    neid_base = "https://neid.ipac.caltech.edu/TAP/sync"
    q_neid_tbls = "SELECT table_name FROM tap_schema.tables"
    log["neid_tables"] = fetch(tap_url(neid_base, q_neid_tbls, "json"), f"{OUT}/neid_tables.json")

    # 6. NOIRLab Astro Data Archive (WIYN NESSI/NEID, KPNO, Gemini-N)
    noir_payload = json.dumps({
        "outfields": [
            "archive_filename", "caldat", "date_obs", "exposure", "ifilter", "instrument",
            "obs_type", "proc_type", "prod_type", "proposal", "ra_center", "dec_center",
            "release_date", "telescope", "object"
        ],
        "search": [
            ["ra_center", RA - 0.02, RA + 0.02],
            ["dec_center", DEC - 0.02, DEC + 0.02],
        ],
    }).encode()
    log["noirlab"] = fetch(
        "https://astroarchive.noirlab.edu/api/adv_search/find/?limit=300",
        f"{OUT}/noirlab_meta.json",
        data=noir_payload,
        extra_headers={"Content-Type": "application/json"},
    )

    # 7. ESO TAP ObsCore (check northern decl cutoff / any observations)
    eso_base = "https://archive.eso.org/tap_obs/sync"
    q_eso = (
        "SELECT dp_id, instrument_name, target_name, s_ra, s_dec, t_min, t_exptime, obs_collection, proposal_id "
        "FROM ivoa.ObsCore "
        f"WHERE CONTAINS(POINT('ICRS', s_ra, s_dec), CIRCLE('ICRS', {RA}, {DEC}, 0.02)) = 1"
    )
    log["eso_obscore"] = fetch(tap_url(eso_base, q_eso, "json"), f"{OUT}/eso_obscore.json")

    # 8. IA2 TNG TAP (HARPS-N, GIANO-B, DOLORES)
    tng_base = "https://archives.ia2.inaf.it/tng/tap/sync"
    q_tng = (
        "SELECT * FROM ivoa.ObsCore "
        f"WHERE CONTAINS(POINT('ICRS', s_ra, s_dec), CIRCLE('ICRS', {RA}, {DEC}, 0.02)) = 1"
    )
    log["tng_obscore"] = fetch(tap_url(tng_base, q_tng, "json"), f"{OUT}/tng_obscore.json")

    # 9. CAHA SVO / ObsCore TAP (CARMENES, AstraLux)
    caha_base = "https://caha.sdc.cab.inta-csic.es/calto/tap/sync"
    q_caha = (
        "SELECT * FROM ivoa.ObsCore "
        f"WHERE CONTAINS(POINT('ICRS', s_ra, s_dec), CIRCLE('ICRS', {RA}, {DEC}, 0.02)) = 1"
    )
    log["caha_obscore"] = fetch(tap_url(caha_base, q_caha, "json"), f"{OUT}/caha_obscore.json")

    with open(f"{OUT}/05_archive_log.json", "w") as f:
        json.dump(log, f, indent=2)
    for k, v in log.items():
        print(f"{k}: {v}")


if __name__ == "__main__":
    main()
