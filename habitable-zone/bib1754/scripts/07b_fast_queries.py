#!/usr/bin/env python3
"""Fast metadata queries (15s timeout): SIMBAD bib, H Company Zenodo, NEID, KOA name search,
CADC ObsCore, MAST TESSCut sectors, MAST CAOM, and Kiefer 2025 VizieR / arXiv."""
import json
import os
import urllib.parse
import urllib.request

OUT = "./bib1754/receipts"
os.makedirs(OUT, exist_ok=True)
HEADERS = {"User-Agent": "bib1754-metadata-audit/1.0"}
RA = 265.59431
DEC = 57.447771
GAIA_ID = 1422202558064520576


def fetch(url, dest, data=None, timeout=20, extra_headers=None):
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

    # 1. SIMBAD Harvard TAP: get exact ref columns then pull all refs for oid 17843225 & 22820811
    sim = "https://simbad.harvard.edu/simbad/sim-tap/sync"
    q_cols = "SELECT table_name, column_name FROM TAP_SCHEMA.columns WHERE table_name IN ('ref', 'has_ref')"
    log["simbad_ref_cols"] = fetch(tap_url(sim, q_cols), f"{OUT}/simbad_ref_cols.json")
    if log["simbad_ref_cols"][0]:
        q_bib = (
            "SELECT hr.oidref, r.bibcode, r.year, r.journal, r.title, r.doi "
            "FROM has_ref AS hr JOIN ref AS r ON hr.oidbibref = r.oidbib "
            "WHERE hr.oidref IN (17843225, 22820811) ORDER BY r.year DESC"
        )
        # Check actual column names from simbad_ref_cols.json
        cd = json.load(open(f"{OUT}/simbad_ref_cols.json"))
        rcols = [r[1] for r in cd.get("data", []) if r[0] == "ref"]
        hcols = [r[1] for r in cd.get("data", []) if r[0] == "has_ref"]
        print("SIMBAD ref cols:", rcols, "has_ref cols:", hcols)
        if "oidbib" in rcols and "oidbibref" in hcols:
            sel = ", ".join(f"r.{c}" for c in ["bibcode", "year", "journal", "title", "doi"] if c in rcols)
            q_bib = f"SELECT hr.oidref, {sel} FROM has_ref AS hr JOIN ref AS r ON hr.oidbibref = r.oidbib WHERE hr.oidref IN (17843225, 22820811) ORDER BY r.year DESC"
            log["simbad_bib"] = fetch(tap_url(sim, q_bib), f"{OUT}/simbad_bib_harv.json")

    # 2. H Company Zenodo API metadata ONLY
    for zid in ["24031885", "24031982", "24033274"]:
        log[f"zenodo_h_{zid}"] = fetch(
            f"https://zenodo.org/api/records/{zid}",
            f"{OUT}/zenodo_h_{zid}.json",
        )
    log["hcompany_news"] = fetch(
        "https://hcompany.ai/newsroom/a-thousand-pairs-of-eyes",
        f"{OUT}/hcompany_news.html",
    )

    # 3. NEID Archive TAP (metadata only - check columns first then query)
    neid = "https://neid.ipac.caltech.edu/TAP/sync"
    q_nc = "SELECT column_name FROM TAP_SCHEMA.columns WHERE table_name = 'neidl2'"
    log["neid_cols"] = fetch(tap_url(neid, q_nc), f"{OUT}/neid_cols.json")
    for tbl in ["neidl0", "neidl2", "neidl2_all"]:
        q = f"SELECT * FROM {tbl} WHERE qtarget LIKE '%1754%' OR qtarget LIKE '%332477926%' OR CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, 0.02)) = 1"
        res = fetch(tap_url(neid, q), f"{OUT}/neid_{tbl}.json")
        if not res[0]:
            q2 = f"SELECT * FROM {tbl} WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, 0.02)) = 1"
            res = fetch(tap_url(neid, q2), f"{OUT}/neid_{tbl}.json")
        log[f"neid_{tbl}"] = res

    # 4. KOA name search (HIRES, KPF, reduced_data)
    koa = "https://koa.ipac.caltech.edu/TAP/sync"
    for tbl in ["koa_hires", "koa_kpf", "koa_reduced_data"]:
        q = f"SELECT * FROM {tbl} WHERE targname LIKE '%1754%' OR targname LIKE '%332477926%'"
        log[f"koa_name_{tbl}"] = fetch(tap_url(koa, q), f"{OUT}/koa_name_{tbl}.json")

    # 5. CADC ObsCore TAP
    cadc = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
    q_cadc = (
        "SELECT obs_collection, instrument_name, target_name, s_ra, s_dec, t_min, t_max, t_exptime, "
        "dataproduct_type, obs_id, proposal_id, proposal_pi, data_rights, obs_release_date "
        "FROM ivoa.ObsCore "
        f"WHERE INTERSECTS(CIRCLE('ICRS', {RA}, {DEC}, 0.015), s_region) = 1"
    )
    log["cadc_obscore"] = fetch(tap_url(cadc, q_cadc), f"{OUT}/cadc_obscore.json")

    # 6. MAST TESSCut sector list + MAST CAOM filtered (30s timeout)
    log["mast_tess_sectors"] = fetch(
        f"https://mast.stsci.edu/tesscut/api/v0.1/sector?ra={RA}&dec={DEC}",
        f"{OUT}/mast_tess_sectors.json",
        timeout=30,
    )
    mast_req = {
        "service": "Mast.Caom.Filtered.Position",
        "params": {
            "columns": "obs_collection,instrument_name,obs_id,target_name,t_min,t_max,t_exptime,filters,proposal_id,proposal_pi,dataproduct_type,calib_level",
            "filters": [],
            "position": f"{RA}, {DEC}, 0.005",
        },
        "format": "json",
        "pagesize": 500,
    }
    mast_body = urllib.parse.urlencode({"request": json.dumps(mast_req)}).encode()
    log["mast_caom_pos"] = fetch(
        "https://mast.stsci.edu/api/v0/invoke",
        f"{OUT}/mast_caom_pos.json",
        data=mast_body,
        timeout=35,
        extra_headers={"Content-Type": "application/x-www-form-urlencoded"},
    )

    # 7. Harvard VizieR mirror for Kiefer et al. (2025) J/A+A/702/A77 + APOGEE + LAMOST
    viz_asu = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
    for label, cat in [
        ("viz_kiefer25", "J/A+A/702/A77"),
        ("viz_apogee17", "III/286/catalog"),
        ("viz_lamost7", "V/156/dr7lrs"),
        ("viz_lamost9", "V/159/dr9lrs"),
        ("viz_kervella22", "J/A+A/657/A7"),
        ("viz_elbadry21", "J/MNRAS/506/2269"),
        ("viz_bj21", "I/352/gedr3dis"),
    ]:
        url = viz_asu + "?" + urllib.parse.urlencode({
            "-source": cat,
            "-c": f"{RA} +{DEC}",
            "-c.rs": "10",
            "-out.max": "10",
        })
        log[label] = fetch(url, f"{OUT}/{label}.tsv", timeout=20)

    # Also Harvard VizieR metadata catalog presence list (-out.max=0 -> zero data rows!)
    viz_meta_url = "https://vizier.cfa.harvard.edu/viz-bin/VizieR-4?" + urllib.parse.urlencode({
        "-c": f"{RA} +{DEC}",
        "-c.rs": "5",
        "-out.max": "0",
    })
    log["viz_harv_meta_list"] = fetch(viz_meta_url, f"{OUT}/viz_harv_meta_list.html", timeout=25)

    with open(f"{OUT}/07b_fetch_log.json", "w") as f:
        json.dump(log, f, indent=2)
    for k, v in log.items():
        print(f"{k}: {v}")


if __name__ == "__main__":
    main()
