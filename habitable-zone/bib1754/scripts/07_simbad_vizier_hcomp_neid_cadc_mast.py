#!/usr/bin/env python3
"""Fetch SIMBAD refs/mes, VizieR Kiefer 2025 + LAMOST + APOGEE + stellar catalogs (NO timing tables!),
H Company Zenodo metadata, NEID/KOA/CADC/MAST-TESS-sectors observation metadata."""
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

    # 1. SIMBAD Harvard TAP: refs and measurements for oid 17843225 (TOI-1754) & 22820811 (TOI-1754.01)
    sim = "https://simbad.harvard.edu/simbad/sim-tap/sync"
    q_bib = (
        "SELECT hr.oidref, r.bibcode, r.year, r.journal, r.title, r.doi "
        "FROM has_ref AS hr JOIN ref AS r ON hr.oidbibref = r.oidbib "
        "WHERE hr.oidref IN (17843225, 22820811) ORDER BY r.year DESC"
    )
    log["simbad_bib"] = fetch(tap_url(sim, q_bib), f"{OUT}/simbad_bib_harv.json")

    q_mes = "SELECT * FROM mesFe_h WHERE oidref = 17843225"
    log["simbad_mes_feh"] = fetch(tap_url(sim, q_mes), f"{OUT}/simbad_mes_feh.json")

    q_spt = "SELECT * FROM mesSpT WHERE oidref = 17843225"
    log["simbad_mes_spt"] = fetch(tap_url(sim, q_spt), f"{OUT}/simbad_mes_spt.json")

    q_vel = "SELECT * FROM mesVelocities WHERE oidref = 17843225"
    log["simbad_mes_vel"] = fetch(tap_url(sim, q_vel), f"{OUT}/simbad_mes_vel.json")

    # 2. VizieR TAP: Kiefer et al. 2025 (J/A+A/702/A77), LAMOST, APOGEE, Kervella+2022, El-Badry+2021
    viz = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"
    q_k702 = "SELECT table_name, description FROM tap_schema.tables WHERE table_name LIKE 'J/A+A/702/A77%'"
    log["viz_kiefer_list"] = fetch(tap_url(viz, q_k702), f"{OUT}/viz_kiefer_list.json")

    # Query LAMOST DR7/DR8/DR9 M-dwarf / general catalogs & APOGEE DR17 via VizieR TAP
    viz_queries = [
        ("viz_apogee_dr17", f"SELECT * FROM \"III/286/catalog\" WHERE 1=CONTAINS(POINT('ICRS', RAJ2000, DEJ2000), CIRCLE('ICRS', {RA}, {DEC}, 0.005))"),
        ("viz_lamost_dr7_lrs", f"SELECT * FROM \"V/156/dr7lrs\" WHERE 1=CONTAINS(POINT('ICRS', RAJ2000, DEJ2000), CIRCLE('ICRS', {RA}, {DEC}, 0.005))"),
        ("viz_lamost_dr7_mrs", f"SELECT * FROM \"V/156/dr7mrs\" WHERE 1=CONTAINS(POINT('ICRS', RAJ2000, DEJ2000), CIRCLE('ICRS', {RA}, {DEC}, 0.005))"),
        ("viz_lamost_dr9_lrs", f"SELECT * FROM \"V/159/dr9lrs\" WHERE 1=CONTAINS(POINT('ICRS', RAJ2000, DEJ2000), CIRCLE('ICRS', {RA}, {DEC}, 0.005))"),
        ("viz_kervella22", f"SELECT * FROM \"J/A+A/657/A7/tablea1\" WHERE GaiaEDR3 = {GAIA_ID}"),
        ("viz_elbadry21", f"SELECT * FROM \"J/MNRAS/506/2269/catalog\" WHERE source_id1 = {GAIA_ID} OR source_id2 = {GAIA_ID}"),
        ("viz_starhorse", f"SELECT * FROM \"I/354/starhorse2021\" WHERE Source = {GAIA_ID}"),
        ("viz_bj21", f"SELECT * FROM \"I/352/gedr3dis\" WHERE Source = {GAIA_ID}"),
    ]
    for label, q in viz_queries:
        log[label] = fetch(tap_url(viz, q), f"{OUT}/{label}.json")

    # 3. H Company Zenodo API metadata ONLY
    for zid in ["24031885", "24031982", "24033274"]:
        log[f"zenodo_h_{zid}"] = fetch(
            f"https://zenodo.org/api/records/{zid}",
            f"{OUT}/zenodo_h_{zid}.json",
        )
    log["hcompany_news"] = fetch(
        "https://hcompany.ai/newsroom/a-thousand-pairs-of-eyes",
        f"{OUT}/hcompany_news.html",
    )

    # 4. NEID Archive TAP (metadata only)
    neid = "https://neid.ipac.caltech.edu/TAP/sync"
    for tbl in ["neidl0", "neidl2", "neidl2_all"]:
        q = (
            f"SELECT * FROM {tbl} "
            f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, 0.02)) = 1"
        )
        log[f"neid_{tbl}"] = fetch(tap_url(neid, q), f"{OUT}/neid_{tbl}.json")

    # 5. KOA name search (HIRES, KPF, reduced_data)
    koa = "https://koa.ipac.caltech.edu/TAP/sync"
    for tbl in ["koa_hires", "koa_kpf", "koa_reduced_data"]:
        q = f"SELECT * FROM {tbl} WHERE targname LIKE '%1754%' OR targname LIKE '%332477926%'"
        log[f"koa_name_{tbl}"] = fetch(tap_url(koa, q), f"{OUT}/koa_name_{tbl}.json")

    # 6. CADC ObsCore TAP (fixed ADQL syntax)
    cadc = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
    q_cadc = (
        "SELECT obs_collection, instrument_name, target_name, s_ra, s_dec, t_min, t_max, t_exptime, "
        "dataproduct_type, obs_id, proposal_id, proposal_pi, data_rights, obs_release_date "
        "FROM ivoa.ObsCore "
        f"WHERE INTERSECTS(CIRCLE('ICRS', {RA}, {DEC}, 0.015), s_region) = 1"
    )
    log["cadc_obscore"] = fetch(tap_url(cadc, q_cadc), f"{OUT}/cadc_obscore.json")

    # 7. MAST TESSCut sector list (pure metadata: observed TESS sectors) + MAST CAOM filtered
    log["mast_tess_sectors"] = fetch(
        f"https://mast.stsci.edu/tesscut/api/v0.1/sector?ra={RA}&dec={DEC}",
        f"{OUT}/mast_tess_sectors.json",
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
        timeout=60,
        extra_headers={"Content-Type": "application/x-www-form-urlencoded"},
    )

    with open(f"{OUT}/07_fetch_log.json", "w") as f:
        json.dump(log, f, indent=2)
    for k, v in log.items():
        print(f"{k}: {v}")


if __name__ == "__main__":
    main()
