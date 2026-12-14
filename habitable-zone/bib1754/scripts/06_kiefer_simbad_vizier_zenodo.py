#!/usr/bin/env python3
"""Fetch metadata-only records for Kiefer et al. (2025), arXiv:2612.06191, Santoni Zenodo records, H Company pages, SIMBAD/VizieR TAP, and VizieR Kiefer 2025 entry."""
import json
import os
import urllib.parse
import urllib.request

OUT = "./bib1754/receipts"
os.makedirs(OUT, exist_ok=True)
HEADERS = {"User-Agent": "bib1754-metadata-audit/1.0"}


def fetch(url, dest, timeout=45):
    req = urllib.request.Request(url, headers=HEADERS)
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

    # 1. Crossref & OpenAlex metadata for Kiefer et al. 2025 (10.1051/0004-6361/202451745)
    log["kiefer_crossref"] = fetch(
        "https://api.crossref.org/works/10.1051/0004-6361/202451745",
        f"{OUT}/kiefer2025_crossref.json",
    )
    log["kiefer_openalex"] = fetch(
        "https://api.openalex.org/works/https://doi.org/10.1051/0004-6361/202451745",
        f"{OUT}/kiefer2025_openalex.json",
    )

    # 2. arXiv metadata for 2612.06191
    log["arxiv_2612_06191"] = fetch(
        "https://export.arxiv.org/api/query?id_list=2612.06191",
        f"{OUT}/arxiv_2612_06191.xml",
    )

    # 3. Zenodo API metadata ONLY for 24888780, 24890337, 25025418, 25025663
    for recid in ["24888780", "24890337", "25025418", "25025663"]:
        log[f"zenodo_{recid}"] = fetch(
            f"https://zenodo.org/api/records/{recid}",
            f"{OUT}/zenodo_rec_{recid}.json",
        )

    # 4. H Company / Paul Barbaste astronomy pages
    for label, url in [
        ("pb_blog_planet", "https://paulbarbaste.com/blog/a-planet-and-a-galaxy-by-hand/"),
        ("pb_h_astronomist", "https://paulbarbaste.com/projects/h-astronomist/"),
        ("pb_the_astronomists", "https://paulbarbaste.com/projects/the-astronomists/"),
    ]:
        log[label] = fetch(url, f"{OUT}/{label}.html")

    # 5. SIMBAD Sesame XML + Harvard SIMBAD TAP mirror
    log["sesame_tic"] = fetch(
        "https://cds.unistra.fr/cgi-bin/nph-sesame/-oxp/SNV?TIC%20332477926",
        f"{OUT}/sesame_tic.xml",
    )
    log["sesame_2mass"] = fetch(
        "https://cds.unistra.fr/cgi-bin/nph-sesame/-oxp/SNV?2MASS%20J17422264%2B5726521",
        f"{OUT}/sesame_2mass.xml",
    )
    sim_harv = "https://simbad.harvard.edu/simbad/sim-tap/sync"
    q_s = (
        "SELECT b.oid, b.main_id, b.ra, b.dec, b.otype, b.sp_type, b.plx_value, b.pmra, b.pmdec, b.nbref "
        "FROM basic AS b "
        "WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', 265.59431, 57.447771, 0.005)) = 1"
    )
    log["simbad_harv_basic"] = fetch(tap_url(sim_harv, q_s), f"{OUT}/simbad_harv_basic.json")
    q_id = (
        "SELECT i.id FROM ident AS i JOIN basic AS b ON i.oidref = b.oid "
        "WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', 265.59431, 57.447771, 0.005)) = 1"
    )
    log["simbad_harv_ident"] = fetch(tap_url(sim_harv, q_id), f"{OUT}/simbad_harv_ident.json")
    q_bib = (
        "SELECT r.bibcode, r.year, r.journal, r.title, r.doi "
        "FROM basic AS b JOIN has_ref AS hr ON b.oid = hr.oidref JOIN ref AS r ON hr.oidbibref = r.oidbib "
        "WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', 265.59431, 57.447771, 0.005)) = 1 "
        "ORDER BY r.year DESC"
    )
    log["simbad_harv_bib"] = fetch(tap_url(sim_harv, q_bib), f"{OUT}/simbad_harv_bib.json")

    # 6. VizieR TAP: check Kiefer et al. 2025 (J/A+A/...) + Gaia/stellar catalogs (NO timing tables!)
    viz_tap = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"
    q_kiefer_tbl = (
        "SELECT table_name, description FROM tap_schema.tables "
        "WHERE table_name LIKE 'J/A+A/%' AND (description LIKE '%Kiefer%' OR description LIKE '%GASTON%' OR description LIKE '%RUWE%')"
    )
    log["vizier_kiefer_tables"] = fetch(tap_url(viz_tap, q_kiefer_tbl), f"{OUT}/vizier_kiefer_tables.json")

    # Also query VizieR catalog index via vizier-bin/votable on Harvard mirror or CDS viz-bin/asu-tsv with -meta
    log["vizier_cds_list"] = fetch(
        "https://vizier.cds.unistra.fr/viz-bin/VizieR-4?-c=265.59431+%2B57.447771&-c.rs=5&-out.max=0",
        f"{OUT}/vizier_cds_list.html",
        timeout=60,
    )

    # Check ExoFOP Change Log (metadata only)
    log["exofop_changelog"] = fetch(
        "https://exofop.ipac.caltech.edu/tess/changelog.php?id=332477926",
        f"{OUT}/exofop_changelog.html",
    )

    with open(f"{OUT}/06_fetch_log.json", "w") as f:
        json.dump(log, f, indent=2)
    for k, v in log.items():
        print(f"{k}: {v}")


if __name__ == "__main__":
    main()
