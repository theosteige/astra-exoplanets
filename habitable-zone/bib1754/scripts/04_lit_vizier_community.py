#!/usr/bin/env python3
"""Metadata-only literature, SIMBAD, VizieR catalog-list, Zenodo, and community ledger (Skydex/Exofinder/H Company) audit for TIC 332477926 / TOI-1754."""
import json
import os
import urllib.parse
import urllib.request

OUT = "./bib1754/receipts"
os.makedirs(OUT, exist_ok=True)
HEADERS = {"User-Agent": "bib1754-metadata-audit/1.0"}


def fetch(url, dest, timeout=35, extra_headers=None):
    hdrs = dict(HEADERS)
    if extra_headers:
        hdrs.update(extra_headers)
    req = urllib.request.Request(url, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            data = r.read()
            status = r.status
        with open(dest, "wb") as f:
            f.write(data)
        return True, status, len(data)
    except Exception as e:
        return False, str(e), 0


def main():
    results = {}

    # 1. SIMBAD ASCII identifier + bibliography report (pure metadata)
    for ident_label, ident in [
        ("tic", "TIC 332477926"),
        ("gaia", "Gaia DR3 1422202558064520576"),
        ("2mass", "2MASS J17422264+5726521"),
    ]:
        url = (
            "https://simbad.cds.unistra.fr/simbad/sim-id?"
            + urllib.parse.urlencode({"output.format": "ASCII", "Ident": ident, "bibdisplay": "bibnum"})
        )
        res = fetch(url, f"{OUT}/simbad_id_{ident_label}.txt")
        results[f"simbad_{ident_label}"] = res
        if res[0] and res[2] > 500:
            break

    # Also SIMBAD bibcode list (all years)
    url_bib = (
        "https://simbad.cds.unistra.fr/simbad/sim-id?"
        + urllib.parse.urlencode({
            "output.format": "ASCII",
            "Ident": "2MASS J17422264+5726521",
            "bibdisplay": "refsum",
            "bibyear1": "1850",
            "bibyear2": "2027",
        })
    )
    results["simbad_bib_ascii"] = fetch(url_bib, f"{OUT}/simbad_bib_ascii.txt")

    # 2. VizieR catalog presence list ONLY (-out.max=0 -> zero data rows, catalog metadata only!)
    viz_url = (
        "https://vizier.cds.unistra.fr/viz-bin/votable?"
        + urllib.parse.urlencode({
            "-c": "265.59431 +57.447771",
            "-c.rs": "5",
            "-out.max": "0",
            "-meta": "1",
        })
    )
    results["vizier_catalog_meta"] = fetch(viz_url, f"{OUT}/vizier_catalog_meta.xml", timeout=60)

    # 3. arXiv API (metadata/abstracts only)
    arxiv_queries = [
        ("toi1754", 'all:"TOI-1754" OR all:"TOI 1754" OR all:"TOI1754"'),
        ("tic332477926", 'all:"332477926"'),
        ("gaia_id", 'all:"1422202558064520576"'),
        ("2mass_id", 'all:"17422264+5726521"'),
        ("typo_tic", 'all:"332477928"'),
    ]
    for label, q in arxiv_queries:
        url = "https://export.arxiv.org/api/query?" + urllib.parse.urlencode({"search_query": q, "max_results": 25})
        results[f"arxiv_{label}"] = fetch(url, f"{OUT}/arxiv_{label}.xml")

    # 4. OpenAlex API
    oa_queries = [
        ("toi1754", '"TOI-1754"'),
        ("toi_space_1754", '"TOI 1754"'),
        ("tic332477926", '"332477926"'),
        ("gaia_id", '"1422202558064520576"'),
        ("2mass_id", '"17422264+5726521"'),
    ]
    for label, q in oa_queries:
        url = "https://api.openalex.org/works?" + urllib.parse.urlencode({"search": q, "per-page": 25})
        results[f"openalex_{label}"] = fetch(url, f"{OUT}/openalex_{label}.json")

    # 5. Crossref API
    for label, q in [("toi1754", '"TOI-1754"'), ("tic332477926", '"332477926"'), ("gaia_id", '"1422202558064520576"')]:
        url = "https://api.crossref.org/works?" + urllib.parse.urlencode({"query": q, "rows": 15})
        results[f"crossref_{label}"] = fetch(url, f"{OUT}/crossref_{label}.json")

    # 6. Zenodo API
    for label, q in [("toi1754", '"TOI-1754" OR "TOI 1754"'), ("tic332477926", "332477926"), ("gaia_id", "1422202558064520576")]:
        url = "https://zenodo.org/api/records?" + urllib.parse.urlencode({"q": q, "size": 20})
        results[f"zenodo_{label}"] = fetch(url, f"{OUT}/zenodo_{label}.json")

    # 7. Community ledgers / repos (GitHub API search & direct pages — NO git!)
    gh_hdrs = {"Accept": "application/vnd.github+json"}
    gh_queries = [
        ("skydex_repo", "https://api.github.com/repos/macrogrants/skydex"),
        ("skydex_tree", "https://api.github.com/repos/macrogrants/skydex/git/trees/HEAD?recursive=1"),
        ("exofinder_repo", "https://api.github.com/repos/colindm/exofinder"),
        ("exofinder_tree", "https://api.github.com/repos/colindm/exofinder/git/trees/HEAD?recursive=1"),
        ("gh_issues_332477926", "https://api.github.com/search/issues?q=332477926+OR+%22TOI-1754%22"),
        ("gh_repos_332477926", "https://api.github.com/search/repositories?q=332477926+OR+%22TOI-1754%22"),
    ]
    for label, url in gh_queries:
        results[label] = fetch(url, f"{OUT}/{label}.json", extra_headers=gh_hdrs)

    # Check skydex.org, exofinder.com, paulbarbaste.com directly
    web_checks = [
        ("skydex_home", "https://skydex.org/"),
        ("exofinder_home", "https://exofinder.com/"),
        ("paulbarbaste_home", "https://paulbarbaste.com/"),
    ]
    for label, url in web_checks:
        results[label] = fetch(url, f"{OUT}/{label}.html")

    with open(f"{OUT}/04_fetch_log.json", "w") as f:
        json.dump(results, f, indent=2)
    for k, v in results.items():
        print(f"{k}: {v}")


if __name__ == "__main__":
    main()
