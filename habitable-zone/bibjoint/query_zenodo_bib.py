#!/usr/bin/env python3
"""Query Zenodo REST API, Crossref REST API, and Europe PMC REST API for
static bibliographic mentions of the three targets and H Company / Skydex / Exofinder.
Strictly avoids arxiv.org, OpenAlex, MAST, ExoFOP, NEA, ESA TAP, C18, and TESS epochs.
"""
import json
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

UA = {"User-Agent": "bibjoint-metadata-audit/1.0 (anonymous; mailto:none)"}


def fetch_json(url: str) -> dict:
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=25) as resp:
        return json.loads(resp.read().decode("utf-8"))


def query_zenodo(q: str, size: int = 10) -> list[dict]:
    url = f"https://zenodo.org/api/records?{urllib.parse.urlencode({'q': q, 'size': size})}"
    data = fetch_json(url)
    hits = []
    for h in data.get("hits", {}).get("hits", []):
        md = h.get("metadata", {})
        hits.append({
            "id": h.get("id"),
            "doi": h.get("doi"),
            "title": md.get("title"),
            "publication_date": md.get("publication_date"),
            "creators": [c.get("name") for c in md.get("creators", [])[:5]],
            "resource_type": md.get("resource_type", {}).get("type"),
            "html_url": h.get("links", {}).get("self_html"),
            "files": [f.get("key") for f in h.get("files", [])[:8]],
        })
    return hits


def query_crossref(q: str, rows: int = 10) -> list[dict]:
    url = f"https://api.crossref.org/works?{urllib.parse.urlencode({'query': q, 'rows': rows})}"
    data = fetch_json(url)
    hits = []
    for it in data.get("message", {}).get("items", []):
        title = (it.get("title") or [""])[0]
        yr = None
        for k in ("published-print", "published-online", "issued", "created"):
            parts = it.get(k, {}).get("date-parts", [[]])
            if parts and parts[0]:
                yr = parts[0][0]
                break
        authors = [f"{a.get('family', '')}" for a in it.get("author", [])[:4]]
        hits.append({
            "doi": it.get("DOI"),
            "year": yr,
            "title": title,
            "authors": authors,
            "container": (it.get("container-title") or [""])[0],
            "score": it.get("score"),
        })
    return hits


def query_epmc(q: str, page_size: int = 15) -> list[dict]:
    url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode({
        "query": q,
        "format": "json",
        "pageSize": page_size,
        "resultType": "lite",
    })
    data = fetch_json(url)
    hits = []
    for r in data.get("resultList", {}).get("result", []):
        hits.append({
            "id": r.get("id"),
            "source": r.get("source"),
            "doi": r.get("doi"),
            "year": r.get("pubYear"),
            "title": r.get("title"),
            "authors": r.get("authorString"),
            "journal": r.get("journalTitle"),
        })
    return hits


def main() -> None:
    out = {"queried_utc": datetime.now(timezone.utc).isoformat(), "zenodo": {}, "crossref": {}, "europepmc": {}}

    zenodo_queries = [
        '"211510580"',
        '"210933299"',
        '"248432941"',
        '"GJ 393"',
        '"Gl 393"',
        '"6997053" exoplanet',
        '"61145203" exoplanet',
        '"277888583" exoplanet',
        'Skydex exoplanet',
        'Exofinder exoplanet',
        '"H Company" exoplanet',
        '"K2" "single transit" OR "monotransit"',
        '"K2" "Campaign 4" OR "Campaign 5" OR "Campaign 14" planet candidates',
    ]
    for q in zenodo_queries:
        try:
            out["zenodo"][q] = query_zenodo(q, size=10)
        except Exception as e:
            out["zenodo"][q] = {"error": str(e)}
        time.sleep(0.25)

    crossref_queries = [
        '"211510580"',
        '"210933299"',
        '"248432941"',
        '"GJ 393" planet OR rotation OR transit',
        '"Gl 393" planet OR rotation',
        '"BD+01 2447" planet OR companion OR rotation',
        '"2MASS J08254434+1317173"',
        '"2MASS J03465708+2155011"',
        'Skydex OR Exofinder exoplanet',
    ]
    for q in crossref_queries:
        try:
            out["crossref"][q] = query_crossref(q, rows=10)
        except Exception as e:
            out["crossref"][q] = {"error": str(e)}
        time.sleep(0.25)

    epmc_queries = [
        '"211510580"',
        '"210933299"',
        '"248432941"',
        '"GJ 393" AND (planet OR transit OR K2 OR rotation)',
        '"Gl 393" AND (planet OR transit OR K2)',
        '"TIC 6997053" OR "TIC 61145203"',
    ]
    for q in epmc_queries:
        try:
            out["europepmc"][q] = query_epmc(q, page_size=15)
        except Exception as e:
            out["europepmc"][q] = {"error": str(e)}
        time.sleep(0.25)

    out_path = Path("bibjoint/receipts/bib_indices.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")
    for src in ("zenodo", "crossref", "europepmc"):
        print(f"=== {src.upper()} ===")
        for q, v in out[src].items():
            if isinstance(v, list):
                print(f"  {q}: {len(v)} hits")
                for h in v[:5]:
                    print(f"    - [{h.get('year') or h.get('publication_date')}] {h.get('title')} ({h.get('doi') or h.get('id')})")
            else:
                print(f"  {q}: ERROR {v}")


if __name__ == "__main__":
    main()
