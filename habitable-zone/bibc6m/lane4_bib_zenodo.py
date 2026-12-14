"""Lane 4: Zenodo, Crossref, and DataCite static bibliographic metadata search.

Strictly avoids ADS/SciX, arxiv.org, OpenAlex, ExoFOP, NEA, MAST, ESA TAP.
Preserves blindness to C17, other K2 campaigns, TESS, RVs, spectra, light curves, epochs.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))
import http_client
from targets import TARGETS, is_blind_excluded_text

OUT_PATH = Path("bibc6m/lane4_bib_zenodo.json")


def query_zenodo(q: str, size: int, note: str) -> dict[str, Any]:
    resp = http_client.get(
        "https://zenodo.org/api/records",
        params={"q": q, "size": size},
        note=note,
    )
    if resp.status_code != 200:
        return {"query": q, "status": resp.status_code, "total_raw": 0, "safe_hits": []}
    data = resp.json()
    hits = data.get("hits", {}).get("hits", [])
    safe_hits = []
    for h in hits:
        md = h.get("metadata", {}) or {}
        title = str(md.get("title", ""))
        desc = str(md.get("description", ""))
        kws = " ".join(str(x) for x in (md.get("keywords") or []))
        if is_blind_excluded_text(title) or is_blind_excluded_text(kws):
            continue
        # Also screen description strictly for C17/TESS/TOI/RV/spectra
        if any(
            tok in desc.lower()
            for tok in ("campaign 17", "c17", "tess", "toi-", "radial velocit", "spectroscop")
        ):
            continue
        files = [
            {"key": f.get("key"), "size": f.get("size")}
            for f in (h.get("files") or [])[:15]
        ]
        safe_hits.append(
            {
                "id": h.get("id"),
                "doi": h.get("doi"),
                "title": title,
                "publication_date": md.get("publication_date"),
                "resource_type": (md.get("resource_type") or {}).get("type"),
                "creators": [c.get("name") for c in (md.get("creators") or [])[:5]],
                "keywords": md.get("keywords") or [],
                "file_count": len(h.get("files") or []),
                "sample_files": files,
            }
        )
    return {
        "query": q,
        "status": resp.status_code,
        "returned_raw": len(hits),
        "safe_hits": safe_hits,
    }


def query_crossref(q: str, rows: int, note: str) -> dict[str, Any]:
    resp = http_client.get(
        "https://api.crossref.org/works",
        params={
            "query": q,
            "rows": rows,
            "select": "DOI,title,author,issued,container-title,type",
        },
        note=note,
    )
    if resp.status_code != 200:
        return {"query": q, "status": resp.status_code, "safe_hits": []}
    items = resp.json().get("message", {}).get("items", [])
    safe_hits = []
    for it in items:
        titles = it.get("title") or []
        title = " ".join(str(x) for x in titles)
        if is_blind_excluded_text(title):
            continue
        issued = (it.get("issued") or {}).get("date-parts", [[None]])[0]
        year = issued[0] if issued else None
        authors = [
            f"{a.get('family', '')}".strip()
            for a in (it.get("author") or [])[:4]
        ]
        safe_hits.append(
            {
                "doi": it.get("DOI"),
                "title": title,
                "year": year,
                "journal": (it.get("container-title") or [None])[0],
                "type": it.get("type"),
                "authors": authors,
            }
        )
    return {"query": q, "status": resp.status_code, "safe_hits": safe_hits}


def query_datacite(q: str, size: int, note: str) -> dict[str, Any]:
    resp = http_client.get(
        "https://api.datacite.org/dois",
        params={"query": q, "page[size]": size},
        note=note,
    )
    if resp.status_code != 200:
        return {"query": q, "status": resp.status_code, "safe_hits": []}
    data = resp.json().get("data", [])
    safe_hits = []
    for d in data:
        attr = d.get("attributes", {}) or {}
        titles = [t.get("title", "") for t in (attr.get("titles") or [])]
        title = " | ".join(titles)
        if is_blind_excluded_text(title):
            continue
        safe_hits.append(
            {
                "doi": attr.get("doi"),
                "title": title,
                "year": attr.get("publicationYear"),
                "publisher": attr.get("publisher"),
                "resource_type": (attr.get("types") or {}).get("resourceTypeGeneral"),
            }
        )
    return {"query": q, "status": resp.status_code, "safe_hits": safe_hits}


def main() -> None:
    results: dict[str, Any] = {"zenodo": {}, "crossref": {}, "datacite": {}}

    # Target-specific exact identifier searches (strictly avoiding TIC to preserve TESS blindness)
    id_queries = [
        ("epic_212596094", '"212596094"'),
        ("epic_212790999", '"212790999"'),
        ("gaia_212596094", '"3616627892210910464"'),
        ("gaia_212790999", '"3632722135397125504"'),
        ("2mass_212596094", '"J13415843-1040383"'),
        ("2mass_212790999", '"J13463225-0548428"'),
    ]

    for label, q in id_queries:
        results["zenodo"][label] = query_zenodo(q, 10, f"zenodo_{label}")
        results["crossref"][label] = query_crossref(q, 5, f"crossref_{label}")
        results["datacite"][label] = query_datacite(q, 10, f"datacite_{label}")

    # Thematic K2 C6 & Planet Hunters C6 static dataset discovery on Zenodo & DataCite
    thematic = [
        ("k2_c6_catalog", '"K2" "Campaign 6" (planet OR candidate OR eclipsing OR rotation OR variable)'),
        ("planethunters_k2", '"Planet Hunters" "K2"'),
        ("exoplanet_explorers", '"Exoplanet Explorers" "K2"'),
    ]
    for label, q in thematic:
        results["zenodo"][label] = query_zenodo(q, 10, f"zenodo_{label}")
        results["datacite"][label] = query_datacite(q, 10, f"datacite_{label}")

    results["cumulative_network_bytes"] = http_client.cumulative_bytes()
    OUT_PATH.write_text(json.dumps(results, indent=2), encoding="utf-8")

    for svc in ("zenodo", "crossref", "datacite"):
        print(f"=== {svc.upper()} ===")
        for label, rec in results[svc].items():
            hits = rec.get("safe_hits", [])
            print(f"  {label}: {len(hits)} safe hits (status={rec.get('status')})")
            for h in hits[:5]:
                print(f"    [{h.get('year') or h.get('publication_date')}] {h.get('doi')} | {str(h.get('title'))[:90]}")
    print("cumulative_bytes:", results["cumulative_network_bytes"])


if __name__ == "__main__":
    main()
