"""Check DataCite, Zenodo, and Crossref for static C6 tables of Reinhold & Hekker 2020,
Pope+ 2016, Gordon+ 2021, K2 EBs, and double-check unquoted EPIC bibliographic hits."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))
import http_client
from targets import is_blind_excluded_text

OUT_PATH = Path("bibc6m/lane4_extra_catalogs.json")


def dc_search(q: str, note: str, size: int = 8) -> list[dict[str, Any]]:
    r = http_client.get(
        "https://api.datacite.org/dois",
        params={"query": q, "page[size]": size},
        note=note,
    )
    if r.status_code != 200:
        return []
    out = []
    for d in r.json().get("data", []):
        a = d.get("attributes", {}) or {}
        title = " | ".join(t.get("title", "") for t in (a.get("titles") or []))
        if is_blind_excluded_text(title):
            continue
        out.append(
            {
                "doi": a.get("doi"),
                "year": a.get("publicationYear"),
                "publisher": a.get("publisher"),
                "title": title,
                "url": a.get("url"),
            }
        )
    return out


def zen_search(q: str, note: str, size: int = 8) -> list[dict[str, Any]]:
    r = http_client.get(
        "https://zenodo.org/api/records",
        params={"q": q, "size": size},
        note=note,
    )
    if r.status_code != 200:
        return []
    out = []
    for h in r.json().get("hits", {}).get("hits", []):
        md = h.get("metadata", {}) or {}
        title = str(md.get("title", ""))
        if is_blind_excluded_text(title):
            continue
        out.append(
            {
                "id": h.get("id"),
                "doi": h.get("doi"),
                "date": md.get("publication_date"),
                "title": title,
                "files": [
                    {"key": f.get("key"), "size": f.get("size")}
                    for f in (h.get("files") or [])[:25]
                ],
            }
        )
    return out


def main() -> None:
    out: dict[str, Any] = {"datacite": {}, "zenodo": {}, "crossref_unquoted": {}}

    for label, q in [
        ("reinhold_2020_vizier", "Reinhold Hekker K2 rotation"),
        ("pope_2016_k2", "Pope Parviainen Aigrain K2 Campaigns 5 6"),
        ("gordon_2021_k2", "Gordon Luger Agol K2 rotation"),
        ("k2_eb_villanova", "K2 eclipsing binary catalog"),
    ]:
        out["datacite"][label] = dc_search(q, f"dc_{label}")
        out["zenodo"][label] = zen_search(q, f"zen_{label}")
        print(f"=== {label} ===")
        print("  DataCite:", [(x["year"], x["publisher"], x["doi"], x["title"][:60]) for x in out["datacite"][label][:4]])
        print("  Zenodo:", [(x["date"], x["doi"], x["title"][:60], len(x["files"])) for x in out["zenodo"][label][:4]])

    # Double-check Crossref unquoted exact EPIC queries (filter only astronomy/exact hits)
    for epic in ("212596094", "212790999"):
        r = http_client.get(
            "https://api.crossref.org/works",
            params={
                "query.bibliographic": f"EPIC {epic}",
                "rows": 5,
                "select": "DOI,title,issued,container-title",
            },
            note=f"cr_unq_{epic}",
        )
        items = r.json().get("message", {}).get("items", []) if r.status_code == 200 else []
        exact = []
        for it in items:
            t = " ".join(str(x) for x in (it.get("title") or []))
            if is_blind_excluded_text(t):
                continue
            if epic in t:
                exact.append({"doi": it.get("DOI"), "title": t, "journal": (it.get("container-title") or [None])[0]})
        out["crossref_unquoted"][epic] = {"raw_returned": len(items), "title_exact_matches": exact}
        print(f"Crossref EPIC {epic}: raw={len(items)}, title_exact={exact}")

    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("cumulative_bytes:", http_client.cumulative_bytes())


if __name__ == "__main__":
    main()
