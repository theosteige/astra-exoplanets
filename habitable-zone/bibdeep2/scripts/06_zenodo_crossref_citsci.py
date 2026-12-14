#!/usr/bin/env python3
"""Step 6: Audit unindexed Zenodo, DataCite, Crossref, and C5/C18-scoped Zooniverse citizen-science metadata (strictly blind to C16 & TESS)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import netutil


def query_zenodo(q: str, purpose: str, size: int = 10):
    r = netutil.fetch(
        "https://zenodo.org/api/records",
        params={"q": q, "size": str(size)},
        purpose=purpose,
    )
    if not r["ok"]:
        return {"ok": False, "error": r["error"], "total": 0, "clean_hits": [], "blind_excluded": 0}
    js = json.loads(r["text"])
    hits = js.get("hits", {}).get("hits", [])
    total = js.get("hits", {}).get("total", 0)
    clean = []
    blind_excl = 0
    for h in hits:
        meta = h.get("metadata", {})
        title = meta.get("title", "") or ""
        desc = meta.get("description", "") or ""
        kw = " ".join(meta.get("keywords", []) or [])
        if netutil.is_blind_excluded_text(f"{title} {desc} {kw}"):
            blind_excl += 1
            continue
        clean.append({
            "id": h.get("id"),
            "doi": meta.get("doi") or h.get("doi"),
            "title": title,
            "publication_date": meta.get("publication_date"),
            "resource_type": (meta.get("resource_type") or {}).get("type"),
            "creators": [c.get("name") for c in (meta.get("creators") or [])[:5]],
            "url": (h.get("links") or {}).get("self_html"),
        })
    return {"ok": True, "error": None, "total_raw": total, "clean_hits": clean, "blind_excluded": blind_excl}


def query_crossref(q: str, purpose: str, rows: int = 10):
    r = netutil.fetch(
        "https://api.crossref.org/works",
        params={"query": q, "rows": str(rows), "select": "DOI,title,published,container-title,author,type"},
        purpose=purpose,
    )
    if not r["ok"]:
        return {"ok": False, "error": r["error"], "total_raw": 0, "clean_hits": [], "blind_excluded": 0}
    js = json.loads(r["text"])
    msg = js.get("message", {})
    items = msg.get("items", [])
    total = msg.get("total-results", 0)
    clean = []
    blind_excl = 0
    for it in items:
        title = " ".join(it.get("title") or [])
        journal = " ".join(it.get("container-title") or [])
        if netutil.is_blind_excluded_text(f"{title} {journal}"):
            blind_excl += 1
            continue
        # Only retain items if the exact token appears or rows small; note Crossref full-text matches may not show ID in title
        pub = (it.get("published") or {}).get("date-parts", [[None]])[0]
        clean.append({
            "doi": it.get("DOI"),
            "title": title,
            "journal": journal,
            "year": pub[0] if pub else None,
            "type": it.get("type"),
        })
    return {"ok": True, "error": None, "total_raw": total, "clean_hits": clean, "blind_excluded": blind_excl}


def query_datacite(q: str, purpose: str, page_size: int = 10):
    r = netutil.fetch(
        "https://api.datacite.org/dois",
        params={"query": q, "page[size]": str(page_size)},
        purpose=purpose,
    )
    if not r["ok"]:
        return {"ok": False, "error": r["error"], "total_raw": 0, "clean_hits": [], "blind_excluded": 0}
    js = json.loads(r["text"])
    data = js.get("data", [])
    total = (js.get("meta") or {}).get("total", 0)
    clean = []
    blind_excl = 0
    for it in data:
        attrs = it.get("attributes", {})
        titles = " ".join(t.get("title", "") for t in (attrs.get("titles") or []))
        descs = " ".join(d.get("description", "") for d in (attrs.get("descriptions") or []))
        pub = attrs.get("publisher") or ""
        if netutil.is_blind_excluded_text(f"{titles} {descs} {pub}"):
            blind_excl += 1
            continue
        clean.append({
            "doi": attrs.get("doi"),
            "title": titles,
            "publisher": pub,
            "publicationYear": attrs.get("publicationYear"),
            "types": (attrs.get("types") or {}).get("resourceTypeGeneral"),
        })
    return {"ok": True, "error": None, "total_raw": total, "clean_hits": clean, "blind_excluded": blind_excl}


def query_zooniverse_talk(q: str, purpose: str, section: str = "project-2603"):
    """Query public Zooniverse Talk API (project-2603 = Exoplanet Explorers) strictly scoped to C5/C18."""
    r = netutil.fetch(
        "https://talk.zooniverse.org/searches",
        params={"section": section, "query": q, "types[]": "comments", "page_size": "10"},
        headers={"Accept": "application/vnd.api+json; version=1"},
        purpose=purpose,
    )
    if not r["ok"]:
        return {"ok": False, "status": r["status"], "error": r["error"], "clean_hits": [], "blind_excluded": 0}
    js = json.loads(r["text"])
    items = js.get("searches", [])
    clean = []
    blind_excl = 0
    for it in items:
        body = (it.get("content") or it.get("body") or "")
        title = (it.get("title") or "")
        if netutil.is_blind_excluded_text(f"{title} {body}"):
            blind_excl += 1
            continue
        clean.append({
            "id": it.get("id"),
            "searchable_type": it.get("searchable_type"),
            "board_id": it.get("board_id"),
            "discussion_id": it.get("discussion_id"),
            "title": title[:160],
            "snippet": body[:200],
        })
    return {"ok": True, "status": r["status"], "error": None, "total_raw": len(items), "clean_hits": clean, "blind_excluded": blind_excl}


def main():
    targets = json.loads((netutil.ROOT / "targets_static.json").read_text())
    out = {"targets": {}, "general_c5_c18_zenodo": {}, "positive_controls": {}}

    for label, t in targets.items():
        epic = str(t["epic"])
        tid = str(t["tid"])
        gaia = str(t["Gaia"])
        tm = str(t["tm_name"])
        tm_short = tm.replace("2MASS ", "")

        res = {"zenodo": {}, "crossref": {}, "datacite": {}, "zooniverse_c5_c18": {}}

        # Zenodo exact ID searches
        for tag, q in [
            ("epic", f'"{epic}"'),
            ("gaia", f'"{gaia}"'),
            ("twomass", f'"{tm_short}"'),
            ("tic", f'"TIC {tid}"'),
        ]:
            res["zenodo"][tag] = query_zenodo(q, f"zenodo:{label}:{tag}")

        # Crossref exact ID searches (filter strictly for C16/TESS)
        for tag, q in [
            ("epic", f'"EPIC {epic}"'),
            ("epic_bare", f'"{epic}"'),
            ("gaia", f'"{gaia}"'),
            ("twomass", f'"{tm_short}"'),
            ("tic", f'"TIC {tid}"'),
        ]:
            res["crossref"][tag] = query_crossref(q, f"crossref:{label}:{tag}")

        # DataCite exact ID searches
        for tag, q in [
            ("epic", f'"{epic}"'),
            ("gaia", f'"{gaia}"'),
            ("twomass", f'"{tm_short}"'),
        ]:
            res["datacite"][tag] = query_datacite(q, f"datacite:{label}:{tag}")

        # Zooniverse Talk (Exoplanet Explorers project-2603) STRICTLY scoped to C5 or C18 (never bare EPIC!)
        for camp_tok in ("C5", "Campaign 5", "C18", "Campaign 18"):
            res["zooniverse_c5_c18"][camp_tok] = query_zooniverse_talk(
                f'"{epic}" "{camp_tok}"',
                f"zooniverse:{label}:{camp_tok}",
            )

        out["targets"][label] = res

    # General unindexed Zenodo K2 C5 / C18 planet/candidate datasets (strictly excluding C16/TESS!)
    for tag, q in [
        ("k2_c5_planets", '"K2" "Campaign 5" exoplanet'),
        ("k2_c18_planets", '"K2" "Campaign 18" exoplanet'),
        ("exoplanet_explorers_k2", '"Exoplanet Explorers" K2'),
    ]:
        out["general_c5_c18_zenodo"][tag] = query_zenodo(q, f"zenodo_gen:{tag}", size=10)

    # Positive controls (zero C16 overlap: K2-18 = EPIC 201912552 C1; K2-25 = EPIC 210490365 C4; K2-138 = EPIC 245950175 C12)
    out["positive_controls"] = {
        "zenodo_K2_18_201912552": query_zenodo('"201912552"', "pc:zenodo_K2-18", size=5),
        "crossref_K2_25_210490365": query_crossref('"210490365"', "pc:crossref_K2-25", rows=5),
        "datacite_K2_25_210490365": query_datacite('"210490365"', "pc:datacite_K2-25", page_size=5),
        "zooniverse_K2_138_245950175": query_zooniverse_talk('"245950175"', "pc:zooniverse_K2-138"),
    }

    (netutil.ROOT / "raw" / "06_zenodo_crossref_citsci.json").write_text(json.dumps(out, indent=2) + "\n")

    for label in ("A", "B"):
        print(f"\n=== STEP 6 SUMMARY: TARGET {label} ===")
        for svc, d in out["targets"][label].items():
            summary = {k: (v.get("ok"), len(v.get("clean_hits", [])), v.get("blind_excluded", 0), v.get("error")) for k, v in d.items()}
            print(f"  {svc}: {summary}")
            for k, v in d.items():
                for h in v.get("clean_hits", []):
                    print(f"    [{svc}/{k}] {h}")
    print("\nGeneral C5/C18 Zenodo:")
    for k, v in out["general_c5_c18_zenodo"].items():
        print(f"  {k}: total_raw={v.get('total_raw')} clean={len(v.get('clean_hits',[]))} blind_excl={v.get('blind_excluded')}")
        for h in v.get("clean_hits", [])[:5]:
            print(f"    {h['doi']} | {h['publication_date']} | {h['title']}")
    print("\nPositive controls:")
    for k, v in out["positive_controls"].items():
        print(f"  {k}: ok={v.get('ok')} clean={len(v.get('clean_hits',[]))} blind_excl={v.get('blind_excluded')} err={v.get('error')}")
        if v.get("clean_hits"):
            print("    sample:", v["clean_hits"][0])


if __name__ == "__main__":
    main()
