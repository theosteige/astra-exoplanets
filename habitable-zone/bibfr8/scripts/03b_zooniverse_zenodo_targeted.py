#!/usr/bin/env python3
"""
Step 3b: Targeted Zooniverse Talk (all TESS citizen science projects) and exact-ID Zenodo audit.
Strictly avoids arxiv.org, ESA, ExoFOP, OpenAlex, MAST.
All timing details (dates, timestamps, BJD/BTJD/JD, sector numbers, transit day numbers) are redacted.
"""

import json
import re
import time
import requests

HEADERS = {"User-Agent": "bibfr8-static-audit/1.0 (personal astronomical scratch metadata audit)"}
SESSION = requests.Session()
SESSION.headers.update(HEADERS)

TIMING_PATTERNS = [
    (re.compile(r"\b(?:BTJD|BJD|HJD|MJD|JD)\s*[:=]?\s*\d{3,7}(?:\.\d+)?\b", re.I), "[REDACTED_JD]"),
    (re.compile(r"\b24[56]\d{4}(?:\.\d+)?\b"), "[REDACTED_JD]"),
    (re.compile(r"\b[123]\d{3}\.\d{2,}\b"), "[REDACTED_TIME]"),
    (re.compile(r"\b(?:sector|sectors|sec\.?)\s*#?\s*\d+(?:\s*[-,&/and\s]+\d+)*\b", re.I), "[REDACTED_SECTOR]"),
    (re.compile(r"\b(?:day|days|d)\s*~?\s*\d{1,3}(?:\.\d+)?\b", re.I), "[REDACTED_DAY]"),
    (re.compile(r"\b(?:at|around|near)\s+~?\d{1,2}\.\d+\b", re.I), "[REDACTED_TIME]"),
    (re.compile(r"\b20[12]\d[-/]\d{2}[-/]\d{2}(?:[T\s]\d{2}:\d{2}(?::\d{2})?Z?)?\b"), "[REDACTED_DATE]"),
    (re.compile(r"\b(?:Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)[a-z]*\.?\s+\d{1,2},?\s+20[12]\d\b", re.I), "[REDACTED_DATE]"),
]


def redact_timing(text):
    if not text:
        return ""
    s = str(text)
    for pat, repl in TIMING_PATTERNS:
        s = pat.sub(repl, s)
    return s


def discover_tess_zooniverse_projects():
    """Find public Zooniverse project IDs for TESS citizen science projects."""
    projs = {"7929": "Planet Hunters TESS"}
    try:
        time.sleep(0.4)
        r = SESSION.get(
            "https://www.zooniverse.org/api/projects",
            params={"search": "TESS", "page_size": 15},
            headers={"Accept": "application/vnd.api+json; version=1"},
            timeout=15,
        )
        if r.status_code == 200:
            for p in r.json().get("projects", []):
                pid = str(p.get("id"))
                name = p.get("display_name") or p.get("slug") or pid
                if any(k in name.lower() for k in ("tess", "planet", "eclipsing", "binary", "transit")):
                    projs[pid] = name
    except Exception:
        pass
    try:
        time.sleep(0.4)
        r = SESSION.get(
            "https://www.zooniverse.org/api/projects",
            params={"search": "Eclipsing Binary Patrol", "page_size": 5},
            headers={"Accept": "application/vnd.api+json; version=1"},
            timeout=15,
        )
        if r.status_code == 200:
            for p in r.json().get("projects", []):
                pid = str(p.get("id"))
                projs[pid] = p.get("display_name") or p.get("slug") or pid
    except Exception:
        pass
    return projs


def search_zooniverse_project(pid, query, sleep_s=0.35):
    time.sleep(sleep_s)
    r = SESSION.get(
        "https://talk.zooniverse.org/searches",
        params={"query": query, "section": f"project-{pid}", "page_size": 10},
        headers={"Accept": "application/vnd.api+json; version=1"},
        timeout=20,
    )
    r.raise_for_status()
    js = r.json()
    count = js.get("meta", {}).get("searches", {}).get("count", 0)
    items = []
    for it in js.get("searches", []):
        items.append({
            "id": it.get("id"),
            "type": it.get("searchable_type"),
            "section": it.get("section"),
            "discussion_id": it.get("discussion_id"),
            "title_redacted": redact_timing(it.get("title") or "")[:200],
            "snippet_redacted": redact_timing(it.get("body") or it.get("content") or "")[:350],
        })
    return count, items


def search_zenodo_exact(q, size=5, sort="mostrecent", sleep_s=0.9):
    time.sleep(sleep_s)
    r = SESSION.get(
        "https://zenodo.org/api/records",
        params={"q": q, "size": size, "sort": sort},
        timeout=30,
    )
    r.raise_for_status()
    js = r.json()
    total = js.get("hits", {}).get("total", 0)
    recs = []
    for h in js.get("hits", {}).get("hits", []):
        md = h.get("metadata", {})
        pub_date = md.get("publication_date", "")
        files = [{"key": f.get("key"), "size": f.get("size")} for f in (h.get("files") or [])[:8]]
        recs.append({
            "id": h.get("id"),
            "doi": h.get("doi"),
            "year": pub_date[:4] if pub_date else "",
            "title": (md.get("title") or "")[:220],
            "creators": [c.get("name") for c in (md.get("creators") or [])[:4]],
            "description_redacted": redact_timing(re.sub(r"<[^>]+>", " ", md.get("description") or ""))[:300],
            "files": files,
        })
    return {"query": q, "total": total, "records": recs}


def main():
    with open("data/01_cds_resolve.json", "r", encoding="utf-8") as f:
        s1 = json.load(f)

    projs = discover_tess_zooniverse_projects()
    print("Zooniverse TESS projects discovered:", projs)

    out = {"zooniverse_projects": projs, "zenodo_recent_and_queries": [], "targets": [], "errors": []}

    # Targeted AND queries on Zenodo for recent 2024-2026 TESS catalogs & Lu+2024
    for zq in [
        'TESS AND "planet candidate" AND catalog',
        'TESS AND "eclipsing binary" AND catalog',
        'TESS AND ("single transit" OR "single-transit")',
        'TESS AND "rotation period"',
        'Lu AND "fully convective" AND "spin-down"',
    ]:
        try:
            zr = search_zenodo_exact(zq, size=5, sort="mostrecent")
            out["zenodo_recent_and_queries"].append(zr)
            print(f"Zenodo AND [{zq}]: total={zr['total']}, top={[(x['id'], x['year'], x['title'][:55]) for x in zr['records'][:3]]}")
        except Exception as e:
            out["errors"].append({"step": f"zenodo_and_{zq[:25]}", "error": str(e)})

    for t in s1["targets"]:
        tic = t["tic"]
        gaia = t["gaia_resolved"]
        tm = t["twomass"]
        rec = {"tic": tic, "gaia_resolved": gaia, "twomass": tm, "p_prov": t["p_prov"], "zooniverse": {}, "zenodo_exact": []}

        # Zooniverse Talk across discovered TESS projects
        for pid, pname in projs.items():
            try:
                cnt, items = search_zooniverse_project(pid, tic)
                if cnt > 0:
                    rec["zooniverse"][f"{pid}:{pname}"] = {"count": cnt, "items": items}
                else:
                    rec["zooniverse"][f"{pid}:{pname}"] = {"count": 0}
            except Exception as e:
                out["errors"].append({"step": f"zoo_{pid}_{tic}", "error": str(e)})

        # Exact Zenodo ID searches (WITHOUT OR-polluting TESS!)
        for zq in [f'"{tic}"', f'"TIC {tic}"', f'"{gaia}"', f'"{tm}"']:
            try:
                zr = search_zenodo_exact(zq, size=5, sort="bestmatch")
                if zr["total"] > 0:
                    rec["zenodo_exact"].append(zr)
            except Exception as e:
                out["errors"].append({"step": f"zenodo_exact_{tic}_{zq[:15]}", "error": str(e)})

        out["targets"].append(rec)
        z_hits = {k: v["count"] for k, v in rec["zooniverse"].items() if v.get("count", 0) > 0}
        zen_hits = [(x["query"], x["total"]) for x in rec["zenodo_exact"]]
        print(f"TIC {tic}: Zooniverse_hits={z_hits} | Zenodo_exact={zen_hits}")

    with open("data/03b_zooniverse_zenodo.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Done. Errors: {len(out['errors'])}")
    for e in out["errors"][:10]:
        print("  ERR:", e)


if __name__ == "__main__":
    main()
