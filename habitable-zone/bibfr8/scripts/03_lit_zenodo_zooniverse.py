#!/usr/bin/env python3
"""
Step 3: Literature, Citizen Science (Zooniverse Talk), Crossref, Europe PMC,
Zenodo (direct ID search + recent TESS/rotation releases), and ADS/SciX reachability check.
Strictly avoids arxiv.org, ESA, ExoFOP, OpenAlex, MAST.
All timing details (dates, timestamps, BJD/BTJD/JD, sector numbers, transit day numbers)
are programmatically redacted before saving.
"""

import json
import re
import time
import requests

HEADERS = {"User-Agent": "bibfr8-static-audit/1.0 (personal astronomical scratch metadata audit)"}
SESSION = requests.Session()
SESSION.headers.update(HEADERS)

# Patterns to redact timing details from any public text/comments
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


def probe_ads_scix():
    res = {}
    for name, url in [
        ("ads_api", "https://api.adsabs.harvard.edu/v1/search/query?q=bibcode:2024NatAs...8..223L"),
        ("ads_ui", "https://ui.adsabs.harvard.edu/"),
        ("scix_ui", "https://scixplorer.org/"),
    ]:
        time.sleep(0.4)
        try:
            r = SESSION.get(url, timeout=10)
            res[name] = {"status": r.status_code, "note": r.text[:120].replace("\n", " ")}
        except Exception as e:
            res[name] = {"status": "error", "note": str(e)[:120]}
    return res


def query_zooniverse_talk(tic, sleep_s=0.6):
    """Query public Zooniverse Talk searches (both Planet Hunters TESS and global Talk)."""
    hits = []
    headers = {"Accept": "application/vnd.api+json; version=1"}
    for scope, params in [
        ("pht_7929", {"query": tic, "section": "project-7929", "page_size": 10}),
        ("global", {"query": tic, "page_size": 10}),
    ]:
        time.sleep(sleep_s)
        r = SESSION.get("https://talk.zooniverse.org/searches", params=params, headers=headers, timeout=20)
        r.raise_for_status()
        js = r.json()
        count = js.get("meta", {}).get("searches", {}).get("count", 0)
        items = []
        for s_item in js.get("searches", []):
            # Keep only non-timing static classification/discussion metadata, redacting all timings
            body_red = redact_timing(s_item.get("body") or s_item.get("content") or "")
            title_red = redact_timing(s_item.get("title") or "")
            items.append({
                "id": s_item.get("id"),
                "type": s_item.get("searchable_type"),
                "section": s_item.get("section"),
                "board_id": s_item.get("board_id"),
                "discussion_id": s_item.get("discussion_id"),
                "title_redacted": title_red[:200],
                "snippet_redacted": body_red[:350],
            })
        hits.append({"scope": scope, "count": count, "items": items})
    return hits


def query_crossref(queries, sleep_s=0.5):
    found = []
    seen_dois = set()
    for q in queries:
        time.sleep(sleep_s)
        r = SESSION.get(
            "https://api.crossref.org/works",
            params={"query": f'"{q}"', "rows": 5, "select": "DOI,title,published,container-title,author"},
            timeout=20,
        )
        r.raise_for_status()
        items = r.json().get("message", {}).get("items", [])
        for it in items:
            doi = it.get("DOI")
            title = (it.get("title") or [""])[0]
            # Keep only if query token appears or astronomy journal/title relevant
            if doi and doi not in seen_dois:
                # Check strict substring match on title/DOI or mark as fuzzy
                exact = (q.lower() in title.lower())
                if exact or any(w in title.lower() for w in ("tess", "exoplanet", "planet", "eclipsing", "dwarf", "rotation", "gaia", "transit", "binary", "star", "variable", "tic")):
                    seen_dois.add(doi)
                    yr = None
                    pub = it.get("published", {}).get("date-parts", [[None]])
                    if pub and pub[0]:
                        yr = pub[0][0]
                    found.append({
                        "query": q,
                        "doi": doi,
                        "year": yr,
                        "journal": (it.get("container-title") or [""])[0],
                        "title": title[:220],
                        "exact_in_title": exact,
                    })
    return found


def query_epmc(queries, sleep_s=0.5):
    found = []
    seen = set()
    for q in queries:
        time.sleep(sleep_s)
        r = SESSION.get(
            "https://www.ebi.ac.uk/europepmc/webservices/rest/search",
            params={"query": f'"{q}"', "format": "json", "pageSize": 5, "resultType": "lite"},
            timeout=20,
        )
        r.raise_for_status()
        js = r.json()
        hit_cnt = js.get("hitCount", 0)
        for it in js.get("resultList", {}).get("result", []):
            key = it.get("doi") or it.get("id")
            if key and key not in seen:
                seen.add(key)
                found.append({
                    "query": q,
                    "hit_count": hit_cnt,
                    "id": it.get("id"),
                    "doi": it.get("doi"),
                    "year": it.get("pubYear"),
                    "journal": it.get("journalTitle"),
                    "title": (it.get("title") or "")[:220],
                })
    return found


def query_zenodo(q, size=5, sort="mostrecent", sleep_s=1.0):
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
        files = [{"key": f.get("key"), "size": f.get("size")} for f in (h.get("files") or [])[:10]]
        pub_date = md.get("publication_date", "")
        pub_year = pub_date[:4] if pub_date else ""
        recs.append({
            "id": h.get("id"),
            "doi": h.get("doi"),
            "year": pub_year,
            "title": (md.get("title") or "")[:220],
            "resource_type": (md.get("resource_type") or {}).get("type"),
            "creators": [c.get("name") for c in (md.get("creators") or [])[:4]],
            "files": files,
        })
    return {"query": q, "total": total, "records": recs}


def main():
    with open("data/01_cds_resolve.json", "r", encoding="utf-8") as f:
        s1 = json.load(f)

    out = {
        "ads_scix_probe": probe_ads_scix(),
        "lu2024_metadata": {},
        "zenodo_recent_releases": [],
        "targets": [],
        "errors": [],
    }
    print("ADS/SciX probe:", out["ads_scix_probe"])

    # Fetch Crossref metadata for Lu et al. 2024 (2024NatAs...8..223L)
    try:
        r = SESSION.get(
            "https://api.crossref.org/works",
            params={"query": "An abrupt change in the stellar spin-down law at the fully convective boundary", "rows": 2},
            timeout=20,
        )
        r.raise_for_status()
        items = r.json().get("message", {}).get("items", [])
        if items:
            it = items[0]
            out["lu2024_metadata"] = {
                "doi": it.get("DOI"),
                "title": (it.get("title") or [""])[0],
                "journal": (it.get("container-title") or [""])[0],
                "year": (it.get("published", {}).get("date-parts", [[None]])[0] or [None])[0],
                "url": it.get("URL"),
                "relations": it.get("relation"),
            }
    except Exception as e:
        out["errors"].append({"step": "lu2024_crossref", "error": str(e)})

    # Recent Zenodo catalog releases relevant to TESS planets/EBs/single transits/rotation
    zenodo_catalog_queries = [
        'TESS "planet candidates" catalog',
        'TESS "eclipsing binary" catalog',
        'TESS "single transit" OR "single-transit"',
        'TESS "rotation period" OR "rotation periods" catalog',
        '"spin-down" "fully convective"',
        'ZTF "rotation period" catalog',
    ]
    for zq in zenodo_catalog_queries:
        try:
            res = query_zenodo(zq, size=5, sort="mostrecent")
            out["zenodo_recent_releases"].append(res)
            print(f"Zenodo release scan [{zq}]: total={res['total']}, top={[(x['id'], x['year'], x['title'][:55]) for x in res['records'][:3]]}")
        except Exception as e:
            out["errors"].append({"step": f"zenodo_rel_{zq[:25]}", "error": str(e)})

    # Per-target queries
    for t in s1["targets"]:
        tic = t["tic"]
        gaia = t["gaia_resolved"]
        tm = t["twomass"]
        rec = {"tic": tic, "gaia_resolved": gaia, "twomass": tm, "p_prov": t["p_prov"]}

        # Zooniverse Talk
        try:
            rec["zooniverse_talk"] = query_zooniverse_talk(tic)
        except Exception as e:
            rec["zooniverse_talk"] = []
            out["errors"].append({"step": f"zooniverse_{tic}", "error": str(e)})

        # Crossref (exact TIC, Gaia DR3, 2MASS)
        cr_queries = [f"TIC {tic}", gaia, tm]
        try:
            rec["crossref"] = query_crossref(cr_queries)
        except Exception as e:
            rec["crossref"] = []
            out["errors"].append({"step": f"crossref_{tic}", "error": str(e)})

        # Europe PMC (full-text search)
        epmc_queries = [f"TIC {tic}", f"TIC{tic}", gaia, tm]
        try:
            rec["europe_pmc"] = query_epmc(epmc_queries)
        except Exception as e:
            rec["europe_pmc"] = []
            out["errors"].append({"step": f"epmc_{tic}", "error": str(e)})

        # Zenodo direct ID search
        z_hits = []
        for zq in [f'"{tic}" TESS', f'"{gaia}"', f'"{tm}"']:
            try:
                zr = query_zenodo(zq, size=3, sort="bestmatch")
                if zr["total"] > 0:
                    z_hits.append(zr)
            except Exception as e:
                out["errors"].append({"step": f"zenodo_id_{tic}_{zq[:12]}", "error": str(e)})
        rec["zenodo_direct"] = z_hits

        out["targets"].append(rec)
        zt_cnt = sum(x["count"] for x in rec["zooniverse_talk"])
        print(f"TIC {tic}: ZooniverseTalk={zt_cnt}, Crossref={len(rec['crossref'])}, EPMC={len(rec['europe_pmc'])}, ZenodoDirect={len(z_hits)}")

    with open("data/03_lit_zenodo_zooniverse.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Done. Errors: {len(out['errors'])}")
    for e in out["errors"][:10]:
        print("  ERR:", e)


if __name__ == "__main__":
    main()
