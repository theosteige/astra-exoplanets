#!/usr/bin/env python3
"""
Step 4: Query Crossref bibliographic metadata (api.crossref.org) and
Zooniverse Talk public text search API (talk-api.zooniverse.org)
for static literature & community discussion mentions of the 3 targets.

Policy guards:
- Only api.crossref.org and talk-api.zooniverse.org
- Never follow/fetch ExoFOP, NEA, MAST, ESA, OpenAlex, ADS/SciX, arxiv.org, or image URLs
- Pace <= 1 req/s (1.3s between requests)
- Portable relative paths only
"""
import json
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request

RAW_DIR = os.path.join("bibrem3", "raw")
os.makedirs(RAW_DIR, exist_ok=True)

HEADERS_CR = {"User-Agent": "static-audit-bibrem3/1.0 (static bibliographic metadata)"}
HEADERS_ZOO = {
    "User-Agent": "static-audit-bibrem3/1.0 (static metadata)",
    "Accept": "application/vnd.api+json; version=1",
    "Content-Type": "application/json",
}

QUERIES = {
    "KIC_9114614": {
        "crossref": [
            '"KIC 9114614"',
            '"9114614" Kepler',
            '"KOI-5616"',
            '"KOI 5616"',
            '"TIC 268931174"',
        ],
        "zooniverse": [
            "9114614",
            "KOI-5616",
            "5616",
        ],
        "match_tokens": ["9114614", "5616", "268931174"],
    },
    "KIC_8282651": {
        "crossref": [
            '"KIC 8282651"',
            '"8282651" Kepler',
            '"KOI-2193"',
            '"KOI 2193"',
            '"Kepler-1136"',
            '"TIC 164671623"',
        ],
        "zooniverse": [
            "8282651",
            "KOI-2193",
            "Kepler-1136",
        ],
        "match_tokens": ["8282651", "2193", "1136", "164671623"],
    },
    "KIC_6036286": {
        "crossref": [
            '"KIC 6036286"',
            '"6036286" Kepler',
            '"KOI-5228"',
            '"KOI 5228"',
            '"TIC 394173057"',
        ],
        "zooniverse": [
            "6036286",
            "KOI-5228",
            "5228",
        ],
        "match_tokens": ["6036286", "5228", "394173057"],
    },
}

total_bytes = 0
last_req = 0.0


def fetch_json(url: str, headers: dict):
    global total_bytes, last_req
    now = time.time()
    wait = 1.3 - (now - last_req)
    if wait > 0:
        time.sleep(wait)
    req = urllib.request.Request(url, headers=headers)
    last_req = time.time()
    with urllib.request.urlopen(req, timeout=45) as resp:
        raw = resp.read()
        total_bytes += len(raw)
        return json.loads(raw.decode("utf-8", errors="replace")), len(raw)


def strip_html(s: str) -> str:
    if not s:
        return ""
    return re.sub(r"<[^>]+>", " ", s).strip()


def query_crossref():
    out = {
        "endpoint": "https://api.crossref.org/works",
        "policy": "Crossref bibliographic metadata only (DOI, title, year, journal, abstract, authors)",
        "targets": {},
    }
    for label, cfg in QUERIES.items():
        seen_dois = {}
        query_logs = []
        for q in cfg["crossref"]:
            params = {
                "query.bibliographic": q,
                "rows": "10",
                "select": "DOI,title,author,published,container-title,abstract,type,volume,page",
            }
            url = "https://api.crossref.org/works?" + urllib.parse.urlencode(params)
            try:
                data, nb = fetch_json(url, HEADERS_CR)
                items = data.get("message", {}).get("items", [])
                total_results = data.get("message", {}).get("total-results", 0)
                kept = 0
                for it in items:
                    doi = it.get("DOI", "")
                    title = " ".join(it.get("title", []))
                    abstract = strip_html(it.get("abstract", ""))
                    blob = f"{title} {abstract}".lower()
                    # Record exact token hits vs top hits
                    matched = [tok for tok in cfg["match_tokens"] if tok.lower() in blob]
                    if matched:
                        kept += 1
                        if doi not in seen_dois:
                            pub = it.get("published", {}).get("date-parts", [[None]])[0]
                            year = pub[0] if pub else None
                            authors = [
                                f"{a.get('family', '')}" for a in (it.get("author") or [])[:5]
                            ]
                            seen_dois[doi] = {
                                "doi": doi,
                                "year": year,
                                "title": title,
                                "journal": (it.get("container-title") or [""])[0],
                                "authors_first5": authors,
                                "matched_tokens": matched,
                                "matched_queries": [q],
                                "abstract_excerpt": abstract[:600] if abstract else "",
                            }
                        else:
                            if q not in seen_dois[doi]["matched_queries"]:
                                seen_dois[doi]["matched_queries"].append(q)
                query_logs.append({"query": q, "total_results": total_results, "returned": len(items), "token_matched": kept, "bytes": nb})
            except Exception as e:
                query_logs.append({"query": q, "error": str(e)})
        out["targets"][label] = {
            "query_logs": query_logs,
            "matched_works": sorted(seen_dois.values(), key=lambda x: (x["year"] or 0), reverse=True),
        }
        print(f"Crossref {label}: {len(seen_dois)} token-matched works")
        for w in out["targets"][label]["matched_works"][:10]:
            print(f"  [{w['year']}] {w['doi']} | {w['title'][:100]} (tokens={w['matched_tokens']})")
    return out


def query_zooniverse():
    out = {
        "endpoint": "https://talk-api.zooniverse.org/searches",
        "policy": "Zooniverse Talk text metadata search only (no images, no TESS/Kepler time series, no external links fetched)",
        "targets": {},
    }
    for label, cfg in QUERIES.items():
        hits = []
        query_logs = []
        for q in cfg["zooniverse"]:
            params = {"query": q, "page_size": "20"}
            url = "https://talk-api.zooniverse.org/searches?" + urllib.parse.urlencode(params)
            try:
                data, nb = fetch_json(url, HEADERS_ZOO)
                items = data.get("searches", [])
                kept = 0
                for it in items:
                    body = it.get("body", "") or ""
                    title = it.get("title", "") or ""
                    section = it.get("section", "") or ""
                    blob = f"{title} {body}"
                    # Ensure exact query token presence (avoid unrelated partial hits for 4-digit numbers like 5616)
                    if q.isdigit() and len(q) <= 5:
                        # Require astronomical context (KIC/KOI/Kepler/planet/transit/EB)
                        if not re.search(r"(kic|koi|kepler|planet|transit|eclipse|eb|tic)", blob, re.I):
                            continue
                    if re.search(rf"\b{re.escape(q)}\b", blob, re.I):
                        kept += 1
                        hits.append({
                            "query": q,
                            "id": it.get("id"),
                            "type": it.get("type"),
                            "section": section,
                            "board_id": it.get("board_id"),
                            "discussion_id": it.get("discussion_id"),
                            "created_at": it.get("created_at"),
                            "title": title[:200],
                            # Truncate & strip any URLs to forbidden domains just in case
                            "body_excerpt": re.sub(r"https?://\S+", "[url-omitted]", body)[:500],
                        })
                query_logs.append({"query": q, "returned": len(items), "kept": kept, "bytes": nb})
            except Exception as e:
                query_logs.append({"query": q, "error": str(e)})
        # Deduplicate by (type, id)
        dedup = {}
        for h in hits:
            dedup[(h["type"], h["id"])] = h
        out["targets"][label] = {
            "query_logs": query_logs,
            "hits": list(dedup.values()),
        }
        print(f"Zooniverse Talk {label}: {len(dedup)} contextual hits")
        for h in list(dedup.values())[:8]:
            print(f"  [{h['section']}] {h['title']} | {h['body_excerpt'][:120]}")
    return out


def main():
    cr = query_crossref()
    zoo = query_zooniverse()
    receipt = {
        "crossref": cr,
        "zooniverse": zoo,
        "total_bytes": total_bytes,
    }
    out_path = os.path.join(RAW_DIR, "crossref_zooniverse_receipt.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(receipt, f, indent=2)
    print(f"Wrote {out_path} ({total_bytes} bytes total)")


if __name__ == "__main__":
    main()
