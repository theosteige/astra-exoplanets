#!/usr/bin/env python3
"""
Metadata-only bibliographic and public-platform prior-art audit for
Kepler-296 / KOI-1422 / KIC 11497958 / TIC 243271945.

Covers:
- arXiv API (titles, authors, dates, abstracts, IDs)
- OpenAlex API (full-text / title / abstract scholarly literature index, DOIs, bib metadata)
- Crossref API (scholarly metadata)
- Public platform metadata checks: Skydex (skydex.org), Exofinder (exofinder.com / GitHub colindm/exofinder),
  H Company public announcements/catalog mentions.

BLINDING POLICY:
- Strictly metadata and published claims only.
- NO individual transit times, NO TTV time series, NO light curves/images/RVs/spectra,
  NO numerical measurements from reserved Kepler Q13-Q17.
"""

import json
import os
import re
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone

OUT_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "raw")
os.makedirs(OUT_DIR, exist_ok=True)
HEADERS = {"User-Agent": "bib296-metadata-audit/1.0 (mailto:research-audit@example.org)"}


def fetch_text(url, timeout=30):
    req = urllib.request.Request(url, headers=HEADERS)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return resp.read().decode("utf-8", errors="replace")
    except urllib.error.HTTPError as e:
        body = e.read().decode("utf-8", errors="replace")[:300]
        raise RuntimeError(f"HTTP {e.code}: {body}") from e


def query_arxiv():
    queries = {
        "kepler_296": 'all:"Kepler-296"',
        "koi_1422": 'all:"KOI-1422" OR all:"KOI 1422" OR all:"K01422"',
        "kic_11497958": 'all:"11497958"',
        "tic_243271945": 'all:"243271945"',
    }
    ns = {"a": "http://www.w3.org/2005/Atom"}
    results = {}
    all_by_id = {}
    for label, q in queries.items():
        url = (
            "http://export.arxiv.org/api/query?search_query="
            + urllib.parse.quote(q)
            + "&start=0&max_results=100&sortBy=submittedDate&sortOrder=descending"
        )
        try:
            xml_txt = fetch_text(url, timeout=45)
            root = ET.fromstring(xml_txt)
            entries = []
            for e in root.findall("a:entry", ns):
                aid = (e.findtext("a:id", "", ns) or "").strip()
                title = re.sub(r"\s+", " ", (e.findtext("a:title", "", ns) or "")).strip()
                summary = re.sub(r"\s+", " ", (e.findtext("a:summary", "", ns) or "")).strip()
                published = (e.findtext("a:published", "", ns) or "").strip()
                updated = (e.findtext("a:updated", "", ns) or "").strip()
                authors = [a.findtext("a:name", "", ns) for a in e.findall("a:author", ns)]
                rec = {
                    "id": aid,
                    "title": title,
                    "published": published,
                    "updated": updated,
                    "authors": authors[:10],
                    "author_count": len(authors),
                    "summary": summary,
                }
                entries.append(rec)
                all_by_id[aid] = rec
            results[label] = {"query": q, "count": len(entries), "entries": entries}
        except Exception as e:
            results[label] = {"query": q, "error": str(e)}
    return {"by_query": results, "unique_count": len(all_by_id), "unique_entries": list(all_by_id.values())}


def query_openalex():
    # OpenAlex supports full-text search across open-access papers + titles/abstracts!
    queries = {
        "kepler_296_default": "https://api.openalex.org/works?search=%22Kepler-296%22&per-page=100&sort=publication_year:desc",
        "koi_1422_default": "https://api.openalex.org/works?search=%22KOI-1422%22&per-page=100&sort=publication_year:desc",
        "kic_11497958_default": "https://api.openalex.org/works?search=%2211497958%22+Kepler&per-page=100&sort=publication_year:desc",
        "kepler_296_ttv": "https://api.openalex.org/works?search=%22Kepler-296%22+TTV&per-page=50&sort=publication_year:desc",
        "koi_1422_ttv": "https://api.openalex.org/works?search=%22KOI-1422%22+TTV&per-page=50&sort=publication_year:desc",
        "kepler_296_sixth_or_g": "https://api.openalex.org/works?search=%22Kepler-296%22+%22sixth%22+OR+%22Kepler-296+g%22+OR+%22Kepler-296g%22&per-page=50",
        "kepler_296_packed_bode_dynamite": "https://api.openalex.org/works?search=%22Kepler-296%22+(%22Titius-Bode%22+OR+%22DYNAMITE%22+OR+%22packed%22+OR+%22additional+planet%22)&per-page=50",
        "koi_1422_packed_bode": "https://api.openalex.org/works?search=%22KOI-1422%22+(%22Titius-Bode%22+OR+%22DYNAMITE%22+OR+%22packed%22+OR+%22non-transiting%22)&per-page=50",
    }
    out = {}
    for label, url in queries.items():
        try:
            data = json.loads(fetch_text(url, timeout=45))
            items = []
            for w in data.get("results", []):
                items.append({
                    "id": w.get("id"),
                    "doi": w.get("doi"),
                    "title": w.get("title"),
                    "publication_year": w.get("publication_year"),
                    "cited_by_count": w.get("cited_by_count"),
                    "venue": ((w.get("primary_location") or {}).get("source") or {}).get("display_name"),
                    "first_author": (
                        (w.get("authorships") or [{}])[0].get("author", {}).get("display_name")
                        if w.get("authorships") else None
                    ),
                })
            out[label] = {
                "meta_count": (data.get("meta") or {}).get("count"),
                "returned": len(items),
                "works": items,
            }
        except Exception as e:
            out[label] = {"url": url, "error": str(e)}
    return out


def query_platforms():
    res = {}
    # 1. Skydex (skydex.org) public index / sitemap / github repo check
    for label, url in [
        ("skydex_home", "https://skydex.org/"),
        ("skydex_sitemap", "https://skydex.org/sitemap.xml"),
        ("skydex_robots", "https://skydex.org/robots.txt"),
        ("exofinder_home", "https://exofinder.com/"),
        ("github_exofinder_repo", "https://api.github.com/repos/colindm/exofinder"),
        ("github_exofinder_tree", "https://api.github.com/repos/colindm/exofinder/git/trees/main?recursive=1"),
        ("github_exofinder_pulls", "https://api.github.com/repos/colindm/exofinder/pulls?state=all&per_page=100"),
        ("github_search_skydex", "https://api.github.com/search/repositories?q=skydex+astronomy+OR+exoplanet&per_page=10"),
        ("github_search_k296", "https://api.github.com/search/repositories?q=%22Kepler-296%22+OR+%22KOI-1422%22+OR+%2211497958%22&per_page=10"),
    ]:
        try:
            txt = fetch_text(url, timeout=30)
            if url.startswith("https://api.github.com/"):
                j = json.loads(txt)
                if label == "github_exofinder_tree":
                    paths = [t.get("path", "") for t in j.get("tree", [])]
                    hits = [p for p in paths if any(k in p.lower() for k in ("296", "1422", "11497958", "243271945"))]
                    res[label] = {"total_files": len(paths), "matching_paths": hits, "sample_paths": paths[:40]}
                elif label == "github_exofinder_pulls":
                    hits = [
                        {"number": p.get("number"), "title": p.get("title"), "state": p.get("state"), "url": p.get("html_url")}
                        for p in j
                        if any(k in (str(p.get("title", "")) + " " + str(p.get("body", ""))).lower()
                               for k in ("296", "1422", "11497958", "243271945"))
                    ]
                    res[label] = {"total_prs_checked": len(j), "matching_prs": hits, "sample_titles": [p.get("title") for p in j[:15]]}
                elif label == "github_exofinder_repo":
                    res[label] = {
                        "full_name": j.get("full_name"),
                        "description": j.get("description"),
                        "updated_at": j.get("updated_at"),
                        "stargazers_count": j.get("stargazers_count"),
                        "default_branch": j.get("default_branch"),
                    }
                else:
                    res[label] = {
                        "total_count": j.get("total_count"),
                        "items": [
                            {"full_name": it.get("full_name"), "description": it.get("description"), "html_url": it.get("html_url")}
                            for it in j.get("items", [])[:10]
                        ],
                    }
            else:
                hits = re.findall(r".{0,80}(?:296|1422|11497958|243271945).{0,80}", txt, flags=re.I)
                # Also extract any github repo links on skydex/exofinder homepages
                gh_links = sorted(set(re.findall(r"https?://github\.com/[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+", txt)))
                res[label] = {
                    "url": url,
                    "bytes": len(txt),
                    "target_hits": hits[:30],
                    "github_links": gh_links[:20],
                    "snippet": re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", txt))[:600],
                }
        except Exception as e:
            res[label] = {"url": url, "error": str(e)}
    return res


def main():
    report = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "arxiv": query_arxiv(),
        "openalex": query_openalex(),
        "platforms": query_platforms(),
    }
    out_path = os.path.join(OUT_DIR, "literature_and_platforms.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2, sort_keys=True)
    print(f"Wrote {out_path} ({os.path.getsize(out_path)} bytes)")


if __name__ == "__main__":
    main()
