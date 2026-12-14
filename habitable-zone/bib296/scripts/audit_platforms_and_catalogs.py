#!/usr/bin/env python3
"""
Fast metadata audit of public community/AI platforms and open exoplanet catalogs:
1. Skydex (skydex.org/sitemap.xml + github.com/macrogrants/skydex tree & PRs)
2. Exofinder (github.com/colindm/exofinder exact target check & scope)
3. H Company / H.Astronomist public announcements (metadata check)
4. Exoplanet.eu (VOParis TAP) & Open Exoplanet Catalogue (Kepler-296.xml)
5. ADS/SciX public metadata check (if unauthenticated works) + Crossref scholarly metadata.
"""

import json
import os
import re
import urllib.parse
import urllib.request
from datetime import datetime, timezone

OUT_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "raw")
os.makedirs(OUT_DIR, exist_ok=True)
HEADERS = {"User-Agent": "bib296-metadata-audit/1.0"}

TARGET_RE = re.compile(
    r"\bkepler[-\s]?296\b|\bkoi[-\s]?0*1422\b|\bk0*1422\b|\b11497958\b|\b243271945\b",
    re.I,
)


def fetch_text(url, timeout=20):
    req = urllib.request.Request(url, headers=HEADERS)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return resp.read().decode("utf-8", errors="replace")
    except urllib.error.HTTPError as e:
        body = e.read().decode("utf-8", errors="replace")[:300]
        raise RuntimeError(f"HTTP {e.code}: {body}") from e


def audit_skydex():
    res = {}
    try:
        sm = fetch_text("https://skydex.org/sitemap.xml", timeout=25)
        urls = re.findall(r"<loc>(.*?)</loc>", sm)
        hits = [u for u in urls if TARGET_RE.search(u) or "296" in u or "1422" in u]
        res["sitemap"] = {"total_urls": len(urls), "candidate_hits": hits[:50]}
    except Exception as e:
        res["sitemap_error"] = str(e)

    try:
        repo = json.loads(fetch_text("https://api.github.com/repos/macrogrants/skydex"))
        branch = repo.get("default_branch", "main")
        res["github_repo"] = {
            "full_name": repo.get("full_name"),
            "description": repo.get("description"),
            "default_branch": branch,
            "updated_at": repo.get("updated_at"),
        }
        tree = json.loads(fetch_text(f"https://api.github.com/repos/macrogrants/skydex/git/trees/{branch}?recursive=1"))
        paths = [t.get("path", "") for t in tree.get("tree", [])]
        exact_hits = [p for p in paths if TARGET_RE.search(p)]
        loose_296 = [p for p in paths if "296" in p or "1422" in p]
        res["github_tree"] = {
            "total_files": len(paths),
            "exact_target_hits": exact_hits,
            "loose_296_or_1422_paths": loose_296[:30],
        }
    except Exception as e:
        res["github_repo_error"] = str(e)

    try:
        prs = json.loads(fetch_text("https://api.github.com/repos/macrogrants/skydex/pulls?state=all&per_page=100"))
        hits = [
            {"number": p.get("number"), "title": p.get("title"), "state": p.get("state"), "url": p.get("html_url")}
            for p in prs
            if TARGET_RE.search(str(p.get("title", "")) + " " + str(p.get("body", "")))
        ]
        res["github_prs_latest100"] = {"checked": len(prs), "exact_target_hits": hits}
    except Exception as e:
        res["github_prs_error"] = str(e)

    # Also check GitHub code/issue search for macrogrants/skydex + kepler-296 / 1422 / 11497958 / 243271945
    try:
        issues = json.loads(
            fetch_text(
                "https://api.github.com/search/issues?q=repo:macrogrants/skydex+%22Kepler-296%22+OR+%221422%22+OR+%2211497958%22+OR+%22243271945%22"
            )
        )
        res["github_issue_search"] = {
            "total_count": issues.get("total_count"),
            "items": [
                {"number": i.get("number"), "title": i.get("title"), "state": i.get("state"), "url": i.get("html_url")}
                for i in issues.get("items", [])[:20]
            ],
        }
    except Exception as e:
        res["github_issue_search_error"] = str(e)
    return res


def audit_exofinder():
    res = {}
    try:
        tree = json.loads(fetch_text("https://api.github.com/repos/colindm/exofinder/git/trees/main?recursive=1"))
        paths = [t.get("path", "") for t in tree.get("tree", [])]
        cand_paths = [p for p in paths if p.startswith("candidates/")]
        exact_hits = [p for p in paths if TARGET_RE.search(p)]
        readme = fetch_text("https://raw.githubusercontent.com/colindm/exofinder/main/README.md")
        res["exofinder"] = {
            "total_files": len(paths),
            "candidate_file_count": len(cand_paths),
            "exact_target_hits": exact_hits,
            "readme_excerpt": readme[:1500],
            "readme_target_hits": [ln for ln in readme.splitlines() if TARGET_RE.search(ln)],
        }
        issues = json.loads(
            fetch_text(
                "https://api.github.com/search/issues?q=repo:colindm/exofinder+%22Kepler-296%22+OR+%221422%22+OR+%2211497958%22+OR+%22243271945%22"
            )
        )
        res["github_issue_search"] = {
            "total_count": issues.get("total_count"),
            "items": [
                {"number": i.get("number"), "title": i.get("title"), "state": i.get("state"), "url": i.get("html_url")}
                for i in issues.get("items", [])[:20]
            ],
        }
    except Exception as e:
        res["exofinder_error"] = str(e)
    return res


def audit_open_catalogs():
    res = {}
    for fname in ["Kepler-296.xml", "Kepler-296%20A.xml"]:
        url = f"https://raw.githubusercontent.com/OpenExoplanetCatalogue/open_exoplanet_catalogue/master/systems/{fname}"
        try:
            xml_txt = fetch_text(url, timeout=15)
            res["open_exoplanet_catalogue"] = {"url": url, "bytes": len(xml_txt), "content": xml_txt}
            break
        except Exception as e:
            res[f"oec_{fname}_err"] = str(e)

    epn_url = (
        "http://voparis-tap-planeto.obspm.fr/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=json&QUERY="
        + urllib.parse.quote(
            "SELECT target_name, star_name, mass, radius, detection_type, "
            "publication_status, discovered, updated, alternate_names, ra, dec "
            "FROM exoplanet.epn_core WHERE target_name LIKE 'Kepler-296%' OR star_name LIKE 'Kepler-296%' "
            "OR alternate_names LIKE '%1422%' OR alternate_names LIKE '%11497958%'"
        )
    )
    try:
        res["exoplanet_eu"] = json.loads(fetch_text(epn_url, timeout=20))
    except Exception as e:
        res["exoplanet_eu"] = {"url": epn_url, "error": str(e)}
    return res


def audit_crossref():
    res = {}
    for label, q in [
        ("kepler_296", '"Kepler-296"'),
        ("koi_1422", '"KOI-1422"'),
        ("kic_11497958", '"11497958" Kepler'),
    ]:
        u = (
            "https://api.crossref.org/works?query="
            + urllib.parse.quote(q)
            + "&rows=40&select=DOI,title,published-print,published-online,author,container-title"
        )
        try:
            j = json.loads(fetch_text(u, timeout=20))
            items = []
            for it in j.get("message", {}).get("items", []):
                title = (it.get("title") or [""])[0]
                authors = it.get("author") or []
                fa = (authors[0].get("family") if authors else None)
                yr = None
                for dk in ("published-print", "published-online"):
                    parts = (it.get(dk) or {}).get("date-parts")
                    if parts and parts[0]:
                        yr = parts[0][0]
                        break
                items.append({
                    "doi": it.get("DOI"),
                    "year": yr,
                    "first_author": fa,
                    "journal": (it.get("container-title") or [None])[0],
                    "title": title,
                })
            res[label] = {"total_results": j.get("message", {}).get("total-results"), "items": items}
        except Exception as e:
            res[label] = {"error": str(e)}
    return res


def main():
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "skydex": audit_skydex(),
        "exofinder": audit_exofinder(),
        "open_catalogs": audit_open_catalogs(),
        "crossref": audit_crossref(),
    }
    p = os.path.join(OUT_DIR, "platforms_and_catalogs.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    print(f"Wrote {p} ({os.path.getsize(p)} bytes)")


if __name__ == "__main__":
    main()
