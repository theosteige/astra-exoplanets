#!/usr/bin/env python3
"""Step 4: Bibliographic index (Crossref) & Citizen Science (Zooniverse / Planet Hunters)
static audit for Kepler-1492 / KOI-3412 / KIC 5780930.

Strictly allowed public endpoints only:
- api.crossref.org
- talk.zooniverse.org / www.zooniverse.org (Kepler-scoped only; never TESS)
- talk.planethunters.org (legacy Planet Hunters check)

Never accesses ESA, MAST, NEA, ExoFOP, OpenAlex, arxiv.org, SciX/ADS,
time series, transit lists, TTVs, RVs, images/pixels, or TESS data.
"""
import json
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

OUT_DIR = Path("./bib1492/raw")
OUT_DIR.mkdir(parents=True, exist_ok=True)

ALLOWED_HOSTS = {
    "api.crossref.org",
    "talk.zooniverse.org",
    "www.zooniverse.org",
    "talk.planethunters.org",
    "www.planethunters.org",
}
USER_AGENT = "bib1492-static-audit/1.0 (mailto:research-audit@example.org; paced single-worker)"


def fetch_json(url: str, label: str, receipts: list, headers: dict | None = None) -> dict:
    parsed = urllib.parse.urlparse(url)
    assert parsed.hostname in ALLOWED_HOSTS, f"Disallowed host: {parsed.hostname}"
    hdrs = {"User-Agent": USER_AGENT, "Accept": "application/json"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, headers=hdrs)
    t0 = time.time()
    ts = datetime.now(timezone.utc).isoformat()
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            status = resp.status
            raw = resp.read().decode("utf-8", errors="replace")
    except urllib.error.HTTPError as e:
        err_body = e.read().decode("utf-8", errors="replace")[:300]
        receipts.append({"label": label, "url": url, "timestamp_utc": ts, "http_status": e.code, "error": err_body})
        time.sleep(0.6)
        return {"error": f"HTTP {e.code}: {err_body}"}
    except Exception as e:
        receipts.append({"label": label, "url": url, "timestamp_utc": ts, "error": str(e)})
        time.sleep(0.6)
        return {"error": str(e)}

    elapsed = round(time.time() - t0, 3)
    try:
        obj = json.loads(raw)
    except Exception:
        obj = {"raw_snippet": raw[:500]}
    receipts.append({
        "label": label,
        "url": url,
        "timestamp_utc": ts,
        "http_status": status,
        "elapsed_s": elapsed,
        "bytes": len(raw),
    })
    time.sleep(0.7)
    return obj


def main():
    receipts = []
    out = {"crossref": {}, "zooniverse": {}, "planethunters_legacy": {}}

    # 1. Crossref bibliographic queries
    cr_queries = [
        ("kepler_1492", '"Kepler-1492"'),
        ("koi_3412_hyphen", '"KOI-3412"'),
        ("koi_3412_space", '"KOI 3412"'),
        ("kic_5780930", '"KIC 5780930"'),
        ("k03412", '"K03412"'),
    ]
    for key, q in cr_queries:
        url = "https://api.crossref.org/works?" + urllib.parse.urlencode({
            "query.bibliographic": q,
            "rows": 15,
            "select": "DOI,title,author,published-print,published-online,container-title,type,score",
        })
        res = fetch_json(url, f"crossref_{key}", receipts)
        items = res.get("message", {}).get("items", []) if isinstance(res, dict) else []
        # Keep only items whose title/abstract or high score actually look relevant
        compact = []
        for it in items:
            title = (it.get("title") or [""])[0]
            pub = it.get("published-print") or it.get("published-online") or {}
            yr = (pub.get("date-parts") or [[None]])[0][0]
            authors = [a.get("family", "") for a in (it.get("author") or [])[:3]]
            compact.append({
                "doi": it.get("DOI"),
                "year": yr,
                "title": title,
                "authors": authors,
                "journal": (it.get("container-title") or [""])[0],
                "score": it.get("score"),
            })
        out["crossref"][key] = {
            "total_results": res.get("message", {}).get("total-results") if isinstance(res, dict) else None,
            "items": compact,
        }
        print(f"  Crossref {key:18s}: total={out['crossref'][key]['total_results']} top={len(compact)}")

    # 2. Discover Zooniverse Planet Hunters / Kepler project IDs (strictly excluding TESS!)
    z_hdrs = {"Accept": "application/vnd.api+json; version=1", "Content-Type": "application/json"}
    proj_url = "https://www.zooniverse.org/api/projects?" + urllib.parse.urlencode({"search": "Planet Hunters", "page_size": 20})
    proj_res = fetch_json(proj_url, "zooniverse_projects_ph", receipts, headers=z_hdrs)
    kepler_projects = []
    if isinstance(proj_res, dict) and "projects" in proj_res:
        for p in proj_res["projects"]:
            name = p.get("display_name", "")
            slug = p.get("slug", "")
            pid = p.get("id")
            # Strictly exclude TESS projects!
            if "tess" in name.lower() or "tess" in slug.lower():
                continue
            kepler_projects.append({"id": pid, "slug": slug, "display_name": name, "launch_date": p.get("launch_date")})
    out["zooniverse"]["kepler_projects_found"] = kepler_projects
    print("  Zooniverse non-TESS Planet Hunters projects:", kepler_projects)

    # Search Zooniverse Talk strictly within any found non-TESS Planet Hunters projects (and check Kepler KIC 5780930 / KOI-3412 / Kepler-1492)
    talk_hdrs = {"Accept": "application/vnd.api+json; version=1"}
    out["zooniverse"]["talk_searches"] = {}
    for p in kepler_projects:
        section = f"project-{p['id']}"
        for qterm in ["5780930", "3412", "Kepler-1492"]:
            turl = "https://talk.zooniverse.org/comments?" + urllib.parse.urlencode({
                "section": section,
                "query": qterm,
                "page_size": 10,
            })
            tres = fetch_json(turl, f"zooniverse_talk_{section}_{qterm}", receipts, headers=talk_hdrs)
            comments = tres.get("comments", []) if isinstance(tres, dict) else []
            out["zooniverse"]["talk_searches"][f"{section}:{qterm}"] = {
                "count": len(comments),
                "meta": tres.get("meta", {}) if isinstance(tres, dict) else {},
                "snippets": [{"id": c.get("id"), "created_at": c.get("created_at"), "body": (c.get("body") or "")[:200]} for c in comments[:5]],
            }
            print(f"  Zooniverse Talk {section} q={qterm}: {len(comments)} hit(s)")

    # 3. Check legacy Planet Hunters (Kepler-era Ouroboros / talk.planethunters.org) availability
    for label, url in [
        ("ph_legacy_kic", "https://talk.planethunters.org/objects/APH0000000"),
        ("ph_legacy_search_kic", "https://talk.planethunters.org/searches.json?query=5780930"),
        ("ph_www_root", "https://www.planethunters.org/"),
    ]:
        res = fetch_json(url, label, receipts)
        out["planethunters_legacy"][label] = res
        print(f"  Legacy PH {label}: {'ERROR ' + res['error'][:80] if isinstance(res, dict) and 'error' in res else 'OK'}")

    payload = {"receipts": receipts, "data": out}
    out_path = OUT_DIR / "step4_crossref_zooniverse.json"
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved {out_path} ({out_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
