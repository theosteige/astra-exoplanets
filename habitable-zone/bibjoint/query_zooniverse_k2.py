#!/usr/bin/env python3
"""Audit Zooniverse Talk (K2 projects ONLY: Exoplanet Explorers / Planet Hunters K2)
for EPIC 211510580 (C5), EPIC 210933299 (C4), and EPIC 248432941 / GJ 393 (C14).
Strictly excludes Planet Hunters TESS, any TESS projects, and C18 discussions.
"""
import json
import re
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

HEADERS = {
    "Accept": "application/vnd.api+json; version=1",
    "Content-Type": "application/json",
    "User-Agent": "bibjoint-metadata-audit/1.0 (anonymous)",
}

TALK_HEADERS = {
    "Accept": "application/vnd.api+json; version=1",
    "Content-Type": "application/json",
    "User-Agent": "bibjoint-metadata-audit/1.0 (anonymous)",
}

# Patterns that indicate out-of-scope campaigns/missions (never inspect/retain held-out epochs)
FORBIDDEN_RE = re.compile(r"\b(C18|Campaign\s*18|TESS|Sector\s*\d+|TOI[\s\-]*\d+)\b", re.I)


def get_json(url: str, headers: dict) -> dict:
    req = urllib.request.Request(url, headers=headers)
    with urllib.request.urlopen(req, timeout=25) as resp:
        return json.loads(resp.read().decode("utf-8"))


def find_k2_projects() -> list[dict]:
    found = {}
    for term in ("exoplanet explorers", "planet hunters", "k2"):
        url = "https://www.zooniverse.org/api/projects?" + urllib.parse.urlencode({"search": term, "page_size": 20})
        try:
            data = get_json(url, HEADERS)
            for p in data.get("projects", []):
                slug = (p.get("slug") or "").lower()
                name = (p.get("display_name") or "").lower()
                if "tess" in slug or "tess" in name:
                    continue
                if any(k in slug or k in name for k in ("exoplanet-explorers", "planet-hunters", "k2")):
                    found[str(p["id"])] = {
                        "id": str(p["id"]),
                        "slug": p.get("slug"),
                        "display_name": p.get("display_name"),
                    }
        except Exception as e:
            found[f"err_{term}"] = {"error": str(e)}
        time.sleep(0.2)
    return list(found.values())


def search_talk_section(section: str, query: str) -> dict:
    # Zooniverse Talk search endpoint: /searches?section=project-<id>&query=<q>&types[]=comments&types[]=discussions
    params = [
        ("section", section),
        ("query", query),
        ("types[]", "comments"),
        ("types[]", "discussions"),
        ("page_size", "20"),
    ]
    url = "https://talk.zooniverse.org/searches?" + urllib.parse.urlencode(params)
    data = get_json(url, TALK_HEADERS)
    items = []
    skipped_forbidden = 0
    for s in data.get("searches", []):
        title = s.get("title") or ""
        body = s.get("body") or ""
        blob = f"{title}\n{body}"
        if FORBIDDEN_RE.search(blob):
            skipped_forbidden += 1
            continue
        items.append({
            "type": s.get("type"),
            "discussion_id": s.get("discussion_id"),
            "board_id": s.get("board_id"),
            "comment_id": s.get("comment_id"),
            "focus_id": s.get("focus_id"),
            "created_at": s.get("created_at"),
            "title": title[:200],
            "body_snippet": body[:400],
        })
    return {
        "total_returned": len(data.get("searches", [])),
        "skipped_out_of_scope": skipped_forbidden,
        "items": items,
    }


def main() -> None:
    projects = find_k2_projects()
    print("Discovered non-TESS Zooniverse projects:", projects)

    # Also explicitly ensure Exoplanet Explorers (project-4146) is checked if present
    sections = []
    for p in projects:
        if "id" in p:
            sections.append((f"project-{p['id']}", p["slug"], p["display_name"]))

    queries = ["211510580", "210933299", "248432941", "GJ 393", "EPIC 211510580", "EPIC 210933299", "EPIC 248432941"]
    results = {
        "queried_utc": datetime.now(timezone.utc).isoformat(),
        "projects_checked": projects,
        "searches": {},
    }

    for sec, slug, dname in sections:
        results["searches"][slug] = {}
        for q in queries:
            try:
                res = search_talk_section(sec, q)
                results["searches"][slug][q] = res
                if res["total_returned"] > 0:
                    print(f"  [{slug}] q={q!r}: returned={res['total_returned']}, skipped={res['skipped_out_of_scope']}")
                    for it in res["items"][:5]:
                        print(f"    - {it['created_at']} disc={it['discussion_id']} title={it['title']!r} snippet={it['body_snippet'][:140]!r}")
            except Exception as e:
                results["searches"][slug][q] = {"error": str(e)}
            time.sleep(0.25)

    out_path = Path("bibjoint/receipts/zooniverse_k2_talk.json")
    out_path.write_text(json.dumps(results, indent=2))
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
