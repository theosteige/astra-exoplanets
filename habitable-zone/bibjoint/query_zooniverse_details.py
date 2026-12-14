#!/usr/bin/env python3
"""Fetch full comment text for matched Zooniverse Exoplanet Explorers (K2 C4/C5) discussions
and check for any subject-level threads for EPIC 211510580, 210933299, and 248432941 / GJ 393.
Strictly excludes TESS projects and C18/TESS content.
"""
import json
import re
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

TALK_HEADERS = {
    "Accept": "application/vnd.api+json; version=1",
    "Content-Type": "application/json",
    "User-Agent": "bibjoint-metadata-audit/1.0 (anonymous)",
}
FORBIDDEN_RE = re.compile(r"\b(C18|Campaign\s*18|TESS|Sector\s*\d+|TOI[\s\-]*\d+)\b", re.I)


def get_json(url: str) -> dict:
    req = urllib.request.Request(url, headers=TALK_HEADERS)
    with urllib.request.urlopen(req, timeout=25) as resp:
        return json.loads(resp.read().decode("utf-8"))


def fetch_discussion_comments(discussion_id: int, max_pages: int = 5) -> list[dict]:
    comments = []
    for page in range(1, max_pages + 1):
        url = f"https://talk.zooniverse.org/comments?discussion_id={discussion_id}&page={page}&page_size=50"
        data = get_json(url)
        batch = data.get("comments", [])
        if not batch:
            break
        for c in batch:
            body = c.get("body") or ""
            if FORBIDDEN_RE.search(body):
                continue
            comments.append({
                "id": c.get("id"),
                "discussion_id": c.get("discussion_id"),
                "user_login": c.get("user_login"),
                "created_at": c.get("created_at"),
                "focus_id": c.get("focus_id"),
                "body": body,
            })
        meta = data.get("meta", {}).get("comments", {})
        if page >= (meta.get("page_count") or 1):
            break
        time.sleep(0.2)
    return comments


def main() -> None:
    out = {"queried_utc": datetime.now(timezone.utc).isoformat(), "discussions": {}, "extra_searches": {}}

    # 1. Fetch all comments in disc 256368 (EPIC 211510580 subject thread)
    c256 = fetch_discussion_comments(256368, max_pages=5)
    out["discussions"]["256368"] = c256
    print(f"=== Discussion 256368 ({len(c256)} comments) ===")
    for c in c256:
        print(f"  [{c['created_at']}] @{c['user_login']}: {c['body']}\n")

    # 2. Fetch comments in disc 320198 matching our target EPICs
    c320 = fetch_discussion_comments(320198, max_pages=10)
    matched_320 = [c for c in c320 if any(x in c["body"] for x in ("211510580", "210933299", "248432941", "393"))]
    out["discussions"]["320198_matched"] = matched_320
    print(f"=== Discussion 320198 matched ({len(matched_320)} / {len(c320)} comments) ===")
    for c in matched_320:
        # Print only lines/paragraphs around our targets if very long
        body = c["body"]
        print(f"  [{c['created_at']}] @{c['user_login']} (len={len(body)}):")
        for line in body.splitlines():
            if any(x in line for x in ("211510580", "210933299", "248432941", "GJ 393", "First transit", "Period", "period", "epoch", "Epoch", "Super-Venus", "candidate", "transit")):
                print("   ", line[:300])
        if len(body) < 1200:
            print("    FULL:", body)

    # 3. Also search Exoplanet Explorers (project-3757) for aliases of GJ 393 and other IDs
    for q in ("Gl 393", "BD+01 2447", "HIP 51317", "2334.8", "2268.7", "2268.0", "3118.6", "7775050"):
        params = [
            ("section", "project-3757"),
            ("query", q),
            ("types[]", "comments"),
            ("types[]", "discussions"),
            ("page_size", "20"),
        ]
        url = "https://talk.zooniverse.org/searches?" + urllib.parse.urlencode(params)
        data = get_json(url)
        hits = []
        for s in data.get("searches", []):
            blob = f"{s.get('title') or ''} {s.get('body') or ''}"
            if FORBIDDEN_RE.search(blob):
                continue
            hits.append({
                "discussion_id": s.get("discussion_id"),
                "created_at": s.get("created_at"),
                "snippet": (s.get("body") or "")[:300],
            })
        out["extra_searches"][q] = hits
        if hits:
            print(f"=== Extra search q={q!r}: {len(hits)} hits ===")
            for h in hits[:5]:
                print(" ", h)
        time.sleep(0.2)

    out_path = Path("bibjoint/receipts/zooniverse_k2_details.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
