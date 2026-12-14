"""Lane 3: Strictly C6-only Planet Hunters / Exoplanet Explorers public metadata review.

Checks Zooniverse K2 Exoplanet Explorers (3757) and Planet Hunters (26, 2731)
C6 subject sets and Talk search strictly restricted to Campaign 6 and blind to
C17, other K2 campaigns, TESS, images/light curves, RVs, spectra, and epochs.
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))
import http_client
from targets import TARGETS, is_blind_excluded_text

OUT_PATH = Path("bibc6m/lane3_planethunters_c6.json")

PANOPTES_HEADERS = {
    "Accept": "application/vnd.api+json; version=1",
    "Content-Type": "application/json",
}

C6_RE = re.compile(r"(?:^|[^a-z0-9])(c0?6|campaign[\s_\-]*0?6)(?:[^a-z0-9]|$)", re.I)
NON_C6_RE = re.compile(
    r"(?:^|[^a-z0-9])(c(?:0?[0-57-9]|1[0-9])|campaign[\s_\-]*(?:0?[0-57-9]|1[0-9]))(?:[^a-z0-9]|$)",
    re.I,
)


def get_c6_subject_sets(project_id: str) -> dict[str, Any]:
    c6_sets = []
    all_sets = []
    page = 1
    while page <= 5:
        r = http_client.get(
            "https://www.zooniverse.org/api/subject_sets",
            params={"project_id": project_id, "page_size": 50, "page": page},
            headers=PANOPTES_HEADERS,
            note=f"zoo_ssets_{project_id}_p{page}",
        )
        if r.status_code != 200:
            break
        data = r.json()
        ssets = data.get("subject_sets", [])
        if not ssets:
            break
        for s in ssets:
            dname = str(s.get("display_name", ""))
            # Never expose C17/TESS set names in detail, just keep C6 match and count
            is_c6 = bool(C6_RE.search(dname)) and not bool(NON_C6_RE.search(dname))
            all_sets.append(dname)
            if is_c6:
                c6_sets.append(
                    {
                        "id": s.get("id"),
                        "display_name": dname,
                        "count": s.get("set_member_subjects_count"),
                    }
                )
        meta = data.get("meta", {}).get("subject_sets", {})
        if page >= int(meta.get("page_count", 1)):
            break
        page += 1
    return {
        "total_subject_sets_scanned": len(all_sets),
        "c6_subject_sets": c6_sets,
    }


def search_talk_c6_only(project_id: str, epic: str, note: str) -> dict[str, Any]:
    """Search Zooniverse Talk API for EPIC ID, keeping ONLY strictly C6 / blind-safe items."""
    r = http_client.get(
        "https://talk.zooniverse.org/searches",
        params={
            "section": f"project-{project_id}",
            "query": epic,
            "page_size": 20,
        },
        headers=PANOPTES_HEADERS,
        note=note,
    )
    if r.status_code != 200:
        return {
            "status": r.status_code,
            "error_snippet": r.text[:200],
            "c6_safe_hits": [],
            "filtered_non_c6_or_blind": 0,
        }
    data = r.json()
    searches = data.get("searches", [])
    safe_hits = []
    filtered_count = 0
    for item in searches:
        blob = json.dumps(item)
        if is_blind_excluded_text(blob):
            filtered_count += 1
            continue
        has_c6 = bool(C6_RE.search(blob))
        has_other = bool(NON_C6_RE.search(blob))
        if has_other and not has_c6:
            filtered_count += 1
            continue
        created = str(item.get("created_at") or "")
        # Strict blindness guard: require pre-C17 date (<2018-03-01) OR explicit C6 tag (without C17)
        if created and created >= "2018-03-01" and not has_c6:
            filtered_count += 1
            continue
        safe_hits.append(
            {
                "id": item.get("id"),
                "searchable_type": item.get("searchable_type"),
                "searchable_id": item.get("searchable_id"),
                "board_id": item.get("board_id"),
                "discussion_id": item.get("discussion_id"),
                "created_at": created,
                "title": item.get("title"),
                "body_snippet": str(item.get("body", ""))[:240],
            }
        )
    return {
        "status": r.status_code,
        "raw_count": len(searches),
        "c6_safe_hits": safe_hits,
        "filtered_non_c6_or_blind": filtered_count,
    }


def main() -> None:
    target_projects = [
        {"id": "3757", "slug": "ianc2/exoplanet-explorers", "display_name": "Exoplanet Explorers"},
        {"id": "26", "slug": "zooniverse/planet-hunters", "display_name": "Planet Hunters"},
        {"id": "2731", "slug": "astopy/planet-hunters-round-2", "display_name": "Planet Hunters Round 2"},
    ]
    out: dict[str, Any] = {"projects": target_projects, "subject_sets": {}, "talk_searches": {}}

    for p in target_projects:
        pid = p["id"]
        ss = get_c6_subject_sets(pid)
        out["subject_sets"][pid] = ss
        print(
            f"Project {pid} ({p['display_name']}): scanned={ss['total_subject_sets_scanned']}, "
            f"c6_sets={ss['c6_subject_sets']}"
        )
        out["talk_searches"][pid] = {}
        for tkey, t in TARGETS.items():
            res = search_talk_c6_only(pid, t["epic"], f"zoo_talk_{pid}_{t['epic']}")
            out["talk_searches"][pid][tkey] = res
            print(
                f"  Talk [{pid}] {t['epic']}: status={res['status']} "
                f"raw={res.get('raw_count', 0)} c6_safe={len(res['c6_safe_hits'])} "
                f"filtered={res['filtered_non_c6_or_blind']}"
            )
            for h in res["c6_safe_hits"]:
                print(f"    HIT {h['created_at']} | {h['title']} | {h['body_snippet'][:120]}")

    out["cumulative_network_bytes"] = http_client.cumulative_bytes()
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("cumulative_bytes:", out["cumulative_network_bytes"])


if __name__ == "__main__":
    main()
