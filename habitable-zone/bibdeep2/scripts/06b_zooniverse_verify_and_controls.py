#!/usr/bin/env python3
"""Step 6b: Verify Exoplanet Explorers Zooniverse project_id + positive controls for Zooniverse, Zenodo, Crossref, and check additional C5/C18 citizen-science / K2 VizieR schemas."""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import netutil
import vizier_cfa


def main():
    targets = json.loads((netutil.ROOT / "targets_static.json").read_text())
    out = {"zooniverse_project_lookup": {}, "zooniverse_positive_control": {}, "zooniverse_targets": {}, "zenodo_controls": {}, "crossref_controls": {}, "extra_vizier_schemas": {}}

    # 1. Look up exact Zooniverse project ID for Exoplanet Explorers (ianc2/exoplanet-explorers)
    r_proj = netutil.fetch(
        "https://www.zooniverse.org/api/projects",
        params={"slug": "ianc2/exoplanet-explorers"},
        headers={"Accept": "application/vnd.api+json; version=1"},
        purpose="zooniverse_project_id:exoplanet-explorers",
    )
    proj_id = None
    if r_proj["ok"]:
        js = json.loads(r_proj["text"])
        projs = js.get("projects", [])
        if projs:
            proj_id = projs[0].get("id")
            out["zooniverse_project_lookup"] = {
                "ok": True,
                "id": proj_id,
                "slug": projs[0].get("slug"),
                "display_name": projs[0].get("display_name"),
            }
        else:
            out["zooniverse_project_lookup"] = {"ok": True, "id": None, "note": "empty projects list"}
    else:
        out["zooniverse_project_lookup"] = {"ok": False, "error": r_proj["error"]}

    # 2. Test Zooniverse Talk API with verified project_id on positive control K2-138 (EPIC 245950175, C12)
    if proj_id:
        sec = f"project-{proj_id}"
        for endpoint, params in [
            ("https://talk.zooniverse.org/searches", {"section": sec, "query": "245950175", "page_size": "5"}),
            ("https://talk.zooniverse.org/comments", {"section": sec, "body": "245950175", "page_size": "5"}),
        ]:
            r_pc = netutil.fetch(
                endpoint,
                params=params,
                headers={"Accept": "application/vnd.api+json; version=1"},
                purpose=f"pc:zooniverse_K2-138:{endpoint.split('/')[-1]}",
            )
            if r_pc["ok"]:
                js = json.loads(r_pc["text"])
                key = "searches" if "searches" in js else "comments"
                items = js.get(key, [])
                clean = []
                for it in items[:3]:
                    txt = (it.get("content") or it.get("body") or "")
                    if not netutil.is_blind_excluded_text(txt):
                        clean.append({"id": it.get("id"), "discussion_id": it.get("discussion_id"), "snippet": txt[:160]})
                out["zooniverse_positive_control"][endpoint.split("/")[-1]] = {"ok": True, "n_raw": len(items), "sample": clean}
            else:
                out["zooniverse_positive_control"][endpoint.split("/")[-1]] = {"ok": False, "status": r_pc["status"], "error": r_pc["error"]}

        # Query targets strictly scoped to C5 or C18 using verified section
        for label, t in targets.items():
            epic = str(t["epic"])
            out["zooniverse_targets"][label] = {}
            for camp in ("C5", "Campaign 5", "C18", "Campaign 18"):
                r_t = netutil.fetch(
                    "https://talk.zooniverse.org/searches",
                    params={"section": sec, "query": f"{epic} {camp}", "page_size": "10"},
                    headers={"Accept": "application/vnd.api+json; version=1"},
                    purpose=f"zooniverse_ee:{label}:{camp}",
                )
                if r_t["ok"]:
                    js = json.loads(r_t["text"])
                    items = js.get("searches", [])
                    clean, blind_excl = [], 0
                    for it in items:
                        txt = f"{it.get('title','')} {it.get('content','') or it.get('body','')}"
                        if netutil.is_blind_excluded_text(txt):
                            blind_excl += 1
                            continue
                        if epic in txt:
                            clean.append({"id": it.get("id"), "discussion_id": it.get("discussion_id"), "snippet": txt[:180]})
                    out["zooniverse_targets"][label][camp] = {"ok": True, "n_raw": len(items), "n_epic_match_clean": len(clean), "blind_excluded": blind_excl, "hits": clean}
                else:
                    out["zooniverse_targets"][label][camp] = {"ok": False, "error": r_t["error"]}

    # 3. Zenodo positive control ("K2-18") and Crossref positive control ("K2-25")
    r_zpc = netutil.fetch("https://zenodo.org/api/records", params={"q": '"K2-18"', "size": "3"}, purpose="pc:zenodo_K2-18_name")
    if r_zpc["ok"]:
        js = json.loads(r_zpc["text"])
        out["zenodo_controls"]["K2-18"] = {
            "ok": True,
            "total": js.get("hits", {}).get("total"),
            "sample_titles": [h["metadata"]["title"] for h in js.get("hits", {}).get("hits", []) if not netutil.is_blind_excluded_text(h["metadata"].get("title", ""))][:3],
        }
    r_cpc = netutil.fetch("https://api.crossref.org/works", params={"query.title": "K2-25", "rows": "3", "select": "DOI,title,published"}, purpose="pc:crossref_K2-25_title")
    if r_cpc["ok"]:
        js = json.loads(r_cpc["text"])
        out["crossref_controls"]["K2-25_title"] = {
            "ok": True,
            "total": js["message"]["total-results"],
            "sample": [{"doi": it.get("DOI"), "title": " ".join(it.get("title") or [])} for it in js["message"]["items"] if not netutil.is_blind_excluded_text(" ".join(it.get("title") or []))],
        }

    # 4. Also check VizieR CfA schemas for a few additional K2 C5 / C18 / citizen-science catalogs
    for cat in ["J/AJ/155/127", "J/AJ/157/169", "J/AJ/158/57", "J/AJ/159/154", "J/AJ/160/94", "J/AJ/161/231", "J/MNRAS/484/8"]:
        sc = vizier_cfa.inspect_asu_schema(cat)
        out["extra_vizier_schemas"][cat] = {
            "ok": sc["ok"],
            "title": sc["title"],
            "blind_hit": sc["blind_hit"],
            "tables": list(sc.get("tables", {}).keys()),
        }

    (netutil.ROOT / "raw" / "06b_zooniverse_and_controls.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
