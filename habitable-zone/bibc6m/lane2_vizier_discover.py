"""Lane 2a: Coordinate-free CfA VizieR catalog discovery & schema inspection.

Never queries target coordinates during discovery so no TESS/C17/excluded catalog
presence can ever leak. Uses CfA VizieR metadata endpoints only.
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))
import http_client
from targets import is_blind_excluded_text

VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
VIZIER_CAT = "https://vizier.cfa.harvard.edu/viz-bin/Cat"
OUT_DISCOVERY = Path("bibc6m/lane2_vizier_catalog_discovery.json")


def search_vizier_catalogs(words: str, note: str) -> list[dict[str, str]]:
    """Coordinate-free catalog metadata search on CfA VizieR."""
    resp = http_client.get(
        VIZIER_ASU,
        params={
            "-meta.all": "1",
            "-words": words,
            "-out.max": "0",
        },
        note=note,
    )
    resp.raise_for_status()
    cats: list[dict[str, str]] = []
    cur_cat = None
    cur_title = None
    for line in resp.text.splitlines():
        if line.startswith("#RESOURCE="):
            if cur_cat:
                cats.append({"catalog": cur_cat, "title": cur_title or ""})
            cur_cat = line.split("=", 1)[1].strip()
            cur_title = ""
        elif line.startswith("#Title:") and cur_cat:
            cur_title = line.split(":", 1)[1].strip()
    if cur_cat:
        cats.append({"catalog": cur_cat, "title": cur_title or ""})
    # Also parse #Table lines if RESOURCE wasn't emitted
    if not cats:
        seen = set()
        for m in re.finditer(r"^#Table\s+(\S+):\s*(.*)$", resp.text, re.M):
            cid = m.group(1).strip()
            if cid not in seen:
                seen.add(cid)
                cats.append({"catalog": cid, "title": m.group(2).strip()})
    return cats


def fetch_table_schema(source: str, note: str) -> dict[str, Any]:
    """Fetch table names & column definitions (-out.max=0 -out.meta=hud) without rows."""
    resp = http_client.get(
        VIZIER_ASU,
        params={
            "-source": source,
            "-out.max": "0",
            "-out.meta": "hud",
        },
        note=note,
    )
    if resp.status_code != 200:
        return {"source": source, "status": resp.status_code, "tables": {}}
    tables: dict[str, dict[str, Any]] = {}
    cur_table: str | None = None
    cur_title = ""
    for line in resp.text.splitlines():
        if line.startswith("#RESOURCE="):
            pass
        elif line.startswith("#Title:"):
            cur_title = line.split(":", 1)[1].strip()
        elif line.startswith("#Table ") or line.startswith("#Name:"):
            if line.startswith("#Name:"):
                cur_table = line.split(":", 1)[1].strip()
            else:
                parts = line[7:].split(":", 1)
                cur_table = parts[0].strip()
            tables.setdefault(cur_table, {"title": cur_title, "columns": []})
        elif line.startswith("#Column\t") and cur_table:
            parts = line.split("\t")
            col_name = parts[1].strip() if len(parts) > 1 else ""
            col_desc = parts[-1].strip() if len(parts) > 2 else ""
            tables[cur_table]["columns"].append({"name": col_name, "desc": col_desc})
    return {
        "source": source,
        "status": resp.status_code,
        "title": cur_title,
        "tables": tables,
        "raw_preview": resp.text[:400] if not tables else "",
    }


def main() -> None:
    keyword_queries = [
        ("k2_c6", "K2 Campaign 6"),
        ("k2_candidates", "K2 planet candidates"),
        ("k2_eclipsing", "K2 eclipsing"),
        ("k2_rotation", "K2 rotation"),
        ("k2_variable", "K2 variable"),
        ("k2_planethunters", "Planet Hunters K2"),
        ("k2_exoexplorers", "Exoplanet Explorers"),
    ]
    discovered: dict[str, list[dict[str, str]]] = {}
    unique_cats: dict[str, str] = {}
    for label, words in keyword_queries:
        cats = search_vizier_catalogs(words, f"vizier_kw_{label}")
        # Filter out any catalog whose title explicitly mentions TESS/C17/RV/spectra
        safe = []
        for c in cats:
            title = c["title"]
            if is_blind_excluded_text(title):
                continue
            safe.append(c)
            unique_cats.setdefault(c["catalog"], title)
        discovered[label] = safe
        print(f"[kw:{label}] {len(cats)} total -> {len(safe)} blind-safe")

    out = {
        "keyword_results": discovered,
        "unique_safe_catalogs": unique_cats,
        "cumulative_bytes": http_client.cumulative_bytes(),
    }
    OUT_DISCOVERY.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Unique blind-safe K2 catalogs discovered: {len(unique_cats)}")
    for cid, title in sorted(unique_cats.items()):
        print(f"  {cid:22s} | {title[:90]}")
    print("cumulative_bytes:", http_client.cumulative_bytes())


if __name__ == "__main__":
    main()
