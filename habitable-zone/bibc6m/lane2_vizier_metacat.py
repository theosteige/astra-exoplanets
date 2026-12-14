"""Coordinate-free CfA VizieR METAcat search for K2 C6 / rotation / EB / candidate catalogs."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))
import http_client
from targets import is_blind_excluded_text

VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
OUT_PATH = Path("bibc6m/lane2_metacat.json")


def query_metacat(words: str, note: str, max_rows: int = 100) -> list[dict[str, str]]:
    resp = http_client.get(
        VIZIER_ASU,
        params={
            "-source": "METAcat",
            "-words": words,
            "-out": "cat,title,desc,recno",
            "-out.max": str(max_rows),
        },
        note=note,
    )
    resp.raise_for_status()
    rows: list[dict[str, str]] = []
    header: list[str] | None = None
    for line in resp.text.splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if header is None:
            header = [p.strip() for p in parts]
            continue
        if all(set(p.strip()) <= {"-"} for p in parts if p.strip()):
            continue
        row = dict(zip(header, [p.strip() for p in parts]))
        if row.get("cat"):
            rows.append(row)
    return rows


def main() -> None:
    queries = [
        ("k2_c6", "K2 Campaign 6"),
        ("k2_planet_cand", "K2 planet candidates"),
        ("k2_rotation", "K2 rotation"),
        ("k2_eclipsing", "K2 eclipsing"),
        ("k2_variable", "K2 variable"),
        ("k2_planethunters", "Planet Hunters K2"),
        ("k2_exoexplorers", "Exoplanet Explorers"),
    ]
    all_cats: dict[str, dict[str, Any]] = {}
    per_query: dict[str, int] = {}
    for label, words in queries:
        rows = query_metacat(words, f"metacat_{label}", max_rows=100)
        safe = 0
        for r in rows:
            cat = r.get("cat", "")
            title = r.get("title", "")
            desc = r.get("desc", "")
            if is_blind_excluded_text(title) or is_blind_excluded_text(desc):
                continue
            safe += 1
            if cat not in all_cats:
                all_cats[cat] = {"cat": cat, "title": title, "desc": desc, "matched_queries": [label]}
            else:
                if label not in all_cats[cat]["matched_queries"]:
                    all_cats[cat]["matched_queries"].append(label)
        per_query[label] = safe
        print(f"[METAcat:{label}] {len(rows)} raw -> {safe} blind-safe")

    out = {
        "per_query_safe_counts": per_query,
        "catalogs": all_cats,
        "cumulative_bytes": http_client.cumulative_bytes(),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Total unique blind-safe catalogs from METAcat: {len(all_cats)}")
    for cid, info in sorted(all_cats.items()):
        print(f"  {cid:20s} | {info['title'][:95]}")
    print("cumulative_bytes:", out["cumulative_bytes"])


if __name__ == "__main__":
    main()
