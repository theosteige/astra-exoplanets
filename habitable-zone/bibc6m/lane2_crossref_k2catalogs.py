"""Coordinate-free Crossref metadata search to identify K2 C6 EB, rotation,
variable, and Planet Hunters/Exoplanet Explorers catalog papers."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))
import http_client
from targets import is_blind_excluded_text

OUT_PATH = Path("bibc6m/lane2_k2_catalog_bibs.json")

QUERIES = [
    ("k2_eb_catalog", "K2 eclipsing binary catalog"),
    ("k2_c6_candidates", "K2 Campaign 6 planet candidates"),
    ("k2_rotation_catalog", "K2 stellar rotation periods catalog"),
    ("k2_variables_c6", "K2 variable stars Campaign 6"),
    ("k2_exoplanet_explorers", "Exoplanet Explorers K2 candidates"),
    ("k2_planet_hunters", "Planet Hunters K2 candidates"),
    ("k2_flares_c6", "K2 flares M dwarfs Campaign 6"),
]


def main() -> None:
    out: dict[str, Any] = {}
    for label, q in QUERIES:
        r = http_client.get(
            "https://api.crossref.org/works",
            params={
                "query": q,
                "rows": 10,
                "select": "DOI,title,author,issued,container-title,volume,page",
            },
            note=f"cr_k2cat_{label}",
        )
        items = r.json().get("message", {}).get("items", []) if r.status_code == 200 else []
        rows = []
        for it in items:
            title = " ".join(str(x) for x in (it.get("title") or []))
            if is_blind_excluded_text(title):
                continue
            year = ((it.get("issued") or {}).get("date-parts") or [[None]])[0][0]
            j = (it.get("container-title") or [""])[0]
            auth = (it.get("author") or [{}])[0].get("family", "")
            rows.append(
                {
                    "year": year,
                    "first_author": auth,
                    "journal": j,
                    "volume": it.get("volume"),
                    "page": it.get("page"),
                    "doi": it.get("DOI"),
                    "title": title,
                }
            )
        out[label] = rows
        print(f"=== {label} ({len(rows)} safe) ===")
        for x in rows[:6]:
            print(f"  {x['year']} {x['first_author']:15s} {str(x['journal'])[:28]:28s} v={x['volume']} p={x['page']} | {x['title'][:70]}")

    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
