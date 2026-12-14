"""Schema audit batch 2 for additional K2 C6 rotation, EB, flare, candidate, and ATLAS catalogs
on CfA VizieR (strictly -out.max=0 metadata only, zero target coordinates)."""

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
OUT_PATH = Path("bibc6m/lane2_vizier_schemas2.json")

BATCH2 = [
    "J/AJ/156/241",      # Heinze+ 2018 ATLAS variable stars
    "J/A+A/637/A22",     # Raetz+ 2020 K2 M-dwarf rotation & flares
    "J/A+A/635/A43/catalog",  # Test explicit subtable for Reinhold & Hekker 2020
    "J/AJ/159/154",      # Zink+ 2020 Scaling K2 II
    "J/AJ/160/153",      # Zink+ 2020 Scaling K2 III
    "J/AJ/162/259/table1", # Test Zink+ 2021
    "J/MNRAS/461/3399/table1", # Test Pope+ 2016
    "J/ApJ/836/167",     # K2 candidates/stars
    "J/AJ/156/78",       # Livingston+ 2018
    "J/AJ/154/250",      # K2 check
    "J/AJ/155/196",      # K2 check
    "J/MNRAS/465/2634",  # K2 check
    "J/A+A/628/A108",    # K2 check
    "J/MNRAS/479/3915",  # K2 check
    "J/ApJS/239/5",      # K2 check
    "J/AJ/158/109",      # K2 check
    "J/ApJ/858/55",      # Paudel+ 2018 K2 ultracool dwarf flares
    "J/AJ/155/21",       # Petigura+ 2018 K2
    "J/MNRAS/486/400",   # Check
    "J/ApJ/885/128",     # Check
    "J/ApJS/244/21",     # Check
    "J/A+A/619/A175",    # Check
]


def fetch_schema(source: str, note: str) -> dict[str, Any]:
    r = http_client.get(
        VIZIER_ASU,
        params={"-source": source, "-out.max": "0", "-out.meta": "hud"},
        note=note,
    )
    if r.status_code != 200:
        return {"source": source, "status": r.status_code, "tables": {}}
    tables: dict[str, dict[str, Any]] = {}
    cur_table: str | None = None
    cur_title = ""
    resource_title = ""
    for line in r.text.splitlines():
        if line.startswith("#Title:"):
            t = line.split(":", 1)[1].strip()
            if not resource_title:
                resource_title = t
            cur_title = t
        elif line.startswith("#Name:"):
            cur_table = line.split(":", 1)[1].strip()
            tables.setdefault(cur_table, {"title": cur_title, "columns": []})
        elif line.startswith("#Table "):
            m = re.match(r"^#Table\s+(\S+):\s*(.*)$", line)
            if m:
                cur_table = m.group(1).strip()
                tables.setdefault(cur_table, {"title": m.group(2).strip() or cur_title, "columns": []})
        elif line.startswith("#Column\t") and cur_table:
            parts = line.split("\t")
            cname = parts[1].strip() if len(parts) > 1 else ""
            cdesc = parts[-1].strip() if len(parts) > 2 else ""
            tables[cur_table]["columns"].append({"name": cname, "desc": cdesc})
    return {
        "source": source,
        "status": r.status_code,
        "title": resource_title,
        "tables": tables,
    }


def main() -> None:
    schemas: dict[str, Any] = {}
    for cat in BATCH2:
        sc = fetch_schema(cat, f"schema2_{cat.replace('/', '_')}")
        title = sc.get("title", "")
        if is_blind_excluded_text(title):
            print(f"[SKIP-BLIND] {cat:24s} | {title[:75]}")
            continue
        schemas[cat] = sc
        tlist = list(sc["tables"].keys())
        camp_hints = []
        for tn, td in sc["tables"].items():
            for col in td["columns"]:
                cn = col["name"]
                if re.search(r"camp|^c$|^k2c|^field$", cn, re.I) or "campaign" in col["desc"].lower():
                    camp_hints.append(f"{tn}:{cn}")
        if tlist:
            print(f"[OK]   {cat:24s} | tables={len(tlist):2d} | camp={camp_hints[:4]} | {title[:65]}")
        else:
            print(f"[NONE] {cat:24s}")

    # Also print remaining columns of I/355/gaiadr3 from batch 1
    s1 = json.loads(Path("bibc6m/lane2_vizier_schemas.json").read_text(encoding="utf-8"))["schemas"]
    gcols = [c["name"] for c in s1["I/355/gaiadr3"]["tables"]["I/355/gaiadr3"]["columns"]]
    print("I/355/gaiadr3 all cols:", gcols)

    OUT_PATH.write_text(
        json.dumps({"schemas": schemas, "cumulative_bytes": http_client.cumulative_bytes()}, indent=2),
        encoding="utf-8",
    )
    print("cumulative_bytes:", http_client.cumulative_bytes())


if __name__ == "__main__":
    main()
