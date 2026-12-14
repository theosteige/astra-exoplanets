"""Find exact VizieR catalog IDs for K2 C6 candidate, EB, rotation, variable, and Planet Hunters catalogs
via coordinate-free Crossref metadata search, then inspect their schemas on CfA VizieR (-out.max=0)."""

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
OUT_PATH = Path("bibc6m/lane2_vizier_schemas.json")

# Verified core curated VizieR catalogs (static + ground-based variable/EB + K2)
CURATED_CATALOGS = [
    # Static stellar / astrometry / photometry / multiplicity
    "IV/34/epic",
    "I/355/gaiadr3",
    "II/246/out",
    "B/wds/wds",
    # Gaia DR3 static variability / EB / rotation
    "I/358/vclassre",
    "I/358/veb",
    "I/358/vrm",
    # Ground-based non-TESS / non-K2 variable & EB neighbor catalogs
    "B/gcvs/gcvs_cat",
    "II/264/asas3",
    "J/ApJS/213/9",
    "J/AJ/155/39",
    "II/366",
    "J/ApJS/249/18",
    # Known K2 C6 / multicampaign candidate, EB, rotation, variable catalogs
    "J/MNRAS/461/3399",  # Pope, Parviainen & Aigrain 2016 (K2 C5-C6)
    "J/A+A/594/A100",    # Barros, Demangeon & Deleuil 2016 (K2 C1-C6 planet & EB)
    "J/AJ/154/207",      # Dressing+ 2017 (K2 C1-C7)
    "J/AJ/155/136",      # Mayo+ 2018 (K2 C0-C10)
    "J/ApJS/244/11",     # Kruse+ 2019 (K2 C0-C8 EVEREST)
    "J/AJ/157/169",      # Dattilo+ 2019 (AstroNet-K2)
    "J/AJ/162/259",      # Zink+ 2021 (Scaling K2 IV C1-C18)
    "J/A+A/635/A43",     # Reinhold & Hekker 2020 (K2 C0-C18 rotation)
    "J/ApJS/247/28",     # Hardegree-Ullman+ 2020 (check schema - skip spectral cols)
    "J/ApJ/876/127",     # Check (K2)
    "J/AJ/157/62",       # Check (K2)
    "J/AJ/158/25",       # Check (K2)
    "J/MNRAS/495/4924",  # Check (K2)
    "J/ApJ/913/70",      # Gordon+ 2021 (K2 stellar rotation periods)
    "J/A+A/645/A42",     # Ilin+ 2021 (K2 flares?)
    "J/ApJS/255/17",     # Check
    "J/AJ/154/224",      # Check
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
    for cat in CURATED_CATALOGS:
        sc = fetch_schema(cat, f"schema_{cat.replace('/', '_')}")
        title = sc.get("title", "")
        if is_blind_excluded_text(title):
            print(f"[SKIP-BLIND] {cat:20s} | {title[:80]}")
            continue
        schemas[cat] = sc
        tlist = list(sc["tables"].keys())
        camp_hints = []
        for tn, td in sc["tables"].items():
            for col in td["columns"]:
                cn = col["name"]
                if re.search(r"camp|^c$|^k2c|^field$", cn, re.I) or "campaign" in col["desc"].lower():
                    camp_hints.append(f"{tn}:{cn}")
        print(f"[OK] {cat:20s} | tables={len(tlist):2d} | camp_cols={camp_hints[:4]} | {title[:70]}")

    out = {
        "schemas": schemas,
        "cumulative_bytes": http_client.cumulative_bytes(),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("cumulative_bytes:", out["cumulative_bytes"])


if __name__ == "__main__":
    main()
