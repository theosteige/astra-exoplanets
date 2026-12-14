#!/usr/bin/env python3
"""Step 4a/5a: Inspect exact VizieR CfA schemas (-out.max=0, zero data rows) for all variability, rotation, cluster, binary, and K2 C5/C18 catalogs."""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import netutil
import vizier_cfa

CATALOGS = [
    # Deep optical + multiplicity
    "II/349/ps1",
    "J/MNRAS/506/2269",
    "J/A+A/657/A7",
    # Variability & EBs (all-sky non-K2)
    "B/vsx/vsx",
    "J/ApJS/249/18",    # ZTF Chen+ 2020
    "J/AJ/156/241",     # ATLAS Heinze+ 2018
    "J/ApJS/213/9",     # Catalina Drake+ 2014
    # K2 Rotation (verify campaign col & blindness)
    "J/A+A/635/A43",    # Reinhold & Hekker 2020
    "J/ApJ/842/83",     # Douglas+ 2017 Praesepe C5
    "J/ApJ/839/92",     # Rebull+ 2017 Praesepe C5
    # Open clusters (Gaia static)
    "J/A+A/673/A114",   # Hunt & Reffert 2023
    "J/A+A/686/A42",    # Hunt & Reffert 2024
    "J/A+A/640/A1",     # Cantat-Gaudin+ 2020
    "J/A+A/628/A66",    # Lodieu+ 2019 Praesepe
    "J/ApJ/869/9",      # Gao 2018 M67
    # K2 C5 / pre-C16 / C18 planet searches & M-dwarf catalogs (check schemas & blindness!)
    "J/MNRAS/461/3399", # Pope+ 2016 C5/C6
    "J/A+A/594/A100",   # Barros+ 2016 C1-C6
    "J/AJ/154/207",     # Dressing+ 2017 K2 M dwarfs
    "J/AJ/155/21",      # Petigura+ 2018 C5
    "J/AJ/155/136",     # Mayo+ 2018 C0-C10
    "J/ApJS/244/11",    # Kruse+ 2019 C0-C8
    "J/AJ/156/78",      # Livingston+ 2018
    "J/AJ/156/277",     # Livingston+ 2018 C1-C10
    "J/AJ/158/25",      # Dressing+ 2019 K2 M dwarfs
    "J/ApJS/247/28",    # Hardegree-Ullman+ 2020 K2 M dwarfs
    "J/MNRAS/499/5416", # Castro Gonzalez+ 2020
    "J/AJ/162/259",     # Zink+ 2021
    "J/AJ/160/153",     # Zink+ 2020
]

out = {}
for cat in CATALOGS:
    sc = vizier_cfa.inspect_asu_schema(cat)
    compact_tables = {}
    for tk, tv in sc.get("tables", {}).items():
        compact_tables[tv["name"]] = {
            "title": tv["title"],
            "columns": [c["name"] for c in tv["columns"]],
        }
    out[cat] = {
        "ok": sc["ok"],
        "title": sc["title"],
        "blind_hit": sc["blind_hit"],
        "tables": compact_tables,
        "error": sc.get("error"),
    }
    tnames = list(compact_tables.keys())
    print(f"{cat}: ok={sc['ok']} blind={sc['blind_hit']} title={sc['title']} tables={tnames}")

(netutil.ROOT / "raw" / "04a_all_schemas.json").write_text(json.dumps(out, indent=2) + "\n")
