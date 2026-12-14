#!/usr/bin/env python3
"""Step 4a: Inspect CfA VizieR ReadMe schemas for variability, EB, rotation, cluster, and deep optical catalogs."""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import netutil
import vizier_cfa

CATALOGS = [
    # Deep static optical
    "II/349",           # Pan-STARRS DR1
    # All-sky variability / EBs (non-K2, non-TESS)
    "B/vsx",            # AAVSO VSX
    "II/366",           # ASAS-SN variable stars
    "J/ApJS/249/18",    # ZTF periodic variables (Chen+ 2020)
    "J/AJ/156/241",     # ATLAS variable stars (Heinze+ 2018)
    "J/ApJS/213/9",     # Catalina Surveys periodic variables (Drake+ 2014)
    # K2 rotation / variability (will verify campaign column & blindness!)
    "J/A+A/635/A43",    # Reinhold & Hekker 2020 K2 rotation
    "J/ApJ/842/83",     # Douglas+ 2017 Praesepe K2 C5 rotation
    "J/ApJ/839/92",     # Rebull+ 2017 Praesepe K2 C5 rotation
    # Open clusters (Gaia static astrometry)
    "J/A+A/673/A114",   # Hunt & Reffert 2023 Gaia DR3 clusters
    "J/A+A/686/A42",    # Hunt & Reffert 2024
    "J/A+A/640/A1",     # Cantat-Gaudin+ 2020
    "J/A+A/628/A66",    # Lodieu+ 2019 Praesepe
    "J/ApJ/869/9",      # Gao 2018 M67
]

out = {}
for cat in CATALOGS:
    rm = vizier_cfa.fetch_readme(cat)
    summary = {
        "ok": rm["ok"],
        "title": rm.get("title"),
        "blind_hit": rm.get("blind_hit"),
        "tables": {t: [c["label"] for c in cols] for t, cols in rm.get("tables", {}).items()},
        "error": rm.get("error"),
    }
    out[cat] = summary
    print(f"{cat}: ok={summary['ok']} blind_hit={summary['blind_hit']} tables={list(summary['tables'].keys())}")

(netutil.ROOT / "raw" / "04a_readmes.json").write_text(json.dumps(out, indent=2) + "\n")
