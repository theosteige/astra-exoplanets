#!/usr/bin/env python3
"""Step 3a: Fetch VizieR CfA ReadMe files to verify exact table names, column names, and blindness."""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import netutil
import vizier_cfa

CATALOGS = [
    "I/355",
    "IV/34",
    "IV/39",
    "II/246",
    "I/352",
    "J/MNRAS/506/2269",
    "B/wds",
    "I/357",
    "J/A+A/657/A7",
    "I/358",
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

(netutil.ROOT / "raw" / "03a_readmes.json").write_text(json.dumps(out, indent=2) + "\n")
