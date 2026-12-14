#!/usr/bin/env python3
"""Step 3a: Inspect exact VizieR CfA column schemas (-out.max=0) before querying static tables."""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import netutil

VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"

CATALOGS = [
    "I/355/gaiadr3",
    "I/355/paramp",
    "IV/34/epic",
    "IV/39/tic82",
    "II/246/out",
    "I/352/gedr3dis",
    "J/MNRAS/506/2269/catalog",
    "B/wds/wds",
    "J/A+A/657/A7/tablea1",
    "I/357/tbooc",
    "I/357/tbosb1",  # schema inspection only; will NOT query RV columns
    "I/357/tboeb",
    "I/357/tboas",
]


def parse_asu_schema(tsv_text: str):
    cols = []
    title = None
    table = None
    for line in tsv_text.splitlines():
        if line.startswith("#Title:"):
            title = line[7:].strip()
        elif line.startswith("#Table "):
            table = line.strip()
        elif line.startswith("#Column "):
            cols.append(line[8:].strip())
    return {"title": title, "table": table, "columns": cols}


def main():
    schemas = {}
    for cat in CATALOGS:
        r = netutil.fetch(
            VIZIER_ASU,
            params={"-source": cat, "-out.all": "1", "-out.max": "0"},
            purpose=f"schema:{cat}",
        )
        if r["ok"]:
            sc = parse_asu_schema(r["text"])
            schemas[cat] = {"ok": True, "n_cols": len(sc["columns"]), **sc}
        else:
            schemas[cat] = {"ok": False, "error": r["error"]}

    # Also check what tables exist in I/357 (Gaia DR3 NSS) and J/MNRAS/506/2269
    for cat_root in ["I/357", "J/MNRAS/506/2269", "J/A+A/657/A7"]:
        r = netutil.fetch(
            VIZIER_ASU,
            params={"-source": cat_root, "-out.max": "0"},
            purpose=f"schema_root:{cat_root}",
        )
        tables = []
        if r["ok"]:
            for line in r["text"].splitlines():
                if line.startswith("#Table ") or line.startswith("#RESOURCE="):
                    tables.append(line.strip())
        schemas[f"root:{cat_root}"] = {"ok": r["ok"], "tables": tables}

    (netutil.ROOT / "raw" / "03a_schemas.json").write_text(json.dumps(schemas, indent=2) + "\n")
    for k, v in schemas.items():
        if k.startswith("root:"):
            print(k, "->", v.get("tables"))
        else:
            col_names = [c.split()[0] for c in v.get("columns", [])]
            print(f"{k}: ok={v['ok']} n_cols={v.get('n_cols')} cols={col_names[:25]}")


if __name__ == "__main__":
    main()
