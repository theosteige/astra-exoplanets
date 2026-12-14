#!/usr/bin/env python3
"""Helper for CfA VizieR ReadMe schema inspection and strictly-scoped ASU-TSV queries."""
from __future__ import annotations

import re
from typing import Any, Dict, List, Optional, Sequence

import netutil

VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
VIZIER_README_BASE = "https://vizier.cfa.harvard.edu/ftp/cats"


def fetch_readme(catalog: str, purpose: str = "") -> Dict[str, Any]:
    """Fetch VizieR ReadMe for a catalog (e.g. 'I/355' or 'J/MNRAS/506/2269') without fetching any data rows."""
    cat = catalog.strip("/")
    url = f"{VIZIER_README_BASE}/{cat}/ReadMe"
    r = netutil.fetch(url, purpose=purpose or f"readme:{cat}")
    if not r["ok"]:
        return {"ok": False, "catalog": cat, "error": r["error"], "tables": {}, "blind_hit": None}
    text = r["text"]
    blind_hit = netutil.is_blind_excluded_text(text)

    # Parse Byte-by-byte Description sections
    tables: Dict[str, List[Dict[str, str]]] = {}
    cur_table: Optional[str] = None
    for line in text.splitlines():
        m = re.match(r"^Byte-by-byte Description of file:\s*(\S+)", line)
        if m:
            cur_table = m.group(1)
            tables[cur_table] = []
            continue
        if cur_table is not None:
            if line.startswith("====") or line.startswith("Acknowledgements:"):
                cur_table = None
                continue
            # Typical line: "   1-  9  I9     ---     EPIC      EPIC identifier"
            cm = re.match(r"^\s*\d+(?:-\s*\d+)?\s+\S+\s+\S+\s+(\S+)\s+(.*)$", line)
            if cm:
                label = cm.group(1).strip()
                desc = cm.group(2).strip()
                if label not in ("Label", "---", "Bytes"):
                    tables[cur_table].append({"label": label, "desc": desc})

    # Extract title (first non-empty line)
    first_line = next((ln.strip() for ln in text.splitlines() if ln.strip()), "")
    return {
        "ok": True,
        "catalog": cat,
        "title": first_line,
        "blind_hit": blind_hit,
        "tables": tables,
        "bytes": r["bytes"],
        "sha256": r["sha256"],
        "url": r["url"],
    }


def parse_asu_tsv(tsv_text: str) -> Dict[str, List[Dict[str, str]]]:
    """Parse CfA VizieR asu-tsv output into {table_name: [row_dicts]}."""
    result: Dict[str, List[Dict[str, str]]] = {}
    cur_table = "default"
    header: Optional[List[str]] = None
    skip_units = 0

    for line in tsv_text.splitlines():
        if line.startswith("#Table "):
            # e.g. "#Table I/355/gaiadr3:"
            parts = line.split()
            if len(parts) >= 2:
                cur_table = parts[1].rstrip(":")
            header = None
            skip_units = 0
            continue
        if line.startswith("#") or not line.strip():
            continue
        if header is None:
            header = [c.strip() for c in line.split("\t")]
            skip_units = 2  # next 2 lines are units and dashes
            result.setdefault(cur_table, [])
            continue
        if skip_units > 0:
            skip_units -= 1
            continue
        vals = [v.strip() for v in line.split("\t")]
        if len(vals) < len(header):
            vals += [""] * (len(header) - len(vals))
        row = dict(zip(header, vals))
        result[cur_table].append(row)
    return result


def inspect_asu_schema(source: str, purpose: str = "") -> Dict[str, Any]:
    """Inspect VizieR table and column metadata via ASU-TSV with -out.max=0 (ZERO data rows fetched)."""
    r = netutil.fetch(
        VIZIER_ASU,
        params={"-source": source, "-c": "0+0", "-c.rs": "0.01", "-out.all": "1", "-out.max": "0"},
        purpose=purpose or f"asu_schema:{source}",
    )
    if not r["ok"]:
        return {"ok": False, "source": source, "error": r["error"], "title": None, "tables": {}, "blind_hit": None}
    text = r["text"]
    cat_title = None
    tables: Dict[str, Dict[str, Any]] = {}
    cur_t = None
    for line in text.splitlines():
        if line.startswith("#Title:") and cur_t is None:
            cat_title = line[7:].strip()
        elif line.startswith("#Table"):
            cur_t = line.split()[-1].rstrip(":")
            tables[cur_t] = {"name": cur_t, "title": "", "columns": []}
        elif line.startswith("#Name:") and cur_t is not None:
            tables[cur_t]["name"] = line[6:].strip()
        elif line.startswith("#Title:") and cur_t is not None:
            tables[cur_t]["title"] = line[7:].strip()
        elif line.startswith("#Column") and cur_t is not None:
            parts = line.split("\t")
            col = parts[1].strip() if len(parts) > 1 else ""
            desc = parts[3].strip() if len(parts) > 3 else ""
            if col and col not in ("_r", "recno"):
                tables[cur_t]["columns"].append({"name": col, "desc": desc})
    # Check blindness on catalog title & table titles
    meta_text = " ".join([cat_title or ""] + [t["title"] for t in tables.values()])
    blind_hit = netutil.is_blind_excluded_text(meta_text)
    return {
        "ok": True,
        "source": source,
        "title": cat_title,
        "blind_hit": blind_hit,
        "tables": tables,
        "bytes": r["bytes"],
        "url": r["url"],
    }


def query_asu(
    source: str,
    *,
    out_cols: Sequence[str],
    ra: Optional[float] = None,
    dec: Optional[float] = None,
    radius_arcsec: Optional[float] = None,
    filters: Optional[Dict[str, str]] = None,
    out_max: int = 500,
    purpose: str = "",
) -> Dict[str, Any]:
    """Run a strictly-column-scoped CfA VizieR ASU-TSV query."""
    params: Dict[str, Any] = {
        "-source": source,
        "-out": ",".join(out_cols),
        "-out.max": str(out_max),
    }
    if ra is not None and dec is not None:
        sign = "+" if dec >= 0 else ""
        params["-c"] = f"{ra:.8f}{sign}{dec:.8f}"
        if radius_arcsec is not None:
            params["-c.rs"] = f"{radius_arcsec}"
        params["-out.add"] = "_r"
    if filters:
        for k, v in filters.items():
            params[k] = v

    r = netutil.fetch(VIZIER_ASU, params=params, purpose=purpose or f"vizier:{source}")
    if not r["ok"]:
        return {"ok": False, "error": r["error"], "tables": {}, "rows": [], "url": r["url"]}
    tables = parse_asu_tsv(r["text"])
    rows: List[Dict[str, str]] = []
    for trows in tables.values():
        rows.extend(trows)
    return {
        "ok": True,
        "error": None,
        "tables": tables,
        "rows": rows,
        "n_rows": len(rows),
        "url": r["url"],
        "bytes": r["bytes"],
        "sha256": r["sha256"],
    }
