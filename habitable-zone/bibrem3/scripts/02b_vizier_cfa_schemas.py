#!/usr/bin/env python3
"""
Step 2b: Fetch ONLY table names and column schemas (`-out.max=0`, ZERO data rows!)
from VizieR CfA mirror (vizier.cfa.harvard.edu) for our allowlisted static-safe
catalogs so we can construct strict per-table static column allowlists before
retrieving a single row of data.

Policy guards:
- Only vizier.cfa.harvard.edu
- `-out.max=0` strictly (zero data rows returned)
- Pace <= 1 req/s (1.2s between requests)
"""
import json
import os
import re
import time
import urllib.parse
import urllib.request

RAW_DIR = os.path.join("bibrem3", "raw")
VIZIER_CFA = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
HEADERS = {"User-Agent": "static-audit-bibrem3/1.0 (schema inspection only)"}

CATALOGS = [
    # Gaia / TIC / Astrometry / Wide Binaries / Field EBs & Variables
    "I/355/gaiadr3",
    "I/358/vclassre",
    "IV/39/tic82",
    "J/MNRAS/506/2269",
    "B/vsx/vsx",
    "J/AJ/151/68",
    # KOI & Planet catalogs (will allowlist ONLY non-timing static columns!)
    "J/ApJS/235/38",
    "J/ApJS/224/12",
    "J/ApJS/217/31",
    "J/ApJS/217/16",
    "J/ApJS/210/19",
    "J/ApJS/204/24",
    "J/ApJ/822/86",
    "J/MNRAS/504/5327",
    "J/MNRAS/465/2634",
    "J/AJ/155/94",
    "J/AJ/160/108",
    "J/AJ/159/280",
    "J/ApJ/866/99",
    "J/ApJS/218/26",
    "J/AJ/167/55",
    "J/AJ/168/92",
    # Ephemeris matching / Independent searches / Single transits
    "J/AJ/147/119",
    "J/MNRAS/429/2001",
    "J/A+A/555/A58",
    "J/AJ/152/206",
    "J/ApJ/822/2",
    "J/AJ/157/218",
    "J/AJ/157/248",
    "J/ApJ/815/127",
    "J/AJ/159/248",
    "J/AJ/159/124",
    # Rotation / Starlight modulations / Activity
    "J/ApJS/211/24",
    "J/ApJS/244/21",
    "J/ApJS/255/17",
    "J/ApJ/801/3",
    "J/ApJ/775/L11",
    "J/A+A/560/A4",
    "J/MNRAS/436/1883",
    "J/ApJ/952/131",
    "J/MNRAS/520/5283",
    # High-res imaging static summary limits & companion tables (NO images/obs dates!)
    "J/AJ/153/71",
    "J/AJ/153/66",
    "J/AJ/155/161",
    "J/AJ/156/83",
    "J/AJ/152/8",
]

total_bytes = 0
last_req = 0.0


def fetch_schema(cat: str):
    global total_bytes, last_req
    now = time.time()
    wait = 1.15 - (now - last_req)
    if wait > 0:
        time.sleep(wait)
    params = {
        "-source": cat,
        "-out.max": "0",
        "-out.all": "1",
    }
    url = VIZIER_CFA + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers=HEADERS)
    last_req = time.time()
    with urllib.request.urlopen(req, timeout=30) as resp:
        raw = resp.read()
        total_bytes += len(raw)
        return raw.decode("utf-8", errors="replace"), len(raw)


def parse_schema(tsv_text: str):
    tables = []
    cur = None
    for line in tsv_text.splitlines():
        if line.startswith("#Table"):
            if cur:
                tables.append(cur)
            cur = {"table_id": line.split("\t", 1)[-1].rstrip(":").strip(), "name": "", "title": "", "columns": []}
        elif cur is not None and line.startswith("#Name:"):
            cur["name"] = line.split(":", 1)[1].strip()
        elif cur is not None and line.startswith("#Title:"):
            cur["title"] = line.split(":", 1)[1].strip()
        elif cur is not None and line.startswith("#Column"):
            parts = line.split("\t")
            cname = parts[1].strip() if len(parts) > 1 else ""
            cdesc = parts[3].strip() if len(parts) > 3 else (parts[-1].strip() if parts else "")
            cur["columns"].append({"name": cname, "desc": cdesc})
    if cur:
        tables.append(cur)
    return tables


def main():
    out = {
        "endpoint": VIZIER_CFA,
        "policy": "Schema-only inspection (-out.max=0, zero data rows)",
        "catalogs": {},
        "total_bytes": 0,
    }
    for cat in CATALOGS:
        try:
            txt, nb = fetch_schema(cat)
            tabs = parse_schema(txt)
            out["catalogs"][cat] = {"bytes": nb, "tables": tabs}
            tnames = [f"{t['name']}({len(t['columns'])}c)" for t in tabs]
            print(f"{cat:20s}: {len(tabs)} tables -> {', '.join(tnames[:6])}")
        except Exception as e:
            out["catalogs"][cat] = {"error": str(e)}
            print(f"{cat:20s}: ERROR {e}")

    out["total_bytes"] = total_bytes
    out_path = os.path.join(RAW_DIR, "vizier_cfa_schemas.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path} ({total_bytes} bytes)")


if __name__ == "__main__":
    main()
