#!/usr/bin/env python3
"""Step 5: CfA VizieR detailed verification —
  - ReadMe / column flag definitions for Petigura+22 (SB2/CXM/prov), Ziegler+17 (Q/SpType),
    Coughlin+14 (table list), Santos+21 (flag2/KCat), Thompson+18 (DR25 KOI tables).
  - Exact target rows in Mathur+17 DR25 stellar (1.802 R_sun provenance!), Huber+14 Q1-Q16,
    Berger+20 GKSPC table1 & table2, Morton+16 FPP table, Armstrong+21, Gaia DR3 paramp.
  - Double-check single-transit & independent-search catalogs by KIC/KOI (in case of missing coords).

Strictly vizier.cfa.harvard.edu only. No RV, TTV, transit lists, time series, images, or TESS.
"""
import json
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

OUT_DIR = Path("./bib1492/raw")
OUT_DIR.mkdir(parents=True, exist_ok=True)

ALLOWED_HOSTS = {"vizier.cfa.harvard.edu"}
VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
VIZIER_META = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
USER_AGENT = "bib1492-static-audit/1.0 (paced single-worker)"

RA0 = 288.59712428133
DEC0 = 41.03644654033
COORD = f"{RA0:.8f}+{DEC0:.8f}"
KIC_ID = "5780930"
GAIA_DR3_ID = "2102111102390564864"


def parse_asu_tsv(text: str) -> dict:
    tables = {}
    cur_table = None
    tbl_idx = 0
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith("#Table ") or line.startswith("#TABLE="):
            cur_table = line.split("=", 1)[1].strip() if "=" in line else line[7:].strip().split()[0]
        elif line.startswith("#Name:"):
            cur_table = line.split(":", 1)[1].strip()
        elif not line.startswith("#") and line.strip():
            cols = [c.strip() for c in line.split("\t")]
            units = []
            if i + 1 < len(lines) and not lines[i + 1].startswith("#"):
                units = [u.strip() for u in lines[i + 1].split("\t")]
            j = i + 2
            if j < len(lines) and set(lines[j].replace("\t", "").strip()) <= {"-", " "}:
                j += 1
            rows = []
            while j < len(lines) and lines[j].strip() and not lines[j].startswith("#"):
                vals = [v.strip() for v in lines[j].split("\t")]
                if len(vals) < len(cols):
                    vals += [""] * (len(cols) - len(vals))
                row = {}
                for c, v in zip(cols, vals):
                    low = c.lower()
                    if any(b in low for b in ("rv", "radvel", "vrad", "vbroad", "grvs")):
                        continue
                    row[c] = v
                rows.append(row)
                j += 1
            safe_cols = [c for c in cols if not any(b in c.lower() for b in ("rv", "radvel", "vrad", "vbroad", "grvs"))]
            tkey = cur_table if cur_table and cur_table not in tables else f"{cur_table or 'table'}_{tbl_idx}"
            tbl_idx += 1
            tables[tkey] = {"columns": safe_cols, "units": units, "rows": rows}
            cur_table = None
            i = j
            continue
        i += 1
    return tables


def viz_query(params: dict, label: str, receipts: list) -> dict:
    qs = urllib.parse.urlencode(params, doseq=True)
    url = f"{VIZIER_ASU}?{qs}"
    assert urllib.parse.urlparse(url).hostname in ALLOWED_HOSTS
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    t0 = time.time()
    ts = datetime.now(timezone.utc).isoformat()
    try:
        with urllib.request.urlopen(req, timeout=45) as resp:
            status = resp.status
            raw = resp.read().decode("utf-8", errors="replace")
    except Exception as e:
        receipts.append({"label": label, "url": url, "timestamp_utc": ts, "error": str(e)})
        time.sleep(0.5)
        return {"error": str(e), "tables": {}, "comments": []}
    elapsed = round(time.time() - t0, 3)
    tables = parse_asu_tsv(raw)
    comments = [ln for ln in raw.splitlines() if ln.startswith("#Column") or ln.startswith("#Table") or ln.startswith("#Title")]
    nrows = sum(len(t["rows"]) for t in tables.values())
    receipts.append({
        "label": label,
        "url": url,
        "timestamp_utc": ts,
        "http_status": status,
        "elapsed_s": elapsed,
        "ntables": len(tables),
        "nrows": nrows,
    })
    time.sleep(0.45)
    return {"tables": tables, "comments": comments}


def fetch_readme(cat: str, label: str, receipts: list) -> str:
    url = f"https://vizier.cfa.harvard.edu/ftp/cats/{cat}/ReadMe"
    assert urllib.parse.urlparse(url).hostname in ALLOWED_HOSTS
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    t0 = time.time()
    ts = datetime.now(timezone.utc).isoformat()
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            status = resp.status
            raw = resp.read().decode("utf-8", errors="replace")
    except Exception as e:
        receipts.append({"label": label, "url": url, "timestamp_utc": ts, "error": str(e)})
        time.sleep(0.45)
        return f"ERROR: {e}"
    receipts.append({
        "label": label,
        "url": url,
        "timestamp_utc": ts,
        "http_status": status,
        "elapsed_s": round(time.time() - t0, 3),
        "bytes": len(raw),
    })
    time.sleep(0.45)
    return raw


def row_matches_target(row: dict) -> bool:
    for v in row.values():
        s = str(v).strip()
        if s in ("5780930", "005780930", "3412", "3412.01", "03412.01", "K03412", "K03412.01", "KOI-3412", "KOI-3412.01", "Kepler-1492", "Kepler-1492 b", "Kepler-1492b", GAIA_DR3_ID):
            return True
        if "5780930" in s or "3412" in s or "1492" in s:
            return True
    return False


def main():
    receipts = []
    out = {"tables": {}, "readmes": {}}

    # 1. Fetch VizieR ReadMes for key flag verification
    for cat in [
        "J/AJ/163/179",   # Petigura+ 2022 CKS X (SB2, CXM, prov, Samp)
        "J/AJ/153/66",    # Ziegler+ 2017 Robo-AO III (Q, SpType, companion tables)
        "J/AJ/147/119",   # Coughlin+ 2014 ephemeris matching (table list)
        "J/ApJS/255/17",  # Santos+ 2021 rotation (flag2, KCat)
        "J/ApJS/229/30",  # Mathur+ 2017 DR25 stellar (table names & provenance codes)
        "J/ApJS/235/38",  # Thompson+ 2018 DR25 KOI (table names)
        "J/ApJ/822/86",   # Morton+ 2016 Vespa FPP (table names)
        "J/AJ/159/280",   # Berger+ 2020 GKSPC (table names)
    ]:
        txt = fetch_readme(cat, f"readme_{cat}", receipts)
        # Keep compact excerpts (first 12 KB max per ReadMe) to stay well under 15 MB
        out["readmes"][cat] = txt[:15000]
        print(f"  ReadMe {cat:16s}: {len(txt)} chars")

    # 2. Targeted VizieR queries for exact rows
    queries = [
        ("mathur2017_cone5", {"-source": "J/ApJS/229/30", "-c": COORD, "-c.rs": "5", "-out.max": "10"}),
        ("huber2014_cone5", {"-source": "J/ApJS/211/2", "-c": COORD, "-c.rs": "5", "-out.max": "10"}),
        ("berger2020_cone5", {"-source": "J/AJ/159/280", "-c": COORD, "-c.rs": "5", "-out.max": "10"}),
        ("thompson2018_kic_all", {"-source": "J/ApJS/235/38", "KIC": KIC_ID, "-out.max": "10"}),
        ("thompson2018_koi_all", {"-source": "J/ApJS/235/38", "KOI": "*3412*", "-out.max": "10"}),
        ("mullally2015_cone5", {"-source": "J/ApJS/217/31", "-c": COORD, "-c.rs": "5", "-out.max": "10"}),
        ("burke2014_cone5", {"-source": "J/ApJS/210/19", "-c": COORD, "-c.rs": "5", "-out.max": "10"}),
        ("batalha2013_cone5", {"-source": "J/ApJS/204/24", "-c": COORD, "-c.rs": "5", "-out.max": "10"}),
        ("morton2016_koi_all", {"-source": "J/ApJ/822/86", "KOI": "*3412*", "-out.max": "10"}),
        ("armstrong2021_koi", {"-source": "J/MNRAS/504/5327", "KOI": "*3412*", "-out.max": "10"}),
        ("armstrong2021_kic", {"-source": "J/MNRAS/504/5327", "KIC": KIC_ID, "-out.max": "10"}),
        ("valizadegan2022_kic", {"-source": "J/ApJ/926/120", "KIC": KIC_ID, "-out.max": "10"}),
        ("shallue2018_kic", {"-source": "J/AJ/155/94", "KIC": KIC_ID, "-out.max": "10"}),
        ("kunimoto2020_kic", {"-source": "J/AJ/159/248", "KIC": KIC_ID, "-out.max": "10"}),
        ("uehara2016_kic", {"-source": "J/ApJ/822/2", "KIC": KIC_ID, "-out.max": "10"}),
        ("kawahara2019_kic", {"-source": "J/AJ/157/248", "KIC": KIC_ID, "-out.max": "10"}),
        ("herman2019_kic", {"-source": "J/AJ/157/218", "KIC": KIC_ID, "-out.max": "10"}),
        ("foremanmackey2016_kic", {"-source": "J/ApJ/831/64", "KIC": KIC_ID, "-out.max": "10"}),
        ("wang2015_ph8_kic", {"-source": "J/ApJ/815/127", "KIC": KIC_ID, "-out.max": "10"}),
        ("gaiadr3_paramp_src", {"-source": "I/355/paramp", "Source": GAIA_DR3_ID, "-out.max": "5"}),
    ]

    for key, qparams in queries:
        res = viz_query(qparams, f"viz_{key}", receipts)
        if "-c" not in qparams:
            for tname, td in list(res.get("tables", {}).items()):
                td["rows"] = [r for r in td["rows"] if row_matches_target(r)]
                if not td["rows"]:
                    del res["tables"][tname]
        out["tables"][key] = res
        nrows = sum(len(t["rows"]) for t in res.get("tables", {}).values())
        if nrows > 0 or res.get("error"):
            print(f"  *** {key:26s}: {nrows} row(s) in {list(res.get('tables', {}).keys())} {res.get('error','')[:80]}")
        else:
            print(f"      {key:26s}: 0")

    payload = {"receipts": receipts, "data": out}
    out_path = OUT_DIR / "step5_vizier_details.json"
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved {out_path} ({out_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
