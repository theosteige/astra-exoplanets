import json
import os
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone

SCHEMA_DIR = "./bib560/raw/vizier_schemas"
OUT_PATH = "./bib560/raw/vizier_gap_data.json"
PROV_PATH = "./bib560/provenance_vizier_gap.json"
USER_AGENT = "bib560-metadata-audit/1.0"

RA0 = 300.2061281
DEC0 = 45.0181591
CENTER = f"{RA0:.6f}+{DEC0:.6f}"

# Phase 1: Schema-only check on additional independent-search & KOI catalogs
NEW_CATS = [
    "J/ApJ/815/127",   # Wang+2015 Planet Hunters VIII
    "J/AJ/152/206",    # Uehara+2016 single transits
    "J/ApJ/831/64",    # Foreman-Mackey+2016 automated long-period
    "J/AJ/157/218",    # Kawahara & Masuda 2019
    "J/ApJ/926/120",   # Valizadegan+2022 ExoMiner
    "J/A+A/555/A58",   # Ofir & Dreizler 2013
    "J/MNRAS/429/2001",# Huang+2013
    "J/ApJS/224/12",   # Coughlin+2016 DR24 KOIs
    "J/ApJS/217/16",   # Rowe+2015 Q1-Q12 KOIs
    "J/ApJS/229/30",   # Mathur+2017 DR25 stellar
]

prov = []
last_t = 0.0

def rate_wait():
    global last_t
    wait = 1.15 - (time.time() - last_t)
    if wait > 0:
        time.sleep(wait)

def fetch_raw(url, params, meta):
    global last_t
    rate_wait()
    full_url = f"{url}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(full_url, headers={"User-Agent": USER_AGENT})
    rec = dict(meta)
    rec.update({
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "service": "vizier_cfa",
        "url": url,
        "params": params,
        "status": None,
        "bytes": 0,
        "error": None,
    })
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            raw = resp.read()
            rec["status"] = resp.status
            rec["bytes"] = len(raw)
        last_t = time.time()
        prov.append(rec)
        return raw, None
    except Exception as e:
        last_t = time.time()
        rec["error"] = str(e)
        prov.append(rec)
        return None, str(e)

def parse_asu_tsv(txt):
    lines = [ln for ln in txt.splitlines() if ln and not ln.startswith("#")]
    if len(lines) < 3:
        return [], []
    header = [c.strip() for c in lines[0].split("\t")]
    start_idx = 1
    for i in range(1, min(5, len(lines))):
        if set(lines[i].replace("\t", "").strip()) <= {"-"}:
            start_idx = i + 1
            break
    rows = []
    for ln in lines[start_idx:]:
        parts = [p.strip() for p in ln.split("\t")]
        if len(parts) == len(header):
            rows.append(dict(zip(header, parts)))
    return header, rows

schemas = {}
for cat in NEW_CATS:
    raw, err = fetch_raw(
        "https://vizier.cfa.harvard.edu/viz-bin/votable",
        {"-source": cat, "-out.max": "0", "-out.all": ""},
        {"mode": "schema_only", "catalog": cat},
    )
    if err or raw is None:
        schemas[cat] = {"error": err}
        continue
    root = ET.fromstring(raw)
    tables = []
    for t in root.findall(".//{*}TABLE"):
        tname = t.attrib.get("name", "")
        tdesc = (t.find("{*}DESCRIPTION").text or "").strip() if t.find("{*}DESCRIPTION") is not None else ""
        fields = [{"name": f.attrib.get("name", ""), "desc": (f.find("{*}DESCRIPTION").text or "").strip() if f.find("{*}DESCRIPTION") is not None else ""} for f in t.findall("{*}FIELD")]
        tables.append({"table": tname, "desc": tdesc, "cols": [f["name"] for f in fields], "fields": fields})
    with open(os.path.join(SCHEMA_DIR, f"{cat.replace('/', '_')}.json"), "w") as fp:
        json.dump({"catalog": cat, "tables": tables}, fp, indent=2)
    schemas[cat] = tables

# Phase 2: Query already-schema-verified tables with corrected IDs/cone + newly verified static/period-only tables
# Forbidden column substrings (case-insensitive) to guarantee no epoch/timing/TTV/RV/quarter leakage
FORBIDDEN_COL_EXACT = {"t0", "dt0", "T0", "BJD0", "e_BJD0", "MJD", "Date", "Time0", "Time1", "tn", "TTVn", "e_TTVn", "Nttv", "Q", "SC", "LC", "RV", "e_RV", "Tmid", "e_Tmid", "Epoch", "e_Epoch"}

results = {"schemas_new": {c: ([{"table": t["table"], "desc": t["desc"][:100], "cols": t["cols"]} for t in v] if isinstance(v, list) else v) for c, v in schemas.items()}, "data": {}}

fixed_queries = [
    ("morton2016_t3", "J/ApJ/822/86/table3", {"-c": CENTER, "-c.rs": "15"}, ["_r", "KOI", "Kepler", "Per", "Rp", "Fp", "Teff", "R*", "M*"]),
    ("morton2016_t5", "J/ApJ/822/86/table5", {"KIC": "8845205"}, ["KIC", "KOI", "Np", "M*", "R*", "Teff", "logg", "[Fe/H]", "Dist"]),
    ("morton2016_t6_exact", "J/ApJ/822/86/table6", {"KOI": "K00463.01"}, ["KOI", "HZ", "Per", "dsec", "PrEB", "PrEB2", "PrHEB", "PrHEB2", "PrBEB", "PrBEB2", "Prboxy", "Prlong", "fp", "FPP", "e_FPP"]),
    ("morton2016_t6_num", "J/ApJ/822/86/table6", {"KOI": "463.01"}, ["KOI", "HZ", "Per", "dsec", "PrEB", "PrEB2", "PrHEB", "PrHEB2", "PrBEB", "PrBEB2", "fp", "FPP", "e_FPP"]),
    ("swift2015_t4_fpp", "J/ApJS/218/26/table4", {"KOI": "~*463*"}, ["KOI", "f_KOI", "FPP", "f_FPP", "P", "fps", "fpv"]),
    ("kraus2016_t2_nrm", "J/AJ/152/8/table2", {"KOI": "463"}, ["KOI", "I/PSF", "Iml", "L15", "L20", "L30", "L40-160"]),
    ("dr25_kic_safe", "J/ApJS/235/38/kic", {"KIC": "8845205"}, ["KIC", "PapVII", "M17", "Ninv", "Nscr", "HZ", "FP"]),
    ("dr25_t1_inv", "J/ApJS/235/38/table1", {"KIC": "8845205"}, ["KIC", "Pl", "Per", "MES", "Disp"]),
    ("dr25_t2_scr", "J/ApJS/235/38/table2", {"KIC": "8845205"}, ["KIC", "Pl", "Per", "MES", "Disp"]),
]

# Also automatically query KIC=8845205 (and KIC=8845251 via 60" cone) on any newly discovered safe static/period-only tables
for cat, tlist in schemas.items():
    if not isinstance(tlist, list):
        continue
    for t in tlist:
        tname = t["table"]
        tdesc = t["desc"].lower()
        cols = t["cols"]
        # Reject any time-series / TTV / transit-time / epoch-list table
        if any(bad in tdesc for bad in ["ttv", "timing", "light curve", "time series", "individual transit", "spectrum", "radial veloc"]):
            continue
        safe_cols = [c for c in cols if c not in FORBIDDEN_COL_EXACT and not any(b in c.lower() for b in ["bjd", "mjd", "t0", "epoch", "ttv", "rv", "radvel", "time", "date", "tmid", "quarter"])]
        if not safe_cols:
            continue
        # Only pick compact allowlist (<= 14 cols)
        allow = safe_cols[:14]
        if "KIC" in cols:
            fixed_queries.append((f"new_{tname.replace('/','_')}_8845205", tname, {"KIC": "8845205"}, allow))
            fixed_queries.append((f"new_{tname.replace('/','_')}_8845251", tname, {"KIC": "8845251"}, allow))
        elif any(c in cols for c in ("_RA", "RAJ2000", "RA_ICRS")):
            fixed_queries.append((f"new_{tname.replace('/','_')}_cone15", tname, {"-c": CENTER, "-c.rs": "15"}, ["_r"] + allow[:12]))

for key, source, extra_params, allowlist in fixed_queries:
    params = {"-source": source, "-out": ",".join(allowlist)}
    params.update(extra_params)
    raw, err = fetch_raw(
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
        params,
        {"mode": "allowlisted_data", "key": key, "source": source, "allowlisted_columns": allowlist, "schema_checked_first": True},
    )
    if err or raw is None:
        results["data"][key] = {"source": source, "error": err, "rows": []}
    else:
        hdr, rows = parse_asu_tsv(raw.decode("utf-8", errors="replace"))
        results["data"][key] = {"source": source, "header": hdr, "rows": rows}

with open(OUT_PATH, "w") as fp:
    json.dump(results, fp, indent=2)
with open(PROV_PATH, "w") as fp:
    json.dump(prov, fp, indent=2)

print(f"Gap check done: {len(prov)} requests, bytes={sum(p['bytes'] for p in prov)}")
print("\n=== NEW SCHEMAS ===")
for cat, v in results["schemas_new"].items():
    if isinstance(v, list) and v:
        for t in v:
            print(f"  {t['table']} ({len(t['cols'])} cols): {t['desc']}")
    else:
        print(f"  {cat}: {v}")

print("\n=== NON-EMPTY DATA HITS ===")
for k, v in results["data"].items():
    if v.get("error"):
        print(f"  ERR {k}: {v['error']}")
    elif v.get("rows"):
        print(f"  HIT {k} ({v['source']}): {len(v['rows'])} rows")
        for r in v["rows"]:
            print("     ", r)
