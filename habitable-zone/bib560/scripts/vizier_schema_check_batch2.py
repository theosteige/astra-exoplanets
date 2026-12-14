import json
import os
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone

SCHEMA_DIR = "./bib560/raw/vizier_schemas"
PROV_PATH = "./bib560/provenance_vizier_schemas_b2.json"
USER_AGENT = "bib560-metadata-audit/1.0"

# Batch 2 catalogs discovered from SIMBAD bibliography (+ schema-only check on TTV paper table descriptions, ZERO row fetches for TTV tables!)
CATALOGS = [
    "J/ApJ/835/75",      # Janes 2017 wide binary rotation periods
    "J/AJ/153/267",      # Mann+2017 gold standard M dwarfs + KOI-463A/B
    "J/MNRAS/527/3183",  # Michel & Mugrauer 2024 Gaia companions
    "J/MNRAS/490/5088",  # Mugrauer 2019 Gaia DR2 companions
    "J/AJ/147/119",      # Coughlin+2014 ephemeris matching contamination
    "J/A+A/566/A103",    # Lillo-Box+2014 high-res imaging
    "J/AJ/154/264",      # Torres+2017 BLENDER validation
    "J/MNRAS/520/5283",  # Gaidos+2023 TIME table rotation/ages
    "J/ApJ/954/L50",     # Engle & Guinan 2023 M dwarf rotation-age
    "J/ApJ/952/131",     # Mathur+2023 S_ph magnetic activity
    "J/ApJ/975/109",     # Wanderley+2024 M dwarf magnetic fields
    "J/AJ/162/98",       # 2021 disk echoes / flares
    "J/AJ/167/20",       # 2024 anomalous transits
    "J/MNRAS/504/5327",  # Armstrong+2021 ML validation
    "J/ApJS/234/9",      # Ofir+2018 (SCHEMA-ONLY! NEVER FETCH ROWS!)
    "J/ApJ/807/170",     # Holczer+2015 (SCHEMA-ONLY! NEVER FETCH ROWS!)
    "J/AJ/157/171",      # Kane+2019 (SCHEMA-ONLY! NEVER FETCH ROWS!)
    "J/other/RAA/19.41", # Gajdos+2019 (SCHEMA-ONLY! NEVER FETCH ROWS!)
    "J/MNRAS/505/1293",  # Shahaf+2021 TDV (SCHEMA-ONLY! NEVER FETCH ROWS!)
    "J/AJ/159/248",      # Kunimoto+2020 independent Kepler search
    "J/AJ/159/124",      # Check alternate Kunimoto bibcode if needed
    "J/AJ/148/78",       # Dressing+2014 AO imaging cool KOIs
    "J/ApJS/218/26",     # Swift+2015 cool KOIs VIII
    "J/ApJ/784/28",      # Kipping+2014 HEK IV exomoons
    "J/AJ/172/121",      # 2026AJ 172 121 M dwarf metallicity
]

provenance = []
summary = {}
last_t = 0.0

for cat in CATALOGS:
    wait = 1.15 - (time.time() - last_t)
    if wait > 0:
        time.sleep(wait)
    url = "https://vizier.cfa.harvard.edu/viz-bin/votable"
    params = {"-source": cat, "-out.max": "0", "-out.all": ""}
    full_url = f"{url}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(full_url, headers={"User-Agent": USER_AGENT})
    rec = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "service": "vizier_cfa",
        "catalog": cat,
        "url": url,
        "params": params,
        "mode": "schema_only",
        "status": None,
        "bytes": 0,
        "error": None,
    }
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            raw = resp.read()
            rec["status"] = resp.status
            rec["bytes"] = len(raw)
        last_t = time.time()
        root = ET.fromstring(raw)
        tables = []
        for t in root.findall(".//{*}TABLE"):
            tname = t.attrib.get("name", "")
            tdesc_el = t.find("{*}DESCRIPTION")
            tdesc = (tdesc_el.text or "").strip() if tdesc_el is not None else ""
            fields = []
            for f in t.findall("{*}FIELD"):
                fdesc_el = f.find("{*}DESCRIPTION")
                fields.append({
                    "name": f.attrib.get("name", ""),
                    "ucd": f.attrib.get("ucd", ""),
                    "unit": f.attrib.get("unit", ""),
                    "datatype": f.attrib.get("datatype", ""),
                    "description": (fdesc_el.text or "").strip() if fdesc_el is not None else "",
                })
            tables.append({"table": tname, "description": tdesc, "n_fields": len(fields), "fields": fields})
        safe = cat.replace("/", "_")
        with open(os.path.join(SCHEMA_DIR, f"{safe}.json"), "w") as fp:
            json.dump({"catalog": cat, "tables": tables}, fp, indent=2)
        summary[cat] = [
            {"table": t["table"], "desc": t["description"][:140], "cols": [f["name"] for f in t["fields"]]}
            for t in tables
        ]
    except Exception as e:
        last_t = time.time()
        rec["error"] = str(e)
        summary[cat] = {"error": str(e)}
    provenance.append(rec)

with open(PROV_PATH, "w") as fp:
    json.dump(provenance, fp, indent=2)
with open("./bib560/raw/vizier_schema_summary_b2.json", "w") as fp:
    json.dump(summary, fp, indent=2)

print(f"Batch 2 checked {len(CATALOGS)} catalogs, bytes={sum(p['bytes'] for p in provenance)}")
for cat, val in summary.items():
    if isinstance(val, dict) and "error" in val:
        print(f"ERR {cat}: {val['error']}")
    elif not val:
        print(f"NONE {cat}: 0 tables in VizieR")
    else:
        for t in val:
            print(f"OK  {t['table']} ({len(t['cols'])} cols): {t['desc'][:95]}")
