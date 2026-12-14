import json
import os
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone

SCHEMA_DIR = "./bib560/raw/vizier_schemas"
PROV_PATH = "./bib560/provenance_vizier_schemas.json"
USER_AGENT = "bib560-metadata-audit/1.0"

CATALOGS = [
    "I/355/gaiadr3",
    "I/357",
    "I/358/vclassre",
    "V/133/kic",
    "IV/39/tic82",
    "J/MNRAS/506/2269",
    "J/AJ/159/280",
    "J/ApJ/866/99",
    "J/ApJ/807/45",
    "J/ApJS/213/5",
    "J/AJ/153/71",
    "J/AJ/153/66",
    "J/AJ/155/161",
    "J/AJ/156/83",
    "J/AJ/148/78",
    "J/AJ/152/8",
    "J/ApJ/791/35",
    "J/ApJS/211/24",
    "J/ApJ/775/L11",
    "J/ApJS/244/21",
    "J/A+A/560/A4",
    "J/ApJ/801/3",
    "J/ApJS/241/29",
    "J/AJ/151/68",
    "B/vsx/vsx",
    "J/ApJ/822/86",
    "J/ApJS/235/38",
    "J/AJ/159/248",
    "J/AJ/160/108",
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
    ts = datetime.now(timezone.utc).isoformat()
    rec = {
        "timestamp_utc": ts,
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
            {"table": t["table"], "desc": t["description"][:120], "cols": [f["name"] for f in t["fields"]]}
            for t in tables
        ]
    except Exception as e:
        last_t = time.time()
        rec["error"] = str(e)
        summary[cat] = {"error": str(e)}
    provenance.append(rec)

with open(PROV_PATH, "w") as fp:
    json.dump(provenance, fp, indent=2)

with open("./bib560/raw/vizier_schema_summary.json", "w") as fp:
    json.dump(summary, fp, indent=2)

total_bytes = sum(p["bytes"] for p in provenance)
print(f"Checked {len(CATALOGS)} catalogs, total bytes={total_bytes}")
for cat, val in summary.items():
    if isinstance(val, dict) and "error" in val:
        print(f"ERR {cat}: {val['error']}")
    else:
        for t in val:
            print(f"OK  {t['table']} ({len(t['cols'])} cols): {t['desc'][:80]}")
