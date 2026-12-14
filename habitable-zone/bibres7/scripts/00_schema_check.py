#!/usr/bin/env python3
"""
Step 0: Zero-row CfA VizieR schema inspection (-meta.all) for all multi-campaign K2
and Gaia DR3 VizieR tables so every subsequent query filters strictly server-side
for Campaign 5 and Campaign 18 ONLY (zero C16 rows, zero RV/spectra/epoch columns).

Strict compliance:
- Writes strictly inside ./bibres7
- Zero data rows fetched (-meta.all)
- Zero arxiv.org, ESA TAP, MAST, ExoFOP
- Single-threaded, no bytecode
"""
import json
import os
import re
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bibres7/data", exist_ok=True)

BLOCKED_HOSTS = ("arxiv.org", "gea.esac.esa.int", "mast.stsci.edu", "exofop.ipac.caltech.edu")

CATALOGS_TO_INSPECT = [
    # Multi-campaign K2 catalogs to verify exact server-side campaign filter columns
    "J/AJ/162/259/table1",   # Zink+21 Scaling K2 IV PCs
    "J/AJ/163/244",          # Christiansen+22 Scaling K2 V
    "J/ApJS/247/28",         # Hardegree-Ullman+20 K2 stellar params + Np
    "J/AJ/170/183",          # Hardegree-Ullman+25 Scaling K2 VIII
    "J/AJ/157/169/table1",   # Dattilo+19
    "J/AJ/157/169/table3",   # Dattilo+19
    "J/AJ/157/84",           # LaCourse+19 single transits
    "J/MNRAS/523/3069",      # Incha+23 VSG single transits
    "J/A+A/635/A43/table2",  # Reinhold & Hekker 2020
    "J/ApJ/921/167",         # Rampalli+21 Praesepe rotation (check for C16 cols!)
    "J/A+A/642/A121",        # Castro-Gonzalez+20
    "J/A+A/645/A42",         # Ilin+21 K2 flares
    "J/PSJ/2/152",           # Adams+21 USP
    "J/AJ/159/187",          # Dholakia+20 non-consecutive K2
    "J/MNRAS/508/195",       # de Leon+21 C18
    "J/MNRAS/509/1075",      # Castro-Gonzalez+22 K2-OjOS
    "J/AJ/158/87",           # Dressing+19 K2 M dwarfs (verify campaign range!)
    "J/ApJ/879/100",         # Douglas+19 Praesepe (verify campaign range!)
    "J/ApJS/257/46",         # Godoy-Rivera+21 (verify campaign range!)
    "J/ApJS/268/30",         # Long+23 (verify campaign range!)
    "J/A+A/711/A67",         # Pancino+26
    # Gaia DR3 static tables on CfA VizieR (replaces ESA TAP)
    "I/355/gaiadr3",
    "I/357/tbooc",
    "I/357/tboeb",
    "I/357/acc",
    "I/357/vim",
    "I/358/vclassre",
    "I/358/veb",
    "I/358/vpt",
    "I/358/vrm",
    "I/358/vst",
]


def fetch_text(url, timeout=15):
    low = url.lower()
    if any(b in low for b in BLOCKED_HOSTS):
        return 0, f"BLOCKED: {url}"
    req = urllib.request.Request(url, headers={"User-Agent": "bibres7-audit/1.0 (c16-blind; schema-only)"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status, r.read(2_000_000).decode("utf-8", errors="replace")
    except Exception as e:
        return 0, str(e)


def inspect_catalog(cat):
    url = f"https://vizier.cfa.harvard.edu/viz-bin/votable?-source={urllib.parse.quote(cat)}&-meta.all"
    st, txt = fetch_text(url)
    tables = []
    if st == 200:
        for rm in re.finditer(r'<RESOURCE[^>]*name="([^"]+)"[^>]*>(.*?)</RESOURCE>', txt, re.S):
            rdesc_m = re.search(r'<DESCRIPTION>(.*?)</DESCRIPTION>', rm.group(2), re.S)
            rdesc = re.sub(r"\s+", " ", rdesc_m.group(1)).strip()[:180] if rdesc_m else ""
            for tm in re.finditer(r'<TABLE\s+name="([^"]+)"[^>]*>(.*?)</TABLE>', rm.group(2), re.S):
                tname = tm.group(1)
                tbody = tm.group(2)
                fields = []
                for fm in re.finditer(r'<FIELD\s+name="([^"]+)"([^>]*)>(.*?)</FIELD>', tbody, re.S):
                    fname = fm.group(1)
                    fbody = fm.group(3)
                    dm = re.search(r'<DESCRIPTION>(.*?)</DESCRIPTION>', fbody, re.S)
                    fdesc = re.sub(r"\s+", " ", dm.group(1)).strip()[:120] if dm else ""
                    fields.append({"name": fname, "desc": fdesc})
                tables.append({
                    "table": tname,
                    "resource_desc": rdesc,
                    "n_fields": len(fields),
                    "fields": fields,
                })
    return {"catalog": cat, "status": st, "tables": tables}


def main():
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "Zero-row schema inspection (-meta.all); strictly no C16 data fetched",
        "catalogs": {},
    }
    for cat in CATALOGS_TO_INSPECT:
        info = inspect_catalog(cat)
        out["catalogs"][cat] = info
        print(f"=== {cat} (st={info['status']}, n_tables={len(info['tables'])}) ===", flush=True)
        for tb in info["tables"]:
            camp_cols = [
                f"{f['name']}: {f['desc'][:55]}"
                for f in tb["fields"]
                if re.search(r"camp|c16|c5|c18|^c$|k2c|prot|p16|p5|p18|muti|flag|np|epic|source", f["name"], re.I)
                or re.search(r"campaign|c16|c5|c18", f["desc"], re.I)
            ]
            print(f"  {tb['table']} ({tb['n_fields']} cols) | {tb['resource_desc'][:100]}", flush=True)
            if camp_cols:
                print(f"    key cols: {camp_cols[:10]}", flush=True)
            else:
                print(f"    all cols: {[f['name'] for f in tb['fields'][:15]]}", flush=True)

    with open("bibres7/data/00_schema_check.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nWrote bibres7/data/00_schema_check.json", flush=True)


if __name__ == "__main__":
    main()
