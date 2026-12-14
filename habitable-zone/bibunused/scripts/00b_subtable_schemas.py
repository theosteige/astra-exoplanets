#!/usr/bin/env python3
"""
Step 0b: Discover exact VizieR subtable names (-meta) and inspect column schemas (-meta.all)
with ZERO data rows fetched for all multi-table K2 / TESS / Binary / Cluster / Gaia catalogs.

Strict compliance:
- Zero data rows fetched (-meta / -meta.all)
- Single-threaded, no bytecode, writes strictly under ./bibunused
- Zero ESA TAP, ExoFOP, MAST, arxiv.org, OpenAlex
"""
import json
import os
import re
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bibunused/data", exist_ok=True)
BLOCKED_HOSTS = ("arxiv.org", "gea.esac.esa.int", "mast.stsci.edu", "exofop.ipac.caltech.edu", "openalex.org")

MULTI_TABLE_CATS = [
    "J/ApJS/222/14",    # Vanderburg+2016 K2 C0-C3
    "J/ApJS/226/7",     # Crossfield+2016 K2 C0-C4
    "J/A+A/594/A100",   # Barros+2016 K2 C1-C6
    "J/AJ/152/47",      # Adams+2016 K2 USP C0-C5
    "J/AJ/154/207",     # Dressing+2017 K2 M-dwarfs C0-C8
    "J/AJ/155/21",      # Petigura+2018 K2 C0-C10
    "J/AJ/155/136",     # Mayo+2018 K2 C0-C10
    "J/AJ/156/277",     # Livingston+2018 K2 C0-C10
    "J/ApJS/244/11",    # Kruse+2019 K2 C0-C8
    "J/AJ/157/169",     # Dattilo+2019 K2 C12
    "J/AJ/158/87",      # Dressing+2019 K2 M-dwarfs
    "J/A+A/625/A31",    # Heller+2019 K2 TLS
    "J/ApJS/247/28",    # Hardegree-Ullman+2020 K2
    "J/AJ/163/244",     # Christiansen+2022 Scaling K2 V
    "J/PSJ/2/152",      # Adams+2021 K2 USP
    "J/MNRAS/509/1075", # Castro-Gonzalez+2022 K2-OjOS
    "J/AJ/170/183",     # Hardegree-Ullman+2025 Scaling K2 VIII
    "J/A+A/645/A42",    # Ilin+2021 K2 flares
    "J/MNRAS/456/2260", # Armstrong+2016 K2 var C0-C4
    "J/MNRAS/452/3561", # LaCourse+2015 K2 EBs
    "J/AJ/170/287",     # ExoMiner++
    "J/MNRAS/506/2269", # El-Badry+2021 wide binaries
    "J/A+A/673/A114",   # Hunt & Reffert 2023 clusters
    "J/ApJ/836/167",    # Dressing+2017 K2 M-dwarfs
    "J/AJ/155/127",     # Hirano+2018 K2 M-dwarfs
    "J/ApJ/910/110",    # Gordon+2021 K2 rotation
    "J/ApJS/257/46",    # Godoy-Rivera+2021
    "J/ApJS/268/30",    # Long+2023
    "J/A+A/711/A67",    # Pancino+2026
]


def fetch(url, timeout=16):
    if any(b in url.lower() for b in BLOCKED_HOSTS):
        return 0, "BLOCKED"
    req = urllib.request.Request(url, headers={"User-Agent": "bibunused-audit/1.0 (zero-row-schema)"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status, r.read(2_000_000).decode("utf-8", errors="replace")
    except Exception as e:
        return 0, str(e)


def main():
    out = {"generated_utc": datetime.now(timezone.utc).isoformat(), "catalogs": {}}
    for cat in MULTI_TABLE_CATS:
        st, xml = fetch(f"https://vizier.cfa.harvard.edu/viz-bin/votable?-source={urllib.parse.quote(cat)}&-meta")
        subtables = []
        if st == 200:
            for rm in re.finditer(r'<RESOURCE[^>]*name="([^"]+)"[^>]*>(.*?)</RESOURCE>', xml, re.S):
                rname = rm.group(1)
                rbody = rm.group(2)
                dm = re.search(r'<DESCRIPTION>(.*?)</DESCRIPTION>', rbody, re.S)
                rdesc = re.sub(r"\s+", " ", dm.group(1)).strip()[:160] if dm else ""
                st2, xml2 = fetch(f"https://vizier.cfa.harvard.edu/viz-bin/votable?-source={urllib.parse.quote(rname)}&-meta.all")
                fields = []
                if st2 == 200:
                    for fm in re.finditer(r'<FIELD\s+name="([^"]+)"[^>]*>(.*?)</FIELD>', xml2, re.S):
                        fname = fm.group(1)
                        dm2 = re.search(r'<DESCRIPTION>(.*?)</DESCRIPTION>', fm.group(2), re.S)
                        fdesc = re.sub(r"\s+", " ", dm2.group(1)).strip()[:100] if dm2 else ""
                        fields.append({"name": fname, "desc": fdesc})
                subtables.append({"table": rname, "desc": rdesc, "n_fields": len(fields), "fields": fields})
                time.sleep(0.03)
        out["catalogs"][cat] = {"status": st, "n_subtables": len(subtables), "subtables": subtables}
        print(f"=== {cat} ({len(subtables)} tables) ===", flush=True)
        for s in subtables:
            cols = [f["name"] for f in s["fields"] if f["name"] != "recno"]
            camp = [f["name"] for f in s["fields"] if re.search(r"camp|^c$|k2c", f["name"], re.I) or "campaign" in f["desc"].lower()]
            ep = [f["name"] for f in s["fields"] if re.search(r"^t0$|^t_0$|^tc$|epoch|bjd|bkjd|hjd|mjd|btjd|time|sector|rv\b|vrad", f["name"], re.I) or re.search(r"\b(epoch|bjd|bkjd|hjd|mjd|btjd|mid-transit|sector|radial velocity)\b", f["desc"], re.I)]
            print(f"  {s['table']} ({len(cols)} cols) camp={camp} ep/sec/rv={ep} | {s['desc'][:70]}", flush=True)
            print(f"    cols={cols[:16]}", flush=True)

    out_path = "bibunused/data/00b_subtable_schemas.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path} ({os.path.getsize(out_path)} bytes)", flush=True)


if __name__ == "__main__":
    main()
