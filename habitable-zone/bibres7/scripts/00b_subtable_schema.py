#!/usr/bin/env python3
"""
Step 0b: Discover exact VizieR subtable names (-meta) and inspect column schemas (-meta.all)
with ZERO data rows fetched.
"""
import json
import re
import urllib.parse
import urllib.request
from datetime import datetime, timezone

BLOCKED_HOSTS = ("arxiv.org", "gea.esac.esa.int", "mast.stsci.edu", "exofop.ipac.caltech.edu")

MULTI_CATS = [
    "J/AJ/163/244",      # Christiansen+22 Scaling K2 V
    "J/ApJS/247/28",     # Hardegree-Ullman+20
    "J/AJ/170/183",      # Hardegree-Ullman+25
    "J/AJ/157/84",       # LaCourse+19 single transits
    "J/MNRAS/523/3069",  # Incha+23 VSG single transits
    "J/ApJ/921/167",     # Rampalli+21 Praesepe rotation
    "J/A+A/645/A42",     # Ilin+21 K2 flares
    "J/PSJ/2/152",       # Adams+21 USP
    "J/MNRAS/508/195",   # de Leon+21 C18
    "J/MNRAS/509/1075",  # Castro-Gonzalez+22 K2-OjOS
    "J/AJ/158/87",       # Dressing+19
    "J/ApJ/839/92",      # Rebull+17
    "J/ApJ/842/83",      # Douglas+17
    "J/ApJ/879/100",     # Douglas+19
    "J/ApJS/257/46",     # Godoy-Rivera+21
    "J/ApJS/268/30",     # Long+23
    "J/A+A/711/A67",     # Pancino+26
    "J/AJ/170/287",      # ExoMiner++ TESS
    "I/357",             # Gaia DR3 NSS tables
    "I/358",             # Gaia DR3 Variability tables
]


def fetch(url):
    if any(b in url.lower() for b in BLOCKED_HOSTS):
        return 0, "BLOCKED"
    req = urllib.request.Request(url, headers={"User-Agent": "bibres7-audit/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=15) as r:
            return r.status, r.read(2_000_000).decode("utf-8", errors="replace")
    except Exception as e:
        return 0, str(e)


def main():
    out = {"generated_utc": datetime.now(timezone.utc).isoformat(), "catalogs": {}}
    for cat in MULTI_CATS:
        # First list subtables via -meta
        st, xml = fetch(f"https://vizier.cfa.harvard.edu/viz-bin/votable?-source={urllib.parse.quote(cat)}&-meta")
        subtables = []
        for rm in re.finditer(r'<RESOURCE[^>]*name="([^"]+)"[^>]*>(.*?)</RESOURCE>', xml, re.S):
            rname = rm.group(1)
            rbody = rm.group(2)
            dm = re.search(r'<DESCRIPTION>(.*?)</DESCRIPTION>', rbody, re.S)
            rdesc = re.sub(r"\s+", " ", dm.group(1)).strip()[:160] if dm else ""
            # Fetch -meta.all for this exact subtable (skip SB1/SB2/RV/epoch tables in I/357 and I/358!)
            if cat in ("I/357", "I/358") and not any(
                rname.endswith(s) for s in ("/tbooc", "/tboeb", "/acc", "/vim", "/vclassre", "/veb", "/vpt", "/vrm", "/vst", "/vtrans", "/vpltr", "/nssacc", "/nssvim")
            ):
                subtables.append({"table": rname, "desc": rdesc, "skipped_meta_all": True})
                continue
            st2, xml2 = fetch(f"https://vizier.cfa.harvard.edu/viz-bin/votable?-source={urllib.parse.quote(rname)}&-meta.all")
            fields = []
            for fm in re.finditer(r'<FIELD\s+name="([^"]+)"[^>]*>(.*?)</FIELD>', xml2, re.S):
                fname = fm.group(1)
                dm2 = re.search(r'<DESCRIPTION>(.*?)</DESCRIPTION>', fm.group(2), re.S)
                fdesc = re.sub(r"\s+", " ", dm2.group(1)).strip()[:100] if dm2 else ""
                fields.append({"name": fname, "desc": fdesc})
            subtables.append({"table": rname, "desc": rdesc, "n_fields": len(fields), "fields": fields})
        out["catalogs"][cat] = {"status": st, "subtables": subtables}
        print(f"=== {cat} ({len(subtables)} tables) ===", flush=True)
        for s in subtables:
            if s.get("skipped_meta_all"):
                print(f"  [list] {s['table']} | {s['desc'][:80]}", flush=True)
            else:
                cols = [f"{f['name']}" for f in s["fields"] if f["name"] != "recno"]
                camp_info = [
                    f"{f['name']}({f['desc'][:40]})"
                    for f in s["fields"]
                    if re.search(r"camp|c16|c5|c18|^c$|k2c|prot|p5|p16|p18|bin|np|per", f["name"], re.I)
                    or re.search(r"campaign|c16|c5|c18", f["desc"], re.I)
                ]
                print(f"  {s['table']} ({len(cols)} cols) | {s['desc'][:85]}", flush=True)
                print(f"    cols={cols[:16]}", flush=True)
                if camp_info:
                    print(f"    camp/key={camp_info[:10]}", flush=True)

    with open("bibres7/data/00b_subtable_schema.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nWrote bibres7/data/00b_subtable_schema.json", flush=True)


if __name__ == "__main__":
    main()
