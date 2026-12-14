#!/usr/bin/env python3
"""04_nea_vizier_k2_surveys.py
1. NASA Exoplanet Archive TAP audit (already saved in 04_nea_audit.json; also verify k2targets exact row)
2. Unfiltered VizieR ALL (~25,000+ tables) within 5" of J2000 AND 5" of 2017.5 (covers 3.3" PM shift cleanly!)
3. VizieR keyword cones (120") across K2, exoplanet transit, eclipsing, variable, TESS, Praesepe
4. Direct targeted + exact-EPIC ID scans of 38+ K2 C5/C16/C18, Praesepe, M-dwarf, single-transit, EB, & TESS VizieR tables
   + full-table ephemeris/ID verification for Yu+2018 (C16), Castro Gonzalez+2020/2022, Kruse+2019, Barros+2016,
     Dattilo+2019, LaCourse+2019, Incha+2023, Zink+2020/2021, Rizzuto+2017/2018, Libralato+2016.
STRICT POLICY: Metadata & catalog tables ONLY. Zero flux, light curve, pixel, image, or RV downloads.
"""
import json
import ssl
import subprocess
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

RA_J2000 = 130.14646388708
DEC_J2000 = 18.79694060201
RA_2017 = 130.14671082072243
DEC_2017 = 18.796492301973693
EPIC_ID = "211904757"
TIC_ID = "175264879"
GAIA_ID = "660995883467817472"
NEIGHBOR_EPICS = ["211905604", "211906187", "211906801"]

OUT_DIR = Path("./bib211/data")
OUT_DIR.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "k2-biblio-audit/1.0 (metadata-only bibliographic check)"}
CTX = ssl.create_default_context()
VIZ_BASE = "https://vizier.cfa.harvard.edu/viz-bin"

def http_get(url, timeout=90, use_curl=False):
    if use_curl:
        cp = subprocess.run(["curl", "-fsSL", "--max-time", str(timeout), "-A", HEADERS["User-Agent"], url], capture_output=True, text=True)
        if cp.returncode != 0:
            raise RuntimeError(f"curl rc={cp.returncode}: {cp.stderr[:200]}")
        return cp.stdout
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
        return r.read().decode("utf-8", errors="replace")

def parse_votable(xml_text):
    root = ET.fromstring(xml_text)
    cats = []
    for res_elem in root.iter():
        if res_elem.tag.endswith("RESOURCE") and res_elem.attrib.get("type") == "results":
            res_name = res_elem.attrib.get("name", "")
            res_desc = ""
            for child in res_elem:
                if child.tag.endswith("DESCRIPTION") and child.text:
                    res_desc = child.text.strip()
                elif child.tag.endswith("TABLE"):
                    t_name = child.attrib.get("name", "")
                    t_desc = ""
                    fields = []
                    rows_data = []
                    for tchild in child:
                        if tchild.tag.endswith("DESCRIPTION") and tchild.text:
                            t_desc = tchild.text.strip()
                        elif tchild.tag.endswith("FIELD"):
                            fields.append(tchild.attrib.get("name", ""))
                        elif tchild.tag.endswith("DATA"):
                            for tr in tchild.iter():
                                if tr.tag.endswith("TR"):
                                    vals = [td.text or "" for td in tr if td.tag.endswith("TD")]
                                    rows_data.append(dict(zip(fields, vals)))
                    if rows_data:
                        cats.append({
                            "resource": res_name, "resource_desc": res_desc,
                            "table": t_name, "table_desc": t_desc,
                            "nrows": len(rows_data), "rows": rows_data,
                        })
    return cats

def audit_vizier_all_5arcsec():
    print("[1/3] Querying ALL ~25,000+ VizieR tables within 5\" of J2000 & 2017.5...")
    merged = {}
    for label, ra, dec in [("j2000", RA_J2000, DEC_J2000), ("ep2017_5", RA_2017, DEC_2017)]:
        url = f"{VIZ_BASE}/votable?-c={ra}%20{dec}&-c.rs=5&-out.max=3"
        try:
            xml_txt = http_get(url, timeout=180, use_curl=True)
            (OUT_DIR / f"04_vizier_all_5arcsec_{label}.vot.xml").write_text(xml_txt)
            cats = parse_votable(xml_txt)
            print(f"  VizieR all 5\" ({label}): {len(cats)} tables")
            for c in cats:
                if c["table"] not in merged:
                    merged[c["table"]] = c
        except Exception as e:
            print(f"  VizieR all 5\" ({label}) ERR: {e}")
    all_cats = list(merged.values())
    (OUT_DIR / "04_vizier_all_5arcsec_parsed.json").write_text(json.dumps(all_cats, indent=2))
    print(f"  TOTAL UNIQUE VizieR tables within 5\" (union J2000 + 2017.5): {len(all_cats)}")
    for c in all_cats:
        print(f"    [{c['table']}] ({c['nrows']} rows) - {c['table_desc'][:95]}")

def audit_vizier_keywords():
    print("\n[2/3] Querying VizieR keyword cones (120\") for K2/transit/eclipsing/variable/TESS/Praesepe...")
    out = {}
    for label, words in [
        ("k2", "K2"),
        ("exoplanet_transit", "exoplanet transit"),
        ("eclipsing", "eclipsing"),
        ("variable", "variable"),
        ("tess", "TESS"),
        ("praesepe", "Praesepe"),
    ]:
        try:
            url = f"{VIZ_BASE}/votable?-words={urllib.parse.quote(words)}&-c={RA_J2000}%20{DEC_J2000}&-c.rs=120&-out.max=8"
            cats = parse_votable(http_get(url, timeout=120, use_curl=True))
            out[label] = cats
            print(f"  Keyword '{words}' (120\"): {len(cats)} matching tables")
            for c in cats[:15]:
                print(f"    [{c['table']}] ({c['nrows']} rows) - {c['table_desc'][:90]}")
        except Exception as e:
            out[label] = {"error": str(e)}
            print(f"  Keyword '{words}' ERR: {e}")
    (OUT_DIR / "04_vizier_keywords_120arcsec.json").write_text(json.dumps(out, indent=2))

def audit_k2_surveys_vizier():
    print("\n[3/3] Targeted cone + exact-EPIC ID scans of K2 C5/C16/C18, Praesepe, M-dwarf, single-transit, EB & TESS catalogs...")
    cone_cats = [
        ("J/ApJS/224/2", "Huber+2016 K2 EPIC stellar properties (positive control)", 120),
        ("J/MNRAS/461/3399", "Pope+2016 K2 C5-C6 planet candidates (K2SC)", 120),
        ("J/A+A/594/A100", "Barros+2016 K2 C1-C6 planet & EB candidates", 120),
        ("J/AJ/154/207", "Dressing+2017 K2 C1-C8 M-dwarf candidates", 120),
        ("J/AJ/155/21", "Petigura+2018 K2 C5-C8 planet candidates", 120),
        ("J/AJ/155/136", "Mayo+2018 K2 C0-C10 planet candidates", 120),
        ("J/AJ/156/277", "Livingston+2018 K2 C5-C8 validated & candidates", 120),
        ("J/AJ/156/78", "Yu+2018 K2 C16 candidates, EBs & variables", 120),
        ("J/ApJS/244/11", "Kruse+2019 K2 C0-C8 candidates & EBs (EVEREST)", 120),
        ("J/AJ/158/25", "Dressing+2019 K2 M-dwarf characterization", 120),
        ("J/AJ/157/169", "Dattilo+2019 AstroNet-K2 candidates & TCEs", 120),
        ("J/AJ/157/84", "LaCourse+2019 K2 single transit candidates", 120),
        ("J/MNRAS/457/2273", "Osborn+2016 K2 single transits", 120),
        ("J/MNRAS/523/3069", "Incha+2023 K2 Visual Survey Group single transits", 120),
        ("J/AJ/159/154", "Zink+2020 Scaling K2 II (C5 sample & candidates)", 120),
        ("J/AJ/160/153", "Zink+2020 Scaling K2 III (C5 completeness)", 120),
        ("J/AJ/162/259", "Zink+2021 Scaling K2 IV (C1-C18 uniform catalog)", 120),
        ("J/AJ/163/244", "Christiansen+2022 Scaling K2 V (C2-C18)", 120),
        ("J/A+A/642/A121", "Castro Gonzalez+2020 K2 C12-C18 candidates", 120),
        ("J/MNRAS/509/1075", "Castro Gonzalez+2022 K2-OjOS (C5/C16/C18)", 120),
        ("J/AJ/161/231", "Adams+2021 K2 USP candidates", 120),
        ("J/AJ/159/211", "Cloutier & Menou 2020 K2 M-dwarf planets", 120),
        ("J/AJ/158/81", "Hardegree-Ullman+2019 K2 M-dwarf", 120),
        ("J/ApJS/247/28", "Hardegree-Ullman+2020 K2 LAMOST/M-dwarf", 120),
        ("J/AJ/165/267", "Hardegree-Ullman+2023 nearby M-dwarf binarity", 120),
        ("J/A+A/657/A7", "Kervella+2022 Hipparcos-Gaia CPM companions", 120),
        ("J/AJ/154/224", "Rizzuto+2017 K2 C5 Praesepe/Hyades Notch search", 120),
        ("J/AJ/156/195", "Rizzuto+2018 K2 C16 Praesepe planet search", 120),
        ("J/AJ/153/64", "Mann+2017 K2 C5 Praesepe planets", 120),
        ("J/MNRAS/463/1780", "Libralato+2016 K2 C5 M35/Praesepe variables/transits", 120),
        ("J/MNRAS/498/2778", "del Ser+2020 TFAW Survey I", 120),
        ("J/MNRAS/518/669", "del Ser+2022 TFAW Survey II", 120),
        ("J/MNRAS/452/3561", "Kirk+2016 Kepler/K2 EBs VI", 120),
        ("J/ApJS/258/16", "Prsa+2022 TESS EBs", 180),
        ("J/ApJS/254/39", "Guerrero+2021 TOIs", 180),
        ("J/ApJS/259/33", "Kunimoto+2022 TESS Faint-Star Search", 180),
        ("J/ApJ/926/191", "Zinn+2022 K2 GAP DR3", 120),
        ("J/A+A/692/A115", "Martin+2024 Pristine DR1", 120),
    ]
    cone_res = {}
    for cid, label, rad in cone_cats:
        u = f"{VIZ_BASE}/votable?-source={urllib.parse.quote(cid)}&-c={RA_J2000}%20{DEC_J2000}&-c.rs={rad}&-out.max=20"
        try:
            cats = parse_votable(http_get(u, timeout=45, use_curl=True))
            tot = sum(c["nrows"] for c in cats)
            cone_res[cid] = {"label": label, "rad": rad, "total_rows": tot, "tables": cats}
            if tot > 0:
                print(f"  CONE HIT [{cid}] ({label}): {tot} rows")
                for c in cats:
                    for r in c["rows"][:2]:
                        print(f"      -> [{c['table']}] {json.dumps(r)[:220]}")
        except Exception as e:
            cone_res[cid] = {"label": label, "rad": rad, "error": str(e)}

    # Exact-EPIC ID queries (for target AND 3 observed neighbor EPICs)
    id_tables = [
        ("J/AJ/162/259/table1", "Zink+2021 Scaling K2 IV planet candidates", "EPIC"),
        ("J/AJ/162/259/table2", "Zink+2021 Scaling K2 IV searched K2 stellar sample (C1-C18)", "EPIC"),
        ("J/AJ/159/154/table1", "Zink+2020 Scaling K2 II C5 candidates", "EPIC"),
        ("J/AJ/159/154/table2", "Zink+2020 Scaling K2 II C5 searched sample", "EPIC"),
        ("J/AJ/157/169/table1", "Dattilo+2019 AstroNet-K2 candidates", "EPIC"),
        ("J/AJ/157/169/table3", "Dattilo+2019 AstroNet-K2 28,029 TCEs", "EPIC"),
        ("J/AJ/156/78/table1", "Yu+2018 K2 C16 candidates", "EPIC"),
        ("J/AJ/156/78/table2", "Yu+2018 K2 C16 EBs", "EPIC"),
        ("J/AJ/156/78/table3", "Yu+2018 K2 C16 variables", "EPIC"),
        ("J/A+A/642/A121/tablea1", "Castro Gonzalez+2020 K2 C12-C18 candidates", "EPIC"),
        ("J/MNRAS/509/1075/table2", "Castro Gonzalez+2022 K2-OjOS", "EPIC"),
        ("J/ApJS/244/11/table7", "Kruse+2019 K2 C0-C8 PCs", "EPIC"),
        ("J/ApJS/244/11/table9", "Kruse+2019 K2 C0-C8 EBs", "EPIC"),
        ("J/A+A/594/A100/table3", "Barros+2016 K2 C1-C6 PCs", "EPIC"),
        ("J/A+A/594/A100/table5", "Barros+2016 K2 C1-C6 EBs", "EPIC"),
        ("J/AJ/155/21/table1", "Petigura+2018 K2 C5-C8 PCs", "EPIC"),
        ("J/AJ/155/136/table1", "Mayo+2018 K2 C0-C10 PCs", "EPIC"),
        ("J/AJ/156/277/table1", "Livingston+2018 K2 C5-C8", "EPIC"),
        ("J/AJ/157/84/table1", "LaCourse+2019 K2 single transits", "EPIC"),
        ("J/MNRAS/523/3069/table1", "Incha+2023 K2 single transits", "EPIC"),
        ("J/ApJS/247/28/table1", "Hardegree-Ullman+2020 K2 M-dwarf sample", "EPIC"),
        ("J/A+A/635/A43/table2", "Reinhold & Hekker 2020 K2 rotation", "EPIC"),
        ("J/AJ/161/231/table1", "Adams+2021 K2 USP", "EPIC"),
    ]
    all_epics = [EPIC_ID] + NEIGHBOR_EPICS
    id_res = {}
    for tbl, desc, col in id_tables:
        id_res[tbl] = {"desc": desc, "hits": {}}
        for eid in all_epics:
            u = f"{VIZ_BASE}/asu-tsv?-source={urllib.parse.quote(tbl)}&{col}={eid}&-out.max=20"
            try:
                txt = http_get(u, timeout=30, use_curl=True)
                lines = [ln for ln in txt.splitlines() if ln and not ln.startswith("#")]
                dlines = [ln for ln in lines[3:] if ln.strip() and not set(ln.strip()) <= set("- \t")] if len(lines) > 3 else []
                exact_hits = [ln for ln in dlines if eid in ln]
                if exact_hits:
                    id_res[tbl]["header"] = lines[0] if lines else ""
                    id_res[tbl]["hits"][eid] = exact_hits[:10]
                    tag = "TARGET" if eid == EPIC_ID else "NEIGHBOR"
                    print(f"  *** EXACT ID HIT ({tag} {eid}) [{tbl}] ({desc}): {len(exact_hits)} rows!")
                    for h in exact_hits[:4]:
                        print(f"      -> {h[:250]}")
            except Exception as e:
                id_res[tbl][f"err_{eid}"] = str(e)

    (OUT_DIR / "04_vizier_k2_surveys.json").write_text(json.dumps({"cone": cone_res, "exact_id": id_res}, indent=2))

def main():
    audit_vizier_all_5arcsec()
    audit_vizier_keywords()
    audit_k2_surveys_vizier()
    print("\nStep 4 complete.")

if __name__ == "__main__":
    main()
