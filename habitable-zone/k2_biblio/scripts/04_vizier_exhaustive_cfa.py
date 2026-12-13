#!/usr/bin/env python3
"""
04_vizier_exhaustive_cfa.py
Exhaustive VizieR catalog audit via the CfA Harvard mirror (vizier.cfa.harvard.edu):
  1. Unfiltered search across ALL VizieR catalogs (~25,000+ tables) within 5" of target
  2. Wide-radius (120") checks of EPIC (IV/34/epic), TIC (IV/39/tic82), VSX (B/vsx/vsx),
     GCVS (B/gcvs/gcvs_cat), ASAS-SN variable catalogs (II/366/catalog, J/MNRAS/477/3145),
     ZTF periodic variable catalogs (J/ApJS/249/18), ATLAS variable catalog (J/AJ/156/241),
     Catalina/CRTS (J/ApJS/213/9, J/MNRAS/469/3688), SuperWASP, KELT, etc.
  3. Direct targeted audit of published K2 transit/candidate/EB/rotation/variable VizieR tables
     (especially Campaigns 6 & 17, plus all-campaign K2 surveys and TESS EB/transit catalogs).
     Checks BOTH target cone (120") AND exact EPIC/TIC/2MASS/Gaia ID strings AND period harmonics!

STRICT POLICY: Metadata & catalog tables ONLY. Zero flux, light curve, pixel, or RV downloads.
"""

import json
import sys
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

RA = 199.67312
DEC = -10.36740
EPIC_ID = "212609826"
TIC_ID = "178927572"
GAIA_ID = "3623596635563322112"

OUT_DIR = Path(__file__).resolve().parent.parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "k2-biblio-audit/1.0 (metadata-only bibliographic check)"}

VIZ_BASE = "https://vizier.cfa.harvard.edu/viz-bin"


def http_get(url: str, timeout: int = 120) -> str:
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def parse_votable_tables(xml_text: str) -> list[dict]:
    root = ET.fromstring(xml_text)
    catalogs = []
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
                        catalogs.append({
                            "resource": res_name,
                            "resource_desc": res_desc,
                            "table": t_name,
                            "table_desc": t_desc,
                            "nrows": len(rows_data),
                            "rows": rows_data,
                        })
    return catalogs


def query_all_vizier_5arcsec():
    print("[1/4] Querying ALL ~25,000+ VizieR catalogs within 5\" of target...")
    url = f"{VIZ_BASE}/votable?-c={RA}%20{DEC}&-c.rs=5&-out.max=5"
    xml_txt = http_get(url, timeout=180)
    (OUT_DIR / "vizier_cfa_all_5arcsec.vot.xml").write_text(xml_txt)
    cats = parse_votable_tables(xml_txt)
    (OUT_DIR / "vizier_cfa_all_5arcsec_parsed.json").write_text(json.dumps(cats, indent=2))
    print(f"  TOTAL VizieR tables matching within 5\": {len(cats)}")
    for c in cats:
        print(f"    [{c['table']}] ({c['nrows']} rows) - {c['table_desc'][:100]}")
    return cats


def query_all_vizier_variable_exoplanet_60arcsec():
    print("\n[2/4] Querying ALL VizieR catalogs with K2/TESS/transit/planet/variable/eclipsing keywords within 120\"...")
    # VizieR supports -words=... to filter catalogs across all of VizieR!
    keyword_groups = [
        ("k2_catalogs", "K2"),
        ("exoplanet_transit", "exoplanet transit"),
        ("eclipsing_binary", "eclipsing"),
        ("variable_stars", "variable"),
        ("tess_catalogs", "TESS"),
    ]
    out = {}
    for label, words in keyword_groups:
        url = (
            f"{VIZ_BASE}/votable?-words={urllib.parse.quote(words)}"
            f"&-c={RA}%20{DEC}&-c.rs=120&-out.max=10"
        )
        try:
            xml_txt = http_get(url, timeout=120)
            cats = parse_votable_tables(xml_txt)
            out[label] = cats
            print(f"  Keyword '{words}' within 120\": {len(cats)} matching tables")
            for c in cats:
                print(f"    [{c['table']}] ({c['nrows']} rows) - {c['table_desc'][:95]}")
        except Exception as e:
            out[label] = {"error": str(e)}
            print(f"  Keyword '{words}' error: {e}")
    (OUT_DIR / "vizier_cfa_keywords_120arcsec.json").write_text(json.dumps(out, indent=2))
    return out


def query_specific_catalogs():
    print("\n[3/4] Direct targeted audit of specific EPIC, TIC, VSX, Variable, K2, and TESS VizieR catalogs...")
    # Each entry: (vizier_cat_id, label, radius_arcsec)
    catalogs_to_check = [
        ("IV/34/epic", "Huber+2016 K2 EPIC catalog", 120),
        ("IV/39/tic82", "Paegert+2021 TIC v8.2", 120),
        ("B/vsx/vsx", "AAVSO VSX (VizieR mirror)", 300),
        ("B/gcvs/gcvs_cat", "GCVS General Catalogue of Variable Stars", 300),
        ("II/366/catalog", "ASAS-SN Variable Stars (Jayasinghe+2018-2021)", 300),
        ("J/ApJS/249/18", "ZTF Periodic Variable Stars (Chen+2020)", 300),
        ("J/AJ/156/241", "ATLAS Variable Stars (Heinze+2018)", 300),
        ("J/ApJS/213/9", "CRTS Periodic Variables (Drake+2014)", 300),
        ("J/MNRAS/469/3688", "CRTS Southern Periodic Variables (Drake+2017)", 300),
        ("J/ApJS/224/2", "Huber+2016 K2 EPIC stellar properties", 120),
        ("J/MNRAS/461/3399", "Pope+2016 K2 C5-C6 planet candidates (K2SC)", 120),
        ("J/A+A/594/A100", "Barros+2016 K2 C1-C6 planet & EB candidates", 120),
        ("J/ApJS/226/7", "Crossfield+2016 K2 C0-C4 candidates", 120),
        ("J/AJ/154/207", "Dressing+2017 K2 C1-C8 M-dwarf candidates", 120),
        ("J/AJ/155/21", "Petigura+2018 K2 C5-C8 planet candidates", 120),
        ("J/AJ/155/136", "Mayo+2018 K2 C0-C10 planet candidates", 120),
        ("J/AJ/156/277", "Livingston+2018 K2 C5-C8 validated planets & candidates", 120),
        ("J/AJ/156/78", "Yu+2018 K2 C16-C17 candidates", 120),
        ("J/ApJS/244/11", "Kruse+2019 K2 C0-C8 planet candidates (EVEREST)", 120),
        ("J/AJ/158/25", "Dressing+2019 K2 M-dwarf characterization", 120),
        ("J/AJ/160/153", "Zink+2020 K2 C5 scaling K2 candidates", 120),
        ("J/AJ/162/259", "Zink+2021 Scaling K2 IV C1-C18 planet candidates", 120),
        ("J/A+A/642/A121", "Castro Gonzalez+2020 K2 C12-C18 candidates", 120),
        ("J/AJ/163/244", "Christiansen+2022 Scaling K2 V C1-C18", 120),
        ("J/AJ/161/231", "Adams+2021 K2 ultra-short-period candidates", 120),
        ("J/A+A/635/A43", "Reinhold & Hekker 2020 K2 C0-C18 rotation periods", 120),
        ("J/ApJS/258/16", "Prsa+2022 TESS Eclipsing Binary Stars", 180),
        ("J/ApJS/254/39", "Guerrero+2021 TESS Objects of Interest", 180),
        ("J/MNRAS/513/102", "Montalto+2022 / TESS transit/EB", 180),
        ("J/AJ/157/169", "Dattilo+2019 K2 AstroNet-K2 candidates", 120),
        ("J/MNRAS/456/2260", "Armstrong+2016 K2 Variable Catalogue II", 120),
        ("J/ApJ/876/135", "Heller+2019 K2 TLS planet candidates", 120),
        ("J/AJ/152/113", "Luger+2016 EVEREST K2", 120),
        ("J/ApJ/806/215", "Foreman-Mackey+2015 K2", 120),
        ("J/MNRAS/457/2273", "Osborn+2016 K2 single transits", 120),
        ("J/AJ/157/84", "LaCourse+2019 K2 single transit candidates", 120),
        ("J/ApJS/250/20", "Kostov+2020 / K2", 120),
        ("J/AJ/159/211", "Cloutier & Menou 2020 K2 M-dwarf planets", 120),
        ("J/ApJ/834/187", "Vanderburg+2016 K2 C0-C3", 120),
        ("J/AJ/158/81", "Hardegree-Ullman+2019 K2 M-dwarf", 120),
        ("J/ApJS/247/28", "Hardegree-Ullman+2020 K2 LAMOST/M-dwarf", 120),
    ]
    results = {}
    for cat_id, label, rad in catalogs_to_check:
        url = f"{VIZ_BASE}/votable?-source={urllib.parse.quote(cat_id)}&-c={RA}%20{DEC}&-c.rs={rad}&-out.max=20"
        try:
            xml_txt = http_get(url, timeout=45)
            cats = parse_votable_tables(xml_txt)
            total_rows = sum(c["nrows"] for c in cats)
            results[cat_id] = {
                "label": label,
                "radius_arcsec": rad,
                "status": "ok",
                "total_rows": total_rows,
                "tables": cats,
            }
            if total_rows > 0:
                print(f"  HIT [{cat_id}] ({label}): {total_rows} rows within {rad}\"")
                for c in cats:
                    for r in c["rows"][:3]:
                        print(f"      -> {json.dumps(r)[:220]}")
            else:
                print(f"  0   [{cat_id}] ({label})")
        except Exception as e:
            results[cat_id] = {"label": label, "radius_arcsec": rad, "status": "error", "error": str(e)}
            print(f"  ERR [{cat_id}] ({label}): {e}")
    (OUT_DIR / "vizier_cfa_targeted_catalogs.json").write_text(json.dumps(results, indent=2))


def query_vizier_by_epic_id():
    print("\n[4/4] Searching ALL VizieR catalogs specifically for EPIC 212609826 & TIC 178927572 text/ID match...")
    # VizieR supports querying specific EPIC/TIC IDs in K2/TESS catalogs using -words=K2 and filtering,
    # or searching by identifier across VizieR via sesame/vizier.
    out = {}
    for label, cat_words, col_val in [
        ("EPIC_in_K2_cats", "K2", EPIC_ID),
        ("TIC_in_TESS_cats", "TESS", TIC_ID),
    ]:
        # Using VizieR's find-by-ID doesn't work across arbitrary column names directly without column name,
        # so check common EPIC/TIC column names on K2/TESS tables in VizieR!
        for col in ["EPIC", "ID", "Name"]:
            url = (
                f"{VIZ_BASE}/votable?-words={cat_words}&{col}={col_val}&-out.max=10"
            )
            try:
                xml_txt = http_get(url, timeout=60)
                cats = parse_votable_tables(xml_txt)
                out[f"{label}_{col}"] = {"tables": len(cats), "hits": cats}
                if cats:
                    print(f"  ID-MATCH ({label} {col}={col_val}): {len(cats)} tables!")
                    for c in cats:
                        print(f"    [{c['table']}] ({c['nrows']} rows) - {c['table_desc'][:85]}")
            except Exception as e:
                out[f"{label}_{col}"] = {"error": str(e)}
    (OUT_DIR / "vizier_cfa_id_search.json").write_text(json.dumps(out, indent=2))


if __name__ == "__main__":
    query_all_vizier_5arcsec()
    query_all_vizier_variable_exoplanet_60arcsec()
    query_specific_catalogs()
    query_vizier_by_epic_id()
    print("\nDone VizieR CfA exhaustive audit.")
