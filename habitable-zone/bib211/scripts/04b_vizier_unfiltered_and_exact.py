#!/usr/bin/env python3
"""04b_vizier_unfiltered_and_exact.py
Fast, resilient unfiltered VizieR catalog scan (within 5" of J2000 & 2017.5 using -out.max=1
across CDS & CfA mirrors) + direct verification of key K2 C5/C16/C18 full tables:
  - Zink+2021 J/AJ/162/259/table2 (exact C5, C16, C18 CDPP & planet flag!)
  - Zink+2020 J/AJ/159/154 (C5 Scaling K2 II)
  - Hardegree-Ullman+2020 J/ApJS/247/28/table1 & 2023 J/AJ/165/267/table1 (M-dwarf binarity!)
  - Kervella+2022 J/A+A/657/A7 (CPM companions!)
  - Dattilo+2019 J/AJ/157/169/table3 (28,029 K2 TCEs!)
  - Yu+2018 J/AJ/156/78 (K2 C16 PCs, EBs, variables — full table check!)
  - Castro Gonzalez+2020 J/A+A/642/A121 & 2022 J/MNRAS/509/1075 (K2 C12-C18 / OjOS!)
  - LaCourse+2019 J/AJ/157/84 & Incha+2023 J/MNRAS/523/3069 (K2 single transits!)
  - Libralato+2016 J/MNRAS/463/1780 (M44/Praesepe PSF variables/transits!)
  - Pope+2016 J/MNRAS/461/3399, Barros+2016 J/A+A/594/A100, Kruse+2019 J/ApJS/244/11
  - Petigura+2018 J/AJ/155/21, Mayo+2018 J/AJ/155/136, Livingston+2018 J/AJ/156/277
  - Dressing+2017 J/AJ/154/207 & 2019 J/AJ/158/25
"""
import json
import subprocess
import urllib.parse
import xml.etree.ElementTree as ET
from pathlib import Path

RA_J2000 = 130.14646388708
DEC_J2000 = 18.79694060201
RA_2017 = 130.14671082072243
DEC_2017 = 18.796492301973693
EPIC_ID = "211904757"
TIC_ID = "175264879"
GAIA_ID = "660995883467817472"
CHECK_IDS = [EPIC_ID, TIC_ID, GAIA_ID, "08403514+1847490", "211905604", "211906187", "211904735", "211906801"]

OUT_DIR = Path("./bib211/data")

def curl_get(url, timeout=90):
    cp = subprocess.run(["curl", "-fsSL", "--max-time", str(timeout), "-A", "k2-biblio-audit/1.0", url], capture_output=True, text=True)
    if cp.returncode != 0:
        raise RuntimeError(f"curl rc={cp.returncode}: {cp.stderr[:180]}")
    return cp.stdout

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
                    fields, rows_data = [], []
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
                        cats.append({"resource": res_name, "table": t_name, "table_desc": t_desc, "nrows": len(rows_data), "rows": rows_data})
    return cats

def main():
    out = {"unfiltered_5arcsec": {}, "full_table_scans": {}, "target_context_tables": {}}

    # 1. Unfiltered VizieR across ALL catalogs within 5" (CDS Strasbourg mirror, -out.max=1 is super fast & complete!)
    merged = {}
    for label, ra, dec in [("j2000", RA_J2000, DEC_J2000), ("ep2017_5", RA_2017, DEC_2017)]:
        for host in ("https://vizier.cds.unistra.fr/viz-bin", "https://vizier.cfa.harvard.edu/viz-bin"):
            u = f"{host}/votable?-c={ra}%20{dec}&-c.rs=5&-out.max=1"
            try:
                xml_txt = curl_get(u, timeout=120)
                cats = parse_votable(xml_txt)
                out["unfiltered_5arcsec"][label] = {"host": host, "n_tables": len(cats)}
                for c in cats:
                    if c["table"] not in merged:
                        merged[c["table"]] = c
                print(f"  Unfiltered VizieR 5\" ({label}) via {host}: {len(cats)} tables")
                break
            except Exception as e:
                out["unfiltered_5arcsec"][f"{label}_{host}"] = {"error": str(e)}
    out["unfiltered_5arcsec_tables"] = list(merged.values())
    print(f"  TOTAL UNIQUE unfiltered VizieR tables within 5\" (J2000 U 2017.5): {len(merged)}")
    for c in merged.values():
        desc_l = (c["table_desc"] or "").lower()
        tbl_l = c["table"].lower()
        flag = " ***INTERESTING***" if any(w in desc_l or w in tbl_l for w in ["k2", "transit", "planet", "eclips", "var", "rot", "flare", "bin", "epic", "tess", "m44", "praesepe"]) else ""
        print(f"    [{c['table']}] {c['table_desc'][:90]}{flag}")

    # 2. Target context tables (exact ID/coord checks in Zink+2021 table2, Hardegree-Ullman+2020/2023, Kervella+2022, Huber+2016)
    ctx_queries = [
        ("zink2021_table2", "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/162/259/table2&EPIC=211904757&-out.max=20"),
        ("zink2020_c5_sample", "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/159/154/table2&EPIC=211904757&-out.max=20"),
        ("hardegree2020_table1", "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/247/28/table1&EPIC=211904757&-out.max=20"),
        ("hardegree2023_binarity", f"https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/165/267/table1&-c={RA_J2000}%20{DEC_J2000}&-c.rs=15&-out.max=10"),
        ("kervella2022_cpm", f"https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A+A/657/A7&-c={RA_J2000}%20{DEC_J2000}&-c.rs=15&-out.max=10"),
        ("huber2016_epic", "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/224/2/table5&EPIC=211904757&-out.max=10"),
        ("zinn2022_k2gap", "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJ/926/191/table6&EPIC=211904757&-out.max=10"),
    ]
    print("\n=== TARGET CONTEXT TABLES (Null-Detection / Binarity / Stellar Params) ===")
    for name, url in ctx_queries:
        try:
            txt = curl_get(url, timeout=45)
            lines = [ln for ln in txt.splitlines() if ln and not ln.startswith("#")]
            dlines = [ln for ln in lines[3:] if ln.strip() and not set(ln.strip()) <= set("- \t")] if len(lines) > 3 else []
            out["target_context_tables"][name] = {"header": lines[0] if lines else "", "n_rows": len(dlines), "rows": dlines[:10]}
            print(f"  [{name}]: {len(dlines)} rows")
            if dlines:
                print(f"    HDR: {lines[0][:220]}")
                for r in dlines[:4]:
                    print(f"    ROW: {r[:240]}")
        except Exception as e:
            out["target_context_tables"][name] = {"error": str(e)}

    # 3. Full-table unlimited scans of key K2 C5/C16/C18/Single-Transit/EB/TCE VizieR tables (checks target + neighbors + exact IDs!)
    full_tables = [
        ("J/AJ/156/78", "Yu+2018 K2 C16 PCs, EBs & variables"),
        ("J/A+A/642/A121", "Castro Gonzalez+2020 K2 C12-C18"),
        ("J/MNRAS/509/1075", "Castro Gonzalez+2022 K2-OjOS C5/C16/C18"),
        ("J/AJ/157/84", "LaCourse+2019 K2 single transits"),
        ("J/MNRAS/523/3069", "Incha+2023 K2 VSG single transits"),
        ("J/AJ/162/259/table1", "Zink+2021 Scaling K2 IV 806 PCs"),
        ("J/AJ/159/154/table1", "Zink+2020 Scaling K2 II C5 PCs"),
        ("J/AJ/157/169/table3", "Dattilo+2019 AstroNet-K2 28,029 TCEs"),
        ("J/ApJS/244/11/table7", "Kruse+2019 K2 C0-C8 PCs"),
        ("J/ApJS/244/11/table9", "Kruse+2019 K2 C0-C8 EBs"),
        ("J/A+A/594/A100/table3", "Barros+2016 K2 C1-C6 PCs"),
        ("J/A+A/594/A100/table5", "Barros+2016 K2 C1-C6 EBs"),
        ("J/AJ/155/21", "Petigura+2018 K2 C5-C8 PCs"),
        ("J/AJ/155/136", "Mayo+2018 K2 C0-C10 PCs"),
        ("J/AJ/156/277", "Livingston+2018 K2 C5-C8"),
        ("J/AJ/154/207", "Dressing+2017 K2 C1-C8 M-dwarfs"),
        ("J/MNRAS/463/1780", "Libralato+2016 K2 C5 M35/Praesepe"),
        ("J/MNRAS/498/2778", "del Ser+2020 TFAW Survey I"),
        ("J/MNRAS/518/669", "del Ser+2022 TFAW Survey II"),
        ("J/ApJS/258/16/tess-ebs", "Prsa+2022 TESS EBs"),
        ("J/ApJS/259/33/table1", "Kunimoto+2022 TESS Faint-Star Search"),
    ]
    print("\n=== FULL-TABLE UNLIMITED SCANS OF KEY K2/TESS SURVEYS ===")
    for cid, desc in full_tables:
        u = f"https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source={urllib.parse.quote(cid)}&-out.max=unlimited"
        try:
            txt = curl_get(u, timeout=60)
            dlines = [ln for ln in txt.splitlines() if ln and not ln.startswith("#") and not set(ln.strip()) <= set("- \t")]
            hits = []
            for ln in dlines:
                for t in CHECK_IDS:
                    if t in ln:
                        hits.append({"id": t, "is_target": t in (EPIC_ID, TIC_ID, GAIA_ID, "08403514+1847490"), "line": ln[:250]})
                        break
            out["full_table_scans"][cid] = {"desc": desc, "lines": len(dlines), "hits": hits}
            if hits:
                print(f"  *** FULL-TABLE HIT [{cid}] ({desc}) [{len(dlines)} lines]: {hits[:5]}")
            else:
                print(f"  0   [{cid}] ({desc}) [{len(dlines):,} lines]")
        except Exception as e:
            out["full_table_scans"][cid] = {"desc": desc, "error": str(e)}
            print(f"  ERR [{cid}]: {e}")

    (OUT_DIR / "04b_vizier_unfiltered_and_exact.json").write_text(json.dumps(out, indent=2))
    print("\n04b complete.")

if __name__ == "__main__":
    main()
