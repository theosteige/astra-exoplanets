#!/usr/bin/env python3
"""Step 2: Verify exact CfA VizieR table & column schemas using -out.max=0 (0 data rows).

Fetches ONLY table/column metadata from https://vizier.cfa.harvard.edu/viz-bin/votable
so every subsequent static data query uses a strictly verified column allowlist.
"""
import json
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

OUT_DIR = Path("./bib992")
VIZIER_VOTABLE = "https://vizier.cfa.harvard.edu/viz-bin/votable"

CATALOGS = [
    # Astrometry / Photometry / Core
    "I/355/gaiadr3",
    "I/355/paramp",
    "I/357",
    "I/352/gedr3dis",
    "IV/39/tic82",
    "V/133/kic",
    "II/246/out",
    # Kepler KOI / Planets / Validation / Single-transit / EB
    "J/ApJS/235/38",    # Thompson+ 2018 DR25 KOI
    "J/ApJS/224/12",    # Coughlin+ 2016 DR24 KOI
    "J/ApJS/217/31",    # Mullally+ 2015 Q1-16 KOI
    "J/ApJS/217/16",    # Rowe+ 2015 Q1-12 KOI
    "J/ApJS/210/19",    # Burke+ 2014 Q1-8 KOI
    "J/ApJS/204/24",    # Batalha+ 2013 Q1-6 KOI
    "J/ApJ/822/86",     # Morton+ 2016 FPP validation
    "J/MNRAS/504/5327", # Armstrong+ 2021 ML validation
    "J/ApJ/926/120",    # Valizadegan+ 2022 ExoMiner
    "J/AJ/166/28",      # Valizadegan+ 2023 ExoMiner multiplicity
    "J/AJ/159/248",     # Kunimoto+ 2020
    "J/AJ/159/124",     # Kunimoto+ 2020
    "J/ApJ/815/127",    # Wang+ 2015 Planet Hunters VIII
    "J/AJ/148/28",      # Schmitt+ 2014 Planet Hunters VI
    "J/ApJ/822/2",      # Uehara+ 2016 single transits
    "J/ApJ/832/169",    # Foreman-Mackey+ 2016
    "J/AJ/157/248",     # Herman+ 2019 single transits
    "J/AJ/157/218",     # Kawahara & Masuda 2019 long-period/single transits
    "J/A+A/555/A58",    # Ofir & Dreizler 2013
    "J/MNRAS/429/2001", # Huang+ 2013
    "J/AJ/151/68",      # Kirk+ 2016 Kepler EB
    "J/AJ/147/119",     # Coughlin+ 2014 contamination
    "J/AJ/152/158",     # Twicken+ 2016 DR25 TPS
    "J/ApJ/784/45",     # Rowe+ 2014 multis
    "J/AJ/155/94",      # Shallue & Vanderburg 2018
    "J/MNRAS/465/2634", # Armstrong+ 2017 SOM
    # Stellar Parameters
    "J/ApJS/229/30",    # Mathur+ 2017 DR25 stellar
    "J/ApJ/866/99",     # Berger+ 2018
    "J/AJ/159/280",     # Berger+ 2020 GKSPC I
    "J/AJ/160/108",     # Berger+ 2020 GKSPC II
    "J/AJ/154/107",     # Petigura+ 2017 CKS I
    "J/AJ/154/108",     # Johnson+ 2017 CKS II
    "J/AJ/156/264",     # Fulton & Petigura 2018 CKS VII
    "J/AJ/163/179",     # Petigura+ 2022 CKS X
    "J/ApJ/961/85",     # Isaacson+ 2024 CKS XI
    "J/ApJ/861/149",    # Furlan+ 2018 KFOP II spectroscopy
    "J/ApJ/875/29",     # Martinez+ 2019 CKS
    "J/ApJ/855/115",    # Berger+ 2018 Li
    "J/A+A/691/A53",    # SWEET-Cat 2024
    "J/AJ/169/234",     # 2025 Bayesian SED
    "J/A+A/594/A39",    # Frasca+ 2016 LAMOST-Kepler
    "J/ApJS/261/26",    # LAMOST DR7 magnetic activity
    "J/ApJ/909/115",    # Chen+ 2021 PAST I
    # High-Resolution Imaging & Multiplicity
    "J/AJ/153/71",      # Furlan+ 2017 KFOP I imaging
    "J/AJ/152/18",      # Baranec+ 2016 Robo-AO II
    "J/AJ/152/8",       # Kraus+ 2016 Keck NIRC2 AO
    "J/AJ/153/66",      # Ziegler+ 2017 Robo-AO III
    "J/AJ/155/161",     # Ziegler+ 2018 Robo-AO IV
    "J/AJ/156/83",      # Ziegler+ 2018 Robo-AO V
    "J/ApJ/791/35",     # Law+ 2014 Robo-AO I
    "J/AJ/153/117",     # Hirsch+ 2017
    "J/ApJ/795/64",     # Horch+ 2014
    "J/MNRAS/506/2269", # El-Badry+ 2021 wide binaries
    "J/A+A/657/A7",     # Kervella+ 2022 PMa
    "J/ApJS/254/42",    # Brandt 2021 HGCA
    # Stellar Rotation & Activity
    "J/ApJ/775/L11",    # McQuillan+ 2013 KOI rotation
    "J/ApJS/211/24",    # McQuillan+ 2014 rotation
    "J/ApJ/801/3",      # Mazeh+ 2015 KOI rotation
    "J/A+A/560/A4",     # Reinhold+ 2013 rotation
    "J/A+A/678/A24",    # Reinhold+ 2023 rotation
    "J/MNRAS/436/1883", # Walkowicz & Basri 2013
    "J/MNRAS/474/2094", # Angus+ 2018 GP rotation
    "J/ApJS/244/21",    # Santos+ 2019 M/K rotation
    "J/ApJS/255/17",    # Santos+ 2021 G/F rotation
    "J/ApJ/952/131",    # Mathur+ 2023 Sph-Age
    "J/MNRAS/533/1290", # See+ 2024 rotation/metallicity
]

net_log = []


def fetch_schema(cat: str) -> dict:
    url = f"{VIZIER_VOTABLE}?-out.max=0&-source={urllib.parse.quote(cat, safe='/')}"
    req = urllib.request.Request(url, headers={"User-Agent": "bib992-static-research/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=25) as resp:
            raw = resp.read()
            net_log.append({"catalog": cat, "url": url, "bytes": len(raw), "status": resp.status})
    except Exception as e:
        net_log.append({"catalog": cat, "url": url, "bytes": 0, "error": str(e)})
        return {"catalog": cat, "status": "error", "error": str(e), "tables": []}

    # Sanity check: ZERO data rows
    assert b"<TR>" not in raw and b"<TD>" not in raw, f"Unexpected data rows in schema fetch for {cat}"

    root = ET.fromstring(raw)
    tag_ns = root.tag.split("}")[0].strip("{") if "}" in root.tag else ""
    p = f"{{{tag_ns}}}" if tag_ns else ""

    tables = []
    for res in root.iter(f"{p}RESOURCE"):
        res_name = res.attrib.get("name")
        res_desc_el = res.find(f"{p}DESCRIPTION")
        res_desc = res_desc_el.text.strip() if res_desc_el is not None and res_desc_el.text else ""
        for tbl in res.findall(f"{p}TABLE"):
            tname = tbl.attrib.get("name")
            nrows = tbl.attrib.get("nrows")
            tdesc_el = tbl.find(f"{p}DESCRIPTION")
            tdesc = tdesc_el.text.strip() if tdesc_el is not None and tdesc_el.text else ""
            fields = []
            for f in tbl.findall(f"{p}FIELD"):
                fdesc_el = f.find(f"{p}DESCRIPTION")
                fdesc = fdesc_el.text.strip() if fdesc_el is not None and fdesc_el.text else ""
                fields.append({
                    "name": f.attrib.get("name"),
                    "datatype": f.attrib.get("datatype"),
                    "unit": f.attrib.get("unit"),
                    "ucd": f.attrib.get("ucd"),
                    "description": fdesc,
                })
            tables.append({
                "resource": res_name,
                "resource_description": res_desc,
                "table_name": tname,
                "nrows": nrows,
                "description": tdesc,
                "fields": fields,
            })
    return {"catalog": cat, "status": "ok" if tables else "not_found", "tables": tables}


def main():
    all_schemas = {}
    found_tables = 0
    missing_cats = []
    for cat in CATALOGS:
        info = fetch_schema(cat)
        all_schemas[cat] = info
        if info["tables"]:
            found_tables += len(info["tables"])
        else:
            missing_cats.append(cat)

    # Also check keyword metadata discovery for any additional single-transit / Kepler-992 catalogs
    kw_results = {}
    for kw in ["single transit Kepler", "ExoMiner", "Planet Hunters Kepler", "Kepler-992"]:
        url = f"{VIZIER_VOTABLE}?-meta&-words={urllib.parse.quote(kw)}"
        req = urllib.request.Request(url, headers={"User-Agent": "bib992-static-research/1.0"})
        try:
            with urllib.request.urlopen(req, timeout=25) as resp:
                raw = resp.read()
                net_log.append({"catalog": f"kw:{kw}", "url": url, "bytes": len(raw), "status": resp.status})
                assert b"<TR>" not in raw and b"<TD>" not in raw
                root = ET.fromstring(raw)
                tag_ns = root.tag.split("}")[0].strip("{") if "}" in root.tag else ""
                p = f"{{{tag_ns}}}" if tag_ns else ""
                hits = []
                for res in root.iter(f"{p}RESOURCE"):
                    rname = res.attrib.get("name")
                    rdesc_el = res.find(f"{p}DESCRIPTION")
                    rdesc = rdesc_el.text.strip() if rdesc_el is not None and rdesc_el.text else ""
                    if rname:
                        hits.append({"resource": rname, "description": rdesc})
                kw_results[kw] = hits
        except Exception as e:
            kw_results[kw] = [{"error": str(e)}]

    out = {
        "catalogs_checked": len(CATALOGS),
        "tables_verified": found_tables,
        "missing_catalogs": missing_cats,
        "schemas": all_schemas,
        "keyword_discovery": kw_results,
        "network_log": net_log,
    }
    out_path = OUT_DIR / "vizier_schemas.json"
    out_path.write_text(json.dumps(out, indent=2))
    total_bytes = sum(x["bytes"] for x in net_log)
    print(f"Verified {found_tables} tables across {len(CATALOGS) - len(missing_cats)}/{len(CATALOGS)} catalogs -> {out_path}")
    print(f"File size: {out_path.stat().st_size} bytes | Network bytes: {total_bytes}")
    print(f"Missing/unindexed catalogs ({len(missing_cats)}): {missing_cats}")
    for kw, hits in kw_results.items():
        print(f"Keyword '{kw}': {len(hits)} catalogs")
        for h in hits[:15]:
            print(f"  {h.get('resource')}: {str(h.get('description', h.get('error', '')))[:95]}")


if __name__ == "__main__":
    main()
