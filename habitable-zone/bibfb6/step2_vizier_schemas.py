#!/usr/bin/env python3
"""Step 2: Explicit zero-row schema check of CfA VizieR catalogs before fetching any rows."""
import json
import os
import urllib.parse
import xml.etree.ElementTree as ET
from audit_client import AuditClient

VIZIER_VOTABLE = "https://vizier.cfa.harvard.edu/viz-bin/votable"

CATALOG_GROUPS = {
    "core_astrometry": [
        "I/355/gaiadr3",
        "V/133/kic",
        "IV/39/tic82",
    ],
    "stellar_props": [
        "J/AJ/159/280",
        "J/ApJ/866/99",
        "J/ApJS/229/30",
        "J/ApJS/236/42",
    ],
    "eb_koi_transit_1": [
        "J/AJ/151/68",
        "J/ApJS/235/38",
        "J/ApJS/224/12",
        "J/ApJS/217/31",
    ],
    "eb_koi_transit_2": [
        "J/AJ/157/248",
        "J/AJ/152/206",
        "J/ApJ/815/127",
        "J/AJ/151/159",
        "J/AJ/155/21",
    ],
    "tess_and_vars": [
        "J/ApJS/258/16",
        "J/ApJS/254/39",
        "B/vsx/vsx",
        "I/358/vclassre",
        "I/358/veb",
        "I/358/vrmod",
    ],
    "survey_vars": [
        "J/ApJS/249/18",
        "II/366",
        "J/AJ/156/241",
    ],
    "rotation": [
        "J/ApJS/211/24",
        "J/ApJS/244/21",
        "J/ApJS/255/17",
        "J/A+A/560/A4",
        "J/A+A/678/A24",
        "J/A+A/557/L10",
        "J/A+A/572/A34",
    ],
    "multiplicity_1": [
        "I/357",
        "J/MNRAS/506/2269",
        "B/wds/wds",
    ],
    "multiplicity_2": [
        "J/AJ/153/71",
        "J/AJ/153/66",
        "J/AJ/155/161",
        "J/AJ/152/8",
        "J/ApJS/251/15",
        "J/ApJS/254/42",
        "J/A+A/623/A72",
    ],
}


def strip_ns(tag):
    return tag.split("}", 1)[-1] if "}" in tag else tag


def parse_votable_schemas(xml_bytes):
    root = ET.fromstring(xml_bytes)
    tables = {}
    for res in root.iter():
        if strip_ns(res.tag) != "RESOURCE":
            continue
        res_name = res.attrib.get("name", "")
        res_desc = ""
        for ch in res:
            if strip_ns(ch.tag) == "DESCRIPTION" and ch.text:
                res_desc = ch.text.strip()
        for tbl in res:
            if strip_ns(tbl.tag) != "TABLE":
                continue
            tname = tbl.attrib.get("name", res_name)
            tdesc = ""
            fields = []
            for el in tbl:
                tag = strip_ns(el.tag)
                if tag == "DESCRIPTION" and el.text:
                    tdesc = el.text.strip()
                elif tag == "FIELD":
                    fdesc = ""
                    for fch in el:
                        if strip_ns(fch.tag) == "DESCRIPTION" and fch.text:
                            fdesc = " ".join(fch.text.split())
                    fields.append(
                        {
                            "name": el.attrib.get("name", ""),
                            "ucd": el.attrib.get("ucd", ""),
                            "unit": el.attrib.get("unit", ""),
                            "datatype": el.attrib.get("datatype", ""),
                            "desc": fdesc,
                        }
                    )
            tables[tname] = {
                "resource": res_name,
                "resource_desc": res_desc,
                "table_desc": tdesc,
                "fields": fields,
            }
    return tables


def main():
    client = AuditClient()
    all_schemas = {}

    for grp, cats in CATALOG_GROUPS.items():
        # Query each catalog individually with -out.max=0 so a missing catalog doesn't break siblings
        for cat in cats:
            q = urllib.parse.urlencode({"-source": cat, "-out.max": "0", "-out.all": "1"})
            url = f"{VIZIER_VOTABLE}?{q}"
            safe_cat = cat.replace("/", "_")
            payload, rec = client.fetch(
                url,
                label=f"vizier_schema_{safe_cat}",
                save_relpath=f"bibfb6/raw/schemas/{safe_cat}.xml",
            )
            if payload is None:
                print(f"[WARN] schema {cat} failed: {rec.get('status')}")
                continue
            try:
                parsed = parse_votable_schemas(payload)
                if not parsed:
                    print(f"[MISS] {cat}: 0 tables found")
                else:
                    for tname, tinfo in parsed.items():
                        all_schemas[tname] = tinfo
                        fnames = [f["name"] for f in tinfo["fields"]]
                        print(f"[OK] {tname} ({len(fnames)} cols): {fnames[:15]}{'...' if len(fnames)>15 else ''}")
            except Exception as e:
                print(f"[ERR] parse {cat}: {e}")

    os.makedirs("bibfb6/parsed", exist_ok=True)
    with open("bibfb6/parsed/vizier_schemas.json", "w") as f:
        json.dump(all_schemas, f, indent=2)
    print(f"\nSaved {len(all_schemas)} VizieR table schemas to bibfb6/parsed/vizier_schemas.json")


if __name__ == "__main__":
    main()
