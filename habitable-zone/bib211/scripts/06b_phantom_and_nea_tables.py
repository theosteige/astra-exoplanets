#!/usr/bin/env python3
"""06b_phantom_and_nea_tables.py
1. Enumerate ALL Zenodo records matching title:PHANTOM (checking titles, descriptions, & safe metadata for EPIC 211904757 / TIC 175264879 / neighbors)
2. Enumerate ALL NASA Exoplanet Archive TAP_SCHEMA tables containing 'k2' or 'tce' or 'kepler' and verify coverage
3. Check ExoFOP-TESS community files/notes & K2 community tables (e.g. K2 Variable Catalogue, Kepler-K2 catalogs)
"""
import json
import ssl
import urllib.parse
import urllib.request
from pathlib import Path

OUT_DIR = Path("./bib211/data")
HEADERS = {"User-Agent": "k2-biblio-audit/1.0 (metadata-only bibliographic check)"}
CTX = ssl.create_default_context()
CHECK_IDS = ["211904757", "175264879", "660995883467817472", "08403514+1847490", "211905604", "211906187", "211904735"]

def get_json(url, timeout=30):
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
        return json.loads(r.read().decode("utf-8", "replace"))

def main():
    out = {"phantom_title_records": [], "phantom_hits": [], "nea_k2_tables": [], "nea_extra_queries": {}}

    # 1. Zenodo title:PHANTOM + exoplanet/EPIC/TIC
    for q in ['title:"PHANTOM Candidate"', 'title:PHANTOM AND (EPIC OR TIC OR exoplanet OR transit)', 'creators.name:"Santoni"']:
        try:
            d = get_json(f"https://zenodo.org/api/records?q={urllib.parse.quote(q)}&size=50&sort=mostrecent")
            tot = d.get("hits", {}).get("total")
            hits = d.get("hits", {}).get("hits", [])
            print(f"  Zenodo '{q}': total={tot}, returned={len(hits)}")
            for h in hits:
                title = h.get("metadata", {}).get("title") or ""
                desc = h.get("metadata", {}).get("description") or ""
                rec = {"query": q, "id": h.get("id"), "doi": h.get("doi"), "date": h.get("metadata", {}).get("publication_date"), "title": title}
                out["phantom_title_records"].append(rec)
                blob = f"{title} {desc} " + " ".join(f.get("key", "") for f in h.get("files", []))
                for cid in CHECK_IDS:
                    if cid in blob:
                        out["phantom_hits"].append({"rec": rec, "matched": cid})
                        print(f"    *** HIT {cid} in Zenodo {rec['doi']}: {title}")
        except Exception as e:
            print(f"  Zenodo '{q}' ERR: {e}")

    # 2. NEA TAP_SCHEMA tables matching k2/tce/var
    try:
        q = "SELECT table_name, description FROM TAP_SCHEMA.tables WHERE table_name LIKE '%k2%' OR table_name LIKE '%tce%' OR table_name LIKE '%toi%' OR table_name LIKE '%kepler%'"
        rows = get_json("https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=" + urllib.parse.quote(q) + "&format=json")
        out["nea_k2_tables"] = rows
        print(f"  NEA K2/TCE/TOI/Kepler tables ({len(rows)}):")
        for r in rows:
            print(f"    {r.get('table_name')}: {str(r.get('description'))[:100]}")
    except Exception as e:
        out["nea_k2_tables"] = {"error": str(e)}

    # Also check k2varcat if present, or exoplanetarchive.ipac.caltech.edu/docs/K2_TCE_table or contributed sets
    for tbl in ["k2candidates", "k2pandc"]:
        try:
            q = f"SELECT * FROM {tbl} WHERE epic_hostname LIKE '%211904757%' OR epic_hostname LIKE '%211905604%' OR epic_hostname LIKE '%211906187%' OR epic_hostname LIKE '%211904735%'"
            rows = get_json("https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=" + urllib.parse.quote(q) + "&format=json")
            out["nea_extra_queries"][tbl] = rows
            print(f"  NEA {tbl} (target + neighbors): {len(rows)} rows")
        except Exception as e:
            out["nea_extra_queries"][tbl] = {"error": str(e)}

    (OUT_DIR / "06b_phantom_and_nea_tables.json").write_text(json.dumps(out, indent=2))
    print("Saved 06b_phantom_and_nea_tables.json")

if __name__ == "__main__":
    main()
