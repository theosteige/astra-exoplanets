#!/usr/bin/env python3
"""
Step 4b: Micro-verification of:
1. S2_211616135 & S3_211757404 full extracted details from Step 4.
2. All Rebull+17 (n=2 rows) and Douglas+17 rows for S4_211886612 from Step 2.
3. TIC v8.2 contamination ratio (Rcont) for all 7 targets via CfA VizieR IV/39/tic82.
4. Inspect Zenodo hits for LaCourse & Incha (C16-blind metadata check).
5. Check exact Rebull+17 / Douglas+17 / Godoy-Rivera+21 / Douglas+19 column definitions via -meta.all on catalog root.
"""
import json
import re
import urllib.parse
import urllib.request
from datetime import datetime, timezone

BLOCKED_HOSTS = ("arxiv.org", "gea.esac.esa.int", "mast.stsci.edu", "exofop.ipac.caltech.edu")


def fetch(url, timeout=18):
    if any(b in url.lower() for b in BLOCKED_HOSTS):
        return 0, "BLOCKED"
    req = urllib.request.Request(url, headers={"User-Agent": "bibres7-audit/1.0 (c16-blind)"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status, r.read(1_500_000).decode("utf-8", errors="replace")
    except Exception as e:
        return 0, str(e)


def main():
    d2 = json.load(open("bibres7/data/02_vizier_vsx_gaia_k2_audit.json"))
    d4 = json.load(open("bibres7/data/04_deep_verify_and_controls.json"))

    out = {"generated_utc": datetime.now(timezone.utc).isoformat()}

    # 1. Print full S2 & S3 dossiers from d4
    out["s2_s3_details"] = {}
    for k in ("S2_211616135", "S3_211757404"):
        d = d4["target_dossiers"][k]
        out["s2_s3_details"][k] = {
            "gaia_self": d["gaia_self"],
            "gaia_nb_30": d["gaia_neighbors_30arcsec"],
            "k2_self": d["k2_self_hits"],
            "var_self": d["var_eb_tess_self_hits"],
            "var_nb": d["var_eb_tess_nb_hits"],
            "rot_nb": d["rot_bin_nb_hits"],
        }
        print(f"=== {k} ===", json.dumps(out["s2_s3_details"][k], indent=2))

    # 2. All Rebull+17, Douglas+17, Rizzuto+17, Ilin+21 rows for S4_211886612 from d2
    s4_d2 = d2["targets"]["S4_211886612"]
    out["s4_full_rows"] = {
        "Rebull2017_all_tables": s4_d2["praesepe_rot_binary"]["Rebull2017_Praesepe_C5"].get("tables", []),
        "Douglas2017_all_tables": s4_d2["praesepe_rot_binary"]["Douglas2017_Praesepe_C5"].get("tables", []),
        "Douglas2019_all_tables": s4_d2["praesepe_rot_binary"]["Douglas2019_Praesepe_rot"].get("tables", []),
        "Rizzuto2017_all_tables": s4_d2["k2_c5_c18_surveys"]["Rizzuto2017_ZEITV_C5"].get("tables", []),
        "Ilin2021_C18_all_tables": s4_d2["k2_c5_c18_surveys"]["Ilin2021_stars_C18"].get("tables", []),
        "HU2025_C5_all": s4_d2["k2_c5_c18_surveys"]["HU2025_t5_Camp5"].get("tables", []),
        "HU2025_C18_all": s4_d2["k2_c5_c18_surveys"]["HU2025_t5_Camp18"].get("tables", []),
    }
    print("\n=== S4 Rebull+17 & Douglas+17 & Rizzuto+17 & Ilin+21 ===")
    print(json.dumps(out["s4_full_rows"], indent=2))

    # 3. Exact TIC v8.2 Rcont for all 7 targets via CfA VizieR
    tic_rcont = {}
    for k, d in d4["target_dossiers"].items():
        tic = d["tic"]
        q = urllib.parse.urlencode({"-source": "IV/39/tic82", "TIC": tic, "-out": "TIC,Tmag,Rcont,Teff,Rad,Mass,Lum,Dist"})
        st, txt = fetch(f"https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?{q}")
        row = None
        if st == 200:
            hdr = None
            for ln in txt.splitlines():
                if not ln.strip() or ln.startswith("#"):
                    continue
                parts = [p.strip() for p in ln.split("\t")]
                if hdr is None:
                    hdr = parts
                    continue
                if set(ln.replace("\t", "").strip()) <= {"-"}:
                    continue
                if tic in parts:
                    row = dict(zip(hdr, parts))
                    break
        tic_rcont[k] = row
    out["tic82_rcont"] = tic_rcont
    print("\n=== TIC82 Rcont ===")
    for k, v in tic_rcont.items():
        print(" ", k, "->", v)

    # 4. Inspect Zenodo hits for LaCourse & Incha
    zen_check = {}
    for lbl, q in (("lacourse", '"LaCourse" AND "single" AND "K2"'), ("incha", '"Incha" AND "K2"')):
        st, txt = fetch(f"https://zenodo.org/api/records?q={urllib.parse.quote(q)}&size=5")
        if st == 200:
            jd = json.loads(txt)
            zen_check[lbl] = [
                {"id": h.get("id"), "doi": h.get("doi"), "title": h.get("metadata", {}).get("title"), "date": h.get("metadata", {}).get("publication_date")}
                for h in jd.get("hits", {}).get("hits", [])
            ]
    out["zenodo_single_transit_check"] = zen_check
    print("\n=== Zenodo LaCourse / Incha ===", json.dumps(zen_check, indent=2))

    # 5. Fetch Godoy-Rivera+21 FlagMT/Delta & Douglas+17 Q1/P & Rebull+17 S/M definitions via -meta.all on root
    defs = {}
    for lbl, cat, cols in (
        ("Rebull2017", "J/ApJ/839/92", ["S/M", "DD", "Shch", "PPer"]),
        ("Douglas2017", "J/ApJ/842/83", ["Q1", "P", "PCat", "Prot1", "Bin?"]),
        ("Douglas2019", "J/ApJ/879/100", ["dCMD", "SFlag", "Prot", "P"]),
        ("GodoyRivera2021", "J/ApJS/257/46", ["Delta", "FlagMT", "Class", "Pmemb"]),
    ):
        st, xml = fetch(f"https://vizier.cfa.harvard.edu/viz-bin/votable?-source={urllib.parse.quote(cat)}&-meta.all")
        dmap = {}
        if st == 200:
            for fm in re.finditer(r'<FIELD\s+name="([^"]+)"[^>]*>(.*?)</FIELD>', xml, re.S):
                fn = fm.group(1)
                if fn in cols and fn not in dmap:
                    dm = re.search(r'<DESCRIPTION>(.*?)</DESCRIPTION>', fm.group(2), re.S)
                    dmap[fn] = re.sub(r"\s+", " ", dm.group(1)).strip() if dm else ""
        defs[lbl] = dmap
    out["extra_column_defs"] = defs
    print("\n=== Extra Column Defs ===", json.dumps(defs, indent=2))

    with open("bibres7/data/04b_micro_checks.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nWrote bibres7/data/04b_micro_checks.json")


if __name__ == "__main__":
    main()
