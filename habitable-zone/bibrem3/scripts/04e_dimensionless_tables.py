#!/usr/bin/env python3
"""
Step 4e: Re-query the 5 all-dimensionless VizieR CfA tables whose blank-unit
line (` \\t \\t `) had reset the TSV header parser in earlier scripts:
  - I/358/vclassre (Gaia DR3 variability classifier)
  - J/ApJS/235/38/kic (Thompson+ 2018 DR25 KIC summary)
  - J/MNRAS/465/2634/table2 (Armstrong+ 2017 SOM transit shapes)
  - J/AJ/167/55/table1 & table2 (Hamer+ 2024 MMR multi-planet)
  - J/ApJS/218/26/table4 (Swift+ 2015 Cool KOIs FPP)

Strictly allowlisted static columns ONLY (no Nttv, no Epoch/T0, no Q).
"""
import json
import os
import time
import urllib.parse
import urllib.request

RAW_DIR = os.path.join("bibrem3", "raw")
VIZIER_CFA = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
HEADERS = {"User-Agent": "static-audit-bibrem3/1.0 (allowlisted static metadata only)"}

total_bytes = 0
last_req = 0.0


def fetch_raw(params):
    global total_bytes, last_req
    now = time.time()
    wait = 1.15 - (now - last_req)
    if wait > 0:
        time.sleep(wait)
    url = VIZIER_CFA + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers=HEADERS)
    last_req = time.time()
    with urllib.request.urlopen(req, timeout=45) as resp:
        raw = resp.read()
        total_bytes += len(raw)
        return raw.decode("utf-8", errors="replace"), len(raw)


def parse_tsv_rows_fixed(tsv_text):
    """Handle dimensionless VizieR tables whose units line is whitespace+tabs."""
    rows = []
    cols = None
    seen_dashes = False
    for line in tsv_text.splitlines():
        if line.startswith("#"):
            continue
        if line == "":
            cols = None
            seen_dashes = False
            continue
        parts = [p.strip() for p in line.split("\t")]
        if cols is None:
            if not any(parts):
                continue
            cols = parts
            seen_dashes = False
        elif not seen_dashes:
            non_empty = [p for p in parts if p]
            if non_empty and all(set(p) <= set("-") for p in non_empty):
                seen_dashes = True
            # else units line (even if all blank tabs) -> keep cols!
        else:
            if not any(parts):
                continue
            row = {k: v for k, v in zip(cols, parts) if v != ""}
            if row:
                rows.append(row)
    return rows


def main():
    queries = [
        # Gaia DR3 varclass
        ("gaia_varclass_9114614", "I/358/vclassre", {"Source": "2085190786673131008"}, ["Source", "Classifier", "Class", "ClassSc"]),
        ("gaia_varclass_8282651", "I/358/vclassre", {"Source": "2106617691313437568"}, ["Source", "Classifier", "Class", "ClassSc"]),
        ("gaia_varclass_6036286", "I/358/vclassre", {"Source": "2101470843027211904"}, ["Source", "Classifier", "Class", "ClassSc"]),
        # Thompson+ 2018 DR25 kic (NO Nttv!)
        ("dr25_kic_9114614", "J/ApJS/235/38/kic", {"KIC": "9114614"}, ["KIC", "PapVII", "M17", "HZ", "FP"]),
        ("dr25_kic_8282651", "J/ApJS/235/38/kic", {"KIC": "8282651"}, ["KIC", "PapVII", "M17", "HZ", "FP"]),
        ("dr25_kic_6036286", "J/ApJS/235/38/kic", {"KIC": "6036286"}, ["KIC", "PapVII", "M17", "HZ", "FP"]),
        # Armstrong+ 2017 SOM
        ("armstrong17_9114614", "J/MNRAS/465/2634/table2", {"KIC": "9114614"}, ["KIC", "theta1", "theta2"]),
        ("armstrong17_8282651", "J/MNRAS/465/2634/table2", {"KIC": "8282651"}, ["KIC", "theta1", "theta2"]),
        ("armstrong17_6036286", "J/MNRAS/465/2634/table2", {"KIC": "6036286"}, ["KIC", "theta1", "theta2"]),
        # Hamer+ 2024 MMR
        ("hamer24_t1_8282651", "J/AJ/167/55/table1", {"KIC": "8282651"},
         ["KIC", "KOI-in", "KOI-out", "Adjacent", "2:1Dist", "3:2Dist", "4:3Dist", "Res"]),
        ("hamer24_t2_8282651", "J/AJ/167/55/table2", {"KIC": "8282651"},
         ["KIC", "KOI-in", "KOI-out", "Adjacent", "2:1Dist", "3:2Dist", "4:3Dist", "3:1Dist", "Res1O", "Res2O"]),
        # Swift+ 2015 FPP
        ("swift15_fpp_5228", "J/ApJS/218/26/table4", {"KOI": "5228..5229"},
         ["KOI", "f_KOI", "FPP", "f_FPP", "P", "fps", "fpv"]),
        # Furlan+ 2017 companions corr factor (check KOI 2193, 5228, 5616)
        ("furlan17_comp_2193", "J/AJ/153/71/companions", {"KOI": "2193"}, ["Orbit", "KOI", "m_KOI", "Nc", "Avg", "e_Avg"]),
        ("furlan17_comp_5228", "J/AJ/153/71/companions", {"KOI": "5228"}, ["Orbit", "KOI", "m_KOI", "Nc", "Avg", "e_Avg"]),
    ]
    out = {"endpoint": VIZIER_CFA, "policy": "Dimensionless VizieR CfA tables fixed-parser receipt (allowlisted static columns only)", "queries": {}, "total_bytes": 0}
    for name, table, filt, cols in queries:
        params = {"-source": table, "-out": ",".join(cols), "-out.max": "20"}
        params.update(filt)
        try:
            txt, nb = fetch_raw(params)
            rows = parse_tsv_rows_fixed(txt)
            out["queries"][name] = {"table": table, "filter": filt, "allowlisted_cols": cols, "rows": rows}
            print(f"[{len(rows):2d}] {name:24s} -> {rows}")
        except Exception as e:
            out["queries"][name] = {"table": table, "error": str(e)}
            print(f"[ER] {name:24s} -> {e}")
    out["total_bytes"] = total_bytes
    out_path = os.path.join(RAW_DIR, "dimensionless_tables_receipt.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path} ({total_bytes} bytes)")


if __name__ == "__main__":
    main()
