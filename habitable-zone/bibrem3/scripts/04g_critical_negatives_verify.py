#!/usr/bin/env python3
"""
Step 4g: Explicitly verify critical negative & remaining VizieR CfA checks
against transient `metaviz@CFA` / `STDB_ERR` responses!
Records `status = "confirmed_clean"` (0 errors in #INFO) vs `"cfa_stdb_err"`
so confirmed catalog absences are never confused with CfA Postgres flaps.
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


def fetch_checked(table, filt, cols, retries=2):
    global total_bytes, last_req
    params = {"-source": table, "-out": ",".join(cols), "-out.max": "25"}
    params.update(filt)
    url = VIZIER_CFA + "?" + urllib.parse.urlencode(params)

    last_errs = []
    for attempt in range(retries + 1):
        now = time.time()
        wait = 1.4 - (now - last_req)
        if wait > 0:
            time.sleep(wait)
        req = urllib.request.Request(url, headers=HEADERS)
        last_req = time.time()
        try:
            with urllib.request.urlopen(req, timeout=35) as resp:
                raw = resp.read()
                total_bytes += len(raw)
                txt = raw.decode("utf-8", errors="replace")
            info_errs = [l.strip() for l in txt.splitlines() if "Error=" in l]
            if info_errs:
                last_errs = info_errs
                time.sleep(2.5)
                continue
            rows = parse_tsv_rows(txt)
            return {"status": "confirmed_clean", "attempts": attempt + 1, "row_count": len(rows), "rows": rows}
        except Exception as e:
            last_errs = [str(e)]
            time.sleep(2.5)
    return {"status": "cfa_backend_error", "attempts": retries + 1, "errors": last_errs[:4], "rows": []}


def parse_tsv_rows(tsv_text):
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
        else:
            if not any(parts):
                continue
            row = {k: v for k, v in zip(cols, parts) if v != ""}
            if row:
                rows.append(row)
    return rows


CHECKS = [
    # 1. Field EB catalog within 60" (Kirk+ 2016, NO BJD0!)
    ("kirk16_60s_9114614", "J/AJ/151/68/catalog", {"-c": "299.5670953 +45.4735302", "-c.rs": "60"}, ["_r", "KIC", "Per", "Morph", "Kpmag"]),
    ("kirk16_60s_8282651", "J/AJ/151/68/catalog", {"-c": "284.1077688 +44.2458313", "-c.rs": "60"}, ["_r", "KIC", "Per", "Morph", "Kpmag"]),
    ("kirk16_60s_6036286", "J/AJ/151/68/catalog", {"-c": "289.8157219 +41.3964237", "-c.rs": "60"}, ["_r", "KIC", "Per", "Morph", "Kpmag"]),
    # 2. DR25 ephemeris matching (Thompson+ 2018 table8, NO timing!)
    ("dr25_ephem_9114614", "J/ApJS/235/38/table8", {"KIC": "9114614"}, ["KIC", "Pl", "Parent", "Prat", "Sep", "Mech", "Flag"]),
    ("dr25_ephem_8282651", "J/ApJS/235/38/table8", {"KIC": "8282651"}, ["KIC", "Pl", "Parent", "Prat", "Sep", "Mech", "Flag"]),
    ("dr25_ephem_6036286", "J/ApJS/235/38/table8", {"KIC": "6036286"}, ["KIC", "Pl", "Parent", "Prat", "Sep", "Mech", "Flag"]),
    # 3. Coughlin+ 2014 ephemeris matching table2 (FP list, NO BJD!)
    ("coughlin14_t2_9114614", "J/AJ/147/119/table2", {"KIC": "9114614"}, ["Cont", "KOI", "KIC", "PName", "PKIC", "P", "P1:P2", "Dist"]),
    ("coughlin14_t2_8282651", "J/AJ/147/119/table2", {"KIC": "8282651"}, ["Cont", "KOI", "KIC", "PName", "PKIC", "P", "P1:P2", "Dist"]),
    ("coughlin14_t2_6036286", "J/AJ/147/119/table2", {"KIC": "6036286"}, ["Cont", "KOI", "KIC", "PName", "PKIC", "P", "P1:P2", "Dist"]),
    # 4. Wide binaries El-Badry+ 2021 (cone 5")
    ("elbadry21_9114614", "J/MNRAS/506/2269/catalog", {"-c": "299.5670953 +45.4735302", "-c.rs": "5"}, ["Source1", "Source2", "theta", "sepAU", "BinType", "R"]),
    ("elbadry21_8282651", "J/MNRAS/506/2269/catalog", {"-c": "284.1077688 +44.2458313", "-c.rs": "5"}, ["Source1", "Source2", "theta", "sepAU", "BinType", "R"]),
    ("elbadry21_6036286", "J/MNRAS/506/2269/catalog", {"-c": "289.8157219 +41.3964237", "-c.rs": "5"}, ["Source1", "Source2", "theta", "sepAU", "BinType", "R"]),
    # 5. Single-transit / missed-planet catalogs (Kawahara+ 2019, Kunimoto+ 2020)
    ("kawahara19_9114614", "J/AJ/157/218/table3", {"KIC": "9114614"}, ["KIC", "KOI", "Rp", "P"]),
    ("kawahara19_8282651", "J/AJ/157/218/table3", {"KIC": "8282651"}, ["KIC", "KOI", "Rp", "P"]),
    ("kawahara19_6036286", "J/AJ/157/218/table3", {"KIC": "6036286"}, ["KIC", "KOI", "Rp", "P"]),
    ("kunimoto20_9114614", "J/AJ/159/124/table5", {"KIC": "9114614"}, ["KIC", "P", "R", "FPP", "Status"]),
    ("kunimoto20_8282651", "J/AJ/159/124/table5", {"KIC": "8282651"}, ["KIC", "P", "R", "FPP", "Status"]),
    ("kunimoto20_6036286", "J/AJ/159/124/table5", {"KIC": "6036286"}, ["KIC", "P", "R", "FPP", "Status"]),
    # 6. High-res imaging check for KOI-5616 (Furlan+ 2017 & Ziegler+ 2017/2018 & Kraus+ 2016)
    ("furlan17_5616", "J/AJ/153/71/table2", {"KIC": "9114614"}, ["KOI", "KIC", "Nc", "Tel"]),
    ("ziegler17_5616", "J/AJ/153/66/table9", {"KOI": "K05616"}, ["KOI", "Filter", "Det"]),
    ("ziegler18_5616", "J/AJ/155/161/table9", {"KOI": "K05616"}, ["KOI", "Qual", "Comp"]),
    ("ziegler18_2193", "J/AJ/155/161/table9", {"KOI": "K02193"}, ["KOI", "Qual", "Comp"]),
    ("ziegler18_5228", "J/AJ/155/161/table9", {"KOI": "K05228"}, ["KOI", "Qual", "Comp"]),
    # 7. Remaining SOM & MMR hits
    ("armstrong17_9114614", "J/MNRAS/465/2634/table2", {"KIC": "9114614"}, ["KIC", "theta1", "theta2"]),
    ("armstrong17_6036286", "J/MNRAS/465/2634/table2", {"KIC": "6036286"}, ["KIC", "theta1", "theta2"]),
    ("hamer24_t2_8282651", "J/AJ/167/55/table2", {"KIC": "8282651"}, ["KIC", "KOI-in", "KOI-out", "Adjacent", "2:1Dist", "3:2Dist", "Res1O", "Res2O"]),
    # 8. Morton+ 2016 table6 check for 2193.02, 5616.01, 5228.01
    ("morton16_2193.02", "J/ApJ/822/86/table6", {"KOI": "2193.02"}, ["KOI", "Per", "Rp", "Disp", "FPP", "Fail", "Kepler"]),
    ("morton16_5616.01", "J/ApJ/822/86/table6", {"KOI": "5616.01"}, ["KOI", "Per", "Rp", "Disp", "FPP", "Fail", "Kepler"]),
    ("morton16_5228.01", "J/ApJ/822/86/table6", {"KOI": "5228.01"}, ["KOI", "Per", "Rp", "Disp", "FPP", "Fail", "Kepler"]),
]


def main():
    out = {"endpoint": VIZIER_CFA, "policy": "Verified clean-vs-STDB_ERR static allowlist checks", "checks": {}, "total_bytes": 0}
    for name, tbl, filt, cols in CHECKS:
        res = fetch_checked(tbl, filt, cols)
        out["checks"][name] = {"table": tbl, "filter": filt, "cols": cols, **res}
        print(f"{res['status']:18s} [{res.get('row_count',0):2d}] {name:24s} -> {res['rows'][:2]}")
    out["total_bytes"] = total_bytes
    out_path = os.path.join(RAW_DIR, "verified_negatives_receipt.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path} ({total_bytes} bytes)")


if __name__ == "__main__":
    main()
