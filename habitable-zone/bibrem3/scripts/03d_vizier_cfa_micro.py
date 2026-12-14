#!/usr/bin/env python3
"""
Step 3d: Tiny surgical VizieR CfA check for Morton+ 2016 FPP (exact KOI keys),
Armstrong+ 2017 SOM, Hamer+ 2024 MMR, Santos+ 2019 (KIC 9114614), Mathur+ 2023
(KIC 9114614 & 8282651), and Furlan+ 2017 / Ziegler+ 2017 (KOI-5228).
Strictly allowlisted static columns ONLY.
"""
import json
import os
import re
import time
import urllib.parse
import urllib.request

RAW_DIR = os.path.join("bibrem3", "raw")
VIZIER_CFA = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
HEADERS = {"User-Agent": "static-audit-bibrem3/1.0 (allowlisted static metadata only)"}

FORBIDDEN_COL_RE = re.compile(
    r"^(t0|T0|e_t0|e_T0|E_t0|dt0|Epoch|e_Epoch|Ep|EpK|BJD|BJD0|e_BJD0|MJD|Date|"
    r"Q|Nobs|Obs|Img|TTV.*|tn|Transit|Time0|Time1|"
    r"RV|e_RV|n_RV|o_RV.*|RVS.*|RVamp|RVgof|RVchi2|RVTdur|RVtemp.*|RVNper|dr2RV.*|"
    r"EpochPh|EpochRV|XPsamp|XPcont|Tint|Nf|injEpoch|refEpoch.*)$",
    re.IGNORECASE,
)

QUERIES = [
    # Morton+ 2016 Table 6 FPP (try exact K0NNNN.01/.02 AND 2193.01)
    ("morton16_t6_K02193.01", "J/ApJ/822/86/table6", {"KOI": "K02193.01"},
     ["KOI", "HZ", "Per", "Rp", "SNR", "dsec", "rexcl", "PrEB", "PrEB2", "PrHEB", "PrHEB2",
      "PrBEB", "PrBEB2", "Prboxy", "Prlong", "fp", "pos", "sos", "Disp", "FPP", "e_FPP", "Fail", "Kepler"]),
    ("morton16_t6_K02193.02", "J/ApJ/822/86/table6", {"KOI": "K02193.02"},
     ["KOI", "HZ", "Per", "Rp", "SNR", "dsec", "rexcl", "PrEB", "PrEB2", "PrHEB", "PrHEB2",
      "PrBEB", "PrBEB2", "Prboxy", "Prlong", "fp", "pos", "sos", "Disp", "FPP", "e_FPP", "Fail", "Kepler"]),
    ("morton16_t6_K05616.01", "J/ApJ/822/86/table6", {"KOI": "K05616.01"},
     ["KOI", "HZ", "Per", "Rp", "SNR", "dsec", "rexcl", "PrEB", "PrEB2", "PrHEB", "PrHEB2",
      "PrBEB", "PrBEB2", "Prboxy", "Prlong", "fp", "pos", "sos", "Disp", "FPP", "e_FPP", "Fail", "Kepler"]),
    ("morton16_t6_K05228.01", "J/ApJ/822/86/table6", {"KOI": "K05228.01"},
     ["KOI", "HZ", "Per", "Rp", "SNR", "dsec", "rexcl", "PrEB", "PrEB2", "PrHEB", "PrHEB2",
      "PrBEB", "PrBEB2", "Prboxy", "Prlong", "fp", "pos", "sos", "Disp", "FPP", "e_FPP", "Fail", "Kepler"]),
    # Check Morton+ 2016 sample KOI format (1 row only, strictly KOI,Per,Disp,FPP,Kepler)
    ("morton16_t6_fmt_check", "J/ApJ/822/86/table6", {"Kepler": "1136*"},
     ["KOI", "HZ", "Per", "Rp", "SNR", "Disp", "FPP", "e_FPP", "Fail", "Kepler"]),
    # Furlan+ 2017 table2 for KOI=5228 & Ziegler+ 2017 table9 for KOI=K05228
    ("furlan17_t2_5228", "J/AJ/153/71/table2", {"KOI": "5228"},
     ["KOI", "KIC", "Nc", "corr", "Ncp", "Npc", "Nfp", "Rp", "Kpmag", "Tel"]),
    ("ziegler17_t9_5228", "J/AJ/153/66/table9", {"KOI": "K05228"},
     ["KOI", "imag", "Filter", "SpType", "Det"]),
    # Santos+ 2019 table3 & table5 for KIC 9114614 (wider 15" cone or exact KIC)
    ("santos19_t3_9114614_c15", "J/ApJS/244/21/table3", {"-c": "299.5670953 +45.4735302", "-c.rs": "15"},
     ["KIC", "Kpmag", "Teff", "logg", "Mass", "Prot", "E_Prot", "Sph", "E_Sph", "Fl1", "DMK", "Fl2", "Fl3", "Fl4", "Fl5"]),
    ("santos19_t4_9114614_c15", "J/ApJS/244/21/table4", {"-c": "299.5670953 +45.4735302", "-c.rs": "15"},
     ["KIC", "Kpmag", "Teff", "logg", "Mass", "Fl1", "DMK", "Fl2", "Fl3", "Fl4", "Fl5"]),
    # Mathur+ 2023 for 9114614 and 8282651 (15" cone)
    ("mathur23_9114614", "J/ApJ/952/131/table1", {"-c": "299.5670953 +45.4735302", "-c.rs": "15"},
     ["KIC", "Teff", "logg", "Mstar", "Rstar", "Age", "RUWE", "flSp", "flKOI", "flBin", "flag"]),
    ("mathur23_8282651", "J/ApJ/952/131/table1", {"-c": "284.1077688 +44.2458313", "-c.rs": "15"},
     ["KIC", "Teff", "logg", "Mstar", "Rstar", "Age", "RUWE", "flSp", "flKOI", "flBin", "flag"]),
    # Armstrong+ 2017 SOM (table2) wider 15" cone for all 3
    ("armstrong17_9114614", "J/MNRAS/465/2634/table2", {"-c": "299.5670953 +45.4735302", "-c.rs": "15"},
     ["KIC", "theta1", "theta2"]),
    ("armstrong17_8282651", "J/MNRAS/465/2634/table2", {"-c": "284.1077688 +44.2458313", "-c.rs": "15"},
     ["KIC", "theta1", "theta2"]),
    ("armstrong17_6036286", "J/MNRAS/465/2634/table2", {"-c": "289.8157219 +41.3964237", "-c.rs": "15"},
     ["KIC", "theta1", "theta2"]),
    # Hamer+ 2024 MMR for KIC 8282651 (table1 & table2 by KOI-in)
    ("hamer24_t2_2193", "J/AJ/167/55/table2", {"KOI-in": "*2193*"},
     ["KIC", "KOI-in", "KOI-out", "Adjacent", "2:1Dist", "3:2Dist", "4:3Dist", "3:1Dist", "Res1O", "Res2O"]),
    # Swift+ 2015 FPP for 5228 (range)
    ("swift15_fpp_5228", "J/ApJS/218/26/table4", {"KOI": "5228..5229"},
     ["KOI", "f_KOI", "FPP", "f_FPP", "P", "fps", "fpv"]),
]

total_bytes = 0
last_req = 0.0


def fetch_vizier(params):
    global total_bytes, last_req
    now = time.time()
    wait = 1.05 - (now - last_req)
    if wait > 0:
        time.sleep(wait)
    url = VIZIER_CFA + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers=HEADERS)
    last_req = time.time()
    with urllib.request.urlopen(req, timeout=45) as resp:
        raw = resp.read()
        total_bytes += len(raw)
        return raw.decode("utf-8", errors="replace"), len(raw)


def parse_tsv_rows(tsv_text):
    rows = []
    cols = None
    seen_dashes = False
    for line in tsv_text.splitlines():
        if line.startswith("#") or not line.strip():
            if not line.strip():
                cols = None
                seen_dashes = False
            continue
        parts = [p.strip() for p in line.split("\t")]
        if cols is None:
            cols = parts
            for c in cols:
                if FORBIDDEN_COL_RE.match(c):
                    raise RuntimeError(f"POLICY VIOLATION in returned header: '{c}'")
            seen_dashes = False
        elif not seen_dashes:
            if all(set(p) <= set("-") and len(p) >= 1 for p in parts if p):
                seen_dashes = True
        else:
            row = {k: v for k, v in zip(cols, parts) if v != ""}
            if row:
                rows.append(row)
    return rows


def main():
    receipt = {"endpoint": VIZIER_CFA, "policy": "VizieR CfA micro-patch static allowlist only", "queries": {}, "total_bytes": 0}
    for name, table, filt, cols in QUERIES:
        for c in cols:
            if FORBIDDEN_COL_RE.match(c):
                raise RuntimeError(f"BLOCKED {name}: {c}")
        params = {"-source": table, "-out": ",".join(cols), "-out.max": "25"}
        params.update(filt)
        try:
            txt, nb = fetch_vizier(params)
            rows = parse_tsv_rows(txt)
            receipt["queries"][name] = {"table": table, "filter": filt, "allowlisted_cols": cols, "bytes": nb, "row_count": len(rows), "rows": rows}
            print(f"[{len(rows):2d}] {name:26s} -> {rows[:3]}")
        except Exception as e:
            receipt["queries"][name] = {"table": table, "error": str(e)}
            print(f"[ER] {name:26s} -> {e}")
    receipt["total_bytes"] = total_bytes
    out_path = os.path.join(RAW_DIR, "vizier_cfa_micro_receipt.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(receipt, f, indent=2)
    print(f"Wrote {out_path} ({total_bytes} bytes)")


if __name__ == "__main__":
    main()
