#!/usr/bin/env python3
"""
Step 3c: Surgical VizieR CfA patch for SIMBAD-confirmed static tables where
string/zero-padded KIC or KOI filter syntax caused false-zeros in 03a/03b.
Uses positional cone search (-c, -c.rs=5) for positional tables and verified
substring/exact keys for non-positional tables, with the EXACT same programmatic
forbidden-column guard.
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

TARGETS = [
    {"label": "KIC_9114614", "kic": "9114614", "koi_int": "5616", "koi_k0": "K05616", "ra": 299.56709527261, "dec": 45.47353017068},
    {"label": "KIC_8282651", "kic": "8282651", "koi_int": "2193", "koi_k0": "K02193", "ra": 284.1077687503499, "dec": 44.24583126534001},
    {"label": "KIC_6036286", "kic": "6036286", "koi_int": "5228", "koi_k0": "K05228", "ra": 289.8157218829, "dec": 41.396423715119994},
]

total_bytes = 0
last_req = 0.0


def assert_allowlist_safe(cols, ctx):
    for c in cols:
        if FORBIDDEN_COL_RE.match(c):
            raise RuntimeError(f"POLICY VIOLATION BLOCKED in {ctx}: '{c}'")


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


def build_patch_queries(t):
    coord = f"{t['ra']:.7f} {t['dec']:+.7f}"
    cone5 = {"-c": coord, "-c.rs": "5"}
    kic = t["kic"]
    koi_int = t["koi_int"]
    return [
        # Morton+ 2016 FPP (check table5 by cone & table6 by ~KOI substring)
        ("morton16_t5_cone", "J/ApJ/822/86/table5", cone5,
         ["KIC", "KOI", "Np", "M*", "R*", "Teff", "logg", "[Fe/H]", "Dist"]),
        ("morton16_t6_fpp_match", "J/ApJ/822/86/table6", {"KOI": f"~*{koi_int}*"},
         ["KOI", "HZ", "Per", "Rp", "SNR", "dsec", "rexcl", "PrEB", "PrEB2", "PrHEB", "PrHEB2",
          "PrBEB", "PrBEB2", "Prboxy", "Prlong", "fp", "pos", "sos", "Disp", "FPP", "e_FPP", "Fail", "Kepler"]),
        # Berger+ 2020 planets by cone (catches KIC 6036286 if zero-padded)
        ("berger20_planets_cone", "J/AJ/160/108/table1", cone5,
         ["KIC", "KOI", "KOIs", "PD", "Radius", "E_Radius", "e_Radius", "a", "Flux", "Flag"]),
        # Armstrong+ 2017 SOM by cone
        ("armstrong17_som_cone", "J/MNRAS/465/2634/table2", cone5,
         ["KIC", "theta1", "theta2"]),
        # Hamer+ 2024 MMR by cone
        ("hamer24_mmr_cone", "J/AJ/167/55/table2", cone5,
         ["KIC", "KOI-in", "KOI-out", "Adjacent", "2:1Dist", "3:2Dist", "4:3Dist", "3:1Dist", "Res1O", "Res2O"]),
        # Santos+ 2019 table3, table4, table5 by cone (NO Q!)
        ("santos19_t3_cone", "J/ApJS/244/21/table3", cone5,
         ["KIC", "Kpmag", "Teff", "logg", "Mass", "Prot", "E_Prot", "Sph", "E_Sph", "Fl1", "DMK", "Fl2", "Fl3", "Fl4", "Fl5"]),
        ("santos19_t5_cone", "J/ApJS/244/21/table5", cone5,
         ["KIC", "Kpmag", "Teff", "logg", "Mass", "Prot1", "E_Prot1", "Sph1", "Prot2", "E_Prot2", "Sph2", "Fl1", "DMK", "Fl2", "Fl3", "Fl4", "Fl5"]),
        # Mazeh+ 2015, McQuillan+ 2013, Walkowicz+ 2013, Mathur+ 2023 by cone
        ("mazeh15_cone", "J/ApJ/801/3/table1", cone5,
         ["KOI", "KIC", "Teff", "log(g)", "Prot", "e_Prot", "Rvar", "LPH", "w", "D", "N", "C", "G", "T", "F", "R"]),
        ("mcquillan13_cone", "J/ApJ/775/L11/table1", cone5,
         ["KOI", "KIC", "Teff", "Rp", "Porb", "Prot", "e_Prot", "Rvar", "Flag"]),
        ("walkowicz13_cone", "J/MNRAS/436/1883/table2", cone5,
         ["KIC", "KOI", "Teff", "logg", "logVar", "Per", "e_Per", "Ro", "Age"]),
        ("mathur23_cone", "J/ApJ/952/131/table1", cone5,
         ["KIC", "Teff", "logg", "Mstar", "Rstar", "Age", "RUWE", "flSp", "flKOI", "flBin", "flag"]),
        # Furlan+ 2017 & Ziegler+ 2017 Robo-AO by cone (catches KOI-5228!)
        ("furlan17_t2_cone", "J/AJ/153/71/table2", cone5,
         ["KOI", "KIC", "Nc", "corr", "Ncp", "Npc", "Nfp", "Rp", "Kpmag", "Tel"]),
        ("furlan17_t3_koi", "J/AJ/153/71/table3", {"KOI": koi_int},
         ["KOI", "KIC", "Nc", "corr", "Tel", "Inst", "Flt", "PSF", "Dmag", "Sep"]),
        ("ziegler17_t9_cone", "J/AJ/153/66/table9", cone5,
         ["KOI", "imag", "Filter", "SpType", "Det"]),
        # Ofir+ 2013 & Swift+ 2015 FPP
        ("ofir13_cone", "J/A+A/555/A58/fits", cone5,
         ["KOI", "New", "Per", "e_Per", "Depth", "r/R*", "d/R*", "incl", "Rp", "a", "Teq"]),
        ("swift15_fpp_exact", "J/ApJS/218/26/table4", {"KOI": f"{koi_int}.01"},
         ["KOI", "f_KOI", "FPP", "f_FPP", "P", "fps", "fpv"]),
        # DR25 kic by cone
        ("thompson18_kic_cone", "J/ApJS/235/38/kic", cone5,
         ["KIC", "PapVII", "M17", "HZ", "FP"]),
        # Gaidos+ 2016 M-dwarfs (SIMBAD ref 2016MNRAS.457.2877G for KIC 6036286)
        ("gaidos16_mdwarf_cone", "J/MNRAS/457/2877/table1", cone5,
         ["KIC", "Teff", "R*", "M*", "Prot"]),
    ]


def main():
    receipt = {
        "endpoint": VIZIER_CFA,
        "policy": "VizieR CfA surgical cone/format patch, programmatically enforced static allowlist only",
        "targets": {},
        "total_bytes": 0,
    }
    for t in TARGETS:
        label = t["label"]
        receipt["targets"][label] = {}
        queries = build_patch_queries(t)
        for qname, table, filt, cols in queries:
            assert_allowlist_safe(cols, f"{label}:{qname}")
        print(f"=== {label} ===")
        for qname, table, filt, cols in queries:
            params = {"-source": table, "-out": ",".join(cols), "-out.max": "25"}
            params.update(filt)
            try:
                txt, nb = fetch_vizier(params)
                rows = parse_tsv_rows(txt)
                receipt["targets"][label][qname] = {
                    "table": table,
                    "filter": filt,
                    "allowlisted_cols": cols,
                    "bytes": nb,
                    "row_count": len(rows),
                    "rows": rows,
                }
                if rows:
                    print(f"  [HIT {len(rows):2d}] {qname:24s} -> {rows}")
            except Exception as e:
                receipt["targets"][label][qname] = {"table": table, "error": str(e)}
                print(f"  [ERR   ] {qname:24s}: {e}")

    receipt["total_bytes"] = total_bytes
    out_path = os.path.join(RAW_DIR, "vizier_cfa_patch_receipt.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(receipt, f, indent=2)
    print(f"Wrote {out_path} ({total_bytes} bytes total)")


if __name__ == "__main__":
    main()
