#!/usr/bin/env python3
"""
Step 3b: Query VizieR CfA mirror (vizier.cfa.harvard.edu) for:
  - Ephemeris matching / field contamination artifacts (Coughlin+ 2014)
  - Independent searches / alternative period claims / single-transit catalogs
  - Starlight modulations / stellar rotation & activity (NO Q / quarters!)
  - High-resolution imaging static companion & contrast-limit summaries (NO Date/MJD/Nobs/Img/Q!)

Strictly allowlisted static metadata columns ONLY, programmatically enforced.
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


def build_queries(t):
    kic = t["kic"]
    koi_int = t["koi_int"]
    koi_k0 = t["koi_k0"]
    coord = f"{t['ra']:.7f} {t['dec']:+.7f}"
    return [
        # Ephemeris matching / contamination artifacts (Coughlin+ 2014, strictly NO BJD!)
        ("coughlin14_t1", "J/AJ/147/119/table1", {"KIC": kic},
         ["Type", "KOI", "FP", "KEB", "GEB", "KIC", "Per", "Depth", "Kpmag"]),
        ("coughlin14_t2_child", "J/AJ/147/119/table2", {"KIC": kic},
         ["Cont", "KOI", "KIC", "PName", "PKIC", "P", "P1:P2", "Dist", "oX", "oY", "Kpmag", "dmag", "D2/D1", "F"]),
        ("coughlin14_t2_parent", "J/AJ/147/119/table2", {"PKIC": kic},
         ["Cont", "KOI", "KIC", "PName", "PKIC", "P", "P1:P2", "Dist", "oX", "oY", "Kpmag", "dmag", "D2/D1", "F"]),
        # Independent searches / alt periods / single transits (NO Epoch/Ep/t0/Q!)
        ("huang13_t2_koi", "J/MNRAS/429/2001/table2", {"KIC": kic},
         ["KOI", "KIC", "PerK", "Per", "l_Dip", "Dip", "SNR", "DSP", "Com"]),
        ("huang13_t3_fp", "J/MNRAS/429/2001/table3", {"KIC": kic},
         ["KIC", "PerK", "Per", "Xdisp", "Ydisp", "SNR"]),
        ("huang13_t5_cand", "J/MNRAS/429/2001/table5", {"KIC": kic},
         ["KIC", "Per", "e_Per", "Rp", "e_Rp", "Rp/R*", "b", "SNR", "DSP", "Com"]),
        ("ofir13_fits", "J/A+A/555/A58/fits", {"KOI": f"*{koi_int}*"},
         ["KOI", "New", "Per", "e_Per", "Depth", "r/R*", "d/R*", "incl", "Rp", "a", "Teq"]),
        ("kawahara19_clean", "J/AJ/157/218/table3", {"KIC": kic},
         ["KIC", "KOI", "Kepler", "Rp", "P", "E_P", "e_P", "b"]),
        ("kunimoto20_cands", "J/AJ/159/124/table5", {"KIC": kic},
         ["KIC", "P", "R", "a", "Teq", "S/N", "FPP", "Status", "Note"]),
        # Rotation / Starlight Modulations / Activity (STRICTLY NO Q / quarters!)
        ("mcquillan14_rot", "J/ApJS/211/24/table1", {"KIC": kic},
         ["KIC", "Teff", "log(g)", "Mass", "Prot", "e_Prot", "Rper", "LPH", "w"]),
        ("mcquillan14_norot", "J/ApJS/211/24/table2", {"KIC": kic},
         ["KIC", "Teff", "log(g)", "Mass", "Prot", "e_Prot", "LPH", "w"]),
        ("santos19_rot_mk", "J/ApJS/244/21/table3", {"KIC": kic},
         ["KIC", "Kpmag", "Teff", "logg", "Mass", "Prot", "E_Prot", "Sph", "E_Sph", "Fl1", "DMK", "Fl2", "Fl3", "Fl4", "Fl5"]),
        ("santos19_norot_mk", "J/ApJS/244/21/table4", {"KIC": kic},
         ["KIC", "Kpmag", "Teff", "logg", "Mass", "Fl1", "DMK", "Fl2", "Fl3", "Fl4", "Fl5"]),
        ("santos21_rot_gf", "J/ApJS/255/17/table1", {"KIC": kic},
         ["KIC", "Kpmag", "Teff", "logg", "Mass", "Prot", "E_Prot", "Sph", "E_Sph", "flag1", "flag2", "flag3", "flag4", "flag5"]),
        ("mazeh15_koi_rot", "J/ApJ/801/3/table1", {"KIC": kic},
         ["KOI", "KIC", "Teff", "log(g)", "Prot", "e_Prot", "Rvar", "LPH", "w", "D", "N", "C", "G", "T", "F", "R"]),
        ("mcquillan13_koi_rot", "J/ApJ/775/L11/table1", {"KIC": kic},
         ["KOI", "KIC", "Teff", "Rp", "Porb", "Prot", "e_Prot", "Rvar", "Flag"]),
        ("reinhold13_rot", "J/A+A/560/A4/table", {"KIC": kic},
         ["KIC", "P1", "e_P1", "P2", "e_P2", "Teff", "logg", "Rvar"]),
        ("walkowicz13_koi_var", "J/MNRAS/436/1883/table2", {"KIC": kic},
         ["KIC", "KOI", "Teff", "logg", "logVar", "Per", "e_Per", "Ro", "Age"]),
        ("mathur23_activity", "J/ApJ/952/131/table1", {"KIC": kic},
         ["KIC", "Teff", "logg", "Mstar", "Rstar", "Age", "RUWE", "flSp", "flKOI", "flBin", "flag"]),
        ("gaidos23_timetable", "J/MNRAS/520/5283/table1", {"-c": coord, "-c.rs": "5"},
         ["Name", "Teff", "[Fe/H]", "Prot", "e_Prot", "f_Prot", "Age", "e_Age", "Agecorr", "Fail"]),
        # High-res imaging static multiplicity summaries & companion limits (NO Date/MJD/Nobs/Img/Q!)
        ("furlan17_t2_summary", "J/AJ/153/71/table2", {"KIC": kic},
         ["KOI", "KIC", "Nc", "corr", "Ncp", "Npc", "Nfp", "Rp", "Kpmag", "Tel"]),
        ("furlan17_t3_limits", "J/AJ/153/71/table3", {"KIC": kic},
         ["KOI", "KIC", "Nc", "corr", "Tel", "Inst", "Flt", "PSF", "Dmag", "Sep"]),
        ("furlan17_t8_companions", "J/AJ/153/71/table8", {"KIC1": kic},
         ["KOI", "m_KOI", "corr", "KIC1", "KIC2", "Sep", "e_Sep", "PA", "e_PA", "Dimag", "DLP600"]),
        ("furlan17_comp_corr", "J/AJ/153/71/companions", {"KOI": koi_int},
         ["Orbit", "KOI", "m_KOI", "Nc", "Avg", "e_Avg"]),
        ("ziegler17_t4_sec_in", "J/AJ/153/66/table4", {"KOI": koi_int},
         ["KOI", "Filter", "Signi", "Sep", "e_Sep", "PA", "Dmag", "e_Dmag", "SpType", "DetHigh", "DetLow", "NKOI"]),
        ("ziegler17_t5_sec_out", "J/AJ/153/66/table5", {"KOI": koi_int},
         ["KOI", "Filter", "Signi", "Sep", "e_Sep", "PA", "Dmag", "e_Dmag", "SpType", "DetHigh", "DetLow", "NKOI"]),
        ("ziegler17_t6_lik_in", "J/AJ/153/66/table6", {"KOI": koi_int},
         ["KOI", "Filter", "Signi", "Sep", "e_Sep", "PA", "Dmag", "e_Dmag", "SpType", "DetHigh", "DetLow", "NKOI"]),
        ("ziegler17_t7_lik_out", "J/AJ/153/66/table7", {"KOI": koi_int},
         ["KOI", "Filter", "Signi", "Sep", "e_Sep", "PA", "Dmag", "e_Dmag", "SpType", "DetHigh", "DetLow", "NKOI"]),
        ("ziegler17_t9_list", "J/AJ/153/66/table9", {"KOI": koi_k0},
         ["KOI", "imag", "Filter", "SpType", "Det"]),
        ("ziegler18_t9_list", "J/AJ/155/161/table9", {"KOI": koi_k0},
         ["KOI", "Np", "Kpmag", "Qual", "Comp"]),
        ("kraus16_t1", "J/AJ/152/8/table1", {"KOI": f"*{koi_int}*"},
         ["Type", "KOI", "I/PSF", "Iml", "NRMl", "NRMc", "Kpmag", "Ksmag", "Kepler"]),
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


def main():
    receipt = {
        "endpoint": VIZIER_CFA,
        "policy": "VizieR CfA mirror ephemeris-match/alt-search/rotation/imaging-summary static allowlist only",
        "targets": {},
        "total_bytes": 0,
    }
    for t in TARGETS:
        label = t["label"]
        receipt["targets"][label] = {}
        queries = build_queries(t)
        for qname, table, filt, cols in queries:
            assert_allowlist_safe(cols, f"{label}:{qname}")
        print(f"=== {label} ===")
        for qname, table, filt, cols in queries:
            params = {"-source": table, "-out": ",".join(cols), "-out.max": "50"}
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
                    print(f"  [HIT {len(rows):2d}] {qname:24s} -> {rows[0]}")
            except Exception as e:
                receipt["targets"][label][qname] = {"table": table, "error": str(e)}
                print(f"  [ERR   ] {qname:24s}: {e}")

    receipt["total_bytes"] = total_bytes
    out_path = os.path.join(RAW_DIR, "vizier_cfa_risk_rot_ao_receipt.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(receipt, f, indent=2)
    print(f"Wrote {out_path} ({total_bytes} bytes total)")


if __name__ == "__main__":
    main()
