#!/usr/bin/env python3
"""
Step 3a: Query VizieR CfA mirror (vizier.cfa.harvard.edu) for core astrometry,
multiplicity, field EBs/variables, and KOI/planet/FPP static metadata
using STRICTLY allowlisted static columns ONLY.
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
    {
        "label": "KIC_9114614",
        "kic": "9114614",
        "koi_int": "5616",
        "koi_k0": "K05616",
        "tic": "268931174",
        "gaia_dr3": "2085190786673131008",
        "ra": 299.56709527261,
        "dec": 45.47353017068,
        "p_exp": 117.68022408,
    },
    {
        "label": "KIC_8282651",
        "kic": "8282651",
        "koi_int": "2193",
        "koi_k0": "K02193",
        "tic": "164671623",
        "gaia_dr3": "2106617691313437568",
        "ra": 284.1077687503499,
        "dec": 44.24583126534001,
        "p_exp": 104.53904250,
    },
    {
        "label": "KIC_6036286",
        "kic": "6036286",
        "koi_int": "5228",
        "koi_k0": "K05228",
        "tic": "394173057",
        "gaia_dr3": "2101470843027211904",
        "ra": 289.8157218829,
        "dec": 41.396423715119994,
        "p_exp": 72.1786,
    },
]

# Per-target allowlisted static queries
def build_queries(t):
    coord = f"{t['ra']:.7f} {t['dec']:+.7f}"
    kic = t["kic"]
    koi_int = t["koi_int"]
    koi_k0 = t["koi_k0"]
    gaia = t["gaia_dr3"]
    tic = t["tic"]
    return [
        # Gaia DR3 exact + 20" neighborhood
        ("gaia_dr3_target", "I/355/gaiadr3", {"Source": gaia},
         ["Source", "RA_ICRS", "DE_ICRS", "Plx", "e_Plx", "RPlx", "PM", "pmRA", "e_pmRA", "pmDE", "e_pmDE",
          "epsi", "sepsi", "IPDgofha", "IPDfmp", "IPDfow", "RUWE", "Dup", "Gmag", "e_Gmag", "BP-RP",
          "E(BP/RP)", "VarFlag", "NSS", "Teff", "logg", "[Fe/H]", "Dist", "AG"]),
        ("gaia_dr3_nearby_20arcsec", "I/355/gaiadr3", {"-c": coord, "-c.rs": "20", "-sort": "_r"},
         ["_r", "Source", "Plx", "e_Plx", "pmRA", "pmDE", "RUWE", "IPDfmp", "Gmag", "BP-RP", "VarFlag", "NSS"]),
        ("gaia_dr3_varclass", "I/358/vclassre", {"Source": gaia},
         ["Source", "Classifier", "Class", "ClassSc"]),
        ("tic82", "IV/39/tic82", {"TIC": tic},
         ["TIC", "GAIA", "KIC", "S/G", "Plx", "e_Plx", "Gmag", "Tmag", "Teff", "logg",
          "Rad", "Mass", "rho", "LClass", "Dist", "Rcont", "Disp", "m_TIC"]),
        ("elbadry21_s1", "J/MNRAS/506/2269/catalog", {"Source1": gaia},
         ["Source1", "Source2", "Plx1", "Plx2", "pmRA1", "pmRA2", "pmDE1", "pmDE2", "RUWE1", "RUWE2", "Gmag1", "Gmag2", "theta", "sepAU", "BinType", "R"]),
        ("elbadry21_s2", "J/MNRAS/506/2269/catalog", {"Source2": gaia},
         ["Source1", "Source2", "Plx1", "Plx2", "pmRA1", "pmRA2", "pmDE1", "pmDE2", "RUWE1", "RUWE2", "Gmag1", "Gmag2", "theta", "sepAU", "BinType", "R"]),
        # Field EBs & Variables (strictly NO BJD0 / Epoch!)
        ("kirk16_eb_exact", "J/AJ/151/68/catalog", {"KIC": kic},
         ["KIC", "Per", "e_Per", "Morph", "Kpmag", "Teff", "HB", "DV"]),
        ("kirk16_eb_nearby_60arcsec", "J/AJ/151/68/catalog", {"-c": coord, "-c.rs": "60", "-sort": "_r"},
         ["_r", "KIC", "Per", "e_Per", "Morph", "Kpmag", "Teff"]),
        ("vsx_nearby_60arcsec", "B/vsx/vsx", {"-c": coord, "-c.rs": "60", "-sort": "_r"},
         ["_r", "Name", "Type", "max", "min", "Period"]),
        # DR25 & DR24 static metadata + ephemeris matching (NO Epoch, NO TTV!)
        ("thompson18_dr25_kic", "J/ApJS/235/38/kic", {"KIC": kic},
         ["KIC", "PapVII", "M17", "HZ", "FP"]),
        ("thompson18_dr25_ephemmatch", "J/ApJS/235/38/table8", {"KIC": kic},
         ["KIC", "Pl", "Parent", "Prat", "Sep", "DRow", "DCol", "Kpmag", "Dmag", "Drat", "Mech", "Flag"]),
        ("thompson18_dr25_hz", "J/ApJS/235/38/table7", {"KIC": kic},
         ["KOI", "f_KOI", "KIC", "Kepler", "Per", "Rp", "Sp", "Tstar", "Rstar", "MES", "Score"]),
        ("coughlin16_dr24_tce", "J/ApJS/224/12/tce", {"KIC": kic},
         ["KIC", "FP", "P", "Period", "Dur", "MES", "LPP-DV", "S-oe-dv", "S-sec-dv", "S-pos-dv"]),
        ("coughlin16_dr24_ephemmatch", "J/ApJS/224/12/table2", {"KIC": kic},
         ["KIC", "P", "Parent", "Prat", "Dist", "dRow", "dCol", "Kpmag", "dmag", "Drat", "Cont", "Flag"]),
        # KOI catalogs (strictly NO Epoch / T0 / t0!)
        ("mullally15_kois", "J/ApJS/217/31/KOIs", {"KIC": kic},
         ["n_KOI", "KOI", "KIC", "TCE", "FP", "V-Shape", "Flag", "Per", "e_Per", "Depth", "e_Depth", "Rad", "E_Rad", "e_Rad"]),
        ("rowe15_table1", "J/ApJS/217/16/table1", {"KIC": kic},
         ["KIC", "KOI", "Np", "Nt", "Teff", "log(g)", "[Fe/H]", "R*", "pP"]),
        ("rowe15_table4", "J/ApJS/217/16/table4", {"KIC": kic},
         ["KOI", "KIC", "P", "f_P", "e_P", "Rp", "E_Rp", "e_Rp", "b", "Rp/R*", "Depth", "Tdur", "S/N"]),
        ("burke14_kois", "J/ApJS/210/19/table1", {"KIC": kic},
         ["KOI", "KIC", "Per", "Depth", "b", "Dur", "Rp/R*", "SNR", "Rp", "Teq", "St", "New"]),
        ("batalha13_table9", "J/ApJS/204/24/table9", {"KIC": kic},
         ["KOI", "T", "KIC", "Kpmag", "Per", "e_Per", "Rp", "a", "Teq", "Dur", "Depth", "r/R*", "b", "SNR"]),
        # Validation / FPP & Gaia-Kepler properties (NO TTV?!)
        ("morton16_table6_fpp", "J/ApJ/822/86/table6", {"KOI": f"{koi_k0}*"},
         ["KOI", "HZ", "Per", "Rp", "SNR", "dsec", "rexcl", "PrEB", "PrEB2", "PrHEB", "PrHEB2",
          "PrBEB", "PrBEB2", "Prboxy", "Prlong", "fp", "pos", "sos", "Disp", "FPP", "e_FPP", "Fail", "Kepler"]),
        ("berger18_stars", "J/ApJ/866/99/table1", {"KIC": kic},
         ["Np", "KIC", "Gaia", "Teff", "Dist", "R*", "E_R*", "e_R*", "Evol", "Bin"]),
        ("berger18_planets", "J/ApJ/866/99/table2", {"KIC": kic},
         ["KIC", "KOI", "Rp", "E_Rp", "e_Rp", "Fp", "Bin"]),
        ("berger20_stars_in", "J/AJ/159/280/table1", {"KIC": kic},
         ["KIC", "plx", "e_plx", "[Fe/H]", "RUWE", "Ncomp", "KsCorr", "State"]),
        ("berger20_stars_out", "J/AJ/159/280/table2", {"KIC": kic},
         ["KIC", "Mass", "E_Mass", "e_Mass", "Teff", "logg", "[Fe/H]", "Rad", "E_Rad", "e_Rad", "rho", "Lum", "Age", "f_Age", "Dist"]),
        ("berger20_planets", "J/AJ/160/108/table1", {"KIC": kic},
         ["KIC", "KOI", "KOIs", "PD", "Radius", "E_Radius", "e_Radius", "a", "Flux", "Flag"]),
        ("swift15_stars", "J/ApJS/218/26/table5", {"KIC": kic},
         ["KOI", "KIC", "Npl", "M*", "R*", "Teff", "[Fe/H]", "Prot", "Kpmag"]),
        ("swift15_lc_fits", "J/ApJS/218/26/table1", {"KOI": f"{koi_int}..{koi_int}.99"},
         ["KOI", "f_KOI", "Per", "dPer", "Rp/R*", "dRp/R*", "Ttot", "b"]),
        ("swift15_fpp", "J/ApJS/218/26/table4", {"KOI": f"{koi_int}..{koi_int}.99"},
         ["KOI", "f_KOI", "FPP", "f_FPP", "P", "fps", "fpv"]),
        ("armstrong17_som", "J/MNRAS/465/2634/table2", {"KIC": kic},
         ["KIC", "theta1", "theta2"]),
        ("hamer24_mmr", "J/AJ/167/55/table2", {"KIC": kic},
         ["KIC", "KOI-in", "KOI-out", "Adjacent", "2:1Dist", "3:2Dist", "4:3Dist", "3:1Dist", "Res1O", "Res2O"]),
        ("lu24_planets", "J/AJ/168/92/table4", {"KIC": kic},
         ["KIC", "Type", "Rp", "e_Rp", "Per"]),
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
        "policy": "VizieR CfA mirror core astrometry/multiplicity/EB/KOI/FPP static allowlist only",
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
                    print(f"  [HIT {len(rows):2d}] {qname:28s} -> {rows[0]}")
            except Exception as e:
                receipt["targets"][label][qname] = {"table": table, "error": str(e)}
                print(f"  [ERR   ] {qname:28s}: {e}")

    receipt["total_bytes"] = total_bytes
    out_path = os.path.join(RAW_DIR, "vizier_cfa_core_receipt.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(receipt, f, indent=2)
    print(f"Wrote {out_path} ({total_bytes} bytes total)")


if __name__ == "__main__":
    main()
