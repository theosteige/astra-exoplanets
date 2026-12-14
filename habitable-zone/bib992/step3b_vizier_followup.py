#!/usr/bin/env python3
"""Step 3b: Follow-up strictly allowlisted CfA VizieR queries using verified ID formats & small cones.

Re-checks tables that returned 0 rows under KIC/wildcard filters due to table-specific
KOI string formatting (e.g. K01877, KOI-1877, 1877.01) and checks neighbor EB/single-transit risks.
"""
import json
import urllib.parse
import urllib.request
from pathlib import Path

OUT_DIR = Path("./bib992")
VIZIER_TSV = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"

RA_DEG = 284.43029866866
DEC_DEG = 47.64173884864
GAIA_DR3_ID = "2131432706679279104"
CONE_5 = {"-c": f"{RA_DEG:.7f}+{DEC_DEG:.7f}", "-c.rs": "5"}
CONE_15 = {"-c": f"{RA_DEG:.7f}+{DEC_DEG:.7f}", "-c.rs": "15"}

FORBIDDEN_COL_TOKENS = {
    "date", "mjd", "hjd", "bjd", "epoch", "t0", "tperi", "teclp", "tecls",
    "ttv", "quarter", "nq", "obs", "fg", "fbp", "frp", "flux", "rv", "rvel",
    "hrv", "vcm", "velmean", "start", "end", "peak", "time", "rvs", "xpcont",
    "xpsamp", "fits", "file", "q1-12", "tn", "epk", "ep",
}

SCHEMAS = json.loads((OUT_DIR / "vizier_schemas.json").read_text())["schemas"]
VERIFIED_COLS = {}
for cat_info in SCHEMAS.values():
    for tbl in cat_info.get("tables", []):
        VERIFIED_COLS[tbl["table_name"]] = {f["name"] for f in tbl["fields"]}

net_log = []


def assert_allowlist_safe(table: str, cols: list[str]) -> None:
    for c in cols:
        low = c.lower()
        if low in FORBIDDEN_COL_TOKENS or low == "q":
            raise ValueError(f"Forbidden column '{c}' in allowlist for {table}")
        for tok in ("epoch", "bjd", "mjd", "hjd", "date", "ttv", "quarter", "flux", "rvel", "tperi", "tecl"):
            if tok in low:
                raise ValueError(f"Forbidden token '{tok}' in column '{c}' for {table}")


def query_vizier(table: str, cols: list[str], filters: dict[str, str], label: str) -> list[dict]:
    assert_allowlist_safe(table, cols)
    schema_cols = VERIFIED_COLS.get(table)
    if schema_cols is None:
        raise ValueError(f"Table {table} not in verified schemas!")
    for c in cols:
        if c not in ("_r",) and c not in schema_cols:
            raise ValueError(f"Column '{c}' not in verified schema for {table}")

    params = [("-source", table), ("-out.max", "50"), ("-out.form", "tab")]
    for c in cols:
        params.append(("-out", c))
    for k, v in filters.items():
        params.append((k, v))

    url = f"{VIZIER_TSV}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(url, headers={"User-Agent": "bib992-static-research/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=20) as resp:
            raw = resp.read()
            net_log.append({"label": label, "table": table, "url": url, "bytes": len(raw), "status": resp.status})
    except Exception as e:
        net_log.append({"label": label, "table": table, "url": url, "bytes": 0, "error": str(e)})
        return [{"_error": str(e)}]

    lines = raw.decode("utf-8", errors="replace").splitlines()
    data_lines = [ln for ln in lines if ln and not ln.startswith("#")]
    if len(data_lines) < 3:
        return []
    header = [h.strip() for h in data_lines[0].split("\t")]
    rows = []
    for ln in data_lines[3:]:
        parts = [p.strip() for p in ln.split("\t")]
        if len(parts) < len(header):
            parts += [""] * (len(header) - len(parts))
        rows.append(dict(zip(header, parts)))
    return rows


FOLLOWUP_QUERIES = [
    # Gaia DR3 paramp without tight 5" cone (ICRS J2016 vs J2000 PM offset is ~0.4")
    ("gaia_dr3_paramp_cone15", "I/355/paramp",
     ["Source", "Pstar", "Pbin", "Teff", "logg", "[Fe/H]", "Dist", "A0", "AG", "E(BP-RP)",
      "GMAG", "Rad", "Rad-Flame", "Lum-Flame", "Mass-Flame", "Age-Flame"],
     {**CONE_15, "Source": GAIA_DR3_ID}),
    # DR25 KOI (Thompson+ 2018) via cone + KIC
    ("dr25_kic_cone", "J/ApJS/235/38/kic", ["KIC", "PapVII", "M17", "Ninv", "Nscr", "HZ", "FP"], CONE_5),
    ("dr25_t7_kepler992", "J/ApJS/235/38/table7",
     ["KOI", "f_KOI", "KIC", "Kepler", "Per", "Rp", "E_Rp", "e_Rp", "Tstar", "Rstar", "MES", "Score"],
     {"Kepler": "*992*"}),
    ("dr25_t7_koi", "J/ApJS/235/38/table7",
     ["KOI", "f_KOI", "KIC", "Kepler", "Per", "Rp", "E_Rp", "e_Rp", "Tstar", "Rstar", "MES", "Score"],
     {"KOI": "*1877*"}),
    ("q1_16_koi_cone", "J/ApJS/217/31/KOIs",
     ["KOI", "KIC", "TCE", "FP", "V-Shape", "Flag", "Per", "e_Per", "Depth", "Rad", "P"],
     CONE_5),
    # Morton+ 2016 validation & FPP
    ("morton2016_t3_k01877", "J/ApJ/822/86/table3",
     ["KOI", "Kepler", "Per", "Rp", "Teff", "logg", "R*", "M*"],
     {"KOI": "K01877*"}),
    ("morton2016_t3_cone", "J/ApJ/822/86/table3",
     ["KOI", "Kepler", "Per", "Rp", "Teff", "logg", "R*", "M*"],
     CONE_5),
    ("morton2016_t6_k01877", "J/ApJ/822/86/table6",
     ["KOI", "HZ", "Per", "dsec", "PrEB", "PrEB2", "PrHEB", "PrHEB2", "PrBEB", "PrBEB2", "fp", "FPP", "e_FPP"],
     {"KOI": "K01877*"}),
    # CKS X table1 (includes SB2 flag!)
    ("cks10_t1_cone", "J/AJ/163/179/table1",
     ["KOI", "Gaia", "Ksmag", "Gplx", "Teff", "FeH", "vsini", "rstar", "Mstar", "Rstar", "rho", "age", "plx", "prov", "SB2", "CXM"],
     CONE_5),
    # Kraus+ 2016 Keck NIRC2 AO & NRM (exact KOI format: KOI-1877 or 1877 or cone)
    ("kraus2016_t1_cone", "J/AJ/152/8/table1",
     ["Type", "KOI", "I/PSF", "Iml", "NRMl", "NRMc", "Kpmag", "Ksmag", "Teff", "Mass1", "UDist", "CDist", "Kepler"],
     CONE_5),
    ("kraus2016_t2_koi1877", "J/AJ/152/8/table2",
     ["KOI", "I/PSF", "Iml", "NRMc", "Nf", "L15", "L20", "L30", "L40-160"],
     {"KOI": "1877"}),
    ("kraus2016_t2_k01877", "J/AJ/152/8/table2",
     ["KOI", "I/PSF", "Iml", "NRMc", "Nf", "L15", "L20", "L30", "L40-160"],
     {"KOI": "KOI-1877"}),
    ("kraus2016_t3_koi1877", "J/AJ/152/8/table3",
     ["Type", "KOI", "m_KOI", "dKmag", "e_dKmag", "Sep", "e_Sep", "PA", "e_PA"],
     {"KOI": "KOI-1877"}),
    ("kraus2016_t4_koi1877", "J/AJ/152/8/table4",
     ["Type", "KOI", "Filt", "Inst", "Nf", "Tint", "L150", "L200", "L250", "L300", "L400", "L500", "L700", "L1000", "L1500", "L2000"],
     {"KOI": "KOI-1877"}),
    ("kraus2016_t4_1877", "J/AJ/152/8/table4",
     ["Type", "KOI", "Filt", "Inst", "Nf", "Tint", "L150", "L200", "L250", "L300", "L400", "L500", "L700", "L1000", "L1500", "L2000"],
     {"KOI": "1877"}),
    ("kraus2016_comp_koi1877", "J/AJ/152/8/companions",
     ["Gr", "Type", "KOI", "m_KOI", "Flt", "Inst", "Sep", "e_Sep", "PA", "e_PA", "dmag", "e_dmag", "Ref"],
     {"KOI": "KOI-1877"}),
    # Baranec+ 2016 Robo-AO II via cone
    ("baranec2016_t2_cone", "J/AJ/152/18/table2",
     ["KOI", "imag", "Flt", "Signi", "Sep", "e_Sep", "PA", "e_PA", "dmag", "e_dmag", "Prev", "NIRC2"],
     CONE_5),
    ("baranec2016_t3_cone", "J/AJ/152/18/table3",
     ["KOI", "imag", "Flt", "Signi", "Sep", "e_Sep", "PA", "e_PA", "dmag", "e_dmag", "Prev", "NIRC2"],
     CONE_5),
    ("baranec2016_t5_cone", "J/AJ/152/18/table5",
     ["KOI", "Nnirc2", "imag", "Qual", "n_Qual", "Comp", "f_Comp"],
     CONE_5),
    # Ziegler+ / Law+ / Hirsch+ via cone
    ("ziegler2017_t9_cone", "J/AJ/153/66/table9", ["KOI", "imag", "Filter", "Det"], CONE_5),
    ("ziegler2018a_t9_cone", "J/AJ/155/161/table9", ["KOI", "Np", "Kpmag", "Qual", "Comp"], CONE_5),
    ("law2014_t5_cone", "J/ApJ/791/35/table5", ["KOI", "imag", "Filter", "Obsqual", "Comp"], CONE_5),
    ("hirsch2017_t1_cone", "J/AJ/153/117/table1", ["KOI", "m_KOI", "Np", "Sep", "PA", "Dmag", "Bckg", "Bound", "System", "Note"], CONE_5),
    # Furlan+ 2018 KFOP II spectroscopy, Berger+ 2018 Li, 2025 SED, Angus+ 2018 GP, Twicken+ 2016 t3, LAMOST DR7
    ("furlan2018_t6_koi", "J/ApJ/861/149/table6", ["KIC", "KOI", "Teff", "e_Teff", "log(g)", "e_log(g)", "[Fe/H]", "e_[Fe/H]"], {"KOI": "*1877*"}),
    ("berger2018_li_t1_cone", "J/ApJ/855/115/table1", ["KOI", "Pl", "Kpmag", "S/N", "Teff", "logg", "[Fe/H]", "EW(Li)", "e_EW(Li)", "A(Li)", "e_A(Li)"], CONE_5),
    ("sed_2025_t4_cone", "J/AJ/169/234/table4", ["ID", "Per", "E_Per", "e_Per", "Rp", "E_Rp", "e_Rp", "Ms", "E_Ms", "e_Ms"], CONE_5),
    ("angus2018_t5_cone", "J/MNRAS/474/2094/table5", ["KOI", "[Fe/H]", "logg", "Per", "e_Per", "E_Per", "Teff"], CONE_5),
    ("twicken2016_t3_cone", "J/AJ/152/158/table3", ["KOI", "KPer", "TPer", "KDur", "TDur", "Corr"], CONE_5),
    ("lamost_dr7_t2_cone", "J/ApJS/261/26/table2", ["LAMOST", "SN", "SpT", "EWHa", "SNHa", "HHa", "Fe/H", "log(g)", "Teff", "RHa"], CONE_5),
    # Check 15" cone in Kepler EB & Kawahara+Masuda single-transit catalog for any neighbor EB/single-dip!
    ("kirk2016_eb_cone15", "J/AJ/151/68/catalog", ["_r", "KIC", "Per", "e_Per", "Morph", "Kpmag", "Teff"], CONE_15),
    ("kawahara2019_cone15", "J/AJ/157/218/table2", ["_r", "KIC", "f_KIC", "more", "Teff", "M*", "R*"], CONE_15),
    ("ofir2013_cone15", "J/A+A/555/A58/fits", ["_r", "KOI", "New", "Per", "e_Per", "Depth", "Rp"], CONE_15),
]


def main():
    results = {}
    hits = 0
    for label, table, cols, filters in FOLLOWUP_QUERIES:
        rows = query_vizier(table, cols, filters, label)
        results[label] = {
            "table": table,
            "allowlisted_columns": cols,
            "filters": filters,
            "row_count": len(rows),
            "rows": rows,
        }
        if rows and "_error" not in rows[0]:
            hits += 1
            print(f"[HIT {len(rows):2d}] {label} ({table})")
            for r in rows:
                print("  ", r)

    out_path = OUT_DIR / "vizier_static_followup.json"
    out_path.write_text(json.dumps({"results": results, "network_log": net_log}, indent=2))
    print(f"\nCompleted {len(FOLLOWUP_QUERIES)} follow-up queries: {hits} with rows -> {out_path}")
    print(f"Network bytes: {sum(x['bytes'] for x in net_log)}")


if __name__ == "__main__":
    main()
