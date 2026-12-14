#!/usr/bin/env python3
"""Step 3: Strictly allowlisted static-only CfA VizieR queries for Kepler-992 / KIC 10454632 / KOI-1877.

Every table schema was verified in step2 (bib992/vizier_schemas.json).
Every query explicitly lists allowlisted static columns via -out= and rejects
any forbidden column (times, epochs, T0, quarters, TTVs, fluxes, RVs, spectra).
"""
import json
import math
import urllib.parse
import urllib.request
from pathlib import Path

OUT_DIR = Path("./bib992")
VIZIER_TSV = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"

# Target static identifiers & coordinates (from SIMBAD static basic)
RA_DEG = 284.43029866866
DEC_DEG = 47.64173884864
KIC_ID = "10454632"
KOI_STAR = "1877"
TIC_ID = "164723619"
GAIA_DR3_ID = "2131432706679279104"
TWOMASS_ID = "18574326+4738304"

# Programmatic safeguard: none of these tokens may appear in any requested column name
FORBIDDEN_COL_TOKENS = {
    "date", "mjd", "hjd", "bjd", "epoch", "t0", "tperi", "teclp", "tecls",
    "ttv", "quarter", "nq", "obs", "fg", "fbp", "frp", "flux", "rv", "rvel",
    "hrv", "vcm", "velmean", "start", "end", "peak", "time", "rvs", "xpcont",
    "xpsamp", "fits", "file", "q1-12", "tn", "epk", "ep",
}

def assert_allowlist_safe(table: str, cols: list[str]) -> None:
    for c in cols:
        low = c.lower()
        if low in FORBIDDEN_COL_TOKENS or low == "q":
            raise ValueError(f"Forbidden column '{c}' in allowlist for {table}")
        for tok in ("epoch", "bjd", "mjd", "hjd", "date", "ttv", "quarter", "flux", "rvel", "tperi", "tecl"):
            if tok in low:
                raise ValueError(f"Forbidden token '{tok}' in column '{c}' for {table}")

# Load verified schemas to double-check every requested column exists
SCHEMAS = json.loads((OUT_DIR / "vizier_schemas.json").read_text())["schemas"]
VERIFIED_COLS = {}
for cat_info in SCHEMAS.values():
    for tbl in cat_info.get("tables", []):
        VERIFIED_COLS[tbl["table_name"]] = {f["name"] for f in tbl["fields"]}

net_log = []


def query_vizier(table: str, cols: list[str], filters: dict[str, str], label: str, max_rows: int = 200) -> list[dict]:
    assert_allowlist_safe(table, cols)
    # Verify all columns (except VizieR computed _r) are in the verified schema
    schema_cols = VERIFIED_COLS.get(table)
    if schema_cols is None:
        raise ValueError(f"Table {table} not found in verified schemas!")
    for c in cols:
        if c not in ("_r",) and c not in schema_cols:
            raise ValueError(f"Column '{c}' not in verified schema for {table}: {sorted(schema_cols)}")

    params = [
        ("-source", table),
        ("-out.max", str(max_rows)),
        ("-out.form", "tab"),
    ]
    for c in cols:
        params.append(("-out", c))
    for k, v in filters.items():
        params.append((k, v))

    qs = urllib.parse.urlencode(params)
    url = f"{VIZIER_TSV}?{qs}"
    req = urllib.request.Request(url, headers={"User-Agent": "bib992-static-research/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=20) as resp:
            raw = resp.read()
            net_log.append({
                "label": label,
                "table": table,
                "url": url,
                "bytes": len(raw),
                "status": resp.status,
            })
    except Exception as e:
        net_log.append({
            "label": label,
            "table": table,
            "url": url,
            "bytes": 0,
            "error": str(e),
        })
        return [{"_error": str(e)}]

    lines = raw.decode("utf-8", errors="replace").splitlines()
    data_lines = [ln for ln in lines if ln and not ln.startswith("#")]
    if len(data_lines) < 3:
        return []
    header = [h.strip() for h in data_lines[0].split("\t")]
    # data_lines[1] is units, data_lines[2] is dashes
    rows = []
    for ln in data_lines[3:]:
        parts = [p.strip() for p in ln.split("\t")]
        if len(parts) < len(header):
            parts += [""] * (len(header) - len(parts))
        row = dict(zip(header, parts))
        rows.append(row)
    return rows


CONE_5 = {"-c": f"{RA_DEG:.7f}+{DEC_DEG:.7f}", "-c.rs": "5"}
CONE_30 = {"-c": f"{RA_DEG:.7f}+{DEC_DEG:.7f}", "-c.rs": "30"}

# Define all static queries: (label, table, allowlisted_cols, filter_dict)
QUERIES = [
    # === 1. CORE ASTROMETRY, PHOTOMETRY, DISTANCES ===
    ("gaia_dr3_target", "I/355/gaiadr3",
     ["Source", "RA_ICRS", "DE_ICRS", "Plx", "e_Plx", "PM", "pmRA", "e_pmRA", "pmDE", "e_pmDE",
      "RUWE", "Gmag", "BPmag", "RPmag", "BP-RP", "NSS", "Teff", "logg", "[Fe/H]", "Dist", "A0", "2MASS"],
     {**CONE_5, "Source": GAIA_DR3_ID}),
    ("gaia_dr3_paramp", "I/355/paramp",
     ["Source", "Pstar", "Pbin", "Teff", "logg", "[Fe/H]", "Dist", "A0", "AG", "E(BP-RP)",
      "GMAG", "Rad", "Rad-Flame", "Lum-Flame", "Mass-Flame", "Age-Flame"],
     {**CONE_5, "Source": GAIA_DR3_ID}),
    ("bailer_jones_2021", "I/352/gedr3dis",
     ["Source", "rgeo", "b_rgeo", "B_rgeo", "rpgeo", "b_rpgeo", "B_rpgeo", "Flag"],
     {**CONE_5, "Source": GAIA_DR3_ID}),
    ("tic82_target", "IV/39/tic82",
     ["TIC", "GAIA", "2MASS", "S/G", "pmRA", "pmDE", "Teff", "s_Teff", "logg", "s_logg",
      "[M/H]", "e_[M/H]", "Rad", "s_Rad", "Mass", "s_Mass", "LClass", "Dist", "s_Dist", "Ncont", "Rcont"],
     {**CONE_5, "TIC": TIC_ID}),
    ("kic_target", "V/133/kic",
     ["KIC", "umag", "gmag", "rmag", "imag", "Jmag", "Kmag", "kepmag", "sg", "cq", "aq"],
     {**CONE_5, "KIC": KIC_ID}),
    ("twomass_target", "II/246/out",
     ["2MASS", "Jmag", "e_Jmag", "Hmag", "e_Hmag", "Kmag", "e_Kmag", "Qflg", "Bflg", "Cflg", "Xflg"],
     {**CONE_5, "2MASS": TWOMASS_ID}),

    # === 2. PRIORITY: KOI / KEPLER PLANET / CANDIDATE / EXOMINER / SINGLE-TRANSIT / EB ===
    ("dr25_kic_summary", "J/ApJS/235/38/kic",
     ["KIC", "PapVII", "M17", "Ninv", "Nscr", "HZ", "FP"],
     {"KIC": KIC_ID}),
    ("dr25_table1_tce", "J/ApJS/235/38/table1",
     ["KIC", "Pl", "Per", "MES", "Disp"],
     {"KIC": KIC_ID}),
    ("dr25_table2_tce", "J/ApJS/235/38/table2",
     ["KIC", "Pl", "Per", "MES", "Disp"],
     {"KIC": KIC_ID}),
    ("dr25_table7_koi", "J/ApJS/235/38/table7",
     ["KOI", "f_KOI", "KIC", "Kepler", "Per", "Rp", "E_Rp", "e_Rp", "Tstar", "Rstar", "MES", "Score"],
     {"KIC": KIC_ID}),
    ("dr25_table8_contam", "J/ApJS/235/38/table8",
     ["KIC", "Pl", "Parent", "Prat", "Sep", "Kpmag", "Dmag", "Drat", "Mech", "Flag"],
     {"KIC": KIC_ID}),
    ("dr24_tce", "J/ApJS/224/12/tce",
     ["KIC", "FP", "P", "Period", "Dur", "MES", "Rp", "KOI", "Disp", "NFlag", "SFlag", "CFlag", "EFlag"],
     {"KIC": KIC_ID}),
    ("dr24_table2_contam", "J/ApJS/224/12/table2",
     ["KIC", "P", "Parent", "Prat", "Dist", "Kpmag", "dmag", "Drat", "Cont", "Flag"],
     {"KIC": KIC_ID}),
    ("dr24_table7_hz", "J/ApJS/224/12/table7",
     ["KIC", "KOI", "f_KOI", "SNR", "Rp1", "Name", "Rp2"],
     {"KIC": KIC_ID}),
    ("q1_16_koi", "J/ApJS/217/31/KOIs",
     ["KOI", "KIC", "TCE", "FP", "V-Shape", "Flag", "Per", "e_Per", "Depth", "Rad", "P"],
     {"KIC": KIC_ID}),
    ("q1_12_table1", "J/ApJS/217/16/table1",
     ["KIC", "KOI", "Np", "Nt", "Teff", "log(g)", "[Fe/H]", "R*"],
     {"KIC": KIC_ID}),
    ("q1_12_table4", "J/ApJS/217/16/table4",
     ["KOI", "KIC", "P", "f_P", "e_P", "Rp", "b", "Rp/R*", "Depth", "Tdur", "S/N", "f_KOI"],
     {"KIC": KIC_ID}),
    ("q1_8_burke2014", "J/ApJS/210/19/table1",
     ["KOI", "KIC", "Per", "Depth", "b", "Dur", "SNR", "Rp", "St", "New"],
     {"KIC": KIC_ID}),
    ("q1_6_batalha2013_t9", "J/ApJS/204/24/table9",
     ["KOI", "KIC", "Kpmag", "Per", "Rp", "a", "Teq", "Dur", "Depth", "b", "SNR"],
     {"KIC": KIC_ID}),
    ("morton2016_table3", "J/ApJ/822/86/table3",
     ["KOI", "Kepler", "Per", "Rp", "Teff", "logg", "R*", "M*"],
     {"KOI": "1877*"}),
    ("morton2016_table5", "J/ApJ/822/86/table5",
     ["KIC", "KOI", "Np", "M*", "R*", "Teff", "logg", "[Fe/H]", "logAge", "Dist", "Av"],
     {"KIC": KIC_ID}),
    ("morton2016_table6_fpp", "J/ApJ/822/86/table6",
     ["KOI", "HZ", "Per", "dsec", "PrEB", "PrEB2", "PrHEB", "PrHEB2", "PrBEB", "PrBEB2", "fp", "FPP", "e_FPP"],
     {"KOI": "1877*"}),
    ("exominer2023_t9", "J/AJ/166/28/table9",
     ["KIC", "TCE", "KOI", "Per", "Rad", "MES", "RUWE", "Prob", "Label", "Score1", "Score2"],
     {"KIC": KIC_ID}),
    ("exominer2023_t11", "J/AJ/166/28/table11",
     ["KIC", "TCE", "KOI", "Per", "Rad", "MES", "RUWE", "Prob", "Score1", "Score2"],
     {"KIC": KIC_ID}),
    ("exominer2023_t13", "J/AJ/166/28/table13",
     ["KIC", "TCE", "KOI", "Per", "Rad", "MES", "RUWE", "Prob", "Score1", "Score2"],
     {"KIC": KIC_ID}),
    ("exominer2023_t14", "J/AJ/166/28/table14",
     ["KIC", "TCE", "KOI", "Per", "Rad", "MES", "RUWE", "Prob", "Score1", "Score2"],
     {"KIC": KIC_ID}),
    ("exominer2023_t15", "J/AJ/166/28/table15",
     ["KIC", "TCE", "KOI", "Per", "Rad", "MES", "RUWE", "Prob", "Score1", "Score2"],
     {"KIC": KIC_ID}),
    ("kunimoto2020_t4", "J/AJ/159/124/table4",
     ["KIC", "Rad", "M", "Teff", "Ninit", "Nadd", "Nplanet", "Nao"],
     {"KIC": KIC_ID}),
    ("kunimoto2020_t5", "J/AJ/159/124/table5",
     ["KIC", "m_KIC", "P", "R", "a", "Teq", "S/N", "FPP", "Status", "Note"],
     {"KIC": KIC_ID}),
    ("kawahara_masuda2019_t2", "J/AJ/157/218/table2",
     ["KIC", "f_KIC", "more", "Teff", "M*", "R*"],
     {"KIC": KIC_ID}),
    ("kawahara_masuda2019_t3", "J/AJ/157/218/table3",
     ["KIC", "f_KIC", "KOI", "Kepler", "Rp", "P", "b", "e"],
     {"KIC": KIC_ID}),
    ("ofir_dreizler2013", "J/A+A/555/A58/fits",
     ["KOI", "New", "Per", "e_Per", "Depth", "Rp", "a", "Teq"],
     {"KOI": "1877*"}),
    ("huang2013_t2", "J/MNRAS/429/2001/table2",
     ["KOI", "KIC", "PerK", "Per", "Dip", "SNR", "DSP", "Com"],
     {"KIC": KIC_ID}),
    ("huang2013_t3", "J/MNRAS/429/2001/table3",
     ["KIC", "n_KIC", "PerK", "Per", "SNR"],
     {"KIC": KIC_ID}),
    ("huang2013_t5", "J/MNRAS/429/2001/table5",
     ["KIC", "n_KIC", "Per", "e_Per", "Rp", "SNR", "DSP", "Com"],
     {"KIC": KIC_ID}),
    ("kirk2016_eb_cat", "J/AJ/151/68/catalog",
     ["KIC", "Per", "e_Per", "Morph", "Kpmag", "Teff"],
     {"KIC": KIC_ID}),
    ("kirk2016_eb_t7", "J/AJ/151/68/table7",
     ["V3", "KIC", "Depth", "W"],
     {"KIC": KIC_ID}),
    ("kirk2016_eb_t9", "J/AJ/151/68/table9",
     ["KIC", "Depth", "W"],
     {"KIC": KIC_ID}),
    ("coughlin2014_contam_t1", "J/AJ/147/119/table1",
     ["Type", "KOI", "FP", "KIC", "Per", "Depth", "Kpmag"],
     {"KIC": KIC_ID}),
    ("coughlin2014_contam_t2", "J/AJ/147/119/table2",
     ["Cont", "KOI", "KIC", "PName", "PKIC", "P", "P1:P2", "Dist", "dmag", "D2/D1", "F"],
     {"KIC": KIC_ID}),
    ("coughlin2014_contam_t2_parent", "J/AJ/147/119/table2",
     ["Cont", "KOI", "KIC", "PName", "PKIC", "P", "P1:P2", "Dist", "dmag", "D2/D1", "F"],
     {"PKIC": KIC_ID}),
    ("twicken2016_tps_t1", "J/AJ/152/158/table1",
     ["KIC", "Ntce"],
     {"KIC": KIC_ID}),
    ("twicken2016_tps_t3", "J/AJ/152/158/table3",
     ["KOI", "KPer", "TPer", "KDur", "TDur", "Corr"],
     {"KOI": "1877*"}),
    ("rowe2014_multis_t2", "J/ApJ/784/45/table2",
     ["KOI", "Np", "Kepler", "KIC", "Teff", "R*", "Flag", "Bl"],
     {"KIC": KIC_ID}),

    # === 3. STELLAR PARAMETERS ===
    ("mathur2017_dr25_star", "J/ApJS/229/30/catalog",
     ["KIC", "Teff", "log(g)", "[Fe/H]", "Rad", "Mass", "rho", "Dist", "Av", "Mod", "Ref"],
     {"KIC": KIC_ID}),
    ("berger2018_t1", "J/ApJ/866/99/table1",
     ["Np", "KIC", "Gaia", "Teff", "e_Teff", "Dist", "E_Dist", "e_Dist", "R*", "E_R*", "e_R*", "Av", "Evol", "Bin"],
     {"KIC": KIC_ID}),
    ("berger2018_t2", "J/ApJ/866/99/table2",
     ["KIC", "KOI", "Rp", "E_Rp", "e_Rp", "Bin"],
     {"KIC": KIC_ID}),
    ("berger2020_gkspc_t1", "J/AJ/159/280/table1",
     ["KIC", "gmag", "Ksmag", "plx", "e_plx", "[Fe/H]", "e_[Fe/H]", "RUWE", "Ncomp", "KsCorr", "State", "output"],
     {"KIC": KIC_ID}),
    ("berger2020_gkspc_t2", "J/AJ/159/280/table2",
     ["KIC", "Mass", "Teff", "logg", "[Fe/H]", "Rad", "rho", "Lum", "Age", "f_Age", "Dist", "Avmag", "GOF", "TAMS"],
     {"KIC": KIC_ID}),
    ("berger2020_planets", "J/AJ/160/108/table1",
     ["KIC", "KOI", "KOIs", "PD", "Radius", "E_Radius", "e_Radius", "a", "E_a", "e_a", "Flag"],
     {"KIC": KIC_ID}),
    ("cks1_petigura2017", "J/AJ/154/107/stars",
     ["Name", "Npl", "KIC", "Teff", "logg", "[Fe/H]", "vsini", "MTeff", "Mlogg", "M[Fe/H]", "Mvsini"],
     {"KIC": KIC_ID}),
    ("cks2_johnson2017_t1", "J/AJ/154/108/table1",
     ["Name", "Npl", "Ksmag", "Teff", "logg", "[Fe/H]", "Mass", "Rad", "logA"],
     {"Name": "*1877*"}),
    ("cks7_fulton2018_t2", "J/AJ/156/264/table2",
     ["KOI", "Teff", "[Fe/H]", "Ksmag", "plx", "R", "Miso", "Riso", "rhoiso", "logAiso", "r8", "RCF"],
     {"KOI": "*1877*"}),
    ("cks7_fulton2018_t3", "J/AJ/156/264/table3",
     ["KOI", "Star", "Per", "Rp/R*", "Rp", "a"],
     {"KOI": "*1877*"}),
    ("cks10_petigura2022_t1", "J/AJ/163/179/table1",
     ["KOI", "Gaia", "Ksmag", "Gplx", "Teff", "FeH", "vsini", "rstar", "Mstar", "Rstar", "rho", "age", "plx", "prov", "SB2", "CXM"],
     {"KOI": "*1877*"}),
    ("cks10_petigura2022_t2", "J/AJ/163/179/table2",
     ["Planet", "Per", "Rp/Rs", "T", "Rp", "Tmax", "a", "S", "Samp"],
     {"Planet": "*1877*"}),
    ("cks11_isaacson2024", "J/ApJ/961/85/table2",
     ["KOI", "Svalue", "logRHK", "S/N", "Prot", "logAge", "Qual", "f_Qual", "Protph", "q_Protph"],
     {"KOI": "*1877*"}),
    ("furlan2018_kfop2_t6", "J/ApJ/861/149/table6",
     ["KIC", "KOI", "Teff", "e_Teff", "log(g)", "e_log(g)", "[Fe/H]", "e_[Fe/H]"],
     {"KIC": KIC_ID}),
    ("martinez2019_cks_t1", "J/ApJ/875/29/table1",
     ["Name", "Teff", "e_Teff", "log(g)", "e_log(g)", "Vturb", "R*", "e_R*"],
     {"Name": "*1877*"}),
    ("berger2018_li_t2", "J/ApJ/855/115/table2",
     ["KOI", "Teff", "logg", "[Fe/H]", "EW(Li)", "e_EW(Li)", "A(Li)", "e_A(Li)", "dA(Li)Hy"],
     {"KOI": "*1877*"}),
    ("sweetcat_2024", "J/A+A/691/A53/catalog",
     ["Name", "Vmag", "Teff", "logg", "Vt", "[Fe/H]", "Plx", "Gmag", "Mass-t", "Radius-t", "Dist"],
     {"Name": "*992*"}),
    ("sed_2025_t4", "J/AJ/169/234/table4",
     ["ID", "Per", "E_Per", "e_Per", "Rp", "E_Rp", "e_Rp", "Ms", "E_Ms", "e_Ms"],
     {"ID": "*1877*"}),
    ("frasca2016_lamost_a3", "J/A+A/594/A39/tablea3",
     ["LAMOST", "KIC", "SpType", "Teff", "logg", "[Fe/H]", "l_vsini", "vsini", "[Fe/H]cor"],
     {"KIC": KIC_ID}),
    ("frasca2016_lamost_a4", "J/A+A/594/A39/tablea4",
     ["LAMOST", "KIC", "EWHa", "EW8498", "EW8542", "EW8662", "Prot", "r_Prot"],
     {"KIC": KIC_ID}),
    ("chen2021_past1_kinematics", "J/ApJ/909/115/table8",
     ["Gaia", "HName", "KIC", "Teff", "logg", "[Fe/H]", "TD/D", "TD/H", "Her/D", "Her/TD"],
     {"KIC": KIC_ID}),

    # === 4. HIGH-RESOLUTION IMAGING & MULTIPLICITY ===
    ("furlan2017_t2_summary", "J/AJ/153/71/table2",
     ["KOI", "KIC", "Nc", "Nobs", "corr", "Ncp", "Npc", "Nfp", "Rp", "Kpmag", "Vmag", "Ksmag", "A12", "H11", "B16", "LB12", "LB14", "K16"],
     {"KIC": KIC_ID}),
    ("furlan2017_t3_limits", "J/AJ/153/71/table3",
     ["KOI", "KIC", "Nc", "corr", "Inst", "Flt", "PSF", "Dmag", "Sep"],
     {"KIC": KIC_ID}),
    ("furlan2017_t8_comp", "J/AJ/153/71/table8",
     ["KOI", "m_KOI", "Nobs", "Img", "corr", "Sep", "PA", "Dimag", "DLP600", "D562nm", "D692nm", "D880nm", "DJmag", "DHmag", "DKmag"],
     {"KOI": "1877"}),
    ("furlan2017_companions", "J/AJ/153/71/companions",
     ["Orbit", "KOI", "m_KOI", "Nc", "Nobs", "Img", "HST", "i'", "692nm", "LP600", "J", "K", "Avg"],
     {"KOI": "1877"}),
    ("baranec2016_roboao_t2", "J/AJ/152/18/table2",
     ["KOI", "imag", "Flt", "Signi", "Sep", "e_Sep", "PA", "e_PA", "dmag", "e_dmag", "Prev", "NIRC2"],
     {"KOI": "*1877*"}),
    ("baranec2016_roboao_t3", "J/AJ/152/18/table3",
     ["KOI", "imag", "Flt", "Signi", "Sep", "e_Sep", "PA", "e_PA", "dmag", "e_dmag", "Prev", "NIRC2"],
     {"KOI": "*1877*"}),
    ("baranec2016_roboao_t5_all", "J/AJ/152/18/table5",
     ["KOI", "Nnirc2", "imag", "Qual", "n_Qual", "Comp", "f_Comp"],
     {"KOI": "*1877*"}),
    ("kraus2016_t1", "J/AJ/152/8/table1",
     ["Type", "KOI", "I/PSF", "Iml", "NRMl", "NRMc", "Kpmag", "Ksmag", "Teff", "Mass1", "UDist", "CDist", "Kepler"],
     {"KOI": "*1877*"}),
    ("kraus2016_t2_nrm_limits", "J/AJ/152/8/table2",
     ["KOI", "I/PSF", "Iml", "NRMc", "Nf", "L15", "L20", "L30", "L40-160"],
     {"KOI": "*1877*"}),
    ("kraus2016_t3_nrm_comp", "J/AJ/152/8/table3",
     ["Type", "KOI", "m_KOI", "dKmag", "e_dKmag", "Sep", "e_Sep", "PA", "e_PA"],
     {"KOI": "*1877*"}),
    ("kraus2016_t4_img_limits", "J/AJ/152/8/table4",
     ["Type", "KOI", "Filt", "Inst", "Nf", "Tint", "L150", "L200", "L250", "L300", "L400", "L500", "L700", "L1000", "L1500", "L2000"],
     {"KOI": "*1877*"}),
    ("kraus2016_companions", "J/AJ/152/8/companions",
     ["Gr", "Type", "KOI", "m_KOI", "Flt", "Inst", "Sep", "e_Sep", "PA", "e_PA", "dmag", "e_dmag", "Ref"],
     {"KOI": "*1877*"}),
    ("kraus2016_t7_mass", "J/AJ/152/8/table7",
     ["Gr", "KOI", "l_Mass2", "Mass2", "l_M2/M1", "M2/M1", "Sep"],
     {"KOI": "*1877*"}),
    ("ziegler2017_t4", "J/AJ/153/66/table4",
     ["KOI", "Filter", "Signi", "Sep", "PA", "Dmag", "DetHigh", "DetLow"],
     {"KOI": "*1877*"}),
    ("ziegler2017_t9", "J/AJ/153/66/table9",
     ["KOI", "imag", "Filter", "Det"],
     {"KOI": "*1877*"}),
    ("ziegler2018a_t1", "J/AJ/155/161/table1",
     ["KOI", "Kpmag", "Filt", "sigma", "Sep", "PA", "Dmag", "Ref"],
     {"KOI": "*1877*"}),
    ("ziegler2018a_t9", "J/AJ/155/161/table9",
     ["KOI", "Np", "Kpmag", "Qual", "Comp"],
     {"KOI": "*1877*"}),
    ("ziegler2018b_t2", "J/AJ/156/83/table2",
     ["KOI", "Sep", "SpType1", "SpType2", "Dimag", "DKmag"],
     {"KOI": "*1877*"}),
    ("law2014_t5", "J/ApJ/791/35/table5",
     ["KOI", "imag", "Filter", "Obsqual", "Comp"],
     {"KOI": "*1877*"}),
    ("hirsch2017_t1", "J/AJ/153/117/table1",
     ["KOI", "m_KOI", "Np", "Sep", "PA", "Dmag", "Bckg", "Bound", "System", "Note"],
     {"KOI": "*1877*"}),
    ("elbadry2021_wb_cone", "J/MNRAS/506/2269/catalog",
     ["Source1", "Source2", "Plx1", "Plx2", "Gmag1", "Gmag2", "theta", "sepAU", "BinType", "R"],
     {**CONE_30}),
    ("gaia_nss_tbooc", "I/357/tbooc", ["Source", "NSSmodel", "Per", "ecc", "Flags"], {**CONE_5, "Source": GAIA_DR3_ID}),
    ("gaia_nss_tbooac", "I/357/tbooac", ["Source", "NSSmodel", "Per", "ecc", "Flags"], {**CONE_5, "Source": GAIA_DR3_ID}),
    ("gaia_nss_tboasb1c", "I/357/tboasb1c", ["Source", "NSSmodel", "Per", "ecc", "Flags"], {**CONE_5, "Source": GAIA_DR3_ID}),
    ("gaia_nss_tbosb1", "I/357/tbosb1", ["Source", "NSSmodel", "Per", "ecc", "Flags"], {**CONE_5, "Source": GAIA_DR3_ID}),
    ("gaia_nss_tbosb2", "I/357/tbosb2", ["Source", "NSSmodel", "Per", "ecc", "Flags"], {**CONE_5, "Source": GAIA_DR3_ID}),
    ("gaia_nss_tboeb", "I/357/tboeb", ["Source", "NSSmodel", "Per", "ecc", "Flags"], {**CONE_5, "Source": GAIA_DR3_ID}),
    ("gaia_nss_acc7", "I/357/acc7", ["Source", "NSSmodel", "dpmRA", "dpmDE", "Flags"], {**CONE_5, "Source": GAIA_DR3_ID}),
    ("gaia_nss_acc9", "I/357/acc9", ["Source", "NSSmodel", "dpmRA", "dpmDE", "Flags"], {**CONE_5, "Source": GAIA_DR3_ID}),
    ("gaia_nss_vimfl", "I/357/vimfl", ["Source", "NSSmodel", "Flags"], {**CONE_5, "Source": GAIA_DR3_ID}),
    ("kervella2022_pma", "J/A+A/657/A7/tablea1", ["HIP", "GaiaEDR3", "Name", "RUWE", "snrPMaH2EG3a", "BinH2EG3a"], {**CONE_5, "GaiaEDR3": GAIA_DR3_ID}),
    ("brandt2021_hgca", "J/ApJS/254/42/catalog", ["HIP", "Gaia", "dpmRA", "dpmDE", "chi2"], {**CONE_5, "Gaia": GAIA_DR3_ID}),

    # === 5. STELLAR ROTATION & ACTIVITY ===
    ("mcquillan2013_koi", "J/ApJ/775/L11/table1",
     ["KOI", "KIC", "Teff", "log(g)", "Rp", "Porb", "Prot", "e_Prot", "Rvar", "Flag"],
     {"KIC": KIC_ID}),
    ("mcquillan2014_t1", "J/ApJS/211/24/table1",
     ["KIC", "Teff", "log(g)", "Mass", "Prot", "e_Prot", "n_Prot", "Rper", "LPH", "w"],
     {"KIC": KIC_ID}),
    ("mcquillan2014_t2", "J/ApJS/211/24/table2",
     ["KIC", "Teff", "log(g)", "Mass", "Prot", "e_Prot", "LPH", "w"],
     {"KIC": KIC_ID}),
    ("mazeh2015_koi_rot", "J/ApJ/801/3/table1",
     ["KOI", "KIC", "Teff", "log(g)", "Prot", "e_Prot", "Rvar", "LPH", "w", "D", "N", "C", "G", "T", "F", "R"],
     {"KIC": KIC_ID}),
    ("reinhold2013_diffrot", "J/A+A/560/A4/table",
     ["KIC", "P1", "e_P1", "P2", "e_P2", "Teff", "logg", "Rvar", "B-V"],
     {"KIC": KIC_ID}),
    ("reinhold2023_rot", "J/A+A/678/A24/tablec1",
     ["KIC", "ProtACF", "LPH", "ProtGPS", "hIP", "SNR", "Rvar6h", "ProtFin", "Method", "ProtMcQ14", "ProtS21"],
     {"KIC": KIC_ID}),
    ("walkowicz2013_rot", "J/MNRAS/436/1883/table2",
     ["KIC", "KOI", "Teff", "logg", "logVar", "Per", "e_Per", "Ro", "B-V", "Age"],
     {"KIC": KIC_ID}),
    ("angus2018_gp_rot", "J/MNRAS/474/2094/table5",
     ["KOI", "[Fe/H]", "logg", "Per", "e_Per", "E_Per", "Teff"],
     {"KOI": "*1877*"}),
    ("santos2019_t3_mk_rot", "J/ApJS/244/21/table3",
     ["KIC", "Kpmag", "Teff", "logg", "Mass", "Prot", "E_Prot", "Sph", "E_Sph", "Fl1", "DMK", "Fl2", "Fl3", "Fl4", "Fl5"],
     {"KIC": KIC_ID}),
    ("santos2019_t5_multiper", "J/ApJS/244/21/table5",
     ["KIC", "Kpmag", "Teff", "logg", "Mass", "Prot1", "Sph1", "Prot2", "Sph2", "Prot3", "Sph3", "Fl1", "DMK"],
     {"KIC": KIC_ID}),
    ("santos2021_t1_gf_rot", "J/ApJS/255/17/table1",
     ["KIC", "Kpmag", "Teff", "logg", "Mass", "Prot", "E_Prot", "Sph", "E_Sph", "flag1", "flag2", "flag3", "flag4", "flag5"],
     {"KIC": KIC_ID}),
    ("mathur2023_t1_age", "J/ApJ/952/131/table1",
     ["KIC", "Teff", "Fe/H", "logg", "Mstar", "Rstar", "Age", "E_Age", "e_Age", "RUWE", "flSp", "flKOI", "flBin", "flag"],
     {"KIC": KIC_ID}),
    ("mathur2023_t3_age", "J/ApJ/952/131/table3",
     ["KIC", "Mstar", "Age", "E_Age", "e_Age"],
     {"KIC": KIC_ID}),
    ("see2024_rot_met", "J/MNRAS/533/1290/table1",
     ["KIC", "Mass", "Per", "r_Per", "[Fe/H]", "Age", "Sph"],
     {"KIC": KIC_ID}),

    # === 6. CROWDED NEIGHBORS (Gaia DR3 60" cone + KIC 30" cone) ===
    ("gaia_dr3_neighbors_60arcsec", "I/355/gaiadr3",
     ["_r", "Source", "RA_ICRS", "DE_ICRS", "Plx", "e_Plx", "pmRA", "e_pmRA", "pmDE", "e_pmDE",
      "RUWE", "Gmag", "BPmag", "RPmag", "BP-RP", "NSS"],
     {"-c": f"{RA_DEG:.7f}+{DEC_DEG:.7f}", "-c.rs": "60", "-sort": "_r"}),
    ("kic_neighbors_30arcsec", "V/133/kic",
     ["_r", "KIC", "RAJ2000", "DEJ2000", "kepmag", "gmag", "rmag", "imag", "Jmag", "Kmag", "sg"],
     {"-c": f"{RA_DEG:.7f}+{DEC_DEG:.7f}", "-c.rs": "30", "-sort": "_r"}),
    ("tic82_neighbors_60arcsec", "IV/39/tic82",
     ["_r", "TIC", "GAIA", "S/G", "Ncont", "Rcont", "Teff", "Rad", "Mass", "Dist"],
     {"-c": f"{RA_DEG:.7f}+{DEC_DEG:.7f}", "-c.rs": "60", "-sort": "_r"}),
]


def main():
    results = {}
    hits = 0
    errors = []
    for idx, (label, table, cols, filters) in enumerate(QUERIES, 1):
        rows = query_vizier(table, cols, filters, label)
        results[label] = {
            "table": table,
            "allowlisted_columns": cols,
            "filters": filters,
            "row_count": len(rows),
            "rows": rows,
        }
        if rows and "_error" in rows[0]:
            errors.append((label, rows[0]["_error"]))
            print(f"  [ERR {idx}/{len(QUERIES)}] {label}: {rows[0]['_error']}", flush=True)
        elif rows:
            hits += 1
        if idx % 20 == 0:
            print(f"  progress {idx}/{len(QUERIES)} (hits={hits}, errs={len(errors)})", flush=True)

    out_path = OUT_DIR / "vizier_static_results.json"
    out_path.write_text(json.dumps({"results": results, "network_log": net_log}, indent=2))
    total_bytes = sum(x["bytes"] for x in net_log)
    print(f"Completed {len(QUERIES)} static VizieR queries: {hits} with rows, {len(errors)} errors")
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes) | Network bytes: {total_bytes}")
    if errors:
        print("ERRORS:", errors)
    for label, entry in results.items():
        if entry["row_count"] > 0:
            print(f"  [HIT {entry['row_count']:2d}] {label} ({entry['table']})")


if __name__ == "__main__":
    main()
