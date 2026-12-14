import csv
import io
import json
import os
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

OUT_PATH = "./bib560/raw/vizier_approved_data.json"
PROV_PATH = "./bib560/provenance_vizier_data.json"
USER_AGENT = "bib560-metadata-audit/1.0"

RA0 = 300.2061281
DEC0 = 45.0181591
CENTER = f"{RA0:.6f}+{DEC0:.6f}"
RA_B = 300.2217419
DEC_B = 45.0160097
CENTER_B = f"{RA_B:.6f}+{DEC_B:.6f}"

# Every query uses an explicit column allowlist checked against saved schemas.
# ZERO epoch, timing, TTV, RV, spectrum, light-curve, or quarter-coverage columns!
QUERIES = [
    # --- 60" cone around KIC 8845205 ---
    ("gaiadr3_cone60", "I/355/gaiadr3",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "200", "-sort": "_r"},
     ["_r", "Source", "RA_ICRS", "DE_ICRS", "Plx", "e_Plx", "PM", "pmRA", "e_pmRA", "pmDE", "e_pmDE", "RUWE", "Gmag", "BPmag", "RPmag", "BP-RP", "NSS", "Teff", "logg", "[Fe/H]", "Dist"]),
    ("nss_tbooc_cone60", "I/357/tbooc",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "50"},
     ["_r", "Source", "NSSmodel", "Per", "ecc", "Flags"]),
    ("nss_tboeb_cone60", "I/357/tboeb",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "50"},
     ["_r", "Source", "NSSmodel", "Per", "ecc", "inc", "Flags"]),
    ("nss_acc7_cone60", "I/357/acc7",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "50"},
     ["_r", "Source", "NSSmodel", "dpmRA", "dpmDE", "Flags"]),
    ("nss_acc9_cone60", "I/357/acc9",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "50"},
     ["_r", "Source", "NSSmodel", "dpmRA", "dpmDE", "ddpmRA", "ddpmDE", "Flags"]),
    ("gaiadr3_vclass_cone60", "I/358/vclassre",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "50"},
     ["_r", "Source", "Classifier", "Class"]),
    ("kic_cone60", "V/133/kic",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "100", "-sort": "_r"},
     ["_r", "KIC", "RAJ2000", "DEJ2000", "gmag", "rmag", "imag", "Jmag", "Kmag", "kepmag", "sg"]),
    ("tic82_cone60", "IV/39/tic82",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "100", "-sort": "_r"},
     ["_r", "TIC", "GAIA", "2MASS", "Teff", "logg", "Rad", "Mass", "Dist", "Ncont", "Rcont", "LClass"]),
    ("kepler_eb_cone60", "J/AJ/151/68/catalog",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "50"},
     ["_r", "KIC", "HB", "DV", "Per", "e_Per", "Morph", "Kpmag", "Teff"]),
    ("vsx_cone60", "B/vsx/vsx",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "50"},
     ["_r", "Name", "Type", "max", "min", "Period", "Sp"]),

    # --- Wide binaries & multiplicity ---
    ("elbadry2021_cone60", "J/MNRAS/506/2269/catalog",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "20"},
     ["_r", "Source1", "Source2", "Plx1", "Plx2", "pmRA1", "pmRA2", "pmDE1", "pmDE2", "Gmag1", "Gmag2", "theta", "sepAU", "BinType", "R"]),
    ("michel2024_t2", "J/MNRAS/527/3183/table2",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "20"},
     ["_r", "Name", "Plx", "e_Plx", "pmRA", "pmDE", "epsi", "sepsi", "Gmag", "Note1"]),
    ("michel2024_t3", "J/MNRAS/527/3183/table3",
     {"Name": "~*560*"},
     ["Name", "rho", "e_rho", "PA", "e_PA", "Dplx", "sDplx", "mu-rel", "smu-rel", "CPM"]),
    ("michel2024_t4", "J/MNRAS/527/3183/table4",
     {"Name": "~*560*"},
     ["Name", "GMAG", "Sep", "l_Mass", "Mass", "Teff", "Note"]),
    ("mugrauer2019_t2", "J/MNRAS/490/5088/table2",
     {"Name": "~*560*"},
     ["Comp", "Name", "Plx", "pmRA", "pmDE", "epsi", "sepsi", "Gmag", "Note"]),
    ("janes2017_widebin_rot", "J/ApJ/835/75/table2",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "20"},
     ["_r", "Num", "KIC", "pmRA", "pmDE", "Sep", "gmag", "g-Ks", "Per", "e_Per", "Var", "e_Var", "Type"]),

    # --- High-resolution imaging / AO / speckle / dilution ---
    ("furlan2017_t2", "J/AJ/153/71/table2",
     {"KIC": "8845205"},
     ["KOI", "KIC", "Nc", "Nobs", "corr", "Ncp", "Npc", "Nfp", "Rp", "Kpmag", "Vmag", "Ksmag", "A12", "H11", "B16", "LB14", "K16"]),
    ("furlan2017_t3", "J/AJ/153/71/table3",
     {"KIC": "8845205"},
     ["KOI", "KIC", "Nc", "corr", "Inst", "Flt", "PSF", "Dmag", "Sep"]),
    ("furlan2017_t8", "J/AJ/153/71/table8",
     {"KOI": "463"},
     ["KOI", "m_KOI", "Nobs", "Img", "corr", "Sep", "PA", "Dimag", "DLP600", "DJmag", "DHmag", "DKmag"]),
    ("furlan2017_comp", "J/AJ/153/71/companions",
     {"KOI": "463"},
     ["Orbit", "KOI", "m_KOI", "Nc", "Nobs", "Img", "i'", "LP600", "J", "K", "Avg"]),
    ("kraus2016_t1", "J/AJ/152/8/table1",
     {"KOI": "463"},
     ["Type", "KOI", "Prop", "I/PSF", "Iml", "NRMl", "NRMc", "Kpmag", "Ksmag", "Teff", "Mass1", "UDist", "CDist"]),
    ("kraus2016_t4", "J/AJ/152/8/table4",
     {"KOI": "463"},
     ["Type", "KOI", "Filt", "Inst", "L150", "L200", "L250", "L300", "L400", "L500", "L700", "L1000", "L1500", "L2000"]),
    ("kraus2016_comp", "J/AJ/152/8/companions",
     {"KOI": "463"},
     ["Gr", "Type", "KOI", "m_KOI", "Flt", "Inst", "Sep", "e_Sep", "PA", "e_PA", "dmag", "e_dmag", "Ref"]),
    ("law2014_t5", "J/ApJ/791/35/table5",
     {"KOI": "~*463*"},
     ["KOI", "imag", "Filter", "Obsqual", "Comp"]),
    ("law2014_t2", "J/ApJ/791/35/table2",
     {"KOI": "~*463*"},
     ["KOI", "imag", "Filter", "Signi", "Sep", "e_Sep", "PA", "magdiff", "e_magdiff"]),
    ("ziegler2017_t9", "J/AJ/153/66/table9",
     {"KOI": "~*463*"},
     ["KOI", "imag", "Filter", "SpType", "Det"]),
    ("lillobox2014_t1", "J/A+A/566/A103/table1",
     {"KIC": "8845205"},
     ["KOI", "KIC", "kepmag", "Flt", "iComp", "iDet"]),
    ("lillobox2014_t4", "J/A+A/566/A103/table4",
     {"KIC": "8845205"},
     ["KOI", "KIC", "Flt", "mag", "Dm0.2", "Dm0.5", "Dm1.0", "Dm2.0", "Dm3.0"]),
    ("lillobox2014_t7", "J/A+A/566/A103/table7",
     {"KOI": "~*463*"},
     ["KOI", "Type", "kepmag", "Dmmax", "PBS0", "PBS14", "PEB", "PBB"]),

    # --- Stellar parameters (KIC 8845205 & KIC 8845251 & cone) ---
    ("berger2020_t1", "J/AJ/159/280/table1",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "20"},
     ["_r", "KIC", "gmag", "Ksmag", "plx", "e_plx", "[Fe/H]", "RUWE", "Ncomp", "KsCorr", "State"]),
    ("berger2020_t2", "J/AJ/159/280/table2",
     {"KIC": "8845205"},
     ["KIC", "Mass", "Teff", "logg", "[Fe/H]", "Rad", "rho", "Lum", "Age", "Dist", "Avmag", "GOF"]),
    ("berger2020_t2_B", "J/AJ/159/280/table2",
     {"KIC": "8845251"},
     ["KIC", "Mass", "Teff", "logg", "[Fe/H]", "Rad", "rho", "Lum", "Age", "Dist", "Avmag", "GOF"]),
    ("berger2018_t1", "J/ApJ/866/99/table1",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "20"},
     ["_r", "KIC", "Np", "Teff", "e_Teff", "Dist", "R*", "E_R*", "e_R*", "Evol", "Bin"]),
    ("muirhead2014_t1", "J/ApJS/213/5/table1",
     {"KIC": "8845205"},
     ["KOI", "KIC", "Teff", "E_Teff", "Fe/H", "M/H", "SpT", "M*", "R*", "Dist"]),
    ("swift2015_t5", "J/ApJS/218/26/table5",
     {"KIC": "8845205"},
     ["KOI", "KIC", "Npl", "M*", "e_M*", "E_M*", "R*", "e_R*", "E_R*", "Teff", "[Fe/H]", "Prot", "Kpmag"]),
    ("mathur2023_t1", "J/ApJ/952/131/table1",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "20"},
     ["_r", "KIC", "Teff", "Lstar", "Fe/H", "logg", "Mstar", "Rstar", "Age", "RUWE", "flSp", "flKOI", "flBin", "flag"]),

    # --- Rotation & magnetic activity (period-only / static summary!) ---
    ("mcquillan2014_t1", "J/ApJS/211/24/table1",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "20"},
     ["_r", "KIC", "Teff", "Mass", "Prot", "e_Prot", "n_Prot", "Rper", "LPH", "w"]),
    ("mcquillan2014_t2", "J/ApJS/211/24/table2",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "20"},
     ["_r", "KIC", "Teff", "Mass", "Prot", "e_Prot", "LPH", "w"]),
    ("mcquillan2013_koi", "J/ApJ/775/L11/table1",
     {"KIC": "8845205"},
     ["KOI", "KIC", "Teff", "Rp", "Porb", "Prot", "e_Prot", "Rvar", "Flag"]),
    ("santos2019_t3", "J/ApJS/244/21/table3",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "20"},
     ["_r", "KIC", "Kpmag", "Teff", "Mass", "Prot", "E_Prot", "Sph", "E_Sph", "Fl1", "DMK", "Fl2", "Fl3", "Fl4", "Fl5"]),
    ("santos2019_t4", "J/ApJS/244/21/table4",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "20"},
     ["_r", "KIC", "Kpmag", "Teff", "Mass", "Fl1", "DMK", "Fl2", "Fl3", "Fl4", "Fl5"]),
    ("santos2019_t5", "J/ApJS/244/21/table5",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "20"},
     ["_r", "KIC", "Kpmag", "Teff", "Prot1", "Sph1", "Prot2", "Sph2", "Prot3", "Sph3", "Fl1", "DMK"]),
    ("reinhold2013", "J/A+A/560/A4/table",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "20"},
     ["_r", "KIC", "P1", "e_P1", "P2", "e_P2", "Teff", "Rvar"]),
    ("mazeh2015_koi", "J/ApJ/801/3/table1",
     {"KIC": "8845205"},
     ["KOI", "KIC", "Teff", "Prot", "e_Prot", "Rvar", "LPH", "w", "D", "N", "C", "G", "T", "F", "R", "M1", "M2"]),
    ("gaidos2023_time", "J/MNRAS/520/5283/table1",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "20"},
     ["_r", "Name", "Teff", "[Fe/H]", "Prot", "e_Prot", "f_Prot", "Age", "e_Age", "Inst", "r_Prot"]),
    ("yang2019_flares_t1", "J/ApJS/241/29/table1",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "20"},
     ["_r", "KIC", "Nf", "Teff", "logg", "Lum", "Prot", "r_Prot"]),

    # --- Known planets, validation, ephemeris matching, independent searches ---
    ("coughlin2014_t1", "J/AJ/147/119/table1",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "20"},
     ["_r", "Type", "KOI", "FP", "KIC", "Per", "Depth", "Kpmag"]),
    ("coughlin2014_t2", "J/AJ/147/119/table2",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "20"},
     ["_r", "Cont", "KOI", "KIC", "PName", "PKIC", "P", "P1:P2", "Dist", "Kpmag", "dmag", "D2/D1", "F"]),
    ("morton2016_t6", "J/ApJ/822/86/table6",
     {"KOI": "~*463*"},
     ["KOI", "HZ", "Per", "dsec", "PrEB", "PrEB2", "PrHEB", "PrHEB2", "PrBEB", "PrBEB2", "fp", "FPP", "e_FPP"]),
    ("dr25_t7_hz", "J/ApJS/235/38/table7",
     {"KIC": "8845205"},
     ["KOI", "KIC", "Kepler", "Per", "Rp", "Sp", "Tstar", "Rstar", "MES", "Score"]),
    ("dr25_t8_fp", "J/ApJS/235/38/table8",
     {"-c": CENTER, "-c.rs": "60", "-out.max": "20"},
     ["_r", "KIC", "Pl", "Parent", "Prat", "Sep", "Kpmag", "Dmag", "Drat", "Mech", "Flag"]),
    ("dressing2015_t9", "J/ApJ/807/45/table9",
     {"KIC": "8845205"},
     ["KIC", "KOI", "Per", "e_Per", "E_Per", "Rp", "e_Rp", "E_Rp", "Fp", "Ref"]),
    ("berger2020_planets", "J/AJ/160/108/table1",
     {"KIC": "8845205"},
     ["KIC", "KOI", "KOIs", "PD", "Radius", "E_Radius", "e_Radius", "a", "Flux", "Flag"]),
    ("kunimoto2020_t5", "J/AJ/159/124/table5",
     {"KIC": "8845205"},
     ["KIC", "m_KIC", "P", "R", "a", "Teq", "S/N", "FPP", "Status", "Note"]),
]

def parse_asu_tsv(txt):
    lines = [ln for ln in txt.splitlines() if ln and not ln.startswith("#")]
    if len(lines) < 3:
        return [], []
    # VizieR asu-tsv has: header, units, dashes, then rows
    header = [c.strip() for c in lines[0].split("\t")]
    # find dashes line
    start_idx = 1
    for i in range(1, min(5, len(lines))):
        if set(lines[i].replace("\t", "").strip()) <= {"-"}:
            start_idx = i + 1
            break
    rows = []
    for ln in lines[start_idx:]:
        parts = [p.strip() for p in ln.split("\t")]
        if len(parts) == len(header):
            rows.append(dict(zip(header, parts)))
        else:
            rows.append({"_raw": ln})
    return header, rows

results = {}
provenance = []
last_t = 0.0

for key, source, extra_params, allowlist in QUERIES:
    wait = 1.15 - (time.time() - last_t)
    if wait > 0:
        time.sleep(wait)
    url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
    params = {"-source": source, "-out": ",".join(allowlist)}
    params.update(extra_params)
    full_url = f"{url}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(full_url, headers={"User-Agent": USER_AGENT})
    rec = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "service": "vizier_cfa",
        "key": key,
        "source": source,
        "url": url,
        "params": params,
        "allowlisted_columns": allowlist,
        "schema_checked_first": True,
        "status": None,
        "bytes": 0,
        "n_rows": 0,
        "error": None,
    }
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            raw = resp.read()
            rec["status"] = resp.status
            rec["bytes"] = len(raw)
        last_t = time.time()
        txt = raw.decode("utf-8", errors="replace")
        hdr, rows = parse_asu_tsv(txt)
        rec["n_rows"] = len(rows)
        results[key] = {"source": source, "header": hdr, "rows": rows}
    except Exception as e:
        last_t = time.time()
        rec["error"] = str(e)
        results[key] = {"source": source, "error": str(e), "rows": []}
    provenance.append(rec)

with open(OUT_PATH, "w") as f:
    json.dump(results, f, indent=2)
with open(PROV_PATH, "w") as f:
    json.dump(provenance, f, indent=2)

total_bytes = sum(p["bytes"] for p in provenance)
print(f"Completed {len(QUERIES)} VizieR queries, total bytes={total_bytes}")
for k, v in results.items():
    if "error" in v:
        print(f"ERR  {k:24s} ({v['source']}): {v['error']}")
    else:
        print(f"OK   {k:24s} ({v['source']}): {len(v['rows'])} rows")
