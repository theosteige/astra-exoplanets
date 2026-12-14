#!/usr/bin/env python3
"""Step 3: CfA VizieR ASU-TSV audit —
  (A) Missing/multi-table host stellar tables (DR25 Mathur+17, Huber+14, Berger+18 star,
      CKS-X Petigura+22, Gaia DR3 paramp/varisum)
  (B) Kepler KOI & Validation catalogs (DR25 Thompson+18, DR24 Coughlin+16, Q1-Q16 Mullally+15,
      Q1-Q12 Rowe+15 table1 ONLY, Burke+14, Batalha+13, Twicken+16, Morton+16, Coughlin+14 ephem match,
      ExoMiner, Armstrong+17/21, Astronet, ARPS, Kunimoto+20, Castro-Gonzalez+24, Ostberg+23)
  (C) Single-Transit, Long-Period, & Planet Hunters published catalogs
  (D) High-Resolution Imaging, AO, Speckle, & Visual/Wide Binaries (Furlan+17, Ziegler+17/18,
      Baranec+16, Law+14, Kraus+16, Hirsch+17, Matson+19, Colton+21, Lillo-Box+12/14, WDS, INT4, El-Badry+21, MSC)
  (E) Eclipsing Binaries & Variable Stars (target + 60" cone for positional aliases)

Strictly static public catalog metadata from vizier.cfa.harvard.edu only.
Explicitly EXCLUDES TTV numerical catalogs, transit-time lists (including b),
RV measurements, light curves, images/pixels, and TESS catalogs.
"""
import json
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

OUT_DIR = Path("./bib1492/raw")
OUT_DIR.mkdir(parents=True, exist_ok=True)

ALLOWED_HOSTS = {"vizier.cfa.harvard.edu"}
VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
USER_AGENT = "bib1492-static-audit/1.0 (paced single-worker)"

RA0 = 288.59712428133
DEC0 = 41.03644654033
COORD = f"{RA0:.8f}+{DEC0:.8f}"
KIC_ID = "5780930"
GAIA_DR3_ID = "2102111102390564864"


def parse_asu_tsv(text: str) -> dict:
    """Parse multi-table VizieR ASU-TSV without overwriting tables."""
    tables = {}
    cur_table = None
    tbl_idx = 0
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith("#RESOURCE="):
            pass
        elif line.startswith("#Table ") or line.startswith("#TABLE="):
            cur_table = line.split("=", 1)[1].strip() if "=" in line else line[7:].strip().split()[0]
        elif line.startswith("#Name:"):
            cur_table = line.split(":", 1)[1].strip()
        elif not line.startswith("#") and line.strip():
            cols = [c.strip() for c in line.split("\t")]
            units = []
            if i + 1 < len(lines) and not lines[i + 1].startswith("#"):
                units = [u.strip() for u in lines[i + 1].split("\t")]
            j = i + 2
            if j < len(lines) and set(lines[j].replace("\t", "").strip()) <= {"-", " "}:
                j += 1
            rows = []
            while j < len(lines) and lines[j].strip() and not lines[j].startswith("#"):
                vals = [v.strip() for v in lines[j].split("\t")]
                if len(vals) < len(cols):
                    vals += [""] * (len(cols) - len(vals))
                row = {}
                for c, v in zip(cols, vals):
                    low = c.lower()
                    if any(b in low for b in ("rv", "radvel", "vrad", "vbroad", "grvs")):
                        continue
                    row[c] = v
                rows.append(row)
                j += 1
            safe_cols = [c for c in cols if not any(b in c.lower() for b in ("rv", "radvel", "vrad", "vbroad", "grvs"))]
            tkey = cur_table if cur_table and cur_table not in tables else f"{cur_table or 'table'}_{tbl_idx}"
            tbl_idx += 1
            tables[tkey] = {"columns": safe_cols, "units": units, "rows": rows}
            cur_table = None
            i = j
            continue
        i += 1
    return tables


def viz_query(params: dict, label: str, receipts: list) -> dict:
    parsed = urllib.parse.urlparse(VIZIER_ASU)
    assert parsed.hostname in ALLOWED_HOSTS, f"Disallowed host: {parsed.hostname}"
    qs = urllib.parse.urlencode(params, doseq=True)
    url = f"{VIZIER_ASU}?{qs}"
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    t0 = time.time()
    ts = datetime.now(timezone.utc).isoformat()
    try:
        with urllib.request.urlopen(req, timeout=45) as resp:
            status = resp.status
            raw = resp.read().decode("utf-8", errors="replace")
    except Exception as e:
        receipts.append({"label": label, "url": url, "timestamp_utc": ts, "error": str(e)})
        time.sleep(0.5)
        return {"error": str(e), "tables": {}}
    elapsed = round(time.time() - t0, 3)
    tables = parse_asu_tsv(raw)
    nrows = sum(len(t["rows"]) for t in tables.values())
    receipts.append({
        "label": label,
        "url": url,
        "timestamp_utc": ts,
        "http_status": status,
        "elapsed_s": elapsed,
        "ntables": len(tables),
        "nrows": nrows,
    })
    time.sleep(0.45)
    return {"tables": tables}


def row_matches_target(row: dict) -> bool:
    for v in row.values():
        s = str(v).strip()
        if s in ("5780930", "005780930", "3412", "3412.01", "03412.01", "K03412", "K03412.01", "KOI-3412", "KOI-3412.01", "Kepler-1492", "Kepler-1492 b", "Kepler-1492b", GAIA_DR3_ID):
            return True
        if "5780930" in s or "3412" in s or "1492" in s:
            return True
    return False


def main():
    receipts = []
    out = {}

    queries = [
        # --- A. Multi-table Stellar Parameter Follow-ups (fixed parser!) ---
        ("mathur2017_dr25_stellar", {"-source": "J/ApJS/229/30/dr25", "KIC": KIC_ID, "-out.max": "10"}),
        ("huber2014_q1q16_stellar", {"-source": "J/ApJS/211/2/kicq1_16", "KIC": KIC_ID, "-out.max": "10"}),
        ("berger2018_dr2_alltables", {"-source": "J/ApJ/866/99", "KIC": KIC_ID, "-out.max": "10"}),
        ("petigura2022_cks10_cone5", {"-source": "J/AJ/163/179", "-c": COORD, "-c.rs": "5", "-out.max": "20"}),
        ("gaiadr3_paramp_cone3", {"-source": "I/355/paramp", "-c": COORD, "-c.rs": "3", "-out": "_r,Source,Teff,b_Teff,B_Teff,logg,b_logg,B_logg,[M/H],Dist,AG,E(BP-RP),Rad,Rad-Flame,b_Rad-Flame,B_Rad-Flame,Lum-Flame,Mass-Flame,Age-Flame,Evol,SpType-ELS,Flag-Flame", "-out.max": "5"}),
        ("gaiadr3_varisum_cone5", {"-source": "I/358/varisum", "-c": COORD, "-c.rs": "5", "-out.max": "10"}),
        ("gaiadr3_vclassre_cone5", {"-source": "I/358/vclassre", "-c": COORD, "-c.rs": "5", "-out.max": "10"}),

        # --- B. Kepler KOI & Validation Catalogs ---
        ("thompson2018_dr25_kic", {"-source": "J/ApJS/235/38", "KIC": KIC_ID, "-out.max": "20"}),
        ("thompson2018_dr25_cone60", {"-source": "J/ApJS/235/38", "-c": COORD, "-c.rs": "60", "-out.max": "30"}),
        ("coughlin2016_dr24_kic", {"-source": "J/ApJS/224/12", "KIC": KIC_ID, "-out.max": "20"}),
        ("mullally2015_q1q16_kic", {"-source": "J/ApJS/217/31", "KIC": KIC_ID, "-out.max": "20"}),
        # NOTE: Rowe+ 2015 table1 ONLY (KOI summary, NO transit timing tables!)
        ("rowe2015_q1q12_t1", {"-source": "J/ApJS/217/16/table1", "KIC": KIC_ID, "-out.max": "20"}),
        ("burke2014_q1q8_kic", {"-source": "J/ApJS/210/19", "KIC": KIC_ID, "-out.max": "20"}),
        ("batalha2013_q1q6_kic", {"-source": "J/ApJS/204/24", "KIC": KIC_ID, "-out.max": "20"}),
        ("twicken2016_dr25_tps_kic", {"-source": "J/AJ/152/158", "KIC": KIC_ID, "-out.max": "20"}),
        ("twicken2016_dr25_tps_cone5", {"-source": "J/AJ/152/158", "-c": COORD, "-c.rs": "5", "-out.max": "20"}),
        ("morton2016_vespa_cone5", {"-source": "J/ApJ/822/86", "-c": COORD, "-c.rs": "5", "-out.max": "20"}),
        ("coughlin2014_ephem_cone60", {"-source": "J/AJ/147/119", "-c": COORD, "-c.rs": "60", "-out.max": "20"}),
        ("coughlin2014_ephem_kic", {"-source": "J/AJ/147/119", "KIC": KIC_ID, "-out.max": "20"}),
        ("valizadegan2022_exominer", {"-source": "J/ApJ/926/120", "-c": COORD, "-c.rs": "10", "-out.max": "20"}),
        ("armstrong2021_ml_val", {"-source": "J/MNRAS/504/5327", "-c": COORD, "-c.rs": "10", "-out.max": "20"}),
        ("armstrong2017_som", {"-source": "J/MNRAS/465/2634", "-c": COORD, "-c.rs": "10", "-out.max": "20"}),
        ("shallue2018_astronet", {"-source": "J/AJ/155/94", "-c": COORD, "-c.rs": "10", "-out.max": "20"}),
        ("caceres2019_arps", {"-source": "J/AJ/158/58", "-c": COORD, "-c.rs": "10", "-out.max": "20"}),
        ("kunimoto2020_kepler", {"-source": "J/AJ/159/248", "-c": COORD, "-c.rs": "10", "-out.max": "20"}),
        ("castrogonzalez2024_ridge", {"-source": "J/A+A/689/A250", "-c": COORD, "-c.rs": "10", "-out.max": "10"}),
        ("ostberg2023_venus", {"-source": "J/AJ/165/168", "-c": COORD, "-c.rs": "10", "-out.max": "10"}),

        # --- C. Single-Transit, Long-Period, & Planet Hunters Catalogs ---
        ("wang2015_ph8_cone60", {"-source": "J/ApJ/815/127", "-c": COORD, "-c.rs": "60", "-out.max": "20"}),
        ("uehara2016_single_cone60", {"-source": "J/ApJ/822/2", "-c": COORD, "-c.rs": "60", "-out.max": "20"}),
        ("foremanmackey2016_cone60", {"-source": "J/ApJ/831/64", "-c": COORD, "-c.rs": "60", "-out.max": "20"}),
        ("kawahara2019_snowline_cone60", {"-source": "J/AJ/157/248", "-c": COORD, "-c.rs": "60", "-out.max": "20"}),
        ("herman2019_longp_cone60", {"-source": "J/AJ/157/218", "-c": COORD, "-c.rs": "60", "-out.max": "20"}),
        ("schmitt2014_ph6_cone60", {"-source": "J/AJ/148/28", "-c": COORD, "-c.rs": "60", "-out.max": "20"}),
        ("wang2013_ph5_cone60", {"-source": "J/ApJ/776/10", "-c": COORD, "-c.rs": "60", "-out.max": "20"}),
        ("lintott2013_ph4_cone60", {"-source": "J/AJ/145/145", "-c": COORD, "-c.rs": "60", "-out.max": "20"}),
        ("schwamb2012_ph3_cone60", {"-source": "J/MNRAS/428/1077", "-c": COORD, "-c.rs": "60", "-out.max": "20"}),
        ("ofir2013_indep_cone60", {"-source": "J/A+A/555/A58", "-c": COORD, "-c.rs": "60", "-out.max": "20"}),
        ("huang2013_newcand_cone60", {"-source": "J/MNRAS/429/2001", "-c": COORD, "-c.rs": "60", "-out.max": "20"}),
        ("jackson2013_usp_cone60", {"-source": "J/ApJ/779/165", "-c": COORD, "-c.rs": "60", "-out.max": "20"}),

        # --- D. High-Resolution Imaging, AO, Speckle, & Visual/Wide Binaries ---
        ("furlan2017_kfop_cone10", {"-source": "J/AJ/153/71", "-c": COORD, "-c.rs": "10", "-out.max": "30"}),
        ("furlan2017_kfop_koi", {"-source": "J/AJ/153/71", "KOI": "3412", "-out.max": "30"}),
        ("ziegler2017_roboao3_cone10", {"-source": "J/AJ/153/66", "-c": COORD, "-c.rs": "10", "-out.max": "30"}),
        ("ziegler2017_roboao3_koi", {"-source": "J/AJ/153/66", "KOI": "*3412*", "-out.max": "30"}),
        ("ziegler2018a_roboao4_cone10", {"-source": "J/AJ/155/161", "-c": COORD, "-c.rs": "10", "-out.max": "20"}),
        ("ziegler2018b_roboao5_cone10", {"-source": "J/AJ/156/83", "-c": COORD, "-c.rs": "10", "-out.max": "20"}),
        ("baranec2016_roboao2_cone10", {"-source": "J/AJ/152/18", "-c": COORD, "-c.rs": "10", "-out.max": "20"}),
        ("law2014_roboao1_cone10", {"-source": "J/ApJ/791/35", "-c": COORD, "-c.rs": "10", "-out.max": "20"}),
        ("kraus2016_nirc2_cone10", {"-source": "J/AJ/152/8", "-c": COORD, "-c.rs": "10", "-out.max": "20"}),
        ("hirsch2017_comp_cone10", {"-source": "J/AJ/153/117", "-c": COORD, "-c.rs": "10", "-out.max": "20"}),
        ("matson2019_speckle_cone10", {"-source": "J/AJ/157/211", "-c": COORD, "-c.rs": "10", "-out.max": "20"}),
        ("colton2021_dssi_cone10", {"-source": "J/AJ/161/21", "-c": COORD, "-c.rs": "10", "-out.max": "20"}),
        ("lillobox2014_astralux_cone10", {"-source": "J/A+A/566/A103", "-c": COORD, "-c.rs": "10", "-out.max": "20"}),
        ("lillobox2012_astralux_cone10", {"-source": "J/A+A/546/A10", "-c": COORD, "-c.rs": "10", "-out.max": "20"}),
        ("wds_60arcsec", {"-source": "B/wds/wds", "-c": COORD, "-c.rs": "60", "-out.max": "20"}),
        ("int4_30arcsec", {"-source": "VI/120", "-c": COORD, "-c.rs": "30", "-out.max": "20"}),
        ("elbadry2021_widebin", {"-source": "J/MNRAS/506/2269", "-c": COORD, "-c.rs": "30", "-out.max": "20"}),
        ("tokovinin_msc_60", {"-source": "J/ApJS/235/6", "-c": COORD, "-c.rs": "60", "-out.max": "20"}),

        # --- E. Eclipsing Binaries & Variable Stars (target + 60" cone) ---
        ("kirk2016_kebc_cone60", {"-source": "J/AJ/151/68", "-c": COORD, "-c.rs": "60", "-out.max": "30"}),
        ("slawson2011_kebc_cone60", {"-source": "J/AJ/142/160", "-c": COORD, "-c.rs": "60", "-out.max": "30"}),
        ("vsx_cone60", {"-source": "B/vsx/vsx", "-c": COORD, "-c.rs": "60", "-out.max": "30"}),
        ("asassn_var_cone60", {"-source": "II/366/catv2021", "-c": COORD, "-c.rs": "60", "-out.max": "30"}),
        ("ztf_var_cone60", {"-source": "J/ApJS/249/18", "-c": COORD, "-c.rs": "60", "-out.max": "30"}),
        ("atlas_var_cone60", {"-source": "J/AJ/156/241", "-c": COORD, "-c.rs": "60", "-out.max": "30"}),
    ]

    for key, qparams in queries:
        res = viz_query(qparams, f"viz_{key}", receipts)
        # For non-cone queries, filter out fallback tables that didn't match our target ID
        if "-c" not in qparams:
            for tname, td in list(res.get("tables", {}).items()):
                td["rows"] = [r for r in td["rows"] if row_matches_target(r)]
                if not td["rows"]:
                    del res["tables"][tname]
        out[key] = res
        nrows = sum(len(t["rows"]) for t in res.get("tables", {}).values())
        if nrows > 0 or res.get("error"):
            print(f"  *** {key:32s}: {nrows} row(s) in {list(res.get('tables', {}).keys())} {res.get('error','')[:80]}")
        else:
            print(f"      {key:32s}: 0")

    payload = {"receipts": receipts, "data": out}
    out_path = OUT_DIR / "step3_vizier_planets_ao_eb.json"
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved {out_path} ({out_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
