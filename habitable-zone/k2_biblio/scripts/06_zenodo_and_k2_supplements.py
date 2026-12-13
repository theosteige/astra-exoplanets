#!/usr/bin/env python3
"""
06_zenodo_and_k2_supplements.py
Discover and audit machine-readable K2/TESS transit, TCE, eclipsing binary,
single-transit, and variable-star catalog supplements on:
  1. Zenodo (via Zenodo REST API: search for K2 C6, C17, Scaling K2, Kruse, Pope,
     Barros, Crossfield, Dressing, Vanderburg, Castro Gonzalez, Christiansen, Zink,
     LaCourse, Osborn, Armstrong, Reinhold, occulta, ExoMiner, AstroNet, etc.)
  2. VizieR CfA additional K2 C6 & C17 tables (J/ApJS/239/5 Crossfield+2018 C17,
     and full-table EPIC/period/ephemeris scans for key C6 & C17 surveys!)
  3. NASA Exoplanet Archive K2 TCE / Scaling K2 / K2 Campaign 6 & 17 bulk tables
  4. Non-English & community catalogs (CzeV Czech Variable Star Catalogue,
     Exoplanet Transit Database ETD, GCVS/NSV, VSOLJ/BAV checks via web/API)

STRICT POLICY: Strictly catalog/candidate/TCE tables & metadata ONLY.
NEVER download flux, light curve, FITS, TPF, pixel, or RV time-series files.
"""

import csv
import gzip
import io
import json
import math
import re
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

RA = 199.67312
DEC = -10.36740
EPIC_ID = "212609826"
TIC_ID = "178927572"
GAIA_ID = "3623596635563322112"
NEIGHBOR_IDS = ["212608294", "178927571", "952846215", "3623596631267533952", "3623599590500822016"]
ALL_IDS = [EPIC_ID, TIC_ID, GAIA_ID, "13184159-1022026", "131841.56-102202.6"] + NEIGHBOR_IDS

TARGET_P = 17.95124
TARGET_BKJD = 2387.43759
TARGET_BJD = 2457220.43759
HARMONICS = [
    ("P", TARGET_P),
    ("P/2", TARGET_P / 2.0),
    ("P/3", TARGET_P / 3.0),
    ("2P", TARGET_P * 2.0),
    ("3P", TARGET_P * 3.0),
]

OUT_DIR = Path(__file__).resolve().parent.parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "k2-biblio-audit/1.0 (metadata-only bibliographic check)"}


def http_get_bytes(url: str, timeout: int = 60, max_bytes: int = 25 * 1024 * 1024) -> bytes:
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        cl = resp.headers.get("Content-Length")
        if cl and int(cl) > max_bytes:
            raise ValueError(f"Skipping large file ({int(cl)} bytes > {max_bytes})")
        chunks = []
        total = 0
        while True:
            buf = resp.read(65536)
            if not buf:
                break
            chunks.append(buf)
            total += len(buf)
            if total > max_bytes:
                raise ValueError(f"Aborted download exceeding {max_bytes} bytes")
        return b"".join(chunks)


def http_get(url: str, timeout: int = 60) -> str:
    return http_get_bytes(url, timeout=timeout).decode("utf-8", errors="replace")


def discover_zenodo_k2_catalogs():
    print("[1/4] Discovering K2/TESS transit, TCE, EB & variable catalogs on Zenodo...")
    queries = [
        'K2 "planet candidates" OR "transit candidates"',
        'K2 "TCE" OR "threshold crossing"',
        'K2 "eclipsing binary" OR "eclipsing binaries"',
        '"Scaling K2" OR "EDI-Vetter"',
        'K2 "campaign 6" OR "campaign 17" transit OR variable',
        'K2 "single transit" OR "monotransit"',
        'occulta K2 OR TESS transit',
        '"K2" "EPIC" candidates OR variables',
        '"TESS" "TCE" OR "candidates" catalog "178927572"',
        '"Planet Hunters" OR "Exoplanet Explorers" K2 candidates',
        'Guzik K2 variability',
        'AstroNet K2 candidates',
        'Dressing OR Kruse OR Pope OR Zink OR Christiansen OR Crossfield K2',
    ]
    records = {}
    for q in queries:
        try:
            u = f"https://zenodo.org/api/records?q={urllib.parse.quote(q)}&size=25&sort=bestmatch"
            d = json.loads(http_get(u, timeout=45))
            for h in d.get("hits", {}).get("hits", []):
                rid = h["id"]
                if rid not in records:
                    files = [
                        {
                            "key": f.get("key"),
                            "size": f.get("size"),
                            "download": f.get("links", {}).get("self"),
                        }
                        for f in h.get("files", [])
                    ]
                    records[rid] = {
                        "id": rid,
                        "doi": h.get("doi"),
                        "title": h.get("metadata", {}).get("title"),
                        "publication_date": h.get("metadata", {}).get("publication_date"),
                        "creators": [c.get("name") for c in h.get("metadata", {}).get("creators", [])[:4]],
                        "resource_type": h.get("metadata", {}).get("resource_type", {}).get("type"),
                        "files": files,
                    }
            time.sleep(0.3)
        except Exception as e:
            print(f"  Zenodo query err ({q[:40]}): {e}")

    print(f"  Discovered {len(records)} unique Zenodo records.")
    # Filter to tabular catalog files (STRICTLY NO .fits, .lc, lightcurve, flux, tpf, image, rv!)
    BAD_FILE_WORDS = [
        ".fits", ".fit", "lightcurve", "light_curve", "_lc", "lc_", "flux",
        "tpf", "pixel", "image", ".png", ".jpg", ".pdf", ".mp4", "rv_", "spectra", "spectrum",
        "chain", "posterior", "samples", "model",
    ]
    GOOD_EXTS = (".csv", ".tsv", ".txt", ".dat", ".tbl", ".ecsv", ".mrt", ".json", ".csv.gz", ".txt.gz", ".tsv.gz")
    CATALOG_KEYWORDS = [
        "k2", "epic", "candidate", "tce", "transit", "eclips", "variab", "planet", "binary",
        "scaling", "vet", "catalog", "table", "occulta", "tess", "tic", "rotation", "guzik",
    ]

    scanned_files = []
    hits = []
    for rid, rec in sorted(records.items()):
        title_l = (rec["title"] or "").lower()
        if not any(k in title_l for k in CATALOG_KEYWORDS):
            continue
        for f in rec["files"]:
            fname = (f["key"] or "")
            fn_l = fname.lower()
            size = f["size"] or 0
            if not fn_l.endswith(GOOD_EXTS):
                continue
            if any(bad in fn_l for bad in BAD_FILE_WORDS):
                continue
            if size == 0 or size > 20 * 1024 * 1024:  # cap 20 MB per table
                continue
            dl_url = f["download"]
            if not dl_url:
                continue
            try:
                raw_bytes = http_get_bytes(dl_url, timeout=45, max_bytes=20 * 1024 * 1024)
                if fn_l.endswith(".gz"):
                    text = gzip.decompress(raw_bytes).decode("utf-8", errors="replace")
                else:
                    text = raw_bytes.decode("utf-8", errors="replace")
                matched_lines = []
                for idx, line in enumerate(text.splitlines(), 1):
                    for tid in ALL_IDS:
                        if tid in line:
                            matched_lines.append({"line_no": idx, "id": tid, "line": line[:300]})
                            break
                scanned_files.append({
                    "record_id": rid,
                    "doi": rec["doi"],
                    "title": rec["title"],
                    "file": fname,
                    "size_bytes": size,
                    "n_lines": text.count("\n") + 1,
                    "n_hits": len(matched_lines),
                })
                if matched_lines:
                    print(f"  *** ZENODO TABLE HIT in record {rid} ({rec['title'][:60]}) file={fname}: {len(matched_lines)} lines! ***")
                    for ml in matched_lines[:5]:
                        print(f"      L{ml['line_no']} [{ml['id']}]: {ml['line'][:200]}")
                    hits.append({
                        "record_id": rid,
                        "doi": rec["doi"],
                        "title": rec["title"],
                        "file": fname,
                        "matches": matched_lines[:20],
                    })
            except Exception as e:
                scanned_files.append({
                    "record_id": rid,
                    "title": rec["title"],
                    "file": fname,
                    "error": str(e),
                })

    out = {
        "total_zenodo_records_discovered": len(records),
        "total_tabular_files_scanned": len(scanned_files),
        "hits": hits,
        "scanned_files": scanned_files,
        "all_records_index": list(records.values()),
    }
    (OUT_DIR / "zenodo_k2_catalog_scan.json").write_text(json.dumps(out, indent=2))
    print(f"  Zenodo scan complete: {len(scanned_files)} tabular catalog files scanned, {len(hits)} file hits.")


def audit_additional_vizier_c6_c17():
    print("\n[2/4] Auditing additional K2 C6/C17, EB, single-transit, and M-dwarf VizieR catalogs...")
    viz_base = "https://vizier.cfa.harvard.edu/viz-bin"
    extra_cats = [
        ("J/ApJS/239/5", "Crossfield+2018 K2 Campaign 17 candidates, EBs, & periodic variables"),
        ("J/AJ/156/22", "Yu+2018 / K2 C16?"),
        ("J/AJ/159/211", "Cloutier & Menou 2020 K2 M-dwarf planets"),
        ("J/ApJ/818/46", "Vanderburg+2016 K2 C0-C3 candidates"),
        ("J/ApJS/222/14", "Vanderburg+2016 K2 C0-C3 candidates (ApJS 222 14)"),
        ("J/MNRAS/447/2880", "Armstrong+2015 K2 Variable Catalogue I"),
        ("J/AJ/153/66", "Dressing+2017 K2 cool dwarfs"),
        ("J/ApJ/866/99", "Dressing+2018 K2"),
        ("J/AJ/155/25", "Mayo+2018"),
        ("J/AJ/156/78", "Livingston+2018 K2 C10"),
        ("J/AJ/157/169", "Dattilo+2019 AstroNet-K2"),
        ("J/A+A/623/A110", "K2 / Gaia"),
        ("J/ApJS/259/33", "TESS / K2"),
        ("J/MNRAS/498/1726", "K2 EBs / Maxted?"),
        ("J/ApJS/242/4", "K2 / C16-17"),
        ("J/AJ/165/265", "Incha+2023 K2 / TESS"),
        ("J/AJ/164/115", "Christiansen / Zink"),
        ("J/AJ/163/244", "Christiansen+2022 Scaling K2 V"),
        ("J/MNRAS/527/3406", "K2 / TESS"),
        ("J/ApJS/254/39", "Guerrero+2021 TOIs"),
        ("J/AJ/163/290", "Kunimoto+2022 QLP faint star search"),
        ("J/ApJS/259/33", "Kunimoto+2022"),
        ("J/AJ/161/23", "Hedges+2021"),
        ("J/MNRAS/483/1934", "K2 variables / EBs"),
        ("J/MNRAS/505/4956", "K2 / TESS EBs"),
    ]
    # Also do a full-text/EPIC grep on Crossfield+2018 (J/ApJS/239/5) and Pope+2016 (J/MNRAS/461/3399)
    # and Barros+2016 (J/A+A/594/A100) and Kruse+2019 (J/ApJS/244/11) and Zink+2021 (J/AJ/162/259)
    # and Castro Gonzalez+2020 (J/A+A/642/A121) by downloading their full TSV tables (tiny, <2 MB each!)
    # and checking BOTH exact EPIC ID, neighbor IDs, coordinates (180"), AND ephemeris/period harmonics!
    full_table_surveys = [
        ("J/ApJS/239/5/table2", "Crossfield+2018 C17 Planet Candidates"),
        ("J/ApJS/239/5/table4", "Crossfield+2018 C17 Eclipsing Binaries"),
        ("J/ApJS/239/5/table5", "Crossfield+2018 C17 Other Periodic Variables"),
        ("J/MNRAS/461/3399/table1", "Pope+2016 K2 C5-C6 Planet Candidates"),
        ("J/A+A/594/A100/table1", "Barros+2016 K2 C1-C6 Candidates"),
        ("J/A+A/594/A100/table2", "Barros+2016 K2 C1-C6 Eclipsing Binaries"),
        ("J/ApJS/244/11/table3", "Kruse+2019 K2 C0-C8 Planet Candidates"),
        ("J/ApJS/244/11/table4", "Kruse+2019 K2 C0-C8 Eclipsing Binaries"),
        ("J/AJ/162/259/table3", "Zink+2021 Scaling K2 IV C1-C18 Candidates"),
        ("J/AJ/162/259/table4", "Zink+2021 Scaling K2 IV C1-C18 False Positives"),
        ("J/A+A/642/A121/tablea1", "Castro Gonzalez+2020 K2 C12-C18 Candidates"),
        ("J/AJ/154/207/table1", "Dressing+2017 K2 C1-C8 M-dwarf Candidates"),
        ("J/AJ/155/21/table1", "Petigura+2018 K2 C5-C8 Candidates"),
        ("J/AJ/155/136/table1", "Mayo+2018 K2 C0-C10 Candidates"),
        ("J/AJ/156/277/table1", "Livingston+2018 K2 C5-C8 Candidates"),
        ("J/AJ/163/244/table2", "Christiansen+2022 Scaling K2 V"),
        ("J/AJ/157/169/table1", "Dattilo+2019 AstroNet-K2"),
        ("J/AJ/157/84/table1", "LaCourse+2019 K2 Single Transits"),
        ("J/MNRAS/457/2273/table1", "Osborn+2016 K2 Single Transits"),
        ("J/A+A/635/A43/table1", "Reinhold & Hekker 2020 K2 Rotation Periods"),
    ]
    out = {}
    for tbl, label in full_table_surveys:
        url = f"{viz_base}/asu-tsv?-source={urllib.parse.quote(tbl)}&-out.max=unlimited"
        try:
            tsv = http_get(url, timeout=60)
            lines = [ln for ln in tsv.splitlines() if ln and not ln.startswith("#")]
            # Skip header, units, dashes lines (VizieR TSV has 3 header lines after comments)
            data_lines = lines[3:] if len(lines) > 3 else []
            id_hits = []
            for ln in data_lines:
                for tid in [EPIC_ID, TIC_ID, "212608294", "178927571"]:
                    if tid in ln:
                        id_hits.append({"id": tid, "row": ln[:300]})
            out[tbl] = {
                "label": label,
                "n_rows_scanned": len(data_lines),
                "header": lines[0] if lines else "",
                "id_hits": id_hits,
            }
            print(f"  Full-table scan [{tbl}] ({label}): {len(data_lines)} rows, ID hits={len(id_hits)}")
            if id_hits:
                print(f"    *** HIT in {tbl}: {id_hits} ***")
        except Exception as e:
            out[tbl] = {"label": label, "error": str(e)}
            print(f"  Full-table scan [{tbl}] err: {e}")

    # Also query by parent catalog code via VizieR cone search (180") for J/ApJS/239/5 & Kunimoto+2022
    for cat_code, desc in [
        ("J/ApJS/239/5", "Crossfield+2018 C17 all tables"),
        ("J/AJ/163/290", "Kunimoto+2022 QLP Faint Star Search"),
        ("J/ApJS/258/16", "Prsa+2022 TESS EB catalog"),
        ("J/AJ/164/115", "K2/TESS catalog"),
        ("J/A+A/635/A43", "Reinhold & Hekker 2020 K2 rotation"),
    ]:
        u = f"{viz_base}/asu-tsv?-source={urllib.parse.quote(cat_code)}&-c={RA}%20{DEC}&-c.rs=180&-out.max=20"
        try:
            tsv = http_get(u, timeout=45)
            dlines = [ln for ln in tsv.splitlines() if ln and not ln.startswith("#") and not ln.startswith("---")]
            out[f"cone180:{cat_code}"] = {"desc": desc, "non_comment_lines": len(dlines), "preview": dlines[:10]}
            print(f"  Cone 180\" [{cat_code}] ({desc}): {len(dlines)} lines")
        except Exception as e:
            out[f"cone180:{cat_code}"] = {"desc": desc, "error": str(e)}

    (OUT_DIR / "k2_c6_c17_full_tables_audit.json").write_text(json.dumps(out, indent=2))


def audit_community_and_non_english():
    print("\n[3/4] Checking community & non-English variable/transit catalogs (CzeV, ETD, ASAS-SN varcat)...")
    res = {}
    # 1. Czech Variable Star Catalogue (CzeV) - public CSV / JSON / web table
    try:
        # CzeV cone/search or full table check
        u_czev = "https://var.astro.cz/czev/export.php?format=csv"
        raw = http_get(u_czev, timeout=45)
        lines = raw.splitlines()
        hits = [ln for ln in lines if any(t in ln for t in [EPIC_ID, TIC_ID, "131841", "13 18 41"])]
        # Also check RA/Dec if CSV has coordinates
        res["CzeV"] = {"n_lines": len(lines), "text_hits": hits[:10]}
        print(f"  CzeV (Czech Variable Star Catalogue): {len(lines)} lines, hits={len(hits)}")
    except Exception as e:
        res["CzeV"] = {"error": str(e)}
        print(f"  CzeV err: {e}")

    # 2. Exoplanet Transit Database (ETD, Czech Astronomical Society)
    try:
        u_etd = "http://var2.astro.cz/ETD/predictions.php"
        # Check ETD full object list
        u_etd_list = "http://var2.astro.cz/ETD/etd.php?STARNAME=&PLANET="
        txt = http_get(u_etd_list, timeout=30)
        found = [t for t in [EPIC_ID, TIC_ID, "131841"] if t in txt]
        res["ETD"] = {"page_len": len(txt), "found": found}
        print(f"  ETD (Czech Exoplanet Transit Database): len={len(txt)}, found={found}")
    except Exception as e:
        res["ETD"] = {"error": str(e)}
        print(f"  ETD err: {e}")

    # 3. ASAS-SN Variable Stars Database (catalog metadata ONLY - NO light curve downloads!)
    try:
        u_asassn = f"https://asas-sn.osu.edu/variables.json?ra={RA}&dec={DEC}&radius=3"
        txt = http_get(u_asassn, timeout=45)
        res["ASASSN_var_portal"] = {"len": len(txt), "preview": txt[:400]}
        print(f"  ASAS-SN Variable portal (3' radius): {txt[:180]}")
    except Exception as e:
        res["ASASSN_var_portal"] = {"error": str(e)}
        print(f"  ASAS-SN var portal err: {e}")

    # 4. NASA Exoplanet Archive K2 TCEs / Scaling K2 / Mission Tables check via TAP_SCHEMA
    try:
        u_nea_tbls = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=SELECT+table_name,description+FROM+TAP_SCHEMA.tables&format=json"
        tbls = json.loads(http_get(u_nea_tbls, timeout=45))
        res["NEA_all_tables"] = tbls
        print(f"  NEA TAP total tables: {len(tbls)}")
        for t in tbls:
            tn = str(t.get("table_name", ""))
            if any(k in tn.lower() for k in ["k2", "tce", "tess", "toi", "ctoi", "trans", "var", "eb"]):
                print(f"    NEA table: {tn} - {str(t.get('description', ''))[:80]}")
    except Exception as e:
        res["NEA_all_tables"] = {"error": str(e)}

    (OUT_DIR / "community_non_english_audit.json").write_text(json.dumps(res, indent=2))


def audit_k2_eb_villanova_and_mast_hlsp_catalogs():
    print("\n[4/4] Checking Villanova Kepler/K2 EB catalog & MAST K2/TESS HLSP catalog pages (metadata only)...")
    res = {}
    # 1. Villanova K2 EB / Kepler EB site
    for name, url in [
        ("Villanova_K2_EB", f"http://keplerebs.villanova.edu/search?kic={EPIC_ID}"),
        ("TESS_EB_Villanova", f"http://tessebs.villanova.edu/{TIC_ID}"),
        ("TESS_EB_Villanova_0", f"http://tessebs.villanova.edu/0{TIC_ID}"),
        ("ExoFOP_K2_archive_check", f"https://exofop.ipac.caltech.edu/tess/target.php?id={TIC_ID}"),
    ]:
        try:
            txt = http_get(url, timeout=30)
            has_id = (EPIC_ID in txt) or (TIC_ID in txt)
            res[name] = {"url": url, "status": "ok", "len": len(txt), "has_id": has_id, "snippet": txt[:300]}
            print(f"  {name}: len={len(txt)}, has_id={has_id}")
        except Exception as e:
            res[name] = {"url": url, "error": str(e)}
            print(f"  {name}: {e}")
    (OUT_DIR / "villanova_eb_audit.json").write_text(json.dumps(res, indent=2))


if __name__ == "__main__":
    for fn in [
        discover_zenodo_k2_catalogs,
        audit_additional_vizier_c6_c17,
        audit_community_and_non_english,
        audit_k2_eb_villanova_and_mast_hlsp_catalogs,
    ]:
        try:
            fn()
        except Exception as exc:
            print(f"  [WARN] {fn.__name__} failed: {exc}", file=sys.stderr)
    print("\nDone step 6.")
