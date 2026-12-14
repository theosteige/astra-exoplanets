#!/usr/bin/env python3
"""02_gaia_variability_vizier.py
1. Complete NEA TAP exact-ID checks (ps, k2candidates, k2targets) + K2 C8 GO8031/GO8056 proposal metadata
2. STRICT STATIC ALLOWLIST ESA Gaia DR4 & DR3 TAP audit for Gaia 2533034551400953728 + all 120" neighbors
   (ZERO epoch photometry, ZERO spectra, ZERO RV / radial_velocity columns or tables!)
3. Live AAVSO VSX API (300" cone + exact IDs), ALeRCE ZTF object metadata (60" cone, NO LC/detections),
   Gaia Photometric Science Alerts CSV metadata (180" cone), and VizieR variable/EB/rotation catalogs
4. Unfiltered VizieR ALL (~25,000+ tables) within 5" of J2000 AND 5" of J2017.5 (covers 3.0" PM shift)
5. Targeted K2 C8 / M-dwarf / TESS / single-transit / EB VizieR cone + exact-EPIC/TIC ID scans
   (incl. Dattilo+2019 28,029 TCEs, Kruse+2019, Zink+2021, Petigura+2018, Dressing+2017, Mayo+2018,
   Livingston+2018, LaCourse+2019, Incha+2023, Prsa+2022, Kunimoto+2022, etc.)

STRICT POLICY: Metadata, static catalogs, and bibliography ONLY. Single-threaded, portable relative paths.
"""
import csv
import html as htmllib
import json
import re
import ssl
import subprocess
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

OUT_DIR = Path("./bib248/data")
OUT_DIR.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "bib248-prior-art-audit/1.0 (metadata-only bibliographic check)"}
CTX = ssl.create_default_context()
VIZ_BASE = "https://vizier.cfa.harvard.edu/viz-bin"

RA_J2000 = 16.4378845
DEC_J2000 = -1.3319397
RA_2017 = 16.438698208633884
DEC_2017 = -1.3321446993916828
TIC_ID = "248342667"
EPIC_ID = "220166618"
TARGET_SID = 2533034551400953728

# Strict static-only Gaia allowlist (NO epoch photometry, NO spectra, NO RV tables/columns!)
ALLOWLIST_GAIA_TABLES = [
    "gaiadr4.gaia_exoplanet_candidates",
    "gaiadr4.vari_summary",
    "gaiadr4.vari_classifier_result",
    "gaiadr4.vari_eclipsing_binary",
    "gaiadr4.vari_planetary_transit",
    "gaiadr4.vari_rotation_modulation",
    "gaiadr4.vari_short_timescale",
    "gaiadr4.vari_flaring_star",
    "gaiadr4.vari_compact_companion",
    "gaiadr4.vari_long_period_variable",
    "gaiadr4.vari_ms_oscillator",
    "gaiadr4.vari_pms_oscillator",
    "gaiadr4.vari_rrlyrae",
    "gaiadr4.vari_cepheid",
    "gaiadr4.vari_yso",
    "gaiadr4.vari_unsupervised",
    "gaiadr4.nss_two_body_orbit",
    "gaiadr4.nss_acceleration_astro",
    "gaiadr4.nss_acceleration_astro_supp",
    "gaiadr4.nss_multiple_orbits",
    "gaiadr4.nss_multiplicity",
    "gaiadr4.nss_masses",
    "gaiadr4.nss_resolved_pair",
    "gaiadr3.vari_summary",
    "gaiadr3.vari_classifier_result",
    "gaiadr3.vari_eclipsing_binary",
    "gaiadr3.vari_planetary_transit",
    "gaiadr3.vari_rotation_modulation",
    "gaiadr3.vari_short_timescale",
    "gaiadr3.vari_compact_companion",
    "gaiadr3.vari_long_period_variable",
    "gaiadr3.vari_ms_oscillator",
    "gaiadr3.nss_two_body_orbit",
    "gaiadr3.nss_acceleration_astro",
    "gaiadr3.nss_vim_fl",
    "gaiadr3.binary_masses",
]


def http_get(url, timeout=60, use_curl=False):
    if use_curl:
        cp = subprocess.run(
            ["curl", "-fsSL", "--max-time", str(timeout), "-A", HEADERS["User-Agent"], url],
            capture_output=True, text=True,
        )
        if cp.returncode != 0:
            raise RuntimeError(f"curl rc={cp.returncode}: {cp.stderr[:200]}")
        return cp.stdout
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
        return r.read().decode("utf-8", errors="replace")


def tap_query(ep, adql, timeout=45, retries=3):
    last = None
    for i in range(retries):
        try:
            payload = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql}).encode()
            req = urllib.request.Request(ep, data=payload, headers={**HEADERS, "Content-Type": "application/x-www-form-urlencoded"})
            with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
                d = json.loads(r.read().decode("utf-8", errors="replace"))
            if isinstance(d, list):
                return d
            cols = [c["name"] for c in d.get("metadata", [])]
            return [dict(zip(cols, row)) for row in d.get("data", [])]
        except urllib.error.HTTPError as e:
            body = e.read().decode("utf-8", errors="replace")[:250] if hasattr(e, "read") else ""
            last = f"HTTP {e.code}: {body}"
            if e.code == 400:
                raise RuntimeError(last)
            time.sleep(2.0 * (i + 1))
        except Exception as e:
            last = str(e)
            time.sleep(2.0 * (i + 1))
    raise RuntimeError(last)


def parse_votable(xml_text):
    root = ET.fromstring(xml_text)
    cats = []
    for res_elem in root.iter():
        if res_elem.tag.endswith("RESOURCE") and res_elem.attrib.get("type") == "results":
            res_name = res_elem.attrib.get("name", "")
            res_desc = ""
            for child in res_elem:
                if child.tag.endswith("DESCRIPTION") and child.text:
                    res_desc = child.text.strip()
                elif child.tag.endswith("TABLE"):
                    t_name = child.attrib.get("name", "")
                    t_desc = ""
                    fields = []
                    rows_data = []
                    for tchild in child:
                        if tchild.tag.endswith("DESCRIPTION") and tchild.text:
                            t_desc = tchild.text.strip()
                        elif tchild.tag.endswith("FIELD"):
                            fields.append(tchild.attrib.get("name", ""))
                        elif tchild.tag.endswith("DATA"):
                            for tr in tchild.iter():
                                if tr.tag.endswith("TR"):
                                    vals = [td.text or "" for td in tr if td.tag.endswith("TD")]
                                    rows_data.append(dict(zip(fields, vals)))
                    if rows_data:
                        cats.append({
                            "resource": res_name, "resource_desc": res_desc,
                            "table": t_name, "table_desc": t_desc,
                            "nrows": len(rows_data), "rows": rows_data,
                        })
    return cats


def collect_neighbor_ids():
    sids = [TARGET_SID]
    gpath = Path("./refs/gaia_fields/220166618/sources.csv")
    if gpath.exists():
        with gpath.open() as f:
            for row in csv.DictReader(f):
                sid = int(row["source_id"])
                if sid not in sids:
                    sids.append(sid)
    tpath = OUT_DIR / "01_mast_tic_120arcsec.json"
    if tpath.exists():
        for row in json.loads(tpath.read_text()):
            g = row.get("GAIA")
            if g:
                try:
                    sid = int(str(g).strip())
                    if sid not in sids:
                        sids.append(sid)
                except Exception:
                    pass
    epics = [EPIC_ID]
    epath = OUT_DIR / "01_vizier_epic_120arcsec.json"
    if epath.exists():
        for row in json.loads(epath.read_text()):
            eid = str(row.get("ID") or "").strip()
            if eid and eid not in epics:
                epics.append(eid)
    return sids, epics


def audit_nea_fixes_and_proposals():
    print("[1/5] Fixing NEA TAP exact-ID queries + fetching K2 C8 GO8031/GO8056 & TESS GI proposal metadata...")
    base = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query="
    out = {"nea": {}, "k2_go": {}, "tess_gi": {}}
    queries = [
        ("ps_exact", f"SELECT pl_name, hostname, tic_id, pl_orbper, ra, dec FROM ps WHERE tic_id = 'TIC {TIC_ID}' OR hostname LIKE '%{EPIC_ID}%' OR hostname LIKE '%0105%'"),
        ("k2candidates_exact", f"SELECT * FROM k2candidates WHERE epic_hostname LIKE '%{EPIC_ID}%' OR (ra BETWEEN {RA_J2000-0.085} AND {RA_J2000+0.085} AND dec BETWEEN {DEC_J2000-0.085} AND {DEC_J2000+0.085})"),
        ("k2targets_exact", f"SELECT * FROM k2targets WHERE epic_number = {EPIC_ID}"),
    ]
    for label, q in queries:
        try:
            rows = json.loads(http_get(base + urllib.parse.quote(q) + "&format=json", timeout=40))
            out["nea"][label] = {"count": len(rows), "rows": rows}
            print(f"  NEA {label}: {len(rows)} rows")
            if rows:
                print(f"    -> {json.dumps(rows[0])[:280]}")
        except Exception as e:
            out["nea"][label] = {"error": str(e)}
            print(f"  NEA {label} ERR: {e}")

    # K2 GO8031 & GO8056 metadata
    prop_ids = ["GO8031", "GO8056"]
    for url in [
        "https://heasarc.gsfc.nasa.gov/docs/kepler/k2/approved-programs.html",
        "https://keplerscience.arc.nasa.gov/k2-approved-programs.html",
    ]:
        try:
            txt = http_get(url, timeout=30)
            for pid in prop_ids:
                m = re.search(pid, txt)
                if m:
                    s = max(0, m.start() - 120)
                    e = min(len(txt), m.end() + 800)
                    clean = re.sub(r'\s+', ' ', htmllib.unescape(re.sub(r'<[^>]+>', ' ', txt[s:e]))).strip()
                    out["k2_go"][pid] = {"url": url, "snippet": clean}
            if out["k2_go"]:
                break
        except Exception as e:
            out["k2_go"][f"err_{url}"] = str(e)

    for pid in prop_ids:
        for base_u in [
            f"https://heasarc.gsfc.nasa.gov/docs/kepler/k2/data/k2-programs/{pid}.txt",
            f"https://keplerscience.arc.nasa.gov/data/k2-programs/{pid}.txt",
        ]:
            try:
                txt = http_get(base_u, timeout=20)
                out["k2_go"][f"{pid}_abstract"] = {"url": base_u, "len": len(txt), "text": txt[:1500]}
                print(f"  K2 {pid} abstract OK ({len(txt)} chars): {txt[:160].replace(chr(10), ' ')}")
                break
            except Exception:
                pass

    # TESS GI G03274 & G04214 metadata from heasarc/tess approved programs if reachable
    for gid, cyc in [("G03274", "cycle3"), ("G04214", "cycle4")]:
        for u in [
            f"https://heasarc.gsfc.nasa.gov/docs/tess/approved-programs.html",
            f"https://heasarc.gsfc.nasa.gov/docs/tess/data/approved-programs/{cyc}/{gid}.txt",
        ]:
            try:
                txt = http_get(u, timeout=20)
                if gid in txt or u.endswith(".txt"):
                    if u.endswith(".txt"):
                        out["tess_gi"][gid] = {"url": u, "text": txt[:1200]}
                    else:
                        m = re.search(gid, txt)
                        s = max(0, m.start() - 100)
                        e = min(len(txt), m.end() + 600)
                        out["tess_gi"][gid] = {"url": u, "snippet": re.sub(r'\s+', ' ', htmllib.unescape(re.sub(r'<[^>]+>', ' ', txt[s:e]))).strip()}
                    print(f"  TESS GI {gid}: {str(out['tess_gi'][gid])[:180]}")
                    break
            except Exception:
                pass

    (OUT_DIR / "02_nea_and_proposals.json").write_text(json.dumps(out, indent=2))
    return out


def audit_gaia(all_sids):
    print(f"[2/5] Auditing ESA Gaia DR4 & DR3 static allowlisted tables for target + {len(all_sids)-1} neighbors...")
    ep = "https://gea.esac.esa.int/tap-server/tap/sync"
    sid_csv = ",".join(str(x) for x in all_sids)
    out = {"target_sid": TARGET_SID, "n_sids": len(all_sids), "sids": all_sids, "gaia_source": {}, "tables": {}}

    # Strictly omit radial_velocity / RV columns!
    keep_cols = (
        "source_id, designation, ref_epoch, ra, dec, parallax, parallax_error, "
        "pmra, pmdec, ruwe, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, "
        "phot_variable_flag, non_single_star, in_vari_summary, has_epoch_photometry, "
        "duplicated_source, astrometric_excess_noise, astrometric_excess_noise_sig, "
        "ipd_frac_multi_peak, ipd_gof_harmonic_amplitude"
    )
    for sc in ("gaiadr4", "gaiadr3"):
        try:
            # Query only safe static columns (fallback to subset if a column differs between DR3/DR4)
            try:
                rows = tap_query(ep, f"SELECT {keep_cols} FROM {sc}.gaia_source WHERE source_id IN ({sid_csv})")
            except Exception:
                rows = tap_query(ep, f"""
                    SELECT source_id, designation, ref_epoch, ra, dec, parallax, parallax_error,
                           pmra, pmdec, ruwe, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp,
                           phot_variable_flag, non_single_star, duplicated_source,
                           astrometric_excess_noise, astrometric_excess_noise_sig,
                           ipd_frac_multi_peak, ipd_gof_harmonic_amplitude
                    FROM {sc}.gaia_source WHERE source_id IN ({sid_csv})
                """)
            out["gaia_source"][sc] = rows
            tgt = [r for r in rows if r["source_id"] == TARGET_SID]
            print(f"  [{sc}.gaia_source] {len(rows)} rows; target={json.dumps(tgt[0])[:300] if tgt else 'MISSING'}")
        except Exception as e:
            out["gaia_source"][sc] = {"error": str(e)}
            print(f"  [{sc}.gaia_source] ERR: {e}")

    avail = {r["table_name"] for r in tap_query(ep, "SELECT table_name FROM TAP_SCHEMA.tables WHERE schema_name IN ('gaiadr4','gaiadr3')")}
    for fq in ALLOWLIST_GAIA_TABLES:
        if fq not in avail and fq.split(".")[-1] not in avail:
            out["tables"][fq] = {"status": "not_present"}
            continue
        time.sleep(0.25)
        try:
            rows = tap_query(ep, f"SELECT * FROM {fq} WHERE source_id IN ({sid_csv})", timeout=45, retries=3)
            # Strip any accidental RV or epoch fields if present in summary tables
            clean_rows = []
            for r in rows:
                clean_rows.append({k: v for k, v in r.items() if "rv" not in k.lower() and "radial_vel" not in k.lower()})
            out["tables"][fq] = {"status": "ok", "count": len(clean_rows), "rows": clean_rows}
            if clean_rows:
                t_rows = [r for r in clean_rows if r.get("source_id") == TARGET_SID]
                n_rows = [r for r in clean_rows if r.get("source_id") != TARGET_SID]
                print(f"  *** HIT {fq}: target={len(t_rows)}, neighbors={len(n_rows)} ***")
                for r in t_rows:
                    print(f"      TARGET -> {json.dumps(r)[:360]}")
                for r in n_rows[:3]:
                    print(f"      NEIGHB -> {json.dumps(r)[:260]}")
        except Exception as e:
            out["tables"][fq] = {"status": "err", "error": str(e)}
            print(f"  ERR {fq}: {str(e)[:120]}")

    (OUT_DIR / "02_gaia_dr4_dr3_audit.json").write_text(json.dumps(out, indent=2))
    return out


def audit_vsx_alerce_alerts_and_vars():
    print("[3/5] Auditing AAVSO VSX live API, ALeRCE ZTF metadata, Gaia Alerts CSV, & VizieR variable/EB catalogs...")
    out = {"vsx_live": {}, "alerce_ztf": {}, "gaia_alerts": {}, "vizier_vars": {}}

    # Live VSX API
    try:
        raw = http_get(f"https://www.aavso.org/vsx/index.php?view=api.list&ra={RA_J2000}&dec={DEC_J2000}&radius=0.0833&format=json", timeout=30)
        out["vsx_live"]["cone_300arcsec"] = json.loads(raw)
        print(f"  VSX live 300\" cone: {str(out['vsx_live']['cone_300arcsec'])[:260]}")
    except Exception as e:
        out["vsx_live"]["cone_300arcsec"] = {"error": str(e)}
    for qid in [f"EPIC {EPIC_ID}", f"TIC {TIC_ID}", "2MASS J01054507-0119550", "SIPS J0105-0119", f"Gaia DR3 {TARGET_SID}"]:
        try:
            raw = http_get(f"https://www.aavso.org/vsx/index.php?view=api.object&ident={urllib.parse.quote(qid)}&format=json", timeout=20)
            out["vsx_live"][qid] = json.loads(raw)
        except Exception as e:
            out["vsx_live"][qid] = {"error": str(e)}

    # ALeRCE ZTF object metadata only (60" cone; NO light curves/detections!)
    try:
        u = f"https://api.alerce.online/ztf/v1/objects/?ra={RA_J2000}&dec={DEC_J2000}&radius=60&page_size=25"
        d = json.loads(http_get(u, timeout=30))
        items = d.get("items", [])
        slim = [{k: it.get(k) for k in ("oid", "ndet", "meanra", "meandec", "firstmjd", "lastmjd", "classrf", "probability", "stellar")} for it in items]
        out["alerce_ztf"] = {"total": d.get("total"), "items": slim}
        print(f"  ALeRCE ZTF objects within 60\": {len(slim)}")
        for it in slim[:5]:
            print(f"    {it}")
    except Exception as e:
        out["alerce_ztf"] = {"error": str(e)}

    # Gaia Photometric Science Alerts CSV (metadata only)
    try:
        csv_txt = http_get("http://gsaweb.ast.cam.ac.uk/alerts/alerts.csv", timeout=30)
        hits = []
        n = 0
        for ln in csv_txt.splitlines()[1:]:
            n += 1
            parts = ln.split(",")
            if len(parts) >= 4:
                try:
                    ra, dec = float(parts[2]), float(parts[3])
                    if abs(ra - RA_J2000) < 0.05 and abs(dec - DEC_J2000) < 0.05:
                        hits.append(ln[:250])
                except Exception:
                    pass
        out["gaia_alerts"] = {"rows_scanned": n, "cone_180arcsec_hits": hits}
        print(f"  Gaia Alerts CSV: {n:,} alerts scanned, 180\" hits={len(hits)}")
    except Exception as e:
        out["gaia_alerts"] = {"error": str(e)}

    # VizieR variable/EB/rotation catalogs
    var_cats = [
        ("B/vsx/vsx", "AAVSO VSX", 300),
        ("B/gcvs/gcvs_cat", "GCVS", 300),
        ("B/czev/catalog", "CzeV", 300),
        ("II/366/catalog", "ASAS-SN Variables", 300),
        ("J/ApJS/249/18/table2", "ZTF Periodic Variables (Chen+2020)", 300),
        ("J/AJ/156/241/table4", "ATLAS Variables (Heinze+2018)", 300),
        ("J/ApJS/213/9/table3", "CRTS Periodic Variables (Drake+2014)", 300),
        ("J/MNRAS/469/3688", "CRTS South Variables (Drake+2017)", 300),
        ("J/A+A/705/A247/catalog", "Arevalo+2026 ZTF Variability", 180),
        ("J/A+A/635/A43/table2", "Reinhold & Hekker 2020 K2 Rotation", 180),
        ("J/MNRAS/456/2260/table1", "Armstrong+2016 K2 Variable Catalogue II", 180),
        ("J/MNRAS/463/1844/table2", "Stelzer+2016 K2 M-dwarf Rotation/Flares", 180),
        ("J/A+A/637/A22/table2", "Raetz+2020 K2 M-dwarf Rotation/Flares", 180),
        ("J/ApJS/258/16", "Prsa+2022 TESS EBs", 300),
        ("J/MNRAS/452/3561", "Kirk+2016 Kepler/K2 EBs VI", 300),
        ("J/AJ/156/234", "KELT Variables (Oelkers+2018)", 300),
        ("J/A+A/648/A44", "SuperWASP Periodicity (Thiemann+2021)", 300),
    ]
    for tbl, desc, rad in var_cats:
        try:
            u = f"{VIZ_BASE}/asu-tsv?-source={urllib.parse.quote(tbl)}&-c={RA_J2000}%20{DEC_J2000}&-c.rs={rad}&-out.max=25&-out=_r&-out=**"
            txt = http_get(u, timeout=30)
            lines = [ln for ln in txt.splitlines() if ln and not ln.startswith("#")]
            data_lines = [ln for ln in lines[3:] if ln.strip() and not set(ln.strip()) <= set("- \t")] if len(lines) > 3 else []
            out["vizier_vars"][tbl] = {"desc": desc, "radius": rad, "n_rows": len(data_lines), "header": lines[0] if lines else "", "rows": data_lines[:15]}
            if data_lines:
                print(f"  HIT [{tbl}] ({desc}): {len(data_lines)} rows within {rad}\"")
                for dl in data_lines[:3]:
                    print(f"      -> {dl[:220]}")
        except Exception as e:
            out["vizier_vars"][tbl] = {"desc": desc, "error": str(e)}

    (OUT_DIR / "02_vsx_alerce_vars.json").write_text(json.dumps(out, indent=2))
    return out


def audit_vizier_all_5arcsec():
    print("[4/5] Querying ALL ~25,000+ VizieR tables within 5\" of J2000 AND 5\" of J2017.5...")
    merged = {}
    for label, ra, dec in [("j2000", RA_J2000, DEC_J2000), ("ep2017_5", RA_2017, DEC_2017)]:
        url = f"{VIZ_BASE}/votable?-c={ra}%20{dec}&-c.rs=5&-out.max=3"
        try:
            xml_txt = http_get(url, timeout=180, use_curl=True)
            cats = parse_votable(xml_txt)
            print(f"  VizieR all 5\" ({label}): {len(cats)} tables")
            for c in cats:
                if c["table"] not in merged:
                    merged[c["table"]] = c
        except Exception as e:
            print(f"  VizieR all 5\" ({label}) ERR: {e}")
    all_cats = list(merged.values())
    (OUT_DIR / "02_vizier_all_5arcsec.json").write_text(json.dumps(all_cats, indent=2))
    print(f"  TOTAL UNIQUE VizieR tables within 5\" (J2000 U 2017.5): {len(all_cats)}")
    for c in all_cats:
        print(f"    [{c['table']}] ({c['nrows']} rows) - {c['table_desc'][:95]}")
    return all_cats


def audit_vizier_k2_tess_surveys(all_epics):
    print("[5/5] Targeted VizieR cone + exact-EPIC/TIC ID scans across K2 C8, M-dwarf, single-transit, EB, & TESS catalogs...")
    kw_out = {}
    for label, words in [("k2", "K2"), ("exoplanet_transit", "exoplanet transit"), ("eclipsing", "eclipsing"), ("tess", "TESS")]:
        try:
            url = f"{VIZ_BASE}/votable?-words={urllib.parse.quote(words)}&-c={RA_J2000}%20{DEC_J2000}&-c.rs=120&-out.max=8"
            cats = parse_votable(http_get(url, timeout=120, use_curl=True))
            kw_out[label] = cats
            print(f"  Keyword '{words}' (120\"): {len(cats)} matching tables")
        except Exception as e:
            kw_out[label] = {"error": str(e)}

    cone_cats = [
        ("J/ApJS/224/2", "Huber+2016 K2 EPIC stellar properties (positive control)", 120),
        ("J/AJ/154/207", "Dressing+2017 K2 C1-C8 M-dwarf candidates", 120),
        ("J/AJ/155/21", "Petigura+2018 K2 C5-C8 planet candidates", 120),
        ("J/AJ/155/136", "Mayo+2018 K2 C0-C10 planet candidates", 120),
        ("J/AJ/156/277", "Livingston+2018 K2 C5-C8 validated & candidates", 120),
        ("J/ApJS/244/11", "Kruse+2019 K2 C0-C8 candidates & EBs (EVEREST)", 120),
        ("J/AJ/158/25", "Dressing+2019 K2 M-dwarf characterization", 120),
        ("J/AJ/157/169", "Dattilo+2019 AstroNet-K2 candidates & TCEs", 120),
        ("J/AJ/157/84", "LaCourse+2019 K2 single transit candidates", 120),
        ("J/MNRAS/523/3069", "Incha+2023 K2 VSG single transits", 120),
        ("J/AJ/162/259", "Zink+2021 Scaling K2 IV (C1-C18 uniform catalog)", 120),
        ("J/AJ/163/244", "Christiansen+2022 Scaling K2 V (C2-C18)", 120),
        ("J/AJ/161/231", "Adams+2021 K2 USP candidates", 120),
        ("J/AJ/159/211", "Cloutier & Menou 2020 K2 M-dwarf planets", 120),
        ("J/AJ/158/81", "Hardegree-Ullman+2019 K2 M-dwarf", 120),
        ("J/ApJS/247/28", "Hardegree-Ullman+2020 K2 LAMOST/M-dwarf", 120),
        ("J/AJ/165/267", "Hardegree-Ullman+2023 nearby M-dwarf binarity", 120),
        ("J/A+A/657/A7", "Kervella+2022 Hipparcos-Gaia CPM companions", 120),
        ("J/MNRAS/498/2778", "del Ser+2020 TFAW Survey I", 120),
        ("J/MNRAS/518/669", "del Ser+2022 TFAW Survey II", 120),
        ("J/ApJS/254/39", "Guerrero+2021 TOIs", 180),
        ("J/ApJS/259/33", "Kunimoto+2022 TESS Faint-Star Search", 180),
        ("J/AJ/161/65", "Olmschenk+2021 TESS FFI CNN candidates", 180),
        ("J/ApJ/926/191", "Zinn+2022 K2 GAP DR3", 120),
        ("J/A+A/468/163", "Deacon & Hambly 2007 SIPS II (positive control)", 30),
        ("J/A+A/649/A6", "Gaia EDR3 GCNS (positive control)", 30),
    ]
    cone_res = {}
    for cid, label, rad in cone_cats:
        u = f"{VIZ_BASE}/votable?-source={urllib.parse.quote(cid)}&-c={RA_J2000}%20{DEC_J2000}&-c.rs={rad}&-out.max=20"
        try:
            cats = parse_votable(http_get(u, timeout=45, use_curl=True))
            tot = sum(c["nrows"] for c in cats)
            cone_res[cid] = {"label": label, "rad": rad, "total_rows": tot, "tables": cats}
            if tot > 0:
                print(f"  CONE HIT [{cid}] ({label}): {tot} rows")
                for c in cats:
                    for r in c["rows"][:2]:
                        print(f"      -> [{c['table']}] {json.dumps(r)[:220]}")
        except Exception as e:
            cone_res[cid] = {"label": label, "rad": rad, "error": str(e)}

    # Exact-EPIC ID queries (for target + closest neighbor EPICs)
    id_tables = [
        ("J/AJ/162/259/table1", "Zink+2021 Scaling K2 IV planet candidates", "EPIC"),
        ("J/AJ/162/259/table2", "Zink+2021 Scaling K2 IV searched K2 stellar sample (C1-C18)", "EPIC"),
        ("J/AJ/157/169/table1", "Dattilo+2019 AstroNet-K2 candidates", "EPIC"),
        ("J/AJ/157/169/table3", "Dattilo+2019 AstroNet-K2 28,029 TCEs", "EPIC"),
        ("J/ApJS/244/11/table7", "Kruse+2019 K2 C0-C8 PCs", "EPIC"),
        ("J/ApJS/244/11/table9", "Kruse+2019 K2 C0-C8 EBs", "EPIC"),
        ("J/AJ/155/21/table1", "Petigura+2018 K2 C5-C8 PCs", "EPIC"),
        ("J/AJ/155/136/table1", "Mayo+2018 K2 C0-C10 PCs", "EPIC"),
        ("J/AJ/156/277/table1", "Livingston+2018 K2 C5-C8", "EPIC"),
        ("J/AJ/154/207/table1", "Dressing+2017 K2 C1-C8 M-dwarf", "EPIC"),
        ("J/AJ/157/84/table1", "LaCourse+2019 K2 single transits", "EPIC"),
        ("J/MNRAS/523/3069/table1", "Incha+2023 K2 single transits", "EPIC"),
        ("J/ApJS/247/28/table1", "Hardegree-Ullman+2020 K2 M-dwarf sample", "EPIC"),
        ("J/A+A/635/A43/table2", "Reinhold & Hekker 2020 K2 rotation", "EPIC"),
        ("J/AJ/161/231/table1", "Adams+2021 K2 USP", "EPIC"),
    ]
    check_epics = all_epics[:6]
    id_res = {}
    for tbl, desc, col in id_tables:
        id_res[tbl] = {"desc": desc, "hits": {}}
        for eid in check_epics:
            u = f"{VIZ_BASE}/asu-tsv?-source={urllib.parse.quote(tbl)}&{col}={eid}&-out.max=20"
            try:
                txt = http_get(u, timeout=30, use_curl=True)
                lines = [ln for ln in txt.splitlines() if ln and not ln.startswith("#")]
                dlines = [ln for ln in lines[3:] if ln.strip() and not set(ln.strip()) <= set("- \t")] if len(lines) > 3 else []
                exact_hits = [ln for ln in dlines if eid in ln]
                if exact_hits:
                    id_res[tbl]["header"] = lines[0] if lines else ""
                    id_res[tbl]["hits"][eid] = exact_hits[:10]
                    tag = "TARGET" if eid == EPIC_ID else "NEIGHBOR"
                    print(f"  *** EXACT ID HIT ({tag} {eid}) [{tbl}] ({desc}): {len(exact_hits)} rows!")
                    for h in exact_hits[:4]:
                        print(f"      -> {h[:250]}")
            except Exception as e:
                id_res[tbl][f"err_{eid}"] = str(e)

    (OUT_DIR / "02_vizier_k2_tess_surveys.json").write_text(json.dumps({"keywords_120": kw_out, "cone": cone_res, "exact_id": id_res}, indent=2))


def main():
    all_sids, all_epics = collect_neighbor_ids()
    audit_nea_fixes_and_proposals()
    audit_gaia(all_sids)
    audit_vsx_alerce_alerts_and_vars()
    audit_vizier_all_5arcsec()
    audit_vizier_k2_tess_surveys(all_epics)
    print("\nScript 02 complete.")


if __name__ == "__main__":
    main()
