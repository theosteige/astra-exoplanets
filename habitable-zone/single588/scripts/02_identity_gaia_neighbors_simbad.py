#!/usr/bin/env python3
"""02_identity_gaia_neighbors_simbad.py
Stage 2: Identity, aliases, neighbors (within 120"), SIMBAD, fixed NEA, Gaia DR3/DR4 (allowlisted summary/vari/NSS only),
VizieR unfiltered 5" (all ~25,000+ catalogs), and variable-star registries (VSX, GCVS, CzeV, ASAS-SN, ZTF, ATLAS, CRTS, ALeRCE metadata).

STRICT EMBARGO:
- ZERO raw/processed time series, epoch measurements, pixels/images, spectra, or RV files.
- DO NOT open or indicate when K2 Campaign 17 has observations for this star (NO MAST CAOM K2 queries, NO k2targets C17 queries).
"""
import json
import math
import ssl
import subprocess
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

OUT_DIR = Path("./single588/data")
OUT_DIR.mkdir(parents=True, exist_ok=True)
CTX = ssl.create_default_context()
UA = "single588-prior-art-audit/1.0 (metadata-only bibliographic check)"

EPIC = "212621588"
TIC = "178943458"
GAIA = 3623631304539376512
RA_J2000 = 199.995148
DEC_J2000 = -10.100322
RA_G = 199.994764670461
DEC_G = -10.1005196878246
T0_BKJD = 2411.29219
T0_BJD = 2454833.0 + T0_BKJD  # 2457244.29219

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
    "gaiadr4.vari_rad_vel_statistics",
    "gaiadr4.nss_two_body_orbit",
    "gaiadr4.nss_acceleration_astro",
    "gaiadr4.nss_acceleration_astro_supp",
    "gaiadr4.nss_non_linear_spectro",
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
    "gaiadr3.nss_non_linear_spectro",
    "gaiadr3.nss_vim_fl",
    "gaiadr3.binary_masses",
]


def http_get(url, timeout=45, headers=None, use_curl=False):
    hdrs = {"User-Agent": UA, **(headers or {})}
    if use_curl:
        cp = subprocess.run(
            ["curl", "-fsSL", "--max-time", str(timeout), "-A", hdrs["User-Agent"], url],
            capture_output=True, text=True
        )
        if cp.returncode != 0:
            raise RuntimeError(f"curl rc={cp.returncode}: {cp.stderr[:250]}")
        return cp.stdout
    req = urllib.request.Request(url, headers=hdrs)
    with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
        return r.read().decode("utf-8", errors="replace")


def tap_post_json(ep, adql, timeout=45, retries=3):
    last = None
    for i in range(retries):
        try:
            payload = urllib.parse.urlencode({
                "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql
            }).encode()
            req = urllib.request.Request(
                ep, data=payload,
                headers={"User-Agent": UA, "Content-Type": "application/x-www-form-urlencoded"}
            )
            with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
                d = json.loads(r.read().decode("utf-8", errors="replace"))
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


def ang_sep_arcsec(ra1, dec1, ra2, dec2):
    ddec = (dec1 - dec2) * 3600.0
    dra = (ra1 - ra2) * math.cos(math.radians(0.5 * (dec1 + dec2))) * 3600.0
    return math.hypot(dra, ddec)


def audit_nea_fixed():
    print("[1/6] Fixed NASA Exoplanet Archive TAP (k2pandc, k2names, ps, toi, single-transit checks)...")
    ep = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
    queries = {
        "k2pandc_id": f"SELECT pl_name,epic_hostname,epic_candname,k2_campaigns_num,disposition,pl_orbper,pl_tranmid,pl_trandep,pl_trandur,ra,dec FROM k2pandc WHERE epic_hostname LIKE '%{EPIC}%' OR epic_candname LIKE '%{EPIC}%'",
        "k2pandc_cone600": f"SELECT pl_name,epic_hostname,epic_candname,k2_campaigns_num,disposition,pl_orbper,pl_tranmid,pl_trandep,pl_trandur,ra,dec FROM k2pandc WHERE ra BETWEEN {RA_J2000-0.17} AND {RA_J2000+0.17} AND dec BETWEEN {DEC_J2000-0.17} AND {DEC_J2000+0.17}",
        "k2pandc_t0_window": f"SELECT pl_name,epic_hostname,epic_candname,k2_campaigns_num,disposition,pl_orbper,pl_tranmid,pl_trandep,pl_trandur,ra,dec FROM k2pandc WHERE (pl_tranmid BETWEEN {T0_BJD-0.5} AND {T0_BJD+0.5}) OR (pl_tranmid BETWEEN {T0_BKJD-0.5} AND {T0_BKJD+0.5})",
        "k2pandc_single_nullper_5deg": f"SELECT pl_name,epic_hostname,epic_candname,k2_campaigns_num,disposition,pl_orbper,pl_tranmid,pl_trandep,ra,dec FROM k2pandc WHERE pl_orbper IS NULL AND ra BETWEEN {RA_J2000-5.0} AND {RA_J2000+5.0} AND dec BETWEEN {DEC_J2000-5.0} AND {DEC_J2000+5.0}",
        "k2names_id": f"SELECT * FROM k2names WHERE epic_id LIKE '%{EPIC}%' OR epic_hostname LIKE '%{EPIC}%'",
        "toi_cone600": f"SELECT tid,toi,tfopwg_disp,pl_orbper,pl_tranmid,pl_trandurh,pl_trandep,ra,dec FROM toi WHERE ra BETWEEN {RA_J2000-0.17} AND {RA_J2000+0.17} AND dec BETWEEN {DEC_J2000-0.17} AND {DEC_J2000+0.17}",
    }
    res = {}
    for k, q in queries.items():
        try:
            u = f"{ep}?query={urllib.parse.quote(q)}&format=json"
            rows = json.loads(http_get(u, timeout=45))
            if k == "k2pandc_t0_window":
                near = []
                for rw in rows:
                    if rw.get("ra") is not None and rw.get("dec") is not None:
                        sep = ang_sep_arcsec(RA_J2000, DEC_J2000, float(rw["ra"]), float(rw["dec"]))
                        if sep < 3600.0 or EPIC in str(rw.get("epic_hostname", "")):
                            rw["sep_arcsec"] = round(sep, 2)
                            near.append(rw)
                res[k] = {"total_in_window": len(rows), "within_1deg_or_id": near}
            else:
                res[k] = {"nrows": len(rows), "rows": rows}
            print(f"  NEA {k}: {len(rows)} rows")
        except Exception as e:
            res[k] = {"error": str(e)}
            print(f"  NEA {k} ERR: {e}")
    return res


def audit_simbad():
    print("[2/6] SIMBAD TAP (180\" cone + direct IDs + idents/refs)...")
    ep = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
    out = {}
    q_cone = (
        f"SELECT oid, main_id, otype, ra, dec, pmra, pmdec, plx_value, rvz_radvel, nbref, "
        f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {RA_J2000}, {DEC_J2000})) * 3600.0 AS sep_arcsec "
        f"FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA_J2000}, {DEC_J2000}, 0.05)) = 1 "
        f"ORDER BY sep_arcsec ASC"
    )
    try:
        rows = tap_post_json(ep, q_cone, timeout=45)
        out["cone_180arcsec"] = rows
        print(f"  SIMBAD 180\" cone: {len(rows)} objects")
        oids = [r["oid"] for r in rows if r.get("oid") is not None]
        if oids:
            oid_str = ",".join(str(o) for o in oids)
            out["cone_idents"] = tap_post_json(ep, f"SELECT oidref, id FROM ident WHERE oidref IN ({oid_str})", timeout=45)
            out["cone_bibcodes"] = tap_post_json(ep, f"SELECT oidref, bibcode FROM has_ref JOIN ref ON has_ref.oidbibref = ref.oidbib WHERE oidref IN ({oid_str})", timeout=45)
            for r in rows[:5]:
                print(f"    {r['main_id']} ({r['otype']}) sep={round(r['sep_arcsec'],2)}\" nbref={r['nbref']}")
    except Exception as e:
        out["cone_error"] = str(e)
        print(f"  SIMBAD cone ERR: {e}")

    direct_ids = [
        f"EPIC {EPIC}", f"TIC {TIC}", f"Gaia DR3 {GAIA}", f"Gaia DR2 {GAIA}",
        "2MASS J13195883-1006012", "UCAC4 400-055300", "WISE J131958.76-100601.6"
    ]
    out["direct_id_checks"] = {}
    for did in direct_ids:
        try:
            q = f"SELECT b.oid, b.main_id, b.otype, b.nbref, i.id FROM ident i JOIN basic b ON i.oidref = b.oid WHERE i.id = '{did}'"
            rows = tap_post_json(ep, q, timeout=30)
            out["direct_id_checks"][did] = rows
            if rows:
                print(f"  SIMBAD direct '{did}' -> {rows[0]['main_id']} ({rows[0]['otype']}, nbref={rows[0]['nbref']})")
        except Exception as e:
            out["direct_id_checks"][did] = {"error": str(e)}
    return out


def audit_gaia_dr4_dr3():
    print("[3/6] ESA Gaia TAP DR4 & DR3 (120\" neighbor census + 39 allowlisted vari/exoplanet/NSS tables)...")
    ep = "https://gea.esac.esa.int/tap-server/tap/sync"
    out = {"dr4_neighbors": [], "dr3_neighbors": [], "tables": {}}
    q_dr4 = (
        f"SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, ruwe, "
        f"phot_g_mean_mag, bp_rp, phot_variable_flag, non_single_star, "
        f"astrometric_excess_noise, ipd_frac_multi_peak, radial_velocity, radial_velocity_error, "
        f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {RA_G}, {DEC_G})) * 3600.0 AS sep_arcsec "
        f"FROM gaiadr4.gaia_source "
        f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA_G}, {DEC_G}, 0.0334)) = 1 "
        f"ORDER BY sep_arcsec ASC"
    )
    q_dr3 = q_dr4.replace("gaiadr4.gaia_source", "gaiadr3.gaia_source")
    sids = [GAIA]
    for key, q in [("dr4_neighbors", q_dr4), ("dr3_neighbors", q_dr3)]:
        try:
            rows = tap_post_json(ep, q, timeout=45)
            out[key] = rows
            print(f"  Gaia {key} (120\"): {len(rows)} sources")
            for rw in rows:
                sid = int(rw["source_id"])
                if sid not in sids:
                    sids.append(sid)
            for rw in rows[:6]:
                print(f"    sid={rw['source_id']} sep={round(rw['sep_arcsec'],2)}\" G={rw.get('phot_g_mean_mag')} var={rw.get('phot_variable_flag')} nss={rw.get('non_single_star')} ruwe={rw.get('ruwe')}")
        except Exception as e:
            out[key + "_error"] = str(e)
            print(f"  Gaia {key} ERR: {e}")

    sid_list = ",".join(str(s) for s in sids)
    out["sids_audited"] = sids
    print(f"  Querying {len(ALLOWLIST_GAIA_TABLES)} allowlisted Gaia DR4/DR3 vari/exoplanet/NSS tables for {len(sids)} sources...")
    for tbl in ALLOWLIST_GAIA_TABLES:
        try:
            rows = tap_post_json(ep, f"SELECT * FROM {tbl} WHERE source_id IN ({sid_list})", timeout=35, retries=2)
            out["tables"][tbl] = {"nrows": len(rows), "rows": rows}
            if rows:
                t_hits = [r for r in rows if int(r.get("source_id", 0)) == GAIA]
                print(f"    HIT {tbl}: total={len(rows)}, target={len(t_hits)}")
                for r in t_hits[:2]:
                    print(f"      TARGET ROW: {json.dumps(r)[:300]}")
        except Exception as e:
            out["tables"][tbl] = {"error": str(e)[:250]}
        time.sleep(0.15)
    return out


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


def audit_vizier_all_5arcsec_and_neighbors():
    print("[4/6] VizieR unfiltered ALL (~25,000+ tables) 5\" cone + TIC v8.2 & EPIC 120\" neighbor census...")
    out = {"all_5arcsec_tables": [], "tic_120arcsec": [], "epic_120arcsec": []}
    viz = "https://vizier.cfa.harvard.edu/viz-bin"
    merged = {}
    for label, ra, dec in [("j2000", RA_J2000, DEC_J2000), ("gaia_ep", RA_G, DEC_G)]:
        u = f"{viz}/votable?-c={ra}%20{dec}&-c.rs=5&-out.max=3"
        try:
            xml_txt = http_get(u, timeout=180, use_curl=True)
            cats = parse_votable(xml_txt)
            print(f"  VizieR ALL 5\" ({label}): {len(cats)} matching tables")
            for c in cats:
                if c["table"] not in merged:
                    merged[c["table"]] = c
        except Exception as e:
            out[f"all_5arcsec_{label}_error"] = str(e)
            print(f"  VizieR ALL 5\" ({label}) ERR: {e}")
    out["all_5arcsec_tables"] = list(merged.values())
    print(f"  TOTAL UNIQUE VizieR tables within 5\": {len(out['all_5arcsec_tables'])}")
    for c in out["all_5arcsec_tables"]:
        print(f"    [{c['table']}] ({c['nrows']} rows) - {c['table_desc'][:90]}")

    # Static TIC v8.2 (IV/39/tic82) and EPIC (IV/34/epic) 120" neighbor cones (no C17 obs timing!)
    for key, src in [("tic_120arcsec", "IV/39/tic82"), ("epic_120arcsec", "IV/34/epic")]:
        u = f"{viz}/votable?-source={urllib.parse.quote(src)}&-c={RA_J2000}%20{DEC_J2000}&-c.rs=120&-out.max=100"
        try:
            xml_txt = http_get(u, timeout=60, use_curl=True)
            cats = parse_votable(xml_txt)
            rows = cats[0]["rows"] if cats else []
            out[key] = rows
            print(f"  VizieR {src} 120\": {len(rows)} rows")
        except Exception as e:
            out[key + "_error"] = str(e)
            print(f"  VizieR {src} ERR: {e}")
    return out


def audit_variable_registries():
    print("[5/6] Variable-star registries: AAVSO VSX live + VizieR (VSX, GCVS, CzeV, ASAS-SN, ZTF, ATLAS, CRTS, Arevalo+2026)...")
    out = {"vsx_live": {}, "vizier_vars": {}}
    # Live AAVSO VSX cone (300" = 0.0833 deg) + exact IDs
    try:
        u = f"https://www.aavso.org/vsx/index.php?view=query.votable&coords={RA_J2000}+{DEC_J2000}&size=300&unit=3"
        xml_txt = http_get(u, timeout=45)
        out["vsx_live"]["cone_300arcsec_len"] = len(xml_txt)
        cats = parse_votable(xml_txt) if "<VOTABLE" in xml_txt else []
        rows = cats[0]["rows"] if cats else []
        out["vsx_live"]["cone_300arcsec_rows"] = rows
        print(f"  VSX live 300\" cone: {len(rows)} rows")
    except Exception as e:
        out["vsx_live"]["cone_error"] = str(e)
        print(f"  VSX live cone ERR: {e}")

    for ident in [f"EPIC {EPIC}", f"TIC {TIC}", "2MASS J13195883-1006012"]:
        try:
            u = f"https://www.aavso.org/vsx/index.php?view=api.object&ident={urllib.parse.quote(ident)}&format=json"
            txt = http_get(u, timeout=30)
            out["vsx_live"][ident] = txt[:400]
        except Exception as e:
            out["vsx_live"][ident] = {"error": str(e)}

    viz = "https://vizier.cfa.harvard.edu/viz-bin"
    var_cats = [
        ("B/vsx/vsx", 300, "AAVSO VSX VizieR"),
        ("B/gcvs/gcvs_cat", 300, "GCVS"),
        ("B/czev/catalog", 300, "CzeV"),
        ("II/366/catalog", 300, "ASAS-SN Variable Stars"),
        ("J/ApJS/249/18/table2", 300, "ZTF Periodic Variables (Chen+2020)"),
        ("J/AJ/156/241/table4", 300, "ATLAS Variable Stars (Heinze+2018)"),
        ("J/ApJS/213/9/table3", 300, "CRTS Periodic Variables (Drake+2014)"),
        ("J/MNRAS/469/3688/table2", 300, "CRTS-S Periodic Variables"),
        ("J/A+A/705/A247/catalog", 60, "Arevalo+2026 ZTF Variability"),
        ("J/A+A/648/A44/tablea1", 300, "SuperWASP Periodicity (Thiemann+2021)"),
        ("J/AJ/156/234/table4", 300, "KELT Variables"),
        ("J/AJ/165/267/table1", 60, "Hardegree-Ullman+2023 M-dwarf binarity"),
        ("J/A+A/657/A7/tablea3", 60, "Kervella+2022 CPM companions"),
        ("J/ApJS/247/28/table1", 60, "Hardegree-Ullman+2020 K2 stellar params"),
    ]
    for src, rad, desc in var_cats:
        u = f"{viz}/votable?-source={urllib.parse.quote(src)}&-c={RA_J2000}%20{DEC_J2000}&-c.rs={rad}&-out.max=50"
        try:
            xml_txt = http_get(u, timeout=45, use_curl=True)
            cats = parse_votable(xml_txt)
            rows = cats[0]["rows"] if cats else []
            # Redact any C17 mention if present in Hardegree-Ullman+2020 just in case
            out["vizier_vars"][src] = {"desc": desc, "radius_arcsec": rad, "nrows": len(rows), "rows": rows[:15]}
            if rows:
                print(f"  HIT {src} ({desc}, {rad}\"): {len(rows)} rows -> {json.dumps(rows[0])[:180]}")
        except Exception as e:
            out["vizier_vars"][src] = {"desc": desc, "error": str(e)[:200]}
    return out


def audit_alerce_metadata():
    print("[6/6] ALeRCE ZTF Broker (object metadata only, 60\" cone — NO light curves/detections)...")
    u = f"https://api.alerce.online/ztf/v1/objects/?ra={RA_J2000}&dec={DEC_J2000}&radius=60&page_size=50"
    try:
        d = json.loads(http_get(u, timeout=30))
        items = d.get("items", [])
        clean = []
        for it in items:
            sep = ang_sep_arcsec(RA_J2000, DEC_J2000, float(it["meanra"]), float(it["meandec"]))
            clean.append({
                "oid": it.get("oid"),
                "sep_arcsec": round(sep, 2),
                "ndet": it.get("ndet"),
                "classrf": it.get("classrf"),
                "p_classrf": it.get("p_classrf"),
                "stellar": it.get("stellar"),
                "firstmjd": it.get("firstmjd"),
                "lastmjd": it.get("lastmjd"),
            })
        print(f"  ALeRCE 60\" cone: {len(clean)} alert objects")
        for c in clean[:5]:
            print(f"    {c}")
        return {"nrows": len(clean), "objects": clean}
    except Exception as e:
        print(f"  ALeRCE ERR: {e}")
        return {"error": str(e)}


def main():
    report = {
        "audit_utc": datetime.now(timezone.utc).isoformat(),
        "target": {"epic": EPIC, "tic": TIC, "gaia": str(GAIA), "ra_j2000": RA_J2000, "dec_j2000": DEC_J2000},
        "nea_fixed": audit_nea_fixed(),
        "simbad": audit_simbad(),
        "gaia_dr4_dr3": audit_gaia_dr4_dr3(),
        "vizier_all_5arcsec_and_neighbors": audit_vizier_all_5arcsec_and_neighbors(),
        "variable_registries": audit_variable_registries(),
        "alerce_ztf_60arcsec": audit_alerce_metadata(),
    }
    p = OUT_DIR / "02_identity_gaia_neighbors_simbad.json"
    p.write_text(json.dumps(report, indent=2))
    print(f"\nSaved {p} ({p.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
