#!/usr/bin/env python3
"""03_gaia_dr3_dr4_and_variables.py
1. STRICT ALLOWLIST ESA Gaia TAP audit of Gaia DR4 & DR3 summary, variability, exoplanet,
   and NSS tables for Gaia 660995883467817472 AND all nearby Gaia sources within 60" (plus bright <120").
   ZERO epoch photometry, ZERO CCD transit times, ZERO flux, ZERO spectra, ZERO RV time series.
2. Live AAVSO VSX API (300" cone + exact IDs) & VizieR variable star registries:
   B/vsx/vsx, B/gcvs/gcvs_cat, B/czev, II/366/catalog (ASAS-SN), J/ApJS/249/18 (ZTF),
   J/AJ/156/241 (ATLAS), J/ApJS/213/9 (CRTS), J/MNRAS/469/3688 (CRTS-S), J/A+A/705/A247 (Arevalo+2026 ZTF),
   J/A+A/635/A43 (Reinhold & Hekker K2 rot), J/AJ/155/196 / J/ApJ/839/92 (Praesepe rot/EBs!),
   J/A+A/648/A44 (SuperWASP), J/AJ/156/234 (KELT), etc.
3. ALeRCE ZTF Broker object metadata only (60" cone; NO light curve/detection downloads!).
"""
import csv
import json
import ssl
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

RA_2017 = 130.14671082072243
DEC_2017 = 18.796492301973693
RA_J2000 = 130.14646388708
DEC_J2000 = 18.79694060201
TARGET_SID = 660995883467817472

OUT_DIR = Path("./bib211/data")
OUT_DIR.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "k2-biblio-audit/1.0 (metadata-only bibliographic check)"}
CTX = ssl.create_default_context()

# Load neighbor Gaia source IDs from local read-only ./refs/gaia_fields/211904757/sources.csv
ALL_SIDS = [TARGET_SID]
with open("./refs/gaia_fields/211904757/sources.csv") as f:
    for row in csv.DictReader(f):
        sid = int(row["source_id"])
        if sid not in ALL_SIDS:
            ALL_SIDS.append(sid)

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

def tap_query(ep, adql, timeout=45, retries=4):
    last = None
    for i in range(retries):
        try:
            payload = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql}).encode()
            req = urllib.request.Request(ep, data=payload, headers={**HEADERS, "Content-Type": "application/x-www-form-urlencoded"})
            with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
                d = json.loads(r.read().decode("utf-8", "replace"))
            cols = [c["name"] for c in d.get("metadata", [])]
            return [dict(zip(cols, row)) for row in d.get("data", [])]
        except urllib.error.HTTPError as e:
            body = e.read().decode("utf-8", "replace")[:250] if hasattr(e, "read") else ""
            last = f"HTTP {e.code}: {body}"
            if e.code == 400:
                raise RuntimeError(last)
            time.sleep(2.0 * (i + 1))
        except Exception as e:
            last = str(e)
            time.sleep(2.0 * (i + 1))
    raise RuntimeError(last)

def http_get(url, timeout=30):
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
        return r.read().decode("utf-8", "replace")

def audit_gaia():
    print(f"[1/3] Auditing ESA Gaia DR4 & DR3 allowlisted tables for target + {len(ALL_SIDS)-1} neighbors...")
    ep = "https://gea.esac.esa.int/tap-server/tap/sync"
    sid_csv = ",".join(str(x) for x in ALL_SIDS)
    out = {"target_sid": TARGET_SID, "n_sids": len(ALL_SIDS), "sids": ALL_SIDS, "gaia_source": {}, "tables": {}}

    for sc in ("gaiadr4", "gaiadr3"):
        try:
            rows = tap_query(ep, f"SELECT * FROM {sc}.gaia_source WHERE source_id IN ({sid_csv})")
            keep = [
                "source_id", "designation", "ref_epoch", "ra", "dec", "parallax", "parallax_error",
                "pmra", "pmdec", "ruwe", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "bp_rp",
                "phot_variable_flag", "non_single_star", "in_vari_summary", "has_epoch_photometry",
                "has_rvs", "duplicated_source", "astrometric_excess_noise", "astrometric_excess_noise_sig",
                "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude", "radial_velocity", "radial_velocity_error"
            ]
            slim = [{k: r.get(k) for k in keep if k in r} for r in rows]
            out["gaia_source"][sc] = slim
            tgt = [r for r in slim if r["source_id"] == TARGET_SID]
            print(f"  [{sc}.gaia_source] {len(slim)} rows; target={json.dumps(tgt[0]) if tgt else 'MISSING'}")
        except Exception as e:
            out["gaia_source"][sc] = {"error": str(e)}
            print(f"  [{sc}.gaia_source] ERR: {e}")

    avail = {r["table_name"] for r in tap_query(ep, "SELECT table_name FROM TAP_SCHEMA.tables WHERE schema_name IN ('gaiadr4','gaiadr3')")}
    for fq in ALLOWLIST_GAIA_TABLES:
        if fq not in avail and fq.split(".")[-1] not in avail:
            out["tables"][fq] = {"status": "not_present"}
            continue
        time.sleep(0.3)
        try:
            rows = tap_query(ep, f"SELECT * FROM {fq} WHERE source_id IN ({sid_csv})", timeout=45, retries=4)
            out["tables"][fq] = {"status": "ok", "count": len(rows), "rows": rows}
            if rows:
                t_rows = [r for r in rows if r.get("source_id") == TARGET_SID]
                n_rows = [r for r in rows if r.get("source_id") != TARGET_SID]
                print(f"  *** HIT {fq}: target={len(t_rows)}, neighbors={len(n_rows)} ***")
                for r in t_rows:
                    print(f"      TARGET -> {json.dumps(r)[:350]}")
                for r in n_rows[:3]:
                    print(f"      NEIGHB -> {json.dumps(r)[:250]}")
        except Exception as e:
            out["tables"][fq] = {"status": "err", "error": str(e)}
            print(f"  ERR {fq}: {str(e)[:120]}")

    (OUT_DIR / "03_gaia_dr4_dr3_audit.json").write_text(json.dumps(out, indent=2))
    return out

def audit_vsx_and_variables():
    print("[2/3] Auditing AAVSO VSX live API + VizieR variable/rotation/Praesepe catalogs (300\" cone)...")
    out = {"vsx_live": {}, "vizier_vars": {}}
    # Live VSX API
    try:
        raw = http_get(f"https://www.aavso.org/vsx/index.php?view=api.list&ra={RA_J2000}&dec={DEC_J2000}&radius=0.0833&format=json", timeout=30)
        out["vsx_live"]["cone_300arcsec"] = json.loads(raw)
        print(f"  VSX live 300\" cone: {str(out['vsx_live']['cone_300arcsec'])[:300]}")
    except Exception as e:
        out["vsx_live"]["cone_300arcsec"] = {"error": str(e)}
    for qid in ["EPIC 211904757", "TIC 175264879", "2MASS J08403514+1847490", "Gaia DR3 660995883467817472"]:
        try:
            raw = http_get(f"https://www.aavso.org/vsx/index.php?view=api.object&ident={urllib.parse.quote(qid)}&format=json", timeout=20)
            out["vsx_live"][qid] = json.loads(raw)
        except Exception as e:
            out["vsx_live"][qid] = {"error": str(e)}

    # VizieR TAP variable/rotation/EB/Praesepe catalogs
    viz_tap = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"
    var_cats = [
        ("B/vsx/vsx", "AAVSO VSX", 300),
        ("B/gcvs/gcvs_cat", "GCVS", 300),
        ("B/czev/catalog", "CzeV", 300),
        ("II/366/catalog", "ASAS-SN Variables", 300),
        ("J/ApJS/249/18/table2", "ZTF Periodic Variables (Chen+2020)", 300),
        ("J/AJ/156/241/table4", "ATLAS Variables (Heinze+2018)", 300),
        ("J/ApJS/213/9/table3", "CRTS Periodic Variables (Drake+2014)", 300),
        ("J/A+A/705/A247/catalog", "Arevalo+2026 ZTF Variability", 180),
        ("J/A+A/635/A43/table2", "Reinhold & Hekker 2020 K2 Rotation", 180),
        ("J/ApJ/842/83/table1", "Douglas+2017 K2 C5 Praesepe Rotation", 180),
        ("J/ApJ/879/100/table2", "Douglas+2019 K2 C5/C16/C18 Praesepe Rotation", 180),
        ("J/ApJ/904/140/table1", "Rampalli+2021 K2 Praesepe Rotation (C5/C16/C18)", 180),
        ("J/MNRAS/456/2260/table1", "Armstrong+2016 K2 Variable Catalogue II", 180),
        ("J/A+A/645/A42/stars", "Ilin+2021 K2 Open Cluster Flares (incl. C5/16/18)", 180),
        ("J/MNRAS/463/1844/table2", "Stelzer+2016 K2 M-dwarf Rotation/Flares", 180),
        ("J/A+A/637/A22/table2", "Raetz+2020 K2 M-dwarf Rotation/Flares", 180),
    ]
    for tbl, desc, rad in var_cats:
        try:
            # Query via CfA VizieR VOTable / asu-tsv which handles arbitrary RA/Dec column names automatically!
            u = f"https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source={urllib.parse.quote(tbl)}&-c={RA_J2000}%20{DEC_J2000}&-c.rs={rad}&-out.max=25&-out=_r&-out=**"
            txt = http_get(u, timeout=30)
            lines = [ln for ln in txt.splitlines() if ln and not ln.startswith("#")]
            # First two non-comment lines are header + units + dashes
            data_lines = [ln for ln in lines[3:] if ln.strip() and not set(ln.strip()) <= set("- \t")] if len(lines) > 3 else []
            out["vizier_vars"][tbl] = {"desc": desc, "radius": rad, "n_rows": len(data_lines), "header": lines[0] if lines else "", "rows": data_lines[:15]}
            if data_lines:
                print(f"  HIT [{tbl}] ({desc}): {len(data_lines)} rows within {rad}\"")
                for dl in data_lines[:3]:
                    print(f"      -> {dl[:220]}")
        except Exception as e:
            out["vizier_vars"][tbl] = {"desc": desc, "error": str(e)}

    (OUT_DIR / "03_vsx_and_variables.json").write_text(json.dumps(out, indent=2))
    return out

def audit_alerce():
    print("[3/3] Querying ALeRCE ZTF Broker object metadata only (60\" cone)...")
    try:
        u = f"https://api.alerce.online/ztf/v1/objects/?ra={RA_J2000}&dec={DEC_J2000}&radius=60&page_size=25"
        d = json.loads(http_get(u, timeout=30))
        items = d.get("items", [])
        slim = [{k: it.get(k) for k in ("oid", "ndet", "meanra", "meandec", "firstmjd", "lastmjd", "classrf", "probability", "stellar")} for it in items]
        (OUT_DIR / "03_alerce_ztf_60arcsec.json").write_text(json.dumps({"total": d.get("total"), "items": slim}, indent=2))
        print(f"  ALeRCE ZTF objects within 60\": {len(slim)}")
        for it in slim[:5]:
            print(f"    {it}")
    except Exception as e:
        (OUT_DIR / "03_alerce_ztf_60arcsec.json").write_text(json.dumps({"error": str(e)}, indent=2))
        print(f"  ALeRCE err: {e}")

if __name__ == "__main__":
    audit_gaia()
    audit_vsx_and_variables()
    audit_alerce()
    print("\nStep 3 complete.")
