#!/usr/bin/env python3
"""
Step 0: Initialize ./bib372, extract strictly the single static row for EPIC 211407372
from ./k2/design/fill/sample.csv (omitting any later-campaign/test column), test CDS vs CfA
VizieR mirror liveness via known C5 positive control (K2-95 = EPIC 211916756), and run
zero-row (-meta / -out.max=0) schema checks across all candidate VizieR tables.

Strict compliance:
- Works exclusively under ./bib372; strictly relative paths
- Single-threaded, no bytecode (python3 -B)
- Blind to ALL later K2 campaigns (especially C18) and ALL TESS data/exposures/predictions/calendars
- ZERO arxiv.org, OpenAlex, ESA TAP, NASA Exoplanet Archive, ExoFOP, MAST
- ZERO light curves, fluxes, images, spectra, cadence measurements, RVs, or event series
"""
import csv
import hashlib
import json
import math
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bib372/data", exist_ok=True)
os.makedirs("bib372/reports", exist_ok=True)

BLOCKED_HOSTS = (
    "arxiv.org",
    "openalex.org",
    "gea.esac.esa.int",
    "exoplanetarchive.ipac.caltech.edu",
    "exofop.ipac.caltech.edu",
    "mast.stsci.edu",
    "archive.stsci.edu",
)

VIZIER_MIRRORS = (
    ("CDS_Strasbourg", "https://vizier.cds.unistra.fr"),
    ("CfA_Harvard", "https://vizier.cfa.harvard.edu"),
)

# Strictly static, non-later-campaign columns to extract from sample.csv
ALLOWED_SAMPLE_COLS = (
    "epic", "tid", "Gaia", "dr3", "tm_name", "source_id",
    "ra16", "dec16", "pmra", "pmdec",
    "G", "mag", "tm", "t", "mass", "r", "lum",
    "dur_h", "blend", "nearest", "ruwe", "ipd", "g3_ruwe", "g3_ipd",
    "plx", "eplx", "Kmag", "Jmag", "train",
)

# Candidate VizieR tables to schema-gate (ZERO TESS tables, ZERO C6-C19-only tables!)
SCHEMA_CATALOGS = [
    # Static cross-IDs & photometry
    ("TIC82", "IV/39/tic82"),
    ("Huber2016_EPIC", "J/ApJS/224/2/table5"),
    ("2MASS_PSC", "II/246/out"),
    ("AllWISE", "II/328/allwise"),
    ("CatWISE2020", "II/365/catwise"),
    ("UCAC4", "I/322A/out"),
    ("APASS_DR9", "II/336/apass9"),
    ("PS1_DR1", "II/349/ps1"),
    ("SDSS_DR12", "V/147/sdss12"),
    ("SDSS_DR16", "V/154/sdss16"),
    ("NLTT_Luyten", "I/98A/nltt"),
    ("LSPM_North", "I/298/lspm_n"),
    ("USNO_B1", "I/284/out"),
    # Gaia DR3 static, NSS, Variability (via VizieR, NO ESA TAP, NO RV cols!)
    ("GaiaDR3_main", "I/355/gaiadr3"),
    ("GaiaDR3_NSS_tbooc", "I/357/tbooc"),
    ("GaiaDR3_NSS_tboeb", "I/357/tboeb"),
    ("GaiaDR3_NSS_acc", "I/357/acc"),
    ("GaiaDR3_NSS_vim", "I/357/vim"),
    ("GaiaDR3_NSS_tbosb1", "I/357/tbosb1"),
    ("GaiaDR3_varisum", "I/358/varisum"),
    ("GaiaDR3_vclassre", "I/358/vclassre"),
    ("GaiaDR3_veb", "I/358/veb"),
    ("GaiaDR3_vpltrans", "I/358/vpltrans"),
    ("GaiaDR3_vrm", "I/358/vrm"),
    ("GaiaDR3_vst", "I/358/vst"),
    # K2 C5 planet / EB / rotation / flare surveys (old & modern)
    ("Pope2016_C5_C6", "J/MNRAS/461/3399"),
    ("Barros2016_C1_C6", "J/A+A/594/A100"),
    ("Petigura2018_C5_C8", "J/AJ/155/21"),
    ("Mayo2018_C0_C10", "J/AJ/155/136"),
    ("Livingston2018_C5_C8", "J/AJ/156/277"),
    ("Kruse2019_C0_C8", "J/ApJS/244/11"),
    ("Zink2020_C5", "J/AJ/159/154"),
    ("Zink2021_t1", "J/AJ/162/259/table1"),
    ("Dattilo2019", "J/AJ/157/169"),
    ("Dressing2017_AJ154", "J/AJ/154/207"),
    ("Dressing2017_ApJ836", "J/ApJ/836/167"),
    ("Dressing2019", "J/AJ/158/87"),
    ("HU2020_t1", "J/ApJS/247/28/table1"),
    ("HU2020_t3", "J/ApJS/247/28/table3"),
    ("HU2025_t5", "J/AJ/170/183/table5"),
    ("HU2025_t6", "J/AJ/170/183/table6"),
    ("HU2025_t7", "J/AJ/170/183/table7"),
    ("Adams2016_USP", "J/AJ/152/47"),
    ("Hirano2018_Mdwarf", "J/AJ/155/127"),
    ("Heller2019_TLS", "J/A+A/625/A31"),
    ("Mann2017_Praesepe", "J/AJ/153/64"),
    ("Rizzuto2017_ZEITV", "J/AJ/154/224"),
    ("Libralato2016_M44", "J/MNRAS/463/1780"),
    ("Rebull2017_Praesepe", "J/ApJ/839/92"),
    ("Douglas2017_Praesepe", "J/ApJ/842/83"),
    ("Douglas2019_Praesepe", "J/ApJ/879/100"),
    ("Rampalli2021_t3", "J/ApJ/921/167/table3"),
    ("Stauffer2018_youngbin", "J/AJ/156/275"),
    ("ReinholdHekker2020", "J/A+A/635/A43/table2"),
    ("Ilin2021_stars", "J/A+A/645/A42/stars"),
    ("Ilin2021_flares", "J/A+A/645/A42/flares"),
    ("Pope2016_EB", "J/MNRAS/461/3399/table1"),
    ("Osborn2016_monotransit", "J/MNRAS/457/2273"),
    ("ForemanMackey2015", "J/ApJ/806/215"),
    # Kinematics, clusters, multiplicity, wide binaries
    ("ElBadry2021_widebin", "J/MNRAS/506/2269"),
    ("Kervella2022_CPM", "J/A+A/657/A7/tablea3"),
    ("GCNS_2021", "J/A+A/649/A6/table1c"),
    ("Bioverse_HU2023", "J/AJ/165/267/table1"),
    ("CantatGaudin2018_OC", "J/A+A/618/A93"),
    ("CantatGaudin2020_OC", "J/A+A/640/A1"),
    ("HuntReffert2023_OC", "J/A+A/673/A114"),
    ("GodoyRivera2021_OC", "J/ApJS/257/46"),
    ("Long2023_OC", "J/ApJS/268/30/table5"),
    ("KounkelCovey2019", "J/AJ/158/77"),
    ("BANYAN_Gagne2018", "J/ApJ/856/23"),
    ("WDS_visualbin", "B/wds/wds"),
    # Ground-based variability / EB / rotation (NO TESS, NO time series!)
    ("VSX_vizier", "B/vsx/vsx"),
    ("GCVS_vizier", "B/gcvs/gcvs_cat"),
    ("ASASSN_var", "II/366/catv2021"),
    ("ZTF_Chen2020", "J/ApJS/249/18/table2"),
    ("ZTF_Arevalo2026", "J/A+A/705/A247/catalog"),
    ("ATLAS_Heinze2018", "J/AJ/156/241/table4"),
    ("CRTS_Drake2014", "J/ApJS/213/9/table3"),
    ("LINEAR_Palaversa2013", "J/AJ/146/101"),
    ("NSVS_Hoffman2009", "J/AJ/138/466"),
    ("SuperWASP_Norton2011", "J/A+A/528/A90"),
    ("SuperWASP_Thiemann2021", "J/MNRAS/503/5929"),
    ("KELT_Oelkers2018", "J/AJ/155/39"),
    ("MEarth_Newton2016", "J/ApJ/821/93"),
    ("MEarth_Newton2018", "J/AJ/156/217"),
    ("HATNet_Hartman2011", "J/AJ/141/166"),
    # Activity (UV / X-ray / chromospheric, static catalog only, NO spectra/RV!)
    ("GALEX_GR67_AIS", "II/335/galex_ais"),
    ("ROSAT_2RXS", "J/A+A/588/A103/cat2rxs"),
    ("eROSITA_eRASS1_main", "J/A+A/682/A34/erass1-m"),
    ("XMM_4XMM_DR13", "IX/69/xmm4d13s"),
    ("SDSS_West2011_Mdwarf", "J/AJ/141/97"),
    ("LAMOST_Mdwarf_Li2021", "J/ApJS/253/45"),
    ("Raetz2020_K2_Mdwarf_flares", "J/A+A/637/A22"),
    ("Stelzer2016_K2_Mdwarf_rot", "J/MNRAS/463/1844"),
    # High-res imaging / AO / speckle target metadata (NO images!)
    ("Ziegler2018_RoboAO_K2", "J/AJ/156/83"),
    ("Matson2018_K2_speckle", "J/AJ/156/259"),
    ("Howell2021_K2_speckle", "J/AJ/161/164"),
    ("Schlieder2021_K2_AO", "J/AJ/161/165"),
    ("Ciardi2018_K2_AO", "J/AJ/155/10"),
    ("Christiansen2022_K2_V", "J/AJ/163/244"),
    ("Adams2021_USP", "J/PSJ/2/152"),
]


def http_get(url, timeout=18):
    low = url.lower()
    if any(b in low for b in BLOCKED_HOSTS):
        return {"ok": False, "status": 0, "error": f"BLOCKED: {url}"}
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "bib372-audit/1.0 (static-metadata-only; C5-only; no-TESS)"},
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            body = r.read(1_500_000).decode("utf-8", errors="replace")
            return {"ok": True, "status": r.status, "text": body}
    except urllib.error.HTTPError as e:
        return {"ok": False, "status": e.code, "error": f"HTTP {e.code}: {e.reason}"}
    except Exception as e:
        return {"ok": False, "status": 0, "error": str(e)}


def load_single_target_row():
    path = "k2/design/fill/sample.csv"
    h = hashlib.sha256()
    row_clean = None
    with open(path, "rb") as fb:
        for chunk in iter(lambda: fb.read(65536), b""):
            h.update(chunk)
    with open(path, "r", encoding="utf-8") as f:
        rdr = csv.DictReader(f)
        for r in rdr:
            if str(r.get("epic", "")).strip() == "211407372":
                row_clean = {k: r.get(k, "") for k in ALLOWED_SAMPLE_COLS if k in r}
                break
    if not row_clean:
        raise RuntimeError("EPIC 211407372 not found in k2/design/fill/sample.csv")

    ra16 = float(row_clean["ra16"])
    dec16 = float(row_clean["dec16"])
    pmra = float(row_clean["pmra"])
    pmdec = float(row_clean["pmdec"])
    # Propagate from 2016.0 to 2000.0 (dt = -16 yr)
    cosd = math.cos(math.radians(dec16))
    ra2000 = ra16 + (-16.0 * pmra / 3600000.0) / cosd
    dec2000 = dec16 + (-16.0 * pmdec / 3600000.0)
    plx = float(row_clean["plx"])
    dist_pc = 1000.0 / plx
    pm_tot = math.hypot(pmra, pmdec)
    vtan_kms = 4.74047 * (pm_tot / 1000.0) * dist_pc

    return {
        "sample_csv_relpath": "./k2/design/fill/sample.csv",
        "sample_csv_sha256": h.hexdigest(),
        "static_row": row_clean,
        "derived_static": {
            "ra_j2016_deg": ra16,
            "dec_j2016_deg": dec16,
            "ra_j2000_deg": round(ra2000, 7),
            "dec_j2000_deg": round(dec2000, 7),
            "dist_pc_from_plx": round(dist_pc, 3),
            "pm_tot_mas_yr": round(pm_tot, 3),
            "v_tan_kms": round(vtan_kms, 2),
            "prompt_aliases": [
                "EPIC 211407372",
                "TIC 366399453",
                "Gaia DR3 649234098348072448",
                "Gaia DR2 649234098348072448",
                "2MASS J08243911+1145137",
                "UCAC4 509-045751",
                "APASS 41713399",
            ],
            "c5_event_context": {
                "campaign": 5,
                "bkjd_approx": 2365.2214,
                "bjd_approx": 2457198.2214,
                "utc_approx": "2015-06-24T17:19Z",
                "lc_approx": 110421,
                "channel": 53,
                "duration_hr": 2.5,
                "depth_ppm": 1700,
                "ph_dph00019on_comparison_epic": "211732823",
            },
        },
    }


def probe_vizier_mirrors():
    """Verify CDS Strasbourg & CfA Harvard VizieR mirrors live using known C5 positive control K2-95 (EPIC 211916756)."""
    results = {}
    q = urllib.parse.urlencode({
        "-source": "J/AJ/159/154",
        "-c": "129.362735 +18.976673",
        "-c.rs": "15",
        "-out": "_r,EPIC,Per,Rad",
        "-out.max": "5",
    })
    for name, host in VIZIER_MIRRORS:
        t0 = time.time()
        r = http_get(f"{host}/viz-bin/asu-tsv?{q}", timeout=18)
        dt = round(time.time() - t0, 2)
        hit = bool(r.get("ok") and "211916756" in r.get("text", ""))
        results[name] = {
            "host": host,
            "ok": r.get("ok", False),
            "status": r.get("status"),
            "elapsed_s": dt,
            "k2_95_recovered": hit,
            "error": r.get("error") if not r.get("ok") else None,
        }
        print(f"  Mirror {name} ({host}): ok={r.get('ok')} status={r.get('status')} k2_95={hit} dt={dt}s err={r.get('error')}", flush=True)
    # Also probe CDS TAPVizieR live with K2-95 (EPIC 211916756)
    tap_url = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"
    tap_q = urllib.parse.urlencode({
        "REQUEST": "doQuery",
        "LANG": "ADQL",
        "FORMAT": "json",
        "QUERY": 'SELECT TOP 5 EPIC, Per, Rad FROM "J/AJ/159/154/table1" WHERE EPIC = 211916756',
    })
    t0 = time.time()
    rt = http_get(f"{tap_url}?{tap_q}", timeout=18)
    dt = round(time.time() - t0, 2)
    thit = bool(rt.get("ok") and "211916756" in rt.get("text", ""))
    results["CDS_TAPVizieR"] = {
        "host": tap_url,
        "ok": rt.get("ok", False),
        "status": rt.get("status"),
        "elapsed_s": dt,
        "k2_95_recovered": thit,
        "error": rt.get("error") if not rt.get("ok") else None,
    }
    print(f"  Mirror CDS_TAPVizieR ({tap_url}): ok={rt.get('ok')} status={rt.get('status')} k2_95={thit} dt={dt}s err={rt.get('error')}", flush=True)
    return results


def parse_votable_meta(xml_text):
    """Extract table names, descriptions, and field names from zero-row VizieR votable -meta.all response."""
    tables = []
    for tm in re.finditer(r'<TABLE\b([^>]*)>(.*?)</TABLE>', xml_text, re.S):
        tattrs, tbody = tm.group(1), tm.group(2)
        nm = re.search(r'\bname="([^"]+)"', tattrs)
        tname = nm.group(1) if nm else "unknown"
        tdm = re.search(r'<DESCRIPTION>(.*?)</DESCRIPTION>', tbody, re.S)
        tdesc = re.sub(r"\s+", " ", tdm.group(1)).strip()[:140] if tdm else ""
        fields = []
        for fm in re.finditer(r'<FIELD\b([^>]*)>(.*?)</FIELD>', tbody, re.S):
            fattrs, fbody = fm.group(1), fm.group(2)
            fnm = re.search(r'\bname="([^"]+)"', fattrs)
            if not fnm:
                continue
            fname = fnm.group(1)
            dm = re.search(r'<DESCRIPTION>(.*?)</DESCRIPTION>', fbody, re.S)
            fdesc = re.sub(r"\s+", " ", dm.group(1)).strip()[:100] if dm else ""
            fields.append({"name": fname, "desc": fdesc})
        if fields:
            tables.append({
                "table": tname,
                "table_desc": tdesc,
                "n_cols": len(fields),
                "col_names": [f["name"] for f in fields],
            })
    return tables


def schema_gate_catalogs(primary_host, fallback_host):
    schemas = {}
    for label, source in SCHEMA_CATALOGS:
        url_suffix = f"/viz-bin/votable?-source={urllib.parse.quote(source)}&-meta.all"
        used_host = primary_host
        r = http_get(f"{primary_host}{url_suffix}", timeout=18)
        if not r.get("ok") and fallback_host:
            used_host = fallback_host
            r = http_get(f"{fallback_host}{url_suffix}", timeout=18)
        if not r.get("ok"):
            schemas[label] = {"source": source, "exists": False, "ok": False, "error": r.get("error")}
            print(f"  [ERR]  {label:28s} ({source}): {r.get('error')}", flush=True)
            continue
        tabs = parse_votable_meta(r["text"])
        if not tabs:
            schemas[label] = {"source": source, "exists": False, "ok": True, "host": used_host, "n_tables": 0, "tables": []}
            print(f"  [NONE] {label:28s} ({source}): not hosted in VizieR", flush=True)
            continue
        schemas[label] = {
            "source": source,
            "exists": True,
            "ok": True,
            "host": used_host,
            "n_tables": len(tabs),
            "tables": tabs,
        }
        col_preview = ", ".join(tabs[0]["col_names"][:10])
        print(f"  [OK]   {label:28s} ({source}): {len(tabs)} tbl(s) [{col_preview}]", flush=True)
        time.sleep(0.06)
    return schemas


def main():
    print("=== Step 0: Load single EPIC 211407372 row & Schema-Gate VizieR ===", flush=True)
    target = load_single_target_row()
    print(f"Target loaded: EPIC {target['static_row']['epic']} | RA16={target['derived_static']['ra_j2016_deg']:.6f} Dec16={target['derived_static']['dec_j2016_deg']:.6f} | d={target['derived_static']['dist_pc_from_plx']} pc | v_tan={target['derived_static']['v_tan_kms']} km/s", flush=True)

    print("\n--- Live VizieR Mirror Probe (K2-95 C5 positive control) ---", flush=True)
    mirrors = probe_vizier_mirrors()
    primary = None
    fallback = None
    for name, _host in VIZIER_MIRRORS:
        info = mirrors[name]
        if info["ok"] and info["k2_95_recovered"]:
            if primary is None:
                primary = info["host"]
            elif fallback is None:
                fallback = info["host"]
    if primary is None:
        raise RuntimeError("No live VizieR mirror recovered K2-95 positive control!")
    print(f"Selected primary mirror: {primary} (fallback: {fallback})", flush=True)

    print(f"\n--- Zero-row (-meta) Schema Gate across {len(SCHEMA_CATALOGS)} catalogs ---", flush=True)
    schemas = schema_gate_catalogs(primary, fallback)

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "C5-only, blind to all later K2 campaigns (C6-C19, esp. C18) and all TESS data; zero arxiv/OpenAlex/ESA TAP/NEA/ExoFOP/MAST; zero flux/images/spectra/RVs/time-series",
        "target": target,
        "vizier_mirrors": mirrors,
        "selected_primary_mirror": primary,
        "selected_fallback_mirror": fallback,
        "schemas": schemas,
    }
    out_path = "bib372/data/00_target_and_schemas.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path} ({os.path.getsize(out_path)} bytes)", flush=True)


if __name__ == "__main__":
    main()
