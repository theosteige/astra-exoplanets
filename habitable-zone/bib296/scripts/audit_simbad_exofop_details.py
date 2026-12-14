#!/usr/bin/env python3
"""
Detailed metadata-only audit of:
1. SIMBAD (via simbad.harvard.edu TAP): full aliases, components, neighbors within 120",
   and complete linked bibliography for Kepler-296 / KOI-1422 / KIC 11497958.
2. ExoFOP-TESS raw metadata endpoints: nearby targets CSV, file list metadata CSV
   (metadata only; NO files downloaded), changelog/community tags/notes, stellar metadata.
3. VizieR (via vizier.cfa.harvard.edu/viz-bin/asu-tsv) safe stellar, astrometry,
   multiplicity, and catalog-presence metadata ONLY — strictly NO Kepler Q1-Q17
   transit-time or TTV numerical measurement tables!
"""

import csv
import io
import json
import os
import re
import urllib.parse
import urllib.request
from datetime import datetime, timezone

OUT_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "raw")
os.makedirs(OUT_DIR, exist_ok=True)
HEADERS = {"User-Agent": "bib296-metadata-audit/1.0"}

RA0 = 286.5400278
DEC0 = 49.4372614


def fetch_text(url, timeout=25):
    req = urllib.request.Request(url, headers=HEADERS)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return resp.read().decode("utf-8", errors="replace")
    except urllib.error.HTTPError as e:
        body = e.read().decode("utf-8", errors="replace")[:300]
        raise RuntimeError(f"HTTP {e.code}: {body}") from e


def simbad_tap(adql):
    url = (
        "https://simbad.harvard.edu/simbad/sim-tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=json&QUERY="
        + urllib.parse.quote(adql)
    )
    return json.loads(fetch_text(url, timeout=30))


def parse_vizier_tsv(tsv_text):
    """Parse VizieR asu-tsv output into list of tables (each with header + rows)."""
    tables = []
    cur_res = None
    cur_header = None
    cur_rows = []
    skip_units = 0
    for raw_ln in tsv_text.splitlines():
        if raw_ln.startswith("#RESOURCE="):
            if cur_header is not None:
                tables.append({"resource": cur_res, "columns": cur_header, "rows": cur_rows})
                cur_header, cur_rows = None, []
            cur_res = raw_ln.split("=", 1)[1].strip()
            continue
        if raw_ln.startswith("#") or not raw_ln.strip():
            continue
        parts = [p.strip() for p in raw_ln.split("\t")]
        if cur_header is None:
            cur_header = parts
            skip_units = 2  # unit line + dashes line
            continue
        if skip_units > 0:
            skip_units -= 1
            continue
        if len(parts) == len(cur_header):
            cur_rows.append(dict(zip(cur_header, parts)))
    if cur_header is not None:
        tables.append({"resource": cur_res, "columns": cur_header, "rows": cur_rows})
    return tables


def vizier_asu(source, extra_params):
    url = (
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source="
        + urllib.parse.quote(source)
        + "&"
        + extra_params
    )
    txt = fetch_text(url, timeout=20)
    return {"url": url, "tables": parse_vizier_tsv(txt)}


def audit_simbad():
    res = {}
    q_nearby = (
        "SELECT basic.oid, basic.main_id, basic.otype_txt, basic.ra, basic.dec, "
        "basic.plx_value, basic.plx_err, basic.sp_type, basic.nbref, "
        f"DISTANCE(POINT('ICRS', basic.ra, basic.dec), POINT('ICRS', {RA0}, {DEC0}))*3600.0 AS sep_arcsec "
        "FROM basic "
        f"WHERE CONTAINS(POINT('ICRS', basic.ra, basic.dec), CIRCLE('ICRS', {RA0}, {DEC0}, 0.0333333)) = 1 "
        "ORDER BY sep_arcsec ASC"
    )
    try:
        res["nearby_120arcsec"] = simbad_tap(q_nearby)
    except Exception as e:
        res["nearby_120arcsec"] = {"error": str(e)}

    q_match = (
        "SELECT DISTINCT basic.oid, basic.main_id, basic.otype_txt, basic.ra, basic.dec, basic.nbref, ident.id "
        "FROM basic JOIN ident ON basic.oid = ident.oidref "
        "WHERE ident.id LIKE 'Kepler-296%' OR ident.id LIKE 'KOI-1422%' OR ident.id LIKE 'KIC 11497958%' "
        "OR ident.id LIKE 'TIC 243271945%' "
        "ORDER BY basic.main_id, ident.id"
    )
    try:
        res["matching_objects"] = simbad_tap(q_match)
    except Exception as e:
        res["matching_objects"] = {"error": str(e)}

    oids = []
    if isinstance(res.get("matching_objects"), dict) and "data" in res["matching_objects"]:
        oids = sorted(set(str(r[0]) for r in res["matching_objects"]["data"]))
    if oids:
        try:
            res["all_aliases"] = simbad_tap(
                f"SELECT oidref, id FROM ident WHERE oidref IN ({','.join(oids)}) ORDER BY oidref, id"
            )
        except Exception as e:
            res["all_aliases"] = {"error": str(e)}

        try:
            res["bibliography"] = simbad_tap(
                "SELECT DISTINCT ref.bibcode, ref.year, ref.journal, ref.title "
                "FROM has_ref JOIN ref ON has_ref.oidbibref = ref.oidbib "
                f"WHERE has_ref.oidref IN ({','.join(oids)}) "
                "ORDER BY ref.year DESC, ref.bibcode ASC"
            )
        except Exception as e:
            res["bibliography"] = {"error": str(e)}
    return res


def audit_exofop_details():
    res = {}
    u_near = "https://exofop.ipac.caltech.edu/tess/download_nearbytarget.php?id=243271945&output=csv"
    try:
        txt = fetch_text(u_near)
        rows = list(csv.DictReader(io.StringIO(txt)))
        res["nearby_targets"] = {"url": u_near, "count": len(rows), "rows": rows[:40]}
    except Exception as e:
        res["nearby_targets"] = {"url": u_near, "error": str(e)}

    u_files = "https://exofop.ipac.caltech.edu/tess/download_filelist.php?id=243271945&output=csv"
    try:
        txt = fetch_text(u_files)
        rows = list(csv.DictReader(io.StringIO(txt)))
        res["filelist_metadata"] = {"url": u_files, "count": len(rows), "rows": rows}
    except Exception as e:
        res["filelist_metadata"] = {"url": u_files, "error": str(e)}

    u_log = "https://exofop.ipac.caltech.edu/tess/view_changelog.php?id=243271945&showbulk=on"
    try:
        html = fetch_text(u_log)
        clean = re.sub(r"<(script|style)[^>]*>.*?</\1>", " ", html, flags=re.S | re.I)
        trs = re.findall(r"<tr[^>]*>(.*?)</tr>", clean, flags=re.S | re.I)
        parsed = []
        for tr in trs:
            tds = [
                re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", td)).strip()
                for td in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", tr, flags=re.S | re.I)
            ]
            if tds:
                parsed.append(tds)
        res["changelog"] = {"url": u_log, "row_count": len(parsed), "rows": parsed[:150]}
    except Exception as e:
        res["changelog"] = {"url": u_log, "error": str(e)}

    return res


def audit_vizier_stellar_and_catalog_list():
    res = {}
    coord = f"{RA0}%20%2B{DEC0}"

    # 1. Safe stellar / multiplicity / astrometry VizieR catalogs (NO Q1-Q17 transit/TTV tables!)
    safe_queries = {
        "gaia_dr3_15arcsec": ("I/355/gaiadr3", f"-c={coord}&-c.rs=15&-out.max=20&-out=_r,Source,RA_ICRS,DE_ICRS,Plx,e_Plx,Gmag,BPmag,RPmag,RUWE,Dup,NSS,Teff,logg,pmRA,pmDE"),
        "wds_30arcsec": ("B/wds/wds", f"-c={coord}&-c.rs=30&-out.max=20"),
        "berger2020_gkspc": ("J/AJ/159/280", "KIC=11497958&-out.max=10"),
        "berger2018_gaia": ("J/ApJ/866/99", "KIC=11497958&-out.max=10"),
        "furlan2017_imaging": ("J/AJ/153/71", "KOI=1422&-out.max=20"),
        "kraus2016_companions": ("J/AJ/152/8", "KOI=1422&-out.max=20"),
        "ziegler2017_roboao": ("J/AJ/153/66", "KOI=1422&-out.max=20"),
        "hirsch2017_dilution": ("J/AJ/153/117", "KOI=1422&-out.max=20"),
        "mann2017_gold_std": ("J/AJ/153/267", f"-c={coord}&-c.rs=10&-out.max=10"),
        "sullivan2022_binaries": ("J/AJ/164/152", f"-c={coord}&-c.rs=10&-out.max=10"),
        "cartier2015_hst": ("J/ApJ/804/97", f"-c={coord}&-c.rs=10&-out.max=10"),
        "dressing2015_mdwarfs": ("J/ApJ/807/45", "KIC=11497958&-out.max=10"),
        "torres2015_hz": ("J/ApJ/800/99", f"-c={coord}&-c.rs=10&-out.max=10"),
        "morton2016_vespa": ("J/ApJ/822/86", "KOI=1422*"),
        # Packed-system / Titius-Bode / candidate / alias catalogs (strictly NO Q13-Q17 TTV series!)
        "bovaird2013_tb": ("J/MNRAS/435/1126", "KOI=1422*"),
        "bovaird2015_tb": ("J/MNRAS/448/3608", "KOI=1422"),
        "huang_bakos2014_tb": ("J/MNRAS/442/674", "KOI=1422"),
        "ofir_dreizler2013_sars": ("J/A+A/555/A58", "KIC=11497958"),
        "huang2013_hat_kepler": ("J/MNRAS/429/2001", "KIC=11497958"),
        "coughlin2014_ephem_match": ("J/AJ/147/119", "KOI1=1422*"),
        "kunimoto2020_new_cands": ("J/AJ/159/124", "KIC=11497958"),
        "valizadegan2022_exominer": ("J/ApJ/926/120", "KIC=11497958"),
        # Pre-Q13 (Q1-Q12) TTV summary catalogs ONLY!
        "mazeh2013_q1_q12": ("J/ApJS/208/16/table1", "KOI=1422*"),
        "xie2013_q1_q12": ("J/ApJS/208/22", "KOI=1422*"),
        "xie2014_q1_q12": ("J/ApJS/210/25", "KOI=1422*"),
        "kane2019_ttv_dynamics": ("J/AJ/157/171", "KOI=1422*"),
        "hadden_lithwick2014": ("J/ApJ/787/80", "KOI=1422*"),
        "hadden_lithwick2017": ("J/AJ/154/5", "KOI=1422*"),
    }
    for label, (src, params) in safe_queries.items():
        try:
            res[label] = vizier_asu(src, params)
        except Exception as e:
            res[label] = {"source": src, "error": str(e)[:250]}

    # 2. ESA Gaia DR3/DR4 check (safe astrometry/stellar metadata only)
    for schema_label, sql in [
        (
            "esa_gaia_dr3_nearby_10arcsec",
            "SELECT source_id, ra, dec, parallax, parallax_error, phot_g_mean_mag, bp_rp, ruwe, "
            "ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, non_single_star, teff_gspphot, logg_gspphot, mh_gspphot "
            f"FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA0}, {DEC0}, 0.002778))"
        ),
    ]:
        u = (
            "https://gea.esac.esa.int/tap-server/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=json&QUERY="
            + urllib.parse.quote(sql)
        )
        try:
            res[schema_label] = json.loads(fetch_text(u, timeout=20))
        except Exception as e:
            res[schema_label] = {"error": str(e)[:250]}

    return res


def main():
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "simbad": audit_simbad(),
        "exofop_details": audit_exofop_details(),
        "vizier_and_gaia": audit_vizier_stellar_and_catalog_list(),
    }
    p = os.path.join(OUT_DIR, "simbad_exofop_vizier_details.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    print(f"Wrote {p} ({os.path.getsize(p)} bytes)")


if __name__ == "__main__":
    main()
