#!/usr/bin/env python3
"""
Step 1: Static metadata resolution via CfA SIMBAD TAP and CfA VizieR ASU-TSV.
Strictly static, non-time-resolved metadata only.
No ESA, MAST, ExoFOP, arXiv, OpenAlex calls.
No RVs, spectra, light curves, epochs, timestamps, or observing windows.
"""

import json
import os
import re
import time
import urllib.parse
import requests

TARGETS = [
    {"tic": "165732839", "gaia_input": "1515367408100666624", "twomass": "12474337+3456002", "p_prov": 9.356927},
    {"tic": "352956243", "gaia_input": "2278617250180901376", "twomass": "20443739+7640463", "p_prov": 84.064815},
    {"tic": "231951834", "gaia_input": "5567432897396220288", "twomass": "06173980-4417534", "p_prov": 57.987269},
    {"tic": "192834177", "gaia_input": "4808853265315801984", "twomass": "05322078-3854206", "p_prov": 34.248232},
    {"tic": "401977963", "gaia_input": "5793175966164209536", "twomass": "14342661-7441049", "p_prov": 14.991962},
    {"tic": "10762352",  "gaia_input": "2369793495998807296", "twomass": "00490854-1657480", "p_prov": 7.958304},
    {"tic": "261419646", "gaia_input": "5206288923044580864", "twomass": "06204725-8305363", "p_prov": 43.081046},
    {"tic": "371085823", "gaia_input": "5900300589486446464", "twomass": "15055374-5228386", "p_prov": 25.911728},
]

HEADERS = {"User-Agent": "bibfr8-static-audit/1.0 (personal astronomical scratch metadata audit)"}
SIMBAD_TAP = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"

SESSION = requests.Session()
SESSION.headers.update(HEADERS)


def parse_2mass_coords(tm):
    m = re.match(r"^(\d{2})(\d{2})(\d{2})(\d{2})([+-])(\d{2})(\d{2})(\d{2})(\d)$", tm)
    if not m:
        raise ValueError(f"Bad 2MASS ID: {tm}")
    rh, rm, rs, rcs, sign, dd, dm, ds, dds = m.groups()
    ra_deg = 15.0 * (int(rh) + int(rm) / 60.0 + (int(rs) + int(rcs) / 100.0) / 3600.0)
    dec_abs = int(dd) + int(dm) / 60.0 + (int(ds) + int(dds) / 10.0) / 3600.0
    dec_deg = dec_abs if sign == "+" else -dec_abs
    c_str = f"{rh} {rm} {rs}.{rcs} {sign}{dd} {dm} {ds}.{dds}"
    return ra_deg, dec_deg, c_str


def simbad_tap(adql, sleep_s=0.4):
    time.sleep(sleep_s)
    r = SESSION.post(
        SIMBAD_TAP,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql},
        timeout=30,
    )
    r.raise_for_status()
    raw = r.json()
    cols = [m["name"] for m in raw.get("metadata", [])]
    return [dict(zip(cols, row)) for row in raw.get("data", [])]


def vizier_asu(source, c_str, radius_arcsec, out_cols, max_rows=30, sleep_s=0.4):
    time.sleep(sleep_s)
    params = {
        "-source": source,
        "-c": c_str,
        "-c.rs": str(radius_arcsec),
        "-out": out_cols,
        "-out.max": str(max_rows),
        "-sort": "_r",
    }
    r = SESSION.get(VIZIER_ASU, params=params, timeout=30)
    r.raise_for_status()
    lines = r.text.splitlines()
    # Parse VizieR ASU TSV tables (skip # comments; header line, units line, --- line, then data)
    rows = []
    i = 0
    while i < len(lines):
        line = lines[i]
        if not line or line.startswith("#"):
            i += 1
            continue
        # Header line followed by units line and dashed separator line
        if i + 2 < len(lines) and set(lines[i + 2].replace("\t", "").strip()) <= {"-"}:
            headers = [h.strip() for h in line.split("\t")]
            i += 3
            while i < len(lines) and lines[i].strip() and not lines[i].startswith("#"):
                vals = [v.strip() for v in lines[i].split("\t")]
                row = dict(zip(headers, vals))
                rows.append(row)
                i += 1
        else:
            i += 1
    return rows


def main():
    os.makedirs("data", exist_ok=True)
    out = {"mirror": {"simbad": SIMBAD_TAP, "vizier": VIZIER_ASU}, "targets": [], "errors": []}

    # Check SIMBAD mesVar static column names first
    mesvar_cols = []
    try:
        cols_rows = simbad_tap("SELECT column_name FROM tap_schema.columns WHERE table_name='mesVar'")
        mesvar_cols = [c["column_name"] for c in cols_rows]
    except Exception as e:
        out["errors"].append({"step": "simbad_mesvar_schema", "error": str(e)})
    out["simbad_mesvar_columns"] = mesvar_cols
    # Strictly exclude any epoch/time/date columns from mesVar
    allowed_mesvar = [c for c in ["vartyp", "period", "period_prec", "bibcode", "qual"] if c in mesvar_cols]

    for t in TARGETS:
        ra_2m, dec_2m, c_str = parse_2mass_coords(t["twomass"])
        rec = dict(t)
        rec["ra_2mass_deg"] = round(ra_2m, 6)
        rec["dec_2mass_deg"] = round(dec_2m, 6)

        # 1. TIC v8.2 within 60 arcsec
        tic_cols = "_r,TIC,RAJ2000,DEJ2000,GAIA,2MASS,HIP,TYC,UCAC4,Tmag,Vmag,Gmag,Jmag,Kmag,Teff,logg,Rad,Mass,Plx,pmRA,pmDE,ContRatio,Disp,m_TIC,LumClass,d"
        tic_rows = []
        try:
            tic_rows = vizier_asu("IV/39/tic82", c_str, 60, tic_cols, max_rows=25)
        except Exception as e:
            out["errors"].append({"step": f"tic82_{t['tic']}", "error": str(e)})

        primary_tic = None
        for r in tic_rows:
            if str(r.get("TIC", "")).strip() == t["tic"]:
                primary_tic = r
                break
        rec["tic82_primary"] = primary_tic
        rec["tic82_neighbors_60as"] = tic_rows

        # 2. Gaia DR3 static astrometry / multiplicity / variability flag within 60 arcsec (NO RV columns!)
        gaia_cols = "_r,Source,RAdeg,DEdeg,Plx,e_Plx,pmRA,pmDE,RUWE,epsi,sepsi,IPDfmp,IPDgofha,NSS,VarFlag,Gmag,BP-RP,Teff,logg,[Fe/H],Dup"
        gaia_rows = []
        try:
            gaia_rows = vizier_asu("I/355/gaiadr3", c_str, 60, gaia_cols, max_rows=25)
        except Exception as e:
            out["errors"].append({"step": f"gaiadr3_{t['tic']}", "error": str(e)})

        primary_gaia = None
        for g in gaia_rows:
            if str(g.get("Source", "")).strip() == t["gaia_input"]:
                primary_gaia = g
                break
        if primary_gaia is None and gaia_rows:
            primary_gaia = gaia_rows[0]
        rec["gaiadr3_primary"] = primary_gaia
        rec["gaiadr3_cone_60as"] = gaia_rows
        gaia_resolved = str(primary_gaia.get("Source", "")).strip() if primary_gaia else t["gaia_input"]
        rec["gaia_resolved"] = gaia_resolved
        rec["gaia_input_matches_resolved"] = (gaia_resolved == t["gaia_input"])

        # 3. SIMBAD 60 arcsec cone + direct ident match
        simbad_objs = []
        try:
            adql_sim = f"""
            SELECT oid, main_id, otype, sp_type, ra, dec, plx_value, pmra, pmdec, nbref,
                   DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra_2m:.6f}, {dec_2m:.6f}))*3600.0 AS sep_arcsec
            FROM basic
            WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra_2m:.6f}, {dec_2m:.6f}, 0.01667))
            ORDER BY sep_arcsec ASC
            """
            simbad_objs = simbad_tap(adql_sim)
        except Exception as e:
            out["errors"].append({"step": f"simbad_cone_{t['tic']}", "error": str(e)})

        # Also explicitly check direct ident lookup in case proper motion shifted >60" or SIMBAD coord differs
        direct_oids = set(o["oid"] for o in simbad_objs)
        ident_queries = [f"TIC {t['tic']}", f"Gaia DR3 {gaia_resolved}", f"2MASS J{t['twomass']}"]
        if t["gaia_input"] != gaia_resolved:
            ident_queries.append(f"Gaia DR3 {t['gaia_input']}")
        in_clause = ",".join("'" + s.replace("'", "''") + "'" for s in ident_queries)
        try:
            direct_rows = simbad_tap(f"""
                SELECT DISTINCT b.oid, b.main_id, b.otype, b.sp_type, b.ra, b.dec, b.plx_value, b.pmra, b.pmdec, b.nbref,
                       DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {ra_2m:.6f}, {dec_2m:.6f}))*3600.0 AS sep_arcsec
                FROM ident i
                JOIN basic b ON i.oidref = b.oid
                WHERE i.id IN ({in_clause})
            """)
            for dr in direct_rows:
                if dr["oid"] not in direct_oids:
                    simbad_objs.append(dr)
                    direct_oids.add(dr["oid"])
        except Exception as e:
            out["errors"].append({"step": f"simbad_direct_{t['tic']}", "error": str(e)})

        rec["simbad_cone_60as"] = simbad_objs

        oid_details = {}
        for sobj in simbad_objs:
            oid = sobj["oid"]
            det = {"aliases": [], "otypes": [], "refs": [], "mesVar_static": []}
            try:
                rows_id = simbad_tap(f"SELECT id FROM ident WHERE oidref = {oid}")
                det["aliases"] = [r["id"] for r in rows_id]
            except Exception as e:
                out["errors"].append({"step": f"simbad_ident_{oid}", "error": str(e)})

            try:
                rows_ot = simbad_tap(f"SELECT otype FROM otypes WHERE oidref = {oid}")
                det["otypes"] = [r["otype"] for r in rows_ot]
            except Exception as e:
                out["errors"].append({"step": f"simbad_otypes_{oid}", "error": str(e)})

            try:
                rows_ref = simbad_tap(f"""
                    SELECT r.bibcode, r."year", r.journal, r.doi, r.title
                    FROM has_ref AS h
                    JOIN ref AS r ON h.oidbibref = r.oidbib
                    WHERE h.oidref = {oid}
                """)
                rows_ref.sort(key=lambda x: (x.get("year") or 0), reverse=True)
                det["refs"] = rows_ref
            except Exception as e:
                out["errors"].append({"step": f"simbad_ref_{oid}", "error": str(e)})

            if allowed_mesvar:
                try:
                    col_sql = ", ".join(allowed_mesvar)
                    rows_var = simbad_tap(f"SELECT {col_sql} FROM mesVar WHERE oidref = {oid}")
                    det["mesVar_static"] = rows_var
                except Exception as e:
                    out["errors"].append({"step": f"simbad_mesvar_{oid}", "error": str(e)})

            oid_details[str(oid)] = det
        rec["simbad_details"] = oid_details

        out["targets"].append(rec)
        g_ruwe = primary_gaia.get("RUWE", "") if primary_gaia else ""
        g_nss = primary_gaia.get("NSS", "") if primary_gaia else ""
        g_vf = primary_gaia.get("VarFlag", "") if primary_gaia else ""
        main_sim = simbad_objs[0]["main_id"] if simbad_objs else "NONE"
        main_ot = simbad_objs[0]["otype"] if simbad_objs else "-"
        print(f"TIC {t['tic']}: gaia={gaia_resolved} (match={rec['gaia_input_matches_resolved']}), "
              f"RUWE={g_ruwe}, NSS={g_nss}, VarFlag={g_vf}, "
              f"SIMBAD={main_sim} ({main_ot}, total_60as={len(simbad_objs)}), tic_60as={len(tic_rows)}")

    with open("data/01_cds_resolve.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Done. Errors: {len(out['errors'])}")
    if out["errors"]:
        for e in out["errors"][:10]:
            print("  ERR:", e)


if __name__ == "__main__":
    main()
