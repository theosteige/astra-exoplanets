#!/usr/bin/env python3
"""
01_resolve_ids_and_neighbors.py
Resolve all cross-identifications, aliases, and neighboring sources for:
  EPIC 212609826 / TIC 178927572 / Gaia 3623596635563322112
  RA = 199.67312 deg, Dec = -10.36740 deg (J2000)

STRICT POLICY: Metadata and catalog tables ONLY. No flux, light curves,
pixel/image data, epoch photometry, or RV time series are ever requested.
"""

import csv
import io
import json
import os
import sys
import urllib.parse
import urllib.request
from pathlib import Path

RA = 199.67312
DEC = -10.36740
EPIC_ID = 212609826
TIC_ID = 178927572
GAIA_ID = 3623596635563322112

OUT_DIR = Path(__file__).resolve().parent.parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "k2-biblio-audit/1.0 (metadata-only bibliographic check)"}


def http_get(url: str, timeout: int = 45) -> str:
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def http_post(url: str, data: dict, timeout: int = 60, as_json: bool = False) -> str:
    if as_json:
        payload = json.dumps(data).encode("utf-8")
        hdrs = {**HEADERS, "Content-Type": "application/json"}
    else:
        payload = urllib.parse.urlencode(data).encode("utf-8")
        hdrs = {**HEADERS, "Content-Type": "application/x-www-form-urlencoded"}
    req = urllib.request.Request(url, data=payload, headers=hdrs)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def tap_query(endpoint: str, adql: str, fmt: str = "json", timeout: int = 60):
    params = {
        "REQUEST": "doQuery",
        "LANG": "ADQL",
        "FORMAT": fmt,
        "QUERY": adql,
    }
    raw = http_post(endpoint, params, timeout=timeout)
    if fmt == "json":
        return json.loads(raw)
    return raw


def query_simbad():
    print("[1/5] Querying SIMBAD TAP (120 arcsec cone + identifiers + bibcodes)...")
    ep = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
    q_basic = f"""
    SELECT b.oid, b.main_id, b.otype, b.otype_txt, b.ra, b.dec,
           DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {RA}, {DEC})) * 3600.0 AS sep_arcsec,
           b.nbref, b.rvz_radvel, b.sp_type
    FROM basic AS b
    WHERE 1=CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {RA}, {DEC}, 120.0/3600.0))
    ORDER BY sep_arcsec ASC
    """
    basic = tap_query(ep, q_basic, "json")
    rows = basic.get("data", [])
    cols = [c["name"] for c in basic.get("metadata", [])]
    objs = [dict(zip(cols, r)) for r in rows]

    idents = []
    bibs = []
    if objs:
        oids = ",".join(str(o["oid"]) for o in objs)
        q_id = f"SELECT oidref, id FROM ident WHERE oidref IN ({oids})"
        r_id = tap_query(ep, q_id, "json")
        id_cols = [c["name"] for c in r_id.get("metadata", [])]
        idents = [dict(zip(id_cols, r)) for r in r_id.get("data", [])]

        q_bib = f"""
        SELECT h.oidref, r.bibcode, r.year, r.title, r.journal
        FROM has_ref AS h
        JOIN ref AS r ON h.oidbibref = r.oidbib
        WHERE h.oidref IN ({oids})
        ORDER BY r.year DESC
        """
        r_bib = tap_query(ep, q_bib, "json")
        b_cols = [c["name"] for c in r_bib.get("metadata", [])]
        bibs = [dict(zip(b_cols, r)) for r in r_bib.get("data", [])]

    res = {"objects_120arcsec": objs, "identifiers": idents, "bibcodes": bibs}
    (OUT_DIR / "simbad_cone_120arcsec.json").write_text(json.dumps(res, indent=2))
    print(f"  SIMBAD objects within 120\": {len(objs)}, idents: {len(idents)}, bibcodes: {len(bibs)}")
    for o in objs:
        print(f"    {o['main_id']} ({o['otype_txt']}) sep={o['sep_arcsec']:.2f}\" nbref={o['nbref']}")
    return res


def query_gaia():
    print("[2/5] Querying ESA Gaia TAP (catalog tables & variability/NSS metadata ONLY)...")
    ep = "https://gea.esac.esa.int/tap-server/tap/sync"
    # Check available schemas (is gaiadr4 live?)
    q_schemas = """
    SELECT schema_name, count(*) AS n_tables
    FROM TAP_SCHEMA.tables
    WHERE schema_name LIKE '%gaia%'
    GROUP BY schema_name
    ORDER BY schema_name
    """
    schemas = tap_query(ep, q_schemas, "json")
    print("  Gaia TAP schemas:", schemas.get("data", []))

    # DR3 sources within 60 arcsec (strictly astrometry/photometry summary + variability flags)
    q_dr3 = f"""
    SELECT source_id, ra, dec,
           DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {RA}, {DEC})) * 3600.0 AS sep_arcsec,
           phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp,
           parallax, parallax_error, pmra, pmdec, ruwe,
           phot_variable_flag, non_single_star, has_epoch_photometry, has_rv,
           ipd_frac_multi_peak, ipd_gof_harmonic_amplitude,
           radial_velocity, radial_velocity_error, rv_nb_transits
    FROM gaiadr3.gaia_source
    WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, 60.0/3600.0))
    ORDER BY sep_arcsec ASC
    """
    dr3_raw = tap_query(ep, q_dr3, "json")
    dr3_cols = [c["name"] for c in dr3_raw.get("metadata", [])]
    dr3_objs = [dict(zip(dr3_cols, r)) for r in dr3_raw.get("data", [])]
    sids = [str(o["source_id"]) for o in dr3_objs]

    # Check DR3 variability and NSS tables for target AND all 60" neighbors
    vari_tables = [
        "gaiadr3.vari_summary",
        "gaiadr3.vari_classifier_result",
        "gaiadr3.vari_eclipsing_binary",
        "gaiadr3.vari_planetary_transit",
        "gaiadr3.vari_short_timescale",
        "gaiadr3.vari_rotation_modulation",
        "gaiadr3.vari_long_period_variable",
        "gaiadr3.vari_ms_oscillator",
        "gaiadr3.nss_two_body_orbit",
        "gaiadr3.nss_acceleration_astro",
        "gaiadr3.nss_non_linear_spectro",
        "gaiadr3.nss_vim_fl",
    ]
    vari_hits = {}
    if sids:
        sid_list = ",".join(sids)
        for tbl in vari_tables:
            try:
                q = f"SELECT * FROM {tbl} WHERE source_id IN ({sid_list})"
                r = tap_query(ep, q, "json", timeout=45)
                cols = [c["name"] for c in r.get("metadata", [])]
                data = [dict(zip(cols, row)) for row in r.get("data", [])]
                vari_hits[tbl] = data
                if data:
                    print(f"  HIT in {tbl}: {len(data)} rows!")
            except Exception as e:
                vari_hits[tbl] = {"error": str(e)}

    # Check if gaiadr4 schema exists and query its summary / vari / nss tables
    dr4_info = {}
    schema_names = [row[0] for row in schemas.get("data", [])]
    if "gaiadr4" in schema_names:
        print("  gaiadr4 schema DETECTED! Listing relevant tables...")
        q_dr4_tbls = """
        SELECT table_name FROM TAP_SCHEMA.tables
        WHERE schema_name = 'gaiadr4'
        ORDER BY table_name
        """
        dr4_tbls = tap_query(ep, q_dr4_tbls, "json")
        dr4_table_names = [row[0] for row in dr4_tbls.get("data", [])]
        dr4_info["tables"] = dr4_table_names
        # Query gaia_source and any vari_* / nss_* / exoplanet* tables (NEVER epoch_photometry/mcmc/spectra/rv_time_series!)
        safe_dr4 = [
            t for t in dr4_table_names
            if any(k in t.lower() for k in ["gaia_source", "vari_", "nss_", "exoplanet", "transit", "eclips", "binary"])
            and not any(bad in t.lower() for bad in ["epoch", "time_series", "timeseries", "spectrum", "spectra", "mcmc", "sampled"])
        ]
        dr4_info["queried_tables"] = {}
        for t in safe_dr4:
            fq = f"gaiadr4.{t}" if not t.startswith("gaiadr4.") else t
            try:
                if "gaia_source" in t:
                    q = f"""
                    SELECT source_id, ra, dec,
                           DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {RA}, {DEC})) * 3600.0 AS sep_arcsec,
                           phot_g_mean_mag, parallax, pmra, pmdec, ruwe, phot_variable_flag, non_single_star
                    FROM {fq}
                    WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, 60.0/3600.0))
                    ORDER BY sep_arcsec ASC
                    """
                else:
                    q = f"SELECT * FROM {fq} WHERE source_id IN ({sid_list})"
                r = tap_query(ep, q, "json", timeout=45)
                cols = [c["name"] for c in r.get("metadata", [])]
                data = [dict(zip(cols, row)) for row in r.get("data", [])]
                dr4_info["queried_tables"][fq] = data
                if data:
                    print(f"  DR4 HIT in {fq}: {len(data)} rows!")
            except Exception as e:
                dr4_info["queried_tables"][fq] = {"error": str(e)}

    out = {
        "schemas": schemas.get("data", []),
        "dr3_sources_60arcsec": dr3_objs,
        "dr3_vari_nss_hits": vari_hits,
        "dr4": dr4_info,
    }
    (OUT_DIR / "gaia_metadata_60arcsec.json").write_text(json.dumps(out, indent=2))
    print(f"  Gaia DR3 sources within 60\": {len(dr3_objs)}")
    for o in dr3_objs[:6]:
        print(
            f"    {o['source_id']} sep={o['sep_arcsec']:.2f}\" G={o['phot_g_mean_mag']} "
            f"ruwe={o['ruwe']} var={o['phot_variable_flag']} nss={o['non_single_star']}"
        )
    return out


def query_vizier_epic_tic_and_all():
    print("[3/5] Querying VizieR for EPIC (IV/34/epic), TIC (IV/39/tic82), and ALL VizieR catalogs at target...")
    viz_tap = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"

    # 1. All EPIC sources within 120 arcsec
    q_epic = f"""
    SELECT *, DISTANCE(POINT('ICRS', RAJ2000, DEJ2000), POINT('ICRS', {RA}, {DEC})) * 3600.0 AS sep_arcsec
    FROM "IV/34/epic"
    WHERE 1=CONTAINS(POINT('ICRS', RAJ2000, DEJ2000), CIRCLE('ICRS', {RA}, {DEC}, 120.0/3600.0))
    ORDER BY sep_arcsec ASC
    """
    epic_res = tap_query(viz_tap, q_epic, "json")
    epic_cols = [c["name"] for c in epic_res.get("metadata", [])]
    epic_rows = [dict(zip(epic_cols, r)) for r in epic_res.get("data", [])]
    (OUT_DIR / "vizier_epic_120arcsec.json").write_text(json.dumps(epic_rows, indent=2))
    print(f"  EPIC sources within 120\": {len(epic_rows)}")
    for r in epic_rows[:8]:
        print(f"    EPIC {r.get('ID')} sep={r.get('sep_arcsec', 0):.2f}\" Kp={r.get('Kpmag')} 2MASS={r.get('2MASS')} UCAC4={r.get('UCAC4')}")

    # 2. All TIC v8.2 sources within 120 arcsec
    q_tic = f"""
    SELECT TIC, RAJ2000, DEJ2000, Tmag, Vmag, Gaia, "2MASS", UCAC4, ALLWISE, HIP, TYC, KIC,
           DISTANCE(POINT('ICRS', RAJ2000, DEJ2000), POINT('ICRS', {RA}, {DEC})) * 3600.0 AS sep_arcsec
    FROM "IV/39/tic82"
    WHERE 1=CONTAINS(POINT('ICRS', RAJ2000, DEJ2000), CIRCLE('ICRS', {RA}, {DEC}, 120.0/3600.0))
    ORDER BY sep_arcsec ASC
    """
    tic_res = tap_query(viz_tap, q_tic, "json")
    tic_cols = [c["name"] for c in tic_res.get("metadata", [])]
    tic_rows = [dict(zip(tic_cols, r)) for r in tic_res.get("data", [])]
    (OUT_DIR / "vizier_tic82_120arcsec.json").write_text(json.dumps(tic_rows, indent=2))
    print(f"  TIC v8.2 sources within 120\": {len(tic_rows)}")
    for r in tic_rows[:6]:
        print(f"    TIC {r.get('TIC')} sep={r.get('sep_arcsec', 0):.2f}\" Tmag={r.get('Tmag')} Gaia={r.get('Gaia')} UCAC4={r.get('UCAC4')}")

    # 3. Exhaustive VizieR catalog list at target (5 arcsec radius) using viz-bin/vizExec/VizieR-4 or asu-tsv -meta
    # Using VizieR's find-catalogs endpoint (viz-bin/votable?-c=...&-c.rs=5&-out.max=5&-meta)
    print("  Fetching complete list of ALL VizieR catalogs within 5\" of target...")
    url_all_5 = (
        f"https://vizier.cds.unistra.fr/viz-bin/asu-tsv?"
        f"-c={RA}%20{DEC}&-c.rs=5&-out.max=5&-out=_r&-out=**"
    )
    # Better: use vizier -meta.all / VOTable or tapvizier/asu-txt summary of matching tables
    url_cats_5 = (
        f"https://vizier.cds.unistra.fr/viz-bin/votable?"
        f"-c={RA}%20{DEC}&-c.rs=5&-out.max=3"
    )
    xml_5 = http_get(url_cats_5, timeout=120)
    (OUT_DIR / "vizier_all_5arcsec.vot.xml").write_text(xml_5)
    print(f"  Saved vizier_all_5arcsec.vot.xml ({len(xml_5):,} bytes)")

    # Parse catalog names and descriptions from VOTable
    import xml.etree.ElementTree as ET
    root = ET.fromstring(xml_5)
    ns = {"v": "http://www.ivoa.net/xml/VOTable/v1.2"}
    # Try generic tag matching ignoring namespace
    catalogs = []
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
                    nrows = 0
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
                                    nrows += 1
                                    vals = [td.text or "" for td in tr if td.tag.endswith("TD")]
                                    rows_data.append(dict(zip(fields, vals)))
                    if nrows > 0:
                        catalogs.append({
                            "resource": res_name,
                            "resource_desc": res_desc,
                            "table": t_name,
                            "table_desc": t_desc,
                            "nrows": nrows,
                            "sample_rows": rows_data,
                        })
    (OUT_DIR / "vizier_all_5arcsec_summary.json").write_text(json.dumps(catalogs, indent=2))
    print(f"  TOTAL VizieR tables matching within 5\": {len(catalogs)}")
    for c in catalogs:
        print(f"    [{c['table']}] ({c['nrows']} rows) - {c['table_desc'][:90]}")
    return catalogs


def query_vsx():
    print("[4/5] Querying AAVSO VSX (via VizieR B/vsx/vsx AND AAVSO API, 180\" radius)...")
    viz_tap = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"
    q_vsx = f"""
    SELECT *, DISTANCE(POINT('ICRS', RAJ2000, DEJ2000), POINT('ICRS', {RA}, {DEC})) * 3600.0 AS sep_arcsec
    FROM "B/vsx/vsx"
    WHERE 1=CONTAINS(POINT('ICRS', RAJ2000, DEJ2000), CIRCLE('ICRS', {RA}, {DEC}, 300.0/3600.0))
    ORDER BY sep_arcsec ASC
    """
    r = tap_query(viz_tap, q_vsx, "json")
    cols = [c["name"] for c in r.get("metadata", [])]
    rows = [dict(zip(cols, row)) for row in r.get("data", [])]
    (OUT_DIR / "vsx_vizier_300arcsec.json").write_text(json.dumps(rows, indent=2))
    print(f"  VSX (VizieR) variables within 300\": {len(rows)}")
    for row in rows[:10]:
        print(f"    {row.get('Name')} Type={row.get('Type')} P={row.get('Period')} sep={row.get('sep_arcsec'):.1f}\"")

    # Also query live AAVSO VSX web service (metadata only) for 180" cone
    try:
        vsx_url = (
            f"https://www.aavso.org/vsx/index.php?view=api.list&"
            f"ra={RA}&dec={DEC}&radius=0.05&format=json"
        )
        vsx_live = http_get(vsx_url, timeout=45)
        (OUT_DIR / "vsx_live_180arcsec.json").write_text(vsx_live)
        print(f"  VSX live API (180\") saved ({len(vsx_live)} bytes)")
    except Exception as e:
        print(f"  VSX live API note: {e}")


def query_exofop_and_nea():
    print("[5/5] Querying ExoFOP-TESS / ExoFOP-K2 metadata & NASA Exoplanet Archive TAP...")
    # ExoFOP-TESS JSON metadata for TIC 178927572 (strictly metadata page, no file downloads!)
    try:
        url_tess = f"https://exofop.ipac.caltech.edu/tess/target.php?id={TIC_ID}&json"
        txt_tess = http_get(url_tess, timeout=45)
        (OUT_DIR / "exofop_tess_tic178927572.json").write_text(txt_tess)
        d = json.loads(txt_tess)
        print("  ExoFOP-TESS keys:", list(d.keys())[:15])
        for k in ["toies", "ctoies", "tces", "notes", "tag", "tags", "files", "imaging", "spectroscopy", "time_series", "planet_parameters"]:
            if k in d and d[k]:
                print(f"    ExoFOP-TESS {k}: {len(d[k]) if isinstance(d[k], (list, dict)) else d[k]}")
    except Exception as e:
        print(f"  ExoFOP-TESS error: {e}")

    # ExoFOP-K2 JSON/HTML metadata for EPIC 212609826
    try:
        url_k2 = f"https://exofop.ipac.caltech.edu/k2/edit_target.php?id={EPIC_ID}&json"
        txt_k2 = http_get(url_k2, timeout=45)
        (OUT_DIR / "exofop_k2_epic212609826.raw.txt").write_text(txt_k2)
        print(f"  ExoFOP-K2 response saved ({len(txt_k2)} bytes)")
        if txt_k2.strip().startswith("{"):
            dk2 = json.loads(txt_k2)
            print("  ExoFOP-K2 JSON keys:", list(dk2.keys())[:15])
    except Exception as e:
        print(f"  ExoFOP-K2 error: {e}")

    # NASA Exoplanet Archive TAP queries (cone 180" + ID checks across ALL relevant tables)
    nea_tap = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
    nea_tables = [
        ("k2pandc", f"SELECT * FROM k2pandc WHERE epic_hostname LIKE '%{EPIC_ID}%' OR (ra BETWEEN {RA-0.05} AND {RA+0.05} AND dec BETWEEN {DEC-0.05} AND {DEC+0.05})"),
        ("k2targets", f"SELECT * FROM k2targets WHERE epic_number={EPIC_ID} OR (ra BETWEEN {RA-0.04} AND {RA+0.04} AND dec BETWEEN {DEC-0.04} AND {DEC+0.04})"),
        ("ps", f"SELECT pl_name, hostname, tic_id, gaia_id, pl_orbper, ra, dec FROM ps WHERE tic_id LIKE '%{TIC_ID}%' OR gaia_id LIKE '%{GAIA_ID}%' OR (ra BETWEEN {RA-0.05} AND {RA+0.05} AND dec BETWEEN {DEC-0.05} AND {DEC+0.05})"),
        ("toi", f"SELECT * FROM toi WHERE tid={TIC_ID} OR (ra BETWEEN {RA-0.05} AND {RA+0.05} AND dec BETWEEN {DEC-0.05} AND {DEC+0.05})"),
        ("k2names", f"SELECT * FROM k2names WHERE epic_id LIKE '%{EPIC_ID}%'"),
    ]
    nea_results = {}
    for name, adql in nea_tables:
        try:
            url = f"{nea_tap}?query={urllib.parse.quote(adql)}&format=json"
            raw = http_get(url, timeout=45)
            rows = json.loads(raw)
            nea_results[name] = rows
            print(f"  NEA {name}: {len(rows)} rows")
        except Exception as e:
            nea_results[name] = {"error": str(e)}
            print(f"  NEA {name} error: {e}")
    (OUT_DIR / "nea_audit.json").write_text(json.dumps(nea_results, indent=2))


if __name__ == "__main__":
    for fn in [query_simbad, query_gaia, query_vizier_epic_tic_and_all, query_vsx, query_exofop_and_nea]:
        try:
            fn()
        except Exception as exc:
            print(f"  [WARN] {fn.__name__} failed: {exc}", file=sys.stderr)
    print("Done step 1.")
