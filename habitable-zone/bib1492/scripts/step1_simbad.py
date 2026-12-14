#!/usr/bin/env python3
"""Step 1: Static CfA SIMBAD TAP audit for Kepler-1492 / KOI-3412 / KIC 5780930.

Strictly static catalog metadata only. Excludes RV/velocity tables, time series,
transit lists, TTVs, images/pixels, TESS, and forbidden hosts.
"""
import json
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

OUT_DIR = Path("./bib1492/raw")
OUT_DIR.mkdir(parents=True, exist_ok=True)

ALLOWED_HOSTS = {"simbad.cfa.harvard.edu", "simbad.cds.unistra.fr"}
SIMBAD_TAP = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
USER_AGENT = "bib1492-static-audit/1.0 (paced single-worker)"


def tap_query(adql: str, label: str, receipts: list) -> dict:
    parsed = urllib.parse.urlparse(SIMBAD_TAP)
    assert parsed.hostname in ALLOWED_HOSTS, f"Disallowed host: {parsed.hostname}"
    params = {
        "request": "doQuery",
        "lang": "adql",
        "format": "json",
        "query": adql,
    }
    data = urllib.parse.urlencode(params).encode("utf-8")
    req = urllib.request.Request(
        SIMBAD_TAP,
        data=data,
        headers={"User-Agent": USER_AGENT, "Accept": "application/json"},
    )
    t0 = time.time()
    ts = datetime.now(timezone.utc).isoformat()
    try:
        with urllib.request.urlopen(req, timeout=45) as resp:
            status = resp.status
            raw = resp.read().decode("utf-8")
    except urllib.error.HTTPError as e:
        err_body = e.read().decode("utf-8", errors="replace")[:500]
        receipts.append({
            "label": label,
            "endpoint": SIMBAD_TAP,
            "adql": adql,
            "timestamp_utc": ts,
            "http_status": e.code,
            "error": err_body,
        })
        time.sleep(0.5)
        return {"error": f"HTTP {e.code}: {err_body}", "columns": [], "rows": []}
    elapsed = round(time.time() - t0, 3)
    obj = json.loads(raw)
    cols = [m["name"] for m in obj.get("metadata", [])]
    rows = [dict(zip(cols, r)) for r in obj.get("data", [])]
    receipts.append({
        "label": label,
        "endpoint": SIMBAD_TAP,
        "adql": adql,
        "timestamp_utc": ts,
        "http_status": status,
        "elapsed_s": elapsed,
        "nrows": len(rows),
    })
    time.sleep(0.7)
    return {"columns": cols, "rows": rows}


def main():
    receipts = []
    out = {}

    # 1. Resolve target identifiers (host and planet entries)
    q_resolve = """
    SELECT i.id AS matched_id, b.oid, b.main_id, b.ra, b.dec, b.otype,
           b.sp_type, b.plx_value, b.plx_err, b.pmra, b.pmdec, b.nbref
    FROM ident i
    JOIN basic b ON i.oidref = b.oid
    WHERE i.id IN (
        'Kepler-1492', 'Kepler-1492 b', 'Kepler-1492b', 'KOI-3412', 'KOI-3412.01',
        'KIC 5780930', '2MASS J19142330+4102111',
        'Gaia DR3 2102111102390564864', 'Gaia DR2 2102111102390564864'
    )
    """
    out["resolve"] = tap_query(q_resolve, "simbad_resolve", receipts)
    oids = sorted({r["oid"] for r in out["resolve"]["rows"]})
    oid_list = ",".join(str(x) for x in oids)
    print("Resolved OIDs:", oids)

    # 2. All identifiers
    out["idents"] = tap_query(
        f"SELECT oidref, id FROM ident WHERE oidref IN ({oid_list}) ORDER BY oidref, id",
        "simbad_idents",
        receipts,
    )

    # 3. All object types
    out["otypes"] = tap_query(
        f"SELECT oidref, otype FROM otypes WHERE oidref IN ({oid_list}) ORDER BY oidref, otype",
        "simbad_otypes",
        receipts,
    )

    # 4. All bibliographic references linked to host and planet OIDs
    out["refs"] = tap_query(
        f"""
        SELECT h.oidref, r.bibcode, r.year, r.journal, r.title, r.doi, r.abstract
        FROM has_ref h
        JOIN ref r ON h.oidbibref = r.oidbib
        WHERE h.oidref IN ({oid_list})
        ORDER BY r.year DESC, r.bibcode
        """,
        "simbad_refs",
        receipts,
    )
    if out["refs"].get("error"):
        # Inspect ref schema and retry
        schema_ref = tap_query(
            "SELECT table_name, column_name FROM TAP_SCHEMA.columns WHERE table_name IN ('ref','has_ref','flux','h_link','otypes')",
            "simbad_schema_check",
            receipts,
        )
        out["schema_check"] = schema_ref
        ref_cols = {r["column_name"] for r in schema_ref["rows"] if r["table_name"] == "ref"}
        has_cols = {r["column_name"] for r in schema_ref["rows"] if r["table_name"] == "has_ref"}
        print("ref cols:", sorted(ref_cols))
        print("has_ref cols:", sorted(has_cols))
        sel = [c for c in ["bibcode", "year", "journal", "title", "doi"] if c in ref_cols]
        join_r = "oidbib" if "oidbib" in ref_cols else "oid"
        join_h = "oidbibref" if "oidbibref" in has_cols else "oidbib"
        out["refs"] = tap_query(
            f"""
            SELECT h.oidref, {', '.join('r.' + c for c in sel)}
            FROM has_ref h
            JOIN ref r ON h.{join_h} = r.{join_r}
            WHERE h.oidref IN ({oid_list})
            ORDER BY r.bibcode
            """,
            "simbad_refs_retry",
            receipts,
        )

    # 5. Fluxes
    out["fluxes"] = tap_query(
        f"SELECT oidref, filter, flux, flux_err, flux_bibcode FROM allfluxes WHERE oidref IN ({oid_list})",
        "simbad_allfluxes_check",
        receipts,
    )
    if out["fluxes"].get("error"):
        out["fluxes"] = tap_query(
            f"SELECT oidref, filter, flux, flux_err, flux_bibcode FROM flux WHERE oidref IN ({oid_list}) ORDER BY oidref, filter",
            "simbad_fluxes",
            receipts,
        )

    # 6. Static measurements (explicitly NO mesVelocities / RV!)
    for tbl in ["mesPlx", "mesSpT", "mesVar", "mesFe_h", "mesRot", "mesDistance", "mesDiameter", "mesPM"]:
        out[tbl] = tap_query(
            f"SELECT * FROM {tbl} WHERE oidref IN ({oid_list})",
            f"simbad_{tbl}",
            receipts,
        )

    # 7. Hierarchy links
    out["h_link"] = tap_query(
        f"""
        SELECT l.parent, p.main_id AS parent_id, l.child, c.main_id AS child_id, l.membership
        FROM h_link l
        JOIN basic p ON l.parent = p.oid
        JOIN basic c ON l.child = c.oid
        WHERE l.parent IN ({oid_list}) OR l.child IN ({oid_list})
        """,
        "simbad_h_link",
        receipts,
    )

    # 8. Cone search within 60 arcsec around host coordinates (positional aliases / neighbors)
    host_row = next((r for r in out["resolve"]["rows"] if r["otype"] != "Pl"), out["resolve"]["rows"][0])
    ra0, dec0 = host_row["ra"], host_row["dec"]
    out["cone_60arcsec"] = tap_query(
        f"""
        SELECT b.oid, b.main_id, b.ra, b.dec, b.otype, b.sp_type,
               b.plx_value, b.pmra, b.pmdec, b.nbref,
               DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {ra0}, {dec0})) * 3600.0 AS sep_arcsec
        FROM basic b
        WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {ra0}, {dec0}, {60.0/3600.0})) = 1
        ORDER BY sep_arcsec ASC
        """,
        "simbad_cone_60arcsec",
        receipts,
    )

    payload = {"receipts": receipts, "data": out}
    out_path = OUT_DIR / "step1_simbad.json"
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"Saved {out_path} ({out_path.stat().st_size} bytes)")
    print(f"Total SIMBAD refs: {len(out['refs']['rows'])}")
    print(f"Total SIMBAD 60\" objects: {len(out['cone_60arcsec']['rows'])}")
    for r in out["refs"]["rows"]:
        print(f"  [{r.get('oidref')}] {r.get('bibcode')} ({r.get('year')}): {r.get('title')}")
    print("--- 60 arcsec SIMBAD cone ---")
    for r in out["cone_60arcsec"]["rows"]:
        print(f"  sep={r['sep_arcsec']:.2f}\" oid={r['oid']} {r['main_id']} ({r['otype']}) nbref={r['nbref']}")


if __name__ == "__main__":
    main()
