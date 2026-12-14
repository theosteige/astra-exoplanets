#!/usr/bin/env python3
"""Step 1: Static-only CfA SIMBAD TAP queries for Kepler-992 / KIC 10454632 / KOI-1877.

Strictly allowlisted static metadata and bibliographic references only.
No times, epochs, ephemerides (except periods), RVs, fluxes, spectra, or light curves.
"""
import json
import os
import urllib.parse
import urllib.request
from pathlib import Path

OUT_DIR = Path("./bib992")
SIMBAD_TAP = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"

net_log = []


def tap_query(adql: str, label: str) -> dict:
    params = urllib.parse.urlencode({
        "request": "doQuery",
        "lang": "adql",
        "format": "json",
        "query": adql,
    }).encode("utf-8")
    req = urllib.request.Request(
        SIMBAD_TAP,
        data=params,
        headers={"User-Agent": "bib992-static-research/1.0"},
        method="POST",
    )
    try:
        with urllib.request.urlopen(req, timeout=45) as resp:
            raw = resp.read()
            net_log.append({
                "label": label,
                "url": SIMBAD_TAP,
                "bytes": len(raw),
                "status": resp.status,
                "adql": adql,
            })
            return json.loads(raw.decode("utf-8"))
    except urllib.error.HTTPError as e:
        body = e.read().decode("utf-8", errors="replace")
        raise RuntimeError(f"TAP HTTP {e.code} on {label}: {body[:500]}") from e


def rows_to_dicts(res: dict) -> list:
    cols = [c["name"] for c in res.get("metadata", [])]
    return [dict(zip(cols, row)) for row in res.get("data", [])]


def main():
    results = {}

    # 1. Verify schemas of target SIMBAD tables first
    schema_adql = (
        "SELECT table_name, column_name, datatype, description "
        "FROM TAP_SCHEMA.columns "
        "WHERE table_name IN ('basic', 'ident', 'ids', 'otypes', 'ref', 'has_ref', "
        "'mesFe_h', 'mesRot', 'mesVar', 'mesDiameter', 'h_link') "
        "ORDER BY table_name, column_name"
    )
    schema_res = tap_query(schema_adql, "simbad_schema")
    schema_rows = rows_to_dicts(schema_res)
    results["schema"] = schema_rows

    cols_by_table = {}
    for r in schema_rows:
        cols_by_table.setdefault(r["table_name"], set()).add(r["column_name"])

    # 2. Search all identifiers matching Kepler-992, KOI-1877, KIC 10454632, TIC 164723619, Gaia DR3 2131432706679279104
    basic_allow = [
        c for c in ["main_id", "otype", "ra", "dec", "plx_value", "plx_err", "pmra", "pmdec", "sp_type", "nbref"]
        if c in cols_by_table.get("basic", set())
    ]
    basic_select = ", ".join(f"b.{c}" for c in basic_allow)
    ident_adql = (
        f"SELECT i.oidref, i.id, {basic_select} "
        "FROM ident AS i JOIN basic AS b ON i.oidref = b.oid "
        "WHERE i.id LIKE 'Kepler-992%' "
        "   OR i.id LIKE 'KOI-1877%' "
        "   OR i.id LIKE 'KIC 10454632%' "
        "   OR i.id LIKE 'TIC 164723619%' "
        "   OR i.id LIKE 'Gaia DR3 2131432706679279104%' "
        "   OR i.id LIKE '2MASS J18574326+4738304%' "
        "   OR i.id LIKE 'KOI 1877%'"
    )
    ident_res = tap_query(ident_adql, "simbad_ident_matches")
    ident_rows = rows_to_dicts(ident_res)
    results["ident_matches"] = ident_rows

    oids = sorted({r["oidref"] for r in ident_rows})
    results["matched_oids"] = oids

    if oids:
        oid_list = ",".join(str(int(o)) for o in oids)

        # 3. All identifiers for matched OIDs
        all_ids_adql = f"SELECT oidref, id FROM ident WHERE oidref IN ({oid_list}) ORDER BY oidref, id"
        results["all_idents"] = rows_to_dicts(tap_query(all_ids_adql, "simbad_all_idents"))

        # 4. Hierarchical links (parents/children, e.g. planets/companions)
        hlink_cols = cols_by_table.get("h_link", set())
        if {"parent", "child"}.issubset(hlink_cols):
            extra_h = ", h.membership" if "membership" in hlink_cols else ""
            hlink_adql = (
                f"SELECT h.parent, bp.main_id AS parent_id, bp.otype AS parent_otype, "
                f"h.child, bc.main_id AS child_id, bc.otype AS child_otype{extra_h} "
                f"FROM h_link AS h "
                f"JOIN basic AS bp ON h.parent = bp.oid "
                f"JOIN basic AS bc ON h.child = bc.oid "
                f"WHERE h.parent IN ({oid_list}) OR h.child IN ({oid_list})"
            )
            hlinks = rows_to_dicts(tap_query(hlink_adql, "simbad_h_link"))
        else:
            hlinks = []
        results["h_links"] = hlinks

        # Include any linked child/parent OIDs in bib/otype queries
        all_oids = sorted(set(oids) | {r["parent"] for r in hlinks} | {r["child"] for r in hlinks})
        all_oid_list = ",".join(str(int(o)) for o in all_oids)
        results["all_related_oids"] = all_oids

        # 5. Object types
        otypes_adql = f"SELECT oidref, otype FROM otypes WHERE oidref IN ({all_oid_list}) ORDER BY oidref, otype"
        results["otypes"] = rows_to_dicts(tap_query(otypes_adql, "simbad_otypes"))

        # 6. Static stellar parameter measurements (strictly allowlisted from verified schema)
        feh_cols = cols_by_table.get("mesFe_h", set())
        allow_feh = [c for c in ["oidref", "teff", "log_g", "fe_h", "fe_h_err", "compstar", "catno", "bibcode"] if c in feh_cols]
        if allow_feh:
            feh_adql = f"SELECT {', '.join(allow_feh)} FROM mesFe_h WHERE oidref IN ({all_oid_list})"
            results["mesFe_h"] = rows_to_dicts(tap_query(feh_adql, "simbad_mesFe_h"))

        rot_cols = cols_by_table.get("mesRot", set())
        allow_rot = [c for c in ["oidref", "vsini", "vsini_err", "mespos", "bibcode"] if c in rot_cols]
        if allow_rot:
            rot_adql = f"SELECT {', '.join(allow_rot)} FROM mesRot WHERE oidref IN ({all_oid_list})"
            results["mesRot"] = rows_to_dicts(tap_query(rot_adql, "simbad_mesRot"))

        var_cols = cols_by_table.get("mesVar", set())
        allow_var = [c for c in ["oidref", "vartyp", "period", "period_err", "bibcode"] if c in var_cols]
        if allow_var:
            var_adql = f"SELECT {', '.join(allow_var)} FROM mesVar WHERE oidref IN ({all_oid_list})"
            results["mesVar"] = rows_to_dicts(tap_query(var_adql, "simbad_mesVar"))

        diam_cols = cols_by_table.get("mesDiameter", set())
        allow_diam = [c for c in ["oidref", "diameter", "error", "unit", "filter", "method", "bibcode"] if c in diam_cols]
        if allow_diam:
            diam_adql = f"SELECT {', '.join(allow_diam)} FROM mesDiameter WHERE oidref IN ({all_oid_list})"
            results["mesDiameter"] = rows_to_dicts(tap_query(diam_adql, "simbad_mesDiameter"))

        # 7. Bibliographic references (static bibliographic metadata only)
        ref_cols = cols_by_table.get("ref", set())
        allow_ref = [c for c in ["bibcode", "year", "journal", "volume", "page", "last_page", "title", "doi"] if c in ref_cols]
        ref_select = ", ".join(f"r.{c}" for c in allow_ref)
        refs_adql = (
            f"SELECT hr.oidref, b.main_id, {ref_select} "
            f"FROM has_ref AS hr "
            f"JOIN basic AS b ON hr.oidref = b.oid "
            f"JOIN ref AS r ON hr.oidbibref = r.oidbib "
            f"WHERE hr.oidref IN ({all_oid_list})"
        )
        refs_rows = rows_to_dicts(tap_query(refs_adql, "simbad_references"))
        refs_rows.sort(key=lambda x: (x.get("year") or 0, x.get("bibcode") or ""), reverse=True)
        results["references"] = refs_rows

    # 8. Cone check in SIMBAD within 60 arcsec of target coords (static IDs, otype, coords, plx, pm only)
    if ident_rows:
        ra0 = ident_rows[0]["ra"]
        dec0 = ident_rows[0]["dec"]
        cone_adql = (
            f"SELECT main_id, otype, ra, dec, plx_value, pmra, pmdec, sp_type, "
            f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra0}, {dec0})) * 3600.0 AS sep_arcsec "
            f"FROM basic "
            f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra0}, {dec0}, {60.0/3600.0})) = 1 "
            f"ORDER BY sep_arcsec"
        )
        results["simbad_cone_60arcsec"] = rows_to_dicts(tap_query(cone_adql, "simbad_cone_60arcsec"))

    out_path = OUT_DIR / "simbad_static.json"
    out_path.write_text(json.dumps({"results": results, "network_log": net_log}, indent=2))
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")
    print(f"Total network bytes: {sum(x['bytes'] for x in net_log)}")
    print(f"Matched OIDs: {results.get('matched_oids')}")
    print(f"All related OIDs: {results.get('all_related_oids')}")
    print("H-links:", json.dumps(results.get("h_links", []), indent=2))
    print(f"References count: {len(results.get('references', []))}")
    for r in results.get("references", []):
        print(f"  [{r.get('main_id')}] {r.get('year')} {r.get('bibcode')} | {r.get('title')}")
    print("SIMBAD cone 60\":", json.dumps(results.get("simbad_cone_60arcsec", []), indent=2))


if __name__ == "__main__":
    main()
