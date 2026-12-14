#!/usr/bin/env python3
"""Step 1: CfA SIMBAD TAP schema check + static metadata, identifiers, neighbors, references."""
import json
import os
import urllib.parse
from audit_client import AuditClient, TARGETS

SIMBAD_TAP = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"


def simbad_query(client, adql, label, save_relpath):
    params = urllib.parse.urlencode(
        {"request": "doQuery", "lang": "adql", "format": "json", "query": adql}
    )
    url = f"{SIMBAD_TAP}?{params}"
    payload, rec = client.fetch(url, label=label, save_relpath=save_relpath)
    if payload is None:
        print(f"[WARN] {label} failed: {rec.get('status')} {rec.get('error')}")
        return None
    return json.loads(payload.decode("utf-8"))


def rows_to_dicts(tap_json):
    if not tap_json:
        return []
    cols = [m["name"] for m in tap_json.get("metadata", [])]
    return [dict(zip(cols, row)) for row in tap_json.get("data", [])]


def main():
    client = AuditClient()

    # 1. Schema check on SIMBAD tables before selecting columns
    schema_sql = (
        "SELECT table_name, column_name, datatype, description "
        "FROM TAP_SCHEMA.columns "
        "WHERE table_name IN ('basic','ident','otypes','allfluxes','has_ref','ref','mesVar','mesRot','mesFe_h') "
        "ORDER BY table_name, column_name"
    )
    schema_res = simbad_query(
        client, schema_sql, "simbad_schema_check", "bibfb6/raw/simbad_schema.json"
    )
    schema_rows = rows_to_dicts(schema_res)
    tables = {}
    for r in schema_rows:
        tables.setdefault(r["table_name"], []).append(
            (r["column_name"], r["description"])
        )
    print("SIMBAD schema tables verified:", {k: len(v) for k, v in tables.items()})
    for tbl in ("mesVar", "mesRot"):
        print(f"  {tbl} cols:", [c[0] for c in tables.get(tbl, [])])

    # 2. Resolve targets by identifier AND 30 arcsec cone search
    id_list = []
    for t in TARGETS:
        id_list.extend(
            [
                f"KIC {t['kic']}",
                f"TIC {t['tic']}",
                f"Gaia DR3 {t['gaia_dr3']}",
                t["tm"],
            ]
        )
    id_in = ", ".join("'" + s.replace("'", "''") + "'" for s in id_list)
    cone_clauses = " OR ".join(
        f"CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {t['ra']}, {t['dec']}, {30.0/3600.0:.8f})) = 1"
        for t in TARGETS
    )

    id_match_sql = (
        "SELECT DISTINCT i.id AS matched_id, b.oid, b.main_id, b.ra, b.dec, "
        "b.otype, b.otype_txt, b.sp_type, b.plx_value, b.plx_err, b.pmra, b.pmdec, b.nbref "
        f"FROM ident AS i JOIN basic AS b ON i.oidref = b.oid WHERE i.id IN ({id_in})"
    )
    id_res = simbad_query(
        client, id_match_sql, "simbad_id_match", "bibfb6/raw/simbad_id_match.json"
    )
    id_rows = rows_to_dicts(id_res)

    cone_sql = (
        "SELECT b.oid, b.main_id, b.ra, b.dec, b.otype, b.otype_txt, "
        "b.sp_type, b.plx_value, b.plx_err, b.pmra, b.pmdec, b.nbref "
        f"FROM basic AS b WHERE {cone_clauses}"
    )
    cone_res = simbad_query(
        client, cone_sql, "simbad_cone30", "bibfb6/raw/simbad_cone30.json"
    )
    cone_rows = rows_to_dicts(cone_res)

    all_oids = sorted({r["oid"] for r in id_rows + cone_rows if r.get("oid") is not None})
    print(f"SIMBAD matched OIDs (IDs + 30\" cone): {len(all_oids)} -> {all_oids}")

    idents_rows, otypes_rows, fluxes_rows, refs_rows, var_rows = [], [], [], [], []
    if all_oids:
        oid_in = ", ".join(str(o) for o in all_oids)

        idents_rows = rows_to_dicts(
            simbad_query(
                client,
                f"SELECT oidref, id FROM ident WHERE oidref IN ({oid_in})",
                "simbad_idents",
                "bibfb6/raw/simbad_idents.json",
            )
        )
        otypes_rows = rows_to_dicts(
            simbad_query(
                client,
                f"SELECT oidref, otype FROM otypes WHERE oidref IN ({oid_in})",
                "simbad_otypes",
                "bibfb6/raw/simbad_otypes.json",
            )
        )
        fluxes_rows = rows_to_dicts(
            simbad_query(
                client,
                f"SELECT oidref, B, V, G, J, H, K FROM allfluxes WHERE oidref IN ({oid_in})",
                "simbad_fluxes",
                "bibfb6/raw/simbad_fluxes.json",
            )
        )
        refs_rows = rows_to_dicts(
            simbad_query(
                client,
                "SELECT h.oidref, r.bibcode, r.year, r.journal, r.title, r.doi "
                f"FROM has_ref AS h JOIN ref AS r ON h.oidbibref = r.oidbib "
                f"WHERE h.oidref IN ({oid_in}) ORDER BY h.oidref, r.year",
                "simbad_refs",
                "bibfb6/raw/simbad_refs.json",
            )
        )
        # Strict allowlist for mesVar: ONLY vartyp, period, bibcode (explicitly NO epoch/t0/time columns)
        mesvar_cols = {c[0] for c in tables.get("mesVar", [])}
        wanted_var = [c for c in ("oidref", "vartyp", "period", "bibcode") if c in mesvar_cols]
        if wanted_var:
            var_rows = rows_to_dicts(
                simbad_query(
                    client,
                    f"SELECT {', '.join(wanted_var)} FROM mesVar WHERE oidref IN ({oid_in})",
                    "simbad_mesvar_allowlist",
                    "bibfb6/raw/simbad_mesvar.json",
                )
            )

    summary = {
        "id_matches": id_rows,
        "cone30_matches": cone_rows,
        "idents_by_oid": {},
        "otypes_by_oid": {},
        "fluxes_by_oid": {},
        "refs_by_oid": {},
        "mesvar_by_oid": {},
    }
    for r in idents_rows:
        summary["idents_by_oid"].setdefault(str(r["oidref"]), []).append(r["id"])
    for r in otypes_rows:
        summary["otypes_by_oid"].setdefault(str(r["oidref"]), []).append(r["otype"])
    for r in fluxes_rows:
        summary["fluxes_by_oid"][str(r["oidref"])] = r
    for r in refs_rows:
        summary["refs_by_oid"].setdefault(str(r["oidref"]), []).append(r)
    for r in var_rows:
        summary["mesvar_by_oid"].setdefault(str(r["oidref"]), []).append(r)

    os.makedirs("bibfb6/parsed", exist_ok=True)
    with open("bibfb6/parsed/simbad_summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    # Print concise findings
    print("\n=== SIMBAD CONE30 & ID SUMMARY ===")
    for r in cone_rows:
        oid = str(r["oid"])
        print(
            f"OID={oid} main_id={r['main_id']!r} otype={r['otype']} ({r['otype_txt']}) "
            f"sp={r['sp_type']} plx={r['plx_value']} nbref={r['nbref']}"
        )
        print("  otypes:", summary["otypes_by_oid"].get(oid, []))
        print("  idents:", summary["idents_by_oid"].get(oid, []))
        print("  mesVar:", summary["mesvar_by_oid"].get(oid, []))
        for ref in summary["refs_by_oid"].get(oid, []):
            print(f"  REF [{ref['year']}] {ref['bibcode']} | {ref['title']} | doi={ref['doi']}")


if __name__ == "__main__":
    main()
