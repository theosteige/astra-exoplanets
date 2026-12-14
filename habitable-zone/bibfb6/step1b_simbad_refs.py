#!/usr/bin/env python3
"""Step 1b: Fetch CfA SIMBAD references (bibcode, year, journal, title, doi, abstract) for matched OIDs."""
import json
import urllib.parse
from audit_client import AuditClient

SIMBAD_TAP = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"


def main():
    client = AuditClient()
    with open("bibfb6/parsed/simbad_summary.json") as f:
        sim = json.load(f)

    oids = sorted({r["oid"] for r in sim["id_matches"] + sim["cone30_matches"] if r.get("oid") is not None})
    oid_in = ", ".join(str(o) for o in oids)

    adql = (
        'SELECT h.oidref, r.bibcode, r."year", r.journal, r.title, r.doi, r.abstract '
        f"FROM has_ref AS h JOIN ref AS r ON h.oidbibref = r.oidbib "
        f'WHERE h.oidref IN ({oid_in}) ORDER BY h.oidref, r."year"'
    )
    params = urllib.parse.urlencode(
        {"request": "doQuery", "lang": "adql", "format": "json", "query": adql}
    )
    payload, rec = client.fetch(
        f"{SIMBAD_TAP}?{params}",
        label="simbad_refs_with_abstracts",
        save_relpath="bibfb6/raw/simbad_refs.json",
    )
    if payload is None:
        print("FAILED:", rec)
        return
    data = json.loads(payload.decode("utf-8"))
    cols = [m["name"] for m in data["metadata"]]
    rows = [dict(zip(cols, r)) for r in data["data"]]

    by_oid = {}
    for r in rows:
        by_oid.setdefault(str(r["oidref"]), []).append(r)
    sim["refs_by_oid"] = by_oid
    with open("bibfb6/parsed/simbad_summary.json", "w") as f:
        json.dump(sim, f, indent=2)

    oid_to_name = {str(r["oid"]): r["main_id"] for r in sim["cone30_matches"] + sim["id_matches"]}
    for oid, refs in by_oid.items():
        print(f"\n=== OID {oid} ({oid_to_name.get(oid)}) : {len(refs)} refs ===")
        for ref in refs:
            print(f"  [{ref['year']}] {ref['bibcode']} | {ref['journal']} | {ref['title']} | doi={ref['doi']}")


if __name__ == "__main__":
    main()
