#!/usr/bin/env python3
"""Query SIMBAD Harvard TAP for child objects, measurements (mesRot/mesVar/alltypes),
and wider 180-arcsec neighbors to check multiplicity and co-moving companions.
"""
import json
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

SIMBAD_TAP = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"

TARGETS = [
    {"label": "EPIC_211510580", "star_oid": 15302325, "child_oid": 17422325, "ra": 126.434784, "dec": 13.288138},
    {"label": "EPIC_210933299", "star_oid": 17421198, "child_oid": 17422289, "ra": 56.737877, "dec": 21.916948},
    {"label": "GJ_393", "star_oid": 1713683, "child_oid": 17189467, "ra": 157.231461, "dec": 0.841006},
]


def tap_query(adql: str) -> list[dict]:
    data = urllib.parse.urlencode({
        "request": "doQuery",
        "lang": "adql",
        "format": "json",
        "query": adql,
    }).encode("utf-8")
    req = urllib.request.Request(
        SIMBAD_TAP, data=data, headers={"User-Agent": "bibjoint-metadata-audit/1.0"}
    )
    with urllib.request.urlopen(req, timeout=30) as resp:
        res = json.loads(resp.read().decode("utf-8"))
    cols = [m["name"] for m in res.get("metadata", [])]
    return [dict(zip(cols, r)) for r in res.get("data", [])]


def main() -> None:
    out = {"queried_utc": datetime.now(timezone.utc).isoformat(), "endpoint": SIMBAD_TAP, "targets": {}}
    for t in TARGETS:
        soid = t["star_oid"]
        coid = t["child_oid"]
        child_aliases = [r["id"] for r in tap_query(f"SELECT id FROM ident WHERE oidref = {coid} ORDER BY id")]
        child_refs = tap_query(f"""
            SELECT r.bibcode, r."year" AS pub_year, r.journal, r.title, r.doi, hr.ref_raw_id
            FROM has_ref AS hr
            JOIN ref AS r ON hr.oidbibref = r.oidbib
            WHERE hr.oidref = {coid}
            ORDER BY bibcode DESC
        """)
        otypes = [r["otype"] for r in tap_query(f"SELECT otype FROM otypes WHERE oidref = {soid}")]
        mes_rot = tap_query(f"SELECT * FROM mesRot WHERE oidref = {soid}")
        mes_var = tap_query(f"SELECT * FROM mesVar WHERE oidref = {soid}")
        neighbors_180 = tap_query(f"""
            SELECT b.oid, b.main_id, b.otype, b.sp_type, b.ra, b.dec,
                   b.pmra, b.pmdec, b.plx_value, b.nbref,
                   DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {t['ra']}, {t['dec']})) * 3600.0 AS sep_arcsec
            FROM basic AS b
            WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {t['ra']}, {t['dec']}, 0.05)) = 1
            ORDER BY sep_arcsec ASC
        """)
        out["targets"][t["label"]] = {
            "star_otypes": otypes,
            "child_aliases": child_aliases,
            "child_refs": child_refs,
            "mesRot": mes_rot,
            "mesVar": mes_var,
            "neighbors_180arcsec": neighbors_180,
        }
        print(f"=== {t['label']} ===")
        print(f"  otypes={otypes}, child_aliases={child_aliases}, child_refs={len(child_refs)}")
        for r in child_refs[:10]:
            print(f"    child_ref: {r['pub_year']} {r['bibcode']} | {r['title']}")
        print(f"  mesRot={len(mes_rot)}, mesVar={len(mes_var)}, neighbors_180={len(neighbors_180)}")
        for n in neighbors_180:
            if n["sep_arcsec"] > 0.5:
                print(f"    nbr: {n['main_id']} ({n['otype']}) sep={n['sep_arcsec']:.1f}\" plx={n['plx_value']} pm=({n['pmra']},{n['pmdec']})")

    out_path = Path("bibjoint/receipts/simbad_details.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
