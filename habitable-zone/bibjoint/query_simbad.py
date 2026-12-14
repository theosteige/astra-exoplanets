#!/usr/bin/env python3
"""Query CDS Strasbourg SIMBAD TAP for static aliases, neighbors, and bibliography.
Strictly metadata-only; no light curves, no TESS/C18 observation queries.
"""
import json
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

SIMBAD_TAP = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"

TARGETS = [
    {
        "label": "EPIC_211510580",
        "epic": "211510580",
        "tic": "6997053",
        "gaia_dr3": "651099797781625728",
        "twomass": "2MASS J08254434+1317173",
        "ra": 126.434784,
        "dec": 13.288138,
        "campaign": "C5",
    },
    {
        "label": "EPIC_210933299",
        "epic": "210933299",
        "tic": "61145203",
        "gaia_dr3": "63975088358948864",
        "twomass": "2MASS J03465708+2155011",
        "ra": 56.737877,
        "dec": 21.916948,
        "campaign": "C4",
    },
    {
        "label": "GJ_393",
        "epic": "248432941",
        "tic": "277888583",
        "gaia_dr3": "3855208897392952192",
        "twomass": "2MASS J10285555+0050275",
        "ra": 157.231461,
        "dec": 0.841006,
        "campaign": "C14",
    },
]


def tap_query(adql: str) -> dict:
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
        headers={"User-Agent": "bibjoint-metadata-audit/1.0 (anonymous)"},
    )
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            return json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as exc:
        body = exc.read().decode("utf-8", errors="replace")[:500]
        raise RuntimeError(f"HTTP {exc.code}: {body}\nADQL: {adql}") from exc


def rows_to_dicts(res: dict) -> list[dict]:
    cols = [m["name"] for m in res.get("metadata", [])]
    return [dict(zip(cols, r)) for r in res.get("data", [])]


def main() -> None:
    out_dir = Path("bibjoint/receipts")
    out_dir.mkdir(parents=True, exist_ok=True)
    summary = {
        "queried_utc": datetime.now(timezone.utc).isoformat(),
        "endpoint": SIMBAD_TAP,
        "targets": {},
    }

    for t in TARGETS:
        # Match by Gaia DR3 or 2MASS or EPIC
        candidates = [
            f"Gaia DR3 {t['gaia_dr3']}",
            t["twomass"],
            f"EPIC {t['epic']}",
        ]
        in_clause = ", ".join(f"'{c}'" for c in candidates)
        q_basic = f"""
        SELECT DISTINCT b.oid, b.main_id, b.otype, b.sp_type, b.ra, b.dec,
               b.pmra, b.pmdec, b.plx_value, b.rvz_radvel, b.nbref
        FROM ident AS i
        JOIN basic AS b ON i.oidref = b.oid
        WHERE i.id IN ({in_clause})
        """
        basic_rows = rows_to_dicts(tap_query(q_basic))

        # Cone search within 60 arcsec for neighbors & fallback match
        q_neighbors = f"""
        SELECT b.oid, b.main_id, b.otype, b.sp_type, b.ra, b.dec,
               b.pmra, b.pmdec, b.plx_value, b.nbref,
               DISTANCE(POINT('ICRS', b.ra, b.dec),
                        POINT('ICRS', {t['ra']}, {t['dec']})) * 3600.0 AS sep_arcsec
        FROM basic AS b
        WHERE CONTAINS(POINT('ICRS', b.ra, b.dec),
                       CIRCLE('ICRS', {t['ra']}, {t['dec']}, 0.0167)) = 1
        ORDER BY sep_arcsec ASC
        """
        neighbors = rows_to_dicts(tap_query(q_neighbors))

        oids = [r["oid"] for r in basic_rows]
        if not oids and neighbors:
            # Take closest if < 5 arcsec
            if neighbors[0]["sep_arcsec"] < 5.0:
                oids = [neighbors[0]["oid"]]

        aliases = []
        refs = []
        if oids:
            oid_str = ", ".join(str(o) for o in oids)
            q_id = f"SELECT oidref, id FROM ident WHERE oidref IN ({oid_str}) ORDER BY id"
            aliases = [r["id"] for r in rows_to_dicts(tap_query(q_id))]

            q_ref = f"""
            SELECT r.bibcode, r."year" AS pub_year, r.journal, r.title, r.doi, hr.ref_raw_id
            FROM has_ref AS hr
            JOIN ref AS r ON hr.oidbibref = r.oidbib
            WHERE hr.oidref IN ({oid_str})
            ORDER BY bibcode DESC
            """
            refs = rows_to_dicts(tap_query(q_ref))

            q_links = f"""
            SELECT hl.parent, bp.main_id AS parent_id, bp.otype AS parent_otype,
                   hl.child, bc.main_id AS child_id, bc.otype AS child_otype,
                   hl.link_bibcode, hl.membership
            FROM h_link AS hl
            JOIN basic AS bp ON hl.parent = bp.oid
            JOIN basic AS bc ON hl.child = bc.oid
            WHERE hl.parent IN ({oid_str}) OR hl.child IN ({oid_str})
            """
            links = rows_to_dicts(tap_query(q_links))
        else:
            links = []

        summary["targets"][t["label"]] = {
            "query_meta": t,
            "basic": basic_rows,
            "aliases": aliases,
            "h_links": links,
            "neighbors_60arcsec": neighbors,
            "biblio_count": len(refs),
            "biblio": refs,
        }

    out_path = out_dir / "simbad_cds.json"
    out_path.write_text(json.dumps(summary, indent=2))
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")
    for lbl, d in summary["targets"].items():
        main_ids = [b["main_id"] for b in d["basic"]]
        print(f"=== {lbl}: main_id={main_ids}, aliases={len(d['aliases'])}, neighbors={len(d['neighbors_60arcsec'])}, refs={d['biblio_count']} ===")
        print("  Aliases:", ", ".join(d["aliases"][:30]))
        for n in d["neighbors_60arcsec"]:
            print(f"  Neighbor: {n['main_id']} ({n['otype']}) sep={n['sep_arcsec']:.2f}\" plx={n['plx_value']} pm=({n['pmra']},{n['pmdec']})")


if __name__ == "__main__":
    main()
