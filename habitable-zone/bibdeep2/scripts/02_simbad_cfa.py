#!/usr/bin/env python3
"""Step 2: Confirm primary identities, cross-IDs, 100\" neighborhood, and static bibliography via SIMBAD CfA."""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import netutil

SIMBAD_TAP = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"


def simbad_query(adql: str, purpose: str):
    r = netutil.fetch(
        SIMBAD_TAP,
        method="POST",
        data={"request": "doQuery", "lang": "adql", "format": "json", "query": adql},
        purpose=purpose,
    )
    if not r["ok"]:
        return {"ok": False, "error": r["error"], "rows": [], "cols": []}
    js = json.loads(r["text"])
    cols = [m["name"] for m in js.get("metadata", [])]
    rows = [dict(zip(cols, row)) for row in js.get("data", [])]
    return {"ok": True, "error": None, "rows": rows, "cols": cols}


def angsep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    cos_sep = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)
    cos_sep = max(-1.0, min(1.0, cos_sep))
    return math.degrees(math.acos(cos_sep)) * 3600.0


def main():
    targets = json.loads((netutil.ROOT / "targets_static.json").read_text())
    out = {"targets": {}, "positive_controls": {}}

    # Strictly static columns only (NO radial velocities, NO fluxes/timeseries)
    STATIC_BASIC_COLS = (
        "b.oid, b.main_id, b.otype, b.otype_txt, b.ra, b.dec, "
        "b.pmra, b.pmdec, b.plx_value, b.plx_err, b.plx_bibcode, "
        "b.sp_type, b.sp_bibcode, b.nbref"
    )

    for label, t in targets.items():
        ra0 = float(t["ra"])
        dec0 = float(t["dec"])
        ids_to_check = [
            f"Gaia DR3 {t['Gaia']}",
            f"Gaia DR2 {t['Gaia']}",
            t["tm_name"],
            f"EPIC {t['epic']}",
            f"TIC {t['tid']}",
        ]
        id_list_sql = ", ".join("'" + s.replace("'", "''") + "'" for s in ids_to_check)

        # 1. Exact ID lookup
        q_id = f"""
        SELECT i.id AS matched_id, {STATIC_BASIC_COLS}
        FROM ident AS i
        JOIN basic AS b ON i.oidref = b.oid
        WHERE i.id IN ({id_list_sql})
        """
        res_id = simbad_query(q_id, f"simbad_id_lookup:{label}")

        # 2. Cone search within 100 arcsec
        rad_deg = 100.0 / 3600.0
        q_cone = f"""
        SELECT {STATIC_BASIC_COLS}
        FROM basic AS b
        WHERE 1 = CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {ra0:.8f}, {dec0:.8f}, {rad_deg:.8f}))
        """
        res_cone = simbad_query(q_cone, f"simbad_cone_100as:{label}")
        neighbors = []
        for row in res_cone["rows"]:
            if row["ra"] is not None and row["dec"] is not None:
                row["sep_arcsec"] = round(angsep_arcsec(ra0, dec0, float(row["ra"]), float(row["dec"])), 3)
            else:
                row["sep_arcsec"] = None
            neighbors.append(row)
        neighbors.sort(key=lambda x: (9999.0 if x["sep_arcsec"] is None else x["sep_arcsec"]))

        # Determine target OID(s)
        oids = sorted({int(r["oid"]) for r in res_id["rows"]})
        if not oids and neighbors and neighbors[0]["sep_arcsec"] is not None and neighbors[0]["sep_arcsec"] < 5.0:
            oids = [int(neighbors[0]["oid"])]

        # 3. All cross-IDs, all otypes, and photometry (static magnitudes from allfluxes) for target OID(s)
        all_ids = []
        all_otypes = []
        fluxes = []
        refs_clean = []
        refs_blind_excluded = 0
        if oids:
            oid_sql = ", ".join(str(o) for o in oids)
            r_ids = simbad_query(f"SELECT oidref, id FROM ident WHERE oidref IN ({oid_sql})", f"simbad_all_ids:{label}")
            all_ids = [r["id"] for r in r_ids["rows"]]

            r_ot = simbad_query(f"SELECT oidref, otype FROM otypes WHERE oidref IN ({oid_sql})", f"simbad_otypes:{label}")
            all_otypes = [r["otype"] for r in r_ot["rows"]]

            r_fl = simbad_query(
                f"SELECT oidref, filter, flux, flux_err, flux_bibcode FROM flux WHERE oidref IN ({oid_sql})",
                f"simbad_static_mags:{label}",
            )
            fluxes = r_fl["rows"]

            r_ref = simbad_query(
                f"""
                SELECT h.oidref, r.bibcode, r.year, r.journal, r.title
                FROM has_ref AS h
                JOIN ref AS r ON h.oidbibref = r.oidbib
                WHERE h.oidref IN ({oid_sql})
                ORDER BY r.year DESC
                """,
                f"simbad_refs:{label}",
            )
            for ref in r_ref["rows"]:
                hit = netutil.is_blind_excluded_text(ref.get("title") or "")
                if hit:
                    refs_blind_excluded += 1
                else:
                    refs_clean.append(ref)

        # Also check all otypes for neighbors within 100 arcsec (to spot EB*, SB*, V*, Cl*, etc.)
        nb_oids = [int(n["oid"]) for n in neighbors if int(n["oid"]) not in oids]
        nb_otypes_map = {}
        if nb_oids:
            nb_sql = ", ".join(str(o) for o in nb_oids)
            r_nb_ot = simbad_query(f"SELECT oidref, otype FROM otypes WHERE oidref IN ({nb_sql})", f"simbad_nb_otypes:{label}")
            for row in r_nb_ot["rows"]:
                nb_otypes_map.setdefault(int(row["oidref"]), []).append(row["otype"])
            for n in neighbors:
                n["all_otypes"] = nb_otypes_map.get(int(n["oid"]), [n["otype"]])

        out["targets"][label] = {
            "target_input": t,
            "id_lookup_matches": res_id["rows"],
            "resolved_oids": oids,
            "all_identifiers": all_ids,
            "all_otypes": all_otypes,
            "static_magnitudes": fluxes,
            "references_clean": refs_clean,
            "references_blind_excluded_count": refs_blind_excluded,
            "neighbors_within_100arcsec": neighbors,
        }

    # Positive control: K2-25 (EPIC 210490365, Hyades M dwarf C4 - zero C16 overlap)
    q_pc = f"""
    SELECT i.id AS matched_id, {STATIC_BASIC_COLS}
    FROM ident AS i
    JOIN basic AS b ON i.oidref = b.oid
    WHERE i.id IN ('EPIC 210490365', 'K2-25')
    """
    r_pc = simbad_query(q_pc, "simbad_positive_control:K2-25")
    out["positive_controls"]["K2-25"] = {
        "ok": r_pc["ok"],
        "n_rows": len(r_pc["rows"]),
        "rows": r_pc["rows"],
    }

    (netutil.ROOT / "raw" / "02_simbad_cfa.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({
        label: {
            "resolved_oids": v["resolved_oids"],
            "main_id": v["id_lookup_matches"][0]["main_id"] if v["id_lookup_matches"] else None,
            "otype_txt": v["id_lookup_matches"][0]["otype_txt"] if v["id_lookup_matches"] else None,
            "n_ids": len(v["all_identifiers"]),
            "all_ids": v["all_identifiers"],
            "n_refs_clean": len(v["references_clean"]),
            "n_refs_blind_excluded": v["references_blind_excluded_count"],
            "refs_clean": v["references_clean"],
            "n_neighbors_100as": len(v["neighbors_within_100arcsec"]),
            "neighbors_summary": [
                {"main_id": n["main_id"], "otype": n["otype"], "sep_as": n["sep_arcsec"], "pmra": n["pmra"], "pmdec": n["pmdec"], "plx": n["plx_value"]}
                for n in v["neighbors_within_100arcsec"]
            ],
        }
        for label, v in out["targets"].items()
    }, indent=2))
    print("Positive control K2-25:", json.dumps(out["positive_controls"]["K2-25"], indent=2))


if __name__ == "__main__":
    main()
