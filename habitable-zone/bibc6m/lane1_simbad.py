"""Lane 1: CfA SIMBAD TAP static aliases, object types, static refs, and 120\" neighbors.

Strictly uses explicit static allowlisted columns (no RV, no spectra, no epochs/mesVar,
no light curves) and server-side exclusion of TESS/TOI/C17/RV/spectra refs and aliases.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))
import http_client
from targets import TARGETS, is_blind_excluded_text

SIMBAD_TAP = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
OUT_PATH = Path("bibc6m/lane1_simbad.json")


def simbad_query(adql: str, note: str) -> dict[str, Any]:
    resp = http_client.get(
        SIMBAD_TAP,
        params={
            "request": "doQuery",
            "lang": "adql",
            "format": "json",
            "query": adql,
        },
        note=note,
    )
    if resp.status_code != 200:
        raise RuntimeError(f"SIMBAD TAP HTTP {resp.status_code}: {resp.text[:500]}")
    payload = resp.json()
    cols = [c["name"] for c in payload.get("metadata", [])]
    rows = [dict(zip(cols, r)) for r in payload.get("data", [])]
    return {"columns": cols, "rows": rows}


def run() -> None:
    out: dict[str, Any] = {"endpoint": SIMBAD_TAP, "targets": {}}

    for key, t in TARGETS.items():
        ra = t["ra_deg"]
        dec = t["dec_deg"]
        entry: dict[str, Any] = {
            "query_coords_deg": {"ra": ra, "dec": dec},
            "exact_id_matches": [],
            "aliases_static": [],
            "refs_static_filtered": [],
            "neighbors_120arcsec": [],
        }

        # 1. Lookup by static identifiers (EPIC, 2MASS, Gaia DR2/DR3)
        id_list = [
            f"EPIC {t['epic']}",
            f"2MASS {t['twomass']}",
            f"Gaia DR3 {t['gaia_id']}",
            f"Gaia DR2 {t['gaia_id']}",
            f"TIC {t['tic']}",
        ]
        in_clause = ", ".join(f"'{s}'" for s in id_list)
        q_exact = f"""
        SELECT DISTINCT b.oid, b.main_id, b.otype, b.ra, b.dec,
               b.sp_type, b.plx_value, b.pmra, b.pmdec,
               f.G AS gmag, f.V AS vmag, f.J AS jmag, f.K AS kmag
        FROM ident AS i
        JOIN basic AS b ON i.oidref = b.oid
        LEFT JOIN allfluxes AS f ON b.oid = f.oidref
        WHERE i.id IN ({in_clause})
          AND b.main_id NOT LIKE 'TOI%'
          AND b.main_id NOT LIKE 'TESS%'
        """
        res_exact = simbad_query(q_exact, f"simbad_exact_{key}")
        entry["exact_id_matches"] = res_exact["rows"]

        # 2. 120 arcsec neighbor search (also catches target if ID string differs)
        q_cone = f"""
        SELECT b.oid, b.main_id, b.otype, b.ra, b.dec,
               b.sp_type, b.plx_value,
               f.G AS gmag, f.V AS vmag, f.J AS jmag, f.K AS kmag,
               DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {ra}, {dec})) * 3600.0 AS sep_arcsec
        FROM basic AS b
        LEFT JOIN allfluxes AS f ON b.oid = f.oidref
        WHERE 1 = CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {ra}, {dec}, {120.0/3600.0}))
          AND b.main_id NOT LIKE 'TOI%'
          AND b.main_id NOT LIKE 'TESS%'
        ORDER BY sep_arcsec ASC
        """
        res_cone = simbad_query(q_cone, f"simbad_cone120_{key}")
        entry["neighbors_120arcsec"] = res_cone["rows"]

        # Collect matched target oid(s) (exact ID match or < 3 arcsec)
        target_oids = sorted(
            {
                int(r["oid"])
                for r in res_exact["rows"]
                + [r for r in res_cone["rows"] if float(r["sep_arcsec"]) < 3.0]
            }
        )
        entry["matched_target_oids"] = target_oids

        # 3. Static aliases for matched target oid(s), excluding TESS/TOI/CTOI server-side
        if target_oids:
            oid_csv = ", ".join(str(x) for x in target_oids)
            q_alias = f"""
            SELECT oidref, id
            FROM ident
            WHERE oidref IN ({oid_csv})
              AND id NOT LIKE 'TOI%'
              AND id NOT LIKE 'CTOI%'
              AND id NOT LIKE 'TESS%'
              AND id NOT LIKE 'toi%'
            ORDER BY id ASC
            """
            res_alias = simbad_query(q_alias, f"simbad_aliases_{key}")
            entry["aliases_static"] = [
                r for r in res_alias["rows"] if not is_blind_excluded_text(str(r.get("id", "")))
            ]

            # 4. Static bibliographic refs for matched target oid(s), server-side excluding
            # TESS/TOI/C17/RV/spectra/light-curve/timing titles
            q_refs = f"""
            SELECT hr.oidref, r.bibcode, r."year" AS pub_year, r.journal, r.title, r.doi
            FROM has_ref AS hr
            JOIN ref AS r ON hr.oidbibref = r.oidbib
            WHERE hr.oidref IN ({oid_csv})
              AND r.title NOT LIKE '%TESS%'
              AND r.title NOT LIKE '%tess%'
              AND r.title NOT LIKE '%TOI%'
              AND r.title NOT LIKE '%Campaign 17%'
              AND r.title NOT LIKE '%C17%'
              AND r.title NOT LIKE '%radial velocit%'
              AND r.title NOT LIKE '%Radial Velocit%'
              AND r.title NOT LIKE '%spectroscop%'
              AND r.title NOT LIKE '%Spectroscop%'
              AND r.title NOT LIKE '%spectra%'
              AND r.title NOT LIKE '%Spectra%'
              AND r.title NOT LIKE '%light curve%'
              AND r.title NOT LIKE '%Light Curve%'
              AND r.title NOT LIKE '%lightcurve%'
              AND r.title NOT LIKE '%timing%'
              AND r.title NOT LIKE '%Timing%'
              AND r.title NOT LIKE '%TTV%'
            ORDER BY pub_year ASC, bibcode ASC
            """
            res_refs = simbad_query(q_refs, f"simbad_refs_{key}")
            entry["refs_static_filtered"] = [
                r
                for r in res_refs["rows"]
                if not is_blind_excluded_text(str(r.get("title", "")))
            ]

        out["targets"][key] = entry

    out["cumulative_network_bytes"] = http_client.cumulative_bytes()
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")

    for key, e in out["targets"].items():
        print(f"=== {key} ===")
        print("  exact_id_matches:", e["exact_id_matches"])
        print("  aliases_static:", [a["id"] for a in e["aliases_static"]])
        print("  refs_static_filtered:", len(e["refs_static_filtered"]))
        for r in e["refs_static_filtered"]:
            print(f"    {r['pub_year']} {r['bibcode']} | {r['title']}")
        print("  neighbors_120arcsec:", len(e["neighbors_120arcsec"]))
        for n in e["neighbors_120arcsec"]:
            print(
                f"    sep={n['sep_arcsec']:.2f}\" {n['main_id']} otype={n['otype']} "
                f"G={n['gmag']} V={n['vmag']} J={n['jmag']} sp={n['sp_type']}"
            )
    print("cumulative_bytes:", out["cumulative_network_bytes"])


if __name__ == "__main__":
    run()
