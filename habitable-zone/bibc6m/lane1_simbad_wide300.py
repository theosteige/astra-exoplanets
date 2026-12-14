"""Lane 1b: CfA SIMBAD TAP 300\" wide check strictly for bright (G<13) or variable/EB stars."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))
import http_client
from targets import TARGETS

SIMBAD_TAP = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
OUT_PATH = Path("bibc6m/lane1_simbad_wide300.json")


def main() -> None:
    out: dict[str, Any] = {}
    for key, t in TARGETS.items():
        ra, dec = t["ra_deg"], t["dec_deg"]
        q = f"""
        SELECT b.oid, b.main_id, b.otype, b.ra, b.dec,
               f.G AS gmag, f.V AS vmag, f.J AS jmag,
               DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {ra}, {dec})) * 3600.0 AS sep_arcsec
        FROM basic AS b
        LEFT JOIN allfluxes AS f ON b.oid = f.oidref
        WHERE 1 = CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {ra}, {dec}, {300.0/3600.0}))
          AND b.main_id NOT LIKE 'TOI%'
          AND b.main_id NOT LIKE 'TESS%'
          AND (
            f.G < 13.5 OR f.V < 13.5
            OR b.otype IN ('EB*','V*','RR*','BY*','RS*','RotV*','Pu*','dS*','cC*','Ce*','LP*','Mi*','Fl*','SB*','**')
          )
        ORDER BY sep_arcsec ASC
        """
        r = http_client.get(
            SIMBAD_TAP,
            params={"request": "doQuery", "lang": "adql", "format": "json", "query": q},
            note=f"simbad_wide300_{key}",
        )
        if r.status_code != 200:
            raise RuntimeError(f"SIMBAD HTTP {r.status_code}: {r.text[:300]}")
        p = r.json()
        cols = [c["name"] for c in p.get("metadata", [])]
        rows = [dict(zip(cols, row)) for row in p.get("data", [])]
        out[key] = rows
        print(f"=== {key} (300\" bright/var/EB SIMBAD) : {len(rows)} ===")
        for row in rows:
            print(
                f"  sep={row['sep_arcsec']:.1f}\" {row['main_id']:28s} otype={row['otype']:6s} "
                f"G={row['gmag']} V={row['vmag']}"
            )
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
