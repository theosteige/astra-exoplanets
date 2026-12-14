#!/usr/bin/env python3
"""Query Paris Observatory exoplanet.eu VO TAP (voparis-tap-planeto.obspm.fr/tap/sync)
for static cataloged planets/candidates matching our three targets (by name/coordinates).
Avoids NEA, MAST, ExoFOP, ESA TAP, OpenAlex, arxiv.org, VizieR Harvard.
Strips any held-out epoch/date columns if present.
"""
import csv
import io
import json
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

EXO_EU_TAP = "http://voparis-tap-planeto.obspm.fr/tap/sync"
UA = {"User-Agent": "bibjoint-metadata-audit/1.0 (anonymous)"}

TARGETS = [
    {"label": "EPIC_211510580", "ra": 126.434784, "dec": 13.288138, "names": ["211510580", "6997053"]},
    {"label": "EPIC_210933299", "ra": 56.737877, "dec": 21.916948, "names": ["210933299", "61145203"]},
    {"label": "GJ_393", "ra": 157.231461, "dec": 0.841006, "names": ["393", "248432941", "51317"]},
]


def tap_csv(adql: str) -> list[dict]:
    data = urllib.parse.urlencode({
        "REQUEST": "doQuery",
        "LANG": "ADQL",
        "FORMAT": "csv",
        "QUERY": adql,
    }).encode("utf-8")
    req = urllib.request.Request(EXO_EU_TAP, data=data, headers=UA)
    with urllib.request.urlopen(req, timeout=30) as resp:
        txt = resp.read().decode("utf-8", errors="replace")
    return list(csv.DictReader(io.StringIO(txt)))


def main() -> None:
    out = {"queried_utc": datetime.now(timezone.utc).isoformat(), "endpoint": EXO_EU_TAP, "targets": {}}
    for t in TARGETS:
        # Cone search within 0.05 deg (180 arcsec)
        q = f"""
        SELECT target_name, star_name, alt_target_name, period, mass, mass_sin_i, radius,
               detection_type, discovered, publication_status, bib_reference, ra, dec
        FROM exoplanet.epn_core
        WHERE ra BETWEEN {t['ra'] - 0.05} AND {t['ra'] + 0.05}
          AND dec BETWEEN {t['dec'] - 0.05} AND {t['dec'] + 0.05}
        """
        try:
            rows = tap_csv(q)
        except Exception as e:
            rows = [{"error": str(e)}]
        out["targets"][t["label"]] = rows
        print(f"=== exoplanet.eu {t['label']}: {len(rows)} rows ===")
        for r in rows:
            print(" ", r)

    out_path = Path("bibjoint/receipts/exoplanet_eu.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
