#!/usr/bin/env python3
"""
09b_gaia_dr4_vari_summary_and_nss_extra.py
Check Gaia DR4 vari_summary (with longer timeout) and remaining NSS/RV-orbit
catalog tables for Gaia DR4 3623596635563322112.
STRICT POLICY: Catalog summary tables ONLY. Zero epoch photometry/flux/RV time series.
"""

import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

SID = 3623596635563322112
EP = "https://gea.esac.esa.int/tap-server/tap/sync"
HDR = {"User-Agent": "k2-biblio-audit/1.0", "Content-Type": "application/x-www-form-urlencoded"}
OUT = Path(__file__).resolve().parent.parent / "data" / "gaia_dr4_vari_summary_extra.json"

TABLES = [
    "gaiadr4.vari_summary",
    "gaiadr4.vari_rotation_modulation",
    "gaiadr4.vari_flaring_star",
    "gaiadr4.vari_short_timescale",
    "gaiadr4.nss_two_body_orbit_supp",
    "gaiadr4.nss_resolved_pair",
    "gaiadr4.nss_vim_fl",
    "gaiadr4.rv_combined_orbital_solutions",
    "gaiadr4.rv_constrained_multiple_systems",
]


def query(t: str, timeout: int = 90):
    adql = f"SELECT * FROM {t} WHERE source_id = {SID}"
    for i in range(4):
        try:
            req = urllib.request.Request(
                EP,
                data=urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql}).encode(),
                headers=HDR,
            )
            with urllib.request.urlopen(req, timeout=timeout) as r:
                d = json.loads(r.read().decode("utf-8", "replace"))
            cols = [c["name"] for c in d.get("metadata", [])]
            return [dict(zip(cols, row)) for row in d.get("data", [])]
        except urllib.error.HTTPError as e:
            if e.code == 400:
                raise
            time.sleep(2.0 * (i + 1))
        except Exception:
            if i == 3:
                raise
            time.sleep(2.0 * (i + 1))


def main():
    res = {}
    for t in TABLES:
        try:
            rows = query(t, timeout=90)
            res[t] = rows
            if rows:
                print(f"*** HIT {t} ({len(rows)} rows): {json.dumps(rows[0])[:350]}")
            else:
                print(f"  0   {t}")
        except Exception as e:
            res[t] = {"error": str(e)}
            print(f"  ERR {t}: {e}")
    OUT.write_text(json.dumps(res, indent=2))
    print("Saved", OUT.name)


if __name__ == "__main__":
    main()
