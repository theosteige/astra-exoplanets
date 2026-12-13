#!/usr/bin/env python3
"""
02_gaia_dr3_dr4_catalog_audit.py
Query ESA Gaia TAP for Gaia DR3 and DR4 catalog metadata ONLY:
  - Source catalog rows within 60 arcsec of (199.67312, -10.36740)
  - Variability summary/classifier/EB/planetary-transit/rotation/short-timescale tables
  - Non-single-star (NSS) / exoplanet / binary catalog tables

STRICT POLICY: NEVER query epoch photometry, light curves, spectra, pixel data,
or individual RV time series tables. Explicitly allowlist/blocklist table names.
"""

import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

RA = 199.67312
DEC = -10.36740
GAIA_ID = 3623596635563322112

OUT_DIR = Path(__file__).resolve().parent.parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)

EP = "https://gea.esac.esa.int/tap-server/tap/sync"
HEADERS = {"User-Agent": "k2-biblio-audit/1.0 (metadata-only bibliographic check)"}

BLOCKED_SUBSTRINGS = [
    "epoch",
    "time_series",
    "timeseries",
    "spectrum",
    "spectra",
    "sampled",
    "continuous",
    "mcmc",
    "lightcurve",
    "light_curve",
    "flux",
    "rv_epoch",
    "xp_",
    "rvs_mean",
    "synthetic_photometry",
    "raw",
    "transit_photometry",
    "occultation",
]

INTERESTING_SUBSTRINGS = [
    "vari_",
    "nss_",
    "exoplanet",
    "planet",
    "transit",
    "eclips",
    "binary",
    "binaries",
    "multiple",
    "sb1",
    "sb2",
    "orbital",
    "acceleration",
    "astrometric",
]


def tap_query(adql: str, timeout: int = 60, retries: int = 4):
    last_err = None
    for attempt in range(retries):
        try:
            payload = urllib.parse.urlencode({
                "REQUEST": "doQuery",
                "LANG": "ADQL",
                "FORMAT": "json",
                "QUERY": adql,
            }).encode("utf-8")
            req = urllib.request.Request(
                EP,
                data=payload,
                headers={**HEADERS, "Content-Type": "application/x-www-form-urlencoded"},
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = json.loads(resp.read().decode("utf-8", errors="replace"))
            cols = [c["name"] for c in data.get("metadata", [])]
            return [dict(zip(cols, row)) for row in data.get("data", [])]
        except Exception as e:
            last_err = e
            if attempt < retries - 1:
                time.sleep(1.5 * (attempt + 1))
    raise last_err


def is_safe_interesting_table(tname: str) -> bool:
    tl = tname.lower()
    if any(b in tl for b in BLOCKED_SUBSTRINGS):
        return False
    return any(k in tl for k in INTERESTING_SUBSTRINGS)


def main():
    # Single query to list all tables across gaiadr3, gaiadr4, gaiafpr
    all_tbls = tap_query("""
        SELECT schema_name, table_name
        FROM TAP_SCHEMA.tables
        WHERE schema_name IN ('gaiadr3', 'gaiadr4', 'gaiafpr')
        ORDER BY schema_name, table_name
    """)
    by_schema = {}
    for row in all_tbls:
        by_schema.setdefault(row["schema_name"], []).append(row["table_name"])

    for sc, tlist in by_schema.items():
        print(f"Schema {sc}: {len(tlist)} tables")
        interesting = [t for t in tlist if is_safe_interesting_table(t)]
        print(f"  Safe interesting tables ({len(interesting)}): {interesting}")

    out = {"schemas": by_schema, "results": {}}
    sids = [str(GAIA_ID)]

    # 1. Query gaia_source in gaiadr3 and gaiadr4 within 60 arcsec
    for sc in ["gaiadr3", "gaiadr4"]:
        src_tbl = f"{sc}.gaia_source"
        if src_tbl in by_schema.get(sc, []) or "gaia_source" in by_schema.get(sc, []):
            try:
                q = f"""
                    SELECT TOP 50 source_id, ra, dec,
                           DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {RA}, {DEC})) * 3600.0 AS sep_arcsec,
                           phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp,
                           parallax, parallax_error, pmra, pmdec, ruwe,
                           phot_variable_flag, non_single_star,
                           has_epoch_photometry, has_rvs,
                           radial_velocity, radial_velocity_error,
                           duplicated_source
                    FROM {src_tbl}
                    WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, 60.0/3600.0))
                    ORDER BY sep_arcsec ASC
                """
                rows = tap_query(q)
                out["results"][src_tbl] = rows
                print(f"\n[{src_tbl}] {len(rows)} sources within 60\":")
                for r in rows[:6]:
                    print(
                        f"  sid={r['source_id']} sep={r['sep_arcsec']:.2f}\" G={r['phot_g_mean_mag']} "
                        f"ruwe={r['ruwe']} var={r['phot_variable_flag']} nss={r['non_single_star']} "
                        f"has_ep={r['has_epoch_photometry']} rv={r['radial_velocity']} dup={r['duplicated_source']}"
                    )
                for r in rows:
                    s = str(r["source_id"])
                    if s not in sids:
                        sids.append(s)
            except Exception as e:
                print(f"[{src_tbl}] detailed query err ({e}), trying minimal query...")
                try:
                    q2 = f"""
                        SELECT TOP 50 source_id, ra, dec,
                               DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {RA}, {DEC})) * 3600.0 AS sep_arcsec,
                               phot_g_mean_mag, parallax, pmra, pmdec, ruwe,
                               phot_variable_flag, non_single_star
                        FROM {src_tbl}
                        WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, 60.0/3600.0))
                        ORDER BY sep_arcsec ASC
                    """
                    rows = tap_query(q2)
                    out["results"][src_tbl] = rows
                    print(f"[{src_tbl}] minimal: {len(rows)} sources within 60\"")
                    for r in rows[:6]:
                        print(f"  sid={r['source_id']} sep={r['sep_arcsec']:.2f}\" G={r['phot_g_mean_mag']} ruwe={r['ruwe']} var={r['phot_variable_flag']} nss={r['non_single_star']}")
                    for r in rows:
                        s = str(r["source_id"])
                        if s not in sids:
                            sids.append(s)
                except Exception as e2:
                    out["results"][src_tbl] = {"error": str(e2)}
                    print(f"[{src_tbl}] minimal failed: {e2}")

    # 2. Query every safe vari/nss/exoplanet/binary table in gaiadr3, gaiadr4, gaiafpr by source_id IN (all 60" sources)
    sid_list = ",".join(sids)
    print(f"\nChecking {len(sids)} Gaia source_ids (target + 60\" neighbors) across all safe vari/NSS/exoplanet tables...")
    for sc in ["gaiadr3", "gaiadr4", "gaiafpr"]:
        interesting = [t for t in by_schema.get(sc, []) if is_safe_interesting_table(t)]
        for t in interesting:
            fq = t if "." in t else f"{sc}.{t}"
            time.sleep(0.25)
            try:
                q = f"SELECT * FROM {fq} WHERE source_id IN ({sid_list})"
                rows = tap_query(q, timeout=45, retries=3)
                out["results"][fq] = {"count": len(rows), "rows": rows}
                if rows:
                    print(f"  *** HIT in {fq}: {len(rows)} rows! ***")
                    for r in rows:
                        print(f"      -> {json.dumps(r)[:350]}")
            except Exception as e:
                out["results"][fq] = {"error": str(e)}
                # Silent for 'column source_id not found', print others
                if "400" not in str(e):
                    print(f"  [warn] {fq}: {e}")

    (OUT_DIR / "gaia_dr3_dr4_fpr_audit.json").write_text(json.dumps(out, indent=2))
    print("\nSaved gaia_dr3_dr4_fpr_audit.json")


if __name__ == "__main__":
    main()
