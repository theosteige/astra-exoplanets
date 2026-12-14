#!/usr/bin/env python3
"""
Metadata-only audit of NASA Exoplanet Archive (NEA) and ExoFOP (Kepler + TESS)
for Kepler-296 / KOI-1422 / KIC 11497958 and nearby targets.

BLINDING POLICY:
- Strictly metadata only: identifiers, dispositions, comments, community tags,
  published stellar parameters, reference lists, and catalog presence/counts.
- NO light curves, pixels, images, DV reports, photometry, RVs, spectra,
  individual transit times, TTV time series, or numerical transit/TTV
  measurements from reserved Kepler Q13-Q17.
"""

import csv
import io
import json
import os
import re
import ssl
import urllib.parse
import urllib.request
from datetime import datetime, timezone

OUT_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "raw")
os.makedirs(OUT_DIR, exist_ok=True)

HEADERS = {"User-Agent": "bib296-metadata-audit/1.0"}


def fetch_text(url, timeout=30):
    req = urllib.request.Request(url, headers=HEADERS)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return resp.read().decode("utf-8", errors="replace")
    except urllib.error.HTTPError as e:
        body = e.read().decode("utf-8", errors="replace")[:400]
        raise RuntimeError(f"HTTP {e.code} for {url[:120]}: {body}") from e


def tap_query(sql):
    url = (
        "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query="
        + urllib.parse.quote(sql)
        + "&format=json"
    )
    return json.loads(fetch_text(url))


def main():
    report = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target": {"name": "Kepler-296", "koi": "KOI-1422", "kepid": 11497958},
        "blinding_policy": "Metadata only; no Q13-Q17 numerical transit/TTV measurements, no individual transit times, no time series/images/spectra/RVs.",
    }

    # 1. NEA Alias Lookup
    aliases = {}
    for q in ["Kepler-296", "Kepler-296 A", "Kepler-296 B", "KOI-1422", "KIC 11497958"]:
        url = "https://exoplanetarchive.ipac.caltech.edu/cgi-bin/Lookup/nph-aliaslookup.py?objname=" + urllib.parse.quote(q)
        try:
            aliases[q] = json.loads(fetch_text(url))
        except Exception as e:
            aliases[q] = {"error": str(e)}
    report["nea_aliases"] = aliases

    # 2. NEA Planetary Systems (ps) - metadata & stellar params only (NO transit/TTV numbers from Q13-Q17)
    ps_sql = (
        "SELECT pl_name, hostname, pl_letter, default_flag, sy_snum, sy_pnum, "
        "discoverymethod, disc_year, disc_pubdate, disc_refname, pl_refname, "
        "st_refname, sy_refname, ttv_flag, pl_controv_flag, soltype, "
        "st_teff, st_tefferr1, st_tefferr2, st_rad, st_raderr1, st_raderr2, "
        "st_mass, st_masserr1, st_masserr2, st_met, st_logg, st_spectype, "
        "ra, dec, sy_dist, sy_disterr1, sy_disterr2, tic_id, gaia_dr3_id, gaia_dr2_id, hd_name, hip_name "
        "FROM ps WHERE hostname LIKE 'Kepler-296%'"
    )
    try:
        report["nea_ps_metadata"] = tap_query(ps_sql)
    except Exception as e:
        ps_sql_fallback = (
            "SELECT pl_name, hostname, pl_letter, default_flag, sy_snum, sy_pnum, "
            "discoverymethod, disc_year, disc_pubdate, disc_refname, pl_refname, "
            "st_refname, sy_refname, ttv_flag, pl_controv_flag, soltype, "
            "st_teff, st_rad, st_mass, st_met, st_logg, st_spectype, "
            "ra, dec, sy_dist, tic_id "
            "FROM ps WHERE hostname LIKE 'Kepler-296%'"
        )
        report["nea_ps_metadata_primary_err"] = str(e)
        report["nea_ps_metadata"] = tap_query(ps_sql_fallback)

    # 3. NEA Kepler Names table
    kn_sql = "SELECT kepid, koi_name, kepler_name, alt_name FROM keplernames WHERE kepid = 11497958"
    try:
        report["nea_keplernames"] = tap_query(kn_sql)
    except Exception as e:
        report["nea_keplernames"] = {"error": str(e)}

    # 4. NEA KOI tables - strictly non-measurement metadata columns only!
    koi_tables = [
        "cumulative",
        "q1_q8_koi",
        "q1_q12_koi",
        "q1_q16_koi",
        "q1_q17_dr24_koi",
        "q1_q17_dr25_koi",
        "q1_q17_dr25_sup_koi",
    ]
    koi_results = {}
    for tbl in koi_tables:
        # Select strictly identifiers, dispositions, comments, fp flags, delivery names (NO periods/epochs/depths/SNRs from Q13-Q17)
        cols = (
            "kepid, kepoi_name, kepler_name, koi_disposition, koi_pdisposition, "
            "koi_vet_stat, koi_vet_date, koi_tce_plnt_num, koi_tce_delivname, koi_comment, "
            "koi_fpflag_nt, koi_fpflag_ss, koi_fpflag_co, koi_fpflag_ec"
        )
        if tbl == "q1_q12_koi":
            # Pre-Q13 table: safe to include koi_period for reference
            cols += ", koi_period"
        try:
            koi_results[tbl] = tap_query(f"SELECT {cols} FROM {tbl} WHERE kepid = 11497958 ORDER BY kepoi_name")
        except Exception as e:
            # Fallback to minimal columns if schema differs across historical deliveries
            try:
                koi_results[tbl] = tap_query(
                    f"SELECT kepid, kepoi_name, kepler_name, koi_disposition, koi_pdisposition, koi_comment "
                    f"FROM {tbl} WHERE kepid = 11497958 ORDER BY kepoi_name"
                )
            except Exception as e2:
                koi_results[tbl] = {"error": str(e), "fallback_error": str(e2)}
    report["nea_koi_tables_metadata"] = koi_results

    # 5. NEA TCE tables - strictly IDs, delivery names, rogue flags (NO numerical Q13-Q17 transit metrics)
    tce_tables = ["q1_q12_tce", "q1_q16_tce", "q1_q17_dr24_tce", "q1_q17_dr25_tce"]
    tce_results = {}
    for tbl in tce_tables:
        cols = "kepid, tce_plnt_num, tce_delivname"
        if "dr25" in tbl or "dr24" in tbl:
            cols += ", tce_rogue_flag"
        if tbl == "q1_q12_tce":
            cols += ", tce_period"
        try:
            tce_results[tbl] = tap_query(f"SELECT {cols} FROM {tbl} WHERE kepid = 11497958 ORDER BY tce_plnt_num")
        except Exception as e:
            try:
                tce_results[tbl] = tap_query(
                    f"SELECT kepid, tce_plnt_num, tce_delivname FROM {tbl} WHERE kepid = 11497958 ORDER BY tce_plnt_num"
                )
            except Exception as e2:
                tce_results[tbl] = {"error": str(e), "fallback_error": str(e2)}
    report["nea_tce_tables_metadata"] = tce_results

    # 6. Nearby KOIs/TCEs within 90 arcsec (alias / contamination / neighbor check)
    # Kepler-296 approx RA=286.5400, Dec=+49.4373
    ra0, dec0 = 286.5400, 49.4373
    for row in report["nea_ps_metadata"]:
        if row.get("ra") and row.get("dec"):
            ra0, dec0 = float(row["ra"]), float(row["dec"])
            break
    report["coords_deg"] = {"ra": ra0, "dec": dec0}

    # Box search ~120 arcsec (~0.033 deg in dec, ~0.052 deg in ra at dec=49.4)
    dra, ddec = 0.06, 0.04
    nearby_koi_sql = (
        "SELECT kepid, kepoi_name, kepler_name, koi_disposition, koi_pdisposition, "
        "koi_comment, ra, dec FROM cumulative "
        f"WHERE ra BETWEEN {ra0 - dra} AND {ra0 + dra} "
        f"AND dec BETWEEN {dec0 - ddec} AND {dec0 + ddec}"
    )
    report["nea_nearby_kois_120arcsec"] = tap_query(nearby_koi_sql)

    # 7. NEA Kepler Stellar tables (stellar parameters metadata)
    ks_sql = (
        "SELECT kepid, tm_designation, teff, teff_err1, teff_err2, logg, logg_err1, logg_err2, "
        "feh, feh_err1, feh_err2, mass, mass_err1, mass_err2, radius, radius_err1, radius_err2, "
        "dens, prov_sec, st_delivname, ra, dec, kepmag, jmag, hmag, kmag "
        "FROM keplerstellar WHERE kepid = 11497958"
    )
    try:
        report["nea_keplerstellar"] = tap_query(ks_sql)
    except Exception as e:
        report["nea_keplerstellar"] = {"error": str(e)}

    # 8. NEA TOI table (TESS Objects of Interest) near Kepler-296 or matching TIC ID
    tic_ids = sorted(set(
        str(r["tic_id"]).replace("TIC ", "").strip()
        for r in report["nea_ps_metadata"]
        if r.get("tic_id")
    ))
    report["tic_ids_from_nea"] = tic_ids
    toi_sql = (
        "SELECT toi, tid, toipfx, ctoi_alias, tfopwg_disp, ra, dec, "
        "pl_orbper, pl_orbpererr1, pl_rade, st_tmag, toi_created, rowupdate, pl_pnum "
        "FROM toi "
        f"WHERE (ra BETWEEN {ra0 - 0.15} AND {ra0 + 0.15} AND dec BETWEEN {dec0 - 0.1} AND {dec0 + 0.1})"
    )
    if tic_ids:
        toi_sql += " OR tid IN (" + ",".join(tic_ids) + ")"
    try:
        report["nea_toi_nearby_or_tic"] = tap_query(toi_sql)
    except Exception as e:
        report["nea_toi_nearby_or_tic"] = {"error": str(e)}

    # 9. NEA Mission Stars / Confirmed Planets nearby (within 5 arcmin)
    nearby_ps_sql = (
        "SELECT DISTINCT pl_name, hostname, disc_year, ra, dec, tic_id "
        "FROM ps "
        f"WHERE ra BETWEEN {ra0 - 0.12} AND {ra0 + 0.12} "
        f"AND dec BETWEEN {dec0 - 0.08} AND {dec0 + 0.08}"
    )
    try:
        report["nea_nearby_confirmed_planets"] = tap_query(nearby_ps_sql)
    except Exception as e:
        report["nea_nearby_confirmed_planets"] = {"error": str(e)}

    out_path = os.path.join(OUT_DIR, "nea_metadata.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2, sort_keys=True)
    print(f"Wrote {out_path} ({os.path.getsize(out_path)} bytes)")


if __name__ == "__main__":
    main()
