"""Step 1 (HEADER-ONLY / METADATA-ONLY, ZERO PIXELS):
Wide-area ESO WFCAM 60.A-9250(A) tile audit, ESO ObsCore check,
ESO ASCII FITS header probe, VizieR UKIDSS/GCS catalog check, and WSA public access check.
"""

import csv
import io
import json
import os
import sys
from datetime import datetime, timezone

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from net_guard import guarded_request, save_json, get_cumulative_network_bytes, check_disk_free

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW_META = os.path.join(BASE_DIR, "raw_meta")

# Target Gaia DR4 (ep=2017.5) & DR3 (ep=2000/2016)
RA_J2000 = 130.14646297
DEC_J2000 = 18.79694071
RA_DR4_20175 = 130.14671082
DEC_DR4_20175 = 18.79649230
PMRA_MAS_YR = 48.278
PMDEC_MAS_YR = -92.232

ESO_TAP = "https://archive.eso.org/tap_obs/sync"


def tap_csv(endpoint: str, adql: str, note: str, timeout: int = 60) -> tuple[int, str]:
    resp = guarded_request(
        "POST",
        endpoint,
        mode="HEADER_ONLY_METADATA",
        note=note,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
        timeout=timeout,
    )
    return resp.status_code, resp.text


def main():
    print("=== STEP 1: HEADER-ONLY / METADATA-ONLY AUDIT (ZERO PIXELS) ===", flush=True)
    free_gib = check_disk_free()
    print(f"Free disk: {free_gib:.2f} GiB", flush=True)

    summary = {
        "mode": "HEADER_ONLY_METADATA",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target_j2000": {"ra": RA_J2000, "dec": DEC_J2000},
        "target_dr4_20175": {"ra": RA_DR4_20175, "dec": DEC_DR4_20175, "pmra": PMRA_MAS_YR, "pmdec": PMDEC_MAS_YR},
        "eso_dbo_raw_columns": [],
        "eso_wfcam_wide_count": 0,
        "eso_wfcam_by_object_date_prog": {},
        "eso_obscore_wfcam_count": 0,
        "eso_hdr_probe": {},
        "vizier_ukidss_checks": {},
        "wsa_public_probes": {},
    }

    # 1. Inspect dbo.raw schema columns relevant to WFCAM
    st, txt = tap_csv(
        ESO_TAP,
        "SELECT column_name, datatype, description FROM TAP_SCHEMA.columns "
        "WHERE table_name = 'dbo.raw' ORDER BY column_name",
        note="ESO dbo.raw column schema",
    )
    if st == 200:
        cols = [row["column_name"] for row in csv.DictReader(io.StringIO(txt))]
        summary["eso_dbo_raw_columns"] = cols
        with open(os.path.join(RAW_META, "eso_dbo_raw_schema.csv"), "w", encoding="utf-8") as f:
            f.write(txt)
        print(f"ESO dbo.raw columns ({len(cols)}): {', '.join(cols[:25])}...", flush=True)

    # 2. Wide-area ESO dbo.raw query for ALL WFCAM science frames within +/-0.75 deg (45 arcmin)
    # WFCAM 4-detector outer diagonal radius from optical axis is ~28.3 arcmin (~0.47 deg).
    # +/-0.75 deg guarantees capturing every pawprint that could possibly touch the target!
    adql_wide = (
        "SELECT dp_id, object, date_obs, mjd_obs, exposure, filter_path, prog_id, "
        "ra, dec, release_date, dp_tech, dp_type, origfile, ob_id, ob_name, instrument "
        "FROM dbo.raw "
        f"WHERE ra BETWEEN {RA_J2000 - 0.75:.4f} AND {RA_J2000 + 0.75:.4f} "
        f"AND dec BETWEEN {DEC_J2000 - 0.75:.4f} AND {DEC_J2000 + 0.75:.4f} "
        "AND instrument = 'WFCAM' AND dp_cat = 'SCIENCE' "
        "ORDER BY date_obs"
    )
    st, txt = tap_csv(ESO_TAP, adql_wide, note="ESO dbo.raw wide +/-0.75 deg WFCAM SCIENCE")
    if st != 200:
        # fallback without ob_id/ob_name if not in schema
        adql_wide = (
            "SELECT dp_id, object, date_obs, mjd_obs, exposure, filter_path, prog_id, "
            "ra, dec, release_date, dp_tech, dp_type, origfile, instrument "
            "FROM dbo.raw "
            f"WHERE ra BETWEEN {RA_J2000 - 0.75:.4f} AND {RA_J2000 + 0.75:.4f} "
            f"AND dec BETWEEN {DEC_J2000 - 0.75:.4f} AND {DEC_J2000 + 0.75:.4f} "
            "AND instrument = 'WFCAM' AND dp_cat = 'SCIENCE' "
            "ORDER BY date_obs"
        )
        st, txt = tap_csv(ESO_TAP, adql_wide, note="ESO dbo.raw wide +/-0.75 deg WFCAM SCIENCE fallback")

    wide_csv_path = os.path.join(RAW_META, "eso_wfcam_wide_0p75deg.csv")
    with open(wide_csv_path, "w", encoding="utf-8") as f:
        f.write(txt)

    rows = list(csv.DictReader(io.StringIO(txt))) if st == 200 else []
    summary["eso_wfcam_wide_count"] = len(rows)
    print(f"ESO dbo.raw WFCAM wide (+/-0.75 deg) SCIENCE rows: {len(rows)}", flush=True)

    # Group by (prog_id, object, ut_date)
    import math
    cosd = math.cos(math.radians(DEC_J2000))
    groups = {}
    for r in rows:
        ra = float(r["ra"])
        dec = float(r["dec"])
        dra_am = (RA_J2000 - ra) * cosd * 60.0  # target - tel in arcmin (+East)
        ddec_am = (DEC_J2000 - dec) * 60.0      # target - tel in arcmin (+North)
        sep_am = math.hypot(dra_am, ddec_am)
        key = f"{r['prog_id']}|{r['object']}|{r['date_obs'][:10]}"
        g = groups.setdefault(key, {
            "prog_id": r["prog_id"],
            "object": r["object"],
            "ut_date": r["date_obs"][:10],
            "count": 0,
            "exptimes": set(),
            "ra_min": ra, "ra_max": ra,
            "dec_min": dec, "dec_max": dec,
            "dra_arcmin_mean": 0.0,
            "ddec_arcmin_mean": 0.0,
            "sep_arcmin_min": sep_am,
            "sample_dp_id": r["dp_id"],
            "dp_ids": [],
        })
        g["count"] += 1
        g["exptimes"].add(r["exposure"])
        g["ra_min"] = min(g["ra_min"], ra)
        g["ra_max"] = max(g["ra_max"], ra)
        g["dec_min"] = min(g["dec_min"], dec)
        g["dec_max"] = max(g["dec_max"], dec)
        g["dra_arcmin_mean"] += dra_am
        g["ddec_arcmin_mean"] += ddec_am
        g["sep_arcmin_min"] = min(g["sep_arcmin_min"], sep_am)
        g["dp_ids"].append(r["dp_id"])

    for k, g in groups.items():
        g["dra_arcmin_mean"] = round(g["dra_arcmin_mean"] / g["count"], 3)
        g["ddec_arcmin_mean"] = round(g["ddec_arcmin_mean"] / g["count"], 3)
        g["sep_arcmin_min"] = round(g["sep_arcmin_min"], 3)
        g["exptimes"] = sorted(g["exptimes"])
        # Quick WFCAM approximate check: detector spans roughly [6.4', 20.0'] in |dra| and |ddec|!
        adx = abs(g["dra_arcmin_mean"])
        ady = abs(g["ddec_arcmin_mean"])
        in_approx_chip = (5.5 <= adx <= 21.0) and (5.5 <= ady <= 21.0)
        g["approx_in_wfcam_chip_zone"] = in_approx_chip
        g["n_dp_ids"] = len(g["dp_ids"])
        del g["dp_ids"]

    summary["eso_wfcam_by_object_date_prog"] = groups
    print("\nGrouped ESO WFCAM holdings within +/-0.75 deg (sorted by min sep):", flush=True)
    for k, g in sorted(groups.items(), key=lambda kv: kv[1]["sep_arcmin_min"]):
        flag = " <<< CANDIDATE CHIP ZONE!" if g["approx_in_wfcam_chip_zone"] else ""
        print(
            f"  {g['ut_date']} | {g['prog_id']} | {g['object']:<24s} | n={g['count']:3d} | "
            f"exp={','.join(g['exptimes']):<12s} | tgt-tel=({g['dra_arcmin_mean']:+6.2f}', {g['ddec_arcmin_mean']:+6.2f}') "
            f"sep={g['sep_arcmin_min']:5.2f}'{flag}",
            flush=True,
        )

    # 3. Check ESO ivoa.ObsCore for ANY WFCAM/UKIRT reduced products near target
    adql_obs = (
        "SELECT dp_id, obs_collection, instrument_name, target_name, s_ra, s_dec, "
        "t_min, t_exptime, em_min, em_max, dataproduct_type, access_url "
        "FROM ivoa.ObsCore "
        f"WHERE s_ra BETWEEN {RA_J2000 - 0.75:.4f} AND {RA_J2000 + 0.75:.4f} "
        f"AND s_dec BETWEEN {DEC_J2000 - 0.75:.4f} AND {DEC_J2000 + 0.75:.4f} "
        "AND (instrument_name LIKE '%WFCAM%' OR obs_collection LIKE '%UKIDSS%' OR obs_collection LIKE '%WFCAM%')"
    )
    st_o, txt_o = tap_csv(ESO_TAP, adql_obs, note="ESO ivoa.ObsCore WFCAM/UKIDSS reduced check")
    with open(os.path.join(RAW_META, "eso_obscore_wfcam.csv"), "w", encoding="utf-8") as f:
        f.write(txt_o)
    obs_rows = list(csv.DictReader(io.StringIO(txt_o))) if st_o == 200 else []
    summary["eso_obscore_wfcam_count"] = len(obs_rows)
    print(f"\nESO ivoa.ObsCore WFCAM/UKIDSS rows: {len(obs_rows)}", flush=True)

    # 4. Probe ESO ASCII header-only endpoint on one PRAESEPE:2_3:0_1 frame (ZERO PIXELS!)
    sample_dp = "WFCAM.2006-11-19T15:11:38.976"
    r_hdr = guarded_request(
        "GET",
        f"https://archive.eso.org/hdr?DpId={sample_dp}",
        mode="HEADER_ONLY_METADATA",
        note=f"Probe ESO ASCII header-only service for {sample_dp}",
        timeout=30,
    )
    hdr_probe_path = os.path.join(RAW_META, f"hdr_probe_{sample_dp}.txt")
    with open(hdr_probe_path, "w", encoding="utf-8") as f:
        f.write(r_hdr.text)
    summary["eso_hdr_probe"] = {
        "dp_id": sample_dp,
        "status": r_hdr.status_code,
        "bytes": len(r_hdr.content),
        "has_CTYPE1": "CTYPE1" in r_hdr.text,
        "has_FILTER": "FILTER" in r_hdr.text,
        "has_XTENSION": "XTENSION" in r_hdr.text,
        "n_lines": len(r_hdr.text.splitlines()),
    }
    print(f"ESO /hdr probe for {sample_dp}: status={r_hdr.status_code}, bytes={len(r_hdr.content)}, "
          f"CTYPE1={summary['eso_hdr_probe']['has_CTYPE1']}, XTENSION={summary['eso_hdr_probe']['has_XTENSION']}", flush=True)

    # 5. VizieR UKIDSS GCS / LAS / Praesepe catalogs check (metadata & static catalog presence)
    viz_base = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
    for cat_label, source_id in [
        ("UKIDSS_DR9_LAS_II_319", "II/319/las9"),
        ("UKIDSS_DR9_GCS_II_319", "II/319/gcs9"),
        ("UKIDSS_DR8_II_314_gcs8", "II/314/gcs8"),
        ("UKIDSS_DR11_search", "II/319"),
        ("Boudreault2012_Praesepe_UKIDSS", "J/MNRAS/426/3419"),
        ("Lodieu2019_Praesepe", "J/A+A/628/A66"),
    ]:
        try:
            r_v = guarded_request(
                "GET",
                viz_base,
                mode="HEADER_ONLY_METADATA",
                note=f"VizieR cone 10 arcsec {cat_label}",
                params={
                    "-source": source_id,
                    "-c": f"{RA_J2000:.6f} {DEC_J2000:+.6f}",
                    "-c.rs": "10",
                    "-out.max": "20",
                },
                timeout=30,
            )
            data_lines = [ln for ln in r_v.text.splitlines() if ln.strip() and not ln.startswith("#") and not ln.startswith("-")]
            summary["vizier_ukidss_checks"][cat_label] = {
                "status": r_v.status_code,
                "n_lines_noncomment": len(data_lines),
                "preview": data_lines[:6],
            }
            print(f"VizieR {cat_label}: status={r_v.status_code}, lines={len(data_lines)}", flush=True)
        except Exception as e:
            summary["vizier_ukidss_checks"][cat_label] = {"error": str(e)}

    # 6. Probe public WSA (WFCAM Science Archive) endpoints (metadata / public DR11PLUS / GCS availability)
    for label, url in [
        ("wsa_home", "http://wsa.roe.ac.uk/"),
        ("wsa_public_releases", "http://wsa.roe.ac.uk/dboverview.html"),
        ("wsa_sql_form", "http://wsa.roe.ac.uk:8080/wsa/SQL_form.jsp"),
    ]:
        try:
            r_w = guarded_request(
                "GET",
                url,
                mode="HEADER_ONLY_METADATA",
                note=f"WSA public probe {label}",
                timeout=20,
            )
            summary["wsa_public_probes"][label] = {
                "status": r_w.status_code,
                "final_url": r_w.url,
                "bytes": len(r_w.content),
                "has_DR11": "DR11" in r_w.text or "dr11" in r_w.text.lower(),
                "has_GCS": "GCS" in r_w.text,
                "has_login_wall": "login" in r_w.text.lower() and "password" in r_w.text.lower(),
            }
            print(f"WSA probe {label}: status={r_w.status_code} ({len(r_w.content)}B) final={r_w.url}", flush=True)
        except Exception as e:
            summary["wsa_public_probes"][label] = {"error": str(e)}
            print(f"WSA probe {label} error: {e}", flush=True)

    summary["cumulative_network_bytes"] = get_cumulative_network_bytes()
    out_path = os.path.join(RAW_META, "01_header_only_audit_summary.json")
    sha = save_json(out_path, summary)
    print(f"\nSaved {out_path} (sha256={sha}, cum_net={summary['cumulative_network_bytes']} B)", flush=True)


if __name__ == "__main__":
    main()
