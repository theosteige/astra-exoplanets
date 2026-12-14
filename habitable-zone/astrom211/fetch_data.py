#!/usr/bin/env python3
"""
Fetch Gaia DR4 EPOCH_ASTROMETRY and static astrometric catalog/NSS data
for EPIC 211904757 (Gaia DR4 source_id 660995883467817472), local sky
matched controls, and positive NSS binary controls via anonymous CDN
VOParquet HTTP Range queries (DuckDB httpfs).

Strictly adheres to PROTOCOL.md (SHA-256 locked prior to target access):
- EPOCH_ASTROMETRY + static GaiaSource/NSS/SpuriousSignal/AP metadata only
- ZERO images, spectra, RV time series, flux time series, or light curves
- Single-threaded, polite throttling, full provenance & SHA-256 ledger
"""

import datetime
import hashlib
import json
import math
import os
import sys
import time
from pathlib import Path

import duckdb
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import requests

TARGET_SID = 660995883467817472
CDN_BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4"
DATA_DIR = Path("data")
DATA_DIR.mkdir(exist_ok=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def hp12_base4(source_id: int) -> str:
    hp12 = source_id >> 35
    digits = []
    x = hp12
    for _ in range(13):
        digits.append(str(x & 3))
        x >>= 2
    if x > 0:
        while x > 0:
            digits.append(str(x & 3))
            x >>= 2
    return "".join(reversed(digits))


def find_product_files(product_rel: str, addr: str, provenance: list):
    """Fetch _data_file_sizes.txt and _MD5SUM.txt for a product, return matching file URLs + md5."""
    sizes_url = f"{CDN_BASE}/{product_rel}/_data_file_sizes.txt"
    md5_url = f"{CDN_BASE}/{product_rel}/_MD5SUM.txt"
    time.sleep(0.3)
    r_sz = requests.get(sizes_url, timeout=30)
    if r_sz.status_code != 200:
        return [], {}
    md5_map = {}
    time.sleep(0.3)
    r_m5 = requests.get(md5_url, timeout=30)
    if r_m5.status_code == 200:
        for line in r_m5.text.splitlines():
            parts = line.strip().split()
            if len(parts) >= 2:
                md5_map[parts[1].lstrip("./")] = parts[0]

    matched = []
    for line in r_sz.text.splitlines():
        parts = line.strip().split("\t")
        if not parts:
            continue
        rel = parts[0].lstrip("./")
        size = int(parts[1]) if len(parts) > 1 else None
        if "region=" not in rel:
            continue
        reg = rel.split("region=")[1].split("/")[0]
        if addr.startswith(reg):
            url = f"{CDN_BASE}/{product_rel}/{rel}"
            matched.append((url, rel, size, md5_map.get(rel)))
    return matched, md5_map


def main():
    # Verify protocol lock exists
    lock_path = Path("protocol.lock.json")
    assert lock_path.exists(), "protocol.lock.json missing! Must lock protocol before target access."
    lock = json.loads(lock_path.read_text())
    proto_h = sha256_file(Path("PROTOCOL.md"))
    assert proto_h == lock["protocol_sha256"], "PROTOCOL.md hash mismatch vs protocol.lock.json!"
    print(f"Verified protocol lock: {proto_h}")

    addr = hp12_base4(TARGET_SID)
    print(f"Target {TARGET_SID} -> base-4 HEALPix address: {addr}")

    con = duckdb.connect()
    con.execute("SET threads=1;")
    con.execute("INSTALL httpfs; LOAD httpfs;")

    provenance = {
        "fetched_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "protocol_sha256": proto_h,
        "target_source_id": TARGET_SID,
        "target_hp12_base4": addr,
        "upstream_files": [],
        "local_files": {},
        "notes": [],
    }

    # 1. Locate & fetch GaiaSource for target + 60" neighbors + region control pool
    gs_files, _ = find_product_files("GaiaSource", addr, provenance)
    print(f"GaiaSource matching files: {[f[1] for f in gs_files]}")
    assert len(gs_files) > 0, "No GaiaSource file matched target region!"

    target_gs_table = None
    target_gs_url = None
    for url, rel, size, md5 in gs_files:
        time.sleep(0.4)
        df = con.execute(f"SELECT * FROM read_parquet('{url}') WHERE source_id = {TARGET_SID}").to_arrow_table()
        if df.num_rows > 0:
            target_gs_table = df
            target_gs_url = url
            provenance["upstream_files"].append({
                "product": "GaiaSource",
                "url": url,
                "size_bytes": size,
                "upstream_md5": md5,
                "purpose": "target_and_region_static_catalog",
            })
            break

    assert target_gs_table is not None and target_gs_table.num_rows == 1, "Target not found in GaiaSource!"
    t_dict = {k: target_gs_table[k][0].as_py() for k in target_gs_table.column_names}
    print("\n=== TARGET GAIASOURCE SUMMARY ===")
    for k in [
        "source_id", "designation", "ref_epoch", "ra", "ra_error", "dec", "dec_error",
        "parallax", "parallax_error", "parallax_over_error", "pmra", "pmra_error", "pmdec", "pmdec_error",
        "astrometric_params", "astrometric_n_obs_al", "astrometric_n_good_obs_al",
        "astrometric_chi2_al", "astrometric_gof_al", "astrometric_excess_noise", "ruwe",
        "ipd_gof_harmonic_amplitude", "ipd_gof_harmonic_phase", "ipd_frac_multi_peak",
        "ipd_frac_odd_win", "ipd_frac_high_gof", "blended", "unreliable_astrometry",
        "astrometric_matched_transits", "visibility_periods_used",
        "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "bp_rp",
        "nu_eff_used_in_astrometry", "pseudocolour", "pseudocolour_error",
        "tentative_parallax_bias", "astrometry_origin",
        "non_single_star", "has_epoch_astrometry",
    ]:
        if k in t_dict:
            print(f"  {k}: {t_dict[k]}")

    with open(DATA_DIR / "target_gaia_source.json", "w") as f:
        json.dump(t_dict, f, indent=2, default=str)

    ra_t = float(t_dict["ra"])
    dec_t = float(t_dict["dec"])
    g_t = float(t_dict["phot_g_mean_mag"])
    bprp_t = float(t_dict["bp_rp"]) if t_dict["bp_rp"] is not None else 2.5
    ngood_t = int(t_dict["astrometric_n_good_obs_al"])
    cosd = math.cos(math.radians(dec_t))

    # 1b. Nearby Gaia DR4 neighbors within 60 arcsec (for resolved companion / blending check)
    dra_box = 65.0 / 3600.0 / cosd
    ddec_box = 65.0 / 3600.0
    time.sleep(0.4)
    nbr_tbl = con.execute(f"""
        SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error,
               phot_g_mean_mag, bp_rp, ruwe, astrometric_excess_noise, ipd_frac_multi_peak, blended,
               3600.0 * sqrt(power((ra - {ra_t}) * {cosd}, 2) + power(dec - {dec_t}, 2)) AS sep_arcsec
        FROM read_parquet('{target_gs_url}')
        WHERE ra BETWEEN {ra_t - dra_box} AND {ra_t + dra_box}
          AND dec BETWEEN {dec_t - ddec_box} AND {dec_t + ddec_box}
        ORDER BY sep_arcsec ASC
    """).to_arrow_table()
    pq.write_table(nbr_tbl, DATA_DIR / "neighbors_60arcsec.parquet")
    print(f"\nNeighbors within ~65 arcsec in GaiaSource: {nbr_tbl.num_rows} (including target)")
    for i in range(min(10, nbr_tbl.num_rows)):
        row = {k: nbr_tbl[k][i].as_py() for k in nbr_tbl.column_names}
        print(f"  sep={row['sep_arcsec']:.2f}\" sid={row['source_id']} G={row['phot_g_mean_mag']} plx={row['parallax']} pm=({row['pmra']},{row['pmdec']})")

    # 2. Check all Non-single_stars tables + SpuriousSignal + Astrophysical_parameters (static)
    nss_products = [
        "Non-single_stars/NssTwoBodyOrbit",
        "Non-single_stars/NssTwoBodyOrbitSupp",
        "Non-single_stars/NssAccelerationAstro",
        "Non-single_stars/NssAccelerationAstroSupp",
        "Non-single_stars/NssEpochFlags",
        "Non-single_stars/NssMultiplicity",
        "Non-single_stars/NssMasses",
        "Non-single_stars/NssMassesSupp",
        "Non-single_stars/NssResolvedPair",
        "Non-single_stars/NssResolvedPairSupp",
        "Non-single_stars/OpticalPair",
        "Non-single_stars/NssVimFl",
        "SpuriousSignal",
    ]
    nss_target_hits = {}
    nss_region_urls = {}
    for prod in nss_products:
        files, _ = find_product_files(prod, addr, provenance)
        nss_region_urls[prod] = files
        hits = []
        for url, rel, size, md5 in files:
            time.sleep(0.3)
            try:
                cols = [r[0] for r in con.execute(f"DESCRIBE SELECT * FROM read_parquet('{url}')").fetchall()]
                if "source_id" in cols:
                    q = f"SELECT * FROM read_parquet('{url}') WHERE source_id = {TARGET_SID}"
                elif "source_id_1" in cols:
                    q = f"SELECT * FROM read_parquet('{url}') WHERE source_id_1 = {TARGET_SID} OR source_id_2 = {TARGET_SID}"
                else:
                    continue
                res = con.execute(q).to_arrow_table()
                provenance["upstream_files"].append({
                    "product": prod,
                    "url": url,
                    "size_bytes": size,
                    "upstream_md5": md5,
                    "purpose": "target_nss_or_spurious_check",
                    "rows_matched_target": res.num_rows,
                })
                if res.num_rows > 0:
                    for i in range(res.num_rows):
                        hits.append({k: res[k][i].as_py() for k in res.column_names})
            except Exception as e:
                print(f"  WARN checking {prod}: {e}")
        nss_target_hits[prod] = hits
        print(f"NSS/Flag check {prod}: {len(hits)} hit(s)")

    with open(DATA_DIR / "target_nss_checks.json", "w") as f:
        json.dump(nss_target_hits, f, indent=2, default=str)

    # 3. Locate EpochAstrometryGoldenSample files in target's region
    ea_files, _ = find_product_files("Golden_sample/EpochAstrometryGoldenSample", addr, provenance)
    print(f"\nEpochAstrometryGoldenSample matching region files: {len(ea_files)}")
    ea_ranges = []
    target_ea_url = None
    for url, rel, size, md5 in ea_files:
        time.sleep(0.3)
        mn, mx, cnt = con.execute(f"SELECT min(source_id), max(source_id), count(*) FROM read_parquet('{url}')").fetchone()
        ea_ranges.append((url, rel, size, md5, mn, mx, cnt))
        print(f"  {rel}: [{mn}, {mx}] rows={cnt}")
        if mn <= TARGET_SID <= mx:
            target_ea_url = url

    assert target_ea_url is not None, f"Target {TARGET_SID} (G={g_t:.3f}) not found in EpochAstrometryGoldenSample range!"
    time.sleep(0.4)
    target_ea_tbl = con.execute(f"SELECT * FROM read_parquet('{target_ea_url}') WHERE source_id = {TARGET_SID}").to_arrow_table()
    print(f"\nTARGET EPOCH_ASTROMETRY FOUND! Transits={target_ea_tbl.num_rows} from {target_ea_url}")
    assert target_ea_tbl.num_rows > 0, "Target source_id absent from EpochAstrometryGoldenSample!"
    pq.write_table(target_ea_tbl, DATA_DIR / "target_epoch_astrometry.parquet")

    for url, rel, size, md5, mn, mx, cnt in ea_ranges:
        if url == target_ea_url:
            provenance["upstream_files"].append({
                "product": "EpochAstrometryGoldenSample",
                "url": url,
                "size_bytes": size,
                "upstream_md5": md5,
                "purpose": "target_epoch_astrometry",
                "source_id_min": mn,
                "source_id_max": mx,
                "rows_matched_target": target_ea_tbl.num_rows,
            })

    # 4. Select blinded local matched field controls (nearest 20 + clean single-star pool)
    # Use the EXACT SAME GaiaSource region file so sky cadence matches target!
    # Also fetch NSS source_ids in this region so clean controls are strictly NSS-free.
    nss_tbo_sids = set()
    nss_acc_sids = set()
    for url, rel, size, md5 in nss_region_urls.get("Non-single_stars/NssTwoBodyOrbit", []):
        time.sleep(0.3)
        sids = con.execute(f"SELECT source_id FROM read_parquet('{url}')").fetchall()
        nss_tbo_sids.update(r[0] for r in sids)
    for url, rel, size, md5 in nss_region_urls.get("Non-single_stars/NssAccelerationAstro", []):
        time.sleep(0.3)
        sids = con.execute(f"SELECT source_id FROM read_parquet('{url}')").fetchall()
        nss_acc_sids.update(r[0] for r in sids)
    all_nss_sids = nss_tbo_sids | nss_acc_sids
    print(f"\nRegion NSS counts: TwoBodyOrbit={len(nss_tbo_sids)}, AccelerationAstro={len(nss_acc_sids)}")

    # Pull matched field candidates from GaiaSource (G < 15.95 so guaranteed in GoldenSample)
    g_lo = max(10.0, g_t - 0.5)
    g_hi = min(15.95, g_t + 0.5)
    c_lo = bprp_t - 0.4
    c_hi = bprp_t + 0.4
    min_ngood = int(0.7 * ngood_t)
    time.sleep(0.4)
    cand_tbl = con.execute(f"""
        SELECT *,
               sqrt(power((ra - {ra_t}) * {cosd}, 2) + power(dec - {dec_t}, 2)) AS sep_deg
        FROM read_parquet('{target_gs_url}')
        WHERE source_id != {TARGET_SID}
          AND phot_g_mean_mag BETWEEN {g_lo} AND {g_hi}
          AND bp_rp BETWEEN {c_lo} AND {c_hi}
          AND astrometric_n_good_obs_al >= {min_ngood}
          AND sqrt(power((ra - {ra_t}) * {cosd}, 2) + power(dec - {dec_t}, 2)) < 5.0
        ORDER BY sep_deg ASC
        LIMIT 80
    """).to_arrow_table()
    print(f"Matched local field control pool (dG<=0.5, dCol<=0.4, sep<5deg): {cand_tbl.num_rows}")

    if cand_tbl.num_rows < 35:
        # Pre-committed symmetric widening per PROTOCOL.md
        g_lo = max(10.0, g_t - 0.75)
        g_hi = min(15.95, g_t + 0.75)
        c_lo = bprp_t - 0.6
        c_hi = bprp_t + 0.6
        time.sleep(0.4)
        cand_tbl = con.execute(f"""
            SELECT *,
                   sqrt(power((ra - {ra_t}) * {cosd}, 2) + power(dec - {dec_t}, 2)) AS sep_deg
            FROM read_parquet('{target_gs_url}')
            WHERE source_id != {TARGET_SID}
              AND phot_g_mean_mag BETWEEN {g_lo} AND {g_hi}
              AND bp_rp BETWEEN {c_lo} AND {c_hi}
              AND astrometric_n_good_obs_al >= {min_ngood}
              AND sqrt(power((ra - {ra_t}) * {cosd}, 2) + power(dec - {dec_t}, 2)) < 5.0
            ORDER BY sep_deg ASC
            LIMIT 80
        """).to_arrow_table()
        print(f"Widened local field control pool (dG<=0.75, dCol<=0.6): {cand_tbl.num_rows}")

    # Deterministically take nearest 20 as unbiased field controls, plus ensure >=15 clean single-star controls
    cand_rows = [{k: cand_tbl[k][i].as_py() for k in cand_tbl.column_names} for i in range(cand_tbl.num_rows)]
    field_20 = cand_rows[:20]
    def is_clean(r):
        ruwe = r["ruwe"]
        ex = r["astrometric_excess_noise"]
        mp = r["ipd_frac_multi_peak"]
        sid = r["source_id"]
        return (
            ruwe is not None and 0.85 <= ruwe <= 1.15
            and (ex is not None and ex == 0.0)
            and (mp is not None and mp == 0)
            and (sid not in all_nss_sids)
        )
    clean_in_20 = [r for r in field_20 if is_clean(r)]
    extra_clean = []
    if len(clean_in_20) < 15:
        for r in cand_rows[20:]:
            if is_clean(r):
                extra_clean.append(r)
                if len(clean_in_20) + len(extra_clean) >= 18:
                    break
    selected_controls = field_20 + extra_clean
    control_meta = []
    for idx, r in enumerate(selected_controls):
        control_meta.append({
            "source_id": r["source_id"],
            "role": "field_matched_20" if idx < 20 else "extra_clean_cal",
            "is_clean_single": is_clean(r),
            "in_nss": r["source_id"] in all_nss_sids,
            "sep_deg": r["sep_deg"],
            "phot_g_mean_mag": r["phot_g_mean_mag"],
            "bp_rp": r["bp_rp"],
            "parallax": r["parallax"],
            "ruwe": r["ruwe"],
            "astrometric_excess_noise": r["astrometric_excess_noise"],
            "astrometric_params": r["astrometric_params"],
            "astrometric_n_good_obs_al": r["astrometric_n_good_obs_al"],
            "astrometric_chi2_al": r["astrometric_chi2_al"],
            "ipd_gof_harmonic_amplitude": r["ipd_gof_harmonic_amplitude"],
            "ipd_frac_multi_peak": r["ipd_frac_multi_peak"],
        })
    print(f"Selected {len(field_20)} field controls ({len(clean_in_20)} clean) + {len(extra_clean)} extra clean controls.")

    # 5. Select >= 3 positive NSS binary controls in the same region with G in [13.0, 15.9]
    pos_tbo_url = nss_region_urls["Non-single_stars/NssTwoBodyOrbit"][0][0]
    time.sleep(0.4)
    pos_cands = con.sql(f"""
        SELECT n.source_id, n.solution_type, n.period, n.period_error,
               n.eccentricity, n.semi_major_axis, n.inclination, n.arg_periastron, n.pos_ascending_node,
               n.a_thiele_innes, n.b_thiele_innes, n.f_thiele_innes, n.g_thiele_innes,
               n.t_periastron, n.significance, n.gof,
               g.phot_g_mean_mag, g.bp_rp, g.parallax, g.ruwe, g.astrometric_params,
               g.astrometric_n_good_obs_al, g.ra, g.dec
        FROM read_parquet('{pos_tbo_url}') n
        JOIN read_parquet('{target_gs_url}') g USING (source_id)
        WHERE g.phot_g_mean_mag BETWEEN 13.0 AND 15.85
          AND n.solution_type LIKE 'Orbital%'
          AND n.period BETWEEN 30.0 AND 1800.0
          AND n.significance > 15.0
        ORDER BY n.period ASC
    """).to_arrow_table()
    print(f"Positive NSS Orbital control candidates (G 13-15.85, P 30-1800d): {pos_cands.num_rows}")
    pos_rows = [{k: pos_cands[k][i].as_py() for k in pos_cands.column_names} for i in range(pos_cands.num_rows)]
    # Deterministically pick 3 spanning short (~50-200d), medium (~200-600d), long (~600-1500d)
    pos_selected = []
    for p_lo, p_hi in [(30, 200), (200, 600), (600, 1800)]:
        sub = [r for r in pos_rows if p_lo <= r["period"] < p_hi]
        if sub:
            # pick median significance or first
            pos_selected.append(sub[len(sub)//2])
    # Also pick 1 NssAccelerationAstro positive control if available
    pos_acc_selected = []
    if nss_region_urls.get("Non-single_stars/NssAccelerationAstro"):
        pos_acc_url = nss_region_urls["Non-single_stars/NssAccelerationAstro"][0][0]
        time.sleep(0.4)
        acc_cands = con.sql(f"""
            SELECT n.source_id, n.solution_type, n.acceleration_ra, n.acceleration_ra_error,
                   n.acceleration_dec, n.acceleration_dec_error, n.significance,
                   g.phot_g_mean_mag, g.bp_rp, g.parallax, g.ruwe, g.astrometric_params,
                   g.astrometric_n_good_obs_al, g.ra, g.dec
            FROM read_parquet('{pos_acc_url}') n
            JOIN read_parquet('{target_gs_url}') g USING (source_id)
            WHERE g.phot_g_mean_mag BETWEEN 13.5 AND 15.85
              AND n.solution_type = 'Acceleration7'
              AND n.significance > 10.0
            ORDER BY n.significance DESC
            LIMIT 5
        """).to_arrow_table()
        if acc_cands.num_rows > 0:
            pos_acc_selected.append({k: acc_cands[k][0].as_py() for k in acc_cands.column_names})
            print(f"Selected 1 positive Acceleration7 control: sid={pos_acc_selected[0]['source_id']}, sig={pos_acc_selected[0]['significance']:.1f}")

    for r in pos_selected:
        print(f"  Positive Orbital control: sid={r['source_id']} type={r['solution_type']} P={r['period']:.2f}d e={r['eccentricity']:.3f} G={r['phot_g_mean_mag']:.2f} sig={r['significance']:.1f}")

    # Save control static catalogs
    with open(DATA_DIR / "control_catalog.json", "w") as f:
        json.dump({
            "field_and_clean_controls": control_meta,
            "positive_orbital_controls": pos_selected,
            "positive_accel_controls": pos_acc_selected,
        }, f, indent=2, default=str)

    # Save full GaiaSource rows for all controls (field + positive)
    all_ctrl_sids = sorted(set(
        [r["source_id"] for r in control_meta]
        + [r["source_id"] for r in pos_selected]
        + [r["source_id"] for r in pos_acc_selected]
    ))
    sid_list_sql = ",".join(str(s) for s in all_ctrl_sids)
    time.sleep(0.4)
    ctrl_gs_tbl = con.execute(f"SELECT * FROM read_parquet('{target_gs_url}') WHERE source_id IN ({sid_list_sql})").to_arrow_table()
    pq.write_table(ctrl_gs_tbl, DATA_DIR / "controls_gaia_source.parquet")

    # 6. Fetch EpochAstrometryGoldenSample for all controls (routing each sid to its exact parquet shard!)
    ea_tables = []
    for url, rel, size, md5, mn, mx, cnt in ea_ranges:
        sids_in_shard = [s for s in all_ctrl_sids if mn <= s <= mx]
        if not sids_in_shard:
            continue
        time.sleep(0.4)
        s_sql = ",".join(str(s) for s in sids_in_shard)
        tbl = con.execute(f"SELECT * FROM read_parquet('{url}') WHERE source_id IN ({s_sql})").to_arrow_table()
        print(f"  Fetched {tbl.num_rows} EA rows for {len(sids_in_shard)} controls from {rel}")
        if tbl.num_rows > 0:
            ea_tables.append(tbl)
        provenance["upstream_files"].append({
            "product": "EpochAstrometryGoldenSample",
            "url": url,
            "size_bytes": size,
            "upstream_md5": md5,
            "purpose": "control_epoch_astrometry",
            "n_control_sids": len(sids_in_shard),
            "rows_fetched": tbl.num_rows,
        })

    if ea_tables:
        ctrl_ea_tbl = pa.concat_tables(ea_tables)
        pq.write_table(ctrl_ea_tbl, DATA_DIR / "controls_epoch_astrometry.parquet")
        got_sids = set(ctrl_ea_tbl["source_id"].to_pylist())
        print(f"Total control EA rows={ctrl_ea_tbl.num_rows} covering {len(got_sids)}/{len(all_ctrl_sids)} controls.")

    # Record SHA-256 of all local files in data/
    for p in sorted(DATA_DIR.glob("*")):
        if p.is_file():
            provenance["local_files"][str(p)] = {
                "size_bytes": p.stat().st_size,
                "sha256": sha256_file(p),
            }
    with open("provenance.json", "w") as f:
        json.dump(provenance, f, indent=2)
    print("\nSaved provenance.json cleanly!")


if __name__ == "__main__":
    main()
