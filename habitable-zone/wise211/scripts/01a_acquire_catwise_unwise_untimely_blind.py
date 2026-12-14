#!/usr/bin/env python3
"""
Step 1a (BLIND CONTROL-ONLY ACQUISITION):
Acquire public IRSA CatWISE2020, unWISE_2019 (W1 & W2 separately), and
official IRSA unTimely (neo7, W1 & W2 separately per epoch) for local controls
ONLY, with strict server-side target exclusion (|dRA|>32.4" OR |dDec|>32.4")
and physically target-free S3 partition (healpix_k5=1171) for unTimely.

ZERO target WISE astrometry is queried or downloaded by this script.
"""
import os
import sys
import io
import json
import time
import hashlib
import datetime
import numpy as np
import pandas as pd
import requests
import duckdb
from scipy.spatial import cKDTree

# --- Constants (Target static Gaia DR4 ONLY, read-only from ./astrom211) ---
TARGET_SOURCE_ID = 660995883467817472
TARGET_RA = 130.14671082072243
TARGET_DEC = 18.796492301973693
NEIGHBOR16_SOURCE_ID = 660995879171405952
NEIGHBOR16_RA = 130.148557
NEIGHBOR16_DEC = 18.792380

TARGET_EXCL_DEG = 0.009  # 32.4 arcsec half-box exclusion on IRSA server
MIN_SAFE_SEP_ARCSEC = 25.0  # hard post-query assertion for control catalogs
TARGET_K5 = 1174
BLIND_K5 = 1171  # physically separate S3 partition containing 630 same-field 30' stars

IRSA_TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
UNTIMELY_K5_1171_URL = (
    "https://nasa-irsa-wise.s3.us-west-2.amazonaws.com/"
    "unwise/neo7/catalogs/time_domain/healpix_k5/"
    "unwise-neo7-time_domain-healpix_k5.parquet/"
    "healpix_k0=1/healpix_k5=1171/part0.snappy.parquet"
)

NET_LOG = []
LAST_REQ_TIME = 0.0
MIN_INTERVAL = 0.85  # <= 1.18 req/s (strictly <= 1.4 req/s)


def rate_limit():
    global LAST_REQ_TIME
    dt = time.time() - LAST_REQ_TIME
    if dt < MIN_INTERVAL:
        time.sleep(MIN_INTERVAL - dt)
    LAST_REQ_TIME = time.time()


def tap_csv(query: str, label: str, timeout: int = 90) -> pd.DataFrame:
    rate_limit()
    t0 = time.time()
    r = requests.get(IRSA_TAP, params={"QUERY": query, "FORMAT": "csv"}, timeout=timeout)
    dt = time.time() - t0
    r.raise_for_status()
    if r.text.lstrip().startswith("<?xml"):
        raise RuntimeError(f"IRSA TAP error for {label}: {r.text[:500]}")
    NET_LOG.append({
        "utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "label": label,
        "endpoint": IRSA_TAP,
        "status": r.status_code,
        "bytes": len(r.content),
        "elapsed_s": round(dt, 3),
        "query_sha256": hashlib.sha256(query.encode()).hexdigest()[:16],
    })
    return pd.read_csv(io.StringIO(r.text))


def xy2pix_nest(ix, iy):
    res = np.zeros_like(ix, dtype=np.int64)
    for b in range(16):
        res |= ((ix >> b) & 1) << (2 * b)
        res |= ((iy >> b) & 1) << (2 * b + 1)
    return res


def radec_to_healpix_nest(ra_deg, dec_deg, nside=32):
    ra = np.deg2rad(np.atleast_1d(ra_deg) % 360.0)
    dec = np.deg2rad(np.atleast_1d(dec_deg))
    z = np.sin(dec)
    za = np.abs(z)
    tt = ra / (np.pi / 2.0)
    face = np.zeros(len(ra), dtype=np.int64)
    ix = np.zeros(len(ra), dtype=np.int64)
    iy = np.zeros(len(ra), dtype=np.int64)
    eq = za <= 2.0 / 3.0
    if np.any(eq):
        temp1 = nside * (0.5 + tt[eq])
        temp2 = nside * z[eq] * 0.75
        jp = np.floor(temp1 - temp2).astype(np.int64)
        jm = np.floor(temp1 + temp2).astype(np.int64)
        ifp = jp // nside
        ifm = jm // nside
        face[eq] = np.where(ifp == ifm, (ifp | 4), np.where(ifp < ifm, ifp, ifm + 8))
        ix[eq] = jm & (nside - 1)
        iy[eq] = nside - (jp & (nside - 1)) - 1
    pol = ~eq
    if np.any(pol):
        ntt = np.minimum(np.floor(tt[pol]).astype(np.int64), 3)
        tp = tt[pol] - ntt
        tmp = nside * np.sqrt(3.0 * (1.0 - za[pol]))
        jp = np.minimum(np.floor(tp * tmp).astype(np.int64), nside - 1)
        jm = np.minimum(np.floor((1.0 - tp) * tmp).astype(np.int64), nside - 1)
        zp = z[pol] > 0
        face[pol] = np.where(zp, ntt, ntt + 8)
        ix[pol] = np.where(zp, nside - jm - 1, jp)
        iy[pol] = np.where(zp, nside - jp - 1, jm)
    return (face << (2 * int(np.log2(nside)))) + xy2pix_nest(ix, iy)


def sep_from_target_arcsec(ra_deg, dec_deg):
    cosd = np.cos(np.deg2rad(TARGET_DEC))
    return np.hypot((np.asarray(ra_deg) - TARGET_RA) * cosd, np.asarray(dec_deg) - TARGET_DEC) * 3600.0


def assert_blind(df, ra_col="ra", dec_col="dec", min_sep=MIN_SAFE_SEP_ARCSEC, label=""):
    if len(df) == 0:
        return
    s = sep_from_target_arcsec(df[ra_col].values, df[dec_col].values)
    m = float(np.nanmin(s))
    if m < min_sep:
        raise AssertionError(f"BLINDING VIOLATION in {label}: min sep from target = {m:.2f}\" < {min_sep}\"!")
    print(f"  [BLIND OK] {label}: {len(df)} rows, min sep from target = {m:.2f}\"")


def build_master_gaia_controls():
    print("=== 1. Building master local Gaia DR4 static control table (read-only inputs) ===")
    g30 = pd.read_parquet("./long211/data/gaia_dr4_field_30arcmin.parquet")
    with open("./long211/data/field_nss_flags.json") as f:
        fnss = json.load(f)
    nss_ids = set(int(x) for x in fnss.get("nss_source_ids", []))

    gc = pd.read_parquet("./astrom211/data/controls_gaia_source.parquet")
    with open("./astrom211/data/control_catalog.json") as f:
        ac = json.load(f)
    astrom_clean_ids = set(
        int(x["source_id"]) for x in ac.get("field_and_clean_controls", []) if x.get("is_clean_single", False)
    )
    astrom_all_ids = set(int(x["source_id"]) for x in ac.get("field_and_clean_controls", []))
    astrom_pos_ids = set(int(x["source_id"]) for x in ac.get("positive_orbital_controls", []))

    # Compute nearest Gaia neighbor inside 30' catalog before dropping target
    cosd = np.cos(np.deg2rad(TARGET_DEC))
    xy30 = np.column_stack([g30["ra"].values * cosd, g30["dec"].values]) * 3600.0
    tree = cKDTree(xy30)
    dists, idxs = tree.query(xy30, k=2)
    g30["nn_gaia_arcsec"] = dists[:, 1]
    g30["nn_gaia_G"] = g30["phot_g_mean_mag"].values[idxs[:, 1]]
    g30["nn_gaia_sid"] = g30["source_id"].values[idxs[:, 1]]
    g30["in_field30"] = True

    # Combine with astrom211 controls not already in g30
    keep_cols = [
        "source_id", "ref_epoch", "ra", "ra_error", "dec", "dec_error",
        "parallax", "parallax_error", "pmra", "pmra_error", "pmdec", "pmdec_error",
        "ra_dec_corr", "ra_pmra_corr", "ra_pmdec_corr", "dec_pmra_corr", "dec_pmdec_corr",
        "pmra_pmdec_corr", "ruwe", "astrometric_excess_noise", "ipd_frac_multi_peak",
        "unreliable_astrometry", "blended", "phot_g_mean_mag", "phot_bp_mean_mag",
        "phot_rp_mean_mag", "bp_rp", "radial_velocity"
    ]
    g30_sub = g30[[c for c in keep_cols if c in g30.columns] + ["nn_gaia_arcsec", "nn_gaia_G", "nn_gaia_sid", "in_field30"]].copy()
    extra = gc[~gc["source_id"].isin(g30["source_id"])].copy()
    extra = extra[[c for c in keep_cols if c in extra.columns]].copy()
    extra["nn_gaia_arcsec"] = np.nan
    extra["nn_gaia_G"] = np.nan
    extra["nn_gaia_sid"] = -1
    extra["in_field30"] = False

    master = pd.concat([g30_sub, extra], ignore_index=True)
    # Remove target strictly!
    master = master[master["source_id"] != TARGET_SOURCE_ID].copy()
    master["k5"] = radec_to_healpix_nest(master["ra"].values, master["dec"].values, nside=32)
    master["sep_tgt_arcsec"] = sep_from_target_arcsec(master["ra"].values, master["dec"].values)
    master["pm_tot"] = np.hypot(master["pmra"].fillna(0.0), master["pmdec"].fillna(0.0))
    master["is_nss"] = master["source_id"].isin(nss_ids)
    master["is_astrom211_ctrl"] = master["source_id"].isin(astrom_all_ids)
    master["is_astrom211_clean"] = master["source_id"].isin(astrom_clean_ids)
    master["is_astrom211_pos"] = master["source_id"].isin(astrom_pos_ids)
    master["is_neighbor16"] = master["source_id"] == NEIGHBOR16_SOURCE_ID

    # Clean single star flag (strictly Gaia static quality only)
    master["gaia_clean_single"] = (
        (master["ruwe"] < 1.25) &
        (master["astrometric_excess_noise"].fillna(0.0) == 0.0) &
        (master["ipd_frac_multi_peak"].fillna(0.0) == 0.0) &
        (~master["unreliable_astrometry"].fillna(False)) &
        (~master["blended"].fillna(False)) &
        (~master["is_nss"]) &
        (master["pmra"].notna()) &
        (master["pmdec"].notna()) &
        (master["parallax"].notna()) &
        (~master["is_astrom211_pos"])
    )

    out_path = "./wise211/data/gaia_dr4_controls_master.parquet"
    master.to_parquet(out_path, index=False)
    print(f"  Saved {out_path}: {len(master)} non-target stars (k5=1171: {(master['k5']==1171).sum()}, k5=1174: {(master['k5']==1174).sum()}, other k5: {(~master['k5'].isin([1171,1174])).sum()})")
    return master


def fetch_catwise_and_unwise_blind(master: pd.DataFrame):
    print("\n=== 2. Fetching CatWISE2020 & unWISE_2019 via IRSA TAP (server-excluded target) ===")
    excl = f"(ABS(ra - {TARGET_RA:.8f}) > {TARGET_EXCL_DEG} OR ABS(dec - {TARGET_DEC:.8f}) > {TARGET_EXCL_DEG})"

    # 2a. CatWISE2020 within 31 arcmin of target (excl 32.4" box on server)
    cw_cols = (
        "source_name,source_id,ra,dec,sigra,sigdec,sigradec,"
        "ra_pm,dec_pm,sigra_pm,sigdec_pm,sigradec_pm,"
        "pmra,pmdec,sigpmra,sigpmdec,par_pm,par_pmsig,"
        "w1mpro,w1sigmpro,w1snr,w1rchi2,w2mpro,w2sigmpro,w2snr,w2rchi2,rchi2,"
        "w1mpro_pm,w1sigmpro_pm,w2mpro_pm,w2sigmpro_pm,rchi2_pm,"
        "w1mjdmin,w1mjdmax,w1mjdmean,w2mjdmin,w2mjdmax,w2mjdmean,meanobsmjd,"
        "nb,na,w1sat,w2sat,ab_flags,cc_flags,pmcode,chi2pmra,chi2pmdec,w1cov,w2cov"
    )
    cw_field_path = "./wise211/data/catwise2020_field30_blind.parquet"
    if not os.path.exists(cw_field_path):
        q_cw = (
            f"SELECT {cw_cols} FROM catwise_2020 "
            f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {TARGET_RA:.8f}, {TARGET_DEC:.8f}, 0.52)) = 1 "
            f"AND {excl} AND w1mpro < 16.5"
        )
        df_cw = tap_csv(q_cw, "catwise_2020_field30_blind")
        assert_blind(df_cw, "ra", "dec", label="catwise_2020_field30_blind")
        df_cw.to_parquet(cw_field_path, index=False)
    else:
        print(f"  [CACHED] {cw_field_path}")

    # 2b. unWISE_2019 within 31 arcmin (W1 & W2 SEPARATE ra_1/dec_1 and ra_2/dec_2!)
    uw_cols = (
        "unwise_objid,coadd_id,ra,dec,ra_1,dec_1,ra_2,dec_2,"
        "x_1,y_1,x_2,y_2,dx_1,dy_1,dx_2,dy_2,"
        "flux_1,dflux_1,flux_2,dflux_2,qf_1,qf_2,rchi2_1,rchi2_2,"
        "fracflux_1,fracflux_2,fwhm_1,fwhm_2,spread_model_1,spread_model_2,"
        "nm_1,nm_2,primary_1,primary_2,flags_unwise_1,flags_unwise_2,flags_info_1,flags_info_2"
    )
    uw_field_path = "./wise211/data/unwise2019_field30_blind.parquet"
    if not os.path.exists(uw_field_path):
        q_uw = (
            f"SELECT {uw_cols} FROM unwise_2019 "
            f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {TARGET_RA:.8f}, {TARGET_DEC:.8f}, 0.52)) = 1 "
            f"AND {excl} AND (flux_1 > 200 OR flux_2 > 200)"
        )
        df_uw = tap_csv(q_uw, "unwise_2019_field30_blind")
        assert_blind(df_uw, "ra", "dec", label="unwise_2019_field30_blind")
        df_uw.to_parquet(uw_field_path, index=False)
    else:
        print(f"  [CACHED] {uw_field_path}")

    # 2c. Also fetch CatWISE2020 & unWISE_2019 for the astrom211 local M-dwarf controls outside 30'
    if not (os.path.exists("./wise211/data/catwise2020_ext_astrom211_blind.parquet") and os.path.exists("./wise211/data/unwise2019_ext_astrom211_blind.parquet")):
        ext_ctrl = master[(~master["in_field30"]) & (master["sep_tgt_arcsec"] > 1800.0)].copy()
        print(f"  Fetching CatWISE2020 & unWISE_2019 for {len(ext_ctrl)} astrom211 M-dwarf controls (>30' from target)...")
        cw_ext_list, uw_ext_list = [], []
        for r in ext_ctrl.itertuples():
            cond = f"CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {r.ra:.6f}, {r.dec:.6f}, 0.0025)) = 1"
            dfc = tap_csv(f"SELECT {cw_cols} FROM catwise_2020 WHERE {cond} AND {excl}", f"catwise_ext_{r.source_id}")
            if len(dfc) > 0:
                dfc["gaia_query_sid"] = int(r.source_id)
                cw_ext_list.append(dfc)
            dfu = tap_csv(f"SELECT {uw_cols} FROM unwise_2019 WHERE {cond} AND {excl}", f"unwise_ext_{r.source_id}")
            if len(dfu) > 0:
                dfu["gaia_query_sid"] = int(r.source_id)
                uw_ext_list.append(dfu)
        if cw_ext_list:
            df_cwe = pd.concat(cw_ext_list, ignore_index=True)
            assert_blind(df_cwe, "ra", "dec", label="catwise_ext_astrom211_blind")
            df_cwe.to_parquet("./wise211/data/catwise2020_ext_astrom211_blind.parquet", index=False)
        if uw_ext_list:
            df_uwe = pd.concat(uw_ext_list, ignore_index=True)
            assert_blind(df_uwe, "ra", "dec", label="unwise_ext_astrom211_blind")
            df_uwe.to_parquet("./wise211/data/unwise2019_ext_astrom211_blind.parquet", index=False)
    else:
        print("  [CACHED] ext_astrom211_blind parquets")

    # 2d. Static photometry/position of the 16" SE neighbor ONLY (4" cone around neighbor, >12" from target!)
    if not os.path.exists("./wise211/data/neighbor16_catwise2020.parquet"):
        q_nb_cw = (
            f"SELECT {cw_cols} FROM catwise_2020 "
            f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {NEIGHBOR16_RA:.6f}, {NEIGHBOR16_DEC:.6f}, 0.0011)) = 1"
        )
        df_nb_cw = tap_csv(q_nb_cw, "neighbor16_catwise2020")
        assert_blind(df_nb_cw, "ra", "dec", min_sep=12.0, label="neighbor16_catwise2020")
        df_nb_cw.to_parquet("./wise211/data/neighbor16_catwise2020.parquet", index=False)

    if not os.path.exists("./wise211/data/neighbor16_unwise2019.parquet"):
        q_nb_uw = (
            f"SELECT {uw_cols} FROM unwise_2019 "
            f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {NEIGHBOR16_RA:.6f}, {NEIGHBOR16_DEC:.6f}, 0.0011)) = 1"
        )
        df_nb_uw = tap_csv(q_nb_uw, "neighbor16_unwise2019")
        assert_blind(df_nb_uw, "ra", "dec", min_sep=12.0, label="neighbor16_unwise2019")
        df_nb_uw.to_parquet("./wise211/data/neighbor16_unwise2019.parquet", index=False)


def fetch_untimely_k5_1171_blind(master: pd.DataFrame):
    print("\n=== 3. Fetching Official IRSA unTimely (neo7) from TARGET-FREE partition healpix_k5=1171 ===")
    # Select all master stars in k5=1171 with G < 17.5 (plus any astrom211 controls in k5=1171)
    m1171 = master[(master["k5"] == BLIND_K5) & ((master["phot_g_mean_mag"] < 17.5) | (master["is_astrom211_ctrl"]))].copy()
    assert_blind(m1171, "ra", "dec", min_sep=MIN_SAFE_SEP_ARCSEC, label="k5_1171_gaia_targets")
    print(f"  Matching {len(m1171)} Gaia DR4 controls in target-free k5=1171 against S3 unTimely Parquet...")

    con = duckdb.connect()
    con.execute("INSTALL httpfs; LOAD httpfs;")
    con.execute("SET threads=1;")
    con.execute("SET memory_limit='650MB';")

    # Register control star positions (with generous 5" box to capture PM up to 500 mas/yr over 10 yr)
    stars_df = m1171[["source_id", "ra", "dec"]].copy()
    con.register("ctrl_stars", stars_df)

    # Read ONLY needed columns via HTTP Range reads; join spatially in DuckDB
    # Bounding box of m1171 for fast filter pushdown
    ra_min, ra_max = float(stars_df["ra"].min()) - 0.003, float(stars_df["ra"].max()) + 0.003
    dec_min, dec_max = float(stars_df["dec"].min()) - 0.003, float(stars_df["dec"].max()) + 0.003
    tol = 0.0018  # ~6.5 arcsec

    t0 = time.time()
    q = f"""
    WITH ut AS (
        SELECT
            ra, dec, x, y, dx, dy,
            flux, dflux, qf, rchi2, fracflux, fwhm, spread_model,
            CAST(coadd_id AS VARCHAR) AS coadd_id, band, "primary" AS is_primary, flags_unwise, flags_info,
            EPOCH, FORWARD, MJDMIN, MJDMAX, MJDMEAN
        FROM read_parquet('{UNTIMELY_K5_1171_URL}')
        WHERE ra BETWEEN {ra_min:.6f} AND {ra_max:.6f}
          AND dec BETWEEN {dec_min:.6f} AND {dec_max:.6f}
          AND flux > 50.0
    )
    SELECT
        s.source_id,
        ut.*
    FROM ctrl_stars s
    JOIN ut
      ON ABS(ut.ra - s.ra) < {tol}
     AND ABS(ut.dec - s.dec) < {tol}
    """
    df_ut = con.execute(q).df()
    dt = time.time() - t0
    con.close()

    assert_blind(df_ut, "ra", "dec", min_sep=MIN_SAFE_SEP_ARCSEC, label="untimely_k5_1171_blind")
    out_path = "./wise211/data/untimely_neo7_k5_1171_blind.parquet"
    df_ut.to_parquet(out_path, index=False)
    print(f"  Saved {out_path}: {len(df_ut)} epoch detections across {df_ut['source_id'].nunique()} stars in {dt:.1f}s")
    print(f"  Bands: {df_ut['band'].value_counts().to_dict()}, Epochs: {sorted(df_ut['EPOCH'].unique().tolist())}")
    print(f"  coadd_ids: {df_ut['coadd_id'].value_counts().to_dict()}")

    NET_LOG.append({
        "utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "label": "untimely_neo7_k5_1171_blind",
        "endpoint": UNTIMELY_K5_1171_URL,
        "status": 200,
        "bytes_est_parquet_file": 198650000,
        "rows_returned": int(len(df_ut)),
        "elapsed_s": round(dt, 3),
    })


def main():
    os.makedirs("./wise211/data", exist_ok=True)
    os.makedirs("./wise211/raw_meta", exist_ok=True)
    master = build_master_gaia_controls()
    fetch_catwise_and_unwise_blind(master)
    fetch_untimely_k5_1171_blind(master)

    with open("./wise211/raw_meta/network_log_step1a.json", "w") as f:
        json.dump(NET_LOG, f, indent=2)
    print("\nStep 1a complete! Network log written to ./wise211/raw_meta/network_log_step1a.json")


if __name__ == "__main__":
    main()
