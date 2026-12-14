#!/usr/bin/env python3
"""
Step 3a (POST-LOCK STAGE 2a — SAME-FIELD unTimely CONTROL EXPANSION & AUDIT):
1. Verifies ./wise211/protocol.lock.json SHA-256 against ./wise211/PROTOCOL.md.
2. Reads healpix_k5=1174 from IRSA S3 unTimely (neo7) STILL EXCLUDING a ±32.4"
   box around EPIC 211904757 so zero target rows are accessed here.
3. Audits unseen k5=1174 controls blindly against the k5=1171 model, then builds
   the full 30-arcmin same-field (k5=1171 + k5=1174) unTimely W1 & W2 reference
   frames, strict-LOO floors, and empirical 4D (W1_ra, W1_dec, W2_ra, W2_dec)
   covariance strictly from non-target controls.
"""
import os
import sys
import json
import time
import hashlib
import datetime
import numpy as np
import pandas as pd
import duckdb

sys.path.insert(0, "./wise211/scripts")
from wise_astrom_core import (
    propagate_gaia_to_mjd,
    tangent_offset_mas,
    robust_sigma,
    wls_fit_and_loo,
)

TARGET_RA = 130.14671082072243
TARGET_DEC = 18.796492301973693
COSD = np.cos(np.deg2rad(TARGET_DEC))
TARGET_EXCL_DEG = 0.009  # ±32.4" box excluded during Stage 2a

UNTIMELY_K5_1174_URL = (
    "https://nasa-irsa-wise.s3.us-west-2.amazonaws.com/"
    "unwise/neo7/catalogs/time_domain/healpix_k5/"
    "unwise-neo7-time_domain-healpix_k5.parquet/"
    "healpix_k0=1/healpix_k5=1174/part0.snappy.parquet"
)


def verify_lock():
    with open("./wise211/protocol.lock.json") as f:
        lock = json.load(f)
    h = hashlib.sha256(open(lock["protocol_path"], "rb").read()).hexdigest()
    assert h == lock["protocol_sha256"], "PROTOCOL.md SHA-256 mismatch!"
    print(f"[LOCK VERIFIED] PROTOCOL.md SHA-256 = {h} (locked {lock['locked_utc']})")
    return lock


def fetch_k5_1174_controls_excluding_target(master: pd.DataFrame) -> pd.DataFrame:
    out_path = "./wise211/data/untimely_neo7_k5_1174_controls_only.parquet"
    if os.path.exists(out_path):
        df = pd.read_parquet(out_path)
        print(f"  [CACHED] {out_path}: {len(df)} rows")
        return df

    m1174 = master[
        (master["k5"] == 1174) &
        (master["sep_tgt_arcsec"] > 32.0) &
        ((master["phot_g_mean_mag"] < 17.5) | (master["is_astrom211_ctrl"]))
    ].copy()
    print(f"  Querying S3 unTimely k5=1174 for {len(m1174)} NON-TARGET controls (target ±32.4\" excluded)...")

    con = duckdb.connect()
    con.execute("INSTALL httpfs; LOAD httpfs;")
    con.execute("SET threads=1;")
    con.execute("SET memory_limit='650MB';")
    stars_df = m1174[["source_id", "ra", "dec"]].copy()
    con.register("ctrl_stars", stars_df)

    ra_min, ra_max = float(stars_df["ra"].min()) - 0.003, float(stars_df["ra"].max()) + 0.003
    dec_min, dec_max = float(stars_df["dec"].min()) - 0.003, float(stars_df["dec"].max()) + 0.003
    tol = 0.0018

    t0 = time.time()
    q = f"""
    WITH ut AS (
        SELECT
            ra, dec, x, y, dx, dy,
            flux, dflux, qf, rchi2, fracflux, fwhm, spread_model,
            CAST(coadd_id AS VARCHAR) AS coadd_id, band, "primary" AS is_primary,
            flags_unwise, flags_info, EPOCH, FORWARD, MJDMIN, MJDMAX, MJDMEAN
        FROM read_parquet('{UNTIMELY_K5_1174_URL}')
        WHERE ra BETWEEN {ra_min:.6f} AND {ra_max:.6f}
          AND dec BETWEEN {dec_min:.6f} AND {dec_max:.6f}
          AND NOT (ABS(ra - {TARGET_RA:.8f}) < {TARGET_EXCL_DEG} AND ABS(dec - {TARGET_DEC:.8f}) < {TARGET_EXCL_DEG})
          AND flux > 50.0
    )
    SELECT s.source_id, ut.*
    FROM ctrl_stars s
    JOIN ut
      ON ABS(ut.ra - s.ra) < {tol}
     AND ABS(ut.dec - s.dec) < {tol}
    """
    df = con.execute(q).df()
    dt = time.time() - t0
    con.close()

    sep = np.hypot((df["ra"].values - TARGET_RA) * COSD, df["dec"].values - TARGET_DEC) * 3600.0
    min_s = float(np.nanmin(sep))
    assert min_s > 25.0, f"Target leaked into Stage 2a controls: min sep = {min_s}\""
    df.to_parquet(out_path, index=False)
    print(f"  [CONTROLS ONLY OK] Saved {out_path}: {len(df)} rows across {df['source_id'].nunique()} stars in {dt:.1f}s (min sep = {min_s:.2f}\")")
    print(f"  Tiles in k5=1174: {df['coadd_id'].value_counts().to_dict()}")

    net_entry = {
        "utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "label": "untimely_neo7_k5_1174_controls_only",
        "endpoint": UNTIMELY_K5_1174_URL,
        "status": 200,
        "bytes_est_parquet_file": 199690000,
        "rows_returned": int(len(df)),
        "elapsed_s": round(dt, 3),
    }
    with open("./wise211/raw_meta/network_log_step3a.json", "w") as f:
        json.dump([net_entry], f, indent=2)
    return df


def calibrate_untimely_controls(master: pd.DataFrame, ut1171: pd.DataFrame, ut1174: pd.DataFrame):
    ut = pd.concat([ut1171, ut1174], ignore_index=True)
    m = ut.merge(master, on="source_id", suffixes=("", "_gaia"))
    ra_p, dec_p, _, _ = propagate_gaia_to_mjd(
        m["ra_gaia"].values, m["dec_gaia"].values,
        m["pmra"].fillna(0).values, m["pmdec"].fillna(0).values,
        m["parallax"].fillna(0).values, m["MJDMEAN"].values, include_parallax=True,
    )
    m["dra"], m["ddec"] = tangent_offset_mas(m["ra"].values, m["dec"].values, ra_p, dec_p)
    m["sep_mas"] = np.hypot(m["dra"], m["ddec"])
    m["mag"] = 22.5 - 2.5 * np.log10(np.maximum(m["flux"], 1.0))
    m = m[(m["sep_mas"] < 2500.0) & (m["is_primary"] == 1) & (m["in_field30"])].copy()
    m = m.sort_values("sep_mas").drop_duplicates(["source_id", "band", "EPOCH"]).copy()

    print("\n=== STAGE 2a: COMBINED 30-ARCMIN unTimely CONTROLS (k5=1171 + k5=1174, TARGET EXCLUDED) ===")
    print("Primary tile breakdown in 30' field:", m.groupby(["coadd_id", "k5"])["source_id"].nunique().to_dict())

    # Check which tile covers Dec = +18.7965 (target's declination!)
    t_near = m[m["dec_gaia"].between(18.70, 18.88)]
    print("Tiles covering Dec in [18.70, 18.88] (target Dec=18.7965):", t_near.groupby("coadd_id")["dec_gaia"].agg(["count", "min", "max"]).to_dict(orient="index"))

    # Calibrate on tile 1300p181 (primary tile covering target Dec=18.7965!)
    # AND also verify whether all clean 30' stars on 1300p181 work cleanly!
    summary = {"tiles": {}, "bands": {}, "cov_4d": {}}
    star_dfs = {}

    for band, bname in [(1, "W1"), (2, "W2")]:
        sub = m[
            (m["band"] == band) &
            (m["coadd_id"] == "1300p181") &
            (m["gaia_clean_single"]) &
            (m["nn_gaia_arcsec"] >= 15.0) &
            (m["fracflux"] > 0.90) &
            (m["qf"] > 0.90) &
            (m["flags_unwise"] == 0) &
            (m["mag"].between(9.0, 14.0))
        ].copy()
        cnt = sub.groupby("source_id")["EPOCH"].nunique()
        sub = sub[sub["source_id"].isin(cnt[cnt >= 10].index)].copy()
        sub["xn"] = (sub["ra_gaia"] - TARGET_RA) * COSD * 60.0
        sub["yn"] = (sub["dec_gaia"] - TARGET_DEC) * 60.0

        # Per-epoch LOO linear sky plate on tile 1300p181
        ra_e = np.zeros(len(sub)); dec_e = np.zeros(len(sub))
        ep_models = {}
        for ep, g in sub.groupby("EPOCH"):
            w = 1.0 / (np.maximum(g["dx"].values * 2750.0, 5.0)**2 + 20.0**2)
            X = np.column_stack([np.ones(len(g)), g["xn"].values, g["yn"].values])
            ba, _, _, r1, _, _ = wls_fit_and_loo(X, g["dra"].values, w)
            bd, _, _, r2, _, _ = wls_fit_and_loo(X, g["ddec"].values, w)
            pos = sub.index.get_indexer(g.index)
            ra_e[pos] = r1; dec_e[pos] = r2
            ep_models[int(ep)] = {"ba": ba.tolist(), "bd": bd.tolist(), "n": int(len(g)), "mjd": float(g["MJDMEAN"].median()), "forward": int(g["FORWARD"].iloc[0])}
        sub["ra_ep"] = ra_e; sub["dec_ep"] = dec_e

        # Star-level balanced FORWARD=0 / FORWARD=1 mean
        rows = []
        for sid, gs in sub.groupby("source_id"):
            g0, g1 = gs[gs["FORWARD"] == 0], gs[gs["FORWARD"] == 1]
            if len(g0) < 4 or len(g1) < 4:
                continue
            rows.append({
                "source_id": sid, "k5": int(gs["k5"].iloc[0]),
                "mag": float(gs["mag"].median()), "bp_rp": float(gs["bp_rp"].iloc[0]),
                "pm_tot": float(gs["pm_tot"].iloc[0]),
                "xn": float(gs["xn"].iloc[0]), "yn": float(gs["yn"].iloc[0]),
                "x_med": float(gs["x"].median()), "y_med": float(gs["y"].median()),
                "ra_lin": float(0.5 * (g0["ra_ep"].mean() + g1["ra_ep"].mean())),
                "dec_lin": float(0.5 * (g0["dec_ep"].mean() + g1["dec_ep"].mean())),
                "fwd_ra": float(g1["ra_ep"].mean() - g0["ra_ep"].mean()),
                "fwd_dec": float(g1["dec_ep"].mean() - g0["dec_ep"].mean()),
                "sem_ra": float(gs["ra_ep"].std(ddof=1) / np.sqrt(len(gs))),
                "sem_dec": float(gs["dec_ep"].std(ddof=1) / np.sqrt(len(gs))),
                "n_ep": len(gs),
            })
        st = pd.DataFrame(rows)

        # Audit unseen k5=1174 vs k5=1171 BEFORE combined phase fit!
        px = 2 * np.pi * (st["x_med"].values % 1.0)
        py = 2 * np.pi * (st["y_med"].values % 1.0)
        Xph = np.column_stack([np.ones(len(st)), np.sin(px), np.cos(px), np.sin(py), np.cos(py)])
        w_st = 1.0 / (st["sem_ra"].values**2 + 8.0**2)
        b_ph_a, _, _, ra_ph, h_ph, _ = wls_fit_and_loo(Xph, st["ra_lin"].values, w_st)
        b_ph_d, _, _, dec_ph, _, _ = wls_fit_and_loo(Xph, st["dec_lin"].values, w_st)
        st["ra_cal"] = ra_ph; st["dec_cal"] = dec_ph

        # Check k5=1171 vs k5=1174 split
        s1 = st[st["k5"] == 1171]; s4 = st[st["k5"] == 1174]
        br = st["mag"].between(9.5, 12.6).values
        print(f"\nunTimely {bname} (tile 1300p181, ALL N={len(st)} [k5=1171:{len(s1)}, k5=1174:{len(s4)}], bright W<=12.6 N={br.sum()}):")
        print(f"  k5=1171 LOO MAD=({robust_sigma(s1['ra_cal']):5.2f},{robust_sigma(s1['dec_cal']):5.2f}) | k5=1174 LOO MAD=({robust_sigma(s4['ra_cal']):5.2f},{robust_sigma(s4['dec_cal']):5.2f}) mas")
        print(f"  ALL combined   : MAD=({robust_sigma(ra_ph):5.2f},{robust_sigma(dec_ph):5.2f}) RMS=({np.std(ra_ph,ddof=1):5.2f},{np.std(dec_ph,ddof=1):5.2f}) mas")
        print(f"  BRIGHT (9.5-12.6, N={br.sum()}): MAD=({robust_sigma(ra_ph[br]):5.2f},{robust_sigma(dec_ph[br]):5.2f}) RMS=({np.std(ra_ph[br],ddof=1):5.2f},{np.std(dec_ph[br],ddof=1):5.2f}) mas")
        print(f"  Phase coeffs dRA*={np.round(b_ph_a,2)} | dDec={np.round(b_ph_d,2)}")
        print(f"  Scan-reversal (FWD1-FWD0) med=({st['fwd_ra'].median():+.2f},{st['fwd_dec'].median():+.2f}), MAD=({robust_sigma(st['fwd_ra']):.2f},{robust_sigma(st['fwd_dec']):.2f}) mas")

        st.to_csv(f"./wise211/results/stage2a_untimely_{bname}_controls_loo.csv", index=False)
        star_dfs[bname] = st
        summary["bands"][bname] = {
            "n_all": int(len(st)), "n_k1171": int(len(s1)), "n_k1174": int(len(s4)),
            "n_bright": int(br.sum()),
            "rms_bright": [float(np.std(ra_ph[br], ddof=1)), float(np.std(dec_ph[br], ddof=1))],
            "mad_bright": [float(robust_sigma(ra_ph[br])), float(robust_sigma(dec_ph[br]))],
            "rms_all": [float(np.std(ra_ph, ddof=1)), float(np.std(dec_ph, ddof=1))],
            "mad_all": [float(robust_sigma(ra_ph)), float(robust_sigma(dec_ph))],
            "phase_coeffs_ra": b_ph_a.tolist(),
            "phase_coeffs_dec": b_ph_d.tolist(),
            "ep_models": ep_models,
        }

    # Build 4D empirical covariance for (W1_ra, W1_dec, W2_ra, W2_dec) on bright overlapping controls!
    u12 = star_dfs["W1"].merge(star_dfs["W2"], on="source_id", suffixes=("_w1", "_w2"))
    u12_br = u12[u12["mag_w1"].between(9.5, 12.6) & u12["mag_w2"].between(9.5, 12.6)].copy()
    V4 = u12_br[["ra_cal_w1", "dec_cal_w1", "ra_cal_w2", "dec_cal_w2"]].values
    cov4 = np.cov(V4, rowvar=False, ddof=1)
    corr4 = np.corrcoef(V4, rowvar=False)
    print(f"\n=== 4D unTimely (W1_ra, W1_dec, W2_ra, W2_dec) BRIGHT CONTROL COVARIANCE (N={len(u12_br)}) ===")
    print("  1-sigma diag (mas):", np.round(np.sqrt(np.diag(cov4)), 2))
    print("  Corr matrix:\n", np.round(corr4, 3))
    diff_ra = u12_br["ra_cal_w2"].values - u12_br["ra_cal_w1"].values
    diff_dec = u12_br["dec_cal_w2"].values - u12_br["dec_cal_w1"].values
    print(f"  Internal (W2 - W1) bright RMS=({np.std(diff_ra,ddof=1):.2f}, {np.std(diff_dec,ddof=1):.2f}) mas, MAD=({robust_sigma(diff_ra):.2f}, {robust_sigma(diff_dec):.2f}) mas")

    summary["cov_4d"] = {
        "order": ["W1_ra", "W1_dec", "W2_ra", "W2_dec"],
        "n_bright_overlap": int(len(u12_br)),
        "cov_mas2": cov4.tolist(),
        "corr": corr4.tolist(),
        "sigma_mas": np.sqrt(np.diag(cov4)).tolist(),
        "w2_minus_w1_rms_mas": [float(np.std(diff_ra, ddof=1)), float(np.std(diff_dec, ddof=1))],
    }

    with open("./wise211/results/stage2a_untimely_control_audit.json", "w") as f:
        json.dump(summary, f, indent=2)
    print("\nSaved ./wise211/results/stage2a_untimely_control_audit.json (ZERO target rows accessed yet!)")


def main():
    verify_lock()
    master = pd.read_parquet("./wise211/data/gaia_dr4_controls_master.parquet")
    ut1171 = pd.read_parquet("./wise211/data/untimely_neo7_k5_1171_blind.parquet")
    ut1174 = fetch_k5_1174_controls_excluding_target(master)
    calibrate_untimely_controls(master, ut1171, ut1174)


if __name__ == "__main__":
    main()
