#!/usr/bin/env python3
"""
Step 2 (BLIND CONTROL-ONLY CALIBRATION, SYSTEMATIC AUDIT & POWER FORECAST):
Strictly zero target WISE astrometry is accessed. All models, floors,
covariances, residual correlations, neighbor-blending bounds, and positive
control validations are computed strictly on blind local controls.
"""
import os
import sys
import json
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import spearmanr, shapiro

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


def load_blind_data():
    master = pd.read_parquet("./wise211/data/gaia_dr4_controls_master.parquet")
    l1b = pd.read_parquet("./wise211/data/l1b_controls_all_epochs_blind.parquet")
    ut = pd.read_parquet("./wise211/data/untimely_neo7_k5_1171_blind.parquet")
    cw = pd.read_parquet("./wise211/data/catwise2020_field30_blind.parquet")
    uw = pd.read_parquet("./wise211/data/unwise2019_field30_blind.parquet")
    nb_cw = pd.read_parquet("./wise211/data/neighbor16_catwise2020.parquet")
    nb_uw = pd.read_parquet("./wise211/data/neighbor16_unwise2019.parquet")
    # Blinding assertion on every loaded table
    for name, df in [("l1b", l1b), ("ut", ut), ("cw", cw), ("uw", uw)]:
        s = np.hypot((df["ra"].values - TARGET_RA) * COSD, df["dec"].values - TARGET_DEC) * 3600.0
        assert float(np.nanmin(s)) > 25.0, f"BLINDING FAILURE in {name}"
    return master, l1b, ut, cw, uw, nb_cw, nb_uw


def audit_l1b(master, l1b):
    print("\n" + "=" * 76)
    print("A. NEOWISE-R & ALLSKY L1b SINGLE-EXPOSURE BLIND CONTROL AUDIT (2010-2024)")
    print("=" * 76)
    m = l1b.merge(master, on="source_id", suffixes=("", "_gaia"))
    ra_p, dec_p, plx_ra, plx_dec = propagate_gaia_to_mjd(
        m["ra_gaia"].values, m["dec_gaia"].values,
        m["pmra"].fillna(0).values, m["pmdec"].fillna(0).values,
        m["parallax"].fillna(0).values, m["mjd"].values, include_parallax=True,
    )
    m["dra"], m["ddec"] = tangent_offset_mas(m["ra"].values, m["dec"].values, ra_p, dec_p)
    m["sep_mas"] = np.hypot(m["dra"], m["ddec"])

    # Clean L1b exposure selection
    q_ok = (
        (m["sep_mas"] < 2000.0) &
        (m["qual_frame"] > 0) &
        (m["qi_fact"] >= 0.9) &
        (m["saa_sep"] >= 5.0) &
        (m["moon_masked"].astype(str).str.slice(0, 2) == "00") &
        (m["cc_flags"].astype(str).str.slice(0, 2) == "00") &
        (m["nb"] == 1) &
        (m["w1sat"].fillna(0) == 0) &
        (m["w2sat"].fillna(0) == 0)
    )
    mc = m[q_ok].copy()
    doy_rel = (mc["mjd"].values - 55306.0) % 365.25
    mc["season"] = np.where((doy_rel < 90.0) | (doy_rel > 275.0), 1, 0)  # 1=Spring, 0=Fall

    # Assign pass_id across all MJDs (gap > 30 days)
    mjds_u = np.sort(mc["mjd"].unique())
    gaps = np.where(np.diff(mjds_u) > 30.0)[0]
    edges = np.concatenate([[mjds_u[0] - 1.0], 0.5 * (mjds_u[gaps] + mjds_u[gaps + 1]), [mjds_u[-1] + 1.0]])
    mc["pass_id"] = np.digitize(mc["mjd"].values, edges) - 1

    # Focus first on NEOWISE-R (2014-2024, 21 passes) vs AllSky (2010, 2 passes) separately calibrated!
    neo = mc[mc["l1b_catalog"] == "neowiser_p1bs_psd"].copy()
    allsky = mc[mc["l1b_catalog"].isin(["allsky_4band_p1bs_psd", "allsky_2band_p1bs_psd"])].copy()

    # Check within-pass vs between-pass vs star-to-star variance on clean_isolated_ref!
    ref_neo = neo[neo["l1b_group"] == "clean_isolated_ref"].copy()
    ref_neo["xn"] = (ref_neo["ra_gaia"] - TARGET_RA) * COSD * 60.0
    ref_neo["yn"] = (ref_neo["dec_gaia"] - TARGET_DEC) * 60.0

    # 1) Pass-level table per star
    pass_rows = []
    for (sid, pid), g in ref_neo.groupby(["source_id", "pass_id"]):
        if len(g) < 3:
            continue
        ma, sa = np.median(g["dra"]), max(robust_sigma(g["dra"]), 25.0)
        md, sd = np.median(g["ddec"]), max(robust_sigma(g["ddec"]), 25.0)
        gk = g[(np.abs(g["dra"] - ma) < 3.5 * sa) & (np.abs(g["ddec"] - md) < 3.5 * sd)]
        if len(gk) < 3:
            continue
        pass_rows.append({
            "source_id": sid, "pass_id": pid, "season": int(gk["season"].iloc[0]),
            "mjd": float(gk["mjd"].mean()), "n_exp": len(gk),
            "dra": float(gk["dra"].mean()), "ddec": float(gk["ddec"].mean()),
            "sem_ra": float(gk["dra"].std(ddof=1) / np.sqrt(len(gk))),
            "sem_dec": float(gk["ddec"].std(ddof=1) / np.sqrt(len(gk))),
            "w1": float(gk["w1mpro"].median()), "w2": float(gk["w2mpro"].median()),
            "xn": float(gk["xn"].iloc[0]), "yn": float(gk["yn"].iloc[0]),
            "bp_rp": float(gk["bp_rp"].iloc[0]), "pm_tot": float(gk["pm_tot"].iloc[0]),
        })
    pdf = pd.DataFrame(pass_rows)

    # Fit per-pass LOO linear sky plate (P1_lin_xy) to remove BOTH per-pass zero-point AND static 2MASS gradient!
    r_pa = np.full(len(pdf), np.nan)
    r_pd = np.full(len(pdf), np.nan)
    for pid, g in pdf.groupby("pass_id"):
        if len(g) < 10:
            continue
        X = np.column_stack([np.ones(len(g)), g["xn"].values, g["yn"].values])
        w = 1.0 / (g["sem_ra"].values**2 + 12.0**2)
        _, _, _, ra_l, _, _ = wls_fit_and_loo(X, g["dra"].values, w)
        _, _, _, rd_l, _, _ = wls_fit_and_loo(X, g["ddec"].values, w)
        pos = pdf.index.get_indexer(g.index)
        r_pa[pos] = ra_l
        r_pd[pos] = rd_l
    pdf["r_ra"] = r_pa
    pdf["r_dec"] = r_pd

    # Variance decomposition across bright stars (W1 in [9.8, 12.2])!
    pbr = pdf[pdf["w1"].between(9.8, 12.2) & pdf["r_ra"].notna()].copy()
    # Subtract star mean to get pure pass-to-pass jitter vs within-pass exposure SEM
    pbr["ra_dev"] = pbr["r_ra"] - pbr.groupby("source_id")["r_ra"].transform("mean")
    pbr["dec_dev"] = pbr["r_dec"] - pbr.groupby("source_id")["r_dec"].transform("mean")
    pass_rms_ra = float(np.sqrt(np.mean(pbr["ra_dev"]**2) * (21.0 / 20.0)))
    pass_rms_dec = float(np.sqrt(np.mean(pbr["dec_dev"]**2) * (21.0 / 20.0)))
    within_sem_ra = float(pbr["sem_ra"].median())
    within_sem_dec = float(pbr["sem_dec"].median())
    # Lag-1 autocorrelation of pass residuals within each star!
    ac1_a, ac1_d = [], []
    for sid, g in pbr.sort_values("pass_id").groupby("source_id"):
        if len(g) >= 10:
            a, d = g["ra_dev"].values, g["dec_dev"].values
            if np.std(a) > 0:
                ac1_a.append(np.corrcoef(a[:-1], a[1:])[0, 1])
            if np.std(d) > 0:
                ac1_d.append(np.corrcoef(d[:-1], d[1:])[0, 1])
    print(f"Pass-level variance budget (NEOWISE-R bright W1 9.8-12.2, N_stars={pbr['source_id'].nunique()}, N_pass_obs={len(pbr)}):")
    print(f"  Within-pass exposure SEM (med): ({within_sem_ra:.2f}, {within_sem_dec:.2f}) mas")
    print(f"  Pass-to-pass RMS (within star): ({pass_rms_ra:.2f}, {pass_rms_dec:.2f}) mas")
    print(f"  Excess per-pass jitter:         ({np.sqrt(max(pass_rms_ra**2-within_sem_ra**2,0)):.2f}, {np.sqrt(max(pass_rms_dec**2-within_sem_dec**2,0)):.2f}) mas")
    print(f"  Lag-1 pass autocorrelation:     med=({np.median(ac1_a):+.3f}, {np.median(ac1_d):+.3f}) (note: negative ~ -0.05 expected from sample mean subtraction)")
    print(f"  Expected random 21-pass SEM:    ({pass_rms_ra/np.sqrt(21):.2f}, {pass_rms_dec/np.sqrt(21):.2f}) mas")

    # Star-level balanced (Spring+Fall)/2 summary from per-pass LOO residuals AND from star-mean + global P1_lin_xy LOO!
    def build_star_means(df_exp):
        rows = []
        for sid, gs in df_exp.groupby("source_id"):
            ma, sa = np.median(gs["dra"]), max(robust_sigma(gs["dra"]), 20.0)
            md, sd = np.median(gs["ddec"]), max(robust_sigma(gs["ddec"]), 20.0)
            gk = gs[(np.abs(gs["dra"] - ma) < 3.5 * sa) & (np.abs(gs["ddec"] - md) < 3.5 * sd)]
            if len(gk) < 15:
                continue
            g1, g0 = gk[gk["season"] == 1], gk[gk["season"] == 0]
            ba = 0.5 * (g1["dra"].mean() + g0["dra"].mean()) if (len(g1) >= 5 and len(g0) >= 5) else gk["dra"].mean()
            bd = 0.5 * (g1["ddec"].mean() + g0["ddec"].mean()) if (len(g1) >= 5 and len(g0) >= 5) else gk["ddec"].mean()
            diff_a = (g1["dra"].mean() - g0["dra"].mean()) if (len(g1) >= 5 and len(g0) >= 5) else np.nan
            diff_d = (g1["ddec"].mean() - g0["ddec"].mean()) if (len(g1) >= 5 and len(g0) >= 5) else np.nan
            dt = (gk["mjd"].values - 58500.0) / 365.25
            sl_a = float(np.polyfit(dt, gk["dra"].values, 1)[0]) if len(np.unique(np.round(dt, 1))) >= 3 else np.nan
            sl_d = float(np.polyfit(dt, gk["ddec"].values, 1)[0]) if len(np.unique(np.round(dt, 1))) >= 3 else np.nan
            rows.append({
                "source_id": sid, "group": gk["l1b_group"].iloc[0],
                "ra": float(gk["ra_gaia"].iloc[0]), "dec": float(gk["dec_gaia"].iloc[0]),
                "xn": float((gk["ra_gaia"].iloc[0] - TARGET_RA) * COSD * 60.0),
                "yn": float((gk["dec_gaia"].iloc[0] - TARGET_DEC) * 60.0),
                "w1": float(gk["w1mpro"].median()), "w2": float(gk["w2mpro"].median()),
                "w1_w2": float(gk["w1mpro"].median() - gk["w2mpro"].median()),
                "bp_rp": float(gk["bp_rp"].iloc[0]), "pm_tot": float(gk["pm_tot"].iloc[0]),
                "pmra": float(gk["pmra"].iloc[0]), "pmdec": float(gk["pmdec"].iloc[0]),
                "parallax": float(gk["parallax"].iloc[0]),
                "nn_as": float(gk["nn_gaia_arcsec"].iloc[0]), "nn_G": float(gk["nn_gaia_G"].iloc[0]),
                "G": float(gk["phot_g_mean_mag"].iloc[0]), "ruwe": float(gk["ruwe"].iloc[0]),
                "ba": float(ba), "bd": float(bd),
                "diff_a": float(diff_a), "diff_d": float(diff_d),
                "sl_a": sl_a, "sl_d": sl_d,
                "sem_a": float(gk["dra"].std(ddof=1) / np.sqrt(len(gk))),
                "sem_d": float(gk["ddec"].std(ddof=1) / np.sqrt(len(gk))),
                "n_exp": len(gk),
            })
        return pd.DataFrame(rows)

    st_neo = build_star_means(neo)
    st_ref = st_neo[st_neo["group"] == "clean_isolated_ref"].copy().reset_index(drop=True)

    # Compare calibration models STRICTLY LOO on st_ref (all 37 vs bright W1<=12.4 N=25 vs bright W1<=12.2 N=22)!
    models_res = {}
    X_dict = {
        "M0_shift": np.ones((len(st_ref), 1)),
        "M1_lin_xy": np.column_stack([np.ones(len(st_ref)), st_ref["xn"], st_ref["yn"]]),
        "M2_lin_xy_w1": np.column_stack([np.ones(len(st_ref)), st_ref["xn"], st_ref["yn"], st_ref["w1"] - 11.1]),
        "M3_lin_xy_bprp": np.column_stack([np.ones(len(st_ref)), st_ref["xn"], st_ref["yn"], st_ref["bp_rp"] - 2.4]),
        "M4_quad_xy": np.column_stack([np.ones(len(st_ref)), st_ref["xn"], st_ref["yn"], st_ref["xn"]**2, st_ref["xn"]*st_ref["yn"], st_ref["yn"]**2]),
    }
    # Weight by exposure variance + 5 mas floor (so W1=13 stars don't dominate bright W1=11 stars)
    w_ref = 1.0 / (st_ref["sem_a"].values**2 + 5.0**2)
    br22 = st_ref["w1"].between(9.5, 12.2).values
    br25 = st_ref["w1"].between(9.5, 12.5).values
    print(f"\nModel selection STRICT LOO on NEOWISE-R clean_isolated_ref (N_all={len(st_ref)}, N_W1<=12.5={br25.sum()}, N_W1<=12.2={br22.sum()}):")
    for mname, X in X_dict.items():
        ba_c, _, _, r_a, h_diag, cov_a = wls_fit_and_loo(X, st_ref["ba"].values, w_ref)
        bd_c, _, _, r_d, _, cov_d = wls_fit_and_loo(X, st_ref["bd"].values, w_ref)
        rho_br = float(np.corrcoef(r_a[br22], r_d[br22])[0, 1])
        print(
            f"  {mname:15s} | ALL RMS=({np.std(r_a,ddof=1):5.2f},{np.std(r_d,ddof=1):5.2f}) MAD=({robust_sigma(r_a):5.2f},{robust_sigma(r_d):5.2f})"
            f" | W1<=12.5 RMS=({np.std(r_a[br25],ddof=1):5.2f},{np.std(r_d[br25],ddof=1):5.2f}) MAD=({robust_sigma(r_a[br25]):5.2f},{robust_sigma(r_d[br25]):5.2f})"
            f" | W1<=12.2 RMS=({np.std(r_a[br22],ddof=1):5.2f},{np.std(r_d[br22],ddof=1):5.2f}) MAD=({robust_sigma(r_a[br22]):5.2f},{robust_sigma(r_d[br22]):5.2f}) rho={rho_br:+.2f}"
        )
        models_res[mname] = {
            "ba": ba_c, "bd": bd_c, "r_a": r_a, "r_d": r_d, "h_diag": h_diag,
            "rms_all": [float(np.std(r_a, ddof=1)), float(np.std(r_d, ddof=1))],
            "mad_all": [float(robust_sigma(r_a)), float(robust_sigma(r_d))],
            "rms_br22": [float(np.std(r_a[br22], ddof=1)), float(np.std(r_d[br22], ddof=1))],
            "mad_br22": [float(robust_sigma(r_a[br22])), float(robust_sigma(r_d[br22]))],
            "rho_br22": rho_br,
        }

    # Also test: fit M1_lin_xy ONLY on bright W1<=12.5 stars (N=25, closer magnitude match to target W1=11.1!)
    st_br = st_ref[br25].copy().reset_index(drop=True)
    X_br = np.column_stack([np.ones(len(st_br)), st_br["xn"], st_br["yn"]])
    w_br = 1.0 / (st_br["sem_a"].values**2 + 5.0**2)
    ba_br, _, _, ra_br, _, _ = wls_fit_and_loo(X_br, st_br["ba"].values, w_br)
    bd_br, _, _, rd_br, _, _ = wls_fit_and_loo(X_br, st_br["bd"].values, w_br)
    sw_a = shapiro(ra_br)[1]; sw_d = shapiro(rd_br)[1]
    rho_25 = float(np.corrcoef(ra_br, rd_br)[0, 1])
    print(f"  {'M1_lin_W1<=12.5':15s} | N={len(st_br)} RMS=({np.std(ra_br,ddof=1):5.2f},{np.std(rd_br,ddof=1):5.2f}) MAD=({robust_sigma(ra_br):5.2f},{robust_sigma(rd_br):5.2f}) rho={rho_25:+.2f} Shapiro p=({sw_a:.3f},{sw_d:.3f})")

    # Also evaluate per-pass LOO residuals aggregated to star level!
    st_pp = pdf.groupby("source_id").agg(
        pp_ra=("r_ra", "mean"), pp_dec=("r_dec", "mean"),
        w1=("w1", "first"), bp_rp=("bp_rp", "first"), n_pass=("pass_id", "count")
    ).reset_index()
    pp_br = st_pp["w1"].between(9.5, 12.2).values
    print(f"  {'PER_PASS_P1_LOO':15s} | ALL (N={len(st_pp)}) RMS=({st_pp['pp_ra'].std():5.2f},{st_pp['pp_dec'].std():5.2f}) MAD=({robust_sigma(st_pp['pp_ra']):5.2f},{robust_sigma(st_pp['pp_dec']):5.2f}) | W1<=12.2 RMS=({st_pp.loc[pp_br,'pp_ra'].std():5.2f},{st_pp.loc[pp_br,'pp_dec'].std():5.2f}) MAD=({robust_sigma(st_pp.loc[pp_br,'pp_ra']):5.2f},{robust_sigma(st_pp.loc[pp_br,'pp_dec']):5.2f})")

    # Check AllSky 2010 separately calibrated with M1_lin_xy!
    st_as = build_star_means(allsky)
    as_ref = st_as[st_as["group"] == "clean_isolated_ref"].copy().reset_index(drop=True)
    if len(as_ref) >= 10:
        Xas = np.column_stack([np.ones(len(as_ref)), as_ref["xn"], as_ref["yn"]])
        was = 1.0 / (as_ref["sem_a"].values**2 + 15.0**2)
        _, _, _, ras_a, _, _ = wls_fit_and_loo(Xas, as_ref["ba"].values, was)
        _, _, _, ras_d, _, _ = wls_fit_and_loo(Xas, as_ref["bd"].values, was)
        as_br = as_ref["w1"].between(9.5, 12.2).values
        print(f"  {'ALLSKY2010_P1':15s} | ALL (N={len(as_ref)}) RMS=({np.std(ras_a,ddof=1):5.2f},{np.std(ras_d,ddof=1):5.2f}) | W1<=12.2 (N={as_br.sum()}) RMS=({np.std(ras_a[as_br],ddof=1):5.2f},{np.std(ras_d[as_br],ddof=1):5.2f}) MAD=({robust_sigma(ras_a[as_br]):5.2f},{robust_sigma(ras_d[as_br]):5.2f})")

    # Save L1b star-level LOO table (M1_lin_xy)
    st_ref["l1b_ra_loo"] = models_res["M1_lin_xy"]["r_a"]
    st_ref["l1b_dec_loo"] = models_res["M1_lin_xy"]["r_d"]
    st_ref.to_csv("./wise211/results/blind_l1b_controls_loo.csv", index=False)

    # Check M1_lin_xy leverage at target (xn=0, yn=0)
    x_tgt = np.array([1.0, 0.0, 0.0])
    XtW = X_dict["M1_lin_xy"].T * w_ref
    cov_beta_unscaled = np.linalg.pinv(XtW @ X_dict["M1_lin_xy"])
    # Empirical variance scale from bright stars
    var_a = np.var(models_res["M1_lin_xy"]["r_a"][br22], ddof=1)
    var_d = np.var(models_res["M1_lin_xy"]["r_d"][br22], ddof=1)
    # Plate prediction variance at target (0,0) = x_tgt^T (X^T W X)^{-1} (X^T W Sigma W X) (X^T W X)^{-1} x_tgt
    # Under constant floor model where cov(y_i) ~ var_a * I / (w_i / mean(w)), approximate plate var:
    h_tgt_w = float(x_tgt @ cov_beta_unscaled @ x_tgt * np.mean(w_ref))
    print(f"\n  Target design leverage at (xn=0, yn=0) in M1_lin_xy: h_tgt = {h_tgt_w:.4f} (plate term adds only ~{100*(np.sqrt(1+h_tgt_w)-1):.1f}% to floor!)")

    return st_neo, st_ref, models_res


def audit_untimely_and_cross_catalog(master, ut, cw, uw, st_ref_l1b, nb_cw):
    print("\n" + "=" * 76)
    print("B. OFFICIAL IRSA unTimely (neo7, k5=1171, W1 & W2 SEPARATELY) & CROSS-CATALOG AUDIT")
    print("=" * 76)
    m = ut.merge(master, on="source_id", suffixes=("", "_gaia"))
    ra_p, dec_p, _, _ = propagate_gaia_to_mjd(
        m["ra_gaia"].values, m["dec_gaia"].values,
        m["pmra"].fillna(0).values, m["pmdec"].fillna(0).values,
        m["parallax"].fillna(0).values, m["MJDMEAN"].values, include_parallax=True,
    )
    m["dra"], m["ddec"] = tangent_offset_mas(m["ra"].values, m["dec"].values, ra_p, dec_p)
    m["sep_mas"] = np.hypot(m["dra"], m["ddec"])
    m["mag"] = 22.5 - 2.5 * np.log10(np.maximum(m["flux"], 1.0))
    m = m[(m["sep_mas"] < 2500.0) & (m["is_primary"] == 1) & (m["coadd_id"] == "1300p181") & (m["in_field30"])].copy()
    m = m.sort_values("sep_mas").drop_duplicates(["source_id", "band", "EPOCH"]).copy()

    ut_star_tables = {}
    for band, bname in [(1, "W1"), (2, "W2")]:
        sub = m[
            (m["band"] == band) &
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

        # Per-epoch LOO linear sky plate (or shift)
        for ep_mode in ["ep_shift", "ep_lin_xy"]:
            ra_e = np.zeros(len(sub)); dec_e = np.zeros(len(sub))
            for ep, g in sub.groupby("EPOCH"):
                w = 1.0 / (np.maximum(g["dx"].values * 2750.0, 5.0)**2 + 20.0**2)
                X = np.ones((len(g), 1)) if ep_mode == "ep_shift" else np.column_stack([np.ones(len(g)), g["xn"].values, g["yn"].values])
                _, _, _, r1, _, _ = wls_fit_and_loo(X, g["dra"].values, w)
                _, _, _, r2, _, _ = wls_fit_and_loo(X, g["ddec"].values, w)
                pos = sub.index.get_indexer(g.index)
                ra_e[pos] = r1; dec_e[pos] = r2
            sub[f"ra_{ep_mode}"] = ra_e; sub[f"dec_{ep_mode}"] = dec_e

        # Aggregate to star level (balanced FORWARD=0 and FORWARD=1)
        rows = []
        for sid, gs in sub.groupby("source_id"):
            g0, g1 = gs[gs["FORWARD"] == 0], gs[gs["FORWARD"] == 1]
            if len(g0) < 4 or len(g1) < 4:
                continue
            rows.append({
                "source_id": sid, "mag": float(gs["mag"].median()),
                "bp_rp": float(gs["bp_rp"].iloc[0]), "pm_tot": float(gs["pm_tot"].iloc[0]),
                "xn": float(gs["xn"].iloc[0]), "yn": float(gs["yn"].iloc[0]),
                "x_med": float(gs["x"].median()), "y_med": float(gs["y"].median()),
                "ra_sh": float(0.5 * (g0["ra_ep_shift"].mean() + g1["ra_ep_shift"].mean())),
                "dec_sh": float(0.5 * (g0["dec_ep_shift"].mean() + g1["dec_ep_shift"].mean())),
                "ra_lin": float(0.5 * (g0["ra_ep_lin_xy"].mean() + g1["ra_ep_lin_xy"].mean())),
                "dec_lin": float(0.5 * (g0["dec_ep_lin_xy"].mean() + g1["dec_ep_lin_xy"].mean())),
                "fwd_ra": float(g1["ra_ep_lin_xy"].mean() - g0["ra_ep_lin_xy"].mean()),
                "fwd_dec": float(g1["dec_ep_lin_xy"].mean() - g0["dec_ep_lin_xy"].mean()),
                "sem_ra": float(gs["ra_ep_lin_xy"].std(ddof=1) / np.sqrt(len(gs))),
                "sem_dec": float(gs["dec_ep_lin_xy"].std(ddof=1) / np.sqrt(len(gs))),
                "n_ep": len(gs),
            })
        st = pd.DataFrame(rows)
        # Pixel-phase LOO on top of ep_lin_xy
        px = 2 * np.pi * (st["x_med"].values % 1.0)
        py = 2 * np.pi * (st["y_med"].values % 1.0)
        Xph = np.column_stack([np.ones(len(st)), np.sin(px), np.cos(px), np.sin(py), np.cos(py)])
        w_st = 1.0 / (st["sem_ra"].values**2 + 8.0**2)
        b_ra, _, _, ra_ph, _, _ = wls_fit_and_loo(Xph, st["ra_lin"].values, w_st)
        b_dec, _, _, dec_ph, _, _ = wls_fit_and_loo(Xph, st["dec_lin"].values, w_st)
        st["ra_lin_ph"] = ra_ph; st["dec_lin_ph"] = dec_ph
        br = st["mag"].between(9.5, 12.6).values
        print(f"\nunTimely {bname} (k5=1171 in_field30 ONLY, N={len(st)}, bright W in [9.5,12.6] N={br.sum()}):")
        print(f"  ep_shift     : ALL MAD=({robust_sigma(st['ra_sh']):5.2f},{robust_sigma(st['dec_sh']):5.2f}) | BRIGHT MAD=({robust_sigma(st.loc[br,'ra_sh']):5.2f},{robust_sigma(st.loc[br,'dec_sh']):5.2f}) RMS=({st.loc[br,'ra_sh'].std():5.2f},{st.loc[br,'dec_sh'].std():5.2f})")
        print(f"  ep_lin_xy    : ALL MAD=({robust_sigma(st['ra_lin']):5.2f},{robust_sigma(st['dec_lin']):5.2f}) | BRIGHT MAD=({robust_sigma(st.loc[br,'ra_lin']):5.2f},{robust_sigma(st.loc[br,'dec_lin']):5.2f}) RMS=({st.loc[br,'ra_lin'].std():5.2f},{st.loc[br,'dec_lin'].std():5.2f})")
        print(f"  ep_lin+phase1: ALL MAD=({robust_sigma(ra_ph):5.2f},{robust_sigma(dec_ph):5.2f}) | BRIGHT MAD=({robust_sigma(ra_ph[br]):5.2f},{robust_sigma(dec_ph[br]):5.2f}) RMS=({np.std(ra_ph[br],ddof=1):5.2f},{np.std(dec_ph[br],ddof=1):5.2f})")
        print(f"  Scan-reversal (FWD1-FWD0) med=({st['fwd_ra'].median():+.2f},{st['fwd_dec'].median():+.2f}) mas, MAD=({robust_sigma(st['fwd_ra']):.2f},{robust_sigma(st['fwd_dec']):.2f}) mas")
        ut_star_tables[bname] = st

    # Check W1 vs W2 residual correlation in unTimely!
    u12 = ut_star_tables["W1"].merge(ut_star_tables["W2"], on="source_id", suffixes=("_w1", "_w2"))
    u12_br = u12[u12["mag_w1"].between(9.5, 12.6)]
    print(f"\n=== unTimely W1 vs W2 residual correlation (N={len(u12)}, bright N={len(u12_br)}) ===")
    print(f"  corr(W1_ra, W2_ra) = {np.corrcoef(u12_br['ra_lin_ph_w1'], u12_br['ra_lin_ph_w2'])[0,1]:+.3f}")
    print(f"  corr(W1_dec,W2_dec)= {np.corrcoef(u12_br['dec_lin_ph_w1'], u12_br['dec_lin_ph_w2'])[0,1]:+.3f}")
    print(f"  Internal (W2 - W1) bright MAD=({robust_sigma(u12_br['ra_lin_ph_w2']-u12_br['ra_lin_ph_w1']):.2f}, {robust_sigma(u12_br['dec_lin_ph_w2']-u12_br['dec_lin_ph_w1']):.2f}) mas")

    # Cross-catalog correlation: L1b vs CatWISE2020 vs unTimely W1/W2!
    g_f30 = master[master["in_field30"] & master["gaia_clean_single"] & (master["nn_gaia_arcsec"] >= 15.0)].copy().reset_index(drop=True)
    ra_pc, dec_pc, _, _ = propagate_gaia_to_mjd(g_f30["ra"].values, g_f30["dec"].values, g_f30["pmra"].values, g_f30["pmdec"].values, g_f30["parallax"].values, np.full(len(g_f30), 57170.0), include_parallax=False)
    tree_cw = cKDTree(np.column_stack([cw["ra_pm"].values * COSD, cw["dec_pm"].values]) * 3600.0)
    dist, idx = tree_cw.query(np.column_stack([ra_pc * COSD, dec_pc]) * 3600.0)
    ok = dist < 2.0
    gcw = g_f30[ok].reset_index(drop=True); cwm = cw.iloc[idx[ok]].reset_index(drop=True)
    gcw["cw_dra"], gcw["cw_ddec"] = tangent_offset_mas(cwm["ra_pm"].values, cwm["dec_pm"].values, ra_pc[ok], dec_pc[ok])
    gcw["cw_w1"] = cwm["w1mpro"].values; gcw["cw_ab"] = cwm["ab_flags"].astype(str).values; gcw["cw_nb"] = cwm["nb"].values
    cl_cw = gcw[(gcw["cw_w1"].between(9.0, 13.2)) & (gcw["cw_ab"] == "00") & (gcw["cw_nb"] == 1)].copy().reset_index(drop=True)
    Xcw = np.column_stack([np.ones(len(cl_cw)), (cl_cw["ra"].values - TARGET_RA) * COSD * 60.0, (cl_cw["dec"].values - TARGET_DEC) * 60.0])
    _, _, _, cw_ra_loo, _, _ = wls_fit_and_loo(Xcw, cl_cw["cw_dra"].values, np.ones(len(cl_cw)))
    _, _, _, cw_dec_loo, _, _ = wls_fit_and_loo(Xcw, cl_cw["cw_ddec"].values, np.ones(len(cl_cw)))
    cl_cw["cw_ra_loo"] = cw_ra_loo; cl_cw["cw_dec_loo"] = cw_dec_loo

    # Merge L1b + CatWISE2020
    j_lc = st_ref_l1b.merge(cl_cw[["source_id", "cw_ra_loo", "cw_dec_loo"]], on="source_id")
    print(f"\n=== CROSS-CATALOG CORRELATION: NEOWISE-R L1b vs CatWISE2020 (N={len(j_lc)}) ===")
    print(f"  corr(L1b_ra, CW_ra)   = {np.corrcoef(j_lc['l1b_ra_loo'], j_lc['cw_ra_loo'])[0,1]:+.3f}")
    print(f"  corr(L1b_dec, CW_dec) = {np.corrcoef(j_lc['l1b_dec_loo'], j_lc['cw_dec_loo'])[0,1]:+.3f}")
    # Inspect the outlier 659489518178180864 across L1b, CatWISE2020, and unTimely!
    j_all = j_lc.merge(ut_star_tables["W1"][["source_id", "ra_lin_ph", "dec_lin_ph"]], on="source_id", how="left")
    print("\nInspect largest L1b residuals across L1b, CatWISE2020, and unTimely W1:")
    cols_show = ["source_id", "w1", "bp_rp", "pm_tot", "l1b_ra_loo", "l1b_dec_loo", "cw_ra_loo", "cw_dec_loo", "ra_lin_ph", "dec_lin_ph"]
    print(j_all.reindex(j_all["l1b_dec_loo"].abs().sort_values(ascending=False).index)[cols_show].head(8).to_string(index=False))

    # Print 16" SE neighbor photometry summary
    print("\n=== 16\" SE NEIGHBOR (660995879171405952) STATIC WISE PHOTOMETRY ===")
    print(nb_cw[["source_name", "w1mpro", "w1sigmpro", "w2mpro", "w2sigmpro", "w1snr", "w2snr", "nb", "ab_flags"]].to_string(index=False))
    dw1 = float(nb_cw["w1mpro"].iloc[0]) - 11.095
    dw2 = float(nb_cw["w2mpro"].iloc[0]) - 10.946
    print(f"  Contrast vs EPIC 211904757 (W1=11.095, W2=10.946): dW1 = +{dw1:.3f} mag (flux ratio {10**(-0.4*dw1):.4f}), dW2 = +{dw2:.3f} mag (flux ratio {10**(-0.4*dw2):.4f})")

    return ut_star_tables, cl_cw, j_all


def audit_neighbor_blending_directional(master, st_neo_all, l1b_models):
    print("\n" + "=" * 76)
    print("C. DIRECTIONAL NEIGHBOR-BLENDING AUDIT (10\"-25\" CONTROLS, PROJECTED ALONG NEIGHBOR PA)")
    print("=" * 76)
    # Apply clean_isolated_ref M1_lin_xy to ALL clean stars (both clean_isolated_ref & clean_neighbor_10_22as)
    ba = l1b_models["M1_lin_xy"]["ba"]
    bd = l1b_models["M1_lin_xy"]["bd"]
    sub = st_neo_all[st_neo_all["group"].isin(["clean_isolated_ref", "clean_neighbor_10_22as"]) & (st_neo_all["nn_as"] <= 25.0)].copy()
    X = np.column_stack([np.ones(len(sub)), sub["xn"].values, sub["yn"].values])
    sub["ra_cal"] = sub["ba"].values - X @ ba
    sub["dec_cal"] = sub["bd"].values - X @ bd

    # For each star, compute PA to its nearest Gaia neighbor and project residual parallel & perpendicular!
    rows = []
    for r in sub.itertuples():
        m_row = master[master["source_id"] == r.source_id].iloc[0]
        nn_row = master[master["source_id"] == m_row["nn_gaia_sid"]]
        if len(nn_row) == 0:
            continue
        dx_n, dy_n = tangent_offset_mas(nn_row.iloc[0]["ra"], nn_row.iloc[0]["dec"], m_row["ra"], m_row["dec"])
        norm = np.hypot(dx_n, dy_n)
        ux, uy = dx_n / norm, dy_n / norm
        par = r.ra_cal * ux + r.dec_cal * uy  # positive = pulled TOWARD neighbor!
        perp = -r.ra_cal * uy + r.dec_cal * ux
        rows.append({
            "source_id": r.source_id, "w1": r.w1, "nn_as": r.nn_as, "dG": r.nn_G - r.G,
            "par_mas": par, "perp_mas": perp, "sl_par": r.sl_a * ux + r.sl_d * uy,
        })
    ndf = pd.DataFrame(rows).sort_values("nn_as")
    print(ndf.to_string(index=False))
    for lo, hi in [(10.0, 12.5), (12.5, 18.0), (18.0, 25.0)]:
        s = ndf[ndf["nn_as"].between(lo, hi)]
        if len(s) > 0:
            print(f"  Bin {lo:4.1f}\"-{hi:4.1f}\" (N={len(s):2d}): med par={s['par_mas'].median():+6.2f} mas (mean={s['par_mas'].mean():+6.2f}), med |perp|={s['perp_mas'].abs().median():5.2f} mas")
    ndf.to_csv("./wise211/results/blind_neighbor_blending_audit.csv", index=False)


def blind_power_forecast(l1b_models):
    print("\n" + "=" * 76)
    print("D. BLIND PRE-UNBLINDING POWER FORECAST (STRICTLY FROM CONTROL FLOORS + ultra211)")
    print("=" * 76)
    ucd = pd.read_csv("./ultra211/results/ucd_contrasts_mass_age.csv")
    u5 = ucd[ucd["age_gyr"] == 5.0].copy()
    # Adopted conservative L1b NEOWISE-R bright floor (W1 9.5-12.2, N=22, M1_lin_xy LOO RMS)
    sig_a, sig_d = l1b_models["M1_lin_xy"]["rms_br22"]
    sig_iso = np.sqrt(0.5 * (sig_a**2 + sig_d**2))
    print(f"Control-calibrated L1b NEOWISE-R bright 1-sigma floor: ({sig_a:.2f}, {sig_d:.2f}) mas (isotropic equiv = {sig_iso:.2f} mas)")
    print(f"Compare irpos211 UKIRT K-G floor: (6.26, 6.10) mas Q2 / (4.80, 4.36) mas C3 (with UKIRT PSF efficiency dropping to 0.34 at 1.0\" and 0.12 at 1.4\"!)")
    print("\nExpected UNRESOLVED WISE photocenter shift (mas) & SNR (vs L1b floor) for 5 Gyr companions:")
    print(f"{'M2':>6s} {'dG':>5s} {'dKs':>5s} {'dW1':>5s} {'dW2':>5s} | {'0.50\" W1/W2':>13s} | {'0.80\" W1/W2':>13s} | {'1.00\" W1/W2':>13s} | {'1.35\" W1/W2':>13s} | {'SNR(1.0\")':>9s} {'SNR(1.35\")':>10s}")
    for m2 in [0.100, 0.090, 0.085, 0.080, 0.076, 0.075, 0.074, 0.072, 0.070]:
        r = u5.iloc[(u5["mass_msun"] - m2).abs().argsort().iloc[0]]
        f1 = 10**(-0.4 * r["dW1_nom"]); s1 = f1 / (1.0 + f1)
        f2 = 10**(-0.4 * r["dW2_nom"]); s2 = f2 / (1.0 + f2)
        # Joint W1+W2 L1b effective shift (~60% W1 + 40% W2 weighting for W1~11.1, W2~10.9!)
        seff = 0.6 * s1 + 0.4 * s2
        print(
            f"{r['mass_msun']:6.3f} {r['dG_nom']:5.2f} {r['dKs_nom']:5.2f} {r['dW1_nom']:5.2f} {r['dW2_nom']:5.2f} | "
            f"{500*s1:5.1f}/{500*s2:5.1f} | {800*s1:5.1f}/{800*s2:5.1f} | {1000*s1:5.1f}/{1000*s2:5.1f} | {1350*s1:5.1f}/{1350*s2:5.1f} | "
            f"{1000*seff/sig_iso:8.2f}s {1350*seff/sig_iso:9.2f}s"
        )


def main():
    os.makedirs("./wise211/results", exist_ok=True)
    master, l1b, ut, cw, uw, nb_cw, nb_uw = load_blind_data()
    st_neo, st_ref, l1b_models = audit_l1b(master, l1b)
    audit_untimely_and_cross_catalog(master, ut, cw, uw, st_ref, nb_cw)
    audit_neighbor_blending_directional(master, st_neo, l1b_models)
    blind_power_forecast(l1b_models)


if __name__ == "__main__":
    main()
