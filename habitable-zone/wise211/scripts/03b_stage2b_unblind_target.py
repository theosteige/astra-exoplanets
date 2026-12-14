#!/usr/bin/env python3
"""
Step 3b (POST-LOCK STAGE 2b — FROZEN SINGLE-PASS TARGET UNBLINDING):
1. Verifies ./wise211/protocol.lock.json SHA-256 and Stage 2a control audit.
2. Retrieves EPIC 211904757 (Gaia DR4 660995883467817472) across all locked
   official IRSA WISE/NEOWISE archives:
     - neowiser_p1bs_psd (2014-2024 L1b)
     - allsky_4band_p1bs_psd & allsky_2band_p1bs_psd (2010 L1b)
     - unTimely neo7 (healpix_k5=1174, 2010-2020, W1 & W2 separately)
     - catwise_2020 (2010-2018)
     - unwise_2019 (W1 & W2 separately)
3. Evaluates ALL pre-registered primary, band-separated, and sensitivity
   variants in a single frozen pass without changing any cut or threshold.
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
from scipy.stats import chi2, f as f_dist
from scipy.spatial import cKDTree

sys.path.insert(0, "./wise211/scripts")
from wise_astrom_core import (
    propagate_gaia_to_mjd,
    tangent_offset_mas,
    robust_sigma,
    wls_fit_and_loo,
)

TARGET_SID = 660995883467817472
IRSA_TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
GATOR_URL = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
UNTIMELY_K5_1174_URL = (
    "https://nasa-irsa-wise.s3.us-west-2.amazonaws.com/"
    "unwise/neo7/catalogs/time_domain/healpix_k5/"
    "unwise-neo7-time_domain-healpix_k5.parquet/"
    "healpix_k0=1/healpix_k5=1174/part0.snappy.parquet"
)
SELCOLS_L1B = (
    "ra,dec,sigra,sigdec,sigradec,w1x,w1y,w2x,w2y,mjd,scan_id,frame_num,"
    "qual_frame,qi_fact,saa_sep,moon_masked,w1mpro,w1sigmpro,w1snr,w1rchi2,"
    "w2mpro,w2sigmpro,w2snr,w2rchi2,nb,na,w1sat,w2sat,cc_flags,ph_qual"
)
CW_COLS = (
    "source_name,source_id,ra,dec,sigra,sigdec,sigradec,"
    "ra_pm,dec_pm,sigra_pm,sigdec_pm,sigradec_pm,"
    "pmra,pmdec,sigpmra,sigpmdec,par_pm,par_pmsig,"
    "w1mpro,w1sigmpro,w1snr,w1rchi2,w2mpro,w2sigmpro,w2snr,w2rchi2,rchi2,"
    "w1mpro_pm,w1sigmpro_pm,w2mpro_pm,w2sigmpro_pm,rchi2_pm,"
    "w1mjdmin,w1mjdmax,w1mjdmean,w2mjdmin,w2mjdmax,w2mjdmean,meanobsmjd,"
    "nb,na,w1sat,w2sat,ab_flags,cc_flags,pmcode,chi2pmra,chi2pmdec,w1cov,w2cov"
)
UW_COLS = (
    "unwise_objid,coadd_id,ra,dec,ra_1,dec_1,ra_2,dec_2,"
    "x_1,y_1,x_2,y_2,dx_1,dy_1,dx_2,dy_2,"
    "flux_1,dflux_1,flux_2,dflux_2,qf_1,qf_2,rchi2_1,rchi2_2,"
    "fracflux_1,fracflux_2,fwhm_1,fwhm_2,spread_model_1,spread_model_2,"
    "nm_1,nm_2,primary_1,primary_2,flags_unwise_1,flags_unwise_2,flags_info_1,flags_info_2"
)

NET_LOG = []
LAST_REQ = 0.0


def rate_limit():
    global LAST_REQ
    dt = time.time() - LAST_REQ
    if dt < 0.9:
        time.sleep(0.9 - dt)
    LAST_REQ = time.time()


def verify_locks():
    with open("./wise211/protocol.lock.json") as f:
        lock = json.load(f)
    h = hashlib.sha256(open(lock["protocol_path"], "rb").read()).hexdigest()
    assert h == lock["protocol_sha256"], "PROTOCOL.md SHA-256 mismatch!"
    assert os.path.exists("./wise211/results/stage2a_untimely_control_audit.json"), "Run Stage 2a first!"
    print(f"[LOCK VERIFIED] PROTOCOL.md SHA-256 = {h} (locked {lock['locked_utc']})", flush=True)
    return lock


def parse_ipac_table(text: str) -> pd.DataFrame:
    lines = text.splitlines()
    header_cols = None
    data_lines = []
    for l in lines:
        if l.startswith("|") and header_cols is None:
            header_cols = [c.strip() for c in l.strip().strip("|").split("|")]
        elif not l.startswith("\\") and not l.startswith("|") and l.strip():
            data_lines.append(l)
    if not header_cols or not data_lines:
        return pd.DataFrame()
    ncols = len(header_cols)
    rows = [l.split() for l in data_lines if len(l.split()) == ncols]
    df = pd.DataFrame(rows, columns=header_cols)
    str_cols = {"scan_id", "cc_flags", "ph_qual", "moon_masked", "clon", "clat"}
    for c in df.columns:
        if c not in str_cols:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


def fetch_target_all_catalogs(tg: dict):
    ra, dec = float(tg["ra"]), float(tg["dec"])

    # 1. Target L1b (NEOWISE-R + AllSky 4-band + 2-band)
    p_l1b = "./wise211/data/target_l1b_all_epochs.parquet"
    if not os.path.exists(p_l1b):
        frames = []
        for cat in ["neowiser_p1bs_psd", "allsky_4band_p1bs_psd", "allsky_2band_p1bs_psd"]:
            rate_limit()
            t0 = time.time()
            r = requests.get(
                GATOR_URL,
                params={
                    "catalog": cat, "spatial": "Cone",
                    "objstr": f"{ra:.7f} {dec:.7f}", "radius": 4.5, "radunits": "arcsec",
                    "outfmt": 1, "selcols": SELCOLS_L1B,
                },
                timeout=60,
            )
            dt = time.time() - t0
            r.raise_for_status()
            df = parse_ipac_table(r.text)
            if len(df) > 0:
                df["source_id"] = TARGET_SID
                df["l1b_catalog"] = cat
                frames.append(df)
            NET_LOG.append({"utc": datetime.datetime.now(datetime.timezone.utc).isoformat(), "label": f"target_{cat}", "bytes": len(r.content), "rows": int(len(df)), "elapsed_s": round(dt, 3)})
            print(f"  Fetched target {cat}: {len(df)} rows in {dt:.1f}s", flush=True)
        df_l1b = pd.concat(frames, ignore_index=True)
        df_l1b.to_parquet(p_l1b, index=False)
    else:
        df_l1b = pd.read_parquet(p_l1b)
        print(f"  [CACHED] {p_l1b}: {len(df_l1b)} rows", flush=True)

    # 2. Target CatWISE2020 & unWISE_2019
    p_cw = "./wise211/data/target_catwise2020.parquet"
    if not os.path.exists(p_cw):
        rate_limit()
        t0 = time.time()
        q = f"SELECT {CW_COLS} FROM catwise_2020 WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.7f}, {dec:.7f}, 0.0014)) = 1"
        r = requests.get(IRSA_TAP, params={"QUERY": q, "FORMAT": "csv"}, timeout=45)
        r.raise_for_status()
        df_cw = pd.read_csv(io.StringIO(r.text))
        df_cw.to_parquet(p_cw, index=False)
        NET_LOG.append({"utc": datetime.datetime.now(datetime.timezone.utc).isoformat(), "label": "target_catwise2020", "bytes": len(r.content), "rows": int(len(df_cw)), "elapsed_s": round(time.time() - t0, 3)})
        print(f"  Fetched target catwise_2020: {len(df_cw)} rows", flush=True)
    else:
        df_cw = pd.read_parquet(p_cw)

    p_uw = "./wise211/data/target_unwise2019.parquet"
    if not os.path.exists(p_uw):
        rate_limit()
        t0 = time.time()
        q = f"SELECT {UW_COLS} FROM unwise_2019 WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.7f}, {dec:.7f}, 0.0014)) = 1"
        r = requests.get(IRSA_TAP, params={"QUERY": q, "FORMAT": "csv"}, timeout=45)
        r.raise_for_status()
        df_uw = pd.read_csv(io.StringIO(r.text))
        df_uw.to_parquet(p_uw, index=False)
        NET_LOG.append({"utc": datetime.datetime.now(datetime.timezone.utc).isoformat(), "label": "target_unwise2019", "bytes": len(r.content), "rows": int(len(df_uw)), "elapsed_s": round(time.time() - t0, 3)})
        print(f"  Fetched target unwise_2019: {len(df_uw)} rows", flush=True)
    else:
        df_uw = pd.read_parquet(p_uw)

    # 3. Target unTimely (neo7, healpix_k5=1174)
    p_ut = "./wise211/data/target_untimely_neo7.parquet"
    if not os.path.exists(p_ut):
        con = duckdb.connect()
        con.execute("INSTALL httpfs; LOAD httpfs;")
        con.execute("SET threads=1;")
        con.execute("SET memory_limit='650MB';")
        t0 = time.time()
        tol = 0.0018
        q = f"""
        SELECT
            ra, dec, x, y, dx, dy,
            flux, dflux, qf, rchi2, fracflux, fwhm, spread_model,
            CAST(coadd_id AS VARCHAR) AS coadd_id, band, "primary" AS is_primary,
            flags_unwise, flags_info, EPOCH, FORWARD, MJDMIN, MJDMAX, MJDMEAN
        FROM read_parquet('{UNTIMELY_K5_1174_URL}')
        WHERE ABS(ra - {ra:.7f}) < {tol}
          AND ABS(dec - {dec:.7f}) < {tol}
          AND flux > 50.0
        """
        df_ut = con.execute(q).df()
        dt = time.time() - t0
        con.close()
        df_ut["source_id"] = TARGET_SID
        df_ut.to_parquet(p_ut, index=False)
        NET_LOG.append({"utc": datetime.datetime.now(datetime.timezone.utc).isoformat(), "label": "target_untimely_neo7", "rows": int(len(df_ut)), "elapsed_s": round(dt, 3)})
        print(f"  Fetched target unTimely neo7: {len(df_ut)} rows in {dt:.1f}s", flush=True)
    else:
        df_ut = pd.read_parquet(p_ut)

    if NET_LOG:
        with open("./wise211/raw_meta/network_log_step3b.json", "w") as f:
            json.dump(NET_LOG, f, indent=2)
    return df_l1b, df_cw, df_uw, df_ut


def hotelling_stats(dx, dy, cov2, dof_ctrl):
    inv_c = np.linalg.inv(cov2)
    v = np.array([dx, dy], dtype=float)
    d2 = float(v @ inv_c @ v)
    mahal = float(np.sqrt(max(d2, 0.0)))
    p_chi2 = float(chi2.sf(d2, df=2))
    # Exact finite-sample Hotelling T^2 -> F(2, dof_ctrl - 1)
    f_val = d2 * (dof_ctrl - 1.0) / (2.0 * dof_ctrl)
    p_hot = float(f_dist.sf(f_val, 2, dof_ctrl - 1))
    return d2, mahal, p_chi2, p_hot


def run_frozen_evaluation(tg, df_l1b_tgt, df_cw_tgt, df_uw_tgt, df_ut_tgt):
    ra_t, dec_t = float(tg["ra"]), float(tg["dec"])
    pmra_t, pmdec_t, plx_t = float(tg["pmra"]), float(tg["pmdec"]), float(tg["parallax"])
    bprp_t = float(tg["bp_rp"])
    cosd = np.cos(np.deg2rad(dec_t))

    master = pd.read_parquet("./wise211/data/gaia_dr4_controls_master.parquet")
    l1b_ctrl = pd.read_parquet("./wise211/data/l1b_controls_all_epochs_blind.parquet")
    cw_ctrl = pd.read_parquet("./wise211/data/catwise2020_field30_blind.parquet")
    uw_ctrl = pd.read_parquet("./wise211/data/unwise2019_field30_blind.parquet")
    with open("./wise211/results/stage2a_untimely_control_audit.json") as f:
        ut_audit = json.load(f)

    # === 1. PREPARE TARGET L1b EXPOSURES ===
    tl = df_l1b_tgt.copy()
    ra_p, dec_p, plx_ra, plx_dec = propagate_gaia_to_mjd(
        ra_t, dec_t, pmra_t, pmdec_t, plx_t, tl["mjd"].values, include_parallax=True
    )
    tl["dra"], tl["ddec"] = tangent_offset_mas(tl["ra"].values, tl["dec"].values, ra_p, dec_p)
    tl["sep_mas"] = np.hypot(tl["dra"], tl["ddec"])
    doy_rel = (tl["mjd"].values - 55306.0) % 365.25
    tl["season"] = np.where((doy_rel < 90.0) | (doy_rel > 275.0), 1, 0)
    tl["frame_key"] = tl["l1b_catalog"].astype(str) + "_" + tl["scan_id"].astype(str) + "_" + tl["frame_num"].astype(int).astype(str)

    q_ok_t = (
        (tl["sep_mas"] < 2000.0) &
        (tl["qual_frame"] > 0) &
        (tl["qi_fact"] >= 0.9) &
        (tl["saa_sep"] >= 5.0) &
        (tl["moon_masked"].astype(str).str.slice(0, 2) == "00") &
        (tl["cc_flags"].astype(str).str.slice(0, 2) == "00") &
        (tl["nb"] == 1) &
        (tl["w1sat"].fillna(0) == 0) &
        (tl["w2sat"].fillna(0) == 0)
    )
    tl_clean = tl[q_ok_t].copy()
    t_neo = tl_clean[tl_clean["l1b_catalog"] == "neowiser_p1bs_psd"].copy()
    t_as = tl_clean[tl_clean["l1b_catalog"].isin(["allsky_4band_p1bs_psd", "allsky_2band_p1bs_psd"])].copy()

    # Check nb > 1 fraction for target (16" SE neighbor check!)
    nb_counts = tl[tl["sep_mas"] < 2000.0]["nb"].value_counts().to_dict()
    print(f"\n=== TARGET L1b DIAGNOSTICS ===")
    print(f"  Total raw rows (<2\"): {len(tl[tl['sep_mas']<2000.0])}, nb counts: {nb_counts}")
    print(f"  Clean NEOWISE-R exposures: {len(t_neo)} (MJD {t_neo['mjd'].min():.2f}..{t_neo['mjd'].max():.2f}, mean={t_neo['mjd'].mean():.2f} -> {2017.5 + (t_neo['mjd'].mean()-57935.625)/365.25:.3f})")
    print(f"  Clean AllSky 2010 exposures: {len(t_as)}")
    print(f"  Target NEOWISE-R median W1={t_neo['w1mpro'].median():.3f} (SNR={t_neo['w1snr'].median():.1f}), W2={t_neo['w2mpro'].median():.3f} (SNR={t_neo['w2snr'].median():.1f})")
    # Exact Fisher W1/W2 weighting from target's OWN measured SNRs (cross-check against blind control prediction 0.706/0.294!)
    i1_t = (t_neo["w1snr"].median() / 6.1) ** 2
    i2_t = (t_neo["w2snr"].median() / 6.4) ** 2
    print(f"  Target empirical W1/W2 L1b Fisher weights: f_W1={i1_t/(i1_t+i2_t):.3f}, f_W2={i2_t/(i1_t+i2_t):.3f} (pre-lock blind prediction: 0.706/0.294)")

    # Clip target NEOWISE-R at 3.5*MAD identically to controls
    def agg_star_l1b(df):
        ma, sa = np.median(df["dra"]), max(robust_sigma(df["dra"]), 20.0)
        md, sd = np.median(df["ddec"]), max(robust_sigma(df["ddec"]), 20.0)
        gk = df[(np.abs(df["dra"] - ma) < 3.5 * sa) & (np.abs(df["ddec"] - md) < 3.5 * sd)].copy()
        g1, g0 = gk[gk["season"] == 1], gk[gk["season"] == 0]
        ba = 0.5 * (g1["dra"].mean() + g0["dra"].mean()) if (len(g1) >= 5 and len(g0) >= 5) else gk["dra"].mean()
        bd = 0.5 * (g1["ddec"].mean() + g0["ddec"].mean()) if (len(g1) >= 5 and len(g0) >= 5) else gk["ddec"].mean()
        dt = (gk["mjd"].values - 58500.0) / 365.25
        sl_a, int_a = np.polyfit(dt, gk["dra"].values, 1)
        sl_d, int_d = np.polyfit(dt, gk["ddec"].values, 1)
        # Formal slope uncertainty
        res_a = gk["dra"].values - (sl_a * dt + int_a)
        res_d = gk["ddec"].values - (sl_d * dt + int_d)
        sxx = np.sum((dt - dt.mean())**2)
        e_sla = np.sqrt(np.sum(res_a**2) / (len(gk) - 2) / sxx)
        e_sld = np.sqrt(np.sum(res_d**2) / (len(gk) - 2) / sxx)
        return {
            "gk": gk, "n": len(gk), "n_sp": len(g1), "n_fa": len(g0),
            "ba": float(ba), "bd": float(bd),
            "raw_mean_a": float(gk["dra"].mean()), "raw_mean_d": float(gk["ddec"].mean()),
            "sp_a": float(g1["dra"].mean()), "sp_d": float(g1["ddec"].mean()),
            "fa_a": float(g0["dra"].mean()), "fa_d": float(g0["ddec"].mean()),
            "diff_a": float(g1["dra"].mean() - g0["dra"].mean()),
            "diff_d": float(g1["ddec"].mean() - g0["ddec"].mean()),
            "sem_a": float(gk["dra"].std(ddof=1) / np.sqrt(len(gk))),
            "sem_d": float(gk["ddec"].std(ddof=1) / np.sqrt(len(gk))),
            "sl_a": float(sl_a), "sl_d": float(sl_d), "e_sla": float(e_sla), "e_sld": float(e_sld),
            "w1": float(gk["w1mpro"].median()), "w2": float(gk["w2mpro"].median()),
            "mjd_mean": float(gk["mjd"].mean()),
        }

    t_agg = agg_star_l1b(t_neo)
    t_as_agg = agg_star_l1b(t_as) if len(t_as) >= 10 else None

    # === 2. REBUILD FROZEN CONTROL PLATES (EXACTLY AS IN PROTOCOL) ===
    st_ref = pd.read_csv("./wise211/results/blind_l1b_controls_loo.csv")
    w_ref = 1.0 / (st_ref["sem_a"].values**2 + 5.0**2)
    br22 = st_ref["w1"].between(9.5, 12.2).values
    br26 = st_ref["w1"].between(9.5, 12.5).values

    variants = []

    def eval_l1b_variant(vname, df_c, X_c, w_c, x_t, tgt_a, tgt_d, mask_cal=None, extra_note=""):
        ba_c, _, _, r_a, _, cov_b_unsc = wls_fit_and_loo(X_c, df_c["ba"].values, w_c)
        bd_c, _, _, r_d, _, _ = wls_fit_and_loo(X_c, df_c["bd"].values, w_c)
        da = float(tgt_a - x_t @ ba_c)
        dd = float(tgt_d - x_t @ bd_c)
        m_c = mask_cal if mask_cal is not None else np.ones(len(df_c), dtype=bool)
        ra_m, rd_m = r_a[m_c], r_d[m_c]
        n_cal = int(m_c.sum())
        dof = max(n_cal - X_c.shape[1], 3)
        h_tgt = float(x_t @ cov_b_unsc @ x_t * np.mean(w_c))
        cov2 = np.cov(np.vstack([ra_m, rd_m]), ddof=1) * (1.0 + h_tgt)
        sig_a, sig_d = float(np.sqrt(cov2[0, 0])), float(np.sqrt(cov2[1, 1]))
        rho = float(cov2[0, 1] / (sig_a * sig_d))
        d2, mahal, p_chi2, p_hot = hotelling_stats(da, dd, cov2, dof)
        # Empirical percentile of target d2 among calibration controls
        inv_c0 = np.linalg.inv(np.cov(np.vstack([ra_m, rd_m]), ddof=1))
        ctrl_d2 = np.array([np.array([ra_m[i], rd_m[i]]) @ inv_c0 @ np.array([ra_m[i], rd_m[i]]) for i in range(n_cal)])
        pct = float(100.0 * np.mean(ctrl_d2 <= d2))
        rec = {
            "variant": vname, "n_ref": int(len(df_c)), "n_cal": n_cal, "dof": dof,
            "dra_mas": da, "ddec_mas": dd, "amp_mas": float(np.hypot(da, dd)),
            "pa_deg": float((np.rad2deg(np.arctan2(da, dd)) + 360.0) % 360.0),
            "sig_ra_mas": sig_a, "sig_dec_mas": sig_d, "rho": rho,
            "d2": d2, "mahal_sig": mahal, "p_chi2": p_chi2, "p_hotelling": p_hot,
            "ctrl_pct": pct, "h_tgt": h_tgt, "note": extra_note,
        }
        variants.append(rec)
        return rec, cov2, ba_c, bd_c

    # V0: Frozen Primary NEOWISE-R M1_lin_xy (N=37 plate, bright N=22 covariance)
    X_m1 = np.column_stack([np.ones(len(st_ref)), st_ref["xn"], st_ref["yn"]])
    v0, cov_v0, ba_v0, bd_v0 = eval_l1b_variant(
        "V0_L1b_primary", st_ref, X_m1, w_ref, np.array([1.0, 0.0, 0.0]),
        t_agg["ba"], t_agg["bd"], mask_cal=br22, extra_note="Frozen Primary: NEOWISE-R 2014-2024 M1_lin_xy"
    )

    # V0_boot84: conservative 84th-percentile bootstrap inflation of V0 covariance
    rng = np.random.default_rng(211904757)
    ra_22 = st_ref.loc[br22, "l1b_ra_loo"].values
    rd_22 = st_ref.loc[br22, "l1b_dec_loo"].values
    bs_sa = [np.std(rng.choice(ra_22, len(ra_22), replace=True), ddof=1) for _ in range(2000)]
    bs_sd = [np.std(rng.choice(rd_22, len(rd_22), replace=True), ddof=1) for _ in range(2000)]
    scale_a = float(np.percentile(bs_sa, 84) / np.std(ra_22, ddof=1))
    scale_d = float(np.percentile(bs_sd, 84) / np.std(rd_22, ddof=1))
    cov_v0_b84 = cov_v0.copy()
    cov_v0_b84[0, 0] *= scale_a**2; cov_v0_b84[1, 1] *= scale_d**2; cov_v0_b84[0, 1] *= scale_a * scale_d; cov_v0_b84[1, 0] = cov_v0_b84[0, 1]
    d2_b84, mah_b84, pc_b84, ph_b84 = hotelling_stats(v0["dra_mas"], v0["ddec_mas"], cov_v0_b84, v0["dof"])
    variants.append({
        **v0, "variant": "V0_L1b_primary_boot84",
        "sig_ra_mas": float(np.sqrt(cov_v0_b84[0, 0])), "sig_dec_mas": float(np.sqrt(cov_v0_b84[1, 1])),
        "d2": d2_b84, "mahal_sig": mah_b84, "p_chi2": pc_b84, "p_hotelling": ph_b84,
        "note": f"Boot84 conservative scale=({scale_a:.3f},{scale_d:.3f})",
    })

    # V0b: Fit M1_lin_xy ONLY on bright W1<=12.5 controls (N=26)
    st_b26 = st_ref[br26].reset_index(drop=True)
    X_b26 = np.column_stack([np.ones(len(st_b26)), st_b26["xn"], st_b26["yn"]])
    w_b26 = 1.0 / (st_b26["sem_a"].values**2 + 5.0**2)
    eval_l1b_variant("V0b_L1b_W1le12p5", st_b26, X_b26, w_b26, np.array([1.0, 0.0, 0.0]), t_agg["ba"], t_agg["bd"])

    # V0c: M4_quad_xy
    X_q = np.column_stack([np.ones(len(st_ref)), st_ref["xn"], st_ref["yn"], st_ref["xn"]**2, st_ref["xn"]*st_ref["yn"], st_ref["yn"]**2])
    eval_l1b_variant("V0c_L1b_quad", st_ref, X_q, w_ref, np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0]), t_agg["ba"], t_agg["bd"], mask_cal=br22)

    # V0d: M2_lin_xy_w1
    X_w1 = np.column_stack([np.ones(len(st_ref)), st_ref["xn"], st_ref["yn"], st_ref["w1"] - 11.1])
    eval_l1b_variant("V0d_L1b_w1mag", st_ref, X_w1, w_ref, np.array([1.0, 0.0, 0.0, t_agg["w1"] - 11.1]), t_agg["ba"], t_agg["bd"], mask_cal=br22)

    # V0e: M3_lin_xy_bprp
    X_bp = np.column_stack([np.ones(len(st_ref)), st_ref["xn"], st_ref["yn"], st_ref["bp_rp"] - 2.4])
    eval_l1b_variant("V0e_L1b_bprp", st_ref, X_bp, w_ref, np.array([1.0, 0.0, 0.0, bprp_t - 2.4]), t_agg["ba"], t_agg["bd"], mask_cal=br22)

    # V0h & V0i: Spring-only and Fall-only scan-direction split!
    # Recompute Spring-only and Fall-only control means directly from l1b_controls_all_epochs_blind.parquet
    mc_c = l1b_ctrl.merge(master, on="source_id", suffixes=("", "_gaia"))
    rp_c, dp_c, _, _ = propagate_gaia_to_mjd(mc_c["ra_gaia"].values, mc_c["dec_gaia"].values, mc_c["pmra"].fillna(0).values, mc_c["pmdec"].fillna(0).values, mc_c["parallax"].fillna(0).values, mc_c["mjd"].values, include_parallax=True)
    mc_c["dra"], mc_c["ddec"] = tangent_offset_mas(mc_c["ra"].values, mc_c["dec"].values, rp_c, dp_c)
    mc_c["sep_mas"] = np.hypot(mc_c["dra"], mc_c["ddec"])
    qc = (mc_c["sep_mas"] < 2000.0) & (mc_c["qual_frame"] > 0) & (mc_c["qi_fact"] >= 0.9) & (mc_c["saa_sep"] >= 5.0) & (mc_c["moon_masked"].astype(str).str.slice(0,2) == "00") & (mc_c["cc_flags"].astype(str).str.slice(0,2) == "00") & (mc_c["nb"] == 1) & (mc_c["w1sat"].fillna(0) == 0) & (mc_c["w2sat"].fillna(0) == 0)
    mc_c = mc_c[qc & (mc_c["l1b_group"] == "clean_isolated_ref")].copy()
    mc_c["season"] = np.where((((mc_c["mjd"].values - 55306.0) % 365.25) < 90.0) | (((mc_c["mjd"].values - 55306.0) % 365.25) > 275.0), 1, 0)
    mc_c["frame_key"] = mc_c["l1b_catalog"].astype(str) + "_" + mc_c["scan_id"].astype(str) + "_" + mc_c["frame_num"].astype(int).astype(str)

    neo_c = mc_c[mc_c["l1b_catalog"] == "neowiser_p1bs_psd"].copy()
    for seas, sname, ta_s, td_s in [(1, "V0h_L1b_Spring_only", t_agg["sp_a"], t_agg["sp_d"]), (0, "V0i_L1b_Fall_only", t_agg["fa_a"], t_agg["fa_d"])]:
        srows = []
        for sid, g in neo_c[neo_c["season"] == seas].groupby("source_id"):
            ma, sa = np.median(g["dra"]), max(robust_sigma(g["dra"]), 20.0)
            md, sd = np.median(g["ddec"]), max(robust_sigma(g["ddec"]), 20.0)
            gk = g[(np.abs(g["dra"] - ma) < 3.5*sa) & (np.abs(g["ddec"] - md) < 3.5*sd)]
            srows.append({"source_id": sid, "xn": (gk["ra_gaia"].iloc[0]-ra_t)*cosd*60.0, "yn": (gk["dec_gaia"].iloc[0]-dec_t)*60.0, "w1": gk["w1mpro"].median(), "ba": gk["dra"].mean(), "bd": gk["ddec"].mean(), "sem_a": gk["dra"].std(ddof=1)/np.sqrt(len(gk))})
        sdf = pd.DataFrame(srows)
        Xs = np.column_stack([np.ones(len(sdf)), sdf["xn"], sdf["yn"]])
        ws = 1.0 / (sdf["sem_a"].values**2 + 5.0**2)
        eval_l1b_variant(sname, sdf, Xs, ws, np.array([1.0, 0.0, 0.0]), ta_s, td_s, mask_cal=sdf["w1"].between(9.5, 12.2).values)

    # V0g: Per-frame LOO shift + M1_lin_xy (direct shared-frame subtraction for target!)
    fcnt = neo_c.groupby("frame_key")["source_id"].nunique()
    good_f = set(fcnt[fcnt >= 5].index)
    # Build frame offsets from all 37 clean_isolated_ref stars
    frm_off = {}
    for fk, g in neo_c[neo_c["frame_key"].isin(good_f)].groupby("frame_key"):
        w = 1.0 / (np.maximum(g["sigra"].values*1000.0, 25.0)**2 + 40.0**2)
        frm_off[fk] = (float((w*g["dra"].values).sum()/w.sum()), float((w*g["ddec"].values).sum()/w.sum()))
    t_f = t_agg["gk"][t_agg["gk"]["frame_key"].isin(frm_off)].copy()
    t_f["dra_f"] = [r.dra - frm_off[r.frame_key][0] for r in t_f.itertuples()]
    t_f["ddec_f"] = [r.ddec - frm_off[r.frame_key][1] for r in t_f.itertuples()]
    tf1, tf0 = t_f[t_f["season"] == 1], t_f[t_f["season"] == 0]
    tfa = 0.5*(tf1["dra_f"].mean() + tf0["dra_f"].mean())
    tfd = 0.5*(tf1["ddec_f"].mean() + tf0["ddec_f"].mean())
    # Control per-frame LOO table
    c_f = neo_c[neo_c["frame_key"].isin(good_f)].copy()
    ea_c = np.zeros(len(c_f)); ed_c = np.zeros(len(c_f))
    for fk, g in c_f.groupby("frame_key"):
        w = 1.0 / (np.maximum(g["sigra"].values*1000.0, 25.0)**2 + 40.0**2)
        tw = w.sum(); twa = (w*g["dra"].values).sum(); twd = (w*g["ddec"].values).sum()
        for sid, gs in g.groupby("source_id"):
            idx_s = c_f.index.get_indexer(gs.index)
            ws = 1.0 / (np.maximum(gs["sigra"].values*1000.0, 25.0)**2 + 40.0**2)
            wo = tw - ws.sum()
            ea_c[idx_s] = gs["dra"].values - (twa - (ws*gs["dra"].values).sum())/wo
            ed_c[idx_s] = gs["ddec"].values - (twd - (ws*gs["ddec"].values).sum())/wo
    c_f["dra_f"] = ea_c; c_f["ddec_f"] = ed_c
    frows = []
    for sid, g in c_f.groupby("source_id"):
        g1, g0 = g[g["season"]==1], g[g["season"]==0]
        frows.append({"source_id": sid, "xn": (g["ra_gaia"].iloc[0]-ra_t)*cosd*60.0, "yn": (g["dec_gaia"].iloc[0]-dec_t)*60.0, "w1": g["w1mpro"].median(), "ba": 0.5*(g1["dra_f"].mean()+g0["dra_f"].mean()), "bd": 0.5*(g1["ddec_f"].mean()+g0["ddec_f"].mean()), "sem_a": g["dra_f"].std(ddof=1)/np.sqrt(len(g))})
    fdf = pd.DataFrame(frows)
    Xf = np.column_stack([np.ones(len(fdf)), fdf["xn"], fdf["yn"]])
    wf = 1.0 / (fdf["sem_a"].values**2 + 5.0**2)
    eval_l1b_variant("V0g_L1b_per_frame", fdf, Xf, wf, np.array([1.0, 0.0, 0.0]), tfa, tfd, mask_cal=fdf["w1"].between(9.5, 12.2).values, extra_note=f"Target matched {len(t_f)}/{t_agg['n']} shared frames")

    # V0j: AllSky 2010 L1b independently calibrated!
    if t_as_agg is not None:
        as_c = mc_c[mc_c["l1b_catalog"].isin(["allsky_4band_p1bs_psd", "allsky_2band_p1bs_psd"])].copy()
        arows = []
        for sid, g in as_c.groupby("source_id"):
            if len(g) < 8: continue
            ma, sa = np.median(g["dra"]), max(robust_sigma(g["dra"]), 25.0)
            md, sd = np.median(g["ddec"]), max(robust_sigma(g["ddec"]), 25.0)
            gk = g[(np.abs(g["dra"]-ma)<3.5*sa) & (np.abs(g["ddec"]-md)<3.5*sd)]
            g1, g0 = gk[gk["season"]==1], gk[gk["season"]==0]
            ba_v = 0.5*(g1["dra"].mean()+g0["dra"].mean()) if (len(g1)>=3 and len(g0)>=3) else gk["dra"].mean()
            bd_v = 0.5*(g1["ddec"].mean()+g0["ddec"].mean()) if (len(g1)>=3 and len(g0)>=3) else gk["ddec"].mean()
            arows.append({"source_id": sid, "xn": (gk["ra_gaia"].iloc[0]-ra_t)*cosd*60.0, "yn": (gk["dec_gaia"].iloc[0]-dec_t)*60.0, "w1": gk["w1mpro"].median(), "ba": ba_v, "bd": bd_v, "sem_a": gk["dra"].std(ddof=1)/np.sqrt(len(gk))})
        adf = pd.DataFrame(arows)
        Xa = np.column_stack([np.ones(len(adf)), adf["xn"], adf["yn"]])
        wa = 1.0 / (adf["sem_a"].values**2 + 15.0**2)
        eval_l1b_variant("V0j_L1b_AllSky2010", adf, Xa, wa, np.array([1.0, 0.0, 0.0]), t_as_agg["ba"], t_as_agg["bd"], mask_cal=adf["w1"].between(9.5, 12.2).values, extra_note=f"2010 epoch N_exp={t_as_agg['n']}")

    # === 3. TARGET UNTIMELY (W1 & W2 SEPARATELY, 2010-2020, 16 EPOCHS) ===
    tu = df_ut_tgt.copy()
    rp_u, dp_u, _, _ = propagate_gaia_to_mjd(ra_t, dec_t, pmra_t, pmdec_t, plx_t, tu["MJDMEAN"].values, include_parallax=True)
    tu["dra"], tu["ddec"] = tangent_offset_mas(tu["ra"].values, tu["dec"].values, rp_u, dp_u)
    tu["sep_mas"] = np.hypot(tu["dra"], tu["ddec"])
    tu["mag"] = 22.5 - 2.5 * np.log10(np.maximum(tu["flux"], 1.0))
    tu = tu[(tu["sep_mas"] < 2500.0) & (tu["is_primary"] == 1) & (tu["coadd_id"] == "1300p181")].copy()
    tu = tu.sort_values("sep_mas").drop_duplicates(["band", "EPOCH"]).copy()

    print(f"\n=== TARGET UNTIMELY (neo7, tile 1300p181, W1 & W2 SEPARATELY) ===")
    ut_res = {}
    for band, bname in [(1, "W1"), (2, "W2")]:
        sb = tu[tu["band"] == band].copy()
        ep_models = ut_audit["bands"][bname]["ep_models"]
        # Apply frozen per-epoch linear plate at (xn=0, yn=0) -> subtract ba[0], bd[0]!
        ra_c, dec_c = [], []
        for r in sb.itertuples():
            em = ep_models[str(int(r.EPOCH))]
            ra_c.append(r.dra - em["ba"][0])
            dec_c.append(r.ddec - em["bd"][0])
        sb["ra_ep"] = ra_c; sb["dec_ep"] = dec_c
        g0, g1 = sb[sb["FORWARD"] == 0], sb[sb["FORWARD"] == 1]
        ra_lin = float(0.5 * (g0["ra_ep"].mean() + g1["ra_ep"].mean()))
        dec_lin = float(0.5 * (g0["dec_ep"].mean() + g1["dec_ep"].mean()))
        fwd_ra = float(g1["ra_ep"].mean() - g0["ra_ep"].mean())
        fwd_dec = float(g1["dec_ep"].mean() - g0["dec_ep"].mean())
        # Subtract frozen 1st-harmonic pixel-phase correction at target's median (x, y)
        px = 2 * np.pi * (float(sb["x"].median()) % 1.0)
        py = 2 * np.pi * (float(sb["y"].median()) % 1.0)
        xph = np.array([1.0, np.sin(px), np.cos(px), np.sin(py), np.cos(py)])
        b_ph_a = np.array(ut_audit["bands"][bname]["phase_coeffs_ra"])
        b_ph_d = np.array(ut_audit["bands"][bname]["phase_coeffs_dec"])
        da_ut = float(ra_lin - xph @ b_ph_a)
        dd_ut = float(dec_lin - xph @ b_ph_d)

        # Control covariance for this band from stage2a_untimely_{bname}_controls_loo.csv
        ut_c = pd.read_csv(f"./wise211/results/stage2a_untimely_{bname}_controls_loo.csv")
        ut_br = ut_c[ut_c["mag"].between(9.5, 12.6)]
        cov_b = np.cov(np.vstack([ut_br["ra_cal"].values, ut_br["dec_cal"].values]), ddof=1)
        dof_b = max(len(ut_br) - 5, 5)
        d2_u, mah_u, pc_u, ph_u = hotelling_stats(da_ut, dd_ut, cov_b, dof_b)
        inv_b = np.linalg.inv(cov_b)
        cd2 = np.array([np.array([r.ra_cal, r.dec_cal]) @ inv_b @ np.array([r.ra_cal, r.dec_cal]) for r in ut_br.itertuples()])
        pct_u = float(100.0 * np.mean(cd2 <= d2_u))
        print(f"  unTimely {bname}: N_ep={len(sb)} (FWD0={len(g0)}, FWD1={len(g1)}), med mag={sb['mag'].median():.3f}, med fracflux={sb['fracflux'].median():.5f}, med qf={sb['qf'].median():.4f}")
        print(f"    (dRA*, dDec) = ({da_ut:+.2f}, {dd_ut:+.2f}) mas +/- ({np.sqrt(cov_b[0,0]):.2f}, {np.sqrt(cov_b[1,1]):.2f}) mas | Mahal={mah_u:.2f}sig, p_Hot={ph_u:.3f}, pct={pct_u:.1f}% | FWD1-FWD0=({fwd_ra:+.1f},{fwd_dec:+.1f}) mas")
        ut_res[bname] = {
            "n_ep": int(len(sb)), "mjd_mean": float(sb["MJDMEAN"].mean()),
            "mag_med": float(sb["mag"].median()), "fracflux_med": float(sb["fracflux"].median()),
            "qf_med": float(sb["qf"].median()), "x_med": float(sb["x"].median()), "y_med": float(sb["y"].median()),
            "dra_mas": da_ut, "ddec_mas": dd_ut, "dra_nophase_mas": ra_lin, "ddec_nophase_mas": dec_lin,
            "fwd_diff_mas": [fwd_ra, fwd_dec], "cov_mas2": cov_b.tolist(),
            "mahal_sig": mah_u, "p_hotelling": ph_u, "ctrl_pct": pct_u,
        }
        variants.append({
            "variant": f"V{band}_unTimely_{bname}", "n_ref": int(len(ut_c)), "n_cal": int(len(ut_br)), "dof": dof_b,
            "dra_mas": da_ut, "ddec_mas": dd_ut, "amp_mas": float(np.hypot(da_ut, dd_ut)),
            "pa_deg": float((np.rad2deg(np.arctan2(da_ut, dd_ut)) + 360.0) % 360.0),
            "sig_ra_mas": float(np.sqrt(cov_b[0,0])), "sig_dec_mas": float(np.sqrt(cov_b[1,1])),
            "rho": float(cov_b[0,1]/np.sqrt(cov_b[0,0]*cov_b[1,1])),
            "d2": d2_u, "mahal_sig": mah_u, "p_chi2": pc_u, "p_hotelling": ph_u,
            "ctrl_pct": pct_u, "h_tgt": np.nan, "note": f"unTimely neo7 {bname} only (fracflux={sb['fracflux'].median():.4f})",
        })

    # 4D joint unTimely (W1, W2) Mahalanobis test + internal (W2 - W1)
    v4 = np.array([ut_res["W1"]["dra_mas"], ut_res["W1"]["ddec_mas"], ut_res["W2"]["dra_mas"], ut_res["W2"]["ddec_mas"]])
    cov4 = np.array(ut_audit["cov_4d"]["cov_mas2"])
    d2_4d = float(v4 @ np.linalg.inv(cov4) @ v4)
    p_4d = float(chi2.sf(d2_4d, df=4))
    w21_ra = ut_res["W2"]["dra_mas"] - ut_res["W1"]["dra_mas"]
    w21_dec = ut_res["W2"]["ddec_mas"] - ut_res["W1"]["ddec_mas"]
    print(f"  4D Joint unTimely (W1,W2): chi2={d2_4d:.2f} (dof=4, p={p_4d:.3f}) | Internal (W2-W1)=({w21_ra:+.2f}, {w21_dec:+.2f}) mas (ctrl RMS={ut_audit['cov_4d']['w2_minus_w1_rms_mas'][0]:.1f}, {ut_audit['cov_4d']['w2_minus_w1_rms_mas'][1]:.1f} mas)")

    # === 4. TARGET CatWISE2020 (M1_lin_xy + differential PM) ===
    g_f30 = master[master["in_field30"] & master["gaia_clean_single"] & (master["nn_gaia_arcsec"] >= 15.0)].copy().reset_index(drop=True)
    rp_cw, dp_cw, _, _ = propagate_gaia_to_mjd(g_f30["ra"].values, g_f30["dec"].values, g_f30["pmra"].values, g_f30["pmdec"].values, g_f30["parallax"].values, np.full(len(g_f30), 57170.0), include_parallax=False)
    tree_cw = cKDTree(np.column_stack([cw_ctrl["ra_pm"].values * cosd, cw_ctrl["dec_pm"].values]) * 3600.0)
    dist, idx = tree_cw.query(np.column_stack([rp_cw * cosd, dp_cw]) * 3600.0)
    ok = dist < 2.0
    gcw = g_f30[ok].reset_index(drop=True); cwm = cw_ctrl.iloc[idx[ok]].reset_index(drop=True)
    gcw["ba"], gcw["bd"] = tangent_offset_mas(cwm["ra_pm"].values, cwm["dec_pm"].values, rp_cw[ok], dp_cw[ok])
    gcw["w1"] = cwm["w1mpro"].values; gcw["ab"] = cwm["ab_flags"].astype(str).values; gcw["nb"] = cwm["nb"].values
    gcw["xn"] = (gcw["ra"] - ra_t)*cosd*60.0; gcw["yn"] = (gcw["dec"] - dec_t)*60.0
    cl_cw = gcw[(gcw["w1"].between(9.0, 13.2)) & (gcw["ab"] == "00") & (gcw["nb"] == 1)].copy().reset_index(drop=True)
    cl_cw["sem_a"] = 5.0

    cw_t = df_cw_tgt.iloc[0]
    rp_tcw, dp_tcw, _, _ = propagate_gaia_to_mjd(ra_t, dec_t, pmra_t, pmdec_t, plx_t, 57170.0, include_parallax=False)
    dra_tcw, ddec_tcw = tangent_offset_mas(float(cw_t["ra_pm"]), float(cw_t["dec_pm"]), float(np.asarray(rp_tcw).flat[0]), float(np.asarray(dp_tcw).flat[0]))
    Xcw = np.column_stack([np.ones(len(cl_cw)), cl_cw["xn"], cl_cw["yn"]])
    v_cw, cov_cw, _, _ = eval_l1b_variant(
        "V3_CatWISE2020", cl_cw, Xcw, np.ones(len(cl_cw)), np.array([1.0, 0.0, 0.0]),
        float(dra_tcw), float(ddec_tcw), mask_cal=cl_cw["w1"].between(9.5, 12.2).values,
        extra_note=f"MJD=57170, ab={cw_t['ab_flags']}, nb={cw_t['nb']}, W1={cw_t['w1mpro']:.3f}, W2={cw_t['w2mpro']:.3f}"
    )
    dpmra_cw = float(cw_t["pmra"] * 1000.0 - pmra_t)
    dpmdec_cw = float(cw_t["pmdec"] * 1000.0 - pmdec_t)
    print(f"\n=== TARGET CatWISE2020 ===")
    print(f"  source_name={cw_t['source_name']}, W1={cw_t['w1mpro']:.3f}, W2={cw_t['w2mpro']:.3f}, nb={cw_t['nb']}, ab={cw_t['ab_flags']}")
    print(f"  Calibrated (dRA*, dDec) = ({v_cw['dra_mas']:+.2f}, {v_cw['ddec_mas']:+.2f}) +/- ({v_cw['sig_ra_mas']:.2f}, {v_cw['sig_dec_mas']:.2f}) mas | Mahal={v_cw['mahal_sig']:.2f}sig, p_Hot={v_cw['p_hotelling']:.3f}")
    print(f"  CatWISE PM - Gaia PM = ({dpmra_cw:+.2f} +/- {cw_t['sigpmra']*1000:.2f}, {dpmdec_cw:+.2f} +/- {cw_t['sigpmdec']*1000:.2f}) mas/yr")

    # === 5. TARGET unWISE_2019 (W1 & W2 SEPARATE CROSS-CHECK) ===
    rp_uw, dp_uw, _, _ = propagate_gaia_to_mjd(g_f30["ra"].values, g_f30["dec"].values, g_f30["pmra"].values, g_f30["pmdec"].values, g_f30["parallax"].values, np.full(len(g_f30), 57023.0), include_parallax=False)
    tree_uw = cKDTree(np.column_stack([uw_ctrl["ra"].values * cosd, uw_ctrl["dec"].values]) * 3600.0)
    du, iu = tree_uw.query(np.column_stack([rp_uw * cosd, dp_uw]) * 3600.0)
    oku = du < 2.0
    guw = g_f30[oku].reset_index(drop=True); uwm = uw_ctrl.iloc[iu[oku]].reset_index(drop=True)
    uw_t = df_uw_tgt.iloc[0]
    for b in [1, 2]:
        wmag = 22.5 - 2.5 * np.log10(np.maximum(uwm[f"flux_{b}"].values, 1.0))
        dra_0, ddec_0 = tangent_offset_mas(uwm[f"ra_{b}"].values, uwm[f"dec_{b}"].values, guw["ra"].values, guw["dec"].values)
        okb = np.isfinite(dra_0) & (wmag > 9.5) & (wmag < 13.5) & (uwm[f"fracflux_{b}"].values > 0.9) & (uwm[f"flags_unwise_{b}"].values == 0)
        pm_all = np.concatenate([guw.loc[okb, "pmra"].values, guw.loc[okb, "pmdec"].values])
        dr_all = np.concatenate([dra_0[okb], ddec_0[okb]])
        dt_est = float(np.polyfit(pm_all, dr_all, 1)[0])
        mjd_eff = 57935.625 + dt_est * 365.25
        re, de, _, _ = propagate_gaia_to_mjd(guw.loc[okb,"ra"].values, guw.loc[okb,"dec"].values, guw.loc[okb,"pmra"].values, guw.loc[okb,"pmdec"].values, guw.loc[okb,"parallax"].values, np.full(okb.sum(), mjd_eff), include_parallax=False)
        dr_c, dd_c = tangent_offset_mas(uwm.loc[okb, f"ra_{b}"].values, uwm.loc[okb, f"dec_{b}"].values, re, de)
        rt_e, dt_e, _, _ = propagate_gaia_to_mjd(ra_t, dec_t, pmra_t, pmdec_t, plx_t, mjd_eff, include_parallax=False)
        dr_t, dd_t = tangent_offset_mas(float(uw_t[f"ra_{b}"]), float(uw_t[f"dec_{b}"]), float(np.asarray(rt_e).flat[0]), float(np.asarray(dt_e).flat[0]))
        df_u = pd.DataFrame({"xn": (guw.loc[okb,"ra"].values - ra_t)*cosd*60.0, "yn": (guw.loc[okb,"dec"].values - dec_t)*60.0, "ba": dr_c, "bd": dd_c, "w": wmag[okb], "x": uwm.loc[okb, f"x_{b}"].values, "y": uwm.loc[okb, f"y_{b}"].values})
        px_u = 2*np.pi*(df_u["x"].values % 1.0); py_u = 2*np.pi*(df_u["y"].values % 1.0)
        Xu = np.column_stack([np.ones(len(df_u)), df_u["xn"], df_u["yn"], np.sin(px_u), np.cos(px_u), np.sin(py_u), np.cos(py_u)])
        px_t = 2*np.pi*(float(uw_t[f"x_{b}"]) % 1.0); py_t = 2*np.pi*(float(uw_t[f"y_{b}"]) % 1.0)
        xt_u = np.array([1.0, 0.0, 0.0, np.sin(px_t), np.cos(px_t), np.sin(py_t), np.cos(py_t)])
        eval_l1b_variant(f"V{3+b}_unWISE2019_W{b}", df_u, Xu, np.ones(len(df_u)), xt_u, float(dr_t), float(dd_t), mask_cal=df_u["w"].between(9.5, 12.5).values, extra_note=f"eff_ep={2017.5+dt_est:.2f}, fracflux={uw_t[f'fracflux_{b}']:.4f}")

    # === 6. TARGET 16" SE PROPER-MOTION BLENDING & SCAN-REVERSAL AUDIT ===
    # Neighbor PA = 157.0 deg -> unit vector (sin(157), cos(157))
    pa_nb = np.deg2rad(157.0)
    ux_nb, uy_nb = np.sin(pa_nb), np.cos(pa_nb)
    # Subtract control median drift to get calibrated differential drift
    ctrl_sla = float(st_ref["sl_a"].median()); ctrl_sld = float(st_ref["sl_d"].median())
    dsl_a = t_agg["sl_a"] - ctrl_sla; dsl_d = t_agg["sl_d"] - ctrl_sld
    sl_par = dsl_a * ux_nb + dsl_d * uy_nb
    sl_perp = -dsl_a * uy_nb + dsl_d * ux_nb
    # Scan reversal (Spring - Fall) minus control median
    ctrl_diff_a = float(st_ref["diff_a"].median()); ctrl_diff_d = float(st_ref["diff_d"].median())
    t_rev_a = t_agg["diff_a"] - ctrl_diff_a; t_rev_d = t_agg["diff_d"] - ctrl_diff_d

    print(f"\n=== TARGET 16\" SE NEIGHBOR & SCAN-REVERSAL AUDIT ===")
    print(f"  10-yr NEOWISE-R linear drift vs Gaia (cal): dsl=({dsl_a:+.2f} +/- {t_agg['e_sla']:.2f}, {dsl_d:+.2f} +/- {t_agg['e_sld']:.2f}) mas/yr (ctrl MAD=({robust_sigma(st_ref['sl_a']):.2f}, {robust_sigma(st_ref['sl_d']):.2f}) mas/yr)")
    print(f"  Projected along 16\" SE neighbor PA=157deg: par={sl_par:+.2f} mas/yr, perp={sl_perp:+.2f} mas/yr")
    print(f"  Scan-reversal (Spring-Fall, cal): ({t_rev_a:+.2f}, {t_rev_d:+.2f}) mas (ctrl MAD=({robust_sigma(st_ref['diff_a']):.2f}, {robust_sigma(st_ref['diff_d']):.2f}) mas)")

    # Print full variant summary table
    vdf = pd.DataFrame(variants)
    vdf.to_csv("./wise211/results/target_sensitivity_variants.csv", index=False)
    print("\n" + "=" * 96)
    print("FULL PRE-REGISTERED TARGET SENSITIVITY MATRIX (EPIC 211904757)")
    print("=" * 96)
    cols = ["variant", "n_cal", "dra_mas", "ddec_mas", "sig_ra_mas", "sig_dec_mas", "rho", "mahal_sig", "p_hotelling", "ctrl_pct"]
    print(vdf[cols].to_string(index=False, float_format=lambda x: f"{x:6.2f}" if abs(x) >= 1 else f"{x:6.3f}"))

    summary = {
        "unblinded_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "target_source_id": TARGET_SID,
        "target_gaia_dr4": {k: tg[k] for k in ["ra", "dec", "parallax", "pmra", "pmdec", "ref_epoch", "phot_g_mean_mag", "bp_rp", "ruwe"]},
        "primary_V0_L1b": {
            **v0,
            "cov_mas2": cov_v0.tolist(),
            "cov_boot84_mas2": cov_v0_b84.tolist(),
            "mean_mjd": t_agg["mjd_mean"],
            "mean_jyear": 2017.5 + (t_agg["mjd_mean"] - 57935.625) / 365.25,
            "n_exp_clean": t_agg["n"], "n_spring": t_agg["n_sp"], "n_fall": t_agg["n_fa"],
            "target_w1_med": t_agg["w1"], "target_w2_med": t_agg["w2"],
            "target_w1snr_med": float(t_neo["w1snr"].median()), "target_w2snr_med": float(t_neo["w2snr"].median()),
            "fisher_w1_w2_weights_target": [float(i1_t/(i1_t+i2_t)), float(i2_t/(i1_t+i2_t))],
            "fisher_w1_w2_weights_blind_ctrl": [0.706, 0.294],
        },
        "untimely_W1_W2": {
            "W1": ut_res["W1"],
            "W2": ut_res["W2"],
            "cov_4d_mas2": cov4.tolist(),
            "order_4d": ut_audit["cov_4d"]["order"],
            "vec_4d_mas": v4.tolist(),
            "chi2_4d": d2_4d, "p_4d": p_4d,
            "w2_minus_w1_mas": [w21_ra, w21_dec],
            "w2_minus_w1_ctrl_rms_mas": ut_audit["cov_4d"]["w2_minus_w1_rms_mas"],
        },
        "catwise2020": {
            **v_cw,
            "cov_mas2": cov_cw.tolist(),
            "dpmra_masyr": dpmra_cw, "dpmdec_masyr": dpmdec_cw,
            "sigpmra_masyr": float(cw_t["sigpmra"] * 1000.0), "sigpmdec_masyr": float(cw_t["sigpmdec"] * 1000.0),
        },
        "blending_and_scan_reversal": {
            "nb_counts_raw": {str(k): int(v) for k, v in nb_counts.items()},
            "drift_10yr_cal_masyr": [dsl_a, dsl_d],
            "drift_10yr_err_masyr": [t_agg["e_sla"], t_agg["e_sld"]],
            "drift_parallel_16as_se_masyr": float(sl_par),
            "drift_perp_16as_se_masyr": float(sl_perp),
            "scan_rev_spring_minus_fall_cal_mas": [t_rev_a, t_rev_d],
            "scan_rev_ctrl_mad_mas": [float(robust_sigma(st_ref["diff_a"])), float(robust_sigma(st_ref["diff_d"]))],
        },
    }
    with open("./wise211/results/target_wise_unblinded_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print("\nSaved ./wise211/results/target_wise_unblinded_summary.json and target_sensitivity_variants.csv")


def main():
    verify_locks()
    with open("./astrom211/data/target_gaia_source.json") as f:
        tg = json.load(f)
    df_l1b, df_cw, df_uw, df_ut = fetch_target_all_catalogs(tg)
    run_frozen_evaluation(tg, df_l1b, df_cw, df_uw, df_ut)


if __name__ == "__main__":
    main()
