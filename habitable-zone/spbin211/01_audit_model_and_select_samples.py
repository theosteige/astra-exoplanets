#!/usr/bin/env python3
"""Step 1: Audit spbin J-CAPS/PARSEC model domain and select independent field samples.

Strictly read-only on ./sed211, ./spxl2, ./ultra211, ./spherex211.
Writes exclusively inside ./spbin211/.
Target EPIC 211904757 (Gaia DR3 660995883467817472) is strictly excluded from
all calibration, donor, and held-out test sets; its XP spectrum is NOT fetched here.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

from spbin_loader import load_spbin, sha256_file

ROOT = Path(__file__).resolve().parent.parent
OUT = Path(__file__).resolve().parent
DATA_DIR = OUT / "data"
RES_DIR = OUT / "results"
DATA_DIR.mkdir(parents=True, exist_ok=True)
RES_DIR.mkdir(parents=True, exist_ok=True)

TARGET_SID = 660995883467817472
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"


def audit_model_domain() -> dict:
    mods = load_spbin()
    StellarModel = mods["model"].StellarModel
    m = StellarModel()

    b0 = np.asarray(m.summary["prediction_domain_boxes"][0], float)
    b1 = np.asarray(m.summary["prediction_domain_boxes"][1], float)

    # 1. Detailed (feh, age, M2) support audit around M1 ~ 0.323 Msun (M_Ks ~ 6.761)
    rows = []
    masses_fine = np.round(np.arange(0.060, 0.401, 0.002), 3)
    for age_gyr in (1.0, 5.0, 8.0):
        for feh in (-0.6, -0.5, -0.4, -0.3, -0.2, -0.1, 0.0, 0.1, 0.2, 0.3):
            labs, phys = m._track(masses_fine, age_gyr=age_gyr, feh=feh)
            valid_track = np.all(np.isfinite(labs), axis=1)
            in_b0 = valid_track & np.all((labs >= b0[:, 0]) & (labs <= b0[:, 1]), axis=1)
            in_b1 = valid_track & np.all((labs >= b1[:, 0]) & (labs <= b1[:, 1]), axis=1)
            in_any = in_b0 | in_b1

            # PARSEC primary mass matching EPIC 211904757's M_Ks = 6.761
            vt_m = masses_fine[valid_track]
            vt_mk = labs[valid_track, 1]
            m1_parsec_mk676 = float(np.interp(-6.761, -vt_mk, vt_m)) if len(vt_m) else np.nan
            m1_lab, _ = m._track([m1_parsec_mk676], age_gyr=age_gyr, feh=feh)
            m1_0323_lab, _ = m._track([0.323], age_gyr=age_gyr, feh=feh)

            gap_m = masses_fine[valid_track & (~in_any)]
            rows.append({
                "age_gyr": age_gyr,
                "feh": feh,
                "parsec_m_min": float(vt_m[0]) if len(vt_m) else np.nan,
                "box1_m_min": float(masses_fine[in_b1][0]) if in_b1.any() else np.nan,
                "box1_m_max": float(masses_fine[in_b1][-1]) if in_b1.any() else np.nan,
                "gap_m_min": float(gap_m[0]) if len(gap_m) else np.nan,
                "gap_m_max": float(gap_m[-1]) if len(gap_m) else np.nan,
                "box0_m_min": float(masses_fine[in_b0][0]) if in_b0.any() else np.nan,
                "m1_parsec_at_MK676": round(m1_parsec_mk676, 4),
                "teff_parsec_at_MK676": round(float(m1_lab[0, 0]), 1),
                "G_Ks_parsec_at_MK676": round(float(m1_lab[0, 2]), 4),
                "MK_parsec_at_0323Msun": round(float(m1_0323_lab[0, 1]), 4),
                "teff_parsec_at_0323Msun": round(float(m1_0323_lab[0, 0]), 1),
                "q_min_any_at_0323": round(float(masses_fine[in_any][0]) / 0.323, 4) if in_any.any() else np.nan,
                "q_min_box0_at_0323": round(float(masses_fine[in_b0][0]) / 0.323, 4) if in_b0.any() else np.nan,
                "q_min_any_at_m1parsec": round(float(masses_fine[in_any][0]) / m1_parsec_mk676, 4) if in_any.any() else np.nan,
                "q_min_box0_at_m1parsec": round(float(masses_fine[in_b0][0]) / m1_parsec_mk676, 4) if in_b0.any() else np.nan,
            })

    df_dom = pd.DataFrame(rows)
    df_dom.to_csv(RES_DIR / "model_domain_audit.csv", index=False)

    # 2. Exact binary (q, feh) support map at M_Ks_tot = 6.761, age = 5 Gyr
    q_grid = [0.15, 0.20, 0.25, 0.27, 0.28, 0.30, 0.31, 0.33, 0.35, 0.37, 0.40,
              0.42, 0.45, 0.48, 0.50, 0.55, 0.60, 0.70, 0.80, 0.90, 1.00]
    q_rows = []
    for feh in (-0.5, -0.4, -0.3, -0.2, -0.1, 0.0, 0.1, 0.2):
        for q in q_grid:
            # Find m1 such that combined M_Ks ~ 6.761 (or evaluate m1=0.323/(1+q^2)^0.2 approx)
            # Use PARSEC track to solve combined M_Ks(m1, q*m1) = 6.761
            m_scan = np.linspace(0.18, 0.38, 201)
            l1, _ = m._track(m_scan, 5.0, feh)
            l2, _ = m._track(m_scan * q, 5.0, feh)
            ok = np.isfinite(l1[:, 1]) & np.isfinite(l2[:, 1])
            if not ok.any():
                q_rows.append({"feh": feh, "q": q, "m1_sol": np.nan, "m2_sol": np.nan,
                               "m2_teff": np.nan, "m2_MKs": np.nan, "m2_GKs": np.nan,
                               "status": "BELOW_PARSEC_MMIN"})
                continue
            mk_tot = -2.5 * np.log10(10 ** (-0.4 * l1[ok, 1]) + 10 ** (-0.4 * l2[ok, 1]))
            idx = int(np.argmin(np.abs(mk_tot - 6.761)))
            m1_sol = float(m_scan[ok][idx])
            m2_sol = m1_sol * q
            lab2 = l2[ok][idx]
            d0 = bool(np.all((lab2 >= b0[:, 0]) & (lab2 <= b0[:, 1])))
            d1 = bool(np.all((lab2 >= b1[:, 0]) & (lab2 <= b1[:, 1])))
            status = "BOX0_VALIDATED" if d0 else ("BOX1_SPARSE_UNVALIDATED" if d1 else "DOMAIN_GAP_UNSUPPORTED")
            q_rows.append({
                "feh": feh, "q": q, "m1_sol": round(m1_sol, 4), "m2_sol": round(m2_sol, 4),
                "m2_teff": round(float(lab2[0]), 1), "m2_MKs": round(float(lab2[1]), 3),
                "m2_GKs": round(float(lab2[2]), 3), "status": status,
            })
    pd.DataFrame(q_rows).to_csv(RES_DIR / "model_q_feh_support_grid.csv", index=False)

    # 3. Model covariance diagnostics & SPHEREx grid alignment audit
    d_cold = m.errors["v2.1_cold/diag"]
    b_cold = m.errors["v2.1_cold/basis"]
    tot_cold = np.sqrt(d_cold**2 + np.sum(b_cold**2, axis=1))
    spx_tbl = pd.read_csv(ROOT / "spxl2/results/target_spectrum_table.csv")
    w_diff = spx_tbl["wave_um"].values - m.wavelength_um[66:]

    summary = {
        "spbin_commit": "ce08f605d1de841789b3d954049132b3f380cf87",
        "license": "MIT AND BSD-2-Clause",
        "model_version": m.summary["version"],
        "prediction_domain_box0_validated": {
            "teff_K": m.summary["prediction_domain_boxes"][0][0],
            "M_Ks": m.summary["prediction_domain_boxes"][0][1],
            "G_minus_Ks": m.summary["prediction_domain_boxes"][0][2],
            "feh": m.summary["prediction_domain_boxes"][0][3],
        },
        "prediction_domain_box1_sparse_unvalidated": {
            "teff_K": m.summary["prediction_domain_boxes"][1][0],
            "M_Ks": m.summary["prediction_domain_boxes"][1][1],
            "G_minus_Ks": m.summary["prediction_domain_boxes"][1][2],
            "feh": m.summary["prediction_domain_boxes"][1][3],
        },
        "v2.1_cold_error_summary": {
            "xp_diag_med": float(np.median(d_cold[:61])),
            "xp_tot_med": float(np.median(tot_cold[:61])),
            "xp_tot_min": float(np.min(tot_cold[:61])),
            "xp_tot_max": float(np.max(tot_cold[:61])),
            "phot_diag_JHKsW1W2": [float(x) for x in d_cold[61:66]],
            "phot_tot_JHKsW1W2": [float(x) for x in tot_cold[61:66]],
            "spherex_diag_med": float(np.median(d_cold[66:])),
            "spherex_tot_med": float(np.median(tot_cold[66:])),
            "spherex_tot_min": float(np.min(tot_cold[66:])),
            "spherex_tot_max": float(np.max(tot_cold[66:])),
        },
        "spherex_grid_alignment_spxl2_vs_spbin": {
            "n_channels_exact_D1_D4": int(np.sum(np.abs(w_diff) <= 1e-5)),
            "n_channels_shifted_D5_D6": int(np.sum(np.abs(w_diff) > 1e-5)),
            "d5_d6_shift_um": float(np.median(w_diff[np.abs(w_diff) > 1e-5])),
            "d5_d6_channel_indices": [int(i) for i in np.where(np.abs(w_diff) > 1e-5)[0]],
        },
    }
    with open(RES_DIR / "model_domain_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print("Saved model_domain_audit.csv, model_q_feh_support_grid.csv, model_domain_summary.json")
    return summary


def select_independent_field_samples() -> pd.DataFrame:
    """Select clean, stratified, non-target field-star samples from local sed211 + spxl2."""
    g = pd.read_csv(ROOT / "sed211/data/gaia_lamost_2mass_wise.csv.gz")
    g = g[g["source_id"] != TARGET_SID].copy()
    g["d_pc"] = 1000.0 / g["parallax"]
    g["M_Ks"] = g["k_m"] - 5.0 * np.log10(g["d_pc"] / 10.0)
    g["M_G"] = g["phot_g_mean_mag"] - 5.0 * np.log10(g["d_pc"] / 10.0)
    g["G_Ks"] = g["phot_g_mean_mag"] - g["k_m"]

    # Clean static photometry flags matching spbin's quality gates
    clean_tm = (
        (g["tmass_qual"].astype(str) == "AAA")
        & (g["cc_flg"].astype(str) == "000")
        & (g["sep_2mass"] < 1.0)
        & np.isfinite(g["j_m"]) & np.isfinite(g["h_m"]) & np.isfinite(g["k_m"])
        & (g["j_msigcom"] > 0) & (g["h_msigcom"] > 0) & (g["k_msigcom"] > 0)
    )
    clean_wise = (
        g["wise_qual"].astype(str).str.startswith("AA")
        & g["cc_flags"].astype(str).str.startswith("00")
        & (g["ext_flg"] == 0)
        & np.isfinite(g["w1mpro"]) & np.isfinite(g["w2mpro"])
        & (g["w1sigmpro"] > 0) & (g["w2sigmpro"] > 0)
    )
    clean_plx = (g["parallax"] >= 10.0) & (g["parallax"] / g["parallax_error"] >= 20.0) & (np.abs(g["b"]) >= 20.0)
    clean_single = (g["ruwe"] < 1.15) & (g["non_single_star"] == 0) & (g["ipd_frac_multi_peak"] == 0) & (g["ewha"] < 0.75)

    # Candidate pools (oversample slightly before Gaia TAP has_xp_sampled + unique-match check)
    rng = np.random.default_rng(20261213)

    # Pool 1a: Metal-poor matched M2-M3 singles (m_h in [-0.38, -0.10], M_Ks in [6.35, 7.20], bp_rp in [2.15, 2.65])
    p_mp = g[
        clean_tm & clean_wise & clean_plx & clean_single
        & (g["M_Ks"].between(6.35, 7.20))
        & (g["bp_rp"].between(2.15, 2.65))
        & (g["m_h"].between(-0.38, -0.10))
        & (g["phot_g_mean_mag"] < 14.95)
    ].copy()
    # Stratify by bright (G < 14.0) vs target-like faint (14.0 <= G < 14.95)
    p_mp_faint = p_mp[p_mp["phot_g_mean_mag"] >= 14.0]
    p_mp_bright = p_mp[p_mp["phot_g_mean_mag"] < 14.0]
    sel_mp = pd.concat([
        p_mp_faint.sample(n=min(40, len(p_mp_faint)), random_state=101),
        p_mp_bright.sample(n=min(30, len(p_mp_bright)), random_state=102),
    ])
    sel_mp["pool"] = "matched_single_mp"

    # Pool 1b: Solar-metallicity matched M2-M3 singles (m_h in [-0.10, +0.20])
    p_sol = g[
        clean_tm & clean_wise & clean_plx & clean_single
        & (g["M_Ks"].between(6.35, 7.20))
        & (g["bp_rp"].between(2.15, 2.65))
        & (g["m_h"].between(-0.10, 0.20))
        & (g["phot_g_mean_mag"] < 14.95)
    ].copy()
    p_sol_faint = p_sol[p_sol["phot_g_mean_mag"] >= 14.0]
    p_sol_bright = p_sol[p_sol["phot_g_mean_mag"] < 14.0]
    sel_sol = pd.concat([
        p_sol_faint.sample(n=min(40, len(p_sol_faint)), random_state=103),
        p_sol_bright.sample(n=min(30, len(p_sol_bright)), random_state=104),
    ])
    sel_sol["pool"] = "matched_single_solar"

    # Pool 2: Cool secondary donor pool (M_Ks in [7.30, 10.80], G < 14.95) for empirical co-added binaries
    # Combine sed211 (7.30-8.80) + ultra211 GCNS 30 pc VLM dwarfs (8.00-10.80, bright nearby so G < 14.95!)
    p_cool = g[
        clean_tm & clean_wise & clean_plx & clean_single
        & (g["M_Ks"].between(7.30, 8.80))
        & (g["phot_g_mean_mag"] < 14.95)
    ].copy()
    cool_parts = []
    for i, (lo, hi, n_take) in enumerate([(7.30, 8.00, 15), (8.00, 8.80, 15)]):
        sub = p_cool[p_cool["M_Ks"].between(lo, hi)]
        if len(sub):
            cool_parts.append(sub.sample(n=min(n_take, len(sub)), random_state=200 + i))
    sel_cool = pd.concat(cool_parts) if cool_parts else p_cool.head(0)
    sel_cool["pool"] = "cool_secondary_donor"

    # Supplement M_Ks 8.5-10.8 from local ultra211/data/catalogs/gcns_30pc_vlm.tsv
    gcns = pd.read_csv(ROOT / "ultra211/data/catalogs/gcns_30pc_vlm.tsv", sep="\t", comment="#")
    for col in ["Plx", "e_Plx", "Gmag", "BPmag", "RPmag", "RUWE", "Jmag", "Hmag", "Ksmag", "W1mag", "W2mag"]:
        gcns[col] = pd.to_numeric(gcns[col], errors="coerce")
    gcns["source_id"] = pd.to_numeric(gcns["GaiaEDR3"], errors="coerce")
    gcns = gcns.dropna(subset=["source_id", "Plx", "Gmag", "Ksmag", "RUWE"]).copy()
    gcns["source_id"] = gcns["source_id"].astype(np.int64)
    gcns["M_Ks"] = gcns["Ksmag"] - 5.0 * np.log10(100.0 / gcns["Plx"])
    gcns["bp_rp"] = gcns["BPmag"] - gcns["RPmag"]
    gcns_clean = gcns[
        (gcns["source_id"] != TARGET_SID)
        & (gcns["Plx"] > 33.0)
        & (gcns["RUWE"] < 1.15)
        & (gcns["Gmag"] < 14.95)
        & (gcns["M_Ks"].between(8.50, 10.80))
    ].copy()
    gcns_parts = []
    for i, (lo, hi, n_take) in enumerate([(8.50, 9.20, 15), (9.20, 9.90, 15), (9.90, 10.80, 15)]):
        sub = gcns_clean[gcns_clean["M_Ks"].between(lo, hi)]
        if len(sub):
            gcns_parts.append(sub.sample(n=min(n_take, len(sub)), random_state=210 + i))
    gcns_sel = pd.concat(gcns_parts) if gcns_parts else gcns_clean.head(0)
    gcns_df = pd.DataFrame({
        "source_id": gcns_sel["source_id"].astype(np.int64),
        "parallax": gcns_sel["Plx"],
        "parallax_error": gcns_sel["e_Plx"],
        "phot_g_mean_mag": gcns_sel["Gmag"],
        "phot_bp_mean_mag": gcns_sel["BPmag"],
        "phot_rp_mean_mag": gcns_sel["RPmag"],
        "bp_rp": gcns_sel["bp_rp"],
        "M_Ks": gcns_sel["M_Ks"],
        "G_Ks": gcns_sel["Gmag"] - gcns_sel["Ksmag"],
        "j_m": gcns_sel["Jmag"],
        "h_m": gcns_sel["Hmag"],
        "k_m": gcns_sel["Ksmag"],
        "w1mpro": gcns_sel["W1mag"],
        "w2mpro": gcns_sel["W2mag"],
        "ruwe": gcns_sel["RUWE"],
        "pool": "cool_secondary_donor",
    })

    # Pool 3: Confirmed Gaia DR3 non_single_star > 0 binaries in M2-M3 regime
    p_nss = g[
        clean_tm & clean_plx
        & (g["non_single_star"] > 0)
        & (g["M_Ks"].between(5.80, 7.30))
        & (g["bp_rp"].between(2.10, 2.75))
        & (g["phot_g_mean_mag"] < 14.95)
    ].copy()
    sel_nss = p_nss.sample(n=min(50, len(p_nss)), random_state=301)
    sel_nss["pool"] = "gaia_nss_binary"

    # Pool 4: Local spxl2 coadded SPHEREx controls (all 25; TAP check will filter has_xp_sampled)
    spx_ctrl = pd.read_csv(ROOT / "spxl2/data/permitted_controls_static.csv")
    spx_ctrl = spx_ctrl[spx_ctrl["source_id"] != TARGET_SID].copy()
    spx_ctrl_df = pd.DataFrame({
        "source_id": spx_ctrl["source_id"].astype(np.int64),
        "ra_gaia": spx_ctrl["ra_2016"],
        "dec_gaia": spx_ctrl["dec_2016"],
        "parallax": spx_ctrl["parallax_mas"],
        "phot_g_mean_mag": spx_ctrl["phot_g_mean_mag"],
        "bp_rp": spx_ctrl["bp_rp"],
        "j_m": spx_ctrl["j_m"],
        "h_m": spx_ctrl["h_m"],
        "k_m": spx_ctrl["k_m"],
        "w1mpro": spx_ctrl["w1mpro"],
        "w2mpro": spx_ctrl["w2mpro"],
        "M_Ks": spx_ctrl["M_Ks"],
        "teff": spx_ctrl["teff_k"],
        "m_h": spx_ctrl["feh_dex"],
        "pool": "spxl2_control_" + spx_ctrl["role"].astype(str),
    })

    keep_cols = [
        "source_id", "pool", "ra_gaia", "dec_gaia", "b", "parallax", "parallax_error",
        "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "bp_rp", "M_Ks", "G_Ks",
        "j_m", "j_msigcom", "h_m", "h_msigcom", "k_m", "k_msigcom",
        "w1mpro", "w1sigmpro", "w2mpro", "w2sigmpro",
        "teff", "m_h", "ewha", "ruwe", "non_single_star", "ipd_frac_multi_peak",
        "tmass_qual", "cc_flg", "wise_qual", "cc_flags", "ext_flg",
    ]
    cand = pd.concat([sel_mp, sel_sol, sel_cool, sel_nss], ignore_index=True)[keep_cols]
    # Add gcns_df cool donors + spxl2 controls not already present
    existing = set(cand["source_id"].astype(int))
    for extra_df in (gcns_df, spx_ctrl_df):
        extra_new = extra_df[~extra_df["source_id"].isin(existing)].copy()
        for c in keep_cols:
            if c not in extra_new.columns:
                extra_new[c] = np.nan
        cand = pd.concat([cand, extra_new[keep_cols]], ignore_index=True)
        existing |= set(extra_new["source_id"].astype(int))
    cand = cand.drop_duplicates(subset=["source_id"], keep="first").reset_index(drop=True)

    print(f"Candidate field stars selected before TAP XP/flag verification: {len(cand)}")
    print(cand["pool"].value_counts().to_string())

    # Split into 3 fast single-table/small-join TAP queries (1s pacing) to avoid 6-way join timeout
    from io import StringIO
    sids = [int(x) for x in cand["source_id"].tolist()]
    sid_csv = ",".join(map(str, sids))

    def tap_csv(adql: str) -> pd.DataFrame:
        r = requests.get(
            GAIA_TAP,
            params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
            timeout=45,
        )
        r.raise_for_status()
        return pd.read_csv(StringIO(r.text))

    q1 = f"""
    SELECT source_id, ra, dec, parallax, parallax_error,
           phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag,
           has_xp_continuous, has_xp_sampled
    FROM gaiadr3.gaia_source
    WHERE source_id IN ({sid_csv})
    """
    t1 = tap_csv(q1).drop_duplicates(subset=["source_id"], keep="first")
    print(f"  TAP q1 (gaia_source): {len(t1)} rows", flush=True)
    time.sleep(1.0)

    # Filter to has_xp_sampled == True BEFORE querying 2MASS/WISE joins!
    xp_sids = t1[t1["has_xp_sampled"].astype(str).str.lower() == "true"]["source_id"].astype(int).tolist()
    xp_csv = ",".join(map(str, xp_sids))

    q2 = f"""
    SELECT xt.source_id,
           tm.j_m AS gaia_j_m, tm.j_msigcom AS gaia_j_err,
           tm.h_m AS gaia_h_m, tm.h_msigcom AS gaia_h_err,
           tm.ks_m AS gaia_ks_m, tm.ks_msigcom AS gaia_ks_err,
           tm.ph_qual AS gaia_tm_qual, tm.ext_key AS gaia_tm_ext_key,
           xt.number_of_neighbours AS tm_n_nbr, xt.number_of_mates AS tm_n_mates
    FROM gaiadr3.tmass_psc_xsc_best_neighbour AS xt
    JOIN gaiadr3.tmass_psc_xsc_join AS jt ON jt.clean_tmass_psc_xsc_oid = xt.clean_tmass_psc_xsc_oid
    JOIN gaiadr1.tmass_original_valid AS tm ON tm.designation = jt.original_psc_source_id
    WHERE xt.source_id IN ({xp_csv})
    """
    t2 = tap_csv(q2).drop_duplicates(subset=["source_id"], keep="first")
    print(f"  TAP q2 (2MASS): {len(t2)} rows", flush=True)
    time.sleep(1.0)

    q3 = f"""
    SELECT xw.source_id,
           w.w1mpro AS gaia_w1_m, w.w1mpro_error AS gaia_w1_err,
           w.w2mpro AS gaia_w2_m, w.w2mpro_error AS gaia_w2_err,
           w.ph_qual AS gaia_w_qual, w.cc_flags AS gaia_w_cc, w.ext_flag AS gaia_w_ext,
           xw.number_of_neighbours AS w_n_nbr, xw.number_of_mates AS w_n_mates
    FROM gaiadr3.allwise_best_neighbour AS xw
    JOIN gaiadr1.allwise_original_valid AS w ON w.allwise_oid = xw.allwise_oid
    WHERE xw.source_id IN ({xp_csv})
    """
    t3 = tap_csv(q3).drop_duplicates(subset=["source_id"], keep="first")
    print(f"  TAP q3 (AllWISE): {len(t3)} rows", flush=True)

    tap_df = t1.merge(t2, on="source_id", how="left").merge(t3, on="source_id", how="left")
    merged = cand.merge(tap_df, on="source_id", how="left", suffixes=("", "_tap"))

    # Keep only stars with has_xp_sampled == True AND valid Gaia-linked 2MASS AAA unique match
    merged["has_xp_sampled_bool"] = merged["has_xp_sampled"].astype(str).str.lower() == "true"
    merged["spbin_tmass_ok"] = (
        (merged["tm_n_mates"] == 0)
        & (merged["tm_n_nbr"] == 1)
        & (merged["gaia_tm_qual"].astype(str) == "AAA")
        & (merged["gaia_tm_ext_key"].isna() | (merged["gaia_tm_ext_key"] == 0))
        & np.isfinite(merged["gaia_j_m"]) & np.isfinite(merged["gaia_h_m"]) & np.isfinite(merged["gaia_ks_m"])
    )
    merged["spbin_wise_ok"] = (
        (merged["w_n_mates"] == 0)
        & (merged["w_n_nbr"] == 1)
        & merged["gaia_w_qual"].astype(str).str.startswith("AA")
        & merged["gaia_w_cc"].astype(str).str.startswith("00")
        & (merged["gaia_w_ext"] == 0)
        & np.isfinite(merged["gaia_w1_m"]) & np.isfinite(merged["gaia_w2_m"])
    )

    valid = merged[merged["has_xp_sampled_bool"] & merged["spbin_tmass_ok"]].copy()
    print("\nAfter Gaia TAP has_xp_sampled & spbin 2MASS unique-AAA gate:")
    print(valid["pool"].value_counts().to_string())

    # Assign final deterministic Calibration vs Independent Held-Out Test split
    final_parts = []
    for pool_name, n_cal, n_test, seed in [
        ("matched_single_mp", 25, 25, 401),
        ("matched_single_solar", 25, 25, 402),
    ]:
        sub = valid[valid["pool"] == pool_name].copy()
        sub = sub.sample(frac=1.0, random_state=seed).reset_index(drop=True)
        n_c = min(n_cal, len(sub) // 2)
        n_t = min(n_test, len(sub) - n_c)
        c_part = sub.iloc[:n_c].copy()
        c_part["split"] = "calibration"
        t_part = sub.iloc[n_c:n_c + n_t].copy()
        t_part["split"] = "heldout_test"
        final_parts.extend([c_part, t_part])

    # Cool secondary donors (keep up to 40 spanning full M_Ks range)
    cool_sub = valid[valid["pool"] == "cool_secondary_donor"].copy()
    cool_sub = cool_sub.sort_values("M_Ks").reset_index(drop=True)
    if len(cool_sub) > 40:
        idx = np.linspace(0, len(cool_sub) - 1, 40).round().astype(int)
        cool_sub = cool_sub.iloc[idx].copy()
    cool_sub["split"] = "secondary_donor"
    final_parts.append(cool_sub)

    # Confirmed Gaia NSS binaries (keep up to 35)
    nss_sub = valid[valid["pool"] == "gaia_nss_binary"].copy()
    nss_sub = nss_sub.sample(n=min(35, len(nss_sub)), random_state=403).copy()
    nss_sub["split"] = "nss_binary_test"
    final_parts.append(nss_sub)

    # All spxl2 controls with has_xp_sampled
    spx_sub = valid[valid["pool"].str.startswith("spxl2_control_")].copy()
    spx_sub["split"] = "spxl2_control"
    final_parts.append(spx_sub)

    final_df = pd.concat(final_parts, ignore_index=True)
    # Double-check target exclusion
    assert TARGET_SID not in set(final_df["source_id"].astype(int)), "Target leaked into field set!"

    final_df.to_csv(DATA_DIR / "field_sample_catalog.csv", index=False)
    print(f"\nFinal field sample catalog saved ({len(final_df)} stars):")
    print(final_df.groupby(["split", "pool"]).size().to_string())
    return final_df


if __name__ == "__main__":
    audit_model_domain()
    select_independent_field_samples()
