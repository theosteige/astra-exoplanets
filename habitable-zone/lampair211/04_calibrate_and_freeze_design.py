"""Step 3 & 4: Control-only calibration, null checks, symmetric/unequal binary injections, and design freeze.

STRICT HYGIENE: ZERO target spectra of EPIC 211904757 are read or touched here.
Uses the proven zero-bias unitary-FFT RV engine, independent noiseless M2 empirical template RV,
and noise-unbiased PHOENIX Ca II IRT + Na I 8189 width engine on all 134 non-target controls.
Freezes lampair211/design_log.json (+ SHA-256) BEFORE any target measurement.
"""
import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path("lampair211").resolve()))
import lamost_engine as le

CACHE_DIR = Path("lampair211/cache")
FITS_DIR = CACHE_DIR / "fits"
RES_DIR = Path("lampair211/results")
RES_DIR.mkdir(parents=True, exist_ok=True)

# Read-only orbital phases from already-existing lamost_rv.csv (zero target spectra touched!)
LAM_CSV = pd.read_csv("astra-exoplanets/habitable-zone/reports/epic211904757/external/lamost_rv.csv")
PHASE_SINE_1P = LAM_CSV["sine"].to_numpy(dtype=np.float64)
PHASE_TWIN_2P = LAM_CSV["twin"].to_numpy(dtype=np.float64)


def robust_stats(arr):
    a = np.asarray(arr, dtype=np.float64)
    a = a[np.isfinite(a)]
    if len(a) == 0:
        return {"n": 0, "n_inlier": 0, "med": np.nan, "mad": np.nan, "iqr_sig": np.nan,
                "std_all": np.nan, "std_inlier": np.nan, "se_med": np.nan}
    med = float(np.median(a))
    mad = float(np.median(np.abs(a - med)) * 1.4826)
    iqr_sig = float((np.percentile(a, 75) - np.percentile(a, 25)) / 1.34898)
    inl = a[np.abs(a - med) <= max(3.5 * mad, 1.0)]
    std_all = float(np.std(a, ddof=1)) if len(a) > 1 else np.nan
    std_inl = float(np.std(inl, ddof=1)) if len(inl) > 1 else np.nan
    se_med = 1.2533 * mad / np.sqrt(max(1, len(a)))
    return {
        "n": int(len(a)),
        "n_inlier": int(len(inl)),
        "med": med,
        "mad": mad,
        "iqr_sig": iqr_sig,
        "std_all": std_all,
        "std_inlier": std_inl,
        "se_med": float(se_med),
    }


def main():
    man = pd.read_csv(CACHE_DIR / "control_manifest.csv")
    print(f"Loaded control manifest: {len(man)} spectra, {man['uid'].nunique()} stars", flush=True)
    specs = {int(o): le.load_lamost_fits(FITS_DIR / f"{int(o)}.fits.gz") for o in man["obsid"]}

    irt_eng = le.PhoenixIRTEngine("t3500_g50_m05")
    m2_tmpl = le.EmpiricalM2TemplateRV()
    print(f"Loaded PHOENIX IRT engine & EmpiricalM2TemplateRV (N_stars={m2_tmpl.n_stars})", flush=True)

    # ------------------------------------------------------------------
    # 1. Per-spectrum noise-unbiased LSF width, Na I width, M2-template RV, indices & activity
    # ------------------------------------------------------------------
    print("\n[1/5] Measuring per-spectrum metrics across 134 controls...", flush=True)
    spec_rows = []
    for _, r in man.iterrows():
        o = int(r["obsid"])
        sp = specs[o]
        z0 = float(r["z_hdr"]) if np.isfinite(r["z_hdr"]) else 0.0
        v0 = z0 * le.C_KMS
        irt = irt_eng.fit_single_epoch(sp, v_init=v0)
        na = le.fit_na8189_doublet_width(sp, v_init=v0)
        act = le.measure_indices_and_activity(sp, z_est=z0)
        t_rv = m2_tmpl.fit_epoch(sp, v_init=v0) if str(r["subclass"]).startswith("dM") else {"v_tmpl": np.nan, "err_tmpl": np.nan, "rchi2_tmpl": np.nan}
        spec_rows.append({
            "obsid": o, "uid": r["uid"], "plate_tag": r["plate_tag"],
            "spid": int(r["spid"]), "fiberid": int(r["fiberid"]),
            "subclass": r["subclass"], "snri": r["snri"], "snrr": r["snrr"], "snrg": r["snrg"],
            "helio_rv": r["helio_rv"], "temp_fp": r["temp_fp"], "seeing": r["seeing"],
            "v_pipe": v0, "v_pipe_err": float(r["z_err_hdr"]) * le.C_KMS,
            **t_rv, **irt, **na, **act,
        })
    df_spec = pd.DataFrame(spec_rows)
    df_spec.to_csv(RES_DIR / "control_per_spectrum_calibrated.csv", index=False)

    # Plate + spectrograph LSF width anchors
    lsf_plate_anchors = {}
    print("  Noise-unbiased Ca II IRT sigma_irt plate-spectrograph anchors:")
    for (pt, spid), g in df_spec.groupby(["plate_tag", "spid"]):
        if len(g) >= 5:
            st = robust_stats(g["sig_irt"])
            st2 = robust_stats(g["sig_irt"] ** 2)
            lsf_plate_anchors[f"{pt}_sp{spid}"] = {
                "n": st["n"], "sig_med_kms": st["med"], "sig_mad_kms": st["mad"],
                "sig2_med": st2["med"], "sig2_mad": st2["mad"],
            }
            print(f"    {pt}_sp{spid}: N={st['n']:2d}, sig_med={st['med']:.2f} +- {st['mad']:.2f} km/s (sig2_med={st2['med']:.0f})")

    # ------------------------------------------------------------------
    # 2. Pairwise Unitary-FFT RV, Chromatic RV, Blue-arm RV, M2-template RV, LSF & Activity deltas
    # ------------------------------------------------------------------
    print("\n[2/5] Measuring pairwise unitary-FFT RVs, chromatic RVs, LSF & activity on repeat controls...", flush=True)
    pair_defs = [
        ("P1P2_sp6", "P1", "P2", 6, 6, None),
        ("P1P2_all_dM", "P1", "P2", None, None, "dM"),
        ("P3P4_sp2_dM", "P3", "P4", 2, 2, "dM"),
        ("P3P4_sp2_K", "P3", "P4", 2, 2, "K"),
        ("P3P4_sp2_all", "P3", "P4", 2, 2, None),
        ("P1P3_cross", "P1", "P3", None, None, None),
        ("P2P3_cross", "P2", "P3", None, None, None),
        ("P1P4_cross", "P1", "P4", None, None, None),
        ("P2P4_cross", "P2", "P4", None, None, None),
    ]

    pair_rows = []
    pair_summary = {}
    for label, t1, t2, sp1, sp2, sub_pref in pair_defs:
        d1 = df_spec[df_spec["plate_tag"] == t1]
        d2 = df_spec[df_spec["plate_tag"] == t2]
        m = d1.merge(d2, on="uid", suffixes=("_1", "_2"))
        if sp1 is not None:
            m = m[(m["spid_1"] == sp1) & (m["spid_2"] == sp2)]
        if sub_pref is not None:
            m = m[m["subclass_1"].astype(str).str.startswith(sub_pref)]

        rows_g = []
        for _, r in m.iterrows():
            s1 = specs[int(r["obsid_1"])]
            s2 = specs[int(r["obsid_2"])]
            r_red = le.pairwise_hp_fft_rv(s1, s2, "red_full")
            r_mid = le.pairwise_hp_fft_rv(s1, s2, "mid_red")
            r_far = le.pairwise_hp_fft_rv(s1, s2, "far_red")
            r_blu = le.pairwise_hp_fft_rv(s1, s2, "blue_arm")
            r_tel = le.pairwise_hp_fft_rv(s1, s2, "tell_o2a")
            row_out = {
                "group": label, "uid": r["uid"], "subclass": r["subclass_1"],
                "sp1": int(r["spid_1"]), "sp2": int(r["spid_2"]),
                "fib1": int(r["fiberid_1"]), "fib2": int(r["fiberid_2"]),
                "snri1": r["snri_1"], "snri2": r["snri_2"],
                "dv_pipe": r["v_pipe_2"] - r["v_pipe_1"],
                "dv_red": r_red["dv"], "err_red": r_red["err"], "rchi2_red": r_red["rchi2"],
                "dv_mid": r_mid["dv"], "dv_far": r_far["dv"],
                "dv_chrom": r_far["dv"] - r_mid["dv"],
                "dv_blu": r_blu["dv"],
                "dv_tmpl": r["v_tmpl_2"] - r["v_tmpl_1"],
                "dv_irt": r["v_irt_2"] - r["v_irt_1"],
                "dv_tell": r_tel["dv"], "dhelio": r["helio_rv_2"] - r["helio_rv_1"],
                "dsig_irt": r["sig_irt_2"] - r["sig_irt_1"],
                "dsig2_irt": r["sig_irt_2"]**2 - r["sig_irt_1"]**2,
                "dsig_na": r["sig_na_2"] - r["sig_na_1"],
                "dtio5": r["tio5_2"] - r["tio5_1"],
                "dcah2": r["cah2_2"] - r["cah2_1"],
                "dcah3": r["cah3_2"] - r["cah3_1"],
                "dna8189": r["na8189_2"] - r["na8189_1"],
                "dew_ha": r["ew_ha_2"] - r["ew_ha_1"],
                "dew_ca_sum": r["ew_ca_sum_2"] - r["ew_ca_sum_1"],
            }
            rows_g.append(row_out)
            pair_rows.append(row_out)

        df_g = pd.DataFrame(rows_g)
        if len(df_g) == 0:
            continue
        pair_summary[label] = {
            k: robust_stats(df_g[k])
            for k in ["dv_pipe", "dv_red", "dv_mid", "dv_far", "dv_chrom", "dv_blu",
                      "dv_tmpl", "dv_irt", "dsig_irt", "dsig2_irt", "dsig_na",
                      "dtio5", "dcah2", "dcah3", "dna8189", "dew_ha", "dew_ca_sum"]
        }
        sr = pair_summary[label]["dv_red"]
        sp_ = pair_summary[label]["dv_pipe"]
        sc = pair_summary[label]["dv_chrom"]
        st_ = pair_summary[label]["dv_tmpl"]
        ss2 = pair_summary[label]["dsig2_irt"]
        tmpl_str = f" | tmplM2 med={st_['med']:+5.2f} MAD={st_['mad']:4.2f}" if st_["n"] > 0 else ""
        print(
            f"  {label:14s} (N={sr['n']:2d}): dv_red med={sr['med']:+5.2f} MAD={sr['mad']:4.2f} "
            f"(pipe MAD={sp_['mad']:4.2f}){tmpl_str} | chrom MAD={sc['mad']:4.2f} | "
            f"dsig2_irt med={ss2['med']:+6.0f} MAD={ss2['mad']:5.0f}"
        )

    df_pairs = pd.DataFrame(pair_rows)
    df_pairs.to_csv(RES_DIR / "control_calibrated_pairs.csv", index=False)

    # ------------------------------------------------------------------
    # 3. Graph 3- and 4-plate repeat stars (with triangle-closure diagnostics!)
    # ------------------------------------------------------------------
    print("\n[3/5] Running 6-pair unitary-FFT graph RV on 3- & 4-plate cross-field controls...", flush=True)
    counts = df_spec.groupby("uid")["plate_tag"].nunique()
    multi_uids = sorted(counts[counts >= 3].index)
    multi_rows = []
    closure_list = []
    for uid in multi_uids:
        sub = df_spec[df_spec["uid"] == uid].sort_values("plate_tag").reset_index(drop=True)
        sp_list = [specs[int(o)] for o in sub["obsid"]]
        gr = le.graph_multiepoch_rv(sp_list, "red_full")
        if np.isfinite(gr["closure_rms"]):
            closure_list.append(gr["closure_rms"])
        for i, r in sub.iterrows():
            multi_rows.append({
                "uid": uid, "n_plates": len(sub), "plate_tag": r["plate_tag"],
                "spid": int(r["spid"]), "subclass": r["subclass"], "snri": r["snri"],
                "dv_graph": gr["dv"][i], "closure_rms": gr["closure_rms"],
                "sig_irt": r["sig_irt"], "v_pipe_dev": r["v_pipe"] - sub["v_pipe"].mean(),
            })
    df_multi = pd.DataFrame(multi_rows)
    df_multi.to_csv(RES_DIR / "control_multi_plate_calibrated.csv", index=False)
    print(f"  Multi-plate triangle-closure RMS across {len(closure_list)} stars: med={np.median(closure_list):.2f} km/s, max={np.max(closure_list):.2f} km/s")

    p4_sub = df_multi[df_multi["n_plates"] == 4].pivot_table(index="uid", columns="plate_tag", values="dv_graph", aggfunc="first")
    p4_sub["subclass"] = df_multi[df_multi["n_plates"] == 4].groupby("uid")["subclass"].first()
    p4_sub["closure_rms"] = df_multi[df_multi["n_plates"] == 4].groupby("uid")["closure_rms"].first()
    p4_sub["span_kms"] = p4_sub[["P1", "P2", "P3", "P4"]].max(axis=1) - p4_sub[["P1", "P2", "P3", "P4"]].min(axis=1)
    p4_sub["rms_kms"] = p4_sub[["P1", "P2", "P3", "P4"]].std(axis=1, ddof=1)
    print("  4-plate repeat controls (exact target cadence!):")
    print(p4_sub[["subclass", "P1", "P2", "P3", "P4", "span_kms", "rms_kms", "closure_rms"]].round(2).to_string())

    # ------------------------------------------------------------------
    # 4. Derive Frozen Plate Offsets & Calibrated 4x4 Covariance Matrices
    # ------------------------------------------------------------------
    d12 = pair_summary["P1P2_sp6"]["dv_red"]["med"]
    se12 = pair_summary["P1P2_sp6"]["dv_red"]["se_med"]
    d34_dm = pair_summary["P3P4_sp2_dM"]["dv_red"]["med"]
    d34_all = pair_summary["P3P4_sp2_all"]["dv_red"]["med"]
    se34 = pair_summary["P3P4_sp2_all"]["dv_red"]["se_med"]
    # Use dM-specific P3->P4 offset (since target is dM2 and K dwarfs have blue-dominated lines),
    # and report sensitivity to P3P4_sp2_all too!
    d34 = d34_dm
    d23 = pair_summary["P2P3_cross"]["dv_red"]["med"]
    d13 = pair_summary["P1P3_cross"]["dv_red"]["med"]
    d24 = pair_summary["P2P4_cross"]["dv_red"]["med"]
    d14 = pair_summary["P1P4_cross"]["dv_red"]["med"]
    bridge_estimates = [d23, d13 - d12, d24 - d34, d14 - d12 - d34]
    d23_cons = float(np.median(bridge_estimates))

    zp_plate = {
        "P1": float(-d12),
        "P2": 0.0,
        "P3": float(d23_cons),
        "P4": float(d23_cons + d34),
    }
    zp_mean = np.mean(list(zp_plate.values()))
    zp_plate = {k: float(v - zp_mean) for k, v in zp_plate.items()}

    # Empirical noise floors (never smaller than control MAD or inlier STD, plus offset SE!)
    sig_pair_12 = float(np.hypot(max(pair_summary["P1P2_sp6"]["dv_red"]["mad"],
                                     pair_summary["P1P2_sp6"]["dv_red"]["std_inlier"]), se12))
    sig_pair_34 = float(np.hypot(max(pair_summary["P3P4_sp2_dM"]["dv_red"]["mad"],
                                     pair_summary["P3P4_sp2_dM"]["dv_red"]["std_inlier"]), se34))
    sig_cross_raw = float(np.median([
        pair_summary["P1P3_cross"]["dv_red"]["mad"],
        pair_summary["P2P3_cross"]["dv_red"]["mad"],
        pair_summary["P2P4_cross"]["dv_red"]["mad"],
        pair_summary["P1P4_cross"]["dv_red"]["mad"],
    ]))
    sig_cross_max = float(max(
        pair_summary["P1P3_cross"]["dv_red"]["mad"],
        pair_summary["P2P3_cross"]["dv_red"]["mad"],
        pair_summary["P2P4_cross"]["dv_red"]["mad"],
        pair_summary["P1P4_cross"]["dv_red"]["mad"],
    ))

    # Nominal 4-epoch covariance: within-pair single-epoch sigma = sig_pair / sqrt(2);
    # cross-field shared block variance = max(0, sig_cross_raw^2 - s_ep12^2 - s_ep34^2) + 1.5^2 (sp6-vs-sp2 floor)
    s_ep_12_nom = float(sig_pair_12 / np.sqrt(2.0))
    s_ep_34_nom = float(sig_pair_34 / np.sqrt(2.0))
    extra_cross_var = max(0.0, sig_cross_raw**2 - s_ep_12_nom**2 - s_ep_34_nom**2)
    s_cross_nom = float(np.sqrt(extra_cross_var + 1.5**2))

    # Conservative 4-epoch covariance: 1.25x inflation on within-pair + max cross-field scatter + 2.5 km/s sp6/sp2 floor
    s_ep_12_cons = float(1.25 * s_ep_12_nom)
    s_ep_34_cons = float(1.25 * s_ep_34_nom)
    s_cross_cons = float(np.hypot(sig_cross_max, 2.5))

    u_hd = np.array([0.0, 0.0, 1.0, 1.0])
    cov_nom = np.diag([s_ep_12_nom**2, s_ep_12_nom**2, s_ep_34_nom**2, s_ep_34_nom**2]) + (s_cross_nom**2) * np.outer(u_hd, u_hd)
    cov_cons = np.diag([s_ep_12_cons**2, s_ep_12_cons**2, s_ep_34_cons**2, s_ep_34_cons**2]) + (s_cross_cons**2) * np.outer(u_hd, u_hd)
    cov_pairs_only = np.diag([s_ep_12_cons**2, s_ep_12_cons**2, s_ep_34_cons**2, s_ep_34_cons**2]) + (1000.0**2) * np.outer(u_hd, u_hd)

    # LSF broadening calibration on same-fiber repeats
    lsf_dsig2_12_med = pair_summary["P1P2_sp6"]["dsig2_irt"]["med"]
    lsf_dsig2_12_sig = max(pair_summary["P1P2_sp6"]["dsig2_irt"]["mad"], pair_summary["P1P2_sp6"]["dsig2_irt"]["std_inlier"])
    lsf_dsig2_34_med = pair_summary["P3P4_sp2_dM"]["dsig2_irt"]["med"]
    lsf_dsig2_34_sig = max(pair_summary["P3P4_sp2_dM"]["dsig2_irt"]["mad"], pair_summary["P3P4_sp2_dM"]["dsig2_irt"]["std_inlier"])
    lsf_sig2_ep_12 = float(lsf_dsig2_12_sig / np.sqrt(2.0))
    lsf_sig2_ep_34 = float(lsf_dsig2_34_sig / np.sqrt(2.0))
    # Cross-spectrograph LSF^2 variance (SPID=6 vs SPID=2): measure from cross-field controls!
    lsf_cross_sig2 = float(max(
        pair_summary["P1P3_cross"]["dsig2_irt"]["mad"],
        pair_summary["P2P3_cross"]["dsig2_irt"]["mad"],
        pair_summary["P2P4_cross"]["dsig2_irt"]["mad"],
    ))
    cov_lsf_sig2 = np.diag([lsf_sig2_ep_12**2, lsf_sig2_ep_12**2, lsf_sig2_ep_34**2, lsf_sig2_ep_34**2]) + (lsf_cross_sig2**2) * np.outer(u_hd, u_hd)

    print("\n=== FROZEN CONTROL-CALIBRATED OFFSETS & COVARIANCE MODEL ===")
    print(f"  Plate RV offsets (v_corr = v_raw - zp): { {k: round(v, 3) for k, v in zp_plate.items()} }")
    print(f"  Bridge P2->P3 closure estimates: {[round(x, 2) for x in bridge_estimates]} -> consensus={d23_cons:+.2f} km/s")
    print(f"  Empirical pair scatter: P1-P2(sp6)={sig_pair_12:.2f}, P3-P4(sp2 dM)={sig_pair_34:.2f}, cross(med/max)={sig_cross_raw:.2f}/{sig_cross_max:.2f} km/s")
    print(f"  Nominal  4-ep: s_ep12={s_ep_12_nom:.2f}, s_ep34={s_ep_34_nom:.2f}, s_cross={s_cross_nom:.2f} km/s")
    print(f"  Conserv  4-ep: s_ep12={s_ep_12_cons:.2f}, s_ep34={s_ep_34_cons:.2f}, s_cross={s_cross_cons:.2f} km/s")
    print(f"  LSF d(sig_irt^2): P1-P2 med={lsf_dsig2_12_med:+.0f} sig={lsf_dsig2_12_sig:.0f} | P3-P4(dM) med={lsf_dsig2_34_med:+.0f} sig={lsf_dsig2_34_sig:.0f} | cross={lsf_cross_sig2:.0f} (km/s)^2")

    # ------------------------------------------------------------------
    # 5. Genuine-Control Null Calibration & Physical Spectrum-Level Binary Injections
    # ------------------------------------------------------------------
    print("\n[4/5] Running genuine-control null calibration & physical spectrum-level binary injections...", flush=True)
    p12_df = df_pairs[df_pairs["group"] == "P1P2_sp6"].dropna(subset=["dv_red"]).reset_index(drop=True)
    p34_df = df_pairs[df_pairs["group"] == "P3P4_sp2_dM"].dropna(subset=["dv_red"]).reset_index(drop=True)
    cross_df = df_pairs[df_pairs["group"] == "P2P3_cross"].dropna(subset=["dv_red"]).reset_index(drop=True)

    rng = np.random.default_rng(211904757)
    n_null_mc = 1000
    null_y = np.zeros((n_null_mc, 4))
    for i in range(n_null_mc):
        e12 = float(p12_df.iloc[rng.integers(0, len(p12_df))]["dv_red"]) - d12
        e34 = float(p34_df.iloc[rng.integers(0, len(p34_df))]["dv_red"]) - d34
        ecr = float(cross_df.iloc[rng.integers(0, len(cross_df))]["dv_red"]) - d23_cons
        v = np.array([-0.5 * e12, +0.5 * e12, +0.5 * e12 + ecr, +0.5 * e12 + ecr + e34])
        null_y[i] = v - v.mean()

    def eval_null_cal(name, cov, use_t=False, nu=6.0):
        ones = np.ones(4)
        cinv = np.linalg.inv(cov)
        c1 = cinv @ ones
        P = cinv - np.outer(c1, c1) / float(ones @ c1)
        chi2s = np.einsum("ni,ij,nj->n", null_y, P, null_y)
        out = {
            "model": name,
            "chi2_med": float(np.median(chi2s)),
            "chi2_mean": float(np.mean(chi2s)),
            "chi2_p95": float(np.percentile(chi2s, 95)),
            "expected_chi2_med_3dof": 2.366,
            "expected_chi2_p95_3dof": 7.815,
        }
        for tag, ph in [("1P", PHASE_SINE_1P), ("2P", PHASE_TWIN_2P)]:
            for K in [10.0, 20.0]:
                vmod = K * ph[None, :]
                lrs = [
                    float(np.exp(
                        le.gls_rv_student_t_loglik_ratio_batch(y, cov, vmod, nu=nu)[0]
                        if use_t else le.gls_rv_loglik_ratio_batch(y, cov, vmod)[0]
                    ))
                    for y in null_y
                ]
                out[f"E_LR_{tag}_K{int(K)}"] = float(np.mean(lrs))
                out[f"med_LR_{tag}_K{int(K)}"] = float(np.median(lrs))
        return out

    null_cal = [
        eval_null_cal("full4_nom_gauss", cov_nom, use_t=False),
        eval_null_cal("full4_cons_gauss", cov_cons, use_t=False),
        eval_null_cal("full4_cons_t6", cov_cons, use_t=True, nu=6.0),
        eval_null_cal("pairs_only_cons_gauss", cov_pairs_only, use_t=False),
    ]
    df_null_cal = pd.DataFrame(null_cal)
    df_null_cal.to_csv(RES_DIR / "control_null_calibration.csv", index=False)
    print("  Genuine-control 4-epoch null calibration (1000 resampled real control quads, ALL outliers preserved):")
    print(df_null_cal[["model", "chi2_med", "chi2_p95", "E_LR_1P_K10", "E_LR_2P_K10", "E_LR_2P_K20"]].round(3).to_string(index=False))

    # Physical spectrum-level binary injections on N=8 genuine P3-P4 SPID=2 dM1/dM2/dM0 repeat controls!
    dm_sp2_pairs = df_pairs[df_pairs["group"] == "P3P4_sp2_dM"].copy()
    dm_prim = dm_sp2_pairs[dm_sp2_pairs["subclass"].isin(["dM0", "dM1", "dM2"])].sort_values("snri1", ascending=False).head(8)
    dm_sec_pool = df_spec[(df_spec["plate_tag"] == "P3") & (df_spec["spid"] == 2) & (df_spec["subclass"].isin(["dM3", "dM4"]))].sort_values("snri", ascending=False)
    sec_dM3 = specs[int(dm_sec_pool[dm_sec_pool["subclass"] == "dM3"].iloc[0]["obsid"])]
    sec_dM4 = specs[int(dm_sec_pool[dm_sec_pool["subclass"] == "dM4"].iloc[0]["obsid"])]

    inj_cases = [
        ("null_sb1", 0.0, 0.0, 0.0, None),
        ("sb1_dv10", 10.0, 0.0, 0.0, None),
        ("sb1_dv20", 20.0, 0.0, 0.0, None),
        ("sb1_dv30", 30.0, 0.0, 0.0, None),
        ("twin_sep34", -17.0, +17.0, 1.0, "self"),
        ("twin_sep60", -30.0, +30.0, 1.0, "self"),
        ("twin_sep90", -45.0, +45.0, 1.0, "self"),
        ("twin_sep120", -60.0, +60.0, 1.0, "self"),
        ("uneq_q040_dv20", +20.0, -50.0, 0.08, "dM4"),
        ("uneq_q060_dv20", +20.0, -33.3, 0.25, "dM4"),
        ("uneq_q080_dv20", +20.0, -25.0, 0.55, "dM3"),
        ("uneq_q095_dv20", +20.0, -21.05, 0.88, "self"),
    ]

    inj_rows = []
    for _, pr in dm_prim.iterrows():
        o3 = int(df_spec[(df_spec["uid"] == pr["uid"]) & (df_spec["plate_tag"] == "P3")].iloc[0]["obsid"])
        o4 = int(df_spec[(df_spec["uid"] == pr["uid"]) & (df_spec["plate_tag"] == "P4")].iloc[0]["obsid"])
        s3 = specs[o3]
        s4 = specs[o4]
        v0_4 = float(df_spec[df_spec["obsid"] == o4].iloc[0]["v_pipe"])
        sig3 = float(df_spec[df_spec["obsid"] == o3].iloc[0]["sig_irt"])
        for cname, v1_inj, v2_inj, qL, sec_kind in inj_cases:
            if sec_kind is None:
                s3_mod = s3
                s4_mod = le.inject_binary_into_spec(s4, None, v1_inj, v2_inj, 0.0)
            elif sec_kind == "self":
                s3_mod = s3
                s4_mod = le.inject_binary_into_spec(s4, None, v1_inj, v2_inj, qL)
            else:
                s_sec = sec_dM4 if sec_kind == "dM4" else sec_dM3
                dv_al = le.pairwise_hp_fft_rv(s3, s_sec, "red_full")["dv"]
                if not np.isfinite(dv_al):
                    dv_al = 0.0
                s_sec_al = le.inject_binary_into_spec(s_sec, None, -dv_al, 0.0, 0.0)
                s3_mod = le.inject_binary_into_spec(s3, s_sec_al, 0.0, 0.0, qL)
                s4_mod = le.inject_binary_into_spec(s4, s_sec_al, v1_inj, v2_inj, qL)

            dv_red_rec = le.pairwise_hp_fft_rv(s3_mod, s4_mod, "red_full")["dv"]
            dv_mid_rec = le.pairwise_hp_fft_rv(s3_mod, s4_mod, "mid_red")["dv"]
            dv_far_rec = le.pairwise_hp_fft_rv(s3_mod, s4_mod, "far_red")["dv"]
            irt4 = irt_eng.fit_single_epoch(s4_mod, v_init=v0_4)
            irt3 = irt_eng.fit_single_epoch(s3_mod, v_init=v0_4) if sec_kind in ("dM3", "dM4") else {"sig_irt": sig3}
            dsig2_rec = irt4["sig_irt"]**2 - irt3["sig_irt"]**2
            inj_rows.append({
                "uid": pr["uid"], "subclass": pr["subclass"], "case": cname,
                "v1_inj": v1_inj, "v2_inj": v2_inj, "sep_inj": abs(v2_inj - v1_inj), "qL": qL,
                "dv_rec_anch": dv_red_rec - d34,
                "dv_chrom_rec": dv_far_rec - dv_mid_rec,
                "dsig2_irt_rec": dsig2_rec,
                "sig_sb2_pred2": (qL / ((1.0 + qL) ** 2)) * ((v2_inj - v1_inj) ** 2),
            })

    df_inj = pd.DataFrame(inj_rows)
    df_inj.to_csv(RES_DIR / "control_binary_injections.csv", index=False)

    print("  Physical spectrum-level injection recovery (N=8 genuine SPID=2 dM repeat controls):")
    inj_sum = []
    for cname, _, _, _, _ in inj_cases:
        g = df_inj[df_inj["case"] == cname]
        st_v = robust_stats(g["dv_rec_anch"])
        st_c = robust_stats(g["dv_chrom_rec"])
        st_s = robust_stats(g["dsig2_irt_rec"])
        pred_s2 = float(g["sig_sb2_pred2"].iloc[0])
        v1i = float(g["v1_inj"].iloc[0])
        v2i = float(g["v2_inj"].iloc[0])
        eta = st_v["med"] / v1i if abs(v1i) > 1.0 else np.nan
        inj_sum.append({
            "case": cname, "v1_inj": v1i, "v2_inj": v2i, "sep_inj": float(g["sep_inj"].iloc[0]), "qL": float(g["qL"].iloc[0]),
            "dv_rec_med": st_v["med"], "dv_rec_mad": st_v["mad"], "eta_rv": eta,
            "chrom_med": st_c["med"], "chrom_mad": st_c["mad"],
            "dsig2_rec_med": st_s["med"], "dsig2_rec_mad": st_s["mad"], "sig_sb2_pred2": pred_s2,
        })
    df_inj_sum = pd.DataFrame(inj_sum)
    df_inj_sum.to_csv(RES_DIR / "control_binary_injection_summary.csv", index=False)
    print(df_inj_sum[["case", "v1_inj", "sep_inj", "qL", "dv_rec_med", "dv_rec_mad", "eta_rv", "dsig2_rec_med", "dsig2_rec_mad", "sig_sb2_pred2"]].round(2).to_string(index=False))

    # ------------------------------------------------------------------
    # 6. FREEZE AND LOG CONTROL-BASED DESIGN (before ANY target measurement!)
    # ------------------------------------------------------------------
    print("\n[5/5] Freezing and logging control-based design to lampair211/design_log.json...", flush=True)
    eng_sha = hashlib.sha256(Path("lampair211/lamost_engine.py").read_bytes()).hexdigest()
    man_sha = hashlib.sha256((CACHE_DIR / "control_manifest.csv").read_bytes()).hexdigest()

    design = {
        "frozen_utc": datetime.now(timezone.utc).isoformat(),
        "status": "FROZEN_BEFORE_TARGET_MEASUREMENT",
        "scope": "Retrospective diagnostic on 4 already-measured LAMOST DR12 spectra of EPIC 211904757; not a new blind test or validation.",
        "engine_file": "lampair211/lamost_engine.py",
        "engine_sha256": eng_sha,
        "control_manifest_file": "lampair211/cache/control_manifest.csv",
        "control_manifest_sha256": man_sha,
        "n_control_spectra": int(len(man)),
        "n_control_stars": int(man["uid"].nunique()),
        "band_ranges": le.BAND_RANGES,
        "excluded_regions": le.EXCL_TELL_SKY_HA,
        "plate_rv_offsets_kms": zp_plate,
        "plate_rv_pair_diagnostics": {
            "d12_sp6_med": d12, "d12_sp6_se": se12, "sig_pair_12": sig_pair_12,
            "d34_sp2_dM_med": d34_dm, "d34_sp2_all_med": d34_all, "d34_sp2_se": se34, "sig_pair_34": sig_pair_34,
            "d23_bridge_estimates": bridge_estimates, "d23_consensus": d23_cons,
            "sig_cross_raw": sig_cross_raw, "sig_cross_max": sig_cross_max,
        },
        "rv_covariance_models": {
            "full4_nom": {"s_ep_12": s_ep_12_nom, "s_ep_34": s_ep_34_nom, "s_cross": s_cross_nom, "cov": cov_nom.tolist()},
            "full4_cons": {"s_ep_12": s_ep_12_cons, "s_ep_34": s_ep_34_cons, "s_cross": s_cross_cons, "cov": cov_cons.tolist()},
            "pairs_only_cons": {"s_ep_12": s_ep_12_cons, "s_ep_34": s_ep_34_cons, "s_cross": 1000.0, "cov": cov_pairs_only.tolist()},
        },
        "lsf_irt_plate_anchors": lsf_plate_anchors,
        "lsf_broadening_calibration": {
            "dsig2_12_med": lsf_dsig2_12_med, "dsig2_12_sig": lsf_dsig2_12_sig, "sig2_ep_12": lsf_sig2_ep_12,
            "dsig2_34_med": lsf_dsig2_34_med, "dsig2_34_sig": lsf_dsig2_34_sig, "sig2_ep_34": lsf_sig2_ep_34,
            "cross_sig2": lsf_cross_sig2, "cov_sig2": cov_lsf_sig2.tolist(),
        },
        "chromatic_and_activity_floors": {
            "chrom_mad_P3P4_dM_kms": pair_summary["P3P4_sp2_dM"]["dv_chrom"]["mad"],
            "chrom_mad_P1P2_sp6_kms": pair_summary["P1P2_sp6"]["dv_chrom"]["mad"],
            "tio5_mad_P3P4_dM": pair_summary["P3P4_sp2_dM"]["dtio5"]["mad"],
            "cah2_mad_P3P4_dM": pair_summary["P3P4_sp2_dM"]["dcah2"]["mad"],
            "cah3_mad_P3P4_dM": pair_summary["P3P4_sp2_dM"]["dcah3"]["mad"],
            "na8189_mad_P3P4_dM": pair_summary["P3P4_sp2_dM"]["dna8189"]["mad"],
            "ew_ha_mad_P3P4_dM_A": pair_summary["P3P4_sp2_dM"]["dew_ha"]["mad"],
            "ew_ca_sum_mad_P3P4_dM_A": pair_summary["P3P4_sp2_dM"]["dew_ca_sum"]["mad"],
        },
        "empirical_rv_attenuation_vs_qL": {
            row["case"]: {
                "qL": float(row["qL"]),
                "eta_rv": float(row["eta_rv"]),
                "pred_flux_centroid_eta": float((1.0 - row["qL"] * (abs(row["v2_inj"]) / max(1e-6, abs(row["v1_inj"])))) / (1.0 + row["qL"])),
            }
            for _, row in df_inj_sum[df_inj_sum["case"].str.startswith("uneq_")].iterrows()
        },
        "date_header_protocol": "Evaluate BOTH corrected UTC midpoint (bjd_tdb, matching HELIO_RV to <0.03 km/s) AND as-written DATE-OBS header (as_written, 2022 +8h shift) for all orbital fits and likelihoods.",
        "null_calibration_summary": null_cal,
    }
    Path("lampair211/design_log.json").write_text(json.dumps(design, indent=2) + "\n")
    design_sha = hashlib.sha256(Path("lampair211/design_log.json").read_bytes()).hexdigest()
    Path("lampair211/design_log.sha256").write_text(f"{design_sha}  design_log.json\n")
    print(f"FROZEN design_log.json SHA-256: {design_sha}", flush=True)


if __name__ == "__main__":
    main()
