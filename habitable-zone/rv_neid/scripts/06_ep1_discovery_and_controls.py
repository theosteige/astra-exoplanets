#!/usr/bin/env python3
"""
Step 06: Epoch 1 (Discovery ONLY — ZERO Epoch 2 data touched!)
  1) Verifies Seal 1 SHA-256 lock.
  2) Validates NEID DRP CCFRVMOD pipeline on all 8 real Positive Controls (known planets,
     including HZ super-Earth GJ 251 c at 53.65 d and NEID discovery HD 86728 b / 20 LMi!).
  3) Characterizes NEID empirical precision & correlated-noise floor on Negative/RV-standard controls
     (* sig Dra, HD 4628, HD 127334, * tau Cet) and runs phase-scrambled null controls.
  4) Executes full Kopparapu HZ discovery scan (both white-noise profile likelihood AND celerite2
     GP-whitened scan) across all 45 locked targets, with alias/window, chromatic (MOD vs SUM),
     BERV/drift/airmass/seeing, LOSO, and bootstrap FAP vetting.
  5) Computes empirical livetime & HZ mass sensitivity (m sin i limits in M_earth) per star.
Outputs compact CSVs/JSONs under ./rv_neid/results/. No personal paths.
"""
import hashlib
import json
import math
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd

import neid_rv_engine as eng

ROOT = Path(__file__).resolve().parent.parent
PROTO_DIR = ROOT / "protocol"
DATA_EP1 = ROOT / "data/ep1"
RES_DIR = ROOT / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)


def verify_seal1():
    lock_p = PROTO_DIR / "protocol_and_split_lock.json"
    sha_p = PROTO_DIR / "protocol_and_split_lock.sha256"
    expected = sha_p.read_text().strip().split()[0]
    actual = hashlib.sha256(lock_p.read_bytes()).hexdigest()
    assert expected == actual, "Seal 1 SHA-256 mismatch!"
    return json.loads(lock_p.read_bytes())


def safe_slug(name: str) -> str:
    return "".join(c if c.isalnum() else "_" for c in name).strip("_")


def parse_known_periods(known_str: str):
    """Extract (planet_name, P_days, mass_Me) from NEA summary string."""
    out = []
    if not known_str:
        return out
    for part in str(known_str).split(";"):
        m = re.match(r"\s*(.+?)\(([\d.]+)d,([\d.?]+)Me\)", part.strip())
        if m:
            pn = m.group(1).strip()
            per = float(m.group(2))
            ms = float(m.group(3)) if m.group(3) != "?" else np.nan
            out.append((pn, per, ms))
    return out


def mass_earth_from_K(K_ms: float, P_days: float, m_star_msun: float) -> float:
    return float((K_ms / 28.4329) * 317.8284 * (P_days / 365.25636)**(1.0/3.0) * (m_star_msun)**(2.0/3.0))


def pick_distinct_peaks(periods, dlnls, Ks, n_peaks=3, min_df_frac=0.05):
    """Select top n_peaks distinct periodogram peaks separated in frequency."""
    if len(periods) == 0:
        return []
    freqs = 1.0 / periods
    order = np.argsort(dlnls)[::-1]
    picked = []
    for idx in order:
        f = freqs[idx]
        if any(abs(f - fp) / max(f, fp) < min_df_frac for fp, _, _, _ in picked):
            continue
        picked.append((f, float(periods[idx]), float(dlnls[idx]), float(Ks[idx])))
        if len(picked) >= n_peaks:
            break
    return picked


def main():
    t_start = time.time()
    lock = verify_seal1()
    print(f"=== EP1 DISCOVERY & CONTROLS ENGINE ({len(lock['targets'])} locked stars) ===", flush=True)

    # Confirm ZERO Ep2 files exist anywhere!
    ep2_files = list((ROOT / "data/ep2").glob("*")) if (ROOT / "data/ep2").exists() else []
    assert len(ep2_files) == 0, "CRITICAL: Ep2 data exists during Ep1 discovery!"

    star_summaries = []
    pos_ctrl_rows = []
    hz_candidate_rows = []
    null_ctrl_rows = []

    for idx_t, t in enumerate(lock["targets"]):
        cid = int(t["cluster_id"])
        nm = t["best_name"]
        role = t["role"]
        slug = f"cl{cid:04d}_{safe_slug(nm)}"
        csv_p = DATA_EP1 / f"{slug}_ep1.csv"
        raw_df = pd.read_csv(csv_p)

        # Known planets for joint conditioning / positive control checks
        known_pls = parse_known_periods(t.get("known_planets_nea", ""))
        # Skip MAD clip only for giant-planet hosts with huge K (> 20 m/s) like 54 Psc, rho CrB, HD 217107, TYC 4163-44-1
        has_giant = any((np.isfinite(ms) and ms > 50.0 and per < 1500.0) for _, per, ms in known_pls)
        ndf = eng.prepare_nightly_series(raw_df, skip_mad_clip=has_giant)
        if len(ndf) < 12:
            print(f"  [SKIP] {nm}: only {len(ndf)} valid Ep1 nights", flush=True)
            continue

        t_arr = ndf["bjd"].to_numpy(dtype=float)
        y_arr = ndf["rv"].to_numpy(dtype=float)
        e_arr = ndf["err"].to_numpy(dtype=float)
        g_arr = ndf["group"].to_numpy()
        span_ep1 = float(np.max(t_arr) - np.min(t_arr))
        n_nights = len(ndf)
        med_err = float(np.median(e_arr))
        raw_rms = float(np.std(y_arr))
        raw_mad = 1.4826 * float(np.median(np.abs(y_arr - np.median(y_arr))))

        # Determine if linear drift improves null BIC by >= 6 (for stars with distant giant/binary trend)
        X_no, _ = eng.build_base_design(t_arr, g_arr, include_trend=False)
        X_tr, _ = eng.build_base_design(t_arr, g_arr, include_trend=True)
        f_no = eng.fit_profile_white(y_arr, e_arr, X_no)
        f_tr = eng.fit_profile_white(y_arr, e_arr, X_tr)
        dbic_trend = 2.0 * (f_tr["lnl"] - f_no["lnl"]) - math.log(n_nights)
        use_trend = (dbic_trend >= 6.0)
        null_fit = f_tr if use_trend else f_no
        X0_base = X_tr if use_trend else X_no

        # --- A. POSITIVE CONTROLS: Recover known planets (periods < 1.2 * span_ep1 and > 2 d) ---
        cond_periods = []
        if role == "POSITIVE_CONTROL" or len(known_pls) > 0:
            # Known planets with P in [2, 1.2*span_ep1] and K expected > 0.5 m/s
            # For tau Cet (disputed claims), do NOT subtract disputed planets from HZ search; test separately!
            if nm != "* tau Cet":
                for p_name, p_orb, m_e in known_pls:
                    if 1.5 <= p_orb <= 1.2 * span_ep1:
                        # Refine locally within +/- 5% of published period
                        w_lo, w_hi = max(1.5, 0.95 * p_orb), min(1.3 * span_ep1, 1.05 * p_orb)
                        other_k = [po for pn2, po, _ in known_pls if pn2 != p_name and 1.5 <= po <= 1.2 * span_ep1]
                        f_known = eng.fit_sinusoid_white(ndf, p_orb, include_trend=use_trend, extra_periods=other_k)
                        if role == "POSITIVE_CONTROL":
                            # Also fit GP at known planet period
                            gp_k = eng.fit_gp_null_and_alt(ndf, p_orb, include_trend=use_trend, extra_periods=other_k)
                            # Expected circular K from NEA mass
                            k_exp = float(28.4329 * (m_e / 317.8284) * (p_orb / 365.25636)**(-1/3) * t["mass_msun"]**(-2/3)) if np.isfinite(m_e) else np.nan
                            # Unconstrained local peak check
                            X_ok = X0_base
                            if other_k:
                                ex_c = []
                                for ep in other_k:
                                    ww = 2.0 * np.pi * (t_arr - eng.T_REF) / ep
                                    ex_c.extend([np.cos(ww), np.sin(ww)])
                                X_ok = np.column_stack([X0_base] + ex_c)
                            ps_loc, dl_loc, _ = eng.scan_periodogram_fast(t_arr, y_arr, e_arr, X_ok, w_lo, w_hi, oversample=12.0)
                            p_rec = float(ps_loc[int(np.argmax(dl_loc))]) if len(ps_loc) else p_orb
                            # Estimate period uncertainty se_P ~ P^2 / (pi * span * SNR)
                            snr_k = f_known["K"] / max(f_known["se_K"], 1e-6)
                            se_p = (p_orb ** 2) / (math.pi * max(span_ep1, 30.0) * max(snr_k, 1.0))
                            pos_ctrl_rows.append({
                                "cluster_id": cid, "best_name": nm, "planet": p_name,
                                "P_nea_d": round(p_orb, 4), "P_rec_ep1_d": round(p_rec, 4),
                                "M_nea_Me": round(m_e, 2) if np.isfinite(m_e) else np.nan,
                                "K_exp_ms": round(k_exp, 2) if np.isfinite(k_exp) else np.nan,
                                "K_ep1_ms": round(f_known["K"], 3), "se_K_ep1": round(f_known["se_K"], 3),
                                "a_cos": round(f_known["a_cos"], 4), "b_sin": round(f_known["b_sin"], 4),
                                "se_P_est": round(se_p, 5),
                                "dlnl_white": round(f_known["dlnl_white"], 2),
                                "dlnl_gp": round(gp_k["dlnl_gp"], 2),
                                "K_gp_ms": round(gp_k["K_gp"], 3),
                                "in_hz": bool(t["P_hz_opt_in_d"] <= p_orb <= t["P_hz_opt_out_d"]),
                                "other_known_periods": ",".join(f"{x:.4f}" for x in other_k),
                            })
                        # Condition out strongly detected known planets (dlnL >= 6) when searching for NEW planets!
                        if f_known["dlnl_white"] >= 6.0:
                            cond_periods.append(p_orb)

        # Build conditioned base design matrix X0_cond (offsets [+ trend] [+ strongly detected known planets])
        X0_cond = X0_base
        if cond_periods:
            ex_c = []
            for ep in cond_periods:
                ww = 2.0 * np.pi * (t_arr - eng.T_REF) / ep
                ex_c.extend([np.cos(ww), np.sin(ww)])
            X0_cond = np.column_stack([X0_base] + ex_c)
        cond_null = eng.fit_profile_white(y_arr, e_arr, X0_cond)
        resid_rms = float(np.std(cond_null["resid"]))
        resid_mad = 1.4826 * float(np.median(np.abs(cond_null["resid"] - np.median(cond_null["resid"]))))
        jit_null = float(cond_null["jitter"])

        # --- B. HABITABLE ZONE DISCOVERY SCAN (White + GP-Whitened!) ---
        p_hz_in = float(t["P_hz_opt_in_d"])
        p_hz_out = float(min(t["P_hz_opt_out_d"], 1.25 * span_ep1))
        if p_hz_out <= p_hz_in * 1.05:
            p_hz_out = max(p_hz_in * 1.2, 1.25 * span_ep1)

        # 1. White GLS scan across Kopparapu Optimistic HZ
        ps_w, dlnl_w, Ks_w = eng.scan_periodogram_fast(t_arr, y_arr, e_arr, X0_cond, p_hz_in, p_hz_out, oversample=8.0, fixed_jitter=jit_null)
        top_w = pick_distinct_peaks(ps_w, dlnl_w, Ks_w, n_peaks=3, min_df_frac=0.05)

        # 2. Broad context scan (3 d .. 1.25*span) to check if strongest non-HZ peak creates aliases in HZ
        ps_all, dlnl_all, _ = eng.scan_periodogram_fast(t_arr, y_arr, e_arr, X0_cond, 3.0, min(1000.0, 1.25 * span_ep1), oversample=6.0, fixed_jitter=jit_null)
        p_global_best = float(ps_all[int(np.argmax(dlnl_all))]) if len(ps_all) else np.nan
        dlnl_global_best = float(np.max(dlnl_all)) if len(dlnl_all) else 0.0

        # 3. GP-whitened scan across Kopparapu Optimistic HZ (catches planets masked by correlated stellar noise!)
        try:
            ps_g, dlnl_g, Ks_g, gp_null_info = eng.gp_whitened_periodogram(ndf, p_hz_in, p_hz_out, include_trend=use_trend, extra_periods=cond_periods)
            top_g = pick_distinct_peaks(ps_g, dlnl_g, Ks_g, n_peaks=2, min_df_frac=0.05)
        except Exception as e:
            top_g = []
            gp_null_info = {"gp0_sigma": np.nan, "gp0_rho": np.nan, "gp0_Q": np.nan, "gp0_jit": np.nan}

        # Merge unique candidate peaks from white top-2 and GP-whitened top-1
        cand_peaks = []
        for src_tag, plist in [("WHITE", top_w[:2]), ("GP_WHITENED", top_g[:1])]:
            for _, per_pk, dl_fast, _ in plist:
                if not any(abs(per_pk - p0) / max(per_pk, p0) < 0.03 for _, p0, _ in cand_peaks):
                    cand_peaks.append((src_tag, per_pk, dl_fast))

        best_hz_dlnl_w = 0.0
        best_hz_dlnl_gp = 0.0
        best_hz_P = np.nan
        best_hz_K = np.nan
        best_hz_M = np.nan

        for rank_k, (src_tag, per_pk, dl_fast) in enumerate(cand_peaks):
            # Fine local period optimization (+/- 3%)
            w_lo = max(p_hz_in, 0.97 * per_pk)
            w_hi = min(p_hz_out, 1.03 * per_pk)
            ps_fine, dl_fine, _ = eng.scan_periodogram_fast(t_arr, y_arr, e_arr, X0_cond, w_lo, w_hi, oversample=40.0, fixed_jitter=jit_null)
            p_ref = float(ps_fine[int(np.argmax(dl_fine))]) if len(ps_fine) else per_pk

            # Exact profile-likelihood white fit at p_ref
            fw = eng.fit_sinusoid_white(ndf, p_ref, include_trend=use_trend, extra_periods=cond_periods)
            # Exact joint celerite2 SHO GP fit at p_ref (run on rank 0 or any peak with dlnL_white >= 5.0 or GP_WHITENED >= 4.0)
            if rank_k == 0 or fw["dlnl_white"] >= 5.0 or dl_fast >= 4.0:
                fgp = eng.fit_gp_null_and_alt(ndf, p_ref, include_trend=use_trend, extra_periods=cond_periods)
            else:
                fgp = {"dlnl_gp": np.nan, "K_gp": np.nan, "se_K_gp": np.nan, "a_cos_gp": np.nan, "b_sin_gp": np.nan}

            m_imp = mass_earth_from_K(fw["K"], p_ref, t["mass_msun"])
            in_cons_hz = bool(t["P_hz_cons_in_d"] <= p_ref <= t["P_hz_cons_out_d"])

            # Check if matches any known planet (within 5%)
            is_known_match = any(abs(p_ref - po) / po < 0.05 for _, po, _ in known_pls)

            # Run full diagnostic vetting on rank 0 or any interesting peak (dlnL_white >= 6.0 or dlnL_gp >= 4.0)
            if rank_k == 0 or fw["dlnl_white"] >= 6.0 or (np.isfinite(fgp["dlnl_gp"]) and fgp["dlnl_gp"] >= 4.0):
                vet = eng.vet_diagnostics_ep1(ndf, p_ref, include_trend=use_trend, extra_periods=cond_periods)
            else:
                vet = {}

            # Run non-parametric bootstrap FAP on strong peaks (dlnL_white >= 7.0 or dlnL_gp >= 4.5)
            if fw["dlnl_white"] >= 7.0 or (np.isfinite(fgp["dlnl_gp"]) and fgp["dlnl_gp"] >= 4.5):
                fap_boot = eng.bootstrap_hz_fap(ndf, p_hz_in, p_hz_out, dl_fast, include_trend=use_trend, extra_periods=cond_periods, n_boot=300, seed=1000 + cid)
            else:
                fap_boot = np.nan

            snr_k = fw["K"] / max(fw["se_K"], 1e-6)
            se_p = (p_ref ** 2) / (math.pi * max(span_ep1, 30.0) * max(snr_k, 1.0))

            if fw["dlnl_white"] > best_hz_dlnl_w:
                best_hz_dlnl_w = fw["dlnl_white"]
                best_hz_dlnl_gp = fgp["dlnl_gp"] if np.isfinite(fgp["dlnl_gp"]) else 0.0
                best_hz_P = p_ref
                best_hz_K = fw["K"]
                best_hz_M = m_imp

            hz_candidate_rows.append({
                "cluster_id": cid, "best_name": nm, "role": role, "scan_source": src_tag,
                "n_ep1_nights": n_nights, "ep1_span_d": round(span_ep1, 1),
                "use_trend": use_trend, "cond_periods": ",".join(f"{x:.3f}" for x in cond_periods),
                "P_cand_d": round(p_ref, 4), "se_P_est": round(se_p, 4),
                "in_cons_hz": in_cons_hz, "is_known_match": is_known_match,
                "K_white_ms": round(fw["K"], 3), "se_K_white": round(fw["se_K"], 3),
                "a_cos": round(fw["a_cos"], 4), "b_sin": round(fw["b_sin"], 4),
                "M_sini_Me": round(m_imp, 2),
                "dlnl_white": round(fw["dlnl_white"], 2),
                "dlnl_gp": round(fgp["dlnl_gp"], 2) if np.isfinite(fgp["dlnl_gp"]) else np.nan,
                "K_gp_ms": round(fgp["K_gp"], 3) if np.isfinite(fgp["K_gp"]) else np.nan,
                "se_K_gp": round(fgp["se_K_gp"], 3) if np.isfinite(fgp["se_K_gp"]) else np.nan,
                "a_cos_gp": round(fgp["a_cos_gp"], 4) if np.isfinite(fgp.get("a_cos_gp", np.nan)) else np.nan,
                "b_sin_gp": round(fgp["b_sin_gp"], 4) if np.isfinite(fgp.get("b_sin_gp", np.nan)) else np.nan,
                "fap_boot": round(fap_boot, 4) if np.isfinite(fap_boot) else np.nan,
                "p_global_best_d": round(p_global_best, 2),
                "dlnl_global_best": round(dlnl_global_best, 2),
                **vet,
            })

        # --- C. NEGATIVE / SYNTHETIC NULL CONTROL on the 4 RV standards ---
        if role == "NEGATIVE_BENCHMARK_AND_HZ":
            # Generate 50 phase-scrambled / permuted realizations of Ep1 residuals and measure max dlnL_white in HZ
            rng = np.random.default_rng(777 + cid)
            r0 = cond_null["resid"]
            max_dlnls = []
            for _ in range(50):
                y_null = r0[rng.permutation(len(r0))]
                _, dl_n, _ = eng.scan_periodogram_fast(t_arr, y_null, e_arr, X0_cond, p_hz_in, p_hz_out, oversample=6.0, fixed_jitter=jit_null)
                if len(dl_n):
                    max_dlnls.append(float(np.max(dl_n)))
            max_dlnls = np.array(max_dlnls)
            null_ctrl_rows.append({
                "cluster_id": cid, "best_name": nm, "n_ep1_nights": n_nights,
                "med_dvrms_ms": round(med_err, 3), "resid_rms_ms": round(resid_rms, 3),
                "resid_mad_ms": round(resid_mad, 3), "jit_white_ms": round(jit_null, 3),
                "gp0_sigma_ms": gp_null_info.get("gp0_sigma", np.nan),
                "gp0_rho_d": gp_null_info.get("gp0_rho", np.nan),
                "null_sim_median_dlnl": round(float(np.median(max_dlnls)), 2),
                "null_sim_p95_dlnl": round(float(np.quantile(max_dlnls, 0.95)), 2),
                "null_sim_max_dlnl": round(float(np.max(max_dlnls)), 2),
                "null_sim_frac_ge8": round(float(np.mean(max_dlnls >= 8.0)), 4),
            })

        # --- D. EMPIRICAL MASS SENSITIVITY LIMIT AT HZ MIDPOINT ---
        # Effective per-night noise sigma_eff = sqrt(med_err^2 + jit_null^2)
        # For dlnL >= 8.0 (~4.0 sigma for 2 dof: sqrt(2*8) = 4.0), K_det ~ 4.0 * sqrt(2 / N) * sigma_eff
        sigma_eff = math.hypot(med_err, jit_null)
        k_lim_ep1 = 4.0 * math.sqrt(2.0 / max(n_nights, 1)) * sigma_eff
        p_hz_mid = math.sqrt(t["P_hz_cons_in_d"] * t["P_hz_cons_out_d"])
        m_lim_ep1_mid = mass_earth_from_K(k_lim_ep1, p_hz_mid, t["mass_msun"])
        m_lim_ep1_in = mass_earth_from_K(k_lim_ep1, t["P_hz_opt_in_d"], t["mass_msun"])

        star_summaries.append({
            "cluster_id": cid, "best_name": nm, "role": role,
            "n_ep1_nights": n_nights, "ep1_span_d": round(span_ep1, 1),
            "med_dvrms_ms": round(med_err, 3), "raw_rms_ms": round(raw_rms, 3),
            "resid_rms_ms": round(resid_rms, 3), "resid_mad_ms": round(resid_mad, 3),
            "jit_white_ms": round(jit_null, 3), "sigma_eff_ms": round(sigma_eff, 3),
            "gp0_sigma_ms": gp_null_info.get("gp0_sigma", np.nan),
            "gp0_rho_d": gp_null_info.get("gp0_rho", np.nan),
            "gp0_jit_ms": gp_null_info.get("gp0_jit", np.nan),
            "use_trend": use_trend, "n_cond_known": len(cond_periods),
            "K_lim_ep1_ms": round(k_lim_ep1, 3),
            "M_lim_hz_in_Me": round(m_lim_ep1_in, 2),
            "M_lim_hz_mid_Me": round(m_lim_ep1_mid, 2),
            "best_hz_P_d": round(best_hz_P, 2) if np.isfinite(best_hz_P) else np.nan,
            "best_hz_K_ms": round(best_hz_K, 3) if np.isfinite(best_hz_K) else np.nan,
            "best_hz_M_Me": round(best_hz_M, 2) if np.isfinite(best_hz_M) else np.nan,
            "best_hz_dlnl_w": round(best_hz_dlnl_w, 2),
            "best_hz_dlnl_gp": round(best_hz_dlnl_gp, 2),
        })

        if (idx_t + 1) % 10 == 0 or (idx_t + 1) == len(lock["targets"]):
            print(f"  processed {idx_t+1}/{len(lock['targets'])} stars ({time.time()-t_start:.1f}s) | latest={nm} rms={resid_rms:.2f}m/s best_HZ_dlnL_w={best_hz_dlnl_w:.1f} gp={best_hz_dlnl_gp:.1f}", flush=True)

    df_sum = pd.DataFrame(star_summaries)
    df_pos = pd.DataFrame(pos_ctrl_rows)
    df_cand = pd.DataFrame(hz_candidate_rows)
    df_null = pd.DataFrame(null_ctrl_rows)

    df_sum.to_csv(RES_DIR / "ep1_star_summary.csv", index=False)
    df_pos.to_csv(RES_DIR / "ep1_positive_controls.csv", index=False)
    df_cand.to_csv(RES_DIR / "ep1_hz_candidates_all.csv", index=False)
    df_null.to_csv(RES_DIR / "ep1_negative_controls.csv", index=False)

    print(f"\n=== EP1 DISCOVERY COMPLETE in {time.time()-t_start:.1f}s ===", flush=True)
    print("\n--- 1. POSITIVE CONTROLS RECOVERY (NEID Ep1) ---")
    if len(df_pos):
        print(df_pos[["best_name", "planet", "P_nea_d", "P_rec_ep1_d", "K_exp_ms", "K_ep1_ms", "se_K_ep1", "dlnl_white", "dlnl_gp", "in_hz"]].to_string(index=False))

    print("\n--- 2. NEGATIVE / PRECISION CONTROLS (NEID Ep1) ---")
    if len(df_null):
        print(df_null.to_string(index=False))

    print("\n--- 3. TOP NOVEL HZ CANDIDATES (dlnl_white >= 6.0 OR dlnl_gp >= 4.0, not known match) ---")
    novel = df_cand[(~df_cand["is_known_match"]) & ((df_cand["dlnl_white"] >= 6.0) | (df_cand["dlnl_gp"].fillna(0) >= 4.0))].sort_values("dlnl_gp", ascending=False)
    if len(novel):
        cols_c = ["cluster_id", "best_name", "P_cand_d", "in_cons_hz", "K_white_ms", "M_sini_Me", "dlnl_white", "dlnl_gp", "fap_boot", "W_cand", "near_annual_alias", "K_ratio_sum_mod", "p_diff_mod_sum", "p_sin_berv", "min_loso_dlnl"]
        print(novel[cols_c].to_string(index=False))
    else:
        print("NONE exceeding dlnL_white >= 6.0 or dlnL_gp >= 4.0!")

    print("\n--- 4. BEST EMPIRICAL HZ MASS SENSITIVITY (top 20 stars by M_lim_hz_mid_Me) ---")
    print(df_sum.sort_values("M_lim_hz_mid_Me")[["best_name", "role", "n_ep1_nights", "med_dvrms_ms", "resid_rms_ms", "sigma_eff_ms", "M_lim_hz_in_Me", "M_lim_hz_mid_Me", "best_hz_dlnl_w", "best_hz_dlnl_gp"]].head(20).to_string(index=False))


if __name__ == "__main__":
    main()
