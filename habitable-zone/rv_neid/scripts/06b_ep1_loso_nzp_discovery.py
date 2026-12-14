#!/usr/bin/env python3
"""
Step 06b (STRICTLY EPOCH 1 ONLY — ZERO EPOCH 2 DATA TOUCHED!):
Constructs a strictly Leave-One-Star-Out (LOSO) NEID Common-Mode Zero-Point (NZP) correction
separately on pre-Contreras-Fire (MJD < 59800) and post-Contreras-Fire (MJD >= 59800) Epoch 1
data using quiet NEID HR reference stars (excluding target itself, zero self-subtraction!).
Re-runs:
  1) Positive controls validation (before vs after LOSO-NZP!)
  2) Negative/RV-standard controls noise floor (before vs after LOSO-NZP!)
  3) Full Kopparapu HZ discovery scan (white + celerite2 SHO GP + GP-whitened + full vetting!)
     across all 45 locked Epoch 1 stars!
  4) Empirical HZ mass-sensitivity limits after LOSO-NZP!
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

FIRE_MJD = 59800.0  # June-Nov 2022 Kitt Peak Contreras Fire shutdown boundary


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


def weighted_median(values: np.ndarray, weights: np.ndarray) -> float:
    order = np.argsort(values)
    v = values[order]
    w = weights[order]
    cw = np.cumsum(w)
    idx = int(np.searchsorted(cw, 0.5 * cw[-1]))
    return float(v[min(idx, len(v) - 1)])


def compute_loso_nzp(target_cid: int, target_mjds: np.ndarray, ref_bank: pd.DataFrame,
                     sigma_days: float = 20.0, max_window_days: float = 60.0):
    """
    Strictly Leave-One-Star-Out (LOSO) common-mode NEID zero-point at target_mjds.
    Never crosses FIRE_MJD = 59800.0 boundary; excludes all points from target_cid.
    Returns (nzp_ms, nzp_err_ms, n_ref_eff).
    """
    sub_all = ref_bank[ref_bank["cluster_id"] != target_cid]
    nzp = np.zeros(len(target_mjds), dtype=float)
    nzp_err = np.full(len(target_mjds), 0.3, dtype=float)
    n_eff = np.zeros(len(target_mjds), dtype=int)

    for era_flag in [False, True]:
        mask_t = (target_mjds >= FIRE_MJD) == era_flag
        if not np.any(mask_t):
            continue
        ref_e = sub_all[(sub_all["mjd"] >= FIRE_MJD) == era_flag]
        if len(ref_e) < 5:
            continue
        rm = ref_e["mjd"].to_numpy(dtype=float)
        rr = ref_e["rv_ref"].to_numpy(dtype=float)
        re_w = 1.0 / (ref_e["err"].to_numpy(dtype=float) ** 2 + 1.0 ** 2)

        for idx in np.where(mask_t)[0]:
            t0 = target_mjds[idx]
            dt = np.abs(rm - t0)
            in_w = dt <= max_window_days
            if np.sum(in_w) < 6:
                in_w = dt <= 120.0
            if np.sum(in_w) < 4:
                continue
            w = re_w[in_w] * np.exp(-0.5 * (dt[in_w] / sigma_days) ** 2)
            if np.sum(w) <= 0:
                continue
            val = weighted_median(rr[in_w], w)
            mad = 1.4826 * weighted_median(np.abs(rr[in_w] - val), w)
            neff = float((np.sum(w) ** 2) / np.sum(w * w))
            nzp[idx] = val
            nzp_err[idx] = max(1.253 * mad / math.sqrt(max(neff, 1.0)), 0.15)
            n_eff[idx] = int(round(neff))
    return nzp, nzp_err, n_eff


def pick_distinct_peaks(periods, dlnls, Ks, n_peaks=3, min_df_frac=0.05):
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
    t0 = time.time()
    lock = verify_seal1()
    ep1_sum = pd.read_csv(RES_DIR / "ep1_star_summary.csv")

    # Assert ZERO Ep2 data exists!
    ep2_files = list((ROOT / "data/ep2").glob("*")) if (ROOT / "data/ep2").exists() else []
    assert len(ep2_files) == 0, "CRITICAL: Ep2 data exists during Ep1 LOSO-NZP discovery!"

    # Build quiet Ep1 reference bank from stars with resid_rms < 2.2 m/s, n_ep1_nights >= 35, and 0 giant planets
    # (excluding stars with known >10 m/s planets; note each star is REMOVED when correcting itself!)
    ref_cids = set(ep1_sum[(ep1_sum["n_cond_known"] == 0) & (ep1_sum["resid_rms_ms"] < 2.2) & (ep1_sum["n_ep1_nights"] >= 35)]["cluster_id"].astype(int).tolist())
    print(f"=== BUILDING LOSO-NZP REFERENCE BANK FROM {len(ref_cids)} QUIET EP1 STARS ===", flush=True)

    nightly_cache = {}
    ref_rows = []
    for t in lock["targets"]:
        cid = int(t["cluster_id"])
        nm = t["best_name"]
        slug = f"cl{cid:04d}_{safe_slug(nm)}"
        raw_df = pd.read_csv(DATA_EP1 / f"{slug}_ep1.csv")
        known_pls = parse_known_periods(t.get("known_planets_nea", ""))
        has_giant = any((np.isfinite(ms) and ms > 50.0 and per < 1500.0) for _, per, ms in known_pls)
        ndf = eng.prepare_nightly_series(raw_df, skip_mad_clip=has_giant)
        nightly_cache[cid] = (ndf, known_pls)
        if cid in ref_cids and len(ndf) >= 20:
            # Remove any star-specific linear drift (if significant) so binary trends don't pollute NZP!
            t_arr = ndf["bjd"].to_numpy(dtype=float)
            y_arr = ndf["rv"].to_numpy(dtype=float)
            e_arr = ndf["err"].to_numpy(dtype=float)
            g_arr = ndf["group"].to_numpy()
            X_no, _ = eng.build_base_design(t_arr, g_arr, include_trend=False)
            X_tr, _ = eng.build_base_design(t_arr, g_arr, include_trend=True)
            f_no = eng.fit_profile_white(y_arr, e_arr, X_no)
            f_tr = eng.fit_profile_white(y_arr, e_arr, X_tr)
            # Only remove linear trend if huge (e.g. >3 m/s/yr binary like 61 Cyg A!)
            y_ref = f_tr["resid"] if (2.0 * (f_tr["lnl"] - f_no["lnl"]) - math.log(len(ndf)) >= 12.0) else (y_arr - np.median(y_arr))
            for k in range(len(ndf)):
                ref_rows.append({
                    "cluster_id": cid, "star": nm,
                    "mjd": float(t_arr[k] - 2400000.5),
                    "rv_ref": float(y_ref[k]),
                    "err": float(e_arr[k]),
                })

    ref_bank = pd.DataFrame(ref_rows)
    ref_bank.to_csv(RES_DIR / "ep1_nzp_reference_bank.csv", index=False)
    print(f"Reference bank: {len(ref_bank)} star-nights across {ref_bank['cluster_id'].nunique()} quiet stars "
          f"(pre-fire: {int((ref_bank['mjd']<FIRE_MJD).sum())}, post-fire: {int((ref_bank['mjd']>=FIRE_MJD).sum())})", flush=True)

    # Save global NZP curve (on 15-day grid) for provenance & plotting
    grid_mjd = np.concatenate([np.arange(59205.0, 59745.0, 15.0), np.arange(59895.0, 60600.0, 15.0)])
    gnzp, gerr, gneff = compute_loso_nzp(-999, grid_mjd, ref_bank)
    pd.DataFrame({"mjd": grid_mjd, "nzp_ms": np.round(gnzp, 3), "nzp_err_ms": np.round(gerr, 3), "n_eff": gneff}).to_csv(RES_DIR / "ep1_global_nzp_curve.csv", index=False)

    # Re-run full Ep1 discovery & control suite on LOSO-NZP-corrected RVs!
    star_summaries = []
    pos_ctrl_rows = []
    hz_candidate_rows = []

    for idx_t, t in enumerate(lock["targets"]):
        cid = int(t["cluster_id"])
        nm = t["best_name"]
        role = t["role"]
        ndf_orig, known_pls = nightly_cache[cid]
        if len(ndf_orig) < 12:
            continue

        ndf = ndf_orig.copy()
        mjds = ndf["bjd"].to_numpy(dtype=float) - 2400000.5
        nzp_ms, nzp_err, n_eff = compute_loso_nzp(cid, mjds, ref_bank)
        ndf["nzp_ms"] = nzp_ms
        ndf["nzp_err_ms"] = nzp_err
        ndf["rv_raw"] = ndf["rv"]
        ndf["rv"] = ndf["rv"] - nzp_ms
        if ndf["rv_sum"].notna().any():
            ndf["rv_sum"] = ndf["rv_sum"] - nzp_ms
        ndf["err"] = np.hypot(ndf["err"].to_numpy(dtype=float), nzp_err)

        # Also add pre/post fire era offset group if both eras have >= 5 nights (guards any star-specific color-dependent fire step!)
        era = np.where(mjds < FIRE_MJD, "PRE", "POST")
        if int(np.sum(era == "PRE")) >= 5 and int(np.sum(era == "POST")) >= 5:
            ndf["group"] = ndf["group"].astype(str) + "_" + era
            gc = ndf["group"].value_counts()
            # Collapse any tiny sub-group < 5 nights into era only
            if gc.min() < 5:
                ndf["group"] = "NEID_" + era

        t_arr = ndf["bjd"].to_numpy(dtype=float)
        y_arr = ndf["rv"].to_numpy(dtype=float)
        e_arr = ndf["err"].to_numpy(dtype=float)
        g_arr = ndf["group"].to_numpy()
        span_ep1 = float(np.max(t_arr) - np.min(t_arr))
        n_nights = len(ndf)
        med_err = float(np.median(e_arr))

        X_no, _ = eng.build_base_design(t_arr, g_arr, include_trend=False)
        X_tr, _ = eng.build_base_design(t_arr, g_arr, include_trend=True)
        f_no = eng.fit_profile_white(y_arr, e_arr, X_no)
        f_tr = eng.fit_profile_white(y_arr, e_arr, X_tr)
        use_trend = (2.0 * (f_tr["lnl"] - f_no["lnl"]) - math.log(n_nights)) >= 6.0
        X0_base = X_tr if use_trend else X_no

        # Positive controls recovery (post-LOSO-NZP!)
        cond_periods = []
        if role == "POSITIVE_CONTROL" or len(known_pls) > 0:
            if nm != "* tau Cet":
                for p_name, p_orb, m_e in known_pls:
                    if 1.5 <= p_orb <= 1.2 * span_ep1:
                        other_k = [po for pn2, po, _ in known_pls if pn2 != p_name and 1.5 <= po <= 1.2 * span_ep1]
                        f_known = eng.fit_sinusoid_white(ndf, p_orb, include_trend=use_trend, extra_periods=other_k)
                        if role == "POSITIVE_CONTROL":
                            gp_k = eng.fit_gp_null_and_alt(ndf, p_orb, include_trend=use_trend, extra_periods=other_k)
                            snr_k = f_known["K"] / max(f_known["se_K"], 1e-6)
                            se_p = (p_orb ** 2) / (math.pi * max(span_ep1, 30.0) * max(snr_k, 1.0))
                            pos_ctrl_rows.append({
                                "cluster_id": cid, "best_name": nm, "planet": p_name,
                                "P_nea_d": round(p_orb, 4), "M_nea_Me": round(m_e, 2) if np.isfinite(m_e) else np.nan,
                                "K_ep1_nzp": round(f_known["K"], 3), "se_K_nzp": round(f_known["se_K"], 3),
                                "a_cos": round(f_known["a_cos"], 4), "b_sin": round(f_known["b_sin"], 4),
                                "se_P_est": round(se_p, 5),
                                "dlnl_white_nzp": round(f_known["dlnl_white"], 2),
                                "dlnl_gp_nzp": round(gp_k["dlnl_gp"], 2),
                                "in_hz": bool(t["P_hz_opt_in_d"] <= p_orb <= t["P_hz_opt_out_d"]),
                                "other_known_periods": ",".join(f"{x:.4f}" for x in other_k),
                            })
                        if f_known["dlnl_white"] >= 6.0:
                            cond_periods.append(p_orb)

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
        rms_before = float(ep1_sum.loc[ep1_sum["cluster_id"] == cid, "resid_rms_ms"].iloc[0])

        # HZ scan (white + GP-whitened)
        p_hz_in = float(t["P_hz_opt_in_d"])
        p_hz_out = float(min(t["P_hz_opt_out_d"], 1.25 * span_ep1))
        if p_hz_out <= p_hz_in * 1.05:
            p_hz_out = max(p_hz_in * 1.2, 1.25 * span_ep1)

        ps_w, dlnl_w, Ks_w = eng.scan_periodogram_fast(t_arr, y_arr, e_arr, X0_cond, p_hz_in, p_hz_out, oversample=8.0, fixed_jitter=jit_null)
        top_w = pick_distinct_peaks(ps_w, dlnl_w, Ks_w, n_peaks=3, min_df_frac=0.05)

        try:
            ps_g, dlnl_g, Ks_g, gp_null_info = eng.gp_whitened_periodogram(ndf, p_hz_in, p_hz_out, include_trend=use_trend, extra_periods=cond_periods)
            top_g = pick_distinct_peaks(ps_g, dlnl_g, Ks_g, n_peaks=2, min_df_frac=0.05)
        except Exception:
            top_g = []
            gp_null_info = {"gp0_sigma": np.nan, "gp0_rho": np.nan, "gp0_Q": np.nan, "gp0_jit": np.nan}

        cand_peaks = []
        for src_tag, plist in [("WHITE", top_w[:2]), ("GP_WHITENED", top_g[:1])]:
            for _, per_pk, dl_fast, _ in plist:
                if not any(abs(per_pk - p0) / max(per_pk, p0) < 0.03 for _, p0, _ in cand_peaks):
                    cand_peaks.append((src_tag, per_pk, dl_fast))

        best_w, best_gp, best_p, best_k, best_m = 0.0, 0.0, np.nan, np.nan, np.nan
        for rank_k, (src_tag, per_pk, dl_fast) in enumerate(cand_peaks):
            w_lo, w_hi = max(p_hz_in, 0.97 * per_pk), min(p_hz_out, 1.03 * per_pk)
            ps_fine, dl_fine, _ = eng.scan_periodogram_fast(t_arr, y_arr, e_arr, X0_cond, w_lo, w_hi, oversample=40.0, fixed_jitter=jit_null)
            p_ref = float(ps_fine[int(np.argmax(dl_fine))]) if len(ps_fine) else per_pk
            fw = eng.fit_sinusoid_white(ndf, p_ref, include_trend=use_trend, extra_periods=cond_periods)
            if rank_k == 0 or fw["dlnl_white"] >= 5.0 or dl_fast >= 4.0:
                fgp = eng.fit_gp_null_and_alt(ndf, p_ref, include_trend=use_trend, extra_periods=cond_periods)
            else:
                fgp = {"dlnl_gp": np.nan, "K_gp": np.nan, "se_K_gp": np.nan, "a_cos_gp": np.nan, "b_sin_gp": np.nan}
            m_imp = mass_earth_from_K(fw["K"], p_ref, t["mass_msun"])
            is_known_match = any(abs(p_ref - po) / po < 0.05 for _, po, _ in known_pls)
            in_cons_hz = bool(t["P_hz_cons_in_d"] <= p_ref <= t["P_hz_cons_out_d"])

            vet = eng.vet_diagnostics_ep1(ndf, p_ref, include_trend=use_trend, extra_periods=cond_periods) if (rank_k == 0 or fw["dlnl_white"] >= 5.5 or (np.isfinite(fgp["dlnl_gp"]) and fgp["dlnl_gp"] >= 4.0)) else {}
            fap_boot = eng.bootstrap_hz_fap(ndf, p_hz_in, p_hz_out, dl_fast, include_trend=use_trend, extra_periods=cond_periods, n_boot=300, seed=2000 + cid) if (fw["dlnl_white"] >= 6.5 or (np.isfinite(fgp["dlnl_gp"]) and fgp["dlnl_gp"] >= 4.5)) else np.nan

            # Also check if NZP itself has periodicity at p_ref!
            p_nzp_sin = eng.sinusoid_ftest_pvalue(t_arr, nzp_ms, p_ref)

            snr_k = fw["K"] / max(fw["se_K"], 1e-6)
            se_p = (p_ref ** 2) / (math.pi * max(span_ep1, 30.0) * max(snr_k, 1.0))

            if fw["dlnl_white"] > best_w:
                best_w = fw["dlnl_white"]
                best_gp = fgp["dlnl_gp"] if np.isfinite(fgp["dlnl_gp"]) else 0.0
                best_p, best_k, best_m = p_ref, fw["K"], m_imp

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
                "a_cos_gp": round(fgp["a_cos_gp"], 4) if np.isfinite(fgp.get("a_cos_gp", np.nan)) else np.nan,
                "b_sin_gp": round(fgp["b_sin_gp"], 4) if np.isfinite(fgp.get("b_sin_gp", np.nan)) else np.nan,
                "fap_boot": round(fap_boot, 4) if np.isfinite(fap_boot) else np.nan,
                "p_sin_nzp": round(p_nzp_sin, 5),
                **vet,
            })

        sigma_eff = math.hypot(med_err, jit_null)
        k_lim = 4.0 * math.sqrt(2.0 / max(n_nights, 1)) * sigma_eff
        p_hz_mid = math.sqrt(t["P_hz_cons_in_d"] * t["P_hz_cons_out_d"])
        m_lim_mid = mass_earth_from_K(k_lim, p_hz_mid, t["mass_msun"])
        m_lim_in = mass_earth_from_K(k_lim, t["P_hz_opt_in_d"], t["mass_msun"])

        star_summaries.append({
            "cluster_id": cid, "best_name": nm, "role": role, "n_ep1_nights": n_nights,
            "rms_raw_ms": round(rms_before, 3), "rms_nzp_ms": round(resid_rms, 3),
            "mad_nzp_ms": round(resid_mad, 3), "jit_nzp_ms": round(jit_null, 3),
            "sigma_eff_nzp_ms": round(sigma_eff, 3),
            "M_lim_in_nzp_Me": round(m_lim_in, 2), "M_lim_mid_nzp_Me": round(m_lim_mid, 2),
            "best_hz_P_d": round(best_p, 2) if np.isfinite(best_p) else np.nan,
            "best_hz_M_Me": round(best_m, 2) if np.isfinite(best_m) else np.nan,
            "best_hz_dlnl_w": round(best_w, 2), "best_hz_dlnl_gp": round(best_gp, 2),
        })

    df_sum = pd.DataFrame(star_summaries)
    df_pos = pd.DataFrame(pos_ctrl_rows)
    df_cand = pd.DataFrame(hz_candidate_rows)

    df_sum.to_csv(RES_DIR / "ep1_star_summary_nzp.csv", index=False)
    df_pos.to_csv(RES_DIR / "ep1_positive_controls_nzp.csv", index=False)
    df_cand.to_csv(RES_DIR / "ep1_hz_candidates_nzp.csv", index=False)

    print(f"\n=== EP1 LOSO-NZP DISCOVERY COMPLETE in {time.time()-t0:.1f}s ===", flush=True)
    print("\n--- 1. RMS REDUCTION ON QUIET STARS (RAW -> LOSO-NZP + FIRE-ERA OFFSET) ---")
    q_comp = df_sum[df_sum["cluster_id"].isin(ref_cids)].sort_values("rms_nzp_ms")
    print(q_comp[["best_name", "n_ep1_nights", "rms_raw_ms", "rms_nzp_ms", "mad_nzp_ms", "M_lim_in_nzp_Me", "M_lim_mid_nzp_Me", "best_hz_dlnl_w", "best_hz_dlnl_gp"]].to_string(index=False))

    print("\n--- 2. POSITIVE CONTROLS RECOVERY (LOSO-NZP) ---")
    print(df_pos[["best_name", "planet", "P_nea_d", "K_ep1_nzp", "se_K_nzp", "dlnl_white_nzp", "dlnl_gp_nzp", "in_hz"]].to_string(index=False))

    print("\n--- 3. ALL NOVEL HZ PEAKS POST-LOSO-NZP (dlnl_w >= 6.0 OR dlnl_gp >= 4.0) ---")
    novel = df_cand[(~df_cand["is_known_match"]) & ((df_cand["dlnl_white"] >= 6.0) | (df_cand["dlnl_gp"].fillna(0) >= 4.0))].sort_values("dlnl_gp", ascending=False)
    if len(novel):
        cols = ["cluster_id", "best_name", "P_cand_d", "in_cons_hz", "K_white_ms", "M_sini_Me", "dlnl_white", "dlnl_gp", "fap_boot", "W_cand", "near_annual_alias", "K_ratio_sum_mod", "p_diff_mod_sum", "p_cor_berv", "min_loso_dlnl"]
        print(novel[cols].to_string(index=False))
    else:
        print("NONE!")


if __name__ == "__main__":
    main()
