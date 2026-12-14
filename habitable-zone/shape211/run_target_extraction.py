#!/usr/bin/env python3
"""
Post-lock unblinded target extraction for EPIC 211904757 (C5 + C16 + C18).

Verifies SHA-256 digests of PLAN.md and PIPELINE_LOCK.json before unblinding.
Extracts all 8 target events strictly with out-of-event training (+/-0.40 d target
and +/-0.50 d FORMER exclusions), preserving all viable cadences including adverse
outcomes (Cycle 0 reset, Cycle 1 flare/impulse). Exports native TRICERATOPS-ready
normalized time series, decomposed per-exposure uncertainties, conservative common
scalar errors, and full event block covariance matrices.
"""
from __future__ import annotations

import os
import sys
import json
import time
import hashlib
import resource
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
OUT = os.path.dirname(os.path.abspath(__file__))
EXPORT_DIR = os.path.join(OUT, "exports")
os.makedirs(EXPORT_DIR, exist_ok=True)

sys.path.insert(0, os.path.join(OUT, "src"))
import k2_pixel_engine as eng


def verify_lock_hashes() -> Dict:
    """Verify PLAN.md and PIPELINE_LOCK.json SHA-256 digests before unblinding."""
    for fname, hfile in [("PLAN.md", "PLAN.sha256"), ("PIPELINE_LOCK.json", "PIPELINE_LOCK.sha256")]:
        expected = open(os.path.join(OUT, hfile)).read().split()[0]
        actual = hashlib.sha256(open(os.path.join(OUT, fname), "rb").read()).hexdigest()
        if actual != expected:
            raise RuntimeError(f"SHA-256 mismatch for {fname}: expected {expected}, got {actual}")
        print(f"  Verified {fname} sha256 = {actual[:16]}...")
    return json.load(open(os.path.join(OUT, "PIPELINE_LOCK.json")))


def compute_gaia_neighbor_dilution(camps: Dict[int, eng.CampaignData], k_ap: int = 8) -> Dict:
    """
    Compute upper-bound flux contamination from nearest Gaia DR4 neighbor
    (source 660995879171405952, 16.1 arcsec SE, dG = 3.16 mag => flux ratio ~ 0.0544)
    inside our HORNE, top-8 SAP, and mission apertures using the archived Kepler PRF.
    """
    # Nearest neighbor is 16.1" = 4.04 K2 pixels away (3.98"/pix), dG = 17.8205 - 14.6598 = 3.1607 mag
    # Flux ratio F_nbr / F_target in G-band ~ 10^(-0.4 * 3.1607) = 0.0544
    f_nbr_rel = 10.0 ** (-0.4 * (17.82053 - 14.659771))
    sep_pix = 16.1 / 3.98
    out = {}
    for c, cd in camps.items():
        ny, nx = cd.valid_pix.shape
        yy, xx = np.mgrid[0:ny, 0:nx]
        # Target PRF on stamp
        p_tgt = np.maximum(cd.prf_model.evaluate(yy, xx, cd.x0_ref, cd.y0_ref), 0.0)
        # Evaluate neighbor PRF across 8 azimuths at separation 4.04 pix (conservative max over orientation)
        ap_m = cd.mission_ap.astype(float)
        ap_8 = eng._topk_pixel_mask(cd, k_ap).astype(float)
        m_pos = np.maximum(cd.med_img, 0.0)
        w_h = np.where(ap_8.astype(bool) & (cd.med_var > 0), m_pos / np.where(cd.med_var > 0, cd.med_var, 1.0), 0.0)
        w_h /= max(float(np.max(w_h)), 1e-12)

        max_frac_m, max_frac_8, max_frac_h = 0.0, 0.0, 0.0
        for ang in np.linspace(0, 2 * np.pi, 16, endpoint=False):
            xn = cd.x0_ref + sep_pix * np.cos(ang)
            yn = cd.y0_ref + sep_pix * np.sin(ang)
            p_nbr = np.maximum(cd.prf_model.evaluate(yy, xx, xn, yn), 0.0)
            for w, name in [(ap_m, "m"), (ap_8, "8"), (w_h, "h")]:
                t_sum = float(np.sum(w * p_tgt))
                n_sum = float(np.sum(w * p_nbr))
                dil = (f_nbr_rel * n_sum) / max(t_sum + f_nbr_rel * n_sum, 1e-12)
                if name == "m":
                    max_frac_m = max(max_frac_m, dil)
                elif name == "8":
                    max_frac_8 = max(max_frac_8, dil)
                else:
                    max_frac_h = max(max_frac_h, dil)
        out[str(c)] = {
            "neighbor_gaia_id": "660995879171405952",
            "sep_arcsec": 16.1,
            "delta_G_mag": 3.161,
            "max_dilution_mission_ap": max_frac_m,
            "max_dilution_top8_sap": max_frac_8,
            "max_dilution_horne8": max_frac_h,
            "target_fluxratio_horne8": 1.0 - max_frac_h,
        }
    return out


def extract_reduction_for_targets(
    label: str,
    cfg: Dict,
    camps: Dict[int, eng.CampaignData],
    rules: Dict,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, Dict]:
    """
    Run one locked extraction configuration across C5, C16, C18, returning:
      - df_cad: per-cadence TRICERATOPS-ready event table (all 8 events, +/-0.25 d)
      - df_cov_full: full-window block covariance entries (ppm^2)
      - df_cov_core: protected-core baseline-propagated covariance entries (ppm^2)
      - summary: per-event & combined fixed-template depth, parity, equivalence audit, TRICERATOPS scalar errors
    """
    fam = cfg["family"]
    par = cfg["params"]
    nm_cal = cfg["noise_model"]["cal"]

    half_win = float(rules["local_half_window_d"])
    core_half = float(rules["protected_core_half_d"])
    clip_sig = float(rules["wing_clip_sigma"])
    tgt_ex = float(rules["target_train_exclude_d"])
    frm_ex = float(rules["former_train_exclude_d"])

    # Step 1: Extract full campaign out-of-event-trained series per campaign
    camp_res = {}
    full_lc_rows = []
    for c in [5, 16, 18]:
        cd = camps[c]
        # Build strict out-of-event training mask (+/-0.40 d around all 8 target events, +/-0.50 d around FORMER)
        ex_tgt = np.zeros(len(cd.time), dtype=bool)
        for tc in eng.TARGET_TIMES.values():
            ex_tgt |= np.isfinite(cd.time) & (np.abs(cd.time - tc) <= tgt_ex)
        ex_frm = np.zeros(len(cd.time), dtype=bool)
        for tf in eng.FORMER_TIMES:
            ex_frm |= np.isfinite(cd.time) & (np.abs(cd.time - tf) <= frm_ex)

        tr_mask = cd.valid_cad & (~cd.bit2048) & (~ex_tgt) & (~ex_frm)
        ev_mask = cd.valid_cad  # preserve ALL viable cadences including bit2048 & adverse events!
        res = eng.extract_family_on_masks(cd, cd.flux_cube, fam, tr_mask, ev_mask, params=par)
        camp_res[c] = res

        # Store full-campaign light curve rows for primary deliverable
        if label == "primary":
            ok = np.where(ev_mask & np.isfinite(res["flux"]))[0]
            for i in ok:
                full_lc_rows.append({
                    "campaign": c,
                    "cadenceno": int(cd.cadenceno[i]),
                    "bkjd": float(cd.time[i]),
                    "flux_corr": float(res["flux"][i]),
                    "err_phys_ppm": float(res["err_phys"][i] * 1e6),
                    "err_cal_mast_ppm": float(res["err_cal_mast"][i] * 1e6),
                    "err_sys_local_ppm": float(res["err_sys_param"][i] * 1e6),
                    "quality": int(cd.quality[i]),
                    "bit2048": int(cd.bit2048[i]),
                    "in_target_win": int(ex_tgt[i]),
                    "in_former_win": int(ex_frm[i]),
                })

    if label == "primary":
        pd.DataFrame(full_lc_rows).to_csv(
            os.path.join(EXPORT_DIR, "full_lc_primary_horne.csv.gz"), index=False, compression="gzip"
        )

    # Step 2: Assemble all 8 event windows with exact covariance & baseline propagation
    cad_rows = []
    cov_full_rows = []
    cov_core_rows = []
    event_summaries = []
    audit_rows = []

    # Map ev_mask indices inside each campaign to row index in X_ev
    ev_index_maps = {}
    for c in [5, 16, 18]:
        ev_idx = np.where(camp_res[c]["ev_mask"])[0]
        ev_index_maps[c] = {int(orig_i): pos for pos, orig_i in enumerate(ev_idx)}

    for cyc in eng.TARGET_CYCLES:
        c = eng.TARGET_CAMPAIGNS[cyc]
        tc = eng.TARGET_TIMES[cyc]
        cd = camps[c]
        res = camp_res[c]
        nm = nm_cal[str(c)]

        # Audit ALL raw TPF cadences in +/- half_win around tc (including dropped fatal ones!)
        in_win_all = np.isfinite(cd.time) & (np.abs(cd.time - tc) <= half_win)
        for i in np.where(in_win_all)[0]:
            audit_rows.append({
                "reduction": label,
                "campaign": c,
                "cycle": cyc,
                "cadenceno": int(cd.cadenceno[i]),
                "bkjd": float(cd.time[i]),
                "dt_d": float(cd.time[i] - tc),
                "quality": int(cd.quality[i]),
                "fatal_q": int((cd.quality[i] & eng.Q_FATAL) != 0),
                "bit2048": int(cd.bit2048[i]),
                "thruster": int(cd.thruster_flag[i]),
                "valid_cad": int(cd.valid_cad[i]),
                "in_core": int(abs(cd.time[i] - tc) <= core_half),
            })

        # Select viable cadences in +/- half_win
        # Preserve ALL valid_cad; note bit2048 impulsive outlier is flagged & excluded from wing baseline fit
        m_win = in_win_all & cd.valid_cad & np.isfinite(res["flux"])
        win_idx = np.where(m_win)[0]
        dt_w = cd.time[win_idx] - tc
        y_raw_ppm = (res["flux"][win_idx] - 1.0) * 1e6
        e_phys_ppm = res["err_phys"][win_idx] * 1e6
        e_cal_ppm = res["err_cal_mast"][win_idx] * 1e6
        e_sys_ppm = res["err_sys_param"][win_idx] * 1e6
        q_w = cd.quality[win_idx]
        b2048_w = cd.bit2048[win_idx]
        cadno_w = cd.cadenceno[win_idx]

        # Build exact full-window covariance Sigma_full (in ppm^2) from locked Cal noise model + sys param cov
        n_w = len(win_idx)
        sig_w_ex = float(nm["sig_white_excess_ppm"])
        sig_red = float(nm["sig_red_ppm"])
        ell_red = float(nm["ell_red_d"])
        c_inf = float(nm["cov_inflation_factor"])

        D_w = np.abs(dt_w[:, None] - dt_w[None, :])
        K_red = (sig_red ** 2) * np.exp(-D_w / ell_red) if sig_red > 0 else np.zeros((n_w, n_w))
        diag_base = e_cal_ppm ** 2 + sig_w_ex ** 2
        # Add exact within-window projected systematics covariance (in ppm^2)
        ev_rows = np.array([ev_index_maps[c][int(i)] for i in win_idx])
        X_w = res["X_ev"][ev_rows]
        Cw = res["Cw"]
        # Project out local linear trend [1, dt] from X_w so campaign DC drift doesn't inflate local cov
        xl_w = dt_w / half_win
        Xb_all = np.column_stack([np.ones(n_w), xl_w])
        Qb, _ = np.linalg.qr(Xb_all)
        X_w_proj = X_w - Qb @ (Qb.T @ X_w)
        K_sys = (X_w_proj @ Cw @ X_w_proj.T) * 1e12  # relative^2 -> ppm^2

        Sigma_all = (c_inf ** 2) * (np.diag(diag_base) + K_red) + K_sys
        # Symmetrize & verify positive definiteness
        Sigma_all = 0.5 * (Sigma_all + Sigma_all.T)
        eig_min = float(np.min(np.linalg.eigvalsh(Sigma_all)))
        if eig_min <= 0:
            raise RuntimeError(f"Non-PD covariance for {label} cycle {cyc}: min eig={eig_min}")

        # Wing identification & symmetric 5-sigma MAD wing clipping (NEVER clips protected core!)
        is_core = np.abs(dt_w) <= core_half
        is_wing_cand = (~is_core) & (~b2048_w)
        keep_wing = is_wing_cand.copy()
        for _ in range(2):
            idx_k = np.where(keep_wing)[0]
            Xb_k = Xb_all[idx_k]
            Sk = Sigma_all[np.ix_(idx_k, idx_k)]
            Sinv_Xb = np.linalg.solve(Sk, Xb_k)
            Cb = np.linalg.inv(Xb_k.T @ Sinv_Xb)
            coef = Cb @ (Sinv_Xb.T @ y_raw_ppm[idx_k])
            r_all = y_raw_ppm - Xb_all @ coef
            r_k = r_all[idx_k]
            mad = 1.4826 * np.median(np.abs(r_k - np.median(r_k)))
            sc = max(mad, 120.0)
            new_keep = is_wing_cand & (np.abs(r_all - np.median(r_k)) <= clip_sig * sc)
            if np.sum(new_keep) < 6:
                break
            keep_wing = new_keep

        # Retained samples for likelihood: ALL core cadences (excluding bit2048 only if flagged in wing,
        # keep core bit2048 explicitly flagged!) + unclipped wing cadences
        retained_mask = (is_core & (~b2048_w)) | keep_wing
        # Check if any bit2048 cadence landed in core (preserve it in separate audit & flag!)
        core_b2048 = is_core & b2048_w
        if np.any(core_b2048):
            print(f"  [NOTE] {label} cyc {cyc}: {int(np.sum(core_b2048))} bit2048 cadence in core (flagged!)")

        # Anchor local linear baseline strictly on kept wings using GLS under Sigma_wing
        idx_w = np.where(keep_wing)[0]
        idx_c = np.where(is_core & (~b2048_w))[0]
        idx_u = np.where(retained_mask)[0]

        Xb_w = Xb_all[idx_w]
        Xb_c = Xb_all[idx_c]
        S_ww = Sigma_all[np.ix_(idx_w, idx_w)]
        S_cc = Sigma_all[np.ix_(idx_c, idx_c)]
        S_cw = Sigma_all[np.ix_(idx_c, idx_w)]

        Sww_inv_Xw = np.linalg.solve(S_ww, Xb_w)
        Cov_base = np.linalg.inv(Xb_w.T @ Sww_inv_Xw)
        # Linear operator mapping y_w -> baseline_hat = A_base @ y_w
        A_base = Cov_base @ Sww_inv_Xw.T  # (2, n_wing)
        base_coef = A_base @ y_raw_ppm[idx_w]

        # Normalized residuals for all retained cadences: r = y_raw - Xb @ base_coef
        y_base_all = Xb_all @ base_coef
        res_ppm_all = y_raw_ppm - y_base_all

        # Exact propagated covariance for protected-core residuals r_c = y_c - X_c A_base y_w:
        # Cov(r_c) = S_cc - X_c A_base S_wc - S_cw A_base^T X_c^T + X_c Cov_base X_c^T
        M_cw = Xb_c @ A_base @ S_cw.T
        Sigma_core_prop = S_cc - M_cw - M_cw.T + Xb_c @ Cov_base @ Xb_c.T
        Sigma_core_prop = 0.5 * (Sigma_core_prop + Sigma_core_prop.T)

        # Fixed-template depth via Method 1 (full retained window with free baseline)
        # and Method 2 (protected-core only with Sigma_core_prop) -> check equivalence!
        prof_u = eng.trapezoid_integrated(dt_w[idx_u], eng.DUR_REF, eng.TAU_REF)
        prof_c = eng.trapezoid_integrated(dt_w[idx_c], eng.DUR_REF, eng.TAU_REF)

        S_uu = Sigma_all[np.ix_(idx_u, idx_u)]
        Xj_u = np.column_stack([np.ones(len(idx_u)), xl_w[idx_u], -prof_u])
        Suu_inv_Xj = np.linalg.solve(S_uu, Xj_u)
        Cov_j1 = np.linalg.inv(Xj_u.T @ Suu_inv_Xj)
        th1 = Cov_j1 @ (Suu_inv_Xj.T @ y_raw_ppm[idx_u])
        d_m1, se_m1 = float(th1[2]), float(np.sqrt(Cov_j1[2, 2]))

        # Method 2 (protected core with baseline-propagated covariance, note prof_w ~ 0 in wings since dur=0.0624 < 2*0.065)
        Sc_inv_p = np.linalg.solve(Sigma_core_prop, -prof_c)
        var_m2 = 1.0 / float((-prof_c) @ Sc_inv_p)
        d_m2 = float((Sc_inv_p @ res_ppm_all[idx_c]) * var_m2)
        se_m2 = float(np.sqrt(var_m2))

        # Verify exactness when template is zero in wings: check max |prof| in wings
        max_prof_wing = float(np.max(np.abs(eng.trapezoid_integrated(dt_w[idx_w], eng.DUR_REF, eng.TAU_REF))))

        # Also compute conservative TRICERATOPS common error per campaign
        tric_err_c = float(nm["triceratops_common_err_ppm"])

        # Adverse-event indicators (strictly factual, preserved!)
        near_reset = int(cyc == 0)
        near_impulse = int(cyc == 1)

        event_summaries.append({
            "campaign": c,
            "cycle": cyc,
            "parity": "even" if cyc % 2 == 0 else "odd",
            "tc_bkjd": tc,
            "n_retained": int(len(idx_u)),
            "n_core": int(len(idx_c)),
            "n_wing": int(len(idx_w)),
            "n_wing_clipped": int(np.sum(is_wing_cand & (~keep_wing))),
            "n_bit2048_win": int(np.sum(b2048_w)),
            "n_in_gt20pct": int(np.sum(prof_c > 0.2)),
            "support": float(np.sum(prof_c) * eng.TIMEDEL_K2 / eng.DUR_REF),
            "depth_m1_full_ppm": d_m1,
            "err_m1_full_ppm": se_m1,
            "z_m1": d_m1 / se_m1,
            "depth_m2_core_ppm": d_m2,
            "err_m2_core_ppm": se_m2,
            "m1_minus_m2_ppm": d_m1 - d_m2,
            "max_prof_wing": max_prof_wing,
            "near_reset": near_reset,
            "near_impulse": near_impulse,
        })

        # Save per-cadence rows (ALL viable cadences in window, with explicit retained/wing_clip/bit2048 flags!)
        diag_full_std = np.sqrt(np.diag(Sigma_all))
        for local_k in range(n_w):
            # Core propagated std for core points, full std for wing points
            if local_k in idx_c:
                c_pos = int(np.where(idx_c == local_k)[0][0])
                err_prop_k = float(np.sqrt(Sigma_core_prop[c_pos, c_pos]))
            else:
                err_prop_k = float(diag_full_std[local_k])
            cad_rows.append({
                "campaign": c,
                "cycle": cyc,
                "cadenceno": int(cadno_w[local_k]),
                "bkjd": float(cd.time[win_idx[local_k]]),
                "time_d": float(dt_w[local_k]),  # Native TRICERATOPS time (days from mid-transit)
                "flux": float(1.0 + res_ppm_all[local_k] * 1e-6),  # Native TRICERATOPS normalized flux
                "flux_err": float(err_prop_k * 1e-6),              # Per-exposure total propagated error
                "flux_err_common": float(tric_err_c * 1e-6),       # Campaign conservative TRICERATOPS scalar
                "raw_corr_ppm": float(y_raw_ppm[local_k]),
                "baseline_ppm": float(y_base_all[local_k]),
                "residual_ppm": float(res_ppm_all[local_k]),
                "err_phys_ppm": float(e_phys_ppm[local_k]),
                "err_cal_mast_ppm": float(e_cal_ppm[local_k]),
                "err_sys_local_ppm": float(e_sys_ppm[local_k]),
                "err_white_excess_ppm": sig_w_ex,
                "err_diag_full_ppm": float(diag_full_std[local_k]),
                "err_core_prop_ppm": err_prop_k,
                "xline": float(xl_w[local_k]),
                "wing": int(not is_core[local_k]),
                "wing_clipped": int(is_wing_cand[local_k] and (not keep_wing[local_k])),
                "retained": int(retained_mask[local_k]),
                "quality": int(q_w[local_k]),
                "bit2048": int(b2048_w[local_k]),
                "near_reset": near_reset,
                "near_impulse": near_impulse,
                "template_ref": float(eng.trapezoid_integrated(np.array([dt_w[local_k]]), eng.DUR_REF, eng.TAU_REF)[0]),
            })

        # Save block covariance entries for retained full-window & protected-core
        for a_i, orig_a in enumerate(idx_u):
            for b_i in range(a_i, len(idx_u)):
                orig_b = idx_u[b_i]
                cov_full_rows.append({
                    "campaign": c,
                    "cycle": cyc,
                    "cadenceno_i": int(cadno_w[orig_a]),
                    "cadenceno_j": int(cadno_w[orig_b]),
                    "cov_ppm2": float(Sigma_all[orig_a, orig_b]),
                })
        for a_i, orig_a in enumerate(idx_c):
            for b_i in range(a_i, len(idx_c)):
                orig_b = idx_c[b_i]
                cov_core_rows.append({
                    "campaign": c,
                    "cycle": cyc,
                    "cadenceno_i": int(cadno_w[orig_a]),
                    "cadenceno_j": int(cadno_w[orig_b]),
                    "cov_ppm2": float(Sigma_core_prop[a_i, b_i]),
                })

    df_cad = pd.DataFrame(cad_rows)
    df_cov_full = pd.DataFrame(cov_full_rows)
    df_cov_core = pd.DataFrame(cov_core_rows)
    df_ev = pd.DataFrame(event_summaries)

    # Combined fixed-template depths & odd/even parity for All 8, Drop C5-0, Drop C5-0&1
    subsets = {
        "all_8": eng.TARGET_CYCLES,
        "drop_c5_0": [j for j in eng.TARGET_CYCLES if j != 0],
        "drop_c5_0_1": [j for j in eng.TARGET_CYCLES if j not in (0, 1)],
    }
    subset_stats = {}
    for sname, cyc_list in subsets.items():
        sub = df_ev[df_ev["cycle"].isin(cyc_list)]
        w = 1.0 / (sub["err_m1_full_ppm"].values ** 2)
        d = sub["depth_m1_full_ppm"].values
        d_comb = float(np.sum(w * d) / np.sum(w))
        e_comb = float(1.0 / np.sqrt(np.sum(w)))
        chi2_ev = float(np.sum(w * (d - d_comb) ** 2))
        dof_ev = max(len(d) - 1, 1)

        ev_sub = sub[sub["parity"] == "even"]
        od_sub = sub[sub["parity"] == "odd"]
        w_ev = 1.0 / (ev_sub["err_m1_full_ppm"].values ** 2)
        w_od = 1.0 / (od_sub["err_m1_full_ppm"].values ** 2)
        d_ev = float(np.sum(w_ev * ev_sub["depth_m1_full_ppm"].values) / np.sum(w_ev))
        e_ev = float(1.0 / np.sqrt(np.sum(w_ev)))
        d_od = float(np.sum(w_od * od_sub["depth_m1_full_ppm"].values) / np.sum(w_od))
        e_od = float(1.0 / np.sqrt(np.sum(w_od)))
        parity_sigma = float((d_ev - d_od) / np.hypot(e_ev, e_od))

        subset_stats[sname] = {
            "n_events": len(cyc_list),
            "depth_ppm": d_comb,
            "err_ppm": e_comb,
            "snr": d_comb / e_comb,
            "chi2_inter_event": chi2_ev,
            "chi2_red_inter_event": chi2_ev / dof_ev,
            "even_depth_ppm": d_ev,
            "even_err_ppm": e_ev,
            "odd_depth_ppm": d_od,
            "odd_err_ppm": e_od,
            "even_minus_odd_sigma": parity_sigma,
        }

    # Empirically conservative single scalar flux_err_0 for native TRICERATOPS across all retained points:
    # Choose RMS of campaign TRICERATOPS common errors weighted by retained core cadences (and also report max)
    ret_core = df_cad[(df_cad["retained"] == 1) & (df_cad["wing"] == 0)]
    tric_rms_ppm = float(np.sqrt(np.mean((ret_core["flux_err_common"].values * 1e6) ** 2)))
    tric_max_ppm = float(np.max(ret_core["flux_err_common"].values * 1e6))
    # Also compute exact equivalent white-noise scalar sigma_eq that matches the full-covariance 8-event depth error!
    prof_all = ret_core["template_ref"].values
    # Under constant white scalar sigma_eq with no baseline (core only), var(depth) = sigma_eq^2 / sum(prof^2)
    # Matching full-covariance all_8 error (which already includes baseline & red noise):
    sigma_eq_match_ppm = float(subset_stats["all_8"]["err_ppm"] * np.sqrt(np.sum(prof_all ** 2)))

    summary = {
        "label": label,
        "name": cfg["name"],
        "family": fam,
        "events": event_summaries,
        "subsets": subset_stats,
        "triceratops_scalar_errors_ppm": {
            "rms_campaign_conservative": tric_rms_ppm,
            "max_campaign_conservative": tric_max_ppm,
            "cov_equivalent_white": sigma_eq_match_ppm,
            "recommended_flux_err_0": float(max(tric_rms_ppm, sigma_eq_match_ppm) * 1e-6),
        },
        "audit_rows": audit_rows,
    }
    return df_cad, df_cov_full, df_cov_core, summary


def main():
    t0 = time.time()
    print("=== STEP 1: Verifying Pre-Registered SHA-256 Locks Before Unblinding ===")
    lock = verify_lock_hashes()

    print("\n=== STEP 2: Unblinding C5, C16, C18 TPFs Under Locked Pipeline ===")
    camps = {}
    for c in [5, 16, 18]:
        camps[c] = eng.load_campaign(c, root_dir=ROOT, allow_unblind=True)
        print(f"  C{c}: valid_cad={camps[c].valid_cad.sum()}, sky_off={camps[c].meta['sky_offset_med_eps']:+.2f} e-/s/pix")

    dilution = compute_gaia_neighbor_dilution(camps, k_ap=8)
    print("\n=== STEP 3: Gaia DR4 Neighbor (16.1'' SE) Aperture/PRF Dilution ===")
    for c, info in dilution.items():
        print(f"  C{c}: max dilution: mission_ap={info['max_dilution_mission_ap']:.5f}, "
              f"top8_sap={info['max_dilution_top8_sap']:.5f}, horne8={info['max_dilution_horne8']:.5f}")

    all_summaries = {}
    all_audit = []
    for label, export_tag in [
        ("primary", "primary_horne"),
        ("sap_companion", "companion_sap"),
        ("pos_nopld", "ablation_pos_nopld"),
    ]:
        print(f"\n=== STEP 4 ({label}): Extracting 8 Target Events ({lock[label]['name']}) ===")
        df_cad, df_cov_full, df_cov_core, summ = extract_reduction_for_targets(
            label, lock[label], camps, lock["extraction_rules"]
        )
        df_cad.to_csv(os.path.join(EXPORT_DIR, f"triceratops_{export_tag}.csv"), index=False)
        df_cov_full.to_csv(os.path.join(EXPORT_DIR, f"triceratops_{export_tag}_cov_full.csv"), index=False)
        df_cov_core.to_csv(os.path.join(EXPORT_DIR, f"triceratops_{export_tag}_cov_core.csv"), index=False)

        # Also export compact native-TRICERATOPS 3-column CSV (retained core+wings sorted by time_d)
        ret = df_cad[df_cad["retained"] == 1].sort_values("time_d")
        tric_err_0 = summ["triceratops_scalar_errors_ppm"]["recommended_flux_err_0"]
        df_native = pd.DataFrame({
            "time_d": ret["time_d"].values,
            "flux": ret["flux"].values,
            "flux_err": ret["flux_err"].values,
            "flux_err_common": np.full(len(ret), tric_err_0),
            "campaign": ret["campaign"].values,
            "cycle": ret["cycle"].values,
            "wing": ret["wing"].values,
            "near_reset": ret["near_reset"].values,
            "near_impulse": ret["near_impulse"].values,
        })
        df_native.to_csv(os.path.join(EXPORT_DIR, f"triceratops_{export_tag}_folded.csv"), index=False)

        all_audit.extend(summ.pop("audit_rows"))
        all_summaries[label] = summ

        for ev in summ["events"]:
            print(f"  C{ev['campaign']:2d} cyc={ev['cycle']:2d} ({ev['parity']:4s}) | "
                  f"n_core={ev['n_core']} n_in={ev['n_in_gt20pct']} sup={ev['support']:.2f} | "
                  f"depth={ev['depth_m1_full_ppm']:+7.1f} +/- {ev['err_m1_full_ppm']:5.1f} ppm (z={ev['z_m1']:+5.2f}) | "
                  f"M1-M2={ev['m1_minus_m2_ppm']:+6.3f} ppm | flags=R{ev['near_reset']}I{ev['near_impulse']}")
        for sname, st in summ["subsets"].items():
            print(f"  >> {sname:12s}: depth = {st['depth_ppm']:.1f} +/- {st['err_ppm']:.1f} ppm (SNR={st['snr']:.2f}), "
                  f"chi2_red={st['chi2_red_inter_event']:.2f}, even-odd={st['even_minus_odd_sigma']:+.2f} sigma "
                  f"(even {st['even_depth_ppm']:.0f}+/-{st['even_err_ppm']:.0f}, odd {st['odd_depth_ppm']:.0f}+/-{st['odd_err_ppm']:.0f})")
        te = summ["triceratops_scalar_errors_ppm"]
        print(f"  >> TRICERATOPS scalar flux_err_0: recommended={te['recommended_flux_err_0']*1e6:.1f} ppm "
              f"(RMS_cal={te['rms_campaign_conservative']:.1f}, cov_eq={te['cov_equivalent_white']:.1f}, max={te['max_campaign_conservative']:.1f})")

    pd.DataFrame(all_audit).to_csv(os.path.join(EXPORT_DIR, "target_cadence_audit.csv"), index=False)

    meta_out = {
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "ephemeris_ref": {
            "T0_bkjd": eng.T0_REF,
            "period_d": eng.P_REF,
            "dur_ref_d": eng.DUR_REF,
            "tau_ref": eng.TAU_REF,
            "exptime_k2_d": eng.TIMEDEL_K2,
            "bjd_offset": eng.BJD_OFFSET,
        },
        "triceratops_usage": {
            "time_column": "time_d (days from mid-transit)",
            "flux_column": "flux (locally wing-normalized, out-of-transit = 1.0)",
            "exptime_days": eng.TIMEDEL_K2,
            "nsamples_recommended": 20,
            "dilution_note": "Nearest Gaia DR4 neighbor (16.1 arcsec SE, dG=3.16 mag) contributes < 0.0005 in HORNE-8 weights (target fluxratio > 0.9995); pass dilution_corrected=True or provide exact target fluxratio.",
        },
        "gaia_neighbor_dilution": dilution,
        "reductions": all_summaries,
    }
    with open(os.path.join(EXPORT_DIR, "triceratops_metadata.json"), "w") as f:
        json.dump(meta_out, f, indent=2)

    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024)
    print(f"\nTarget extraction complete in {time.time() - t0:.1f} s, Peak RSS: {rss_mb:.1f} MB")


if __name__ == "__main__":
    main()
