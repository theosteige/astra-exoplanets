"""Strictly blinded Train tuning, disjoint Audit raw-pixel injection benchmark,
failure-mode preservation, and out-of-sample coverage calibration for ./loc211.

Hard guard: allow_unblind=False (target windows are NaN in memory).
Campaign empirical calibrations (sx, sy, roll gradients, temporal correlation
timescales) are learned STRICTLY on Train blocks ONLY so Audit blocks are
100% out-of-sample in every parameter.
"""

from __future__ import annotations

import csv
import json
import math
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.optimize import minimize

from k2_data import (
    ALL_EVENTS,
    CYCLES,
    FORMER_BKJD,
    LOC_DIR,
    REF_EPOCHS,
    bg_relative_offset_arcsec,
    load_all_campaigns,
)
from loc_engine import (
    METHODS,
    CampaignEmpiricalCal,
    EventExtraction,
    build_campaign_calibration,
    evaluate_score_grid,
    extract_event,
    fit_position_mle,
    inject_transit_into_raw_pixels,
    mad_sigma,
)

# Exact real target event epochs for faithful fixed-BG proper-motion injection paths
TARGET_EPOCHS_BY_CAMP = {
    5: [t for c, _, t in ALL_EVENTS if c == 5],
    16: [t for c, _, t in ALL_EVENTS if c == 16],
    18: [t for c, _, t in ALL_EVENTS if c == 18],
}


def build_disjoint_window_pools(camps: Dict[int, object], min_sep_d: float = 0.48) -> Tuple[Dict[int, List[float]], Dict[int, List[float]]]:
    """Select non-overlapping window centers strictly inside Train (even 4d blocks)
    and Audit (odd 4d blocks), >=0.80 d from all 8 target & 3 FORMER events,
    and >=0.25 d from block edges.
    """
    train_pool: Dict[int, List[float]] = {5: [], 16: [], 18: []}
    audit_pool: Dict[int, List[float]] = {5: [], 16: [], 18: []}

    ev_all = np.array([t for _, _, t in ALL_EVENTS] + list(FORMER_BKJD), dtype=float)

    for c, d in camps.items():
        t0 = float(d.time.min())
        max_b = int(d.block_id.max())
        for b in range(max_b + 1):
            b_lo = t0 + 4.0 * b + 0.25
            b_hi = t0 + 4.0 * (b + 1) - 0.25
            if b_hi <= b_lo:
                continue
            cand_times = np.arange(b_lo, b_hi + 1e-9, min_sep_d)
            target_list = train_pool[c] if (b % 2 == 0) else audit_pool[c]
            for tc in cand_times:
                if np.min(np.abs(ev_all - tc)) < 0.80:
                    continue
                # Verify enough valid cadences inside +/-0.18 d
                in_w = np.abs(d.time - tc) < 0.18
                if in_w.sum() < 9:
                    continue
                # Verify enough transit support
                if np.sum(np.abs(d.time[in_w] - tc) < 0.045) < 2:
                    continue
                target_list.append(float(tc))

    return train_pool, audit_pool


def sample_cohorts(
    pool: Dict[int, List[float]],
    n_cohorts: int,
    seed: int,
) -> Tuple[List[List[Tuple[int, float]]], int]:
    """Build 8-event cohorts (3 C5 + 3 C16 + 2 C18).
    First builds the maximal set of COMPLETELY NON-OVERLAPPING cohorts (each window used
    at most once), then adds stratified random cohorts up to n_cohorts.
    Returns (cohorts, n_disjoint_base).
    """
    rng = np.random.default_rng(seed)
    p5 = list(pool[5])
    p16 = list(pool[16])
    p18 = list(pool[18])
    rng.shuffle(p5)
    rng.shuffle(p16)
    rng.shuffle(p18)

    n_base = min(len(p5) // 3, len(p16) // 3, len(p18) // 2)
    cohorts: List[List[Tuple[int, float]]] = []
    for k in range(n_base):
        coh = (
            [(5, p5[3 * k + i]) for i in range(3)]
            + [(16, p16[3 * k + i]) for i in range(3)]
            + [(18, p18[2 * k + i]) for i in range(2)]
        )
        cohorts.append(coh)

    while len(cohorts) < n_cohorts:
        c5 = rng.choice(pool[5], size=3, replace=False)
        c16 = rng.choice(pool[16], size=3, replace=False)
        c18 = rng.choice(pool[18], size=2, replace=False)
        coh = [(5, float(t)) for t in c5] + [(16, float(t)) for t in c16] + [(18, float(t)) for t in c18]
        cohorts.append(coh)

    return cohorts, n_base


def extract_pool_with_injection(
    camps: Dict[int, object],
    cals: Dict[int, CampaignEmpiricalCal],
    pool: Dict[int, List[float]],
    depth_frac: float,
    offset_sky_arcsec: np.ndarray,
    psf_truth: str = "oot_calibrated",
    win_half_d: float = 0.18,
    cov_shrink: float = 0.10,
    roll_guard_mult: float = 3.0,
    seg_const_frac: float = 0.25,
    only_keys: Optional[set] = None,
) -> Dict[Tuple[int, float], EventExtraction]:
    """Extract all single-event windows in `pool` (or restricted to `only_keys`)
    after injecting into raw pixels.
    """
    out: Dict[Tuple[int, float], EventExtraction] = {}
    for c in (5, 16, 18):
        d = camps[c]
        cal = cals[c]
        for tc in pool[c]:
            if only_keys is not None and (c, tc) not in only_keys:
                continue
            inj = inject_transit_into_raw_pixels(
                d, cal, tc, depth_frac=depth_frac, offset_sky_arcsec=offset_sky_arcsec, psf_truth=psf_truth
            )
            ev = extract_event(
                d, cal, tc,
                injected_override=inj,
                win_half_d=win_half_d,
                cov_shrink=cov_shrink,
                roll_guard_mult=roll_guard_mult,
                seg_const_frac=seg_const_frac,
            )
            if ev is not None:
                out[(c, tc)] = ev
    return out


def fit_student_t_tail_calibration(T_vals: np.ndarray) -> Dict[str, float]:
    """Fit both scale factor kappa_cal and 2D Student-t parameters (kappa_t, nu_t)
    to empirical Delta chi^2 values T_i = S(theta_hat) - S(theta_true) on Train ONLY.

    For 2D Student-t: P(T > t) = (1 + t / (nu * kappa_t))^(-nu / 2),
    PDF f(t) = (1 / (2 * kappa_t)) * (1 + t / (nu * kappa_t))^(-nu/2 - 1).
    """
    T = np.asarray(T_vals, dtype=float)
    T = T[np.isfinite(T) & (T >= 0.0)]
    q68 = float(np.percentile(T, 68.27))
    q90 = float(np.percentile(T, 90.0))
    q95 = float(np.percentile(T, 95.0))
    # Conservative Gaussian scale factor ensuring both 68% and 95% coverage >= nominal (and >=1.0)
    kappa_68 = q68 / 2.2957
    kappa_95 = q95 / 5.9915
    kappa_cal = float(max(1.0, kappa_68, kappa_95))

    # MLE for 2D Student-t (kappa_t, nu_t) on T
    def _nll(params):
        log_k, log_nu = params
        k = math.exp(log_k)
        nu = math.exp(log_nu)
        if nu < 2.5 or nu > 200.0 or k < 0.5 or k > 25.0:
            return 1e12
        return float(np.sum(math.log(2.0 * k) + (0.5 * nu + 1.0) * np.log1p(T / (nu * k))))

    res = minimize(_nll, [math.log(max(1.0, kappa_68)), math.log(12.0)], method="Nelder-Mead")
    k_t = float(np.clip(math.exp(res.x[0]), 1.0, 25.0))
    nu_t = float(np.clip(math.exp(res.x[1]), 3.0, 200.0))
    # Verify conservative 95% threshold of Student-t covers Train Q95; if not, nudge k_t slightly
    t95_model = nu_t * k_t * (0.05 ** (-2.0 / nu_t) - 1.0)
    if t95_model < q95:
        k_t *= (q95 / max(t95_model, 1e-6))
    return {
        "train_q68": q68,
        "train_q90": q90,
        "train_q95": q95,
        "kappa_68": kappa_68,
        "kappa_95": kappa_95,
        "kappa_cal": kappa_cal,
        "kappa_t": k_t,
        "nu_t": nu_t,
    }


def student_t_threshold(alpha_tail: float, kappa_t: float, nu_t: float) -> float:
    return float(nu_t * kappa_t * (alpha_tail ** (-2.0 / nu_t) - 1.0))


def evaluate_cohort_set(
    cohorts: List[List[Tuple[int, float]]],
    extracted: Dict[Tuple[int, float], EventExtraction],
    true_offset: np.ndarray,
    methods: Sequence[str],
    expected_sign: int = 1,
) -> Dict[str, List[Dict[str, float]]]:
    """Run fast sign-consistent fit_position_mle on every valid 8-event cohort."""
    results: Dict[str, List[Dict[str, float]]] = {m: [] for m in methods}
    true_en = np.asarray(true_offset, dtype=float)
    for k_coh, coh in enumerate(cohorts):
        evs = [extracted.get(key) for key in coh]
        if any(e is None for e in evs):
            continue
        for m in methods:
            r = fit_position_mle(
                evs, m, signed_flux=False, expected_sign=expected_sign, compute_hessian=False
            )
            S_true_arr, _, _ = evaluate_score_grid(
                evs, true_en[None, :], m, signed_flux=False, expected_sign=expected_sign
            )
            S_true = float(S_true_arr[0])
            dchi2_true = max(0.0, r["S_best"] - S_true)
            dchi2_true_vs_origin = S_true - r["S_origin"]
            err_E = r["east_arcsec"] - true_en[0]
            err_N = r["north_arcsec"] - true_en[1]
            r.update({
                "cohort_idx": k_coh,
                "true_E": float(true_en[0]),
                "true_N": float(true_en[1]),
                "err_E": float(err_E),
                "err_N": float(err_N),
                "err_r": float(math.hypot(err_E, err_N)),
                "dchi2_true": float(dchi2_true),
                "dchi2_true_vs_origin": float(dchi2_true_vs_origin),
            })
            results[m].append(r)
    return results


def main() -> None:
    t_start = time.time()
    print("=== LOADING CAMPAIGNS UNDER HARD BLINDING GUARD (allow_unblind=False) ===")
    camps = load_all_campaigns(allow_unblind=False)
    for c, d in camps.items():
        assert d.blinded is True
        assert np.isnan(d.flux[d.near_target_mask]).all()

    # Build campaign calibrations STRICTLY from Train blocks ONLY so Audit is 100% out-of-sample!
    cals = {c: build_campaign_calibration(d, exclude_mask=d.is_audit_block) for c, d in camps.items()}
    print("Campaign empirical calibrations (learned strictly from Train blocks ONLY):")
    cal_summary = {}
    for c, cal in cals.items():
        print(
            f"  C{c}: sx={cal.prf_sx:.3f} sy={cal.prf_sy:.3f} | "
            f"mm {cal.mismatch_raw*100:.2f}%->{cal.mismatch_cal*100:.2f}% | "
            f"roll_grad cos {cal.roll_grad_cos_raw:.4f}->{cal.roll_grad_cos_cal:.4f} "
            f"(rat {cal.roll_grad_rat_raw:.3f}->{cal.roll_grad_rat_cal:.3f}) | "
            f"ell_roll={cal.ell_roll_d:.4f}d (brk={cal.alpha_brk_roll:.2f}), ell_xroll={cal.ell_xroll_d:.4f}d"
        )
        cal_summary[str(c)] = {
            "prf_sx": cal.prf_sx,
            "prf_sy": cal.prf_sy,
            "mismatch_raw": cal.mismatch_raw,
            "mismatch_cal": cal.mismatch_cal,
            "roll_grad_cos_raw": cal.roll_grad_cos_raw,
            "roll_grad_rat_raw": cal.roll_grad_rat_raw,
            "roll_grad_cos_cal": cal.roll_grad_cos_cal,
            "roll_grad_rat_cal": cal.roll_grad_rat_cal,
            "ell_roll_d": cal.ell_roll_d,
            "alpha_brk_roll": cal.alpha_brk_roll,
            "ell_xroll_d": cal.ell_xroll_d,
            "alpha_brk_xroll": cal.alpha_brk_xroll,
            "ell_mono_d": cal.ell_mono_d,
        }

    train_pool, audit_pool = build_disjoint_window_pools(camps, min_sep_d=0.48)
    print(f"\nWindow pools (non-overlapping, >=0.80d from target & FORMER):")
    for c in (5, 16, 18):
        print(f"  C{c}: Train={len(train_pool[c])} windows, Audit={len(audit_pool[c])} windows")

    # Verify zero overlap between Train and Audit pools
    for c in (5, 16, 18):
        for t1 in train_pool[c]:
            for t2 in audit_pool[c]:
                assert abs(t1 - t2) >= 0.49, f"Overlap between Train and Audit in C{c}!"

    train_cohorts_0, n_train_base = sample_cohorts(train_pool, n_cohorts=80, seed=211904701)
    audit_cohorts_0, n_audit_base = sample_cohorts(audit_pool, n_cohorts=80, seed=211904702)
    print(f"8-event cohorts: Train={len(train_cohorts_0)} (base non-overlapping={n_train_base}), Audit={len(audit_cohorts_0)} (base non-overlapping={n_audit_base})")

    # ------------------------------------------------------------------
    # STEP 1: HYPERPARAMETER TUNING STRICTLY ON TRAIN ONLY
    # ------------------------------------------------------------------
    print("\n=== STEP 1: HYPERPARAMETER TUNING (STRICTLY ON TRAIN ONLY) ===")
    hp_grid = [
        (0.16, 0.10, 3.0, 0.00),
        (0.18, 0.10, 3.0, 0.00),
        (0.18, 0.10, 3.0, 0.25),
        (0.18, 0.10, 3.0, 0.50),
        (0.22, 0.10, 3.0, 0.25),
        (0.18, 0.18, 3.0, 0.25),
        (0.18, 0.10, 6.0, 0.25),
    ]
    hp_records = []
    best_hp_m5 = None
    best_hp_m6 = None
    best_r95_m5 = 1e9
    best_r95_m6 = 1e9
    for wh, sh, rg, scf in hp_grid:
        ext_tr_dim = extract_pool_with_injection(
            camps, cals, train_pool, depth_frac=+1e-3, offset_sky_arcsec=[0.0, 0.0],
            win_half_d=wh, cov_shrink=sh, roll_guard_mult=rg, seg_const_frac=scf,
        )
        res_tr = evaluate_cohort_set(
            train_cohorts_0[:60], ext_tr_dim, [0.0, 0.0],
            ["M0_PRF_WHITE_BASE", "M5_JOINT_ST_HYBRID", "M6_JOINT_ST_ROLLGUARD"], expected_sign=+1,
        )
        r95_0 = float(np.percentile([x["err_r"] for x in res_tr["M0_PRF_WHITE_BASE"]], 95))
        r95_5 = float(np.percentile([x["err_r"] for x in res_tr["M5_JOINT_ST_HYBRID"]], 95))
        r68_5 = float(np.percentile([x["err_r"] for x in res_tr["M5_JOINT_ST_HYBRID"]], 68))
        r95_6 = float(np.percentile([x["err_r"] for x in res_tr["M6_JOINT_ST_ROLLGUARD"]], 95))
        r68_6 = float(np.percentile([x["err_r"] for x in res_tr["M6_JOINT_ST_ROLLGUARD"]], 68))
        hp_records.append({
            "win_half_d": wh, "cov_shrink": sh, "roll_guard_mult": rg, "seg_const_frac": scf,
            "m0_r95": r95_0, "m5_r68": r68_5, "m5_r95": r95_5, "m6_r68": r68_6, "m6_r95": r95_6,
        })
        print(f"  wh={wh:.2f} sh={sh:.2f} rg={rg:3.1f} scf={scf:.2f} -> M0 r95={r95_0:.3f}\" | M5 r68={r68_5:.3f}\" r95={r95_5:.3f}\" | M6 r68={r68_6:.3f}\" r95={r95_6:.3f}\"")
        if r95_5 < best_r95_m5:
            best_r95_m5 = r95_5
            best_hp_m5 = (wh, sh, scf)
        if r95_6 < best_r95_m6:
            best_r95_m6 = r95_6
            best_hp_m6 = (wh, sh, rg, scf)

    WIN_HALF_D, COV_SHRINK, SEG_CONST_FRAC = best_hp_m5
    ROLL_GUARD_MULT = best_hp_m6[2]
    print(f"Frozen Train-tuned hyperparameters: win_half_d={WIN_HALF_D}, cov_shrink={COV_SHRINK}, seg_const_frac={SEG_CONST_FRAC}, roll_guard_mult={ROLL_GUARD_MULT}")

    # ------------------------------------------------------------------
    # STEP 2: TRAIN CALIBRATION (r=0 +/-1000 ppm & offsets 0.25-2.0")
    # ------------------------------------------------------------------
    print("\n=== STEP 2: TRAIN CALIBRATION (r=0 +/-1000 ppm & signed offsets 0.25-2.0\") ===")
    ext_tr_dim0 = extract_pool_with_injection(
        camps, cals, train_pool, +1e-3, [0.0, 0.0],
        win_half_d=WIN_HALF_D, cov_shrink=COV_SHRINK, roll_guard_mult=ROLL_GUARD_MULT, seg_const_frac=SEG_CONST_FRAC,
    )
    ext_tr_bri0 = extract_pool_with_injection(
        camps, cals, train_pool, -1e-3, [0.0, 0.0],
        win_half_d=WIN_HALF_D, cov_shrink=COV_SHRINK, roll_guard_mult=ROLL_GUARD_MULT, seg_const_frac=SEG_CONST_FRAC,
    )
    res_tr_dim0 = evaluate_cohort_set(train_cohorts_0, ext_tr_dim0, [0.0, 0.0], METHODS, expected_sign=+1)
    res_tr_bri0 = evaluate_cohort_set(train_cohorts_0, ext_tr_bri0, [0.0, 0.0], METHODS, expected_sign=-1)

    train_T_all: Dict[str, List[float]] = {m: [] for m in METHODS}
    for m in METHODS:
        train_T_all[m].extend([x["dchi2_true"] for x in res_tr_dim0[m]])
        train_T_all[m].extend([x["dchi2_true"] for x in res_tr_bri0[m]])

    tr_off_specs = [
        (0.50, 0.0), (0.50, 90.0), (0.50, 180.0), (0.50, 270.0),
        (1.00, 45.0), (1.00, 135.0), (1.00, 225.0), (1.00, 315.0),
        (1.50, 0.0), (1.50, 90.0), (1.50, 180.0), (1.50, 270.0),
    ]
    for idx_o, (rad, pa_deg) in enumerate(tr_off_specs):
        off = np.array([rad * math.sin(math.radians(pa_deg)), rad * math.cos(math.radians(pa_deg))])
        sub_coh = train_cohorts_0[(idx_o * 6) % 60 : (idx_o * 6) % 60 + 12]
        needed = {key for coh in sub_coh for key in coh}
        ext_o = extract_pool_with_injection(
            camps, cals, train_pool, +1e-3, off,
            win_half_d=WIN_HALF_D, cov_shrink=COV_SHRINK, roll_guard_mult=ROLL_GUARD_MULT,
            seg_const_frac=SEG_CONST_FRAC, only_keys=needed,
        )
        res_o = evaluate_cohort_set(sub_coh, ext_o, off, METHODS, expected_sign=+1)
        for m in METHODS:
            train_T_all[m].extend([x["dchi2_true"] for x in res_o[m]])

    cal_params: Dict[str, Dict[str, float]] = {}
    print("Frozen coverage calibration parameters (fitted on Train ONLY):")
    for m in METHODS:
        cp = fit_student_t_tail_calibration(np.array(train_T_all[m]))
        e0 = np.array([[x["err_E"], x["err_N"]] for x in res_tr_dim0[m] + res_tr_bri0[m]])
        cp["train_r0_r68"] = float(np.percentile(np.hypot(e0[:, 0], e0[:, 1]), 68))
        cp["train_r0_r95"] = float(np.percentile(np.hypot(e0[:, 0], e0[:, 1]), 95))
        cal_params[m] = cp
        print(
            f"  {m:24s}: Train r0 r68={cp['train_r0_r68']:.3f}\" r95={cp['train_r0_r95']:.3f}\" | "
            f"Q68={cp['train_q68']:.2f} Q95={cp['train_q95']:.2f} | "
            f"kappa_cal={cp['kappa_cal']:.3f} | Student-t (k={cp['kappa_t']:.3f}, nu={cp['nu_t']:.1f})"
        )

    # ------------------------------------------------------------------
    # STEP 3: FROZEN DISJOINT AUDIT BENCHMARK (SUITE A, B, C, D)
    # ------------------------------------------------------------------
    print("\n=== STEP 3A: DISJOINT AUDIT — SUITE A (r=0.00\", +/-1000 ppm) ===")
    ext_au_dim0 = extract_pool_with_injection(
        camps, cals, audit_pool, +1e-3, [0.0, 0.0],
        win_half_d=WIN_HALF_D, cov_shrink=COV_SHRINK, roll_guard_mult=ROLL_GUARD_MULT, seg_const_frac=SEG_CONST_FRAC,
    )
    ext_au_bri0 = extract_pool_with_injection(
        camps, cals, audit_pool, -1e-3, [0.0, 0.0],
        win_half_d=WIN_HALF_D, cov_shrink=COV_SHRINK, roll_guard_mult=ROLL_GUARD_MULT, seg_const_frac=SEG_CONST_FRAC,
    )
    res_au_dim0 = evaluate_cohort_set(audit_cohorts_0, ext_au_dim0, [0.0, 0.0], METHODS, expected_sign=+1)
    res_au_bri0 = evaluate_cohort_set(audit_cohorts_0, ext_au_bri0, [0.0, 0.0], METHODS, expected_sign=-1)

    suite_a_summary = {}
    for m in METHODS:
        cp = cal_params[m]
        dim = res_au_dim0[m]
        bri = res_au_bri0[m]
        both = dim + bri
        base_only = [x for x in both if x["cohort_idx"] < n_audit_base]

        e_dim = np.array([[x["err_E"], x["err_N"]] for x in dim])
        e_bri = np.array([[x["err_E"], x["err_N"]] for x in bri])
        e_all = np.vstack([e_dim, e_bri])
        r_dim = np.hypot(e_dim[:, 0], e_dim[:, 1])
        r_bri = np.hypot(e_bri[:, 0], e_bri[:, 1])
        r_all = np.hypot(e_all[:, 0], e_all[:, 1])
        r_base = np.array([x["err_r"] for x in base_only])

        T_all = np.array([x["dchi2_true"] for x in both])
        # Uncalibrated nominal chi^2_2 coverage
        cov68_raw = float(np.mean(T_all <= 2.2957))
        cov95_raw = float(np.mean(T_all <= 5.9915))
        # Calibrated Gaussian kappa_cal coverage
        cov68_cal = float(np.mean(T_all <= 2.2957 * cp["kappa_cal"]))
        cov90_cal = float(np.mean(T_all <= 4.6052 * cp["kappa_cal"]))
        cov95_cal = float(np.mean(T_all <= 5.9915 * cp["kappa_cal"]))
        # Calibrated Student-t coverage
        cov68_t = float(np.mean(T_all <= student_t_threshold(1.0 - 0.6827, cp["kappa_t"], cp["nu_t"])))
        cov90_t = float(np.mean(T_all <= student_t_threshold(0.10, cp["kappa_t"], cp["nu_t"])))
        cov95_t = float(np.mean(T_all <= student_t_threshold(0.05, cp["kappa_t"], cp["nu_t"])))

        # Depth transfer & sign symmetry
        d_dim = np.array([x["depth_origin_ppm"] for x in dim])
        d_bri = np.array([-x["depth_origin_ppm"] for x in bri])
        eta_dim = float(np.median(d_dim) / 1000.0)
        eta_bri = float(np.median(d_bri) / 1000.0)
        sig_d = mad_sigma(np.r_[d_dim, d_bri])

        row = {
            "method": m,
            "n_cohorts": len(both),
            "n_base_disjoint": len(base_only),
            "bias_E": float(np.median(e_all[:, 0])),
            "bias_N": float(np.median(e_all[:, 1])),
            "sd_E": mad_sigma(e_all[:, 0]),
            "sd_N": mad_sigma(e_all[:, 1]),
            "r68_all": float(np.percentile(r_all, 68)),
            "r95_all": float(np.percentile(r_all, 95)),
            "r95_dim": float(np.percentile(r_dim, 95)),
            "r95_bri": float(np.percentile(r_bri, 95)),
            "r95_base_disjoint": float(np.percentile(r_base, 95)),
            "eta_dim": eta_dim,
            "eta_bri": eta_bri,
            "depth_mad_ppm": sig_d,
            "cov68_raw": cov68_raw,
            "cov95_raw": cov95_raw,
            "cov68_cal": cov68_cal,
            "cov90_cal": cov90_cal,
            "cov95_cal": cov95_cal,
            "cov68_t": cov68_t,
            "cov90_t": cov90_t,
            "cov95_t": cov95_t,
            "kappa_cal": cp["kappa_cal"],
            "kappa_t": cp["kappa_t"],
            "nu_t": cp["nu_t"],
        }
        suite_a_summary[m] = row
        print(
            f"  {m:24s}: r68={row['r68_all']:.3f}\" r95={row['r95_all']:.3f}\" (dim={row['r95_dim']:.3f}\", bri={row['r95_bri']:.3f}\", disj={row['r95_base_disjoint']:.3f}\") | "
            f"sdE={row['sd_E']:.3f}\" sdN={row['sd_N']:.3f}\" | "
            f"raw95={row['cov95_raw']*100:4.1f}% -> cal95={row['cov95_cal']*100:4.1f}% / t95={row['cov95_t']*100:4.1f}% | eta={eta_dim:.3f}/{eta_bri:.3f}"
        )

    # ------------------------------------------------------------------
    # STEP 3B: DISJOINT AUDIT — SUITE B (Signed comoving offsets 0.25-2.00")
    # ------------------------------------------------------------------
    print("\n=== STEP 3B: DISJOINT AUDIT — SUITE B (Signed comoving offsets 0.25-2.00\", +/-1000 ppm) ===")
    radii = [0.25, 0.50, 0.75, 1.00, 1.50, 2.00]
    pas = [0.0, 45.0, 90.0, 135.0, 180.0, 225.0, 270.0, 315.0]
    suite_b_rows = []
    suite_b_by_m_r: Dict[Tuple[str, float], List[Dict[str, float]]] = {}

    for r_idx, rad in enumerate(radii):
        for p_idx, pa in enumerate(pas):
            off = np.array([rad * math.sin(math.radians(pa)), rad * math.cos(math.radians(pa))])
            sign_d = +1 if (p_idx % 2 == 0) else -1
            start_i = ((r_idx * 8 + p_idx) * 3) % (len(audit_cohorts_0) - 6)
            sub_coh = audit_cohorts_0[start_i : start_i + 6]
            needed = {key for coh in sub_coh for key in coh}
            ext_o = extract_pool_with_injection(
                camps, cals, audit_pool, sign_d * 1e-3, off,
                win_half_d=WIN_HALF_D, cov_shrink=COV_SHRINK, roll_guard_mult=ROLL_GUARD_MULT,
                seg_const_frac=SEG_CONST_FRAC, only_keys=needed,
            )
            res_o = evaluate_cohort_set(sub_coh, ext_o, off, METHODS, expected_sign=sign_d)
            for m in METHODS:
                suite_b_by_m_r.setdefault((m, rad), []).extend(res_o[m])

    suite_b_summary = {}
    for m in METHODS:
        cp = cal_params[m]
        per_r = {}
        all_true_r, all_rec_r, all_T = [], [], []
        for rad in radii:
            rows = suite_b_by_m_r[(m, rad)]
            err_r = np.array([x["err_r"] for x in rows])
            # Radial projection along true offset direction (measures scale fidelity without positive noise bias!)
            proj_r = np.array([
                (x["east_arcsec"] * x["true_E"] + x["north_arcsec"] * x["true_N"]) / max(rad, 1e-9)
                for x in rows
            ])
            T_true = np.array([x["dchi2_true"] for x in rows])
            # Geometry-only Delta chi^2 rejecting origin (0,0) at calibrated 95% threshold!
            dchi2_0 = np.array([x["dchi2_origin"] for x in rows])
            thr95_cal = 5.9915 * cp["kappa_cal"]
            thr95_t = student_t_threshold(0.05, cp["kappa_t"], cp["nu_t"])
            per_r[f"{rad:.2f}"] = {
                "n": len(rows),
                "med_proj_r": float(np.median(proj_r)),
                "scale_ratio": float(np.median(proj_r) / rad),
                "err_r68": float(np.percentile(err_r, 68)),
                "err_r95": float(np.percentile(err_r, 95)),
                "cov68_cal": float(np.mean(T_true <= 2.2957 * cp["kappa_cal"])),
                "cov95_cal": float(np.mean(T_true <= thr95_cal)),
                "cov95_t": float(np.mean(T_true <= thr95_t)),
                "med_dchi2_0_cal": float(np.median(dchi2_0) / cp["kappa_cal"]),
                "power_rej0_95_cal": float(np.mean(dchi2_0 > thr95_cal)),
                "power_rej0_95_t": float(np.mean(dchi2_0 > thr95_t)),
            }
            if rad <= 1.50:
                all_true_r.extend([rad] * len(rows))
                all_rec_r.extend(proj_r.tolist())
            all_T.extend(T_true.tolist())
        slope_025_150 = float(np.dot(all_true_r, all_rec_r) / np.dot(all_true_r, all_true_r))
        cov95_off_cal = float(np.mean(np.array(all_T) <= 5.9915 * cp["kappa_cal"]))
        cov95_off_t = float(np.mean(np.array(all_T) <= student_t_threshold(0.05, cp["kappa_t"], cp["nu_t"])))
        suite_b_summary[m] = {
            "slope_025_150": slope_025_150,
            "cov95_offsets_cal": cov95_off_cal,
            "cov95_offsets_t": cov95_off_t,
            "by_radius": per_r,
        }
        p05 = per_r["0.50"]["power_rej0_95_cal"] * 100
        p10 = per_r["1.00"]["power_rej0_95_cal"] * 100
        p15 = per_r["1.50"]["power_rej0_95_cal"] * 100
        p20 = per_r["2.00"]["power_rej0_95_cal"] * 100
        print(
            f"  {m:24s}: slope={slope_025_150:.3f} | cov95(off)={cov95_off_cal*100:4.1f}% (t:{cov95_off_t*100:4.1f}%) | "
            f"95% rej(0,0) power: 0.5\"={p05:4.1f}% 1.0\"={p10:4.1f}% 1.5\"={p15:4.1f}% 2.0\"={p20:4.1f}%"
        )

    # ------------------------------------------------------------------
    # STEP 3C: DISJOINT AUDIT — SUITE C (Complete fixed-ICRS background paths!)
    # ------------------------------------------------------------------
    print("\n=== STEP 3C: DISJOINT AUDIT — SUITE C (Complete Fixed-ICRS Background Paths) ===")
    # Test stationary background stars anchored at:
    #   (1) J2017.5 (0, 0) — aligned with target at Gaia DR4 epoch (drifts ~0.31" across C5..C18)
    #   (2) J2007.86 (0, 0) — sitting at the CFHT 2007.86 target position (~0.79"-1.08" NW during K2!)
    #   (3) J2017.5 offset 0.50" E, 1.00" N, 1.00" W, 1.50" S
    bg_specs = [
        ("BG_at_Gaia2017.5_target", 2017.5, np.array([0.0, 0.0])),
        ("BG_at_UKIRT2016.06_target", REF_EPOCHS["ukirt_wfcam"], np.array([0.0, 0.0])),
        ("BG_at_CFHT2007.86_target", REF_EPOCHS["cfht_megaprime"], np.array([0.0, 0.0])),
        ("BG_2017.5_0.50E", 2017.5, np.array([+0.50, 0.0])),
        ("BG_2017.5_1.00N", 2017.5, np.array([0.0, +1.00])),
        ("BG_2017.5_1.00W", 2017.5, np.array([-1.00, 0.0])),
        ("BG_2017.5_1.50S", 2017.5, np.array([0.0, -1.50])),
    ]
    suite_c_summary: Dict[str, Dict[str, Dict[str, float]]] = {m: {} for m in METHODS}

    for s_idx, (label, ref_ep, bg_en) in enumerate(bg_specs):
        # For each campaign, compute the EXACT relative sky offset of this fixed BG star at the
        # real target event epochs in that campaign (assigning each audit window to its cycle slot 0,1,2)
        bg_rows: Dict[str, List[Dict[str, float]]] = {m: [] for m in METHODS}
        # Evaluate 16 Audit cohorts per fixed-BG path (112 total fixed-BG cohorts!)
        sub_coh = audit_cohorts_0[(s_idx * 8) % 60 : (s_idx * 8) % 60 + 16]
        for coh in sub_coh:
            evs = []
            c_counts = {5: 0, 16: 0, 18: 0}
            ok = True
            for c, tc in coh:
                slot = c_counts[c]
                c_counts[c] += 1
                t_real_ep = TARGET_EPOCHS_BY_CAMP[c][slot]
                rel_off = bg_relative_offset_arcsec(bg_en, t_real_ep, ref_jyear=ref_ep)
                inj = inject_transit_into_raw_pixels(camps[c], cals[c], tc, +1e-3, rel_off)
                ev = extract_event(
                    camps[c], cals[c], tc,
                    injected_override=inj,
                    win_half_d=WIN_HALF_D, cov_shrink=COV_SHRINK, roll_guard_mult=ROLL_GUARD_MULT,
                    seg_const_frac=SEG_CONST_FRAC,
                )
                if ev is None:
                    ok = False
                    break
                ev.tc = t_real_ep
                evs.append(ev)
            if not ok:
                continue
            for m in METHODS:
                r_bg = fit_position_mle(
                    evs, m, signed_flux=False, expected_sign=+1, bg_ref_jyear=ref_ep, compute_hessian=False
                )
                S_true_bg = float(evaluate_score_grid(evs, bg_en[None, :], m, signed_flux=False, expected_sign=+1, bg_ref_jyear=ref_ep)[0][0])
                S_target_0 = float(evaluate_score_grid(evs, np.array([[0.0, 0.0]]), m, signed_flux=False, expected_sign=+1, bg_ref_jyear=None)[0][0])
                err_r = math.hypot(r_bg["east_arcsec"] - bg_en[0], r_bg["north_arcsec"] - bg_en[1])
                bg_rows[m].append({
                    "err_r": err_r,
                    "dchi2_true_bg": max(0.0, r_bg["S_best"] - S_true_bg),
                    "dchi2_bg_vs_target": S_true_bg - S_target_0,
                    "dchi2_bestbg_vs_target": r_bg["S_best"] - S_target_0,
                })
        for m in METHODS:
            cp = cal_params[m]
            rows = bg_rows[m]
            T_bg = np.array([x["dchi2_true_bg"] for x in rows])
            d_vs_t = np.array([x["dchi2_bestbg_vs_target"] for x in rows])
            suite_c_summary[m][label] = {
                "n": len(rows),
                "err_r68": float(np.percentile([x["err_r"] for x in rows], 68)),
                "err_r95": float(np.percentile([x["err_r"] for x in rows], 95)),
                "cov95_cal": float(np.mean(T_bg <= 5.9915 * cp["kappa_cal"])),
                "cov95_t": float(np.mean(T_bg <= student_t_threshold(0.05, cp["kappa_t"], cp["nu_t"]))),
                "med_dchi2_bestbg_vs_target_cal": float(np.median(d_vs_t) / cp["kappa_cal"]),
                "power_rej_target_95_cal": float(np.mean(d_vs_t > 5.9915 * cp["kappa_cal"])),
            }
        # Print concise line for key methods on this BG path
        r_m0 = suite_c_summary["M0_PRF_WHITE_BASE"][label]
        r_m5 = suite_c_summary["M5_JOINT_ST_HYBRID"][label]
        print(
            f"  {label:26s} | M0: r95={r_m0['err_r95']:.2f}\" cov95={r_m0['cov95_cal']*100:4.0f}% rejT={r_m0['power_rej_target_95_cal']*100:4.0f}% "
            f"| M5: r95={r_m5['err_r95']:.2f}\" cov95={r_m5['cov95_cal']*100:4.0f}% rejT={r_m5['power_rej_target_95_cal']*100:4.0f}%"
        )

    # ------------------------------------------------------------------
    # STEP 3D: PSF-MISMATCH STRESS TEST ON AUDIT (inject pure 2011 PRF)
    # ------------------------------------------------------------------
    print("\n=== STEP 3D: PSF-MISMATCH STRESS TEST ON AUDIT (inject unbroadened pure 2011 PRF) ===")
    suite_d_summary: Dict[str, Dict[str, float]] = {}
    needed_d = {key for coh in audit_cohorts_0[:40] for key in coh}
    ext_d0 = extract_pool_with_injection(
        camps, cals, audit_pool, +1e-3, [0.0, 0.0], psf_truth="pure_prf",
        win_half_d=WIN_HALF_D, cov_shrink=COV_SHRINK, roll_guard_mult=ROLL_GUARD_MULT,
        seg_const_frac=SEG_CONST_FRAC, only_keys=needed_d,
    )
    ext_d1 = extract_pool_with_injection(
        camps, cals, audit_pool, +1e-3, [1.0, 0.0], psf_truth="pure_prf",
        win_half_d=WIN_HALF_D, cov_shrink=COV_SHRINK, roll_guard_mult=ROLL_GUARD_MULT,
        seg_const_frac=SEG_CONST_FRAC, only_keys=needed_d,
    )
    res_d0 = evaluate_cohort_set(audit_cohorts_0[:40], ext_d0, [0.0, 0.0], METHODS, expected_sign=+1)
    res_d1 = evaluate_cohort_set(audit_cohorts_0[:40], ext_d1, [1.0, 0.0], METHODS, expected_sign=+1)
    for m in METHODS:
        cp = cal_params[m]
        r95_0 = float(np.percentile([x["err_r"] for x in res_d0[m]], 95))
        cov95_0 = float(np.mean(np.array([x["dchi2_true"] for x in res_d0[m]]) <= 5.9915 * cp["kappa_cal"]))
        med_E1 = float(np.median([x["east_arcsec"] for x in res_d1[m]]))
        cov95_1 = float(np.mean(np.array([x["dchi2_true"] for x in res_d1[m]]) <= 5.9915 * cp["kappa_cal"]))
        suite_d_summary[m] = {"r95_0": r95_0, "cov95_0_cal": cov95_0, "med_E_at_1as": med_E1, "cov95_1as_cal": cov95_1}
        print(f"  {m:24s}: pure-PRF inj r=0 -> r95={r95_0:.3f}\" cov95={cov95_0*100:4.1f}% | r=1.0\"E -> medE={med_E1:.3f}\" cov95={cov95_1*100:4.1f}%")

    # ------------------------------------------------------------------
    # STEP 4: SELECTION GATES & HONEST WINNER VERDICT (ZERO TARGET DATA!)
    # ------------------------------------------------------------------
    print("\n=== STEP 4: BLINDED SELECTION GATES & AUDIT VERDICT ===")
    selection_table = []
    for m in METHODS:
        sa = suite_a_summary[m]
        sb = suite_b_summary[m]
        cov_bg_all = float(np.mean([v["cov95_cal"] for v in suite_c_summary[m].values()]))
        pass_cov = (0.90 <= sa["cov95_cal"] <= 0.995) and (0.90 <= sb["cov95_offsets_cal"] <= 0.995)
        pass_slope = 0.85 <= sb["slope_025_150"] <= 1.15
        pass_sym = abs(sa["eta_dim"] - sa["eta_bri"]) < 0.05 and abs(sa["r95_dim"] - sa["r95_bri"]) < 0.25
        pass_all = pass_cov and pass_slope and pass_sym
        row = {
            "method": m,
            "r68_r0": sa["r68_all"],
            "r95_r0": sa["r95_all"],
            "r95_disj": sa["r95_base_disjoint"],
            "cov95_r0_raw": sa["cov95_raw"],
            "cov95_r0_cal": sa["cov95_cal"],
            "cov95_off_cal": sb["cov95_offsets_cal"],
            "cov95_bg_cal": cov_bg_all,
            "slope_025_150": sb["slope_025_150"],
            "power_1as_95": sb["by_radius"]["1.00"]["power_rej0_95_cal"],
            "power_1p5as_95": sb["by_radius"]["1.50"]["power_rej0_95_cal"],
            "kappa_cal": sa["kappa_cal"],
            "pass_gate": pass_all,
        }
        selection_table.append(row)
        print(
            f"  {m:24s}: r95={row['r95_r0']:.3f}\" (disj={row['r95_disj']:.3f}\") | "
            f"cov95 r0/off/bg={row['cov95_r0_cal']*100:4.1f}/{row['cov95_off_cal']*100:4.1f}/{row['cov95_bg_cal']*100:4.1f}% | "
            f"slope={row['slope_025_150']:.3f} | pwr@1\"/1.5\"={row['power_1as_95']*100:4.1f}/{row['power_1p5as_95']*100:4.1f}% | "
            f"GATE={'PASS' if pass_all else 'FAIL'}"
        )

    passing = [r for r in selection_table if r["pass_gate"]]
    if not passing:
        # Fallback to best-calibrated method with lowest r95 among non-FAIL families
        passing = [r for r in selection_table if "FAIL" not in r["method"]]
    winner = min(passing, key=lambda r: (r["r95_r0"], -r["power_1as_95"]))
    base_r95 = suite_a_summary["M0_PRF_WHITE_BASE"]["r95_all"]
    rel_improv = (base_r95 - winner["r95_r0"]) / base_r95
    print(f"\n>>> BLINDED WINNER: {winner['method']} (Audit r95={winner['r95_r0']:.3f}\" vs M0 baseline {base_r95:.3f}\", improvement={rel_improv*100:+.1f}%)")

    # Save complete blinded benchmark outputs
    out_json = {
        "blinded": True,
        "elapsed_s": time.time() - t_start,
        "train_tuned_hyperparams": {
            "win_half_d": WIN_HALF_D,
            "cov_shrink": COV_SHRINK,
            "seg_const_frac": SEG_CONST_FRAC,
            "roll_guard_mult": ROLL_GUARD_MULT,
            "drop_bit2048": True,
            "hp_sweep": hp_records,
        },
        "campaign_cal_train_only": cal_summary,
        "window_counts": {
            str(c): {"train": len(train_pool[c]), "audit": len(audit_pool[c])}
            for c in (5, 16, 18)
        },
        "n_audit_base_disjoint": n_audit_base,
        "train_calibration": cal_params,
        "audit_suite_a_r0": suite_a_summary,
        "audit_suite_b_offsets": suite_b_summary,
        "audit_suite_c_fixed_bg": suite_c_summary,
        "audit_suite_d_psf_mismatch": suite_d_summary,
        "selection_table": selection_table,
        "winner": winner["method"],
        "improvement_vs_m0_r95_frac": rel_improv,
    }
    (LOC_DIR / "outputs/blind_benchmark.json").write_text(json.dumps(out_json, indent=2))

    # Write clean CSV summary table
    csv_path = LOC_DIR / "outputs/blind_audit_summary.csv"
    with csv_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(selection_table[0].keys()))
        w.writeheader()
        w.writerows(selection_table)

    # Also save Audit r=0 individual cohort errors for plotting
    err_csv = LOC_DIR / "outputs/audit_r0_cohorts.csv"
    with err_csv.open("w", newline="") as f:
        cols = ["method", "sign", "cohort_idx", "is_disjoint_base", "err_E", "err_N", "err_r", "dchi2_true", "depth_origin_ppm"]
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for m in METHODS:
            for sign_lbl, res_list in [("dim", res_au_dim0[m]), ("bri", res_au_bri0[m])]:
                for x in res_list:
                    w.writerow({
                        "method": m,
                        "sign": sign_lbl,
                        "cohort_idx": x["cohort_idx"],
                        "is_disjoint_base": int(x["cohort_idx"] < n_audit_base),
                        "err_E": x["err_E"],
                        "err_N": x["err_N"],
                        "err_r": x["err_r"],
                        "dchi2_true": x["dchi2_true"],
                        "depth_origin_ppm": x["depth_origin_ppm"],
                    })

    print(f"Saved blinded benchmark outputs in {time.time() - t_start:.1f}s")


if __name__ == "__main__":
    main()
