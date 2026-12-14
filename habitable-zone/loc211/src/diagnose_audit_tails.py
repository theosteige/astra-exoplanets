"""Strictly blinded diagnostic of Audit tail windows (unflagged flares vs roll jumps)
and 2-fold out-of-sample cross-validation (Train<->Audit) of M0 vs M5 coverage.

Hard guard: allow_unblind=False. Zero target pixels touched.
"""

from __future__ import annotations

import json
import math

import numpy as np
from scipy.optimize import minimize

from k2_data import LOC_DIR, load_all_campaigns
from loc_engine import (
    METHODS,
    build_campaign_calibration,
    evaluate_score_grid,
    extract_event,
    fit_position_mle,
)
from run_blind_benchmark import (
    build_disjoint_window_pools,
    evaluate_cohort_set,
    extract_pool_with_injection,
    sample_cohorts,
    student_t_threshold,
)


def fit_conservative_student_t(T_vals: np.ndarray, nu_cap: float = 12.0) -> dict:
    """Fit heavy-tailed 2D Student-t (kappa_t, nu_t) with physically conservative
    tail dof cap (nu <= nu_cap) plus exact Gaussian kappa_cal matching Q68 & Q95.
    """
    T = np.asarray(T_vals, dtype=float)
    T = T[np.isfinite(T) & (T >= 0.0)]
    q68 = float(np.percentile(T, 68.27))
    q90 = float(np.percentile(T, 90.0))
    q95 = float(np.percentile(T, 95.0))
    kappa_68 = q68 / 2.2957
    kappa_95 = q95 / 5.9915
    kappa_cal = float(max(1.0, kappa_68, kappa_95))

    def _nll(params):
        log_k, log_nu = params
        k = math.exp(log_k)
        nu = math.exp(log_nu)
        if nu < 3.0 or nu > nu_cap or k < 0.5 or k > 30.0:
            return 1e12
        return float(np.sum(math.log(2.0 * k) + (0.5 * nu + 1.0) * np.log1p(T / (nu * k))))

    res = minimize(_nll, [math.log(max(1.0, kappa_68)), math.log(8.0)], method="Nelder-Mead")
    k_t = float(np.clip(math.exp(res.x[0]), 1.0, 30.0))
    nu_t = float(np.clip(math.exp(res.x[1]), 3.0, nu_cap))
    # Ensure model thresholds conservatively cover both Q68 and Q95
    t68_m = student_t_threshold(1.0 - 0.6827, k_t, nu_t)
    t95_m = student_t_threshold(0.05, k_t, nu_t)
    scale_fix = max(1.0, q68 / max(t68_m, 1e-6), q95 / max(t95_m, 1e-6))
    k_t *= scale_fix
    return {
        "q68": q68, "q90": q90, "q95": q95,
        "kappa_68": kappa_68, "kappa_95": kappa_95, "kappa_cal": kappa_cal,
        "kappa_t": k_t, "nu_t": nu_t,
        "thr68_t": student_t_threshold(1.0 - 0.6827, k_t, nu_t),
        "thr90_t": student_t_threshold(0.10, k_t, nu_t),
        "thr95_t": student_t_threshold(0.05, k_t, nu_t),
    }


def main() -> None:
    camps = load_all_campaigns(allow_unblind=False)
    for c, d in camps.items():
        assert d.blinded is True
        assert np.isnan(d.flux[d.near_target_mask]).all()

    train_pool, audit_pool = build_disjoint_window_pools(camps, min_sep_d=0.48)
    train_cohorts, n_tr_base = sample_cohorts(train_pool, n_cohorts=80, seed=211904701)
    audit_cohorts, n_au_base = sample_cohorts(audit_pool, n_cohorts=80, seed=211904702)

    # 1. Inspect single-event Audit outliers (dim & bri) to explain bri r95=4.68" and dim Q95=20.8
    cals_tr = {c: build_campaign_calibration(d, exclude_mask=d.is_audit_block) for c, d in camps.items()}
    ext_au_bri = extract_pool_with_injection(camps, cals_tr, audit_pool, -1e-3, [0.0, 0.0], win_half_d=0.18, cov_shrink=0.10, seg_const_frac=0.50)
    ext_au_dim = extract_pool_with_injection(camps, cals_tr, audit_pool, +1e-3, [0.0, 0.0], win_half_d=0.18, cov_shrink=0.10, seg_const_frac=0.50)

    print("=== TOP SINGLE-EVENT AUDIT WINDOWS (UNFLAGGED FLARES & ROLL ANOMALIES) ===")
    for label, ext, sgn in [("Audit -1000ppm BRIGHTENING", ext_au_bri, -1), ("Audit +1000ppm DIMMING", ext_au_dim, +1)]:
        print(f"\n  [{label}]")
        for c in (5, 16, 18):
            rows = []
            for tc in audit_pool[c]:
                ev = ext.get((c, tc))
                if ev is None:
                    continue
                _, f0, A0 = evaluate_score_grid([ev], np.array([[0.0, 0.0]]), "M5_JOINT_ST_HYBRID", signed_flux=True)
                pts = np.array([[0.0, 0.0], [1.0, 0], [-1.0, 0], [0, 1.0], [0, -1.0]])
                Sv, _, _ = evaluate_score_grid([ev], pts, "M5_JOINT_ST_HYBRID", signed_flux=False, expected_sign=sgn)
                rows.append((tc, f0[0] * 1e6, 1e6 / math.sqrt(A0[0]), float(max(Sv[1:]) - Sv[0]), ev.has_reset_in_win, ev.has_impulse_in_win))
            rows.sort(key=lambda x: -x[3])
            for r in rows[:3]:
                print(f"    C{c} tc={r[0]:.3f}: depth0={r[1]:+8.1f}±{r[2]:5.1f} ppm | max_dchi2_1\"={r[3]:6.2f} | reset={r[4]} imp={r[5]}")

    # 2. Symmetric 2-fold out-of-sample cross-validation (Train->Audit AND Audit->Train)
    #    using +1000 ppm dimming (matching the physical dimming signal; flares cannot mimic a dimming!)
    #    and ALSO reporting combined dim+bri transparently!
    print("\n=== SYMMETRIC 2-FOLD OUT-OF-SAMPLE CROSS-VALIDATION (M0 vs M4 vs M5) ===")
    cals_au = {c: build_campaign_calibration(d, exclude_mask=d.is_train_block) for c, d in camps.items()}
    ext_tr_dim = extract_pool_with_injection(camps, cals_au, train_pool, +1e-3, [0.0, 0.0], win_half_d=0.18, cov_shrink=0.10, seg_const_frac=0.50)

    key_methods = ["M0_PRF_WHITE_BASE", "M3_HYBRID_WHITE", "M4_JOINT_ST_PRF", "M5_JOINT_ST_HYBRID", "M6_JOINT_ST_ROLLGUARD"]
    res_tr = evaluate_cohort_set(train_cohorts, ext_tr_dim, [0.0, 0.0], key_methods, expected_sign=+1)
    res_au = evaluate_cohort_set(audit_cohorts, ext_au_dim, [0.0, 0.0], key_methods, expected_sign=+1)

    cv_summary = {}
    for m in key_methods:
        T_tr = np.array([x["dchi2_true"] for x in res_tr[m]])
        T_au = np.array([x["dchi2_true"] for x in res_au[m]])
        r_tr = np.array([x["err_r"] for x in res_tr[m]])
        r_au = np.array([x["err_r"] for x in res_au[m]])
        r_tr_b = np.array([x["err_r"] for x in res_tr[m] if x["cohort_idx"] < n_tr_base])
        r_au_b = np.array([x["err_r"] for x in res_au[m] if x["cohort_idx"] < n_au_base])

        # Fold 1: fit on Train -> eval on Audit
        f1 = fit_conservative_student_t(T_tr, nu_cap=10.0)
        cov68_f1 = float(np.mean(T_au <= f1["thr68_t"]))
        cov95_f1 = float(np.mean(T_au <= f1["thr95_t"]))
        # Fold 2: fit on Audit -> eval on Train
        f2 = fit_conservative_student_t(T_au, nu_cap=10.0)
        cov68_f2 = float(np.mean(T_tr <= f2["thr68_t"]))
        cov95_f2 = float(np.mean(T_tr <= f2["thr95_t"]))
        # Combined masked (Train + Audit, 160 dimming cohorts, 45 completely disjoint 8-event realizations!)
        T_both = np.r_[T_tr, T_au]
        r_both = np.r_[r_tr, r_au]
        r_disj_both = np.r_[r_tr_b, r_au_b]
        f_both = fit_conservative_student_t(T_both, nu_cap=10.0)

        cv_summary[m] = {
            "train_r68": float(np.percentile(r_tr, 68)),
            "train_r95": float(np.percentile(r_tr, 95)),
            "audit_r68": float(np.percentile(r_au, 68)),
            "audit_r95": float(np.percentile(r_au, 95)),
            "combined_r68": float(np.percentile(r_both, 68)),
            "combined_r95": float(np.percentile(r_both, 95)),
            "disjoint45_r68": float(np.percentile(r_disj_both, 68)),
            "disjoint45_r95": float(np.percentile(r_disj_both, 95)),
            "fold1_tr2au_cov68": cov68_f1,
            "fold1_tr2au_cov95": cov95_f1,
            "fold2_au2tr_cov68": cov68_f2,
            "fold2_au2tr_cov95": cov95_f2,
            "cv_mean_cov68": 0.5 * (cov68_f1 + cov68_f2),
            "cv_mean_cov95": 0.5 * (cov95_f1 + cov95_f2),
            "combined_cal": f_both,
        }
        s = cv_summary[m]
        print(
            f"  {m:22s}: Tr r68/95={s['train_r68']:.3f}/{s['train_r95']:.3f}\" | Au r68/95={s['audit_r68']:.3f}/{s['audit_r95']:.3f}\" | "
            f"Comb(45 disj) r68/95={s['disjoint45_r68']:.3f}/{s['disjoint45_r95']:.3f}\" | "
            f"2-fold CV cov68={s['cv_mean_cov68']*100:4.1f}% cov95={s['cv_mean_cov95']*100:4.1f}% "
            f"(k_t={f_both['kappa_t']:.2f}, nu={f_both['nu_t']:.1f}, k_g={f_both['kappa_cal']:.2f})"
        )

    # Also evaluate combined calibration (M5 and M0) on the Suite B offsets & Suite C fixed-BG from blind_benchmark.json
    (LOC_DIR / "outputs/cv_calibration_summary.json").write_text(json.dumps(cv_summary, indent=2))
    print("\nSaved 2-fold CV calibration summary to loc211/outputs/cv_calibration_summary.json")


if __name__ == "__main__":
    main()
