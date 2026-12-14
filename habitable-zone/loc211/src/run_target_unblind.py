"""Post-lock unblinding of the 8 EPIC 211904757 target events using the
cryptographically verified PIPELINE_LOCK.json.

Produces:
- Separated monopole photometry vs geometry-only localization results
- Subset, campaign, jackknife, parallax, and Gaia-neighbor sensitivity tables
- Reusable calibrated empirical geometry-only log-likelihood grids for:
    (1) Comoving offsets (bound companions)
    (2) Fixed-ICRS background stars anchored at J2017.5 (Gaia DR4)
    (3) Fixed-ICRS background stars anchored at J2016.0587 (UKIRT WFCAM)
    (4) Fixed-ICRS background stars anchored at J2007.8576 (CFHT MegaPrime)
  normalized cleanly to logL_geom = 0 at the comoving target (0, 0).
"""

from __future__ import annotations

import csv
import gzip
import io
import json
import math
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from k2_data import (
    ALL_EVENTS,
    GAIA_DR4,
    LOC_DIR,
    REF_EPOCHS,
    bg_relative_offset_arcsec,
    load_all_campaigns,
    sha256_file,
)
from loc_engine import (
    EventExtraction,
    build_campaign_calibration,
    evaluate_score_grid,
    extract_event,
    fit_position_mle,
)


def calibrated_logL_vs_target(
    S_grid: np.ndarray,
    S_best: float,
    S_target: float,
    kappa_t: float,
    nu_t: float,
    kappa_g: float,
) -> Dict[str, np.ndarray]:
    """Compute calibrated geometry-only log-likelihood ratios RELATIVE TO TARGET (0,0).

    - dchi2_raw_vs_target   = S_target - S_grid  (positive means worse than target)
    - dchi2_best            = max(0, S_best - S_grid)
    - logL_gauss_vs_target  = -0.5 * (S_target - S_grid) / kappa_g
    - logL_t_vs_target      = -0.5*(nu_t + 2)*[log(1 + dchi2_best/(nu_t*kappa_t))
                                             - log(1 + dchi2_target_vs_best/(nu_t*kappa_t))]
    Notice BOTH logL ratios equal 0.0 identically at target (0,0), separating spatial
    geometry completely from transit depth and detection SNR!
    """
    dchi2_vs_t = S_target - S_grid
    dchi2_best = np.maximum(0.0, S_best - S_grid)
    dchi2_t_best = max(0.0, S_best - S_target)
    logL_g = -0.5 * dchi2_vs_t / kappa_g
    logL_t = -0.5 * (nu_t + 2.0) * (
        np.log1p(dchi2_best / (nu_t * kappa_t))
        - math.log1p(dchi2_t_best / (nu_t * kappa_t))
    )
    return {
        "dchi2_raw_vs_target": dchi2_vs_t,
        "dchi2_raw_vs_best": dchi2_best,
        "dchi2_gauss_cal_vs_target": dchi2_vs_t / kappa_g,
        "logL_gauss_vs_target": logL_g,
        "logL_t_vs_target": logL_t,
    }


def summarize_subset(
    label: str,
    evs: Sequence[EventExtraction],
    method: str,
    cal_m: Dict[str, float],
    free_campaign_flux: bool = False,
    bg_ref_jyear: Optional[float] = None,
    include_parallax: bool = False,
) -> Dict[str, float]:
    r = fit_position_mle(
        evs,
        method,
        signed_flux=False,
        expected_sign=1,
        free_campaign_flux=free_campaign_flux,
        bg_ref_jyear=bg_ref_jyear,
        include_parallax=include_parallax,
        compute_hessian=True,
    )
    # Also evaluate exact comoving target (0,0) score on this exact event subset for reference
    S_t_comov = float(
        evaluate_score_grid(
            evs, np.array([[0.0, 0.0]]), method, signed_flux=False, expected_sign=1,
            free_campaign_flux=free_campaign_flux, bg_ref_jyear=None,
        )[0][0]
    )
    # Compute calibrated 68%, 90%, 95% max radius on fine 0.05" grid around [-3.5, 3.5]
    ax = np.arange(-3.5, 3.501, 0.05)
    gx, gy = np.meshgrid(ax, ax)
    pts = np.column_stack([gx.ravel(), gy.ravel()])
    Sg, _, _ = evaluate_score_grid(
        evs, pts, method, signed_flux=False, expected_sign=1,
        free_campaign_flux=free_campaign_flux, bg_ref_jyear=bg_ref_jyear, include_parallax=include_parallax,
    )
    dchi2_best = np.maximum(0.0, r["S_best"] - Sg)
    rad = np.hypot(pts[:, 0], pts[:, 1])
    thr68 = cal_m["thr68_t"]
    thr90 = cal_m["thr90_t"]
    thr95 = cal_m["thr95_t"]
    r68_max = float(np.max(rad[dchi2_best <= thr68])) if np.any(dchi2_best <= thr68) else float("nan")
    r90_max = float(np.max(rad[dchi2_best <= thr90])) if np.any(dchi2_best <= thr90) else float("nan")
    r95_max = float(np.max(rad[dchi2_best <= thr95])) if np.any(dchi2_best <= thr95) else float("nan")
    # Also min calibrated Delta chi^2 outside r >= 1.0", 1.5", 2.0" relative to best & target
    k_g = cal_m["gaussian_kappa"]
    dchi2_vs_t = S_t_comov - Sg
    out_10 = float(np.min(dchi2_vs_t[rad >= 1.0]) / k_g)
    out_15 = float(np.min(dchi2_vs_t[rad >= 1.5]) / k_g)
    out_20 = float(np.min(dchi2_vs_t[rad >= 2.0]) / k_g)

    # Calibrated Student-t logL at best vs comoving target (0,0), and at (0,0) in this model vs comoving target
    kt, nut = cal_m["student_t_kappa"], cal_m["student_t_nu"]
    d_t_vs_best = max(0.0, r["S_best"] - S_t_comov)
    logL_best_vs_comov0_t = 0.5 * (nut + 2.0) * math.log1p(d_t_vs_best / (nut * kt))
    # Score at (0,0) in this model (for fixed-BG, that is BG sitting at ref_epoch target position!)
    d_orig_vs_comov0_raw = S_t_comov - r["S_origin"]
    d_orig_vs_best = max(0.0, r["S_best"] - r["S_origin"])
    logL_orig_vs_comov0_t = -0.5 * (nut + 2.0) * (
        math.log1p(d_orig_vs_best / (nut * kt)) - math.log1p(d_t_vs_best / (nut * kt))
    )

    return {
        "label": label,
        "method": method,
        "n_events": len(evs),
        "free_campaign_flux": free_campaign_flux,
        "bg_ref_jyear": bg_ref_jyear,
        "include_parallax": include_parallax,
        "east_arcsec": r["east_arcsec"],
        "north_arcsec": r["north_arcsec"],
        "r_arcsec": r["r_arcsec"],
        "sigma_E_cal_approx": r["sigma_E_formal"] * math.sqrt(kt) if np.isfinite(r["sigma_E_formal"]) else float("nan"),
        "sigma_N_cal_approx": r["sigma_N_formal"] * math.sqrt(kt) if np.isfinite(r["sigma_N_formal"]) else float("nan"),
        "r68_max_cal_t": r68_max,
        "r90_max_cal_t": r90_max,
        "r95_max_cal_t": r95_max,
        "dchi2_best_vs_comov0_raw": d_t_vs_best,
        "dchi2_best_vs_comov0_gauss_cal": d_t_vs_best / k_g,
        "logL_best_vs_comov0_t": logL_best_vs_comov0_t,
        "dchi2_origin_vs_comov0_raw": d_orig_vs_comov0_raw,
        "dchi2_origin_vs_comov0_gauss_cal": d_orig_vs_comov0_raw / k_g,
        "logL_origin_vs_comov0_t": logL_orig_vs_comov0_t,
        "min_dchi2_cal_r_ge_1p0": out_10,
        "min_dchi2_cal_r_ge_1p5": out_15,
        "min_dchi2_cal_r_ge_2p0": out_20,
        "depth_origin_ppm": r["depth_origin_ppm"],
        "depth_err_formal_ppm": r["depth_err_origin_ppm"],
        "z_origin_formal": r["z_origin"],
    }


def export_2d_likelihood_grid(
    evs: Sequence[EventExtraction],
    method: str,
    cal_m: Dict[str, float],
    S_comov_target: float,
    S_comov_target_fc: float,
    out_gz_path: Path,
    bg_ref_jyear: Optional[float] = None,
    grid_max: float = 3.0,
    grid_step: float = 0.10,
) -> Dict[str, np.ndarray]:
    """Export compact gzipped CSV of calibrated geometry-only likelihood ratio on a
    regular 2D sky grid (61x61 at 0.10\" spacing), normalized to logL=0 at comoving target (0,0).
    """
    ax = np.round(np.arange(-grid_max, grid_max + 1e-9, grid_step), 4)
    gx, gy = np.meshgrid(ax, ax)
    pts = np.column_stack([gx.ravel(), gy.ravel()])
    rad = np.hypot(pts[:, 0], pts[:, 1])

    # Common unknown flux (primary)
    S_c, f_c, A_c = evaluate_score_grid(
        evs, pts, method, signed_flux=False, expected_sign=1,
        free_campaign_flux=False, bg_ref_jyear=bg_ref_jyear,
    )
    S_best_c = float(max(np.max(S_c), S_comov_target))
    lc = calibrated_logL_vs_target(
        S_c, S_best_c, S_comov_target,
        cal_m["student_t_kappa"], cal_m["student_t_nu"], cal_m["gaussian_kappa"],
    )

    # Campaign-free unknown flux (sensitivity check)
    S_fc, _, _ = evaluate_score_grid(
        evs, pts, method, signed_flux=False, expected_sign=1,
        free_campaign_flux=True, bg_ref_jyear=bg_ref_jyear,
    )
    S_best_fc = float(max(np.max(S_fc), S_comov_target_fc))
    lfc = calibrated_logL_vs_target(
        S_fc, S_best_fc, S_comov_target_fc,
        cal_m["student_t_kappa"], cal_m["student_t_nu"], cal_m["gaussian_kappa"],
    )

    table = np.column_stack([
        pts[:, 0],
        pts[:, 1],
        rad,
        lc["dchi2_raw_vs_target"],
        lc["dchi2_gauss_cal_vs_target"],
        lc["logL_t_vs_target"],
        lc["logL_gauss_vs_target"],
        lfc["logL_t_vs_target"],
        f_c * 1e6,
        (1.0 / np.sqrt(A_c)) * 1e6,
    ])
    header = (
        "east_arcsec,north_arcsec,r_arcsec,"
        "dchi2_raw_vs_target,dchi2_gauss_cal_vs_target,"
        "logL_geom_student_t_vs_target,logL_geom_gauss_cal_vs_target,"
        "logL_geom_free_camp_t_vs_target,f_hat_ppm,sigma_f_formal_ppm"
    )
    buf = io.StringIO()
    np.savetxt(buf, table, delimiter=",", header=header, comments="", fmt="%.6f")
    out_gz_path.write_bytes(gzip.compress(buf.getvalue().encode("utf-8"), mtime=0))

    return {
        "ax": ax,
        "pts": pts,
        "S_c": S_c,
        "logL_t": lc["logL_t_vs_target"],
        "logL_g": lc["logL_gauss_vs_target"],
        "dchi2_g": lc["dchi2_gauss_cal_vs_target"],
        "dchi2_raw": lc["dchi2_raw_vs_target"],
    }


def compute_radial_profile(
    evs: Sequence[EventExtraction],
    method: str,
    cal_m: Dict[str, float],
    S_comov_target: float,
    S_best_global: float,
    radii: Sequence[float],
    bg_ref_jyear: Optional[float] = None,
    n_pa: int = 72,
) -> List[Dict[str, float]]:
    """Compute exact azimuthal-ring statistics (worst-case conservative max logL,
    median logL, azimuthal-average marginal logL, and worst-case Delta chi^2)
    at each radius r relative to comoving target (0,0).
    """
    pas = np.linspace(0.0, 2.0 * math.pi, n_pa, endpoint=False)
    rows = []
    for r in radii:
        if r == 0.0:
            pts = np.array([[0.0, 0.0]])
        else:
            pts = np.column_stack([r * np.sin(pas), r * np.cos(pas)])
        S_r, f_r, _ = evaluate_score_grid(
            evs, pts, method, signed_flux=False, expected_sign=1,
            free_campaign_flux=False, bg_ref_jyear=bg_ref_jyear,
        )
        lc = calibrated_logL_vs_target(
            S_r, max(S_best_global, float(np.max(S_r))), S_comov_target,
            cal_m["student_t_kappa"], cal_m["student_t_nu"], cal_m["gaussian_kappa"],
        )
        lt = lc["logL_t_vs_target"]
        lg = lc["logL_gauss_vs_target"]
        dg = lc["dchi2_gauss_cal_vs_target"]
        # Azimuthal average of likelihood ratio L(r, pa)/L(0) = mean(exp(logL))
        lt_max = float(np.max(lt))
        log_mean_Lt = lt_max + math.log(float(np.mean(np.exp(lt - lt_max))))
        lg_max = float(np.max(lg))
        log_mean_Lg = lg_max + math.log(float(np.mean(np.exp(lg - lg_max))))
        rows.append({
            "model": "comoving" if bg_ref_jyear is None else f"fixed_bg_{bg_ref_jyear:.4f}",
            "r_arcsec": float(r),
            "min_dchi2_gauss_cal": float(np.min(dg)),
            "med_dchi2_gauss_cal": float(np.median(dg)),
            "max_logL_t_conservative": lt_max,
            "med_logL_t": float(np.median(lt)),
            "log_azmean_L_t": log_mean_Lt,
            "azmean_LR_t": math.exp(log_mean_Lt),
            "max_logL_g_conservative": lg_max,
            "log_azmean_L_g": log_mean_Lg,
            "azmean_LR_g": math.exp(log_mean_Lg),
            "med_f_hat_ppm": float(np.median(f_r) * 1e6),
        })
    return rows


def main() -> None:
    lock_path = LOC_DIR / "PIPELINE_LOCK.json"
    lock = json.loads(lock_path.read_text())
    print(f"=== UNBLINDING EPIC 211904757 WITH VERIFIED LOCK {sha256_file(lock_path)[:16]}... ===")

    # Hard-gated unblind load (verifies PIPELINE_LOCK.sha256 inside load_all_campaigns)
    camps = load_all_campaigns(allow_unblind=True, lock_file=lock_path)
    hp = lock["hyperparameters"]
    primary = lock["primary_method"]
    companion = lock["companion_baseline"]

    # Campaign empirical calibrations strictly from safe_train_mask (excludes +/-0.50 d around all 8 target & 3 FORMER!)
    cals = {c: build_campaign_calibration(d) for c, d in camps.items()}

    # Extract all 8 target events (locked params)
    evs_all: List[EventExtraction] = []
    for c, j, tc in ALL_EVENTS:
        ev = extract_event(
            camps[c], cals[c], tc, cycle=j,
            reg_radius_d=hp["reg_radius_d"],
            win_half_d=hp["win_half_d"],
            cov_shrink=hp["cov_shrink"],
            roll_guard_mult=hp["roll_guard_mult"],
            drop_bit2048=hp["drop_bit2048"],
            seg_const_frac=hp["seg_const_frac"],
        )
        assert ev is not None, f"Failed to extract target event C{c} j={j}"
        evs_all.append(ev)

    # Also extract with drop_bit2048=False (sensitivity check for Cycle 1 bit-2048 wing flare)
    evs_keep2048: List[EventExtraction] = [
        extract_event(
            camps[c], cals[c], tc, cycle=j,
            reg_radius_d=hp["reg_radius_d"],
            win_half_d=hp["win_half_d"],
            cov_shrink=hp["cov_shrink"],
            roll_guard_mult=hp["roll_guard_mult"],
            drop_bit2048=False,
            seg_const_frac=hp["seg_const_frac"],
        )
        for c, j, tc in ALL_EVENTS
    ]

    summary_rows = []
    print("\n=== TARGET COMOVING & FIXED-BG CHARACTERIZATION (LOCKED PIPELINE) ===")
    for m in (primary, companion):
        cal_m = lock["calibration"][m]
        print(f"\n--- Method: {m} (Student-t k={cal_m['student_t_kappa']:.3f}, nu={cal_m['student_t_nu']:.1f} | Gauss k={cal_m['gaussian_kappa']:.3f}) ---")
        subsets = [
            ("All-8 (common flux)", evs_all, False, None, False),
            ("All-8 (campaign-free flux)", evs_all, True, None, False),
            ("All-8 (keep bit2048)", evs_keep2048, False, None, False),
            ("Drop C5-0 (reset)", [e for e in evs_all if e.cycle != 0], False, None, False),
            ("Drop C5-0&1 (reset+flare)", [e for e in evs_all if e.cycle not in (0, 1)], False, None, False),
            ("Campaign 5 only (3 ev)", [e for e in evs_all if e.campaign == 5], False, None, False),
            ("Campaign 16 only (3 ev)", [e for e in evs_all if e.campaign == 16], False, None, False),
            ("Campaign 18 only (2 ev)", [e for e in evs_all if e.campaign == 18], False, None, False),
            ("Fixed-BG @ Gaia 2017.5", evs_all, False, REF_EPOCHS["gaia_dr4"], False),
            ("Fixed-BG @ Gaia 2017.5 + plx", evs_all, False, REF_EPOCHS["gaia_dr4"], True),
            ("Fixed-BG @ UKIRT 2016.06", evs_all, False, REF_EPOCHS["ukirt_wfcam"], False),
            ("Fixed-BG @ CFHT 2007.86", evs_all, False, REF_EPOCHS["cfht_megaprime"], False),
        ]
        for lbl, sub_evs, fc, bg_ep, plx in subsets:
            row = summarize_subset(lbl, sub_evs, m, cal_m, free_campaign_flux=fc, bg_ref_jyear=bg_ep, include_parallax=plx)
            summary_rows.append(row)
            print(
                f"  {lbl:28s}: E={row['east_arcsec']:+6.3f}\" N={row['north_arcsec']:+6.3f}\" (r={row['r_arcsec']:.3f}\") | "
                f"r68/95={row['r68_max_cal_t']:.2f}/{row['r95_max_cal_t']:.2f}\" | "
                f"dchi2_cal(0)={row['dchi2_origin_vs_comov0_gauss_cal']:+5.2f} logLt(0)={row['logL_origin_vs_comov0_t']:+5.2f} | "
                f"depth={row['depth_origin_ppm']:6.1f}±{row['depth_err_formal_ppm']:5.1f} (z={row['z_origin_formal']:.2f})"
            )

    # Per-event & leave-one-event-out jackknife for Primary (M5) and Companion (M0)
    print("\n=== PER-EVENT & LEAVE-ONE-EVENT-OUT JACKKNIFE (M5 PRIMARY vs M0 BASELINE) ===")
    jk_rows = []
    for ev in evs_all:
        loo = [e for e in evs_all if e.cycle != ev.cycle]
        rec = {
            "campaign": ev.campaign,
            "cycle": ev.cycle,
            "tc_bkjd": ev.tc,
            "n_win": ev.n_win,
            "has_reset": int(ev.has_reset_in_win),
            "has_impulse": int(ev.has_impulse_in_win),
            "mm_raw": ev.emp_ref_mismatch_raw,
            "mm_cal": ev.emp_ref_mismatch_cal,
        }
        for tag, m in [("m5", primary), ("m0", companion)]:
            r_ev = fit_position_mle([ev], m, signed_flux=False, expected_sign=1, compute_hessian=False)
            r_loo = fit_position_mle(loo, m, signed_flux=False, expected_sign=1, compute_hessian=False)
            rec.update({
                f"{tag}_ev_depth_ppm": r_ev["depth_origin_ppm"],
                f"{tag}_ev_err_ppm": r_ev["depth_err_origin_ppm"],
                f"{tag}_ev_E": r_ev["east_arcsec"],
                f"{tag}_ev_N": r_ev["north_arcsec"],
                f"{tag}_ev_dchi2_raw": r_ev["dchi2_origin"],
                f"{tag}_loo_E": r_loo["east_arcsec"],
                f"{tag}_loo_N": r_loo["north_arcsec"],
                f"{tag}_loo_r": r_loo["r_arcsec"],
                f"{tag}_loo_dchi2_raw": r_loo["dchi2_origin"],
            })
        jk_rows.append(rec)
        print(
            f"  C{ev.campaign:2d} j={ev.cycle:2d} (rst={int(ev.has_reset_in_win)} imp={int(ev.has_impulse_in_win)}): "
            f"M5 depth={rec['m5_ev_depth_ppm']:6.1f}±{rec['m5_ev_err_ppm']:5.1f} | "
            f"ev(E,N)=({rec['m5_ev_E']:+5.2f},{rec['m5_ev_N']:+5.2f}) dchi2={rec['m5_ev_dchi2_raw']:5.2f} | "
            f"LOO(E,N)=({rec['m5_loo_E']:+5.2f},{rec['m5_loo_N']:+5.2f}) || "
            f"M0 ev(E,N)=({rec['m0_ev_E']:+5.2f},{rec['m0_ev_N']:+5.2f}) dchi2={rec['m0_ev_dchi2_raw']:5.2f}"
        )

    # Known nearest Gaia DR4 neighbor exclusion: 660995879171405952 at 2017.5
    # From gaia.csv: target=(130.14671082072243, 18.796492301973693), neighbor=(130.1485569267814, 18.792380131613896)
    ra_t, dec_t = GAIA_DR4["ra_deg"], GAIA_DR4["dec_deg"]
    ra_n, dec_n = 130.1485569267814, 18.792380131613896
    dE_nb = (ra_n - ra_t) * math.cos(math.radians(dec_t)) * 3600.0
    dN_nb = (dec_n - dec_t) * 3600.0
    nb_en_2017p5 = np.array([dE_nb, dN_nb])
    print(f"\n=== KNOWN GAIA DR4 NEIGHBOR 660995879171405952 ({dE_nb:+.2f}\" E, {dN_nb:+.2f}\" N, r={math.hypot(dE_nb, dN_nb):.2f}\" at 2017.5) ===")
    neighbor_results = {}
    for m in (primary, companion):
        cal_m = lock["calibration"][m]
        S_t0 = float(evaluate_score_grid(evs_all, np.array([[0.0, 0.0]]), m, signed_flux=False, expected_sign=1)[0][0])
        S_nb = float(evaluate_score_grid(evs_all, nb_en_2017p5[None, :], m, signed_flux=False, expected_sign=1, bg_ref_jyear=2017.5)[0][0])
        S_t0_fc = float(evaluate_score_grid(evs_all, np.array([[0.0, 0.0]]), m, signed_flux=False, expected_sign=1, free_campaign_flux=True)[0][0])
        S_nb_fc = float(evaluate_score_grid(evs_all, nb_en_2017p5[None, :], m, signed_flux=False, expected_sign=1, free_campaign_flux=True, bg_ref_jyear=2017.5)[0][0])
        d_raw = S_t0 - S_nb
        d_fc_raw = S_t0_fc - S_nb_fc
        kt, nut, kg = cal_m["student_t_kappa"], cal_m["student_t_nu"], cal_m["gaussian_kappa"]
        logL_t = -0.5 * (nut + 2.0) * math.log1p(max(0.0, d_raw) / (nut * kt))
        logL_fc_t = -0.5 * (nut + 2.0) * math.log1p(max(0.0, d_fc_raw) / (nut * kt))
        neighbor_results[m] = {
            "dE_2017p5": dE_nb, "dN_2017p5": dN_nb, "sep_2017p5": math.hypot(dE_nb, dN_nb),
            "S_target": S_t0, "S_neighbor": S_nb,
            "dchi2_raw": d_raw, "dchi2_gauss_cal": d_raw / kg, "logL_student_t": logL_t,
            "dchi2_free_camp_raw": d_fc_raw, "dchi2_free_camp_gauss_cal": d_fc_raw / kg, "logL_free_camp_t": logL_fc_t,
        }
        print(f"  {m:22s}: common-flux dchi2_raw={d_raw:6.2f} (cal={d_raw/kg:5.2f}, logL_t={logL_t:6.2f}) | free-camp dchi2_raw={d_fc_raw:6.2f} (cal={d_fc_raw/kg:5.2f}, logL_t={logL_fc_t:6.2f})")

    # Export reusable 2D calibrated geometry-only likelihood grids for PRIMARY (M5_JOINT_ST_HYBRID)
    print("\n=== EXPORTING REUSABLE CALIBRATED GEOMETRY-ONLY LIKELIHOOD GRIDS (PRIMARY M5) ===")
    cal_p = lock["calibration"][primary]
    S_t_p = float(evaluate_score_grid(evs_all, np.array([[0.0, 0.0]]), primary, signed_flux=False, expected_sign=1)[0][0])
    S_t_p_fc = float(evaluate_score_grid(evs_all, np.array([[0.0, 0.0]]), primary, signed_flux=False, expected_sign=1, free_campaign_flux=True)[0][0])
    r_p_best = fit_position_mle(evs_all, primary, signed_flux=False, expected_sign=1, compute_hessian=False)

    grid_comov = export_2d_likelihood_grid(
        evs_all, primary, cal_p, S_t_p, S_t_p_fc,
        LOC_DIR / "outputs/k2_geom_likelihood_comoving_grid.csv.gz", bg_ref_jyear=None,
    )
    grid_bg2017 = export_2d_likelihood_grid(
        evs_all, primary, cal_p, S_t_p, S_t_p_fc,
        LOC_DIR / "outputs/k2_geom_likelihood_fixed_bg_2017p5_grid.csv.gz", bg_ref_jyear=REF_EPOCHS["gaia_dr4"],
    )
    grid_bg2007 = export_2d_likelihood_grid(
        evs_all, primary, cal_p, S_t_p, S_t_p_fc,
        LOC_DIR / "outputs/k2_geom_likelihood_fixed_bg_2007p86_grid.csv.gz", bg_ref_jyear=REF_EPOCHS["cfht_megaprime"],
    )

    # Export clean radial summary profiles aligned with CFHT (0.60"), UKIRT (1.00", 1.20", 1.50", 2.00")
    radii_eval = [0.00, 0.25, 0.50, 0.60, 0.75, 1.00, 1.20, 1.50, 2.00, 2.50, 3.00]
    radial_rows = []
    for bg_ep in [None, REF_EPOCHS["gaia_dr4"], REF_EPOCHS["ukirt_wfcam"], REF_EPOCHS["cfht_megaprime"]]:
        r_m_best = fit_position_mle(
            evs_all, primary, signed_flux=False, expected_sign=1, bg_ref_jyear=bg_ep, compute_hessian=False
        )
        radial_rows.extend(
            compute_radial_profile(
                evs_all, primary, cal_p, S_t_p, max(r_m_best["S_best"], S_t_p), radii_eval, bg_ref_jyear=bg_ep
            )
        )

    print("\n=== RADIAL GEOMETRY-ONLY LIKELIHOOD SUMMARY (PRIMARY M5, RELATIVE TO COMOVING TARGET = 0) ===")
    for model_tag in ["comoving", "fixed_bg_2017.5000", "fixed_bg_2007.8576"]:
        print(f"\n  [{model_tag}]")
        for row in radial_rows:
            if row["model"] != model_tag:
                continue
            print(
                f"    r={row['r_arcsec']:4.2f}\": min_dchi2_cal={row['min_dchi2_gauss_cal']:+6.2f} "
                f"med_dchi2_cal={row['med_dchi2_gauss_cal']:+6.2f} | "
                f"cons_logLt={row['max_logL_t_conservative']:+6.2f} | "
                f"azmean_LR_t={row['azmean_LR_t']:.4e} (azmean_LR_g={row['azmean_LR_g']:.4e})"
            )

    # Save CSVs & JSON
    with (LOC_DIR / "outputs/target_subsets_summary.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)

    with (LOC_DIR / "outputs/target_events_jackknife.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(jk_rows[0].keys()))
        w.writeheader()
        w.writerows(jk_rows)

    with (LOC_DIR / "outputs/k2_geom_likelihood_radial_summary.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(radial_rows[0].keys()))
        w.writeheader()
        w.writerows(radial_rows)

    full_out = {
        "lock_sha256": sha256_file(lock_path),
        "primary_method": primary,
        "companion_baseline": companion,
        "calibration": lock["calibration"],
        "subsets": summary_rows,
        "jackknife": jk_rows,
        "gaia_neighbor": neighbor_results,
        "radial_summary": radial_rows,
    }
    (LOC_DIR / "outputs/target_unblind_summary.json").write_text(json.dumps(full_out, indent=2))
    print("\nSaved all unblinded characterization outputs and reusable likelihood grids.")


if __name__ == "__main__":
    main()
