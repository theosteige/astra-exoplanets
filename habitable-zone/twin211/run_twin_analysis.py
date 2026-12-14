#!/usr/bin/env python3
"""Deterministic eccentric SB2 twin spectral-likelihood diagnostic for EPIC 211904757.

Strictly reads ONLY explicitly permitted workspace assets:
  - ./rvs211/ (24 Gaia DR4 epoch spectra, mean spectrum, source JSON, PHOENIX templates)
  - ./sed211/results/lr_vs_q.csv (for mass ranges only; never multiplied as spectral evidence)
  - ./shape211/exports/ (K2 light curve + covariance + metadata for odd-even timing check)
  - ./astra-exoplanets/habitable-zone/reports/epic211904757/{physical,validation/twins}/
  - ./src/epic211_eclipse.py (timing convention reference)

Writes all outputs strictly inside ./twin211/.
Runs single-threaded, deterministic (seed=211904757), peak RSS < 1.1 GiB.
"""
from __future__ import annotations

import gc
import hashlib
import json
import resource
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import logsumexp
from scipy.linalg import solve_triangular

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TWIN_DIR = Path(__file__).resolve().parent
ROOT = TWIN_DIR.parent
RES_DIR = TWIN_DIR / "results"
FIG_DIR = TWIN_DIR / "figures"
RES_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(TWIN_DIR))
import kepler_rvs as kr

RNG_SEED = 211904757

# Nuisance grids
GAMMA_GRID = np.linspace(-67.0, -54.0, 27)  # 0.5 km/s
R_GRID = [8500.0, 10000.0, 11500.0, 12500.0]
VSINI_GRID = [0.0, 5.0, 10.0, 15.0, 20.0, 25.0]
VSINI_NOM_MAX = 10.0   # Nominal physical broadening (covers Gaia 8.05d rot & pseudo-sync to e~0.90)
VSINI_CONS_MAX = 25.0  # Conservative unknown rapid rotation


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def peak_rss_mb() -> float:
    # macOS ru_maxrss is in bytes; Linux is in KiB
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return float(r / (1024.0 * 1024.0)) if sys.platform == "darwin" else float(r / 1024.0)


# =============================================================================
# 1. Empirical K2 Odd-Minus-Even Timing Offset (Purely Geometric Conditioning)
# =============================================================================

def measure_k2_odd_even_timing(root: Path) -> dict:
    """Measure odd-minus-even eclipse timing offset directly from the 8 observed K2
    events in shape211/exports/triceratops_primary_horne.csv + full covariance matrix.
    Used ONLY to define geometric timing-consistency boundaries, NEVER as spectral evidence.
    """
    exp_dir = root / "shape211" / "exports"
    meta = json.loads((exp_dir / "triceratops_metadata.json").read_text())
    ep_ref = meta["ephemeris_ref"]
    T0 = float(ep_ref["T0_bkjd"])
    P1 = float(ep_ref["period_d"])
    exptime = float(ep_ref["exptime_k2_d"])

    df_all = pd.read_csv(exp_dir / "triceratops_primary_horne.csv")
    df = df_all[df_all["retained"] == 1].reset_index(drop=True)
    cov_df = pd.read_csv(exp_dir / "triceratops_primary_horne_cov_full.csv")
    idx_map = {(int(r.campaign), int(r.cycle), int(r.cadenceno)): idx for idx, r in df.iterrows()}
    n = len(df)
    C = np.zeros((n, n), dtype=np.float64)
    for r in cov_df.itertuples(index=False):
        k1 = (int(r.campaign), int(r.cycle), int(r.cadenceno_i))
        k2 = (int(r.campaign), int(r.cycle), int(r.cadenceno_j))
        if k1 in idx_map and k2 in idx_map:
            i, j = idx_map[k1], idx_map[k2]
            v = float(r.cov_ppm2) * 1e-12
            C[i, j] = v
            C[j, i] = v

    vals, vecs = np.linalg.eigh(C)
    keep = vals > 1e-11
    W_half = vecs[:, keep] / np.sqrt(vals[keep])[None, :]

    bkjd = df["bkjd"].to_numpy(dtype=np.float64)
    cyc = df["cycle"].to_numpy(dtype=np.float64)
    y = df["flux"].to_numpy(dtype=np.float64) - 1.0
    is_odd = (cyc.astype(int) % 2 == 1).astype(np.float64)
    Wy = W_half.T @ y

    ns = 15
    offs = (np.arange(ns) + 0.5) / ns - 0.5

    def trap_model(t_rel: np.ndarray, dur: float, tau: float) -> np.ndarray:
        tt = np.abs(t_rel[:, None] + offs[None, :] * exptime)
        half_dur = 0.5 * dur
        t_ing = tau * dur
        half_flat = max(0.0, half_dur - t_ing)
        prof = np.zeros_like(tt)
        prof[tt <= half_flat] = 1.0
        in_s = (tt > half_flat) & (tt < half_dur)
        if t_ing > 1e-8:
            prof[in_s] = (half_dur - tt[in_s]) / t_ing
        return -prof.mean(axis=1)

    results = {}
    dts = np.linspace(-60.0, 60.0, 49)  # 2.5 min grid
    for label, tau_val, free_dur in [
        ("planet_tau0.20_eqdur", 0.20, False),
        ("grazing_tau0.50_eqdur", 0.50, False),
        ("grazing_tau0.50_freedur", 0.50, True),
    ]:
        c2s = np.empty(len(dts), dtype=np.float64)
        for k, dt_min in enumerate(dts):
            dt_d = dt_min / 1440.0

            def obj(params):
                if free_dur:
                    dt0, dP_e4, dur_e, dur_o = params
                    if min(dur_e, dur_o) < 0.015 or max(dur_e, dur_o) > 0.15:
                        return 1e9
                else:
                    dt0, dP_e4, dur_e = params
                    dur_o = dur_e
                    if dur_e < 0.015 or dur_e > 0.15:
                        return 1e9
                t_pred = T0 + dt0 + (P1 + dP_e4 * 1e-4) * cyc + dt_d * is_odd
                t_rel = bkjd - t_pred
                me = trap_model(t_rel, dur_e, tau_val) * (1.0 - is_odd)
                mo = trap_model(t_rel, dur_o, tau_val) * is_odd
                X = np.column_stack([W_half.T @ me, W_half.T @ mo])
                amp, _, _, _ = np.linalg.lstsq(X, Wy, rcond=None)
                if amp[0] < 0 or amp[1] < 0:
                    return 1e9
                r = Wy - X @ amp
                return float(np.dot(r, r))

            p0 = [0.001, 0.0, 0.062, 0.062] if free_dur else [0.001, 0.0, 0.062]
            res = minimize(obj, p0, method="Nelder-Mead", options={"xatol": 1e-6, "fatol": 1e-6, "maxiter": 1500})
            c2s[k] = res.fun

        dc = c2s - np.min(c2s)
        in1 = dts[dc <= 1.0]
        in2 = dts[dc <= 4.0]
        in3 = dts[dc <= 9.0]
        results[label] = {
            "best_dt_min": float(dts[int(np.argmin(dc))]),
            "ci1_min": [float(in1[0]), float(in1[-1])],
            "ci2_min": [float(in2[0]), float(in2[-1])],
            "ci3_min": [float(in3[0]), float(in3[-1])],
            "chi2_min": float(np.min(c2s)),
            "dchi2_at_zero": float(np.interp(0.0, dts, dc)),
        }

    sub_all8 = meta["reductions"]["primary"]["subsets"]["all_8"]
    return {
        "T0_bkjd": T0,
        "P1_d": P1,
        "P_bin_d": 2.0 * P1,
        "n_events": 8,
        "even_cycles": [0, 2, 36, 38, 42],
        "odd_cycles": [1, 37, 43],
        "even_depth_ppm": float(sub_all8["even_depth_ppm"]),
        "even_err_ppm": float(sub_all8["even_err_ppm"]),
        "odd_depth_ppm": float(sub_all8["odd_depth_ppm"]),
        "odd_err_ppm": float(sub_all8["odd_err_ppm"]),
        "even_minus_odd_sigma": float(sub_all8["even_minus_odd_sigma"]),
        "profiles": results,
    }


# =============================================================================
# 2. Original Raw TRICERATOPS Probabilities (Must Stay Visible)
# =============================================================================

def audit_raw_triceratops(root: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Load exact raw TRICERATOPS marginal likelihoods and top EBx2P draws from
    astra-exoplanets/habitable-zone/reports/epic211904757/validation/twins/.
    Never modifies or multiplies raw TRICERATOPS probabilities.
    """
    twins_dir = root / "astra-exoplanets" / "habitable-zone" / "reports" / "epic211904757" / "validation" / "twins"
    rows = []
    for variant in ["primary", "quad", "sff", "noise", "flat", "pdc"]:
        d = pd.read_csv(twins_dir / f"{variant}_eclipse.csv")
        n_seeds = len(d)
        lnZ_TP = float(logsumexp(d["TP"]) - np.log(n_seeds))
        lnZ_EB = float(logsumexp(d["EB"]) - np.log(n_seeds))
        lnZ_EBx2P = float(logsumexp(d["EBx2P"]) - np.log(n_seeds))
        tot = float(logsumexp([lnZ_TP, lnZ_EB, lnZ_EBx2P]))
        ratio_ebx_tp = float(np.exp(lnZ_EBx2P - lnZ_TP))
        rel_p_tp = float(np.exp(lnZ_TP - tot))
        rel_p_eb = float(np.exp(lnZ_EB - tot))
        rel_p_ebx = float(np.exp(lnZ_EBx2P - tot))

        row = {
            "variant": variant,
            "n_seeds": n_seeds,
            "N_per_seed": int(d["N"].iloc[0]),
            "lnZ_TP_raw": lnZ_TP,
            "lnZ_EB_raw": lnZ_EB,
            "lnZ_EBx2P_raw": lnZ_EBx2P,
            "raw_EBx2P_over_TP": ratio_ebx_tp,
            "raw_rel_P_TP": rel_p_tp,
            "raw_rel_P_EB": rel_p_eb,
            "raw_rel_P_EBx2P": rel_p_ebx,
        }
        for name in ("offset_model", "offset_prior"):
            for lim in (30, 60, 120, 240):
                col = f"{name}_{lim}"
                row[f"frac_{col}"] = float(np.exp(logsumexp(d[col]) - logsumexp(d["EBx2P"])))
        rows.append(row)

    summary_df = pd.DataFrame(rows)
    prim_draws = pd.read_csv(twins_dir / "primary_draws.csv.gz")
    return summary_df, prim_draws


# =============================================================================
# 3. Build Orbital Grids (Timing Corridor + Unrestricted 2D (e, omega))
# =============================================================================

def build_corridor_catalog(t_bjd: np.ndarray, sig_emp: np.ndarray) -> tuple[pd.DataFrame, np.ndarray, np.ndarray]:
    """Build the timing-consistent eccentric twin catalog (plus circular e=0)
    covering 0.227+0.227, canonical 0.323, q>=0.95, qL near unity, and broad physical
    mass interval [0.18, 0.38] Msun (plus sub-physical 0.15 Msun stress test).
    """
    w_ep = (1.0 / sig_emp**2)
    w_ep /= w_ep.sum()

    mass_specs = [
        # (case_id, group, M1, q, qL, dense_dt)
        ("M0227_q100_qL100", "lum_split", 0.227, 1.00, 1.00, True),
        ("M0233_q095_qL090", "lum_split_q95", 0.233, 0.95, 0.90, True),
        ("M0234_q100_qL100", "lum_split_cons", 0.234, 1.00, 1.00, False),
        ("M0227_q100_qL095", "qL_sens", 0.227, 1.00, 0.95, False),
        ("M0227_q100_qL085", "qL_sens", 0.227, 1.00, 0.85, False),
        ("M0323_q100_qL100", "canonical", 0.323, 1.00, 1.00, True),
        ("M0323_q095_qL090", "canonical_q95", 0.323, 0.95, 0.90, True),
        ("M0180_q095_qL085", "broad_phys_lo", 0.180, 0.95, 0.85, True),
        ("M0180_q100_qL100", "broad_phys", 0.180, 1.00, 1.00, False),
        ("M0200_q100_qL100", "broad_phys", 0.200, 1.00, 1.00, False),
        ("M0250_q100_qL100", "broad_phys", 0.250, 1.00, 1.00, False),
        ("M0280_q100_qL100", "broad_phys", 0.280, 1.00, 1.00, False),
        ("M0360_q100_qL100", "broad_phys", 0.360, 1.00, 1.00, False),
        ("M0380_q100_qL100", "broad_phys_hi", 0.380, 1.00, 1.00, False),
        ("M0150_q100_qL100", "stress_subphys", 0.150, 1.00, 1.00, False),
    ]

    e_grid = [0.0, 0.005, 0.01, 0.015, 0.02, 0.03, 0.05, 0.10, 0.15, 0.20, 0.30,
              0.40, 0.50, 0.60, 0.70, 0.75, 0.80, 0.85, 0.90, 0.93, 0.95]
    dt_dense = [-240.0, -120.0, -60.0, -30.0, -15.0, 0.0, 15.0, 30.0, 60.0, 120.0, 240.0]
    dt_coarse = [-60.0, -30.0, 0.0, 30.0, 60.0]

    # Precompute dual-grazing lookup by (e, q, qL) at omega~90/270 (since |sin w| > 0.99 along corridor)
    dg_cache = {}
    rows = []
    dv1_list = []
    dv2_list = []

    for case_id, grp, m1, q, qL, dense in mass_specs:
        m2 = m1 * q
        dts = dt_dense if dense else dt_coarse
        for e in e_grid:
            if e == 0.0:
                # Circular: omega degenerate, sign +1 and -1 (distinct if q<1 or qL<1)
                for sign in (+1, -1):
                    dv1, dv2, sin_i = kr.kepler_component_velocities(t_bjd, m1, m2, 0.0, 90.0, sign=sign)
                    dv_sep = np.abs(dv1 - dv2)
                    key = (0.0, 90.0, q, qL)
                    if key not in dg_cache:
                        dg_cache[key] = kr.dual_grazing_feasibility(0.0, 90.0, q=q, qL=qL)
                    dg = dg_cache[key]
                    rows.append({
                        "case_id": case_id, "group": grp,
                        "M1_msun": m1, "M2_msun": m2, "q": q, "qL": qL,
                        "sign": sign, "e": 0.0, "branch_deg": 90.0,
                        "dt_sec_min": 0.0, "omega_deg": 90.0,
                        "sin_i": sin_i,
                        "b_ratio_apa_peri": 1.0,
                        "dual_graze_ok": True,
                        "dv_wrms_kms": float(np.sqrt(np.sum(w_ep * dv_sep**2))),
                        "dv_med_kms": float(np.median(dv_sep)),
                        "dv_max_kms": float(np.max(dv_sep)),
                        "v_ps_kms": kr.pseudo_sync_vsini_kms(0.0, m1),
                    })
                    dv1_list.append(dv1)
                    dv2_list.append(dv2)
                continue

            for branch in (90.0, 270.0):
                for dt_min in dts:
                    w_deg = kr.solve_omega_for_deltat(e, dt_min, branch_deg=branch)
                    if w_deg is None:
                        continue
                    # For q=1, qL=1, sign=-1 at branch=90, dt=+d is identical to sign=+1 at branch=270, dt=-d
                    # Still evaluate BOTH signs explicitly for complete transparency!
                    dg_key = (e, round(abs(np.sin(np.radians(w_deg))), 3), q, qL)
                    if dg_key not in dg_cache:
                        dg_cache[dg_key] = kr.dual_grazing_feasibility(e, w_deg, q=q, qL=qL)
                    dg = dg_cache[dg_key]
                    for sign in (+1, -1):
                        dv1, dv2, sin_i = kr.kepler_component_velocities(t_bjd, m1, m2, e, w_deg, sign=sign)
                        dv_sep = np.abs(dv1 - dv2)
                        dt_signed = dt_min if sign == +1 else -dt_min
                        rows.append({
                            "case_id": case_id, "group": grp,
                            "M1_msun": m1, "M2_msun": m2, "q": q, "qL": qL,
                            "sign": sign, "e": e, "branch_deg": branch,
                            "dt_sec_min": float(dt_signed), "omega_deg": w_deg,
                            "sin_i": sin_i,
                            "b_ratio_apa_peri": dg["b_ratio_apa_over_peri"],
                            "dual_graze_ok": dg["dual_graze_feasible"],
                            "dv_wrms_kms": float(np.sqrt(np.sum(w_ep * dv_sep**2))),
                            "dv_med_kms": float(np.median(dv_sep)),
                            "dv_max_kms": float(np.max(dv_sep)),
                            "v_ps_kms": kr.pseudo_sync_vsini_kms(e, m1),
                        })
                        dv1_list.append(dv1)
                        dv2_list.append(dv2)

    df = pd.DataFrame(rows)
    return df, np.asarray(dv1_list, dtype=np.float64), np.asarray(dv2_list, dtype=np.float64)


def build_full_2d_ew_catalog(t_bjd: np.ndarray, sig_emp: np.ndarray) -> tuple[pd.DataFrame, np.ndarray, np.ndarray]:
    """Build unrestricted 2D (e, omega) grid for M1=M2 in {0.180, 0.227, 0.323} Msun."""
    w_ep = (1.0 / sig_emp**2)
    w_ep /= w_ep.sum()
    e_grid = [0.0, 0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.85, 0.90, 0.95]
    w_grid = np.arange(0.0, 360.0, 5.0)
    rows = []
    dv1_list = []
    dv2_list = []

    for case_id, m1 in [("M0227_q100_qL100", 0.227), ("M0323_q100_qL100", 0.323), ("M0180_q100_qL100", 0.180)]:
        for e in e_grid:
            ws = [90.0] if e == 0.0 else w_grid
            for w_deg in ws:
                dt_min = kr.deltat_sec_days(e, float(w_deg)) * 1440.0
                dv1, dv2, sin_i = kr.kepler_component_velocities(
                    t_bjd, m1, m1, e, float(w_deg), sign=+1, anchor_midpoint=True
                )
                dv_sep = np.abs(dv1 - dv2)
                sin_w = np.sin(np.radians(w_deg))
                b_rat = (1.0 + e * sin_w) / (1.0 - e * sin_w)
                b_rat_ge1 = max(b_rat, 1.0 / b_rat)
                rows.append({
                    "case_id": case_id, "M1_msun": m1, "M2_msun": m1, "q": 1.0, "qL": 1.0,
                    "e": e, "omega_deg": float(w_deg),
                    "dt_sec_min": float(dt_min),
                    "abs_dt_sec_days": float(abs(dt_min) / 1440.0),
                    "b_ratio_apa_peri": float(b_rat_ge1),
                    "sin_i": sin_i,
                    "dv_wrms_kms": float(np.sqrt(np.sum(w_ep * dv_sep**2))),
                    "dv_max_kms": float(np.max(dv_sep)),
                })
                dv1_list.append(dv1)
                dv2_list.append(dv2)

    return pd.DataFrame(rows), np.asarray(dv1_list, dtype=np.float64), np.asarray(dv2_list, dtype=np.float64)


# =============================================================================
# 4. Nuisance-Profiled & Marginalized Full-Covariance Spectral Evaluator
# =============================================================================

def eval_catalog_over_nuisance(
    data: dict,
    wh: dict,
    cat_df: pd.DataFrame,
    dv1_all: np.ndarray,
    dv2_all: np.ndarray,
    feh_twin: float = -0.41,
    feh_single: float = -0.21,
) -> dict:
    """Evaluate exact full-covariance GLS chi2 across all (R_eff, vsini, gamma) nuisance
    grid points ONE GramGLSEngine at a time to keep peak RSS < 500 MB.

    Computes BOTH:
      - matched-metallicity baseline H0 (feh = feh_twin)
      - luminosity-specific baseline H0 (feh = feh_single for single 0.323 Msun star)
    and returns profiled & marginalized lnLR_spec for:
      - fixed R=11500, vsini=0 (both fixed alpha and free alpha)
      - nominal physical broadening: R in [8500..12500], vsini in [0..10] km/s (profiled & marginalized)
      - conservative unknown rotation: R in [8500..12500], vsini in [0..25] km/s (profiled & marginalized)
    """
    n_orb = len(cat_df)
    n_g = len(GAMMA_GRID)
    n_nuis = len(R_GRID) * len(VSINI_GRID)

    qL_vals = cat_df["qL"].to_numpy(dtype=np.float64)
    uniq_qL = np.unique(qL_vals)

    # Store per-nuisance-point chi2_min_gamma and log_marg_gamma (shape: n_nuis, n_orb)
    chi2_prof_freeA = np.empty((n_nuis, n_orb), dtype=np.float64)
    lme_gamma_freeA = np.empty((n_nuis, n_orb), dtype=np.float64)
    chi2_prof_fixA = np.empty((n_nuis, n_orb), dtype=np.float64)

    # Single-star H0 arrays (shape: n_nuis)
    h0_matched_prof_freeA = np.empty(n_nuis, dtype=np.float64)
    h0_matched_lme_freeA = np.empty(n_nuis, dtype=np.float64)
    h0_matched_prof_fixA = np.empty(n_nuis, dtype=np.float64)

    h0_lumspec_prof_freeA = np.empty(n_nuis, dtype=np.float64)
    h0_lumspec_lme_freeA = np.empty(n_nuis, dtype=np.float64)

    nuis_meta = []
    nuis_idx = 0
    chunk = 512

    for R_val in R_GRID:
        for vs_val in VSINI_GRID:
            nuis_meta.append((R_val, vs_val))
            # Build twin template & Gram engine
            tw, tf = kr.build_rvs_template(
                data["wl_hi"], data["fl_3500_m05"], data["fl_3500_m00"],
                feh=feh_twin, R_eff=R_val, vsini_kms=vs_val
            )
            eng = kr.GramGLSEngine(wh, tw, tf)

            # Single-star H0 (matched metallicity) across gamma
            v0_mat = np.repeat(GAMMA_GRID[:, None], 24, axis=1)
            c0_fa, _ = eng.eval_batch(v0_mat, v0_mat, qL=0.0, free_alpha=True)
            c0_fx, _ = eng.eval_batch(v0_mat, v0_mat, qL=0.0, free_alpha=False)
            h0_matched_prof_freeA[nuis_idx] = float(np.min(c0_fa))
            h0_matched_lme_freeA[nuis_idx] = float(logsumexp(-0.5 * c0_fa) - np.log(n_g))
            h0_matched_prof_fixA[nuis_idx] = float(np.min(c0_fx))

            # Evaluate all orbits grouped by unique qL in memory-bounded batches
            for qL in uniq_qL:
                idxs = np.flatnonzero(qL_vals == qL)
                for s in range(0, len(idxs), chunk):
                    sub = idxs[s : s + chunk]
                    B = len(sub)
                    # Broadcast over gamma: shape (B * n_g, 24)
                    v1_b = (dv1_all[sub, None, :] + GAMMA_GRID[None, :, None]).reshape(B * n_g, 24)
                    v2_b = (dv2_all[sub, None, :] + GAMMA_GRID[None, :, None]).reshape(B * n_g, 24)
                    c_fa, c_fx, _ = eng.eval_batch_both(v1_b, v2_b, qL=float(qL))
                    c_fa = c_fa.reshape(B, n_g)
                    chi2_prof_freeA[nuis_idx, sub] = np.min(c_fa, axis=1)
                    lme_gamma_freeA[nuis_idx, sub] = logsumexp(-0.5 * c_fa, axis=1) - np.log(n_g)
                    chi2_prof_fixA[nuis_idx, sub] = np.min(c_fx.reshape(B, n_g), axis=1)

            del eng
            gc.collect()

            # Single-star H0 at luminosity-specific single-star metallicity (feh=-0.21)
            # Only 27 gamma evaluations -> compute directly via lightweight vector GLS!
            tw_s, tf_s = kr.build_rvs_template(
                data["wl_hi"], data["fl_3500_m05"], data["fl_3500_m00"],
                feh=feh_single, R_eff=R_val, vsini_kms=vs_val
            )
            yy_tot = float(np.sum(wh["yy_arr"]))
            yd_s = np.zeros(n_g, dtype=np.float64)
            dd_s = np.zeros(n_g, dtype=np.float64)
            for i in range(24):
                w_i = wh["w_list"][i]
                ws = w_i[None, :] / (1.0 + GAMMA_GRID[:, None] / kr.C_KMS)
                D = np.interp(ws, tw_s, tf_s) - 1.0
                Dw = solve_triangular(wh["chols"][i], D.T, lower=True).T
                Dp = Dw - (Dw @ wh["Qs"][i]) @ wh["Qs"][i].T
                yd_s += Dp @ wh["yp_list"][i]
                dd_s += np.sum(Dp * Dp, axis=1)
            a_s = np.clip(yd_s / np.maximum(dd_s, 1e-12), 0.65, 1.35)
            c0_ls = yy_tot - 2.0 * a_s * yd_s + (a_s**2) * dd_s
            h0_lumspec_prof_freeA[nuis_idx] = float(np.min(c0_ls))
            h0_lumspec_lme_freeA[nuis_idx] = float(logsumexp(-0.5 * c0_ls) - np.log(n_g))

            nuis_idx += 1
            if nuis_idx % 6 == 0:
                print(f"  completed {nuis_idx}/{n_nuis} nuisance points (R={R_val:.0f}, vsini={vs_val:.0f}, RSS={peak_rss_mb():.0f} MB)", flush=True)

    # Indices for each nuisance regime
    idx_fix11500 = [k for k, (r, v) in enumerate(nuis_meta) if r == 11500.0 and v == 0.0][0]
    idx_nom = np.array([k for k, (r, v) in enumerate(nuis_meta) if v <= VSINI_NOM_MAX], dtype=np.intp)
    idx_cons = np.array([k for k, (r, v) in enumerate(nuis_meta) if v <= VSINI_CONS_MAX], dtype=np.intp)

    # Profiled dchi2 & lnLR = -0.5 * dchi2 (matched metallicity: zero metallicity bias)
    dchi2_fix11500_fixA = chi2_prof_fixA[idx_fix11500] - h0_matched_prof_fixA[idx_fix11500]
    dchi2_fix11500_freeA = chi2_prof_freeA[idx_fix11500] - h0_matched_prof_freeA[idx_fix11500]

    # Nominal physical broadening (R in [8500..12500], vsini in [0..10])
    dchi2_nom_prof = np.min(chi2_prof_freeA[idx_nom], axis=0) - np.min(h0_matched_prof_freeA[idx_nom])
    lnLR_nom_prof = -0.5 * dchi2_nom_prof
    lnLR_nom_marg = (
        logsumexp(lme_gamma_freeA[idx_nom], axis=0) - np.log(len(idx_nom))
        - (logsumexp(h0_matched_lme_freeA[idx_nom]) - np.log(len(idx_nom)))
    )
    # Also luminosity-specific baseline (H0 at feh=-0.21, twin at feh=-0.41)
    dchi2_nom_lumspec = np.min(chi2_prof_freeA[idx_nom], axis=0) - np.min(h0_lumspec_prof_freeA[idx_nom])
    lnLR_nom_lumspec = -0.5 * dchi2_nom_lumspec

    # Conservative unknown rotation (R in [8500..12500], vsini in [0..25])
    dchi2_cons_prof = np.min(chi2_prof_freeA[idx_cons], axis=0) - np.min(h0_matched_prof_freeA[idx_cons])
    lnLR_cons_prof = -0.5 * dchi2_cons_prof
    lnLR_cons_marg = (
        logsumexp(lme_gamma_freeA[idx_cons], axis=0) - np.log(len(idx_cons))
        - (logsumexp(h0_matched_lme_freeA[idx_cons]) - np.log(len(idx_cons)))
    )

    # Also shared-instrument-R check (compare twin and single at the SAME R_eff, profiling R_eff and independent vsini<=10)
    dchi2_sharedR_list = []
    for R_val in R_GRID:
        ix = [k for k, (r, v) in enumerate(nuis_meta) if r == R_val and v <= VSINI_NOM_MAX]
        dchi2_sharedR_list.append(np.min(chi2_prof_freeA[ix], axis=0) - np.min(h0_matched_prof_freeA[ix]))
    # Worst-case (most conservative) across R_eff
    dchi2_nom_sharedR_min = np.min(np.vstack(dchi2_sharedR_list), axis=0)

    out_cols = {
        "dchi2_fix11500_fixA": dchi2_fix11500_fixA,
        "lnLR_fix11500_fixA": -0.5 * dchi2_fix11500_fixA,
        "dchi2_fix11500_freeA": dchi2_fix11500_freeA,
        "lnLR_fix11500_freeA": -0.5 * dchi2_fix11500_freeA,
        "dchi2_nom_prof": dchi2_nom_prof,
        "lnLR_nom_prof": lnLR_nom_prof,
        "lnLR_nom_marg": lnLR_nom_marg,
        "lnLR_nom_lumspec": lnLR_nom_lumspec,
        "dchi2_nom_sharedR_min": dchi2_nom_sharedR_min,
        "dchi2_cons_rot25_prof": dchi2_cons_prof,
        "lnLR_cons_rot25_prof": lnLR_cons_prof,
        "lnLR_cons_rot25_marg": lnLR_cons_marg,
    }
    baselines = {
        "h0_matched_fix11500_fixA": float(h0_matched_prof_fixA[idx_fix11500]),
        "h0_matched_fix11500_freeA": float(h0_matched_prof_freeA[idx_fix11500]),
        "h0_matched_nom_min": float(np.min(h0_matched_prof_freeA[idx_nom])),
        "h0_lumspec_nom_min": float(np.min(h0_lumspec_prof_freeA[idx_nom])),
        "h0_matched_cons25_min": float(np.min(h0_matched_prof_freeA[idx_cons])),
        "h0_matched_vs_lumspec_dchi2": float(np.min(h0_matched_prof_freeA[idx_nom]) - np.min(h0_lumspec_prof_freeA[idx_nom])),
    }
    return {"cols": out_cols, "baselines": baselines}


# =============================================================================
# 5. Conditional Envelopes & Normalized Weighted Spectral LR
# =============================================================================

def compute_conditional_envelopes(corr_df: pd.DataFrame, full2d_df: pd.DataFrame) -> pd.DataFrame:
    """Compute conservative conditional spectral-only LR envelopes (max, median, min)
    and normalized conditional weighted spectral LR (uniform-e & 2D (e,w) measure)
    WITHOUT counting timing/geometry or SED as spectral evidence.
    """
    rows = []

    def summarize_subset(label: str, mass_label: str, sub: pd.DataFrame, lr_col: str, e_max_filter: float | None = None):
        if e_max_filter is not None:
            sub = sub[sub["e"] <= e_max_filter + 1e-9]
        if len(sub) == 0:
            return
        vals = sub[lr_col].to_numpy(dtype=np.float64)
        es = sub["e"].to_numpy(dtype=np.float64)
        # Weighting 1: Uniform over unique eccentricities in subset (each e gets equal weight)
        uniq_e = np.unique(es)
        w_unif_e = np.zeros_like(vals)
        for eu in uniq_e:
            m = es == eu
            w_unif_e[m] = 1.0 / (len(uniq_e) * np.sum(m))
        lnLR_w_unif_e = float(logsumexp(vals + np.log(w_unif_e)))

        # Weighting 2: 2D (e, omega) Euclidean measure within timing corridor:
        # corridor width d_omega(e) ~ min(pi, dt_tol / (P * e / pi)) -> proportional to 1 / max(e, 0.005)
        w_geom = np.zeros_like(vals)
        de_weights = {}
        if len(uniq_e) == 1:
            w_geom[:] = 1.0 / len(vals)
        else:
            # Trapezoidal de * (1 / max(e, 0.005))
            ue = np.sort(uniq_e)
            des = np.empty_like(ue)
            des[0] = 0.5 * (ue[1] - ue[0])
            des[-1] = 0.5 * (ue[-1] - ue[-2])
            for k in range(1, len(ue) - 1):
                des[k] = 0.5 * (ue[k + 1] - ue[k - 1])
            for k, eu in enumerate(ue):
                m = es == eu
                # Exact timing corridor width factor: dw ~ min(1.0, 0.006 / max(e, 1e-4))
                dw_fac = min(1.0, 0.006 / max(eu, 1e-4))
                w_geom[m] = (des[k] * dw_fac) / np.sum(m)
            w_geom /= np.sum(w_geom)
        lnLR_w_geom = float(logsumexp(vals + np.log(np.maximum(w_geom, 1e-300))))

        idx_max = int(np.argmax(vals))
        idx_min = int(np.argmin(vals))
        rows.append({
            "mass_set": mass_label,
            "condition": label,
            "metric": lr_col,
            "n_configs": int(len(sub)),
            "lnLR_max_cons": float(vals[idx_max]),
            "LR_max_cons": float(np.exp(vals[idx_max])),
            "worst_case_e": float(es[idx_max]),
            "worst_case_omega": float(sub["omega_deg"].iloc[idx_max]),
            "worst_case_dt_min": float(sub["dt_sec_min"].iloc[idx_max]),
            "lnLR_w_unif_e": lnLR_w_unif_e,
            "LR_w_unif_e": float(np.exp(lnLR_w_unif_e)),
            "lnLR_w_geom_2d": lnLR_w_geom,
            "LR_w_geom_2d": float(np.exp(lnLR_w_geom)),
            "lnLR_median": float(np.median(vals)),
            "LR_median": float(np.exp(np.median(vals))),
            "lnLR_min": float(vals[idx_min]),
            "LR_min": float(np.exp(vals[idx_min])),
        })

    mass_subsets = [
        ("0.227+0.227_lum_split", corr_df[corr_df["case_id"] == "M0227_q100_qL100"]),
        ("0.233+0.221_q095_qL090", corr_df[corr_df["case_id"] == "M0233_q095_qL090"]),
        ("0.323+0.323_canonical", corr_df[corr_df["case_id"] == "M0323_q100_qL100"]),
        ("0.323+0.307_q095_qL090", corr_df[corr_df["case_id"] == "M0323_q095_qL090"]),
        ("broad_phys_0.18_0.38", corr_df[corr_df["group"] != "stress_subphys"]),
        ("broad_phys_floor_0.18_q95", corr_df[corr_df["case_id"] == "M0180_q095_qL085"]),
        ("stress_subphys_0.15", corr_df[corr_df["case_id"] == "M0150_q100_qL100"]),
    ]

    for mlabel, msub in mass_subsets:
        for lr_col in ["lnLR_nom_prof", "lnLR_nom_marg", "lnLR_cons_rot25_prof", "lnLR_fix11500_fixA"]:
            # 1. Circular e=0
            summarize_subset("circular_e0", mlabel, msub[msub["e"] == 0.0], lr_col)
            # 2. Timing + Dual-Grazing feasible (|dt| <= 30 min & dual_graze_ok)
            summarize_subset("timing30m_AND_dual_graze", mlabel,
                             msub[(np.abs(msub["dt_sec_min"]) <= 30.0) & (msub["dual_graze_ok"])], lr_col)
            # 3. Timing-only |dt| <= 30 min (all e <= 0.90 and all e <= 0.95)
            summarize_subset("timing_only_30m_e_le_0.90", mlabel,
                             msub[np.abs(msub["dt_sec_min"]) <= 30.0], lr_col, e_max_filter=0.90)
            summarize_subset("timing_only_30m_e_le_0.95", mlabel,
                             msub[np.abs(msub["dt_sec_min"]) <= 30.0], lr_col, e_max_filter=0.95)
            # 4. Timing-only |dt| <= 60 min (all e <= 0.95)
            summarize_subset("timing_only_60m_e_le_0.95", mlabel,
                             msub[np.abs(msub["dt_sec_min"]) <= 60.0], lr_col, e_max_filter=0.95)
            # 5. Timing-only |dt| <= 240 min (where dense)
            if (np.abs(msub["dt_sec_min"]) > 60.0).any():
                summarize_subset("timing_only_240m_e_le_0.95", mlabel,
                                 msub[np.abs(msub["dt_sec_min"]) <= 240.0], lr_col, e_max_filter=0.95)

    # Unrestricted 2D (e, omega) summary (shows high-e off-corridor single-spectrum mimics!)
    for cid, mlabel in [
        ("M0227_q100_qL100", "0.227+0.227_lum_split"),
        ("M0323_q100_qL100", "0.323+0.323_canonical"),
        ("M0180_q100_qL100", "broad_phys_floor_0.18"),
    ]:
        fsub = full2d_df[full2d_df["case_id"] == cid]
        for lr_col in ["lnLR_nom_prof", "lnLR_cons_rot25_prof", "lnLR_fix11500_fixA"]:
            summarize_subset("unrestricted_all_e_omega", mlabel, fsub, lr_col)

    return pd.DataFrame(rows)


# =============================================================================
# 6. Sensitivity, Calibration Uncertainties, Ephemeris Draws, & Group Leave-Out
# =============================================================================

def run_sensitivity_and_leaveout(root: Path, data: dict, wh_nom: dict) -> pd.DataFrame:
    """Comprehensive sensitivity suite across covariance, calibration jitter, templates,
    rotation, continuum order, empirical line shape, ephemeris posterior draws, and
    19 visit-group + 6 yearly-group leave-out tests.
    """
    t_bjd = data["t_bjd"]
    # Key benchmark orbits to track across every sensitivity test
    benchmarks = [
        ("circ_0.227", 0.227, 0.227, 1.0, 0.0, 90.0, +1),
        ("circ_0.323", 0.323, 0.323, 1.0, 0.0, 90.0, +1),
        ("ecc0.30_w90_0.227", 0.227, 0.227, 1.0, 0.30, 90.0, +1),
        ("ecc0.70_w90_0.227", 0.227, 0.227, 1.0, 0.70, 90.0, +1),
        ("ecc0.90_w270_0.227", 0.227, 0.227, 1.0, 0.90, 270.0, +1),
        ("ecc0.95_w270_0.227", 0.227, 0.227, 1.0, 0.95, 270.0, +1),
        ("mimic_e0.60_w350_0.227", 0.227, 0.227, 1.0, 0.60, 350.0, +1),
    ]
    bm_dvs = {}
    for name, m1, m2, qL, e, w, s in benchmarks:
        dv1, dv2, _ = kr.kepler_component_velocities(t_bjd, m1, m2, e, w, sign=s)
        bm_dvs[name] = (dv1, dv2, qL)

    rows = []

    def eval_variant(cat: str, variant: str, eng: kr.GramGLSEngine,
                     free_alpha: bool = True, ep_idx: np.ndarray | None = None,
                     sigma_v_cal: float = 0.0, notes: str = ""):
        n_use = 24 if ep_idx is None else len(ep_idx)
        v0_mat = np.repeat(GAMMA_GRID[:, None], n_use, axis=1)
        if sigma_v_cal <= 0.0:
            c0s, a0s = eng.eval_batch(v0_mat, v0_mat, qL=0.0, ep_idx=ep_idx, free_alpha=free_alpha)
            i0 = int(np.argmin(c0s))
            c0, g0, a0 = float(c0s[i0]), float(GAMMA_GRID[i0]), float(a0s[i0])
        else:
            # Find best gamma first without jitter, then evaluate with jitter around best gamma
            c0s, a0s = eng.eval_batch(v0_mat, v0_mat, qL=0.0, ep_idx=ep_idx, free_alpha=False)
            g0 = float(GAMMA_GRID[int(np.argmin(c0s))])
            c0 = min(
                eng.eval_with_vcal_jitter(np.full(n_use, g), np.full(n_use, g), qL=0.0,
                                          sigma_v_cal=sigma_v_cal, ep_idx=ep_idx)
                for g in [g0 - 1.0, g0, g0 + 1.0]
            )
            a0 = 1.0

        rec = {"category": cat, "variant": variant, "n_ep": n_use, "gamma0_kms": g0, "alpha0": a0, "notes": notes}
        for name, (dv1, dv2, qL) in bm_dvs.items():
            d1 = dv1 if ep_idx is None else dv1[ep_idx]
            d2 = dv2 if ep_idx is None else dv2[ep_idx]
            if sigma_v_cal <= 0.0:
                v1_m = d1[None, :] + GAMMA_GRID[:, None]
                v2_m = d2[None, :] + GAMMA_GRID[:, None]
                cs, _ = eng.eval_batch(v1_m, v2_m, qL=qL, ep_idx=ep_idx, free_alpha=free_alpha)
                c1 = float(np.min(cs))
            else:
                c1 = min(
                    eng.eval_with_vcal_jitter(g + d1, g + d2, qL=qL,
                                              sigma_v_cal=sigma_v_cal, ep_idx=ep_idx)
                    for g in [g0 - 1.5, g0, g0 + 1.5]
                )
            dc = c1 - c0
            rec[f"lnLR_{name}"] = float(-0.5 * dc)
        rows.append(rec)

    # A. Baseline nominal template (feh=-0.41, R=11500, vsini=0) & covariance variants
    tw_nom, tf_nom = kr.build_rvs_template(
        data["wl_hi"], data["fl_3500_m05"], data["fl_3500_m00"], feh=-0.41, R_eff=11500.0, vsini_kms=0.0
    )
    eng_nom = kr.GramGLSEngine(wh_nom, tw_nom, tf_nom)
    eval_variant("covariance", "cov_nom_R11500_freeA", eng_nom, free_alpha=True, notes="Two-comp empirical pixel cov")
    eval_variant("covariance", "cov_nom_R11500_fixA", eng_nom, free_alpha=False, notes="Fixed alpha=1")

    # Wavelength zero-point calibration jitter (sigma_v_cal = 1.0, 2.5 km/s)
    for sv in (1.0, 2.5):
        eval_variant("calibration", f"vcal_jitter_{sv:.1f}kms", eng_nom, free_alpha=False,
                     sigma_v_cal=sv, notes=f"Per-epoch RV zero-point jitter {sv} km/s")

    # High-correlation conservative covariance
    wh_hi = kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="hi_corr", poly_deg=1)
    eng_hi = kr.GramGLSEngine(wh_hi, tw_nom, tf_nom)
    eval_variant("covariance", "cov_hi_corr_R11500_freeA", eng_hi, free_alpha=True, notes="Upper-quartile pixel cov")
    del eng_hi, wh_hi; gc.collect()

    # Diagonal + g_cal=1.455 (rvs211 traceability)
    wh_diag = kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="diag", poly_deg=1)
    eng_diag = kr.GramGLSEngine(wh_diag, tw_nom, tf_nom)
    eval_variant("covariance", "cov_diag_gcal1.455_freeA", eng_diag, free_alpha=True, notes="rvs211 diagonal+g_cal")
    del eng_diag, wh_diag; gc.collect()

    # Quadratic per-epoch continuum (poly_deg=2)
    wh_p2 = kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="nom", poly_deg=2)
    eng_p2 = kr.GramGLSEngine(wh_p2, tw_nom, tf_nom)
    eval_variant("continuum", "poly_deg2_cov_nom", eng_p2, free_alpha=True, notes="Per-epoch quadratic continuum")
    del eng_p2, wh_p2; gc.collect()

    # B. Template, Metallicity, Cooler 3310K CaII/Cool scaling, & Empirical Mean-Spectrum Template
    for tlabel, kwargs, fa in [
        ("tpl_feh_m050", dict(feh=-0.50, R_eff=11500.0, vsini_kms=0.0), True),
        ("tpl_feh_m021", dict(feh=-0.21, R_eff=11500.0, vsini_kms=0.0), True),
        ("tpl_feh_000", dict(feh=0.00, R_eff=11500.0, vsini_kms=0.0), True),
        ("tpl_cooler3310_caii0.85_cool1.15_fixA", dict(feh=-0.41, R_eff=11500.0, vsini_kms=0.0, caii_scale=0.85, cool_scale=1.15), False),
        ("tpl_cooler3310_caii0.85_cool1.15_freeA", dict(feh=-0.41, R_eff=11500.0, vsini_kms=0.0, caii_scale=0.85, cool_scale=1.15), True),
        ("tpl_cooler3310_caii0.75_cool1.20_freeA", dict(feh=-0.41, R_eff=11500.0, vsini_kms=0.0, caii_scale=0.75, cool_scale=1.20), True),
        ("tpl_unflattened", dict(feh=-0.41, R_eff=11500.0, vsini_kms=0.0, flatten=False), True),
        ("tpl_no_pixel_boxcar", dict(feh=-0.41, R_eff=11500.0, vsini_kms=0.0, pixel_bin_nm=0.0), True),
    ]:
        tw_t, tf_t = kr.build_rvs_template(data["wl_hi"], data["fl_3500_m05"], data["fl_3500_m00"], **kwargs)
        eng_t = kr.GramGLSEngine(wh_nom, tw_t, tf_t)
        eval_variant("template", tlabel, eng_t, free_alpha=fa, notes="Template sensitivity")
        del eng_t; gc.collect()

    # Out-of-sample smooth noiseless empirical Ca II Pseudo-Voigt template (zero PHOENIX assumption,
    # zero in-sample reuse, zero template-noise averaging bias!):
    # Fit 6 smooth parameters to the 7 near-conjunction epochs (|x2p| <= 0.40) with physical instrumental
    # width floor sig >= 0.035 nm (matching Gaia RVS R=11500 + pixel bin), evaluate strictly on 17 held-out epochs!
    x2p_arr = data["ep_meta"]["x2p"].to_numpy()
    m_conj = np.abs(x2p_arr) <= 0.40
    idx_heldout = np.flatnonzero(~m_conj)
    W_c = np.where(np.isfinite(data["F"][m_conj]), (1.0 / data["sig_emp"][m_conj] ** 2)[:, None], 0.0)
    fl_c = np.sum(np.where(np.isfinite(data["F"][m_conj]), data["F"][m_conj] * W_c, 0.0), axis=0) / np.maximum(np.sum(W_c, axis=0), 1e-12)
    er_c = 1.0 / np.sqrt(np.maximum(np.sum(W_c, axis=0), 1e-12))
    wl_m = data["wl"]
    good_c = np.isfinite(fl_c) & (wl_m >= kr.WL_MIN_FIT) & (wl_m <= kr.WL_MAX_FIT)
    w_rest = wl_m[good_c] / (1.0 + data["v0_gaia"] / kr.C_KMS)
    f_rest = fl_c[good_c]
    e_rest = er_c[good_c]

    def pvoigt_tpl(w_arr, p):
        d1, d2, d3, sig, gam, eta = p
        mod = np.ones_like(w_arr)
        for d, w0 in zip((d1, d2, d3), kr.CAII_VAC_NM):
            dx = w_arr - w0
            g = np.exp(-0.5 * (dx / sig) ** 2)
            l = 1.0 / (1.0 + (dx / gam) ** 2)
            mod -= d * ((1.0 - eta) * g + eta * l)
        return mod

    def pv_loss(p):
        d1, d2, d3, sig, gam, eta = p
        if min(d1, d2, d3) < 0.08 or max(d1, d2, d3) > 0.90 or sig < 0.035 or sig > 0.15 or gam < 0.035 or gam > 0.30 or eta < 0.0 or eta > 1.0:
            return 1e9
        return float(np.sum(((f_rest - pvoigt_tpl(w_rest, p)) / e_rest) ** 2))

    pv_res = minimize(pv_loss, [0.40, 0.55, 0.50, 0.045, 0.09, 0.4], method="Nelder-Mead", options={"maxiter": 3000})
    w_pv = np.linspace(838.0, 878.0, 8001)
    t_pv = pvoigt_tpl(w_pv, pv_res.x)
    eng_emp = kr.GramGLSEngine(wh_nom, w_pv, t_pv)
    eval_variant("template", "empirical_pvoigt_conj_out_of_sample_n17", eng_emp, free_alpha=True,
                 ep_idx=idx_heldout,
                 notes=f"Out-of-sample smooth empirical CaII Voigt from 7 conj epochs (sig={pv_res.x[3]:.3f}nm) on 17 held-out")
    del eng_emp; gc.collect()

    # Luminosity-specific distinct component templates for q=0.95 (star1 cooler 3330K caii=0.90, star2 3290K caii=0.80)
    tw_c1, tf_c1 = kr.build_rvs_template(
        data["wl_hi"], data["fl_3500_m05"], data["fl_3500_m00"],
        feh=-0.41, R_eff=11500.0, vsini_kms=0.0, caii_scale=0.90, cool_scale=1.10
    )
    tw_c2, tf_c2 = kr.build_rvs_template(
        data["wl_hi"], data["fl_3500_m05"], data["fl_3500_m00"],
        feh=-0.41, R_eff=11500.0, vsini_kms=0.0, caii_scale=0.80, cool_scale=1.18
    )
    eng_dist = kr.GramGLSEngine(wh_nom, tw_c1, tf_c1, tw2=tw_c2, tf2=tf_c2)
    eval_variant("template", "distinct_cooler_components_q095_freeA", eng_dist, free_alpha=True,
                 notes="Distinct cooler M4V component templates (caii=0.90/0.80, cool=1.10/1.18)")
    del eng_dist; gc.collect()

    # C. Resolution & Unknown Rotation Slices
    for R_val, vs_val in [
        (8500.0, 0.0), (10000.0, 0.0), (12500.0, 0.0),
        (11500.0, 5.0), (11500.0, 10.0), (11500.0, 15.0), (11500.0, 20.0), (11500.0, 25.0), (11500.0, 30.0),
        (8500.0, 20.0), (8500.0, 30.0),
    ]:
        tw_r, tf_r = kr.build_rvs_template(
            data["wl_hi"], data["fl_3500_m05"], data["fl_3500_m00"],
            feh=-0.41, R_eff=R_val, vsini_kms=vs_val
        )
        eng_r = kr.GramGLSEngine(wh_nom, tw_r, tf_r)
        eval_variant("broadening", f"R{int(R_val)}_vsini{int(vs_val)}", eng_r, free_alpha=True,
                     notes=f"R_eff={R_val:.0f}, vsini={vs_val:.0f} km/s")
        del eng_r; gc.collect()

    # D. Quality Subsets & Epoch-Group Leave-Out (at R=11500, vsini=0 AND R=8500, vsini=0!)
    meta = data["ep_meta"]
    for slabel, smask in [
        ("subset_ccds_ge_2_n23", (meta["combined_ccds"] >= 2).to_numpy()),
        ("subset_sig_lt_0.55_n15", data["sig_emp"] < 0.55),
        ("subset_gaia_invalid_n17", (~meta["valid"]).to_numpy()),
        ("subset_gaia_clean_n6", meta["clean"].to_numpy()),
    ]:
        eval_variant("subset", slabel, eng_nom, free_alpha=True, ep_idx=np.flatnonzero(smask), notes="Epoch quality subset")

    # 19 same-day visit groups leave-out
    vg = data["visit_group"]
    for g in np.unique(vg):
        keep = np.flatnonzero(vg != g)
        dropped = np.flatnonzero(vg == g).tolist()
        eval_variant("leave_visit_group", f"drop_visit_{g:02d}_ep{dropped}", eng_nom, free_alpha=True,
                     ep_idx=keep, notes=f"Leave out same-day visit group {g} (epochs {dropped})")

    # 6 yearly/seasonal groups leave-out
    yg = data["year_group"]
    for y in np.unique(yg):
        keep = np.flatnonzero(yg != y)
        dropped = np.flatnonzero(yg == y).tolist()
        eval_variant("leave_year_group", f"drop_year_{y}_n{len(dropped)}", eng_nom, free_alpha=True,
                     ep_idx=keep, notes=f"Leave out year {y} (epochs {dropped})")

    # E. Ephemeris Posterior Draw Propagation (physical/circular_draws.csv & speed_draws.csv)
    phys_dir = root / "astra-exoplanets" / "habitable-zone" / "reports" / "epic211904757" / "physical"
    for dname in ("circular_draws.csv", "speed_draws.csv"):
        draws = pd.read_csv(phys_dir / dname)
        idx_64 = np.linspace(0, len(draws) - 1, 64, dtype=int)
        # Check dispersion of lnLR across 64 posterior (T0, P) draws at e=0, e=0.70 w=90, e=0.90 w=270!
        v0_mat = np.repeat(GAMMA_GRID[:, None], 24, axis=1)
        c0_ref = float(np.min(eng_nom.eval_batch(v0_mat, v0_mat, qL=0.0, free_alpha=True)[0]))
        ephem_stats = {}
        for bm_key, e_val, w_val in [("circ_0.227", 0.0, 90.0), ("ecc0.70_w90_0.227", 0.70, 90.0), ("ecc0.90_w270_0.227", 0.90, 270.0)]:
            lnlrs = []
            for di in idx_64:
                t0_d = kr.BJD_OFFSET + float(draws["epoch"].iloc[di])
                p2_d = 2.0 * float(draws["period"].iloc[di])
                dv1, dv2, _ = kr.kepler_component_velocities(t_bjd, 0.227, 0.227, e_val, w_val, sign=+1, t0_bjd=t0_d, p_bin=p2_d)
                v1_m = dv1[None, :] + GAMMA_GRID[:, None]
                v2_m = dv2[None, :] + GAMMA_GRID[:, None]
                c1 = float(np.min(eng_nom.eval_batch(v1_m, v2_m, qL=1.0, free_alpha=True)[0]))
                lnlrs.append(-0.5 * (c1 - c0_ref))
            lnlrs = np.array(lnlrs)
            ephem_stats[bm_key] = (float(np.mean(lnlrs)), float(np.std(lnlrs, ddof=1)), float(np.min(lnlrs)), float(np.max(lnlrs)))
        rows.append({
            "category": "ephemeris_draws",
            "variant": f"{dname.replace('.csv','')}_64draws_sd",
            "n_ep": 24,
            "gamma0_kms": -60.5,
            "alpha0": 1.0,
            "lnLR_circ_0.227": ephem_stats["circ_0.227"][1],
            "lnLR_ecc0.70_w90_0.227": ephem_stats["ecc0.70_w90_0.227"][1],
            "lnLR_ecc0.90_w270_0.227": ephem_stats["ecc0.90_w270_0.227"][1],
            "notes": f"SD of lnLR across 64 draws: circ_rng=[{ephem_stats['circ_0.227'][2]:.3f},{ephem_stats['circ_0.227'][3]:.3f}], "
                     f"e0.70_rng=[{ephem_stats['ecc0.70_w90_0.227'][2]:.3f},{ephem_stats['ecc0.70_w90_0.227'][3]:.3f}], "
                     f"e0.90_rng=[{ephem_stats['ecc0.90_w270_0.227'][2]:.3f},{ephem_stats['ecc0.90_w270_0.227'][3]:.3f}]",
        })

    del eng_nom; gc.collect()
    return pd.DataFrame(rows)


# =============================================================================
# 7. Correlated-Residual Circular-Shift Injections & Null Controls
# =============================================================================

def run_injections_and_nulls(data: dict, wh_nom: dict, n_null: int = 100, n_inj: int = 50) -> tuple[pd.DataFrame, dict]:
    """Empirical correlated-residual Monte Carlo controls using circularly shifted
    actual 24-epoch residuals evaluated through the EXACT full-covariance GLS likelihood.
    """
    rng = np.random.default_rng(RNG_SEED)
    t_bjd = data["t_bjd"]
    gamma_true = -60.5

    tw, tf = kr.build_rvs_template(
        data["wl_hi"], data["fl_3500_m05"], data["fl_3500_m00"],
        feh=-0.41, R_eff=11500.0, vsini_kms=0.0
    )

    # Extract actual per-epoch residuals around constant-RV template + linear continuum
    ep_res = []
    for i in range(24):
        w_i = wh_nom["w_list"][i]
        t0 = np.interp(w_i / (1.0 + gamma_true / kr.C_KMS), tw, tf)
        y = data["F"][i, data["masks"][i]] - (t0 - 1.0)
        x = (w_i - 858.0) / 10.0
        X = np.column_stack([np.ones_like(x), x])
        coef, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
        ep_res.append(y - X @ coef)

    # Precompute projected whitened templates on a velocity grid for fast exact MC!
    # Wait: for each MC trial, yp_sim changes while Dp stays FIXED!
    # So we only need Dp_bank[i] (shape nv x n_i) and G_bank[i] (nv x nv) ONCE!
    # Then for each trial, b_sim[i] = Dp_bank[i] @ yp_sim[i] (24 tiny matrix-vector multiplies!).
    v_grid = np.arange(-200.0, 80.5, 1.0, dtype=np.float64)
    nv = len(v_grid)
    v_min = float(v_grid[0])
    dv_g = 1.0
    Dp_bank = []
    G_diag_ep = []
    for i in range(24):
        w_i = wh_nom["w_list"][i]
        ws = w_i[None, :] / (1.0 + v_grid[:, None] / kr.C_KMS)
        D = np.interp(ws, tw, tf) - 1.0
        Dw = solve_triangular(wh_nom["chols"][i], D.T, lower=True).T
        Dp = Dw - (Dw @ wh_nom["Qs"][i]) @ wh_nom["Qs"][i].T
        Dp_bank.append(Dp)
        G_diag_ep.append(Dp @ Dp.T)
    G_arr = np.asarray(G_diag_ep, dtype=np.float64)  # (24, nv, nv)

    # Observed data projection for direct comparison on the same grid
    b_obs = np.array([Dp_bank[i] @ wh_nom["yp_list"][i] for i in range(24)], dtype=np.float64)
    yy_obs = float(np.sum(wh_nom["yy_arr"]))

    g_mc = np.linspace(-66.0, -55.0, 23)  # 0.5 km/s
    idx_ep = np.arange(24, dtype=np.intp)[None, :]

    def eval_lnLR_from_b(b_mat: np.ndarray, yy_tot: float, dv1: np.ndarray, dv2: np.ndarray, qL: float = 1.0) -> float:
        def interp1(v):
            f = np.clip((v - v_min) / dv_g, 0.0, nv - 1.000001)
            i0 = np.floor(f).astype(np.intp)
            t = f - i0
            return (1.0 - t) * b_mat[idx_ep, i0] + t * b_mat[idx_ep, i0 + 1]

        def interp2(v1, v2):
            f1 = np.clip((v1 - v_min) / dv_g, 0.0, nv - 1.000001)
            f2 = np.clip((v2 - v_min) / dv_g, 0.0, nv - 1.000001)
            i1 = np.floor(f1).astype(np.intp)
            i2 = np.floor(f2).astype(np.intp)
            t1 = f1 - i1; t2 = f2 - i2
            return (
                (1 - t1) * (1 - t2) * G_arr[idx_ep, i1, i2]
                + (1 - t1) * t2 * G_arr[idx_ep, i1, i2 + 1]
                + t1 * (1 - t2) * G_arr[idx_ep, i1 + 1, i2]
                + t1 * t2 * G_arr[idx_ep, i1 + 1, i2 + 1]
            )

        # Single star H0
        v0 = np.repeat(g_mc[:, None], 24, axis=1)
        yd0 = np.sum(interp1(v0), axis=1)
        dd0 = np.sum(interp2(v0, v0), axis=1)
        a0 = np.clip(yd0 / np.maximum(dd0, 1e-12), 0.65, 1.35)
        c0 = float(np.min(yy_tot - 2.0 * a0 * yd0 + (a0**2) * dd0))

        # Binary H1
        f1 = 1.0 / (1.0 + qL)
        f2 = qL / (1.0 + qL)
        v1 = dv1[None, :] + g_mc[:, None]
        v2 = dv2[None, :] + g_mc[:, None]
        yd1 = np.sum(f1 * interp1(v1) + f2 * interp1(v2), axis=1)
        dd1 = np.sum((f1**2) * interp2(v1, v1) + (f2**2) * interp2(v2, v2) + 2.0 * f1 * f2 * interp2(v1, v2), axis=1)
        a1 = np.clip(yd1 / np.maximum(dd1, 1e-12), 0.65, 1.35)
        c1 = float(np.min(yy_tot - 2.0 * a1 * yd1 + (a1**2) * dd1))
        return float(-0.5 * (c1 - c0))

    def make_sim_b(dv1_inj: np.ndarray, dv2_inj: np.ndarray, qL_inj: float) -> tuple[np.ndarray, float]:
        f1 = 1.0 / (1.0 + qL_inj)
        f2 = qL_inj / (1.0 + qL_inj)
        b_sim = np.empty((24, nv), dtype=np.float64)
        yy_tot = 0.0
        for i in range(24):
            w_i = wh_nom["w_list"][i]
            r = np.roll(ep_res[i], int(rng.integers(0, len(ep_res[i]))))
            if rng.random() < 0.5:
                r = r[::-1]
            t1 = np.interp(w_i / (1.0 + (gamma_true + dv1_inj[i]) / kr.C_KMS), tw, tf)
            if qL_inj > 0.0:
                t2 = np.interp(w_i / (1.0 + (gamma_true + dv2_inj[i]) / kr.C_KMS), tw, tf)
                m_i = f1 * t1 + f2 * t2
            else:
                m_i = t1
            y_sim = m_i + r
            yw = solve_triangular(wh_nom["chols"][i], y_sim, lower=True)
            yp = yw - wh_nom["Qs"][i] @ (wh_nom["Qs"][i].T @ yw)
            b_sim[i] = Dp_bank[i] @ yp
            yy_tot += float(np.dot(yp, yp))
        return b_sim, yy_tot

    test_cases = [
        ("circ_0.227_q1", 0.227, 0.227, 1.0, 0.0, 90.0),
        ("circ_0.323_q1", 0.323, 0.323, 1.0, 0.0, 90.0),
        ("ecc0.30_w90_0.227", 0.227, 0.227, 1.0, 0.30, 90.0),
        ("ecc0.70_w90_0.227", 0.227, 0.227, 1.0, 0.70, 90.0),
        ("ecc0.90_w270_0.227", 0.227, 0.227, 1.0, 0.90, 270.0),
        ("ecc0.95_w270_0.227", 0.227, 0.227, 1.0, 0.95, 270.0),
        ("mimic_e0.60_w350_0.227", 0.227, 0.227, 1.0, 0.60, 350.0),
    ]
    tc_dvs = {}
    obs_lnlrs = {}
    for name, m1, m2, qL, e, w in test_cases:
        dv1, dv2, _ = kr.kepler_component_velocities(t_bjd, m1, m2, e, w, sign=+1)
        tc_dvs[name] = (dv1, dv2, qL)
        obs_lnlrs[name] = eval_lnLR_from_b(b_obs, yy_obs, dv1, dv2, qL)

    # 1. Null controls (n_null trials): measure g_emp (SB1 2P dchi2) AND null lnLR for every test case!
    x2p = data["ep_meta"]["x2p"].to_numpy()
    K_sb1 = np.linspace(-25.0, 25.0, 51)
    null_sb1_dc = []
    null_lnlrs = {name: [] for name, *_ in test_cases}
    zeros = np.zeros(24, dtype=np.float64)

    for _ in range(n_null):
        b_sim, yy_sim = make_sim_b(zeros, zeros, 0.0)
        # SB1 2P g_emp check
        c_k = []
        v0 = np.repeat(g_mc[:, None], 24, axis=1)
        for K in K_sb1:
            vk = g_mc[:, None] + K * x2p[None, :]
            f = np.clip((vk - v_min) / dv_g, 0.0, nv - 1.000001)
            i0 = np.floor(f).astype(np.intp); t = f - i0
            yd = np.sum((1 - t) * b_sim[idx_ep, i0] + t * b_sim[idx_ep, i0 + 1], axis=1)
            dd = np.sum(
                (1 - t) * (1 - t) * G_arr[idx_ep, i0, i0]
                + 2 * (1 - t) * t * G_arr[idx_ep, i0, i0 + 1]
                + t * t * G_arr[idx_ep, i0 + 1, i0 + 1],
                axis=1,
            )
            c_k.append(float(np.min(yy_sim - 2.0 * yd + dd)))
        c_k = np.array(c_k)
        k0_i = int(np.argmin(np.abs(K_sb1)))
        null_sb1_dc.append(float(c_k[k0_i] - np.min(c_k)))

        for name, (dv1, dv2, qL) in tc_dvs.items():
            null_lnlrs[name].append(eval_lnLR_from_b(b_sim, yy_sim, dv1, dv2, qL))

    g_emp_gls = float(np.mean(null_sb1_dc))

    # 2. Injected binary controls (n_inj trials each)
    mc_rows = []
    raw_dist = {"null": {}, "inj": {}, "obs": obs_lnlrs}
    for name, m1, m2, qL, e, w in test_cases:
        dv1, dv2, _ = tc_dvs[name]
        inj_vals = []
        for _ in range(n_inj):
            b_sim, yy_sim = make_sim_b(dv1, dv2, qL)
            inj_vals.append(eval_lnLR_from_b(b_sim, yy_sim, dv1, dv2, qL))
        nv_arr = np.array(null_lnlrs[name])
        iv_arr = np.array(inj_vals)
        obs_v = obs_lnlrs[name]
        raw_dist["null"][name] = nv_arr.tolist()
        raw_dist["inj"][name] = iv_arr.tolist()
        # Empirical separation (z_sep) of observed lnLR below injected binary distribution
        z_vs_inj = float((np.mean(iv_arr) - obs_v) / max(np.std(iv_arr, ddof=1), 1e-6))
        p_inj_le_obs = float(np.mean(iv_arr <= obs_v))
        p_null_le_obs = float(np.mean(nv_arr <= obs_v))
        mc_rows.append({
            "case": name, "M1_msun": m1, "e": e, "omega_deg": w,
            "dt_sec_min": float(kr.deltat_sec_days(e, w) * 1440.0),
            "obs_lnLR_R11500": obs_v,
            "null_lnLR_mean": float(np.mean(nv_arr)),
            "null_lnLR_sd": float(np.std(nv_arr, ddof=1)),
            "null_lnLR_q05": float(np.percentile(nv_arr, 5)),
            "null_lnLR_q95": float(np.percentile(nv_arr, 95)),
            "inj_lnLR_mean": float(np.mean(iv_arr)),
            "inj_lnLR_sd": float(np.std(iv_arr, ddof=1)),
            "inj_lnLR_q05": float(np.percentile(iv_arr, 5)),
            "inj_lnLR_min": float(np.min(iv_arr)),
            "z_obs_below_inj": z_vs_inj,
            "frac_inj_le_obs": p_inj_le_obs,
            "frac_null_le_obs": p_null_le_obs,
            "n_null": n_null,
            "n_inj": n_inj,
        })

    del Dp_bank, G_arr; gc.collect()
    return pd.DataFrame(mc_rows), {"g_emp_gls_sb1_2P": g_emp_gls, "raw_dist": raw_dist}


# =============================================================================
# 8. Evaluate Spectral-Only LR on Actual TRICERATOPS validation/twins Draws
# =============================================================================

def eval_triceratops_draws_spectral(data: dict, wh_nom: dict, prim_draws: pd.DataFrame) -> dict:
    """Evaluate exact spectral-only lnLR on the actual top 1600 TRICERATOPS EBx2P draws
    (primary_draws.csv.gz), separating all draws vs timing-filtered draws, WITHOUT
    multiplying TRICERATOPS lnZ by spectral LR.
    """
    t_bjd = data["t_bjd"]
    n_d = len(prim_draws)
    # Note: in TRICERATOPS primary_draws, M1 = 0.323 Msun (canonical host), masses = M2 = q*M1,
    # fluxratios = f2 / (f1 + f2) -> qL = f2/f1 = fr / (1 - fr).
    # Two angle conventions tested in src/epic211_eclipse.py: omega = argps ('prior') and 90 - argps ('model').
    M1_tr = 0.323
    M2_tr = prim_draws["masses"].to_numpy(dtype=np.float64)
    es = prim_draws["eccs"].to_numpy(dtype=np.float64)
    argps = prim_draws["argps"].to_numpy(dtype=np.float64)
    frs = prim_draws["fluxratios"].to_numpy(dtype=np.float64)
    qLs = frs / np.maximum(1.0 - frs, 1e-6)
    lnL_tr = prim_draws["lnL_twin"].to_numpy(dtype=np.float64)
    w_tr = np.exp(lnL_tr - logsumexp(lnL_tr))  # Normalized weights summing to 1!

    # Evaluate at nominal R=11500 & R=8500 (vsini=0, free alpha) for both angle conventions
    out = {}
    tw11, tf11 = kr.build_rvs_template(data["wl_hi"], data["fl_3500_m05"], data["fl_3500_m00"], feh=-0.41, R_eff=11500.0, vsini_kms=0.0)
    eng11 = kr.GramGLSEngine(wh_nom, tw11, tf11)
    v0_m = np.repeat(GAMMA_GRID[:, None], 24, axis=1)
    c0_11 = float(np.min(eng11.eval_batch(v0_m, v0_m, qL=0.0, free_alpha=True)[0]))

    for conv_name, w_arr, off_col in [
        ("model_90_minus_argp", 90.0 - argps, "offset_model"),
        ("prior_argp", argps, "offset_prior"),
    ]:
        lnlrs = np.empty(n_d, dtype=np.float64)
        for k in range(n_d):
            dv1, dv2, _ = kr.kepler_component_velocities(
                t_bjd, M1_tr, float(M2_tr[k]), float(es[k]), float(w_arr[k]), sign=+1, anchor_midpoint=False
            )
            v1_m = dv1[None, :] + GAMMA_GRID[:, None]
            v2_m = dv2[None, :] + GAMMA_GRID[:, None]
            c1 = float(np.min(eng11.eval_batch(v1_m, v2_m, qL=float(qLs[k]), free_alpha=True)[0]))
            lnlrs[k] = -0.5 * (c1 - c0_11)

        offs_min = np.abs(prim_draws[off_col].to_numpy(dtype=np.float64)) * 1440.0
        # Weighted conditional spectral LR across ALL top draws (mostly off-timing high-e!)
        lnLR_all_w = float(logsumexp(lnlrs + np.log(np.maximum(w_tr, 1e-300))))
        # Subset with |dt_sec| <= 60 min and <= 240 min
        m60 = offs_min <= 60.0
        m240 = offs_min <= 240.0
        out[conv_name] = {
            "n_total": int(n_d),
            "frac_all_with_lnLR_gt_neg1": float(np.mean(lnlrs > -1.0)),
            "all_draws_lnLR_w_mean": lnLR_all_w,
            "all_draws_LR_w_mean": float(np.exp(lnLR_all_w)),
            "all_draws_lnLR_median": float(np.median(lnlrs)),
            "all_draws_lnLR_max": float(np.max(lnlrs)),
            "all_draws_dt_median_days": float(np.median(offs_min) / 1440.0),
            "n_within_60m": int(np.sum(m60)),
            "within_60m_lnLR_max": float(np.max(lnlrs[m60])) if np.any(m60) else None,
            "within_60m_lnLR_median": float(np.median(lnlrs[m60])) if np.any(m60) else None,
            "n_within_240m": int(np.sum(m240)),
            "within_240m_lnLR_max": float(np.max(lnlrs[m240])) if np.any(m240) else None,
            "within_240m_lnLR_median": float(np.median(lnlrs[m240])) if np.any(m240) else None,
        }
        if conv_name == "model_90_minus_argp":
            out["model_draw_lnlrs_sample"] = lnlrs[:50].tolist()
    del eng11; gc.collect()
    return out


# =============================================================================
# 9. Diagnostic Figures
# =============================================================================

def make_figures(full2d_df: pd.DataFrame, corr_df: pd.DataFrame, sens_df: pd.DataFrame,
                 mc_df: pd.DataFrame, mc_meta: dict, prim_draws: pd.DataFrame):
    plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.25})

    # --- Figure 1: Full 2D (e, omega) spectral-only lnLR map + timing contours + TRICERATOPS draws ---
    f227 = full2d_df[full2d_df["case_id"] == "M0227_q100_qL100"].copy()
    es_u = np.sort(f227["e"].unique())
    es_pos = es_u[es_u > 0]
    ws_u = np.sort(f227[f227["e"] > 0]["omega_deg"].unique())
    Z = np.zeros((len(es_pos), len(ws_u)))
    DT = np.zeros_like(Z)
    e0_val = float(f227[f227["e"] == 0.0]["lnLR_nom_prof"].iloc[0])
    for i, ev in enumerate(es_pos):
        sub = f227[f227["e"] == ev].sort_values("omega_deg")
        Z[i] = sub["lnLR_nom_prof"].to_numpy()
        DT[i] = sub["abs_dt_sec_days"].to_numpy()

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.6), gridspec_kw={"width_ratios": [1.25, 1.0]})
    ax = axes[0]
    im = ax.pcolormesh(ws_u, es_pos, Z, shading="auto", cmap="RdYlBu", vmin=-10.0, vmax=2.0)
    cbar = fig.colorbar(im, ax=ax, label=r"Spectral-only $\ln\mathrm{LR}_{\mathrm{spec}}$ (nominal profiled)")
    # Overlay exact timing offset contours
    cs = ax.contour(ws_u, es_pos, DT, levels=[60.0 / 1440.0, 1.0, 5.0, 15.0],
                    colors=["black", "white", "white", "white"],
                    linestyles=["-", "--", ":", "-."], linewidths=[1.5, 1.0, 0.9, 0.8])
    ax.clabel(cs, fmt={60.0 / 1440.0: "60m", 1.0: "1d", 5.0: "5d", 15.0: "15d"}, fontsize=7.5)
    # Overlay top 100 TRICERATOPS EBx2P draws (model angle = (90 - argp) % 360)
    top_tr = prim_draws.nlargest(120, "lnL_twin")
    ax.scatter((90.0 - top_tr["argps"]) % 360.0, top_tr["eccs"], s=14, facecolors="none",
               edgecolors="lime", linewidths=0.9, label="TRICERATOPS top EBx2P draws")
    ax.axvline(90.0, color="cyan", lw=1.0, ls="--", alpha=0.85, label=r"Exact $\Delta t_{\rm sec}=0$ ($\omega=90^\circ,270^\circ$)")
    ax.axvline(270.0, color="cyan", lw=1.0, ls="--", alpha=0.85)
    ax.set_xlabel(r"Argument of periastron $\omega$ (deg)")
    ax.set_ylabel(r"Eccentricity $e$")
    ax.set_title(r"Unrestricted 2D Spectral-Only $\ln\mathrm{LR}_{\rm spec}$ ($0.227+0.227\,M_\odot$)")
    ax.legend(loc="lower left", fontsize=7.5, framealpha=0.85)

    # Panel B: Timing offset vs spectral lnLR scatter showing WHY off-corridor mimics fail timing
    ax2 = axes[1]
    sc = ax2.scatter(
        np.maximum(f227["abs_dt_sec_days"] * 1440.0, 0.5),
        f227["lnLR_nom_prof"],
        c=f227["e"], cmap="viridis", s=14, alpha=0.75,
    )
    fig.colorbar(sc, ax=ax2, label="Eccentricity $e$")
    ax2.axvline(30.0, color="crimson", lw=1.4, ls="--", label=r"K2 $3\sigma$ odd-even bound ($\sim 30$ min)")
    ax2.axvline(60.0, color="darkorange", lw=1.2, ls=":", label="60 min timing window")
    ax2.axhline(0.0, color="black", lw=0.9, ls="-")
    ax2.axhline(e0_val, color="navy", lw=1.0, ls="-.", label=f"Circular $e=0$ ($\\ln\\mathrm{{LR}}={e0_val:.2f}$)")
    ax2.set_xscale("log")
    ax2.set_xlabel(r"$|\Delta t_{\rm sec}(e,\omega)|$ (minutes, log scale)")
    ax2.set_ylabel(r"Spectral-only $\ln\mathrm{LR}_{\rm spec}$ (nominal profiled)")
    ax2.set_title(r"High-$e$ Single-Spectrum Mimics Require Multi-Day Offsets")
    ax2.set_xlim(0.4, 5e4)
    ax2.legend(loc="lower right", fontsize=7.5)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_eccentric_2d_map.png", dpi=150)
    plt.close(fig)

    # --- Figure 2: Timing-Consistent Corridor Envelopes vs Eccentricity ---
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.5), sharey=True)
    for ax, metric, title in [
        (axes[0], "lnLR_nom_prof", r"Nominal Broadening ($R\in[8.5,12.5]$k, $v\sin i \leq 10$ km/s)"),
        (axes[1], "lnLR_cons_rot25_prof", r"Conservative Unknown Rotation ($v\sin i \leq 25$ km/s)"),
    ]:
        # Plot upper envelope (least disfavored across sign & branch within |dt| <= 30 min) vs e
        for cid, label, col, ls in [
            ("M0180_q095_qL085", r"Broad floor $0.18\,M_\odot, q=0.95, q_L=0.85$", "#d95f02", "--"),
            ("M0227_q100_qL100", r"Lum.-split $0.227+0.227\,M_\odot$ (max over $\omega\approx 90^\circ,270^\circ$)", "#1b9e77", "-"),
            ("M0323_q100_qL100", r"Canonical $0.323+0.323\,M_\odot$", "#7570b3", "-"),
        ]:
            sub = corr_df[(corr_df["case_id"] == cid) & (np.abs(corr_df["dt_sec_min"]) <= 30.0)]
            grp = sub.groupby("e")[metric].agg(["max", "min"]).reset_index()
            ax.plot(grp["e"], grp["max"], color=col, ls=ls, lw=2.0, marker="o", ms=3.5, label=label)
            if cid == "M0227_q100_qL100":
                ax.fill_between(grp["e"], grp["min"], grp["max"], color=col, alpha=0.14,
                                label=r"$0.227+0.227$ min–max across branches")
        ax.axvspan(0.0, 0.015, color="gold", alpha=0.35, label=r"Dual-grazing feasible ($e\lesssim 0.015$)")
        ax.axhline(0.0, color="black", lw=0.8)
        ax.axhline(-4.5, color="gray", lw=0.9, ls=":", label=r"$\Delta\chi^2=9$ ($\ln\mathrm{LR}=-4.5$)")
        ax.set_xlabel(r"Eccentricity $e$ (along $|\Delta t_{\rm sec}| \leq 30$ min corridor)")
        ax.set_title(title)
        ax.set_xlim(-0.02, 0.97)
        ax.set_ylim(-10.5, 0.8)
        ax.legend(loc="lower left", fontsize=7.3)
    axes[0].set_ylabel(r"Conditional Spectral-Only $\ln\mathrm{LR}_{\rm spec}$")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_timing_corridor_envelopes.png", dpi=150)
    plt.close(fig)

    # --- Figure 3: Sensitivity, Visit-Group Leave-Out, and Correlated-Residual MC ---
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.4))

    # Panel A: Rotation & Calibration Sensitivity for 0.227+0.227 circular & e=0.90 w=270
    ax = axes[0]
    sel_names = [
        ("cov_nom_R11500_fixA", r"Nom cov, fix $\alpha$"),
        ("cov_nom_R11500_freeA", r"Nom cov, free $\alpha$"),
        ("cov_hi_corr_R11500_freeA", "Hi-corr cov"),
        ("cov_diag_gcal1.455_freeA", r"Diag + $g_{\rm cal}$"),
        ("vcal_jitter_2.5kms", r"$\sigma_{v,\rm cal}=2.5$ km/s"),
        ("tpl_cooler3310_caii0.85_cool1.15_freeA", "Cooler 3310K CaII"),
        ("distinct_cooler_components_q095_freeA", "Distinct 3310K comp"),
        ("empirical_pvoigt_conj_out_of_sample_n17", "Emp. Voigt conj (n=17)"),
        ("R8500_vsini0", r"$R=8500, v\sin i=0$"),
        ("R11500_vsini10", r"$R=11.5$k, $v\sin i=10$"),
        ("R11500_vsini25", r"$R=11.5$k, $v\sin i=25$"),
    ]
    y_pos = np.arange(len(sel_names))
    v_circ, v_e90, labels = [], [], []
    for key, lbl in sel_names:
        row = sens_df[sens_df["variant"] == key]
        if len(row):
            v_circ.append(float(row["lnLR_circ_0.227"].iloc[0]))
            v_e90.append(float(row["lnLR_ecc0.90_w270_0.227"].iloc[0]))
            labels.append(lbl)
    ax.barh(y_pos - 0.18, v_circ, height=0.35, color="#1b9e77", label=r"$0.227+0.227$ circ")
    ax.barh(y_pos + 0.18, v_e90, height=0.35, color="#d95f02", label=r"$0.227+0.227$ $e=0.90,\omega=270^\circ$")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=7.5)
    ax.invert_yaxis()
    ax.axvline(0.0, color="black", lw=0.8)
    ax.set_xlabel(r"Spectral-only $\ln\mathrm{LR}_{\rm spec}$")
    ax.set_title("Sensitivity Audit")
    ax.legend(loc="lower left", fontsize=7.0)

    # Panel B: 19 Visit-Group Leave-Out Stability
    ax = axes[1]
    vg_df = sens_df[sens_df["category"] == "leave_visit_group"].reset_index(drop=True)
    base_circ = float(sens_df[sens_df["variant"] == "cov_nom_R11500_freeA"]["lnLR_circ_0.227"].iloc[0])
    base_e90 = float(sens_df[sens_df["variant"] == "cov_nom_R11500_freeA"]["lnLR_ecc0.90_w270_0.227"].iloc[0])
    gx = np.arange(len(vg_df))
    ax.plot(gx, vg_df["lnLR_circ_0.227"], "o-", color="#1b9e77", ms=4, label=r"Circ $0.227+0.227$")
    ax.axhline(base_circ, color="#1b9e77", ls="--", lw=0.9)
    ax.plot(gx, vg_df["lnLR_ecc0.90_w270_0.227"], "s-", color="#d95f02", ms=4, label=r"$e=0.90,\omega=270^\circ$")
    ax.axhline(base_e90, color="#d95f02", ls="--", lw=0.9)
    ax.axhline(0.0, color="black", lw=0.8)
    ax.set_xlabel("Dropped Same-Day Visit Group ID (0–18)")
    ax.set_ylabel(r"$\ln\mathrm{LR}_{\rm spec}$ ($R=11500$, free $\alpha$)")
    ax.set_title("19 Visit-Group Leave-Out")
    ax.legend(loc="lower right", fontsize=7.5)

    # Panel C: Correlated-Residual Injection / Null Controls
    ax = axes[2]
    mc_plot_cases = [
        ("circ_0.227_q1", "Circ 0.227"),
        ("ecc0.70_w90_0.227", "e=0.70 w=90"),
        ("ecc0.90_w270_0.227", "e=0.90 w=270"),
        ("mimic_e0.60_w350_0.227", "Mimic e=0.60\nw=350 (-21d)"),
    ]
    x_mc = np.arange(len(mc_plot_cases))
    for k, (key, lbl) in enumerate(mc_plot_cases):
        nv = np.array(mc_meta["raw_dist"]["null"][key])
        iv = np.array(mc_meta["raw_dist"]["inj"][key])
        ov = mc_meta["raw_dist"]["obs"][key]
        ax.errorbar(k - 0.14, np.mean(nv), yerr=np.std(nv, ddof=1), fmt="o", color="steelblue",
                    capsize=3, label="Null MC (K=0)" if k == 0 else None)
        ax.errorbar(k + 0.14, np.mean(iv), yerr=np.std(iv, ddof=1), fmt="s", color="darkorange",
                    capsize=3, label="Injected SB2 MC" if k == 0 else None)
        ax.plot(k, ov, "*", color="crimson", ms=10, label="Observed Gaia RVS" if k == 0 else None)
    ax.axhline(0.0, color="black", lw=0.8)
    ax.set_xticks(x_mc)
    ax.set_xticklabels([l for _, l in mc_plot_cases], fontsize=7.5)
    ax.set_ylabel(r"$\ln\mathrm{LR}_{\rm spec}$ ($R=11500$, free $\alpha$)")
    ax.set_title("Correlated-Residual Controls")
    ax.legend(loc="upper left", fontsize=7.0)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_sensitivity_leaveout_mc.png", dpi=150)
    plt.close(fig)


# =============================================================================
# 10. Main Execution & Checksums
# =============================================================================

def main():
    t0 = time.time()
    print("=== 1. Loading allowed workspace products (no downloads, no off-limits archives) ===")
    data = kr.load_rvs_dataset(ROOT)
    sed_masses = pd.read_csv(ROOT / "sed211" / "results" / "lr_vs_q.csv")[
        ["q", "post_M1_mean_nominal", "post_Z_mean_nominal", "post_M1_mean_conservative", "post_Z_mean_conservative"]
    ]
    print(f"Loaded 24 Gaia DR4 RVS epoch spectra ({int(data['masks'].sum())} unclipped fit pixels).")
    print(f"Mass range reference from sed211/results/lr_vs_q.csv (masses only, LR ignored): "
          f"q=0 -> {sed_masses.loc[sed_masses.q==0,'post_M1_mean_nominal'].iloc[0]:.4f}, "
          f"q=0.95 -> {sed_masses.loc[sed_masses.q==0.95,'post_M1_mean_nominal'].iloc[0]:.4f}, "
          f"q=1.0 -> {sed_masses.loc[sed_masses.q==1.0,'post_M1_mean_nominal'].iloc[0]:.4f} Msun.")

    print("\n=== 2. Measuring K2 8-event odd-vs-even timing constraint (pure geometry) ===")
    k2_timing = measure_k2_odd_even_timing(ROOT)
    for k, v in k2_timing["profiles"].items():
        print(f"  {k:25s}: best={v['best_dt_min']:+5.1f} min, 2sig={v['ci2_min']}, 3sig={v['ci3_min']}")

    print("\n=== 3. Recording original raw TRICERATOPS probabilities ===")
    tr_summary_df, prim_draws = audit_raw_triceratops(ROOT)
    tr_summary_df.to_csv(RES_DIR / "triceratops_twins_audit.csv", index=False)
    print(tr_summary_df[["variant", "lnZ_TP_raw", "lnZ_EBx2P_raw", "raw_EBx2P_over_TP", "raw_rel_P_EBx2P", "frac_offset_model_60"]].to_string(index=False))

    print("\n=== 4. Building full-covariance whitening & eccentric orbital catalogs ===")
    wh_nom = kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="nom", poly_deg=1)
    corr_df, corr_dv1, corr_dv2 = build_corridor_catalog(data["t_bjd"], data["sig_emp"])
    full2d_df, f2d_dv1, f2d_dv2 = build_full_2d_ew_catalog(data["t_bjd"], data["sig_emp"])
    print(f"Corridor catalog: {len(corr_df)} configs; Full 2D (e,w) catalog: {len(full2d_df)} configs.")

    print("\n=== 5. Evaluating exact full-covariance GLS across (R_eff, vsini, gamma) nuisance grid ===")
    t_eval = time.time()
    # Combine corridor + full2d into ONE pass through the 24 nuisance engines!
    n_c = len(corr_df)
    comb_df = pd.concat([corr_df[["qL"]], full2d_df[["qL"]]], ignore_index=True)
    comb_dv1 = np.vstack([corr_dv1, f2d_dv1])
    comb_dv2 = np.vstack([corr_dv2, f2d_dv2])
    res_all = eval_catalog_over_nuisance(data, wh_nom, comb_df, comb_dv1, comb_dv2, feh_twin=-0.41, feh_single=-0.21)
    for col, arr in res_all["cols"].items():
        corr_df[col] = arr[:n_c]
        full2d_df[col] = arr[n_c:]
    print(f"Evaluated {len(comb_df)} orbits x 24 (R_eff, vsini) x 27 gamma in {time.time() - t_eval:.1f}s (RSS={peak_rss_mb():.1f} MB).")
    print("Baselines:", {k: round(v, 3) for k, v in res_all["baselines"].items()})

    # Save compact machine-readable surfaces
    corr_df.to_csv(RES_DIR / "eccentric_spectral_surface.csv.gz", index=False,
                   compression={"method": "gzip", "mtime": 0}, float_format="%.6g")
    full2d_df.to_csv(RES_DIR / "full_2d_ew_surface.csv.gz", index=False,
                     compression={"method": "gzip", "mtime": 0}, float_format="%.6g")

    print("\n=== 6. Computing conservative conditional envelopes & normalized weighted spectral LR ===")
    env_df = compute_conditional_envelopes(corr_df, full2d_df)
    env_df.to_csv(RES_DIR / "conditional_envelopes.csv", index=False, float_format="%.6g")
    print(env_df[env_df["metric"] == "lnLR_nom_prof"][[
        "mass_set", "condition", "lnLR_max_cons", "LR_max_cons", "lnLR_w_unif_e", "lnLR_w_geom_2d", "worst_case_e"
    ]].round(3).to_string(index=False))

    print("\n=== 7. Evaluating TRICERATOPS validation/twins draws (spectral-only) ===")
    tr_spec_audit = eval_triceratops_draws_spectral(data, wh_nom, prim_draws)
    for k in ("model_90_minus_argp", "prior_argp"):
        print(f"  TRICERATOPS draws ({k}):", {kk: vv for kk, vv in tr_spec_audit[k].items()})

    print("\n=== 8. Running sensitivity, calibration jitter, ephemeris draws, & epoch-group leave-out ===")
    t_s = time.time()
    sens_df = run_sensitivity_and_leaveout(ROOT, data, wh_nom)
    sens_df.to_csv(RES_DIR / "sensitivity_and_leaveout.csv", index=False, float_format="%.6g")
    print(f"Sensitivity & leave-out complete ({len(sens_df)} rows) in {time.time() - t_s:.1f}s (RSS={peak_rss_mb():.1f} MB).")

    print("\n=== 9. Running correlated-residual circular-shift injections & null controls ===")
    t_m = time.time()
    mc_df, mc_meta = run_injections_and_nulls(data, wh_nom, n_null=100, n_inj=50)
    mc_df.to_csv(RES_DIR / "injections_and_nulls.csv", index=False, float_format="%.6g")
    print(f"Correlated-residual MC complete in {time.time() - t_m:.1f}s (g_emp={mc_meta['g_emp_gls_sb1_2P']:.3f}, RSS={peak_rss_mb():.1f} MB).")
    print(mc_df[["case", "obs_lnLR_R11500", "null_lnLR_mean", "inj_lnLR_mean", "inj_lnLR_sd", "z_obs_below_inj", "frac_inj_le_obs"]].round(3).to_string(index=False))

    print("\n=== 10. Checking 1P (26.67 d) single-eclipse eccentric twin caveat & generating figures ===", flush=True)
    # Check 1P single-eclipse eccentric twin (0.227+0.227 Msun, qL=1) at R=11500, free alpha
    tw_1p, tf_1p = kr.build_rvs_template(
        data["wl_hi"], data["fl_3500_m05"], data["fl_3500_m00"], feh=-0.41, R_eff=11500.0, vsini_kms=0.0
    )
    eng_1p = kr.GramGLSEngine(wh_nom, tw_1p, tf_1p)
    v0_1p = np.repeat(GAMMA_GRID[:, None], 24, axis=1)
    c0_1p = float(np.min(eng_1p.eval_batch(v0_1p, v0_1p, qL=0.0, free_alpha=True)[0]))
    caveat_1p = []
    for e_1p in [0.0, 0.30, 0.50, 0.70, 0.85, 0.90]:
        ws_1p = [90.0] if e_1p == 0.0 else list(range(0, 360, 10))
        vals_1p = []
        for w_1p in ws_1p:
            dv1, dv2, _ = kr.kepler_component_velocities(
                data["t_bjd"], 0.227, 0.227, e_1p, float(w_1p), sign=+1, p_bin=kr.P1_REF, anchor_midpoint=False
            )
            c1 = float(np.min(eng_1p.eval_batch(dv1[None, :] + GAMMA_GRID[:, None], dv2[None, :] + GAMMA_GRID[:, None], qL=1.0, free_alpha=True)[0]))
            vals_1p.append((-0.5 * (c1 - c0_1p), float(w_1p)))
        best_1p = max(vals_1p, key=lambda x: x[0])
        worst_1p = min(vals_1p, key=lambda x: x[0])
        caveat_1p.append({
            "e": e_1p, "max_lnLR": round(best_1p[0], 4), "max_omega_deg": best_1p[1],
            "min_lnLR": round(worst_1p[0], 4), "min_omega_deg": worst_1p[1],
        })
    del eng_1p; gc.collect()

    make_figures(full2d_df, corr_df, sens_df, mc_df, mc_meta, prim_draws)

    # Gather input provenance checksums (strictly allowed paths)
    input_files = [
        "rvs211/raw/bhumi_dr4_rvs_epoch_spectra.json",
        "rvs211/raw/bhumi_dr4_rvs_mean.json",
        "rvs211/raw/bhumi_dr4_source.json",
        "rvs211/results/epoch_rvs_comparison.csv",
        "rvs211/templates/phoenix_rvs_templates.npz",
        "sed211/results/lr_vs_q.csv",
        "shape211/exports/triceratops_metadata.json",
        "shape211/exports/triceratops_primary_horne.csv",
        "shape211/exports/triceratops_primary_horne_cov_full.csv",
        "astra-exoplanets/habitable-zone/reports/epic211904757/physical/circular_draws.csv",
        "astra-exoplanets/habitable-zone/reports/epic211904757/physical/speed_draws.csv",
        "astra-exoplanets/habitable-zone/reports/epic211904757/physical/bolometric.csv",
        "astra-exoplanets/habitable-zone/reports/epic211904757/validation/twins/primary_eclipse.csv",
        "astra-exoplanets/habitable-zone/reports/epic211904757/validation/twins/primary_draws.csv.gz",
        "src/epic211_eclipse.py",
    ]
    input_shas = {rel: sha256_file(ROOT / rel) for rel in input_files}

    # Summarize leave-out ranges cleanly
    vg_sub = sens_df[sens_df["category"] == "leave_visit_group"]
    yg_sub = sens_df[sens_df["category"] == "leave_year_group"]
    leaveout_summary = {
        "n_visit_groups": int(len(vg_sub)),
        "visit_group_circ_0.227_lnLR_range": [float(vg_sub["lnLR_circ_0.227"].min()), float(vg_sub["lnLR_circ_0.227"].max())],
        "visit_group_e0.90_w270_lnLR_range": [float(vg_sub["lnLR_ecc0.90_w270_0.227"].min()), float(vg_sub["lnLR_ecc0.90_w270_0.227"].max())],
        "n_year_groups": int(len(yg_sub)),
        "year_group_circ_0.227_lnLR_range": [float(yg_sub["lnLR_circ_0.227"].min()), float(yg_sub["lnLR_circ_0.227"].max())],
        "year_group_e0.90_w270_lnLR_range": [float(yg_sub["lnLR_ecc0.90_w270_0.227"].min()), float(yg_sub["lnLR_ecc0.90_w270_0.227"].max())],
    }

    summary = {
        "seed": RNG_SEED,
        "elapsed_sec": round(time.time() - t0, 2),
        "peak_rss_mb": round(peak_rss_mb(), 1),
        "covariance_params": {"nom": kr.COV_PARAMS_NOM, "hi_corr": kr.COV_PARAMS_HICORR},
        "mc_g_emp_gls_sb1_2P": mc_meta["g_emp_gls_sb1_2P"],
        "baselines": res_all["baselines"],
        "k2_odd_even_timing": k2_timing,
        "raw_triceratops": tr_summary_df.to_dict(orient="records"),
        "triceratops_draws_spectral": {k: v for k, v in tr_spec_audit.items() if k != "model_draw_lnlrs_sample"},
        "caveat_1p_single_eclipse_ecc_0.227": caveat_1p,
        "leaveout_summary": leaveout_summary,
        "input_sha256": input_shas,
    }
    (RES_DIR / "twin211_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    print(f"\n=== DONE in {summary['elapsed_sec']:.1f}s | Peak RSS = {summary['peak_rss_mb']:.1f} MB ===")


if __name__ == "__main__":
    main()
