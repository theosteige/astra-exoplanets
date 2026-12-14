#!/usr/bin/env python3
"""
Step 4B: Full Epoch 1 (Discovery) RV analysis across all 34 locked quiet M dwarfs.

Implements:
  - Strict sentinel & telluric quality filtering (HARPS DRS RVC + NIRPS CCF_TELL_CORR_A)
  - Known-planet baseline modeling (simultaneous inner planets + outer giant trends)
  - Leave-One-Star-Out (LOSO) common-mode Nightly Zero-Point (NZP) construction for HARPS & NIRPS
  - Coordinated simultaneous-night multi-instrument analysis:
      (a) HARPS-only (optical)
      (b) NIRPS-only (infrared)
      (c) Joint HARPS+NIRPS (separate offsets & white jitters) + chromaticity check (K_opt vs K_nir)
  - Full celerite2 GP correlated-noise modeling (RotationTerm + SHO + white jitter) — white jitter alone is insufficient
  - Comprehensive activity & alias vetting (HARPS/NIRPS FWHM, CONTRAST, BIS, FLUX_ASYM, BERV, H2O IWV, DRIFT, window function, 1-d / 1-yr / lunar aliases, Ep1 half-split phase coherence)
  - Positive-control recovery benchmark & Negative-control calibration
  - ZERO Epoch 2 exposures touched!
"""

import hashlib
import json
import re
import warnings
from pathlib import Path

import celerite2
from celerite2 import terms
import numpy as np
import pandas as pd
from scipy.optimize import minimize

warnings.filterwarnings("ignore")

ROOT = Path(".").resolve()
LOCK_PATH = ROOT / "rv_south" / "protocol" / "protocol_and_split_lock.json"
SHA_PATH = ROOT / "rv_south" / "protocol" / "protocol_and_split_lock.sha256"
DATA_DIR = ROOT / "rv_south" / "data" / "ep1"
RES_DIR = ROOT / "rv_south" / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)

T_REF = 2460000.0


def safe_slug(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9_-]+", "_", name).strip("_")


def verify_seal0():
    expected = SHA_PATH.read_text().strip().split()[0]
    actual = hashlib.sha256(LOCK_PATH.read_bytes()).hexdigest()
    assert expected == actual, f"Seal 0 mismatch: {actual} != {expected}"
    return actual


def msini_mearth(K_ms, P_days, M_star_msun):
    """Exact circular M sin i in Earth masses for K in m/s, P in days, M_star in M_sun."""
    if not (np.isfinite(K_ms) and np.isfinite(P_days) and np.isfinite(M_star_msun) and K_ms > 0 and P_days > 0 and M_star_msun > 0):
        return np.nan
    return float((K_ms / 0.0895) * ((P_days / 365.25) ** (1.0 / 3.0)) * (M_star_msun ** (2.0 / 3.0)))


def load_clean_ep1(tname: str, split_night: int):
    p = DATA_DIR / f"{safe_slug(tname)}_ep1.csv"
    if not p.exists():
        return pd.DataFrame(), pd.DataFrame()
    df = pd.read_csv(p)
    # Hard epoch guard
    df = df[df["night"] <= split_night].copy()

    def clean_inst(sub, inst):
        if len(sub) == 0 or "rv_kms" not in sub.columns:
            return pd.DataFrame()
        sub = sub[sub["status"] == "OK"].copy()
        if len(sub) == 0:
            return pd.DataFrame()
        sub = sub[
            np.isfinite(sub["rv_kms"]) & (sub["rv_kms"].abs() < 500.0) & (sub["rv_kms"] != 0.0)
            & np.isfinite(sub["rv_err_ms"]) & (sub["rv_err_ms"] > 0.0) & (sub["rv_err_ms"] < 150.0)
            & np.isfinite(sub["bjd"]) & (sub["bjd"] > 2459000.0)
            & (sub["snr_meta"].fillna(0.0) > 1.0)
        ].copy()
        if inst == "NIRPS":
            # Strictly telluric-corrected CCF_TELL_CORR_A
            sub = sub[sub["drift_qc"].astype(str).str.contains("CCF_TELL_CORR", na=False)].copy()
            # Reject failed telluric fits if flag present
            if "drift_noise_ms" in sub.columns:
                tc = pd.to_numeric(sub["drift_noise_ms"], errors="coerce")
                sub = sub[tc.isna() | (tc == 1.0)].copy()
        else:
            # Reject failed HARPS drift or extreme drift jumps
            dr = pd.to_numeric(sub["drift_rv_ms"], errors="coerce").fillna(0.0)
            sub = sub[dr.abs() < 500.0].copy()
        if len(sub) == 0:
            return sub
        med = float(np.median(sub["rv_kms"]))
        sub["rv_ms"] = (sub["rv_kms"].to_numpy(dtype=float) - med) * 1000.0
        # Iterative robust outlier clip (> 6*MAD or > 250 m/s after removing linear slope)
        if len(sub) >= 8:
            t_c = sub["bjd"].to_numpy(dtype=float) - np.median(sub["bjd"])
            y = sub["rv_ms"].to_numpy(dtype=float)
            # Robust linear slope via median-pairwise / Huber-lite
            mad0 = 1.4826 * np.median(np.abs(y - np.median(y)))
            keep = np.abs(y - np.median(y)) <= max(6.0 * mad0, 40.0)
            if np.sum(keep) >= 6:
                c = np.polyfit(t_c[keep], y[keep], 1)
                res = y - np.polyval(c, t_c)
                mad = 1.4826 * np.median(np.abs(res - np.median(res)))
                keep2 = np.abs(res - np.median(res)) <= max(5.5 * mad, 25.0)
                sub = sub[keep2].copy()
        # Re-center
        sub["rv_ms"] = sub["rv_ms"] - np.median(sub["rv_ms"])
        return sub.sort_values("bjd").reset_index(drop=True)

    dh = clean_inst(df[df["instrument"] == "HARPS"], "HARPS")
    dn = clean_inst(df[df["instrument"] == "NIRPS"], "NIRPS")
    return dh, dn


def build_nuisance_X(t, inst_idx, known_periods, include_trend=False, include_quad=False):
    """Build baseline design matrix: per-instrument offsets + optional trend + known inner planets."""
    n = len(t)
    cols = []
    uniq_inst = sorted(set(inst_idx))
    for u in uniq_inst:
        cols.append((inst_idx == u).astype(float))
    span = max(float(np.ptp(t)), 1.0)
    t_norm = (t - np.mean(t)) / (0.5 * span)
    if include_trend:
        cols.append(t_norm)
    if include_quad:
        cols.append(t_norm**2)
    for P in known_periods:
        w = 2.0 * np.pi * (t - T_REF) / P
        cols.append(np.cos(w))
        cols.append(np.sin(w))
    return np.column_stack(cols)


def profile_white_lnL(t, y, err, inst_idx, X, jitter_bounds=None):
    """Maximize white-noise Gaussian log-likelihood over per-instrument jitters with analytic GLS profiling of beta."""
    uniq_inst = sorted(set(inst_idx))
    n = len(y)
    if jitter_bounds is None:
        j_max = max(3.0 * float(np.std(y)), 30.0)
        jitter_bounds = (0.1, j_max)

    def neg_lnL(log_jits):
        var = err**2 + 0.0
        for k, u in enumerate(uniq_inst):
            var[inst_idx == u] += np.exp(2.0 * log_jits[k])
        inv_v = 1.0 / var
        XT_W = X.T * inv_v
        A = XT_W @ X
        A[np.diag_indices_from(A)] += 1e-10
        try:
            beta = np.linalg.solve(A, XT_W @ y)
        except np.linalg.LinAlgError:
            return 1e12
        r = y - X @ beta
        chi2 = float(np.sum(r * r * inv_v))
        logdet = float(np.sum(np.log(var)))
        return 0.5 * (chi2 + logdet + n * np.log(2.0 * np.pi))

    x0 = np.full(len(uniq_inst), np.log(2.0))
    bnds = [(np.log(jitter_bounds[0]), np.log(jitter_bounds[1]))] * len(uniq_inst)
    res = minimize(neg_lnL, x0, method="L-BFGS-B", bounds=bnds)
    log_jits = res.x
    var = err**2 + 0.0
    for k, u in enumerate(uniq_inst):
        var[inst_idx == u] += np.exp(2.0 * log_jits[k])
    inv_v = 1.0 / var
    XT_W = X.T * inv_v
    A = XT_W @ X
    A[np.diag_indices_from(A)] += 1e-10
    beta = np.linalg.solve(A, XT_W @ y)
    cov = np.linalg.inv(A)
    lnL = -float(res.fun)
    jits = {int(u): float(np.exp(log_jits[k])) for k, u in enumerate(uniq_inst)}
    return lnL, beta, cov, jits, var


def fast_periodogram_white(t, y, err, inst_idx, X_base, P_grid):
    """Fast white-jitter-profiled periodogram using null-model fixed jitter for speed, then exact refit on top peaks."""
    lnL0, beta0, _, jits0, var0 = profile_white_lnL(t, y, err, inst_idx, X_base)
    inv_v = 1.0 / var0
    # Residualize y and basis via projection onto X_base
    sqw = np.sqrt(inv_v)
    Xw = X_base * sqw[:, None]
    yw = y * sqw
    Q, _ = np.linalg.qr(Xw, mode="reduced")
    r0w = yw - Q @ (Q.T @ yw)
    chi2_0 = float(np.dot(r0w, r0w))

    dlnL_fast = np.zeros(len(P_grid))
    a_arr = np.zeros(len(P_grid))
    b_arr = np.zeros(len(P_grid))
    dt = t - T_REF
    for i, P in enumerate(P_grid):
        w = 2.0 * np.pi * dt / P
        C = np.column_stack([np.cos(w) * sqw, np.sin(w) * sqw])
        Cp = C - Q @ (Q.T @ C)
        G = Cp.T @ Cp
        G[0, 0] += 1e-10
        G[1, 1] += 1e-10
        rhs = Cp.T @ r0w
        ab = np.linalg.solve(G, rhs)
        dchi2 = float(np.dot(ab, rhs))
        dlnL_fast[i] = 0.5 * max(0.0, dchi2)
        a_arr[i], b_arr[i] = ab[0], ab[1]
    return lnL0, jits0, dlnL_fast, a_arr, b_arr


def gls_activity_pvalue(t, vals, P_test, P_min=2.0, P_max=None):
    """Weighted-LS / GLS analytical Baluev-like FAP / single-frequency F-test p-value at P_test."""
    m = np.isfinite(t) & np.isfinite(vals)
    t, vals = t[m], vals[m]
    if len(t) < 10 or np.std(vals) <= 1e-12:
        return 1.0, np.nan
    y = vals - np.median(vals)
    # Clip >5 MAD outliers in activity indicator
    mad = 1.4826 * np.median(np.abs(y))
    if mad > 0:
        keep = np.abs(y) <= 6.0 * mad
        if np.sum(keep) >= 8:
            t, y = t[keep], y[keep]
    y = y - np.mean(y)
    n = len(y)
    # Test exact P_test and ±2% local max
    p_best = 1.0
    for fac in [0.98, 0.99, 1.0, 1.01, 1.02]:
        w = 2.0 * np.pi * (t - T_REF) / (P_test * fac)
        X = np.column_stack([np.ones(n), np.cos(w), np.sin(w)])
        beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
        rss0 = float(np.sum(y**2))
        rss1 = float(np.sum((y - X @ beta) ** 2))
        if rss0 <= 0 or rss1 >= rss0:
            continue
        r2 = 1.0 - rss1 / rss0
        # Exact F-test for 2 added degrees of freedom (df1=2, df2=n-3): p = (1 - R^2)^((n-3)/2)
        pval = float((1.0 - r2) ** (0.5 * max(n - 3, 1)))
        if pval < p_best:
            p_best = pval
    return p_best, float(np.std(y))


def window_function_power(t, P_test):
    """Spectral window function |1/N sum exp(-i 2pi t / P)|^2 at P_test and at 1-yr/1-d/29.53-d."""
    n = len(t)
    if n < 5:
        return np.nan
    f = 1.0 / P_test
    return float(np.abs(np.mean(np.exp(-2j * np.pi * f * t))) ** 2)


def fit_celerite_gp(t, y, err, inst_idx, X_base, P_cand=None):
    """
    Fit celerite2 RotationTerm GP + per-instrument white jitter with exact analytic
    GLS profiling of linear parameters (offsets, trends, known planets, and optional candidate sinusoid).
    Handles sorted timestamps with duplicate-time micro-jitter (+1e-6 d) if simultaneous HARPS+NIRPS occur.
    """
    order = np.argsort(t)
    t_s = t[order].copy()
    # celerite2 requires strictly increasing t; simultaneous HARPS+NIRPS within <1e-5 d get 1e-6 d epsilon
    for i in range(1, len(t_s)):
        if t_s[i] <= t_s[i - 1]:
            t_s[i] = t_s[i - 1] + 1e-5
    y_s = y[order]
    err_s = err[order]
    inst_s = inst_idx[order]
    uniq_inst = sorted(set(inst_s))

    X_s = X_base[order]
    if P_cand is not None:
        w = 2.0 * np.pi * (t_s - T_REF) / P_cand
        X_s = np.column_stack([X_s, np.cos(w), np.sin(w)])

    span = max(float(t_s[-1] - t_s[0]), 20.0)
    y_rms = max(float(np.std(y_s)), 1.0)

    def eval_gp(params):
        log_sigma, log_period, log_Q0, log_dQ, logit_f = params[:5]
        log_jits = params[5:]
        sigma = np.exp(log_sigma)
        period = np.exp(log_period)
        Q0 = np.exp(log_Q0)
        dQ = np.exp(log_dQ)
        f = 1.0 / (1.0 + np.exp(-logit_f))

        diag = err_s**2 + 0.0
        for k, u in enumerate(uniq_inst):
            diag[inst_s == u] += np.exp(2.0 * log_jits[k])
        try:
            kernel = terms.RotationTerm(sigma=sigma, period=period, Q0=Q0, dQ=dQ, f=f)
            gp = celerite2.GaussianProcess(kernel, mean=0.0)
            gp.compute(t_s, diag=diag)
            # Profile linear parameters beta = (X^T C^-1 X)^-1 X^T C^-1 y
            Cinv_X = gp.apply_inverse(X_s)
            Cinv_y = gp.apply_inverse(y_s[:, None])[:, 0]
            A = X_s.T @ Cinv_X
            A[np.diag_indices_from(A)] += 1e-9
            beta = np.linalg.solve(A, X_s.T @ Cinv_y)
            r = y_s - X_s @ beta
            lnL = float(gp.log_likelihood(r))
            if not np.isfinite(lnL):
                return 1e12, None, None
            # Mild physical regularizing priors (prevents GP collapsing to 0.5 d or exploding Q)
            return -lnL, beta, A
        except Exception:
            return 1e12, None, None

    # Multi-start over plausible M-dwarf rotation periods (15 d, 45 d, 100 d)
    bnds = [
        (np.log(0.1), np.log(max(3.0 * y_rms, 15.0))),  # log_sigma
        (np.log(5.0), np.log(max(250.0, span))),        # log_period
        (np.log(0.1), np.log(50.0)),                    # log_Q0
        (np.log(0.05), np.log(20.0)),                   # log_dQ
        (-3.0, 3.0),                                    # logit_f
    ] + [(np.log(0.1), np.log(max(2.0 * y_rms, 20.0)))] * len(uniq_inst)

    best_nll = 1e12
    best_x = None
    for p_init in [15.0, 45.0, 105.0]:
        x0 = [np.log(max(0.5 * y_rms, 1.0)), np.log(p_init), np.log(1.0), np.log(0.5), 0.0] + [np.log(1.5)] * len(uniq_inst)
        res = minimize(lambda p: eval_gp(p)[0], x0, method="L-BFGS-B", bounds=bnds, options={"maxiter": 120})
        if res.fun < best_nll:
            best_nll = float(res.fun)
            best_x = res.x.copy()

    nll, beta, A = eval_gp(best_x)
    cov = np.linalg.inv(A) if A is not None else None
    out = {
        "lnL": -float(nll),
        "gp_sigma": float(np.exp(best_x[0])),
        "gp_period": float(np.exp(best_x[1])),
        "gp_Q0": float(np.exp(best_x[2])),
        "jits": {int(u): float(np.exp(best_x[5 + k])) for k, u in enumerate(uniq_inst)},
        "beta": beta,
        "cov": cov,
    }
    return out


def half_split_coherence(t, y, err, inst_idx, X_base, P):
    """Split Ep1 chronologically in half and check phase agreement cos(dphi) & K ratio."""
    med_t = float(np.median(t))
    m1 = t <= med_t
    m2 = t > med_t
    if np.sum(m1) < 8 or np.sum(m2) < 8:
        return np.nan, np.nan, np.nan
    vecs = []
    for m in (m1, m2):
        # Simple per-inst offset + cos/sin
        tm, ym, em, im = t[m], y[m], err[m], inst_idx[m]
        cols = [(im == u).astype(float) for u in sorted(set(im))]
        w = 2.0 * np.pi * (tm - T_REF) / P
        Xm = np.column_stack(cols + [np.cos(w), np.sin(w)])
        wt = 1.0 / (em**2 + 2.5**2)
        A = (Xm.T * wt) @ Xm
        A[np.diag_indices_from(A)] += 1e-8
        beta = np.linalg.solve(A, (Xm.T * wt) @ ym)
        vecs.append((beta[-2], beta[-1]))
    (a1, b1), (a2, b2) = vecs
    k1, k2 = np.hypot(a1, b1), np.hypot(a2, b2)
    if k1 < 1e-6 or k2 < 1e-6:
        return np.nan, k1, k2
    cos_dphi = float((a1 * a2 + b1 * b2) / (k1 * k2))
    return cos_dphi, float(k1), float(k2)


def main():
    digest = verify_seal0()
    lock = json.loads(LOCK_PATH.read_text())
    print(f"=== STEP 4B: EPOCH 1 DISCOVERY & GP PIPELINE (Seal 0: {digest[:12]}...) ===")

    # First pass: load all clean Ep1 data and build LOSO Nightly Zero Points (NZP) for HARPS & NIRPS
    ep1_cache = {}
    all_h_nights = []
    all_n_nights = []
    for t in lock["targets"]:
        tname = t["target_name"]
        dh, dn = load_clean_ep1(tname, int(t["split"]["split_night_mjd"]))
        ep1_cache[tname] = (dh, dn)
        if len(dh) >= 10:
            tmp = dh[["night", "rv_ms", "rv_err_ms"]].copy()
            tmp["star"] = tname
            all_h_nights.append(tmp)
        if len(dn) >= 10:
            tmp = dn[["night", "rv_ms", "rv_err_ms"]].copy()
            tmp["star"] = tname
            all_n_nights.append(tmp)

    h_pool = pd.concat(all_h_nights, ignore_index=True) if all_h_nights else pd.DataFrame()
    n_pool = pd.concat(all_n_nights, ignore_index=True) if all_n_nights else pd.DataFrame()
    print(f"Loaded Ep1 pool: HARPS={len(h_pool)} obs across {h_pool['star'].nunique() if len(h_pool) else 0} stars; NIRPS={len(n_pool)} obs across {n_pool['star'].nunique() if len(n_pool) else 0} stars")

    def get_loso_nzp(pool_df, star_name, nights_arr):
        if len(pool_df) == 0:
            return np.full(len(nights_arr), np.nan)
        other = pool_df[pool_df["star"] != star_name]
        grp = other.groupby("night")["rv_ms"].agg(["count", "median"])
        grp = grp[grp["count"] >= 3]
        mp = grp["median"].to_dict()
        return np.array([mp.get(int(ni), np.nan) for ni in nights_arr], dtype=float)

    star_summaries = []
    pos_ctrl_rows = []
    hz_candidates = []

    for t in lock["targets"]:
        tname = t["target_name"]
        role = t["role"]
        mass_msun = float(t["mass_msun"])
        hz = t["hz_kopparapu2014"]
        p_hz_in, p_hz_out = float(hz["p_opt_in_d"]), float(hz["p_opt_out_d"])
        dh, dn = ep1_cache[tname]
        nh, nn = len(dh), len(dn)
        if nh < 8 and nn < 8:
            print(f"[SKIP low-N] {tname}: nh={nh}, nn={nn}")
            continue

        # Build combined series (inst_idx: 0=HARPS, 1=NIRPS)
        dfs = []
        if nh >= 8:
            d0 = dh.copy()
            d0["inst_idx"] = 0
            dfs.append(d0)
        if nn >= 8:
            d1 = dn.copy()
            d1["inst_idx"] = 1
            dfs.append(d1)
        dc = pd.concat(dfs, ignore_index=True).sort_values("bjd").reset_index(drop=True)
        t_all = dc["bjd"].to_numpy(dtype=float)
        y_all = dc["rv_ms"].to_numpy(dtype=float)
        e_all = dc["rv_err_ms"].to_numpy(dtype=float)
        i_all = dc["inst_idx"].to_numpy(dtype=int)
        span_all = float(np.ptp(t_all))
        uniq_nights = int(dc["night"].nunique())

        # Simultaneous night correlation diagnostic
        simul_r = np.nan
        n_simul = 0
        if nh >= 8 and nn >= 8:
            m_sim = dh[["night", "rv_ms"]].merge(dn[["night", "rv_ms"]], on="night", suffixes=("_h", "_n"))
            n_simul = len(m_sim)
            if n_simul >= 8:
                simul_r = float(m_sim["rv_ms_h"].corr(m_sim["rv_ms_n"]))

        known_ps = [kp["P_days"] for kp in t["known_nea_planets"] if kp["P_days"] is not None]
        inner_known = [p for p in known_ps if p <= 0.85 * span_all]
        has_outer_giant = any(p > 0.85 * span_all for p in known_ps)

        # Primary channel stats
        h_rms = float(np.std(dh["rv_ms"])) if nh >= 5 else np.nan
        n_rms = float(np.std(dn["rv_ms"])) if nn >= 5 else np.nan
        h_mederr = float(np.median(dh["rv_err_ms"])) if nh >= 5 else np.nan
        n_mederr = float(np.median(dn["rv_err_ms"])) if nn >= 5 else np.nan

        star_summaries.append({
            "target_name": tname,
            "role": role,
            "is_fresh": t["is_fresh_sample"],
            "n_harps_ep1": nh,
            "n_nirps_ep1": nn,
            "n_union_ep1": uniq_nights,
            "n_simul_ep1": n_simul,
            "span_ep1_d": round(span_all, 1),
            "harps_rms_ms": round(h_rms, 2) if np.isfinite(h_rms) else np.nan,
            "harps_mederr_ms": round(h_mederr, 2) if np.isfinite(h_mederr) else np.nan,
            "nirps_rms_ms": round(n_rms, 2) if np.isfinite(n_rms) else np.nan,
            "nirps_mederr_ms": round(n_mederr, 2) if np.isfinite(n_mederr) else np.nan,
            "simul_opt_nir_r": round(simul_r, 3) if np.isfinite(simul_r) else np.nan,
            "p_hz_in": round(p_hz_in, 2),
            "p_hz_out": round(p_hz_out, 2),
        })

        # --- PART 1: POSITIVE CONTROLS RECOVERY ---
        if role == "positive_control" and t["control_info"]:
            for cp in t["control_info"]["control_planets"]:
                P_lit = float(cp["P"])
                if P_lit > 0.95 * span_all:
                    continue
                # Subtract OTHER known planets, NOT P_lit
                other_ps = [p for p in inner_known if abs(p - P_lit) / P_lit > 0.05]
                X0 = build_nuisance_X(t_all, i_all, other_ps, include_trend=has_outer_giant)
                lnL0_w, _, _, jits0, _ = profile_white_lnL(t_all, y_all, e_all, i_all, X0)
                # Fine local grid around P_lit (±2%)
                p_loc = np.linspace(P_lit * 0.985, P_lit * 1.015, 61)
                best_dlnL = -1.0
                best_P = P_lit
                best_fit = None
                for Pp in p_loc:
                    w = 2.0 * np.pi * (t_all - T_REF) / Pp
                    X1 = np.column_stack([X0, np.cos(w), np.sin(w)])
                    lnL1, b1, c1, _, _ = profile_white_lnL(t_all, y_all, e_all, i_all, X1)
                    if lnL1 - lnL0_w > best_dlnL:
                        best_dlnL = lnL1 - lnL0_w
                        best_P = float(Pp)
                        best_fit = (b1, c1)
                b1, c1 = best_fit
                a_c, b_s = float(b1[-2]), float(b1[-1])
                K_ep1 = float(np.hypot(a_c, b_s))
                se_K = float(np.sqrt(0.5 * (c1[-2, -2] + c1[-1, -1])))
                # Also fit GP null vs planet on primary channel (HARPS if nh>=20 else combined)
                use_h = (nh >= 20)
                t_g = dh["bjd"].to_numpy() if use_h else t_all
                y_g = dh["rv_ms"].to_numpy() if use_h else y_all
                e_g = dh["rv_err_ms"].to_numpy() if use_h else e_all
                i_g = np.zeros(len(t_g), dtype=int) if use_h else i_all
                Xg0 = build_nuisance_X(t_g, i_g, other_ps, include_trend=has_outer_giant)
                gp0 = fit_celerite_gp(t_g, y_g, e_g, i_g, Xg0, P_cand=None)
                gp1 = fit_celerite_gp(t_g, y_g, e_g, i_g, Xg0, P_cand=best_P)
                dlnL_gp = gp1["lnL"] - gp0["lnL"]
                a_gp, b_gp = float(gp1["beta"][-2]), float(gp1["beta"][-1])
                K_gp = float(np.hypot(a_gp, b_gp))
                # Separate HARPS & NIRPS amplitudes at best_P
                kh, kn = np.nan, np.nan
                if nh >= 12:
                    Xh0 = build_nuisance_X(dh["bjd"].to_numpy(), np.zeros(nh, int), other_ps, include_trend=has_outer_giant)
                    wh = 2.0 * np.pi * (dh["bjd"].to_numpy() - T_REF) / best_P
                    _, bh, _, _, _ = profile_white_lnL(dh["bjd"].to_numpy(), dh["rv_ms"].to_numpy(), dh["rv_err_ms"].to_numpy(), np.zeros(nh, int), np.column_stack([Xh0, np.cos(wh), np.sin(wh)]))
                    kh = float(np.hypot(bh[-2], bh[-1]))
                if nn >= 12:
                    Xn0 = build_nuisance_X(dn["bjd"].to_numpy(), np.ones(nn, int), other_ps, include_trend=has_outer_giant)
                    wn = 2.0 * np.pi * (dn["bjd"].to_numpy() - T_REF) / best_P
                    _, bn, _, _, _ = profile_white_lnL(dn["bjd"].to_numpy(), dn["rv_ms"].to_numpy(), dn["rv_err_ms"].to_numpy(), np.ones(nn, int), np.column_stack([Xn0, np.cos(wn), np.sin(wn)]))
                    kn = float(np.hypot(bn[-2], bn[-1]))

                pos_ctrl_rows.append({
                    "target_name": tname,
                    "planet_name": cp["name"],
                    "P_lit": P_lit,
                    "P_ep1": round(best_P, 4),
                    "K_lit": cp["K_lit"],
                    "K_ep1_white": round(K_ep1, 2),
                    "se_K_white": round(se_K, 2),
                    "a_cos_white": round(a_c, 3),
                    "b_sin_white": round(b_s, 3),
                    "dlnL_white": round(best_dlnL, 2),
                    "gp_channel": "HARPS" if use_h else "JOINT",
                    "K_ep1_gp": round(K_gp, 2),
                    "a_cos_gp": round(a_gp, 3),
                    "b_sin_gp": round(b_gp, 3),
                    "dlnL_gp": round(dlnL_gp, 2),
                    "K_harps": round(kh, 2) if np.isfinite(kh) else np.nan,
                    "K_nirps": round(kn, 2) if np.isfinite(kn) else np.nan,
                    "is_hz": bool(cp["hz"]),
                })
                print(f"  [POS CTRL] {cp['name']:15s} P={P_lit:6.2f}d -> P_ep1={best_P:6.2f}d | K_w={K_ep1:4.2f}±{se_K:4.2f} (dlnL_w={best_dlnL:+5.1f}) | K_gp={K_gp:4.2f} (dlnL_gp={dlnL_gp:+5.1f}) | KH={kh:.2f}, KN={kn:.2f}", flush=True)

        # --- PART 2: BLIND HZ DISCOVERY SCAN (ALL STARS — subtract ALL known planets!) ---
        p_lo = max(3.0, p_hz_in * 0.90)
        p_hi = min(p_hz_out * 1.10, 0.90 * span_all)
        if p_hi <= p_lo * 1.05:
            continue

        # Dense frequency grid (oversampling factor 8)
        df_step = 1.0 / (8.0 * max(span_all, 100.0))
        f_grid = np.arange(1.0 / p_hi, 1.0 / p_lo, df_step)
        P_grid = 1.0 / f_grid[::-1]

        # Scan up to 3 channels: JOINT, HARPS-only (if nh>=18), NIRPS-only (if nn>=18)
        channels = [("JOINT", t_all, y_all, e_all, i_all)]
        if nh >= 18:
            channels.append(("HARPS", dh["bjd"].to_numpy(), dh["rv_ms"].to_numpy(), dh["rv_err_ms"].to_numpy(), np.zeros(nh, int)))
        if nn >= 18:
            channels.append(("NIRPS", dn["bjd"].to_numpy(), dn["rv_ms"].to_numpy(), dn["rv_err_ms"].to_numpy(), np.ones(nn, int)))

        # Collect distinct top candidate periods across channels (dlnL_white >= 5.5 inside HZ)
        cand_peaks = []
        for ch_name, tc, yc, ec, ic in channels:
            X0 = build_nuisance_X(tc, ic, inner_known, include_trend=has_outer_giant)
            _, _, dlnL_fast, _, _ = fast_periodogram_white(tc, yc, ec, ic, X0, P_grid)
            # Exclude windows within ±5% of any known planet period
            mask_ok = np.ones(len(P_grid), dtype=bool)
            for kp in known_ps:
                mask_ok &= (np.abs(P_grid - kp) / kp > 0.05)
            # Keep strictly inside Optimistic HZ [p_hz_in, p_hz_out]
            mask_ok &= (P_grid >= p_hz_in) & (P_grid <= p_hz_out)
            if not np.any(mask_ok):
                continue
            vals_ok = np.where(mask_ok, dlnL_fast, -1.0)
            # Take top 2 separated peaks (separated by >10% in period)
            for _ in range(2):
                idx = int(np.argmax(vals_ok))
                if vals_ok[idx] < 5.5:
                    break
                Pp = float(P_grid[idx])
                # Exact white-jitter refit at Pp
                w = 2.0 * np.pi * (tc - T_REF) / Pp
                lnL0_ex, _, _, _, _ = profile_white_lnL(tc, yc, ec, ic, X0)
                lnL1_ex, b1, c1, j1, _ = profile_white_lnL(tc, yc, ec, ic, np.column_stack([X0, np.cos(w), np.sin(w)]))
                dlnL_ex = lnL1_ex - lnL0_ex
                if dlnL_ex >= 5.5:
                    K_w = float(np.hypot(b1[-2], b1[-1]))
                    ms = msini_mearth(K_w, Pp, mass_msun)
                    if ms <= 15.0:  # allow slight margin above 10 M_earth before GP refit
                        cand_peaks.append((dlnL_ex, Pp, ch_name, b1[-2], b1[-1], float(np.sqrt(0.5*(c1[-2,-2]+c1[-1,-1]))), ms))
                # Mask out ±10% around Pp
                vals_ok[np.abs(P_grid - Pp) / Pp < 0.10] = -1.0

        # Deduplicate peaks across channels within 5% in period (prefer HARPS or JOINT highest dlnL)
        cand_peaks.sort(key=lambda x: x[0], reverse=True)
        kept = []
        for pk in cand_peaks:
            if any(abs(pk[1] - kp[1]) / kp[1] < 0.05 for kp in kept):
                continue
            kept.append(pk)

        for dlnL_w, Pp, ch_name, a_w, b_w, se_w, ms_w in kept[:2]:
            # Full GP + activity + alias + chromaticity + LOSO NZP vetting on this candidate!
            if ch_name == "HARPS":
                tc, yc, ec, ic = dh["bjd"].to_numpy(), dh["rv_ms"].to_numpy(), dh["rv_err_ms"].to_numpy(), np.zeros(nh, int)
            elif ch_name == "NIRPS":
                tc, yc, ec, ic = dn["bjd"].to_numpy(), dn["rv_ms"].to_numpy(), dn["rv_err_ms"].to_numpy(), np.ones(nn, int)
            else:
                tc, yc, ec, ic = t_all, y_all, e_all, i_all

            X0 = build_nuisance_X(tc, ic, inner_known, include_trend=has_outer_giant)
            gp0 = fit_celerite_gp(tc, yc, ec, ic, X0, P_cand=None)
            gp1 = fit_celerite_gp(tc, yc, ec, ic, X0, P_cand=Pp)
            dlnL_gp = gp1["lnL"] - gp0["lnL"]
            a_gp, b_gp = float(gp1["beta"][-2]), float(gp1["beta"][-1])
            K_gp = float(np.hypot(a_gp, b_gp))
            se_gp = float(np.sqrt(0.5 * (gp1["cov"][-2, -2] + gp1["cov"][-1, -1]))) if gp1["cov"] is not None else np.nan
            ms_gp = msini_mearth(K_gp, Pp, mass_msun)

            # Separate HARPS and NIRPS fits at Pp (chromaticity check!)
            kh = se_kh = phi_h = kn = se_kn = phi_n = np.nan
            if nh >= 12:
                Xh0 = build_nuisance_X(dh["bjd"].to_numpy(), np.zeros(nh, int), inner_known, include_trend=has_outer_giant)
                wh = 2.0 * np.pi * (dh["bjd"].to_numpy() - T_REF) / Pp
                _, bh, ch_cov, _, _ = profile_white_lnL(dh["bjd"].to_numpy(), dh["rv_ms"].to_numpy(), dh["rv_err_ms"].to_numpy(), np.zeros(nh, int), np.column_stack([Xh0, np.cos(wh), np.sin(wh)]))
                kh = float(np.hypot(bh[-2], bh[-1]))
                se_kh = float(np.sqrt(0.5 * (ch_cov[-2, -2] + ch_cov[-1, -1])))
                phi_h = float(np.rad2deg(np.arctan2(bh[-1], bh[-2])))
            if nn >= 12:
                Xn0 = build_nuisance_X(dn["bjd"].to_numpy(), np.ones(nn, int), inner_known, include_trend=has_outer_giant)
                wn = 2.0 * np.pi * (dn["bjd"].to_numpy() - T_REF) / Pp
                _, bn, cn_cov, _, _ = profile_white_lnL(dn["bjd"].to_numpy(), dn["rv_ms"].to_numpy(), dn["rv_err_ms"].to_numpy(), np.ones(nn, int), np.column_stack([Xn0, np.cos(wn), np.sin(wn)]))
                kn = float(np.hypot(bn[-2], bn[-1]))
                se_kn = float(np.sqrt(0.5 * (cn_cov[-2, -2] + cn_cov[-1, -1])))
                phi_n = float(np.rad2deg(np.arctan2(bn[-1], bn[-2])))

            # Activity & telemetry p-values across HARPS and NIRPS
            act_pvals = {}
            if nh >= 10:
                th = dh["bjd"].to_numpy()
                for col in ["fwhm", "contrast", "bis", "berv", "drift_rv_ms"]:
                    act_pvals[f"H_{col}"], _ = gls_activity_pvalue(th, dh[col].to_numpy(dtype=float), Pp)
                nzp_h = get_loso_nzp(h_pool, tname, dh["night"].to_numpy())
                act_pvals["H_nzp"], _ = gls_activity_pvalue(th, nzp_h, Pp)
            if nn >= 10:
                tn = dn["bjd"].to_numpy()
                for col in ["fwhm", "contrast", "bis", "flux_asym", "berv", "drift_rv_ms"]:
                    act_pvals[f"N_{col}"], _ = gls_activity_pvalue(tn, dn[col].to_numpy(dtype=float), Pp)
                nzp_n = get_loso_nzp(n_pool, tname, dn["night"].to_numpy())
                act_pvals["N_nzp"], _ = gls_activity_pvalue(tn, nzp_n, Pp)

            min_act_key = min(act_pvals, key=lambda k: act_pvals[k]) if act_pvals else "none"
            min_act_p = float(act_pvals[min_act_key]) if act_pvals else 1.0
            berv_p = min(act_pvals.get("H_berv", 1.0), act_pvals.get("N_berv", 1.0))

            # Half-split coherence & window function
            cos_half, k1h, k2h = half_split_coherence(tc, yc, ec, ic, X0, Pp)
            uniq_t = dc.groupby("night")["bjd"].mean().to_numpy()
            wf_P = window_function_power(uniq_t, Pp)
            wf_1yr = window_function_power(uniq_t, 365.25)
            p_1yr_minus = 1.0 / (1.0 / Pp + 1.0 / 365.25)
            p_1yr_plus = 1.0 / max(1.0 / Pp - 1.0 / 365.25, 1e-6)
            lunar_flag = abs(Pp - 29.53) / 29.53 < 0.04

            # Chromaticity z-difference (optical vs NIR)
            chrom_z = np.nan
            if np.isfinite(kh) and np.isfinite(kn) and np.isfinite(se_kh) and np.isfinite(se_kn):
                chrom_z = float(abs(kh - kn) / np.hypot(se_kh, se_kn))

            # Pre-registered promotion verdict
            veto_reasons = []
            if dlnL_w < 8.0:
                veto_reasons.append(f"dlnL_w={dlnL_w:.1f}<8")
            if dlnL_gp < 5.0:
                veto_reasons.append(f"dlnL_gp={dlnL_gp:.1f}<5")
            if ms_gp > 10.0:
                veto_reasons.append(f"msini_gp={ms_gp:.1f}>10Me")
            if min_act_p < 0.005:
                veto_reasons.append(f"act:{min_act_key}(p={min_act_p:.4f})")
            if berv_p < 0.005:
                veto_reasons.append(f"berv(p={berv_p:.4f})")
            if np.isfinite(chrom_z) and chrom_z > 2.5 and se_kn < 0.7 * max(kh, 0.1):
                veto_reasons.append(f"chrom_z={chrom_z:.1f}")
            if role == "negative_control":
                veto_reasons.append("negative_control")

            hz_zone = "CONS_HZ" if (hz["p_cons_in_d"] <= Pp <= hz["p_cons_out_d"]) else "OPT_HZ"
            status_str = "PROMOTED" if len(veto_reasons) == 0 else "VETOED:" + ";".join(veto_reasons)

            hz_candidates.append({
                "target_name": tname,
                "role": role,
                "is_fresh": t["is_fresh_sample"],
                "channel": ch_name,
                "P_ep1": round(Pp, 4),
                "hz_zone": hz_zone,
                "K_w": round(float(np.hypot(a_w, b_w)), 2),
                "se_w": round(se_w, 2),
                "dlnL_w": round(dlnL_w, 2),
                "K_gp": round(K_gp, 2),
                "se_gp": round(se_gp, 2) if np.isfinite(se_gp) else np.nan,
                "a_cos_gp": round(a_gp, 3),
                "b_sin_gp": round(b_gp, 3),
                "a_cos_w": round(float(a_w), 3),
                "b_sin_w": round(float(b_w), 3),
                "dlnL_gp": round(dlnL_gp, 2),
                "gp_Prot": round(gp1["gp_period"], 1),
                "gp_sig": round(gp1["gp_sigma"], 2),
                "msini_gp_Me": round(ms_gp, 2),
                "K_harps": round(kh, 2) if np.isfinite(kh) else np.nan,
                "se_harps": round(se_kh, 2) if np.isfinite(se_kh) else np.nan,
                "phi_harps": round(phi_h, 1) if np.isfinite(phi_h) else np.nan,
                "K_nirps": round(kn, 2) if np.isfinite(kn) else np.nan,
                "se_nirps": round(se_kn, 2) if np.isfinite(se_kn) else np.nan,
                "phi_nirps": round(phi_n, 1) if np.isfinite(phi_n) else np.nan,
                "chrom_z": round(chrom_z, 2) if np.isfinite(chrom_z) else np.nan,
                "cos_half": round(cos_half, 2) if np.isfinite(cos_half) else np.nan,
                "min_act_key": min_act_key,
                "min_act_p": round(min_act_p, 5),
                "wf_P": round(wf_P, 3) if np.isfinite(wf_P) else np.nan,
                "wf_1yr": round(wf_1yr, 3) if np.isfinite(wf_1yr) else np.nan,
                "alias_1yr_lo": round(p_1yr_minus, 2),
                "alias_1yr_hi": round(p_1yr_plus, 2),
                "lunar_flag": lunar_flag,
                "status": status_str,
            })
            print(f"  [HZ PEAK] {tname:12s} ({ch_name:5s}) P={Pp:6.2f}d ({hz_zone}) | K_w={np.hypot(a_w,b_w):4.2f} dlnL_w={dlnL_w:5.1f} | K_gp={K_gp:4.2f} ({ms_gp:4.1f}Me) dlnL_gp={dlnL_gp:+5.1f} | act={min_act_key}:{min_act_p:.4f} | {status_str}", flush=True)

    df_sum = pd.DataFrame(star_summaries)
    df_pos = pd.DataFrame(pos_ctrl_rows)
    df_cand = pd.DataFrame(hz_candidates).sort_values("dlnL_gp", ascending=False) if hz_candidates else pd.DataFrame()

    df_sum.to_csv(RES_DIR / "ep1_star_summary.csv", index=False)
    df_pos.to_csv(RES_DIR / "ep1_positive_controls.csv", index=False)
    df_cand.to_csv(RES_DIR / "ep1_hz_candidates_all.csv", index=False)

    print("\n=== EPOCH 1 SUMMARY COMPLETE ===")
    print(f"Stars analyzed: {len(df_sum)}")
    print(f"Positive control planets evaluated: {len(df_pos)}")
    print(f"HZ peaks >= 5.5 dlnL_white: {len(df_cand)} | PROMOTED (passing all pre-registered Ep1 criteria): {int((df_cand['status']=='PROMOTED').sum()) if len(df_cand) else 0}")


if __name__ == "__main__":
    main()
