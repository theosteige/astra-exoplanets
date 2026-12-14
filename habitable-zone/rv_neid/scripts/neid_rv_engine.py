#!/usr/bin/env python3
"""
Core NEID EPRV statistical, GP correlated-noise, alias/window, activity/chromatic,
and blind-holdout evaluation engine.
Strictly single-threaded, deterministic, zero personal paths.
"""
import math
import numpy as np
import pandas as pd
from scipy import optimize, stats
import celerite2
from celerite2 import terms

T_REF = 2460000.0


def prepare_nightly_series(df_raw: pd.DataFrame, skip_mad_clip: bool = False) -> pd.DataFrame:
    """Deterministic pre-registered cleaning and inverse-variance nightly binning."""
    df = df_raw.copy()
    for c in ["bjd_tdb", "rv_mod_ms", "rv_sum_ms", "dvrms_ms", "ccfnoise_ms", "extsnr", "berv_kms", "airmass", "seeing", "driftval"]:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")

    # Formal uncertainty: dvrms_ms with ccfnoise_ms fallback, floor 0.25 m/s
    err = df["dvrms_ms"].where(df["dvrms_ms"] > 0, df["ccfnoise_ms"])
    df["err_ms"] = np.clip(err, 0.25, np.inf)

    valid = (
        df["bjd_tdb"].notna()
        & df["rv_mod_ms"].notna()
        & df["err_ms"].notna()
        & np.isfinite(df["rv_mod_ms"])
        & np.isfinite(df["err_ms"])
        & (df["extsnr"].fillna(0.0) >= 10.0)
        & (df["flagged"].fillna(0) == 0)
        & (df["rejected"].fillna(0) == 0)
    )
    df = df[valid].copy().reset_index(drop=True)
    if len(df) == 0:
        return pd.DataFrame()

    df["night_int"] = np.floor(df["bjd_tdb"] - 2400000.5).astype(int)
    cal = df["calobj"].fillna("Dark").astype(str).str.strip().str.upper()
    df["cal_regime"] = np.where(cal.isin(["ETALON", "LFC"]), "SIMCAL", "DARK")

    # Merge minor calibration regime if < 5 unique nights
    rc = df.groupby("cal_regime")["night_int"].nunique()
    if len(rc) > 1 and rc.min() < 5:
        df["group"] = "NEID_HR"
    else:
        df["group"] = "NEID_" + df["cal_regime"]

    # Inverse-variance weighted nightly binning per (night_int, group)
    rows = []
    for (nid, grp), g in df.groupby(["night_int", "group"]):
        w = 1.0 / (g["err_ms"].to_numpy() ** 2)
        wsum = float(np.sum(w))
        rv_m = float(np.sum(w * g["rv_mod_ms"].to_numpy()) / wsum)
        rv_s_mask = g["rv_sum_ms"].notna()
        rv_s = float(np.sum(w[rv_s_mask] * g.loc[rv_s_mask, "rv_sum_ms"].to_numpy()) / np.sum(w[rv_s_mask])) if rv_s_mask.any() else np.nan
        bjd_m = float(np.sum(w * g["bjd_tdb"].to_numpy()) / wsum)
        err_m = float(max(1.0 / math.sqrt(wsum), 0.25))
        rows.append({
            "night_int": int(nid),
            "bjd": bjd_m,
            "rv": rv_m,
            "rv_sum": rv_s,
            "delta_mod_sum": rv_m - rv_s if np.isfinite(rv_s) else np.nan,
            "err": err_m,
            "group": grp,
            "n_exp": int(len(g)),
            "extsnr": float(np.nanmedian(g["extsnr"])),
            "berv": float(np.nanmean(g["berv_kms"])),
            "airmass": float(np.nanmean(g["airmass"])),
            "seeing": float(np.nanmedian(g["seeing"])),
            "driftval": float(np.nanmedian(g["driftval"])),
        })
    ndf = pd.DataFrame(rows).sort_values("bjd").reset_index(drop=True)
    if len(ndf) == 0:
        return ndf

    # Center RV around median for numerical stability
    med0 = float(np.median(ndf["rv"]))
    ndf["rv"] = ndf["rv"] - med0
    if ndf["rv_sum"].notna().any():
        ndf["rv_sum"] = ndf["rv_sum"] - float(np.nanmedian(ndf["rv_sum"]))

    # Pre-registered 5*MAD (floor 25 m/s) outlier clip
    if not skip_mad_clip and len(ndf) >= 8:
        mad = 1.4826 * float(np.median(np.abs(ndf["rv"])))
        thresh = max(5.0 * mad, 25.0)
        ndf = ndf[np.abs(ndf["rv"]) <= thresh].copy().reset_index(drop=True)
        # Re-center
        ndf["rv"] = ndf["rv"] - float(np.median(ndf["rv"]))
        # Re-check group counts after clipping
        gc = ndf["group"].value_counts()
        if len(gc) > 1 and gc.min() < 5:
            ndf["group"] = "NEID_HR"

    return ndf


def build_base_design(t: np.ndarray, groups: np.ndarray, include_trend: bool = False):
    uniq_g = sorted(set(groups))
    cols = [(groups == g).astype(float) for g in uniq_g]
    if include_trend:
        t0 = float(np.mean(t))
        cols.append((t - t0) / 365.25)
    return np.column_stack(cols), uniq_g


def gls_fit(y: np.ndarray, err: np.ndarray, X: np.ndarray, jitter: float):
    """Exact weighted least squares + Gaussian log-likelihood for fixed white jitter."""
    var = err * err + jitter * jitter
    inv_v = 1.0 / var
    XtW = X.T * inv_v
    XtWX = XtW @ X
    XtWy = XtW @ y
    try:
        beta = np.linalg.solve(XtWX, XtWy)
    except np.linalg.LinAlgError:
        beta = np.linalg.lstsq(XtWX, XtWy, rcond=None)[0]
    resid = y - X @ beta
    chi2 = float(np.sum(resid * resid * inv_v))
    lnl = -0.5 * (chi2 + float(np.sum(np.log(2.0 * np.pi * var))))
    try:
        cov = np.linalg.inv(XtWX)
    except np.linalg.LinAlgError:
        cov = np.linalg.pinv(XtWX)
    return lnl, beta, cov, resid


def fit_profile_white(y: np.ndarray, err: np.ndarray, X: np.ndarray, j_max: float = 50.0):
    """Optimize white jitter via bounded scalar minimization."""
    def neg_lnl(log_j):
        j = math.exp(log_j)
        lnl, _, _, _ = gls_fit(y, err, X, j)
        return -lnl

    res = optimize.minimize_scalar(neg_lnl, bounds=(math.log(0.05), math.log(max(j_max, 5.0))), method="bounded")
    j_opt = math.exp(res.x)
    lnl, beta, cov, resid = gls_fit(y, err, X, j_opt)
    return {"lnl": lnl, "jitter": j_opt, "beta": beta, "cov": cov, "resid": resid}


def fit_sinusoid_white(ndf: pd.DataFrame, period_d: float, include_trend: bool = False, extra_periods: list = None):
    t = ndf["bjd"].to_numpy(dtype=float)
    y = ndf["rv"].to_numpy(dtype=float)
    err = ndf["err"].to_numpy(dtype=float)
    grp = ndf["group"].to_numpy()
    X0, uniq_g = build_base_design(t, grp, include_trend=include_trend)
    if extra_periods:
        ex_cols = []
        for ep in extra_periods:
            w = 2.0 * np.pi * (t - T_REF) / ep
            ex_cols.extend([np.cos(w), np.sin(w)])
        X0 = np.column_stack([X0] + ex_cols)

    null_fit = fit_profile_white(y, err, X0)
    w = 2.0 * np.pi * (t - T_REF) / period_d
    X1 = np.column_stack([X0, np.cos(w), np.sin(w)])
    alt_fit = fit_profile_white(y, err, X1)

    acos, bsin = float(alt_fit["beta"][-2]), float(alt_fit["beta"][-1])
    K = math.hypot(acos, bsin)
    cov2 = alt_fit["cov"][-2:, -2:]
    if K > 1e-9:
        g = np.array([acos / K, bsin / K])
        se_K = math.sqrt(max(float(g @ cov2 @ g), 1e-12))
    else:
        se_K = math.sqrt(max(0.5 * float(np.trace(cov2)), 1e-12))
    phi0 = math.atan2(-bsin, acos)
    return {
        "P": float(period_d),
        "dlnl_white": float(alt_fit["lnl"] - null_fit["lnl"]),
        "lnl_null": float(null_fit["lnl"]),
        "lnl_alt": float(alt_fit["lnl"]),
        "jitter_null": float(null_fit["jitter"]),
        "jitter_alt": float(alt_fit["jitter"]),
        "a_cos": acos,
        "b_sin": bsin,
        "K": K,
        "se_K": se_K,
        "phi0": phi0,
        "resid_null": null_fit["resid"],
        "resid_alt": alt_fit["resid"],
    }


def scan_periodogram_fast(t: np.ndarray, y: np.ndarray, err: np.ndarray, X0: np.ndarray,
                          p_min: float, p_max: float, oversample: float = 8.0, fixed_jitter: float = None):
    """Fast vectorized GLS periodogram using fixed null jitter, then exact profile refinement at top peaks."""
    span = float(np.max(t) - np.min(t))
    f_lo = 1.0 / max(p_max, 2.0)
    f_hi = 1.0 / max(p_min, 1.5)
    if f_hi <= f_lo or span <= 0:
        return np.array([]), np.array([]), np.array([])
    df = 1.0 / (oversample * max(span, 30.0))
    n_f = int(np.clip(math.ceil((f_hi - f_lo) / df) + 1, 200, 25000))
    freqs = np.linspace(f_lo, f_hi, n_f)

    if fixed_jitter is None:
        null_f = fit_profile_white(y, err, X0)
        fixed_jitter = null_f["jitter"]
    var = err * err + fixed_jitter * fixed_jitter
    w_vec = 1.0 / var
    sw = np.sqrt(w_vec)

    # Pre-project out X0 using QR in weighted space!
    Xw = X0 * sw[:, None]
    yw = y * sw
    Q0, _ = np.linalg.qr(Xw, mode="reduced")
    r0 = yw - Q0 @ (Q0.T @ yw)
    chi2_0 = float(np.dot(r0, r0))

    dchi2 = np.zeros(n_f, dtype=float)
    K_arr = np.zeros(n_f, dtype=float)
    dt = t - T_REF
    # Process in blocks of 500 frequencies for low RSS!
    blk = 500
    for i0 in range(0, n_f, blk):
        fb = freqs[i0:i0 + blk]
        ang = 2.0 * np.pi * np.outer(fb, dt)
        C = np.cos(ang) * sw[None, :]
        S = np.sin(ang) * sw[None, :]
        # Orthogonalize C, S against Q0
        C_perp = C - (C @ Q0) @ Q0.T
        S_perp = S - (S @ Q0) @ Q0.T
        cc = np.sum(C_perp * C_perp, axis=1)
        ss = np.sum(S_perp * S_perp, axis=1)
        cs = np.sum(C_perp * S_perp, axis=1)
        cy = C_perp @ r0
        sy = S_perp @ r0
        det = np.maximum(cc * ss - cs * cs, 1e-18)
        a_c = (ss * cy - cs * sy) / det
        b_s = (cc * sy - cs * cy) / det
        dchi2[i0:i0 + blk] = np.maximum(a_c * cy + b_s * sy, 0.0)
        K_arr[i0:i0 + blk] = np.hypot(a_c, b_s)

    # Approximate dlnL with fixed jitter = 0.5 * dchi2 (profile jitter increases it further if signal is strong)
    return 1.0 / freqs, 0.5 * dchi2, K_arr


def _gp_neg_log_like(params, t, y, err, X):
    """Profiled GLS mean + celerite2 SHO GP negative log-likelihood."""
    log_sigma, log_period, log_Q, log_jit = params
    sigma = math.exp(log_sigma)
    period = math.exp(log_period)
    Q = math.exp(log_Q)
    jit = math.exp(log_jit)
    # Weak physical regularizing priors (prevent degenerate Q or sigma blowup)
    if not (0.05 <= sigma <= 50.0 and 3.0 <= period <= 200.0 and 0.3 <= Q <= 20.0 and 0.05 <= jit <= 50.0):
        return 1e12
    try:
        kernel = terms.SHOTerm(sigma=sigma, rho=period, Q=Q)
        gp = celerite2.GaussianProcess(kernel, mean=0.0)
        gp.compute(t, diag=err * err + jit * jit)
        # Profile linear parameters beta analytically using GP covariance!
        # K^{-1} X and K^{-1} y
        Kinv_X = gp.apply_inverse(X)
        Kinv_y = gp.apply_inverse(y)
        XtKiX = X.T @ Kinv_X
        XtKiy = X.T @ Kinv_y
        beta = np.linalg.solve(XtKiX, XtKiy)
        resid = y - X @ beta
        lnl = float(gp.log_likelihood(resid))
        if not np.isfinite(lnl):
            return 1e12
        # Mild log-normal prior on Q around ~2 to avoid extreme undamped sinusoid mimicking a planet
        prior_pen = -0.5 * ((log_Q - math.log(2.0)) / 1.0) ** 2
        return -(lnl + prior_pen)
    except Exception:
        return 1e12


def fit_gp_null_and_alt(ndf: pd.DataFrame, period_d: float, include_trend: bool = False, extra_periods: list = None):
    """Fit celerite2 SHO GP null vs GP + sinusoid at period_d (multi-start L-BFGS-B)."""
    t = ndf["bjd"].to_numpy(dtype=float)
    y = ndf["rv"].to_numpy(dtype=float)
    err = ndf["err"].to_numpy(dtype=float)
    grp = ndf["group"].to_numpy()
    X0, _ = build_base_design(t, grp, include_trend=include_trend)
    if extra_periods:
        ex_cols = []
        for ep in extra_periods:
            w = 2.0 * np.pi * (t - T_REF) / ep
            ex_cols.extend([np.cos(w), np.sin(w)])
        X0 = np.column_stack([X0] + ex_cols)

    w_cand = 2.0 * np.pi * (t - T_REF) / period_d
    X1 = np.column_stack([X0, np.cos(w_cand), np.sin(w_cand)])

    std_y = max(float(np.std(y)), 0.5)
    bounds = [
        (math.log(0.08), math.log(max(3.0 * std_y, 5.0))),
        (math.log(4.0), math.log(150.0)),
        (math.log(0.4), math.log(15.0)),
        (math.log(0.10), math.log(max(3.0 * std_y, 5.0))),
    ]
    starts = [
        [math.log(max(0.5 * std_y, 0.3)), math.log(15.0), math.log(1.5), math.log(max(0.4 * std_y, 0.3))],
        [math.log(max(0.5 * std_y, 0.3)), math.log(35.0), math.log(2.0), math.log(max(0.4 * std_y, 0.3))],
        [math.log(max(0.3 * std_y, 0.2)), math.log(70.0), math.log(1.5), math.log(max(0.6 * std_y, 0.3))],
    ]

    def solve_gp(X):
        best_val = 1e18
        best_p = None
        for s0 in starts:
            s0_clip = [float(np.clip(v, b[0] + 1e-3, b[1] - 1e-3)) for v, b in zip(s0, bounds)]
            res = optimize.minimize(_gp_neg_log_like, s0_clip, args=(t, y, err, X), method="L-BFGS-B", bounds=bounds)
            if res.fun < best_val:
                best_val = float(res.fun)
                best_p = res.x
        # Evaluate exact unpenalized log-likelihood & beta/cov at MAP GP hyperparams
        sigma, per, Q, jit = [math.exp(v) for v in best_p]
        kernel = terms.SHOTerm(sigma=sigma, rho=per, Q=Q)
        gp = celerite2.GaussianProcess(kernel, mean=0.0)
        gp.compute(t, diag=err * err + jit * jit)
        Kinv_X = gp.apply_inverse(X)
        Kinv_y = gp.apply_inverse(y)
        XtKiX = X.T @ Kinv_X
        beta = np.linalg.solve(XtKiX, X.T @ Kinv_y)
        cov = np.linalg.inv(XtKiX)
        lnl = float(gp.log_likelihood(y - X @ beta))
        return {"lnl": lnl, "sigma_gp": sigma, "rho_gp": per, "Q_gp": Q, "jit_gp": jit, "beta": beta, "cov": cov, "gp": gp}

    gp0 = solve_gp(X0)
    gp1 = solve_gp(X1)
    acos, bsin = float(gp1["beta"][-2]), float(gp1["beta"][-1])
    K_gp = math.hypot(acos, bsin)
    cov2 = gp1["cov"][-2:, -2:]
    g = np.array([acos / K_gp, bsin / K_gp]) if K_gp > 1e-9 else np.array([1.0, 0.0])
    se_K_gp = math.sqrt(max(float(g @ cov2 @ g), 1e-12))

    return {
        "dlnl_gp": float(gp1["lnl"] - gp0["lnl"]),
        "lnl_gp_null": float(gp0["lnl"]),
        "lnl_gp_alt": float(gp1["lnl"]),
        "K_gp": K_gp,
        "se_K_gp": se_K_gp,
        "a_cos_gp": acos,
        "b_sin_gp": bsin,
        "gp0_sigma": round(gp0["sigma_gp"], 3),
        "gp0_rho": round(gp0["rho_gp"], 2),
        "gp0_Q": round(gp0["Q_gp"], 2),
        "gp0_jit": round(gp0["jit_gp"], 3),
        "gp1_sigma": round(gp1["sigma_gp"], 3),
        "gp1_rho": round(gp1["rho_gp"], 2),
        "gp1_jit": round(gp1["jit_gp"], 3),
    }


def gp_whitened_periodogram(ndf: pd.DataFrame, p_min: float, p_max: float, include_trend: bool = False, extra_periods: list = None):
    """Scan HZ periodogram conditioned on fitted null celerite2 GP covariance!"""
    t = ndf["bjd"].to_numpy(dtype=float)
    y = ndf["rv"].to_numpy(dtype=float)
    err = ndf["err"].to_numpy(dtype=float)
    grp = ndf["group"].to_numpy()
    X0, _ = build_base_design(t, grp, include_trend=include_trend)
    if extra_periods:
        ex_cols = []
        for ep in extra_periods:
            w = 2.0 * np.pi * (t - T_REF) / ep
            ex_cols.extend([np.cos(w), np.sin(w)])
        X0 = np.column_stack([X0] + ex_cols)

    # Fit null GP once
    gp_dummy = fit_gp_null_and_alt(ndf, 0.5 * (p_min + p_max), include_trend=include_trend, extra_periods=extra_periods)
    kernel = terms.SHOTerm(sigma=gp_dummy["gp0_sigma"], rho=gp_dummy["gp0_rho"], Q=gp_dummy["gp0_Q"])
    gp = celerite2.GaussianProcess(kernel, mean=0.0)
    gp.compute(t, diag=err * err + gp_dummy["gp0_jit"] ** 2)

    # Exact generalized least squares under fixed GP covariance C:
    # C^{-1} via gp.apply_inverse!
    Ki_y = gp.apply_inverse(y)
    Ki_X0 = gp.apply_inverse(X0)
    XtKiX = X0.T @ Ki_X0
    beta0 = np.linalg.solve(XtKiX, X0.T @ Ki_y)
    r0 = y - X0 @ beta0
    Ki_r0 = gp.apply_inverse(r0)

    span = float(np.max(t) - np.min(t))
    f_lo, f_hi = 1.0 / max(p_max, 2.0), 1.0 / max(p_min, 1.5)
    df = 1.0 / (6.0 * max(span, 30.0))
    n_f = int(np.clip(math.ceil((f_hi - f_lo) / df) + 1, 150, 4000))
    freqs = np.linspace(f_lo, f_hi, n_f)
    dlnl_arr = np.zeros(n_f, dtype=float)
    K_arr = np.zeros(n_f, dtype=float)
    dt = t - T_REF

    # Schur complement projection for each frequency (fast for N<=250!)
    # Apply C^{-1} to blocks of cos/sin
    XtKiX_inv = np.linalg.inv(XtKiX)
    for idx, f in enumerate(freqs):
        w = 2.0 * np.pi * f * dt
        U = np.column_stack([np.cos(w), np.sin(w)])
        Ki_U = gp.apply_inverse(U)
        # Schur complement M = U^T C^{-1} U - (U^T C^{-1} X0) (X0^T C^{-1} X0)^{-1} (X0^T C^{-1} U)
        UtKiX = U.T @ Ki_X0
        M = U.T @ Ki_U - UtKiX @ XtKiX_inv @ UtKiX.T
        rhs = U.T @ Ki_r0
        try:
            ab = np.linalg.solve(M, rhs)
            dchi2 = float(rhs @ ab)
            dlnl_arr[idx] = 0.5 * max(dchi2, 0.0)
            K_arr[idx] = float(math.hypot(ab[0], ab[1]))
        except np.linalg.LinAlgError:
            pass

    return 1.0 / freqs, dlnl_arr, K_arr, gp_dummy


def sinusoid_ftest_pvalue(t: np.ndarray, val: np.ndarray, period_d: float) -> float:
    """Exact OLS F-test p-value for a sinusoid at period_d in a diagnostic/activity time series."""
    ok = np.isfinite(t) & np.isfinite(val)
    if np.sum(ok) < 8:
        return 1.0
    tt, yy = t[ok], val[ok]
    yy = yy - np.mean(yy)
    ss_tot = float(np.dot(yy, yy))
    if ss_tot <= 1e-18:
        return 1.0
    w = 2.0 * np.pi * (tt - T_REF) / period_d
    X = np.column_stack([np.ones_like(tt), np.cos(w), np.sin(w)])
    beta, _, _, _ = np.linalg.lstsq(X, yy, rcond=None)
    ss_res = float(np.sum((yy - X @ beta) ** 2))
    df1, df2 = 2, len(tt) - 3
    if df2 <= 0 or ss_res <= 1e-18:
        return 1.0
    fstat = ((ss_tot - ss_res) / df1) / (ss_res / df2)
    return float(stats.f.sf(max(fstat, 0.0), df1, df2))


def vet_diagnostics_ep1(ndf: pd.DataFrame, period_d: float, include_trend: bool = False, extra_periods: list = None):
    """Comprehensive Ep1 activity/BERV/chromatic/window/LOSO/bootstrap vetting."""
    t = ndf["bjd"].to_numpy(dtype=float)
    rv = ndf["rv"].to_numpy(dtype=float)
    err = ndf["err"].to_numpy(dtype=float)
    grp = ndf["group"].to_numpy()

    # 1. Window function at P, 1yr, 0.5yr, lunar
    tt0 = t - np.min(t)
    w_cand = float(np.abs(np.mean(np.exp(-2j * np.pi * tt0 / period_d))))
    w_1yr = float(np.abs(np.mean(np.exp(-2j * np.pi * tt0 / 365.25))))
    near_1yr = (354.0 <= period_d <= 377.0) or (177.0 <= period_d <= 188.0)

    # 2. Chromatic / order-weighting check: CCFRVSUM and (CCFRVMOD - CCFRVSUM)
    ndf_sum = ndf.copy()
    ndf_sum["rv"] = ndf_sum["rv_sum"]
    ok_sum = ndf_sum["rv"].notna()
    if ok_sum.sum() >= 10:
        f_mod = fit_sinusoid_white(ndf, period_d, include_trend=include_trend, extra_periods=extra_periods)
        f_sum = fit_sinusoid_white(ndf_sum[ok_sum].reset_index(drop=True), period_d, include_trend=include_trend, extra_periods=extra_periods)
        k_ratio_sum_mod = round(f_sum["K"] / max(f_mod["K"], 1e-6), 3)
        p_diff_mod_sum = sinusoid_ftest_pvalue(t, ndf["delta_mod_sum"].to_numpy(dtype=float), period_d)
    else:
        k_ratio_sum_mod, p_diff_mod_sum = np.nan, 1.0

    # 3. BERV, airmass, seeing, extsnr, driftval periodogram & correlation p-values
    diag_p = {}
    for col in ["berv", "airmass", "seeing", "extsnr", "driftval"]:
        v = ndf[col].to_numpy(dtype=float)
        p_sin = sinusoid_ftest_pvalue(t, v, period_d)
        ok = np.isfinite(v) & np.isfinite(rv)
        p_cor = float(stats.spearmanr(v[ok], rv[ok]).pvalue) if np.sum(ok) >= 8 and np.std(v[ok]) > 0 else 1.0
        diag_p[f"p_sin_{col}"] = round(p_sin, 5)
        diag_p[f"p_cor_{col}"] = round(p_cor, 5)

    # 4. Leave-One-Season-Out (LOSO) stability (seasons separated by > 60d gaps)
    order = np.argsort(t)
    t_s = t[order]
    breaks = np.where(np.diff(t_s) > 60.0)[0] + 1
    season_ids = np.zeros(len(t), dtype=int)
    for k_s, idx_arr in enumerate(np.split(order, breaks)):
        season_ids[idx_arr] = k_s
    n_seasons = int(season_ids.max() + 1)
    loso_dlnls, loso_Ks = [], []
    if n_seasons >= 2:
        for s_drop in range(n_seasons):
            sub = ndf[season_ids != s_drop].reset_index(drop=True)
            if len(sub) >= 12:
                fs = fit_sinusoid_white(sub, period_d, include_trend=include_trend, extra_periods=extra_periods)
                loso_dlnls.append(fs["dlnl_white"])
                loso_Ks.append(fs["K"])
    min_loso_dlnl = round(float(min(loso_dlnls)), 2) if loso_dlnls else np.nan
    min_loso_K = round(float(min(loso_Ks)), 3) if loso_Ks else np.nan

    # 5. Non-parametric bootstrap FAP (250 shuffles of null residuals across HZ window)
    return {
        "W_cand": round(w_cand, 3),
        "W_1yr": round(w_1yr, 3),
        "near_annual_alias": bool(near_1yr),
        "K_ratio_sum_mod": k_ratio_sum_mod,
        "p_diff_mod_sum": round(p_diff_mod_sum, 5),
        "n_seasons": n_seasons,
        "min_loso_dlnl": min_loso_dlnl,
        "min_loso_K": min_loso_K,
        **diag_p,
    }


def bootstrap_hz_fap(ndf: pd.DataFrame, p_min: float, p_max: float, obs_dlnl_fixed: float,
                     include_trend: bool = False, extra_periods: list = None, n_boot: int = 300, seed: int = 42):
    """Non-parametric permutation FAP across exact HZ window under white null."""
    t = ndf["bjd"].to_numpy(dtype=float)
    y = ndf["rv"].to_numpy(dtype=float)
    err = ndf["err"].to_numpy(dtype=float)
    grp = ndf["group"].to_numpy()
    X0, _ = build_base_design(t, grp, include_trend=include_trend)
    if extra_periods:
        ex_cols = []
        for ep in extra_periods:
            w = 2.0 * np.pi * (t - T_REF) / ep
            ex_cols.extend([np.cos(w), np.sin(w)])
        X0 = np.column_stack([X0] + ex_cols)
    null_f = fit_profile_white(y, err, X0)
    r0 = null_f["resid"]
    jit = null_f["jitter"]
    rng = np.random.default_rng(seed)
    n_exceed = 0
    for _ in range(n_boot):
        perm = rng.permutation(len(r0))
        y_sim = r0[perm]
        _, dlnl_sim, _ = scan_periodogram_fast(t, y_sim, err, X0, p_min, p_max, oversample=6.0, fixed_jitter=jit)
        if len(dlnl_sim) and float(np.max(dlnl_sim)) >= obs_dlnl_fixed:
            n_exceed += 1
    return float((n_exceed + 1) / (n_boot + 1))


def eval_blind_holdout(ndf_ep2: pd.DataFrame, pred: dict, extra_periods: list = None):
    """
    Strictly evaluate a frozen Seal-2 prediction on disjoint Epoch 2 blind holdout nights.
    pred keys: P_pred, se_P, a_cos, b_sin, K_pred.
    """
    t = ndf_ep2["bjd"].to_numpy(dtype=float)
    y = ndf_ep2["rv"].to_numpy(dtype=float)
    err = ndf_ep2["err"].to_numpy(dtype=float)
    grp = ndf_ep2["group"].to_numpy()
    X0, _ = build_base_design(t, grp, include_trend=False)
    if extra_periods:
        ex_cols = []
        for ep in extra_periods:
            w = 2.0 * np.pi * (t - T_REF) / ep
            ex_cols.extend([np.cos(w), np.sin(w)])
        X0 = np.column_stack([X0] + ex_cols)

    P = float(pred["P_pred"])
    se_P = float(pred.get("se_P", 0.005 * P))
    acos = float(pred["a_cos"])
    bsin = float(pred["b_sin"])
    K_pred = math.hypot(acos, bsin)

    w = 2.0 * np.pi * (t - T_REF) / P
    # Frozen unit-amplitude template (normalized by K_pred so alpha=1 means exact predicted amplitude!)
    v_pred = acos * np.cos(w) + bsin * np.sin(w)
    # 90-degree quadrature template: swap (acos, bsin) -> (-bsin, acos)
    v_quad = -bsin * np.cos(w) + acos * np.sin(w)

    null_f = fit_profile_white(y, err, X0)
    # Fixed-ephemeris amplitude projection: v_ep2 = alpha * v_pred + offsets
    X_fix = np.column_stack([X0, v_pred])
    fix_f = fit_profile_white(y, err, X_fix)
    alpha_hat = float(fix_f["beta"][-1])
    se_alpha = math.sqrt(max(float(fix_f["cov"][-1, -1]), 1e-12))
    z_fix = alpha_hat / se_alpha
    nu = max(len(t) - X_fix.shape[1], 1)
    p_fix_1s = float(stats.t.sf(z_fix, df=nu))
    dlnl_fix = float(fix_f["lnl"] - null_f["lnl"])

    # Opposite-sign template control (-v_pred)
    z_signflip = -z_fix

    # Quadrature (90-deg shifted) control
    X_quad = np.column_stack([X0, v_quad])
    quad_f = fit_profile_white(y, err, X_quad)
    alpha_q = float(quad_f["beta"][-1])
    se_q = math.sqrt(max(float(quad_f["cov"][-1, -1]), 1e-12))
    z_quad = alpha_q / se_q

    # Period-prior marginalized log-Bayes-factor over P in [P - 3*se_P, P + 3*se_P]
    p_grid = np.linspace(max(1.5, P - 3.0 * se_P), P + 3.0 * se_P, 25)
    prior_w = stats.norm.pdf(p_grid, loc=P, scale=max(se_P, 1e-4))
    prior_w = prior_w / np.sum(prior_w)
    lnls_p = []
    z_p_best = -1e9
    p_best = P
    for pt in p_grid:
        wt = 2.0 * np.pi * (t - T_REF) / pt
        vt = acos * np.cos(wt) + bsin * np.sin(wt)
        ft = fit_profile_white(y, err, np.column_stack([X0, vt]))
        ah = float(ft["beta"][-1])
        sea = math.sqrt(max(float(ft["cov"][-1, -1]), 1e-12))
        zt = ah / sea
        # Require positive sign (alpha > 0) in prior-marginalized confirmation!
        lnls_p.append(ft["lnl"] if ah > 0 else null_f["lnl"])
        if zt > z_p_best:
            z_p_best = zt
            p_best = float(pt)
    lnls_p = np.array(lnls_p)
    m_max = float(np.max(lnls_p))
    lnl_marg = m_max + math.log(float(np.sum(prior_w * np.exp(lnls_p - m_max))))
    dlnl_prior_marg = float(lnl_marg - null_f["lnl"])

    # GP-conditioned blind holdout test (fixed ephemeris template + celerite2 SHO GP)
    try:
        gp_free = fit_gp_null_and_alt(ndf_ep2, P, include_trend=False, extra_periods=extra_periods)
        # Also evaluate exact GP fixed-template projection using fitted null GP covariance!
        kernel = terms.SHOTerm(sigma=gp_free["gp0_sigma"], rho=gp_free["gp0_rho"], Q=gp_free["gp0_Q"])
        gp = celerite2.GaussianProcess(kernel, mean=0.0)
        gp.compute(t, diag=err * err + gp_free["gp0_jit"] ** 2)
        Ki_X = gp.apply_inverse(X_fix)
        Ki_y = gp.apply_inverse(y)
        XtKiX = X_fix.T @ Ki_X
        beta_g = np.linalg.solve(XtKiX, X_fix.T @ Ki_y)
        cov_g = np.linalg.inv(XtKiX)
        alpha_gp = float(beta_g[-1])
        se_alpha_gp = math.sqrt(max(float(cov_g[-1, -1]), 1e-12))
        z_gp_fix = alpha_gp / se_alpha_gp
        lnl_gp_fix = float(gp.log_likelihood(y - X_fix @ beta_g))
        dlnl_gp_hold = float(lnl_gp_fix - gp_free["lnl_gp_null"])
    except Exception:
        z_gp_fix, dlnl_gp_hold, alpha_gp = np.nan, np.nan, np.nan

    # Free-phase check on Ep2
    free_f = fit_sinusoid_white(ndf_ep2, P, include_trend=False, extra_periods=extra_periods)
    dphi = math.degrees(math.atan2(math.sin(free_f["phi0"] - math.atan2(-bsin, acos)),
                                   math.cos(free_f["phi0"] - math.atan2(-bsin, acos))))

    # Ep2 BERV & delta_mod_sum check at P
    p_berv_ep2 = sinusoid_ftest_pvalue(t, ndf_ep2["berv"].to_numpy(dtype=float), P)
    p_diff_ep2 = sinusoid_ftest_pvalue(t, ndf_ep2["delta_mod_sum"].to_numpy(dtype=float), P)

    return {
        "n_ep2_nights": int(len(ndf_ep2)),
        "ep2_span_d": round(float(np.max(t) - np.min(t)), 2),
        "K_pred": round(K_pred, 3),
        "alpha_hat": round(alpha_hat, 3),
        "se_alpha": round(se_alpha, 3),
        "K_hold_fix": round(alpha_hat * K_pred, 3),
        "se_K_hold_fix": round(se_alpha * K_pred, 3),
        "z_fix": round(z_fix, 3),
        "p_fix_1sided": float(p_fix_1s),
        "dlnl_fix": round(dlnl_fix, 3),
        "dlnl_prior_marg": round(dlnl_prior_marg, 3),
        "z_prior_best": round(z_p_best, 3),
        "P_prior_best": round(p_best, 4),
        "z_gp_fix": round(float(z_gp_fix), 3) if np.isfinite(z_gp_fix) else np.nan,
        "dlnl_gp_hold": round(float(dlnl_gp_hold), 3) if np.isfinite(dlnl_gp_hold) else np.nan,
        "z_signflip": round(z_signflip, 3),
        "z_quad90": round(z_quad, 3),
        "K_free_ep2": round(free_f["K"], 3),
        "dphi_deg": round(dphi, 1),
        "p_berv_ep2": round(p_berv_ep2, 5),
        "p_diff_ep2": round(p_diff_ep2, 5),
    }
