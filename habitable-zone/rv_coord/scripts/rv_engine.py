#!/usr/bin/env python3
"""Core statistical, GP activity-modeling (celerite2), cleaning, and blind-holdout
confirmation library for rv_coord.

Frozen sign convention across ALL scripts and seals:
  v_pred(t) = a_cos * cos(2*pi*(t - t_ref_bjd)/P) + b_sin * sin(2*pi*(t - t_ref_bjd)/P)
  where t is in BJD TDB, t_ref_bjd = 2458000.0, and v is in m/s.
"""
import concurrent.futures
import io
import math
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.io.votable import parse_single_table
from scipy.optimize import minimize, minimize_scalar
from scipy.special import logsumexp
from scipy.stats import f as f_dist, t as t_dist
import celerite2
from celerite2 import terms

warnings.filterwarnings("ignore")

T_REF_BJD = 2458000.0
ESO_TAP = "https://archive.eso.org/tap_obs/sync"
ESPRESSO_SCIENCE_MJD_MIN = 58390.0  # 2018-09-29; excludes commissioning jumps (e.g. HD 85512 1.6 km/s offset!)


def angsep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1 = np.deg2rad(ra1), np.deg2rad(dec1)
    r2, d2 = np.deg2rad(ra2), np.deg2rad(dec2)
    a = np.sin(0.5 * (d2 - d1)) ** 2 + np.cos(d1) * np.cos(d2) * np.sin(0.5 * (r2 - r1)) ** 2
    return np.rad2deg(2.0 * np.arcsin(np.minimum(1.0, np.sqrt(a)))) * 3600.0


def kopparapu_hz(mass, rad, teff):
    tc = np.clip(teff, 2600.0, 7200.0)
    ts = tc - 5780.0
    lum = (rad ** 2) * ((teff / 5778.0) ** 4)
    def seff(s0, a, b, c, d):
        return s0 + a * ts + b * ts**2 + c * ts**3 + d * ts**4
    s_rv = seff(1.776, 2.136e-4, 2.533e-8, -1.332e-11, -3.097e-15)
    s_rg = seff(1.107, 1.332e-4, 1.580e-8, -8.308e-12, -1.931e-15)
    s_mg = seff(0.356, 6.171e-5, 1.698e-9, -3.198e-12, -5.575e-16)
    s_em = seff(0.320, 5.547e-5, 1.526e-9, -2.874e-12, -5.011e-16)
    def per(s):
        return 365.25636 * (np.sqrt(lum / s) ** 1.5) / np.sqrt(mass)
    return float(per(s_rv)), float(per(s_rg)), float(per(s_mg)), float(per(s_em))


def rv_amp_to_mearth(K_ms: float, P_days: float, Mstar_msun: float) -> float:
    if not (np.isfinite(K_ms) and np.isfinite(P_days) and np.isfinite(Mstar_msun) and Mstar_msun > 0 and P_days > 0):
        return np.nan
    k_1me = 0.089460 * (Mstar_msun ** (-2.0 / 3.0)) * ((P_days / 365.25636) ** (-1.0 / 3.0))
    return float(K_ms / k_1me)


def baluev_fap(z_max: float, f_span: float, t_span: float, n: int, p0: int) -> float:
    nu = max(n - p0, 4)
    nu1 = max(n - p0 - 2, 2)
    f_val = (nu1 / 2.0) * (z_max / max(1.0 - z_max, 1e-12))
    p_single = float(f_dist.sf(f_val, 2, nu1))
    w_eff = max(f_span * t_span, 1.0)
    gamma_ratio = math.exp(math.lgamma(nu / 2.0) - math.lgamma((nu - 1.0) / 2.0))
    tau = gamma_ratio * w_eff * ((1.0 - z_max) ** ((nu1 - 1.0) / 2.0)) * math.sqrt(max(z_max, 1e-15))
    fap = 1.0 - math.exp(-max(p_single + tau, 0.0))
    return float(min(max(fap, p_single), 1.0))


def spectral_window(t_rel: np.ndarray, freq: float) -> float:
    return float(np.abs(np.mean(np.exp(-2j * np.pi * freq * t_rel))))


def is_known_or_alias(P: float, span: float, known_periods: list) -> str:
    f = 1.0 / P
    df_tol = max(1.8 / span, 0.025 * f)
    for kp in known_periods:
        if kp is None or kp <= 0:
            continue
        fk = 1.0 / kp
        for tag, ft in [
            ("exact", fk), ("P/2", 2.0 * fk), ("P/3", 3.0 * fk), ("2P", 0.5 * fk),
            ("1d+", abs(fk + 1.0)), ("1d-", abs(fk - 1.0)),
            ("1yr+", abs(fk + 1.0 / 365.25)), ("1yr-", abs(fk - 1.0 / 365.25)),
        ]:
            if abs(f - ft) < df_tol:
                return f"{tag}({kp:.2f}d)"
    return ""


def check_common_alias(P: float) -> str:
    for name, ap in [("1yr", 365.25), ("0.5yr", 182.625), ("1/3yr", 121.75), ("lunar", 29.5306)]:
        if abs(P - ap) / ap < 0.035:
            return name
    return ""


def build_X0(d: pd.DataFrame, t_ref: float, known_periods: list, extra_cols=None, include_trend: bool = True) -> np.ndarray:
    t_rel = d["bjd"].to_numpy() - t_ref
    span = max(float(np.ptp(t_rel)), 1.0)
    groups = sorted(d["group"].unique()) if "group" in d.columns else ["G0"]
    if "group" in d.columns:
        cols = [(d["group"].to_numpy() == g).astype(float) for g in groups]
    else:
        cols = [np.ones_like(t_rel)]
    if include_trend and span > 60.0:
        cols.append(t_rel / span)
    for kp in known_periods:
        if kp is not None and kp > 0 and kp < 2.0 * span:
            om = 2.0 * np.pi / kp
            cols.append(np.cos(om * t_rel))
            cols.append(np.sin(om * t_rel))
    if extra_cols:
        for c in extra_cols:
            if c not in d.columns:
                continue
            v = d[c].to_numpy(dtype=float)
            if np.isfinite(v).sum() < 0.7 * len(v):
                continue
            med = float(np.nanmedian(v))
            v = np.where(np.isfinite(v), v, med)
            s = float(np.std(v))
            if s > 0:
                cols.append((v - np.mean(v)) / s)
    return np.column_stack(cols)


def fit_profile_jitter_loglik(y: np.ndarray, err: np.ndarray, X: np.ndarray):
    n, p = X.shape
    if n <= p + 2:
        return -np.inf, np.nan, np.zeros(p), np.full(n, np.nan)
    err2 = err ** 2

    def neg_ll(log_j):
        sj2 = math.exp(2.0 * log_j) if log_j > -12.0 else 0.0
        var = err2 + sj2
        inv_s = 1.0 / np.sqrt(var)
        Xw = X * inv_s[:, None]
        yw = y * inv_s
        beta, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
        res = y - X @ beta
        chi2 = float(np.sum((res ** 2) / var))
        return 0.5 * (chi2 + float(np.sum(np.log(2.0 * np.pi * var))))

    opt = minimize_scalar(neg_ll, bounds=(-12.0, 6.0), method="bounded")
    sj = 0.0 if opt.x <= -11.5 else math.exp(opt.x)
    nll0 = neg_ll(-15.0)
    if nll0 < opt.fun:
        sj = 0.0
        ll = -nll0
    else:
        ll = -opt.fun
    var = err2 + sj ** 2
    inv_s = 1.0 / np.sqrt(var)
    beta, _, _, _ = np.linalg.lstsq(X * inv_s[:, None], y * inv_s, rcond=None)
    resid = y - X @ beta
    return float(ll), float(sj), beta, resid


def fit_fixed_freq(t_rel, y, err, X0, freq, sigma_j):
    om = 2.0 * np.pi * freq
    X = np.column_stack([X0, np.cos(om * t_rel), np.sin(om * t_rel)])
    var = err ** 2 + sigma_j ** 2
    inv_s = 1.0 / np.sqrt(var)
    Xw = X * inv_s[:, None]
    yw = y * inv_s
    beta, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
    cov = np.linalg.pinv(Xw.T @ Xw)
    a, b = float(beta[-2]), float(beta[-1])
    K = math.hypot(a, b)
    c_ab = cov[-2:, -2:]
    if K > 1e-9:
        g = np.array([a / K, b / K])
        se_K = float(math.sqrt(max(float(g @ c_ab @ g), 1e-18)))
    else:
        se_K = float(math.sqrt(max(0.5 * float(np.trace(c_ab)), 1e-18)))
    return a, b, K, se_K, math.atan2(b, a)


def vectorized_gls(t_rel: np.ndarray, y: np.ndarray, err: np.ndarray, X0: np.ndarray, freqs: np.ndarray, sigma_j0: float):
    n = len(t_rel)
    p0 = X0.shape[1]
    nu1 = n - p0 - 2
    if nu1 <= 3:
        return None
    w = 1.0 / (err ** 2 + sigma_j0 ** 2)
    sw = np.sqrt(w)
    Xw = X0 * sw[:, None]
    Q0, _ = np.linalg.qr(Xw, mode="reduced")
    yw = y * sw
    yt = yw - Q0 @ (Q0.T @ yw)
    rss0 = float(np.dot(yt, yt))
    if rss0 <= 0:
        return None

    nf = len(freqs)
    power = np.zeros(nf, dtype=np.float64)
    a_arr = np.zeros(nf, dtype=np.float64)
    b_arr = np.zeros(nf, dtype=np.float64)
    chunk = 2000
    for i0 in range(0, nf, chunk):
        f_sub = freqs[i0:i0 + chunk]
        ang = 2.0 * np.pi * np.outer(t_rel, f_sub)
        C = np.cos(ang) * sw[:, None]
        S = np.sin(ang) * sw[:, None]
        Ct = C - Q0 @ (Q0.T @ C)
        St = S - Q0 @ (Q0.T @ S)
        cc = np.sum(Ct * Ct, axis=0)
        ss = np.sum(St * St, axis=0)
        cs = np.sum(Ct * St, axis=0)
        cy = yt @ Ct
        sy = yt @ St
        det = cc * ss - cs * cs
        good = det > 1e-12 * (cc * ss + 1e-30)
        a = np.zeros_like(det)
        b = np.zeros_like(det)
        a[good] = (ss[good] * cy[good] - cs[good] * sy[good]) / det[good]
        b[good] = (cc[good] * sy[good] - cs[good] * cy[good]) / det[good]
        drss = a * cy + b * sy
        power[i0:i0 + chunk] = np.clip(drss / rss0, 0.0, 0.999999)
        a_arr[i0:i0 + chunk] = a
        b_arr[i0:i0 + chunk] = b

    f_stat = (nu1 / 2.0) * (power / np.maximum(1.0 - power, 1e-12))
    dlnl_t = 0.5 * nu1 * np.log(1.0 / np.maximum(1.0 - power, 1e-12))
    return {"power": power, "f_stat": f_stat, "dlnl_t": dlnl_t, "a": a_arr, "b": b_arr, "nu1": nu1, "rss0": rss0}


# ======================== CELERITE2 GP ACTIVITY MODEL ========================

def _gp_profile_ll(params, t_sorted, y_sorted, err2_sorted, X_sorted):
    """Profile log-likelihood of y ~ N(X beta, K_GP + diag(err^2 + sj^2)) in O(N)."""
    log_sig, log_per, log_q0, log_sj = params
    sig = math.exp(log_sig)
    per = math.exp(log_per)
    q0 = math.exp(log_q0)
    sj2 = math.exp(2.0 * log_sj)
    kernel = terms.RotationTerm(sigma=sig, period=per, Q0=q0, dQ=0.5, f=0.5)
    gp = celerite2.GaussianProcess(kernel, mean=0.0)
    try:
        gp.compute(t_sorted, diag=err2_sorted + sj2)
        Kinv_X = gp.apply_inverse(X_sorted)
        Kinv_y = gp.apply_inverse(y_sorted)
        XtKinvX = X_sorted.T @ Kinv_X
        XtKinvy = X_sorted.T @ Kinv_y
        beta = np.linalg.lstsq(XtKinvX, XtKinvy, rcond=None)[0]
        resid = y_sorted - X_sorted @ beta
        ll = float(gp.log_likelihood(resid))
        if not np.isfinite(ll):
            return -1e12, beta, gp
        return ll, beta, gp
    except Exception:
        return -1e12, np.zeros(X_sorted.shape[1]), None


def fit_gp_model(t_rel: np.ndarray, y: np.ndarray, err: np.ndarray, X: np.ndarray,
                 p_rot_hints=(15.0, 40.0, 90.0), maxiter: int = 80):
    """Fit RotationTerm GP + white jitter + analytic linear GLS beta via multi-start L-BFGS-B."""
    order = np.argsort(t_rel)
    ts = np.asarray(t_rel[order], dtype=float)
    # Ensure strictly increasing timestamps for celerite2 (tiny jitter if duplicate)
    for i in range(1, len(ts)):
        if ts[i] <= ts[i - 1]:
            ts[i] = ts[i - 1] + 1e-6
    ys = np.asarray(y[order], dtype=float)
    err2s = np.asarray(err[order], dtype=float) ** 2
    Xs = np.asarray(X[order], dtype=float)

    std_y = max(float(np.std(ys)), 0.5)
    bounds = [
        (math.log(0.05), math.log(max(5.0 * std_y, 50.0))),  # log_sig
        (math.log(2.0), math.log(300.0)),                    # log_per
        (math.log(0.2), math.log(20.0)),                     # log_q0
        (math.log(0.05), math.log(max(3.0 * std_y, 30.0))),  # log_sj
    ]

    best_ll = -np.inf
    best_p = None
    best_beta = np.zeros(X.shape[1])
    for ph in p_rot_hints:
        p0 = [math.log(max(0.5 * std_y, 0.3)), math.log(np.clip(ph, 2.5, 250.0)), math.log(1.5), math.log(max(0.3 * std_y, 0.2))]
        def obj(p):
            ll, _, _ = _gp_profile_ll(p, ts, ys, err2s, Xs)
            # Weak regularizing prior favoring physically reasonable Q0 and avoiding degenerate spikes
            pen = 0.05 * (p[2] - math.log(1.5)) ** 2
            return -(ll - pen)
        res = minimize(obj, p0, method="L-BFGS-B", bounds=bounds, options={"maxiter": maxiter})
        ll, beta, _ = _gp_profile_ll(res.x, ts, ys, err2s, Xs)
        if ll > best_ll:
            best_ll = ll
            best_p = res.x
            best_beta = beta

    return {
        "ll": float(best_ll),
        "params": best_p,
        "sigma_gp": float(math.exp(best_p[0])) if best_p is not None else np.nan,
        "period_gp": float(math.exp(best_p[1])) if best_p is not None else np.nan,
        "Q0_gp": float(math.exp(best_p[2])) if best_p is not None else np.nan,
        "sigma_jit": float(math.exp(best_p[3])) if best_p is not None else np.nan,
        "beta": best_beta,
    }


def gp_whitened_periodogram(t_rel: np.ndarray, y: np.ndarray, err: np.ndarray, X0: np.ndarray,
                            freqs: np.ndarray, gp_params) -> dict:
    """Exact GLS periodogram under fixed celerite2 GP covariance K = K_GP + diag(err^2 + sj^2).
    Uses O(N) celerite2 apply_inverse on X0 and chunked cos/sin basis!"""
    order = np.argsort(t_rel)
    ts = np.asarray(t_rel[order], dtype=float)
    for i in range(1, len(ts)):
        if ts[i] <= ts[i - 1]:
            ts[i] = ts[i - 1] + 1e-6
    ys = np.asarray(y[order], dtype=float)
    err2s = np.asarray(err[order], dtype=float) ** 2
    X0s = np.asarray(X0[order], dtype=float)

    sig, per, q0, sj = math.exp(gp_params[0]), math.exp(gp_params[1]), math.exp(gp_params[2]), math.exp(gp_params[3])
    kernel = terms.RotationTerm(sigma=sig, period=per, Q0=q0, dQ=0.5, f=0.5)
    gp = celerite2.GaussianProcess(kernel, mean=0.0)
    gp.compute(ts, diag=err2s + sj ** 2)

    # Precompute K^-1 y, K^-1 X0, and projection operator P0 = X0 (X0^T K^-1 X0)^-1 X0^T K^-1
    Kinv_y = gp.apply_inverse(ys)
    Kinv_X0 = gp.apply_inverse(X0s)
    M0 = X0s.T @ Kinv_X0
    M0_inv = np.linalg.pinv(M0)
    beta0 = M0_inv @ (X0s.T @ Kinv_y)
    r0 = ys - X0s @ beta0
    Kinv_r0 = gp.apply_inverse(r0)
    chi2_0 = float(r0 @ Kinv_r0)

    nf = len(freqs)
    dlnl_gp = np.zeros(nf, dtype=np.float64)
    a_arr = np.zeros(nf, dtype=np.float64)
    b_arr = np.zeros(nf, dtype=np.float64)

    # Evaluate in small chunks (apply_inverse accepts 2D matrix (N, m)!)
    chunk = 256
    for i0 in range(0, nf, chunk):
        f_sub = freqs[i0:i0 + chunk]
        ang = 2.0 * np.pi * np.outer(ts, f_sub)
        C = np.cos(ang)
        S = np.sin(ang)
        # Project out X0 under K^-1 metric: Ct = C - X0 M0^-1 (Kinv_X0^T C)
        Ct = C - X0s @ (M0_inv @ (Kinv_X0.T @ C))
        St = S - X0s @ (M0_inv @ (Kinv_X0.T @ S))
        Kinv_Ct = gp.apply_inverse(Ct)
        Kinv_St = gp.apply_inverse(St)

        cc = np.sum(Ct * Kinv_Ct, axis=0)
        ss = np.sum(St * Kinv_St, axis=0)
        cs = np.sum(Ct * Kinv_St, axis=0)
        cy = Kinv_r0 @ Ct
        sy = Kinv_r0 @ St
        det = cc * ss - cs * cs
        good = det > 1e-12 * (cc * ss + 1e-30)
        a = np.zeros_like(det)
        b = np.zeros_like(det)
        a[good] = (ss[good] * cy[good] - cs[good] * sy[good]) / det[good]
        b[good] = (cc[good] * sy[good] - cs[good] * cy[good]) / det[good]
        dchi2 = np.maximum(a * cy + b * sy, 0.0)
        dlnl_gp[i0:i0 + chunk] = 0.5 * dchi2
        a_arr[i0:i0 + chunk] = a
        b_arr[i0:i0 + chunk] = b

    return {"dlnl_gp": dlnl_gp, "a": a_arr, "b": b_arr, "chi2_0": chi2_0}


# ======================== CLEANERS & FETCHERS ========================

def clean_and_bin_dace(ts: pd.DataFrame, ra: float, dec: float,
                       inst_allow=None, rjd_min=None, rjd_max=None,
                       rv_method: str = "CCF") -> pd.DataFrame:
    """Clean DACE public spectroscopy with ESPRESSO commissioning guard (rjd>=58390),
    strict step-jump / 5-MAD clipping, deduplication, and nightly weighted binning."""
    if not isinstance(ts, pd.DataFrame) or len(ts) == 0:
        return pd.DataFrame()
    d = ts.copy()
    if "status_public" in d.columns:
        d = d[d["status_public"] == True]
    if "drs_qc" in d.columns:
        d = d[d["drs_qc"] == True]
    if "is_latest_drs" in d.columns:
        d = d[d["is_latest_drs"] == True]
    if "rv_extraction_method" in d.columns and rv_method:
        d = d[d["rv_extraction_method"] == rv_method]
    if inst_allow is not None and "instrument_name" in d.columns:
        d = d[d["instrument_name"].isin(inst_allow)]
    d = d[np.isfinite(d["rjd"]) & np.isfinite(d["rv"]) & np.isfinite(d["rv_err"]) & (d["rv_err"] > 0)].copy()
    if len(d) == 0:
        return pd.DataFrame()

    # CRITICAL AUDIT FIX: Exclude ESPRESSO commissioning data (rjd < 58390)!
    is_esp = d["instrument_name"].fillna("").astype(str).str.startswith("ESPRESSO")
    d = d[(~is_esp) | (d["rjd"] >= ESPRESSO_SCIENCE_MJD_MIN)].copy()
    if rjd_min is not None:
        d = d[d["rjd"] >= rjd_min].copy()
    if rjd_max is not None:
        d = d[d["rjd"] <= rjd_max].copy()
    if len(d) == 0:
        return pd.DataFrame()

    # Coordinate guard (allow 120" for high PM stars)
    if "ra_deg" in d.columns and "dec_deg" in d.columns:
        sep = angsep_arcsec(ra, dec, d["ra_deg"].to_numpy(), d["dec_deg"].to_numpy())
        d = d[sep < 120.0].copy()
    if len(d) == 0:
        return pd.DataFrame()

    # Deduplicate same exposure preferring standard POSTDRS_A
    if "source_product_file_rootname" in d.columns and "file_rootname" in d.columns:
        s = d["source_product_file_rootname"].fillna("")
        d["_prio"] = np.select(
            [s.str.endswith("_POSTDRS_A.fits"), s.str.endswith("_POSTDRS_TELL_CORR_A.fits"), s.str.endswith("_POSTDRS_SKYSUB_A.fits")],
            [0, 1, 2], 3,
        )
        d = d.sort_values(["_prio", "rv_err"]).drop_duplicates("file_rootname")

    # Group by instrument + ins_mode + ccf_mask (+ drs_version if multiple)
    drs_col = d["drs_version"].fillna("").astype(str) if "drs_version" in d.columns else pd.Series("", index=d.index)
    d["group"] = (
        d["instrument_name"].fillna("UNK").astype(str) + "|" +
        d.get("ins_mode", pd.Series("", index=d.index)).fillna("").astype(str) + "|" +
        d.get("ccf_mask", pd.Series("", index=d.index)).fillna("").astype(str) + "|" +
        drs_col
    )
    gc = d["group"].value_counts()
    d = d[d["group"].isin(gc[gc >= 3].index)].copy()
    if len(d) == 0:
        return pd.DataFrame()

    clean_parts = []
    for grp, g in d.groupby("group"):
        g = g.copy()
        med_e = float(g["rv_err"].median())
        g = g[g["rv_err"] <= max(25.0, 5.0 * med_e)].copy()
        if len(g) < 3:
            continue
        # Reject gross >200 m/s calibration jumps first before MAD estimation
        med0 = float(g["rv"].median())
        g = g[np.abs(g["rv"] - med0) <= 200.0].copy()
        for _ in range(2):
            if len(g) < 3:
                break
            med = float(g["rv"].median())
            mad = 1.4826 * float(np.median(np.abs(g["rv"] - med)))
            g = g[np.abs(g["rv"] - med) <= 5.0 * max(mad, 3.0 * med_e, 10.0)].copy()
        if len(g) >= 3:
            clean_parts.append(g)
    if not clean_parts:
        return pd.DataFrame()
    d = pd.concat(clean_parts, ignore_index=True)

    d["bjd"] = d["rjd"] + 2400000.0
    d["night"] = np.floor(d["bjd"]).astype(np.int64)
    ind_cols = [c for c in ["ccf_fwhm", "ccf_bispan", "ccf_contrast", "spectro_rhk", "spectro_halpha", "spectro_na", "berv"] if c in d.columns]
    rows = []
    for (grp, night), g in d.groupby(["group", "night"], sort=True):
        w = 1.0 / (g["rv_err"].to_numpy() ** 2)
        wsum = np.sum(w)
        rec = {
            "group": grp,
            "instrument": str(g["instrument_name"].iloc[0]),
            "night": night,
            "n_exp": len(g),
            "bjd": float(np.sum(w * g["bjd"].to_numpy()) / wsum),
            "rv": float(np.sum(w * g["rv"].to_numpy()) / wsum),
            "err": float(1.0 / np.sqrt(wsum)),
        }
        for c in ind_cols:
            vals = g[c].dropna().to_numpy()
            rec[c] = float(np.mean(vals)) if len(vals) else np.nan
        rows.append(rec)
    return pd.DataFrame(rows).sort_values("bjd").reset_index(drop=True)


def fetch_eso_p3_ccf_series(instrument: str, ra: float, dec: float, cache_csv: Path,
                            mjd_min: float = 0.0, mjd_max: float = 99999.0,
                            max_sep_arcsec: float = 45.0, max_workers: int = 4) -> pd.DataFrame:
    """Retrieve ESO Phase 3 ESPRESSO CCF header RVs + CCF diagnostics directly via dataportal Range
    requests using local ESO Phase 3 metadata parquet (zero ESO TAP calls, zero FITS saved!).
    For ESPRESSO, all ESO QC CCF RV / BJD / FWHM / BIS / CONTRAST / BERV keywords are in the primary
    header (~135 KB) of the main ADP.* file on dataportal.eso.org!"""
    if cache_csv.exists():
        return pd.read_csv(cache_csv)
    rad_deg = max_sep_arcsec / 3600.0 + 0.015
    cosd = max(np.cos(np.deg2rad(dec)), 0.1)
    dra = rad_deg / cosd
    m_lo = max(mjd_min, ESPRESSO_SCIENCE_MJD_MIN if instrument == "ESPRESSO" else 0.0)

    # Prefer local cached ESO Phase 3 metadata parquet (100% complete through 2026, avoids ESO TAP timeouts)
    local_meta_map = {
        "ESPRESSO": Path(__file__).resolve().parent.parent / "data/eso_p3_espresso_meta.parquet",
        "HARPS": Path(__file__).resolve().parent.parent / "data/eso_p3_harps_post2017_meta.parquet",
    }
    meta_path = local_meta_map.get(instrument)
    obs = pd.DataFrame()
    if meta_path is not None and meta_path.exists():
        m = pd.read_parquet(meta_path)
        mask = (
            (m["s_ra"] >= ra - dra) & (m["s_ra"] <= ra + dra) &
            (m["s_dec"] >= dec - rad_deg) & (m["s_dec"] <= dec + rad_deg) &
            (m["t_min"] >= m_lo) & (m["t_min"] <= mjd_max)
        )
        obs = m[mask].copy()
    else:
        q = (
            "SELECT target_name, s_ra, s_dec, t_min, t_exptime, obs_publisher_did, obs_release_date "
            "FROM ivoa.ObsCore "
            f"WHERE s_ra BETWEEN {ra - dra:.6f} AND {ra + dra:.6f} "
            f"AND s_dec BETWEEN {dec - rad_deg:.6f} AND {dec + rad_deg:.6f} "
            f"AND instrument_name = '{instrument}' AND dataproduct_type = 'spectrum' AND calib_level >= 2 "
            f"AND t_min >= {m_lo:.4f} AND t_min <= {mjd_max:.4f} "
            "AND (obs_release_date IS NULL OR obs_release_date <= '2026-12-13')"
        )
        r = requests.post(ESO_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "MAXREC": "50000", "QUERY": q}, timeout=45)
        r.raise_for_status()
        obs = pd.read_csv(io.BytesIO(r.content))
    if len(obs) == 0:
        return pd.DataFrame()
    obs["sep"] = angsep_arcsec(ra, dec, obs["s_ra"].to_numpy(), obs["s_dec"].to_numpy())
    obs = obs[obs["sep"] <= max_sep_arcsec].copy()
    if len(obs) == 0:
        return pd.DataFrame()
    obs["night"] = np.floor(obs["t_min"] + 0.5).astype(int)
    obs = obs.sort_values(["night", "t_exptime"], ascending=[True, False]).drop_duplicates("night").reset_index(drop=True)

    def fetch_one(row):
        dp_id = str(row.obs_publisher_did).split("?")[-1]
        ses = requests.Session()
        # Direct dataportal Range request for primary FITS header (ESPRESSO header END ~134 KB; 230 KB covers 99.9%)
        dp_url = f"https://dataportal.eso.org/dataportal_new/file/{dp_id}"
        h = None
        for byte_hi in (230399, 460799):
            try:
                resp = ses.get(dp_url, headers={"Range": f"bytes=0-{byte_hi}"}, timeout=25)
                if resp.status_code in (200, 206) and len(resp.content) >= 2880:
                    raw = resp.content
                    pos = raw.find(b"END     ")
                    if pos > 0:
                        nblk = (pos // 2880) + 1
                        h = fits.Header.fromstring(raw[:nblk * 2880].decode("ascii", errors="ignore"))
                        break
            except Exception:
                h = None
        if h is None:
            return None
        if "ESO QC CCF RV" not in h or "ESO QC BJD" not in h:
            return None
        return {
            "dp_id": dp_id,
            "instrument": instrument,
            "object": str(h.get("OBJECT", "")),
            "ra": float(h.get("RA", row.s_ra)),
            "dec": float(h.get("DEC", row.s_dec)),
            "ins_mode": str(h.get("ESO INS MODE", "")),
            "ccf_mask": str(h.get("ESO QC CCF MASK", "")),
            "pipe_id": str(h.get("ESO PRO REC1 PIPE ID", "")),
            "bjd": float(h["ESO QC BJD"]),
            "rv_ms": float(h["ESO QC CCF RV"]) * 1000.0,
            "err_ms": float(h.get("ESO QC CCF RV ERROR", np.nan)) * 1000.0,
            "ccf_fwhm": float(h.get("ESO QC CCF FWHM", np.nan)) * 1000.0,
            "ccf_contrast": float(h.get("ESO QC CCF CONTRAST", np.nan)),
            "ccf_bispan": float(h.get("ESO QC CCF BIS SPAN", np.nan)) * 1000.0,
            "berv": float(h.get("ESO QC BERV", np.nan)),
        }

    recs = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as ex:
        futs = [ex.submit(fetch_one, row) for row in obs.itertuples()]
        for fut in concurrent.futures.as_completed(futs):
            try:
                res = fut.result()
                if res is not None:
                    recs.append(res)
            except Exception:
                pass
    df = pd.DataFrame(recs).sort_values("bjd").reset_index(drop=True) if recs else pd.DataFrame()
    if len(df):
        cache_csv.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(cache_csv, index=False)
    return df


def prep_eso_p3_ccf(df: pd.DataFrame) -> pd.DataFrame:
    if len(df) < 6:
        return pd.DataFrame()
    d = df[np.isfinite(df["bjd"]) & np.isfinite(df["rv_ms"]) & np.isfinite(df["err_ms"]) & (df["err_ms"] > 0)].copy()
    # Split ESPRESSO18 vs ESPRESSO19 at MJD 58660 (June 2019 fiber link upgrade = BJD 2458660.5!)
    # Split HARPS03 vs HARPS15 at BJD 2457170.0!
    inst = d["instrument"].fillna("").astype(str)
    era = np.where(
        inst == "ESPRESSO",
        np.where(d["bjd"] < 2458660.5, "ESP18", "ESP19"),
        np.where(d["bjd"] < 2457170.0, "H03", "H15"),
    )
    d["group"] = pd.Series(era, index=d.index) + "|" + d["ins_mode"].fillna("").astype(str) + "|" + d["ccf_mask"].fillna("").astype(str)
    gc = d["group"].value_counts()
    d = d[d["group"].isin(gc[gc >= 3].index)].copy()
    if len(d) < 6:
        return pd.DataFrame()
    parts = []
    for grp, g in d.groupby("group"):
        g = g.copy()
        med_e = float(g["err_ms"].median())
        g = g[g["err_ms"] <= max(25.0, 5.0 * med_e)].copy()
        if len(g) < 3:
            continue
        med0 = float(g["rv_ms"].median())
        g = g[np.abs(g["rv_ms"] - med0) <= 200.0].copy()
        for _ in range(2):
            if len(g) < 3:
                break
            med = float(g["rv_ms"].median())
            mad = 1.4826 * float(np.median(np.abs(g["rv_ms"] - med)))
            g = g[np.abs(g["rv_ms"] - med) <= 5.0 * max(mad, 3.0 * med_e, 10.0)].copy()
        if len(g) >= 3:
            parts.append(g)
    if not parts:
        return pd.DataFrame()
    d = pd.concat(parts, ignore_index=True).sort_values("bjd").reset_index(drop=True)
    d["rv"] = d["rv_ms"] - d["rv_ms"].median()
    d["err"] = d["err_ms"]
    return d


# ======================== BLIND HOLDOUT EVALUATION + SIGN CONTROLS ========================

def eval_holdout_prediction(d: pd.DataFrame, pred: dict, extra_detrend=None,
                            run_sign_controls: bool = True, run_gp_check: bool = False):
    """Execute frozen Test 1 (fixed P & phase), Test 2 (prior-integrated freq),
    free diagnostic, sign-flip & quadrature-shift negative controls, and optional GP check."""
    t_ref = float(pred["t_ref_bjd"])
    t_bjd = d["bjd"].to_numpy()
    t_rel = t_bjd - t_ref
    y = d["rv"].to_numpy()
    err = d["err"].to_numpy()
    known_p = pred.get("known_periods_subtracted", pred.get("known_p_subtracted", []))
    X0 = build_X0(d, t_ref, known_p, extra_cols=extra_detrend)
    n = len(d)
    p0 = X0.shape[1]
    nu_fixed = n - p0 - 1
    if nu_fixed < 5:
        return None

    ll0, sj0, _, _ = fit_profile_jitter_loglik(y, err, X0)
    w = 1.0 / (err ** 2 + sj0 ** 2)
    sw = np.sqrt(w)
    Q0, _ = np.linalg.qr(X0 * sw[:, None], mode="reduced")
    yw = y * sw
    yt = yw - Q0 @ (Q0.T @ yw)
    rss0 = float(np.dot(yt, yt))

    f_pred = float(pred["freq_pred_dinv"])
    K_pred = float(pred["K_pred_ms"])
    a_cos = float(pred.get("a_cos_ms", pred.get("A_pred", 0.0)))
    b_sin = float(pred.get("b_sin_ms", pred.get("B_pred", 0.0)))
    u_a = a_cos / max(K_pred, 1e-12)
    u_b = b_sin / max(K_pred, 1e-12)
    phi_ref = math.atan2(b_sin, a_cos)
    disc_bjd_mean = float(pred.get("disc_bjd_mean", t_ref))
    om = 2.0 * np.pi * f_pred

    def _eval_unit_template(ua, ub):
        u_raw = ua * np.cos(om * t_rel) + ub * np.sin(om * t_rel)
        u_vec = u_raw * sw
        ut = u_vec - Q0 @ (Q0.T @ u_vec)
        uu = float(np.dot(ut, ut))
        uy = float(np.dot(ut, yt))
        Kh = uy / max(uu, 1e-18)
        rss1 = float(np.sum((yt - Kh * ut) ** 2))
        s2 = rss1 / max(nu_fixed, 1)
        se_K = math.sqrt(max(s2 / max(uu, 1e-18), 1e-18))
        zf = Kh / se_K
        p1s = float(t_dist.sf(zf, df=nu_fixed))
        dlnl_t = 0.5 * nu_fixed * math.log(max(rss0, 1e-18) / max(rss1, 1e-18)) * (1.0 if Kh > 0 else -1.0)
        return Kh, se_K, zf, p1s, dlnl_t, u_raw

    K_hold, se_K_hold, z_fixed, p_fixed_1sided, dlnl_fixed_t, u_raw = _eval_unit_template(u_a, u_b)
    X_fix = np.column_stack([X0, u_raw])
    ll1_fix, sj1_fix, beta_fix, _ = fit_profile_jitter_loglik(y, err, X_fix)
    K_fix_prof = float(beta_fix[-1])
    dlnl_fixed_prof = float(ll1_fix - ll0) * (1.0 if K_fix_prof > 0 else -1.0)

    # Free phase diagnostic
    X_free = np.column_stack([X0, np.cos(om * t_rel), np.sin(om * t_rel)])
    ll1_free, sj1_free, beta_free, _ = fit_profile_jitter_loglik(y, err, X_free)
    a_h, b_h = float(beta_free[-2]), float(beta_free[-1])
    K_free = math.hypot(a_h, b_h)
    phi_h = math.atan2(b_h, a_h)
    dphi_deg = abs(math.degrees(math.atan2(math.sin(phi_h - phi_ref), math.cos(phi_h - phi_ref))))
    dlnl_free_prof = float(ll1_free - ll0)

    # Test 2: Prior-integrated frequency envelope N(f_pred, sigma_f^2) with strictly propagated phase
    dt_mean = float(np.mean(t_bjd) - disc_bjd_mean)
    sigma_f = float(pred["sigma_freq_dinv"])
    sigma_phi_prop_deg = math.degrees(2.0 * math.pi * abs(dt_mean) * sigma_f)

    f_grid = np.linspace(f_pred - 3.0 * sigma_f, f_pred + 3.0 * sigma_f, 61)
    log_prior = -0.5 * ((f_grid - f_pred) / max(sigma_f, 1e-12)) ** 2
    log_prior -= logsumexp(log_prior)

    # Evaluate phase-propagated template at each f in grid (anchored at disc_bjd_mean!)
    t_disc_rel = disc_bjd_mean - t_ref
    phi_at_disc = phi_ref - 2.0 * math.pi * f_pred * t_disc_rel
    ll_grid = np.zeros_like(f_grid)
    z_grid = np.zeros_like(f_grid)
    K_grid = np.zeros_like(f_grid)
    for k, fg in enumerate(f_grid):
        ph_g = phi_at_disc + 2.0 * math.pi * fg * t_disc_rel
        ug = (math.cos(ph_g) * np.cos(2.0 * math.pi * fg * t_rel) + math.sin(ph_g) * np.sin(2.0 * math.pi * fg * t_rel)) * sw
        utg = ug - Q0 @ (Q0.T @ ug)
        uug = float(np.dot(utg, utg))
        uyg = float(np.dot(utg, yt))
        Kg = uyg / max(uug, 1e-18)
        K_grid[k] = Kg
        # Compare H1 (K = K_pred > 0) vs H0 (K = 0) and also free positive amplitude!
        rss_pos = float(np.sum((yt - max(Kg, 0.0) * utg) ** 2))
        s2g = float(np.sum((yt - Kg * utg) ** 2)) / max(nu_fixed, 1)
        z_grid[k] = Kg / math.sqrt(max(s2g / max(uug, 1e-18), 1e-18))
        # Exact predictive log-likelihood ratio at K = K_pred (signed!)
        rss_pred = float(np.sum((yt - K_pred * utg) ** 2))
        ll_grid[k] = 0.5 * nu_fixed * math.log(max(rss0, 1e-18) / max(rss_pred, 1e-18))

    dlnl_prior_marg = float(logsumexp(log_prior + ll_grid))
    ib = int(np.argmax(z_grid))

    out = {
        "n_hold_nights": int(n),
        "n_groups": int(d["group"].nunique()) if "group" in d.columns else 1,
        "nu_fixed": int(nu_fixed),
        "hold_span_d": float(np.ptp(t_bjd)),
        "dt_mean_yr": float(dt_mean / 365.25),
        "sigma_phi_prop_deg": float(sigma_phi_prop_deg),
        "K_hold_fixed": float(K_hold),
        "se_K_fixed": float(se_K_hold),
        "z_fixed": float(z_fixed),
        "p_fixed_1sided": float(p_fixed_1sided),
        "dlnl_fixed_t": float(dlnl_fixed_t),
        "dlnl_fixed_prof": float(dlnl_fixed_prof),
        "K_free": float(K_free),
        "dphi_deg": float(dphi_deg),
        "dlnl_free_prof": float(dlnl_free_prof),
        "dlnl_prior_marg": float(dlnl_prior_marg),
        "z_prior_best": float(z_grid[ib]),
        "P_prior_best": float(1.0 / f_grid[ib]),
        "K_prior_best": float(K_grid[ib]),
        "sj0_hold": float(sj0),
    }

    if run_sign_controls:
        # Sign-flip (-v_pred) and quadrature (+90 deg) controls
        _, _, z_flip, _, _ , _ = _eval_unit_template(-u_a, -u_b)
        _, _, z_quad, _, _ , _ = _eval_unit_template(-u_b, u_a)
        out["ctrl_z_signflip"] = float(z_flip)
        out["ctrl_z_quad90"] = float(z_quad)

    if run_gp_check and n >= p0 + 10:
        try:
            gp0 = fit_gp_model(t_rel, y, err, X0, p_rot_hints=(15.0, 45.0), maxiter=50)
            gp1 = fit_gp_model(t_rel, y, err, X_fix, p_rot_hints=(gp0["period_gp"],), maxiter=50)
            K_gp = float(gp1["beta"][-1])
            out["dlnl_fixed_gp"] = float(gp1["ll"] - gp0["ll"]) * (1.0 if K_gp > 0 else -1.0)
            out["K_fixed_gp"] = K_gp
        except Exception:
            out["dlnl_fixed_gp"] = np.nan
            out["K_fixed_gp"] = np.nan

    return out


def check_holdout_indicators(d: pd.DataFrame, pred: dict) -> tuple:
    """Check all available CCF/activity indicators on holdout at pred freq (+- 1.5/span)."""
    ind_cols = [c for c in ["ccf_fwhm", "ccf_bispan", "ccf_contrast", "spectro_rhk", "spectro_halpha", "spectro_na", "berv", "sval"] if c in d.columns]
    t_ref = float(pred["t_ref_bjd"])
    freq = float(pred["freq_pred_dinv"])
    span = max(float(np.ptp(d["bjd"])), 1.0)
    f_loc = np.linspace(max(1e-4, freq - 1.5 / span), freq + 1.5 / span, 21)
    pvals = {}
    for c in ind_cols:
        sub = d.dropna(subset=[c]).copy()
        if "group" in sub.columns:
            vc = sub["group"].value_counts()
            sub = sub[sub["group"].isin(vc[vc >= 3].index)].copy()
        if len(sub) < 10 or sub[c].std() <= 0:
            continue
        ts = sub["bjd"].to_numpy() - t_ref
        vs = sub[c].to_numpy(dtype=float)
        X0a = build_X0(sub, t_ref, [])
        res = vectorized_gls(ts, vs, np.ones_like(vs) * np.std(vs), X0a, f_loc, 0.0)
        if res is not None:
            pvals[c] = float(f_dist.sf(float(np.max(res["f_stat"])), 2, res["nu1"]))
    if not pvals:
        return "", 1.0
    mc = min(pvals, key=pvals.get)
    return mc, pvals[mc]
