#!/usr/bin/env python3
"""Step 3: Positive controls + systematic Kopparapu optimistic HZ RV search
across CARMENES DR1 with simultaneous baseline/known-planet marginalization,
exact profile-likelihood jitter, CCF cross-checks, 10 activity indicators,
spectral window/alias vetting, and time-split coherence checks."""
import json
import math
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import f as f_dist, pearsonr

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
REPORTS = ROOT / "reports"
REPORTS.mkdir(parents=True, exist_ok=True)

ACTIVITY_COLS = [
    "dlw", "ccf_fwhm", "ccf_contrast", "ccf_bis",
    "halpha", "cai", "cai_8498", "cai_8542", "cai_8698",
    "nad1", "nad2", "berv", "drift",
]


def angsep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1 = np.deg2rad(ra1), np.deg2rad(dec1)
    r2, d2 = np.deg2rad(ra2), np.deg2rad(dec2)
    a = np.sin(0.5 * (d2 - d1))**2 + np.cos(d1) * np.cos(d2) * np.sin(0.5 * (r2 - r1))**2
    return np.rad2deg(2.0 * np.arcsin(np.minimum(1.0, np.sqrt(a)))) * 3600.0


def norm_name(s: str) -> str:
    return "".join(ch for ch in str(s).lower() if ch.isalnum())


def match_known_planets_strict(cat: pd.DataFrame, nea: pd.DataFrame) -> dict:
    """Strict host matching: <20 arcsec OR (<90 arcsec AND matching component letter/name)
    so wide visual binaries (e.g. GJ 15 A/B, Gl 725 A/B) do not cross-contaminate."""
    nea_v = nea.dropna(subset=["ra", "dec"]).reset_index(drop=True)
    nea_ra = nea_v["ra"].to_numpy()
    nea_dec = nea_v["dec"].to_numpy()
    out = {}
    for row in cat.itertuples():
        plist = []
        if np.isfinite(row.ra) and np.isfinite(row.dec):
            seps = angsep_arcsec(row.ra, row.dec, nea_ra, nea_dec)
            # Check if star has a binary partner in CARMENES catalog within 90"
            c_seps = angsep_arcsec(row.ra, row.dec, cat["ra"].to_numpy(), cat["dec"].to_numpy())
            has_close_partner = np.sum((c_seps > 0.1) & (c_seps < 100.0)) > 0
            rad_lim = 12.0 if has_close_partner else 45.0
            hits = np.where(seps < rad_lim)[0]
            for idx in hits:
                r = nea_v.iloc[idx]
                # Extra guard for known wide binaries in CARMENES
                if has_close_partner and seps[idx] > 5.0:
                    # Require non-conflicting A/B or N/S component if present
                    cid = str(row.carmenes_id)
                    hname = str(r.hostname)
                    if cid.endswith("N") and " B" in hname:
                        continue
                    if cid.endswith("S") and " A" in hname:
                        continue
                    if cid == "J00184+440" and "15 A" in hname:
                        continue
                plist.append({
                    "pl_name": str(r.pl_name),
                    "hostname": str(r.hostname),
                    "period": None if pd.isna(r.pl_orbper) else float(r.pl_orbper),
                    "bmasse": None if pd.isna(r.pl_bmasse) else float(r.pl_bmasse),
                    "rvamp": None if pd.isna(r.pl_rvamp) else float(r.pl_rvamp),
                    "disc_year": None if pd.isna(r.disc_year) else int(r.disc_year),
                    "sep_arcsec": float(seps[idx]),
                })
        out[row.carmenes_id] = plist
    return out


def clean_and_bin_star(df_star: pd.DataFrame) -> pd.DataFrame:
    """Clean CARMENES DR1 series (spec_flag==0, error & 5-MAD clipping) and nightly bin."""
    d = df_star.copy()
    d = d[(d["spec_flag"] == 0) & np.isfinite(d["bjd"]) & np.isfinite(d["a_rv"]) & np.isfinite(d["err_a_rv"]) & (d["err_a_rv"] > 0)].copy()
    if len(d) < 10:
        return pd.DataFrame()
    med_err = float(d["err_a_rv"].median())
    d = d[d["err_a_rv"] <= max(15.0, 4.0 * med_err)].copy()
    if len(d) < 10:
        return pd.DataFrame()

    # Iterative 5-MAD clipping on a_rv
    for _ in range(2):
        med = float(d["a_rv"].median())
        mad = 1.4826 * float(np.median(np.abs(d["a_rv"] - med)))
        scale = max(mad, 3.0 * med_err, 5.0)
        d = d[np.abs(d["a_rv"] - med) <= 5.0 * scale].copy()
        if len(d) < 10:
            return pd.DataFrame()

    # Convert CCF columns from km/s to m/s
    for c in ["ccf_rv", "err_ccf_rv", "ccf_fwhm", "err_ccf_fwhm", "ccf_bis", "err_ccf_bis"]:
        if c in d.columns:
            d[c] = d[c] * 1000.0

    # Nightly binning (Calar Alto is UT+0, night boundary at JD integer + 0.0 -> noon UT)
    d["night"] = np.floor(d["bjd"]).astype(np.int64)
    rows = []
    for night, g in d.groupby("night", sort=True):
        w = 1.0 / (g["err_a_rv"].to_numpy() ** 2)
        wsum = np.sum(w)
        rec = {
            "night": night,
            "n_exp": len(g),
            "bjd": float(np.sum(w * g["bjd"].to_numpy()) / wsum),
            "a_rv": float(np.sum(w * g["a_rv"].to_numpy()) / wsum),
            "err_a_rv": float(1.0 / np.sqrt(wsum)),
            "rv": float(np.sum(w * g["rv"].to_numpy()) / wsum) if g["rv"].notna().all() else float(g["rv"].mean()),
            "err_rv": float(np.sqrt(np.mean(g["err_rv"].to_numpy()**2) / len(g))) if g["err_rv"].notna().any() else np.nan,
        }
        # CCF RV
        gc = g.dropna(subset=["ccf_rv", "err_ccf_rv"])
        gc = gc[gc["err_ccf_rv"] > 0]
        if len(gc):
            wc = 1.0 / (gc["err_ccf_rv"].to_numpy() ** 2)
            rec["ccf_rv"] = float(np.sum(wc * gc["ccf_rv"].to_numpy()) / np.sum(wc))
            rec["err_ccf_rv"] = float(1.0 / np.sqrt(np.sum(wc)))
        else:
            rec["ccf_rv"] = np.nan
            rec["err_ccf_rv"] = np.nan

        for col in ACTIVITY_COLS:
            if col in g.columns:
                vals = g[col].dropna().to_numpy()
                rec[col] = float(np.mean(vals)) if len(vals) else np.nan
        rows.append(rec)
    out = pd.DataFrame(rows).sort_values("bjd").reset_index(drop=True)
    return out


def build_design_matrix(t_rel: np.ndarray, known_periods: list, trend: bool = True) -> np.ndarray:
    cols = [np.ones_like(t_rel)]
    if trend:
        t_scale = max(float(np.ptp(t_rel)), 1.0)
        cols.append(t_rel / t_scale)
    for p in known_periods:
        if p is not None and p > 0:
            om = 2.0 * np.pi / p
            cols.append(np.cos(om * t_rel))
            cols.append(np.sin(om * t_rel))
    return np.column_stack(cols)


def fit_profile_jitter_loglik(y: np.ndarray, err: np.ndarray, X: np.ndarray):
    """Maximize Gaussian log-likelihood over white jitter sigma_j >= 0 with WLS beta(sigma_j)."""
    n, p = X.shape
    if n <= p + 2:
        return -np.inf, np.nan, np.zeros(p), np.full(n, np.nan)
    err2 = err ** 2

    def neg_loglik(log_j):
        sj2 = math.exp(2.0 * log_j) if log_j > -12.0 else 0.0
        var = err2 + sj2
        inv_s = 1.0 / np.sqrt(var)
        Xw = X * inv_s[:, None]
        yw = y * inv_s
        beta, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
        res = y - X @ beta
        chi2 = float(np.sum((res ** 2) / var))
        return 0.5 * (chi2 + float(np.sum(np.log(2.0 * np.pi * var))))

    res_opt = minimize_scalar(neg_loglik, bounds=(-12.0, 6.0), method="bounded")
    sj = 0.0 if res_opt.x <= -11.5 else math.exp(res_opt.x)
    # Also test sj = 0 explicitly
    nll_0 = neg_loglik(-15.0)
    if nll_0 < res_opt.fun:
        sj = 0.0
        ll = -nll_0
    else:
        ll = -res_opt.fun

    var = err2 + sj**2
    inv_s = 1.0 / np.sqrt(var)
    beta, _, _, _ = np.linalg.lstsq(X * inv_s[:, None], y * inv_s, rcond=None)
    resid = y - X @ beta
    return float(ll), float(sj), beta, resid


def vectorized_gls(t_rel: np.ndarray, y: np.ndarray, err: np.ndarray, X0: np.ndarray, freqs: np.ndarray, sigma_j0: float):
    """Exact simultaneous weighted linear least squares GLS across frequency grid."""
    n = len(t_rel)
    p0 = X0.shape[1]
    nu1 = n - p0 - 2
    if nu1 <= 3:
        return None
    w = 1.0 / (err**2 + sigma_j0**2)
    sw = np.sqrt(w)
    Xw = X0 * sw[:, None]
    Q0, _ = np.linalg.qr(Xw, mode="reduced")
    yw = y * sw
    yt = yw - Q0 @ (Q0.T @ yw)
    rss0 = float(np.dot(yt, yt))
    if rss0 <= 0:
        return None

    # Chunk frequencies to keep RAM tiny
    nf = len(freqs)
    power = np.zeros(nf, dtype=np.float64)
    a_arr = np.zeros(nf, dtype=np.float64)
    b_arr = np.zeros(nf, dtype=np.float64)

    chunk = 2000
    for i0 in range(0, nf, chunk):
        f_sub = freqs[i0:i0 + chunk]
        ang = 2.0 * np.pi * np.outer(t_rel, f_sub)  # (n, m)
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
        p_val = np.clip(drss / rss0, 0.0, 0.999999)
        power[i0:i0 + chunk] = p_val
        a_arr[i0:i0 + chunk] = a
        b_arr[i0:i0 + chunk] = b

    # Exact F-stat & Student-t marginal dlnL
    f_stat = (nu1 / 2.0) * (power / np.maximum(1.0 - power, 1e-12))
    dlnl_t = 0.5 * nu1 * np.log(1.0 / np.maximum(1.0 - power, 1e-12))
    return {
        "power": power,
        "f_stat": f_stat,
        "dlnl_t": dlnl_t,
        "a": a_arr,
        "b": b_arr,
        "nu1": nu1,
        "rss0": rss0,
    }


def baluev_fap(z_max: float, f_max: float, t_span: float, n: int, p0: int) -> float:
    """Baluev (2008) analytic upper bound on FAP for GLS power z_max (with F-stat DOF)."""
    nu = max(n - p0, 4)
    # Single-frequency p-value from exact F distribution
    nu1 = max(n - p0 - 2, 2)
    f_val = (nu1 / 2.0) * (z_max / max(1.0 - z_max, 1e-12))
    p_single = float(f_dist.sf(f_val, 2, nu1))
    # Effective independent frequencies W = f_max * t_span (Baluev 2008 eq. 6 for linear baseline)
    w_eff = max(f_max * t_span, 1.0)
    # Baluev extreme-value term (Davies bound for F/Beta(1, nu1/2))
    gamma_ratio = math.exp(math.lgamma(nu / 2.0) - math.lgamma((nu - 1.0) / 2.0))
    tau = gamma_ratio * w_eff * ((1.0 - z_max) ** ((nu1 - 1.0) / 2.0)) * math.sqrt(max(z_max, 1e-15))
    fap = 1.0 - math.exp(-max(p_single + tau, 0.0))
    return float(min(max(fap, p_single), 1.0))


def rv_amp_to_mearth(K_ms: float, P_days: float, Mstar_msun: float) -> float:
    """Circular M sin i in Earth masses."""
    if not (np.isfinite(K_ms) and np.isfinite(P_days) and np.isfinite(Mstar_msun) and Mstar_msun > 0):
        return np.nan
    k_1me = 0.089460 * (Mstar_msun ** (-2.0 / 3.0)) * ((P_days / 365.25636) ** (-1.0 / 3.0))
    return float(K_ms / k_1me)


def spectral_window(t_rel: np.ndarray, freq: float) -> float:
    return float(np.abs(np.mean(np.exp(-2j * np.pi * freq * t_rel))))


def fit_fixed_freq(t_rel, y, err, X0, freq, sigma_j):
    """Fit cos/sin at fixed freq with X0 nuisance; return a, b, K, se_K, phase_rad, z_amp."""
    om = 2.0 * np.pi * freq
    X = np.column_stack([X0, np.cos(om * t_rel), np.sin(om * t_rel)])
    var = err**2 + sigma_j**2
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


def vet_candidate(d: pd.DataFrame, t_ref: float, known_periods: list, freq: float,
                  a_avc: float, b_avc: float, K_avc: float, p_rot: float,
                  ll0: float, sj0: float):
    """Full CARMENES DR1 vetting suite at candidate frequency."""
    t_rel = d["bjd"].to_numpy() - t_ref
    y = d["a_rv"].to_numpy()
    err = d["err_a_rv"].to_numpy()
    span = float(np.ptp(t_rel))
    P = 1.0 / freq
    X0 = build_design_matrix(t_rel, known_periods, trend=True)
    om = 2.0 * np.pi * freq
    X1 = np.column_stack([X0, np.cos(om * t_rel), np.sin(om * t_rel)])

    # 1. Profile likelihood with free jitter
    ll1, sj1, beta1, resid1 = fit_profile_jitter_loglik(y, err, X1)
    dlnl_jit = ll1 - ll0
    dbic = 2.0 * dlnl_jit - 3.0 * math.log(len(y))
    a1, b1 = float(beta1[-2]), float(beta1[-1])
    K1 = math.hypot(a1, b1)
    # Parameter errors at sj1
    _, _, _, se_K1, phi1 = fit_fixed_freq(t_rel, y, err, X0, freq, sj1)

    # 2. Raw RV (no NZP) & RACCOON CCF RV consistency at fixed freq
    def check_series(col_v, col_e):
        sub = d.dropna(subset=[col_v, col_e])
        sub = sub[sub[col_e] > 0]
        if len(sub) < X0.shape[1] + 5:
            return np.nan, np.nan, np.nan
        ts = sub["bjd"].to_numpy() - t_ref
        ys = sub[col_v].to_numpy()
        es = sub[col_e].to_numpy()
        X0s = build_design_matrix(ts, known_periods, trend=True)
        _, sjs, _, _ = fit_profile_jitter_loglik(ys, es, X0s)
        as_, bs_, Ks, seKs, phis = fit_fixed_freq(ts, ys, es, X0s, freq, sjs)
        # Signed projection onto a_avc, b_avc unit vector
        u_a, u_b = a1 / max(K1, 1e-9), b1 / max(K1, 1e-9)
        proj = as_ * u_a + bs_ * u_b
        dphi = abs(math.degrees(math.atan2(math.sin(phis - phi1), math.cos(phis - phi1))))
        return float(Ks / max(K1, 1e-9)), float(dphi), float(proj / max(seKs, 1e-9))

    rv_k_ratio, rv_dphi, rv_z_proj = check_series("rv", "err_rv")
    ccf_k_ratio, ccf_dphi, ccf_z_proj = check_series("ccf_rv", "err_ccf_rv")

    # 3. Activity & housekeeping indicator vetting (at freq AND local window +- 1.5/span)
    act_pvals = {}
    act_rvals = {}
    f_loc = np.linspace(max(1e-4, freq - 1.5 / span), freq + 1.5 / span, 25)
    for col in ACTIVITY_COLS:
        sub = d.dropna(subset=[col])
        if len(sub) < 12 or sub[col].std() <= 0:
            continue
        ts = sub["bjd"].to_numpy() - t_ref
        vs = sub[col].to_numpy()
        # Robust clip extreme activity outliers (flares)
        med = np.median(vs)
        mad = 1.4826 * np.median(np.abs(vs - med))
        if mad > 0:
            keep = np.abs(vs - med) <= 5.0 * mad
            ts, vs = ts[keep], vs[keep]
            y_match = sub["a_rv"].to_numpy()[keep]
        else:
            y_match = sub["a_rv"].to_numpy()
        if len(vs) < 12 or np.std(vs) <= 0:
            continue
        es = np.ones_like(vs) * np.std(vs)
        X0a = np.column_stack([np.ones_like(ts), ts / max(span, 1.0)])
        res_a = vectorized_gls(ts, vs, es, X0a, f_loc, 0.0)
        if res_a is not None:
            fmax_a = float(np.max(res_a["f_stat"]))
            pval = float(f_dist.sf(fmax_a, 2, res_a["nu1"]))
            act_pvals[col] = pval
        try:
            r_val, _ = pearsonr(vs, y_match)
            act_rvals[col] = float(r_val)
        except Exception:
            pass

    min_act_col = min(act_pvals, key=act_pvals.get) if act_pvals else ""
    min_act_p = act_pvals[min_act_col] if min_act_col else 1.0
    max_abs_r_col = max(act_rvals, key=lambda k: abs(act_rvals[k])) if act_rvals else ""
    max_abs_r = abs(act_rvals[max_abs_r_col]) if max_abs_r_col else 0.0

    # 4. Joint linear activity detrending test (add dlw, ccf_fwhm, ccf_bis, halpha to X0)
    detrend_cols = [c for c in ["dlw", "ccf_fwhm", "ccf_bis", "halpha"] if c in d.columns and d[c].notna().sum() >= 0.8 * len(d)]
    dlnl_detrend = np.nan
    if detrend_cols:
        sub = d.dropna(subset=detrend_cols).copy()
        if len(sub) >= X0.shape[1] + len(detrend_cols) + 6:
            ts = sub["bjd"].to_numpy() - t_ref
            ys = sub["a_rv"].to_numpy()
            es = sub["err_a_rv"].to_numpy()
            X0d = build_design_matrix(ts, known_periods, trend=True)
            act_mat = np.column_stack([(sub[c].to_numpy() - sub[c].mean()) / max(sub[c].std(), 1e-9) for c in detrend_cols])
            X0d = np.column_stack([X0d, act_mat])
            X1d = np.column_stack([X0d, np.cos(om * ts), np.sin(om * ts)])
            ll0d, _, _, _ = fit_profile_jitter_loglik(ys, es, X0d)
            ll1d, _, _, _ = fit_profile_jitter_loglik(ys, es, X1d)
            dlnl_detrend = float(ll1d - ll0d)

    # 5. Rotation period & harmonics check
    prot_flag = ""
    if np.isfinite(p_rot) and p_rot > 0:
        for mult_name, pm in [("Prot", p_rot), ("Prot/2", p_rot / 2.0), ("Prot/3", p_rot / 3.0), ("2Prot", 2.0 * p_rot)]:
            if abs(P - pm) / pm < 0.08:
                prot_flag = mult_name
                break
            # 1-yr alias of Prot
            for sgn in (-1, 1):
                fa = abs(1.0 / pm + sgn / 365.25)
                if fa > 0 and abs(freq - fa) < max(1.5 / span, 0.03 * fa):
                    prot_flag = f"{mult_name}_1yr_alias"
                    break

    # 6. Spectral window & common aliases (1 yr, 0.5 yr, 29.53 d lunar)
    win_f = spectral_window(t_rel, freq)
    alias_flag = ""
    for aname, ap in [("1yr", 365.25), ("0.5yr", 182.625), ("lunar", 29.5306)]:
        if abs(P - ap) / ap < 0.035:
            alias_flag = aname
            break

    # 7. Half-split temporal stability (first half vs second half)
    mid = len(d) // 2
    half_cos_dphi = np.nan
    half_k_min_ratio = np.nan
    if mid >= X0.shape[1] + 4 and (len(d) - mid) >= X0.shape[1] + 4:
        a_h1, b_h1, K_h1, _, phi_h1 = fit_fixed_freq(t_rel[:mid], y[:mid], err[:mid], X0[:mid], freq, sj1)
        a_h2, b_h2, K_h2, _, phi_h2 = fit_fixed_freq(t_rel[mid:], y[mid:], err[mid:], X0[mid:], freq, sj1)
        half_cos_dphi = float(math.cos(phi_h1 - phi_h2))
        half_k_min_ratio = float(min(K_h1, K_h2) / max(K1, 1e-9))

    # 8. Leave-top-3-extreme-RV-points-out robustness
    idx_drop = np.argsort(np.abs(y - np.median(y)))[:-3]
    if len(idx_drop) >= X0.shape[1] + 5:
        ll0_loo, _, _, _ = fit_profile_jitter_loglik(y[idx_drop], err[idx_drop], X0[idx_drop])
        ll1_loo, _, _, _ = fit_profile_jitter_loglik(y[idx_drop], err[idx_drop], X1[idx_drop])
        dlnl_loo3 = float(ll1_loo - ll0_loo)
    else:
        dlnl_loo3 = np.nan

    return {
        "K_ms": K1, "se_K_ms": se_K1, "a_cos": a1, "b_sin": b1, "phi_rad": phi1,
        "sj0": sj0, "sj1": sj1, "dlnl_jit": dlnl_jit, "dbic": dbic,
        "rv_k_ratio": rv_k_ratio, "rv_dphi": rv_dphi, "rv_z_proj": rv_z_proj,
        "ccf_k_ratio": ccf_k_ratio, "ccf_dphi": ccf_dphi, "ccf_z_proj": ccf_z_proj,
        "min_act_col": min_act_col, "min_act_p": min_act_p,
        "max_abs_r_col": max_abs_r_col, "max_abs_r": max_abs_r,
        "dlnl_detrend": dlnl_detrend,
        "prot_flag": prot_flag, "win_f": win_f, "alias_flag": alias_flag,
        "half_cos_dphi": half_cos_dphi, "half_k_min_ratio": half_k_min_ratio,
        "dlnl_loo3": dlnl_loo3,
    }


def is_known_or_alias(P: float, span: float, known_periods: list) -> str:
    f = 1.0 / P
    df_tol = max(1.8 / span, 0.025 * f)
    for kp in known_periods:
        if kp is None or kp <= 0:
            continue
        fk = 1.0 / kp
        for tag, ft in [("exact", fk), ("P/2", 2.0 * fk), ("2P", 0.5 * fk),
                        ("1d+", abs(fk + 1.0)), ("1d-", abs(fk - 1.0)),
                        ("1yr+", abs(fk + 1.0 / 365.25)), ("1yr-", abs(fk - 1.0 / 365.25))]:
            if abs(f - ft) < df_tol:
                return f"{tag}({kp:.2f}d)"
    return ""


def run_positive_controls(cat: pd.DataFrame, rvs: pd.DataFrame, known_map: dict):
    """Benchmark pipeline recovery on known temperate M-dwarf planets in CARMENES DR1."""
    print("\n=== RUNNING POSITIVE CONTROLS ===")
    rows = []
    for star in cat.itertuples():
        if pd.notna(star.remarks) and any(k in str(star.remarks) for k in ["SB2", "ST3"]):
            continue
        plist = [p for p in known_map.get(star.carmenes_id, []) if p["period"] is not None]
        if not plist or pd.isna(star.p_hz_in_opt):
            continue
        # Find known temperate planets (<=12 Me, inside opt HZ)
        hz_pl = [p for p in plist if star.p_hz_in_opt <= p["period"] <= star.p_hz_out_opt and (p["bmasse"] is None or p["bmasse"] <= 12.0)]
        if not hz_pl:
            continue
        df_s = rvs[rvs["object"] == star.carmenes_id]
        d = clean_and_bin_star(df_s)
        if len(d) < 25:
            continue
        t_ref = float(d["bjd"].mean())
        t_rel = d["bjd"].to_numpy() - t_ref
        span = float(np.ptp(t_rel))
        y = d["a_rv"].to_numpy()
        err = d["err_a_rv"].to_numpy()

        for target in hz_pl:
            other_p = [p["period"] for p in plist if p["pl_name"] != target["pl_name"]]
            X0 = build_design_matrix(t_rel, other_p, trend=True)
            ll0, sj0, _, _ = fit_profile_jitter_loglik(y, err, X0)
            f_min = max(1.0 / (0.9 * span), 1.0 / max(star.p_hz_out_opt * 1.3, 400.0))
            f_max = 1.0 / max(2.0, star.p_hz_in_opt * 0.5)
            df = 1.0 / (10.0 * span)
            freqs = np.arange(f_min, f_max, df)
            res = vectorized_gls(t_rel, y, err, X0, freqs, sj0)
            if res is None:
                continue
            # Restrict to optimistic HZ
            hz_mask = (1.0 / freqs >= star.p_hz_in_opt) & (1.0 / freqs <= star.p_hz_out_opt)
            if not np.any(hz_mask):
                continue
            p_hz = res["power"][hz_mask]
            f_hz = freqs[hz_mask]
            ibest = int(np.argmax(p_hz))
            f_best = float(f_hz[ibest])
            P_best = 1.0 / f_best
            z_best = float(p_hz[ibest])
            fap_hz = baluev_fap(z_best, float(f_hz.max() - f_hz.min()), span, len(d), X0.shape[1])

            # Check also power directly near true period (within +-3% or 1.5/span)
            f_true = 1.0 / target["period"]
            near = np.abs(freqs - f_true) <= max(1.5 / span, 0.03 * f_true)
            z_near = float(np.max(res["power"][near])) if np.any(near) else np.nan
            f_near = float(freqs[near][np.argmax(res["power"][near])]) if np.any(near) else f_true
            vet = vet_candidate(d, t_ref, other_p, f_near, 0, 0, 1, star.p_rot, ll0, sj0)
            recovered_top = abs(P_best - target["period"]) / target["period"] < 0.04
            rows.append({
                "carmenes_id": star.carmenes_id, "star": star.name, "n_nights": len(d),
                "planet": target["pl_name"], "P_true": target["period"], "K_true": target["rvamp"],
                "M_true": target["bmasse"], "P_hz_top": P_best, "recovered_as_top_hz": recovered_top,
                "fap_hz_top": fap_hz, "P_near": 1.0 / f_near, "K_fit": vet["K_ms"],
                "dlnl_jit": vet["dlnl_jit"], "dbic": vet["dbic"],
                "ccf_z_proj": vet["ccf_z_proj"], "min_act_p": vet["min_act_p"],
                "min_act_col": vet["min_act_col"], "half_cos_dphi": vet["half_cos_dphi"],
            })
    pc_df = pd.DataFrame(rows).sort_values("dlnl_jit", ascending=False)
    pc_path = REPORTS / "positive_controls.csv"
    pc_df.to_csv(pc_path, index=False)
    n_rec = int((pc_df["recovered_as_top_hz"] & (pc_df["dlnl_jit"] >= 6.0)).sum()) if len(pc_df) else 0
    n_sig = int((pc_df["dlnl_jit"] >= 6.0).sum()) if len(pc_df) else 0
    print(f"Positive controls tested: {len(pc_df)} | dlnL>=6 at true P: {n_sig}/{len(pc_df)} | Recovered as #1 HZ peak (dlnL>=6): {n_rec}/{len(pc_df)}")
    if len(pc_df):
        print(pc_df[["star", "n_nights", "planet", "P_true", "P_hz_top", "recovered_as_top_hz", "K_true", "K_fit", "dlnl_jit", "fap_hz_top", "ccf_z_proj"]].to_string(index=False))
    return pc_df


def run_hz_search(cat: pd.DataFrame, rvs: pd.DataFrame, known_map: dict):
    """Systematic search for unreported temperate HZ signals across CARMENES DR1."""
    print("\n=== RUNNING SYSTEMATIC CARMENES DR1 HZ SEARCH ===")
    t0 = time.time()
    cands = []
    n_searched = 0
    for star in cat.itertuples():
        if pd.notna(star.remarks) and any(k in str(star.remarks) for k in ["SB2", "ST3"]):
            continue
        if pd.isna(star.p_hz_in_opt) or pd.isna(star.p_hz_out_opt) or pd.isna(star.mass):
            continue
        df_s = rvs[rvs["object"] == star.carmenes_id]
        d = clean_and_bin_star(df_s)
        if len(d) < 20:
            continue
        t_ref = float(d["bjd"].mean())
        t_rel = d["bjd"].to_numpy() - t_ref
        span = float(np.ptp(t_rel))
        if span < max(30.0, star.p_hz_in_opt * 1.5):
            continue
        n_searched += 1

        plist = known_map.get(star.carmenes_id, [])
        known_periods = [p["period"] for p in plist if p["period"] is not None and p["period"] < 1.5 * span]
        y = d["a_rv"].to_numpy()
        err = d["err_a_rv"].to_numpy()
        X0 = build_design_matrix(t_rel, known_periods, trend=True)
        if len(d) <= X0.shape[1] + 6:
            continue
        ll0, sj0, _, _ = fit_profile_jitter_loglik(y, err, X0)

        p_lo = max(2.0, star.p_hz_in_opt * 0.90)
        p_hi = min(star.p_hz_out_opt * 1.10, 0.85 * span)
        if p_hi <= p_lo * 1.05:
            continue
        df = 1.0 / (10.0 * span)
        freqs = np.arange(1.0 / p_hi, 1.0 / p_lo, df)
        if len(freqs) < 20:
            continue
        res = vectorized_gls(t_rel, y, err, X0, freqs, sj0)
        if res is None:
            continue

        # Also check global max power across broader range (2 d to 0.85*span) to know if HZ peak is a minor alias of a huge non-HZ peak
        f_glob = np.arange(1.0 / min(400.0, 0.85 * span), 0.5, df)
        res_glob = vectorized_gls(t_rel, y, err, X0, f_glob, sj0)
        glob_max_f = float(f_glob[np.argmax(res_glob["power"])]) if res_glob is not None else np.nan
        glob_max_p = float(np.max(res_glob["power"])) if res_glob is not None else np.nan

        # Extract top 3 distinct peaks inside [p_lo, p_hi]
        order = np.argsort(res["power"])[::-1]
        picked_freqs = []
        for idx in order:
            fk = float(freqs[idx])
            if any(abs(fk - fp) < 1.8 / span for fp in picked_freqs):
                continue
            pk = 1.0 / fk
            zk = float(res["power"][idx])
            fap_hz = baluev_fap(zk, float(freqs.max() - freqs.min()), span, len(d), X0.shape[1])
            fap_glob = baluev_fap(zk, float(f_glob.max() - f_glob.min()), span, len(d), X0.shape[1])
            # Pre-filter to promising peaks before full vetting
            if fap_hz > 0.25 and res["dlnl_t"][idx] < 6.5:
                break
            picked_freqs.append(fk)

            vet = vet_candidate(d, t_ref, known_periods, fk, float(res["a"][idx]), float(res["b"][idx]),
                                math.hypot(float(res["a"][idx]), float(res["b"][idx])), star.p_rot, ll0, sj0)
            msini = rv_amp_to_mearth(vet["K_ms"], pk, star.mass)
            in_opt_hz = (star.p_hz_in_opt <= pk <= star.p_hz_out_opt)
            in_cons_hz = (star.p_hz_in_cons <= pk <= star.p_hz_out_cons)
            known_flag = is_known_or_alias(pk, span, known_periods)
            # Check if candidate is 1-day or 1-year alias of a stronger global peak
            glob_alias = ""
            if np.isfinite(glob_max_f) and glob_max_p > zk + 0.03:
                for tag, shift in [("glob_1yr+", 1.0 / 365.25), ("glob_1yr-", -1.0 / 365.25),
                                   ("glob_1d+", 1.0), ("glob_1d-", -1.0), ("glob_exact", 0.0)]:
                    if abs(fk - abs(glob_max_f + shift)) < 1.8 / span:
                        glob_alias = f"{tag}({1.0/glob_max_f:.2f}d)"
                        break

            cands.append({
                "carmenes_id": star.carmenes_id,
                "star": star.name,
                "ra": star.ra, "dec": star.dec,
                "mass": star.mass, "radius": star.radius, "teff": star.teff, "p_rot": star.p_rot,
                "remarks": "" if pd.isna(star.remarks) else str(star.remarks),
                "prior_tic": int(star.prior_tic),
                "n_known_planets": int(star.n_known_planets),
                "n_nights": len(d), "span_days": span, "t_ref": t_ref,
                "p_hz_in_opt": star.p_hz_in_opt, "p_hz_out_opt": star.p_hz_out_opt,
                "P_cand": pk, "freq_cand": fk, "in_opt_hz": in_opt_hz, "in_cons_hz": in_cons_hz,
                "msini_me": msini,
                "gls_power": zk, "fap_hz": fap_hz, "fap_glob": fap_glob,
                "dlnl_t": float(res["dlnl_t"][idx]),
                "glob_max_P": 1.0 / glob_max_f if np.isfinite(glob_max_f) else np.nan,
                "glob_max_power": glob_max_p,
                "known_flag": known_flag, "glob_alias": glob_alias,
                **vet,
            })
            if len(picked_freqs) >= 3:
                break

    cdf = pd.DataFrame(cands)
    if len(cdf):
        cdf = cdf.sort_values("dlnl_jit", ascending=False).reset_index(drop=True)
    out_path = REPORTS / "carmenes_hz_candidates_all.csv"
    cdf.to_csv(out_path, index=False)
    print(f"Searched {n_searched} CARMENES DR1 stars in {time.time()-t0:.1f}s -> {len(cdf)} raw HZ peaks saved to {out_path}")

    # Apply strict clean vetting summary
    if len(cdf):
        clean = cdf[
            cdf["in_opt_hz"]
            & (cdf["known_flag"] == "")
            & (cdf["prot_flag"] == "")
            & (cdf["glob_alias"] == "")
            & (cdf["alias_flag"] == "")
            & (cdf["msini_me"] <= 10.0)
            & (cdf["dlnl_jit"] >= 6.5)
            & (cdf["min_act_p"] >= 0.005)
            & (cdf["rv_z_proj"] >= 2.0)
        ].copy()
        clean_path = REPORTS / "carmenes_hz_candidates_vetted.csv"
        clean.to_csv(clean_path, index=False)
        print(f"\nClean vetted HZ candidates (opt HZ, novel vs NEA, <=10 Me, dlnL>=6.5, no Prot/alias/act veto): {len(clean)}")
        cols = ["carmenes_id", "star", "n_nights", "P_cand", "msini_me", "K_ms", "dlnl_jit", "dbic", "fap_hz",
                "dlnl_detrend", "dlnl_loo3", "ccf_z_proj", "rv_z_proj", "min_act_col", "min_act_p", "half_cos_dphi", "p_rot", "prior_tic"]
        if len(clean):
            print(clean[cols].head(30).to_string(index=False))
        print("\nTop 20 ALL raw HZ novel candidates (<=10 Me, no known_flag, sorted by dlnl_jit) for transparency:")
        raw_nov = cdf[cdf["in_opt_hz"] & (cdf["known_flag"] == "") & (cdf["msini_me"] <= 10.0)].head(20)
        print(raw_nov[["carmenes_id", "star", "n_nights", "P_cand", "msini_me", "K_ms", "dlnl_jit", "fap_hz",
                       "prot_flag", "glob_alias", "min_act_col", "min_act_p", "ccf_z_proj", "half_cos_dphi"]].to_string(index=False))


def main():
    cat = pd.read_parquet(DATA / "carmenes_catalog_hz.parquet")
    rvs = pd.read_parquet(DATA / "carmenes_rvs.parquet")
    nea = pd.read_parquet(DATA / "nea_planets.parquet")
    known_map = match_known_planets_strict(cat, nea)
    # Save strict known-planet map
    with open(DATA / "strict_known_planets.json", "w") as f:
        json.dump(known_map, f, indent=1)
    run_positive_controls(cat, rvs, known_map)
    run_hz_search(cat, rvs, known_map)


if __name__ == "__main__":
    main()
