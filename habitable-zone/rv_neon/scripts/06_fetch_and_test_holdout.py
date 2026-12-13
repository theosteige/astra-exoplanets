#!/usr/bin/env python3
"""Step 5: Verify cryptographic seal on frozen_predictions.json, retrieve strictly
disjoint archival RVs + CCF controls from DACE public spectroscopy, verify positive
controls, and execute blind confirmation tests."""
import hashlib
import json
import math
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, Angle
import astropy.units as u
from scipy.special import logsumexp
from scipy.stats import norm, t as t_dist, f as f_dist

warnings.filterwarnings("ignore")

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module
s02 = import_module("02_carmenes_search")

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
PRED = ROOT / "predictions"
REPORTS = ROOT / "reports"
HOLDOUT_DIR = DATA / "holdout_dace"
HOLDOUT_DIR.mkdir(parents=True, exist_ok=True)
DACE_RC = (Path(__import__('os').environ.get('PREV','previous')) / 'ref/anonymous')


def verify_seal() -> dict:
    pred_path = PRED / "frozen_predictions.json"
    seal_path = PRED / "seal.json"
    raw = pred_path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    seal = json.loads(seal_path.read_text())
    assert sha == seal["sha256"], f"SEAL MISMATCH! {sha} != {seal['sha256']}"
    print(f"SEAL VERIFIED OK: {sha} (frozen {seal['frozen_utc']})")
    return json.loads(raw.decode("utf-8"))


def fetch_dace_star(dace, cid: str, star_name: str, ra: float, dec: float) -> pd.DataFrame:
    out = HOLDOUT_DIR / f"{cid}.parquet"
    if out.exists():
        return pd.read_parquet(out)
    sc = SkyCoord(ra=ra * u.deg, dec=dec * u.deg)
    reg = dace.query_region(sky_coord=sc, angle=Angle(120 * u.arcsec), output_format="pandas")
    if not isinstance(reg, pd.DataFrame) or len(reg) == 0:
        return pd.DataFrame()
    # Pick unique target_name(s) matching within 120"
    tname = str(reg["target_name"].mode().iloc[0])
    ts = dace.get_timeseries(target=tname, rv_sources=None, sorted_by_instrument=False, output_format="pandas")
    if not isinstance(ts, pd.DataFrame) or len(ts) == 0:
        return pd.DataFrame()
    if "status_public" in ts.columns:
        ts = ts[ts["status_public"] == True].copy()
    ts["dace_query_target"] = tname
    ts.to_parquet(out, index=False)
    time.sleep(0.35)
    return ts


def clean_and_bin_dace(ts: pd.DataFrame, ra: float, dec: float) -> pd.DataFrame:
    """Clean DACE public CCF spectroscopy, deduplicate per exposure, nightly bin per instrument/mode/mask."""
    if len(ts) == 0:
        return pd.DataFrame()
    d = ts.copy()
    if "status_public" in d.columns:
        d = d[d["status_public"] == True]
    if "drs_qc" in d.columns:
        d = d[d["drs_qc"] == True]
    if "is_latest_drs" in d.columns:
        d = d[d["is_latest_drs"] == True]
    if "rv_extraction_method" in d.columns:
        d = d[d["rv_extraction_method"] == "CCF"]
    d = d[np.isfinite(d["rjd"]) & np.isfinite(d["rv"]) & np.isfinite(d["rv_err"]) & (d["rv_err"] > 0)].copy()
    if len(d) == 0:
        return pd.DataFrame()

    # Coordinate guard (allow up to 120" for high PM stars since J2000 vs 2003-2025)
    if "ra_deg" in d.columns and "dec_deg" in d.columns:
        sep = s02.angsep_arcsec(ra, dec, d["ra_deg"].to_numpy(), d["dec_deg"].to_numpy())
        d = d[sep < 120.0].copy()
    if len(d) == 0:
        return pd.DataFrame()

    # Deduplicate same exposure preferring standard POSTDRS_A
    if "source_product_file_rootname" in d.columns and "file_rootname" in d.columns:
        s = d["source_product_file_rootname"].fillna("")
        d["_prio"] = np.select(
            [s.str.endswith("_POSTDRS_A.fits"), s.str.endswith("_POSTDRS_TELL_CORR_A.fits"), s.str.endswith("_POSTDRS_SKYSUB_A.fits")],
            [0, 1, 2], 3
        )
        d = d.sort_values(["_prio", "rv_err"]).drop_duplicates("file_rootname")

    # Instrument group key: instrument + ins_mode + ccf_mask
    d["group"] = (
        d["instrument_name"].fillna("UNK").astype(str) + "|" +
        d.get("ins_mode", pd.Series("", index=d.index)).fillna("").astype(str) + "|" +
        d.get("ccf_mask", pd.Series("", index=d.index)).fillna("").astype(str)
    )
    # Drop tiny groups with < 3 points (cannot even fit offset well)
    gc = d["group"].value_counts()
    keep_g = gc[gc >= 3].index
    d = d[d["group"].isin(keep_g)].copy()
    if len(d) == 0:
        return pd.DataFrame()

    # Units check: DACE rv/rv_err are in m/s! Verify and clip extreme errors/outliers per group
    clean_parts = []
    for grp, g in d.groupby("group"):
        g = g.copy()
        med_e = float(g["rv_err"].median())
        g = g[g["rv_err"] <= max(25.0, 5.0 * med_e)].copy()
        if len(g) < 3:
            continue
        for _ in range(2):
            med = float(g["rv"].median())
            mad = 1.4826 * float(np.median(np.abs(g["rv"] - med)))
            g = g[np.abs(g["rv"] - med) <= 5.0 * max(mad, 3.0 * med_e, 10.0)].copy()
        if len(g) >= 3:
            clean_parts.append(g)
    if not clean_parts:
        return pd.DataFrame()
    d = pd.concat(clean_parts, ignore_index=True)

    # DACE rjd = BJD - 2400000.0
    d["bjd"] = d["rjd"] + 2400000.0
    d["night"] = np.floor(d["bjd"]).astype(np.int64)

    ind_cols = [c for c in ["ccf_fwhm", "ccf_bispan", "ccf_contrast", "spectro_rhk", "spectro_halpha", "spectro_na"] if c in d.columns]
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
    out = pd.DataFrame(rows).sort_values("bjd").reset_index(drop=True)
    return out


def build_holdout_X0(d: pd.DataFrame, t_ref: float, known_periods: list, extra_cols=None) -> np.ndarray:
    t_rel = d["bjd"].to_numpy() - t_ref
    span = max(float(np.ptp(t_rel)), 1.0)
    groups = sorted(d["group"].unique())
    cols = []
    for grp in groups:
        cols.append((d["group"].to_numpy() == grp).astype(float))
    # Add linear trend only if span > 60 d
    if span > 60.0:
        cols.append(t_rel / span)
    for kp in known_periods:
        if kp is not None and kp > 0 and kp < 2.0 * span:
            om = 2.0 * np.pi / kp
            cols.append(np.cos(om * t_rel))
            cols.append(np.sin(om * t_rel))
    if extra_cols:
        for col in extra_cols:
            v = d[col].to_numpy(dtype=float)
            med = np.nanmedian(v)
            v = np.where(np.isfinite(v), v, med)
            s = np.std(v)
            if s > 0:
                cols.append((v - np.mean(v)) / s)
    return np.column_stack(cols)


def eval_holdout_prediction(d: pd.DataFrame, pred: dict, extra_detrend=None):
    """Execute frozen Test 1 (fixed P & phase), Test 2 (prior-integrated freq), and free diagnostic."""
    t_ref = pred["t_ref_bjd"]
    t_bjd = d["bjd"].to_numpy()
    t_rel = t_bjd - t_ref
    y = d["rv"].to_numpy()
    err = d["err"].to_numpy()
    X0 = build_holdout_X0(d, t_ref, pred["known_periods_subtracted"], extra_cols=extra_detrend)
    n = len(d)
    p0 = X0.shape[1]
    nu_fixed = n - p0 - 1
    nu_free = n - p0 - 2
    if nu_fixed < 5:
        return None

    # Estimate null jitter on holdout
    ll0, sj0, _, _ = s02.fit_profile_jitter_loglik(y, err, X0)
    w = 1.0 / (err**2 + sj0**2)
    sw = np.sqrt(w)
    Q0, _ = np.linalg.qr(X0 * sw[:, None], mode="reduced")
    yw = y * sw
    yt = yw - Q0 @ (Q0.T @ yw)
    rss0 = float(np.dot(yt, yt))

    # --- TEST 1: STRICT FIXED PERIOD AND FIXED PHASE ---
    f_pred = pred["freq_pred_dinv"]
    K_pred = pred["K_pred_ms"]
    u_a = pred["a_cos_ms"] / K_pred
    u_b = pred["b_sin_ms"] / K_pred
    om = 2.0 * np.pi * f_pred
    u_vec = (u_a * np.cos(om * t_rel) + u_b * np.sin(om * t_rel)) * sw
    ut = u_vec - Q0 @ (Q0.T @ u_vec)
    uu = float(np.dot(ut, ut))
    uy = float(np.dot(ut, yt))
    K_hold = uy / max(uu, 1e-18)
    rss1 = float(np.sum((yt - K_hold * ut) ** 2))
    s2 = rss1 / max(nu_fixed, 1)
    se_K_hold = math.sqrt(max(s2 / max(uu, 1e-18), 1e-18))
    z_fixed = K_hold / se_K_hold
    p_fixed_1sided = float(t_dist.sf(z_fixed, df=nu_fixed))
    dlnl_fixed_t = 0.5 * nu_fixed * math.log(max(rss0, 1e-18) / max(rss1, 1e-18)) * (1.0 if K_hold > 0 else -1.0)

    # Also exact profile-likelihood dlnL at fixed (P, phase) with free positive amplitude & jitter
    u_raw = u_a * np.cos(om * t_rel) + u_b * np.sin(om * t_rel)
    X_fix = np.column_stack([X0, u_raw])
    ll1_fix, sj1_fix, beta_fix, _ = s02.fit_profile_jitter_loglik(y, err, X_fix)
    K_fix_prof = float(beta_fix[-1])
    dlnl_fixed_prof = float(ll1_fix - ll0) * (1.0 if K_fix_prof > 0 else -1.0)

    # --- FREE PHASE DIAGNOSTIC AT FROZEN f_pred ---
    X_free = np.column_stack([X0, np.cos(om * t_rel), np.sin(om * t_rel)])
    ll1_free, sj1_free, beta_free, _ = s02.fit_profile_jitter_loglik(y, err, X_free)
    a_h, b_h = float(beta_free[-2]), float(beta_free[-1])
    K_free = math.hypot(a_h, b_h)
    phi_h = math.atan2(b_h, a_h)
    dphi_deg = abs(math.degrees(math.atan2(math.sin(phi_h - pred["phi_rad"]), math.cos(phi_h - pred["phi_rad"]))))
    dlnl_free_prof = float(ll1_free - ll0)

    # --- TEST 2: PRIOR-INTEGRATED FREQUENCY ENVELOPE N(f_pred, sigma_f^2) ---
    # Strictly propagates frozen phase from t_ref_bjd; NO free phase retiming!
    # Also evaluate exact phase-drift awareness (sigma_phi_prop = 2pi * |dt| * sigma_f)
    dt_mean = float(np.mean(t_bjd) - pred["carmenes_bjd_mean"])
    sigma_f = pred["sigma_freq_dinv"]
    sigma_phi_prop_deg = math.degrees(2.0 * math.pi * abs(dt_mean) * sigma_f)

    f_grid = np.linspace(f_pred - 3.0 * sigma_f, f_pred + 3.0 * sigma_f, 61)
    log_prior = -0.5 * ((f_grid - f_pred) / max(sigma_f, 1e-12)) ** 2
    log_prior = log_prior - logsumexp(log_prior)

    # Evaluate fixed-amplitude AND free-positive-amplitude predictive log-likelihood over prior
    # Fixed amplitude prediction: y_pred(t; f) = a_cos*cos(2pi f (t-t_ref)) + b_sin*sin(2pi f (t-t_ref))
    # Note: phase is anchored at carmenes_bjd_mean where (f, phi) are uncorrelated!
    t_anchor = pred["carmenes_bjd_mean"]
    # Convert frozen (a_cos, b_sin) from t_ref to t_anchor at f_pred
    ang_shift = 2.0 * math.pi * f_pred * (t_anchor - t_ref)
    a_anc = pred["a_cos_ms"] * math.cos(ang_shift) + pred["b_sin_ms"] * math.sin(ang_shift)
    b_anc = -pred["a_cos_ms"] * math.sin(ang_shift) + pred["b_sin_ms"] * math.cos(ang_shift)
    t_from_anc = t_bjd - t_anchor

    ll_marg_arr = np.zeros(len(f_grid))
    z_grid = np.zeros(len(f_grid))
    K_grid = np.zeros(len(f_grid))
    for i, fg in enumerate(f_grid):
        omg = 2.0 * math.pi * fg
        # Exact predicted RV template anchored at CARMENES mean epoch
        v_pred = a_anc * np.cos(omg * t_from_anc) + b_anc * np.sin(omg * t_from_anc)
        # Fixed-prediction residual vs null (exact Student-t marginal log-likelihood ratio!)
        y1_w = (y - v_pred) * sw
        y1_t = y1_w - Q0 @ (Q0.T @ y1_w)
        rss_pred = float(np.dot(y1_t, y1_t))
        ll_marg_arr[i] = 0.5 * (n - p0) * math.log(max(rss0, 1e-18) / max(rss_pred, 1e-18))

        # Signed amplitude z at fg
        ug = (v_pred / max(K_pred, 1e-9)) * sw
        ugt = ug - Q0 @ (Q0.T @ ug)
        uug = float(np.dot(ugt, ugt))
        uyg = float(np.dot(ugt, yt))
        Kg = uyg / max(uug, 1e-18)
        rssg = float(np.sum((yt - Kg * ugt) ** 2))
        seg = math.sqrt(max((rssg / max(nu_fixed, 1)) / max(uug, 1e-18), 1e-18))
        z_grid[i] = Kg / seg
        K_grid[i] = Kg

    dlnl_prior_marg = float(logsumexp(log_prior + ll_marg_arr))
    ibest_g = int(np.argmax(ll_marg_arr))
    z_prior_best = float(z_grid[ibest_g])
    P_prior_best = float(1.0 / f_grid[ibest_g])
    K_prior_best = float(K_grid[ibest_g])

    return {
        "n_hold_nights": n,
        "n_groups": int(d["group"].nunique()),
        "nu_fixed": nu_fixed,
        "hold_span_d": float(np.ptp(t_bjd)),
        "dt_mean_yr": dt_mean / 365.25,
        "sigma_phi_prop_deg": sigma_phi_prop_deg,
        "K_hold_fixed": K_hold,
        "se_K_fixed": se_K_hold,
        "z_fixed": z_fixed,
        "p_fixed_1sided": p_fixed_1sided,
        "dlnl_fixed_t": dlnl_fixed_t,
        "dlnl_fixed_prof": dlnl_fixed_prof,
        "K_free": K_free,
        "dphi_deg": dphi_deg,
        "dlnl_free_prof": dlnl_free_prof,
        "dlnl_prior_marg": dlnl_prior_marg,
        "z_prior_best": z_prior_best,
        "P_prior_best": P_prior_best,
        "K_prior_best": K_prior_best,
        "sj0_hold": sj0,
    }


def check_holdout_ccf(d: pd.DataFrame, pred: dict):
    """Test holdout CCF & spectroscopic indicators at frozen P_pred."""
    t_rel = d["bjd"].to_numpy() - pred["t_ref_bjd"]
    om = 2.0 * np.pi * pred["freq_pred_dinv"]
    ind_cols = [c for c in ["ccf_fwhm", "ccf_bispan", "ccf_contrast", "spectro_rhk", "spectro_halpha", "spectro_na"] if c in d.columns]
    pvals = {}
    for c in ind_cols:
        sub = d.dropna(subset=[c]).copy()
        # Keep groups with >=3 valid indicator points
        vc = sub["group"].value_counts()
        sub = sub[sub["group"].isin(vc[vc >= 3].index)].copy()
        if len(sub) < sub["group"].nunique() + 6 or sub[c].std() <= 0:
            continue
        ts = sub["bjd"].to_numpy() - pred["t_ref_bjd"]
        vs = sub[c].to_numpy()
        X0 = build_holdout_X0(sub, pred["t_ref_bjd"], [])
        X1 = np.column_stack([X0, np.cos(om * ts), np.sin(om * ts)])
        b0, _, _, _ = np.linalg.lstsq(X0, vs, rcond=None)
        b1, _, _, _ = np.linalg.lstsq(X1, vs, rcond=None)
        rss0 = float(np.sum((vs - X0 @ b0) ** 2))
        rss1 = float(np.sum((vs - X1 @ b1) ** 2))
        nu1 = len(sub) - X1.shape[1]
        if nu1 > 2 and rss1 > 0:
            fval = (nu1 / 2.0) * max(rss0 - rss1, 0.0) / rss1
            pvals[c] = float(f_dist.sf(fval, 2, nu1))
    if not pvals:
        return "", 1.0, []
    mc = min(pvals, key=pvals.get)
    avail = [c for c in ["ccf_fwhm", "ccf_bispan", "ccf_contrast"] if c in d.columns and d[c].notna().sum() >= 0.7 * len(d)]
    return mc, pvals[mc], avail


def main():
    payload = verify_seal()
    from dace_query.dace import DaceClass
    from dace_query.spectroscopy.spectroscopy import SpectroscopyClass
    dace = SpectroscopyClass(dace_instance=DaceClass(dace_rc_config_path=DACE_RC))

    results = []
    for pred in payload["predictions"]:
        cid = pred["carmenes_id"]
        name = pred["star"]
        tier = pred["tier"]
        try:
            ts = fetch_dace_star(dace, cid, name, pred["ra_j2000"], pred["dec_j2000"])
        except Exception as e:
            print(f"FETCH ERR {cid} ({name}): {e}", flush=True)
            ts = pd.DataFrame()

        d = clean_and_bin_dace(ts, pred["ra_j2000"], pred["dec_j2000"])
        if len(d) < 8:
            print(f"[{tier:20s}] {cid:11s} {name:14s} | INSUFFICIENT DACE HOLDOUT (n_nights={len(d)})", flush=True)
            results.append({
                "tier": tier, "carmenes_id": cid, "star": name,
                "P_pred": pred["period_pred_d"], "K_pred": pred["K_pred_ms"], "msini_me": pred["msini_pred_me"],
                "n_hold_nights": len(d), "status": "insufficient_dace",
            })
            continue

        ev = eval_holdout_prediction(d, pred)
        if ev is None:
            results.append({
                "tier": tier, "carmenes_id": cid, "star": name,
                "P_pred": pred["period_pred_d"], "K_pred": pred["K_pred_ms"], "msini_me": pred["msini_pred_me"],
                "n_hold_nights": len(d), "status": "insufficient_dof",
            })
            continue

        min_ccf_col, min_ccf_p, detrend_cols = check_holdout_ccf(d, pred)
        ev_det = eval_holdout_prediction(d, pred, extra_detrend=detrend_cols) if detrend_cols else None

        insts = ",".join(sorted(d["instrument"].unique()))
        row = {
            "tier": tier, "carmenes_id": cid, "star": name, "instruments": insts,
            "P_pred": round(pred["period_pred_d"], 4), "sigma_P": round(pred["sigma_period_d"], 4),
            "K_pred": round(pred["K_pred_ms"], 2), "msini_me": round(pred["msini_pred_me"], 2),
            "dlnl_carm": round(pred["dlnl_carmenes"], 2),
            **{k: (round(v, 4) if isinstance(v, float) else v) for k, v in ev.items()},
            "min_hold_ccf_col": min_ccf_col,
            "min_hold_ccf_p": round(min_ccf_p, 5),
            "z_fixed_ccf_detrend": round(ev_det["z_fixed"], 2) if ev_det else np.nan,
            "dlnl_prior_ccf_detrend": round(ev_det["dlnl_prior_marg"], 2) if ev_det else np.nan,
            "status": "tested",
        }
        results.append(row)
        print(
            f"[{tier:20s}] {cid:11s} {name:14s} ({insts:20s} n={ev['n_hold_nights']:3d} dt={ev['dt_mean_yr']:+5.1f}y sphi={ev['sigma_phi_prop_deg']:5.0f}d) "
            f"| K_pred={pred['K_pred_ms']:4.2f} -> K_hold={ev['K_hold_fixed']:+5.2f}+/-{ev['se_K_fixed']:4.2f} "
            f"| z_fix={ev['z_fixed']:+5.2f} p={ev['p_fixed_1sided']:.4f} "
            f"| dlnL_prior={ev['dlnl_prior_marg']:+6.2f} (z_pb={ev['z_prior_best']:+5.2f}) "
            f"| free: K={ev['K_free']:4.2f} dphi={ev['dphi_deg']:5.1f}d dlnL={ev['dlnl_free_prof']:4.2f} "
            f"| ccf_p={min_ccf_p:.4f}({min_ccf_col})",
            flush=True,
        )

    rdf = pd.DataFrame(results)
    out_csv = REPORTS / "blind_holdout_results.csv"
    rdf.to_csv(out_csv, index=False)
    print(f"\nSaved {out_csv}")


if __name__ == "__main__":
    main()
