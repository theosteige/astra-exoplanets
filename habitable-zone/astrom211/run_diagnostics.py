#!/usr/bin/env python3
"""
Blinded residual diagnostics, ANOVA, acceleration/jerk tests, systematics audit,
blind Keplerian periodogram, targeted K2-period test, and empirical transit-level
noise calibration for EPIC 211904757 (660995883467817472) and 30 local matched controls.
"""

import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import optimize, stats

TARGET_SID = 660995883467817472
P_K2_DAYS = 26.6715243604
SEC_PER_YR = 365.25 * 86400.0
DAYS_PER_YR = 365.25
T_REF = 2017.5

DATA_DIR = Path("data")
RES_DIR = Path("results")
RES_DIR.mkdir(exist_ok=True)


def extract_ccd_and_transits(ea_df: pd.DataFrame, cut: str = "agis"):
    """
    Extract CCD-level arrays and FoV-transit-averaged arrays from EpochAstrometry rows.
    cut:
      - 'agis': used_by_agis_al == True (primary)
      - 'all_af': all AF CCDs (indices 1..end), ignoring used_by_agis_al
      - 'no_mp_blend': used_by_agis_al == True and not multipeak and not blended
    """
    ccd_rows = []
    tr_rows = []

    for _, row in ea_df.iterrows():
        tid = int(row["transit_id"])
        mp = bool(row["multipeak"]) if row["multipeak"] is not None else False
        bl = bool(row["blended"]) if row["blended"] is not None else False
        if cut == "no_mp_blend" and (mp or bl):
            continue

        times = row["obs_time_tcb"]
        bcorr = float(row["obs_time_bary_corr"]) if (row["obs_time_bary_corr"] is not None and np.isfinite(row["obs_time_bary_corr"])) else 0.0
        psis = row["scan_pos_angle"]
        pfal = float(row["parallax_factor_al"])
        cfal = row["colour_factor_al"]
        wal = row["centroid_pos_al"]
        eal = row["centroid_pos_error_al"]
        used = row["used_by_agis_al"]
        ipd_eal = row["ipd_error_al"]
        subpix = row["sub_pixel_coord"]
        dist_ci = row["source_dist_to_last_ci"]
        g_mag = float(row["g_mag"]) if (row["g_mag"] is not None and np.isfinite(row["g_mag"])) else np.nan
        ac_rate = float(row["ac_rate"]) if (row["ac_rate"] is not None and np.isfinite(row["ac_rate"])) else np.nan
        t_acq = int(row["transit_acq_flags"]) if row["transit_acq_flags"] is not None else 0
        t_proc = int(row["transit_proc_flags"]) if row["transit_proc_flags"] is not None else 0

        sel_t, sel_sin, sel_cos, sel_pf, sel_cf, sel_w, sel_e, sel_sp, sel_ci = [], [], [], [], [], [], [], [], []
        for idx in range(len(wal)):
            wi = wal[idx]
            ei = eal[idx]
            ui = bool(used[idx])
            if wi is None or ei is None or not np.isfinite(wi) or not np.isfinite(ei) or ei <= 0:
                continue
            if cut in ("agis", "no_mp_blend") and not ui:
                continue
            if cut == "all_af" and idx == 0:
                # idx 0 is Sky Mapper (SM); AF1..AF9 are idx >= 1
                continue
            ti = (float(times[idx]) + bcorr) * 1e-9 / SEC_PER_YR + 2010.0 - T_REF
            psi_r = math.radians(float(psis[idx]))
            spsi = math.sin(psi_r)
            cpsi = math.cos(psi_r)
            ci_val = float(cfal[idx]) if (cfal[idx] is not None and np.isfinite(cfal[idx])) else 0.0
            sp_val = float(subpix[idx]) if (subpix is not None and idx < len(subpix) and subpix[idx] is not None and np.isfinite(subpix[idx])) else np.nan
            dci_val = float(dist_ci[idx]) if (dist_ci is not None and idx < len(dist_ci) and dist_ci[idx] is not None and np.isfinite(dist_ci[idx])) else np.nan
            ccd_rows.append((tid, idx, ti, spsi, cpsi, pfal, ci_val, float(wi), float(ei), ui, mp, bl, g_mag, ac_rate, sp_val, dci_val))
            sel_t.append(ti); sel_sin.append(spsi); sel_cos.append(cpsi); sel_pf.append(pfal)
            sel_cf.append(ci_val); sel_w.append(float(wi)); sel_e.append(float(ei))
            sel_sp.append(sp_val); sel_ci.append(dci_val)

        if len(sel_w) > 0:
            w_arr = np.array(sel_w)
            e_arr = np.array(sel_e)
            wt = 1.0 / (e_arr ** 2)
            wsum = np.sum(wt)
            w_bar = np.sum(wt * w_arr) / wsum
            e_bar = 1.0 / math.sqrt(wsum)
            t_bar = np.sum(wt * np.array(sel_t)) / wsum
            sin_bar = np.sum(wt * np.array(sel_sin)) / wsum
            cos_bar = np.sum(wt * np.array(sel_cos)) / wsum
            # Re-normalize scan unit vector (deviation from 1 is ~1e-10 across 44s transit)
            norm = math.hypot(sin_bar, cos_bar)
            sin_bar /= norm
            cos_bar /= norm
            cf_bar = np.sum(wt * np.array(sel_cf)) / wsum
            sp_bar = float(np.nanmean(sel_sp)) if np.any(np.isfinite(sel_sp)) else np.nan
            dci_bar = float(np.nanmean(sel_ci)) if np.any(np.isfinite(sel_ci)) else np.nan
            tr_rows.append((
                tid, len(sel_w), t_bar, sin_bar, cos_bar, pfal, cf_bar, w_bar, e_bar,
                mp, bl, g_mag, ac_rate, sp_bar, dci_bar, t_acq, t_proc
            ))

    ccd_df = pd.DataFrame(ccd_rows, columns=[
        "transit_id", "ccd_idx", "t_yr", "sin_psi", "cos_psi", "pf_al", "cf_al",
        "w_al", "err_al", "used_agis", "multipeak", "blended", "g_mag", "ac_rate", "subpix", "dist_ci"
    ])
    tr_df = pd.DataFrame(tr_rows, columns=[
        "transit_id", "n_ccd", "t_yr", "sin_psi", "cos_psi", "pf_al", "cf_al",
        "w_al", "err_al", "multipeak", "blended", "g_mag", "ac_rate", "subpix", "dist_ci",
        "transit_acq_flags", "transit_proc_flags"
    ]).sort_values("t_yr").reset_index(drop=True)
    return ccd_df, tr_df


def build_design_matrix(df: pd.DataFrame, n_params: int = 6):
    s = df["sin_psi"].to_numpy()
    c = df["cos_psi"].to_numpy()
    pf = df["pf_al"].to_numpy()
    t = df["t_yr"].to_numpy()
    cf = df["cf_al"].to_numpy()
    cols = [s, c, pf, t * s, t * c]
    if n_params == 6:
        cols.append(-cf)  # sign convention verified: model = -cf * (pseudocolour - nu_eff)
    return np.column_stack(cols)


def wls_fit(X: np.ndarray, y: np.ndarray, err: np.ndarray):
    W = 1.0 / (err ** 2)
    XtW = X.T * W
    A = XtW @ X
    cov = np.linalg.inv(A)
    beta = cov @ (XtW @ y)
    res = y - X @ beta
    chi2 = float(np.sum((res / err) ** 2))
    dof = len(y) - X.shape[1]
    return beta, cov, res, chi2, dof


def fit_accel_and_jerk(tr_df: pd.DataFrame, base_npar: int, err: np.ndarray):
    X0 = build_design_matrix(tr_df, base_npar)
    y = tr_df["w_al"].to_numpy()
    t = tr_df["t_yr"].to_numpy()
    s = tr_df["sin_psi"].to_numpy()
    c = tr_df["cos_psi"].to_numpy()

    b0, cov0, r0, chi2_0, dof0 = wls_fit(X0, y, err)

    # 7p (or 8p if base=6p) constant acceleration: + 0.5 a_ra t^2 sin(psi) + 0.5 a_dec t^2 cos(psi)
    X_acc = np.column_stack([X0, 0.5 * (t ** 2) * s, 0.5 * (t ** 2) * c])
    ba, cova, ra, chi2_a, dofa = wls_fit(X_acc, y, err)
    dchi2_acc = chi2_0 - chi2_a
    p_acc_chi2 = float(stats.chi2.sf(max(0.0, dchi2_acc), 2))
    f_acc = (dchi2_acc / 2.0) / (chi2_a / max(1, dofa))
    p_acc_f = float(stats.f.sf(max(0.0, f_acc), 2, max(1, dofa)))
    a_ra, a_dec = float(ba[-2]), float(ba[-1])
    cov_a2 = cova[-2:, -2:]
    a_tot = math.hypot(a_ra, a_dec)
    if a_tot > 0:
        u = np.array([a_ra / a_tot, a_dec / a_tot])
        a_tot_err = float(math.sqrt(max(1e-18, u @ cov_a2 @ u)))
    else:
        a_tot_err = float(math.sqrt(0.5 * np.trace(cov_a2)))
    a_vec = np.array([a_ra, a_dec])
    a_mahal = float(math.sqrt(max(0.0, a_vec @ np.linalg.inv(cov_a2) @ a_vec)))

    # 9p (or 10p if base=6p) jerk: + (1/6) j_ra t^3 sin(psi) + (1/6) j_dec t^3 cos(psi)
    X_jrk = np.column_stack([X_acc, (1.0 / 6.0) * (t ** 3) * s, (1.0 / 6.0) * (t ** 3) * c])
    bj, covj, rj, chi2_j, dofj = wls_fit(X_jrk, y, err)
    dchi2_jrk_total = chi2_0 - chi2_j
    dchi2_jrk_extra = chi2_a - chi2_j
    p_jrk_chi2 = float(stats.chi2.sf(max(0.0, dchi2_jrk_total), 4))

    return {
        "chi2_base": chi2_0,
        "dof_base": dof0,
        "red_chi2_base": chi2_0 / max(1, dof0),
        "p_base": float(stats.chi2.sf(chi2_0, max(1, dof0))),
        "dchi2_acc": float(dchi2_acc),
        "p_acc_chi2": p_acc_chi2,
        "p_acc_f": p_acc_f,
        "a_ra_mas_yr2": a_ra,
        "a_ra_err": float(math.sqrt(cov_a2[0, 0])),
        "a_dec_mas_yr2": a_dec,
        "a_dec_err": float(math.sqrt(cov_a2[1, 1])),
        "a_tot_mas_yr2": a_tot,
        "a_tot_err": a_tot_err,
        "a_mahal_sigma": a_mahal,
        "dchi2_jerk_total": float(dchi2_jrk_total),
        "dchi2_jerk_extra": float(dchi2_jrk_extra),
        "p_jerk_chi2": p_jrk_chi2,
        "j_ra_mas_yr3": float(bj[-2]),
        "j_dec_mas_yr3": float(bj[-1]),
        "beta_base": b0.tolist(),
        "err_base": np.sqrt(np.diag(cov0)).tolist(),
        "res_base": r0,
    }


def circular_thiele_innes_periodogram(tr_df: pd.DataFrame, base_npar: int, err: np.ndarray, periods_days: np.ndarray):
    """
    Exact linear joint WLS fit of [5p/6p baseline + circular Thiele-Innes (A, B, F, G)]
    at each trial period P.
    For e=0, X(t) = cos(omega t), Y(t) = sin(omega t):
      Delta_alpha*(t) = B cos(wt) + G sin(wt)
      Delta_delta(t)  = A cos(wt) + F sin(wt)
      w_orb(t) = (B sin_psi + A cos_psi) cos(wt) + (G sin_psi + F cos_psi) sin(wt)
    We pre-whiten by projecting out the baseline X0 once using QR decomposition!
    """
    X0 = build_design_matrix(tr_df, base_npar)
    y = tr_df["w_al"].to_numpy()
    t_days = tr_df["t_yr"].to_numpy() * DAYS_PER_YR
    s = tr_df["sin_psi"].to_numpy()
    c = tr_df["cos_psi"].to_numpy()
    inv_e = 1.0 / err

    # Weighted baseline QR
    Xw = X0 * inv_e[:, None]
    yw = y * inv_e
    Q0, _ = np.linalg.qr(Xw, mode="reduced")
    rw = yw - Q0 @ (Q0.T @ yw)  # whitened baseline residuals, sum(rw^2) = chi2_0

    dchi2 = np.zeros(len(periods_days), dtype=np.float64)
    a_phot_est = np.zeros(len(periods_days), dtype=np.float64)
    # 4 orbital basis columns per period:
    # u1 = cos(wt)*cos(psi) -> A, u2 = cos(wt)*sin(psi) -> B,
    # u3 = sin(wt)*cos(psi) -> F, u4 = sin(wt)*sin(psi) -> G
    for idx, P in enumerate(periods_days):
        ph = (2.0 * math.pi / P) * t_days
        cp = np.cos(ph)
        sp = np.sin(ph)
        Uw = np.column_stack([cp * c, cp * s, sp * c, sp * s]) * inv_e[:, None]
        # Project orthogonal to baseline X0
        U_perp = Uw - Q0 @ (Q0.T @ Uw)
        # Solve 4x4 normal equations via SVD/lstsq (safe near 1-yr parallax alias)
        Gmat = U_perp.T @ U_perp
        rhs = U_perp.T @ rw
        try:
            theta, _, rank, _ = np.linalg.lstsq(Gmat, rhs, rcond=1e-10)
            dc = float(rhs @ theta)
            dchi2[idx] = max(0.0, dc)
            # Thiele-Innes -> semimajor axis alpha_phot:
            # u = (A^2 + B^2 + F^2 + G^2)/2, v = AG - BF, a = sqrt(u + sqrt(u^2 - v^2))
            A, B, F, G = theta
            u = 0.5 * (A*A + B*B + F*F + G*G)
            v = A*G - B*F
            disc = max(0.0, u*u - v*v)
            a_phot_est[idx] = math.sqrt(max(0.0, u + math.sqrt(disc)))
        except np.linalg.LinAlgError:
            dchi2[idx] = 0.0
            a_phot_est[idx] = 0.0
    return dchi2, a_phot_est


def evaluate_targeted_period(tr_df: pd.DataFrame, base_npar: int, err: np.ndarray, P_days: float):
    """Detailed fit at a fixed period (e.g. K2 transit period 26.6715243604 d) including covariance & upper limit."""
    X0 = build_design_matrix(tr_df, base_npar)
    y = tr_df["w_al"].to_numpy()
    t_days = tr_df["t_yr"].to_numpy() * DAYS_PER_YR
    s = tr_df["sin_psi"].to_numpy()
    c = tr_df["cos_psi"].to_numpy()

    _, _, _, chi2_0, dof0 = wls_fit(X0, y, err)
    ph = (2.0 * math.pi / P_days) * t_days
    cp, sp = np.cos(ph), np.sin(ph)
    X_orb = np.column_stack([X0, cp * c, cp * s, sp * c, sp * s])
    b, cov, _, chi2_orb, dofo = wls_fit(X_orb, y, err)
    dchi2 = float(max(0.0, chi2_0 - chi2_orb))
    p_val = float(stats.chi2.sf(dchi2, 4))
    ti = b[-4:]
    cov_ti = cov[-4:, -4:]
    A, B, F, G = ti
    u = 0.5 * (A*A + B*B + F*F + G*G)
    v = A*G - B*F
    a_hat = math.sqrt(max(0.0, u + math.sqrt(max(0.0, u*u - v*v))))

    # Parametric Monte Carlo draw from posterior N(ti, cov_ti) for 95% and 99.7% upper limits on alpha_phot
    rng = np.random.default_rng(211904757)
    draws = rng.multivariate_normal(ti, cov_ti, size=20000)
    u_d = 0.5 * np.sum(draws**2, axis=1)
    v_d = draws[:, 0]*draws[:, 3] - draws[:, 1]*draws[:, 2]
    a_d = np.sqrt(np.maximum(0.0, u_d + np.sqrt(np.maximum(0.0, u_d**2 - v_d**2))))
    return {
        "period_days": P_days,
        "dchi2": dchi2,
        "p_value": p_val,
        "thiele_innes_ABFG_mas": ti.tolist(),
        "thiele_innes_err_mas": np.sqrt(np.diag(cov_ti)).tolist(),
        "alpha_phot_hat_mas": float(a_hat),
        "alpha_phot_p50_mas": float(np.percentile(a_d, 50)),
        "alpha_phot_p95_mas": float(np.percentile(a_d, 95)),
        "alpha_phot_p997_mas": float(np.percentile(a_d, 99.7)),
    }


def analyze_star(ea_df: pd.DataFrame, gs_row: dict, periods_days: np.ndarray, jitter_floor: float = 0.0, cut: str = "agis", force_npar: int = None):
    base_npar = force_npar if force_npar is not None else (6 if int(gs_row["astrometric_params"]) == 95 else 5)
    ccd_df, tr_df = extract_ccd_and_transits(ea_df, cut=cut)

    # CCD-level baseline fit
    X_ccd = build_design_matrix(ccd_df, base_npar)
    b_ccd, _, r_ccd, chi2_ccd, dof_ccd = wls_fit(X_ccd, ccd_df["w_al"].to_numpy(), ccd_df["err_al"].to_numpy())
    z_ccd = r_ccd / ccd_df["err_al"].to_numpy()

    # Within-transit ANOVA
    within_vars = []
    for tid, grp in ccd_df.assign(z=z_ccd).groupby("transit_id"):
        if len(grp) >= 2:
            within_vars.append(float(np.var(grp["z"].to_numpy(), ddof=1)))
    within_z_var = float(np.mean(within_vars)) if within_vars else np.nan

    # Transit-level error vector (with optional quadrature jitter floor)
    err_raw = tr_df["err_al"].to_numpy()
    err_eff = np.sqrt(err_raw**2 + jitter_floor**2)

    # Baseline + acceleration + jerk
    diag = fit_accel_and_jerk(tr_df, base_npar, err_eff)
    res = diag.pop("res_base")
    z_tr = res / err_eff

    # Scan-angle isotropy (eigenvalue ratio of 2x2 scan direction covariance)
    S = np.column_stack([tr_df["sin_psi"].to_numpy(), tr_df["cos_psi"].to_numpy()])
    evals = np.sort(np.linalg.eigvalsh((S.T @ S) / len(tr_df)))
    scan_iso = float(evals[0] / max(1e-12, evals[1]))

    # Leave-one-transit-out outlier check
    X0 = build_design_matrix(tr_df, base_npar)
    W = 1.0 / (err_eff**2)
    Xw = X0 * (1.0 / err_eff)[:, None]
    H_diag = np.sum(Xw * (Xw @ np.linalg.inv(Xw.T @ Xw)), axis=1)
    # Exact LOTO delta chi2 for weighted least squares: r_i^2 / (sigma_i^2 * (1 - h_ii))
    loto_dchi2 = (z_tr**2) / np.maximum(1e-6, 1.0 - H_diag)
    max_loto = float(np.max(loto_dchi2))
    max_abs_z = float(np.max(np.abs(z_tr)))
    mad_z = float(1.4826 * np.median(np.abs(z_tr - np.median(z_tr))))
    rms_res_mas = float(np.sqrt(np.mean(res**2)))
    shapiro_p = float(stats.shapiro(z_tr).pvalue) if 3 <= len(z_tr) <= 5000 else np.nan

    # Systematics correlations
    sys_corrs = {}
    psi_rad = np.arctan2(tr_df["sin_psi"].to_numpy(), tr_df["cos_psi"].to_numpy())
    for name, vec in [
        ("time", tr_df["t_yr"].to_numpy()),
        ("sin_psi", tr_df["sin_psi"].to_numpy()),
        ("cos_psi", tr_df["cos_psi"].to_numpy()),
        ("sin_2psi", np.sin(2.0 * psi_rad)),
        ("cos_2psi", np.cos(2.0 * psi_rad)),
        ("g_mag", tr_df["g_mag"].to_numpy()),
        ("ac_rate", tr_df["ac_rate"].to_numpy()),
        ("subpix", tr_df["subpix"].to_numpy()),
        ("dist_ci", tr_df["dist_ci"].to_numpy()),
        ("cf_al", tr_df["cf_al"].to_numpy()),
    ]:
        m = np.isfinite(vec) & np.isfinite(z_tr)
        if np.sum(m) >= 8 and np.std(vec[m]) > 0:
            rho, pv = stats.spearmanr(vec[m], z_tr[m])
            sys_corrs[name] = {"rho": float(rho), "p": float(pv)}
        else:
            sys_corrs[name] = {"rho": np.nan, "p": np.nan}

    # Blind Keplerian circular periodogram
    dchi2_per, aphot_per = circular_thiele_innes_periodogram(tr_df, base_npar, err_eff, periods_days)
    best_idx = int(np.argmax(dchi2_per))

    # Targeted K2 period + harmonics
    k2_test = evaluate_targeted_period(tr_df, base_npar, err_eff, P_K2_DAYS)
    k2_half = evaluate_targeted_period(tr_df, base_npar, err_eff, P_K2_DAYS / 2.0)
    k2_dbl = evaluate_targeted_period(tr_df, base_npar, err_eff, P_K2_DAYS * 2.0)

    out = {
        "base_npar": base_npar,
        "cut": cut,
        "jitter_floor_mas": float(jitter_floor),
        "n_ccd": len(ccd_df),
        "n_transits": len(tr_df),
        "t_span_yr": float(tr_df["t_yr"].max() - tr_df["t_yr"].min()),
        "t_min_yr": float(tr_df["t_yr"].min() + T_REF),
        "t_max_yr": float(tr_df["t_yr"].max() + T_REF),
        "med_tr_err_raw_mas": float(np.median(err_raw)),
        "med_tr_err_eff_mas": float(np.median(err_eff)),
        "ccd_chi2": chi2_ccd,
        "ccd_dof": dof_ccd,
        "ccd_red_chi2": chi2_ccd / max(1, dof_ccd),
        "within_transit_z_var": within_z_var,
        "anova_tr_over_within": float(diag["red_chi2_base"] / within_z_var) if (np.isfinite(within_z_var) and within_z_var > 0) else np.nan,
        "rms_res_mas": rms_res_mas,
        "mad_z": mad_z,
        "max_abs_z": max_abs_z,
        "max_loto_dchi2": max_loto,
        "shapiro_p": shapiro_p,
        "scan_isotropy": scan_iso,
        "n_multipeak_tr": int(tr_df["multipeak"].sum()),
        "n_blended_tr": int(tr_df["blended"].sum()),
        "per_max_dchi2": float(dchi2_per[best_idx]),
        "per_best_period_days": float(periods_days[best_idx]),
        "per_best_aphot_mas": float(aphot_per[best_idx]),
        "k2_dchi2": k2_test["dchi2"],
        "k2_p_val": k2_test["p_value"],
        "k2_aphot_p95_mas": k2_test["alpha_phot_p95_mas"],
        "k2_aphot_p997_mas": k2_test["alpha_phot_p997_mas"],
        "k2_half_dchi2": k2_half["dchi2"],
        "k2_dbl_dchi2": k2_dbl["dchi2"],
        "sys_corrs": sys_corrs,
        "k2_full": k2_test,
        **diag,
    }
    return out, tr_df, res, dchi2_per, aphot_per


def main():
    lock = json.loads(Path("protocol.lock.json").read_text())
    proto_seed = int(lock["protocol_sha256"][:8], 16)

    target_gs = json.loads((DATA_DIR / "target_gaia_source.json").read_text())
    target_ea = pq.read_table(DATA_DIR / "target_epoch_astrometry.parquet").to_pandas()
    ctrl_cat = json.loads((DATA_DIR / "control_catalog.json").read_text())
    ctrl_gs_df = pq.read_table(DATA_DIR / "controls_gaia_source.parquet").to_pandas()
    ctrl_ea_df = pq.read_table(DATA_DIR / "controls_epoch_astrometry.parquet").to_pandas()

    ctrl_gs_map = {int(r["source_id"]): r.to_dict() for _, r in ctrl_gs_df.iterrows()}
    field_ctrl_meta = ctrl_cat["field_and_clean_controls"]
    field_sids = [int(r["source_id"]) for r in field_ctrl_meta]
    clean_sids = set(int(r["source_id"]) for r in field_ctrl_meta if r["is_clean_single"])
    field20_sids = set(int(r["source_id"]) for r in field_ctrl_meta if r["role"] == "field_matched_20")

    # Frequency grid: P in [1.0, 3000.0] days, df = 1 / (5 * 2010 d) ~ 1e-4 / d -> ~10,000 frequencies
    # To keep runtime snappy and dense everywhere:
    #   f in [1/3000, 1/1.0] with df = 1/(5 * 2000) = 1e-4 d^-1 -> 10,000 points!
    f_min = 1.0 / 3000.0
    f_max = 1.0 / 1.0
    df = 1.0 / (5.0 * 2000.0)
    freqs = np.arange(f_min, f_max + 0.5 * df, df)
    periods_days = 1.0 / freqs
    print(f"Periodogram grid: {len(periods_days)} frequencies from P={periods_days.min():.3f} d to {periods_days.max():.1f} d")

    # 1. BLINDED RUN (raw formal transit errors first) on target + 30 local controls
    all_sids = [TARGET_SID] + field_sids
    rng = np.random.default_rng(proto_seed)
    perm = rng.permutation(len(all_sids))
    blind_map = {}
    blind_records = []

    raw_results_by_sid = {}
    tr_by_sid = {}
    for b_idx, orig_i in enumerate(perm):
        sid = all_sids[orig_i]
        label = f"STAR_{b_idx:02d}"
        blind_map[label] = sid
        if sid == TARGET_SID:
            ea_sub = target_ea
            gs_row = target_gs
        else:
            ea_sub = ctrl_ea_df[ctrl_ea_df["source_id"] == sid]
            gs_row = ctrl_gs_map[sid]
        res_dict, tr_df, res_vec, dchi2_per, aphot_per = analyze_star(ea_sub, gs_row, periods_days, jitter_floor=0.0, cut="agis")
        raw_results_by_sid[sid] = (res_dict, tr_df, res_vec, dchi2_per, aphot_per)
        tr_by_sid[sid] = tr_df
        blind_records.append({
            "blind_id": label,
            "n_ccd": res_dict["n_ccd"],
            "n_transits": res_dict["n_transits"],
            "t_span_yr": round(res_dict["t_span_yr"], 4),
            "med_tr_err_raw_mas": round(res_dict["med_tr_err_raw_mas"], 5),
            "ccd_red_chi2": round(res_dict["ccd_red_chi2"], 4),
            "within_transit_z_var": round(res_dict["within_transit_z_var"], 4),
            "tr_red_chi2_raw": round(res_dict["red_chi2_base"], 4),
            "anova_ratio": round(res_dict["anova_tr_over_within"], 4),
            "rms_res_mas": round(res_dict["rms_res_mas"], 5),
            "dchi2_acc_raw": round(res_dict["dchi2_acc"], 3),
            "a_tot_mas_yr2": round(res_dict["a_tot_mas_yr2"], 5),
            "a_mahal_raw": round(res_dict["a_mahal_sigma"], 3),
            "dchi2_jerk_raw": round(res_dict["dchi2_jerk_total"], 3),
            "per_max_dchi2_raw": round(res_dict["per_max_dchi2"], 3),
            "per_best_P_d": round(res_dict["per_best_period_days"], 3),
            "k2_dchi2_raw": round(res_dict["k2_dchi2"], 3),
            "max_loto_dchi2": round(res_dict["max_loto_dchi2"], 3),
            "shapiro_p": round(res_dict["shapiro_p"], 4),
            "scan_isotropy": round(res_dict["scan_isotropy"], 4),
        })

    # Write BLINDED table before unblinding!
    blind_df = pd.DataFrame(blind_records)
    blind_df.to_csv(RES_DIR / "blinded_diagnostics_raw.csv", index=False)
    with open(RES_DIR / "unblinding_key.json", "w") as f:
        json.dump(blind_map, f, indent=2)
    print(f"Saved blinded_diagnostics_raw.csv ({len(blind_df)} anonymized stars) and unblinding_key.json")

    # 2. CALIBRATE TRANSIT-LEVEL JITTER FLOOR strictly on the 18 clean single-star local controls!
    clean_red_chi2_raw = np.array([raw_results_by_sid[s][0]["red_chi2_base"] for s in sorted(clean_sids)])
    print(f"\n=== CLEAN SINGLE-STAR CONTROL CALIBRATION (N={len(clean_sids)}) ===")
    print(f"  Raw transit reduced chi2: median={np.median(clean_red_chi2_raw):.4f}, IQR=[{np.percentile(clean_red_chi2_raw,25):.4f}, {np.percentile(clean_red_chi2_raw,75):.4f}], p90={np.percentile(clean_red_chi2_raw,90):.4f}")

    def median_clean_red_chi2(jitter):
        vals = []
        for s in sorted(clean_sids):
            tr_df = tr_by_sid[s]
            base_npar = 6 if int(ctrl_gs_map[s]["astrometric_params"]) == 95 else 5
            err_eff = np.sqrt(tr_df["err_al"].to_numpy()**2 + jitter**2)
            X0 = build_design_matrix(tr_df, base_npar)
            _, _, _, chi2, dof = wls_fit(X0, tr_df["w_al"].to_numpy(), err_eff)
            vals.append(chi2 / max(1, dof))
        return float(np.median(vals)) - 1.0

    if median_clean_red_chi2(0.0) <= 0.0:
        jitter_cal = 0.0
    else:
        jitter_cal = float(optimize.brentq(median_clean_red_chi2, 0.0, 0.5, xtol=1e-6))

    # Also compute per-control individual excess jitter (for 90th-percentile conservative jitter)
    indiv_jitters = []
    for s in sorted(clean_sids):
        tr_df = tr_by_sid[s]
        base_npar = 6 if int(ctrl_gs_map[s]["astrometric_params"]) == 95 else 5
        X0 = build_design_matrix(tr_df, base_npar)
        def f_one(j):
            e = np.sqrt(tr_df["err_al"].to_numpy()**2 + j**2)
            _, _, _, c2, df_ = wls_fit(X0, tr_df["w_al"].to_numpy(), e)
            return c2 / max(1, df_) - 1.0
        if f_one(0.0) <= 0.0:
            indiv_jitters.append(0.0)
        else:
            indiv_jitters.append(float(optimize.brentq(f_one, 0.0, 1.0, xtol=1e-6)))
    jitter_p90 = float(np.percentile(indiv_jitters, 90))
    print(f"  Calibrated quadrature transit floor (median red_chi2 = 1.00): sigma_floor_cal = {jitter_cal:.5f} mas")
    print(f"  90th-percentile clean control jitter floor: sigma_floor_p90 = {jitter_p90:.5f} mas")

    # 3. RE-RUN ALL CONTROLS + TARGET WITH CALIBRATED NOISE MODEL & UNBLIND!
    cal_rows = []
    cal_results_by_sid = {}
    for sid in all_sids:
        if sid == TARGET_SID:
            ea_sub = target_ea; gs_row = target_gs; role = "TARGET"
            is_clean = False
        else:
            ea_sub = ctrl_ea_df[ctrl_ea_df["source_id"] == sid]
            gs_row = ctrl_gs_map[sid]
            is_clean = sid in clean_sids
            role = "field20_clean" if (sid in field20_sids and is_clean) else ("field20_nonclean" if sid in field20_sids else "extra_clean")
        res_cal, tr_df, res_vec, dchi2_per, aphot_per = analyze_star(ea_sub, gs_row, periods_days, jitter_floor=jitter_cal, cut="agis")
        cal_results_by_sid[sid] = (res_cal, tr_df, res_vec, dchi2_per, aphot_per)
        cal_rows.append({
            "source_id": sid,
            "role": role,
            "is_clean_single": is_clean,
            "phot_g_mean_mag": float(gs_row["phot_g_mean_mag"]),
            "bp_rp": float(gs_row["bp_rp"]),
            "ruwe": float(gs_row["ruwe"]),
            "astrometric_excess_noise": float(gs_row["astrometric_excess_noise"]),
            "ipd_gof_harmonic_amplitude": float(gs_row["ipd_gof_harmonic_amplitude"]),
            "n_transits": res_cal["n_transits"],
            "n_ccd": res_cal["n_ccd"],
            "med_tr_err_raw_mas": res_cal["med_tr_err_raw_mas"],
            "med_tr_err_cal_mas": res_cal["med_tr_err_eff_mas"],
            "ccd_red_chi2": res_cal["ccd_red_chi2"],
            "within_transit_z_var": res_cal["within_transit_z_var"],
            "tr_red_chi2_raw": raw_results_by_sid[sid][0]["red_chi2_base"],
            "tr_red_chi2_cal": res_cal["red_chi2_base"],
            "rms_res_mas": res_cal["rms_res_mas"],
            "dchi2_acc_cal": res_cal["dchi2_acc"],
            "p_acc_cal": res_cal["p_acc_chi2"],
            "a_tot_mas_yr2": res_cal["a_tot_mas_yr2"],
            "a_tot_err": res_cal["a_tot_err"],
            "a_mahal_cal": res_cal["a_mahal_sigma"],
            "dchi2_jerk_cal": res_cal["dchi2_jerk_total"],
            "per_max_dchi2_cal": res_cal["per_max_dchi2"],
            "per_best_P_d": res_cal["per_best_period_days"],
            "per_best_aphot_mas": res_cal["per_best_aphot_mas"],
            "k2_dchi2_cal": res_cal["k2_dchi2"],
            "k2_p_val_cal": res_cal["k2_p_val"],
            "k2_aphot_p95_mas": res_cal["k2_aphot_p95_mas"],
            "max_loto_dchi2": res_cal["max_loto_dchi2"],
            "shapiro_p": res_cal["shapiro_p"],
            "scan_isotropy": res_cal["scan_isotropy"],
        })

    cal_df = pd.DataFrame(cal_rows)
    cal_df.to_csv(RES_DIR / "unblinded_calibrated_diagnostics.csv", index=False)

    # 4. TARGET SENSITIVITY VARIANTS (5p, all_af, no_mp_blend, raw_formal, conservative_jitter)
    t_variants = {}
    for vname, cut_v, npar_v, jit_v in [
        ("primary_6p_calibrated", "agis", 6, jitter_cal),
        ("variant_6p_raw_formal", "agis", 6, 0.0),
        ("variant_6p_conservative_p90", "agis", 6, jitter_p90),
        ("variant_5p_calibrated", "agis", 5, jitter_cal),
        ("variant_all_af_calibrated", "all_af", 6, jitter_cal),
        ("variant_no_mp_blend_calibrated", "no_mp_blend", 6, jitter_cal),
    ]:
        rv, _, _, _, _ = analyze_star(target_ea, target_gs, periods_days, jitter_floor=jit_v, cut=cut_v, force_npar=npar_v)
        t_variants[vname] = rv

    # Save target transit table + residuals + periodogram for plotting and forward modeling!
    t_res_cal, t_tr_df, t_res_vec, t_dchi2_per, t_aphot_per = cal_results_by_sid[TARGET_SID]
    t_tr_out = t_tr_df.copy()
    t_tr_out["err_cal_mas"] = np.sqrt(t_tr_out["err_al"]**2 + jitter_cal**2)
    t_tr_out["err_p90_mas"] = np.sqrt(t_tr_out["err_al"]**2 + jitter_p90**2)
    t_tr_out["res_6p_mas"] = t_res_vec
    t_tr_out["z_6p_cal"] = t_res_vec / t_tr_out["err_cal_mas"]
    t_tr_out.to_csv(RES_DIR / "target_transits.csv", index=False)

    np.savez_compressed(
        RES_DIR / "target_periodogram.npz",
        periods_days=periods_days,
        dchi2_cal=t_dchi2_per,
        aphot_cal_mas=t_aphot_per,
        dchi2_raw=raw_results_by_sid[TARGET_SID][3],
    )

    # Empirical percentiles from clean controls
    clean_df = cal_df[cal_df["is_clean_single"]]
    f20_df = cal_df[cal_df["role"].str.startswith("field20")]
    t_row = cal_df[cal_df["source_id"] == TARGET_SID].iloc[0]

    summary = {
        "calibration": {
            "n_clean_controls": int(len(clean_df)),
            "n_field20_controls": int(len(f20_df)),
            "clean_tr_red_chi2_raw_median": float(np.median(clean_red_chi2_raw)),
            "clean_tr_red_chi2_raw_iqr": [float(np.percentile(clean_red_chi2_raw, 25)), float(np.percentile(clean_red_chi2_raw, 75))],
            "sigma_floor_cal_mas": jitter_cal,
            "sigma_floor_p90_mas": jitter_p90,
            "clean_tr_red_chi2_cal_median": float(clean_df["tr_red_chi2_cal"].median()),
            "clean_dchi2_acc_p95": float(np.percentile(clean_df["dchi2_acc_cal"], 95)),
            "clean_dchi2_acc_max": float(clean_df["dchi2_acc_cal"].max()),
            "clean_per_max_dchi2_median": float(clean_df["per_max_dchi2_cal"].median()),
            "clean_per_max_dchi2_p95": float(np.percentile(clean_df["per_max_dchi2_cal"], 95)),
            "clean_per_max_dchi2_max": float(clean_df["per_max_dchi2_cal"].max()),
            "field20_ruwe_median": float(f20_df["ruwe"].median()),
            "field20_tr_red_chi2_cal_median": float(f20_df["tr_red_chi2_cal"].median()),
            "field20_per_max_dchi2_p95": float(np.percentile(f20_df["per_max_dchi2_cal"], 95)),
        },
        "target_primary": t_variants["primary_6p_calibrated"],
        "target_variants": t_variants,
        "target_empirical_ranks_vs_clean": {
            "tr_red_chi2_cal_pct": float(100.0 * np.mean(clean_df["tr_red_chi2_cal"] <= t_row["tr_red_chi2_cal"])),
            "dchi2_acc_cal_pct": float(100.0 * np.mean(clean_df["dchi2_acc_cal"] <= t_row["dchi2_acc_cal"])),
            "per_max_dchi2_cal_pct": float(100.0 * np.mean(clean_df["per_max_dchi2_cal"] <= t_row["per_max_dchi2_cal"])),
        },
    }
    with open(RES_DIR / "diagnostics_summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    # Print crisp summary
    print("\n" + "="*72)
    print("UNBLINDED DIAGNOSTIC SUMMARY: EPIC 211904757 (660995883467817472)")
    print("="*72)
    tp = t_variants["primary_6p_calibrated"]
    print(f"Transits used: {tp['n_transits']} (CCDs used: {tp['n_ccd']}), baseline {tp['t_min_yr']:.3f} - {tp['t_max_yr']:.3f} ({tp['t_span_yr']:.3f} yr)")
    print(f"Median transit AL error: raw={tp['med_tr_err_raw_mas']:.4f} mas, calibrated={tp['med_tr_err_eff_mas']:.4f} mas (floor={jitter_cal:.4f} mas)")
    print(f"Baseline 6p CCD chi2={tp['ccd_chi2']:.2f} (dof={tp['ccd_dof']}, red={tp['ccd_red_chi2']:.4f}; GaiaSource chi2_al={target_gs['astrometric_chi2_al']:.2f})")
    print(f"Baseline 6p Transit chi2 (raw)={t_variants['variant_6p_raw_formal']['chi2_base']:.2f} (red={t_variants['variant_6p_raw_formal']['red_chi2_base']:.4f}, ANOVA tr/within={t_variants['variant_6p_raw_formal']['anova_tr_over_within']:.3f})")
    print(f"Baseline 6p Transit chi2 (cal)={tp['chi2_base']:.2f} (dof={tp['dof_base']}, red={tp['red_chi2_base']:.4f}, p={tp['p_base']:.4f})")
    print(f"Transit residual RMS={tp['rms_res_mas']:.4f} mas, MAD(z)={tp['mad_z']:.3f}, max|z|={tp['max_abs_z']:.2f}, max LOTO dchi2={tp['max_loto_dchi2']:.2f}, Shapiro p={tp['shapiro_p']:.4f}")
    print(f"Scan-angle isotropy (lambda_min/lambda_max): {tp['scan_isotropy']:.3f}, multipeak transits: {tp['n_multipeak_tr']}, blended transits: {tp['n_blended_tr']}")
    print(f"\nAcceleration (7p+nu vs 6p, cal): dchi2={tp['dchi2_acc']:.3f} (p_chi2={tp['p_acc_chi2']:.4f}, p_F={tp['p_acc_f']:.4f})")
    print(f"  a_ra = {tp['a_ra_mas_yr2']:+.5f} +/- {tp['a_ra_err']:.5f} mas/yr^2")
    print(f"  a_dec= {tp['a_dec_mas_yr2']:+.5f} +/- {tp['a_dec_err']:.5f} mas/yr^2")
    print(f"  a_tot= {tp['a_tot_mas_yr2']:.5f} +/- {tp['a_tot_err']:.5f} mas/yr^2 (Mahalanobis {tp['a_mahal_sigma']:.2f} sigma)")
    print(f"  Clean controls dchi2_acc: p95={summary['calibration']['clean_dchi2_acc_p95']:.2f}, max={summary['calibration']['clean_dchi2_acc_max']:.2f}")
    print(f"Jerk (9p+nu vs 6p, cal): dchi2_total={tp['dchi2_jerk_total']:.3f} (p={tp['p_jerk_chi2']:.4f}), dchi2_extra={tp['dchi2_jerk_extra']:.3f}")
    print(f"\nBlind Periodogram (P=1..3000 d, cal): max dchi2={tp['per_max_dchi2']:.2f} at P={tp['per_best_period_days']:.2f} d (aphot={tp['per_best_aphot_mas']:.4f} mas)")
    print(f"  Clean controls max dchi2: median={summary['calibration']['clean_per_max_dchi2_median']:.2f}, p95={summary['calibration']['clean_per_max_dchi2_p95']:.2f}, max={summary['calibration']['clean_per_max_dchi2_max']:.2f}")
    print(f"  Target percentile vs clean controls: red_chi2={summary['target_empirical_ranks_vs_clean']['tr_red_chi2_cal_pct']:.1f}%, acc={summary['target_empirical_ranks_vs_clean']['dchi2_acc_cal_pct']:.1f}%, per_max={summary['target_empirical_ranks_vs_clean']['per_max_dchi2_cal_pct']:.1f}%")
    print(f"\nTargeted K2 Transit Period (P={P_K2_DAYS:.6f} d, cal): dchi2={tp['k2_dchi2']:.3f} (p={tp['k2_p_val']:.4f}), aphot_hat={tp['k2_full']['alpha_phot_hat_mas']:.4f} mas, 95% UL={tp['k2_aphot_p95_mas']:.4f} mas, 99.7% UL={tp['k2_aphot_p997_mas']:.4f} mas")
    print(f"  Harmonics: P/2 dchi2={tp['k2_half_dchi2']:.3f}, 2P dchi2={tp['k2_dbl_dchi2']:.3f}")
    print("\nSystematics Spearman correlations (cal z_tr):")
    for k, v in tp["sys_corrs"].items():
        print(f"  {k:12s}: rho={v['rho']:+.3f} (p={v['p']:.4f})")
    print("\nSensitivity variants (target):")
    for vn, vd in t_variants.items():
        print(f"  {vn:32s}: Ntr={vd['n_transits']:2d} red_chi2={vd['red_chi2_base']:.3f} dchi2_acc={vd['dchi2_acc']:.2f} per_max={vd['per_max_dchi2']:.2f} k2_dchi2={vd['k2_dchi2']:.2f}")


if __name__ == "__main__":
    main()
