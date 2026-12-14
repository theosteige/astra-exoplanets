"""Stage 2/3 robust multi-star differential calibration, injections, negative tests, and unblinding.

Modes:
  train-seal : Run strictly on 'train' frames (asserts no 'closed' frames exist),
               fit & freeze comparison ensemble, run LOVO, pixel-level symmetric
               dim/brighten injections, LOSO, and audit-star null controls, then
               write immutable Stage 2 pre_unblind_lock.json + .sha256.
  unblind    : Verify Stage 1 + Stage 2 cryptographic seals, evaluate the exact
               frozen model on the 5 held-out 'closed' stamps + LOSO + audit-star
               null burst control, and write results/unblind_results.json.
  replay     : Offline end-to-end verification from saved .npz stamps & receipts
               (zero network calls), verifying every SHA256 and reproducing outputs.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from common import (
    DATA,
    PROTO,
    RECEIPTS,
    RESULTS,
    SRC,
    emit_json,
    peak_rss_mb,
    sha256_file,
    utc_now,
    write_immutable,
)
from fetch_stamps import STAGE1_SEAL, verify_saved_stamps, verify_stage2_lock
from photometry import (
    R_GRID,
    SKY_INNER,
    SKY_OUTER,
    X_GRID,
    Y_GRID,
    build_neighbor_masks,
    estimate_sky,
    measure_apertures,
    measure_phase,
    refine_centroid,
)
from plan_control import TARGET_GAIA_DR3, verify_stage1

PRIMARY_AP = 20
TRIPLET_APS = (18, 20, 22)
ALL_TEST_APS = (14, 18, 20, 22)
WEIGHT_FLOOR = 0.003  # 3000 ppm floor preventing single-star dominance
HUBER_K = 1.5
INJECT_LEVELS_PPM = (-27500, -15000, -5000, 0, 5000, 15000, 27500)


def huber_weighted_mean(vals: np.ndarray, base_w: np.ndarray, k: float = HUBER_K, n_iter: int = 10) -> float:
    """Robust Huber-IRLS weighted mean for frame zero-points."""
    v = np.asarray(vals, dtype=float)
    w = np.asarray(base_w, dtype=float)
    ok = np.isfinite(v) & np.isfinite(w) & (w > 0.0)
    v, w = v[ok], w[ok]
    if len(v) == 0:
        return np.nan
    if len(v) == 1:
        return float(v[0])
    # Weighted median initialization
    order = np.argsort(v)
    cdf = np.cumsum(w[order]) / np.sum(w[order])
    mu = float(v[order][np.searchsorted(cdf, 0.5)])
    for _ in range(n_iter):
        r = v - mu
        mad = 1.4826 * float(np.median(np.abs(r)))
        scale = max(mad, 0.002)
        u = np.abs(r) / (k * scale)
        hw = np.where(u <= 1.0, 1.0, 1.0 / np.maximum(u, 1e-12))
        ww = w * hw
        mu_new = float(np.sum(ww * v) / np.sum(ww))
        if abs(mu_new - mu) < 1e-9:
            mu = mu_new
            break
        mu = mu_new
    return mu


def select_fit_stars(train_df: pd.DataFrame, ap: int = PRIMARY_AP):
    """Select clean, unsaturated, photometrically stable 'fit' comparison stars from train only."""
    acol, ncol, bcol = f"a{ap}", f"n{ap}", f"b{ap}"
    n_frames = int(train_df["id"].nunique())
    fit = train_df[train_df["role"] == "fit"].copy()
    stats_df = (
        fit.groupby("sid")
        .agg(
            n_obs=("id", "count"),
            mag=("mag", "first"),
            bp_rp=("bp_rp", "first"),
            sat_max=("sat_frac", "max"),
            b_max=(bcol, "max"),
            f_min=(acol, "min"),
            f_med=(acol, "median"),
            n_med=(ncol, "median"),
        )
        .reset_index()
    )
    stats_df["snr"] = stats_df["f_med"] / stats_df["n_med"]
    cand = stats_df[
        (stats_df["n_obs"] == n_frames)
        & (stats_df["sat_max"] < 0.75)
        & (stats_df["b_max"] == 0)
        & (stats_df["f_min"] > 0.0)
        & (stats_df["snr"] >= 25.0)
    ].sort_values("sid")
    sids = [int(s) for s in cand["sid"].tolist()]
    assert len(sids) >= 5, f"Too few clean fit stars: {len(sids)}"

    # Empirical variability screen via leave-one-star-out on train
    piv_f = train_df.pivot(index="id", columns="sid", values=acol)
    piv_n = train_df.pivot(index="id", columns="sid", values=ncol)
    rel_err = (piv_n[sids] / piv_f[sids]).median(axis=0)
    keep = []
    for s in sids:
        others = [o for o in sids if o != s]
        w_o = 1.0 / (rel_err[others].to_numpy() ** 2 + WEIGHT_FLOOR ** 2)
        log_o = np.log(piv_f[others].to_numpy())
        m_o = np.median(log_o, axis=0)
        zp = np.array([huber_weighted_mean(log_o[i] - m_o, w_o) for i in range(len(piv_f))])
        res = np.log(piv_f[s].to_numpy()) - zp
        rms = float(np.std(res - np.median(res), ddof=1))
        thresh = 3.0 * float(rel_err[s]) + 0.008
        if rms <= thresh:
            keep.append(s)
    assert len(keep) >= 5, f"Too few non-variable fit stars after screen: {len(keep)}"
    return keep


def fit_ensemble_model(train_df: pd.DataFrame, fit_sids: list, ap: int = PRIMARY_AP) -> dict:
    """Fit star log-flux offsets, inverse-variance weights, and frame zero-points on train."""
    acol, ncol = f"a{ap}", f"n{ap}"
    piv_f = train_df.pivot(index="id", columns="sid", values=acol).sort_index()
    piv_n = train_df.pivot(index="id", columns="sid", values=ncol).sort_index()
    f_mat = np.log(piv_f[fit_sids].to_numpy(float))
    rel_var = np.median((piv_n[fit_sids].to_numpy(float) / piv_f[fit_sids].to_numpy(float)) ** 2, axis=0)
    w = 1.0 / (rel_var + WEIGHT_FLOOR ** 2)
    w = w / np.sum(w)

    # Alternating robust estimation of star offsets m_j and frame zero-points z_i
    m = np.median(f_mat, axis=0)
    z = np.zeros(len(piv_f), dtype=float)
    for _ in range(12):
        z = np.array([huber_weighted_mean(f_mat[i] - m, w) for i in range(len(piv_f))])
        z -= float(np.median(z))
        m = np.median(f_mat - z[:, None], axis=0)

    return {
        "ap": int(ap),
        "fit_sids": [int(s) for s in fit_sids],
        "weights": [float(x) for x in w],
        "star_log_offsets": [float(x) for x in m],
        "train_frame_ids": [int(i) for i in piv_f.index.tolist()],
        "train_frame_zp": [float(x) for x in z],
    }


def apply_ensemble(df: pd.DataFrame, model: dict) -> pd.Series:
    """Compute robust frame zero-point z(t) for any dataframe using frozen model."""
    ap = model["ap"]
    acol = f"a{ap}"
    sids = model["fit_sids"]
    w = np.asarray(model["weights"], dtype=float)
    m = np.asarray(model["star_log_offsets"], dtype=float)
    piv_f = df.pivot(index="id", columns="sid", values=acol).sort_index()
    f_mat = np.log(piv_f[sids].to_numpy(float))
    z = np.array([huber_weighted_mean(f_mat[i] - m, w) for i in range(len(piv_f))])
    return pd.Series(z, index=piv_f.index, name="zp")


def evaluate_target_burst(train_df: pd.DataFrame, test_df: pd.DataFrame, model: dict, sid: int = TARGET_GAIA_DR3) -> dict:
    """Evaluate fractional flux loss (positive = dimming) of burst visit vs multi-night baseline."""
    ap = model["ap"]
    acol, ncol = f"a{ap}", f"n{ap}"
    zp_tr = apply_ensemble(train_df, model)
    zp_te = apply_ensemble(test_df, model)

    tr_s = train_df[train_df["sid"] == sid].set_index("id").sort_index()
    te_s = test_df[test_df["sid"] == sid].set_index("id").sort_index()

    y_tr = np.log(tr_s[acol].to_numpy(float)) - zp_tr.loc[tr_s.index].to_numpy(float)
    y_te = np.log(te_s[acol].to_numpy(float)) - zp_te.loc[te_s.index].to_numpy(float)

    # Visit-blocked baseline: equal weight per independent baseline night
    tr_days = tr_s["day"].to_numpy()
    unique_days = sorted(set(tr_days.tolist()))
    visit_means = np.array([float(np.mean(y_tr[tr_days == d])) for d in unique_days])
    n_visits = len(unique_days)
    y_base = float(np.mean(visit_means))
    s_visit = float(np.std(visit_means, ddof=1)) if n_visits > 1 else np.nan

    # Burst estimate
    y_burst_mean = float(np.mean(y_te))
    y_burst_med = float(np.median(y_te))
    delta_y = y_burst_mean - y_base
    delta_y_med = y_burst_med - y_base

    # Within-burst standard error + photon noise floor
    phot_se_burst = float(np.sqrt(np.sum((te_s[ncol].to_numpy(float) / te_s[acol].to_numpy(float)) ** 2)) / len(te_s))
    within_se_burst = float(np.std(y_te, ddof=1) / np.sqrt(len(y_te))) if len(y_te) > 1 else phot_se_burst
    # Honest multi-night visit-blocked prediction SE for 1 new visit vs mean of N_v baseline visits
    se_visit_pred = float(s_visit * np.sqrt(1.0 + 1.0 / n_visits))
    se_log = max(se_visit_pred, within_se_burst, phot_se_burst)

    depth_ppm = float((1.0 - np.exp(delta_y)) * 1e6)
    depth_med_ppm = float((1.0 - np.exp(delta_y_med)) * 1e6)
    se_ppm = float(np.exp(delta_y) * se_log * 1e6)
    # t-statistic (positive = dimming) with df = n_visits - 1
    df_t = max(n_visits - 1, 1)
    t_stat = float((-delta_y) / se_log) if se_log > 0 else np.nan
    p_one_sided = float(stats.t.sf(t_stat, df=df_t))
    t_crit_95 = float(stats.t.ppf(0.975, df=df_t))
    ci95_lo = float((1.0 - np.exp(delta_y + t_crit_95 * se_log)) * 1e6)
    ci95_hi = float((1.0 - np.exp(delta_y - t_crit_95 * se_log)) * 1e6)

    per_frame_loss = ((1.0 - np.exp(y_te - y_base)) * 1e6).tolist()
    return {
        "ap": int(ap),
        "sid": int(sid),
        "n_train_visits": int(n_visits),
        "n_train_frames": int(len(tr_s)),
        "n_test_frames": int(len(te_s)),
        "depth_ppm": round(depth_ppm, 1),
        "depth_median_ppm": round(depth_med_ppm, 1),
        "visit_blocked_se_ppm": round(se_ppm, 1),
        "visit_std_ppm": round(s_visit * 1e6, 1),
        "within_burst_se_ppm": round(within_se_burst * 1e6, 1),
        "photon_se_burst_ppm": round(phot_se_burst * 1e6, 1),
        "t_stat": round(t_stat, 3),
        "df": int(df_t),
        "p_one_sided": p_one_sided,
        "ci95_ppm": [round(ci95_lo, 1), round(ci95_hi, 1)],
        "train_visit_offsets_ppm": {
            d: round(float((m - y_base) * 1e6), 1) for d, m in zip(unique_days, visit_means)
        },
        "test_per_frame_loss_ppm": [
            {"id": int(fid), "loss_ppm": round(float(lp), 1)}
            for fid, lp in zip(te_s.index.tolist(), per_frame_loss)
        ],
    }


def run_lovo(train_df: pd.DataFrame, fit_sids: list, ap: int = PRIMARY_AP, sid: int = TARGET_GAIA_DR3) -> dict:
    """Leave-one-visit-out null test across all 6 independent baseline nights."""
    days = sorted(train_df["day"].unique().tolist())
    rows = []
    for held_day in days:
        sub_tr = train_df[train_df["day"] != held_day]
        sub_te = train_df[train_df["day"] == held_day]
        m = fit_ensemble_model(sub_tr, fit_sids, ap=ap)
        ev = evaluate_target_burst(sub_tr, sub_te, m, sid=sid)
        rows.append(
            {
                "held_day": held_day,
                "depth_ppm": ev["depth_ppm"],
                "se_ppm": ev["visit_blocked_se_ppm"],
                "t_stat": ev["t_stat"],
            }
        )
    depths = np.array([r["depth_ppm"] for r in rows])
    tstats = np.array([r["t_stat"] for r in rows])
    return {
        "ap": int(ap),
        "sid": int(sid),
        "n_visits": len(days),
        "mean_depth_ppm": round(float(np.mean(depths)), 1),
        "std_depth_ppm": round(float(np.std(depths, ddof=1)), 1),
        "max_abs_depth_ppm": round(float(np.max(np.abs(depths))), 1),
        "max_abs_t": round(float(np.max(np.abs(tstats))), 3),
        "visits": rows,
    }


def inject_pixel_target_flux(frame_id: int, phase: str, loss_ppm: float, roster: pd.DataFrame, field_df: pd.DataFrame, cen_ra: float, cen_dec: float) -> dict:
    """Inject a fractional flux loss (positive = dim, negative = brighten) directly into raw target stamp pixels.

    Scales only the sky-subtracted stellar flux inside the target stamp by (1 - loss_ppm/1e6),
    preserving the sky background plane, then re-runs the full sky-fit + centroiding + aperture
    photometry chain from scratch.
    """
    rec = json.loads((RECEIPTS / phase / f"{frame_id}.json").read_bytes())
    npz_path = DATA / phase / f"{frame_id}.npz"
    verify_saved_stamps(npz_path, rec)
    with np.load(npz_path, allow_pickle=False) as a:
        sids = a["sid"]
        xy = a["xy"]
        data_all = a["data"]
        bpm_all = a["bpm"]
    idx = int(np.where(sids == TARGET_GAIA_DR3)[0][0])
    st = roster.set_index("source_id").loc[sids].reset_index()
    st["x"] = xy[:, 0]
    st["y"] = xy[:, 1]
    masks = build_neighbor_masks(st, field_df, cen_ra, cen_dec)

    h = rec["header"]
    sat_level = float(h["SATURATE"])
    gain = float(h["GAIN"])
    fwhm = float(h["L1FWHM"])

    raw = data_all[idx].astype(float)
    bpm = bpm_all[idx]
    bad = (bpm != 0) | (~np.isfinite(raw)) | (raw > 0.85 * sat_level)
    outer = (R_GRID >= SKY_INNER) & (R_GRID < SKY_OUTER) & (~bad)
    for dx, dy, r_mask in masks[idx]:
        outer &= ((X_GRID - dx) ** 2 + (Y_GRID - dy) ** 2) > (r_mask ** 2)
    sky0, q0, sig0, nsky0 = estimate_sky(raw, outer)
    # Reconstruct sky plane = raw - q0; scale stellar signal q0 by (1 - loss_ppm/1e6)
    scale_factor = 1.0 - float(loss_ppm) / 1e6
    sky_plane = raw - q0
    injected = sky_plane + scale_factor * q0

    # Re-run full photometry pipeline from scratch on the modified stamp
    bad_inj = (bpm != 0) | (~np.isfinite(injected)) | (injected > 0.85 * sat_level)
    outer_inj = (R_GRID >= SKY_INNER) & (R_GRID < SKY_OUTER) & (~bad_inj)
    for dx, dy, r_mask in masks[idx]:
        outer_inj &= ((X_GRID - dx) ** 2 + (Y_GRID - dy) ** 2) > (r_mask ** 2)
    _, q_inj, sig_inj, nsky_inj = estimate_sky(injected, outer_inj)
    u, v = refine_centroid(q_inj, xy[idx])
    return measure_apertures(q_inj, u, v, bad_inj, sig_inj, nsky_inj, gain, fwhm)


def run_symmetric_injections(train_df: pd.DataFrame, fit_sids: list, ap: int = PRIMARY_AP) -> dict:
    """Pixel-level symmetric dim (+) and brighten (-) injection-recovery across all 6 LOVO visits."""
    roster = pd.read_csv(PROTO / "positions.csv")
    field_df = pd.read_csv(PROTO / "field.csv")
    cen_ra = float(roster.loc[roster["role"] == "science", "a23"].iloc[0])
    cen_dec = float(roster.loc[roster["role"] == "science", "d23"].iloc[0])

    days = sorted(train_df["day"].unique().tolist())
    # Pre-fit LOVO models for each held-out visit
    lovo_models = {}
    for d in days:
        sub_tr = train_df[train_df["day"] != d]
        lovo_models[d] = fit_ensemble_model(sub_tr, fit_sids, ap=ap)

    acol, ncol = f"a{ap}", f"n{ap}"
    summary_rows = []
    for amp in INJECT_LEVELS_PPM:
        rec_depths = []
        biases = []
        for d in days:
            sub_tr = train_df[train_df["day"] != d]
            sub_te = train_df[train_df["day"] == d].copy()
            # Replace target aperture flux/noise in sub_te with pixel-injected re-photometered values
            for fid in sub_te["id"].unique():
                res = inject_pixel_target_flux(int(fid), "train", float(amp), roster, field_df, cen_ra, cen_dec)
                mask = (sub_te["id"] == fid) & (sub_te["sid"] == TARGET_GAIA_DR3)
                sub_te.loc[mask, acol] = res[acol]
                sub_te.loc[mask, ncol] = res[ncol]
            ev = evaluate_target_burst(sub_tr, sub_te, lovo_models[d], sid=TARGET_GAIA_DR3)
            rec_depths.append(ev["depth_ppm"])
            biases.append(ev["depth_ppm"] - float(amp))
        summary_rows.append(
            {
                "injected_ppm": int(amp),
                "mean_recovered_ppm": round(float(np.mean(rec_depths)), 1),
                "mean_bias_ppm": round(float(np.mean(biases)), 1),
                "visit_std_ppm": round(float(np.std(rec_depths, ddof=1)), 1),
            }
        )

    xs = np.array([r["injected_ppm"] for r in summary_rows], dtype=float)
    ys = np.array([r["mean_recovered_ppm"] for r in summary_rows], dtype=float)
    slope, intercept = np.polyfit(xs, ys, 1)
    # Check symmetry: |rec(+A) + rec(-A)| for each nonzero A
    by_amp = {r["injected_ppm"]: r["mean_recovered_ppm"] for r in summary_rows}
    asym = {
        str(a): round(abs(by_amp[a] + by_amp[-a]), 1) for a in (5000, 15000, 27500)
    }
    return {
        "ap": int(ap),
        "slope": round(float(slope), 5),
        "intercept_ppm": round(float(intercept), 1),
        "symmetry_sum_abs_ppm": asym,
        "levels": summary_rows,
    }


def run_loso_train(train_df: pd.DataFrame, fit_sids: list, ap: int = PRIMARY_AP) -> dict:
    """Leave-one-star-out stability check on training LOVO and visit scatter."""
    rows = []
    for drop_sid in fit_sids:
        sub_sids = [s for s in fit_sids if s != drop_sid]
        m = fit_ensemble_model(train_df, sub_sids, ap=ap)
        # Compute training visit-to-visit std of WASP-43 with drop_sid excluded
        zp = apply_ensemble(train_df, m)
        t = train_df[train_df["sid"] == TARGET_GAIA_DR3].set_index("id").sort_index()
        y = np.log(t[f"a{ap}"].to_numpy(float)) - zp.loc[t.index].to_numpy(float)
        vmeans = pd.Series(y).groupby(t["day"].to_numpy()).mean()
        lovo = run_lovo(train_df, sub_sids, ap=ap)
        rows.append(
            {
                "dropped_sid": int(drop_sid),
                "train_visit_std_ppm": round(float(vmeans.std(ddof=1) * 1e6), 1),
                "lovo_mean_ppm": lovo["mean_depth_ppm"],
                "lovo_std_ppm": lovo["std_depth_ppm"],
            }
        )
    return {
        "ap": int(ap),
        "n_fit_stars": len(fit_sids),
        "visit_std_range_ppm": [
            min(r["train_visit_std_ppm"] for r in rows),
            max(r["train_visit_std_ppm"] for r in rows),
        ],
        "lovo_mean_range_ppm": [
            min(r["lovo_mean_ppm"] for r in rows),
            max(r["lovo_mean_ppm"] for r in rows),
        ],
        "per_dropped_star": rows,
    }


def select_clean_audit_stars(train_df: pd.DataFrame, ap: int = PRIMARY_AP) -> list:
    acol, ncol, bcol = f"a{ap}", f"n{ap}", f"b{ap}"
    n_frames = int(train_df["id"].nunique())
    aud = train_df[train_df["role"] == "audit"]
    st = (
        aud.groupby("sid")
        .agg(n_obs=("id", "count"), sat_max=("sat_frac", "max"), b_max=(bcol, "max"), f_med=(acol, "median"), n_med=(ncol, "median"))
        .reset_index()
    )
    st["snr"] = st["f_med"] / st["n_med"]
    good = st[(st["n_obs"] == n_frames) & (st["sat_max"] < 0.75) & (st["b_max"] == 0) & (st["snr"] >= 25.0)]
    return [int(s) for s in sorted(good["sid"].tolist())]


def run_binning_invariance_test(train_df: pd.DataFrame, model: dict) -> dict:
    """Synthetically 2x2 block-sum the 12 unbinned train stamps and measure with bin_fac=2.

    Verifies that matching physical angular apertures across CCDSUM 1x1 vs 2x2 introduces
    negligible differential zero-point bias before unblinding any 2x2 binned closed frames.
    """
    ap = model["ap"]
    fit_sids = model["fit_sids"]
    roster = pd.read_csv(PROTO / "positions.csv")
    field_df = pd.read_csv(PROTO / "field.csv")
    cen_ra = float(roster.loc[roster["role"] == "science", "a23"].iloc[0])
    cen_dec = float(roster.loc[roster["role"] == "science", "d23"].iloc[0])

    # Build a synthetic 2x2 binned 73x73 grid by taking central 72x72 -> 36x36 block-sum
    # embedded into the center of a 73x73 canvas (exact center offset -0.5 pix accounted for).
    fids = sorted(train_df["id"].unique().tolist())
    rec_rows = []
    for fid in fids:
        rec = json.loads((RECEIPTS / "train" / f"{fid}.json").read_bytes())
        h = rec["header"]
        sat_level = float(h["SATURATE"])
        gain = float(h["GAIN"])
        fwhm = float(h["L1FWHM"])
        with np.load(DATA / "train" / f"{fid}.npz", allow_pickle=False) as a:
            sids = a["sid"]
            xy = a["xy"]
            data_all = a["data"]
            bpm_all = a["bpm"]
        st = roster.set_index("source_id").loc[sids].reset_index()
        # Simulate 2x2 binned pixel coordinates (x_b = (x - 0.5)/2)
        st["x"] = (xy[:, 0] - 0.5) / 2.0
        st["y"] = (xy[:, 1] - 0.5) / 2.0
        masks = build_neighbor_masks(st, field_df, cen_ra, cen_dec, bin_fac=2.0)

        for i, sid in enumerate(sids):
            if int(sid) not in fit_sids and int(sid) != TARGET_GAIA_DR3:
                continue
            raw = data_all[i].astype(float)
            bpm = bpm_all[i]
            # Block-sum 72x72 (indices 0..71) into 36x36 binned pixels; center index 36 -> 17.75
            b36 = raw[:72, :72].reshape(36, 2, 36, 2).sum(axis=(1, 3))
            m36 = (bpm[:72, :72].reshape(36, 2, 36, 2).max(axis=(1, 3)) != 0) | (~np.isfinite(b36))
            canvas = np.full((73, 73), np.nan, dtype=float)
            bmask = np.ones((73, 73), dtype=bool)
            # Place 36x36 at indices 18..53 so (36,36) is near center
            canvas[18:54, 18:54] = b36
            bmask[18:54, 18:54] = m36
            outer = (R_GRID >= SKY_INNER / 2.0) & (R_GRID < SKY_OUTER / 2.0) & (~bmask)
            for dx, dy, r_mask in masks[i]:
                outer &= ((X_GRID - dx) ** 2 + (Y_GRID - dy) ** 2) > (r_mask ** 2)
            _, q, sig, nsky = estimate_sky(canvas, outer, bin_fac=2.0)
            u, v = refine_centroid(q, np.array([st["x"].iloc[i], st["y"].iloc[i]]), bin_fac=2.0)
            phot = measure_apertures(q, u, v, bmask, sig, nsky, gain, fwhm, bin_fac=2.0)
            rec_rows.append({"id": int(fid), "sid": int(sid), f"a{ap}": phot[f"a{ap}"], f"n{ap}": phot[f"n{ap}"]})

    b2_df = pd.DataFrame(rec_rows)
    b2_df = b2_df.merge(train_df[["id", "day"]].drop_duplicates(), on="id", how="left")
    # Compare binned differential flux of target vs unbinned differential flux frame-by-frame
    zp1 = apply_ensemble(train_df, model)
    zp2 = apply_ensemble(b2_df, model)
    t1 = train_df[train_df["sid"] == TARGET_GAIA_DR3].set_index("id").sort_index()
    t2 = b2_df[b2_df["sid"] == TARGET_GAIA_DR3].set_index("id").sort_index()
    y1 = np.log(t1[f"a{ap}"].to_numpy(float)) - zp1.loc[t1.index].to_numpy(float)
    y2 = np.log(t2[f"a{ap}"].to_numpy(float)) - zp2.loc[t2.index].to_numpy(float)
    diff_ppm = (1.0 - np.exp(y2 - y1)) * 1e6
    return {
        "ap": int(ap),
        "mean_bias_2x2_vs_1x1_ppm": round(float(np.mean(diff_ppm)), 1),
        "std_diff_ppm": round(float(np.std(diff_ppm, ddof=1)), 1),
        "max_abs_diff_ppm": round(float(np.max(np.abs(diff_ppm))), 1),
    }


def run_train_seal():
    h1, _ = verify_stage1()
    assert h1 == STAGE1_SEAL
    # Strictly assert NO closed stamps or receipts exist yet!
    closed_npz = list((DATA / "closed").glob("*.npz")) if (DATA / "closed").exists() else []
    assert len(closed_npz) == 0, "Closed stamps already exist! Refusing to re-seal Stage 2."
    lock_path = PROTO / "pre_unblind_lock.json"
    assert not lock_path.exists(), "pre_unblind_lock.json already exists! Refusing to overwrite."

    train_df = measure_phase("train")
    train_df.to_csv(DATA / "train_phot.csv.gz", index=False)

    # Confirm target is strictly unsaturated on train
    targ = train_df[train_df["role"] == "science"]
    assert (targ["sat_frac"] < 1.0).all(), "Target exceeded SATURATE on train!"

    models = {}
    lovo_by_ap = {}
    for ap in ALL_TEST_APS:
        sids = select_fit_stars(train_df, ap=ap)
        models[str(ap)] = fit_ensemble_model(train_df, sids, ap=ap)
        lovo_by_ap[str(ap)] = run_lovo(train_df, sids, ap=ap)

    primary_sids = models[str(PRIMARY_AP)]["fit_sids"]
    inj = run_symmetric_injections(train_df, primary_sids, ap=PRIMARY_AP)
    loso = run_loso_train(train_df, primary_sids, ap=PRIMARY_AP)

    audit_sids = select_clean_audit_stars(train_df, ap=PRIMARY_AP)
    audit_lovo = [run_lovo(train_df, primary_sids, ap=PRIMARY_AP, sid=asid) for asid in audit_sids]
    bin_test = run_binning_invariance_test(train_df, models[str(PRIMARY_AP)])

    train_cal = {
        "created_utc": utc_now(),
        "stage1_seal_sha256": STAGE1_SEAL,
        "superseded_pre_unblind_lock_note": (
            "Prior Stage 2 lock 4fd1c64b7035386f25d4119071a78eee761ba9a1ea5dc9e2de0aa67eef534310 "
            "aborted in fetch_stamps.py on shape==(1024,1024) (CCDSUM='2 2' binned subarray) before "
            "extracting or viewing any pixel values. Updated strictly for CCDSUM physical-aperture "
            "scaling and verified by synthetic 2x2 block-sum invariance on train."
        ),
        "primary_aperture_pix": PRIMARY_AP,
        "triplet_apertures_pix": list(TRIPLET_APS),
        "sky_annulus_pix": [SKY_INNER, SKY_OUTER],
        "weight_floor": WEIGHT_FLOOR,
        "huber_k": HUBER_K,
        "train_target_qa": {
            "n_frames": int(len(targ)),
            "n_visits": int(targ["day"].nunique()),
            "max_sat_frac": round(float(targ["sat_frac"].max()), 4),
            "median_snr20": round(float((targ["a20"] / targ["n20"]).median()), 1),
            "fwhm_range_arcsec": [round(float(targ["fwhm"].min()), 2), round(float(targ["fwhm"].max()), 2)],
        },
        "models": models,
        "lovo_by_aperture": lovo_by_ap,
        "pixel_symmetric_injections": inj,
        "loso_train": loso,
        "synthetic_2x2_binning_test": bin_test,
        "audit_stars_sids": audit_sids,
        "audit_lovo": audit_lovo,
    }
    h_cal = write_immutable(RESULTS / "train_calibration.json", emit_json(train_cal))

    fids = json.loads((PROTO / "frame_ids.json").read_bytes())
    lock_inputs = {
        "lcopos/protocol/pre_retrieval_manifest.json": STAGE1_SEAL,
        "lcopos/results/train_calibration.json": h_cal,
        "lcopos/src/common.py": sha256_file(SRC / "common.py"),
        "lcopos/src/plan_control.py": sha256_file(SRC / "plan_control.py"),
        "lcopos/src/fetch_stamps.py": sha256_file(SRC / "fetch_stamps.py"),
        "lcopos/src/photometry.py": sha256_file(SRC / "photometry.py"),
        "lcopos/src/calibrate.py": sha256_file(SRC / "calibrate.py"),
    }
    for tid in fids["train_ids"]:
        lock_inputs[f"lcopos/receipts/train/{tid}.json"] = sha256_file(RECEIPTS / "train" / f"{tid}.json")
        lock_inputs[f"lcopos/data/train/{tid}.npz"] = sha256_file(DATA / "train" / f"{tid}.npz")

    lock_doc = {
        "stage": "pre_unblind_algorithm_seal",
        "created_utc": utc_now(),
        "stage1_seal_sha256": STAGE1_SEAL,
        "closed_frames_retrieved": False,
        "closed_ids": fids["closed_ids"],
        "inputs_sha256": lock_inputs,
    }
    h_lock = write_immutable(lock_path, emit_json(lock_doc))
    write_immutable(
        PROTO / "pre_unblind_lock.sha256",
        f"{h_lock}  lcopos/protocol/pre_unblind_lock.json\n".encode("utf-8"),
    )

    print(f"SEAL 2 (pre-unblind) SHA256: {h_lock}")
    print(f"Primary (20 pix) fit stars: {len(primary_sids)}, audit stars: {len(audit_sids)}")
    print(f"LOVO 20 pix: mean={lovo_by_ap['20']['mean_depth_ppm']} ppm, std={lovo_by_ap['20']['std_depth_ppm']} ppm, max|t|={lovo_by_ap['20']['max_abs_t']}")
    print(f"Injections 20 pix: slope={inj['slope']}, intercept={inj['intercept_ppm']} ppm, sym_err={inj['symmetry_sum_abs_ppm']}")
    print(f"LOSO train visit_std range: {loso['visit_std_range_ppm']} ppm")
    print(f"Audit LOVO means: {[a['mean_depth_ppm'] for a in audit_lovo]} ppm")
    print(f"Synthetic 2x2 binning invariance: {bin_test}")
    print(f"Peak RSS: {peak_rss_mb():.1f} MB")


def run_unblind(proof: str, save_output: bool = True) -> dict:
    h1, _ = verify_stage1()
    assert h1 == STAGE1_SEAL
    lock = verify_stage2_lock(proof)
    cal = json.loads((RESULTS / "train_calibration.json").read_bytes())
    pred = json.loads((PROTO / "prediction.json").read_bytes())

    train_df = measure_phase("train")
    closed_df = measure_phase("closed", proof=proof)
    if save_output:
        closed_df.to_csv(DATA / "closed_phot.csv.gz", index=False)

    # Target QA on closed burst
    targ_c = closed_df[closed_df["role"] == "science"]
    closed_qa = {
        "n_frames": int(len(targ_c)),
        "max_sat_frac": round(float(targ_c["sat_frac"].max()), 4),
        "max_b20": int(targ_c["b20"].max()),
        "median_snr20": round(float((targ_c["a20"] / targ_c["n20"]).median()), 1),
        "fwhm_range_arcsec": [round(float(targ_c["fwhm"].min()), 2), round(float(targ_c["fwhm"].max()), 2)],
        "airmass_range": [round(float(targ_c["airmass"].min()), 3), round(float(targ_c["airmass"].max()), 3)],
        "exptime_sec": round(float(targ_c["exptime"].median()), 3),
    }

    # Evaluate exact frozen models across all apertures (14, 18, 20, 22 pix)
    by_ap = {}
    for ap in ALL_TEST_APS:
        m = cal["models"][str(ap)]
        by_ap[str(ap)] = evaluate_target_burst(train_df, closed_df, m, sid=TARGET_GAIA_DR3)

    # Post-unblind LOSO sensitivity on the primary 20 pix depth
    primary_sids = cal["models"][str(PRIMARY_AP)]["fit_sids"]
    loso_unblind = []
    for drop_sid in primary_sids:
        sub_sids = [s for s in primary_sids if s != drop_sid]
        m_sub = fit_ensemble_model(train_df, sub_sids, ap=PRIMARY_AP)
        ev_sub = evaluate_target_burst(train_df, closed_df, m_sub, sid=TARGET_GAIA_DR3)
        loso_unblind.append(
            {
                "dropped_sid": int(drop_sid),
                "depth_ppm": ev_sub["depth_ppm"],
                "se_ppm": ev_sub["visit_blocked_se_ppm"],
                "t_stat": ev_sub["t_stat"],
            }
        )

    # Audit-star burst null control (tests 30s full-frame -> 20s 2k subarray zero-point invariance!)
    audit_burst = []
    for asid in cal["audit_stars_sids"]:
        ev_a = evaluate_target_burst(train_df, closed_df, cal["models"][str(PRIMARY_AP)], sid=asid)
        audit_burst.append(
            {
                "sid": int(asid),
                "depth_ppm": ev_a["depth_ppm"],
                "se_ppm": ev_a["visit_blocked_se_ppm"],
                "t_stat": ev_a["t_stat"],
            }
        )
    aud_depths = np.array([a["depth_ppm"] for a in audit_burst], dtype=float)
    aud_w = 1.0 / np.array([max(a["se_ppm"], 1.0) ** 2 for a in audit_burst], dtype=float)
    aud_wmean = float(np.sum(aud_w * aud_depths) / np.sum(aud_w))
    aud_wse = float(1.0 / np.sqrt(np.sum(aud_w)))

    prim = by_ap[str(PRIMARY_AP)]
    pred_ld = float(pred["predicted_depth"]["ip_ld_mean_5frame_loss_ppm"])
    pred_nea = float(pred["predicted_depth"]["nea_catalog_trandep_ppm"])

    out = {
        "created_utc": utc_now(),
        "stage1_seal_sha256": STAGE1_SEAL,
        "stage2_proof_sha256": proof,
        "target": pred["target"],
        "closed_target_qa": closed_qa,
        "prediction_comparison": {
            "measured_20pix_ppm": prim["depth_ppm"],
            "visit_blocked_se_ppm": prim["visit_blocked_se_ppm"],
            "t_stat_vs_zero": prim["t_stat"],
            "p_one_sided_vs_zero": prim["p_one_sided"],
            "ci95_ppm": prim["ci95_ppm"],
            "pred_ip_ld_ppm": pred_ld,
            "pred_nea_trandep_ppm": pred_nea,
            "diff_vs_ip_ld_ppm": round(prim["depth_ppm"] - pred_ld, 1),
            "z_vs_ip_ld": round((prim["depth_ppm"] - pred_ld) / prim["visit_blocked_se_ppm"], 3),
            "diff_vs_nea_ppm": round(prim["depth_ppm"] - pred_nea, 1),
            "z_vs_nea": round((prim["depth_ppm"] - pred_nea) / prim["visit_blocked_se_ppm"], 3),
            "triplet_18_20_22_ppm": [by_ap[str(r)]["depth_ppm"] for r in TRIPLET_APS],
        },
        "by_aperture": by_ap,
        "loso_unblind_20pix": {
            "min_depth_ppm": min(r["depth_ppm"] for r in loso_unblind),
            "max_depth_ppm": max(r["depth_ppm"] for r in loso_unblind),
            "per_dropped_star": loso_unblind,
        },
        "audit_stars_burst_null_20pix": {
            "n_audit_stars": len(audit_burst),
            "weighted_mean_ppm": round(aud_wmean, 1),
            "weighted_se_ppm": round(aud_wse, 1),
            "z_score": round(aud_wmean / aud_wse, 3) if aud_wse > 0 else np.nan,
            "median_ppm": round(float(np.median(aud_depths)), 1),
            "stars": audit_burst,
        },
    }
    if save_output:
        write_immutable(RESULTS / "unblind_results.json", emit_json(out))
    return out


def run_replay():
    """Completely offline replay verifying all cryptographic seals, receipts, and results."""
    h1, _ = verify_stage1()
    assert h1 == STAGE1_SEAL
    proof = (PROTO / "pre_unblind_lock.sha256").read_text().strip().split()[0]
    verify_stage2_lock(proof)

    # Verify every saved .npz stamp and receipt hash
    fids = json.loads((PROTO / "frame_ids.json").read_bytes())
    for phase, ids in (("train", fids["train_ids"]), ("closed", fids["closed_ids"])):
        for fid in ids:
            rec = json.loads((RECEIPTS / phase / f"{fid}.json").read_bytes())
            npz = DATA / phase / f"{fid}.npz"
            verify_saved_stamps(npz, rec)
            assert sha256_file(npz) == rec["npz_sha256"]

    # Re-run unblind computation completely offline from raw .npz stamps
    recomputed = run_unblind(proof, save_output=False)
    saved = json.loads((RESULTS / "unblind_results.json").read_bytes())

    # Compare every numerical output identically (ignoring only created_utc)
    recomputed["created_utc"] = saved["created_utc"]
    assert recomputed == saved, "Offline replay diverged from saved unblind_results.json!"
    print("OFFLINE REPLAY PASS: All SHA256 seals, 17 stamp digests, and unblinded numbers verified bit-identically!")
    print("Primary 20 pix depth:", saved["prediction_comparison"])
    print(f"Peak RSS: {peak_rss_mb():.1f} MB")


if __name__ == "__main__":
    assert __debug__
    mode = sys.argv[1]
    if mode == "train-seal":
        run_train_seal()
    elif mode == "unblind":
        res = run_unblind(sys.argv[2], save_output=True)
        print(json.dumps(res["prediction_comparison"], indent=2))
        print("LOSO unblind range:", res["loso_unblind_20pix"]["min_depth_ppm"], "..", res["loso_unblind_20pix"]["max_depth_ppm"])
        print("Audit burst null:", {k: v for k, v in res["audit_stars_burst_null_20pix"].items() if k != "stars"})
        print(f"Peak RSS: {peak_rss_mb():.1f} MB")
    elif mode == "replay":
        run_replay()
    else:
        raise ValueError(mode)
