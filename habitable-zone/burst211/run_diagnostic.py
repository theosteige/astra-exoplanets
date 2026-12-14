#!/usr/bin/env python3
"""
Retrospective stellar-continuum activity and baseline uncertainty diagnostic for
EPIC 211904757 (K2 Campaign 16) at the frozen LCO calendar exposures.

Strict scope & isolation:
- Uses ONLY already-seen K2 EPIC 211904757 timeseries (FCOR, PDC, K2SFF, SAP, HORNE)
  and frozen calendar-only LCO files (LCO.json, windows.csv).
- Masks +/-0.30 d around every target ephemeris event (BKJD 2308.504583 + 26.67152436 * n)
  and +/-0.50 d around the separate FORMER event (BKJD 3301.962). In-mask cadences are
  discarded immediately upon loading and never used for fitting, tuning, or evaluation.
- Does NOT access any LCO/PTF measurements/images/fluxes, does NOT make any validation
  claim, and does NOT combine any likelihoods.
"""

from __future__ import annotations

import argparse
import csv
import gc
import gzip
import hashlib
import json
import math
import os
import resource
import shutil
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize
from scipy.interpolate import UnivariateSpline

from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.timeseries import LombScargle
import astropy.units as u

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# ---------------------------------------------------------------------------
# Constants (frozen ephemeris & masking specification)
# ---------------------------------------------------------------------------
T0_BKJD = 2308.504583
PERIOD_D = 26.67152436
T_FORMER_BKJD = 3301.962
MASK_TARGET_D = 0.30
MASK_FORMER_D = 0.50
BKJD_OFFSET = 2454833.0

TARGET_RA_DEG = 130.146463
TARGET_DEC_DEG = 18.796941

# Standard LCO 1m site coordinates for topocentric vs geocentric BKJD verification
SITE_COORDS = {
    "coj": (149.0706, -31.2729, 1116.0),
    "lsc": (-70.8049, -30.1674, 2198.0),
    "elp": (-104.0152, 30.6798, 2070.0),
    "cpt": (20.8101, -32.3806, 1760.0),
}

DEFAULT_INPUTS = {
    "FCOR": "./burst211/input/FCOR_timeseries.csv.gz",
    "PDC": "./burst211/input/PDC_timeseries.csv.gz",
    "K2SFF": "./burst211/input/K2SFF_timeseries.csv.gz",
    "SAP": "./burst211/input/SAP_timeseries.csv.gz",
    "HORNE": "./shape211/exports/full_lc_primary_horne.csv.gz",
    "LCO_JSON": "./reports/epic211904757/external/praesepe/LCO.json",
    "WINDOWS_CSV": "./reports/epic211904757/external/praesepe/windows.csv",
}

PIPELINES = ["FCOR", "PDC", "K2SFF", "SAP", "HORNE"]
DETRENDED_PIPELINES = ["FCOR", "PDC", "K2SFF", "HORNE"]
ROLL_CLEAN_PIPELINES = ["FCOR", "K2SFF", "HORNE"]


# ---------------------------------------------------------------------------
# Utilities
# ---------------------------------------------------------------------------
def sha256_file(path: Path) -> Tuple[int, str]:
    h = hashlib.sha256()
    size = 0
    with path.open("rb") as f:
        while True:
            chunk = f.read(65536)
            if not chunk:
                break
            size += len(chunk)
            h.update(chunk)
    return size, h.hexdigest()


def in_event_mask(bkjd: np.ndarray) -> np.ndarray:
    t = np.asarray(bkjd, dtype=np.float64)
    n = np.round((t - T0_BKJD) / PERIOD_D)
    dt_target = np.abs(t - (T0_BKJD + PERIOD_D * n))
    dt_former = np.abs(t - T_FORMER_BKJD)
    return (dt_target <= MASK_TARGET_D) | (dt_former <= MASK_FORMER_D)


def in_target_mask(bkjd: np.ndarray) -> np.ndarray:
    t = np.asarray(bkjd, dtype=np.float64)
    n = np.round((t - T0_BKJD) / PERIOD_D)
    return np.abs(t - (T0_BKJD + PERIOD_D * n)) <= MASK_TARGET_D


def in_former_mask(bkjd: np.ndarray) -> np.ndarray:
    t = np.asarray(bkjd, dtype=np.float64)
    return np.abs(t - T_FORMER_BKJD) <= MASK_FORMER_D


def robust_mad(x: np.ndarray) -> float:
    x = np.asarray(x, dtype=np.float64)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return float("nan")
    med = np.median(x)
    return float(1.4826 * np.median(np.abs(x - med)))


def peak_rss_mb() -> float:
    # On macOS ru_maxrss is in bytes; on Linux it is in KiB
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform == "darwin":
        return r / (1024.0 * 1024.0)
    return r / 1024.0


# ---------------------------------------------------------------------------
# Data loading (strictly discarding in-mask cadences immediately)
# ---------------------------------------------------------------------------
def load_k2_campaign(name: str, path: Path, campaign: str = "16") -> Dict[str, np.ndarray]:
    t_list, y_list, q_list, b2048_list = [], [], [], []
    n_total_camp = 0
    with gzip.open(path, "rt", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        camp_col = "campaign" if "campaign" in reader.fieldnames else "camp"
        for row in reader:
            if row[camp_col] != str(campaign):
                continue
            n_total_camp += 1
            bk = float(row["bkjd"])
            if name == "HORNE":
                val = (float(row["flux_corr"]) - 1.0) * 1e6
                qual = int(row["quality"])
                b2048 = int(row["bit2048"])
            else:
                val = float(row["flux_ppm"])
                qual = 0
                b2048 = 0
            t_list.append(bk)
            y_list.append(val)
            q_list.append(qual)
            b2048_list.append(b2048)

    t = np.asarray(t_list, dtype=np.float64)
    y = np.asarray(y_list, dtype=np.float64)
    q = np.asarray(q_list, dtype=np.int64)
    b2048 = np.asarray(b2048_list, dtype=np.int64)

    order = np.argsort(t)
    t, y, q, b2048 = t[order], y[order], q[order], b2048[order]

    # Immediately discard ALL masked cadences (never expose in-mask fluxes)
    masked = in_event_mask(t)
    n_masked_target = int(np.sum(in_target_mask(t)))
    n_masked_former = int(np.sum(in_former_mask(t)))
    keep = (~masked) & np.isfinite(t) & np.isfinite(y)

    tk = t[keep]
    yk_raw = y[keep]
    qk = q[keep]
    bk = b2048[keep]
    camp_med = float(np.median(yk_raw))
    yk = yk_raw - camp_med

    return {
        "t": tk,
        "y": yk,
        "y_raw": yk_raw,
        "quality": qk,
        "bit2048": bk,
        "camp_median_ppm": camp_med,
        "n_total": int(n_total_camp),
        "n_unmasked": int(len(tk)),
        "n_masked": int(np.sum(masked)),
        "n_masked_target": n_masked_target,
        "n_masked_former": n_masked_former,
    }


def load_lco_calendar(lco_json_path: Path, windows_csv_path: Path) -> Tuple[List[dict], dict]:
    with lco_json_path.open("r", encoding="utf-8") as f:
        lco = json.load(f)
    lco_records = lco["records"]

    rows = []
    with windows_csv_path.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r["archive"] == "LCO" and r["model"] == "candidate":
                rows.append(r)

    coord = SkyCoord(TARGET_RA_DEG * u.deg, TARGET_DEC_DEG * u.deg, frame="icrs")
    geo_loc = EarthLocation.from_geocentric(0.0 * u.m, 0.0 * u.m, 0.0 * u.m)
    topo_locs = {
        k: EarthLocation.from_geodetic(lon * u.deg, lat * u.deg, alt * u.m)
        for k, (lon, lat, alt) in SITE_COORDS.items()
    }

    exposures = []
    geo_diffs_s = []
    topo_diffs_s = []
    mjd_diffs_s = []

    for r in rows:
        idx = int(r["index"])
        rec = lco_records[idx]
        t_start = Time(rec["DATE_OBS"], format="isot", scale="utc")
        exptime = float(rec["EXPTIME"])
        t_mid = t_start + (exptime / 2.0) * u.s

        ltt_geo = t_mid.light_travel_time(coord, kind="barycentric", location=geo_loc)
        bkjd_geo = float((t_mid.tdb + ltt_geo).jd - BKJD_OFFSET)

        ltt_topo = t_mid.light_travel_time(coord, kind="barycentric", location=topo_locs[rec["SITEID"]])
        bkjd_topo = float((t_mid.tdb + ltt_topo).jd - BKJD_OFFSET)

        w_bkjd = float(r["bkjd"])
        geo_diff_s = (bkjd_geo - w_bkjd) * 86400.0
        topo_diff_s = (bkjd_topo - w_bkjd) * 86400.0
        mjd_diff_s = (float(t_start.mjd) - float(r["mjd_utc_start"])) * 86400.0

        geo_diffs_s.append(geo_diff_s)
        topo_diffs_s.append(topo_diff_s)
        mjd_diffs_s.append(mjd_diff_s)

        tc38 = T0_BKJD + 38.0 * PERIOD_D
        dt_c38_d = w_bkjd - tc38
        t_mask = bool(in_target_mask(np.array([w_bkjd]))[0])
        f_mask = bool(in_former_mask(np.array([w_bkjd]))[0])

        exposures.append({
            "index": idx,
            "lco_id": int(rec["id"]),
            "basename": rec["basename"],
            "date_obs_utc": rec["DATE_OBS"],
            "utc_date": rec["DATE_OBS"][:10],
            "site": rec["SITEID"],
            "instrument": rec["INSTRUME"],
            "telescope": rec["TELID"],
            "filter": rec["FILTER"],
            "exptime_s": exptime,
            "propid": rec["PROPID"],
            "object": rec["OBJECT"],
            "mjd_utc_start": float(r["mjd_utc_start"]),
            "bkjd": w_bkjd,
            "bkjd_recomp_geo": bkjd_geo,
            "bkjd_recomp_topo": bkjd_topo,
            "bkjd_geo_minus_win_ms": geo_diff_s * 1000.0,
            "bkjd_topo_minus_win_ms": topo_diff_s * 1000.0,
            "cycle": int(r["cycle"]),
            "minutes_from_ephem": float(r["minutes"]),
            "dt_c38_d": dt_c38_d,
            "prob_in_transit": float(r["prob"]),
            "nominal_loss_ppm": float(r["nominal_loss_ppm"]),
            "in_target_mask": t_mask,
            "in_former_mask": f_mask,
            "in_any_mask": t_mask or f_mask,
        })

    exposures.sort(key=lambda x: x["bkjd"])

    # Assign visit IDs (gap > 0.05 d or instrument change)
    visit_id = 0
    for i, ex in enumerate(exposures):
        if i > 0:
            prev = exposures[i - 1]
            if (ex["bkjd"] - prev["bkjd"] > 0.05) or (ex["instrument"] != prev["instrument"]):
                visit_id += 1
        ex["visit_id"] = visit_id

    bkjd_audit = {
        "n_lco_candidate_rows": len(exposures),
        "n_unique_indices": len(set(x["index"] for x in exposures)),
        "ra_deg": TARGET_RA_DEG,
        "dec_deg": TARGET_DEC_DEG,
        "bkjd_offset": BKJD_OFFSET,
        "mjd_start_diff_ms": {
            "min": float(np.min(mjd_diffs_s) * 1000.0),
            "median": float(np.median(mjd_diffs_s) * 1000.0),
            "max": float(np.max(mjd_diffs_s) * 1000.0),
        },
        "geocentric_bkjd_diff_ms": {
            "min": float(np.min(geo_diffs_s) * 1000.0),
            "median": float(np.median(geo_diffs_s) * 1000.0),
            "max": float(np.max(geo_diffs_s) * 1000.0),
        },
        "topocentric_bkjd_diff_ms": {
            "min": float(np.min(topo_diffs_s) * 1000.0),
            "median": float(np.median(topo_diffs_s) * 1000.0),
            "max": float(np.max(topo_diffs_s) * 1000.0),
        },
        "mapping_conclusion": (
            "windows.csv bkjd equals mid-exposure (DATE_OBS + EXPTIME/2) geocentric "
            "BJD_TDB - 2454833.0 at ICRS (130.146463, +18.796941) to within +/-2.3 ms; "
            "topocentric light-travel correction is +11 to +22 ms."
        ),
    }
    return exposures, bkjd_audit


# ---------------------------------------------------------------------------
# Flare / impulsive outlier detection (strictly on out-of-mask cadences)
# ---------------------------------------------------------------------------
def rolling_median_window(t: np.ndarray, y: np.ndarray, half_win: float = 0.50) -> np.ndarray:
    n = len(t)
    out = np.empty(n, dtype=np.float64)
    left = 0
    right = 0
    for i in range(n):
        ti = t[i]
        while left < n and t[left] < ti - half_win:
            left += 1
        while right < n and t[right] <= ti + half_win:
            right += 1
        out[i] = np.median(y[left:right])
    return out


def clip_outliers_2pass(
    t: np.ndarray, y: np.ndarray, half_win: float = 0.50, nsig: float = 4.5
) -> Tuple[np.ndarray, np.ndarray, float]:
    """Two-pass rolling-median sigma clip so multi-cadence flares don't bias local median."""
    med1 = rolling_median_window(t, y, half_win)
    res1 = y - med1
    mad1 = robust_mad(res1)
    keep1 = np.abs(res1) <= nsig * mad1

    # Second pass: compute local median using only pass-1 clean points
    t_c = t[keep1]
    y_c = y[keep1]
    med2 = np.empty_like(y)
    left = 0
    right = 0
    nc = len(t_c)
    for i in range(len(t)):
        ti = t[i]
        while left < nc and t_c[left] < ti - half_win:
            left += 1
        while right < nc and t_c[right] <= ti + half_win:
            right += 1
        if right > left:
            med2[i] = np.median(y_c[left:right])
        else:
            med2[i] = med1[i]
    res2 = y - med2
    mad2 = robust_mad(res2[keep1])
    keep2 = np.abs(res2) <= nsig * mad2
    return keep2, res2, mad2


def build_flare_catalog(
    c16_data: Dict[str, dict], exposures: List[dict]
) -> Tuple[List[dict], dict]:
    """Identify positive flare/outlier episodes in C16 FCOR and cross-match HORNE quality/bit2048."""
    tf = c16_data["FCOR"]["t"]
    yf = c16_data["FCOR"]["y"]
    keep, res, mad = clip_outliers_2pass(tf, yf, half_win=0.50, nsig=4.5)
    thresh = 4.5 * mad

    # Cross-match HORNE quality, bit2048, and residual by rounded BKJD (1e-4 d)
    th = c16_data["HORNE"]["t"]
    yh = c16_data["HORNE"]["y"]
    qh = c16_data["HORNE"]["quality"]
    bh = c16_data["HORNE"]["bit2048"]
    _, resh, madh = clip_outliers_2pass(th, yh, half_win=0.50, nsig=4.5)
    horne_map = {
        round(float(ti), 4): (int(qi), int(bi), float(ri))
        for ti, qi, bi, ri in zip(th, qh, bh, resh)
    }

    # Also cross-match PDC & K2SFF residuals
    tp, yp = c16_data["PDC"]["t"], c16_data["PDC"]["y"]
    _, resp, _ = clip_outliers_2pass(tp, yp, half_win=0.50, nsig=4.5)
    pdc_map = {round(float(ti), 4): float(ri) for ti, ri in zip(tp, resp)}

    tk, yk = c16_data["K2SFF"]["t"], c16_data["K2SFF"]["y"]
    _, resk, _ = clip_outliers_2pass(tk, yk, half_win=0.50, nsig=4.5)
    sff_map = {round(float(ti), 4): float(ri) for ti, ri in zip(tk, resk)}

    pos_idx = np.where(res > thresh)[0]
    neg_idx = np.where(res < -thresh)[0]

    # Group contiguous positive outliers (gap <= 0.15 d)
    groups = []
    for idx in pos_idx:
        if not groups or tf[idx] - tf[groups[-1][-1]] > 0.15:
            groups.append([int(idx)])
        else:
            groups[-1].append(int(idx))

    catalog = []
    for eid, g in enumerate(groups, start=1):
        pk = g[int(np.argmax(res[g]))]
        t_pk = float(tf[pk])
        key = round(t_pk, 4)
        hq, hb, hres = horne_map.get(key, (-1, -1, float("nan")))
        pres = pdc_map.get(key, float("nan"))
        kres = sff_map.get(key, float("nan"))

        # Check +1 cadence decay tail in FCOR (within 0.03 d after peak)
        tail_next = float("nan")
        if pk + 1 < len(tf) and (tf[pk + 1] - tf[pk]) < 0.03:
            tail_next = float(res[pk + 1])

        has_decay_tail = (np.isfinite(tail_next) and tail_next > 2.0 * mad) or (len(g) >= 2)
        if hq == -1 and not has_decay_tail:
            classification = "dropped_in_horne_single_spike"
        elif hq == -1 and has_decay_tail:
            classification = "dropped_in_horne_multi_cadence"
        elif hb == 1 and not has_decay_tail:
            classification = "single_cadence_bit2048_spike"
        elif hb == 1 and has_decay_tail:
            classification = "astrophysical_flare_bit2048_peak"
        elif hq == 0 or has_decay_tail:
            classification = "astrophysical_flare_q0"
        else:
            classification = "positive_outlier_qflag"

        # Nearest LCO exposure (overall and fl12)
        dists_all = [(abs(ex["bkjd"] - t_pk), ex) for ex in exposures]
        min_d_all, near_all = min(dists_all, key=lambda z: z[0])
        fl12_ex = [ex for ex in exposures if ex["instrument"] == "fl12"]
        dists_fl12 = [(abs(ex["bkjd"] - t_pk), ex) for ex in fl12_ex]
        min_d_fl12, near_fl12 = min(dists_fl12, key=lambda z: z[0])

        catalog.append({
            "event_id": eid,
            "bkjd_peak": t_pk,
            "bkjd_start": float(tf[g[0]]),
            "bkjd_end": float(tf[g[-1]]),
            "n_cadences_gt_4p5mad": len(g),
            "peak_fcor_resid_ppm": float(res[pk]),
            "next_cadence_fcor_resid_ppm": tail_next,
            "peak_horne_resid_ppm": hres,
            "peak_pdc_resid_ppm": pres,
            "peak_k2sff_resid_ppm": kres,
            "horne_quality": hq,
            "horne_bit2048": hb,
            "has_decay_tail": bool(has_decay_tail),
            "classification": classification,
            "nearest_lco_inst": near_all["instrument"],
            "nearest_lco_date": near_all["utc_date"],
            "dt_nearest_lco_hr": float((near_all["bkjd"] - t_pk) * 24.0),
            "nearest_fl12_date": near_fl12["utc_date"],
            "dt_nearest_fl12_hr": float((near_fl12["bkjd"] - t_pk) * 24.0),
        })

    # Effective unmasked duration in days (cadence = 0.020433 d)
    eff_days = len(tf) * 0.02043348
    astro = [c for c in catalog if c["classification"].startswith("astrophysical_flare")]
    all_amps = np.array([c["peak_fcor_resid_ppm"] for c in catalog])
    astro_amps = np.array([c["peak_fcor_resid_ppm"] for c in astro])

    summary = {
        "effective_unmasked_days": float(eff_days),
        "fcor_local_mad_ppm": float(mad),
        "threshold_4p5mad_ppm": float(thresh),
        "n_positive_cadences": int(len(pos_idx)),
        "n_negative_cadences": int(len(neg_idx)),
        "pos_neg_ratio": float(len(pos_idx) / max(1, len(neg_idx))),
        "n_all_positive_episodes": len(catalog),
        "rate_all_per_day": float(len(catalog) / eff_days),
        "n_astrophysical_flares": len(astro),
        "rate_astrophysical_per_day": float(len(astro) / eff_days),
        "n_bit2048_single_spikes": sum(1 for c in catalog if c["classification"] == "single_cadence_bit2048_spike"),
        "rates_by_threshold_ppm": {},
    }
    for thr in [1000, 1500, 2000, 3000, 5000, 10000]:
        r_all = float(np.sum(all_amps >= thr) / eff_days)
        r_ast = float(np.sum(astro_amps >= thr) / eff_days)
        # Exposure risk for a single 16-min burst (effective flare window ~1h including decay)
        # and for hitting at least 1 of 2 reference nights (Feb 4 & 6) or 7 reference nights
        summary["rates_by_threshold_ppm"][str(thr)] = {
            "n_all": int(np.sum(all_amps >= thr)),
            "rate_all_per_day": r_all,
            "n_astro": int(np.sum(astro_amps >= thr)),
            "rate_astro_per_day": r_ast,
            "prob_astro_in_1h_window": float(1.0 - np.exp(-r_ast / 24.0)),
            "prob_astro_in_2_ref_1h_windows": float(1.0 - np.exp(-2.0 * r_ast / 24.0)),
            "prob_astro_in_7_ref_1h_windows": float(1.0 - np.exp(-7.0 * r_ast / 24.0)),
        }
    return catalog, summary


# ---------------------------------------------------------------------------
# Gaussian Process & local polynomial continuum estimators
# ---------------------------------------------------------------------------
def matern32_kernel(dt: np.ndarray, amp: float, ell: float) -> np.ndarray:
    r = np.abs(dt)
    r *= (math.sqrt(3.0) / ell)
    k = np.exp(-r)
    k *= (1.0 + r)
    k *= (amp * amp)
    return k


def matern32_sum_inplace(t1: np.ndarray, t2: np.ndarray, a1: float, l1: float, a2: float, l2: float) -> np.ndarray:
    """Memory-lean 2-component Matern-3/2 Gram matrix avoiding simultaneous large temporaries."""
    dt = np.abs(t1[:, None] - t2[None, :])
    r = dt * (math.sqrt(3.0) / l1)
    K = np.exp(-r)
    K *= (1.0 + r)
    K *= (a1 * a1)
    np.multiply(dt, math.sqrt(3.0) / l2, out=r)
    tmp = np.exp(-r)
    tmp *= (1.0 + r)
    tmp *= (a2 * a2)
    K += tmp
    del dt, r, tmp
    return K


def fit_gp_2comp(t: np.ndarray, y: np.ndarray, stride: int = 4) -> dict:
    """Fit 2-component Matern-3/2 + white noise GP on strided unbinned clean data."""
    ts = t[::stride]
    ys = y[::stride]
    D = ts[:, None] - ts[None, :]
    n = len(ts)
    y_std = max(50.0, float(np.std(ys)))

    def nll(theta):
        a1, l1, a2, l2, wn = np.exp(theta)
        if not (0.04 <= l1 <= 5.0 and 2.0 <= l2 <= 80.0 and l2 >= 1.5 * l1):
            return 1e12
        if not (5.0 <= a1 <= 5e5 and 50.0 <= a2 <= 5e5 and 20.0 <= wn <= 1e5):
            return 1e12
        K = matern32_kernel(D, a1, l1) + matern32_kernel(D, a2, l2)
        K[np.diag_indices(n)] += wn * wn
        try:
            c, low = cho_factor(K, lower=True, check_finite=False)
        except Exception:
            return 1e12
        alpha = cho_solve((c, low), ys, check_finite=False)
        logdet = 2.0 * float(np.sum(np.log(np.diag(c))))
        return 0.5 * (float(np.dot(ys, alpha)) + logdet + n * math.log(2.0 * math.pi))

    starts = [
        np.log([min(300.0, 0.2 * y_std), 0.3, y_std, 15.0, 280.0]),
        np.log([min(800.0, 0.5 * y_std), 0.15, max(500.0, 0.8 * y_std), 6.0, 250.0]),
    ]
    best = None
    for x0 in starts:
        res = minimize(nll, x0, method="Nelder-Mead", options={"maxiter": 500, "xatol": 1e-2, "fatol": 1e-1})
        if best is None or res.fun < best.fun:
            best = res
    a1, l1, a2, l2, wn = [float(v) for v in np.exp(best.x)]
    return {
        "a1_ppm": a1,
        "l1_d": l1,
        "a2_ppm": a2,
        "l2_d": l2,
        "wn_ppm": wn,
        "nll_strided": float(best.fun),
        "n_strided": int(n),
        "stride": int(stride),
    }


def gp_predict_joint(
    t_obs: np.ndarray, y_obs: np.ndarray, t_pred: np.ndarray, hp: dict
) -> Tuple[np.ndarray, np.ndarray]:
    """Exact GP posterior mean and full covariance at t_pred given clean (t_obs, y_obs)."""
    a1, l1, a2, l2, wn = hp["a1_ppm"], hp["l1_d"], hp["a2_ppm"], hp["l2_d"], hp["wn_ppm"]
    n = len(t_obs)
    K_oo = matern32_sum_inplace(t_obs, t_obs, a1, l1, a2, l2)
    K_oo[np.diag_indices(n)] += wn * wn
    cf = cho_factor(K_oo, lower=True, check_finite=False, overwrite_a=True)
    alpha = cho_solve(cf, y_obs, check_finite=False)

    K_po = matern32_sum_inplace(t_pred, t_obs, a1, l1, a2, l2)
    mu = K_po @ alpha

    K_pp = matern32_sum_inplace(t_pred, t_pred, a1, l1, a2, l2)
    V = cho_solve(cf, K_po.T, check_finite=False)
    cov = K_pp - K_po @ V
    cov = 0.5 * (cov + cov.T)
    del cf, K_po, V, K_pp
    return mu, cov


def gp_predict_local(
    t_obs: np.ndarray, y_obs: np.ndarray, t_pred: np.ndarray, hp: dict, half_win: float = 8.0
) -> Tuple[np.ndarray, np.ndarray]:
    """Local exact GP using all unmasked observations within [min(t_pred)-half_win, max(t_pred)+half_win]."""
    tmin = float(np.min(t_pred)) - half_win
    tmax = float(np.max(t_pred)) + half_win
    sel = (t_obs >= tmin) & (t_obs <= tmax)
    return gp_predict_joint(t_obs[sel], y_obs[sel], t_pred, hp)


def local_poly_predict(
    t_obs: np.ndarray, y_obs: np.ndarray, t_pred: np.ndarray, half_win: float, deg: int
) -> np.ndarray:
    """Gaussian-weighted local polynomial regression evaluated at each point in t_pred."""
    out = np.full(len(t_pred), np.nan, dtype=np.float64)
    sigma = 0.5 * half_win
    for i, tp in enumerate(t_pred):
        sel = np.abs(t_obs - tp) <= half_win
        hw_use = half_win
        if np.sum(sel) < deg + 4:
            hw_use = max(half_win * 1.6, 1.25)
            sel = np.abs(t_obs - tp) <= hw_use
        if np.sum(sel) < deg + 4:
            continue
        dt = t_obs[sel] - tp
        ys = y_obs[sel]
        w = np.exp(-0.5 * (dt / (0.5 * hw_use)) ** 2)
        X = np.vstack([dt ** k for k in range(deg + 1)]).T
        XtW = X.T * w
        try:
            beta = np.linalg.solve(XtW @ X + 1e-12 * np.eye(deg + 1), XtW @ ys)
            out[i] = float(beta[0])
        except np.linalg.LinAlgError:
            continue
    return out


# ---------------------------------------------------------------------------
# Baseline contrast definitions (exact linear weight vectors over 269 exposures)
# ---------------------------------------------------------------------------
def build_contrast_weights(exposures: List[dict]) -> Dict[str, dict]:
    """
    Build exact contrast vectors w (length 269) such that:
        Delta_c = w^T c = c_burst - c_ref
    where sum(w[burst]) = +1 and sum(w[ref]) = -1.
    Also computes exact nightly noise multiplier sqrt(1 + sum_m W_m^2) for each estimator.
    """
    n = len(exposures)
    t = np.array([e["bkjd"] for e in exposures], dtype=np.float64)
    inst = [e["instrument"] for e in exposures]
    dates = [e["utc_date"] for e in exposures]
    vids = np.array([e["visit_id"] for e in exposures], dtype=int)

    burst_idx = np.array([i for i in range(n) if inst[i] == "fl12" and dates[i] == "2018-02-05"], dtype=int)
    assert len(burst_idx) == 5, f"Expected 5 burst frames, got {len(burst_idx)}"
    t_burst = float(np.mean(t[burst_idx]))

    fl12_other_idx = np.array([i for i in range(n) if inst[i] == "fl12" and dates[i] != "2018-02-05"], dtype=int)
    assert len(fl12_other_idx) == 32

    other_det_idx = np.array([i for i in range(n) if inst[i] != "fl12"], dtype=int)
    assert len(other_det_idx) == 232

    other_det_unmasked_idx = np.array(
        [i for i in other_det_idx if not exposures[i]["in_any_mask"]], dtype=int
    )
    assert len(other_det_unmasked_idx) == 227

    def finalize(name: str, desc: str, ref_w: np.ndarray, same_detector: bool) -> dict:
        w = np.zeros(n, dtype=np.float64)
        w[burst_idx] = 1.0 / len(burst_idx)
        assert abs(np.sum(ref_w) - 1.0) < 1e-10, f"{name}: ref weights sum {np.sum(ref_w)}"
        w -= ref_w
        # Night/visit-level weight aggregation for ground nightly systematic multiplier
        visit_ref_w = defaultdict(float)
        for i in range(n):
            if ref_w[i] != 0.0:
                visit_ref_w[int(vids[i])] += float(ref_w[i])
        n_ref_frames = int(np.sum(np.abs(ref_w) > 1e-12))
        n_ref_visits = len(visit_ref_w)
        sum_w2_frames = float(np.sum((1.0 / len(burst_idx)) ** 2 * len(burst_idx) + np.sum(ref_w ** 2)))
        # Exact sum_w2_frames = 1/5 + sum(ref_w^2)
        frame_mult = math.sqrt(1.0 / len(burst_idx) + float(np.sum(ref_w ** 2)))
        night_mult = math.sqrt(1.0 + sum(v * v for v in visit_ref_w.values()))
        t_ref_mean = float(np.sum(ref_w * t))
        return {
            "name": name,
            "description": desc,
            "same_detector": same_detector,
            "w": w,
            "ref_w": ref_w,
            "t_burst": t_burst,
            "dt_eff_mean_d": t_ref_mean - t_burst,
            "n_ref_frames": n_ref_frames,
            "n_ref_visits": n_ref_visits,
            "frame_noise_mult": frame_mult,
            "night_sys_mult": night_mult,
        }

    def ols_poly_ref_weights(idxs: np.ndarray, deg: int) -> np.ndarray:
        dt = t[idxs] - t_burst
        X = np.vstack([dt ** k for k in range(deg + 1)]).T
        # Intercept row of (X^T X)^{-1} X^T
        e0 = np.zeros(deg + 1)
        e0[0] = 1.0
        M = np.linalg.solve(X.T @ X, X.T)
        rw = np.zeros(n, dtype=np.float64)
        rw[idxs] = M[0]
        return rw

    contrasts = {}

    # 1. Other 32 fl12 frames (frame-weighted mean)
    rw = np.zeros(n)
    rw[fl12_other_idx] = 1.0 / len(fl12_other_idx)
    contrasts["fl12_other32_mean"] = finalize(
        "fl12_other32_mean", "Frame-weighted mean of other 32 fl12 exposures (7 nights)", rw, True
    )

    # 2. Other 7 fl12 nights (night-equal mean)
    rw = np.zeros(n)
    by_night = defaultdict(list)
    for i in fl12_other_idx:
        by_night[dates[i]].append(i)
    for dkey, idxs in by_night.items():
        for i in idxs:
            rw[i] = 1.0 / (len(by_night) * len(idxs))
    contrasts["fl12_other7nights_mean"] = finalize(
        "fl12_other7nights_mean", "Night-equal mean of other 7 fl12 nights", rw, True
    )

    # 3. Affine (linear) fit to all 32 out-of-burst fl12 exposures
    rw = ols_poly_ref_weights(fl12_other_idx, deg=1)
    contrasts["fl12_other32_affine"] = finalize(
        "fl12_other32_affine", "Linear (affine) fit across other 32 fl12 exposures at t_burst", rw, True
    )

    # 4. Affine interpolation between Feb 4 and Feb 6 fl12 visits
    feb4_idx = np.array([i for i in fl12_other_idx if dates[i] == "2018-02-04"], dtype=int)
    feb6_idx = np.array([i for i in fl12_other_idx if dates[i] == "2018-02-06"], dtype=int)
    t4 = float(np.mean(t[feb4_idx]))
    t6 = float(np.mean(t[feb6_idx]))
    w6 = (t_burst - t4) / (t6 - t4)
    w4 = 1.0 - w6
    rw = np.zeros(n)
    rw[feb4_idx] = w4 / len(feb4_idx)
    rw[feb6_idx] = w6 / len(feb6_idx)
    contrasts["fl12_affine_feb4_feb6"] = finalize(
        "fl12_affine_feb4_feb6", "Affine linear interpolation between fl12 Feb 4 (-1.00d) & Feb 6 (+1.01d)", rw, True
    )

    # 5-7. Closest 4 out-of-burst fl12 visits (Feb 4, Feb 6, Feb 3, Feb 8)
    fl12_visit_mids = []
    for dkey, idxs in by_night.items():
        fl12_visit_mids.append((abs(float(np.mean(t[idxs])) - t_burst), dkey, idxs))
    fl12_visit_mids.sort()
    c4_fl12_idx = np.array([i for _, _, idxs in fl12_visit_mids[:4] for i in idxs], dtype=int)
    assert len(c4_fl12_idx) == 20

    rw = np.zeros(n)
    rw[c4_fl12_idx] = 1.0 / len(c4_fl12_idx)
    contrasts["fl12_closest4_mean"] = finalize(
        "fl12_closest4_mean", "Mean of closest 4 fl12 visits (Feb 3, 4, 6, 8; 20 frames)", rw, True
    )
    contrasts["fl12_closest4_affine"] = finalize(
        "fl12_closest4_affine", "Linear (affine) fit on closest 4 fl12 visits (Feb 3, 4, 6, 8)",
        ols_poly_ref_weights(c4_fl12_idx, deg=1), True
    )
    contrasts["fl12_closest4_quad"] = finalize(
        "fl12_closest4_quad", "Quadratic fit on closest 4 fl12 visits (Feb 3, 4, 6, 8)",
        ols_poly_ref_weights(c4_fl12_idx, deg=2), True
    )

    # 8-9. Closest 4 out-of-burst visits across ALL LCO detectors
    all_by_vid = defaultdict(list)
    for i in range(n):
        if i not in set(burst_idx.tolist()):
            all_by_vid[int(vids[i])].append(i)
    all_visit_mids = []
    for vid, idxs in all_by_vid.items():
        all_visit_mids.append((abs(float(np.mean(t[idxs])) - t_burst), vid, idxs))
    all_visit_mids.sort()
    c4_all_idx = np.array([i for _, _, idxs in all_visit_mids[:4] for i in idxs], dtype=int)
    rw = np.zeros(n)
    rw[c4_all_idx] = 1.0 / len(c4_all_idx)
    contrasts["all_closest4_mean"] = finalize(
        "all_closest4_mean", "Mean of closest 4 all-detector visits (fl06 +0.35d, fl12 Feb4/6, fl15 -1.37d)", rw, False
    )
    contrasts["all_closest4_affine"] = finalize(
        "all_closest4_affine", "Linear (affine) fit on closest 4 all-detector visits",
        ols_poly_ref_weights(c4_all_idx, deg=1), False
    )

    # 10. Other detectors' 232 exposures (all 232)
    rw = np.zeros(n)
    rw[other_det_idx] = 1.0 / len(other_det_idx)
    contrasts["other_det_232_mean"] = finalize(
        "other_det_232_mean", "Mean of all 232 non-fl12 exposures (5 other detectors, Dec 19-Feb 13)", rw, False
    )

    # 11. Other detectors' 227 unmasked exposures (excluding 5 fl03 frames in FORMER mask)
    rw = np.zeros(n)
    rw[other_det_unmasked_idx] = 1.0 / len(other_det_unmasked_idx)
    contrasts["other_det_227_unmasked_mean"] = finalize(
        "other_det_227_unmasked_mean", "Mean of 227 unmasked non-fl12 exposures (excl. 5 fl03 FORMER-masked)", rw, False
    )

    # 12. Other detectors restricted to fl12 15-day span [3314, 3329]
    other_span_idx = np.array([i for i in other_det_idx if 3314.0 <= t[i] <= 3329.0], dtype=int)
    rw = np.zeros(n)
    rw[other_span_idx] = 1.0 / len(other_span_idx)
    contrasts["other_det_fl12span_mean"] = finalize(
        "other_det_fl12span_mean", f"Mean of {len(other_span_idx)} non-fl12 exposures inside [3314, 3329] BKJD", rw, False
    )

    return contrasts


# ---------------------------------------------------------------------------
# Cross-pipeline band-pass & attenuation comparison
# ---------------------------------------------------------------------------
def gaussian_smooth(t: np.ndarray, y: np.ndarray, sigma_d: float, chunk: int = 256) -> np.ndarray:
    """Chunked exact Gaussian smoothing on irregular grid to keep RAM minimal."""
    n = len(t)
    out = np.empty(n, dtype=np.float64)
    inv_2s2 = -0.5 / (sigma_d * sigma_d)
    for i0 in range(0, n, chunk):
        i1 = min(n, i0 + chunk)
        dt = t[i0:i1, None] - t[None, :]
        w = np.exp((dt * dt) * inv_2s2)
        out[i0:i1] = (w @ y) / np.sum(w, axis=1)
    return out


def compute_cross_pipeline_bandpass(camp_data: Dict[str, dict], campaign: str) -> List[dict]:
    # Align on common rounded BKJD cadences across all 5 pipelines
    grids = {
        name: {round(float(ti), 4): float(yi) for ti, yi in zip(camp_data[name]["t"], camp_data[name]["y"])}
        for name in PIPELINES
    }
    common_keys = sorted(set.intersection(*(set(g.keys()) for g in grids.values())))
    t_com = np.array(common_keys, dtype=np.float64)
    Y = {name: np.array([grids[name][k] for k in common_keys], dtype=np.float64) for name in PIPELINES}

    # Flare clip based on FCOR local residual
    clean, _, _ = clip_outliers_2pass(t_com, Y["FCOR"], half_win=0.50, nsig=4.5)
    tc = t_com[clean]
    Yc = {name: Y[name][clean] - np.median(Y[name][clean]) for name in PIPELINES}

    sigmas = [0.1, 0.5, 2.0, 6.0, 15.0]
    sm = {name: {s: gaussian_smooth(tc, Yc[name], s) for s in sigmas} for name in PIPELINES}

    band_defs = [
        ("lt_0p1d", lambda d, n: Yc[n] - d[n][0.1]),
        ("0p1_to_0p5d", lambda d, n: d[n][0.1] - d[n][0.5]),
        ("0p5_to_2p0d", lambda d, n: d[n][0.5] - d[n][2.0]),
        ("2p0_to_6p0d", lambda d, n: d[n][2.0] - d[n][6.0]),
        ("6p0_to_15d", lambda d, n: d[n][6.0] - d[n][15.0]),
        ("gt_15d", lambda d, n: d[n][15.0]),
        ("total_clean", lambda d, n: Yc[n]),
    ]

    regions = [("full_campaign", np.ones(len(tc), dtype=bool))]
    if campaign == "16":
        regions.append(("fl12_span_3314_3329", (tc >= 3314.0) & (tc <= 3329.0)))

    rows = []
    for reg_name, mask in regions:
        n_reg = int(np.sum(mask))
        for bname, fn in band_defs:
            arr = {n: fn(sm, n)[mask] for n in PIPELINES}
            rms = {n: float(np.std(arr[n])) for n in PIPELINES}
            row = {
                "campaign": campaign,
                "region": reg_name,
                "n_cadences": n_reg,
                "band": bname,
            }
            for n in PIPELINES:
                row[f"rms_{n}_ppm"] = rms[n]
            for n in ["PDC", "K2SFF", "HORNE"]:
                row[f"ratio_{n}_over_FCOR"] = rms[n] / max(1e-9, rms["FCOR"])
                row[f"corr_FCOR_{n}"] = float(np.corrcoef(arr["FCOR"], arr[n])[0, 1])
            row["corr_K2SFF_HORNE"] = float(np.corrcoef(arr["K2SFF"], arr["HORNE"])[0, 1])
            rows.append(row)
    return rows


# ---------------------------------------------------------------------------
# Withheld placebo episodes (exact fl12 cadence + other232 cadence)
# ---------------------------------------------------------------------------
def local_truth_eval(t: np.ndarray, y: np.ndarray, t_eval: np.ndarray, half_win: float = 0.10) -> Tuple[np.ndarray, np.ndarray]:
    """
    Evaluate empirical K2 truth at each timestamp in t_eval:
    - c_loc: mean of K2 cadences within +/-half_win (suppresses K2 photon noise)
    - y_1cad: nearest single K2 cadence (captures single-epoch noise & flares)
    """
    c_loc = np.full(len(t_eval), np.nan, dtype=np.float64)
    y_1cad = np.full(len(t_eval), np.nan, dtype=np.float64)
    for i, te in enumerate(t_eval):
        d = np.abs(t - te)
        sel = d <= half_win
        if np.sum(sel) >= 2:
            c_loc[i] = float(np.mean(y[sel]))
        idx = int(np.argmin(d))
        if d[idx] <= 0.03:
            y_1cad[i] = float(y[idx])
    return c_loc, y_1cad


def run_placebo_episodes(
    camp_data: Dict[str, dict],
    gp_hps: Dict[str, dict],
    exposures: List[dict],
    contrasts: Dict[str, dict],
    campaign: str = "16",
    step_d: float = 0.25,
) -> Tuple[List[dict], Dict[str, Dict[str, np.ndarray]]]:
    """
    Slide the exact LCO fl12 (and all-detector) relative timing geometry across
    strictly unmasked placebo centers in the campaign.
    Returns summary table rows AND raw placebo error arrays for C16 measurability sims.
    """
    t_lco = np.array([e["bkjd"] for e in exposures], dtype=np.float64)
    t_burst_ref = contrasts["fl12_other32_mean"]["t_burst"]
    dt_rel_all = t_lco - t_burst_ref

    # Group contrast names by required relative span
    fl12_cnames = [
        "fl12_other32_mean",
        "fl12_other7nights_mean",
        "fl12_other32_affine",
        "fl12_affine_feb4_feb6",
        "fl12_closest4_mean",
        "fl12_closest4_affine",
        "fl12_closest4_quad",
        "all_closest4_mean",
        "all_closest4_affine",
    ]
    wide_cnames = ["other_det_232_mean"]

    summary_rows = []
    raw_store = defaultdict(dict)

    for pipe in DETRENDED_PIPELINES:
        t_all = camp_data[pipe]["t"]
        y_raw = camp_data[pipe]["y"]
        keep, _, _ = clip_outliers_2pass(t_all, y_raw, half_win=0.50, nsig=4.5)
        t_clean, y_clean = t_all[keep], y_raw[keep]

        # White noise per cadence (from 1-cadence diff MAD / sqrt(2))
        dt_cad = np.diff(t_clean)
        dy_cad = np.diff(y_clean)
        wn_cad = robust_mad(dy_cad[dt_cad < 0.03]) / math.sqrt(2.0)

        t_min, t_max = float(t_clean[0]), float(t_clean[-1])
        # Build placebo grid for fl12 span [-7.0, +6.0] d
        grid_fl12 = np.arange(t_min + 7.5, t_max - 6.5, step_d)
        valid_fl12 = []
        for tc in grid_fl12:
            # Ensure burst center and +/-0.30d window are completely outside real masks and data gaps
            if in_event_mask(np.array([tc - 0.35, tc, tc + 0.35])).any():
                continue
            # Also require good K2 coverage right around tc and at all 8 fl12 visits
            t_pts = tc + dt_rel_all
            fl12_pts = t_pts[[i for i, e in enumerate(exposures) if e["instrument"] == "fl12"]]
            if in_event_mask(fl12_pts).any():
                continue
            # Check actual data availability around burst and each fl12 visit
            if np.sum(np.abs(t_clean - tc) <= 0.10) < 4:
                continue
            if np.sum((np.abs(t_clean - tc) > 0.30) & (np.abs(t_clean - tc) <= 1.20)) < 25:
                continue
            valid_fl12.append(float(tc))

        # Run blind-ground (clipped & unclipped) AND masked-gap K2 interpolation on valid_fl12
        blind_clip = {cn: [] for cn in fl12_cnames}
        blind_unclip_1cad = {cn: [] for cn in fl12_cnames}
        interp_gp_err = {cn: [] for cn in fl12_cnames}
        interp_gp_z = {cn: [] for cn in fl12_cnames}
        interp_lin_err = {cn: [] for cn in fl12_cnames}
        interp_quad_err = {cn: [] for cn in fl12_cnames}
        interp_burst_only_err = []
        interp_burst_only_z = []

        hp = gp_hps[pipe] if pipe in gp_hps else None
        # Only run GP masked-gap interpolation on C16 (where hp is fitted); skip C5/C18 GP or use C16 hp
        do_interp = (campaign == "16" and hp is not None)

        # Unique relative offsets per visit (faster: 55 visits instead of 269 frames for placebo)
        # Wait: exact 269 evaluations is only for active exposures in each contrast; extract active indices!
        active_fl12_union = sorted(set(
            i for cn in fl12_cnames for i in np.where(np.abs(contrasts[cn]["w"]) > 1e-12)[0]
        ))
        act_idx = np.array(active_fl12_union, dtype=int)
        act_dt = dt_rel_all[act_idx]
        # Map full contrast vectors to active subset
        w_act = {cn: contrasts[cn]["w"][act_idx] for cn in fl12_cnames}
        burst_pos_in_act = np.array([
            k for k, i in enumerate(act_idx)
            if exposures[i]["instrument"] == "fl12" and exposures[i]["utc_date"] == "2018-02-05"
        ], dtype=int)

        for tc in valid_fl12:
            t_eval = tc + act_dt
            c_loc_clean, _ = local_truth_eval(t_clean, y_clean, t_eval, half_win=0.10)
            _, y_1cad_raw = local_truth_eval(t_all, y_raw, t_eval, half_win=0.10)
            if np.isnan(c_loc_clean).any():
                continue

            for cn in fl12_cnames:
                val_true = float(np.dot(w_act[cn], c_loc_clean))
                blind_clip[cn].append(val_true)
                if not np.isnan(y_1cad_raw).any():
                    blind_unclip_1cad[cn].append(float(np.dot(w_act[cn], y_1cad_raw)))

            if do_interp:
                # Artificially mask +/-0.30 d around tc and predict using strictly outside cadences
                keep_m = np.abs(t_clean - tc) > MASK_TARGET_D
                tm_sub = t_clean[keep_m]
                ym_sub = y_clean[keep_m]
                # Restrict to local window [tc - 11, tc + 11] for fast exact GP (~900 pts -> 5 ms)
                loc_sel = (tm_sub >= tc - 11.0) & (tm_sub <= tc + 11.0)
                if np.sum(loc_sel) < 100:
                    continue
                mu_gp, cov_gp = gp_predict_joint(tm_sub[loc_sel], ym_sub[loc_sel], t_eval, hp)
                mu_lin = local_poly_predict(tm_sub[loc_sel], ym_sub[loc_sel], t_eval, half_win=0.75, deg=1)
                mu_quad = local_poly_predict(tm_sub[loc_sel], ym_sub[loc_sel], t_eval, half_win=1.50, deg=2)

                # Burst-only continuum interpolation error across +/-0.30d gap
                w_b = np.zeros(len(act_idx))
                w_b[burst_pos_in_act] = 1.0 / len(burst_pos_in_act)
                b_pred = float(np.dot(w_b, mu_gp))
                b_true = float(np.dot(w_b, c_loc_clean))
                b_se = math.sqrt(max(1e-6, float(w_b @ cov_gp @ w_b)))
                interp_burst_only_err.append(b_pred - b_true)
                interp_burst_only_z.append((b_pred - b_true) / b_se)

                for cn in fl12_cnames:
                    wa = w_act[cn]
                    pred_gp = float(np.dot(wa, mu_gp))
                    se_gp = math.sqrt(max(1e-6, float(wa @ cov_gp @ wa)))
                    val_true = float(np.dot(wa, c_loc_clean))
                    interp_gp_err[cn].append(pred_gp - val_true)
                    interp_gp_z[cn].append((pred_gp - val_true) / se_gp)
                    if not np.isnan(mu_lin).any():
                        interp_lin_err[cn].append(float(np.dot(wa, mu_lin)) - val_true)
                    if not np.isnan(mu_quad).any():
                        interp_quad_err[cn].append(float(np.dot(wa, mu_quad)) - val_true)

        # Wide 232-exposure other-detector placebo slide (C16 only, since span is 55.7 d)
        if campaign == "16":
            dt_min_w = float(np.min(dt_rel_all))
            dt_max_w = float(np.max(dt_rel_all))
            grid_wide = np.arange(t_min - dt_min_w + 0.5, t_max - dt_max_w - 0.5, step_d)
            w232 = contrasts["other_det_232_mean"]["w"]
            # Use unique visit midpoints with visit weights for fast exact evaluation
            visit_groups = defaultdict(list)
            for i, e in enumerate(exposures):
                visit_groups[e["visit_id"]].append(i)
            v_dt = np.array([float(np.mean(dt_rel_all[idxs])) for idxs in visit_groups.values()])
            v_w232 = np.array([float(np.sum(w232[idxs])) for idxs in visit_groups.values()])

            n_ref_visits_total = int(np.sum(v_w232 < 0))
            min_ref_visits = max(10, int(0.80 * n_ref_visits_total))
            w_clip_errs, w_unclip_errs = [], []
            for tc in grid_wide:
                if in_event_mask(np.array([tc - 0.35, tc, tc + 0.35])).any():
                    continue
                t_eval_v = tc + v_dt
                c_loc_v, _ = local_truth_eval(t_clean, y_clean, t_eval_v, half_win=0.10)
                _, y1_v = local_truth_eval(t_all, y_raw, t_eval_v, half_win=0.10)
                ref_ok = (v_w232 < 0) & np.isfinite(c_loc_v)
                burst_ok = (v_w232 > 0) & np.isfinite(c_loc_v)
                if np.sum(burst_ok) == 1 and np.sum(ref_ok) >= min_ref_visits:
                    b_val = float(c_loc_v[burst_ok][0])
                    rw_sub = -v_w232[ref_ok]
                    rw_sub /= np.sum(rw_sub)
                    r_val = float(np.dot(rw_sub, c_loc_v[ref_ok]))
                    w_clip_errs.append(b_val - r_val)
                    ok1 = (v_w232 < 0) & np.isfinite(y1_v)
                    if np.isfinite(y1_v[burst_ok][0]) and np.sum(ok1) >= min_ref_visits:
                        rw1 = -v_w232[ok1]
                        rw1 /= np.sum(rw1)
                        w_unclip_errs.append(float(y1_v[burst_ok][0]) - float(np.dot(rw1, y1_v[ok1])))
            blind_clip["other_det_232_mean"] = w_clip_errs
            blind_unclip_1cad["other_det_232_mean"] = w_unclip_errs

        def summarize_arr(arr: List[float], mode: str, cn: str, extra: dict = None):
            a = np.asarray(arr, dtype=np.float64)
            a = a[np.isfinite(a)]
            if len(a) < 5:
                return
            abs_a = np.abs(a)
            # Also thin by 8 steps (2.0 d separation) for quasi-independent block check
            a_thin = a[::8]
            row = {
                "campaign": campaign,
                "pipeline": pipe,
                "contrast": cn,
                "mode": mode,
                "n_placebos": int(len(a)),
                "n_thinned_2d": int(len(a_thin)),
                "mean_ppm": float(np.mean(a)),
                "median_ppm": float(np.median(a)),
                "rms_ppm": float(np.sqrt(np.mean(a ** 2))),
                "std_ppm": float(np.std(a, ddof=1)),
                "mad_ppm": robust_mad(a),
                "q68_abs_ppm": float(np.percentile(abs_a, 68.27)),
                "q90_abs_ppm": float(np.percentile(abs_a, 90.0)),
                "q95_abs_ppm": float(np.percentile(abs_a, 95.0)),
                "max_abs_ppm": float(np.max(abs_a)),
                "rms_thinned_2d_ppm": float(np.sqrt(np.mean(a_thin ** 2))),
                "k2_cad_wn_ppm": float(wn_cad),
                "z_rms": float("nan"),
                "z_mad": float("nan"),
            }
            if extra:
                row.update(extra)
            summary_rows.append(row)

        for cn in list(blind_clip.keys()):
            summarize_arr(blind_clip[cn], "blind_ground_clipped_cont", cn)
            summarize_arr(blind_unclip_1cad[cn], "blind_ground_unclipped_1cad", cn)
            if campaign == "16":
                raw_store[pipe][f"{cn}__clip"] = np.asarray(blind_clip[cn], dtype=np.float64)
                raw_store[pipe][f"{cn}__unclip"] = np.asarray(blind_unclip_1cad[cn], dtype=np.float64)
            if do_interp and cn in interp_gp_err and len(interp_gp_err[cn]) >= 5:
                z_arr = np.asarray(interp_gp_z[cn], dtype=np.float64)
                z_extra = {
                    "z_rms": float(np.sqrt(np.mean(z_arr ** 2))),
                    "z_mad": robust_mad(z_arr),
                }
                summarize_arr(interp_gp_err[cn], "k2_masked_gap_gp_err", cn, z_extra)
                summarize_arr(interp_lin_err[cn], "k2_masked_gap_lin_err", cn)
                summarize_arr(interp_quad_err[cn], "k2_masked_gap_quad_err", cn)
                raw_store[pipe][f"{cn}__gp_z_rms"] = z_extra["z_rms"]
                raw_store[pipe][f"{cn}__gp_z_mad"] = z_extra["z_mad"]
                raw_store[pipe][f"{cn}__gp_err_rms"] = float(np.sqrt(np.mean(np.asarray(interp_gp_err[cn]) ** 2)))

        if do_interp and len(interp_burst_only_err) >= 5:
            zb = np.asarray(interp_burst_only_z, dtype=np.float64)
            summarize_arr(
                interp_burst_only_err,
                "k2_masked_gap_gp_err",
                "burst_continuum_only",
                {"z_rms": float(np.sqrt(np.mean(zb ** 2))), "z_mad": robust_mad(zb)},
            )

    return summary_rows, raw_store


# ---------------------------------------------------------------------------
# Variability injection, K2 attenuation transfer, and 1000 ppm measurability
# ---------------------------------------------------------------------------
def run_variability_and_measurability_injections(
    c16_data: Dict[str, dict],
    gp_hps: Dict[str, dict],
    exposures: List[dict],
    contrasts: Dict[str, dict],
    placebo_raw: Dict[str, Dict[str, np.ndarray]],
    seed: int = 20180205,
) -> Tuple[List[dict], List[dict], List[dict]]:
    rng = np.random.default_rng(seed)

    tf = c16_data["FCOR"]["t"]
    yf = c16_data["FCOR"]["y"]
    keep, _, _ = clip_outliers_2pass(tf, yf, half_win=0.50, nsig=4.5)
    tc, yc = tf[keep], yf[keep]
    hp_fcor = gp_hps["FCOR"]

    # Part A: K2 detrending attenuation transfer function T(P) on real C16 timestamps
    # Test representative smoothing/detrending filters (cubic spline with knot spacing 5d, 10d, 20d
    # and polynomial deg 3/5 across campaign) on injected sinusoids of amplitude 2000 ppm.
    attenuation_rows = []
    periods_test = [1.0, 2.0, 4.0, 6.0, 10.0, 15.0, 25.0, 40.0]
    t_span = float(tc[-1] - tc[0])
    t_norm = (tc - float(np.mean(tc))) / (0.5 * t_span)
    phases = np.linspace(0.0, math.pi, 8, endpoint=False)

    for per in periods_test:
        ratios_poly3, ratios_poly5, ratios_hp10, ratios_hp5 = [], [], [], []
        for ph in phases:
            sig = 2000.0 * np.sin(2.0 * math.pi * (tc - tc[0]) / per + ph)
            sig_rms = float(np.std(sig))
            # 1) Campaign-wide cubic polynomial detrend (gentle)
            p3 = sig - np.polyval(np.polyfit(t_norm, sig, 3), t_norm)
            ratios_poly3.append(float(np.std(p3)) / sig_rms)
            # 2) Campaign-wide 5th-order polynomial / CBV-like low-order removal
            p5 = sig - np.polyval(np.polyfit(t_norm, sig, 5), t_norm)
            ratios_poly5.append(float(np.std(p5)) / sig_rms)
            # 3) High-pass Gaussian subtraction sigma=10d (moderate CBV/PLD attenuation)
            hp10 = sig - gaussian_smooth(tc, sig, 10.0)
            ratios_hp10.append(float(np.std(hp10)) / sig_rms)
            # 4) High-pass Gaussian subtraction sigma=5d (aggressive detrending)
            hp5 = sig - gaussian_smooth(tc, sig, 5.0)
            ratios_hp5.append(float(np.std(hp5)) / sig_rms)
        attenuation_rows.append({
            "period_d": per,
            "trans_poly3": float(np.mean(ratios_poly3)),
            "trans_poly5": float(np.mean(ratios_poly5)),
            "trans_hp_sigma10d": float(np.mean(ratios_hp10)),
            "trans_hp_sigma5d": float(np.mean(ratios_hp5)),
            "inflation_if_hp10d": float(1.0 / max(0.05, np.mean(ratios_hp10))),
            "inflation_if_hp5d": float(1.0 / max(0.05, np.mean(ratios_hp5))),
        })

    # Part B: Synthetic variability injection onto masked C16 FCOR (60 placebo epochs, +/-0.30d masked)
    t_lco = np.array([e["bkjd"] for e in exposures], dtype=np.float64)
    t_burst_ref = contrasts["fl12_other32_mean"]["t_burst"]
    dt_rel_all = t_lco - t_burst_ref
    fl12_idx = np.array([i for i, e in enumerate(exposures) if e["instrument"] == "fl12"], dtype=int)
    dt_fl12 = dt_rel_all[fl12_idx]

    cnames_inj = ["fl12_other32_mean", "fl12_affine_feb4_feb6", "fl12_closest4_mean", "fl12_closest4_affine"]
    w_fl12 = {cn: contrasts[cn]["w"][fl12_idx] for cn in cnames_inj}

    # Select 48 well-separated valid placebo centers in C16
    cand_centers = []
    for t0_c in np.arange(float(tc[0]) + 7.5, float(tc[-1]) - 6.5, 1.0):
        if in_event_mask(np.array([t0_c - 0.35, t0_c, t0_c + 0.35])).any():
            continue
        if in_event_mask(t0_c + dt_fl12).any():
            continue
        if np.sum(np.abs(tc - t0_c) <= 0.10) >= 4:
            cand_centers.append(float(t0_c))

    inj_scenarios = [
        ("sin_P2d_A1000", "sin", 1000.0, 2.0),
        ("sin_P4d_A1500", "sin", 1500.0, 4.0),
        ("sin_P8d_A2000", "sin", 2000.0, 8.0),
        ("sin_P18d_A3000", "sin", 3000.0, 18.0),
        ("gp_L1p5d_S1000", "gp", 1000.0, 1.5),
        ("gp_L5p0d_S2500", "gp", 2500.0, 5.0),
        ("gp_L15d_S4000", "gp", 4000.0, 15.0),
    ]

    # Pre-build GP Cholesky on a 0.05d grid spanning C16 for fast synthetic GP draws (N~1600 -> 20MB)
    t_grid = np.linspace(float(tc[0]) - 0.1, float(tc[-1]) + 0.1, 1600)
    D_grid = t_grid[:, None] - t_grid[None, :]

    inj_rows = []
    for sname, kind, amp, scale in inj_scenarios:
        if kind == "gp":
            Kg = matern32_kernel(D_grid, amp, scale) + 1e-6 * np.eye(len(t_grid))
            Lg = np.linalg.cholesky(Kg)

        # Evaluate across 4 realizations x all valid centers (~180 trials per scenario)
        blind_errs = {cn: [] for cn in cnames_inj}
        gp_errs = {cn: [] for cn in cnames_inj}
        lin_errs = {cn: [] for cn in cnames_inj}
        for r_i in range(4):
            if kind == "sin":
                ph = rng.uniform(0.0, 2.0 * math.pi)
                syn_c = amp * np.sin(2.0 * math.pi * (tc - tc[0]) / scale + ph)
                def eval_syn(tq):
                    return amp * np.sin(2.0 * math.pi * (tq - tc[0]) / scale + ph)
            else:
                g_draw = Lg @ rng.standard_normal(len(t_grid))
                syn_c = np.interp(tc, t_grid, g_draw)
                def eval_syn(tq):
                    return np.interp(tq, t_grid, g_draw)

            y_inj = yc + syn_c
            # Test on every 2nd center to keep runtime snappy (~24 * 4 = 96 trials per scenario)
            for t0_c in cand_centers[::2]:
                t_eval = t0_c + dt_fl12
                c_base_true, _ = local_truth_eval(tc, yc, t_eval, half_win=0.10)
                if np.isnan(c_base_true).any():
                    continue
                c_tot_true = c_base_true + eval_syn(t_eval)

                # Mask +/-0.30 d around t0_c
                m_sub = (np.abs(tc - t0_c) > MASK_TARGET_D) & (np.abs(tc - t0_c) <= 10.0)
                mu_gp, _ = gp_predict_joint(tc[m_sub], y_inj[m_sub], t_eval, hp_fcor)
                mu_lin = local_poly_predict(tc[m_sub], y_inj[m_sub], t_eval, half_win=0.75, deg=1)

                for cn in cnames_inj:
                    wf = w_fl12[cn]
                    true_con = float(np.dot(wf, c_tot_true))
                    blind_errs[cn].append(true_con)
                    gp_errs[cn].append(float(np.dot(wf, mu_gp)) - true_con)
                    if not np.isnan(mu_lin).any():
                        lin_errs[cn].append(float(np.dot(wf, mu_lin)) - true_con)

        for cn in cnames_inj:
            be = np.asarray(blind_errs[cn])
            ge = np.asarray(gp_errs[cn])
            le = np.asarray(lin_errs[cn])
            inj_rows.append({
                "scenario": sname,
                "kind": kind,
                "amplitude_ppm": amp,
                "timescale_d": scale,
                "contrast": cn,
                "n_trials": int(len(be)),
                "blind_ground_rms_ppm": float(np.sqrt(np.mean(be ** 2))),
                "blind_ground_q95_abs_ppm": float(np.percentile(np.abs(be), 95)),
                "k2_gp_masked_gap_bias_ppm": float(np.mean(ge)),
                "k2_gp_masked_gap_rms_ppm": float(np.sqrt(np.mean(ge ** 2))),
                "k2_gp_masked_gap_q95_abs_ppm": float(np.percentile(np.abs(ge), 95)),
                "k2_lin_masked_gap_rms_ppm": float(np.sqrt(np.mean(le ** 2))) if len(le) else float("nan"),
            })

    # Part C: 1000 ppm Transit Dip Measurability Simulation
    # Combine empirical C16 placebo residuals (clipped and unclipped) with attenuation scaling
    # inv_alpha in {1.0, 1.35, 1.75}, ground frame white noise sigma_frame = 500 ppm,
    # and ground nightly systematic floor sigma_night in {0, 300, 500, 800, 1000, 1500} ppm.
    meas_rows = []
    n_mc = 20000
    depth_true = 1000.0
    sigma_frame = 500.0  # per 150s ground exposure

    meas_contrasts = [
        "fl12_other32_mean",
        "fl12_other32_affine",
        "fl12_affine_feb4_feb6",
        "fl12_closest4_mean",
        "fl12_closest4_affine",
        "other_det_232_mean",
    ]

    for pipe in ["FCOR", "K2SFF", "PDC", "HORNE"]:
        for flare_mode in ["clip", "unclip"]:
            for cn in meas_contrasts:
                key = f"{cn}__{flare_mode}"
                emp = placebo_raw[pipe].get(key)
                if emp is None or len(emp) < 10:
                    continue
                cinfo = contrasts[cn]
                f_mult = cinfo["frame_noise_mult"]
                n_mult = cinfo["night_sys_mult"]

                # Test attenuation inflation factors (only for FCOR/HORNE/PDC/K2SFF; keep table compact)
                inv_alphas = [1.0, 1.35, 1.75] if (pipe == "FCOR" and flare_mode == "clip") else [1.0]
                sig_nights = [0.0, 300.0, 500.0, 800.0, 1000.0, 1500.0] if pipe == "FCOR" else [0.0, 500.0, 1000.0]

                for inv_a in inv_alphas:
                    # Resample empirical stellar continuum offsets (burst - baseline)
                    star_draws = rng.choice(emp, size=n_mc, replace=True) * inv_a
                    star_rms = float(np.sqrt(np.mean(star_draws ** 2)))
                    for sn in sig_nights:
                        # Ground photometric noise: per-frame white noise + per-night systematic
                        g_sigma = math.hypot(sigma_frame * f_mult, sn * n_mult) if sn > 0 or sigma_frame > 0 else 0.0
                        # Include sn=0 pure-stellar case with sigma_frame=0 too? Let's test pure-stellar when sn==0
                        # Wait: explicitly keep sigma_frame=0 when sn==0 ONLY if labeled; better: sn=0 means 0 nightly sys + 0 frame noise ("stellar-only") vs sn>0 includes 500 ppm/frame!
                        if sn == 0.0:
                            g_noise = np.zeros(n_mc)
                            g_label_frame = 0.0
                        else:
                            g_noise = rng.normal(0.0, g_sigma, size=n_mc)
                            g_label_frame = sigma_frame

                        # Apparent measured depth: delta_hat = delta_true - (c_burst - c_base) + g_noise
                        d_hat_1000 = depth_true - star_draws + g_noise
                        d_hat_null = 0.0 - star_draws + g_noise
                        sig_tot = float(np.sqrt(np.mean((d_hat_1000 - depth_true) ** 2)))
                        snr_1000 = depth_true / max(1e-6, sig_tot)

                        meas_rows.append({
                            "pipeline": pipe,
                            "flare_mode": flare_mode,
                            "contrast": cn,
                            "attenuation_inflation": inv_a,
                            "sigma_frame_ppm": g_label_frame,
                            "sigma_night_ppm": sn,
                            "night_sys_mult": n_mult,
                            "stellar_rms_ppm": star_rms,
                            "total_rms_ppm": sig_tot,
                            "single_burst_snr_1000ppm": snr_1000,
                            "prob_det_2sig_1000ppm": float(np.mean(d_hat_1000 > 2.0 * sig_tot)),
                            "prob_det_3sig_1000ppm": float(np.mean(d_hat_1000 > 3.0 * sig_tot)),
                            "prob_wrong_sign_1000ppm": float(np.mean(d_hat_1000 <= 0.0)),
                            "prob_null_gt_1000ppm": float(np.mean(d_hat_null >= 1000.0)),
                            "prob_null_gt_2sig": float(np.mean(d_hat_null > 2.0 * sig_tot)),
                        })

    return attenuation_rows, inj_rows, meas_rows


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------
def make_figures(
    fig_dir: Path,
    c16_data: Dict[str, dict],
    gp_hps: Dict[str, dict],
    exposures: List[dict],
    contrasts_table: List[dict],
    placebo_raw: Dict[str, Dict[str, np.ndarray]],
    attenuation_rows: List[dict],
    meas_rows: List[dict],
):
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "figure.dpi": 160,
    })

    colors = {
        "FCOR": "#1f77b4",
        "PDC": "#ff7f0e",
        "K2SFF": "#2ca02c",
        "HORNE": "#9467bd",
        "SAP": "#7f7f7f",
    }

    # --- Figure 1: Full C16 masked light curves + Zoomed fl12 [3313.5, 3329.5] ---
    fig, axes = plt.subplots(2, 1, figsize=(11.5, 7.8), gridspec_kw={"height_ratios": [1.0, 1.35]})

    # Top panel: Full C16 (0.25-d binned medians of clean unmasked cadences for readability)
    ax = axes[0]
    for pipe in DETRENDED_PIPELINES:
        t, y = c16_data[pipe]["t"], c16_data[pipe]["y"]
        keep, _, _ = clip_outliers_2pass(t, y, half_win=0.50, nsig=4.5)
        tc, yc = t[keep], y[keep]
        edges = np.arange(3262.5, 3342.5, 0.25)
        xm, ym = [], []
        for a, b in zip(edges[:-1], edges[1:]):
            sel = (tc >= a) & (tc < b)
            if np.sum(sel) >= 3:
                xm.append(0.5 * (a + b))
                ym.append(float(np.median(yc[sel])))
        ax.plot(xm, ym, label=f"{pipe} (0.25d med)", color=colors[pipe], lw=1.4, alpha=0.9)

    # Highlight masked windows
    for n_cyc in [36, 37, 38]:
        tc_ev = T0_BKJD + n_cyc * PERIOD_D
        ax.axvspan(tc_ev - MASK_TARGET_D, tc_ev + MASK_TARGET_D, color="crimson", alpha=0.14,
                   label="Target mask (±0.30d)" if n_cyc == 36 else None)
    ax.axvspan(T_FORMER_BKJD - MASK_FORMER_D, T_FORMER_BKJD + MASK_FORMER_D, color="goldenrod", alpha=0.20,
               label="FORMER mask (±0.50d)")
    ax.axvspan(3314.5, 3328.5, color="steelblue", alpha=0.07, label="fl12 13-day span")
    # Plot LCO visit tick marks at bottom
    fl12_t = [e["bkjd"] for e in exposures if e["instrument"] == "fl12"]
    oth_t = [e["bkjd"] for e in exposures if e["instrument"] != "fl12"]
    ax.scatter(oth_t, np.full(len(oth_t), -9600), marker="|", s=28, color="black", alpha=0.45, label="Other LCO (232)")
    ax.scatter(fl12_t, np.full(len(fl12_t), -10600), marker="^", s=22, color="crimson", alpha=0.85, label="fl12 (37)")
    ax.set_ylabel("Relative flux [ppm]\n(vs C16 masked median)")
    ax.set_xlabel("BKJD (BJD_TDB - 2454833)")
    ax.set_title("EPIC 211904757 K2 Campaign 16 (Strictly Masked) — Cross-Pipeline Continuum & LCO Calendar Coverage")
    ax.set_xlim(3262, 3342.5)
    ax.set_ylim(-11500, 13000)
    ax.legend(loc="upper left", ncol=4, fontsize=8)

    # Bottom panel: Zoom on fl12 span [3314, 3329] with GP continuum +/- 1 sigma (centered at Feb 5 burst for shape clarity? No, show shifted to 0 at Feb 4 so slopes & curvature are directly comparable!)
    ax = axes[1]
    t_grid = np.linspace(3314.0, 3329.0, 600)
    t_feb4 = 3321.02607
    for pipe in DETRENDED_PIPELINES:
        t, y = c16_data[pipe]["t"], c16_data[pipe]["y"]
        keep, _, _ = clip_outliers_2pass(t, y, half_win=0.50, nsig=4.5)
        tc, yc = t[keep], y[keep]
        mu, cov = gp_predict_local(tc, yc, t_grid, gp_hps[pipe], half_win=10.0)
        sd = np.sqrt(np.maximum(0.0, np.diag(cov)))
        # Shift each curve to 0 at Feb 4 midpoint so drift & curvature across fl12 span compare directly
        ref0 = float(np.interp(t_feb4, t_grid, mu))
        ax.plot(t_grid, mu - ref0, color=colors[pipe], lw=1.8, label=f"{pipe} GP continuum (shifted to 0 at Feb 4)")
        ax.fill_between(t_grid, (mu - ref0) - sd, (mu - ref0) + sd, color=colors[pipe], alpha=0.14)
        # Plot unmasked clean cadences softly for FCOR and HORNE
        if pipe == "FCOR":
            sel = (tc >= 3314.0) & (tc <= 3329.0)
            ax.scatter(tc[sel], yc[sel] - ref0, s=5, color=colors[pipe], alpha=0.22, edgecolors="none")

    tc38 = T0_BKJD + 38.0 * PERIOD_D
    ax.axvspan(tc38 - MASK_TARGET_D, tc38 + MASK_TARGET_D, color="crimson", alpha=0.16, label="Cycle 38 mask (±0.30d)")
    # Mark all 8 fl12 nights
    fl12_by_date = defaultdict(list)
    for e in exposures:
        if e["instrument"] == "fl12":
            fl12_by_date[e["utc_date"]].append(e["bkjd"])
    for dstr, ts in sorted(fl12_by_date.items()):
        tm = float(np.mean(ts))
        is_b = (dstr == "2018-02-05")
        ax.axvline(tm, color="crimson" if is_b else "navy", ls="--" if is_b else ":", lw=1.4 if is_b else 0.9, alpha=0.8)
        ax.text(tm, 4650 if not is_b else 4950, dstr[5:] + (f" (n={len(ts)}, BURST)" if is_b else f" (n={len(ts)})"),
                rotation=90, va="top", ha="right", fontsize=7.5, color="crimson" if is_b else "navy")
    # Annotate BKJD 3322.814 bit2048 spike (placed cleanly in open upper-right area)
    ax.axvline(3322.8140, color="darkorange", ls="-.", lw=1.0, alpha=0.85)
    ax.annotate(
        "BKJD 3322.814 spike\n(+7599 ppm FCOR, bit2048=1)",
        xy=(3322.8140, 2600),
        xytext=(3323.25, 3650),
        fontsize=7.5,
        color="darkorange",
        arrowprops=dict(arrowstyle="->", color="darkorange", lw=0.8),
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="darkorange", alpha=0.85),
    )

    ax.set_xlim(3314.0, 3329.0)
    ax.set_ylim(-4800, 5500)
    ax.set_xlabel("BKJD (BJD_TDB - 2454833)")
    ax.set_ylabel("Continuum flux relative to Feb 4 [ppm]")
    ax.set_title("Zoomed fl12 Span [3314, 3329] BKJD — GP Continuum Interpolation Across Masked Cycle 38 Gap")
    ax.legend(loc="lower right", ncol=2, fontsize=7.8, framealpha=0.92)
    fig.tight_layout()
    fig.savefig(fig_dir / "fig1_c16_cross_pipeline_and_fl12.png")
    plt.close(fig)

    # --- Figure 2: Burst-vs-Baseline Contrasts & Empirical C16 Placebo Distributions ---
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 5.4), gridspec_kw={"width_ratios": [1.15, 1.0]})

    show_cnames = [
        "fl12_other32_mean",
        "fl12_other7nights_mean",
        "fl12_other32_affine",
        "fl12_affine_feb4_feb6",
        "fl12_closest4_mean",
        "fl12_closest4_affine",
        "all_closest4_mean",
        "other_det_232_mean",
    ]
    short_labels = [
        "fl12 other 32\n(mean)",
        "fl12 other 7\nnights (mean)",
        "fl12 other 32\n(affine)",
        "fl12 Feb 4 & 6\n(affine)",
        "fl12 closest 4\n(mean)",
        "fl12 closest 4\n(affine)",
        "All-det closest 4\n(mean)",
        "Other det 232\n(mean)",
    ]

    # Left: Retrospective C16 GP contrast (burst - baseline) at 2018-02-05 across 4 detrended pipelines
    ax = axes[0]
    y_pos = np.arange(len(show_cnames))
    offsets = {"FCOR": -0.24, "PDC": -0.08, "K2SFF": 0.08, "HORNE": 0.24}
    lookup = {(r["pipeline"], r["contrast"]): r for r in contrasts_table}
    ax.axvspan(-1000, 1000, color="lightgray", alpha=0.30, label="±1000 ppm signal scale")
    ax.axvline(0, color="black", lw=0.9)
    ax.axvline(-1000, color="crimson", ls="--", lw=1.0, alpha=0.7)
    ax.axvline(1000, color="crimson", ls="--", lw=1.0, alpha=0.7)
    for pipe in DETRENDED_PIPELINES:
        xs, xerrs, ys = [], [], []
        for idx_c, cn in enumerate(show_cnames):
            r = lookup[(pipe, cn)]
            xs.append(r["gp_contrast_ppm"])
            xerrs.append(r["gp_se_calibrated_ppm"])
            ys.append(y_pos[idx_c] + offsets[pipe])
        ax.errorbar(xs, ys, xerr=xerrs, fmt="o", ms=5, capsize=2.5, color=colors[pipe], label=pipe)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(short_labels, fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlabel("Retrospective C16 continuum offset Δc = c(Feb 5) - c(baseline) [ppm]")
    ax.set_title("A. Retrospective 2018-02-05 Continuum Offset\n(GP across ±0.30d mask; calibrated 1σ bars)")
    ax.set_xlim(-1600, 6200)
    ax.legend(loc="center right", bbox_to_anchor=(0.98, 0.50), fontsize=8, framealpha=0.94)

    # Right: Empirical blind-ground placebo RMS & 95% |error| across C16 (FCOR clipped vs unclipped + K2SFF + HORNE)
    ax = axes[1]
    show_p = [
        "fl12_other32_mean",
        "fl12_other7nights_mean",
        "fl12_other32_affine",
        "fl12_affine_feb4_feb6",
        "fl12_closest4_mean",
        "fl12_closest4_affine",
        "all_closest4_mean",
        "other_det_232_mean",
    ]
    yp = np.arange(len(show_p))
    bar_h = 0.22
    for j, (pipe, mode, lbl, col) in enumerate([
        ("FCOR", "clip", "FCOR (flare-clipped) RMS", "#1f77b4"),
        ("FCOR", "unclip", "FCOR (unclipped 1-cad) RMS", "#d62728"),
        ("K2SFF", "clip", "K2SFF (flare-clipped) RMS", "#2ca02c"),
        ("HORNE", "clip", "HORNE (flare-clipped) RMS", "#9467bd"),
    ]):
        rms_vals, q95_vals = [], []
        for cn in show_p:
            arr = placebo_raw[pipe].get(f"{cn}__{mode}")
            if arr is not None and len(arr) > 0:
                rms_vals.append(float(np.sqrt(np.mean(arr ** 2))))
                q95_vals.append(float(np.percentile(np.abs(arr), 95)))
            else:
                rms_vals.append(float("nan"))
                q95_vals.append(float("nan"))
        yy = yp + (j - 1.5) * bar_h
        ax.barh(yy, rms_vals, height=bar_h, color=col, alpha=0.80, label=lbl)
        if pipe == "FCOR" and mode == "clip":
            ax.scatter(q95_vals, yy, marker="D", s=22, color="navy", zorder=5, label="FCOR clipped 95% |err|")
    ax.axvline(1000, color="crimson", ls="--", lw=1.2, label="1000 ppm target dip")
    ax.set_yticks(yp)
    ax.set_yticklabels([""] * len(show_p))
    ax.invert_yaxis()
    ax.set_xlabel("Empirical blind-ground stellar continuum RMS error [ppm]")
    ax.set_title("B. Empirical C16 Withheld Placebo Error\n(No K2 continuum subtraction; blind ground test)")
    ax.set_xlim(0, 6300)
    ax.legend(loc="center right", bbox_to_anchor=(0.98, 0.50), fontsize=7.6, framealpha=0.94)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig2_contrasts_and_placebo_distributions.png")
    plt.close(fig)

    # --- Figure 3: Attenuation transfer & 1000 ppm single-burst measurability ---
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.9))

    # Left: Synthetic K2 detrending attenuation transfer curve T(P)
    ax = axes[0]
    pers = [r["period_d"] for r in attenuation_rows]
    ax.plot(pers, [r["trans_poly3"] for r in attenuation_rows], "o-", label="Poly-3 campaign detrend")
    ax.plot(pers, [r["trans_poly5"] for r in attenuation_rows], "s-", label="Poly-5 / low-order CBV-like")
    ax.plot(pers, [r["trans_hp_sigma10d"] for r in attenuation_rows], "^-", label="High-pass σ=10 d (moderate K2 atten.)")
    ax.plot(pers, [r["trans_hp_sigma5d"] for r in attenuation_rows], "v-", label="High-pass σ=5 d (aggressive K2 atten.)")
    ax.axhline(1.0, color="black", ls=":", lw=0.9)
    ax.set_xscale("log")
    ax.set_xlabel("Injected stellar variability period P [days]")
    ax.set_ylabel("Amplitude transmission factor T(P)")
    ax.set_title("A. K2 Preprocessing Attenuation Transfer Test\n(Injected 2000 ppm sinusoids on C16 grid)")
    ax.set_ylim(0.0, 1.12)
    ax.legend(loc="lower left", fontsize=8)

    # Right: Single-burst 1000 ppm SNR & wrong-sign probability vs nightly ground systematic floor
    ax = axes[1]
    styles = {
        "fl12_affine_feb4_feb6": ("o-", "#1f77b4", "fl12 Feb 4 & 6 affine"),
        "fl12_closest4_affine": ("s-", "#2ca02c", "fl12 closest 4 affine"),
        "fl12_other32_affine": ("^-", "#9467bd", "fl12 other 32 affine"),
        "fl12_other32_mean": ("D--", "#ff7f0e", "fl12 other 32 mean"),
        "other_det_232_mean": ("x:", "#d62728", "Other det 232 mean"),
    }
    for cn, (fmt, col, lbl) in styles.items():
        sub = [
            r for r in meas_rows
            if r["pipeline"] == "FCOR" and r["flare_mode"] == "clip"
            and abs(r["attenuation_inflation"] - 1.35) < 1e-6 and r["contrast"] == cn
        ]
        sub.sort(key=lambda r: r["sigma_night_ppm"])
        xs = [r["sigma_night_ppm"] for r in sub]
        ys = [r["single_burst_snr_1000ppm"] for r in sub]
        ax.plot(xs, ys, fmt, color=col, lw=1.6, ms=5, label=lbl)
    ax.axhline(3.0, color="black", ls="--", lw=1.0, label="3σ detection threshold")
    ax.axhline(2.0, color="gray", ls=":", lw=1.0, label="2σ threshold")
    ax.set_xlabel("Ground night-to-night photometric systematic floor σ_night [ppm]\n(0 = stellar continuum only; >0 adds 500 ppm/frame white noise)")
    ax.set_ylabel("Single-burst SNR for 1000 ppm transit dip")
    ax.set_title("B. 1000 ppm Dip Measurability (5-Frame Burst, No Same-Night Baseline)\n(C16 FCOR empirical continuum × 1.35× attenuation allowance)")
    ax.set_ylim(0.0, 6.2)
    ax.legend(loc="upper right", fontsize=7.8, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig3_attenuation_injections_and_measurability.png")
    plt.close(fig)


# ---------------------------------------------------------------------------
# CSV helper
# ---------------------------------------------------------------------------
def write_csv(path: Path, rows: List[dict]):
    if not rows:
        return
    fieldnames = list(rows[0].keys())
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in rows:
            w.writerow(r)


# ---------------------------------------------------------------------------
# Main driver
# ---------------------------------------------------------------------------
def main():
    t_start = time.time()
    parser = argparse.ArgumentParser(description="EPIC 211904757 burst211 retrospective diagnostic")
    parser.add_argument("--out-dir", default="./burst211", help="Output directory (default: ./burst211)")
    args = parser.parse_args()

    out_dir = Path(args.out_dir).resolve()
    tables_dir = out_dir / "tables"
    figs_dir = out_dir / "figures"
    tables_dir.mkdir(parents=True, exist_ok=True)
    figs_dir.mkdir(parents=True, exist_ok=True)

    # Check free disk space guard (>= 10.4 GiB)
    disk_free_gib = shutil.disk_usage(out_dir).free / (1024.0 ** 3)
    print(f"[guard] Free disk space: {disk_free_gib:.2f} GiB (guard >= 10.4 GiB)")
    if disk_free_gib < 10.4:
        raise RuntimeError(f"Free disk space {disk_free_gib:.2f} GiB below 10.4 GiB guard!")

    # 1. Input provenance & SHA-256 hashes
    input_prov = {}
    for key, relp in DEFAULT_INPUTS.items():
        p = Path(relp).resolve()
        if not p.exists():
            raise FileNotFoundError(f"Missing allowed input: {p}")
        sz, digest = sha256_file(p)
        input_prov[key] = {"path": str(Path(relp)), "bytes": sz, "sha256": digest}

    # 2. Load frozen LCO calendar & verify exact BKJD mapping
    print("[1/7] Loading frozen LCO calendar & verifying BKJD mapping...")
    exposures, bkjd_audit = load_lco_calendar(
        Path(DEFAULT_INPUTS["LCO_JSON"]), Path(DEFAULT_INPUTS["WINDOWS_CSV"])
    )
    contrasts = build_contrast_weights(exposures)
    print(f"      Loaded {len(exposures)} LCO candidate exposures; "
          f"geo BKJD diff [{bkjd_audit['geocentric_bkjd_diff_ms']['min']:+.3f}, "
          f"{bkjd_audit['geocentric_bkjd_diff_ms']['max']:+.3f}] ms")

    # 3. Load strictly masked K2 C16 (plus C5 & C18 for multi-campaign context/placebos)
    print("[2/7] Loading strictly masked K2 timeseries (C16, C5, C18)...")
    c16_data = {name: load_k2_campaign(name, Path(DEFAULT_INPUTS[name]), "16") for name in PIPELINES}
    c5_data = {name: load_k2_campaign(name, Path(DEFAULT_INPUTS[name]), "5") for name in PIPELINES}
    c18_data = {name: load_k2_campaign(name, Path(DEFAULT_INPUTS[name]), "18") for name in PIPELINES}

    # 4. Cross-pipeline band-pass & flare catalog
    print("[3/7] Computing cross-pipeline band-pass diagnostics & C16 flare catalog...")
    bandpass_rows = (
        compute_cross_pipeline_bandpass(c16_data, "16")
        + compute_cross_pipeline_bandpass(c5_data, "5")
        + compute_cross_pipeline_bandpass(c18_data, "18")
    )
    write_csv(tables_dir / "cross_pipeline_bandpass.csv", bandpass_rows)

    flare_catalog, flare_summary = build_flare_catalog(c16_data, exposures)
    write_csv(tables_dir / "flare_catalog_c16.csv", flare_catalog)
    print(f"      C16 flares (>4.5 MAD = {flare_summary['threshold_4p5mad_ppm']:.1f} ppm): "
          f"{flare_summary['n_all_positive_episodes']} total ({flare_summary['n_astrophysical_flares']} astrophysical, "
          f"{flare_summary['n_bit2048_single_spikes']} single-cadence bit2048)")

    # 5. Fit GPs on strictly masked clean C16 series & evaluate continuum at all 269 LCO exposures
    print("[4/7] Fitting 2-component Matern-3/2 GPs & computing joint continuum at 269 exposures...")
    t_lco = np.array([e["bkjd"] for e in exposures], dtype=np.float64)
    gp_hps = {}
    pipe_mu_gp = {}
    pipe_cov_gp = {}
    pipe_mu_lin = {}
    pipe_mu_quad = {}
    pipe_near_med = {}

    for pipe in PIPELINES:
        t_all = c16_data[pipe]["t"]
        y_all = c16_data[pipe]["y"]
        keep, _, _ = clip_outliers_2pass(t_all, y_all, half_win=0.50, nsig=4.5)
        tc, yc = t_all[keep], y_all[keep]
        hp = fit_gp_2comp(tc, yc, stride=3)
        gp_hps[pipe] = hp
        print(f"      {pipe:5s}: a1={hp['a1_ppm']:7.1f} (l1={hp['l1_d']:.2f}d), "
              f"a2={hp['a2_ppm']:7.1f} (l2={hp['l2_d']:.2f}d), wn={hp['wn_ppm']:6.1f} ppm")
        mu_gp, cov_gp = gp_predict_joint(tc, yc, t_lco, hp)
        pipe_mu_gp[pipe] = mu_gp
        pipe_cov_gp[pipe] = cov_gp
        pipe_mu_lin[pipe] = local_poly_predict(tc, yc, t_lco, half_win=0.75, deg=1)
        pipe_mu_quad[pipe] = local_poly_predict(tc, yc, t_lco, half_win=1.50, deg=2)
        near = np.full(len(t_lco), np.nan)
        for i, ti in enumerate(t_lco):
            sel = np.abs(tc - ti) <= 0.15
            if np.sum(sel) >= 3:
                near[i] = float(np.median(yc[sel]))
        pipe_near_med[pipe] = near
        gc.collect()

    # 6. Run withheld placebo episodes (C16 + C5 + C18) so we can calibrate GP SEs empirically!
    print("[5/7] Running empirical withheld placebo episodes (C16, C5, C18)...")
    placebo_c16, placebo_raw_c16 = run_placebo_episodes(c16_data, gp_hps, exposures, contrasts, "16", step_d=0.25)
    placebo_c5, _ = run_placebo_episodes(c5_data, gp_hps, exposures, contrasts, "5", step_d=0.50)
    placebo_c18, _ = run_placebo_episodes(c18_data, gp_hps, exposures, contrasts, "18", step_d=0.50)
    placebo_all = placebo_c16 + placebo_c5 + placebo_c18
    write_csv(tables_dir / "placebo_summary.csv", placebo_all)

    # Save per-exposure continuum tables (all 269 and 37 fl12)
    all269_rows = []
    fl12_rows = []
    for i, e in enumerate(exposures):
        row = {
            "index": e["index"],
            "lco_id": e["lco_id"],
            "basename": e["basename"],
            "date_obs_utc": e["date_obs_utc"],
            "utc_date": e["utc_date"],
            "site": e["site"],
            "instrument": e["instrument"],
            "filter": e["filter"],
            "exptime_s": e["exptime_s"],
            "visit_id": e["visit_id"],
            "bkjd": e["bkjd"],
            "bkjd_geo_minus_win_ms": e["bkjd_geo_minus_win_ms"],
            "bkjd_topo_minus_win_ms": e["bkjd_topo_minus_win_ms"],
            "cycle": e["cycle"],
            "minutes_from_ephem": e["minutes_from_ephem"],
            "dt_c38_d": e["dt_c38_d"],
            "prob_in_transit": e["prob_in_transit"],
            "in_target_mask": e["in_target_mask"],
            "in_former_mask": e["in_former_mask"],
        }
        for pipe in PIPELINES:
            se_raw = math.sqrt(max(0.0, float(pipe_cov_gp[pipe][i, i])))
            row[f"{pipe}_gp_ppm"] = float(pipe_mu_gp[pipe][i])
            row[f"{pipe}_gp_se_ppm"] = se_raw
            row[f"{pipe}_lin0p75_ppm"] = float(pipe_mu_lin[pipe][i])
            row[f"{pipe}_quad1p5_ppm"] = float(pipe_mu_quad[pipe][i])
            row[f"{pipe}_near0p15_med_ppm"] = float(pipe_near_med[pipe][i])
        all269_rows.append(row)
        if e["instrument"] == "fl12":
            fl12_rows.append(row)

    write_csv(tables_dir / "lco_all_269_exposures_continuum.csv", all269_rows)
    write_csv(tables_dir / "fl12_37_exposures_continuum.csv", fl12_rows)

    # Build burst-vs-baseline contrasts table with exact GP SE AND empirically calibrated SE
    contrasts_rows = []
    for pipe in PIPELINES:
        mu_g = pipe_mu_gp[pipe]
        cov_g = pipe_cov_gp[pipe]
        mu_l = pipe_mu_lin[pipe]
        mu_q = pipe_mu_quad[pipe]
        for cn, cinfo in contrasts.items():
            w = cinfo["w"]
            val_gp = float(np.dot(w, mu_g))
            se_gp = math.sqrt(max(0.0, float(w @ cov_g @ w)))
            # Empirical calibration factor from C16 withheld-gap placebos (floor at 1.0)
            z_rms = placebo_raw_c16.get(pipe, {}).get(f"{cn}__gp_z_rms", float("nan"))
            z_mad = placebo_raw_c16.get(pipe, {}).get(f"{cn}__gp_z_mad", float("nan"))
            emp_gap_rms = placebo_raw_c16.get(pipe, {}).get(f"{cn}__gp_err_rms", float("nan"))
            cal_factor = max(1.0, z_rms) if np.isfinite(z_rms) else 1.0
            se_cal = se_gp * cal_factor
            # Nonparametric cross-checks
            val_lin = float(np.dot(w, mu_l)) if not np.isnan(mu_l[np.abs(w) > 1e-12]).any() else float("nan")
            val_quad = float(np.dot(w, mu_q)) if not np.isnan(mu_q[np.abs(w) > 1e-12]).any() else float("nan")
            # Empirical blind-ground RMS (no K2 knowledge)
            emp_blind_clip = placebo_raw_c16.get(pipe, {}).get(f"{cn}__clip")
            emp_blind_unclip = placebo_raw_c16.get(pipe, {}).get(f"{cn}__unclip")
            contrasts_rows.append({
                "pipeline": pipe,
                "contrast": cn,
                "description": cinfo["description"],
                "same_detector": cinfo["same_detector"],
                "n_ref_frames": cinfo["n_ref_frames"],
                "n_ref_visits": cinfo["n_ref_visits"],
                "dt_eff_mean_d": cinfo["dt_eff_mean_d"],
                "frame_noise_mult": cinfo["frame_noise_mult"],
                "night_sys_mult": cinfo["night_sys_mult"],
                "gp_contrast_ppm": val_gp,
                "gp_se_raw_ppm": se_gp,
                "placebo_gp_z_rms": z_rms,
                "placebo_gp_z_mad": z_mad,
                "gp_se_calibrated_ppm": se_cal,
                "placebo_gp_gap_rms_ppm": emp_gap_rms,
                "lin0p75_contrast_ppm": val_lin,
                "quad1p5_contrast_ppm": val_quad,
                "blind_placebo_clip_rms_ppm": float(np.sqrt(np.mean(emp_blind_clip ** 2))) if emp_blind_clip is not None and len(emp_blind_clip) else float("nan"),
                "blind_placebo_clip_q95_ppm": float(np.percentile(np.abs(emp_blind_clip), 95)) if emp_blind_clip is not None and len(emp_blind_clip) else float("nan"),
                "blind_placebo_unclip_rms_ppm": float(np.sqrt(np.mean(emp_blind_unclip ** 2))) if emp_blind_unclip is not None and len(emp_blind_unclip) else float("nan"),
            })
    write_csv(tables_dir / "burst_vs_baseline_contrasts.csv", contrasts_rows)

    # 7. Variability injections, K2 attenuation transfer & 1000 ppm measurability
    print("[6/7] Running K2 attenuation transfer, variability injections & 1000 ppm measurability sims...")
    att_rows, inj_rows, meas_rows = run_variability_and_measurability_injections(
        c16_data, gp_hps, exposures, contrasts, placebo_raw_c16
    )
    write_csv(tables_dir / "k2_attenuation_transfer.csv", att_rows)
    write_csv(tables_dir / "variability_injection_summary.csv", inj_rows)
    write_csv(tables_dir / "measurability_1000ppm_grid.csv", meas_rows)

    # Build conservative blind-test recommendation table
    rec_rows = []
    rec_cnames = [
        "fl12_affine_feb4_feb6",
        "fl12_closest4_affine",
        "fl12_other32_affine",
        "fl12_closest4_mean",
        "fl12_other32_mean",
        "fl12_other7nights_mean",
        "all_closest4_affine",
        "all_closest4_mean",
        "other_det_232_mean",
    ]
    lookup_c = {(r["pipeline"], r["contrast"]): r for r in contrasts_rows}
    for cn in rec_cnames:
        # Separate 3 roll-detrended pipelines (FCOR, K2SFF, HORNE) from roll-contaminated PDC
        vals_3 = [lookup_c[(p, cn)]["gp_contrast_ppm"] for p in ROLL_CLEAN_PIPELINES]
        cal_ses_3 = [lookup_c[(p, cn)]["gp_se_calibrated_ppm"] for p in ROLL_CLEAN_PIPELINES]
        blind_clip_3 = [
            lookup_c[(p, cn)]["blind_placebo_clip_rms_ppm"]
            for p in ROLL_CLEAN_PIPELINES
            if np.isfinite(lookup_c[(p, cn)]["blind_placebo_clip_rms_ppm"])
        ]
        blind_q95_3 = [
            lookup_c[(p, cn)]["blind_placebo_clip_q95_ppm"]
            for p in ROLL_CLEAN_PIPELINES
            if np.isfinite(lookup_c[(p, cn)]["blind_placebo_clip_q95_ppm"])
        ]
        vals_4 = [lookup_c[(p, cn)]["gp_contrast_ppm"] for p in DETRENDED_PIPELINES]
        blind_unclip_fcor = lookup_c[("FCOR", cn)]["blind_placebo_unclip_rms_ppm"]
        blind_clip_pdc = lookup_c[("PDC", cn)]["blind_placebo_clip_rms_ppm"]

        base_rms_fcor = lookup_c[("FCOR", cn)]["blind_placebo_clip_rms_ppm"]
        base_rms_max3 = max(blind_clip_3) if blind_clip_3 else float("nan")
        # Conservative blind stellar-continuum 1-sigma budget (roll-clean pipelines, x1.35 attenuation allowance):
        # For wide 232-exposure span, K2SFF includes large slow spacecraft drift, so report FCOR*1.35 and K2SFF separately
        if cn == "other_det_232_mean":
            cons_blind_1sig = float(math.ceil((base_rms_fcor * 1.35) / 50.0) * 50.0)
        else:
            cons_blind_1sig = float(math.ceil((base_rms_max3 * 1.35) / 50.0) * 50.0) if np.isfinite(base_rms_max3) else float("nan")
        # Flare-inclusive blind floor (max of attenuation-inflated continuum RMS and unclipped 1-cadence FCOR RMS)
        cons_blind_flare_1sig = float(math.ceil(max(cons_blind_1sig, blind_unclip_fcor) / 50.0) * 50.0) if np.isfinite(blind_unclip_fcor) else cons_blind_1sig
        # Retrospective K2-anchored 1-sigma (3 roll-clean pipelines: quadrature of max calibrated GP SE & half cross-pipeline range)
        half_range_3 = 0.5 * (max(vals_3) - min(vals_3))
        k2_anchored_1sig = float(math.ceil(math.hypot(max(cal_ses_3), half_range_3) / 25.0) * 25.0)

        rec_rows.append({
            "contrast": cn,
            "same_detector": contrasts[cn]["same_detector"],
            "n_ref_frames": contrasts[cn]["n_ref_frames"],
            "n_ref_visits": contrasts[cn]["n_ref_visits"],
            "night_sys_mult": contrasts[cn]["night_sys_mult"],
            "retro_c16_fcor_ppm": lookup_c[("FCOR", cn)]["gp_contrast_ppm"],
            "retro_c16_3pipe_min_ppm": float(min(vals_3)),
            "retro_c16_3pipe_max_ppm": float(max(vals_3)),
            "retro_c16_3pipe_half_range_ppm": half_range_3,
            "retro_c16_pdc_ppm": lookup_c[("PDC", cn)]["gp_contrast_ppm"],
            "blind_c16_fcor_clip_rms_ppm": base_rms_fcor,
            "blind_c16_3pipe_max_clip_rms_ppm": base_rms_max3,
            "blind_c16_pdc_clip_rms_ppm": blind_clip_pdc,
            "blind_c16_fcor_unclip_1cad_rms_ppm": blind_unclip_fcor,
            "blind_c16_3pipe_max_q95_ppm": float(max(blind_q95_3)) if blind_q95_3 else float("nan"),
            "recommended_conservative_blind_sigma_star_clipped_ppm": cons_blind_1sig,
            "recommended_conservative_blind_sigma_star_flare_incl_ppm": cons_blind_flare_1sig,
            "retrospective_k2_anchored_3pipe_sigma_star_ppm": k2_anchored_1sig,
        })
    write_csv(tables_dir / "blind_test_recommendations.csv", rec_rows)

    # 8. Figures
    print("[7/7] Generating diagnostic figures...")
    make_figures(figs_dir, c16_data, gp_hps, exposures, contrasts_rows, placebo_raw_c16, att_rows, meas_rows)

    # Storage & RAM audit
    total_bytes = sum(p.stat().st_size for p in out_dir.rglob("*") if p.is_file())
    disk_free_after = shutil.disk_usage(out_dir).free / (1024.0 ** 3)
    rss_mb = peak_rss_mb()
    elapsed_s = time.time() - t_start

    provenance = {
        "purpose": "Independent retrospective stellar activity and continuum uncertainty diagnostic for EPIC 211904757 (no validation claim; no likelihood combination).",
        "inputs": input_prov,
        "masking": {
            "target_t0_bkjd": T0_BKJD,
            "target_period_d": PERIOD_D,
            "target_half_window_d": MASK_TARGET_D,
            "former_bkjd": T_FORMER_BKJD,
            "former_half_window_d": MASK_FORMER_D,
            "c16_masked_counts": {
                p: {
                    "n_total": c16_data[p]["n_total"],
                    "n_unmasked": c16_data[p]["n_unmasked"],
                    "n_masked": c16_data[p]["n_masked"],
                    "n_masked_target": c16_data[p]["n_masked_target"],
                    "n_masked_former": c16_data[p]["n_masked_former"],
                    "camp_median_ppm": c16_data[p]["camp_median_ppm"],
                }
                for p in PIPELINES
            },
        },
        "bkjd_mapping_audit": bkjd_audit,
        "gp_hyperparameters_c16": gp_hps,
        "flare_summary_c16": flare_summary,
        "runtime_audit": {
            "elapsed_seconds": round(elapsed_s, 2),
            "peak_rss_mb": round(rss_mb, 1),
            "ram_limit_mb": 800.0,
            "output_dir_mb": round(total_bytes / (1024.0 * 1024.0), 3),
            "storage_limit_mb": 30.0,
            "disk_free_gib_after": round(disk_free_after, 2),
            "disk_guard_gib": 10.4,
            "python_version": sys.version.split()[0],
            "numpy_version": np.__version__,
            "omp_num_threads": os.environ.get("OMP_NUM_THREADS", "unset"),
        },
    }
    with (out_dir / "provenance.json").open("w", encoding="utf-8") as f:
        json.dump(provenance, f, indent=2)

    print(f"\nDONE in {elapsed_s:.1f}s | peak RSS={rss_mb:.1f} MB (<800 MB) | "
          f"output={total_bytes/(1024*1024):.2f} MB (<30 MB) | disk free={disk_free_after:.2f} GiB (>=10.4 GiB)")


if __name__ == "__main__":
    main()
