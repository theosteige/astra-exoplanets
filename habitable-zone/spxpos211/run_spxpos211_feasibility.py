#!/usr/bin/env python3
"""Portable Offline SPHEREx DR1 Level 2 Static Astrometry Feasibility & Calibration Pipeline
for EPIC 211904757 (Strictly Control-Only Pre-Unblinding Design, SHA-256 Lock & Power Ceiling).

Scope & Hard Guardrails:
- Static wavelength-dependent centroid positions & astrometry ONLY (zero variability,
  transit epochs, light curves, or RVs).
- Strictly offline, zero network calls, zero git/agents/posting, writes ONLY inside ./spxpos211/.
- STRICT BLINDING GUARD: NEVER opens ./spxl2/data/target_cutouts.npz or target_fetch_manifest.json.
  Evaluates the pre-registered quantitative feasibility gate strictly on non-target controls
  (20 Cohort A same-field stars + 5 Cohort B low-|beta| matched twins & dM6 = 5,584 stamps)
  and halts before unblinding if the power ceiling fails the feasibility threshold.
- Single numerical worker, peak RSS <= 0.8 GiB, retained ./spxpos211 <= 28 MB, free disk >= 11.9 GiB.

Usage (from workspace root):
  source env.sh && python3 -B spxpos211/run_spxpos211_feasibility.py [--from-scratch]
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import math
import os
import resource
import shutil
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from scipy import stats
from scipy.interpolate import RectBivariateSpline

# Resolve repo root cleanly (portable: zero hardcoded absolute paths)
SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent
OUT_DIR = SCRIPT_DIR
RES_DIR = OUT_DIR / "results"
FIG_DIR = OUT_DIR / "figures"

# Pre-registered resource & blinding guardrails
MIN_FREE_GIB = 11.9
MAX_RETAINED_MB = 28.0
FORBIDDEN_TARGET_FILES = {
    "target_cutouts.npz",
    "target_fetch_manifest.json",
}

# Pre-registered feasibility gate (frozen BEFORE any target inspection):
# To justify unblinding EPIC 211904757 SPHEREx L2 cutout positions in the WISE/UKIRT-weak
# regime (rho = 0.10-0.60", dK = 3-5, dG = 5-8; e.g., M2 = 0.075-0.085 M_sun), calibrated
# control-only SPHEREx astrometry must meet AT LEAST ONE of:
#   Gate A (Standalone Power): Empirical optimal 6-band absolute OR cross-channel 3-sigma
#           detection power >= 50% anywhere in rho <= 0.60", dK >= 3.5 (M2 <= 0.083 M_sun); OR
#   Gate B (Incremental Leverage over WISE L1b): Calibrated SPHEREx Fisher information in
#           red bands (D4-D6) or 6-band matched filter improves WISE L1b's (4.81, 9.16) mas
#           precision by >= 25% (i.e. >= 56% added Fisher info) in the rho <= 0.60", dK >= 3.5 zone; OR
#   Gate C (Cross-Channel Chromatic Power): Empirical optimal 6-band cross-channel (independent
#           of Gaia absolute frame) reaches >= 25% 3-sigma power anywhere in rho <= 0.60", dK >= 3.0.
FEASIBILITY_GATE = {
    "target_regime": {
        "rho_arcsec": [0.10, 0.60],
        "delta_K_mag": [3.0, 5.0],
        "delta_G_mag": [5.0, 8.0],
        "physical_masses_5gyr_msun": [0.074, 0.075, 0.076, 0.078, 0.080, 0.085, 0.090],
    },
    "gate_A_standalone_p3s_min_in_dK_ge_3p5": 0.50,
    "gate_B_min_wise_sigma_improvement_frac": 0.25,
    "gate_C_cross_channel_p3s_min_in_dK_ge_3p0": 0.25,
    "policy_on_fail": "STOP_PRE_UNBLINDING_KEEP_TARGET_BLINDED",
}

PHOT_MASK_NAMES = (
    "SUR_ERROR", "NONFUNC", "MISSING_DATA", "HOT", "COLD", "NONLINEAR",
    "PERSIST", "BLOOM", "SNOWBALL", "HALO", "SATELLITE_HALO", "TRANSIENT",
    "DICHROIC", "STREAK", "OVERFLOW",
)
BKG_EXTRA_MASK_NAMES = ("SOURCE", "OUTLIER")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def mad(v: np.ndarray) -> float:
    a = np.asarray(v, dtype=np.float64)
    a = a[np.isfinite(a)]
    if len(a) == 0:
        return float("nan")
    return 1.4826 * float(np.median(np.abs(a - np.median(a))))


def assert_guardrails(path_to_read: Optional[Path] = None) -> Tuple[float, float]:
    if path_to_read is not None and path_to_read.name in FORBIDDEN_TARGET_FILES:
        raise RuntimeError(f"BLINDING VIOLATION: attempted read of forbidden target file {path_to_read}")
    free_gib = shutil.disk_usage(REPO_ROOT).free / (1024.0 ** 3)
    if free_gib < MIN_FREE_GIB:
        raise RuntimeError(f"Free disk {free_gib:.3f} GiB < {MIN_FREE_GIB} GiB floor")
    used_bytes = 0
    if OUT_DIR.is_dir():
        for root, _, files in os.walk(OUT_DIR):
            for fn in files:
                p = Path(root) / fn
                if p.is_file():
                    used_bytes += p.stat().st_size
    used_mb = used_bytes / 1.0e6
    if used_mb > MAX_RETAINED_MB:
        raise RuntimeError(f"Retained size {used_mb:.2f} MB > {MAX_RETAINED_MB} MB cap")
    return free_gib, used_mb


class AstromEPSFLibrary:
    """Self-contained SPHEREx DR1 5x oversampled ePSF evaluator with exact spline derivatives."""

    def __init__(self, cal_npz_path: Path):
        assert_guardrails(cal_npz_path)
        cal = np.load(cal_npz_path, allow_pickle=True)
        self.flag_bit_names: Dict[str, int] = json.loads(str(cal["flag_bit_names_json"]))
        self.phot_bits = 0
        for name in PHOT_MASK_NAMES:
            if name in self.flag_bit_names:
                self.phot_bits |= (1 << int(self.flag_bit_names[name]))
        self.bkg_bits = self.phot_bits
        for name in BKG_EXTRA_MASK_NAMES:
            if name in self.flag_bit_names:
                self.bkg_bits |= (1 << int(self.flag_bit_names[name]))

        self._zones: Dict[int, Dict[str, np.ndarray]] = {}
        self._splines: Dict[Tuple[int, int], Tuple[RectBivariateSpline, float, float]] = {}
        for det in range(1, 7):
            ovs = cal[f"d{det}_epsf_ovs"]
            self._zones[det] = {
                "xctr": np.asarray(cal[f"d{det}_epsf_xctr"], dtype=np.float64),
                "yctr": np.asarray(cal[f"d{det}_epsf_yctr"], dtype=np.float64),
                "neff": np.asarray(cal[f"d{det}_epsf_neff"], dtype=np.float64),
                "arr": np.asarray(cal[f"d{det}_epsf_arr"], dtype=np.float64),
                "ovs_y": int(ovs[0]),
                "ovs_x": int(ovs[1]),
            }

    def nearest_zone(self, det: int, x_orig: float, y_orig: float) -> int:
        z = self._zones[det]
        return int(np.argmin((x_orig - z["xctr"]) ** 2 + (y_orig - z["yctr"]) ** 2))

    def _get_spline(self, det: int, zone: int) -> Tuple[RectBivariateSpline, float, float]:
        key = (det, zone)
        if key not in self._splines:
            z = self._zones[det]
            arr = z["arr"][zone]
            ny_o, nx_o = arr.shape
            ovs_y, ovs_x = z["ovs_y"], z["ovs_x"]
            half_y = 0.5 * (ny_o - 1) / ovs_y
            half_x = 0.5 * (nx_o - 1) / ovs_x
            ys = (np.arange(ny_o, dtype=np.float64) - 0.5 * (ny_o - 1)) / ovs_y
            xs = (np.arange(nx_o, dtype=np.float64) - 0.5 * (nx_o - 1)) / ovs_x
            self._splines[key] = (RectBivariateSpline(ys, xs, arr, kx=3, ky=3), half_y, half_x)
        return self._splines[key]

    def render_with_derivs(
        self, det: int, x_orig: float, y_orig: float, x_cut: float, y_cut: float, ny: int = 15, nx: int = 15
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray, float]:
        zone = self.nearest_zone(det, x_orig, y_orig)
        spl, half_y, half_x = self._get_spline(det, zone)
        neff = float(self._zones[det]["neff"][zone])

        ix0, iy0 = int(round(x_cut)), int(round(y_cut))
        gx = np.arange(ix0 - 5, ix0 + 6, dtype=np.float64) - x_cut
        gy = np.arange(iy0 - 5, iy0 + 6, dtype=np.float64) - y_cut
        gxv, gyv = gx[np.abs(gx) <= half_x], gy[np.abs(gy) <= half_y]
        f0 = spl(gyv, gxv, grid=True)
        norm = float(np.sum(f0))
        if not np.isfinite(norm) or norm <= 0:
            norm = 1.0
        dnorm_dxc = -float(np.sum(spl(gyv, gxv, dx=0, dy=1, grid=True)))
        dnorm_dyc = -float(np.sum(spl(gyv, gxv, dx=1, dy=0, grid=True)))

        dx = np.arange(nx, dtype=np.float64) - x_cut
        dy = np.arange(ny, dtype=np.float64) - y_cut
        sx, sy = np.abs(dx) <= half_x, np.abs(dy) <= half_y
        stamp = np.zeros((ny, nx), dtype=np.float64)
        dpx = np.zeros((ny, nx), dtype=np.float64)
        dpy = np.zeros((ny, nx), dtype=np.float64)
        if np.any(sy) and np.any(sx):
            sub0 = spl(dy[sy], dx[sx], grid=True)
            sub_dy = spl(dy[sy], dx[sx], dx=1, dy=0, grid=True)
            sub_dx = spl(dy[sy], dx[sx], dx=0, dy=1, grid=True)
            inv_n = 1.0 / norm
            inv_n2 = inv_n * inv_n
            stamp[np.ix_(sy, sx)] = sub0 * inv_n
            dpx[np.ix_(sy, sx)] = (-sub_dx * norm - sub0 * dnorm_dxc) * inv_n2
            dpy[np.ix_(sy, sx)] = (-sub_dy * norm - sub0 * dnorm_dyc) * inv_n2
        return stamp, dpx, dpy, neff


def fit_epsf_centroid_single(
    epsf: AstromEPSFLibrary,
    det: int,
    x_orig: float,
    y_orig: float,
    x_init: float,
    y_init: float,
    image: np.ndarray,
    variance: np.ndarray,
    flags: np.ndarray,
    pix_area_sr: float,
    r_fit: float = 4.5,
    r_bkg_in: float = 4.0,
    r_bkg_out: float = 7.2,
    min_psf_cov: float = 0.75,
    max_iter: int = 12,
    max_shift_pix: float = 1.2,
) -> Dict[str, Any]:
    ny, nx = image.shape
    data = np.asarray(image, dtype=np.float64)
    var = np.asarray(variance, dtype=np.float64)
    flg = np.asarray(flags, dtype=np.int32)
    yy, xx = np.mgrid[0:ny, 0:nx]
    rr = np.hypot(xx - x_init, yy - y_init)

    good_base = np.isfinite(data) & np.isfinite(var) & (var > 0) & ((flg & epsf.phot_bits) == 0)
    in_core = rr <= r_fit
    in_sky = (rr >= r_bkg_in) & (rr <= r_bkg_out) & ((flg & epsf.bkg_bits) == 0)
    fit_mask = good_base & (in_core | in_sky)

    sky_only = good_base & in_sky & (rr >= 3.8)
    if np.sum(sky_only) >= 8:
        sv = data[sky_only]
        smed = float(np.median(sv))
        smad = 1.4826 * float(np.median(np.abs(sv - smed)))
        if smad > 0:
            fit_mask = fit_mask & (~(sky_only & (np.abs(data - smed) > 4.5 * smad)))

    core3 = (np.abs(xx - round(x_init)) <= 1) & (np.abs(yy - round(y_init)) <= 1)
    nonlin_bit = 1 << int(epsf.flag_bit_names.get("NONLINEAR", 15))
    overfl_bit = 1 << int(epsf.flag_bit_names.get("OVERFLOW", 1))
    has_nonlin_core = bool(np.any((flg[core3] & nonlin_bit) != 0))
    has_overfl_core = bool(np.any((flg[core3] & overfl_bit) != 0))

    n_pix = int(np.sum(fit_mask))
    if n_pix < 12:
        return {"ok": False}
    y_vec = data[fit_mask]
    w_vec = 1.0 / var[fit_mask]

    xc, yc = float(x_init), float(y_init)
    P, dPx, dPy, _ = epsf.render_with_derivs(det, x_orig, y_orig, xc, yc, ny, nx)
    psf_cov = float(np.sum(np.maximum(P[fit_mask], 0.0)))
    if psf_cov < min_psf_cov:
        return {"ok": False}

    pv = P[fit_mask]
    a00 = float(np.sum(w_vec * pv * pv))
    a01 = float(np.sum(w_vec * pv))
    a11 = float(np.sum(w_vec))
    dm = a00 * a11 - a01 * a01
    if dm <= 0:
        return {"ok": False}
    b0, b1 = float(np.sum(w_vec * pv * y_vec)), float(np.sum(w_vec * y_vec))
    F = (a11 * b0 - a01 * b1) / dm
    B = (-a01 * b0 + a00 * b1) / dm
    if not np.isfinite(F) or F <= 0:
        return {"ok": False}

    J0 = np.column_stack([F * dPx[fit_mask], F * dPy[fit_mask], pv, np.ones(n_pix)])
    try:
        cov0 = np.linalg.inv((J0 * w_vec[:, None]).T @ J0)
        crlb_x0 = math.sqrt(max(float(cov0[0, 0]), 0.0))
        crlb_y0 = math.sqrt(max(float(cov0[1, 1]), 0.0))
    except np.linalg.LinAlgError:
        crlb_x0, crlb_y0 = float("nan"), float("nan")

    lam = 1e-4
    chi2_curr = float(np.sum(w_vec * (y_vec - (F * pv + B)) ** 2))
    converged = False
    for _ in range(max_iter):
        r = y_vec - (F * P[fit_mask] + B)
        J = np.column_stack([F * dPx[fit_mask], F * dPy[fit_mask], P[fit_mask], np.ones(n_pix)])
        Jw = J * w_vec[:, None]
        H = Jw.T @ J
        g = Jw.T @ r
        try:
            step = np.linalg.solve(H + lam * np.diag(np.maximum(np.diag(H), 1e-12)), g)
        except np.linalg.LinAlgError:
            break
        dp = math.hypot(float(step[0]), float(step[1]))
        if dp > 0.35:
            sc = 0.35 / dp
            step[0] *= sc
            step[1] *= sc
        xc_n, yc_n = xc + float(step[0]), yc + float(step[1])
        F_n, B_n = F + float(step[2]), B + float(step[3])
        if math.hypot(xc_n - x_init, yc_n - y_init) > max_shift_pix or F_n <= 0:
            lam *= 10.0
            if lam > 1e6:
                break
            continue
        Pn, dPxn, dPyn, _ = epsf.render_with_derivs(det, x_orig, y_orig, xc_n, yc_n, ny, nx)
        chi2_n = float(np.sum(w_vec * (y_vec - (F_n * Pn[fit_mask] + B_n)) ** 2))
        if chi2_n <= chi2_curr + 1e-9:
            xc, yc, F, B = xc_n, yc_n, F_n, B_n
            P, dPx, dPy = Pn, dPxn, dPyn
            chi2_curr = chi2_n
            lam = max(lam * 0.3, 1e-7)
            if dp < 1e-5:
                converged = True
                break
        else:
            lam *= 5.0
            if lam > 1e6:
                break

    J = np.column_stack([F * dPx[fit_mask], F * dPy[fit_mask], P[fit_mask], np.ones(n_pix)])
    try:
        cov = np.linalg.inv((J * w_vec[:, None]).T @ J)
        sig_x = math.sqrt(max(float(cov[0, 0]), 0.0))
        sig_y = math.sqrt(max(float(cov[1, 1]), 0.0))
        sig_f = math.sqrt(max(float(cov[2, 2]), 0.0))
    except np.linalg.LinAlgError:
        return {"ok": False}

    q_mask = good_base & (rr <= 2.5)
    if np.sum(q_mask) >= 4:
        mod = F * P + B
        fq = float(np.mean(np.abs(data[q_mask] - mod[q_mask]) / np.sqrt(var[q_mask])))
        chi2_red_core = float(np.mean(((data[q_mask] - mod[q_mask]) ** 2) / var[q_mask]))
    else:
        fq, chi2_red_core = float("nan"), float("nan")

    mjy_conv = pix_area_sr * 1.0e9
    peak_val = float(np.nanmax(data[core3])) if np.any(np.isfinite(data[core3])) else float("nan")
    return {
        "ok": True,
        "converged": converged,
        "dx_pix": float(xc - x_init),
        "dy_pix": float(yc - y_init),
        "sig_x_pix": sig_x,
        "sig_y_pix": sig_y,
        "crlb_x0_pix": crlb_x0,
        "crlb_y0_pix": crlb_y0,
        "flux_mjy": float(F * mjy_conv),
        "snr_flux": float(F / max(sig_f, 1e-12)),
        "bkg_mjysr": float(B),
        "fit_quality": fq,
        "chi2_red_core": chi2_red_core,
        "psf_cov": psf_cov,
        "peak_mjysr": peak_val,
        "has_nonlin_core": has_nonlin_core,
        "has_overfl_core": has_overfl_core,
        "n_pix": n_pix,
    }


def fit_joint_2src_centroid(
    epsf: AstromEPSFLibrary,
    det: int,
    x_orig: float,
    y_orig: float,
    x1_init: float,
    y1_init: float,
    x2_fix: float,
    y2_fix: float,
    image: np.ndarray,
    variance: np.ndarray,
    flags: np.ndarray,
    pix_area_sr: float,
    f2_prior_mjy: float,
    mode: str = "joint_2src_fixedsed",
    f2_prior_frac_err: float = 0.15,
    r_fit: float = 4.5,
    max_iter: int = 12,
) -> Dict[str, Any]:
    if mode == "uncorrected_1src":
        return fit_epsf_centroid_single(
            epsf, det, x_orig, y_orig, x1_init, y1_init, image, variance, flags, pix_area_sr, r_fit=r_fit
        )
    ny, nx = image.shape
    mjy_conv = pix_area_sr * 1.0e9
    P2, _, _, _ = epsf.render_with_derivs(det, x_orig, y_orig, x2_fix, y2_fix, ny, nx)
    f2_surf_pr = float(f2_prior_mjy) / mjy_conv
    if mode == "joint_2src_fixedsed":
        img_sub = np.asarray(image, dtype=np.float64) - f2_surf_pr * P2
        return fit_epsf_centroid_single(
            epsf, det, x_orig, y_orig, x1_init, y1_init, img_sub, variance, flags, pix_area_sr, r_fit=r_fit
        )

    data = np.asarray(image, dtype=np.float64)
    var = np.asarray(variance, dtype=np.float64)
    flg = np.asarray(flags, dtype=np.int32)
    yy, xx = np.mgrid[0:ny, 0:nx]
    rr1 = np.hypot(xx - x1_init, yy - y1_init)
    rr2 = np.hypot(xx - x2_fix, yy - y2_fix)
    good_base = np.isfinite(data) & np.isfinite(var) & (var > 0) & ((flg & epsf.phot_bits) == 0)
    in_core = (rr1 <= r_fit) | (rr2 <= 3.5)
    in_sky = (rr1 >= 4.0) & (rr2 >= 3.5) & (rr1 <= 7.2) & ((flg & epsf.bkg_bits) == 0)
    fit_mask = good_base & (in_core | in_sky)
    sky_only = good_base & in_sky & (rr1 >= 4.0) & (rr2 >= 3.8)
    if np.sum(sky_only) >= 8:
        sv = data[sky_only]
        smed = float(np.median(sv))
        smad = 1.4826 * float(np.median(np.abs(sv - smed)))
        if smad > 0:
            fit_mask = fit_mask & (~(sky_only & (np.abs(data - smed) > 4.5 * smad)))

    n_pix = int(np.sum(fit_mask))
    if n_pix < 14:
        return {"ok": False}
    y_vec, w_vec, p2v = data[fit_mask], 1.0 / var[fit_mask], P2[fit_mask]
    xc, yc = float(x1_init), float(y1_init)
    P1, dPx, dPy, _ = epsf.render_with_derivs(det, x_orig, y_orig, xc, yc, ny, nx)
    if float(np.sum(np.maximum(P1[fit_mask], 0.0))) < 0.75:
        return {"ok": False}

    A0 = np.column_stack([P1[fit_mask], p2v, np.ones(n_pix)])
    M0 = (A0 * w_vec[:, None]).T @ A0
    rhs0 = (A0 * w_vec[:, None]).T @ y_vec
    prec_f2 = 0.0
    if mode == "joint_2src_sedprior":
        sig_f2 = max(abs(f2_surf_pr) * f2_prior_frac_err, 1e-6)
        prec_f2 = 1.0 / (sig_f2 ** 2)
        M0[1, 1] += prec_f2
        rhs0[1] += prec_f2 * f2_surf_pr
    try:
        th0 = np.linalg.solve(M0, rhs0)
    except np.linalg.LinAlgError:
        return {"ok": False}
    F1, F2, B = float(th0[0]), float(th0[1]), float(th0[2])
    if F1 <= 0:
        return {"ok": False}

    def obj(p1m, f1, f2, b):
        c = float(np.sum(w_vec * (y_vec - (f1 * p1m + f2 * p2v + b)) ** 2))
        if prec_f2 > 0:
            c += prec_f2 * (f2 - f2_surf_pr) ** 2
        return c

    chi2_curr = obj(P1[fit_mask], F1, F2, B)
    lam = 1e-4
    for _ in range(max_iter):
        r = y_vec - (F1 * P1[fit_mask] + F2 * p2v + B)
        J = np.column_stack([F1 * dPx[fit_mask], F1 * dPy[fit_mask], P1[fit_mask], p2v, np.ones(n_pix)])
        Jw = J * w_vec[:, None]
        H, g = Jw.T @ J, Jw.T @ r
        if prec_f2 > 0:
            H[3, 3] += prec_f2
            g[3] += prec_f2 * (f2_surf_pr - F2)
        try:
            step = np.linalg.solve(H + lam * np.diag(np.maximum(np.diag(H), 1e-12)), g)
        except np.linalg.LinAlgError:
            break
        dp = math.hypot(float(step[0]), float(step[1]))
        if dp > 0.35:
            sc = 0.35 / dp
            step[0] *= sc
            step[1] *= sc
        xc_n, yc_n = xc + float(step[0]), yc + float(step[1])
        F1_n, F2_n, B_n = F1 + float(step[2]), F2 + float(step[3]), B + float(step[4])
        if math.hypot(xc_n - x1_init, yc_n - y1_init) > 1.2 or F1_n <= 0:
            lam *= 10.0
            if lam > 1e6:
                break
            continue
        Pn, dPxn, dPyn, _ = epsf.render_with_derivs(det, x_orig, y_orig, xc_n, yc_n, ny, nx)
        c_new = obj(Pn[fit_mask], F1_n, F2_n, B_n)
        if c_new <= chi2_curr + 1e-9:
            xc, yc, F1, F2, B = xc_n, yc_n, F1_n, F2_n, B_n
            P1, dPx, dPy = Pn, dPxn, dPyn
            chi2_curr = c_new
            lam = max(lam * 0.3, 1e-7)
            if dp < 1e-5:
                break
        else:
            lam *= 5.0
            if lam > 1e6:
                break

    return {"ok": True, "dx_pix": float(xc - x1_init), "dy_pix": float(yc - y1_init), "flux_mjy": float(F1 * mjy_conv)}


def parallax_offset_mas(ra_deg: np.ndarray, dec_deg: np.ndarray, plx_mas: np.ndarray, mjd: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    mjd_r = np.round(mjd, 2)
    u_mjd, inv = np.unique(mjd_r, return_inverse=True)
    pos = get_body_barycentric("earth", Time(u_mjd, format="mjd", scale="tcb"))
    bx, by, bz = pos.x.to_value("au")[inv], pos.y.to_value("au")[inv], pos.z.to_value("au")[inv]
    ra, dec = np.radians(ra_deg), np.radians(dec_deg)
    dra = plx_mas * (bx * np.sin(ra) - by * np.cos(ra))
    ddec = plx_mas * (bx * np.cos(ra) * np.sin(dec) + by * np.sin(ra) * np.sin(dec) - bz * np.cos(dec))
    return dra, ddec


def design_matrix_m3(df: pd.DataFrame) -> np.ndarray:
    """M3_phase2_sip1: DC + 2-harmonic pixel phase (fx, fy) + linear SIP (xn, yn)."""
    fx = ((df["x_mod1"].values + 0.5) % 1.0) - 0.5
    fy = ((df["y_mod1"].values + 0.5) % 1.0) - 0.5
    xn = (df["x_orig"].values - 1020.0) / 1020.0
    yn = (df["y_orig"].values - 1020.0) / 1020.0
    return np.column_stack([
        np.ones(len(df)),
        np.sin(2 * np.pi * fx), np.cos(2 * np.pi * fx),
        np.sin(4 * np.pi * fx), np.cos(4 * np.pi * fx),
        np.sin(2 * np.pi * fy), np.cos(2 * np.pi * fy),
        np.sin(4 * np.pi * fy), np.cos(4 * np.pi * fy),
        xn, yn,
    ])


def extract_control_centroids(epsf: AstromEPSFLibrary, ctrl: pd.DataFrame, ca, cb) -> Tuple[pd.DataFrame, pd.DataFrame]:
    ca_df = ctrl[ctrl["cohort"] == "cohort_a_same_field"].reset_index(drop=True)
    ra16_a, dec16_a = ca_df["ra_2016"].values, ca_df["dec_2016"].values
    pmra_a, pmdec_a, plx_a = ca_df["pmra_mas_yr"].values, ca_df["pmdec_mas_yr"].values, ca_df["parallax_mas"].values
    uri_idx_a, star_idx_a, det_a, mjd_a = ca["uri_idx"], ca["star_idx"], ca["detector"], ca["mjd_avg"]
    xo_a, yo_a = ca["x_orig"].astype(np.float64), ca["y_orig"].astype(np.float64)

    exp_quad: Dict[int, Tuple[np.ndarray, np.ndarray, float, float]] = {}
    for u in np.unique(uri_idx_a):
        m = uri_idx_a == u
        if m.sum() < 6:
            continue
        si = star_idx_a[m]
        dt_yr = (float(np.median(mjd_a[m])) - 57388.0) / 365.25
        ra_ep = ra16_a[si] + (pmra_a[si] * dt_yr / 3.6e6) / np.cos(np.radians(dec16_a[si]))
        dec_ep = dec16_a[si] + (pmdec_a[si] * dt_yr / 3.6e6)
        ra0, dec0 = float(np.mean(ra_ep)), float(np.mean(dec_ep))
        xi = (ra_ep - ra0) * math.cos(math.radians(dec0)) * 3600.0
        eta = (dec_ep - dec0) * 3600.0
        xm0, ym0 = float(np.mean(xo_a[m])), float(np.mean(yo_a[m]))
        dx0, dy0 = xo_a[m] - xm0, yo_a[m] - ym0
        X = np.column_stack([np.ones(m.sum()), dx0, dy0, dx0 * dx0, dx0 * dy0, dy0 * dy0])
        c_xi, _, _, _ = np.linalg.lstsq(X, xi, rcond=None)
        c_eta, _, _, _ = np.linalg.lstsq(X, eta, rcond=None)
        exp_quad[int(u)] = (c_xi, c_eta, xm0, ym0)

    dra_plx_a, ddec_plx_a = parallax_offset_mas(ra16_a[star_idx_a], dec16_a[star_idx_a], plx_a[star_idx_a], mjd_a)
    rows_a = []
    for i in range(len(det_a)):
        u = int(uri_idx_a[i])
        if u not in exp_quad:
            continue
        res = fit_epsf_centroid_single(
            epsf, int(det_a[i]), float(xo_a[i]), float(yo_a[i]),
            float(ca["x_cut"][i]), float(ca["y_cut"][i]),
            ca["image"][i], ca["variance"][i], ca["flags"][i], float(ca["pix_area_sr"][i]),
        )
        if not res["ok"]:
            continue
        c_xi, c_eta, xm0, ym0 = exp_quad[u]
        dx, dy = float(xo_a[i]) - xm0, float(yo_a[i]) - ym0
        J = np.array([
            [c_xi[1] + 2 * c_xi[3] * dx + c_xi[4] * dy, c_xi[2] + c_xi[4] * dx + 2 * c_xi[5] * dy],
            [c_eta[1] + 2 * c_eta[3] * dx + c_eta[4] * dy, c_eta[2] + c_eta[4] * dx + 2 * c_eta[5] * dy],
        ])
        dsky = (J @ np.array([res["dx_pix"], res["dy_pix"]])) * 1000.0
        cov_sky = (J @ np.diag([res["crlb_x0_pix"] ** 2, res["crlb_y0_pix"] ** 2]) @ J.T) * 1e6
        si = int(star_idx_a[i])
        rows_a.append({
            "cohort": "A", "star_idx": si, "source_id": int(ca_df.loc[si, "source_id"]),
            "role": str(ca_df.loc[si, "role"]), "k_m": float(ca_df.loc[si, "k_m"]),
            "bp_rp": float(ca_df.loc[si, "bp_rp"]), "plx_mas": float(ca_df.loc[si, "parallax_mas"]),
            "uri_idx": u, "det": int(det_a[i]), "chan102": int(ca["chan102"][i]),
            "wave_um": float(ca["wave_um"][i]), "mjd": float(mjd_a[i]),
            "pass_id": 0 if mjd_a[i] < 61050.0 else 1,
            "x_orig": float(xo_a[i]), "y_orig": float(yo_a[i]),
            "x_mod1": float(ca["x_cut"][i] % 1.0), "y_mod1": float(ca["y_cut"][i] % 1.0),
            "dx_pix": res["dx_pix"], "dy_pix": res["dy_pix"],
            "dx_mas": res["dx_pix"] * 6150.0, "dy_mas": res["dy_pix"] * 6150.0,
            "dra_raw_mas": float(dsky[0]), "ddec_raw_mas": float(dsky[1]),
            "dra_mas": float(dsky[0] - dra_plx_a[i]), "ddec_mas": float(dsky[1] - ddec_plx_a[i]),
            "dra_plx_mas": float(dra_plx_a[i]), "ddec_plx_mas": float(ddec_plx_a[i]),
            "crlb_x_mas": res["crlb_x0_pix"] * 6150.0, "crlb_y_mas": res["crlb_y0_pix"] * 6150.0,
            "crlb_ra_mas": math.sqrt(max(float(cov_sky[0, 0]), 0.0)),
            "crlb_dec_mas": math.sqrt(max(float(cov_sky[1, 1]), 0.0)),
            "snr_flux": res["snr_flux"], "flux_mjy": res["flux_mjy"],
            "fit_quality": res["fit_quality"], "chi2_red_core": res["chi2_red_core"],
            "psf_cov": res["psf_cov"], "peak_mjysr": res["peak_mjysr"],
            "has_nonlin_core": res["has_nonlin_core"], "has_overfl_core": res["has_overfl_core"],
            "converged": res["converged"],
        })

    cb_df = ctrl[ctrl["cohort"] == "cohort_b_matched_s211"].reset_index(drop=True)
    rows_b = []
    for i in range(len(cb["detector"])):
        res = fit_epsf_centroid_single(
            epsf, int(cb["detector"][i]), float(cb["x_orig"][i]), float(cb["y_orig"][i]),
            float(cb["x_cut"][i]), float(cb["y_cut"][i]),
            cb["image"][i], cb["variance"][i], cb["flags"][i], float(cb["pix_area_sr"][i]),
        )
        if not res["ok"]:
            continue
        si = int(cb["star_idx"][i])
        rows_b.append({
            "cohort": "B", "star_idx": si, "source_id": int(cb_df.loc[si, "source_id"]),
            "role": str(cb_df.loc[si, "role"]), "k_m": float(cb_df.loc[si, "k_m"]),
            "bp_rp": float(cb_df.loc[si, "bp_rp"]), "plx_mas": float(cb_df.loc[si, "parallax_mas"]),
            "det": int(cb["detector"][i]), "chan102": int(cb["chan102"][i]),
            "wave_um": float(cb["wave_um"][i]), "mjd": float(cb["mjd_avg"][i]),
            "x_orig": float(cb["x_orig"][i]), "y_orig": float(cb["y_orig"][i]),
            "x_mod1": float(cb["x_cut"][i] % 1.0), "y_mod1": float(cb["y_cut"][i] % 1.0),
            "dx_pix": res["dx_pix"], "dy_pix": res["dy_pix"],
            "dx_mas": res["dx_pix"] * 6150.0, "dy_mas": res["dy_pix"] * 6150.0,
            "crlb_x_mas": res["crlb_x0_pix"] * 6150.0, "crlb_y_mas": res["crlb_y0_pix"] * 6150.0,
            "snr_flux": res["snr_flux"], "flux_mjy": res["flux_mjy"],
            "fit_quality": res["fit_quality"], "chi2_red_core": res["chi2_red_core"],
            "psf_cov": res["psf_cov"], "peak_mjysr": res["peak_mjysr"],
            "has_nonlin_core": res["has_nonlin_core"], "has_overfl_core": res["has_overfl_core"],
            "converged": res["converged"],
        })
    return pd.DataFrame(rows_a), pd.DataFrame(rows_b)


def make_figures(
    det_df: pd.DataFrame,
    ga: pd.DataFrame,
    gb: pd.DataFrame,
    st_df: pd.DataFrame,
    inj_df: pd.DataFrame,
    pow_df: pd.DataFrame,
) -> None:
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25})

    # === FIGURE 1: Information Floor, Pixel-Phase Bias, Campaign Residuals & Injections ===
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.8), dpi=160)

    # (a) CRLB vs Empirical Single-Exposure MAD across D1-D6 (Cohort B matched M2-M3 twins)
    ax = axes[0, 0]
    dets = det_df["det"].values
    x = np.arange(len(dets))
    w = 0.26
    ax.bar(x - w, det_df["twin_crlb_1d_mas"], width=w, label="Single-Exp CRLB (Target-Bright M2-M3)", color="#2b6cb0")
    ax.bar(x, det_df["twin_raw_mad_1d_mas"], width=w, label="Empirical Raw MAD (M2-M3 Twins)", color="#dd6b20")
    ax.bar(x + w, det_df["twin_m3_oos_mad_1d_mas"], width=w, label="Empirical M3-Detrended OOS MAD", color="#c53030")
    for i in range(len(dets)):
        ratio = det_df["twin_m3_oos_mad_1d_mas"].iloc[i] / det_df["twin_crlb_1d_mas"].iloc[i]
        ax.text(x[i] + w, max(det_df["twin_m3_oos_mad_1d_mas"].iloc[i], det_df["twin_raw_mad_1d_mas"].iloc[i]) + 7, f"{ratio:.1f}x", ha="center", va="bottom", fontsize=8, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels([f"D{d}\n{det_df['wave_med_um'].iloc[i]:.2f}um" for i, d in enumerate(dets)])
    ax.set_ylabel("Single-Exposure 1D Precision [mas]")
    ax.set_title("(a) Photon CRLB vs Empirical DR1 L2 Floor (3.8x–6.6x Excess in D1–D4)")
    ax.legend(fontsize=7.8, loc="upper left")
    ax.set_ylim(0, 320)

    # (b) Coarse Pixel-Phase Sawtooth Bias (D1, D2, D4, D5)
    ax = axes[0, 1]
    gall = pd.concat([ga[["det", "x_mod1", "dx_mas"]], gb[["det", "x_mod1", "dx_mas"]]], ignore_index=True)
    gall["fx"] = ((gall["x_mod1"] + 0.5) % 1.0) - 0.5
    bins = np.linspace(-0.5, 0.5, 11)
    bc = 0.5 * (bins[:-1] + bins[1:])
    colors = {1: "#1f77b4", 2: "#ff7f0e", 3: "#2ca02c", 4: "#d62728", 5: "#9467bd"}
    for d in [1, 2, 3, 4, 5]:
        s = gall[gall["det"] == d]
        meds = [float(np.median(s["dx_mas"][(s["fx"] >= bins[k]) & (s["fx"] < bins[k+1])])) for k in range(10)]
        ax.plot(bc, meds, marker="o", lw=1.8, ms=4.5, color=colors[d], label=f"D{d} (sin={det_df.loc[det_df['det']==d,'phase_sin2pi_x_mas'].iloc[0]:+.0f} mas)")
    ax.axhline(0, color="k", lw=0.8, ls="--")
    ax.set_xlabel("Sub-Pixel Phase fx = (x mod 1) centered in [-0.5, +0.5) [pix]")
    ax.set_ylabel("Median Centroid Offset dx [mas]")
    ax.set_title("(b) Coarse Pixel-Phase Bias & DC Offset (6.15\" Undersampled Pixels)")
    ax.legend(fontsize=7.8, loc="upper right")

    # (c) Campaign-Level Strict-LOO Star Residuals (Cohort A N=20) vs WISE L1b Floor
    ax = axes[1, 0]
    is_m = st_df["role"] != "same_field_km_cal"
    ax.scatter(st_df.loc[~is_m, "ra_all"], st_df.loc[~is_m, "dec_all"], s=42, color="#2b6cb0", label="K–M1 Calibrators (N=13)", zorder=3)
    ax.scatter(st_df.loc[is_m, "ra_all"], st_df.loc[is_m, "dec_all"], s=58, marker="D", color="#c53030", label="Real M2–M4.5 Dwarfs (N=7)", zorder=4)
    th = np.linspace(0, 2 * np.pi, 200)
    # 1-sigma ellipses
    s_ra, s_dec = float(st_df["ra_all"].std()), float(st_df["dec_all"].std())
    ax.plot(s_ra * np.cos(th), s_dec * np.sin(th), color="#c53030", lw=1.6, ls="-", label=f"SPHEREx LOO 1σ ({s_ra:.1f}, {s_dec:.1f} mas)")
    ax.plot(4.81 * np.cos(th), 9.16 * np.sin(th), color="#2f855a", lw=2.0, ls="--", label="NEOWISE-R L1b 1σ (4.8, 9.2 mas)")
    # Show target companion shift scale (M2=0.080 M_sun at 0.60" -> 14.0 mas in D1-6)
    ax.plot(14.0 * np.cos(th), 14.0 * np.sin(th), color="#805ad5", lw=1.3, ls=":", label="0.080 M☉ @ 0.60\" SPHEREx shift (14 mas)")
    ax.axhline(0, color="k", lw=0.6)
    ax.axvline(0, color="k", lw=0.6)
    ax.set_xlim(-55, 55)
    ax.set_ylim(-55, 55)
    ax.set_aspect("equal")
    ax.set_xlabel("Campaign Δα* (SPHEREx − Gaia, M3 LOO) [mas]")
    ax.set_ylabel("Campaign Δδ (SPHEREx − Gaia, M3 LOO) [mas]")
    ax.set_title("(c) 2-Pass Campaign Floor vs WISE L1b & Target Companion Signal")
    ax.legend(fontsize=7.3, loc="lower left")

    # (d) Signed Raw-Pixel Injection Pull Efficiency & 15.27" Neighbor Deblending
    ax = axes[1, 1]
    sig_rows = inj_df[inj_df["test_type"] == "signed_companion"]
    nbr_rows = inj_df[inj_df["test_type"] == "neighbor_15p27"]
    x_inj = sig_rows["expected_mas"].values
    ax.plot(x_inj, sig_rows["recovered_pos_mas"].values, "o-", color="#2b6cb0", lw=1.8, label="+1× Raw-Pixel Injection (η+ = 0.987–0.994)")
    ax.plot(x_inj, -sig_rows["recovered_neg_mas"].values, "s--", color="#dd6b20", lw=1.8, label="|-1×| Raw-Pixel Injection (η− = 0.986–0.993)")
    ax.plot([0, 90], [0, 90], "k:", lw=1.0, label="1:1 Unity Pull")
    # Inset text summarizing 15.27" neighbor test
    u_row = nbr_rows[nbr_rows["label"] == "uncorrected_1src"].iloc[0]
    f_row = nbr_rows[nbr_rows["label"] == "joint_2src_fixedsed"].iloc[0]
    p_row = nbr_rows[nbr_rows["label"] == "joint_2src_sedprior"].iloc[0]
    txt = (
        "Blinded 15.27\" SE Neighbor Stress Test:\n"
        f"• uncorrected_1src: {u_row['par_bias_mas']:+.2f} mas (RMS {u_row['par_rms_mas']:.2f})\n"
        f"• joint_2src_fixedsed: {f_row['par_bias_mas']:+.2f} mas (RMS {f_row['par_rms_mas']:.2f})\n"
        f"• joint_2src_sedprior: {p_row['par_bias_mas']:+.2f} mas (RMS {p_row['par_rms_mas']:.2f})"
    )
    ax.text(0.03, 0.96, txt, transform=ax.transAxes, va="top", ha="left", fontsize=7.8,
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#f7fafc", edgecolor="#cbd5e0"))
    ax.set_xlabel("Expected Linear Photocenter Shift [mas]")
    ax.set_ylabel("Recovered Raw-Pixel Median Shift [mas]")
    ax.set_title("(d) Signed Injection Calibration & 15.27\" Neighbor Deblending")
    ax.legend(fontsize=7.6, loc="lower right")
    ax.set_xlim(0, 90)
    ax.set_ylim(0, 90)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_info_floor_and_systematics.png", bbox_inches="tight")
    plt.close(fig)

    # === FIGURE 2: Quantitative Power Ceiling vs WISE L1b in rho=0.10-0.60", dK=3-5, dG=5-8 ===
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=160)

    # (a) 3-sigma Power vs Separation for M2 = 0.080 (dK=3.84, dG=6.33) & 0.085 (dK=3.34, dG=5.36)
    ax = axes[0]
    for mass, ls, col_tag in [(0.085, "--", "0.085 M☉ (ΔK=3.34, ΔG=5.36)"), (0.080, "-", "0.080 M☉ (ΔK=3.84, ΔG=6.33)")]:
        s = pow_df[np.abs(pow_df["mass_msun"] - mass) < 1e-4].sort_values("rho_as")
        ax.plot(s["rho_as"], 100 * s["p3s_wise_hot22"], ls=ls, marker="o", ms=4.5, color="#2f855a", lw=2.0, label=f"WISE L1b (Hotelling): {col_tag}")
        ax.plot(s["rho_as"], 100 * s["p3s_opt_abs_emp"], ls=ls, marker="s", ms=4.5, color="#c53030", lw=2.0, label=f"SPHEREx Opt-6B Abs (Emp): {col_tag}")
        ax.plot(s["rho_as"], 100 * s["p3s_opt_chr_emp"], ls=ls, marker="^", ms=4.5, color="#2b6cb0", lw=1.6, label=f"SPHEREx Opt-6B Chrom (Emp): {col_tag}")
    ax.axhline(50.0, color="k", ls=":", lw=1.2, label="Pre-Registered 50% Feasibility Gate")
    ax.set_xlabel("Companion Separation ρ [arcsec]")
    ax.set_ylabel("3σ Detection Power [%]")
    ax.set_title("(a) 3σ Power vs Separation in WISE/UKIRT-Weak Cool-Blend Window")
    ax.set_xlim(0.08, 0.62)
    ax.set_ylim(-2, 102)
    ax.legend(fontsize=7.2, loc="upper left")

    # (b) Optimal 6-band SNR at rho = 0.60" (widest edge of target window) vs Companion Mass / Delta K
    ax = axes[1]
    s60 = pow_df[np.abs(pow_df["rho_as"] - 0.60) < 1e-4].sort_values("dKs")
    ax.plot(s60["dKs"], s60["snr_opt_abs_crlb"], "o--", color="#718096", lw=1.6, label="Theoretical 2-Pass CRLB (Absolute)")
    ax.plot(s60["dKs"], s60["snr_opt_chr_crlb"], "v--", color="#4a5568", lw=1.4, label="Theoretical 2-Pass CRLB (Cross-Channel)")
    ax.plot(s60["dKs"], s60["snr_wise_l1b"], "D-", color="#2f855a", lw=2.2, label="NEOWISE-R L1b Empirical (wise211)")
    ax.plot(s60["dKs"], s60["snr_opt_abs_emp"], "s-", color="#c53030", lw=2.2, label="SPHEREx Empirical Opt-6B Absolute (All 20)")
    ax.plot(s60["dKs"], s60["snr_opt_abs_mdw"], "x:", color="#9b2c2c", lw=1.6, label="SPHEREx Empirical Absolute (Real M Dwarfs)")
    ax.plot(s60["dKs"], s60["snr_opt_chr_emp"], "^-", color="#2b6cb0", lw=2.0, label="SPHEREx Empirical Opt-6B Cross-Channel")
    ax.axhline(3.44, color="k", ls=":", lw=1.2, label="2D 3σ Threshold (SNR = 3.44)")
    ax.set_xlabel("Companion Contrast ΔKs [mag] at ρ = 0.60\" (Widest Window Edge)")
    ax.set_ylabel("Matched-Filter Astrometric SNR [σ]")
    ax.set_title("(b) Power Ceiling vs ΔKs at ρ = 0.60\" (CRLB vs Empirical vs WISE)")
    ax.legend(fontsize=7.3, loc="upper right")
    ax.set_ylim(0, 14.5)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_power_ceiling_vs_wise.png", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Portable offline SPHEREx DR1 L2 astrometry feasibility study (control-only).")
    parser.add_argument("--from-scratch", action="store_true", help="Re-fit all 5,584 control stamps from raw NPZ cutouts.")
    args = parser.parse_args()

    t0 = time.monotonic()
    RES_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    assert_guardrails()

    # Strict read-only input paths (ZERO target cutout access!)
    p_cal = REPO_ROOT / "spxl2/data/dr1_calibrations.npz"
    p_ca = REPO_ROOT / "spxl2/data/cohort_a_cutouts.npz"
    p_cb = REPO_ROOT / "spxl2/data/cohort_b_cutouts.npz"
    p_ctrl = REPO_ROOT / "spxl2/data/permitted_controls_static.csv"
    p_fm = REPO_ROOT / "spxl2/results/frozen_l2_model.npz"
    p_ucd = REPO_ROOT / "ultra211/results/ucd_contrasts_mass_age.csv"
    p_wise = REPO_ROOT / "wise211/results/wise_physical_cool_blend_power.csv"
    input_paths = [p_cal, p_ca, p_cb, p_ctrl, p_fm, p_ucd, p_wise]
    for p in input_paths:
        assert_guardrails(p)

    epsf = AstromEPSFLibrary(p_cal)
    ctrl = pd.read_csv(p_ctrl)
    ca = np.load(p_ca, allow_pickle=True)
    cb = np.load(p_cb, allow_pickle=True)
    fm = np.load(p_fm, allow_pickle=True)
    k4_sed_mjy = fm["k4_neighbor_sed_mjy"]
    fbn = epsf.flag_bit_names

    # 1) Synthetic noiseless fitter verification (exact zero pixel-phase bias check)
    rng_v = np.random.default_rng(42)
    synth_max_err_mas = {}
    for d in [1, 3, 4, 6]:
        errs = []
        for _ in range(30):
            xc, yc = 7.0 + rng_v.uniform(-0.5, 0.5), 7.0 + rng_v.uniform(-0.5, 0.5)
            dx_t, dy_t = rng_v.uniform(-0.15, 0.15), rng_v.uniform(-0.15, 0.15)
            P, _, _, _ = epsf.render_with_derivs(d, 1020.0, 1020.0, xc + dx_t, yc + dy_t, 15, 15)
            r = fit_epsf_centroid_single(epsf, d, 1020.0, 1020.0, xc, yc, 500.0 * P + 10.0, np.ones((15, 15)), np.zeros((15, 15), dtype=np.int32), 8.9e-10)
            errs.append(max(abs(r["dx_pix"] - dx_t), abs(r["dy_pix"] - dy_t)) * 6150.0)
        synth_max_err_mas[f"D{d}"] = round(float(max(errs)), 5)

    # 2) Control stamp 2D ePSF centroiding (5,584 stamps)
    cache_a = RES_DIR / "ctrl_a_centroids.parquet"
    cache_b = RES_DIR / "ctrl_b_centroids.parquet"
    if (not args.from_scratch) and cache_a.is_file() and cache_b.is_file():
        dfa = pd.read_parquet(cache_a)
        dfb = pd.read_parquet(cache_b)
        centroid_source = "cached_parquet"
    else:
        dfa, dfb = extract_control_centroids(epsf, ctrl, ca, cb)
        dfa.to_parquet(cache_a, index=False)
        dfb.to_parquet(cache_b, index=False)
        centroid_source = "computed_from_scratch"

    ga = dfa[dfa["fit_quality"] <= 6.0].copy().reset_index(drop=True)
    gb = dfb[dfb["fit_quality"] <= 6.0].copy().reset_index(drop=True)

    # Reconstruct exact per-exposure det->sky Jacobian M_u on Cohort A
    M_map: Dict[int, np.ndarray] = {}
    for u, grp in ga.groupby("uri_idx"):
        X = np.column_stack([grp["dx_mas"].values, grp["dy_mas"].values])
        if np.linalg.cond(X) < 1e4:
            m_ra, _, _, _ = np.linalg.lstsq(X, grp["dra_raw_mas"].values, rcond=None)
            m_dec, _, _, _ = np.linalg.lstsq(X, grp["ddec_raw_mas"].values, rcond=None)
            M_map[int(u)] = np.vstack([m_ra, m_dec])
    M_arr = np.array([M_map[int(u)] for u in ga["uri_idx"].values])

    # 3) Strict Leave-One-Star-Out (LOO-CV) M3_phase2_sip1 detrending on Cohort A + OOS transfer to Cohort B
    sids = sorted(ga["source_id"].unique().tolist())
    dx_c, dy_c = np.zeros(len(ga)), np.zeros(len(ga))
    for sid in sids:
        tm_star = ga["source_id"].values == sid
        tr_all = pd.concat([
            ga[~tm_star][["det", "x_mod1", "y_mod1", "x_orig", "y_orig", "dx_mas", "dy_mas"]],
            gb[["det", "x_mod1", "y_mod1", "x_orig", "y_orig", "dx_mas", "dy_mas"]],
        ], ignore_index=True)
        te_star = ga[tm_star]
        for d in range(1, 7):
            tm = te_star["det"].values == d
            if not np.any(tm):
                continue
            idx_g = np.where(tm_star)[0][tm]
            tr_d = tr_all[tr_all["det"] == d]
            Xtr = design_matrix_m3(tr_d)
            Xte = design_matrix_m3(te_star.iloc[np.where(tm)[0]])
            bx, _, _, _ = np.linalg.lstsq(Xtr, tr_d["dx_mas"].values, rcond=None)
            by, _, _, _ = np.linalg.lstsq(Xtr, tr_d["dy_mas"].values, rcond=None)
            dx_c[idx_g] = te_star["dx_mas"].values[tm] - Xte @ bx
            dy_c[idx_g] = te_star["dy_mas"].values[tm] - Xte @ by

    ga["dx_m3"], ga["dy_m3"] = dx_c, dy_c
    ga["dra_m3"] = M_arr[:, 0, 0] * dx_c + M_arr[:, 0, 1] * dy_c - ga["dra_plx_mas"].values
    ga["ddec_m3"] = M_arr[:, 1, 0] * dx_c + M_arr[:, 1, 1] * dy_c - ga["ddec_plx_mas"].values

    # 4) Detector-by-detector calibration & systematics audit table
    ca_meta = ctrl[ctrl["cohort"] == "cohort_a_same_field"].set_index("source_id")
    ra0, dec0 = float(ca_meta["ra_2016"].mean()), float(ca_meta["dec_2016"].mean())
    ca_meta["xi_deg"] = (ca_meta["ra_2016"] - ra0) * math.cos(math.radians(dec0))
    ca_meta["eta_deg"] = ca_meta["dec_2016"] - dec0

    gall = pd.concat([
        ga[["det", "x_mod1", "y_mod1", "x_orig", "y_orig", "dx_mas", "dy_mas"]],
        gb[["det", "x_mod1", "y_mod1", "x_orig", "y_orig", "dx_mas", "dy_mas"]],
    ], ignore_index=True)

    n_exp_target_typical = {1: 37, 2: 36, 3: 36, 4: 37, 5: 36, 6: 36}
    det_rows = []
    R_ra = np.zeros((len(sids), 6))
    R_dec = np.zeros((len(sids), 6))
    PD_ra = np.zeros((len(sids), 6))
    PD_dec = np.zeros((len(sids), 6))
    emp_var_twin = {}
    crlb_var_twin = {}

    for j, d in enumerate(range(1, 7)):
        sa = ga[ga["det"] == d]
        sb_twin = gb[(gb["det"] == d) & (gb["role"] == "matched_twin_m2m3")]
        s_all = gall[gall["det"] == d]

        # Pixel-phase & SIP coefficients on all controls
        X_m3 = design_matrix_m3(s_all)
        bx_all, _, _, _ = np.linalg.lstsq(X_m3, s_all["dx_mas"].values, rcond=None)
        by_all, _, _, _ = np.linalg.lstsq(X_m3, s_all["dy_mas"].values, rcond=None)

        # OOS transfer from Cohort A -> Cohort B twins
        Xtr_a = design_matrix_m3(sa)
        bx_a, _, _, _ = np.linalg.lstsq(Xtr_a, sa["dx_mas"].values, rcond=None)
        by_a, _, _, _ = np.linalg.lstsq(Xtr_a, sa["dy_mas"].values, rcond=None)
        Xte_b = design_matrix_m3(sb_twin)
        rx_b = sb_twin["dx_mas"].values - Xte_b @ bx_a
        ry_b = sb_twin["dy_mas"].values - Xte_b @ by_a
        twin_raw_1d = math.sqrt(0.5 * (mad(sb_twin["dx_mas"]) ** 2 + mad(sb_twin["dy_mas"]) ** 2))
        twin_oos_1d = math.sqrt(0.5 * (mad(rx_b) ** 2 + mad(ry_b) ** 2))
        twin_crlb_1d = math.sqrt(0.5 * (float(sb_twin["crlb_x_mas"].median()) ** 2 + float(sb_twin["crlb_y_mas"].median()) ** 2))
        emp_var_twin[d] = twin_oos_1d ** 2
        crlb_var_twin[d] = twin_crlb_1d ** 2

        # Exposure ZP SD on Cohort A
        zps_ra = [g["dra_mas"].median() for _, g in sa.groupby("uri_idx") if len(g) >= 12]
        zps_dec = [g["ddec_mas"].median() for _, g in sa.groupby("uri_idx") if len(g) >= 12]

        # Campaign star-level M3 LOO residuals (balanced Pass0 + Pass1) & binary-immune 0.5*(P1-P0)
        p0, p1 = sa[sa["pass_id"] == 0], sa[sa["pass_id"] == 1]
        r0 = p0.groupby("source_id")["dra_m3"].mean().reindex(sids).values
        r1 = p1.groupby("source_id")["dra_m3"].mean().reindex(sids).values
        d0 = p0.groupby("source_id")["ddec_m3"].mean().reindex(sids).values
        d1 = p1.groupby("source_id")["ddec_m3"].mean().reindex(sids).values
        R_ra[:, j], R_dec[:, j] = 0.5 * (r0 + r1), 0.5 * (d0 + d1)
        PD_ra[:, j], PD_dec[:, j] = 0.5 * (r1 - r0), 0.5 * (d1 - d0)

        # Static sky gradient F-test p-values across 0.6 deg patch
        df_s = ca_meta.reindex(sids)
        Xg = np.column_stack([np.ones(len(sids)), df_s["xi_deg"].values, df_s["eta_deg"].values])
        p_grad = []
        for yv in (R_ra[:, j], R_dec[:, j]):
            bg, _, _, _ = np.linalg.lstsq(Xg, yv, rcond=None)
            r2 = 1.0 - float(np.sum((yv - Xg @ bg) ** 2)) / float(np.sum((yv - np.mean(yv)) ** 2))
            f_st = (r2 / 2.0) / ((1.0 - r2) / (len(yv) - 3))
            p_grad.append(float(1.0 - stats.f.cdf(f_st, 2, len(yv) - 3)))

        # Color slope along LVF dispersion axis y
        sl_dy_c, _, _, p_dy_c, _ = stats.linregress(sa["bp_rp"].values, sa["dy_mas"].values)

        det_rows.append({
            "det": d,
            "wave_med_um": round(float(sb_twin["wave_um"].median()), 3),
            "snr_twin_med": round(float(sb_twin["snr_flux"].median()), 1),
            "peak_twin_med_mjysr": round(float(sb_twin["peak_mjysr"].median()), 2),
            "twin_crlb_1d_mas": round(twin_crlb_1d, 2),
            "twin_2pass_crlb_mas": round(twin_crlb_1d / math.sqrt(n_exp_target_typical[d]), 2),
            "twin_raw_mad_1d_mas": round(twin_raw_1d, 1),
            "twin_m3_oos_mad_1d_mas": round(twin_oos_1d, 1),
            "excess_over_crlb_x": round(twin_oos_1d / twin_crlb_1d, 2),
            "dc_offset_x_mas": round(float(bx_all[0]), 1),
            "dc_offset_y_mas": round(float(by_all[0]), 1),
            "phase_sin2pi_x_mas": round(float(bx_all[1]), 1),
            "phase_sin2pi_y_mas": round(float(by_all[5]), 1),
            "exp_zp_sd_ra_mas": round(float(np.std(zps_ra)), 1),
            "exp_zp_sd_dec_mas": round(float(np.std(zps_dec)), 1),
            "camp_loo_sd_ra_mas": round(float(np.std(R_ra[:, j], ddof=1)), 1),
            "camp_loo_sd_dec_mas": round(float(np.std(R_dec[:, j], ddof=1)), 1),
            "camp_binimm_sd_1d_mas": round(math.sqrt(0.5 * (float(np.var(PD_ra[:, j], ddof=1)) + float(np.var(PD_dec[:, j], ddof=1)))), 1),
            "static_grad_p_ra": round(p_grad[0], 3),
            "static_grad_p_dec": round(p_grad[1], 3),
            "lvf_color_slope_mas_per_mag": round(float(sl_dy_c), 1),
            "lvf_color_p": round(float(p_dy_c), 3),
        })
    det_df = pd.DataFrame(det_rows)
    det_df.to_csv(RES_DIR / "detector_crlb_vs_empirical.csv", index=False)

    # Core-3x3 saturation/flag audit across all 5,584 stamps
    sat_audit = {}
    for tag, z in [("cohort_a", ca), ("cohort_b", cb)]:
        c3 = z["flags"][:, 6:9, 6:9]
        sat_audit[tag] = {
            "n_stamps": int(len(c3)),
            "core3_nonlin": int(np.sum(np.any((c3 & (1 << int(fbn["NONLINEAR"]))) != 0, axis=(1, 2)))),
            "core3_overflow": int(np.sum(np.any((c3 & (1 << int(fbn["OVERFLOW"]))) != 0, axis=(1, 2)))),
            "core3_sur_error": int(np.sum(np.any((c3 & (1 << int(fbn["SUR_ERROR"]))) != 0, axis=(1, 2)))),
            "core3_transient": int(np.sum(np.any((c3 & (1 << int(fbn["TRANSIENT"]))) != 0, axis=(1, 2)))),
        }

    # 5) Campaign-level blind split (K-M1 vs real M2-M4.5 dwarfs; Bright vs Faint)
    det_v = ga.groupby("det")[["dra_m3", "ddec_m3"]].var()
    ga["w_ra"] = 1.0 / ga["det"].map(det_v["dra_m3"])
    ga["w_dec"] = 1.0 / ga["det"].map(det_v["ddec_m3"])

    def star_bal_ivw(df_sub: pd.DataFrame) -> Tuple[pd.Series, pd.Series, pd.Series, pd.Series]:
        p0, p1 = df_sub[df_sub["pass_id"] == 0], df_sub[df_sub["pass_id"] == 1]
        r0 = p0.groupby("source_id").apply(lambda g: float(np.sum(g["w_ra"] * g["dra_m3"]) / np.sum(g["w_ra"])), include_groups=False)
        r1 = p1.groupby("source_id").apply(lambda g: float(np.sum(g["w_ra"] * g["dra_m3"]) / np.sum(g["w_ra"])), include_groups=False)
        d0 = p0.groupby("source_id").apply(lambda g: float(np.sum(g["w_dec"] * g["ddec_m3"]) / np.sum(g["w_dec"])), include_groups=False)
        d1 = p1.groupby("source_id").apply(lambda g: float(np.sum(g["w_dec"] * g["ddec_m3"]) / np.sum(g["w_dec"])), include_groups=False)
        return 0.5 * (r0 + r1), 0.5 * (d0 + d1), 0.5 * (r1 - r0), 0.5 * (d1 - d0)

    ra_all, dec_all, ra_pd, dec_pd = star_bal_ivw(ga)
    ra_red, dec_red, _, _ = star_bal_ivw(ga[ga["det"].isin([4, 5, 6])])
    ra_blu, dec_blu, _, _ = star_bal_ivw(ga[ga["det"].isin([1, 2, 3])])
    st_df = pd.DataFrame({
        "ra_all": ra_all, "dec_all": dec_all,
        "ra_pdiff": ra_pd, "dec_pdiff": dec_pd,
        "ra_red": ra_red, "dec_red": dec_red,
        "dra_rb": ra_red - ra_blu, "ddec_rb": dec_red - dec_blu,
        "role": ga.groupby("source_id")["role"].first(),
        "k_m": ga.groupby("source_id")["k_m"].first(),
        "bp_rp": ga.groupby("source_id")["bp_rp"].first(),
    })

    split_rows = []
    for name, mask in [
        ("all_20_controls", np.ones(len(st_df), dtype=bool)),
        ("km_calibrators_n13", st_df["role"] == "same_field_km_cal"),
        ("real_m2_m45_dwarfs_n7", st_df["role"] != "same_field_km_cal"),
        ("bright_ks_le_11p5", st_df["k_m"] <= 11.5),
        ("faint_ks_gt_11p5", st_df["k_m"] > 11.5),
    ]:
        s = st_df[mask]
        split_rows.append({
            "subset": name, "n_stars": int(len(s)),
            "abs_mean_ra_mas": round(float(s["ra_all"].mean()), 2),
            "abs_mean_dec_mas": round(float(s["dec_all"].mean()), 2),
            "abs_sd_ra_mas": round(float(s["ra_all"].std(ddof=1)), 2),
            "abs_sd_dec_mas": round(float(s["dec_all"].std(ddof=1)), 2),
            "abs_rho": round(float(np.corrcoef(s["ra_all"], s["dec_all"])[0, 1]), 3),
            "binimm_pdiff_sd_ra_mas": round(float(s["ra_pdiff"].std(ddof=1)), 2),
            "binimm_pdiff_sd_dec_mas": round(float(s["dec_pdiff"].std(ddof=1)), 2),
            "red_d456_sd_ra_mas": round(float(s["ra_red"].std(ddof=1)), 2),
            "red_d456_sd_dec_mas": round(float(s["dec_red"].std(ddof=1)), 2),
            "red_minus_blue_sd_ra_mas": round(float(s["dra_rb"].std(ddof=1)), 2),
            "red_minus_blue_sd_dec_mas": round(float(s["ddec_rb"].std(ddof=1)), 2),
        })
    split_df = pd.DataFrame(split_rows)
    split_df.to_csv(RES_DIR / "campaign_blind_split_summary.csv", index=False)

    # 6) Blinded 15.27" SE Neighbor Stress Test & Signed Raw-Pixel Companion Injections
    inj_rows = []
    # 6a) 15.27" SE Neighbor stress test on 3 Cohort A M2-M3 controls (~310 stamps across D1-D6)
    nbr_dsky = np.array([5.872, -14.067], dtype=np.float64)
    u_par = nbr_dsky / np.linalg.norm(nbr_dsky)
    u_perp = np.array([-u_par[1], u_par[0]])
    rng = np.random.default_rng(2026)
    m_star_indices = [1, 2, 3]
    star_pert = {si: (1.0 + rng.normal(0.0, 0.12), rng.normal(0.0, 0.05), rng.normal(0.0, 0.15, size=2)) for si in m_star_indices}
    ca_si, ca_det, ca_uri, ca_ch = ca["star_idx"], ca["detector"], ca["uri_idx"], ca["chan102"]
    test_ids = np.where(np.isin(ca_si, m_star_indices) & (ca["finast"] == 0))[0][::2]
    nbr_res = {m: [] for m in ["uncorrected_1src", "joint_2src_fixedsed", "joint_2src_sedprior", "joint_2src_free"]}
    for idx in test_ids:
        u = int(ca_uri[idx])
        if u not in M_map:
            continue
        d, ch, si = int(ca_det[idx]), int(ca_ch[idx]), int(ca_si[idx])
        if ch < 0 or ch >= 102 or not np.isfinite(k4_sed_mjy[ch]):
            continue
        xo, yo, xc, yc = float(ca["x_orig"][idx]), float(ca["y_orig"][idx]), float(ca["x_cut"][idx]), float(ca["y_cut"][idx])
        pix_sr = float(ca["pix_area_sr"][idx])
        J_as = M_map[u] * 6.15
        J_inv = np.linalg.inv(J_as)
        f_sc, f_sl, p_jit = star_pert[si]
        dp_nom, dp_true = J_inv @ nbr_dsky, J_inv @ (nbr_dsky + p_jit)
        k_ctrl = float(ga[ga["star_idx"] == si]["k_m"].iloc[0])
        c_scale = 10.0 ** (-0.4 * (k_ctrl - 11.249))
        f2_nom = float(k4_sed_mjy[ch]) * c_scale
        f2_true = f2_nom * f_sc * (1.0 + f_sl * (float(ca["wave_um"][idx]) - 2.2) / 2.0)
        base = fit_epsf_centroid_single(epsf, d, xo, yo, xc, yc, ca["image"][idx], ca["variance"][idx], ca["flags"][idx], pix_sr)
        if not base["ok"]:
            continue
        P2, _, _, _ = epsf.render_with_derivs(d, xo, yo, xc + float(dp_true[0]), yc + float(dp_true[1]), 15, 15)
        img_inj = ca["image"][idx].astype(np.float64) + (f2_true / (pix_sr * 1e9)) * P2
        for mode in nbr_res:
            rm = fit_joint_2src_centroid(
                epsf, d, xo, yo, xc, yc, xc + float(dp_nom[0]), yc + float(dp_nom[1]),
                img_inj, ca["variance"][idx], ca["flags"][idx], pix_sr, f2_prior_mjy=f2_nom, mode=mode
            )
            if rm["ok"]:
                ds = (J_as @ np.array([rm["dx_pix"] - base["dx_pix"], rm["dy_pix"] - base["dy_pix"]])) * 1000.0
                nbr_res[mode].append((float(ds @ u_par), float(ds @ u_perp)))
    for mode, vals in nbr_res.items():
        a = np.array(vals)
        inj_rows.append({
            "test_type": "neighbor_15p27", "label": mode, "n_stamps": int(len(a)),
            "expected_mas": np.nan, "recovered_pos_mas": np.nan, "recovered_neg_mas": np.nan,
            "eta_pos": np.nan, "eta_neg": np.nan,
            "par_bias_mas": round(float(np.mean(a[:, 0])), 3),
            "par_rms_mas": round(float(np.sqrt(np.mean(a[:, 0] ** 2))), 3),
            "perp_rms_mas": round(float(np.sqrt(np.mean(a[:, 1] ** 2))), 3),
        })

    # 6b) Signed +1x / -1x raw-pixel companion injections on real Cohort A stamps
    inj_ids = np.where((ca["finast"] == 0) & np.isin(ca_si, [1, 2, 3, 7, 8]))[0][::3]
    base_cache = []
    for idx in inj_ids:
        u = int(ca_uri[idx])
        if u not in M_map:
            continue
        d = int(ca_det[idx])
        xo, yo, xc, yc = float(ca["x_orig"][idx]), float(ca["y_orig"][idx]), float(ca["x_cut"][idx]), float(ca["y_cut"][idx])
        pix_sr = float(ca["pix_area_sr"][idx])
        r0 = fit_epsf_centroid_single(epsf, d, xo, yo, xc, yc, ca["image"][idx], ca["variance"][idx], ca["flags"][idx], pix_sr)
        if r0["ok"] and r0["flux_mjy"] > 0 and (np.isnan(r0["fit_quality"]) or r0["fit_quality"] <= 6.0):
            base_cache.append((idx, u, d, xo, yo, xc, yc, pix_sr, r0))

    for rho_as, dmag in [(0.30, 3.0), (0.60, 3.5), (0.60, 4.5), (0.60, 2.0)]:
        eps_f = 10.0 ** (-0.4 * dmag)
        exp_mas = (eps_f / (1.0 + eps_f)) * rho_as * 1000.0
        rp, rn = [], []
        for idx, u, d, xo, yo, xc, yc, pix_sr, r0 in base_cache:
            J_as = M_map[u] * 6.15
            J_inv = np.linalg.inv(J_as)
            F1_surf = r0["flux_mjy"] / (pix_sr * 1e9)
            xs, ys = xc + r0["dx_pix"], yc + r0["dy_pix"]
            for sgn, lst in [(+1.0, rp), (-1.0, rn)]:
                dp_c = J_inv @ np.array([sgn * rho_as, 0.0])
                Pc, _, _, _ = epsf.render_with_derivs(d, xo, yo, xs + float(dp_c[0]), ys + float(dp_c[1]), 15, 15)
                img_i = ca["image"][idx].astype(np.float64) + (eps_f * F1_surf) * Pc
                r1 = fit_epsf_centroid_single(epsf, d, xo, yo, xc, yc, img_i, ca["variance"][idx], ca["flags"][idx], pix_sr)
                if r1["ok"]:
                    ds = (J_as @ np.array([r1["dx_pix"] - r0["dx_pix"], r1["dy_pix"] - r0["dy_pix"]])) * 1000.0
                    lst.append(float(ds[0]))
        med_p, med_n = float(np.median(rp)), float(np.median(rn))
        inj_rows.append({
            "test_type": "signed_companion", "label": f"rho{rho_as:.2f}_dM{dmag:.1f}", "n_stamps": int(len(rp)),
            "expected_mas": round(exp_mas, 3), "recovered_pos_mas": round(med_p, 3), "recovered_neg_mas": round(med_n, 3),
            "eta_pos": round(med_p / exp_mas, 4), "eta_neg": round(med_n / (-exp_mas), 4),
            "par_bias_mas": np.nan, "par_rms_mas": np.nan, "perp_rms_mas": np.nan,
        })
    inj_df = pd.DataFrame(inj_rows)
    inj_df.to_csv(RES_DIR / "neighbor_and_signed_injections.csv", index=False)

    # 7) Quantitative Power Ceiling across rho=0.10-0.60", dK=3-5, dG=5-8 vs NEOWISE-R L1b
    C_emp = 0.5 * (np.cov(R_ra, rowvar=False, ddof=1) + np.cov(R_dec, rowvar=False, ddof=1))
    C_pd = 0.5 * (np.cov(PD_ra, rowvar=False, ddof=1) + np.cov(PD_dec, rowvar=False, ddof=1))
    C_diag = np.diag(np.diag(C_emp))
    C_pd_diag = np.diag(np.diag(C_pd))
    C_crlb = np.diag([crlb_var_twin[d] / n_exp_target_typical[d] for d in range(1, 7)])

    # Real M-dwarf scaling factor relative to all 20 controls
    sig_all20_1d = math.sqrt(0.5 * (float(st_df["ra_all"].var(ddof=1)) + float(st_df["dec_all"].var(ddof=1))))
    is_m = st_df["role"] != "same_field_km_cal"
    sig_mdw_1d = math.sqrt(0.5 * (float(st_df.loc[is_m, "ra_all"].var(ddof=1)) + float(st_df.loc[is_m, "dec_all"].var(ddof=1))))
    mdw_scale = sig_mdw_1d / sig_all20_1d

    ucd5 = pd.read_csv(p_ucd)
    ucd5 = ucd5[ucd5["age_gyr"] == 5.0]
    wise_df = pd.read_csv(p_wise)
    wl_ref = np.array([0.64, 0.79, 1.235, 1.662, 2.159, 3.35, 4.60])
    wl_det = np.array([0.92, 1.36, 2.02, 3.10, 4.10, 4.70])
    ones6 = np.ones(6)

    def opt_snrs(s_vec: np.ndarray, C: np.ndarray) -> Tuple[float, float]:
        Ci = np.linalg.inv(C)
        s_abs = math.sqrt(max(float(s_vec @ Ci @ s_vec), 0.0))
        c_ach = float((ones6 @ Ci @ s_vec) / (ones6 @ Ci @ ones6))
        s_chr = math.sqrt(max(float((s_vec - c_ach * ones6) @ Ci @ (s_vec - c_ach * ones6)), 0.0))
        return s_abs, s_chr

    pow_rows = []
    for mass in FEASIBILITY_GATE["target_regime"]["physical_masses_5gyr_msun"]:
        urow = ucd5.iloc[(ucd5["mass_msun"] - mass).abs().argmin()]
        dm_ref = np.array([urow["dG_nom"], urow["dIc_nom"], urow["dJ_nom"], urow["dH_nom"], urow["dKs_nom"], urow["dW1_nom"], urow["dW2_nom"]])
        dm_det = np.interp(wl_det, wl_ref, dm_ref)
        f_det = 10.0 ** (-0.4 * dm_det)
        frac_det = f_det / (1.0 + f_det)
        for rho_as in [0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.60]:
            s_vec = rho_as * 1000.0 * frac_det  # generous zero Gaia absorption
            a_cr, c_cr = opt_snrs(s_vec, C_crlb)
            a_emp, c_emp = opt_snrs(s_vec, C_diag)
            a_bi, c_bi = opt_snrs(s_vec, C_pd_diag)
            a_mdw = a_emp / mdw_scale
            # Optimistic asymptotic 2D 3-sigma crit = 11.829; exact Hotelling N=20 crit = 18.23
            p_abs_asymp = float(1.0 - stats.ncx2.cdf(11.829, df=2, nc=a_emp ** 2))
            p_abs_hot20 = float(1.0 - stats.ncx2.cdf(18.23, df=2, nc=a_emp ** 2))
            p_chr_asymp = float(1.0 - stats.ncx2.cdf(11.829, df=2, nc=c_emp ** 2))
            p_cr_chr = float(1.0 - stats.ncx2.cdf(11.829, df=2, nc=c_cr ** 2))

            wm = wise_df[(np.abs(wise_df["mass_msun"] - mass) < 1e-4) & (np.abs(wise_df["sep_as"] - rho_as) < 1e-3)]
            snr_w = float(wm["snr_l1b_mean"].iloc[0]) if len(wm) else float("nan")
            p_w = float(wm["p3s_l1b_mean"].iloc[0]) if len(wm) else float("nan")
            sh_w = float(wm["shift_L1b_mas"].iloc[0]) if len(wm) else float("nan")
            pow_rows.append({
                "mass_msun": mass, "dG": round(float(urow["dG_nom"]), 3), "dKs": round(float(urow["dKs_nom"]), 3),
                "dW1": round(float(urow["dW1_nom"]), 3), "dW2": round(float(urow["dW2_nom"]), 3), "rho_as": rho_as,
                "shift_d4_mas": round(float(s_vec[3]), 2), "shift_d5_mas": round(float(s_vec[4]), 2),
                "shift_wise_mas": round(sh_w, 2) if np.isfinite(sh_w) else np.nan,
                "snr_opt_abs_crlb": round(a_cr, 3), "snr_opt_chr_crlb": round(c_cr, 3),
                "snr_opt_abs_emp": round(a_emp, 3), "snr_opt_chr_emp": round(c_emp, 3),
                "snr_opt_abs_mdw": round(a_mdw, 3), "snr_opt_abs_binimm": round(a_bi, 3),
                "snr_wise_l1b": round(snr_w, 3) if np.isfinite(snr_w) else np.nan,
                "p3s_opt_abs_emp": round(p_abs_asymp, 4), "p3s_opt_abs_hot20": round(p_abs_hot20, 4),
                "p3s_opt_chr_emp": round(p_chr_asymp, 4), "p3s_opt_chr_crlb": round(p_cr_chr, 4),
                "p3s_wise_hot22": round(p_w, 4) if np.isfinite(p_w) else np.nan,
            })
    pow_df = pd.DataFrame(pow_rows)
    pow_df.to_csv(RES_DIR / "power_ceiling_vs_wise.csv", index=False)

    # 8) Evaluate Pre-Registered Feasibility Gate (STRICTLY CONTROL-ONLY)
    sub_dk35 = pow_df[(pow_df["dKs"] >= 3.5) & (pow_df["rho_as"] <= 0.60)]
    sub_dk30 = pow_df[(pow_df["dKs"] >= 3.0) & (pow_df["rho_as"] <= 0.60)]
    max_p3s_abs_dk35 = float(sub_dk35["p3s_opt_abs_emp"].max())
    max_p3s_chr_dk30 = float(sub_dk30["p3s_opt_chr_emp"].max())
    # Incremental sigma improvement over WISE L1b (4.81, 9.16 mas) when adding SPHEREx D4-D6 (24.0, 25.5 mas)
    spx_red_ra = float(st_df["ra_red"].std(ddof=1))
    spx_red_dec = float(st_df["dec_red"].std(ddof=1))
    wise_imp_ra = 1.0 - 1.0 / math.sqrt(1.0 + (4.81 / spx_red_ra) ** 2)
    wise_imp_dec = 1.0 - 1.0 / math.sqrt(1.0 + (9.16 / spx_red_dec) ** 2)
    # Also check optimal 6-band SNR gain over WISE at 0.080 M_sun, 0.60"
    r080 = pow_df[(np.abs(pow_df["mass_msun"] - 0.080) < 1e-4) & (np.abs(pow_df["rho_as"] - 0.60) < 1e-4)].iloc[0]
    joint_snr_gain_080 = math.hypot(r080["snr_wise_l1b"], r080["snr_opt_abs_emp"]) / r080["snr_wise_l1b"] - 1.0

    gate_a_pass = bool(max_p3s_abs_dk35 >= FEASIBILITY_GATE["gate_A_standalone_p3s_min_in_dK_ge_3p5"])
    gate_b_pass = bool(max(wise_imp_ra, wise_imp_dec, joint_snr_gain_080) >= FEASIBILITY_GATE["gate_B_min_wise_sigma_improvement_frac"])
    gate_c_pass = bool(max_p3s_chr_dk30 >= FEASIBILITY_GATE["gate_C_cross_channel_p3s_min_in_dK_ge_3p0"])
    overall_feasible = bool(gate_a_pass or gate_b_pass or gate_c_pass)
    verdict = "PROCEED_TO_UNBLIND" if overall_feasible else "STOP_INFEASIBLE_KEEP_TARGET_BLINDED"

    # 9) Generate figures
    make_figures(det_df, ga, gb, st_df, inj_df, pow_df)

    # 10) Save Control Calibration Bundle & Cryptographic Design/Feasibility Lock
    bundle = {
        "created_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "target_blinding_preserved": True,
        "target_cutouts_opened": False,
        "centroid_source": centroid_source,
        "synthetic_fitter_max_err_mas": synth_max_err_mas,
        "saturation_core3_audit": sat_audit,
        "campaign_floor_summary_mas": {
            "all20_abs_sd_ra_dec": [round(float(st_df["ra_all"].std(ddof=1)), 2), round(float(st_df["dec_all"].std(ddof=1)), 2)],
            "mdwarfs7_abs_sd_ra_dec": [round(float(st_df.loc[is_m, "ra_all"].std(ddof=1)), 2), round(float(st_df.loc[is_m, "dec_all"].std(ddof=1)), 2)],
            "binimm_pdiff_sd_ra_dec": [round(float(st_df["ra_pdiff"].std(ddof=1)), 2), round(float(st_df["dec_pdiff"].std(ddof=1)), 2)],
            "red_d456_sd_ra_dec": [round(spx_red_ra, 2), round(spx_red_dec, 2)],
            "red_minus_blue_sd_ra_dec": [round(float(st_df["dra_rb"].std(ddof=1)), 2), round(float(st_df["ddec_rb"].std(ddof=1)), 2)],
            "crlb_2pass_all6_1d": round(1.0 / math.sqrt(float(np.sum(1.0 / np.diag(C_crlb)))), 2),
        },
        "cov_6x6_emp_diag_sd_mas": [round(float(x), 2) for x in np.sqrt(np.diag(C_emp))],
        "cov_6x6_emp_matrix_mas2": np.round(C_emp, 2).tolist(),
        "cov_6x6_binimm_diag_sd_mas": [round(float(x), 2) for x in np.sqrt(np.diag(C_pd))],
        "cov_6x6_crlb_diag_sd_mas": [round(float(x), 2) for x in np.sqrt(np.diag(C_crlb))],
        "feasibility_gate_evaluation": {
            "gate_A_max_p3s_abs_dK_ge_3p5": round(max_p3s_abs_dk35, 4),
            "gate_A_threshold": FEASIBILITY_GATE["gate_A_standalone_p3s_min_in_dK_ge_3p5"],
            "gate_A_pass": gate_a_pass,
            "gate_B_wise_sigma_imp_ra": round(wise_imp_ra, 4),
            "gate_B_wise_sigma_imp_dec": round(wise_imp_dec, 4),
            "gate_B_joint_snr_gain_0p080_0p60": round(joint_snr_gain_080, 4),
            "gate_B_threshold": FEASIBILITY_GATE["gate_B_min_wise_sigma_improvement_frac"],
            "gate_B_pass": gate_b_pass,
            "gate_C_max_p3s_chrom_dK_ge_3p0": round(max_p3s_chr_dk30, 4),
            "gate_C_threshold": FEASIBILITY_GATE["gate_C_cross_channel_p3s_min_in_dK_ge_3p0"],
            "gate_C_pass": gate_c_pass,
            "overall_feasible": overall_feasible,
            "unblinding_decision": verdict,
            "recommended_downstream_lr": 1.0,
        },
    }
    p_bundle = RES_DIR / "control_calibration_bundle.json"
    with open(p_bundle, "w") as f:
        json.dump(bundle, f, indent=2, sort_keys=True)

    # Freeze pre-unblinding Design & Feasibility Lock by SHA-256
    lock_obj = {
        "lock_utc": bundle["created_utc"],
        "study": "spxpos211_spherex_dr1_l2_astrometry_feasibility",
        "target": "EPIC 211904757 / Gaia 660995883467817472",
        "target_blinding_preserved": True,
        "target_cutouts_opened": False,
        "design_choices": {
            "centroid_engine": "Weighted Gauss-Newton 2D ePSF (5x oversampled cubic spline with exact quotient-rule normalization derivatives, r_fit=4.5 pix, r_bkg=4.0-7.2 pix, fq<=6.0)",
            "parallax_model": "Exact barycentric Earth parallax propagation via astropy get_body_barycentric (correcting +/-12.6 mas omission in spxl2 linear propagation)",
            "detrending_model": "M3_phase2_sip1 (per-detector DC + 2-harmonic pixel phase fx,fy + linear SIP xn,yn), strictly Leave-One-Star-Out",
            "pass_combination": "Balanced 0.5*(Pass0 + Pass1) exploiting 180-deg sun-synchronous roll flip to cancel detector-fixed offsets",
            "neighbor_15p27_model": "joint_2src_fixedsed (frozen K4V SED at known Gaia position; reduces +6.90 mas pull to +0.17 mas, 0.47 mas RMS)",
            "non_double_counting": "Zero SED stacking; astrometric likelihoods never stacked with correlated catalogs; retain LR_SPHEREx_pos = 1.00 when infeasible",
        },
        "feasibility_gate": FEASIBILITY_GATE,
        "gate_result": bundle["feasibility_gate_evaluation"],
        "frozen_control_outputs_sha256": {
            rel: sha256_file(OUT_DIR / rel)
            for rel in [
                "run_spxpos211_feasibility.py",
                "results/detector_crlb_vs_empirical.csv",
                "results/campaign_blind_split_summary.csv",
                "results/neighbor_and_signed_injections.csv",
                "results/power_ceiling_vs_wise.csv",
                "results/control_calibration_bundle.json",
            ]
        },
    }
    p_lock = OUT_DIR / "DESIGN_AND_FEASIBILITY_LOCK.json"
    with open(p_lock, "w") as f:
        json.dump(lock_obj, f, indent=2, sort_keys=True)
    lock_sha = sha256_file(p_lock)
    p_lock_sha = OUT_DIR / "DESIGN_AND_FEASIBILITY_LOCK.sha256"
    with open(p_lock_sha, "w") as f:
        f.write(f"{lock_sha}  DESIGN_AND_FEASIBILITY_LOCK.json\n")

    free_gib, used_mb = assert_guardrails()
    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024.0 ** 2)

    # Provenance manifest (source hashes of every read-only input & every output)
    prov = {
        "generated_utc": bundle["created_utc"],
        "offline_command": "source env.sh && python3 -B spxpos211/run_spxpos211_feasibility.py",
        "target_cutouts_opened": False,
        "target_unblinded": False,
        "unblinding_decision": verdict,
        "design_lock_sha256": lock_sha,
        "runtime_sec": round(time.monotonic() - t0, 2),
        "peak_rss_mb": round(rss_mb, 1),
        "retained_spxpos211_mb": round(used_mb, 3),
        "free_disk_gib": round(free_gib, 3),
        "readonly_inputs_sha256": {str(p.relative_to(REPO_ROOT)): sha256_file(p) for p in input_paths},
        "outputs_sha256": {
            str(p.relative_to(OUT_DIR)): sha256_file(p)
            for p in sorted(OUT_DIR.rglob("*"))
            if p.is_file() and p.name != "provenance.json"
        },
    }
    with open(OUT_DIR / "provenance.json", "w") as f:
        json.dump(prov, f, indent=2, sort_keys=True)

    print("=== SPHEREx DR1 L2 Astrometry Feasibility & Pre-Unblinding Gate ===")
    print(f"Decision        : {verdict}")
    print(f"Target opened?  : False (strictly blinded)")
    print(f"Lock SHA-256    : {lock_sha}")
    print(f"Gate A (dK>=3.5): max P_3s = {100*max_p3s_abs_dk35:.2f}% vs 50.0% -> PASS={gate_a_pass}")
    print(f"Gate B (vs WISE): max sigma imp = {100*max(wise_imp_ra, wise_imp_dec, joint_snr_gain_080):.2f}% vs 25.0% -> PASS={gate_b_pass}")
    print(f"Gate C (Chrom.) : max P_3s = {100*max_p3s_chr_dk30:.2f}% vs 25.0% -> PASS={gate_c_pass}")
    print(f"Runtime={prov['runtime_sec']}s | Peak RSS={rss_mb:.1f} MB | Retained={used_mb:.2f} MB | Free={free_gib:.2f} GiB")


if __name__ == "__main__":
    main()
