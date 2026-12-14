#!/usr/bin/env python3
"""Phase 4: Strictly CONTROL-ONLY plate quality, detector non-linearity, PSF, distortion,
chromatic DCR, and LOO astrometric calibration audit across all 6 retrieved 1999-2000 CFH12K chips.

HARD BLINDING GUARD:
- EPIC 211904757 (source_id = 660995883467817472) is strictly excluded from all catalog queries
  and all pixels within r <= 75 pix (~15.3") of its predicted position are masked to NaN before
  any centroiding, PSF template building, linearity fitting, or plate calibration!
- Saves frozen calibration & UTC/SHA-256 lock to ./cfh2000/calibration.lock.json.
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter, maximum_filter, shift as nd_shift
from scipy.optimize import curve_fit, least_squares
from scipy.stats import spearmanr, shapiro

sys.path.insert(0, str(Path("long211/scripts").resolve()))
from astrom_core import (
    TARGET_SID,
    calibrate_2d_floor,
    fit_empirical_psf_centroid,
    fit_plate_model,
    predict_plate_with_cov,
    propagate_gaia_cov_2x2,
    propagate_gaia_dr4,
    timing_and_geometry,
)

CHIPS = [
    ("476857o", "cfh2000/data/chips/476857o_chip09.fits.fz", True),
    ("476869o", "cfh2000/data/chips/476869o_chip09.fits.fz", True),
    ("476881o", "cfh2000/data/chips/476881o_chip09.fits.fz", True),
    ("531859p", "cfh2000/data/chips/531859p_chip06.fits.fz", False),
    ("531862p", "cfh2000/data/chips/531862p_chip00.fits.fz", False),
    ("531870p", "cfh2000/data/chips/531870p_chip00.fits.fz", False),
]


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_sec(sec: str) -> Tuple[int, int, int, int]:
    """Parse FITS section '[x1:x2,y1:y2]' to 0-based inclusive-exclusive (x0, x1, y0, y1)."""
    s = sec.strip().strip("[]")
    xp, yp = s.split(",")
    xa, xb = [int(v) for v in xp.split(":")]
    ya, yb = [int(v) for v in yp.split(":")]
    return min(xa, xb) - 1, max(xa, xb), min(ya, yb) - 1, max(ya, yb)


def preprocess_raw_overscan(img: np.ndarray, hdr) -> Tuple[np.ndarray, Dict]:
    """For raw cal=1 CFH12K frames, subtract row-by-row overscan median from BIASSEC."""
    arr = np.asarray(img, dtype=np.float64)
    ny, nx = arr.shape
    bsec = hdr.get("BIASSEC", "[2050:2080,2:4128]")
    bx0, bx1, by0, by1 = parse_sec(bsec)
    bx0, bx1 = max(0, bx0), min(nx, bx1)
    # Trim 2 cols from overscan edges to avoid bleed from active area
    ov = arr[:, bx0 + 3 : max(bx0 + 4, bx1 - 2)]
    row_med = np.median(ov, axis=1)
    # Smooth row_med slightly with running median to avoid adding row-readout noise
    from scipy.ndimage import median_filter
    row_smooth = median_filter(row_med, size=31)
    sub = arr - row_smooth[:, None]
    return sub, {
        "biassec": bsec,
        "overscan_median_adu": float(np.median(row_med)),
        "overscan_row_std_adu": float(np.std(row_med)),
    }


def solve_initial_affine_blind(
    img: np.ndarray,
    hdr,
    gaia_nt: pd.DataFrame,
    xi_nt: np.ndarray,
    eta_nt: np.ndarray,
    datasec_bounds: Tuple[int, int, int, int],
) -> Dict:
    """Solve robust initial linear affine mapping (xi_as, eta_as) <-> (x_pix, y_pix)
    purely on non-target bright Gaia stars (handles ~100-200 pix raw WCS offsets cleanly)."""
    x0, x1, y0, y1 = datasec_bounds
    ny, nx = img.shape
    w = WCS(hdr)

    # Detect top 180 bright real stars strictly inside active datasec
    work = img[y0:y1, x0:x1]
    col_med = np.median(work, axis=0)
    sub = work - col_med[None, :]
    sm = gaussian_filter(sub, 2.0)
    mad = max(float(1.4826 * np.median(np.abs(sm))), 0.5)
    lm = maximum_filter(sm, size=21)
    peaks = (sm == lm) & (sm > 12.0 * mad)
    peaks[:30, :] = peaks[-30:, :] = peaks[:, :30] = peaks[:, -30:] = False
    ys, xs = np.where(peaks)
    order = np.argsort(sm[ys, xs])[::-1][:180]
    sx = xs[order].astype(float) + x0
    sy = ys[order].astype(float) + y0

    # Header WCS prediction for non-target bright Gaia stars (G < 18.5)
    mb = gaia_nt["phot_g_mean_mag"].to_numpy() < 18.5
    g_ra = gaia_nt.loc[mb, "ra"].to_numpy()
    g_dec = gaia_nt.loc[mb, "dec"].to_numpy()
    g_xi = xi_nt[mb] / 1000.0
    g_eta = eta_nt[mb] / 1000.0
    gx, gy = w.all_world2pix(g_ra, g_dec, 0)
    m_near = (gx > x0 - 400) & (gx < x1 + 400) & (gy > y0 - 400) & (gy < y1 + 400)
    gx, gy, g_xi, g_eta = gx[m_near], gy[m_near], g_xi[m_near], g_eta[m_near]

    # 2D shift vote in 10-pix bins (absorbs ~1-2% scale/rotation across 4096 pix)
    dx = (sx[:, None] - gx[None, :]).ravel()
    dy = (sy[:, None] - gy[None, :]).ravel()
    mv = (np.abs(dx) < 400) & (np.abs(dy) < 400)
    bx = np.round(dx[mv] / 10.0).astype(int)
    by = np.round(dy[mv] / 10.0).astype(int)
    keys = bx * 10000 + by
    u, c = np.unique(keys, return_counts=True)
    k0 = int(u[np.argmax(c)])
    bx0 = int(round(k0 / 10000.0))
    by0 = int(k0 - bx0 * 10000)
    dx0, dy0 = bx0 * 10.0, by0 * 10.0

    # Match within 25 pix -> fit affine (xi_as, eta_as) -> (x, y), then tighten to 4 pix
    dmat = np.hypot(sx[:, None] - (gx + dx0)[None, :], sy[:, None] - (gy + dy0)[None, :])
    md = dmat.min(axis=1)
    mi = dmat.argmin(axis=1)
    ok = md < 25.0
    assert ok.sum() >= 10, f"Initial affine match failed (only {ok.sum()} stars)"
    X = np.column_stack([np.ones(ok.sum()), g_xi[mi[ok]], g_eta[mi[ok]]])
    cx, *_ = np.linalg.lstsq(X, sx[ok], rcond=None)
    cy, *_ = np.linalg.lstsq(X, sy[ok], rcond=None)

    # Tighten pass (4 pix)
    pred_x = cx[0] + cx[1] * g_xi + cx[2] * g_eta
    pred_y = cy[0] + cy[1] * g_xi + cy[2] * g_eta
    dmat2 = np.hypot(sx[:, None] - pred_x[None, :], sy[:, None] - pred_y[None, :])
    md2 = dmat2.min(axis=1)
    mi2 = dmat2.argmin(axis=1)
    ok2 = md2 < 4.0
    X2 = np.column_stack([np.ones(ok2.sum()), g_xi[mi2[ok2]], g_eta[mi2[ok2]]])
    cx, *_ = np.linalg.lstsq(X2, sx[ok2], rcond=None)
    cy, *_ = np.linalg.lstsq(X2, sy[ok2], rcond=None)
    rms_pix = float(np.sqrt(np.mean((sx[ok2] - X2 @ cx) ** 2 + (sy[ok2] - X2 @ cy) ** 2)))
    J = np.array([[cx[1], cx[2]], [cy[1], cy[2]]])
    pixscale = float(1.0 / math.sqrt(abs(np.linalg.det(J))))
    return {
        "n_match": int(ok2.sum()),
        "rms_pix": rms_pix,
        "pixscale_arcsec": pixscale,
        "shift_vs_hdr_pix": [float(dx0), float(dy0)],
        "cx_from_xi_eta_as": cx.tolist(),
        "cy_from_xi_eta_as": cy.tolist(),
    }


def measure_parametric_star(
    img: np.ndarray,
    x0: float,
    y0: float,
    gain: float,
    sat_cut: float,
    datasec_bounds: Tuple[int, int, int, int],
    half: int = 12,
    search_rad: int = 8,
    edge_margin: int = 20,
) -> Optional[Dict]:
    """Measure non-target star stamp (Moffat2D, EllGauss2D, WinGauss, aperture flux, saturation flag)."""
    dx0, dx1, dy0, dy1 = datasec_bounds
    ix0, iy0 = int(round(x0)), int(round(y0))
    if ix0 < dx0 + edge_margin or ix0 >= dx1 - edge_margin or iy0 < dy0 + edge_margin or iy0 >= dy1 - edge_margin:
        return None
    sy0, sy1 = max(dy0 + 5, iy0 - search_rad), min(dy1 - 5, iy0 + search_rad + 1)
    sx0, sx1 = max(dx0 + 5, ix0 - search_rad), min(dx1 - 5, ix0 + search_rad + 1)
    patch_s = img[sy0:sy1, sx0:sx1]
    if patch_s.size == 0 or not np.all(np.isfinite(patch_s)):
        return None
    # Smooth slightly to find stellar peak rather than cosmic ray
    sm = gaussian_filter(patch_s, 1.0)
    ry, rx = np.unravel_index(np.argmax(sm), sm.shape)
    ix, iy = sx0 + int(rx), sy0 + int(ry)
    if ix - half < dx0 + 10 or ix + half >= dx1 - 10 or iy - half < dy0 + 10 or iy + half >= dy1 - 10:
        return None
    stamp = img[iy - half : iy + half + 1, ix - half : ix + half + 1].copy()
    if not np.all(np.isfinite(stamp)):
        return None

    grid = np.arange(-half, half + 1)
    yy, xx = np.meshgrid(grid, grid, indexing="ij")
    rr = np.hypot(xx, yy)

    bg = float(np.median(stamp[rr >= 9.0]))
    bg_rms = max(float(1.4826 * np.median(np.abs(stamp[rr >= 9.0] - bg))), 1.0)
    sub = stamp - bg
    peak_raw = float(np.max(stamp[half - 2 : half + 3, half - 2 : half + 3]))
    peak_sub = peak_raw - bg
    flux_r6 = float(sub[rr <= 6.0].sum())
    flux_r8 = float(sub[rr <= 8.0].sum())
    snr = peak_sub / bg_rms
    n_sat_pix = int(np.sum(stamp[rr <= 5.0] >= sat_cut))

    # Windowed Gaussian centroid (sigma = 1.8 pix for CFH12K ~3.5-4.5 pix FWHM)
    dx_w, dy_w = 0.0, 0.0
    for _ in range(10):
        w = np.exp(-0.5 * ((xx - dx_w) ** 2 + (yy - dy_w) ** 2) / 1.8 ** 2) * sub
        sw = float(w.sum())
        if sw <= 0:
            break
        dx_w = float((w * xx).sum() / sw)
        dy_w = float((w * yy).sum() / sw)

    m_fit = rr <= 8.5
    xm, ym, zm = xx[m_fit], yy[m_fit], stamp[m_fit]
    sig_pix = np.sqrt(bg_rms ** 2 + np.maximum(zm - bg, 0.0) / max(gain, 0.5))

    x_mof = y_mof = err_mx = err_my = fwhm_m = ell_m = beta_m = np.nan
    dx_m = dy_m = np.nan
    try:
        def m2d(c, amp, xc, yc, ax, ay, th, beta, b0):
            x, y = c
            ct, st = np.cos(th), np.sin(th)
            xr = (x - xc) * ct + (y - yc) * st
            yr = -(x - xc) * st + (y - yc) * ct
            return b0 + amp * (1.0 + (xr / ax) ** 2 + (yr / ay) ** 2) ** (-beta)

        p0 = [max(peak_sub, 50.0), np.clip(dx_w, -3, 3), np.clip(dy_w, -3, 3), 2.2, 2.0, 0.2, 3.0, bg]
        bnds = ([0, -4.5, -4.5, 0.5, 0.5, -np.pi, 1.2, bg - 5000], [1e7, 4.5, 4.5, 10, 10, np.pi, 15.0, bg + 5000])
        popt, pcov = curve_fit(m2d, (xm, ym), zm, p0=p0, sigma=sig_pix, absolute_sigma=True, bounds=bnds, maxfev=6000)
        dx_m, dy_m = float(popt[1]), float(popt[2])
        x_mof, y_mof = ix + dx_m, iy + dy_m
        err_mx, err_my = float(np.sqrt(max(pcov[1, 1], 0.0))), float(np.sqrt(max(pcov[2, 2], 0.0)))
        ax, ay = float(popt[3]), float(popt[4])
        sf = 2.0 * math.sqrt(2.0 ** (1.0 / float(popt[6])) - 1.0)
        fwhm_m = sf * math.sqrt(ax * ay)
        ell_m = 1.0 - min(ax, ay) / max(ax, ay)
        beta_m = float(popt[6])
    except Exception:
        pass

    x_eg = y_eg = err_gx = err_gy = np.nan
    try:
        def g2d(c, amp, xc, yc, sx, sy, th, b0):
            x, y = c
            ct, st = np.cos(th), np.sin(th)
            xr = (x - xc) * ct + (y - yc) * st
            yr = -(x - xc) * st + (y - yc) * ct
            return b0 + amp * np.exp(-0.5 * ((xr / sx) ** 2 + (yr / sy) ** 2))

        p0 = [max(peak_sub, 50.0), np.clip(dx_w, -3, 3), np.clip(dy_w, -3, 3), 1.6, 1.5, 0.2, bg]
        bnds = ([0, -4.5, -4.5, 0.5, 0.5, -np.pi, bg - 5000], [1e7, 4.5, 4.5, 10, 10, np.pi, bg + 5000])
        popt, pcov = curve_fit(g2d, (xm, ym), zm, p0=p0, sigma=sig_pix, absolute_sigma=True, bounds=bnds, maxfev=6000)
        x_eg, y_eg = ix + float(popt[1]), iy + float(popt[2])
        err_gx, err_gy = float(np.sqrt(max(pcov[1, 1], 0.0))), float(np.sqrt(max(pcov[2, 2], 0.0)))
    except Exception:
        pass

    return {
        "ix": ix, "iy": iy,
        "peak_raw": peak_raw, "peak_sub": peak_sub,
        "bg": bg, "bg_rms": bg_rms,
        "flux_r6": flux_r6, "flux_r8": flux_r8,
        "snr": snr, "n_sat_pix": n_sat_pix,
        "x_win": ix + dx_w, "y_win": iy + dy_w,
        "x_mof": x_mof, "y_mof": y_mof, "dx_mof": dx_m, "dy_mof": dy_m,
        "err_mx": err_mx, "err_my": err_my,
        "fwhm_m": fwhm_m, "ell_m": ell_m, "beta_m": beta_m,
        "x_eg": x_eg, "y_eg": y_eg, "err_gx": err_gx, "err_gy": err_gy,
        "stamp_sub": sub,
    }


def build_plate_X(
    x: np.ndarray,
    y: np.ndarray,
    deg: int,
    bp_rp: Optional[np.ndarray] = None,
    gmag: Optional[np.ndarray] = None,
) -> np.ndarray:
    xn = (np.asarray(x, dtype=float) - 1024.0) / 1000.0
    yn = (np.asarray(y, dtype=float) - 2048.0) / 2000.0
    cols = [(xn ** i) * (yn ** j) for i in range(deg + 1) for j in range(deg + 1 - i)]
    if bp_rp is not None:
        cols.append(np.asarray(bp_rp, dtype=float) - 1.5)
    if gmag is not None:
        cols.append(np.asarray(gmag, dtype=float) - 16.0)
    return np.column_stack(cols)


def run_loo_for_model(
    df_c: pd.DataFrame,
    x_col: str,
    y_col: str,
    ex_col: str,
    ey_col: str,
    deg: int,
    use_color: bool,
    use_mag: bool,
    pixscale_mas: float,
    huber: bool = True,
    sigma0_mas: float = 8.0,
) -> Dict:
    n = len(df_c)
    xs = df_c[x_col].to_numpy(dtype=float)
    ys = df_c[y_col].to_numpy(dtype=float)
    xi_true = df_c["xi_true_mas"].to_numpy(dtype=float)
    eta_true = df_c["eta_true_mas"].to_numpy(dtype=float)
    bp_rp = df_c["bp_rp"].to_numpy(dtype=float) if use_color else None
    gmag = df_c["phot_g_mean_mag"].to_numpy(dtype=float) if use_mag else None
    X_all = build_plate_X(xs, ys, deg=deg, bp_rp=bp_rp, gmag=gmag)
    if n <= X_all.shape[1] + 3:
        return {"ok": False, "n": n, "p": X_all.shape[1]}

    ex_mas = df_c[ex_col].to_numpy(dtype=float) * pixscale_mas
    ey_mas = df_c[ey_col].to_numpy(dtype=float) * pixscale_mas
    g_sig = df_c["gaia_sig1d_mas"].to_numpy(dtype=float)
    sig_tot = np.sqrt(0.5 * (ex_mas ** 2 + ey_mas ** 2) + g_sig ** 2 + sigma0_mas ** 2)
    base_w = 1.0 / (sig_tot ** 2)

    # Full fit (still strictly non-target!)
    full_fit = fit_plate_model(X_all, xi_true, eta_true, base_w, huber=huber)
    # Local plate Jacobian approx (linear term magnitude)
    # Strict LOO predictions
    res_loo = np.zeros((n, 2), dtype=float)
    cov_form_list = []
    for i in range(n):
        m = np.ones(n, dtype=bool)
        m[i] = False
        f_i = fit_plate_model(X_all[m], xi_true[m], eta_true[m], base_w[m], huber=huber)
        pred_i, cov_plate_i = predict_plate_with_cov(f_i, X_all[i])
        res_loo[i, 0] = pred_i[0] - xi_true[i]
        res_loo[i, 1] = pred_i[1] - eta_true[i]
        c_cent = np.diag([ex_mas[i] ** 2, ey_mas[i] ** 2])
        c_gaia = np.array(df_c["gaia_cov_2x2"].iloc[i], dtype=float)
        cov_form_list.append(c_cent + cov_plate_i + c_gaia)

    mad_xi = float(1.4826 * np.median(np.abs(res_loo[:, 0])))
    mad_eta = float(1.4826 * np.median(np.abs(res_loo[:, 1])))
    rms_xi = float(np.sqrt(np.mean(res_loo[:, 0] ** 2)))
    rms_eta = float(np.sqrt(np.mean(res_loo[:, 1] ** 2)))
    floor_info = calibrate_2d_floor(res_loo, cov_form_list)

    # Color slope if included
    col_idx = X_all.shape[1] - (2 if (use_color and use_mag) else 1) if use_color else None
    color_slope = None
    if use_color and col_idx is not None:
        color_slope = {
            "c_xi_mas_per_mag": float(full_fit["b_xi"][col_idx]),
            "c_xi_err": float(math.sqrt(max(full_fit["cov_b_xixi"][col_idx, col_idx], 0.0))),
            "c_eta_mas_per_mag": float(full_fit["b_eta"][col_idx]),
            "c_eta_err": float(math.sqrt(max(full_fit["cov_b_ee"][col_idx, col_idx], 0.0))),
        }
    mag_slope = None
    if use_mag:
        midx = X_all.shape[1] - 1
        mag_slope = {
            "m_xi_mas_per_mag": float(full_fit["b_xi"][midx]),
            "m_xi_err": float(math.sqrt(max(full_fit["cov_b_xixi"][midx, midx], 0.0))),
            "m_eta_mas_per_mag": float(full_fit["b_eta"][midx]),
            "m_eta_err": float(math.sqrt(max(full_fit["cov_b_ee"][midx, midx], 0.0))),
        }

    # Red color-matched subset
    m_red = (df_c["bp_rp"].to_numpy() >= 1.9) & (df_c["bp_rp"].to_numpy() <= 2.9)
    red_stats = {"n_red": int(m_red.sum())}
    if m_red.sum() >= 3:
        rr = res_loo[m_red]
        red_stats.update({
            "mean_xi_mas": float(np.mean(rr[:, 0])),
            "se_xi_mas": float(np.std(rr[:, 0], ddof=1) / math.sqrt(len(rr))),
            "mean_eta_mas": float(np.mean(rr[:, 1])),
            "se_eta_mas": float(np.std(rr[:, 1], ddof=1) / math.sqrt(len(rr))),
            "mad_xi_mas": float(1.4826 * np.median(np.abs(rr[:, 0]))),
            "mad_eta_mas": float(1.4826 * np.median(np.abs(rr[:, 1]))),
            "median_d2": float(np.median(floor_info["d2_values"][m_red])),
        })

    return {
        "ok": True,
        "n_ref": n,
        "n_params": int(X_all.shape[1]),
        "dof": int(full_fit["dof"]),
        "loo_mad_xi_mas": mad_xi,
        "loo_mad_eta_mas": mad_eta,
        "loo_rms_xi_mas": rms_xi,
        "loo_rms_eta_mas": rms_eta,
        "sigma_floor_xi_mas": floor_info["sigma_floor_xi_mas"],
        "sigma_floor_eta_mas": floor_info["sigma_floor_eta_mas"],
        "rho_floor": floor_info["rho_floor"],
        "sigma_floor_cons_xi_mas": floor_info["sigma_floor_cons_xi_mas"],
        "sigma_floor_cons_eta_mas": floor_info["sigma_floor_cons_eta_mas"],
        "S_floor": floor_info["S_floor"].tolist(),
        "S_floor_cons": floor_info["S_floor_cons"].tolist(),
        "d2_median": floor_info["d2_median"],
        "d2_mean": floor_info["d2_mean"],
        "frac_gt_chi2_95": floor_info["frac_gt_chi2_95"],
        "color_slope": color_slope,
        "mag_slope": mag_slope,
        "red_controls": red_stats,
        "res_loo": res_loo,
        "d2_values": floor_info["d2_values"],
        "full_fit": full_fit,
    }


def main() -> None:
    lock = json.loads(Path("cfh2000/protocol.lock.json").read_text())
    gaia = pd.read_parquet("cfh2000/data/gaia_dr4_locked_field.parquet")
    tgt_row = gaia[gaia["is_target"]].iloc[0]
    ra0, dec0 = float(tgt_row["ra"]), float(tgt_row["dec"])
    tgt_g = float(tgt_row["phot_g_mean_mag"])
    tgt_rp = float(tgt_row["phot_rp_mean_mag"])
    tgt_bprp = float(tgt_row["bp_rp"])

    # Strictly non-target Gaia subset
    gaia_nt = gaia[~gaia["is_target"]].copy().reset_index(drop=True)
    gaia_clean_nt = gaia_nt[gaia_nt["is_clean_control_candidate"]].copy().reset_index(drop=True)

    cal_summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "protocol_sha256": lock["protocol_sha256"],
        "target_blinded": True,
        "target_blind_mask_radius_pix": 75,
        "frames": {},
    }

    for prod, fpath_s, is_raw in CHIPS:
        fpath = Path(fpath_s)
        print(f"\n==================== {prod} ({fpath.name}) ====================")
        with fits.open(fpath) as hdul:
            hdu = hdul[1]
            hdr = hdu.header
            img_orig = hdu.data.astype(np.float64)

        ov_info = None
        if is_raw:
            img, ov_info = preprocess_raw_overscan(img_orig, hdr)
        else:
            img = img_orig.copy()

        ny, nx = img.shape
        datasec = hdr.get("DATASEC", "[6:2049,5:4100]")
        dsec_bounds = parse_sec(datasec)
        gain = float(hdr.get("GAIN", 1.7))
        sat_hdr = float(hdr.get("SATURATE", 65535.0))
        exptime = float(hdr.get("EXPTIME", 0.0))
        mjd_start = float(hdr.get("MJD-OBS"))
        mjd_mid = mjd_start + 0.5 * exptime / 86400.0
        tg = timing_and_geometry(mjd_mid - 0.5 * exptime / 86400.0, exptime, ra0, dec0)

        # Propagate strictly non-target Gaia stars + target predicted coordinate (ONLY to mask it!)
        xi_nt, eta_nt, pf_ra_nt, pf_dec_nt, dt_yr = propagate_gaia_dr4(gaia_nt, mjd_mid, ra0, dec0)
        xi_tgt_pred, eta_tgt_pred, pf_ra_t, pf_dec_t, _ = propagate_gaia_dr4(
            gaia[gaia["is_target"]], mjd_mid, ra0, dec0
        )

        # Solve initial affine strictly on non-target bright stars
        aff = solve_initial_affine_blind(img, hdr, gaia_nt, xi_nt, eta_nt, dsec_bounds)
        cx, cy = aff["cx_from_xi_eta_as"], aff["cy_from_xi_eta_as"]
        tx_pred = cx[0] + cx[1] * (float(xi_tgt_pred[0]) / 1000.0) + cx[2] * (float(eta_tgt_pred[0]) / 1000.0)
        ty_pred = cy[0] + cy[1] * (float(xi_tgt_pred[0]) / 1000.0) + cy[2] * (float(eta_tgt_pred[0]) / 1000.0)
        dx_edge = min(tx_pred - dsec_bounds[0], dsec_bounds[1] - 1 - tx_pred)
        dy_edge = min(ty_pred - dsec_bounds[2], dsec_bounds[3] - 1 - ty_pred)

        # HARD BLIND MASK: NaN out all pixels within r <= 75 pix (~15.3") of EPIC 211904757!
        yy_f, xx_f = np.ogrid[:ny, :nx]
        blind_mask = (xx_f - tx_pred) ** 2 + (yy_f - ty_pred) ** 2 <= 75.0 ** 2
        img_blind = img.copy()
        img_blind[blind_mask] = np.nan

        print(
            f"  Epoch={tg['epoch_jyr_tcb']:.4f} (dt={dt_yr:.3f} yr), exp={exptime}s, "
            f"airmass={hdr.get('AIRMASS')}, scale={aff['pixscale_arcsec']:.4f}\"/px, "
            f"blind_tgt_xy=({tx_pred:.1f},{ty_pred:.1f}), edge_margin=({dx_edge:.1f},{dy_edge:.1f})px"
        )

        # Measure ALL clean non-target control candidates inside chip (including bright saturated ones for linearity curve!)
        xi_c, eta_c, pfra_c, pfdec_c, _ = propagate_gaia_dr4(gaia_clean_nt, mjd_mid, ra0, dec0)
        px_c = cx[0] + cx[1] * (xi_c / 1000.0) + cx[2] * (eta_c / 1000.0)
        py_c = cy[0] + cy[1] * (xi_c / 1000.0) + cy[2] * (eta_c / 1000.0)

        # Effective saturation threshold (for raw overscan-subtracted, sat is sat_hdr - overscan)
        sat_eff = sat_hdr - (ov_info["overscan_median_adu"] if ov_info else 0.0)

        rows = []
        stamps_sub = []
        for idx in range(len(gaia_clean_nt)):
            x_p, y_p = float(px_c[idx]), float(py_c[idx])
            if not (dsec_bounds[0] + 20 <= x_p < dsec_bounds[1] - 20 and dsec_bounds[2] + 20 <= y_p < dsec_bounds[3] - 20):
                continue
            m = measure_parametric_star(img_blind, x_p, y_p, gain, sat_cut=0.95 * sat_eff, datasec_bounds=dsec_bounds)
            if m is None:
                continue
            row_g = gaia_clean_nt.iloc[idx]
            C_g = propagate_gaia_cov_2x2(row_g, dt_yr, float(pfra_c[idx]), float(pfdec_c[idx]))
            sig_g1d = math.sqrt(0.5 * (C_g[0, 0] + C_g[1, 1]))
            # Rough R-band proxy from Gaia G_RP and BP-RP (for linearity curve only, empirical!)
            rp_mag = float(row_g["phot_rp_mean_mag"]) if pd.notna(row_g["phot_rp_mean_mag"]) else float(row_g["phot_g_mean_mag"]) - 0.5
            r_proxy = rp_mag + 0.35 * float(row_g["bp_rp"])
            rec = {
                "source_id": int(row_g["source_id"]),
                "phot_g_mean_mag": float(row_g["phot_g_mean_mag"]),
                "phot_rp_mean_mag": rp_mag,
                "bp_rp": float(row_g["bp_rp"]),
                "r_proxy": r_proxy,
                "parallax": float(row_g["parallax"]),
                "xi_true_mas": float(xi_c[idx]),
                "eta_true_mas": float(eta_c[idx]),
                "gaia_sig1d_mas": sig_g1d,
                "gaia_cov_2x2": C_g.tolist(),
                "x_pred": x_p, "y_pred": y_p,
                "ix": m["ix"], "iy": m["iy"],
                "peak_raw": m["peak_raw"], "peak_sub": m["peak_sub"],
                "bg": m["bg"], "bg_rms": m["bg_rms"],
                "flux_r6": m["flux_r6"], "flux_r8": m["flux_r8"],
                "snr": m["snr"], "n_sat_pix": m["n_sat_pix"],
                "x_win": m["x_win"], "y_win": m["y_win"],
                "x_mof": m["x_mof"], "y_mof": m["y_mof"],
                "dx_mof": m["dx_mof"], "dy_mof": m["dy_mof"],
                "err_mx": m["err_mx"], "err_my": m["err_my"],
                "fwhm_m": m["fwhm_m"], "ell_m": m["ell_m"], "beta_m": m["beta_m"],
                "x_eg": m["x_eg"], "y_eg": m["y_eg"],
                "err_gx": m["err_gx"], "err_gy": m["err_gy"],
            }
            rows.append(rec)
            stamps_sub.append(m["stamp_sub"])

        df_all = pd.DataFrame(rows)
        # Empirical linearity & saturation audit purely on control stars
        # Use clean moderate-SNR unsaturated stars (peak_raw < 0.45 * sat_eff, snr > 25, finite fwhm)
        m_lin_ref = (
            (df_all["peak_raw"] < 0.45 * sat_eff)
            & (df_all["snr"] >= 25.0)
            & (df_all["flux_r6"] > 500.0)
            & df_all["fwhm_m"].notna()
            & (df_all["fwhm_m"] > 1.8)
            & (df_all["fwhm_m"] < 8.0)
        )
        med_fwhm = float(df_all.loc[m_lin_ref, "fwhm_m"].median()) if m_lin_ref.sum() >= 5 else float("nan")
        med_ell = float(df_all.loc[m_lin_ref, "ell_m"].median()) if m_lin_ref.sum() >= 5 else float("nan")
        med_bg = float(df_all.loc[m_lin_ref, "bg"].median()) if m_lin_ref.sum() >= 5 else float("nan")
        med_bg_rms = float(df_all.loc[m_lin_ref, "bg_rms"].median()) if m_lin_ref.sum() >= 5 else float("nan")

        # Fit empirical instrumental R zero point & peak-per-flux on linear stars:
        # m_inst = -2.5 log10(flux_r6) = ZP_inst + 1.0 * r_proxy + c_col * (bp_rp - 1.5)
        lin_audit = {
            "sat_eff_adu": sat_eff,
            "n_detected_controls": int(len(df_all)),
            "n_lin_ref_controls": int(m_lin_ref.sum()),
            "median_fwhm_pix": med_fwhm,
            "median_fwhm_arcsec": med_fwhm * aff["pixscale_arcsec"] if np.isfinite(med_fwhm) else None,
            "median_ell": med_ell,
            "median_bg_adu": med_bg,
            "median_bg_rms_adu": med_bg_rms,
        }
        if m_lin_ref.sum() >= 8:
            dlin = df_all.loc[m_lin_ref].copy()
            # Fit peak_sub and flux_r6 vs (r_proxy, bp_rp)
            # log10(peak_sub) = a0 - 0.4 * G_RP + a1 * (bp_rp - 1.5)
            y_pk = np.log10(np.maximum(dlin["peak_sub"].to_numpy(), 1.0)) + 0.4 * dlin["phot_rp_mean_mag"].to_numpy()
            y_fl = np.log10(np.maximum(dlin["flux_r6"].to_numpy(), 1.0)) + 0.4 * dlin["phot_rp_mean_mag"].to_numpy()
            X_ph = np.column_stack([np.ones(len(dlin)), dlin["bp_rp"].to_numpy() - 1.5])
            bp_pk, *_ = np.linalg.lstsq(X_ph, y_pk, rcond=None)
            bp_fl, *_ = np.linalg.lstsq(X_ph, y_fl, rcond=None)
            # Predict EPIC 211904757 peak_sub and peak_raw blindly from Gaia (G_RP=13.517, bp_rp=2.404)!
            log_pk_tgt = float(bp_pk[0] + bp_pk[1] * (tgt_bprp - 1.5) - 0.4 * tgt_rp)
            pred_pk_sub_tgt = 10.0 ** log_pk_tgt
            pred_pk_raw_tgt = pred_pk_sub_tgt + med_bg
            log_fl_tgt = float(bp_fl[0] + bp_fl[1] * (tgt_bprp - 1.5) - 0.4 * tgt_rp)
            pred_fl_tgt = 10.0 ** log_fl_tgt

            # Check empirical non-linearity across brightness bins (peak_raw / sat_eff)
            df_all["pred_flux_lin"] = 10.0 ** (bp_fl[0] + bp_fl[1] * (df_all["bp_rp"] - 1.5) - 0.4 * df_all["phot_rp_mean_mag"])
            df_all["flux_ratio_obs_over_lin"] = df_all["flux_r6"] / df_all["pred_flux_lin"]
            bins = [(0, 10000), (10000, 25000), (25000, 40000), (40000, 52000), (52000, 62000), (62000, 1e9)]
            bin_stats = []
            for lo, hi in bins:
                mb_i = (df_all["peak_raw"] >= lo) & (df_all["peak_raw"] < hi) & (df_all["snr"] >= 15)
                if mb_i.sum() >= 2:
                    bin_stats.append({
                        "peak_raw_range": [lo, hi],
                        "n": int(mb_i.sum()),
                        "med_flux_ratio": float(df_all.loc[mb_i, "flux_ratio_obs_over_lin"].median()),
                        "med_fwhm_pix": float(df_all.loc[mb_i, "fwhm_m"].median()),
                        "frac_sat_pix": float((df_all.loc[mb_i, "n_sat_pix"] > 0).mean()),
                    })
            lin_audit.update({
                "zp_rp_flux_r6_mag": float(2.5 * bp_fl[0]),
                "color_term_rp_to_R": float(-2.5 * bp_fl[1]),
                "blind_predicted_target_peak_sub_adu": pred_pk_sub_tgt,
                "blind_predicted_target_peak_raw_adu": pred_pk_raw_tgt,
                "blind_predicted_target_sat_fraction": pred_pk_raw_tgt / sat_eff,
                "blind_predicted_target_flux_r6_adu": pred_fl_tgt,
                "blind_predicted_target_snr": pred_pk_sub_tgt / max(med_bg_rms, 1.0),
                "blind_target_linear_verdict": "LINEAR_UNSATURATED" if pred_pk_raw_tgt < 0.75 * sat_eff else "SATURATED_NONLINEAR",
                "linearity_bins": bin_stats,
            })
            print(
                f"  PSF FWHM={med_fwhm:.2f} pix ({med_fwhm*aff['pixscale_arcsec']:.2f}\"), ell={med_ell:.3f}, "
                f"bg={med_bg:.1f}+/-{med_bg_rms:.1f} ADU"
            )
            print(
                f"  BLIND target prediction: peak_raw={pred_pk_raw_tgt:.0f} ADU "
                f"({100*pred_pk_raw_tgt/sat_eff:.1f}% of sat={sat_eff:.0f}), SNR~{pred_pk_sub_tgt/med_bg_rms:.0f} "
                f"-> {lin_audit['blind_target_linear_verdict']}"
            )

        # Select clean linear control stars for astrometric calibration (identical cuts!)
        # Linear ceiling: < 0.80 * sat_eff (and n_sat_pix == 0)
        lin_peak_max = min(50000.0, 0.80 * sat_eff)
        m_clean = (
            (df_all["peak_raw"] < lin_peak_max)
            & (df_all["n_sat_pix"] == 0)
            & (df_all["snr"] >= 30.0)
            & (df_all["flux_r6"] > 500.0)
            & df_all["x_mof"].notna()
            & df_all["x_eg"].notna()
            & (df_all["fwhm_m"] >= 0.65 * med_fwhm)
            & (df_all["fwhm_m"] <= 1.45 * med_fwhm)
            & (df_all["err_mx"] < 0.25)
            & (df_all["err_my"] < 0.25)
        )
        # Keep indices into stamps_sub
        clean_idx = np.where(m_clean.to_numpy())[0]
        df_c = df_all.iloc[clean_idx].copy().reset_index(drop=True)
        stamps_c = [stamps_sub[k] for k in clean_idx]
        print(f"  Clean linear controls (SNR>=30, peak<{lin_peak_max:.0f}): N={len(df_c)}")

        # Build out-of-sample EmpPSF centroids for all clean controls!
        half = 12
        grid = np.arange(-half, half + 1)
        yy, xx = np.meshgrid(grid, grid, indexing="ij")
        rr = np.hypot(xx, yy)

        # Bright PSF stars: SNR >= 80 (or top 25 controls if fewer than 12 have SNR>=80)
        snr_arr = df_c["snr"].to_numpy()
        psf_mask = snr_arr >= 80.0
        if psf_mask.sum() < 12:
            thr = np.sort(snr_arr)[::-1][min(24, len(snr_arr) - 1)] if len(snr_arr) > 0 else 80.0
            psf_mask = snr_arr >= thr
        psf_indices = np.where(psf_mask)[0]

        # Pre-center PSF star stamps using Moffat centroids
        cen_stamps = []
        psf_x = []
        psf_y = []
        psf_flux = []
        psf_idx_map = {}
        for j, ci in enumerate(psf_indices):
            st = stamps_c[ci]
            dx_m = float(df_c["dx_mof"].iloc[ci])
            dy_m = float(df_c["dy_mof"].iloc[ci])
            shifted = nd_shift(st, (-dy_m, -dx_m), order=3, mode="constant")
            norm = float(shifted[rr <= 6.0].sum())
            if norm > 0:
                cen_stamps.append(shifted / norm)
                psf_x.append(float(df_c["x_mof"].iloc[ci]))
                psf_y.append(float(df_c["y_mof"].iloc[ci]))
                psf_flux.append(float(df_c["flux_r6"].iloc[ci]))
                psf_idx_map[int(ci)] = len(cen_stamps) - 1
        cen_stamps_arr = np.asarray(cen_stamps, dtype=float)
        psf_x_arr = np.asarray(psf_x, dtype=float)
        psf_y_arr = np.asarray(psf_y, dtype=float)
        psf_flux_arr = np.asarray(psf_flux, dtype=float)

        x_emp = np.full(len(df_c), np.nan)
        y_emp = np.full(len(df_c), np.nan)
        ex_emp = np.full(len(df_c), np.nan)
        ey_emp = np.full(len(df_c), np.nan)
        chi2_emp = np.full(len(df_c), np.nan)

        if len(cen_stamps_arr) >= 6:
            for ci in range(len(df_c)):
                ex_j = psf_idx_map.get(ci, None)
                mask_p = np.ones(len(psf_x_arr), dtype=bool)
                if ex_j is not None:
                    mask_p[ex_j] = False
                a = cen_stamps_arr[mask_p]
                m_med = np.median(a, axis=0)
                scat = 1.4826 * np.median(np.abs(a - m_med), axis=0)
                clip_w = 2.8 * np.maximum(scat, 5e-5)
                d = np.hypot(df_c["x_mof"].iloc[ci] - psf_x_arr[mask_p], df_c["y_mof"].iloc[ci] - psf_y_arr[mask_p])
                w = np.sqrt(np.maximum(psf_flux_arr[mask_p], 1.0)) / (1.0 + (d / 1200.0) ** 2)
                tmpl = m_med + np.average(np.clip(a - m_med, -clip_w, clip_w), axis=0, weights=w)
                tmpl = np.where(rr <= 10.5, tmpl, 0.0)
                nrm = float(tmpl[rr <= 6.0].sum())
                if nrm > 0:
                    tmpl /= nrm
                try:
                    xe, ye, exe, eye, _, c2 = fit_empirical_psf_centroid(
                        stamps_c[ci], tmpl,
                        int(df_c["ix"].iloc[ci]), int(df_c["iy"].iloc[ci]),
                        float(df_c["flux_r6"].iloc[ci]),
                        float(df_c["dx_mof"].iloc[ci]), float(df_c["dy_mof"].iloc[ci]),
                        float(df_c["bg_rms"].iloc[ci]), gain=gain, half=half,
                    )
                    x_emp[ci], y_emp[ci], ex_emp[ci], ey_emp[ci], chi2_emp[ci] = xe, ye, exe, eye, c2
                except Exception:
                    pass

        df_c["x_emp"] = x_emp
        df_c["y_emp"] = y_emp
        df_c["err_ex"] = ex_emp
        df_c["err_ey"] = ey_emp
        df_c["chi2_emp"] = chi2_emp

        # Filter to finite EmpPSF rows
        df_c = df_c[df_c["x_emp"].notna() & (df_c["err_ex"] < 0.25) & (df_c["err_ey"] < 0.25)].copy().reset_index(drop=True)
        pix_mas = aff["pixscale_arcsec"] * 1000.0

        # Evaluate model ladder strictly by LOO on non-target controls
        models = {}
        for mname, xc, yc, exc, eyc, deg, ucol, umag, hub in [
            ("emp_deg1_nocol", "x_emp", "y_emp", "err_ex", "err_ey", 1, False, False, True),
            ("emp_deg2_nocol", "x_emp", "y_emp", "err_ex", "err_ey", 2, False, False, True),
            ("emp_deg2_col", "x_emp", "y_emp", "err_ex", "err_ey", 2, True, False, True),
            ("emp_deg2_col_mag", "x_emp", "y_emp", "err_ex", "err_ey", 2, True, True, True),
            ("emp_deg3_nocol", "x_emp", "y_emp", "err_ex", "err_ey", 3, False, False, True),
            ("emp_deg3_col", "x_emp", "y_emp", "err_ex", "err_ey", 3, True, False, True),
            ("emp_deg3_col_mag", "x_emp", "y_emp", "err_ex", "err_ey", 3, True, True, True),
            ("emp_deg3_col_wls", "x_emp", "y_emp", "err_ex", "err_ey", 3, True, False, False),
            ("emp_deg4_col", "x_emp", "y_emp", "err_ex", "err_ey", 4, True, False, True),
            ("mof_deg3_col", "x_mof", "y_mof", "err_mx", "err_my", 3, True, False, True),
            ("eg_deg3_col", "x_eg", "y_eg", "err_gx", "err_gy", 3, True, False, True),
            ("mof_deg2_col", "x_mof", "y_mof", "err_mx", "err_my", 2, True, False, True),
        ]:
            res_m = run_loo_for_model(df_c, xc, yc, exc, eyc, deg, ucol, umag, pix_mas, huber=hub)
            if res_m.get("ok"):
                # Strip large arrays for JSON summary
                summary_m = {k: v for k, v in res_m.items() if k not in ("res_loo", "d2_values", "full_fit")}
                models[mname] = summary_m
                print(
                    f"    {mname:18s}: N={res_m['n_ref']:3d} dof={res_m['dof']:3d} "
                    f"LOO_MAD=({res_m['loo_mad_xi_mas']:5.2f},{res_m['loo_mad_eta_mas']:5.2f}) "
                    f"RMS=({res_m['loo_rms_xi_mas']:5.2f},{res_m['loo_rms_eta_mas']:5.2f}) "
                    f"floor=({res_m['sigma_floor_xi_mas']:5.2f},{res_m['sigma_floor_eta_mas']:5.2f}) mas"
                )
                if mname in ("emp_deg3_col", "emp_deg2_col") and res_m.get("color_slope"):
                    cs = res_m["color_slope"]
                    print(
                        f"      color_slope: ({cs['c_xi_mas_per_mag']:+.2f}+/-{cs['c_xi_err']:.2f}, "
                        f"{cs['c_eta_mas_per_mag']:+.2f}+/-{cs['c_eta_err']:.2f}) mas/mag; "
                        f"red_ctrl(N={res_m['red_controls']['n_red']}): {res_m['red_controls']}"
                    )

        # Choose frozen primary degree strictly by minimum 2D LOO MAD among {emp_deg2_col, emp_deg3_col}
        # per PROTOCOL §4.3
        cand_prim = [m for m in ("emp_deg2_col", "emp_deg3_col") if m in models]
        prim_name = min(
            cand_prim,
            key=lambda m: math.hypot(models[m]["loo_mad_xi_mas"], models[m]["loo_mad_eta_mas"]),
        ) if cand_prim else None

        # Run full LOO detail + Spearman diagnostics + Shapiro normality on chosen primary model
        prim_diag = {}
        if prim_name is not None:
            deg_p = 3 if "deg3" in prim_name else 2
            res_p = run_loo_for_model(df_c, "x_emp", "y_emp", "err_ex", "err_ey", deg_p, True, False, pix_mas, huber=True)
            df_c["loo_res_xi_mas"] = res_p["res_loo"][:, 0]
            df_c["loo_res_eta_mas"] = res_p["res_loo"][:, 1]
            df_c["loo_d2"] = res_p["d2_values"]
            # Spearman trend audits
            sp_audits = {}
            subpx = df_c["x_emp"].to_numpy() % 1.0
            subpy = df_c["y_emp"].to_numpy() % 1.0
            for cname, arr_v in [
                ("x_emp", df_c["x_emp"].to_numpy()),
                ("y_emp", df_c["y_emp"].to_numpy()),
                ("G_mag", df_c["phot_g_mean_mag"].to_numpy()),
                ("bp_rp", df_c["bp_rp"].to_numpy()),
                ("peak_raw", df_c["peak_raw"].to_numpy()),
                ("parallax", df_c["parallax"].to_numpy()),
                ("subpix_x", subpx),
                ("subpix_y", subpy),
            ]:
                r1, p1 = spearmanr(arr_v, res_p["res_loo"][:, 0])
                r2, p2 = spearmanr(arr_v, res_p["res_loo"][:, 1])
                sp_audits[cname] = {"rho_xi": float(r1), "p_xi": float(p1), "rho_eta": float(r2), "p_eta": float(p2)}
            sw_xi = shapiro(res_p["res_loo"][:, 0])
            sw_eta = shapiro(res_p["res_loo"][:, 1])
            prim_diag = {
                "chosen_primary_model": prim_name,
                "chosen_deg": deg_p,
                "spearman_audits": sp_audits,
                "shapiro_xi": {"W": float(sw_xi.statistic), "p": float(sw_xi.pvalue)},
                "shapiro_eta": {"W": float(sw_eta.statistic), "p": float(sw_eta.pvalue)},
                "b_xi": res_p["full_fit"]["b_xi"].tolist(),
                "b_eta": res_p["full_fit"]["b_eta"].tolist(),
                "cov_b_xixi": res_p["full_fit"]["cov_b_xixi"].tolist(),
                "cov_b_ee": res_p["full_fit"]["cov_b_ee"].tolist(),
                "cov_b_xe": res_p["full_fit"]["cov_b_xe"].tolist(),
            }
            # Save control LOO table + PSF template stars for frozen reproduction!
            df_c_save = df_c.drop(columns=["gaia_cov_2x2"])
            df_c_save.to_csv(f"cfh2000/results/controls_loo_{prod}.csv", index=False)

        # Also save linearity table (all detected controls including bright/saturated)
        df_all_save = df_all.drop(columns=["gaia_cov_2x2"])
        df_all_save.to_csv(f"cfh2000/results/linearity_controls_{prod}.csv", index=False)

        # Save PSF template star stack for frozen target measurement
        np.savez_compressed(
            f"cfh2000/data/frozen_psf_{prod}.npz",
            cen_stamps=cen_stamps_arr,
            psf_x=psf_x_arr,
            psf_y=psf_y_arr,
            psf_flux=psf_flux_arr,
        )

        # Usability verdict strictly from non-target audit!
        in_interior = bool(dx_edge >= 20.0 and dy_edge >= 20.0)
        is_linear = lin_audit.get("blind_target_linear_verdict") == "LINEAR_UNSATURATED"
        astrom_usable = bool(in_interior and is_linear and prim_name is not None)

        cal_summary["frames"][prod] = {
            "chip_file": str(fpath),
            "chip_sha256": sha256_file(fpath),
            "is_raw_cal1": is_raw,
            "overscan_info": ov_info,
            "exptime_s": exptime,
            "mjd_start_utc": mjd_start,
            "mjd_mid_utc": mjd_mid,
            "epoch_jyr_tcb": tg["epoch_jyr_tcb"],
            "dt_yr_from_2017_5": dt_yr,
            "airmass_hdr": hdr.get("AIRMASS"),
            "zenith_dist_deg": tg["zenith_dist_deg"],
            "sec_z": tg["sec_z"],
            "pa_zenith_deg": tg["pa_zenith_deg"],
            "antizenith_unit_en": tg["antizenith_unit_en"],
            "datasec": datasec,
            "datasec_bounds": list(dsec_bounds),
            "gain": gain,
            "saturate_hdr": sat_hdr,
            "initial_affine_blind": aff,
            "blind_target_pred_pix": [float(tx_pred), float(ty_pred)],
            "blind_target_edge_margin_pix": [float(dx_edge), float(dy_edge)],
            "linearity_and_psf_audit": lin_audit,
            "n_psf_template_stars": int(len(cen_stamps_arr)),
            "models": models,
            "primary_calibration": prim_diag,
            "blind_usability_verdict": {
                "target_in_active_interior": in_interior,
                "target_predicted_linear_unsaturated": is_linear,
                "usable_for_target_core_astrometry": astrom_usable,
                "usable_for_fixed_background_clearance": bool(in_interior and prim_name is not None),
            },
        }

    out_cal = Path("cfh2000/results/control_only_calibration.json")
    out_cal.write_text(json.dumps(cal_summary, indent=2) + "\n")

    # Lock the frozen calibration BEFORE touching target stamps!
    lock_files = [
        "cfh2000/results/control_only_calibration.json",
        "cfh2000/protocol.lock.json",
    ] + [f"cfh2000/data/frozen_psf_{p}.npz" for p, _, _ in CHIPS]
    cal_hashes = {f: sha256_file(Path(f)) for f in lock_files}
    cal_lock = {
        "locked_utc": datetime.now(timezone.utc).isoformat(),
        "stage": "pre_target_measurement_calibration_freeze",
        "target_measured_prior_to_lock": False,
        "calibration_sha256": cal_hashes["cfh2000/results/control_only_calibration.json"],
        "files_sha256": cal_hashes,
    }
    Path("cfh2000/calibration.lock.json").write_text(json.dumps(cal_lock, indent=2) + "\n")
    print(f"\nFrozen calibration locked at {cal_lock['locked_utc']} -> cfh2000/calibration.lock.json")


if __name__ == "__main__":
    main()
