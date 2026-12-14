#!/usr/bin/env python3
"""Properly audit the downloaded SODA cutouts (476857o, 476869o, 476881o, 531859p):
1. Print exact WCS / DETSEC / DATASEC headers of each HDU.
2. Detect real stellar sources (Gaussian-smoothed sigma=1.5, excluding cosmic rays/hot pixels/bad columns).
3. Perform strict one-to-one Gaia DR4 asterism matching (strictly excluding EPIC 211904757)
   requiring physical pixel scale 0.19-0.22"/pix to determine the TRUE sky footprint of every HDU.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.ndimage import gaussian_filter, maximum_filter


def detect_real_stars(img: np.ndarray, n_top: int = 50, border: int = 30) -> list[dict]:
    ny, nx = img.shape
    if ny < 2 * border + 10 or nx < 2 * border + 10:
        return []
    arr = np.asarray(img, dtype=np.float64)
    # Subtract column-wise median (handles raw CCD bias/amp gradients cleanly!)
    col_med = np.nanmedian(arr, axis=0)
    sub = arr - col_med[None, :]
    sub = np.where(np.isfinite(sub), sub, 0.0)
    mad = float(1.4826 * np.median(np.abs(sub)))
    mad = max(mad, 1.0)
    # Smooth to suppress single-pixel cosmic rays / hot pixels
    sm = gaussian_filter(sub, sigma=1.8)
    sm_mad = float(1.4826 * np.median(np.abs(sm)))
    sm_mad = max(sm_mad, 0.5)
    lm = maximum_filter(sm, size=19)
    peaks = (sm == lm) & (sm > 12.0 * sm_mad)
    peaks[:border, :] = False
    peaks[-border:, :] = False
    peaks[:, :border] = False
    peaks[:, -border:] = False
    ys, xs = np.where(peaks)
    if len(xs) == 0:
        return []
    vals = sm[ys, xs]
    order = np.argsort(vals)[::-1]
    stars = []
    yy, xx = np.mgrid[-10:11, -10:11]
    rr = np.hypot(xx, yy)
    for k in order:
        ix, iy = int(xs[k]), int(ys[k])
        patch = arr[iy - 10 : iy + 11, ix - 10 : ix + 11]
        bg = float(np.median(patch[rr >= 8.0]))
        ps = patch - bg
        pk = float(np.max(ps[8:13, 8:13]))
        # Reject single-pixel hot pixels / bad columns: check 3x3 sum vs center pixel
        c3 = float(np.sum(ps[9:12, 9:12]))
        if pk <= 0 or c3 / max(pk, 1.0) < 2.2:
            continue
        # Flux-weighted centroid in r<=5
        w = np.clip(ps, 0.0, None) * (rr <= 5.0)
        sw = float(w.sum())
        if sw <= 0:
            continue
        dx = float((w * xx).sum() / sw)
        dy = float((w * yy).sum() / sw)
        n_hm = int(np.sum(ps[rr <= 8.0] >= 0.5 * pk))
        fwhm_est = 2.0 * math.sqrt(max(n_hm, 1) / math.pi)
        if fwhm_est < 1.8:
            continue
        stars.append({
            "x": ix + dx,
            "y": iy + dy,
            "peak_raw": float(np.max(patch[8:13, 8:13])),
            "peak_sub": pk,
            "flux": float(ps[rr <= 6.0].sum()),
            "fwhm_pix_est": fwhm_est,
        })
        if len(stars) >= n_top:
            break
    return stars


def match_asterism_strict(
    stars: list[dict],
    gaia_df: pd.DataFrame,
    pixscale_nom: float = 0.204,
) -> dict:
    if len(stars) < 5:
        return {"matched": False, "reason": f"few_stars ({len(stars)})"}
    g = gaia_df[(~gaia_df["is_target"]) & (gaia_df["phot_g_mean_mag"] < 18.5)].copy()
    gx = g["xi_2000_mas"].to_numpy(dtype=float) / 1000.0
    gy = g["eta_2000_mas"].to_numpy(dtype=float) / 1000.0
    gmag = g["phot_g_mean_mag"].to_numpy(dtype=float)

    sx = np.array([s["x"] for s in stars], dtype=float)
    sy = np.array([s["y"] for s in stars], dtype=float)

    best = {"matched": False, "n_match": 0}
    mb = gmag < 17.5
    gxb, gyb = gx[mb], gy[mb]

    for swap in (False, True):
        for sign_x in (-1.0, 1.0):
            for sign_y in (-1.0, 1.0):
                px = (sy if swap else sx) * pixscale_nom * sign_x
                py = (sx if swap else sy) * pixscale_nom * sign_y
                dx_all = (gxb[:, None] - px[None, :]).ravel()
                dy_all = (gyb[:, None] - py[None, :]).ravel()
                bx = np.round(dx_all / 5.0).astype(int)
                by = np.round(dy_all / 5.0).astype(int)
                keys = bx * 1000000 + by
                uniq, counts = np.unique(keys, return_counts=True)
                # Check top 3 vote peaks
                top_indices = np.argsort(counts)[::-1][:3]
                for tidx in top_indices:
                    if counts[tidx] < 5:
                        continue
                    k0 = int(uniq[tidx])
                    bx0 = int(round(k0 / 1000000.0))
                    by0 = int(k0 - bx0 * 1000000)
                    tx0, ty0 = bx0 * 5.0, by0 * 5.0
                    dmat = np.hypot(gx[:, None] - (px + tx0)[None, :], gy[:, None] - (py + ty0)[None, :])
                    min_d = dmat.min(axis=0)
                    min_i = dmat.argmin(axis=0)
                    # Enforce unique Gaia matches
                    cand = np.where(min_d < 6.0)[0]
                    if len(cand) < 5:
                        continue
                    used_g = set()
                    keep_s, keep_g = [], []
                    for ci in cand[np.argsort(min_d[cand])]:
                        gi = int(min_i[ci])
                        if gi not in used_g:
                            used_g.add(gi)
                            keep_s.append(int(ci))
                            keep_g.append(gi)
                    if len(keep_s) < 5:
                        continue
                    X = np.column_stack([np.ones(len(keep_s)), sx[keep_s], sy[keep_s]])
                    bx_fit, *_ = np.linalg.lstsq(X, gx[keep_g], rcond=None)
                    by_fit, *_ = np.linalg.lstsq(X, gy[keep_g], rcond=None)
                    A = np.array([[bx_fit[1], bx_fit[2]], [by_fit[1], by_fit[2]]])
                    scale = math.sqrt(abs(np.linalg.det(A)))
                    if not (0.18 <= scale <= 0.23):
                        continue
                    # Re-match all stars tightly (< 1.5")
                    Xall = np.column_stack([np.ones(len(sx)), sx, sy])
                    pred_x = Xall @ bx_fit
                    pred_y = Xall @ by_fit
                    dmat2 = np.hypot(gx[:, None] - pred_x[None, :], gy[:, None] - pred_y[None, :])
                    min_d2 = dmat2.min(axis=0)
                    min_i2 = dmat2.argmin(axis=0)
                    cand2 = np.where(min_d2 < 1.5)[0]
                    used_g2 = set()
                    ks2, kg2 = [], []
                    for ci in cand2[np.argsort(min_d2[cand2])]:
                        gi = int(min_i2[ci])
                        if gi not in used_g2:
                            used_g2.add(gi)
                            ks2.append(int(ci))
                            kg2.append(gi)
                    if len(ks2) < 5:
                        continue
                    X2 = np.column_stack([np.ones(len(ks2)), sx[ks2], sy[ks2]])
                    bx_fit, *_ = np.linalg.lstsq(X2, gx[kg2], rcond=None)
                    by_fit, *_ = np.linalg.lstsq(X2, gy[kg2], rcond=None)
                    A2 = np.array([[bx_fit[1], bx_fit[2]], [by_fit[1], by_fit[2]]])
                    scale2 = math.sqrt(abs(np.linalg.det(A2)))
                    if not (0.19 <= scale2 <= 0.22):
                        continue
                    rx = gx[kg2] - X2 @ bx_fit
                    ry = gy[kg2] - X2 @ by_fit
                    rms = float(np.sqrt(np.mean(rx ** 2 + ry ** 2)))
                    if len(ks2) > best["n_match"]:
                        t_xy = np.linalg.solve(A2, np.array([-0.85, 1.65]) - np.array([bx_fit[0], by_fit[0]]))
                        best = {
                            "matched": True,
                            "n_match": len(ks2),
                            "rms_arcsec": rms,
                            "scale_arcsec_pix": scale2,
                            "jacobian_as_per_pix": A2.tolist(),
                            "offset_as": [float(bx_fit[0]), float(by_fit[0])],
                            "true_target_pix_est": [float(t_xy[0]), float(t_xy[1])],
                        }
    return best


def main() -> None:
    gaia = pd.read_parquet("cfh2000/data/gaia_dr4_locked_field.parquet")
    out = {}
    for fpath in sorted(Path("cfh2000/data/soda_cutouts").glob("*.fits")):
        print(f"\n=== {fpath.name} ({fpath.stat().st_size/1e6:.2f} MB) ===")
        out[fpath.name] = []
        with fits.open(fpath) as hdul:
            for idx, hdu in enumerate(hdul):
                if hdu.data is None or hdu.data.ndim != 2:
                    continue
                img = hdu.data
                ny, nx = img.shape
                hdr = hdu.header
                stars = detect_real_stars(img, n_top=50)
                unsat = [s for s in stars if s["peak_raw"] < 50000 and s["peak_sub"] > 200]
                med_fwhm = float(np.median([s["fwhm_pix_est"] for s in unsat])) if unsat else float("nan")
                match = match_asterism_strict(stars, gaia)
                inside = False
                if match.get("matched"):
                    tx, ty = match["true_target_pix_est"]
                    inside = bool(0 <= tx < nx and 0 <= ty < ny)
                rec = {
                    "hdu": idx,
                    "name": hdu.name,
                    "chipid": hdr.get("CHIPID"),
                    "shape": [ny, nx],
                    "detsec": hdr.get("DETSEC"),
                    "datasec": hdr.get("DATASEC"),
                    "crval": [hdr.get("CRVAL1"), hdr.get("CRVAL2")],
                    "crpix": [hdr.get("CRPIX1"), hdr.get("CRPIX2")],
                    "cd": [hdr.get("CD1_1"), hdr.get("CD1_2"), hdr.get("CD2_1"), hdr.get("CD2_2")],
                    "n_real_stars": len(stars),
                    "n_unsat_stars": len(unsat),
                    "est_fwhm_pix": med_fwhm,
                    "gaia_asterism_match": match,
                    "true_target_inside_cutout": inside,
                }
                out[fpath.name].append(rec)
                print(
                    f"  HDU {idx} ({hdu.name}, chip={hdr.get('CHIPID')}) shape=({ny},{nx}) "
                    f"CD=({hdr.get('CD1_1')},{hdr.get('CD2_2')}) stars={len(stars)} (unsat={len(unsat)}) "
                    f"fwhm~{med_fwhm:.2f}px -> match={match.get('matched')} "
                    f"(N={match.get('n_match',0)}, rms={match.get('rms_arcsec',-1):.3f}\", "
                    f"scale={match.get('scale_arcsec_pix',-1):.4f}\") "
                    f"tgt_xy={match.get('true_target_pix_est')} INSIDE={inside}"
                )
    Path("cfh2000/data/04b_soda_footprint_audit.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
