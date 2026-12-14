#!/usr/bin/env python3
"""Core pixel-level background subtraction, photometry, injection, and color analysis engine.

All paths are strictly relative to ./tess72.
Enforces strict programmatic blinding of TIC 175264879 inside E_target unless
explicitly unblinded (which requires Stage 2 lock verification by the caller).
"""
import hashlib
import json
import resource
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import binary_dilation

TESS72 = Path(__file__).resolve().parent.parent
ROOT = TESS72.parent
HZ = ROOT / "astra-exoplanets" / "habitable-zone"
JOINT_DIR = HZ / "k2" / "findings" / "secondary" / "211904757" / "joint"
DATA_DIR = TESS72 / "data"
PROTO_JSON = TESS72 / "protocol_stage1.json"

TARGET_TIC = 175264879
TARGET_TC_MED = 3262.07303294
BLIND_HALF_WIDTH = 0.35  # BTJD [3261.723033, 3262.423033]

# Known control planets from frozen prediction.json
CONTROLS = [
    ("HD 260655 b", 307809773, 2.76953, 2459497.9102, 1.15),
    ("HD 260655 c", 307809773, 5.70588, 2459490.3646, 0.98),
    ("G 9-40 b", 203214081, 5.7459982, 2459503.32682, 1.693),
    ("K2-124 b", 197221381, 6.413651, 2457142.18106, 1.68),
    ("K2-264 b", 184914317, 5.840002, 2458102.59177, 1.884),
    ("K2-332 b", 330621494, 17.70632, 2457156.420746, 2.03),
]

SPOC_CROWDSAP_BY_TIC = {
    175264879: 0.85082281,
    203214081: 0.98890114,
    197221381: 0.94665974,
    184914317: 0.98168671,
    307809773: 0.98816782,
    330621494: 0.75840139,
}


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def peak_rss_gib() -> float:
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return rss / (1024.0 ** 3) if sys.platform == "darwin" else rss / (1024.0 ** 2)


def mad(y: np.ndarray) -> float:
    y = np.asarray(y, dtype=np.float64)
    y = y[np.isfinite(y)]
    if len(y) == 0:
        return np.nan
    return float(np.median(np.abs(y - np.median(y))) * 1.4826022185)


# ---------------------------------------------------------------------------
# Exact transit profile & posterior draws (matches src/epic211_archive.py)
# ---------------------------------------------------------------------------

_DRAWS_CACHE: dict[str, np.ndarray] = {}


def load_draws(which: str = "posterior") -> np.ndarray:
    if which in _DRAWS_CACHE:
        return _DRAWS_CACHE[which]
    for name, tic, per, epoch_bjd, dur_h in CONTROLS:
        if which == name:
            arr = np.array([epoch_bjd - 2457000.0, per, dur_h / 24.0, 0.12, 1000.0])[:, None]
            _DRAWS_CACHE[which] = arr
            return arr
    p = JOINT_DIR / f"{which}.csv"
    z = pd.read_csv(p, float_precision="round_trip").values.T.copy()
    z[0] -= 2167.0  # BKJD -> BTJD
    assert z.shape == (5, 4096) and abs(np.median(z[1]) - 26.6715) < 0.0005
    _DRAWS_CACHE[which] = z
    return z


def trapezoid_profile(x: np.ndarray, exp_over_dur: np.ndarray, ing_frac: np.ndarray) -> np.ndarray:
    def prim(a):
        u = np.clip(np.abs(a), 0.0, 0.5)
        return np.sign(a) * (u - np.maximum(0.0, u - (0.5 - ing_frac)) ** 2 / (2.0 * ing_frac))

    return np.clip((prim(x + 0.5 * exp_over_dur) - prim(x - 0.5 * exp_over_dur)) / exp_over_dur, 0.0, 1.0)


def build_unit_template(tc: float, ex: float, which: str = "posterior") -> tuple[np.ndarray, np.ndarray, float]:
    """Build exact exposure-integrated posterior mean template on [-0.21, +0.21] d grid.

    Returns (grid, shape_unit, full_info) where shape_unit is normalized to 1000 ppm reference depth
    (identical to epic211_tess.py's template(...)[1]/1000.).
    """
    z = load_draws(which)
    grid = np.linspace(-0.21, 0.21, 3025)
    t = tc + grid
    j = int(np.rint((tc - np.median(z[0])) / np.median(z[1])))
    out = np.zeros(len(t), dtype=np.float64)
    for start in range(0, len(t), 128):
        k = slice(start, min(len(t), start + 128))
        x = (t[k, None] - z[0] - z[1] * j) / z[2]
        s = trapezoid_profile(x, np.maximum(1e-6, ex) / z[2], z[3]) * z[4]
        out[k] = s.mean(axis=1)
    sh = out / 1000.0
    full_info = float(np.trapezoid(sh ** 2, grid) / ex)
    return grid, sh, full_info


def known_transit_times_for_tic(tic: int, tmin: float, tmax: float) -> list[tuple[str, int, float]]:
    out = []
    for name, ctic, per, epoch_bjd, _ in CONTROLS:
        if ctic != tic:
            continue
        t0 = epoch_bjd - 2457000.0
        c0 = int(np.floor((tmin - t0) / per)) - 1
        c1 = int(np.ceil((tmax - t0) / per)) + 1
        for c in range(c0, c1 + 1):
            tc = t0 + c * per
            if tmin - 0.5 <= tc <= tmax + 0.5:
                out.append((name, c, tc))
    return out


# ---------------------------------------------------------------------------
# TPF Loading (with strict programmatic blinding!)
# ---------------------------------------------------------------------------

def load_tpf(tic: int, blind_target_event: bool = True) -> dict:
    p = DATA_DIR / f"tpf_{tic}.npz"
    with np.load(p) as z:
        meta = json.loads(z["meta"].tobytes().decode("utf-8"))
        time = z["TIME"].astype(np.float64)
        cad = z["CADENCENO"].astype(np.int32)
        qual = z["QUALITY"].astype(np.int32)
        pos1 = z["POS_CORR1"].astype(np.float32)
        pos2 = z["POS_CORR2"].astype(np.float32)
        sap_err = z["SAP_FLUX_ERR_TPF"].astype(np.float32)
        flux = z["FLUX"].astype(np.float32)
        flux_bkg = z["FLUX_BKG"].astype(np.float32)
        ap = z["APERTURE"].astype(np.int32)
        err_med = z["FLUX_ERR_CLEAN_MED"].astype(np.float32)

    if meta.get("CROWDSAP") is None or not np.isfinite(meta.get("CROWDSAP", np.nan)):
        meta["CROWDSAP"] = SPOC_CROWDSAP_BY_TIC[tic]

    blinded_count = 0
    if blind_target_event and tic == TARGET_TIC:
        bmask = np.isfinite(time) & (np.abs(time - TARGET_TC_MED) <= BLIND_HALF_WIDTH)
        blinded_count = int(bmask.sum())
        flux = flux.copy()
        flux_bkg = flux_bkg.copy()
        sap_err = sap_err.copy()
        flux[bmask] = np.nan
        flux_bkg[bmask] = np.nan
        sap_err[bmask] = np.nan

    f_tot = (flux + flux_bkg).astype(np.float32)
    return {
        "tic": tic,
        "meta": meta,
        "TIME": time,
        "CADENCENO": cad,
        "QUALITY": qual,
        "POS_CORR1": pos1,
        "POS_CORR2": pos2,
        "SAP_FLUX_ERR_TPF": sap_err,
        "FLUX": flux,
        "FLUX_BKG": flux_bkg,
        "F_TOT": f_tot,
        "APERTURE": ap,
        "FLUX_ERR_CLEAN_MED": err_med,
        "blinded_count": blinded_count,
    }


# ---------------------------------------------------------------------------
# Spatial Masks (strictly from clean Orbit-1 non-event median image)
# ---------------------------------------------------------------------------

def build_spatial_masks(tpf: dict) -> dict:
    time = tpf["TIME"]
    qual = tpf["QUALITY"]
    flux = tpf["FLUX"]
    ap = tpf["APERTURE"]
    tic = tpf["tic"]

    # Clean Orbit-1 non-event mask (guaranteed outside E_target and known transits)
    clean = (qual == 0) & np.isfinite(time) & (time >= 3262.60) & (time <= 3272.70)
    for _, _, tc in known_transit_times_for_tic(tic, float(np.nanmin(time)), float(np.nanmax(time))):
        clean &= np.abs(time - tc) > 0.12
    if tic == TARGET_TIC:
        clean &= np.abs(time - TARGET_TC_MED) > BLIND_HALF_WIDTH

    m_clean = np.nanmedian(flux[clean], axis=0).astype(np.float64)
    ny, nx = m_clean.shape

    valid_pix = (ap & 1) != 0
    a_spoc = (ap & 2) != 0
    n_ap = int(a_spoc.sum())

    # Core 4-pixel aperture (brightest pixels inside A_spoc)
    ap_coords = np.argwhere(a_spoc)
    ap_vals = np.array([m_clean[r, c] for r, c in ap_coords])
    order = np.argsort(-ap_vals)
    k_core = min(4, n_ap)
    a_core = np.zeros_like(a_spoc, dtype=bool)
    for idx in order[:k_core]:
        r, c = ap_coords[idx]
        a_core[r, c] = True

    # PSF weights inside A_spoc (non-negative, normalized to sum=1)
    w_psf = np.zeros((ny, nx), dtype=np.float64)
    w_raw = np.maximum(0.0, m_clean) * a_spoc
    if w_raw.sum() > 0:
        w_psf = w_raw / w_raw.sum()
    else:
        w_psf[a_spoc] = 1.0 / n_ap

    # Star flux median in A_spoc (clean non-event)
    f_star_clean_ts = np.nansum(flux[clean][:, a_spoc], axis=1)
    f_star_med = float(np.nanmedian(f_star_clean_ts))

    # Sky background mask: valid pixels outside 1-pix dilation of A_spoc, 3x 3-MAD upper clipped
    dilated = binary_dilation(a_spoc, structure=np.ones((3, 3), dtype=bool))
    cand_sky = valid_pix & (~dilated) & np.isfinite(m_clean)
    if cand_sky.sum() < 25:
        cand_sky = valid_pix & (~a_spoc) & np.isfinite(m_clean)
    b_sky = cand_sky.copy()
    for _ in range(3):
        vals = m_clean[b_sky]
        med = float(np.median(vals))
        s = mad(vals)
        if not np.isfinite(s) or s <= 0:
            break
        nxt = b_sky & (m_clean <= med + 3.0 * s) & (m_clean >= med - 5.0 * s)
        if nxt.sum() >= 15:
            b_sky = nxt
    assert b_sky.sum() >= 15, f"TIC {tic}: too few sky pixels ({b_sky.sum()})"

    # Centroid of A_spoc for centered pixel coordinates in [-1, 1]
    yy, xx = np.mgrid[0:ny, 0:nx].astype(np.float64)
    y0 = float((yy * w_psf).sum())
    x0 = float((xx * w_psf).sum())
    y_norm = (yy - y0) / max(1.0, 0.5 * ny)
    x_norm = (xx - x0) / max(1.0, 0.5 * nx)

    # Disjoint blank-pixel control apertures of exact size n_ap inside B_sky
    # Pick up to 4 patches anchored at sky pixels farthest from target aperture in distinct quadrants
    sky_coords = np.argwhere(b_sky)
    used = np.zeros((ny, nx), dtype=bool)
    blank_patches = []
    # Anchor priorities: 4 quadrants relative to (y0, x0)
    quadrants = [(1, 1), (1, -1), (-1, 1), (-1, -1)]
    for qy, qx in quadrants:
        rem = np.argwhere(b_sky & (~used))
        if len(rem) < n_ap or (b_sky.sum() - n_ap) < 15:
            break
        # Score by projection into quadrant and distance from target
        score = qy * (rem[:, 0] - y0) + qx * (rem[:, 1] - x0)
        seed = rem[int(np.argmax(score))]
        dists = (rem[:, 0] - seed[0]) ** 2 + (rem[:, 1] - seed[1]) ** 2
        chosen = rem[np.argsort(dists)[:n_ap]]
        patch = np.zeros((ny, nx), dtype=bool)
        for r, c in chosen:
            patch[r, c] = True
            used[r, c] = True
        blank_patches.append(patch)

    # Halo fraction diagnostic: how much clean flux sits in 1-pix ring around A_spoc
    halo = dilated & (~a_spoc) & valid_pix & np.isfinite(m_clean)
    halo_pos = np.maximum(0.0, m_clean[halo]).sum()
    halo_ratio = float(halo_pos / max(1.0, f_star_med))

    return {
        "m_clean": m_clean,
        "valid_pix": valid_pix,
        "a_spoc": a_spoc,
        "a_core": a_core,
        "w_psf": w_psf,
        "b_sky": b_sky,
        "n_ap": n_ap,
        "n_sky": int(b_sky.sum()),
        "f_star_med": f_star_med,
        "y_norm": y_norm,
        "x_norm": x_norm,
        "y0": y0,
        "x0": x0,
        "blank_patches": blank_patches,
        "halo_pos_flux_ratio": halo_ratio,
    }


# ---------------------------------------------------------------------------
# Fast Per-Cadence Robust 2D Spatial Background Models
# ---------------------------------------------------------------------------

def fit_2d_background_cube(
    f_tot: np.ndarray,
    b_sky: np.ndarray,
    eval_mask: np.ndarray,
    x_norm: np.ndarray,
    y_norm: np.ndarray,
    order: int = 1,
    ridge_quad: float = 1e-4,
    n_iter: int = 3,
    clip_sigma: float = 3.5,
) -> tuple[np.ndarray, np.ndarray]:
    """Fit per-cadence robust 2D polynomial background on b_sky, evaluate on eval_mask.

    order=0: constant median sky
    order=1: 2D plane [1, x, y]
    order=2: 2D quadratic [1, x, y, x^2, xy, y^2] with weak ridge on quadratic terms

    Returns:
      bkg_eval: (N, n_eval) predicted background at eval_mask pixels
      coeffs:   (N, n_basis) fitted background coefficients
    """
    n_cad = f_tot.shape[0]
    sky_vals = f_tot[:, b_sky].astype(np.float64)  # (N, M)
    n_eval = int(eval_mask.sum())

    if order == 0:
        med = np.nanmedian(sky_vals, axis=1)
        bkg_eval = np.repeat(med[:, None], n_eval, axis=1)
        return bkg_eval, med[:, None]

    xs = x_norm[b_sky]
    ys = y_norm[b_sky]
    xe = x_norm[eval_mask]
    ye = y_norm[eval_mask]

    if order == 1:
        A = np.column_stack([np.ones_like(xs), xs, ys])
        Ae = np.column_stack([np.ones_like(xe), xe, ye])
        reg = np.zeros((3, 3), dtype=np.float64)
    elif order == 2:
        A = np.column_stack([np.ones_like(xs), xs, ys, xs ** 2, xs * ys, ys ** 2])
        Ae = np.column_stack([np.ones_like(xe), xe, ye, xe ** 2, xe * ye, ye ** 2])
        reg = np.diag([0.0, 0.0, 0.0, ridge_quad, ridge_quad, ridge_quad])
    else:
        raise ValueError(f"Unsupported background order: {order}")

    p = A.shape[1]
    coeffs = np.full((n_cad, p), np.nan, dtype=np.float64)
    finite = np.isfinite(sky_vals)
    good_cad = finite.sum(axis=1) >= max(p + 3, int(0.8 * sky_vals.shape[1]))
    idx_good = np.flatnonzero(good_cad)

    # Process in chunks of 2048 cadences to keep peak RAM tiny
    chunk = 2048
    for s0 in range(0, len(idx_good), chunk):
        idx = idx_good[s0 : s0 + chunk]
        Y = sky_vals[idx]  # (C, M)
        W = np.isfinite(Y).astype(np.float64)
        Yc = np.where(W > 0, Y, 0.0)

        # Iterative Huber/Tukey-clipped weighted least squares
        C_mat = np.zeros((len(idx), p), dtype=np.float64)
        for it in range(n_iter):
            # Normal equations: (A^T diag(w) A + reg) c = A^T (w * y)
            # Vectorized via einsum: lhs[c, i, j] = sum_m W[c, m] * A[m, i] * A[m, j]
            AW = W[:, :, None] * A[None, :, :]  # (C, M, p)
            lhs = np.einsum("cmi,mj->cij", AW, A) + reg[None, :, :]
            rhs = np.einsum("cmi,cm->ci", AW, Yc)
            C_mat = np.linalg.solve(lhs, rhs[:, :, None])[:, :, 0]
            if it < n_iter - 1:
                pred = C_mat @ A.T  # (C, M)
                resid = Yc - pred
                # Per-cadence MAD over finite sky pixels
                abs_r = np.where(W > 0, np.abs(resid), np.nan)
                med_abs = np.nanmedian(abs_r, axis=1)
                sig = np.maximum(1e-6, 1.4826022185 * med_abs)
                u = np.abs(resid) / (clip_sigma * sig[:, None])
                # Smooth Huber weights + hard clip beyond 2*clip_sigma
                w_new = np.where(u <= 1.0, 1.0, np.where(u <= 2.0, 1.0 / u, 0.0))
                W = np.where(np.isfinite(Y), w_new, 0.0)
                # Ensure enough weight remains per cadence
                too_few = (W > 0).sum(axis=1) < (p + 2)
                if np.any(too_few):
                    W[too_few] = np.isfinite(Y[too_few]).astype(np.float64)

        coeffs[idx] = C_mat

    bkg_eval = coeffs @ Ae.T
    return bkg_eval, coeffs


def extract_flux_series(
    tpf: dict,
    masks: dict,
    model_name: str,
    f_tot_override: np.ndarray | None = None,
    flux_override: np.ndarray | None = None,
    aperture_override: np.ndarray | None = None,
    sky_override: np.ndarray | None = None,
    normalize_by_med: float | None = None,
) -> dict:
    """Extract normalized ppm light curve and nuisance regressors for a candidate model.

    Supported models:
      M0_spoc, M1_const, M2_plane, M2_plane_quad, M3_quad2d, M3_quad2d_quad,
      M4_plane_bkgreg, M5_psf_plane_quad, plus M2_core_quad (diagnostic A_core).
    """
    time = tpf["TIME"]
    qual = tpf["QUALITY"]
    f_tot = tpf["F_TOT"] if f_tot_override is None else f_tot_override
    flux = tpf["FLUX"] if flux_override is None else flux_override

    ap = masks["a_spoc"] if aperture_override is None else aperture_override
    b_sky = masks["b_sky"] if sky_override is None else sky_override
    x_norm = masks["x_norm"]
    y_norm = masks["y_norm"]

    use_psf = model_name == "M5_psf_plane_quad" and aperture_override is None
    if model_name == "M2_core_quad" and aperture_override is None:
        ap = masks["a_core"]

    # Determine pixel background order and local detrending mode
    if model_name == "M0_spoc":
        bkg_order = -1
        detrend = "linear"
    elif model_name == "M1_const":
        bkg_order = 0
        detrend = "linear"
    elif model_name == "M2_plane":
        bkg_order = 1
        detrend = "linear"
    elif model_name in ("M2_plane_quad", "M5_psf_plane_quad", "M2_core_quad"):
        bkg_order = 1
        detrend = "quad"
    elif model_name == "M3_quad2d":
        bkg_order = 2
        detrend = "linear"
    elif model_name == "M3_quad2d_quad":
        bkg_order = 2
        detrend = "quad"
    elif model_name == "M4_plane_bkgreg":
        bkg_order = 1
        detrend = "bkgreg"
    else:
        raise ValueError(f"Unknown model_name: {model_name}")

    ap_tot = f_tot[:, ap].astype(np.float64)
    ap_all_finite = np.all(np.isfinite(ap_tot), axis=1)

    if bkg_order == -1:
        ap_flux = flux[:, ap].astype(np.float64)
        ap_all_finite = np.all(np.isfinite(ap_flux), axis=1)
        raw_sum = np.sum(ap_flux, axis=1)
        bkg_coeffs = np.nanmedian(tpf["FLUX_BKG"][:, ap], axis=1)[:, None]
        bkg_per_pix = bkg_coeffs[:, 0]
    else:
        bkg_eval, bkg_coeffs = fit_2d_background_cube(
            f_tot, b_sky, ap, x_norm, y_norm, order=bkg_order
        )
        # Clean-anchored time-constant zero-point pedestal correction (only for target apertures, NOT blank patches):
        # Removes static neighbor-star PSF wing pedestal in B_sky so photometric flux baseline matches SPOC clean
        # zero point (preserving exact CROWDSAP dilution scaling) while keeping 100% of time-varying 2D straylight subtraction.
        if aperture_override is None and normalize_by_med is None:
            clean_zp = ((qual == 0) & np.isfinite(time) & (time >= 3262.60) & (time <= 3272.70))
            if clean_zp.sum() < 100:
                clean_zp = (qual == 0) & np.isfinite(time)
            spoc_bkg_ap = tpf["FLUX_BKG"][clean_zp][:, ap].astype(np.float64)
            b_ped = np.nanmedian(bkg_eval[clean_zp] - spoc_bkg_ap, axis=0)
            b_ped = np.where(np.isfinite(b_ped), b_ped, 0.0)
        elif aperture_override is None and normalize_by_med is not None and "b_ped_override" in masks:
            b_ped = masks["b_ped_override"]
        else:
            b_ped = np.zeros(bkg_eval.shape[1], dtype=np.float64)

        sub_pix = ap_tot - (bkg_eval - b_ped[None, :])
        if use_psf:
            w = masks["w_psf"][ap]
            raw_sum = sub_pix @ w
        else:
            raw_sum = np.sum(sub_pix, axis=1)
        bkg_per_pix = bkg_coeffs[:, 0]

    # Allowed quality mask: (QUALITY & ~4096) == 0
    q_ok = ((qual & ~4096) == 0) & np.isfinite(time) & ap_all_finite & np.isfinite(raw_sum)

    # Normalize to ppm relative to clean non-event median (or provided normalization for blank apertures)
    if normalize_by_med is not None:
        ref_med = float(normalize_by_med)
        y_ppm = (raw_sum / ref_med) * 1.0e6
    else:
        clean_ref = q_ok & (qual == 0) & (time >= 3262.60) & (time <= 3272.70)
        if clean_ref.sum() < 100:
            clean_ref = q_ok & (qual == 0)
        ref_med = float(np.nanmedian(raw_sum[clean_ref]))
        y_ppm = (raw_sum / ref_med - 1.0) * 1.0e6

    return {
        "model": model_name,
        "detrend": detrend,
        "TIME": time,
        "QUALITY": qual,
        "q_ok": q_ok,
        "raw_sum": raw_sum,
        "ref_med": ref_med,
        "b_ped": b_ped if bkg_order >= 0 else np.zeros(int(ap.sum()), dtype=np.float64),
        "y_ppm": y_ppm,
        "bkg_coeffs": bkg_coeffs,
        "bkg_per_pix": bkg_per_pix,
    }


# ---------------------------------------------------------------------------
# Windowed Signed Matched-Filter Estimator
# ---------------------------------------------------------------------------

def fit_window(
    t: np.ndarray,
    y: np.ndarray,
    tc: float,
    grid: np.ndarray,
    sh: np.ndarray,
    full_info: float,
    detrend: str = "linear",
    bkg_coeffs: np.ndarray | None = None,
    wing: float = 0.28,
    in_core: float = 0.10,
    mask_intervals: list[tuple[float, float]] | None = None,
    qual: np.ndarray | None = None,
) -> dict | None:
    """Fit signed depth (>0 dimming, <0 brightening) in [tc - wing, tc + wing]."""
    l, h = np.searchsorted(t, [tc - wing, tc + wing])
    if h - l < 60:
        return None
    tw = t[l:h]
    yw = y[l:h]
    bw = bkg_coeffs[l:h] if bkg_coeffs is not None else None
    qw = qual[l:h] if qual is not None else None

    if mask_intervals:
        keep_iv = np.ones(len(tw), dtype=bool)
        for t1, t2 in mask_intervals:
            keep_iv &= ~((tw >= t1) & (tw <= t2))
        tw = tw[keep_iv]
        yw = yw[keep_iv]
        if bw is not None:
            bw = bw[keep_iv]
        if qw is not None:
            qw = qw[keep_iv]

    x = tw - tc
    if len(x) < 60 or np.sum(x < -in_core) < 25 or np.sum(x > in_core) < 25:
        return None

    a = np.interp(x, grid, sh, left=0.0, right=0.0)
    coverage = float((a @ a) / full_info)
    if coverage < 0.55:
        return None

    w_wing = np.abs(x) > in_core
    # Build baseline / nuisance matrix B
    xn = x / wing
    if detrend == "linear":
        B = np.column_stack([np.ones_like(xn), xn])
    elif detrend == "quad":
        B = np.column_stack([np.ones_like(xn), xn, xn ** 2])
    elif detrend == "bkgreg":
        cols = [np.ones_like(xn), xn]
        if bw is not None and bw.shape[1] >= 1:
            for c_idx in range(min(3, bw.shape[1])):
                col = bw[:, c_idx].copy()
                if np.all(np.isfinite(col)):
                    s = float(np.std(col[w_wing]))
                    if s > 1e-8:
                        cols.append((col - float(np.mean(col[w_wing]))) / s)
        B = np.column_stack(cols)
    else:
        raise ValueError(f"Unknown detrend mode: {detrend}")

    # Iterative wing-only 5*MAD outlier clipping (NEVER clip in-transit |x| <= in_core)
    keep = np.ones(len(yw), dtype=bool)
    for _ in range(3):
        k = keep & w_wing
        if k.sum() < 35:
            return None
        beta = np.linalg.lstsq(B[k], yw[k], rcond=None)[0]
        r = yw - B @ beta
        sig = mad(r[k])
        if not np.isfinite(sig) or sig <= 0:
            return None
        keep = keep & ((np.abs(r - np.median(r[k])) < 5.0 * sig) | (~w_wing))

    k = keep & w_wing
    if k.sum() < 35:
        return None
    ncol = B.shape[1]
    beta_wing = np.linalg.lstsq(B[k], yw[k], rcond=None)[0]
    r_wing = yw[k] - B[k] @ beta_wing
    wing_std = float(np.std(r_wing, ddof=min(ncol, len(r_wing) - 1)))
    if not np.isfinite(wing_std) or wing_std <= 0:
        return None

    # Exact joint OLS via Frisch-Waugh-Lovell projection on all kept points
    a_k = a[keep]
    B_k = B[keep]
    y_k = yw[keep]
    a_proj = a_k - B_k @ np.linalg.lstsq(B_k, a_k, rcond=None)[0]
    aa = float(a_proj @ a_proj)
    if aa < 0.10 * full_info:
        return None

    depth = float(-(a_proj @ y_k) / aa)
    se = float(wing_std / np.sqrt(aa))
    if not np.isfinite(se) or se <= 0:
        return None

    n_q4096 = int(np.sum((qw[keep] & 4096) != 0)) if qw is not None else 0
    n_q4096_in = int(np.sum(((qw[keep] & 4096) != 0) & (np.abs(x[keep]) <= in_core))) if qw is not None else 0

    return {
        "tc": float(tc),
        "n": int(len(a_k)),
        "n_wing": int(k.sum()),
        "n_q4096": n_q4096,
        "n_q4096_in": n_q4096_in,
        "coverage": coverage,
        "proj_coverage": float(aa / full_info),
        "wing_std_ppm": wing_std,
        "depth_ppm": depth,
        "se_raw_ppm": se,
        "z_raw": float(depth / se),
    }


def evaluate_shifts(
    lc: dict,
    shift_centers: np.ndarray,
    grid: np.ndarray,
    sh: np.ndarray,
    full_info: float,
    mask_intervals: list[tuple[float, float]] | None = None,
) -> list[dict]:
    ok = lc["q_ok"]
    t = lc["TIME"][ok]
    y = lc["y_ppm"][ok]
    q = lc["QUALITY"][ok]
    bw = lc["bkg_coeffs"][ok]
    out = []
    for tc in shift_centers:
        res = fit_window(
            t, y, float(tc), grid, sh, full_info,
            detrend=lc["detrend"], bkg_coeffs=bw,
            mask_intervals=mask_intervals, qual=q,
        )
        if res is not None:
            out.append(res)
    return out


# ---------------------------------------------------------------------------
# Pixel-Level Symmetric Injection Engine (PSF-Matched & Uniform-Flux)
# ---------------------------------------------------------------------------

def inject_pixel_event(
    f_tot: np.ndarray,
    time: np.ndarray,
    ex: float,
    masks: dict,
    tc: float,
    dur_d: float,
    ing_frac: float,
    depth_ppm_raw: float,
    spatial_mode: str = "psf",
    template_grid_sh: tuple[np.ndarray, np.ndarray] | None = None,
) -> np.ndarray:
    """Inject a signed pixel-level transit (+depth = dimming, -depth = brightening) into f_tot.

    Only modifies cadences within |time - tc| <= 0.22 d (or dur_d + 2*ex) for speed and low memory.
    depth_ppm_raw is the raw fractional aperture depth in ppm (i.e., true_star_depth * CROWDSAP).
    If template_grid_sh=(grid, sh) is provided, injects that exact template shape; otherwise injects
    trapezoid_profile with (dur_d, ing_frac).
    """
    out = f_tot.copy()
    hw = 0.22 if template_grid_sh is not None else (dur_d + 2.0 * ex)
    l, r = np.searchsorted(time, [tc - hw, tc + hw])
    if l >= r:
        return out
    if template_grid_sh is not None:
        g, s = template_grid_sh
        prof = np.interp(time[l:r] - tc, g, s, left=0.0, right=0.0)
    else:
        prof = trapezoid_profile((time[l:r] - tc) / dur_d, ex / dur_d, ing_frac)
    delta_total = (depth_ppm_raw * 1e-6) * masks["f_star_med"] * prof  # (K,)
    ap = masks["a_spoc"]
    if spatial_mode == "psf":
        w = masks["w_psf"][ap]  # sums to 1 over A_spoc
    elif spatial_mode == "uniform":
        w = np.full(masks["n_ap"], 1.0 / masks["n_ap"], dtype=np.float64)
    else:
        raise ValueError(f"Unknown spatial_mode: {spatial_mode}")
    # Positive depth_ppm_raw = dimming (subtract flux); negative = brightening (add flux)
    out[l:r, ap] -= (delta_total[:, None] * w[None, :]).astype(np.float32)
    return out


# ---------------------------------------------------------------------------
# Color / Bandpass Flux Ratio Model (Kepler vs TESS for Cooler Secondary)
# ---------------------------------------------------------------------------

def planck_photon_flux(lam_nm: np.ndarray, teff_k: float) -> np.ndarray:
    """Relative photon flux per unit wavelength ~ lam^-4 / (exp(hc/(lam k T)) - 1)."""
    h = 6.62607015e-34
    c = 2.99792458e8
    k_b = 1.380649e-23
    lam_m = lam_nm * 1e-9
    x = (h * c) / (lam_m * k_b * teff_k)
    return (lam_nm ** -4) / np.expm1(x)


def kepler_tess_throughput(lam_nm: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Smooth standard Kepler (420-900 nm) and TESS (600-1000 nm) relative response curves."""
    # Piecewise smooth approximations of published Kepler & TESS passbands
    # Kepler: rises sharply ~420-440 nm, broad flat-sloping plateau to ~850 nm, cuts off by 910 nm
    kp_rise = 1.0 / (1.0 + np.exp(-(lam_nm - 430.0) / 8.0))
    kp_fall = 1.0 / (1.0 + np.exp((lam_nm - 865.0) / 14.0))
    kp_tilt = np.clip(1.0 - 0.0005 * (lam_nm - 550.0), 0.5, 1.1)
    t_kp = kp_rise * kp_fall * kp_tilt

    # TESS: rises sharply ~600-615 nm, high plateau 630-950 nm, cuts off ~1000-1040 nm
    ts_rise = 1.0 / (1.0 + np.exp(-(lam_nm - 605.0) / 10.0))
    ts_fall = 1.0 / (1.0 + np.exp((lam_nm - 985.0) / 18.0))
    t_ts = ts_rise * ts_fall
    return t_kp, t_ts


def bandpass_flux_ratio_scaling(teff_primary: float, teff_secondary: float) -> float:
    """Compute (f_T / f_K) = (F_B,T / F_A,T) / (F_B,K / F_A,K) from integrated Planck photon flux.

    Note: Because both stars have fixed radius ratio (R_B/R_A)^2, the radius factor cancels in f_T / f_K!
    f_T / f_K depends ONLY on surface brightness ratio in TESS vs Kepler!
    """
    lam = np.linspace(380.0, 1100.0, 721)
    t_kp, t_ts = kepler_tess_throughput(lam)
    fa = planck_photon_flux(lam, teff_primary)
    fb = planck_photon_flux(lam, teff_secondary)
    sb_k = float(np.trapezoid(fb * t_kp, lam) / np.trapezoid(fa * t_kp, lam))
    sb_t = float(np.trapezoid(fb * t_ts, lam) / np.trapezoid(fa * t_ts, lam))
    return sb_t / sb_k
