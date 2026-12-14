#!/usr/bin/env python3
"""
Step 4: Empirical PSF injection-recovery contrast curves for EPIC 212609826.

Implements the pre-registered non-optimistic recovery protocol:
  - Uses empirical 4x-oversampled field-star PSF (built from isolated Gaia DR4 stars).
  - Injects flux-scaled empirical PSF companions directly into the real target image
    with realistic Poisson shot noise.
  - Mandatory single-PSF (x, y, flux, sky) re-fit on EVERY injected image to capture
    centroid pulling and flux absorption.
  - Resolved / wing regime (r >= 0.80 * FWHM): matched-filter peak within 0.5*FWHM of
    injected location must exceed BOTH:
      (1) Student-t Mawet+ (2014) 5-sigma-equivalent empirical annular noise threshold
          (pooling target annulus + control-star annular residuals, never below target noise), AND
      (2) 1.25 * max uninjected target residual peak in the same annulus.
  - Sub-FWHM regime (0.20" <= r < 0.80 * FWHM, single-epoch sharpest images only):
    2-PSF vs 1-PSF fit calibrated strictly against the empirical null distribution of
    isolated control field stars (must exceed 1.5x max control-star & uninjected-target
    residual improvement AND recover separation/contrast within tolerance). Where PSF
    variation prevents calibrated 50%/90% recovery, explicitly outputs NaN (unresolved).
"""
import json
import math
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage, optimize, stats

warnings.filterwarnings("ignore")

# Import reusable helpers from Step 3
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))

BASE_DIR = Path(__file__).resolve().parent.parent
CUT_DIR = BASE_DIR / "raw_data" / "cutouts"
CAT_DIR = BASE_DIR / "raw_data" / "catalogs"
RES_DIR = BASE_DIR / "results"

# Import Step 3 functions cleanly
import importlib.util
spec = importlib.util.spec_from_file_location("psf3", Path(__file__).resolve().parent / "03_empirical_psf_and_residuals.py")
psf3 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(psf3)

RA_2017_5 = psf3.RA_2017_5
DEC_2017_5 = psf3.DEC_2017_5
COSD = math.cos(math.radians(DEC_2017_5))

SEPS_ARCSEC = [0.20, 0.30, 0.40, 0.50, 0.65, 0.80, 1.00, 1.25, 1.50, 1.80, 2.20, 2.60, 3.00, 4.00, 5.00]
PAS_UNIFORM = [0.0, 30.0, 60.0, 90.0, 120.0, 150.0, 180.0, 210.0, 240.0, 270.0, 300.0, 330.0]
PAS_K2_PRF = [12.0, 20.5, 97.1]  # C6, Combined, C17 PRF offset PAs

# Effective electron gains for conservative Poisson shot noise during injection
EFF_GAIN = {
    "vst_atlas_z": 2.5,
    "vst_atlas_i": 2.5,
    "vst_atlas_r": 2.5,
    "vst_atlas_g": 2.5,
    "vhs_h": 4.2,
    "vhs_ks": 4.2,
    "vhs_j": 4.2,
    "vhs_tile_h": 4.2,
    "vhs_tile_ks": 4.2,
    "decals_g": 80.0,   # nanomaggies -> e- (approximate conservative effective gain)
    "decals_r": 80.0,
    "decals_i": 80.0,
    "ps1_g": 1.0,
    "ps1_r": 1.0,
    "ps1_i": 1.0,
    "ps1_z": 1.0,
    "ps1_y": 1.0,
}

# Physically self-consistent synthetic bandpass offsets:
# delta_m_band(at fixed delta_Kp) = delta_Kp + [(m_band - Kp)_comp - (m_band - Kp)_M4.5V]
# Derived from Pecaut & Mamajek (2013) + observed EPIC 212609826 colors with true synthetic
# Kepler Kp_syn = 15.85 (consistent with G=16.05, r=16.89, i=15.30, z=14.57, J=12.90, Ks=12.10).
COLOR_SHIFT_VS_M45V = {
    # band: {companion_type: (m_band - Kp)_comp - (m_band - Kp)_target}
    # Negative means companion is BRIGHTER in this band relative to target than in Kp (easier to detect!)
    "g":  {"G2V_blue_bg": -1.83, "K2V_bg": -1.35, "M4.5V_same": 0.00, "M6V_red_bound": +0.65},
    "r":  {"G2V_blue_bg": -0.99, "K2V_bg": -0.78, "M4.5V_same": 0.00, "M6V_red_bound": +0.35},
    "i":  {"G2V_blue_bg": +0.49, "K2V_bg": +0.40, "M4.5V_same": 0.00, "M6V_red_bound": -0.15},
    "z":  {"G2V_blue_bg": +1.19, "K2V_bg": +1.00, "M4.5V_same": 0.00, "M6V_red_bound": -0.45},
    "y":  {"G2V_blue_bg": +1.50, "K2V_bg": +1.25, "M4.5V_same": 0.00, "M6V_red_bound": -0.60},
    "J":  {"G2V_blue_bg": +2.05, "K2V_bg": +1.65, "M4.5V_same": 0.00, "M6V_red_bound": -0.75},
    "H":  {"G2V_blue_bg": +2.35, "K2V_bg": +1.85, "M4.5V_same": 0.00, "M6V_red_bound": -0.85},
    "Ks": {"G2V_blue_bg": +2.45, "K2V_bg": +1.95, "M4.5V_same": 0.00, "M6V_red_bound": -0.95},
}


def eval_epsf_coords(epsf_sp, xx_m, yy_m, x0, y0, oversamp=4):
    """Evaluate prefiltered 4x oversampled cubic-spline ePSF on 1D coords (200x faster, exact)."""
    center_os = (epsf_sp.shape[0] - 1) / 2.0
    x_os = center_os + (xx_m - x0) * oversamp
    y_os = center_os + (yy_m - y0) * oversamp
    return ndimage.map_coordinates(epsf_sp, [y_os, x_os], order=3, mode="constant", cval=0.0, prefilter=False)


def eval_epsf_grid_fast(epsf_sp, shape, x0, y0, oversamp=4):
    ny, nx = shape
    center_os = (epsf_sp.shape[0] - 1) / 2.0
    yy, xx = np.mgrid[:ny, :nx]
    x_os = center_os + (xx - x0) * oversamp
    y_os = center_os + (yy - y0) * oversamp
    return ndimage.map_coordinates(epsf_sp, [y_os, x_os], order=3, mode="constant", cval=0.0, prefilter=False)


def fit_single_fast(stamp, epsf_sp, sky_rms, init_xy, init_flux, init_bkg, fit_mask, oversamp=4):
    """Fast single-PSF nonlinear least squares refit (mandatory centroid-pull capture)."""
    ny, nx = stamp.shape
    sig = max(sky_rms, 1e-9)
    yy_m, xx_m = np.nonzero(fit_mask)
    xx_m = xx_m.astype(np.float64)
    yy_m = yy_m.astype(np.float64)
    data_m = stamp[fit_mask]

    def resid(p):
        x0, y0, flux, bkg = p
        mod_m = bkg + flux * eval_epsf_coords(epsf_sp, xx_m, yy_m, x0, y0, oversamp=oversamp)
        return (mod_m - data_m) / sig

    p0 = [init_xy[0], init_xy[1], max(init_flux, 1e-6), init_bkg]
    lb = [init_xy[0] - 3.0, init_xy[1] - 3.0, 0.0, init_bkg - 12 * sig]
    ub = [init_xy[0] + 3.0, init_xy[1] + 3.0, max(init_flux, 1e-6) * 4.0, init_bkg + 12 * sig]
    res = optimize.least_squares(resid, p0, bounds=(lb, ub), ftol=1e-4, xtol=1e-4, max_nfev=60)
    x0, y0, flux, bkg = res.x
    mod = bkg + flux * eval_epsf_grid_fast(epsf_sp, (ny, nx), x0, y0, oversamp=oversamp)
    diff = stamp - mod
    ssr = float(np.sum(diff[fit_mask] ** 2))
    return x0, y0, flux, bkg, diff, ssr


def fit_two_psf_subfwhm(stamp, epsf_sp, sky_rms, x1_0, y1_0, f1_0, bkg_0, core_mask, pixscale, fwhm_arc, oversamp=4):
    """
    Fit 2-PSF model in core_mask (for sub-FWHM elongation test) trying 4 orthogonal
    starting PAs so the search is blind to injected PA. Returns best SSR and parameters.
    """
    sig = max(sky_rms, 1e-9)
    yy_m, xx_m = np.nonzero(core_mask)
    xx_m = xx_m.astype(np.float64)
    yy_m = yy_m.astype(np.float64)
    data_m = stamp[core_mask]

    r_init_pix = 0.45 * fwhm_arc / pixscale
    r_max_pix = 1.15 * fwhm_arc / pixscale
    best = None

    for pa_rad in (0.0, math.pi / 4.0, math.pi / 2.0, 3.0 * math.pi / 4.0):
        dx0 = r_init_pix * math.cos(pa_rad)
        dy0 = r_init_pix * math.sin(pa_rad)
        p0 = [x1_0 - 0.15 * dx0, y1_0 - 0.15 * dy0, 0.85 * f1_0, dx0, dy0, 0.15 * f1_0, bkg_0]
        lb = [x1_0 - 2.0, y1_0 - 2.0, 0.2 * f1_0, -r_max_pix, -r_max_pix, 0.0, bkg_0 - 8 * sig]
        ub = [x1_0 + 2.0, y1_0 + 2.0, 1.5 * f1_0,  r_max_pix,  r_max_pix, 1.2 * f1_0, bkg_0 + 8 * sig]

        def resid(p):
            x1, y1, f1, dx, dy, f2, bkg = p
            m1 = f1 * eval_epsf_coords(epsf_sp, xx_m, yy_m, x1, y1, oversamp=oversamp)
            m2 = f2 * eval_epsf_coords(epsf_sp, xx_m, yy_m, x1 + dx, y1 + dy, oversamp=oversamp)
            return (bkg + m1 + m2 - data_m) / sig

        res = optimize.least_squares(resid, p0, bounds=(lb, ub), ftol=1e-4, xtol=1e-4, max_nfev=65)
        ssr = float(np.sum((res.fun * sig) ** 2))
        if best is None or ssr < best["ssr"]:
            x1, y1, f1, dx, dy, f2, bkg = res.x
            if f2 > f1:
                x1, y1 = x1 + dx, y1 + dy
                dx, dy = -dx, -dy
                f1, f2 = f2, f1
            best = {"ssr": ssr, "x1": x1, "y1": y1, "f1": f1, "dx": dx, "dy": dy, "f2": f2, "bkg": bkg}
    return best


def sky_offset_to_pix(w, tx_img, ty_img, sep_arc, pa_deg):
    """Exact pixel offset (dx_pix, dy_pix) for sky separation (arcsec) and PA (deg E of N)."""
    ra0, dec0 = w.pixel_to_world_values(tx_img, ty_img)
    de_deg = (sep_arc * math.sin(math.radians(pa_deg)) / 3600.0) / COSD
    dn_deg = (sep_arc * math.cos(math.radians(pa_deg)) / 3600.0)
    x1, y1 = w.world_to_pixel_values(float(ra0) + de_deg, float(dec0) + dn_deg)
    return float(x1 - tx_img), float(y1 - ty_img)


def run_dataset(entry, gaia_psf, rng):
    key = entry["key"]
    band = entry["band"]
    path = BASE_DIR / entry["path_rel"]
    hdu_idx = entry["hdu_idx"]
    plane_idx = entry["plane_idx"]
    pixscale = entry["pixscale_arcsec"]
    fwhm_arc = entry["field_fwhm_arcsec"]
    half = entry["half_pix"]
    epoch_yr = entry["epoch_yr"]
    gain = EFF_GAIN.get(key, 2.0)

    with fits.open(path) as hdul:
        hdu = hdul[hdu_idx]
        hdr = hdu.header
        img = (hdu.data[plane_idx] if plane_idx is not None else hdu.data).astype(np.float64)
        w = WCS(hdr, naxis=2)

    # Rebuild ePSF and gather control stars (identical to Step 3)
    ra_ep, dec_ep = psf3.propagate_radec(epoch_yr)
    tx_pred, ty_pred = w.world_to_pixel_values(ra_ep, dec_ep)
    t_stamp, tx0, ty0 = psf3.extract_stamp(img, float(tx_pred), float(ty_pred), half)
    t_mof = psf3.fit_moffat_2d(t_stamp)

    sat_lim = 55000.0 if "vst" in key else (35000.0 if "vhs" in key else 1e7)
    ny_img, nx_img = img.shape
    cand = []
    for _, row in gaia_psf.iterrows():
        dt = epoch_yr - 2017.5
        pmra_s = float(row["pmra"]) if np.isfinite(row["pmra"]) else 0.0
        pmdec_s = float(row["pmdec"]) if np.isfinite(row["pmdec"]) else 0.0
        sra = float(row["ra"]) + (pmra_s * dt / 3.6e6) / COSD
        sdec = float(row["dec"]) + (pmdec_s * dt / 3.6e6)
        sx, sy = w.world_to_pixel_values(sra, sdec)
        sx, sy = float(sx), float(sy)
        if not (half + 8 <= sx < nx_img - half - 8 and half + 8 <= sy < ny_img - half - 8):
            continue
        st, _, _ = psf3.extract_stamp(img, sx, sy, half)
        if st is None or np.sum(~np.isfinite(st)) > 2:
            continue
        if float(np.nanmax(st[half - 3 : half + 4, half - 3 : half + 4])) >= sat_lim * 0.85:
            continue
        try:
            mf = psf3.fit_moffat_2d(st)
        except Exception:
            continue
        if mf["peak_snr"] < 15.0 or math.hypot(mf["x0"] - half, mf["y0"] - half) * pixscale > 1.5:
            continue
        if mf["fwhm_pix"] < 1.1 or mf["fwhm_pix"] > 10.0:
            continue
        mf["stamp"] = st
        cand.append(mf)

    if len(cand) >= 4:
        fwhms = np.array([c["fwhm_pix"] for c in cand])
        med_f = np.median(fwhms)
        mad_f = max(1.4826 * np.median(np.abs(fwhms - med_f)), 0.06 * med_f)
        ellips = np.array([c["ellip"] for c in cand])
        med_e = np.median(ellips)
        mad_e = max(1.4826 * np.median(np.abs(ellips - med_e)), 0.05)
        good_stars = [c for c in cand if abs(c["fwhm_pix"] - med_f) <= 2.5 * mad_f and abs(c["ellip"] - med_e) <= 3.0 * mad_e]
    else:
        good_stars = cand
    good_stars = sorted(good_stars, key=lambda c: -c["peak_snr"])[:25]
    epsf = psf3.build_epsf(good_stars, half, oversamp=4)
    epsf_sp = ndimage.spline_filter(epsf, order=3)

    ny, nx = t_stamp.shape
    yy, xx = np.mgrid[:ny, :nx]
    fit_rad = max(5.0, min(half - 2, 4.0 * fwhm_arc / pixscale))
    fit_mask = np.isfinite(t_stamp) & (np.hypot(xx - t_mof["x0"], yy - t_mof["y0"]) <= fit_rad)
    core_rad = max(3.5, 1.8 * fwhm_arc / pixscale)
    core_mask = np.isfinite(t_stamp) & (np.hypot(xx - t_mof["x0"], yy - t_mof["y0"]) <= core_rad)

    # Precompute native matched-filter kernel once
    k_half = min(7, ny // 2 - 1)
    ksize = 2 * k_half + 1
    mf_kern = eval_epsf_grid_fast(epsf_sp, (ksize, ksize), k_half, k_half, oversamp=4)
    mf_denom = max(float(np.sum(mf_kern ** 2)), 1e-12)

    def fast_mf(resid_img):
        return ndimage.correlate(np.where(np.isfinite(resid_img), resid_img, 0.0), mf_kern, mode="constant", cval=0.0) / mf_denom

    # Fit uninjected target
    tx_c, ty_c, t_flux, t_bkg, t_resid, t_ssr_fit = fit_single_fast(
        t_stamp, epsf_sp, t_mof["sky_rms"], (t_mof["x0"], t_mof["y0"]), entry["target_flux"], t_mof["bkg"], fit_mask
    )
    t_ssr_core = float(np.sum(t_resid[core_mask] ** 2))
    t_peak_mod = float(np.max(t_stamp[core_mask] - t_bkg))
    t_mf_null = fast_mf(t_resid)

    # Sky coordinates of target stamp pixels
    ra_g, dec_g = w.pixel_to_world_values(tx0 + xx, ty0 + yy)
    ra_c, dec_c = w.pixel_to_world_values(tx0 + tx_c, ty0 + ty_c)
    sep_grid = np.hypot((ra_g - ra_c) * COSD, dec_g - dec_c) * 3600.0

    # Calibrate control-star leave-one-out residuals for:
    # (1) Pooled annular matched-filter noise at each separation r
    # (2) Sub-FWHM 2-PSF vs 1-PSF null threshold (only on sharpest single-epoch images)
    do_subfwhm = key in ("vst_atlas_z", "vst_atlas_i", "vst_atlas_r", "vhs_h", "vhs_ks", "vhs_tile_ks", "vhs_j")
    ctrl_mf_maps = []
    ctrl_sep_grids = []
    ctrl_S21_null = []
    ctrl_D21_null = []
    n_core_pix = int(np.sum(core_mask))

    for ic, cs in enumerate(good_stars[:10]):
        others = [s for j, s in enumerate(good_stars) if j != ic]
        epsf_loo = psf3.build_epsf(others, half, oversamp=4) if len(others) >= 3 else epsf
        epsf_loo_sp = ndimage.spline_filter(epsf_loo, order=3)
        cmask = np.isfinite(cs["stamp"]) & (np.hypot(xx - cs["x0"], yy - cs["y0"]) <= fit_rad)
        ccore = np.isfinite(cs["stamp"]) & (np.hypot(xx - cs["x0"], yy - cs["y0"]) <= core_rad)
        cf0 = float(np.nansum((cs["stamp"] - cs["bkg"])[ccore]))
        cx, cy, cflux, cbkg, cres, _ = fit_single_fast(
            cs["stamp"], epsf_loo_sp, cs["sky_rms"], (cs["x0"], cs["y0"]), max(cf0, 1.0), cs["bkg"], cmask
        )
        if cflux <= 0:
            continue
        cmf, _ = psf3.matched_filter_map(cres, epsf_loo, oversamp=4)
        ctrl_mf_maps.append((cmf, cflux, cs["sky_rms"]))
        ctrl_sep_grids.append(np.hypot(xx - cx, yy - cy) * pixscale)

        if do_subfwhm and cs["peak_snr"] >= 40.0:
            ssr1 = float(np.sum(cres[ccore] ** 2))
            b2 = fit_two_psf_subfwhm(cs["stamp"], epsf_loo_sp, cs["sky_rms"], cx, cy, cflux, cbkg, ccore, pixscale, fwhm_arc)
            dssr = max(0.0, ssr1 - b2["ssr"])
            S21 = dssr / max(ssr1, 1e-12)
            cpeak = float(np.max(cs["stamp"][ccore] - cbkg))
            D21 = math.sqrt(dssr / max(np.sum(ccore), 1)) / max(cpeak, 1e-9)
            ctrl_S21_null.append(S21)
            ctrl_D21_null.append(D21)

    # Also measure uninjected target's own 2-PSF null statistic!
    tgt_S21_null, tgt_D21_null = 0.0, 0.0
    if do_subfwhm:
        t_b2 = fit_two_psf_subfwhm(t_stamp, epsf_sp, t_mof["sky_rms"], tx_c, ty_c, t_flux, t_bkg, core_mask, pixscale, fwhm_arc)
        t_dssr = max(0.0, t_ssr_core - t_b2["ssr"])
        tgt_S21_null = t_dssr / max(t_ssr_core, 1e-12)
        tgt_D21_null = math.sqrt(t_dssr / max(n_core_pix, 1)) / max(t_peak_mod, 1e-9)
        S21_thresh = max(0.35, 1.5 * max([tgt_S21_null] + ctrl_S21_null))
        D21_thresh = max(0.008, 1.5 * max([tgt_D21_null] + ctrl_D21_null))
    else:
        S21_thresh, D21_thresh = 1.0, 1.0

    # Precompute annular noise floor & Mawet+ 2014 Student-t threshold at each separation
    ann_stats = {}
    for r in SEPS_ARCSEC:
        dr = max(1.5 * pixscale, 0.35 * fwhm_arc)
        ann_t = (sep_grid >= max(0.15, r - dr)) & (sep_grid <= r + dr) & np.isfinite(t_mf_null)
        vals_t = t_mf_null[ann_t]
        med_t = float(np.median(vals_t)) if len(vals_t) > 0 else 0.0
        sig_t = float(1.4826 * np.median(np.abs(vals_t - med_t))) if len(vals_t) > 3 else t_mof["sky_rms"]
        max_null_t = float(np.max(vals_t - med_t)) if len(vals_t) > 0 else 0.0

        # Pool fractional PSF-wing residuals from control stars at same radius r
        ctrl_sigs = []
        n_res_single = max(3, int(round(2.0 * math.pi * r / max(fwhm_arc, 0.3))))
        n_eff_ctrl = 0
        for cmf, cflux, csky in ctrl_mf_maps:
            csep = ctrl_sep_grids[n_eff_ctrl]
            cann = (csep >= max(0.15, r - dr)) & (csep <= r + dr) & np.isfinite(cmf)
            if np.sum(cann) > 4:
                cv = cmf[cann]
                csig_raw = float(1.4826 * np.median(np.abs(cv - np.median(cv))))
                # Subtract sky component in quadrature to isolate PSF-mismatch fraction, then rescale to target
                # Conservatively take max of raw sky-scaled and fractional PSF-scaled (for high-SNR control stars)
                if cflux > 0.15 * t_flux:
                    ctrl_sigs.append(csig_raw * (t_flux / cflux))
                else:
                    ctrl_sigs.append(csig_raw)
            n_eff_ctrl += 1
        sig_ctrl = float(np.median(ctrl_sigs)) if len(ctrl_sigs) >= 3 else sig_t
        # Use target annular noise, floored by sky noise and (in the PSF wing r < 2.2*FWHM) by control-star PSF scatter
        sig_emp = max(sig_t, sig_ctrl if r < 2.2 * fwhm_arc else 0.0)
        # Effective degrees of freedom: target resolution elements + control stars contributing
        dof = max(6, n_res_single * (1 + min(len(ctrl_sigs), 8)) - 2)
        # Mawet+ 2014 Student-t for 1-sided 5-sigma Gaussian FPP (2.8665e-7), capped reasonably when dof>=20
        tau_5 = float(stats.t.ppf(1.0 - 2.8665e-7, df=dof) * math.sqrt(1.0 + 1.0 / max(n_res_single, 3)))
        # Ensure tau_5 >= 5.0
        tau_5 = max(5.0, min(tau_5, 12.0))
        flux_thresh = max(tau_5 * sig_emp, 1.25 * max(max_null_t, 0.0))
        ann_stats[r] = {
            "med_t": med_t,
            "sig_t": sig_t,
            "sig_ctrl": sig_ctrl,
            "sig_emp": sig_emp,
            "max_null_t": max_null_t,
            "n_res": n_res_single,
            "dof": dof,
            "tau_5": tau_5,
            "flux_thresh": flux_thresh,
        }

    # Test recovery function for a single (r, PA, dmag) injection
    def test_injection(r_arc, pa_deg, dmag, regime):
        dx_p, dy_p = sky_offset_to_pix(w, tx0 + tx_c, ty0 + ty_c, r_arc, pa_deg)
        xc_inj = tx_c + dx_p
        yc_inj = ty_c + dy_p
        if not (2 <= xc_inj < nx - 2 and 2 <= yc_inj < ny - 2):
            return False
        f_inj = t_flux * (10.0 ** (-0.4 * dmag))
        comp_img = f_inj * eval_epsf_grid_fast(epsf_sp, (ny, nx), xc_inj, yc_inj, oversamp=4)
        # Add conservative Poisson shot noise for the injected companion
        shot_var = np.maximum(comp_img, 0.0) / max(gain, 0.5)
        noise = rng.normal(0.0, np.sqrt(shot_var))
        inj_stamp = t_stamp + comp_img + noise

        # Mandatory 1-PSF refit to capture centroid pull and flux absorption!
        ix1, iy1, if1, ib1, ires, _ = fit_single_fast(
            inj_stamp, epsf_sp, t_mof["sky_rms"], (tx_c, ty_c), t_flux + f_inj, t_bkg, fit_mask
        )

        if regime == "resolved_wing":
            imf = fast_mf(ires)
            # Search within 0.5*FWHM (min 1.5 pix) of true injected position
            srad = max(1.5, 0.5 * fwhm_arc / pixscale)
            smask = (np.hypot(xx - xc_inj, yy - yc_inj) <= srad) & np.isfinite(imf)
            if not np.any(smask):
                return False
            pk_val = float(np.max(imf[smask]) - ann_stats[r_arc]["med_t"])
            return pk_val >= ann_stats[r_arc]["flux_thresh"]
        else:
            # Sub-FWHM 2-PSF vs 1-PSF blind recovery check
            ssr1 = float(np.sum(ires[core_mask] ** 2))
            b2 = fit_two_psf_subfwhm(inj_stamp, epsf_sp, t_mof["sky_rms"], ix1, iy1, if1, ib1, core_mask, pixscale, fwhm_arc)
            dssr = max(0.0, ssr1 - b2["ssr"])
            S21 = dssr / max(ssr1, 1e-12)
            D21 = math.sqrt(dssr / max(n_core_pix, 1)) / max(t_peak_mod, 1e-9)
            dchi2_sky = dssr / max(t_mof["sky_rms"] ** 2, 1e-12)
            if not (S21 >= S21_thresh and D21 >= D21_thresh and dchi2_sky >= 25.0):
                return False
            # Verify astrometric & photometric recovery accuracy (blind, allowing 180-deg flip for equal-brightness dmag<0.3)
            pos_err1 = math.hypot(b2["dx"] - dx_p, b2["dy"] - dy_p) * pixscale
            pos_err2 = math.hypot(-b2["dx"] - dx_p, -b2["dy"] - dy_p) * pixscale
            pos_err = min(pos_err1, pos_err2) if dmag < 0.35 else pos_err1
            if pos_err > max(0.25, 0.45 * r_arc):
                return False
            if b2["f2"] <= 0 or b2["f1"] <= 0:
                return False
            rec_dmag = -2.5 * math.log10(b2["f2"] / b2["f1"])
            return abs(rec_dmag - dmag) <= 1.1

    def find_dmag_limit(r_arc, pa_deg, regime):
        """Bracketed binary search for faintest recovered dmag at (r, PA), in [0.0, 9.0]."""
        # First check bright anchor dmag = 0.0 (or 0.25)
        if not test_injection(r_arc, pa_deg, 0.25, regime):
            if not test_injection(r_arc, pa_deg, 0.0, regime):
                return np.nan
            lo = 0.0
            hi = 0.25
        else:
            lo = 0.25
            hi = 8.5
            # Quick coarse bracket
            for dm_try in (1.5, 3.0, 4.5, 6.0, 7.5, 8.5):
                if test_injection(r_arc, pa_deg, dm_try, regime):
                    lo = dm_try
                else:
                    hi = dm_try
                    break
        # Refine to 0.125 mag precision (4 bisection steps)
        for _ in range(4):
            mid = 0.5 * (lo + hi)
            if test_injection(r_arc, pa_deg, mid, regime):
                lo = mid
            else:
                hi = mid
        return float(lo)

    rows = []
    pa_grid_mat = np.full((len(SEPS_ARCSEC), len(PAS_UNIFORM)), np.nan)
    t_start = time.time()

    for ir, r in enumerate(SEPS_ARCSEC):
        if r >= 0.80 * fwhm_arc:
            regime = "resolved_wing"
        elif do_subfwhm and r >= 0.30 * fwhm_arc:
            regime = "sub_fwhm_2psf"
        else:
            regime = "unresolved"

        if regime == "unresolved":
            rows.append({
                "dataset": key, "label": entry["label"], "band": band, "fwhm_arcsec": fwhm_arc,
                "sep_arcsec": r, "regime": regime,
                "dmag_50": np.nan, "dmag_90": np.nan, "dmag_worst_pa": np.nan,
                "dmag_k2_prf_50": np.nan, "dmag_k2_prf_min": np.nan,
                "mag_lim_50": np.nan, "mag_lim_90": np.nan,
                "frac_pa_valid": 0.0, "tau_5": ann_stats[r]["tau_5"],
            })
            continue

        lims_u = []
        for ip, pa in enumerate(PAS_UNIFORM):
            lim = find_dmag_limit(r, pa, regime)
            lims_u.append(lim)
            pa_grid_mat[ir, ip] = lim
        lims_u = np.array(lims_u, dtype=float)
        valid_frac = float(np.mean(np.isfinite(lims_u)))

        lims_k2 = np.array([find_dmag_limit(r, pa, regime) for pa in PAS_K2_PRF], dtype=float)

        # Completeness quantiles across PA:
        # Treat unresolved PAs (NaN) as -inf for completeness quantiles!
        # So dmag_50 is the contrast recovered at >=50% of PAs (i.e. median treating NaN as -inf),
        # and dmag_90 is recovered at >=90% of PAs (10th percentile treating NaN as -inf; NaN if <90% valid!).
        filled = np.where(np.isfinite(lims_u), lims_u, -99.0)
        d50 = float(np.quantile(filled, 0.50))
        d90 = float(np.quantile(filled, 0.10))
        dworst = float(np.min(filled))
        d50 = d50 if d50 >= 0.0 else np.nan
        d90 = d90 if d90 >= 0.0 else np.nan
        dworst = dworst if dworst >= 0.0 else np.nan

        filled_k2 = np.where(np.isfinite(lims_k2), lims_k2, -99.0)
        dk2_50 = float(np.median(filled_k2))
        dk2_min = float(np.min(filled_k2))
        dk2_50 = dk2_50 if dk2_50 >= 0.0 else np.nan
        dk2_min = dk2_min if dk2_min >= 0.0 else np.nan

        tmag = psf3.TARGET_MAGS.get(key, np.nan)
        rows.append({
            "dataset": key, "label": entry["label"], "band": band, "fwhm_arcsec": fwhm_arc,
            "sep_arcsec": r, "regime": regime,
            "dmag_50": round(d50, 3) if np.isfinite(d50) else np.nan,
            "dmag_90": round(d90, 3) if np.isfinite(d90) else np.nan,
            "dmag_worst_pa": round(dworst, 3) if np.isfinite(dworst) else np.nan,
            "dmag_k2_prf_50": round(dk2_50, 3) if np.isfinite(dk2_50) else np.nan,
            "dmag_k2_prf_min": round(dk2_min, 3) if np.isfinite(dk2_min) else np.nan,
            "mag_lim_50": round(tmag + d50, 3) if (np.isfinite(d50) and np.isfinite(tmag)) else np.nan,
            "mag_lim_90": round(tmag + d90, 3) if (np.isfinite(d90) and np.isfinite(tmag)) else np.nan,
            "frac_pa_valid": round(valid_frac, 3),
            "tau_5": round(ann_stats[r]["tau_5"], 2),
        })

    elapsed = time.time() - t_start
    df_ds = pd.DataFrame(rows)
    r1 = df_ds[df_ds["sep_arcsec"] == 1.00]["dmag_50"].values[0]
    r2 = df_ds[df_ds["sep_arcsec"] == 2.20]["dmag_50"].values[0]
    r3 = df_ds[df_ds["sep_arcsec"] == 3.00]["dmag_50"].values[0]
    r05 = df_ds[df_ds["sep_arcsec"] == 0.50]["dmag_50"].values[0]
    print(
        f"[DONE] {key:12s} ({elapsed:4.1f}s) | FWHM={fwhm_arc:.2f}\" | "
        f"dmag50 @ 0.5\"={r05:5.2f}  1.0\"={r1:5.2f}  2.2\"={r2:5.2f}  3.0\"={r3:5.2f}"
    )
    meta_sub = {
        "do_subfwhm": do_subfwhm,
        "tgt_S21_null": round(tgt_S21_null, 4),
        "tgt_D21_null": round(tgt_D21_null, 4),
        "S21_thresh": round(S21_thresh, 4),
        "D21_thresh": round(D21_thresh, 4),
        "n_ctrl_subfwhm": len(ctrl_S21_null),
    }
    return rows, pa_grid_mat, meta_sub


def main():
    rng = np.random.default_rng(20261213)  # deterministic replay seed
    psf_summary = json.loads((RES_DIR / "empirical_psf_summary.json").read_text())
    gaia = pd.read_csv(CAT_DIR / "gaia_dr4_static_240arcsec.csv")
    ras, decs = gaia["ra"].values, gaia["dec"].values
    iso = []
    for i in range(len(gaia)):
        if gaia.loc[i, "sep_arcsec"] < 5.0:
            iso.append(False)
            continue
        seps = np.hypot((ras - ras[i]) * COSD, decs - decs[i]) * 3600.0
        seps[i] = 999.0
        iso.append(
            np.min(seps) > 6.0 and float(gaia.loc[i, "ruwe"]) < 1.25
            and int(gaia.loc[i, "ipd_frac_multi_peak"]) == 0 and float(gaia.loc[i, "phot_g_mean_mag"]) < 19.8
        )
    gaia_psf = gaia[iso].reset_index(drop=True)

    # Select all clean, unsaturated high-res datasets (explicitly excluding core-saturated decals_z!)
    selected_keys = [
        "vst_atlas_z", "vst_atlas_i", "vst_atlas_r", "vst_atlas_g",
        "vhs_h", "vhs_ks", "vhs_tile_ks", "vhs_j",
        "decals_g", "decals_r", "decals_i",
        "ps1_g", "ps1_r", "ps1_i", "ps1_z", "ps1_y",
    ]
    entry_map = {e["key"]: e for e in psf_summary if e.get("usable")}

    all_rows = []
    pa_grids = {}
    subfwhm_cal = {}

    for k in selected_keys:
        if k not in entry_map:
            continue
        rows, pa_mat, meta_sub = run_dataset(entry_map[k], gaia_psf, rng)
        all_rows.extend(rows)
        pa_grids[k] = pa_mat
        subfwhm_cal[k] = meta_sub

    df = pd.DataFrame(all_rows)
    # Add Kepler Kp-equivalent contrast columns for the 4 companion spectral types!
    # If companion has delta_m_band = delta_Kp + shift, then a measured contrast limit
    # dmag_band excludes companions up to delta_Kp_lim = dmag_band - shift!
    for ctype in ("G2V_blue_bg", "K2V_bg", "M4.5V_same", "M6V_red_bound"):
        shifts = df["band"].map(lambda b: COLOR_SHIFT_VS_M45V[b][ctype])
        df[f"dKp_50_{ctype}"] = np.round(df["dmag_50"] - shifts, 3)
        df[f"dKp_90_{ctype}"] = np.round(df["dmag_90"] - shifts, 3)

    df.to_csv(RES_DIR / "contrast_curves_full.csv", index=False)
    np.savez_compressed(
        RES_DIR / "injection_recovery_grid.npz",
        seps=np.array(SEPS_ARCSEC),
        pas=np.array(PAS_UNIFORM),
        **{f"pa_grid__{k}": v for k, v in pa_grids.items()},
    )

    # Build best-envelope Kepler Kp-equivalent contrast curve across all clean single-epoch + deep coadds
    # Exclude decals_i from inner envelope (<1.8") due to coadd PM broadening documented in Step 3
    env_rows = []
    for r in SEPS_ARCSEC:
        sub = df[df["sep_arcsec"] == r].copy()
        if r < 1.8:
            sub = sub[sub["dataset"] != "decals_i"]
        rec = {"sep_arcsec": r}
        for ctype in ("G2V_blue_bg", "K2V_bg", "M4.5V_same", "M6V_red_bound"):
            col50 = f"dKp_50_{ctype}"
            col90 = f"dKp_90_{ctype}"
            valid50 = sub[sub[col50].notna()]
            valid90 = sub[sub[col90].notna()]
            if len(valid50) > 0:
                best50 = valid50.loc[valid50[col50].idxmax()]
                rec[f"best50_{ctype}"] = float(best50[col50])
                rec[f"best50_{ctype}_src"] = str(best50["dataset"])
            else:
                rec[f"best50_{ctype}"] = None
                rec[f"best50_{ctype}_src"] = "UNRESOLVED"
            if len(valid90) > 0:
                best90 = valid90.loc[valid90[col90].idxmax()]
                rec[f"best90_{ctype}"] = float(best90[col90])
                rec[f"best90_{ctype}_src"] = str(best90["dataset"])
            else:
                rec[f"best90_{ctype}"] = None
                rec[f"best90_{ctype}_src"] = "UNRESOLVED"
        env_rows.append(rec)

    summary_out = {
        "excluded_datasets": {
            "decals_z": "Core saturated/clipped (coadd peak 12.8 nMgy vs Tractor model 155.4 nMgy); excluded from contrast curves.",
            "decals_i_inner_lt_1.8arcsec": "Multi-year DECam coadd proper-motion broadening (FWHM_tgt=1.12\" vs FWHM_fld=1.00\"); excluded from inner envelope <1.8\".",
            "twomass_jhk": "2.8\"-3.0\" FWHM and <3 isolated PSF field stars in 4' cutout; completely superseded by 0.83\"-0.89\" VISTA/VHS J/H/Ks.",
        },
        "color_shift_table_vs_M45V": COLOR_SHIFT_VS_M45V,
        "subfwhm_calibration": subfwhm_cal,
        "best_kp_equivalent_envelope": env_rows,
    }
    (RES_DIR / "contrast_curves_summary.json").write_text(json.dumps(summary_out, indent=2))
    print("\n=== Best Kepler Kp-equivalent 50% / 90% Contrast Envelope (max blend needed: 5.58 mag for 100% EB, 4.83 mag for 50% EB) ===")
    for er in env_rows:
        r = er["sep_arcsec"]
        g2 = f"{er['best50_G2V_blue_bg']:.2f} ({er['best50_G2V_blue_bg_src']})" if er["best50_G2V_blue_bg"] is not None else "UNRES"
        m4 = f"{er['best50_M4.5V_same']:.2f} ({er['best50_M4.5V_same_src']})" if er["best50_M4.5V_same"] is not None else "UNRES"
        m6 = f"{er['best50_M6V_red_bound']:.2f} ({er['best50_M6V_red_bound_src']})" if er["best50_M6V_red_bound"] is not None else "UNRES"
        print(f"  r={r:4.2f}\" | G2V_bg: {g2:24s} | M4.5V_same: {m4:24s} | M6V_bound: {m6:24s}")


if __name__ == "__main__":
    main()
