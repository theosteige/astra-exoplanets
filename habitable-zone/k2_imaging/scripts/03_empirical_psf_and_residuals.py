#!/usr/bin/env python3
"""
Step 3: Empirical PSF modeling, saturation/SNR verification, control-star
PSF-variation calibration, and PSF-subtracted residual search around
EPIC 212609826 across all retrieved static high-resolution images.
"""
import json
import math
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage, optimize

warnings.filterwarnings("ignore")

BASE_DIR = Path(__file__).resolve().parent.parent
CUT_DIR = BASE_DIR / "raw_data" / "cutouts"
CAT_DIR = BASE_DIR / "raw_data" / "catalogs"
RES_DIR = BASE_DIR / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)

RA_2017_5 = 199.67311737220714
DEC_2017_5 = -10.367396820388777
PMRA = -41.367162037397215  # mas/yr (mu_alpha * cos(dec))
PMDEC = 1.3713986796320619  # mas/yr

# Known target catalog magnitudes for empirical photometric zero-point anchoring
TARGET_MAGS = {
    "vst_atlas_z": 14.407,
    "vst_atlas_i": 15.284,
    "vst_atlas_r": 16.830,
    "vst_atlas_g": 18.449,
    "vhs_ks": 12.095,
    "vhs_tile_ks": 12.095,
    "vhs_h": 12.357,
    "vhs_tile_h": 12.357,
    "vhs_j": 12.901,
    "decals_g": 18.173,
    "decals_r": 16.895,
    "decals_i": 15.305,
    "decals_z": 14.572,
    "ps1_g": 18.173,
    "ps1_r": 16.895,
    "ps1_i": 15.305,
    "ps1_z": 14.572,
    "ps1_y": 14.217,
    "twomass_j": 12.901,
    "twomass_h": 12.357,
    "twomass_k": 12.095,
}


def propagate_radec(epoch_yr: float):
    dt = epoch_yr - 2017.5
    dra_deg = (PMRA * dt / 3.6e6) / math.cos(math.radians(DEC_2017_5))
    ddec_deg = PMDEC * dt / 3.6e6
    return RA_2017_5 + dra_deg, DEC_2017_5 + ddec_deg


def parse_epoch_yr(hdr, fallback=2015.0):
    mjd = hdr.get("MJD-OBS")
    if mjd is not None:
        try:
            mjd_f = float(mjd)
            if mjd_f > 30000:
                return 2000.0 + (mjd_f - 51544.5) / 365.25
        except Exception:
            pass
    date_obs = hdr.get("DATE-OBS") or hdr.get("DATE")
    if isinstance(date_obs, str) and len(date_obs) >= 10:
        try:
            y = int(date_obs[0:4])
            m = int(date_obs[5:7])
            d = int(date_obs[8:10])
            return y + (m - 1) / 12.0 + (d - 1) / 365.25
        except Exception:
            pass
    return fallback


def robust_sky(stamp, r_in, r_out):
    ny, nx = stamp.shape
    cy, cx = (ny - 1) / 2.0, (nx - 1) / 2.0
    yy, xx = np.mgrid[:ny, :nx]
    rr = np.hypot(xx - cx, yy - cy)
    vals = stamp[(rr >= r_in) & (rr <= r_out) & np.isfinite(stamp)]
    if len(vals) < 10:
        vals = stamp[np.isfinite(stamp)]
    med = np.median(vals)
    mad = 1.4826 * np.median(np.abs(vals - med))
    if mad > 0:
        vals = vals[np.abs(vals - med) < 3.0 * mad]
    return float(np.median(vals)), float(1.4826 * np.median(np.abs(vals - np.median(vals))))


def fit_moffat_2d(stamp):
    """Fit elliptical 2D Moffat profile to estimate centroid, FWHM, ellipticity, PA."""
    ny, nx = stamp.shape
    cy0, cx0 = (ny - 1) / 2.0, (nx - 1) / 2.0
    yy, xx = np.mgrid[:ny, :nx]
    sky0, sig0 = robust_sky(stamp, min(ny, nx) * 0.35, min(ny, nx) * 0.48)
    sub = stamp - sky0
    # Initial peak near center
    win = (np.abs(xx - cx0) <= 5) & (np.abs(yy - cy0) <= 5)
    idx = np.nanargmax(np.where(win, sub, -np.inf))
    py, px = np.unravel_index(idx, stamp.shape)
    amp0 = max(float(sub[py, px]), 1e-6)
    mask = np.isfinite(stamp) & (np.hypot(xx - px, yy - py) <= min(10.0, ny * 0.4))

    def resid(p):
        amp, x0, y0, ax, ay, theta, beta, bkg = p
        dx = xx[mask] - x0
        dy = yy[mask] - y0
        ct, st = np.cos(theta), np.sin(theta)
        u = dx * ct + dy * st
        v = -dx * st + dy * ct
        r2 = (u / ax) ** 2 + (v / ay) ** 2
        model = bkg + amp * (1.0 + r2) ** (-beta)
        return model - stamp[mask]

    p0 = [amp0, float(px), float(py), 2.0, 2.0, 0.0, 3.0, sky0]
    lb = [0.0, px - 3.0, py - 3.0, 0.4, 0.4, -np.pi, 1.3, sky0 - 10 * max(sig0, 1e-6)]
    ub = [amp0 * 5.0, px + 3.0, py + 3.0, 10.0, 10.0, np.pi, 12.0, sky0 + 10 * max(sig0, 1e-6)]
    res = optimize.least_squares(resid, p0, bounds=(lb, ub), max_nfev=400)
    amp, x0, y0, ax, ay, theta, beta, bkg = res.x
    fwhm_a = 2.0 * max(ax, ay) * math.sqrt(2.0 ** (1.0 / beta) - 1.0)
    fwhm_b = 2.0 * min(ax, ay) * math.sqrt(2.0 ** (1.0 / beta) - 1.0)
    fwhm = math.sqrt(fwhm_a * fwhm_b)
    ellip = 1.0 - fwhm_b / fwhm_a if fwhm_a > 0 else 0.0
    pa_img = math.degrees(theta if ax >= ay else theta + math.pi / 2.0) % 180.0
    return {
        "amp": float(amp),
        "x0": float(x0),
        "y0": float(y0),
        "fwhm_pix": float(fwhm),
        "fwhm_maj_pix": float(fwhm_a),
        "fwhm_min_pix": float(fwhm_b),
        "ellip": float(ellip),
        "pa_img_deg": float(pa_img),
        "beta": float(beta),
        "bkg": float(bkg),
        "sky_rms": float(sig0),
        "peak_snr": float(amp / max(sig0, 1e-9)),
    }


def extract_stamp(img, xc, yc, half):
    ny, nx = img.shape
    ix, iy = int(round(xc)), int(round(yc))
    if ix - half < 0 or ix + half >= nx or iy - half < 0 or iy + half >= ny:
        return None, None, None
    st = img[iy - half : iy + half + 1, ix - half : ix + half + 1].astype(np.float64)
    return st, ix - half, iy - half


def build_epsf(stamps_info, half, oversamp=4):
    """Build 4x oversampled empirical PSF from centered, normalized field star stamps."""
    size = 2 * half + 1
    os_size = size * oversamp
    center_os = (os_size - 1) / 2.0
    # Grid for evaluating each shifted stamp on oversampled coords
    # Native pixel i corresponds to oversampled coord i * oversamp + (oversamp - 1)/2
    stack = []
    yy_os, xx_os = np.mgrid[:os_size, :os_size]
    for info in stamps_info:
        st = info["stamp"] - info["bkg"]
        x0, y0 = info["x0"], info["y0"]
        # Map oversampled pixel back to native stamp pixel
        # At center_os we want native (x0, y0)
        x_nat = x0 + (xx_os - center_os) / oversamp
        y_nat = y0 + (yy_os - center_os) / oversamp
        shifted = ndimage.map_coordinates(st, [y_nat, x_nat], order=3, mode="nearest")
        # Normalize by sum inside r = 2.5 * fwhm_pix (native)
        r_nat = np.hypot(xx_os - center_os, yy_os - center_os) / oversamp
        ap_flux = np.sum(shifted[r_nat <= max(4.0, 2.2 * info["fwhm_pix"])]) / (oversamp ** 2)
        if ap_flux <= 0 or not np.isfinite(ap_flux):
            continue
        stack.append(shifted / ap_flux)
    if len(stack) == 0:
        return None
    arr = np.array(stack)
    # Sigma-clipped median per oversampled pixel
    med = np.median(arr, axis=0)
    if len(stack) >= 4:
        mad = 1.4826 * np.median(np.abs(arr - med[None, :, :]), axis=0)
        mad = np.where(mad > 0, mad, 1e-12)
        mask = np.abs(arr - med[None, :, :]) <= 3.0 * mad[None, :, :]
        epsf = np.where(np.any(mask, axis=0), np.nanmedian(np.where(mask, arr, np.nan), axis=0), med)
    else:
        epsf = med
    # Subtract tiny residual pedestal in outer corners and normalize sum to 1 (in native pixel integral)
    r_nat = np.hypot(xx_os - center_os, yy_os - center_os) / oversamp
    outer = epsf[(r_nat >= half * 0.78) & (r_nat <= half * 0.95)]
    if len(outer) > 10:
        epsf = epsf - np.median(outer)
    # Taper softly beyond 0.85*half to avoid edge step
    taper = np.clip((half * 0.95 - r_nat) / (half * 0.15), 0.0, 1.0)
    epsf = epsf * taper
    norm = np.sum(epsf) / (oversamp ** 2)
    if norm > 0:
        epsf = epsf / norm
    return epsf


def eval_epsf(epsf, shape, x0, y0, oversamp=4):
    """Evaluate 4x oversampled ePSF onto a native pixel grid centered at (x0, y0)."""
    ny, nx = shape
    os_size = epsf.shape[0]
    center_os = (os_size - 1) / 2.0
    yy, xx = np.mgrid[:ny, :nx]
    x_os = center_os + (xx - x0) * oversamp
    y_os = center_os + (yy - y0) * oversamp
    return ndimage.map_coordinates(epsf, [y_os, x_os], order=3, mode="constant", cval=0.0)


def fit_single_epsf(stamp, epsf, sky_rms, oversamp=4, fit_radius=None, init_xy=None):
    """Fit single empirical PSF (x0, y0, flux, bkg) to a stamp."""
    ny, nx = stamp.shape
    cy, cx = (ny - 1) / 2.0, (nx - 1) / 2.0
    if init_xy is None:
        init_xy = (cx, cy)
    yy, xx = np.mgrid[:ny, :nx]
    if fit_radius is None:
        fit_radius = min(ny, nx) * 0.42
    mask = np.isfinite(stamp) & (np.hypot(xx - init_xy[0], yy - init_xy[1]) <= fit_radius)
    sky0, _ = robust_sky(stamp, min(ny, nx) * 0.35, min(ny, nx) * 0.48)
    flux0 = float(np.nansum((stamp - sky0)[np.hypot(xx - init_xy[0], yy - init_xy[1]) <= min(6.0, fit_radius)]))
    flux0 = max(flux0, 1e-6)

    # Inverse-variance-like weight (sky_rms^2 + gentle Poisson floor estimated from positive signal)
    sig_floor = max(sky_rms, 1e-9)

    def resid(p):
        x0, y0, flux, bkg = p
        mod = bkg + flux * eval_epsf(epsf, (ny, nx), x0, y0, oversamp=oversamp)
        return (mod[mask] - stamp[mask]) / sig_floor

    p0 = [init_xy[0], init_xy[1], flux0, sky0]
    lb = [init_xy[0] - 4.0, init_xy[1] - 4.0, 0.0, sky0 - 15 * sig_floor]
    ub = [init_xy[0] + 4.0, init_xy[1] + 4.0, flux0 * 5.0, sky0 + 15 * sig_floor]
    res = optimize.least_squares(resid, p0, bounds=(lb, ub), max_nfev=250)
    x0, y0, flux, bkg = res.x
    mod = bkg + flux * eval_epsf(epsf, (ny, nx), x0, y0, oversamp=oversamp)
    diff = stamp - mod
    return {
        "x0": float(x0),
        "y0": float(y0),
        "flux": float(flux),
        "bkg": float(bkg),
        "model": mod,
        "resid": diff,
        "chi2_sky": float(np.sum(((diff[mask]) / sig_floor) ** 2)),
        "ndof": int(np.sum(mask) - 4),
        "frac_rms": float(np.sqrt(np.mean(diff[mask] ** 2)) / max(np.max(mod - bkg), 1e-9)),
    }


def matched_filter_map(resid, epsf, oversamp=4):
    """Cross-correlate residual image with native-sampled ePSF core to estimate companion flux at each pixel."""
    ny, nx = resid.shape
    # Native-sampled PSF kernel (15x15)
    k_half = min(7, ny // 2 - 1)
    ksize = 2 * k_half + 1
    kern = eval_epsf(epsf, (ksize, ksize), k_half, k_half, oversamp=oversamp)
    denom = float(np.sum(kern ** 2))
    # Matched-filter amplitude estimator: A(x,y) = sum(R * P) / sum(P^2)
    clean_r = np.where(np.isfinite(resid), resid, 0.0)
    num = ndimage.correlate(clean_r, kern, mode="constant", cval=0.0)
    return num / max(denom, 1e-12), kern


def load_image_datasets():
    """Return list of (key, label, band, path, hdu_idx, plane_idx, sat_guess)."""
    ds = [
        ("vst_atlas_z", "VST-ATLAS OmegaCAM z", "z", CUT_DIR / "eso/vst_atlas_z_056.fits", 2, None, 55000.0),
        ("vst_atlas_i", "VST-ATLAS OmegaCAM i", "i", CUT_DIR / "eso/vst_atlas_i_058.fits", 2, None, 55000.0),
        ("vst_atlas_r", "VST-ATLAS OmegaCAM r", "r", CUT_DIR / "eso/vst_atlas_r_067.fits", 1, None, 55000.0),
        ("vst_atlas_g", "VST-ATLAS OmegaCAM g", "g", CUT_DIR / "eso/vst_atlas_g_106.fits", 1, None, 55000.0),
        ("vhs_h", "VISTA/VHS VIRCAM H (30s)", "H", CUT_DIR / "eso/vhs_h_081.fits", 1, None, 35000.0),
        ("vhs_ks", "VISTA/VHS VIRCAM Ks (30s)", "Ks", CUT_DIR / "eso/vhs_ks_081.fits", 1, None, 35000.0),
        ("vhs_j", "VISTA/VHS VIRCAM J (30s)", "J", CUT_DIR / "eso/vhs_j_090.fits", 1, None, 35000.0),
        ("vhs_tile_h", "VISTA/VHS VIRCAM H (60s tile)", "H", CUT_DIR / "eso/vhs_tile_h_60s.fits", 1, None, 35000.0),
        ("vhs_tile_ks", "VISTA/VHS VIRCAM Ks (60s tile)", "Ks", CUT_DIR / "eso/vhs_tile_ks_60s.fits", 1, None, 35000.0),
        ("decals_g", "Legacy Survey DR10 g", "g", CUT_DIR / "decals/ls_dr10_coadd_griz.fits", 0, 0, 1e6),
        ("decals_r", "Legacy Survey DR10 r", "r", CUT_DIR / "decals/ls_dr10_coadd_griz.fits", 0, 1, 1e6),
        ("decals_i", "Legacy Survey DR10 i", "i", CUT_DIR / "decals/ls_dr10_coadd_griz.fits", 0, 2, 1e6),
        ("decals_z", "Legacy Survey DR10 z", "z", CUT_DIR / "decals/ls_dr10_coadd_griz.fits", 0, 3, 1e6),
        ("ps1_g", "Pan-STARRS1 stack g", "g", CUT_DIR / "ps1/ps1_stack_g.fits", 0, None, 1e8),
        ("ps1_r", "Pan-STARRS1 stack r", "r", CUT_DIR / "ps1/ps1_stack_r.fits", 0, None, 1e8),
        ("ps1_i", "Pan-STARRS1 stack i", "i", CUT_DIR / "ps1/ps1_stack_i.fits", 0, None, 1e8),
        ("ps1_z", "Pan-STARRS1 stack z", "z", CUT_DIR / "ps1/ps1_stack_z.fits", 0, None, 1e8),
        ("ps1_y", "Pan-STARRS1 stack y", "y", CUT_DIR / "ps1/ps1_stack_y.fits", 0, None, 1e8),
        ("twomass_j", "2MASS Atlas J", "J", CUT_DIR / "twomass/twomass_j.fits", 0, None, 1e6),
        ("twomass_h", "2MASS Atlas H", "H", CUT_DIR / "twomass/twomass_h.fits", 0, None, 1e6),
        ("twomass_k", "2MASS Atlas Ks", "Ks", CUT_DIR / "twomass/twomass_k.fits", 0, None, 1e6),
    ]
    return ds


def main():
    gaia = pd.read_csv(CAT_DIR / "gaia_dr4_static_240arcsec.csv")
    # Identify isolated Gaia field stars (exclude target itself, require clean Gaia RUWE & no Gaia neighbor within 6")
    ras = gaia["ra"].values
    decs = gaia["dec"].values
    cosd = math.cos(math.radians(DEC_2017_5))
    iso = []
    for i in range(len(gaia)):
        if gaia.loc[i, "sep_arcsec"] < 5.0:
            iso.append(False)
            continue
        seps = np.hypot((ras - ras[i]) * cosd, decs - decs[i]) * 3600.0
        seps[i] = 999.0
        ok = (
            np.min(seps) > 6.0
            and float(gaia.loc[i, "ruwe"]) < 1.25
            and int(gaia.loc[i, "ipd_frac_multi_peak"]) == 0
            and float(gaia.loc[i, "phot_g_mean_mag"]) < 19.8
        )
        iso.append(ok)
    gaia_psf = gaia[iso].reset_index(drop=True)
    print(f"Isolated Gaia DR4 PSF candidate stars in 240\": {len(gaia_psf)}")

    summary = []
    epsf_archive = {}

    for key, label, band, path, hdu_idx, plane_idx, sat_lim in load_image_datasets():
        if not path.exists():
            continue
        with fits.open(path) as hdul:
            hdu = hdul[hdu_idx]
            hdr = hdu.header
            data = hdu.data
            if plane_idx is not None:
                img = data[plane_idx].astype(np.float64)
                # Check band label in header if present
                bkey = hdr.get(f"BAND{plane_idx}", band)
            else:
                img = data.astype(np.float64)
                bkey = band
            w = WCS(hdr, naxis=2)
            pixscale = float(np.sqrt(np.abs(np.linalg.det(w.pixel_scale_matrix))) * 3600.0)
            epoch_yr = parse_epoch_yr(hdr, fallback=2018.0 if "decals" in key else (1999.3 if "twomass" in key else 2013.0))

        # Target predicted position at image epoch
        ra_ep, dec_ep = propagate_radec(epoch_yr)
        tx_pred, ty_pred = w.world_to_pixel_values(ra_ep, dec_ep)
        tx_pred, ty_pred = float(tx_pred), float(ty_pred)

        # Stamp half-size covering at least 5.5" (and >= 13 pix)
        half = max(13, min(28, int(math.ceil(6.0 / pixscale))))
        t_stamp, tx0, ty0 = extract_stamp(img, tx_pred, ty_pred, half)
        if t_stamp is None:
            print(f"[SKIP] {key}: target near edge")
            continue
        t_mof = fit_moffat_2d(t_stamp)
        # Convert target Moffat centroid to sky coords & compare to propagated Gaia DR4 position
        tx_img = tx0 + t_mof["x0"]
        ty_img = ty0 + t_mof["y0"]
        t_ra_meas, t_dec_meas = w.pixel_to_world_values(tx_img, ty_img)
        astro_de = (float(t_ra_meas) - ra_ep) * cosd * 3600.0
        astro_dn = (float(t_dec_meas) - dec_ep) * 3600.0
        astro_dr = math.hypot(astro_de, astro_dn)
        t_peak_raw = float(np.nanmax(t_stamp[half - 3 : half + 4, half - 3 : half + 4]))
        saturated = (t_peak_raw >= sat_lim)

        # Gather clean field star stamps for empirical PSF
        cand_stars = []
        ny, nx = img.shape
        for _, row in gaia_psf.iterrows():
            dt = epoch_yr - 2017.5
            pmra_s = float(row["pmra"]) if np.isfinite(row["pmra"]) else 0.0
            pmdec_s = float(row["pmdec"]) if np.isfinite(row["pmdec"]) else 0.0
            sra = float(row["ra"]) + (pmra_s * dt / 3.6e6) / cosd
            sdec = float(row["dec"]) + (pmdec_s * dt / 3.6e6)
            sx, sy = w.world_to_pixel_values(sra, sdec)
            sx, sy = float(sx), float(sy)
            if not (half + 8 <= sx < nx - half - 8 and half + 8 <= sy < ny - half - 8):
                continue
            st, sx0, sy0 = extract_stamp(img, sx, sy, half)
            if st is None or np.sum(~np.isfinite(st)) > 2:
                continue
            p_raw = float(np.nanmax(st[half - 3 : half + 4, half - 3 : half + 4]))
            if p_raw >= sat_lim * 0.85:
                continue
            try:
                mf = fit_moffat_2d(st)
            except Exception:
                continue
            # Require decent SNR, centroid near expected Gaia coord (<1.5"), reasonable FWHM
            if mf["peak_snr"] < 15.0:
                continue
            if math.hypot(mf["x0"] - half, mf["y0"] - half) * pixscale > 1.5:
                continue
            if mf["fwhm_pix"] < 1.1 or mf["fwhm_pix"] > 10.0:
                continue
            mf["stamp"] = st
            mf["gaia_id"] = str(int(row["source_id"]))
            mf["gmag"] = float(row["phot_g_mean_mag"])
            cand_stars.append(mf)

        # Reject FWHM / ellipticity outliers among field stars (robust sigma clip)
        if len(cand_stars) >= 4:
            fwhms = np.array([c["fwhm_pix"] for c in cand_stars])
            med_f = np.median(fwhms)
            mad_f = max(1.4826 * np.median(np.abs(fwhms - med_f)), 0.06 * med_f)
            ellips = np.array([c["ellip"] for c in cand_stars])
            med_e = np.median(ellips)
            mad_e = max(1.4826 * np.median(np.abs(ellips - med_e)), 0.05)
            good_stars = [
                c for c in cand_stars
                if abs(c["fwhm_pix"] - med_f) <= 2.5 * mad_f and abs(c["ellip"] - med_e) <= 3.0 * mad_e
            ]
        else:
            good_stars = cand_stars

        # Sort by peak SNR descending and cap at top 25 stars
        good_stars = sorted(good_stars, key=lambda c: -c["peak_snr"])[:25]
        if len(good_stars) < 3:
            print(f"[WARN] {key:14s} | only {len(good_stars)} field PSF stars (fwhm_t={t_mof['fwhm_pix']*pixscale:.3f}\")")
            summary.append({
                "key": key, "label": label, "band": bkey, "pixscale": pixscale,
                "epoch_yr": epoch_yr, "n_psf_stars": len(good_stars),
                "target_fwhm_arcsec": t_mof["fwhm_pix"] * pixscale,
                "target_peak_snr": t_mof["peak_snr"], "usable": False,
            })
            continue

        epsf = build_epsf(good_stars, half, oversamp=4)
        # Fit empirical PSF to target
        fit_rad = max(5.0, min(half - 2, 4.0 * np.median([c["fwhm_pix"] for c in good_stars])))
        t_fit = fit_single_epsf(t_stamp, epsf, t_mof["sky_rms"], oversamp=4, fit_radius=fit_rad, init_xy=(t_mof["x0"], t_mof["y0"]))

        # Leave-one-out control-star residuals (to calibrate real PSF variation!)
        ctrl_frac_rms = []
        ctrl_fwhm_arcsec = [c["fwhm_pix"] * pixscale for c in good_stars]
        ctrl_ellip = [c["ellip"] for c in good_stars]
        for idx_c, cs in enumerate(good_stars[:12]):
            others = [s for j, s in enumerate(good_stars) if j != idx_c]
            epsf_loo = build_epsf(others, half, oversamp=4) if len(others) >= 3 else epsf
            cfit = fit_single_epsf(cs["stamp"], epsf_loo, cs["sky_rms"], oversamp=4, fit_radius=fit_rad, init_xy=(cs["x0"], cs["y0"]))
            ctrl_frac_rms.append(cfit["frac_rms"])

        # Matched-filter search in target residual within 0.2"-5.0"
        mf_flux, _ = matched_filter_map(t_fit["resid"], epsf, oversamp=4)
        ny_s, nx_s = t_stamp.shape
        yy, xx = np.mgrid[:ny_s, :nx_s]
        # Compute sky-aligned dE, dN (in arcsec) for every pixel in stamp using WCS Jacobian
        cd = w.pixel_scale_matrix  # deg/pix: [dra*cosd?, ddec] -> compute exact via world coords
        ra_grid, dec_grid = w.pixel_to_world_values(tx0 + xx, ty0 + yy)
        ra_c, dec_c = w.pixel_to_world_values(tx0 + t_fit["x0"], ty0 + t_fit["y0"])
        de_arc = (ra_grid - ra_c) * cosd * 3600.0
        dn_arc = (dec_grid - dec_c) * 3600.0
        sep_arc = np.hypot(de_arc, dn_arc)
        pa_deg = (np.degrees(np.arctan2(de_arc, dn_arc)) + 360.0) % 360.0

        # Empirical annular noise & max positive residual peak in 0.2"-3.0" and 3.0"-5.0"
        fwhm_field = float(np.median(ctrl_fwhm_arcsec))
        fwhm_field_std = float(1.4826 * np.median(np.abs(np.array(ctrl_fwhm_arcsec) - fwhm_field)))
        t_fwhm_arc = float(t_mof["fwhm_pix"] * pixscale)

        # Scan annuli for any significant residual peak (> 3.5 sigma_emp)
        peak_candidates = []
        for r_lo, r_hi in [(0.4, 0.8), (0.8, 1.5), (1.5, 2.5), (2.5, 3.5), (3.5, 5.0)]:
            ann = (sep_arc >= r_lo) & (sep_arc < r_hi) & np.isfinite(mf_flux)
            if np.sum(ann) < 8:
                continue
            vals = mf_flux[ann]
            sig_ann = float(1.4826 * np.median(np.abs(vals - np.median(vals))))
            if sig_ann <= 0:
                continue
            snr_ann = (vals - np.median(vals)) / sig_ann
            jmax = int(np.argmax(snr_ann))
            max_snr = float(snr_ann[jmax])
            max_flux = float(vals[jmax])
            r_pk = float(sep_arc[ann][jmax])
            pa_pk = float(pa_deg[ann][jmax])
            dmag_pk = -2.5 * math.log10(max_flux / t_fit["flux"]) if max_flux > 0 and t_fit["flux"] > 0 else 99.0
            peak_candidates.append({
                "r_bin": [r_lo, r_hi],
                "max_snr_emp": round(max_snr, 2),
                "sep_arcsec": round(r_pk, 3),
                "pa_deg": round(pa_pk, 1),
                "dmag": round(dmag_pk, 2),
            })

        zp_emp = TARGET_MAGS.get(key, np.nan) + 2.5 * math.log10(max(t_fit["flux"], 1e-12))
        rec = {
            "key": key,
            "label": label,
            "band": bkey,
            "path_rel": str(path.relative_to(BASE_DIR)),
            "hdu_idx": hdu_idx,
            "plane_idx": plane_idx,
            "pixscale_arcsec": round(pixscale, 4),
            "epoch_yr": round(epoch_yr, 3),
            "half_pix": half,
            "n_psf_stars": len(good_stars),
            "field_fwhm_arcsec": round(fwhm_field, 3),
            "field_fwhm_mad_arcsec": round(fwhm_field_std, 3),
            "target_fwhm_arcsec": round(t_fwhm_arc, 3),
            "target_minus_field_fwhm_arcsec": round(t_fwhm_arc - fwhm_field, 3),
            "target_ellip": round(t_mof["ellip"], 3),
            "field_ellip_median": round(float(np.median(ctrl_ellip)), 3),
            "target_peak_snr": round(t_mof["peak_snr"], 1),
            "target_peak_raw": round(t_peak_raw, 1),
            "saturated": bool(saturated),
            "target_flux": float(t_fit["flux"]),
            "sky_rms": float(t_mof["sky_rms"]),
            "empirical_zp_mag": round(float(zp_emp), 3) if np.isfinite(zp_emp) else None,
            "target_frac_rms": round(t_fit["frac_rms"], 4),
            "ctrl_frac_rms_median": round(float(np.median(ctrl_frac_rms)), 4),
            "ctrl_frac_rms_max": round(float(np.max(ctrl_frac_rms)), 4),
            "astrom_offset_gaia_arcsec": {"dE": round(astro_de, 3), "dN": round(astro_dn, 3), "dR": round(astro_dr, 3)},
            "annular_max_residuals": peak_candidates,
            "usable": True,
        }
        summary.append(rec)
        epsf_archive[key] = {
            "epsf": epsf,
            "t_stamp": t_stamp,
            "t_resid": t_fit["resid"],
            "t_model": t_fit["model"],
            "mf_flux": mf_flux,
            "de_arc": de_arc,
            "dn_arc": dn_arc,
            "t_x0": t_fit["x0"],
            "t_y0": t_fit["y0"],
            "t_flux": t_fit["flux"],
            "t_bkg": t_fit["bkg"],
            "sky_rms": t_mof["sky_rms"],
            "pixscale": pixscale,
            "fwhm_field": fwhm_field,
        }
        max_snr_all = max((p["max_snr_emp"] for p in peak_candidates), default=0.0)
        print(
            f"[OK] {key:12s} | N*={len(good_stars):2d} | FWHM_fld={fwhm_field:.3f}\"±{fwhm_field_std:.3f}\" "
            f"FWHM_tgt={t_fwhm_arc:.3f}\" | e_t={t_mof['ellip']:.2f} (fld={np.median(ctrl_ellip):.2f}) | "
            f"SNR={t_mof['peak_snr']:6.1f} | rms_t={t_fit['frac_rms']:.4f} (ctrl_med={np.median(ctrl_frac_rms):.4f}) | "
            f"maxResSNR={max_snr_all:.2f} | sat={saturated}"
        )

    (RES_DIR / "empirical_psf_summary.json").write_text(json.dumps(summary, indent=2))
    np.savez_compressed(
        RES_DIR / "empirical_psf_products.npz",
        **{f"{k}__{sub}": v for k, d in epsf_archive.items() for sub, v in d.items() if isinstance(v, np.ndarray)},
    )
    print(f"\nSaved empirical PSF summary for {len(summary)} images to results/empirical_psf_summary.json")


if __name__ == "__main__":
    main()
