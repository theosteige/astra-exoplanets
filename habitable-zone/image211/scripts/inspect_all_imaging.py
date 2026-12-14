#!/usr/bin/env python3
"""Inspect geometry, epochs, WCS accuracy, saturation, and measured PSF across
the priority ExoFOP UKIRT WFCAM K-band image and all archival static cutouts.
"""
import json
import math
import warnings
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from scipy.optimize import curve_fit

warnings.filterwarnings("ignore")

# Gaia DR4 astrometry (epoch 2017.5)
RA0 = 130.14671082072243
DEC0 = 18.796492301973693
EPOCH0 = 2017.5
PMRA = 48.2784432323149   # mas/yr (already includes cos(dec))
PMDEC = -92.23222284471991 # mas/yr
PLX = 12.590340666508022

def gaia_pos(epoch):
    dt = epoch - EPOCH0
    ra = RA0 + (PMRA / 3.6e6) * dt / math.cos(math.radians(DEC0))
    dec = DEC0 + (PMDEC / 3.6e6) * dt
    return ra, dec

def parse_epoch(hdr, fallback=None):
    for key in ["MJD-OBS", "MJDATE", "MJD_OBS", "MJD"]:
        if key in hdr and hdr[key] not in (None, "", 0):
            try:
                mjd = float(hdr[key])
                if 30000 < mjd < 70000:
                    return Time(mjd, format="mjd").jyear
            except Exception:
                pass
    for key in ["DATE-OBS", "DATE_OBS", "DATE-AVG"]:
        if key in hdr and hdr[key]:
            s = str(hdr[key]).strip()
            try:
                return Time(s).jyear
            except Exception:
                # Try YYYY-MM-DD or DD/MM/YY
                if len(s) == 8 and s[2] == "/" and s[5] == "/":
                    dd, mm, yy = s.split("/")
                    yr = 1900 + int(yy) if int(yy) > 30 else 2000 + int(yy)
                    return Time(f"{yr:04d}-{mm}-{dd}").jyear
    if "EPOCH" in hdr:
        try:
            e = float(hdr["EPOCH"])
            if 1945 < e < 2030:
                return e
        except Exception:
            pass
    return fallback

def fit_2d_moffat_and_gauss(patch):
    ny, nx = patch.shape
    yy, xx = np.mgrid[:ny, :nx]
    # Estimate sky from border
    border = np.concatenate([patch[0, :], patch[-1, :], patch[:, 0], patch[:, -1]])
    sky0 = float(np.nanmedian(border))
    sub = patch - sky0
    # Peak near center
    cbox = sub[ny//2-4:ny//2+5, nx//2-4:nx//2+5]
    if cbox.size == 0 or not np.any(np.isfinite(cbox)):
        return None
    iy, ix = np.unravel_index(np.nanargmax(cbox), cbox.shape)
    y0_init = ny//2 - 4 + iy
    x0_init = nx//2 - 4 + ix
    amp_init = float(sub[y0_init, x0_init])
    if amp_init <= 0:
        return None

    # 2D elliptical Gaussian
    def g2d(coords, amp, x0, y0, sx, sy, theta, bg):
        x, y = coords
        ct, st = np.cos(theta), np.sin(theta)
        xr = (x - x0) * ct + (y - y0) * st
        yr = -(x - x0) * st + (y - y0) * ct
        return bg + amp * np.exp(-0.5 * ((xr / sx)**2 + (yr / sy)**2))

    # 2D circular Moffat
    def m2d(coords, amp, x0, y0, alpha, beta, bg):
        x, y = coords
        r2 = (x - x0)**2 + (y - y0)**2
        return bg + amp * (1.0 + r2 / (alpha**2))**(-beta)

    mask = np.isfinite(patch)
    xdata = np.vstack([xx[mask], yy[mask]])
    ydata = patch[mask]
    out = {"peak_raw": float(patch[y0_init, x0_init]), "sky_border": sky0, "peak_sub": amp_init}
    try:
        p0 = [amp_init, x0_init, y0_init, 2.0, 2.0, 0.0, sky0]
        bounds = ([0, 0, 0, 0.4, 0.4, -np.pi, -np.inf], [np.inf, nx, ny, 15.0, 15.0, np.pi, np.inf])
        popt, _ = curve_fit(g2d, xdata, ydata, p0=p0, bounds=bounds, maxfev=5000)
        amp, x0, y0, sx, sy, theta, bg = popt
        fwhm_x = 2.35482 * sx
        fwhm_y = 2.35482 * sy
        fwhm_g = math.sqrt(fwhm_x * fwhm_y)
        ell = 1.0 - min(sx, sy) / max(sx, sy)
        out.update({
            "x0": float(x0), "y0": float(y0),
            "gauss_fwhm_pix": float(fwhm_g),
            "gauss_fwhm_major_pix": float(max(fwhm_x, fwhm_y)),
            "gauss_fwhm_minor_pix": float(min(fwhm_x, fwhm_y)),
            "gauss_ellipticity": float(ell),
            "gauss_amp": float(amp),
            "gauss_bg": float(bg),
        })
    except Exception as e:
        out["gauss_err"] = str(e)

    try:
        p0 = [amp_init, out.get("x0", x0_init), out.get("y0", y0_init), 2.5, 2.5, sky0]
        bounds = ([0, 0, 0, 0.3, 1.05, -np.inf], [np.inf, nx, ny, 20.0, 20.0, np.inf])
        popt, _ = curve_fit(m2d, xdata, ydata, p0=p0, bounds=bounds, maxfev=5000)
        amp, x0, y0, alpha, beta, bg = popt
        fwhm_m = 2.0 * alpha * math.sqrt(2.0**(1.0 / beta) - 1.0)
        out.update({
            "moffat_fwhm_pix": float(fwhm_m),
            "moffat_alpha": float(alpha),
            "moffat_beta": float(beta),
            "moffat_amp": float(amp),
            "moffat_x0": float(x0),
            "moffat_y0": float(y0),
        })
    except Exception as e:
        out["moffat_err"] = str(e)
    return out

files = [
    ("UKIRT_K_2016", "data/exofop_ukirt/211904757I-kc20160122.fits", 1, 2016.059),
    ("CFHT_MP_i_5s_955441", "data/cutouts/cfht_mp_i_5s_955441.fits", None, 2007.86),
    ("CFHT_MP_i_5s_955442", "data/cutouts/cfht_mp_i_5s_955442.fits", None, 2007.86),
    ("CFHT_MP_i_30s_955444", "data/cutouts/cfht_mp_i_30s_955444.fits", None, 2007.86),
    ("CFHT_CFH12K_R_5s_531859", "data/cutouts/cfht_cfh12k_R_5s_531859.fits", None, 2000.34),
    ("CFHT_MegaPipe_i", "data/cutouts/cfht_megapipe_i_mp9702.fits", None, 2007.86),
    ("CFHT_MegaPipe_r", "data/cutouts/cfht_megapipe_r_mp9601.fits", None, 2005.0),
    ("Subaru_SC_10s_52855", "data/cutouts/subaru_sc_10s_52855.fits", None, 2007.23),
    ("PS1_g", "data/cutouts/ps1_g.fits", 0, 2012.0),
    ("PS1_r", "data/cutouts/ps1_r.fits", 0, 2012.0),
    ("PS1_i", "data/cutouts/ps1_i.fits", 0, 2012.0),
    ("PS1_z", "data/cutouts/ps1_z.fits", 0, 2012.0),
    ("PS1_y", "data/cutouts/ps1_y.fits", 0, 2012.0),
    ("LS_DR10_g", "data/cutouts/ls_dr10_g.fits", 0, 2017.0),
    ("LS_DR10_r", "data/cutouts/ls_dr10_r.fits", 0, 2017.0),
    ("LS_DR10_i", "data/cutouts/ls_dr10_i.fits", 0, 2017.0),
    ("LS_DR10_z", "data/cutouts/ls_dr10_z.fits", 0, 2017.0),
    ("SDSS_r", "data/cutouts/sdss_r.fits", 0, 2004.95),
    ("SDSS_i", "data/cutouts/sdss_i.fits", 0, 2004.95),
    ("2MASS_K", "data/cutouts/2mass_K.fits", 0, 1998.8),
    ("DSS1_POSS1_red", "data/cutouts/dss_poss1_red.fits", 0, 1955.0),
    ("DSS1_POSS1_blue", "data/cutouts/dss_poss1_blue.fits", 0, 1955.0),
    ("DSS2_POSS2_red", "data/cutouts/dss_poss2ukstu_red.fits", 0, 1990.0),
    ("DSS2_POSS2_ir", "data/cutouts/dss_poss2ukstu_ir.fits", 0, 1996.0),
]

summary = {}
print(f"{'Name':24s} {'Epoch':7s} {'Shape':11s} {'Pix\"':6s} {'FWHM_G\"':7s} {'FWHM_M\"':7s} {'Ell':5s} {'Peak':10s} {'WCS_err\"':8s} {'PM_to16\"':8s}")
print("-" * 105)

for name, path, hdu_idx, fb_ep in files:
    p = Path(path)
    if not p.exists():
        continue
    try:
        with fits.open(p) as hdul:
            # pick first HDU with 2D image data if hdu_idx is None
            if hdu_idx is None:
                idx = None
                for i, h in enumerate(hdul):
                    if h.data is not None and h.data.ndim == 2:
                        idx = i
                        break
                if idx is None:
                    print(f"{name:24s} NO 2D HDU (n={len(hdul)})")
                    continue
            else:
                idx = hdu_idx
            hdu = hdul[idx]
            data = np.asarray(hdu.data, dtype=float)
            hdr = hdu.header
            # Combine primary header info for epoch
            ep = parse_epoch(hdr, None)
            if ep is None and idx != 0:
                ep = parse_epoch(hdul[0].header, fb_ep)
            if ep is None:
                ep = fb_ep
            wcs = WCS(hdr, naxis=2)
            # Pixel scale via Jacobian
            ny, nx = data.shape
            cx, cy = nx / 2.0, ny / 2.0
            c0 = wcs.pixel_to_world(cx, cy)
            c1 = wcs.pixel_to_world(cx + 1.0, cy)
            c2 = wcs.pixel_to_world(cx, cy + 1.0)
            psx = c0.separation(c1).arcsec
            psy = c0.separation(c2).arcsec
            pixscale = math.sqrt(psx * psy)

            # Predicted position at this epoch
            ra_ep, dec_ep = gaia_pos(ep)
            tx, ty = wcs.all_world2pix([[ra_ep, dec_ep]], 0)[0]
            # Distance from 2016.059 position
            ra_16, dec_16 = gaia_pos(2016.059)
            pm_sep = math.hypot((ra_ep - ra_16)*math.cos(math.radians(DEC0)), dec_ep - dec_16) * 3600.0

            # Extract patch around predicted position
            half = max(10, int(round(4.0 / pixscale)))
            ix0, iy0 = int(round(tx)), int(round(ty))
            if ix0 - half < 0 or iy0 - half < 0 or ix0 + half >= nx or iy0 + half >= ny:
                print(f"{name:24s} {ep:7.2f} {str(data.shape):11s} {pixscale:6.3f} OUT OF BOUNDS ({tx:.1f},{ty:.1f})")
                summary[name] = {"epoch": ep, "shape": list(data.shape), "pixscale": pixscale, "note": "target near/out of edge"}
                continue
            patch = data[iy0-half:iy0+half+1, ix0-half:ix0+half+1]
            fit = fit_2d_moffat_and_gauss(patch)
            if fit and "x0" in fit:
                meas_x = ix0 - half + fit["x0"]
                meas_y = iy0 - half + fit["y0"]
                wcs_err = math.hypot(meas_x - tx, meas_y - ty) * pixscale
                fg = fit["gauss_fwhm_pix"] * pixscale
                fm = fit.get("moffat_fwhm_pix", float("nan")) * pixscale
                ell = fit["gauss_ellipticity"]
                pk = fit["peak_raw"]
                print(f"{name:24s} {ep:7.2f} {str(data.shape):11s} {pixscale:6.3f} {fg:7.3f} {fm:7.3f} {ell:5.3f} {pk:10.1f} {wcs_err:8.3f} {pm_sep:8.2f}")
                # Check SATURATE header if present
                sat = hdr.get("SATURATE", hdul[0].header.get("SATURATE", None))
                expt = hdr.get("EXPTIME", hdul[0].header.get("EXPTIME", hdr.get("EXP_TIME", hdul[0].header.get("EXP_TIME", None))))
                summary[name] = {
                    "file": path, "hdu": idx, "epoch": round(ep, 4),
                    "shape": list(data.shape), "pixscale_arcsec": round(pixscale, 5),
                    "exptime": expt, "saturate_hdr": sat,
                    "pred_xy": [round(float(tx), 3), round(float(ty), 3)],
                    "meas_xy": [round(float(meas_x), 3), round(float(meas_y), 3)],
                    "wcs_offset_arcsec": round(wcs_err, 4),
                    "pm_from_2016_arcsec": round(pm_sep, 3),
                    "gauss_fwhm_arcsec": round(fg, 4),
                    "moffat_fwhm_arcsec": round(fm, 4) if np.isfinite(fm) else None,
                    "ellipticity": round(ell, 4),
                    "peak_raw": round(pk, 2),
                    "sky_border": round(fit["sky_border"], 2),
                    "moffat_beta": round(fit.get("moffat_beta", float("nan")), 3) if "moffat_beta" in fit else None,
                    "n_hdus": len(hdul),
                }
            else:
                print(f"{name:24s} {ep:7.2f} {str(data.shape):11s} {pixscale:6.3f} FIT FAILED")
    except Exception as e:
        print(f"{name:24s} ERROR: {e}")

Path("outputs/all_imaging_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
