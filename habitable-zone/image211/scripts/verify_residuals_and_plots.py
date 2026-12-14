#!/usr/bin/env python3
"""Self-contained verification of:
1. UKIRT 1.1"-2.1" quadrupole PSF-ellipticity residual vs 2D elliptical Moffat subtraction.
2. CFHT 2007.86 i-band direct check at the exact future 2015-2018 K2/UKIRT sky positions!
3. Detailed UKIRT inner recovery check (1.0"-2.0") to understand why Mawet 5-sigma fails inside 2.0".
"""
import json
import math
import warnings
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from scipy.ndimage import shift as nd_shift
from scipy.optimize import curve_fit
from scipy.stats import t as student_t

warnings.filterwarnings("ignore")

def aperture_sum_exact(img, cx, cy, r_ap, oversamp=4):
    ny, nx = img.shape
    x1 = max(0, int(math.floor(cx - r_ap - 1)))
    x2 = min(nx, int(math.ceil(cx + r_ap + 2)))
    y1 = max(0, int(math.floor(cy - r_ap - 1)))
    y2 = min(ny, int(math.ceil(cy + r_ap + 2)))
    sub = np.linspace(-0.5 + 0.5/oversamp, 0.5 - 0.5/oversamp, oversamp)
    ox, oy = np.meshgrid(sub, sub)
    ox, oy = ox.ravel(), oy.ravel()
    total = 0.0
    for y in range(y1, y2):
        dy2 = (y + oy - cy)**2
        for x in range(x1, x2):
            frac = np.mean(((x + ox - cx)**2 + dy2) <= r_ap**2)
            if frac > 0:
                total += frac * img[y, x]
    return float(total)

def non_overlapping_ring_apertures(resid, cx, cy, r_pix, fwhm_pix, theta0=0.0):
    n_res = int(math.floor(2.0 * math.pi * r_pix / fwhm_pix))
    r_ap = 0.5 * fwhm_pix
    angles = theta0 + np.linspace(0.0, 2.0 * math.pi, n_res, endpoint=False)
    vals = [aperture_sum_exact(resid, cx + r_pix*math.cos(a), cy + r_pix*math.sin(a), r_ap, 4) for a in angles]
    return np.array(vals), angles

def subpixel_centroid(img, x0, y0, r_box=5):
    ny, nx = img.shape
    cx, cy = float(x0), float(y0)
    for _ in range(8):
        ix, iy = int(round(cx)), int(round(cy))
        x1, x2 = max(0, ix - r_box), min(nx, ix + r_box + 1)
        y1, y2 = max(0, iy - r_box), min(ny, iy + r_box + 1)
        patch = img[y1:y2, x1:x2]
        yy, xx = np.mgrid[y1:y2, x1:x2]
        w = np.exp(-0.5 * ((xx - cx)**2 + (yy - cy)**2) / 4.0) * np.maximum(patch, 0.0)
        s = np.sum(w)
        if s <= 0: break
        cx, cy = float(np.sum(w * xx) / s), float(np.sum(w * yy) / s)
    return cx, cy

def subtract_azmed(img, cx, cy, r_max=30.0, dr=0.5):
    ny, nx = img.shape
    yy, xx = np.mgrid[:ny, :nx]
    rr = np.hypot(xx - cx, yy - cy)
    r_grid = np.arange(0.0, r_max + dr, dr)
    prof = np.zeros_like(r_grid)
    for i, r in enumerate(r_grid):
        m = np.abs(rr - r) <= 0.55
        prof[i] = float(np.median(img[m])) if np.any(m) else (prof[i-1] if i > 0 else 0.0)
    return img - np.interp(rr, r_grid, prof, left=prof[0], right=0.0)

def inject_psf(base_img, stamp, x_inj, y_inj, scale):
    out = base_img.copy()
    ph, pw = stamp.shape
    hc = ph // 2
    ix, iy = int(math.floor(x_inj)), int(math.floor(y_inj))
    shifted = nd_shift(stamp, shift=(y_inj - iy, x_inj - ix), order=3, mode="constant", cval=0.0) * scale
    ny, nx = out.shape
    y1, y2 = iy - hc, iy - hc + ph
    x1, x2 = ix - hc, ix - hc + pw
    sy1, sy2 = max(0, -y1), ph - max(0, y2 - ny)
    sx1, sx2 = max(0, -x1), pw - max(0, x2 - nx)
    oy1, oy2 = max(0, y1), min(ny, y2)
    ox1, ox2 = max(0, x1), min(nx, x2)
    out[oy1:oy2, ox1:ox2] += shifted[sy1:sy2, sx1:sx2]
    return out

npz = np.load("outputs/residual_maps.npz")
uk_sub = npz["uk_sub"]
uk_resid = npz["uk_resid"]
cx_uk, cy_uk, uk_scale = float(npz["cx_uk"]), float(npz["cy_uk"]), float(npz["uk_scale"])
cfht_t, cfht_res, cfht_scale, half_c = npz["cfht_t_comb"], npz["cfht_resid_comb"], float(npz["cfht_scale"]), int(npz["half_c"])
ca = json.loads(Path("outputs/contrast_analysis.json").read_text())
pg = json.loads(Path("outputs/psf_and_geometry.json").read_text())

# 1. Harmonic decomposition of UKIRT 1.1"-2.1" azimuthal-median residual
ny, nx = uk_sub.shape
yy, xx = np.mgrid[:ny, :nx]
rr = np.hypot(xx - cx_uk, yy - cy_uk)
ang_img = np.degrees(np.arctan2(yy - cy_uk, xx - cx_uk)) % 360.0
ann = (rr >= 1.1 / uk_scale) & (rr <= 2.1 / uk_scale)
th_rad = np.radians(ang_img[ann])
X = np.column_stack([np.ones_like(th_rad), np.cos(th_rad), np.sin(th_rad), np.cos(2*th_rad), np.sin(2*th_rad)])
beta_h, *_ = np.linalg.lstsq(X, uk_resid[ann], rcond=None)
amp_m1 = math.hypot(beta_h[1], beta_h[2])
ang_m1 = math.degrees(math.atan2(beta_h[2], beta_h[1])) % 360.0
amp_m2 = math.hypot(beta_h[3], beta_h[4])
ang_m2 = (0.5 * math.degrees(math.atan2(beta_h[4], beta_h[3]))) % 180.0
t_theta = pg["ukirt"]["target_fit"]["gauss_theta_img_deg"]
ne_theta = pg["ukirt"]["ne_star_fit"]["gauss_theta_img_deg"]

print("=== UKIRT 1.1\"-2.1\" RESIDUAL HARMONIC DECOMPOSITION ===")
print(f"  m=1 (dipole/companion) amplitude = {amp_m1:.2f} ADU (angle={ang_m1:.1f} deg)")
print(f"  m=2 (quadrupole/ellip) amplitude = {amp_m2:.2f} ADU (major axis={ang_m2:.1f} deg)")
print(f"  Target Gaussian major-axis angle = {t_theta:.1f} deg (ell={pg['ukirt']['target_fit']['gauss_ell']:.3f})")
print(f"  NE star Gaussian major-axis angle= {ne_theta:.1f} deg (ell={pg['ukirt']['ne_star_fit']['gauss_ell']:.3f})")

# 2D elliptical Moffat subtraction
H = 25
ix0, iy0 = int(round(cx_uk)), int(round(cy_uk))
patch = uk_sub[iy0-H:iy0+H+1, ix0-H:ix0+H+1]
py, px = np.mgrid[:2*H+1, :2*H+1]
def m2d(coords, amp, x0, y0, ax, ay, theta, beta, bg):
    x, y = coords
    ct, st = np.cos(theta), np.sin(theta)
    xr = (x - x0)*ct + (y - y0)*st
    yr = -(x - x0)*st + (y - y0)*ct
    return bg + amp * (1.0 + (xr/ax)**2 + (yr/ay)**2)**(-beta)
popt_m, _ = curve_fit(m2d, np.vstack([px.ravel(), py.ravel()]), patch.ravel(),
                      p0=[21000, cx_uk-(ix0-H), cy_uk-(iy0-H), 2.5, 2.5, math.radians(t_theta), 4.5, 0.0], maxfev=10000)
moff_res = patch - m2d(np.vstack([px.ravel(), py.ravel()]), *popt_m).reshape(patch.shape)
rr_p = np.hypot(px - popt_m[1], py - popt_m[2])
ann_p = (rr_p >= 1.1 / uk_scale) & (rr_p <= 2.1 / uk_scale)
rms_azmed = float(np.std(uk_resid[iy0-H:iy0+H+1, ix0-H:ix0+H+1][ann_p]))
rms_emoff = float(np.std(moff_res[ann_p]))
print(f"  1.1\"-2.1\" pixel RMS: az-median={rms_azmed:.2f} ADU vs 2D ellip-Moffat={rms_emoff:.2f} ADU")

uk_fwhm_pix = ca["ukirt_k"]["adopted_fwhm_arcsec"] / uk_scale
emoff_snrs = {}
for sep_chk in [1.0, 1.2, 1.5, 2.0, 2.5]:
    r_p = sep_chk / uk_scale
    vals, _ = non_overlapping_ring_apertures(moff_res, popt_m[1], popt_m[2], r_p, uk_fwhm_pix, theta0=0.0)
    snrs = [(vals[j] - np.mean(np.delete(vals, j))) / (np.std(np.delete(vals, j), ddof=1)*math.sqrt(1 + 1/(len(vals)-1))) for j in range(len(vals))]
    print(f"  2D Ellip-Moffat resid at sep={sep_chk:.1f}\": Nres={len(vals)}, max_SNR={max(snrs):.2f}, std_ap={np.std(vals, ddof=1):.1f} ADU")
    emoff_snrs[str(sep_chk)] = {"n_res": len(vals), "max_snr": round(float(max(snrs)), 2), "std_ap": round(float(np.std(vals, ddof=1)), 1)}

# 2. CFHT 2007.86 direct check at future K2/UKIRT sky positions!
with fits.open("data/cutouts/cfht_mp_i_5s_955441.fits") as hdul:
    w_cf = WCS(hdul[0].header)
RA0, DEC0, PMRA, PMDEC = 130.14671082072243, 18.796492301973693, 48.2784432323149, -92.23222284471991
def gpos(ep):
    dt = ep - 2017.5
    return RA0 + (PMRA/3.6e6)*dt/math.cos(math.radians(DEC0)), DEC0 + (PMDEC/3.6e6)*dt
x07, y07 = w_cf.world_to_pixel(SkyCoord(*gpos(2007.86), unit="deg"))
cfht_fwhm_pix = ca["cfht_megaprime_i"]["adopted_fwhm_arcsec"] / cfht_scale
f_targ_cfht = ca["cfht_megaprime_i"]["f_target_fwhm_ap_adu"]
print("\n=== CFHT 2007.86 i-BAND DIRECT CHECK AT FUTURE K2/UKIRT SKY POSITIONS ===")
cfht_future = {}
for ep_label, ep_val in [("K2_C5_2015.4", 2015.40), ("UKIRT_2016.06", 2016.059), ("GaiaDR4_2017.5", 2017.50), ("K2_C16_C18_2018.2", 2018.20)]:
    xe, ye = w_cf.world_to_pixel(SkyCoord(*gpos(ep_val), unit="deg"))
    dx_e, dy_e = float(xe - x07), float(ye - y07)
    r_p = math.hypot(dx_e, dy_e)
    sep_e = r_p * cfht_scale
    ang_e = math.atan2(dy_e, dx_e)
    vals, _ = non_overlapping_ring_apertures(cfht_res, half_c, half_c, r_p, cfht_fwhm_pix, theta0=ang_e)
    f_pos, oth = vals[0], vals[1:]
    s_oth, m_oth = float(np.std(oth, ddof=1)), float(np.mean(oth))
    snr_pos = (f_pos - m_oth) / (s_oth * math.sqrt(1 + 1/len(oth)))
    t3 = float(student_t.ppf(1 - 1.349898e-3, len(oth) - 1) * math.sqrt(1 + 1/len(oth)))
    t5 = float(student_t.ppf(1 - 2.866516e-7, len(oth) - 1) * math.sqrt(1 + 1/len(oth)))
    di_5emp = -2.5 * math.log10(5.0 * s_oth / f_targ_cfht)
    di_m3 = -2.5 * math.log10(t3 * s_oth / f_targ_cfht)
    di_m5 = -2.5 * math.log10(t5 * s_oth / f_targ_cfht)
    print(f"  {ep_label:18s}: PM_sep={sep_e:.2f}\" (dx={dx_e:+.2f}, dy={dy_e:+.2f} pix) | Nres={len(vals)} | SNR_at_pos={snr_pos:+.2f} | dI_5s={di_5emp:.2f}, Mawet3s={di_m3:.2f}, Mawet5s={di_m5:.2f} (i_lim_M3={14.494+di_m3:.2f})")
    cfht_future[ep_label] = {
        "epoch": ep_val, "pm_sep_arcsec": round(sep_e, 3), "dx_pix": round(dx_e, 3), "dy_pix": round(dy_e, 3),
        "n_res": len(vals), "snr_at_future_pos": round(snr_pos, 2),
        "dI_5sig_emp": round(di_5emp, 2), "dI_mawet_3sig": round(di_m3, 2), "dI_mawet_5sig": round(di_m5, 2),
        "i_lim_mawet_3sig": round(14.494 + di_m3, 2),
    }

# 3. Diagnostic: why did Mawet 5-sigma fail 90% at 1.2"-1.5" on UKIRT?
print("\n=== UKIRT INNER INJECTION-RECOVERY DIAGNOSTIC (1.2\", 1.5\", 2.0\") ===")
SUB_H = 35
uk_crop = uk_sub[iy0-SUB_H:iy0+SUB_H+1, ix0-SUB_H:ix0+SUB_H+1].copy()
cx_c, cy_c = cx_uk - (ix0 - SUB_H), cy_uk - (iy0 - SUB_H)
STAMP_H = 20
raw_stamp = uk_sub[iy0-STAMP_H:iy0+STAMP_H+1, ix0-STAMP_H:ix0+STAMP_H+1].copy()
uk_psf_stamp = nd_shift(raw_stamp, shift=(iy0 - cy_uk, ix0 - cx_uk), order=3, mode="constant", cval=0.0)
sy, sx = np.mgrid[:2*STAMP_H+1, :2*STAMP_H+1]
uk_psf_stamp *= np.clip((19.0 - np.hypot(sx - STAMP_H, sy - STAMP_H)) / 5.0, 0.0, 1.0)
f_t = ca["ukirt_k"]["f_target_fwhm_ap_adu"]
uk_psf_stamp *= f_t / aperture_sum_exact(uk_psf_stamp, STAMP_H, STAMP_H, 0.5*uk_fwhm_pix, oversamp=6)

for sep_t, nres_t in [(1.2, 8), (1.5, 10), (2.0, 14)]:
    t5 = float(student_t.ppf(1 - 2.8665157e-7, nres_t - 2) * math.sqrt(1 + 1/(nres_t - 1)))
    t3 = float(student_t.ppf(1 - 1.349898e-3, nres_t - 2) * math.sqrt(1 + 1/(nres_t - 1)))
    r_p = sep_t / uk_scale
    for dm in [0.5, 1.5, 2.5, 3.5]:
        sc = 10**(-0.4*dm)
        snrs = []
        for ang in np.linspace(0, 2*math.pi, 16, endpoint=False):
            xi, yi = cx_c + r_p*math.cos(ang), cy_c + r_p*math.sin(ang)
            inj = inject_psf(uk_crop, uk_psf_stamp, xi, yi, sc)
            cxi, cyi = subpixel_centroid(inj, cx_c, cy_c, r_box=5)
            resi = subtract_azmed(inj, cxi, cyi, r_max=r_p+10, dr=0.5)
            vals, _ = non_overlapping_ring_apertures(resi, cxi, cyi, r_p, uk_fwhm_pix, theta0=ang)
            fdet = max(vals[0], aperture_sum_exact(resi, xi, yi, 0.5*uk_fwhm_pix, oversamp=4))
            oth = vals[1:]
            snrs.append((fdet - np.mean(oth)) / (np.std(oth, ddof=1)*math.sqrt(1 + 1/len(oth))))
        f3 = np.mean(np.array(snrs) >= t3) * 100
        f5 = np.mean(np.array(snrs) >= t5) * 100
        print(f"  sep={sep_t:.1f}\" dK={dm:.1f}: med_SNR={np.median(snrs):5.1f} min_SNR={np.min(snrs):5.1f} (t3={t3:4.1f}, t5={t5:5.1f}) -> >=t3:{f3:5.1f}%, >=t5:{f5:5.1f}%")

Path("outputs/residual_diagnostics.json").write_text(json.dumps({
    "ukirt_quadrupole_check": {
        "amp_m1_adu": round(amp_m1, 2), "ang_m1_deg": round(ang_m1, 1),
        "amp_m2_adu": round(amp_m2, 2), "ang_m2_deg": round(ang_m2, 1),
        "target_gauss_theta_deg": round(t_theta, 1),
        "ne_star_gauss_theta_deg": round(ne_theta, 1),
        "annulus_rms_azmed_adu": round(rms_azmed, 2),
        "annulus_rms_ellip_moffat_adu": round(rms_emoff, 2),
        "ellip_moffat_ring_max_snrs": emoff_snrs,
    },
    "cfht_future_k2_position_checks": cfht_future,
}, indent=2) + "\n")
np.save("outputs/ukirt_emoff_resid.npy", moff_res)
print("Saved outputs/residual_diagnostics.json and outputs/ukirt_emoff_resid.npy")
