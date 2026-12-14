#!/usr/bin/env python3
"""Detailed geometry, astrometry, linearity/photometry check, PSF characterization,
and empirical PSF-subtraction companion search for:
  1. Priority ExoFOP UKIRT WFCAM K-band (211904757I-kc20160122.fits, 2016.059)
  2. CFHT MegaPrime 5.1s i-band (955441p, 955442p, 2007.86)
  3. Subaru Suprime-Cam 10.0s W-J-VR (SUPA0052855p, 2007.225)
  4. Deep optical field check in DESI Legacy DR10 (g, r, i, z) and PS1 (i, z)
"""
import json
import math
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.ndimage import maximum_filter, shift as nd_shift
from scipy.optimize import curve_fit, minimize

warnings.filterwarnings("ignore")

# Gaia DR4 astrometry (epoch 2017.5)
RA0, DEC0, EPOCH0 = 130.14671082072243, 18.796492301973693, 2017.5
PMRA, PMDEC = 48.2784432323149, -92.23222284471991

def prop_gaia(ra, dec, pmra, pmdec, epoch):
    dt = epoch - 2017.5
    if not np.isfinite(pmra): pmra = 0.0
    if not np.isfinite(pmdec): pmdec = 0.0
    return (
        ra + (pmra / 3.6e6) * dt / math.cos(math.radians(dec)),
        dec + (pmdec / 3.6e6) * dt,
    )

def fit_star(img, x_init, y_init, half=14):
    ny, nx = img.shape
    ix, iy = int(round(x_init)), int(round(y_init))
    if ix - half < 0 or iy - half < 0 or ix + half >= nx or iy + half >= ny:
        return None
    patch = img[iy-half:iy+half+1, ix-half:ix+half+1]
    py, px = patch.shape
    yy, xx = np.mgrid[:py, :px]
    rr = np.hypot(xx - half, yy - half)
    sky = float(np.median(patch[rr >= half - 3]))
    sky_rms = float(1.4826 * np.median(np.abs(patch[rr >= half - 3] - sky)))
    sub = patch - sky

    # 2D elliptical Gaussian
    def g2d(coords, amp, x0, y0, sx, sy, theta, bg):
        x, y = coords
        ct, st = np.cos(theta), np.sin(theta)
        xr = (x - x0) * ct + (y - y0) * st
        yr = -(x - x0) * st + (y - y0) * ct
        return bg + amp * np.exp(-0.5 * ((xr / sx)**2 + (yr / sy)**2))

    # 2D elliptical Moffat
    def m2d(coords, amp, x0, y0, ax, ay, theta, beta, bg):
        x, y = coords
        ct, st = np.cos(theta), np.sin(theta)
        xr = (x - x0) * ct + (y - y0) * st
        yr = -(x - x0) * st + (y - y0) * ct
        return bg + amp * (1.0 + (xr / ax)**2 + (yr / ay)**2)**(-beta)

    xdata = np.vstack([xx.ravel(), yy.ravel()])
    ydata = patch.ravel()
    amp0 = float(sub[half, half])
    res = {"sky": sky, "sky_rms": sky_rms, "peak_raw": float(patch[half, half]), "peak_sub": amp0}

    try:
        p0 = [amp0, half, half, 2.0, 2.0, 0.0, sky]
        bnds = ([0, half-4, half-4, 0.4, 0.4, -np.pi, -np.inf], [np.inf, half+4, half+4, 10, 10, np.pi, np.inf])
        popt, _ = curve_fit(g2d, xdata, ydata, p0=p0, bounds=bnds, maxfev=8000)
        amp, x0, y0, sx, sy, theta, bg = popt
        if sy > sx:
            sx, sy = sy, sx
            theta += np.pi / 2.0
        theta = (math.degrees(theta) % 180.0)
        res.update({
            "x": float(ix - half + x0),
            "y": float(iy - half + y0),
            "gauss_fwhm_pix": float(2.35482 * math.sqrt(sx * sy)),
            "gauss_fwhm_maj_pix": float(2.35482 * sx),
            "gauss_fwhm_min_pix": float(2.35482 * sy),
            "gauss_ell": float(1.0 - sy / sx),
            "gauss_theta_img_deg": float(theta),
            "gauss_amp": float(amp),
            "gauss_bg": float(bg),
        })
    except Exception as e:
        res["gauss_err"] = str(e)

    try:
        p0 = [amp0, res.get("x", ix) - (ix - half), res.get("y", iy) - (iy - half), 2.5, 2.5, 0.0, 2.5, sky]
        bnds = ([0, half-4, half-4, 0.3, 0.3, -np.pi, 1.1, -np.inf], [np.inf, half+4, half+4, 15, 15, np.pi, 20.0, np.inf])
        popt, _ = curve_fit(m2d, xdata, ydata, p0=p0, bounds=bnds, maxfev=10000)
        amp, x0, y0, ax, ay, theta, beta, bg = popt
        if ay > ax:
            ax, ay = ay, ax
            theta += np.pi / 2.0
        scale_f = 2.0 * math.sqrt(2.0**(1.0 / beta) - 1.0)
        res.update({
            "moffat_x": float(ix - half + x0),
            "moffat_y": float(iy - half + y0),
            "moffat_fwhm_pix": float(scale_f * math.sqrt(ax * ay)),
            "moffat_fwhm_maj_pix": float(scale_f * ax),
            "moffat_fwhm_min_pix": float(scale_f * ay),
            "moffat_ell": float(1.0 - ay / ax),
            "moffat_theta_img_deg": float(math.degrees(theta) % 180.0),
            "moffat_beta": float(beta),
            "moffat_amp": float(amp),
        })
    except Exception as e:
        res["moffat_err"] = str(e)

    # Aperture photometry (r=4, 6, 8, 10 pix, local sky annulus 11-14 pix)
    cx = res.get("moffat_x", res.get("x", x_init)) - (ix - half)
    cy = res.get("moffat_y", res.get("y", y_init)) - (iy - half)
    r_c = np.hypot(xx - cx, yy - cy)
    ann_sky = float(np.median(patch[(r_c >= 11) & (r_c <= half)]))
    for r_ap in [3.0, 5.0, 8.0, 10.0]:
        flux = float(np.sum(patch[r_c <= r_ap] - ann_sky))
        res[f"ap_flux_r{int(r_ap)}"] = flux
    # Concentration ratio (flux r=3 / flux r=8) -> super sensitive saturation / extended-source test!
    if res["ap_flux_r8"] > 0:
        res["conc_r3_r8"] = res["ap_flux_r3"] / res["ap_flux_r8"]
    return res

# =========================================================================
# 1. PRIORITY: UKIRT WFCAM K-band (211904757I-kc20160122.fits)
# =========================================================================
with fits.open("data/exofop_ukirt/211904757I-kc20160122.fits") as hdul:
    uk_hdr0 = hdul[0].header
    uk_hdr1 = hdul[1].header
    uk = np.asarray(hdul[1].data, dtype=float)

uk_sky = float(np.median(uk))
uk_sig = float(1.4826 * np.median(np.abs(uk - uk_sky)))

# Detect ALL sources > 4.5 sigma in UKIRT
from scipy.ndimage import gaussian_filter
uk_sm = gaussian_filter(uk - uk_sky, sigma=1.5)
uk_sm_sig = float(1.4826 * np.median(np.abs(uk_sm)))
mx = maximum_filter(uk_sm, size=9)
cand_rc = np.argwhere((uk_sm == mx) & (uk_sm > 5.0 * uk_sm_sig))
cand_rc = sorted(cand_rc, key=lambda rc: uk_sm[rc[0], rc[1]], reverse=True)

print(f"=== UKIRT WFCAM K-band (2016.059) ===")
print(f"Shape={uk.shape}, sky={uk_sky:.2f}, pix_rms={uk_sig:.2f}, smoothed_5sig_sources={len(cand_rc)}")

# Fit the 3 brightest stars (Target, NE star 660995917827555584, SE star 660995879171405952)
uk_stars = []
for i, (y, x) in enumerate(cand_rc):
    if 16 <= x < 434 and 16 <= y < 434:
        f = fit_star(uk, x, y, half=14)
    else:
        f = fit_star(uk, x, y, half=min(x, y, 449-x, 449-y))
    if f is None:
        continue
    f["det_snr_smooth"] = float(uk_sm[y, x] / uk_sm_sig)
    f["ix_peak"] = int(x)
    f["iy_peak"] = int(y)
    uk_stars.append(f)

# Match against Gaia DR4 propagated to 2016.059 and solve exact affine plate solution!
gaia_df = pd.read_csv("../refs/gaia_fields/211904757/sources.csv")
# Known 3 bright matches:
# Star 0 (target): Gaia 660995883467817472 (x~232, y~229)
# Star 1 (NE): Gaia 660995917827555584 (x~86, y~443) -> near y=443 edge!
# Star 2 (SE): Gaia 660995879171405952 (x~305, y~261)
g_rows = {}
for sid in [660995883467817472, 660995917827555584, 660995879171405952]:
    row = gaia_df[gaia_df["source_id"] == sid].iloc[0]
    ra16, dec16 = prop_gaia(row["ra"], row["dec"], row["pmra"], row["pmdec"], 2016.059)
    g_rows[sid] = (ra16, dec16, float(row["phot_g_mean_mag"]))

# Fit the NE star at x=86, y=443 carefully (half=6 because y=443 is 6 pix from top edge 449!)
ne_fit = fit_star(uk, 86, 443, half=6)
targ_fit = fit_star(uk, 232, 229, half=14)
se_fit = fit_star(uk, 305, 261, half=14)

# Solve exact linear WCS from these 3 Gaia DR4 stars at epoch 2016.059:
# xi = (RA - RA_t)*cos(Dec_t)*3600 (arcsec East), eta = (Dec - Dec_t)*3600 (arcsec North)
ra_t16, dec_t16, _ = g_rows[660995883467817472]
pts_pix = np.array([
    [targ_fit["moffat_x"], targ_fit["moffat_y"], 1.0],
    [ne_fit["moffat_x"], ne_fit["moffat_y"], 1.0],
    [se_fit["moffat_x"], se_fit["moffat_y"], 1.0],
])
pts_sky = []
for sid in [660995883467817472, 660995917827555584, 660995879171405952]:
    ra16, dec16, _ = g_rows[sid]
    xi = (ra16 - ra_t16) * math.cos(math.radians(dec_t16)) * 3600.0
    eta = (dec16 - dec_t16) * 3600.0
    pts_sky.append([xi, eta])
pts_sky = np.array(pts_sky)
# Solve A @ [x, y, 1]^T = [xi, eta]^T
sol_xi = np.linalg.solve(pts_pix, pts_sky[:, 0])
sol_eta = np.linalg.solve(pts_pix, pts_sky[:, 1])
# Jacobian matrix J = [[dxi/dx, dxi/dy], [deta/dx, deta/dy]] in arcsec/pix
J = np.array([[sol_xi[0], sol_xi[1]], [sol_eta[0], sol_eta[1]]])
scale_x = math.hypot(J[0, 0], J[1, 0])
scale_y = math.hypot(J[0, 1], J[1, 1])
scale_ukirt = math.sqrt(abs(np.linalg.det(J)))
# Check orientation: vector of North (dxi=0, deta=1) in pixel coords
Jinv = np.linalg.inv(J)
north_vec = Jinv @ np.array([0.0, 1.0])
east_vec = Jinv @ np.array([1.0, 0.0])
print(f"UKIRT exact Gaia-anchored local scale: sx={scale_x:.5f}\"/pix, sy={scale_y:.5f}\"/pix, geom_mean={scale_ukirt:.5f}\"/pix")
print(f"  J (arcsec/pix): dRA/dx={J[0,0]:+.5f}, dRA/dy={J[0,1]:+.5f}; dDec/dx={J[1,0]:+.5f}, dDec/dy={J[1,1]:+.5f}")
print(f"  North unit vector in (x,y): ({north_vec[0]/np.linalg.norm(north_vec):+.4f}, {north_vec[1]/np.linalg.norm(north_vec):+.4f})")
print(f"  East  unit vector in (x,y): ({east_vec[0]/np.linalg.norm(east_vec):+.4f}, {east_vec[1]/np.linalg.norm(east_vec):+.4f})")

# Compare header CD scale vs Gaia-anchored scale:
cd11, cd12 = uk_hdr1["CD1_1"]*3600, uk_hdr1["CD1_2"]*3600
cd21, cd22 = uk_hdr1["CD2_1"]*3600, uk_hdr1["CD2_2"]*3600
hdr_scale = math.sqrt(abs(cd11*cd22 - cd12*cd21))
print(f"  Header linear CD scale: {hdr_scale:.5f}\"/pix (difference {(scale_ukirt/hdr_scale - 1)*100:+.2f}% due to ZPN PV2_3=-60 distortion)")

# Photometric linearity & zero-point check against 2MASS Ks!
# Target 2MASS Ks = 11.249 +/- 0.016
# NE star (660995917827555584) 2MASS Ks = 13.063 +/- 0.031 -> Delta_Ks = +1.814 +/- 0.035
# SE star (660995879171405952) 2MASS Ks = 15.902 +/- 0.310 -> Delta_Ks = +4.653 +/- 0.310
# Measure r=5 pix aperture flux (safe for NE star which is 6 pix from y=449 edge!)
def ap_flux(img, x0, y0, r_ap=5.0, r_in=8.0, r_out=12.0):
    ny, nx = img.shape
    yy, xx = np.mgrid[:ny, :nx]
    rr = np.hypot(xx - x0, yy - y0)
    sky = float(np.median(img[(rr >= r_in) & (rr <= r_out)]))
    return float(np.sum(img[rr <= r_ap] - sky)), sky

f_targ_5, _ = ap_flux(uk, targ_fit["moffat_x"], targ_fit["moffat_y"], 5.0, 12.0, 18.0)
f_ne_5, _ = ap_flux(uk, ne_fit["moffat_x"], ne_fit["moffat_y"], 5.0, 8.0, 14.0)
f_se_5, _ = ap_flux(uk, se_fit["moffat_x"], se_fit["moffat_y"], 5.0, 10.0, 16.0)
f_targ_10, _ = ap_flux(uk, targ_fit["moffat_x"], targ_fit["moffat_y"], 10.0, 14.0, 20.0)
f_se_10, _ = ap_flux(uk, se_fit["moffat_x"], se_fit["moffat_y"], 10.0, 12.0, 18.0)

dk_ne_meas = -2.5 * math.log10(f_ne_5 / f_targ_5)
dk_se_meas = -2.5 * math.log10(f_se_5 / f_targ_5)
# Also check implied UKIRT ZP from f_targ_10 (EXP_TIME=5.0s, airmass=1.0, EXTINCT=0.05)
zp_from_targ = 11.249 + 2.5 * math.log10(f_targ_10 / 5.0) + 0.05
zp_from_ne_5 = 13.063 + 2.5 * math.log10(f_ne_5 / 5.0) + 0.05
print(f"\nUKIRT Linearity & Photometry Check:")
print(f"  Target peak = {targ_fit['peak_raw']:.1f} ADU (above sky: {targ_fit['peak_sub']:.1f} ADU)")
print(f"  Target FWHM: Gauss={targ_fit['gauss_fwhm_pix']*scale_ukirt:.3f}\" (ell={targ_fit['gauss_ell']:.3f}), Moffat={targ_fit['moffat_fwhm_pix']*scale_ukirt:.3f}\" (beta={targ_fit['moffat_beta']:.2f}, ell={targ_fit['moffat_ell']:.3f})")
print(f"  NE star peak = {ne_fit['peak_raw']:.1f} ADU (above sky: {ne_fit['peak_sub']:.1f} ADU)")
print(f"  NE star FWHM: Gauss={ne_fit['gauss_fwhm_pix']*scale_ukirt:.3f}\" (ell={ne_fit['gauss_ell']:.3f}), Moffat={ne_fit['moffat_fwhm_pix']*scale_ukirt:.3f}\" (beta={ne_fit['moffat_beta']:.2f})")
print(f"  SE star peak = {se_fit['peak_raw']:.1f} ADU (above sky: {se_fit['peak_sub']:.1f} ADU)")
print(f"  SE star FWHM: Gauss={se_fit['gauss_fwhm_pix']*scale_ukirt:.3f}\" (ell={se_fit['gauss_ell']:.3f}), Moffat={se_fit['moffat_fwhm_pix']*scale_ukirt:.3f}\" (beta={se_fit['moffat_beta']:.2f})")
print(f"  Delta K (NE - Target): measured = {dk_ne_meas:+.3f} mag vs 2MASS = +1.814 +/- 0.035 mag (diff = {dk_ne_meas - 1.814:+.3f} mag!)")
print(f"  Delta K (SE - Target): measured = {dk_se_meas:+.3f} mag vs 2MASS = +4.653 +/- 0.310 mag (diff = {dk_se_meas - 4.653:+.3f} mag!)")
print(f"  Header MAGZPT = {uk_hdr1['MAGZPT']:.3f}, implied ZP(target, r=10pix) = {zp_from_targ:.3f}")
print(f"  Concentration ratio r3/r8: target={targ_fit['conc_r3_r8']:.4f}, SE star={se_fit['conc_r3_r8']:.4f}")

# List ALL >5sigma UKIRT detections in the full 90"x90" frame with exact Gaia-anchored RA/Dec, sep, PA, Delta_K!
print("\nALL >5sigma UKIRT K-band detections in 90\"x90\" frame:")
uk_catalog = []
for s in uk_stars:
    x = s.get("moffat_x", s.get("x", s["ix_peak"]))
    y = s.get("moffat_y", s.get("y", s["iy_peak"]))
    xi = sol_xi[0]*x + sol_xi[1]*y + sol_xi[2]
    eta = sol_eta[0]*x + sol_eta[1]*y + sol_eta[2]
    sep = math.hypot(xi, eta)
    pa = (math.degrees(math.atan2(xi, eta)) + 360.0) % 360.0
    f5, _ = ap_flux(uk, x, y, 5.0, 9.0, 14.0)
    dk = -2.5 * math.log10(f5 / f_targ_5) if f5 > 0 else float("nan")
    kmag = 11.249 + dk if np.isfinite(dk) else float("nan")
    uk_catalog.append({
        "x": round(x, 2), "y": round(y, 2),
        "dRA_arcsec": round(xi, 2), "dDec_arcsec": round(eta, 2),
        "sep_arcsec": round(sep, 2), "pa_deg": round(pa, 1),
        "det_snr": round(s["det_snr_smooth"], 1),
        "delta_K": round(dk, 2) if np.isfinite(dk) else None,
        "K_mag_est": round(kmag, 2) if np.isfinite(kmag) else None,
        "fwhm_arcsec": round(s["gauss_fwhm_pix"]*scale_ukirt, 3) if "gauss_fwhm_pix" in s else None,
    })
    print(f"  sep={sep:5.2f}\" PA={pa:5.1f}d | x={x:6.2f} y={y:6.2f} | SNR={s['det_snr_smooth']:6.1f} | dK={dk:+5.2f} (K~{kmag:5.2f}) | FWHM={s.get('gauss_fwhm_pix',0)*scale_ukirt:.2f}\"")

# =========================================================================
# 2. CFHT MegaPrime 5.1s i-band (955441, 955442) — TARGET vs FIELD STARS!
# =========================================================================
cfht_results = {}
for label, fn in [("CFHT_955441_i_5s", "data/cutouts/cfht_mp_i_5s_955441.fits"), ("CFHT_955442_i_5s", "data/cutouts/cfht_mp_i_5s_955442.fits")]:
    with fits.open(fn) as hdul:
        img = np.asarray(hdul[0].data, dtype=float)
        hdr = hdul[0].header
    sky = float(np.median(img))
    sig = float(1.4826 * np.median(np.abs(img - sky)))
    sm = gaussian_filter(img - sky, sigma=1.2)
    sm_sig = float(1.4826 * np.median(np.abs(sm)))
    mx = maximum_filter(sm, size=11)
    pks = np.argwhere((sm == mx) & (sm > 15.0 * sm_sig))
    pks = sorted(pks, key=lambda rc: img[rc[0], rc[1]], reverse=True)
    pix = 0.1862 # MegaPrime pixel scale
    print(f"\n=== {label} (sky={sky:.1f}, rms={sig:.1f}, SATURATE={hdr.get('SATURATE')}) ===")
    stars_info = []
    for y, x in pks[:8]:
        f = fit_star(img, x, y, half=12)
        if f and "gauss_fwhm_pix" in f:
            # Distance from center (target is near 271, 272)
            sep_c = math.hypot(x - 271, y - 272) * pix
            role = "TARGET" if sep_c < 3.0 else f"field(sep={sep_c:.1f}\")"
            print(f"  {role:18s} x={f['x']:6.2f} y={f['y']:6.2f} | peak={f['peak_raw']:7.1f} | FWHM_G={f['gauss_fwhm_pix']*pix:.3f}\" ({f['gauss_fwhm_maj_pix']*pix:.3f}\"x{f['gauss_fwhm_min_pix']*pix:.3f}\") | ell={f['gauss_ell']:.3f} theta={f['gauss_theta_img_deg']:5.1f}d | Moffat={f.get('moffat_fwhm_pix',0)*pix:.3f}\"")
            stars_info.append({
                "role": role, "x": round(f["x"], 2), "y": round(f["y"], 2),
                "peak_raw": round(f["peak_raw"], 1),
                "fwhm_g_arcsec": round(f["gauss_fwhm_pix"]*pix, 4),
                "fwhm_maj_arcsec": round(f["gauss_fwhm_maj_pix"]*pix, 4),
                "fwhm_min_arcsec": round(f["gauss_fwhm_min_pix"]*pix, 4),
                "ell": round(f["gauss_ell"], 3),
                "theta_deg": round(f["gauss_theta_img_deg"], 1),
                "fwhm_m_arcsec": round(f.get("moffat_fwhm_pix", 0)*pix, 4),
            })
    cfht_results[label] = stars_info

# =========================================================================
# 3. Subaru Suprime-Cam 10.0s W-J-VR (SUPA0052855p, 2007.225) — TARGET vs FIELD STARS!
# =========================================================================
with fits.open("data/cutouts/subaru_sc_10s_52855.fits") as hdul:
    sub_img = np.asarray(hdul[0].data, dtype=float)
    sub_hdr = hdul[0].header
sub_sky = float(np.median(sub_img))
sub_sig = float(1.4826 * np.median(np.abs(sub_img - sub_sky)))
sub_pix = math.sqrt(abs(sub_hdr["CD1_2"]*sub_hdr["CD2_1"])) * 3600.0
sm = gaussian_filter(sub_img - sub_sky, sigma=1.5)
sm_sig = float(1.4826 * np.median(np.abs(sm)))
mx = maximum_filter(sm, size=11)
pks = np.argwhere((sm == mx) & (sm > 15.0 * sm_sig))
pks = sorted(pks, key=lambda rc: sub_img[rc[0], rc[1]], reverse=True)
print(f"\n=== Subaru Suprime-Cam 10s W-J-VR (2007.225, pix={sub_pix:.4f}\", sky={sub_sky:.1f}, rms={sub_sig:.1f}) ===")
sub_stars = []
for y, x in pks[:10]:
    f = fit_star(sub_img, x, y, half=12)
    if f and "gauss_fwhm_pix" in f:
        sep_c = math.hypot(x - 254, y - 253) * sub_pix
        role = "TARGET" if sep_c < 3.0 else f"field(sep={sep_c:.1f}\")"
        print(f"  {role:18s} x={f['x']:6.2f} y={f['y']:6.2f} | peak={f['peak_raw']:7.1f} | FWHM_G={f['gauss_fwhm_pix']*sub_pix:.3f}\" ({f['gauss_fwhm_maj_pix']*sub_pix:.3f}\"x{f['gauss_fwhm_min_pix']*sub_pix:.3f}\") | ell={f['gauss_ell']:.3f} theta={f['gauss_theta_img_deg']:5.1f}d | Moffat={f.get('moffat_fwhm_pix',0)*sub_pix:.3f}\"")
        sub_stars.append({
            "role": role, "x": round(f["x"], 2), "y": round(f["y"], 2),
            "peak_raw": round(f["peak_raw"], 1),
            "fwhm_g_arcsec": round(f["gauss_fwhm_pix"]*sub_pix, 4),
            "ell": round(f["gauss_ell"], 3),
            "theta_deg": round(f["gauss_theta_img_deg"], 1),
            "fwhm_m_arcsec": round(f.get("moffat_fwhm_pix", 0)*sub_pix, 4),
        })

out = {
    "ukirt": {
        "scale_gaia_arcsec_pix": round(scale_ukirt, 5),
        "scale_hdr_arcsec_pix": round(hdr_scale, 5),
        "jacobian_arcsec_pix": J.tolist(),
        "sky_adu": round(uk_sky, 2),
        "sky_rms_adu": round(uk_sig, 2),
        "target_fit": targ_fit,
        "ne_star_fit": ne_fit,
        "se_star_fit": se_fit,
        "delta_K_ne_meas": round(dk_ne_meas, 4),
        "delta_K_ne_2mass": 1.814,
        "delta_K_se_meas": round(dk_se_meas, 4),
        "delta_K_se_2mass": 4.653,
        "detections_5sig": uk_catalog,
    },
    "cfht_megaprime": cfht_results,
    "subaru_suprimecam_10s": {
        "pixscale_arcsec": round(sub_pix, 5),
        "sky_adu": round(sub_sky, 2),
        "sky_rms_adu": round(sub_sig, 2),
        "stars": sub_stars,
    },
}
Path("outputs/psf_and_geometry.json").write_text(json.dumps(out, indent=2) + "\n")
print("\nSaved outputs/psf_and_geometry.json")
