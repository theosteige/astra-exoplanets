#!/usr/bin/env python3
"""Rigorous PSF subtraction, residual companion search, Mawet+2014 small-sample
contrast calculation, and end-to-end artificial companion injection/recovery for:
  1. Priority ExoFOP UKIRT WFCAM K-band (211904757I-kc20160122.fits, 2016.059)
  2. Archival CFHT MegaPrime 5.1s i-band (955441p & 955442p, 2007.86)
  3. Deep Legacy DR10 faint source photometry check within 16 arcsec.
"""
import json
import math
import warnings
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from scipy.ndimage import shift as nd_shift, map_coordinates
from scipy.optimize import minimize
from scipy.stats import t as student_t

warnings.filterwarnings("ignore")

# =========================================================================
# HELPER FUNCTIONS
# =========================================================================
def subpixel_centroid_moffat_or_com(img, x0, y0, r_box=5):
    """Refine centroid by iterative Gaussian-weighted center of mass (fast & robust)."""
    ny, nx = img.shape
    cx, cy = float(x0), float(y0)
    for _ in range(8):
        ix, iy = int(round(cx)), int(round(cy))
        x1, x2 = max(0, ix - r_box), min(nx, ix + r_box + 1)
        y1, y2 = max(0, iy - r_box), min(ny, iy + r_box + 1)
        patch = img[y1:y2, x1:x2]
        yy, xx = np.mgrid[y1:y2, x1:x2]
        w = np.exp(-0.5 * ((xx - cx)**2 + (yy - cy)**2) / (2.0**2)) * np.maximum(patch, 0.0)
        s = np.sum(w)
        if s <= 0:
            break
        cx = float(np.sum(w * xx) / s)
        cy = float(np.sum(w * yy) / s)
    return cx, cy

def subtract_azimuthal_median(img, cx, cy, r_max_pix=90.0, dr=0.5):
    """Subtract smooth azimuthal-median radial profile centered at (cx, cy)."""
    ny, nx = img.shape
    yy, xx = np.mgrid[:ny, :nx]
    rr = np.hypot(xx - cx, yy - cy)
    r_grid = np.arange(0.0, r_max_pix + dr, dr)
    prof = np.zeros_like(r_grid)
    for i, r in enumerate(r_grid):
        hw = max(0.55, 0.5 * dr)
        m = np.abs(rr - r) <= hw
        if np.any(m):
            prof[i] = float(np.median(img[m]))
        elif i > 0:
            prof[i] = prof[i - 1]
    model = np.interp(rr, r_grid, prof, left=prof[0], right=0.0)
    return img - model, r_grid, prof

def aperture_sum_exact(img, cx, cy, r_ap, oversamp=5):
    """Sub-pixel oversampled circular aperture sum centered at (cx, cy)."""
    ny, nx = img.shape
    x1 = max(0, int(math.floor(cx - r_ap - 1)))
    x2 = min(nx, int(math.ceil(cx + r_ap + 2)))
    y1 = max(0, int(math.floor(cy - r_ap - 1)))
    y2 = min(ny, int(math.ceil(cy + r_ap + 2)))
    if x2 <= x1 or y2 <= y1:
        return 0.0
    # Subpixel grid inside bounding box
    sub = np.linspace(-0.5 + 0.5/oversamp, 0.5 - 0.5/oversamp, oversamp)
    ox, oy = np.meshgrid(sub, sub)
    ox = ox.ravel()
    oy = oy.ravel()
    total = 0.0
    for y in range(y1, y2):
        dy2 = (y + oy - cy)**2
        for x in range(x1, x2):
            frac = np.mean(((x + ox - cx)**2 + dy2) <= r_ap**2)
            if frac > 0:
                total += frac * img[y, x]
    return float(total)

def non_overlapping_ring_apertures(resid, cx, cy, r_pix, fwhm_pix, theta0=0.0, mask_pts=None):
    """Place N_res = floor(2*pi*r / FWHM) non-overlapping circular apertures of diameter=FWHM."""
    n_res = int(math.floor(2.0 * math.pi * r_pix / fwhm_pix))
    if n_res < 3:
        return np.array([]), np.array([])
    r_ap = 0.5 * fwhm_pix
    angles = theta0 + np.linspace(0.0, 2.0 * math.pi, n_res, endpoint=False)
    vals = []
    used_ang = []
    for ang in angles:
        ax = cx + r_pix * math.cos(ang)
        ay = cy + r_pix * math.sin(ang)
        # Skip if overlapping a known masked field star (like the 16.2" SE star)
        skip = False
        if mask_pts:
            for mx, my, mr in mask_pts:
                if math.hypot(ax - mx, ay - my) < (mr + r_ap):
                    skip = True
                    break
        if skip:
            continue
        vals.append(aperture_sum_exact(resid, ax, ay, r_ap, oversamp=4))
        used_ang.append(ang)
    return np.array(vals), np.array(used_ang)

def mawet_t_factor(n_res, fpf):
    """Mawet et al. (2014) Eq. (8)-(9) small-sample Student-t threshold factor."""
    # With n_res total apertures, 1 is the test aperture and n_ref = n_res - 1 reference apertures;
    # degrees of freedom nu = n_ref - 1 = n_res - 2.
    if n_res <= 2:
        return np.nan
    n_ref = n_res - 1
    df = n_ref - 1
    return float(student_t.ppf(1.0 - fpf, df) * math.sqrt(1.0 + 1.0 / n_ref))

def inject_psf(base_img, psf_stamp, x_inj, y_inj, scale):
    """Inject a sub-pixel shifted, scaled PSF stamp into a copy of base_img."""
    out = base_img.copy()
    ph, pw = psf_stamp.shape
    hc = ph // 2
    ix = int(math.floor(x_inj))
    iy = int(math.floor(y_inj))
    fx = x_inj - ix
    fy = y_inj - iy
    shifted = nd_shift(psf_stamp, shift=(fy, fx), order=3, mode="constant", cval=0.0) * scale
    ny, nx = out.shape
    y1, y2 = iy - hc, iy - hc + ph
    x1, x2 = ix - hc, ix - hc + pw
    sy1, sy2 = max(0, -y1), ph - max(0, y2 - ny)
    sx1, sx2 = max(0, -x1), pw - max(0, x2 - nx)
    oy1, oy2 = max(0, y1), min(ny, y2)
    ox1, ox2 = max(0, x1), min(nx, x2)
    if oy2 > oy1 and ox2 > ox1:
        out[oy1:oy2, ox1:ox2] += shifted[sy1:sy2, sx1:sx2]
    return out

# =========================================================================
# PART 1: PRIORITY EXOFOP UKIRT WFCAM K-BAND (211904757I-kc20160122.fits)
# =========================================================================
print("=" * 72)
print("PART 1: EXOFOP UKIRT WFCAM K-BAND (2016.059)")
print("=" * 72)

with fits.open("data/exofop_ukirt/211904757I-kc20160122.fits") as hdul:
    uk_raw = np.asarray(hdul[1].data, dtype=float)

# Load Gaia-anchored local geometry
geom = json.loads(Path("outputs/psf_and_geometry.json").read_text())["ukirt"]
UK_SCALE = geom["scale_gaia_arcsec_pix"] # 0.20168"/pix
# Local sky background from empty outer annulus (30-55 pix, masking SE star at 305.4, 260.7)
ny, nx = uk_raw.shape
yy, xx = np.mgrid[:ny, :nx]
cx0, cy0 = geom["target_fit"]["moffat_x"], geom["target_fit"]["moffat_y"]
se_x, se_y = geom["se_star_fit"]["moffat_x"], geom["se_star_fit"]["moffat_y"]
ne_x, ne_y = geom["ne_star_fit"]["moffat_x"], geom["ne_star_fit"]["moffat_y"]

r_t = np.hypot(xx - cx0, yy - cy0)
r_se = np.hypot(xx - se_x, yy - se_y)
sky_mask = (r_t > 35) & (r_t < 110) & (r_se > 18)
uk_sky = float(np.median(uk_raw[sky_mask]))
uk_sub = uk_raw - uk_sky

# Refine exact target centroid on sky-subtracted image
cx_uk, cy_uk = subpixel_centroid_moffat_or_com(uk_sub, cx0, cy0, r_box=6)
# Measured PSF FWHM: Moffat=0.857" (4.25 pix), Gauss=0.915" (4.54 pix).
# Use conservative FWHM = 0.88" (4.36 pix) matching the mean of Moffat & Gauss (and NE/SE stars)!
UK_FWHM_ARCSEC = 0.880
UK_FWHM_PIX = UK_FWHM_ARCSEC / UK_SCALE
UK_R_AP = 0.5 * UK_FWHM_PIX

# Primary star flux inside the exact same FWHM-diameter aperture
F_TARG_UK = aperture_sum_exact(uk_sub, cx_uk, cy_uk, UK_R_AP, oversamp=6)
print(f"Target centroid: ({cx_uk:.3f}, {cy_uk:.3f}), local sky={uk_sky:.2f} ADU")
print(f"Scale={UK_SCALE:.5f}\"/pix, adopted FWHM={UK_FWHM_ARCSEC:.3f}\" ({UK_FWHM_PIX:.2f} pix), F_target(D=FWHM)={F_TARG_UK:.1f} ADU")

# Build clean empirical PSF stamp from the unsaturated target star (centered at integer center of 41x41 stamp)
STAMP_H = 20
ix_c, iy_c = int(round(cx_uk)), int(round(cy_uk))
raw_stamp = uk_sub[iy_c-STAMP_H:iy_c+STAMP_H+1, ix_c-STAMP_H:ix_c+STAMP_H+1].copy()
# Shift stamp so centroid sits at exact pixel (STAMP_H, STAMP_H)
uk_psf_stamp = nd_shift(raw_stamp, shift=(iy_c - cy_uk, ix_c - cx_uk), order=3, mode="constant", cval=0.0)
# Smooth radial taper to zero between r=14 and r=19 pix so injection introduces no box edge
sy, sx = np.mgrid[:2*STAMP_H+1, :2*STAMP_H+1]
sr = np.hypot(sx - STAMP_H, sy - STAMP_H)
taper = np.clip((19.0 - sr) / 5.0, 0.0, 1.0)
uk_psf_stamp *= taper
# Verify aperture flux of stamp equals F_TARG_UK
f_stamp_check = aperture_sum_exact(uk_psf_stamp, STAMP_H, STAMP_H, UK_R_AP, oversamp=6)
uk_psf_stamp *= (F_TARG_UK / f_stamp_check) # exact flux normalization (scale=10^(-0.4*dmag) -> exact dmag!)

# Cross-check inner core (r <= 1.2") by subtracting the empirical NE field star (660995917827555584)
ne_half = 6
ne_ix, ne_iy = int(round(ne_x)), int(round(ne_y))
ne_patch_raw = uk_sub[ne_iy-ne_half:ne_iy+ne_half+1, ne_ix-ne_half:ne_ix+ne_half+1].copy()
# Fit shift + scale of NE patch to target core (r <= 5 pix)
t_core = uk_sub[iy_c-ne_half:iy_c+ne_half+1, ix_c-ne_half:ix_c+ne_half+1].copy()
py_c, px_c = np.mgrid[:2*ne_half+1, :2*ne_half+1]
core_mask = np.hypot(px_c - ne_half, py_c - ne_half) <= 5.0
def core_loss(params):
    dx, dy, sc = params
    mod = nd_shift(ne_patch_raw, shift=(dy, dx), order=3, mode="nearest") * sc
    return float(np.sum((t_core[core_mask] - mod[core_mask])**2))
opt_ne = minimize(core_loss, [0.0, 0.0, 5.5], method="Nelder-Mead")
dx_ne, dy_ne, sc_ne = opt_ne.x
ne_model_core = nd_shift(ne_patch_raw, shift=(dy_ne, dx_ne), order=3, mode="nearest") * sc_ne
ne_resid_core = t_core - ne_model_core
ne_core_frac_rms = float(np.std(ne_resid_core[core_mask]) / np.max(t_core))
ne_core_max_frac = float(np.max(np.abs(ne_resid_core[core_mask])) / np.max(t_core))
print(f"UKIRT NE-star empirical core subtraction (r<=1.0\"): scale={sc_ne:.3f} (dK={2.5*math.log10(sc_ne):.3f}), frac_rms={ne_core_frac_rms*100:.2f}%, max_abs_frac={ne_core_max_frac*100:.2f}%")

# Perform azimuthal-median PSF subtraction on full UKIRT cutout around target (up to r=90 pix = 18.2")
uk_resid, uk_rgrid, uk_prof = subtract_azimuthal_median(uk_sub, cx_uk, cy_uk, r_max_pix=95.0, dr=0.5)

# Mask the known 16.2" SE star (305.4, 260.7) when computing background noise around 15-17"
UK_MASK_PTS = [(se_x, se_y, 8.0)]

# Radii to evaluate (in arcsec)
uk_radii_arcsec = [0.6, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 15.0]
FPF_5SIG = 2.8665157e-7
FPF_3SIG = 1.3498980e-3

# Check uninjected residual image for any real candidate companion + compute analytical noise curves
uk_rows = []
print("\nUKIRT WFCAM K-band Analytical & Residual Check:")
print(f"{'Sep\"':>5s} {'Nres':>4s} {'t_3s':>5s} {'t_5s':>6s} {'MaxSNR':>6s} {'dK_5sG':>7s} {'dK_M3s':>7s} {'dK_M5s':>7s}")
for sep in uk_radii_arcsec:
    r_pix = sep / UK_SCALE
    n_res_nom = int(math.floor(2.0 * math.pi * r_pix / UK_FWHM_PIX))
    # Average noise over 4 phase rotations of the aperture ring to stabilize small-N sample variance
    stds = []
    max_snrs = []
    n_used_list = []
    for k_rot in range(4):
        th0 = k_rot * (2.0 * math.pi / max(n_res_nom, 1)) / 4.0
        vals, angs = non_overlapping_ring_apertures(uk_resid, cx_uk, cy_uk, r_pix, UK_FWHM_PIX, theta0=th0, mask_pts=UK_MASK_PTS)
        if len(vals) >= 3:
            n_used_list.append(len(vals))
            # Leave-one-out Mawet SNR for every aperture in this ring
            ring_snrs = []
            for j in range(len(vals)):
                others = np.delete(vals, j)
                s_oth = float(np.std(others, ddof=1))
                m_oth = float(np.mean(others))
                if s_oth > 0:
                    ring_snrs.append((vals[j] - m_oth) / (s_oth * math.sqrt(1.0 + 1.0 / len(others))))
            stds.append(float(np.std(vals, ddof=1)))
            if ring_snrs:
                max_snrs.append(float(np.max(ring_snrs)))
    if not stds:
        continue
    s_ap = float(np.median(stds))
    n_eff = int(round(float(np.median(n_used_list))))
    max_snr_uninj = float(np.max(max_snrs)) if max_snrs else np.nan
    t3 = mawet_t_factor(n_eff, FPF_3SIG)
    t5 = mawet_t_factor(n_eff, FPF_5SIG)
    dk_5g = -2.5 * math.log10(max(5.0 * s_ap, 1e-9) / F_TARG_UK)
    dk_m3 = -2.5 * math.log10(max(t3 * s_ap, 1e-9) / F_TARG_UK) if np.isfinite(t3) else np.nan
    dk_m5 = -2.5 * math.log10(max(t5 * s_ap, 1e-9) / F_TARG_UK) if np.isfinite(t5) else np.nan
    print(f"{sep:5.2f} {n_eff:4d} {t3:5.2f} {t5:6.2f} {max_snr_uninj:6.2f} {dk_5g:7.2f} {dk_m3:7.2f} {dk_m5:7.2f}")
    uk_rows.append({
        "sep_arcsec": sep,
        "sep_au": round(sep * 79.426, 1),
        "r_pix": round(r_pix, 2),
        "n_res": n_eff,
        "sigma_ap_adu": round(s_ap, 2),
        "tau_mawet_3sig": round(t3, 3) if np.isfinite(t3) else None,
        "tau_mawet_5sig": round(t5, 3) if np.isfinite(t5) else None,
        "uninjected_max_snr": round(max_snr_uninj, 2),
        "analytical_dK_5sig_gauss": round(dk_5g, 3),
        "analytical_dK_mawet_3sig": round(dk_m3, 3) if np.isfinite(dk_m3) else None,
        "analytical_dK_mawet_5sig": round(dk_m5, 3) if np.isfinite(dk_m5) else None,
    })

# END-TO-END ARTIFICIAL COMPANION INJECTION & RECOVERY ON UKIRT K-BAND!
# Inject at 16 PAs per separation, re-run azimuthal-median subtraction (including self-subtraction!)
# and measure throughput + 90% recovery contrast under:
#   (a) empirical SNR >= 5.0
#   (b) Mawet+2014 FPF=1.35e-3 (3-sigma equivalent Student-t)
#   (c) Mawet+2014 FPF=2.87e-7 (5-sigma equivalent Student-t)
print("\nRunning UKIRT End-to-End Injection & Recovery (16 PAs x radii x contrast grid)...")
# Use a cropped 220x220 subimage around target for fast exact azimuthal-median subtraction (half=110 pix = 22.2")
SUB_H = 110
uk_crop = uk_sub[iy_c-SUB_H:iy_c+SUB_H+1, ix_c-SUB_H:ix_c+SUB_H+1].copy()
cx_c = cx_uk - (ix_c - SUB_H)
cy_c = cy_uk - (iy_c - SUB_H)
se_xc = se_x - (ix_c - SUB_H)
se_yc = se_y - (iy_c - SUB_H)
CROP_MASK = [(se_xc, se_yc, 8.0)]

N_PA = 16
pas_rad = np.linspace(0.0, 2.0 * math.pi, N_PA, endpoint=False)

for row in uk_rows:
    sep = row["sep_arcsec"]
    r_pix = sep / UK_SCALE
    n_res = row["n_res"]
    t3 = row["tau_mawet_3sig"]
    t5 = row["tau_mawet_5sig"]
    if n_res < 4 or t3 is None:
        row["throughput"] = None
        row["injrec_90pct_dK_5sig_emp"] = None
        row["injrec_90pct_dK_mawet_3sig"] = None
        row["injrec_90pct_dK_mawet_5sig"] = None
        continue

    # Evaluate a fine grid of Delta_K around the analytical expectations (from 0.0 up to dK_5g + 1.0 in 0.25 mag steps)
    dmag_grid = np.arange(0.0, min(8.5, row["analytical_dK_5sig_gauss"] + 1.0), 0.25)
    # First measure throughput at moderate bright injection (e.g. dK = max(0.5, analytical_dK_mawet_3sig - 1.0))
    # Even better: evaluate every dmag on the grid directly across all 16 PAs!
    rec_5emp = []
    rec_m3 = []
    rec_m5 = []
    tputs = []

    for dm in dmag_grid:
        sc = 10.0**(-0.4 * dm)
        f_exp = sc * F_TARG_UK
        hits_5 = 0
        hits_m3 = 0
        hits_m5 = 0
        n_valid = 0
        tp_list = []
        for ang in pas_rad:
            x_inj = cx_c + r_pix * math.cos(ang)
            y_inj = cy_c + r_pix * math.sin(ang)
            # Skip PA if right on top of the known 16.2" SE star
            if math.hypot(x_inj - se_xc, y_inj - se_yc) < 8.0:
                continue
            n_valid += 1
            inj_img = inject_psf(uk_crop, uk_psf_stamp, x_inj, y_inj, sc)
            # Re-run azimuthal median PSF subtraction on the injected image!
            # (At small sep < 1.2", also check centroid stability — keep centroid fixed or re-centroid?
            #  Actually check BOTH: realistic pipeline re-centroids on target, which pulls centroid slightly toward bright companion!)
            cx_i, cy_i = subpixel_centroid_moffat_or_com(inj_img, cx_c, cy_c, r_box=5)
            # Limit centroid shift to realistic PSF-fitting core; re-subtract azimuthal median around (cx_i, cy_i)
            res_i, _, _ = subtract_azimuthal_median(inj_img, cx_i, cy_i, r_max_pix=min(90.0, r_pix + 15.0), dr=0.5)
            # Measure aperture at injected location AND other N_res-1 non-overlapping apertures at same radius!
            vals, angs = non_overlapping_ring_apertures(res_i, cx_i, cy_i, r_pix, UK_FWHM_PIX, theta0=ang, mask_pts=CROP_MASK)
            if len(vals) < 3:
                continue
            f_meas = vals[0] # aperture centered at ang (exact injected position relative to cx_i, cy_i)
            # Also evaluate at exact (x_inj, y_inj) in case centroid shifted slightly
            f_meas_exact = aperture_sum_exact(res_i, x_inj, y_inj, UK_R_AP, oversamp=4)
            f_det = max(f_meas, f_meas_exact)
            others = vals[1:]
            s_ref = float(np.std(others, ddof=1))
            m_ref = float(np.mean(others))
            denom = s_ref * math.sqrt(1.0 + 1.0 / len(others)) if s_ref > 0 else 1e9
            snr_inj = (f_det - m_ref) / denom
            tp_list.append((f_det - m_ref) / f_exp)
            if snr_inj >= 5.0:
                hits_5 += 1
            if snr_inj >= t3:
                hits_m3 += 1
            if t5 is not None and snr_inj >= t5:
                hits_m5 += 1
        frac_5 = hits_5 / max(1, n_valid)
        frac_m3 = hits_m3 / max(1, n_valid)
        frac_m5 = hits_m5 / max(1, n_valid)
        rec_5emp.append((dm, frac_5))
        rec_m3.append((dm, frac_m3))
        rec_m5.append((dm, frac_m5))
        if abs(dm - max(1.0, (row["analytical_dK_mawet_3sig"] or 2.0) - 1.0)) < 0.2:
            tputs.extend(tp_list)

    def interp_90(rec_list):
        # Find the faintest dmag where recovery >= 0.90 (linearly interpolating at crossing)
        # Ensure we only count if brightest dmag >= 0.90!
        if not rec_list or rec_list[0][1] < 0.90:
            return None
        last_ok = rec_list[0][0]
        for idx in range(len(rec_list)):
            dm, fr = rec_list[idx]
            if fr >= 0.90:
                last_ok = dm
            else:
                # interpolate between idx-1 and idx
                if idx > 0:
                    dm0, fr0 = rec_list[idx - 1]
                    if fr0 > fr:
                        return round(float(dm0 + (0.90 - fr0) / (fr - fr0) * (dm - dm0)), 3)
                return round(float(last_ok), 3)
        return round(float(last_ok), 3)

    row["throughput_median"] = round(float(np.median(tputs)), 3) if tputs else None
    row["injrec_90pct_dK_5sig_emp"] = interp_90(rec_5emp)
    row["injrec_90pct_dK_mawet_3sig"] = interp_90(rec_m3)
    row["injrec_90pct_dK_mawet_5sig"] = interp_90(rec_m5)
    print(f"  sep={sep:5.2f}\" (Nres={n_res:2d}): tput={str(row['throughput_median']):>5s} | 90% rec dK: 5s_emp={str(row['injrec_90pct_dK_5sig_emp']):>5s}, Mawet3s={str(row['injrec_90pct_dK_mawet_3sig']):>5s}, Mawet5s={str(row['injrec_90pct_dK_mawet_5sig']):>5s}")

# =========================================================================
# PART 2: CFHT MEGAPRIME 5.1s i-BAND (955441p & 955442p, 2007.86)
#         TRUE EMPIRICAL FIELD-STAR PSF SUBTRACTION + INJECTION/RECOVERY!
# =========================================================================
print("\n" + "=" * 72)
print("PART 2: CFHT MEGAPRIME 5.1s i-BAND (2007.86, 0.46\"-0.51\" FWHM)")
print("=" * 72)

CFHT_SCALE = 0.1862 # arcsec/pix
cfht_frames = []
for label, fn in [("955441", "data/cutouts/cfht_mp_i_5s_955441.fits"), ("955442", "data/cutouts/cfht_mp_i_5s_955442.fits")]:
    with fits.open(fn) as hdul:
        img = np.asarray(hdul[0].data, dtype=float)
    sky = float(np.median(img))
    sub = img - sky
    # Target near (272, 272), bright unsaturated NE field star (660995917827555584) near (508, 114), SE star near (309, 356)
    tx, ty = subpixel_centroid_moffat_or_com(sub, 272, 272, r_box=8)
    nx_s, ny_s = subpixel_centroid_moffat_or_com(sub, 508, 114, r_box=8)
    sx_s, sy_s = subpixel_centroid_moffat_or_com(sub, 309, 356, r_box=8)
    cfht_frames.append((label, sub, tx, ty, nx_s, ny_s, sx_s, sy_s))
    print(f"CFHT {label}: sky={sky:.1f}, target=({tx:.2f},{ty:.2f}), NE_ref=({nx_s:.2f},{ny_s:.2f}), SE=({sx_s:.2f},{sy_s:.2f})")

# Build aligned 201x201 target stamps & 61x61 NE empirical PSF stamps for BOTH frames!
# Then subtract empirical NE PSF from target in each frame, and combine the two frames via pixel-wise minimum/median
# (wait: for 2 frames, taking the lower-absolute-deviation or checking both individually rejects cosmic rays;
#  even cleaner: average the 2 frames after cosmic-ray sigma-clipping between frame 1 and frame 2!)
HALF_C = 100
PSF_H = 28
cfht_t_stamps = []
cfht_psf_stamps = []
cfht_resids = []
cfht_fit_info = []

for label, sub, tx, ty, nx_s, ny_s, sx_s, sy_s in cfht_frames:
    itx, ity = int(round(tx)), int(round(ty))
    inx, iny = int(round(nx_s)), int(round(ny_s))
    # Extract target centered at exact pixel (HALF_C, HALF_C)
    t_raw = sub[ity-HALF_C:ity+HALF_C+1, itx-HALF_C:itx+HALF_C+1]
    t_cen = nd_shift(t_raw, shift=(ity - ty, itx - tx), order=3, mode="constant", cval=0.0)
    # Extract NE reference PSF centered at exact pixel (PSF_H, PSF_H)
    p_raw = sub[iny-PSF_H:iny+PSF_H+1, inx-PSF_H:inx+PSF_H+1]
    p_cen = nd_shift(p_raw, shift=(iny - ny_s, inx - nx_s), order=3, mode="constant", cval=0.0)
    # Subtract residual local sky of NE star (r=20..26 pix)
    py, px = np.mgrid[:2*PSF_H+1, :2*PSF_H+1]
    pr = np.hypot(px - PSF_H, py - PSF_H)
    p_cen -= float(np.median(p_cen[(pr >= 20) & (pr <= 26)]))
    # Taper NE PSF smoothly to 0 from r=20 to 27 pix
    p_cen *= np.clip((27.0 - pr) / 7.0, 0.0, 1.0)

    # Fit exact subpixel shift (dx, dy) and scale of NE empirical PSF to target core (r <= 6 pix)
    t_core = t_cen[HALF_C-PSF_H:HALF_C+PSF_H+1, HALF_C-PSF_H:HALF_C+PSF_H+1]
    cmask = pr <= 6.0
    def loss_cfht(params):
        dx, dy, sc = params
        m = nd_shift(p_cen, shift=(dy, dx), order=3, mode="constant", cval=0.0) * sc
        return float(np.sum((t_core[cmask] - m[cmask])**2))
    opt = minimize(loss_cfht, [0.0, 0.0, 1.35], method="Nelder-Mead")
    dx_f, dy_f, sc_f = opt.x
    p_aligned = nd_shift(p_cen, shift=(dy_f, dx_f), order=3, mode="constant", cval=0.0) * sc_f
    resid = t_cen.copy()
    resid[HALF_C-PSF_H:HALF_C+PSF_H+1, HALF_C-PSF_H:HALF_C+PSF_H+1] -= p_aligned
    frac_rms = float(np.std(resid[HALF_C-PSF_H:HALF_C+PSF_H+1, HALF_C-PSF_H:HALF_C+PSF_H+1][cmask]) / np.max(t_core))
    print(f"  CFHT {label} empirical NE-PSF fit: scale={sc_f:.4f} (di={-2.5*math.log10(sc_f):+.3f} mag), dx={dx_f:+.3f}, dy={dy_f:+.3f}, core_frac_rms={frac_rms*100:.2f}%")
    cfht_t_stamps.append(t_cen)
    cfht_psf_stamps.append(p_aligned)
    cfht_resids.append(resid)
    cfht_fit_info.append({"frame": label, "scale_targ_over_ne": round(float(sc_f), 4), "core_frac_rms_pct": round(frac_rms*100, 3)})

# Cosmic-ray cleaned coadd of the two 5.1s CFHT exposures (if |r1 - r2| > 6*sky_rms, take the one closer to 0!)
r1, r2 = cfht_resids
cr_mask = np.abs(r1 - r2) > 50.0 # > 8 sigma difference between the two 5.1s frames = cosmic ray!
cfht_resid_comb = 0.5 * (r1 + r2)
choose_1 = cr_mask & (np.abs(r1) < np.abs(r2))
choose_2 = cr_mask & (np.abs(r2) <= np.abs(r1))
cfht_resid_comb[choose_1] = r1[choose_1]
cfht_resid_comb[choose_2] = r2[choose_2]
cfht_psf_comb = 0.5 * (cfht_psf_stamps[0] + cfht_psf_stamps[1])
cfht_t_comb = 0.5 * (cfht_t_stamps[0] + cfht_t_stamps[1])
cfht_t_comb[choose_1] = cfht_t_stamps[0][choose_1]
cfht_t_comb[choose_2] = cfht_t_stamps[1][choose_2]

# Adopted CFHT FWHM: mean of 955441 (0.46") and 955442 (0.52") -> conservative 0.52" (2.79 pix)
CFHT_FWHM_ARCSEC = 0.520
CFHT_FWHM_PIX = CFHT_FWHM_ARCSEC / CFHT_SCALE
CFHT_R_AP = 0.5 * CFHT_FWHM_PIX
F_TARG_CFHT = aperture_sum_exact(cfht_t_comb, HALF_C, HALF_C, CFHT_R_AP, oversamp=6)
# Normalize combined empirical NE PSF stamp so aperture sum == F_TARG_CFHT
f_p_cfht = aperture_sum_exact(cfht_psf_comb, PSF_H, PSF_H, CFHT_R_AP, oversamp=6)
cfht_psf_norm = cfht_psf_comb * (F_TARG_CFHT / f_p_cfht)

# SE star location in aligned target-centered frame (~+36.4, +84.5 pix -> sep ~17.1")
se_cfht_x = HALF_C + (cfht_frames[0][6] - cfht_frames[0][2])
se_cfht_y = HALF_C + (cfht_frames[0][7] - cfht_frames[0][3])
CFHT_MASK = [(se_cfht_x, se_cfht_y, 8.0)]

cfht_radii_arcsec = [0.4, 0.5, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 15.0]
cfht_rows = []
print(f"\nCFHT MegaPrime 2x5.1s i-band (empirical NE-PSF subtracted, FWHM={CFHT_FWHM_ARCSEC:.2f}\"):")
print(f"{'Sep\"':>5s} {'Nres':>4s} {'t_3s':>5s} {'t_5s':>6s} {'MaxSNR':>6s} {'dI_5sG':>7s} {'dI_M3s':>7s} {'dI_M5s':>7s} {'Rec5s':>6s} {'RecM3':>6s} {'RecM5':>6s}")

for sep in cfht_radii_arcsec:
    r_pix = sep / CFHT_SCALE
    n_res_nom = int(math.floor(2.0 * math.pi * r_pix / CFHT_FWHM_PIX))
    stds, max_snrs, n_used = [], [], []
    for k_rot in range(4):
        th0 = k_rot * (2.0 * math.pi / max(n_res_nom, 1)) / 4.0
        vals, _ = non_overlapping_ring_apertures(cfht_resid_comb, HALF_C, HALF_C, r_pix, CFHT_FWHM_PIX, theta0=th0, mask_pts=CFHT_MASK)
        if len(vals) >= 3:
            n_used.append(len(vals))
            ring_snrs = []
            for j in range(len(vals)):
                others = np.delete(vals, j)
                s_oth = float(np.std(others, ddof=1))
                m_oth = float(np.mean(others))
                if s_oth > 0:
                    ring_snrs.append((vals[j] - m_oth) / (s_oth * math.sqrt(1.0 + 1.0 / len(others))))
            stds.append(float(np.std(vals, ddof=1)))
            if ring_snrs:
                max_snrs.append(float(np.max(ring_snrs)))
    if not stds:
        continue
    s_ap = float(np.median(stds))
    n_eff = int(round(float(np.median(n_used))))
    max_snr_uninj = float(np.max(max_snrs)) if max_snrs else np.nan
    t3 = mawet_t_factor(n_eff, FPF_3SIG)
    t5 = mawet_t_factor(n_eff, FPF_5SIG)
    di_5g = -2.5 * math.log10(max(5.0 * s_ap, 1e-9) / F_TARG_CFHT)
    di_m3 = -2.5 * math.log10(max(t3 * s_ap, 1e-9) / F_TARG_CFHT) if np.isfinite(t3) else np.nan
    di_m5 = -2.5 * math.log10(max(t5 * s_ap, 1e-9) / F_TARG_CFHT) if np.isfinite(t5) else np.nan

    # End-to-end injection-recovery for CFHT (injecting empirical NE PSF into BOTH frames, re-fitting NE PSF subtraction?
    # Note: because NE PSF is an external field star, subtracting it has NO azimuthal self-subtraction!
    # Still, at r <= 1.0" we test whether re-fitting (dx, dy, scale) of NE PSF to the injected target absorbs signal!)
    rec5, recm3, recm5 = None, None, None
    if n_eff >= 4 and np.isfinite(t3):
        dmag_grid = np.arange(0.0, min(9.0, di_5g + 1.0), 0.25)
        r5_l, rm3_l, rm5_l = [], [], []
        for dm in dmag_grid:
            sc = 10.0**(-0.4 * dm)
            h5, hm3, hm5, nv = 0, 0, 0, 0
            for ang in pas_rad:
                x_inj = HALF_C + r_pix * math.cos(ang)
                y_inj = HALF_C + r_pix * math.sin(ang)
                if math.hypot(x_inj - se_cfht_x, y_inj - se_cfht_y) < 8.0:
                    continue
                nv += 1
                # Inject directly into the combined target image, then subtract the external NE PSF
                # (for r <= 1.5", re-fit external NE PSF scale+shift to capture realistic core absorption!)
                if sep <= 1.5:
                    t_inj = inject_psf(cfht_t_comb, cfht_psf_norm, x_inj, y_inj, sc)
                    tc_inj = t_inj[HALF_C-PSF_H:HALF_C+PSF_H+1, HALF_C-PSF_H:HALF_C+PSF_H+1]
                    # Quick local 3-param least squares linearized or fast Nelder-Mead
                    def l_inj(p):
                        m = nd_shift(cfht_psf_comb, shift=(p[1], p[0]), order=1, mode="constant", cval=0.0) * p[2]
                        return float(np.sum((tc_inj[cmask] - m[cmask])**2))
                    o_i = minimize(l_inj, [0.0, 0.0, 1.0], method="Nelder-Mead", options={"maxiter": 60, "xatol": 0.02, "fatol": 1e-2})
                    dx_i, dy_i, sc_i = o_i.x
                    res_i = t_inj.copy()
                    res_i[HALF_C-PSF_H:HALF_C+PSF_H+1, HALF_C-PSF_H:HALF_C+PSF_H+1] -= nd_shift(cfht_psf_comb, shift=(dy_i, dx_i), order=1, mode="constant", cval=0.0) * sc_i
                else:
                    # Beyond 1.5" (>3 FWHM), external PSF fit inside r<=6 pix (1.1") is completely unaffected!
                    res_i = inject_psf(cfht_resid_comb, cfht_psf_norm, x_inj, y_inj, sc)
                vals, _ = non_overlapping_ring_apertures(res_i, HALF_C, HALF_C, r_pix, CFHT_FWHM_PIX, theta0=ang, mask_pts=CFHT_MASK)
                if len(vals) < 3:
                    continue
                f_det = vals[0]
                others = vals[1:]
                s_ref = float(np.std(others, ddof=1))
                m_ref = float(np.mean(others))
                denom = s_ref * math.sqrt(1.0 + 1.0 / len(others)) if s_ref > 0 else 1e9
                snr_inj = (f_det - m_ref) / denom
                if snr_inj >= 5.0: h5 += 1
                if snr_inj >= t3: hm3 += 1
                if np.isfinite(t5) and snr_inj >= t5: hm5 += 1
            r5_l.append((dm, h5 / max(1, nv)))
            rm3_l.append((dm, hm3 / max(1, nv)))
            rm5_l.append((dm, hm5 / max(1, nv)))

        def interp_90_c(rl):
            if not rl or rl[0][1] < 0.90:
                return None
            last_ok = rl[0][0]
            for idx, (dm, fr) in enumerate(rl):
                if fr >= 0.90:
                    last_ok = dm
                else:
                    if idx > 0 and rl[idx-1][1] > fr:
                        dm0, fr0 = rl[idx-1]
                        return round(float(dm0 + (0.90 - fr0) / (fr - fr0) * (dm - dm0)), 3)
                    return round(float(last_ok), 3)
            return round(float(last_ok), 3)

        rec5 = interp_90_c(r5_l)
        recm3 = interp_90_c(rm3_l)
        recm5 = interp_90_c(rm5_l)

    print(f"{sep:5.2f} {n_eff:4d} {t3:5.2f} {t5:6.2f} {max_snr_uninj:6.2f} {di_5g:7.2f} {di_m3:7.2f} {di_m5:7.2f} {str(rec5):>6s} {str(recm3):>6s} {str(recm5):>6s}")
    cfht_rows.append({
        "sep_arcsec": sep,
        "sep_au": round(sep * 79.426, 1),
        "n_res": n_eff,
        "sigma_ap_adu": round(s_ap, 2),
        "tau_mawet_3sig": round(t3, 3) if np.isfinite(t3) else None,
        "tau_mawet_5sig": round(t5, 3) if np.isfinite(t5) else None,
        "uninjected_max_snr": round(max_snr_uninj, 2),
        "analytical_di_5sig_gauss": round(di_5g, 3),
        "analytical_di_mawet_3sig": round(di_m3, 3) if np.isfinite(di_m3) else None,
        "analytical_di_mawet_5sig": round(di_m5, 3) if np.isfinite(di_m5) else None,
        "injrec_90pct_di_5sig_emp": rec5,
        "injrec_90pct_di_mawet_3sig": recm3,
        "injrec_90pct_di_mawet_5sig": recm5,
    })

# =========================================================================
# PART 3: DESI Legacy DR10 aperture photometry of ultra-faint sources < 16"
# =========================================================================
print("\n" + "=" * 72)
print("PART 3: DESI LEGACY DR10 FAINT SOURCE PHOTOMETRY (2\" - 17\")")
print("=" * 72)
# Legacy DR10 cutouts are in nanomaggies/pixel (mag = 22.5 - 2.5*log10(sum_flux))
ra16, dec16 = 130.1466905, 18.7965292
faint_cand_coords = [
    ("LS_cand_10.1_SE", 10.15, 151.8),
    ("LS_cand_11.8_NNW", 11.82, 346.3),
    ("LS_cand_12.0_NNW", 11.99, 333.2),
    ("LS_cand_16.0_NNE", 15.96, 10.7),
    ("Gaia_16.2_SE", 16.23, 156.9),
]
ls_faint = []
for cname, sep_c, pa_c in faint_cand_coords:
    dra = sep_c * math.sin(math.radians(pa_c))
    ddec = sep_c * math.cos(math.radians(pa_c))
    ra_s = ra16 + (dra / 3600.0) / math.cos(math.radians(dec16))
    dec_s = dec16 + (ddec / 3600.0)
    rec = {"name": cname, "sep_arcsec": sep_c, "pa_deg": pa_c, "ra": round(ra_s, 6), "dec": round(dec_s, 6)}
    for b, tmag_b in [("g", 16.549), ("r", 15.053), ("i", 14.494), ("z", 13.376)]:
        with fits.open(f"data/cutouts/ls_dr10_{b}.fits") as hdul:
            d = np.asarray(hdul[0].data, dtype=float)
            w = WCS(hdul[0].header, naxis=2)
        xs, ys = w.world_to_pixel(SkyCoord(ra_s, dec_s, unit="deg"))
        # 1.5" radius aperture (~5.7 pix) with local sky annulus (8-13 pix)
        ny_l, nx_l = d.shape
        yy_l, xx_l = np.mgrid[:ny_l, :nx_l]
        rr_l = np.hypot(xx_l - xs, yy_l - ys)
        sky_l = float(np.median(d[(rr_l >= 8) & (rr_l <= 13)]))
        flx = float(np.sum(d[rr_l <= 5.7] - sky_l))
        if flx > 0:
            mag = 22.5 - 2.5 * math.log10(flx)
            rec[f"{b}_mag"] = round(mag, 2)
            rec[f"delta_{b}"] = round(mag - tmag_b, 2)
        else:
            rec[f"{b}_mag"] = None
            rec[f"delta_{b}"] = None
    ls_faint.append(rec)
    print(f"  {cname:18s} sep={sep_c:5.2f}\" PA={pa_c:5.1f}d | g={rec['g_mag']} r={rec['r_mag']} (dr={rec['delta_r']}) i={rec['i_mag']} (di={rec['delta_i']}) z={rec['z_mag']}")

# Save full results
results = {
    "ukirt_k": {
        "file": "data/exofop_ukirt/211904757I-kc20160122.fits",
        "epoch": 2016.059,
        "scale_arcsec_pix": UK_SCALE,
        "adopted_fwhm_arcsec": UK_FWHM_ARCSEC,
        "f_target_fwhm_ap_adu": round(F_TARG_UK, 2),
        "ne_empirical_core_check": {
            "scale": round(float(sc_ne), 4),
            "frac_rms_pct": round(ne_core_frac_rms * 100.0, 3),
            "max_abs_frac_pct": round(ne_core_max_frac * 100.0, 3),
        },
        "contrast_table": uk_rows,
    },
    "cfht_megaprime_i": {
        "files": ["data/cutouts/cfht_mp_i_5s_955441.fits", "data/cutouts/cfht_mp_i_5s_955442.fits"],
        "epoch": 2007.86,
        "scale_arcsec_pix": CFHT_SCALE,
        "adopted_fwhm_arcsec": CFHT_FWHM_ARCSEC,
        "f_target_fwhm_ap_adu": round(F_TARG_CFHT, 2),
        "empirical_ne_psf_fits": cfht_fit_info,
        "contrast_table": cfht_rows,
    },
    "legacy_dr10_faint_sources_within_17arcsec": ls_faint,
}
Path("outputs/contrast_analysis.json").write_text(json.dumps(results, indent=2) + "\n")
# Also save numpy residual arrays for plotting
np.savez_compressed(
    "outputs/residual_maps.npz",
    uk_sub=uk_sub, uk_resid=uk_resid, cx_uk=cx_uk, cy_uk=cy_uk, uk_scale=UK_SCALE,
    cfht_t_comb=cfht_t_comb, cfht_resid_comb=cfht_resid_comb, cfht_scale=CFHT_SCALE, half_c=HALF_C,
)
print("\nSaved outputs/contrast_analysis.json and outputs/residual_maps.npz")
