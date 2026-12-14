"""Step 2 (Blinded Control Analysis): Characterize the SPHEREx DR1 All-Sky Cube
PSF, extraction methods, neighbor contamination at 15.24", 2MASS/WISE
cross-calibration floors, empirical single-star scatter (low vs high ecliptic
latitude vs bright twins), and empirical validation of cool-dwarf SPHEREx spectra.

Strictly operates ONLY on control stars (ZERO target SPHEREx data).
"""

from __future__ import annotations

import json
import math
import os
import resource

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.optimize import minimize

# Standard Vega zero-point flux densities (mJy) for 2MASS & AllWISE
ZP_MJY = {
    "J": 1594.0e3,
    "H": 1024.0e3,
    "Ks": 666.7e3,
    "W1": 309.540e3,
    "W2": 171.787e3,
}
BAND_CENTER_UM = {
    "J": 1.235,
    "H": 1.662,
    "Ks": 2.159,
    "W1": 3.3526,
    "W2": 4.6028,
}
BAND_HALFWIDTH_UM = {
    "J": 0.11,
    "H": 0.13,
    "Ks": 0.13,
    "W1": 0.30,
    "W2": 0.45,
}
BLANK_PLANES = {50, 51}


def subpixel_circle_weights(ny: int, nx: int, xc: float, yc: float, r_pix: float, oversamp: int = 9) -> np.ndarray:
    """Exact fractional pixel overlap weights for a circle of radius r_pix centered at (xc, yc)."""
    offs = (np.arange(oversamp) + 0.5) / oversamp - 0.5
    yy, xx = np.mgrid[0:ny, 0:nx]
    # Only oversample pixels near the boundary for speed
    dist = np.hypot(xx - xc, yy - yc)
    w = np.zeros((ny, nx), dtype=np.float64)
    w[dist <= max(0.0, r_pix - 0.75)] = 1.0
    border = (dist > max(0.0, r_pix - 0.75)) & (dist < r_pix + 0.75)
    by, bx = np.where(border)
    if len(by) > 0:
        sx = bx[:, None, None] + offs[None, None, :] - xc
        sy = by[:, None, None] + offs[None, :, None] - yc
        inside = (sx * sx + sy * sy) <= (r_pix * r_pix)
        w[by, bx] = inside.mean(axis=(1, 2))
    return w


def sigma_clipped_median(vals: np.ndarray, sigma: float = 3.0, iters: int = 3) -> tuple[float, float]:
    """Return (robust_median, robust_mad_sigma) ignoring NaNs."""
    v = vals[np.isfinite(vals)]
    if len(v) == 0:
        return np.nan, np.nan
    for _ in range(iters):
        med = float(np.median(v))
        mad = 1.4826 * float(np.median(np.abs(v - med)))
        if mad <= 0 or len(v) < 5:
            break
        keep = np.abs(v - med) <= sigma * mad
        if keep.sum() < 4:
            break
        v = v[keep]
    med = float(np.median(v))
    mad = 1.4826 * float(np.median(np.abs(v - med)))
    return med, mad


def extract_aperture_spectrum(
    img: np.ndarray,
    xc: float,
    yc: float,
    pix_area_sr: float,
    r_ap: float = 2.0,
    r_in: float = 3.2,
    r_out: float = 5.2,
    mask_2d: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Extract background-subtracted flux density (mJy) and background-based 1-sigma err (mJy)."""
    nz, ny, nx = img.shape
    w_ap = subpixel_circle_weights(ny, nx, xc, yc, r_ap)
    yy, xx = np.mgrid[0:ny, 0:nx]
    rr = np.hypot(xx - xc, yy - yc)
    ann = (rr >= r_in) & (rr <= r_out)
    if mask_2d is not None:
        ann = ann & (~mask_2d)

    mjy_per_pix = pix_area_sr * 1.0e9  # 1 MJy = 1e9 mJy
    n_ap = float(w_ap.sum())
    n_eff_ap = float((w_ap ** 2).sum())

    flux = np.full(nz, np.nan, dtype=np.float64)
    ferr_sky = np.full(nz, np.nan, dtype=np.float64)
    bkg_arr = np.full(nz, np.nan, dtype=np.float64)

    for z in range(nz):
        if z in BLANK_PLANES:
            continue
        plane = img[z]
        bkg, bkg_sig = sigma_clipped_median(plane[ann])
        if not np.isfinite(bkg):
            continue
        # Check aperture pixels for NaNs (missing coverage)
        ap_pix = w_ap > 0.01
        valid = np.isfinite(plane) & ap_pix
        w_valid_frac = float(w_ap[valid].sum()) / max(n_ap, 1e-12)
        if w_valid_frac < 0.80:
            continue
        # Fill any minor edge NaN with bkg (negligible if w_valid_frac >= 0.80, tracked via flags/nhits)
        sub = np.where(np.isfinite(plane), plane - bkg, 0.0)
        f_sum = float(np.sum(sub * w_ap)) / w_valid_frac
        n_bkg = max(int(np.isfinite(plane[ann]).sum()), 1)
        sig_pix = bkg_sig if np.isfinite(bkg_sig) else 0.0
        # Standard aperture sky noise: sqrt(sum(w^2) + n_ap^2 / n_bkg) * sigma_pix
        err = sig_pix * math.sqrt(n_eff_ap + (n_ap ** 2) / n_bkg)
        flux[z] = f_sum * mjy_per_pix
        ferr_sky[z] = err * mjy_per_pix
        bkg_arr[z] = bkg
    return flux, ferr_sky, bkg_arr


def pixel_integrated_gaussian_2d(ny: int, nx: int, xc: float, yc: float, sigma_pix: float, oversamp: int = 7) -> np.ndarray:
    """2D Gaussian integrated over each cube pixel (1x1 box) centered at (xc, yc), unit-normalized."""
    offs = (np.arange(oversamp) + 0.5) / oversamp - 0.5
    yy, xx = np.mgrid[0:ny, 0:nx]
    sx = xx[:, :, None, None] + offs[None, None, None, :] - xc
    sy = yy[:, :, None, None] + offs[None, None, :, None] - yc
    r2 = sx * sx + sy * sy
    g = np.exp(-0.5 * r2 / (sigma_pix * sigma_pix)).mean(axis=(2, 3))
    s = g.sum()
    return g / s if s > 0 else g


def fit_cube_psf_vs_wavelength(imgs_bright: np.ndarray, xcs: np.ndarray, ycs: np.ndarray, wave: np.ndarray) -> dict:
    """Empirically fit effective Gaussian sigma (in cube pixels) of the DR1 All-Sky Cube PSF vs wavelength."""
    n_star, nz, ny, nx = imgs_bright.shape
    sigmas_by_z = np.full(nz, np.nan)
    enc_curves = {r: np.full(nz, np.nan) for r in [0.85, 1.0, 1.25, 1.5, 2.0, 2.5]}
    # Also measure direct neighbor leakage fraction at r = 1.183 pix (15.24") into apertures r_ap = 1.0, 1.5, 2.0
    nbr_leak_direct = {r: np.full(nz, np.nan) for r in [1.0, 1.5, 2.0]}

    # Precompute reference apertures for each bright star
    w_ref = [subpixel_circle_weights(ny, nx, xcs[i], ycs[i], 3.0) for i in range(n_star)]
    w_aps = {r: [subpixel_circle_weights(ny, nx, xcs[i], ycs[i], r) for i in range(n_star)] for r in enc_curves}
    ann_masks = []
    yy, xx = np.mgrid[0:ny, 0:nx]
    for i in range(n_star):
        rr = np.hypot(xx - xcs[i], yy - ycs[i])
        ann_masks.append((rr >= 3.2) & (rr <= 5.2))

    # For direct neighbor leakage: evaluate aperture centered 1.183 pix away at 8 PAs around each bright star
    pa_angles = np.linspace(0, 2 * np.pi, 8, endpoint=False)
    sep_pix = 15.24 / 12.883  # 1.1830 cube pixels
    w_nbr = {}
    for r in nbr_leak_direct:
        w_nbr[r] = [
            [subpixel_circle_weights(ny, nx, xcs[i] + sep_pix * np.cos(a), ycs[i] + sep_pix * np.sin(a), r) for a in pa_angles]
            for i in range(n_star)
        ]

    # Fit sigma_pix per spectral bin (every 5th channel or per detector group, then smooth)
    for z in range(nz):
        if z in BLANK_PLANES:
            continue
        # Subtract sky and normalize each bright star's central 7x7 stamp
        stamps = []
        ref_fluxes = []
        for i in range(n_star):
            pl = imgs_bright[i, z]
            bkg, _ = sigma_clipped_median(pl[ann_masks[i]])
            if not np.isfinite(bkg):
                continue
            sub = pl - bkg
            f_tot = float(np.nansum(sub * w_ref[i]))
            if not np.isfinite(f_tot) or f_tot <= 0:
                continue
            stamps.append((i, sub, f_tot))
            ref_fluxes.append(f_tot)
        if len(stamps) < 4:
            continue

        # Encircled energy curves
        for r in enc_curves:
            fracs = [float(np.nansum(sub * w_aps[r][i])) / f_tot for i, sub, f_tot in stamps]
            enc_curves[r][z] = float(np.nanmedian(fracs))

        # Direct empirical neighbor leakage at 1.183 pix (15.24") averaged over 8 PAs & all bright stars!
        for r in nbr_leak_direct:
            leaks = []
            for i, sub, f_tot in stamps:
                for w_pa in w_nbr[r][i]:
                    leaks.append(float(np.nansum(sub * w_pa)) / f_tot)
            nbr_leak_direct[r][z] = float(np.nanmedian(leaks))

        # Fit single 2D pixel-integrated Gaussian sigma to all bright star central 5x5 stamps
        def loss(sig_arr):
            sig = float(sig_arr[0])
            if sig < 0.08 or sig > 1.5:
                return 1e9
            err2 = 0.0
            for i, sub, f_tot in stamps:
                mod = pixel_integrated_gaussian_2d(ny, nx, xcs[i], ycs[i], sig, oversamp=5)
                # Restrict to central 5x5 around star
                ix0, iy0 = int(round(xcs[i])), int(round(ycs[i]))
                sl_y = slice(max(0, iy0 - 2), min(ny, iy0 + 3))
                sl_x = slice(max(0, ix0 - 2), min(nx, ix0 + 3))
                diff = (sub[sl_y, sl_x] / f_tot) - mod[sl_y, sl_x]
                err2 += float(np.nansum(diff * diff))
            return err2

        res = minimize(loss, [0.35], method="Nelder-Mead", options={"xatol": 0.01, "maxiter": 60})
        sigmas_by_z[z] = float(res.x[0])

    # Smooth sigma(wave) smoothly across wavelength with a 2nd-order polynomial fit
    good = np.isfinite(sigmas_by_z)
    poly = np.polyfit(wave[good], sigmas_by_z[good], 2)
    sigma_smooth = np.polyval(poly, wave)
    sigma_smooth = np.clip(sigma_smooth, 0.15, 1.0)

    return {
        "sigma_pix_raw": sigmas_by_z.tolist(),
        "sigma_pix_smooth": sigma_smooth.tolist(),
        "sigma_poly_coeffs": poly.tolist(),
        "fwhm_arcsec_smooth": (sigma_smooth * 2.3548 * 12.883).tolist(),
        "encircled_energy": {str(r): enc_curves[r].tolist() for r in enc_curves},
        "neighbor_leakage_15p24as_direct": {str(r): nbr_leak_direct[r].tolist() for r in nbr_leak_direct},
    }


def extract_psf_forced_spectrum(
    img: np.ndarray,
    xc: float,
    yc: float,
    pix_area_sr: float,
    sigma_pix_arr: np.ndarray,
    nbr_xy: tuple[float, float] | None = None,
    nbr_flux_prior_mjy: np.ndarray | None = None,
    nbr_flux_prior_sig_mjy: np.ndarray | None = None,
    r_in: float = 3.2,
    r_out: float = 5.2,
    mask_2d: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """PSF-weighted forced linear photometry (1-source or 2-source joint fit on 5x5 core)."""
    nz, ny, nx = img.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    rr = np.hypot(xx - xc, yy - yc)
    ann = (rr >= r_in) & (rr <= r_out)
    if mask_2d is not None:
        ann = ann & (~mask_2d)

    ix0, iy0 = int(round(xc)), int(round(yc))
    fit_mask = (np.abs(xx - ix0) <= 2) & (np.abs(yy - iy0) <= 2)
    mjy_per_pix = pix_area_sr * 1.0e9

    flux = np.full(nz, np.nan, dtype=np.float64)
    ferr = np.full(nz, np.nan, dtype=np.float64)

    for z in range(nz):
        if z in BLANK_PLANES:
            continue
        pl = img[z]
        bkg, bkg_sig = sigma_clipped_median(pl[ann])
        if not np.isfinite(bkg):
            continue
        sig_pix = max(float(bkg_sig), 1e-4)
        valid = fit_mask & np.isfinite(pl)
        if valid.sum() < 15:
            continue

        p1 = pixel_integrated_gaussian_2d(ny, nx, xc, yc, float(sigma_pix_arr[z]), oversamp=7)
        y_vec = (pl[valid] - bkg)
        if nbr_xy is None:
            # Linear least squares: y = F1_sb * p1 (in MJy/sr sum units)
            a = p1[valid]
            denom = float(np.dot(a, a))
            if denom <= 0:
                continue
            f1_sb = float(np.dot(a, y_vec)) / denom
            flux[z] = f1_sb * mjy_per_pix
            ferr[z] = (sig_pix / math.sqrt(denom)) * mjy_per_pix
        else:
            p2 = pixel_integrated_gaussian_2d(ny, nx, nbr_xy[0], nbr_xy[1], float(sigma_pix_arr[z]), oversamp=7)
            A = np.column_stack([p1[valid], p2[valid]])
            inv_var = 1.0 / (sig_pix * sig_pix)
            AtA = (A.T @ A) * inv_var
            Aty = (A.T @ y_vec) * inv_var
            if nbr_flux_prior_mjy is not None and np.isfinite(nbr_flux_prior_mjy[z]):
                f2_prior_sb = nbr_flux_prior_mjy[z] / mjy_per_pix
                s2_prior_sb = max(float(nbr_flux_prior_sig_mjy[z]) / mjy_per_pix, 1e-6)
                AtA[1, 1] += 1.0 / (s2_prior_sb * s2_prior_sb)
                Aty[1] += f2_prior_sb / (s2_prior_sb * s2_prior_sb)
            cov = np.linalg.inv(AtA)
            sol = cov @ Aty
            flux[z] = sol[0] * mjy_per_pix
            ferr[z] = math.sqrt(max(cov[0, 0], 0.0)) * mjy_per_pix
    return flux, ferr


def synth_broadband_from_spherex(wave: np.ndarray, flux_mjy: np.ndarray) -> dict[str, float]:
    """Compute synthetic J, H, Ks, W1, W2 flux densities (mJy) from a 102-channel SPHEREx spectrum."""
    out = {}
    for band, c_um in BAND_CENTER_UM.items():
        hw = BAND_HALFWIDTH_UM[band]
        m = (np.abs(wave - c_um) <= hw) & np.isfinite(flux_mjy) & (flux_mjy > 0)
        if m.sum() == 0:
            out[band] = np.nan
            continue
        # Smooth triangular passband weight around band center
        w = np.clip(1.0 - np.abs(wave[m] - c_um) / hw, 0.1, 1.0)
        out[band] = float(np.sum(w * flux_mjy[m]) / np.sum(w))
    return out


def compute_incremental_residual(wave: np.ndarray, flux_mjy: np.ndarray, active_mask: np.ndarray) -> np.ndarray:
    """Project out broadband (J, H, Ks, W1, W2) continuum so ONLY purely incremental
    SPHEREx spectral structure (H2O 1.4/1.9/2.7 um, CO 2.3/4.6 um, CH4 3.3 um, curvature)
    remains. Uses PCHIP interpolation in log(lambda) vs log(F_nu) through the 5
    SPHEREx-internal broadband synthetic anchor points.
    """
    bb = synth_broadband_from_spherex(wave, flux_mjy)
    anchors_x = []
    anchors_y = []
    for b in ["J", "H", "Ks", "W1", "W2"]:
        if np.isfinite(bb[b]) and bb[b] > 0:
            anchors_x.append(math.log(BAND_CENTER_UM[b]))
            anchors_y.append(math.log(bb[b]))
    res = np.full_like(flux_mjy, np.nan, dtype=np.float64)
    if len(anchors_x) < 5:
        return res
    pchip = PchipInterpolator(anchors_x, anchors_y, extrapolate=True)
    cont_log = pchip(np.log(wave))
    ok = active_mask & np.isfinite(flux_mjy) & (flux_mjy > 0)
    res[ok] = np.log(flux_mjy[ok]) - cont_log[ok]
    return res


def predict_neighbor_sed_mjy(wave: np.ndarray, static_meta: dict) -> tuple[np.ndarray, np.ndarray]:
    """Predict the 15.24\" SE K4V neighbor's 0.75-5.0 um SED (mJy) and 1-sigma uncertainty
    by scaling a 4500 K [M/H]=-0.5 BT-Settl spectrum to its observed Gaia/PS1/2MASS/UKIRT/CatWISE photometry.
    """
    extra = np.load("spherex211/data/btsettl_extra.npz")
    with open("spherex211/data/btsettl_extra_meta.json") as f:
        emeta = json.load(f)
    idx_4500 = [i for i, m in enumerate(emeta) if abs(m["teff"] - 4500.0) < 50][0]
    w_um = extra["wave_A"].astype(np.float64) / 1e4
    flam = extra["flux"][idx_4500].astype(np.float64)
    # Convert F_lambda to F_nu proportional to lambda^2 * F_lambda
    fnu_raw = flam * (w_um ** 2)

    # Bin onto SPHEREx 102 channels
    fnu_ch = np.zeros_like(wave, dtype=np.float64)
    for k, lam in enumerate(wave):
        hw = 0.5 * lam / 40.0 if lam < 3.82 else 0.5 * lam / 115.0
        m = np.abs(w_um - lam) <= hw
        fnu_ch[k] = np.mean(fnu_raw[m]) if m.any() else np.interp(lam, w_um, fnu_raw)

    # Anchor scale to observed neighbor photometry (J, H, UKIRT K, CatWISE W1, W2, plus PS1 z/y)
    p = static_meta["neighbor_16as_se"]["photometry_static"]
    obs_pts = [
        (0.752, 3631e3 * 10 ** (-0.4 * p["i_ps1"]), 0.03),
        (0.866, 3631e3 * 10 ** (-0.4 * p["z_ps1"]), 0.03),
        (0.962, 3631e3 * 10 ** (-0.4 * p["y_ps1"]), 0.03),
        (1.235, ZP_MJY["J"] * 10 ** (-0.4 * p["J"]), 0.09),
        (1.662, ZP_MJY["H"] * 10 ** (-0.4 * p["H"]), 0.10),
        (2.159, ZP_MJY["Ks"] * 10 ** (-0.4 * p["K_ukirt"]), 0.05),
        (3.353, ZP_MJY["W1"] * 10 ** (-0.4 * p["W1_catwise"]), 0.04),
        (4.603, ZP_MJY["W2"] * 10 ** (-0.4 * p["W2_catwise"]), 0.08),
    ]
    ratios = []
    weights = []
    for lam, f_obs, rel_err in obs_pts:
        f_mod = float(np.interp(lam, wave, fnu_ch))
        ratios.append(math.log(f_obs / f_mod))
        weights.append(1.0 / (rel_err ** 2))
    scale = math.exp(float(np.average(ratios, weights=weights)))
    f_nbr = fnu_ch * scale

    # Check empirical residual scatter of neighbor photometry around 4500 K model -> adopt conservative 12% frac uncertainty
    obs_mod = [float(np.interp(lam, wave, f_nbr)) for lam, _, _ in obs_pts]
    obs_val = [f_obs for _, f_obs, _ in obs_pts]
    rel_res = np.abs(np.array(obs_val) - np.array(obs_mod)) / np.array(obs_mod)
    frac_unc = max(0.12, float(np.median(rel_res)) * 1.5)
    f_nbr_sig = f_nbr * frac_unc
    return f_nbr, f_nbr_sig


def main():
    os.makedirs("spherex211/results", exist_ok=True)
    cat = pd.read_csv("spherex211/data/control_catalog.csv")
    dat = np.load("spherex211/data/control_subcubes.npz")
    with open("spherex211/data/target_and_neighbor_static.json") as f:
        static_meta = json.load(f)

    imgs = dat["image"]   # (N, 102, 11, 11)
    nhits = dat["nhits"]
    flags = dat["flags"]
    wave = dat["wavelength"].astype(np.float64)
    det = dat["detector"].astype(int)
    nz = len(wave)
    n_stars = len(cat)

    # 1. Fit empirical DR1 All-Sky Cube PSF from bright_m2m3 isolated controls
    m_br = (cat["group"] == "bright_m2m3").values
    psf_info = fit_cube_psf_vs_wavelength(
        imgs[m_br], cat.loc[m_br, "x_sub"].values, cat.loc[m_br, "y_sub"].values, wave
    )
    sigma_smooth = np.array(psf_info["sigma_pix_smooth"], dtype=np.float64)
    print(f"Empirical DR1 cube PSF FWHM: Band1(0.8um)={psf_info['fwhm_arcsec_smooth'][3]:.2f}\", "
          f"Band3(2.1um)={psf_info['fwhm_arcsec_smooth'][45]:.2f}\", "
          f"Band6(4.7um)={psf_info['fwhm_arcsec_smooth'][95]:.2f}\"")
    for r in ["1.0", "1.5", "2.0"]:
        ee = np.nanmedian(psf_info["encircled_energy"][r])
        lk = np.nanmedian(psf_info["neighbor_leakage_15p24as_direct"][r])
        print(f"  r_ap={r} pix: median EncircledEnergy={ee:.4f}, direct 15.24\" neighbor leakage={lk:.4f}")

    # 2. Extract spectra for ALL controls with multiple apertures + PSF-weighted forced photometry
    methods = ["ap_1p25", "ap_1p50", "ap_2p00", "ap_2p50", "psf_1src"]
    spec_dict = {m: np.full((n_stars, nz), np.nan) for m in methods}
    err_dict = {m: np.full((n_stars, nz), np.nan) for m in methods}

    for i in range(n_stars):
        xc = float(cat.loc[i, "x_sub"])
        yc = float(cat.loc[i, "y_sub"])
        pa_sr = float(cat.loc[i, "pix_area_sr"])
        for r_ap, key in [(1.25, "ap_1p25"), (1.50, "ap_1p50"), (2.00, "ap_2p00"), (2.50, "ap_2p50")]:
            fl, fe, _ = extract_aperture_spectrum(imgs[i], xc, yc, pa_sr, r_ap=r_ap)
            spec_dict[key][i] = fl
            err_dict[key][i] = fe
        fl_p, fe_p = extract_psf_forced_spectrum(imgs[i], xc, yc, pa_sr, sigma_smooth)
        spec_dict["psf_1src"][i] = fl_p
        err_dict["psf_1src"][i] = fe_p

    # 3. Cross-calibrate against 2MASS (J, H, Ks) & AllWISE (W1, W2) for each extraction method
    cal_summary = {}
    for m_name in methods:
        cal_summary[m_name] = {}
        for grp in ["bright_m2m3", "matched_low_ecl", "matched_high_ecl"]:
            idx_g = np.where((cat["group"] == grp).values)[0]
            cal_summary[m_name][grp] = {}
            for band, col in [("J", "j_m"), ("H", "h_m"), ("Ks", "k_m"), ("W1", "w1mpro"), ("W2", "w2mpro")]:
                ratios = []
                for i in idx_g:
                    bb = synth_broadband_from_spherex(wave, spec_dict[m_name][i])
                    f_cat = ZP_MJY[band] * (10.0 ** (-0.4 * float(cat.loc[i, col])))
                    if np.isfinite(bb[band]) and bb[band] > 0 and f_cat > 0:
                        ratios.append(bb[band] / f_cat)
                ratios = np.array(ratios)
                med = float(np.median(ratios))
                mad = 1.4826 * float(np.median(np.abs(ratios - med)))
                cal_summary[m_name][grp][band] = {"n": int(len(ratios)), "med_ratio": round(med, 4), "mad_frac": round(mad / med, 4)}

    print("\n=== 2MASS/WISE Cross-Calibration (med ratio / frac MAD) on matched_low_ecl ===")
    for m_name in methods:
        line = f"  {m_name:10s}: "
        for b in ["J", "H", "Ks", "W1", "W2"]:
            d = cal_summary[m_name]["matched_low_ecl"][b]
            line += f"{b}={d['med_ratio']:.3f}({100*d['mad_frac']:.1f}%) "
        print(line)
    print("=== Same on bright_m2m3 (calibration + binning floor!) ===")
    for m_name in methods:
        line = f"  {m_name:10s}: "
        for b in ["J", "H", "Ks", "W1", "W2"]:
            d = cal_summary[m_name]["bright_m2m3"][b]
            line += f"{b}={d['med_ratio']:.3f}({100*d['mad_frac']:.1f}%) "
        print(line)

    # 4. Identify empirical bad/airglow channels strictly from control stars!
    # Check active channels >= 0.90 um (incremental over LAMOST 0.38-0.89 um)
    m_low = (cat["group"] == "matched_low_ecl").values
    m_high = (cat["group"] == "matched_high_ecl").values
    active_base = np.ones(nz, dtype=bool)
    active_base[list(BLANK_PLANES)] = False

    # Compute Ks-normalized and 5-band-projected incremental residuals for ap_2p00 and psf_1src
    method_inc_stats = {}
    for m_name in ["ap_1p50", "ap_2p00", "psf_1src"]:
        # First compute incremental residuals across all active channels
        res_mat = np.array([compute_incremental_residual(wave, spec_dict[m_name][i], active_base) for i in range(n_stars)])
        # Per-channel empirical scatter (robust MAD) across groups
        med_low = np.nanmedian(res_mat[m_low], axis=0)
        mad_low = 1.4826 * np.nanmedian(np.abs(res_mat[m_low] - med_low), axis=0)
        med_br = np.nanmedian(res_mat[m_br], axis=0)
        mad_br = 1.4826 * np.nanmedian(np.abs(res_mat[m_br] - med_br), axis=0)
        med_hi = np.nanmedian(res_mat[m_high], axis=0)
        mad_hi = 1.4826 * np.nanmedian(np.abs(res_mat[m_high] - med_hi), axis=0)
        # Sky-noise fractional error median across matched_low_ecl
        sky_frac_low = np.nanmedian(err_dict[m_name][m_low] / np.maximum(spec_dict[m_name][m_low], 1e-6), axis=0)
        # Coverage fraction (finite)
        fin_frac_low = np.isfinite(res_mat[m_low]).mean(axis=0)
        method_inc_stats[m_name] = {
            "res_mat": res_mat,
            "med_low": med_low, "mad_low": mad_low,
            "med_br": med_br, "mad_br": mad_br,
            "med_hi": med_hi, "mad_hi": mad_hi,
            "sky_frac_low": sky_frac_low,
            "fin_frac_low": fin_frac_low,
        }
        print(f"\n=== Incremental Residual Scatter ({m_name}) by SPHEREx Detector Band ===")
        for b_id in range(1, 7):
            bm = (det == b_id) & active_base & (wave >= 0.90)
            if bm.sum() == 0:
                continue
            print(
                f"  Band {b_id} ({wave[bm].min():.2f}-{wave[bm].max():.2f} um, {bm.sum():2d} ch): "
                f"bright={100*np.nanmedian(mad_br[bm]):4.2f}%, "
                f"high_ecl={100*np.nanmedian(mad_hi[bm]):4.2f}%, "
                f"low_ecl={100*np.nanmedian(mad_low[bm]):4.2f}%, "
                f"sky_err_low={100*np.nanmedian(sky_frac_low[bm]):4.2f}%"
            )

    # 5. Neighbor Contamination Stress Test at 15.24" (1.183 cube pixels) on REAL matched_low_ecl Controls!
    f_nbr_mjy, f_nbr_sig_mjy = predict_neighbor_sed_mjy(wave, static_meta)
    # Expected target flux density at 2MASS/WISE for reference
    t_p = static_meta["target"]["photometry_static"]
    f_tgt_ks = ZP_MJY["Ks"] * 10 ** (-0.4 * t_p["Ks"])
    print(f"\n15.24\" SE neighbor predicted flux ratio vs target: "
          f"0.80um={100*np.interp(0.80, wave, f_nbr_mjy)/(3631e3*10**(-0.4*t_p['i_ps1'])):.2f}%, "
          f"1.24um={100*np.interp(1.235, wave, f_nbr_mjy)/(ZP_MJY['J']*10**(-0.4*t_p['J'])):.2f}%, "
          f"2.16um={100*np.interp(2.159, wave, f_nbr_mjy)/f_tgt_ks:.2f}%, "
          f"3.35um={100*np.interp(3.353, wave, f_nbr_mjy)/(ZP_MJY['W1']*10**(-0.4*t_p['W1'])):.2f}%, "
          f"4.60um={100*np.interp(4.603, wave, f_nbr_mjy)/(ZP_MJY['W2']*10**(-0.4*t_p['W2'])):.2f}%")

    # Inject a realistic 15.24" (1.183 pix) K4V neighbor directly into each matched_low_ecl control image!
    # Measure exact recovery error for:
    #   (A) Raw ap_2p00 (NO neighbor correction)
    #   (B) ap_2p00 minus modeled neighbor leakage eta_nbr(lambda)*F_nbr_SED(lambda)
    #   (C) ap_1p50 minus modeled neighbor leakage
    #   (D) 2-source PSF fit with catalog SED prior on F_nbr
    #   (E) 2-source PSF fit free (no prior on F_nbr)
    sep_pix = 15.24 / 12.883
    leak_2p00 = np.array(psf_info["neighbor_leakage_15p24as_direct"]["2.0"], dtype=np.float64)
    leak_1p50 = np.array(psf_info["neighbor_leakage_15p24as_direct"]["1.5"], dtype=np.float64)
    rng = np.random.default_rng(20261213)
    idx_low = np.where(m_low)[0]
    ny, nx = imgs.shape[2], imgs.shape[3]

    deblend_errs = {k: [] for k in ["raw_ap2p00", "sub_ap2p00", "sub_ap1p50", "psf2_prior", "psf2_free"]}
    for i in idx_low:
        xc = float(cat.loc[i, "x_sub"])
        yc = float(cat.loc[i, "y_sub"])
        pa_sr = float(cat.loc[i, "pix_area_sr"])
        mjy_per_pix = pa_sr * 1.0e9
        # Scale neighbor flux proportionally to control's Ks flux vs target Ks flux so contrast matches exact 15.24" neighbor!
        f_ctrl_ks = ZP_MJY["Ks"] * 10 ** (-0.4 * float(cat.loc[i, "k_m"]))
        scale_i = f_ctrl_ks / f_tgt_ks
        # Inject neighbor with realistic +-12% SED perturbation + random PA
        pa_rand = rng.uniform(0, 2 * np.pi)
        xn = xc + sep_pix * math.cos(pa_rand)
        yn = yc + sep_pix * math.sin(pa_rand)
        sed_pert = 1.0 + rng.normal(0.0, 0.12)
        f_inj = f_nbr_mjy * scale_i * sed_pert

        img_blend = imgs[i].copy()
        for z in range(nz):
            if z in BLANK_PLANES:
                continue
            p_n = pixel_integrated_gaussian_2d(ny, nx, xn, yn, float(sigma_smooth[z]), oversamp=7)
            img_blend[z] += (f_inj[z] / mjy_per_pix) * p_n

        # Measure each method vs unblended truth of the SAME star
        f_raw2, _, _ = extract_aperture_spectrum(img_blend, xc, yc, pa_sr, r_ap=2.0)
        f_raw15, _, _ = extract_aperture_spectrum(img_blend, xc, yc, pa_sr, r_ap=1.5)
        f_sub2 = f_raw2 - leak_2p00 * (f_nbr_mjy * scale_i)
        f_sub15 = f_raw15 - leak_1p50 * (f_nbr_mjy * scale_i)
        f_p2_pr, _ = extract_psf_forced_spectrum(
            img_blend, xc, yc, pa_sr, sigma_smooth,
            nbr_xy=(xn, yn),
            nbr_flux_prior_mjy=f_nbr_mjy * scale_i,
            nbr_flux_prior_sig_mjy=f_nbr_sig_mjy * scale_i,
        )
        f_p2_fr, _ = extract_psf_forced_spectrum(img_blend, xc, yc, pa_sr, sigma_smooth, nbr_xy=(xn, yn))

        truth_2 = spec_dict["ap_2p00"][i]
        truth_15 = spec_dict["ap_1p50"][i]
        truth_p = spec_dict["psf_1src"][i]

        deblend_errs["raw_ap2p00"].append((f_raw2 - truth_2) / np.maximum(truth_2, 1e-6))
        deblend_errs["sub_ap2p00"].append((f_sub2 - truth_2) / np.maximum(truth_2, 1e-6))
        deblend_errs["sub_ap1p50"].append((f_sub15 - truth_15) / np.maximum(truth_15, 1e-6))
        deblend_errs["psf2_prior"].append((f_p2_pr - truth_p) / np.maximum(truth_p, 1e-6))
        deblend_errs["psf2_free"].append((f_p2_fr - truth_p) / np.maximum(truth_p, 1e-6))

    print("\n=== 15.24\" Neighbor Injection-Deblending Stress Test (median bias / RMS across 0.90-4.99 um) ===")
    deblend_summary = {}
    m_inc_wl = active_base & (wave >= 0.90)
    for k, arr_list in deblend_errs.items():
        arr = np.array(arr_list)[:, m_inc_wl]
        bias = float(np.nanmedian(arr))
        rms = float(1.4826 * np.nanmedian(np.abs(arr - bias)))
        max_ch_bias = float(np.nanmax(np.abs(np.nanmedian(arr, axis=0))))
        deblend_summary[k] = {"median_bias": round(bias, 5), "mad_rms": round(rms, 5), "max_ch_abs_bias": round(max_ch_bias, 5)}
        print(f"  {k:12s}: bias={100*bias:+6.3f}%, RMS={100*rms:5.3f}%, max_ch_bias={100*max_ch_bias:5.3f}%")

    # 6. Save extracted control spectra and characterization summary
    np.savez_compressed(
        "spherex211/results/control_spectra_and_psf.npz",
        wavelength=wave,
        detector=det,
        subchan=dat["subchan"],
        R=dat["R"],
        sigma_pix_smooth=sigma_smooth,
        leak_15p24as_ap2p00=leak_2p00,
        leak_15p24as_ap1p50=leak_1p50,
        f_nbr_pred_mjy=f_nbr_mjy,
        f_nbr_pred_sig_mjy=f_nbr_sig_mjy,
        **{f"flux_{m}": spec_dict[m] for m in methods},
        **{f"err_{m}": err_dict[m] for m in methods},
    )

    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024.0 * 1024.0)
    summary = {
        "n_controls_total": int(n_stars),
        "group_counts": {k: int(v) for k, v in cat["group"].value_counts().items()},
        "psf": psf_info,
        "cross_calibration": cal_summary,
        "neighbor_deblending_stress_test": deblend_summary,
        "peak_rss_mb": round(rss_mb, 1),
    }
    with open("spherex211/results/step2_control_characterization.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nSaved step2 characterization (peak RSS = {rss_mb:.1f} MB).")


if __name__ == "__main__":
    main()
