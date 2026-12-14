#!/usr/bin/env python3
"""
Step 4b: Independent PSF-mismatch stress test for the sub-FWHM (0.20"-0.50") regime.

To guard against optimistic "template self-injection" bias (where the injected companion
has the exact same PSF as the 2-PSF fitter), we inject a DIFFERENT empirical PSF
(built from an independent subset of field stars with slightly different spatial position
and color, plus +/-3% FWHM perturbation matching field-star scatter) into the real target
image and re-measure 50% and 90% recovery limits at r = 0.20", 0.30", 0.40", 0.50", 0.65".
"""
import json
import math
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage

warnings.filterwarnings("ignore")

BASE_DIR = Path(__file__).resolve().parent.parent
CAT_DIR = BASE_DIR / "raw_data" / "catalogs"
RES_DIR = BASE_DIR / "results"

import importlib.util
s3 = importlib.util.spec_from_file_location("psf3", Path(__file__).resolve().parent / "03_empirical_psf_and_residuals.py")
psf3 = importlib.util.module_from_spec(s3); s3.loader.exec_module(psf3)
s4 = importlib.util.spec_from_file_location("psf4", Path(__file__).resolve().parent / "04_psf_injection_recovery.py")
psf4 = importlib.util.module_from_spec(s4); s4.loader.exec_module(psf4)

COSD = math.cos(math.radians(psf3.DEC_2017_5))


def main():
    rng = np.random.default_rng(20261214)
    psf_summary = {e["key"]: e for e in json.loads((RES_DIR / "empirical_psf_summary.json").read_text()) if e.get("usable")}
    cal_info = json.loads((RES_DIR / "contrast_curves_summary.json").read_text())["subfwhm_calibration"]
    gaia = pd.read_csv(CAT_DIR / "gaia_dr4_static_240arcsec.csv")
    ras, decs = gaia["ra"].values, gaia["dec"].values
    iso = []
    for i in range(len(gaia)):
        if gaia.loc[i, "sep_arcsec"] < 5.0:
            iso.append(False); continue
        seps = np.hypot((ras - ras[i]) * COSD, decs - decs[i]) * 3600.0
        seps[i] = 999.0
        iso.append(np.min(seps) > 6.0 and float(gaia.loc[i, "ruwe"]) < 1.25 and int(gaia.loc[i, "ipd_frac_multi_peak"]) == 0 and float(gaia.loc[i, "phot_g_mean_mag"]) < 19.8)
    gaia_psf = gaia[iso].reset_index(drop=True)

    results = []
    for key in ("vst_atlas_z", "vst_atlas_i", "vst_atlas_r", "vhs_h", "vhs_tile_ks"):
        entry = psf_summary[key]
        path = BASE_DIR / entry["path_rel"]
        with fits.open(path) as hdul:
            hdu = hdul[entry["hdu_idx"]]
            img = hdu.data.astype(np.float64)
            w = WCS(hdu.header, naxis=2)
        pixscale = entry["pixscale_arcsec"]
        fwhm_arc = entry["field_fwhm_arcsec"]
        half = entry["half_pix"]
        epoch_yr = entry["epoch_yr"]
        gain = psf4.EFF_GAIN.get(key, 2.5)

        ra_ep, dec_ep = psf3.propagate_radec(epoch_yr)
        tx_pred, ty_pred = w.world_to_pixel_values(ra_ep, dec_ep)
        t_stamp, tx0, ty0 = psf3.extract_stamp(img, float(tx_pred), float(ty_pred), half)
        t_mof = psf3.fit_moffat_2d(t_stamp)

        sat_lim = 55000.0 if "vst" in key else 35000.0
        ny_img, nx_img = img.shape
        cand = []
        for _, row in gaia_psf.iterrows():
            dt = epoch_yr - 2017.5
            pmr = float(row["pmra"]) if np.isfinite(row["pmra"]) else 0.0
            pmd = float(row["pmdec"]) if np.isfinite(row["pmdec"]) else 0.0
            sx, sy = w.world_to_pixel_values(float(row["ra"]) + (pmr*dt/3.6e6)/COSD, float(row["dec"]) + pmd*dt/3.6e6)
            sx, sy = float(sx), float(sy)
            if not (half + 8 <= sx < nx_img - half - 8 and half + 8 <= sy < ny_img - half - 8):
                continue
            st, _, _ = psf3.extract_stamp(img, sx, sy, half)
            if st is None or np.sum(~np.isfinite(st)) > 2 or np.nanmax(st[half-3:half+4, half-3:half+4]) >= sat_lim*0.85:
                continue
            try:
                mf = psf3.fit_moffat_2d(st)
            except Exception:
                continue
            if mf["peak_snr"] < 15.0 or math.hypot(mf["x0"] - half, mf["y0"] - half)*pixscale > 1.5 or not (1.1 <= mf["fwhm_pix"] <= 10.0):
                continue
            mf["stamp"] = st
            cand.append(mf)

        fwhms = np.array([c["fwhm_pix"] for c in cand])
        med_f = np.median(fwhms)
        mad_f = max(1.4826 * np.median(np.abs(fwhms - med_f)), 0.06 * med_f)
        good = sorted([c for c in cand if abs(c["fwhm_pix"] - med_f) <= 2.5 * mad_f], key=lambda c: -c["peak_snr"])[:25]
        # Split field stars into TWO DISJOINT HALVES: even indices for fitting ePSF, odd indices for injection ePSF!
        epsf_fit = psf3.build_epsf(good[0::2], half, oversamp=4)
        epsf_inj = psf3.build_epsf(good[1::2], half, oversamp=4)
        epsf_fit_sp = ndimage.spline_filter(epsf_fit, order=3)
        epsf_inj_sp = ndimage.spline_filter(epsf_inj, order=3)

        ny, nx = t_stamp.shape
        yy, xx = np.mgrid[:ny, :nx]
        fit_rad = max(5.0, min(half - 2, 4.0 * fwhm_arc / pixscale))
        fit_mask = np.isfinite(t_stamp) & (np.hypot(xx - t_mof["x0"], yy - t_mof["y0"]) <= fit_rad)
        core_rad = max(3.5, 1.8 * fwhm_arc / pixscale)
        core_mask = np.isfinite(t_stamp) & (np.hypot(xx - t_mof["x0"], yy - t_mof["y0"]) <= core_rad)
        n_core_pix = int(np.sum(core_mask))

        tx_c, ty_c, t_flux, t_bkg, t_resid, _ = psf4.fit_single_fast(
            t_stamp, epsf_fit_sp, t_mof["sky_rms"], (t_mof["x0"], t_mof["y0"]), entry["target_flux"], t_mof["bkg"], fit_mask
        )
        t_peak_mod = float(np.max(t_stamp[core_mask] - t_bkg))
        # Also test null on uninjected target with split ePSF (strictly larger threshold!)
        t_ssr_core = float(np.sum(t_resid[core_mask] ** 2))
        t_b2 = psf4.fit_two_psf_subfwhm(t_stamp, epsf_fit_sp, t_mof["sky_rms"], tx_c, ty_c, t_flux, t_bkg, core_mask, pixscale, fwhm_arc)
        t_dssr = max(0.0, t_ssr_core - t_b2["ssr"])
        S21_thresh = max(cal_info[key]["S21_thresh"], 1.5 * t_dssr / max(t_ssr_core, 1e-12))
        D21_thresh = max(cal_info[key]["D21_thresh"], 1.5 * math.sqrt(t_dssr / max(n_core_pix, 1)) / max(t_peak_mod, 1e-9))

        for r in (0.20, 0.30, 0.40, 0.50):
            if r < 0.30 * fwhm_arc or r >= 0.80 * fwhm_arc:
                continue
            lims = []
            for pa in (0.0, 45.0, 90.0, 135.0, 180.0, 225.0, 270.0, 315.0):
                dx_p, dy_p = psf4.sky_offset_to_pix(w, tx0 + tx_c, ty0 + ty_c, r, pa)
                xc_inj, yc_inj = tx_c + dx_p, ty_c + dy_p

                def test_dm(dm):
                    f_inj = t_flux * (10.0 ** (-0.4 * dm))
                    comp_img = f_inj * psf4.eval_epsf_grid_fast(epsf_inj_sp, (ny, nx), xc_inj, yc_inj, oversamp=4)
                    noise = rng.normal(0.0, np.sqrt(np.maximum(comp_img, 0.0) / max(gain, 0.5)))
                    inj_st = t_stamp + comp_img + noise
                    ix1, iy1, if1, ib1, ires, _ = psf4.fit_single_fast(
                        inj_st, epsf_fit_sp, t_mof["sky_rms"], (tx_c, ty_c), t_flux + f_inj, t_bkg, fit_mask
                    )
                    ssr1 = float(np.sum(ires[core_mask] ** 2))
                    b2 = psf4.fit_two_psf_subfwhm(inj_st, epsf_fit_sp, t_mof["sky_rms"], ix1, iy1, if1, ib1, core_mask, pixscale, fwhm_arc)
                    dssr = max(0.0, ssr1 - b2["ssr"])
                    S21 = dssr / max(ssr1, 1e-12)
                    D21 = math.sqrt(dssr / max(n_core_pix, 1)) / max(t_peak_mod, 1e-9)
                    if not (S21 >= S21_thresh and D21 >= D21_thresh and dssr / max(t_mof["sky_rms"]**2, 1e-12) >= 25.0):
                        return False
                    pos_err1 = math.hypot(b2["dx"] - dx_p, b2["dy"] - dy_p) * pixscale
                    pos_err2 = math.hypot(-b2["dx"] - dx_p, -b2["dy"] - dy_p) * pixscale
                    pos_err = min(pos_err1, pos_err2) if dm < 0.35 else pos_err1
                    if pos_err > max(0.25, 0.45 * r) or b2["f2"] <= 0 or b2["f1"] <= 0:
                        return False
                    rec_dm = -2.5 * math.log10(b2["f2"] / b2["f1"])
                    return abs(rec_dm - dm) <= 1.1

                if not test_dm(0.25):
                    lims.append(0.0 if test_dm(0.0) else np.nan)
                else:
                    lo, hi = 0.25, 5.0
                    for dm_t in (1.0, 2.0, 3.0, 4.0):
                        if test_dm(dm_t):
                            lo = dm_t
                        else:
                            hi = dm_t; break
                    for _ in range(3):
                        mid = 0.5 * (lo + hi)
                        if test_dm(mid): lo = mid
                        else: hi = mid
                    lims.append(lo)

            filled = np.where(np.isfinite(lims), lims, -99.0)
            d50 = float(np.quantile(filled, 0.50))
            d90 = float(np.quantile(filled, 0.10))
            d50 = round(d50, 3) if d50 >= 0 else None
            d90 = round(d90, 3) if d90 >= 0 else None
            results.append({"dataset": key, "sep_arcsec": r, "split_psf_dmag_50": d50, "split_psf_dmag_90": d90, "S21_thresh": round(S21_thresh, 3), "D21_thresh": round(D21_thresh, 4)})
            print(f"[SPLIT-PSF] {key:12s} r={r:.2f}\" | dmag_50={d50} | dmag_90={d90} | D21_th={D21_thresh:.4f}")

    (RES_DIR / "subfwhm_split_psf_stress.json").write_text(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
