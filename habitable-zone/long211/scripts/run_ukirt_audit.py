#!/usr/bin/env python3
"""Quantitative feasibility & forensic astrometric audit of the ExoFOP UKIRT WFCAM K cutout.

Demonstrates quantitatively why 211904757I-kc20160122.fits (2016-01-22, 90.8"x90.8")
cannot support a calibrated independent astrometric epoch prediction test tied to Gaia DR4.
"""

from __future__ import annotations

import json
import math
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter
from scipy.optimize import curve_fit

sys.path.insert(0, str(Path(__file__).resolve().parent))
from astrom_core import (
    TARGET_SID,
    propagate_gaia_cov_2x2,
    propagate_gaia_dr4,
    sha256_file,
    timing_and_geometry,
    verify_protocol_lock,
)

warnings.filterwarnings("ignore")

ROOT = Path("long211")
RES_DIR = ROOT / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)


def fit_moffat_ukirt(img: np.ndarray, x0: float, y0: float, half: int = 12, gain: float = 4.5):
    ny, nx = img.shape
    ix, iy = int(round(x0)), int(round(y0))
    h = min(half, ix, iy, nx - 1 - ix, ny - 1 - iy)
    if h < 4:
        return None
    patch = img[iy - h : iy + h + 1, ix - h : ix + h + 1].copy()
    grid = np.arange(-h, h + 1)
    yy, xx = np.meshgrid(grid, grid, indexing="ij")
    rr = np.hypot(xx, yy)
    bg = float(np.median(patch[rr >= max(h - 2, 3)]))
    bg_rms = max(float(1.4826 * np.median(np.abs(patch[rr >= max(h - 2, 3)] - bg))), 1.0)
    sub = patch - bg
    amp0 = float(max(sub[h, h], 20.0))
    sig_p = np.sqrt(bg_rms ** 2 + np.maximum(sub, 0.0) / gain)

    def m2d(c, amp, xc, yc, ax, ay, th, beta, b0):
        x, y = c
        ct, st = np.cos(th), np.sin(th)
        xr = (x - xc) * ct + (y - yc) * st
        yr = -(x - xc) * st + (y - yc) * ct
        return b0 + amp * (1.0 + (xr / ax) ** 2 + (yr / ay) ** 2) ** (-beta)

    m = rr <= min(h, 9)
    p0 = [amp0, 0.0, 0.0, 2.5, 2.5, 0.5, 4.5, bg]
    bnds = ([0, -3.5, -3.5, 0.5, 0.5, -np.pi, 1.2, -1e4], [1e6, 3.5, 3.5, 10, 10, np.pi, 20.0, 1e5])
    popt, pcov = curve_fit(m2d, (xx[m], yy[m]), patch[m], p0=p0, sigma=sig_p[m], absolute_sigma=True, bounds=bnds, maxfev=8000)
    sf = 2.0 * math.sqrt(2.0 ** (1.0 / float(popt[6])) - 1.0)
    return {
        "x": ix + float(popt[1]),
        "y": iy + float(popt[2]),
        "err_x_pix": float(np.sqrt(max(pcov[1, 1], 0.0))),
        "err_y_pix": float(np.sqrt(max(pcov[2, 2], 0.0))),
        "fwhm_pix": float(sf * math.sqrt(popt[3] * popt[4])),
        "amp": float(popt[0]),
        "bg": float(popt[7]),
        "bg_rms": bg_rms,
        "half_used": int(h),
        "dist_to_edge_pix": float(min(ix + popt[1], iy + popt[2], nx - 1 - (ix + popt[1]), ny - 1 - (iy + popt[2]))),
    }


def main():
    lock = verify_protocol_lock(ROOT)
    uk_p = Path("image211/data/exofop_ukirt/211904757I-kc20160122.fits")
    uk_sha = sha256_file(uk_p)

    with fits.open(uk_p, memmap=False) as hdul:
        h0 = hdul[0].header
        h1 = hdul[1].header
        img = hdul[1].data.astype(float)

    ny, nx = img.shape
    gaia = pd.read_parquet(ROOT / "data/gaia_dr4_field_30arcmin.parquet")
    trow = gaia[gaia["source_id"] == TARGET_SID].iloc[0]
    ra0, dec0 = float(trow["ra"]), float(trow["dec"])

    mjd_start = float(h0["MJD-OBS"])
    exptime = float(h0["EXP_TIME"])
    geom = timing_and_geometry(mjd_start, exptime, ra0, dec0)

    # Check corrupted header WCS at target pixel (231.43, 228.79)
    w_hdr = WCS(h1)
    ra_hdr, dec_hdr = w_hdr.wcs_pix2world(231.43, 228.79, 0)
    xi_all, eta_all, pf_ra, pf_dec, dt_yr = propagate_gaia_dr4(gaia, geom["mjd_mid_utc"], ra0, dec0)
    t_idx = int(np.where(gaia["source_id"] == TARGET_SID)[0][0])
    ra_t16 = ra0 + (xi_all[t_idx] / 3.6e6) / math.cos(math.radians(dec0))
    dec_t16 = dec0 + (eta_all[t_idx] / 3.6e6)
    wcs_err_ra_as = (float(ra_hdr) - ra_t16) * math.cos(math.radians(dec_t16)) * 3600.0
    wcs_err_dec_as = (float(dec_hdr) - dec_t16) * 3600.0
    wcs_err_tot_as = math.hypot(wcs_err_ra_as, wcs_err_dec_as)

    # Header linear CD matrix (mas/pix)
    cd_mas = 3.6e6 * np.array([[float(h1["CD1_1"]), float(h1["CD1_2"])], [float(h1["CD2_1"]), float(h1["CD2_2"])]])
    cd_scale_x = math.hypot(cd_mas[0, 0], cd_mas[1, 0]) / 1000.0
    cd_scale_y = math.hypot(cd_mas[0, 1], cd_mas[1, 1]) / 1000.0

    # Locate all Gaia DR4 stars inside 450x450 cutout (using approximate local tangent mapping)
    dxi_as = (xi_all - xi_all[t_idx]) / 1000.0
    deta_as = (eta_all - eta_all[t_idx]) / 1000.0
    ux_approx = 231.43 - deta_as / 0.20184
    uy_approx = 228.79 + dxi_as / 0.20152
    in_cut = (ux_approx >= 0) & (ux_approx < nx) & (uy_approx >= 0) & (uy_approx < ny)
    sub = gaia[in_cut].copy()
    sub["xi_gaia"] = xi_all[in_cut]
    sub["eta_gaia"] = eta_all[in_cut]
    sub["pf_ra"] = pf_ra[in_cut]
    sub["pf_dec"] = pf_dec[in_cut]
    sub["ux0"] = ux_approx[in_cut]
    sub["uy0"] = uy_approx[in_cut]

    uk_sky = float(np.median(img))
    uk_sm = gaussian_filter(img - uk_sky, sigma=1.5)
    uk_sm_sig = float(1.4826 * np.median(np.abs(uk_sm)))

    stars_info = {}
    for _, r in sub.iterrows():
        sid = int(r["source_id"])
        ix0, iy0 = int(round(r["ux0"])), int(round(r["uy0"]))
        patch_s = uk_sm[max(0, iy0 - 5) : min(ny, iy0 + 6), max(0, ix0 - 5) : min(nx, ix0 + 6)]
        det_snr = float(np.nanmax(patch_s) / uk_sm_sig)
        mf = fit_moffat_ukirt(img, float(r["ux0"]), float(r["uy0"]), half=12)
        gcov = propagate_gaia_cov_2x2(r, dt_yr, float(r["pf_ra"]), float(r["pf_dec"])) if np.isfinite(r["pmra_error"]) else np.full((2, 2), np.nan)
        stars_info[sid] = {
            "source_id": sid,
            "is_target": sid == TARGET_SID,
            "phot_g_mean_mag": float(r["phot_g_mean_mag"]),
            "bp_rp": float(r["bp_rp"]) if np.isfinite(r["bp_rp"]) else None,
            "parallax": float(r["parallax"]) if np.isfinite(r["parallax"]) else None,
            "ruwe": float(r["ruwe"]) if np.isfinite(r["ruwe"]) else None,
            "det_snr_smooth": det_snr,
            "gaia_xi_mas": float(r["xi_gaia"]),
            "gaia_eta_mas": float(r["eta_gaia"]),
            "gaia_sig_mas": [math.sqrt(gcov[0, 0]), math.sqrt(gcov[1, 1])] if np.all(np.isfinite(gcov)) else None,
            "moffat": mf,
        }

    # Diagnostic 1: Pairwise vector between the 2 bright non-target stars (NE vs SE) vs Gaia DR4
    sid_ne = 660995917827555584
    sid_se = 660995879171405952
    sid_faint = 660995673013644416
    s_ne, s_se, s_f, s_t = stars_info[sid_ne], stars_info[sid_se], stars_info[sid_faint], stars_info[TARGET_SID]

    dpix_nese = np.array([s_ne["moffat"]["x"] - s_se["moffat"]["x"], s_ne["moffat"]["y"] - s_se["moffat"]["y"]])
    dsky_nese_hdr = cd_mas @ dpix_nese
    dsky_nese_gaia = np.array([s_ne["gaia_xi_mas"] - s_se["gaia_xi_mas"], s_ne["gaia_eta_mas"] - s_se["gaia_eta_mas"]])
    sep_hdr_mas = float(np.linalg.norm(dsky_nese_hdr))
    sep_gaia_mas = float(np.linalg.norm(dsky_nese_gaia))
    scale_ratio_nese = sep_gaia_mas / sep_hdr_mas

    # Diagnostic 2: Uncalibrated 3-non-target-star affine transfer (0 dof! 1 edge-clipped + 1 G=20.9 SNR=10.6!)
    A_pix = np.array([
        [s_ne["moffat"]["x"], s_ne["moffat"]["y"], 1.0],
        [s_se["moffat"]["x"], s_se["moffat"]["y"], 1.0],
        [s_f["moffat"]["x"], s_f["moffat"]["y"], 1.0],
    ])
    y_xi = np.array([s_ne["gaia_xi_mas"], s_se["gaia_xi_mas"], s_f["gaia_xi_mas"]])
    y_eta = np.array([s_ne["gaia_eta_mas"], s_se["gaia_eta_mas"], s_f["gaia_eta_mas"]])
    b_xi = np.linalg.solve(A_pix, y_xi)
    b_eta = np.linalg.solve(A_pix, y_eta)
    t_vec = np.array([s_t["moffat"]["x"], s_t["moffat"]["y"], 1.0])
    aff_pred = np.array([float(t_vec @ b_xi), float(t_vec @ b_eta)])
    aff_res = aff_pred - np.array([s_t["gaia_xi_mas"], s_t["gaia_eta_mas"]])
    # Propagate centroid + Gaia error of the 3 reference stars to target in this 0-dof affine fit
    w_t = np.linalg.solve(A_pix.T, t_vec)  # barycentric weights of NE, SE, faint at target!
    sig_3ref_xi = math.sqrt(sum(
        (w_t[k] ** 2) * ((st["moffat"]["err_y_pix"] * 201.7) ** 2 + st["gaia_sig_mas"][0] ** 2)
        for k, st in enumerate([s_ne, s_se, s_f])
    ))
    sig_3ref_eta = math.sqrt(sum(
        (w_t[k] ** 2) * ((st["moffat"]["err_x_pix"] * 201.7) ** 2 + st["gaia_sig_mas"][1] ** 2)
        for k, st in enumerate([s_ne, s_se, s_f])
    ))

    # Diagnostic 3: Shift-only transfer using ONLY header linear CD matrix anchored to SE star (16.2" away) vs NE star (52.4" away)
    # Demonstrates raw ZPN radial scale error (~0.56%) across 16"-52" when CRPIX is corrupted!
    shift_from_se = (
        np.array([s_se["gaia_xi_mas"], s_se["gaia_eta_mas"]])
        + cd_mas @ np.array([s_t["moffat"]["x"] - s_se["moffat"]["x"], s_t["moffat"]["y"] - s_se["moffat"]["y"]])
        - np.array([s_t["gaia_xi_mas"], s_t["gaia_eta_mas"]])
    )
    shift_from_ne = (
        np.array([s_ne["gaia_xi_mas"], s_ne["gaia_eta_mas"]])
        + cd_mas @ np.array([s_t["moffat"]["x"] - s_ne["moffat"]["x"], s_t["moffat"]["y"] - s_ne["moffat"]["y"]])
        - np.array([s_t["gaia_xi_mas"], s_t["gaia_eta_mas"]])
    )
    # 2-star similarity transform (4 params from 2 stars = 0 dof! using NE + SE only)
    dp_t_se = np.array([s_t["moffat"]["x"] - s_se["moffat"]["x"], s_t["moffat"]["y"] - s_se["moffat"]["y"]])
    z_nese_pix = complex(dpix_nese[0], dpix_nese[1])
    z_nese_sky = complex(dsky_nese_gaia[0], dsky_nese_gaia[1])
    # Note orientation flip (North=-X, East=+Y -> det < 0): conjugate pixel vector!
    # Map (x, y) -> (y, -x) first so it's right-handed!
    z_nese_rh = complex(dpix_nese[1], -dpix_nese[0])
    z_t_rh = complex(dp_t_se[1], -dp_t_se[0])
    z_pred = complex(s_se["gaia_xi_mas"], s_se["gaia_eta_mas"]) + (z_nese_sky / z_nese_rh) * z_t_rh
    sim2_res = np.array([z_pred.real - s_t["gaia_xi_mas"], z_pred.imag - s_t["gaia_eta_mas"]])

    audit = {
        "protocol_sha256": lock["protocol_sha256"],
        "file": "image211/data/exofop_ukirt/211904757I-kc20160122.fits",
        "sha256": uk_sha,
        "shape_pix": [ny, nx],
        "fov_arcsec": [ny * 0.20168, nx * 0.20168],
        "timing_geometry": geom,
        "wcs_audit": {
            "ctype": [str(h1["CTYPE1"]), str(h1["CTYPE2"])],
            "pv2_3": float(h1["PV2_3"]),
            "crpix": [float(h1["CRPIX1"]), float(h1["CRPIX2"])],
            "crval": [float(h1["CRVAL1"]), float(h1["CRVAL2"])],
            "header_cd_scale_arcsec_pix": [cd_scale_x, cd_scale_y],
            "wcs_error_at_target_arcsec": [wcs_err_ra_as, wcs_err_dec_as, wcs_err_tot_as],
            "wsa_public_parent_available": False,
            "wsa_note": "WSA public releases end at UKIDSS DR8 (2010); 2016 UKIRT PI K2 follow-up U/15B/NA04 parent tile w20160122_02084_sf_st.fit is not publicly served on WSA or CADC.",
        },
        "gaia_dr4_inventory_in_cutout": {
            "n_total_including_target": len(stars_info),
            "n_non_target": len(stars_info) - 1,
            "stars": list(stars_info.values()),
        },
        "uncalibrated_diagnostics": {
            "pairwise_ne_se_sep_hdr_mas": sep_hdr_mas,
            "pairwise_ne_se_sep_gaia_mas": sep_gaia_mas,
            "pairwise_ne_se_scale_deficit_mas": sep_gaia_mas - sep_hdr_mas,
            "pairwise_ne_se_scale_ratio_gaia_over_hdr": scale_ratio_nese,
            "shift_only_from_se_hdr_cd_res_mas": shift_from_se.tolist(),
            "shift_only_from_ne_hdr_cd_res_mas": shift_from_ne.tolist(),
            "similarity_2star_ne_se_0dof_res_mas": sim2_res.tolist(),
            "affine_3star_0dof_res_mas": aff_res.tolist(),
            "affine_3star_barycentric_weights": w_t.tolist(),
            "affine_3star_formal_err_only_mas": [sig_3ref_xi, sig_3ref_eta],
        },
        "verdict": {
            "supports_calibrated_independent_test": False,
            "reasons": [
                "Corrupted CRPIX WCS offset by 296.05 arcsec invalidates header absolute astrometry and ZPN (PV2_3=-60) distortion center.",
                "Only 3 non-target Gaia DR4 stars exist inside the 90.8\"x90.8\" cutout: NE star (G=14.48) sits 6.8 pix from the top edge, SE star is G=17.82, and the 3rd star is G=20.90 (SNR=10.6, BP-RP=NaN, noisy Gaia PM).",
                "Zero degrees of freedom remain for an independent 6-parameter affine solution (or 4-parameter similarity solution from the 2 bright stars), leaving zero LOO controls, zero empirical error floor calibration, zero distortion/chromatic modeling, and zero color-matched controls.",
                "Epoch 2016.0574 (dt=-1.443 yr from J2017.5) lies directly inside Gaia DR4's 2014.90-2019.93 epoch astrometry span, yielding negligible long-baseline lever arm even if a wide calibrated frame existed.",
            ],
        },
    }

    (RES_DIR / "ukirt_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print("=== UKIRT EXOFOP CUTOUT ASTROMETRIC FEASIBILITY AUDIT ===")
    print(f"  Epoch: {geom['epoch_jyr_tcb']:.5f} TCB (dt={geom['dt_yr_from_2017_5']:+.4f} yr from J2017.5)")
    print(f"  Header WCS error at target: ({wcs_err_ra_as:+.2f}\", {wcs_err_dec_as:+.2f}\") = {wcs_err_tot_as:.2f}\"")
    print(f"  Non-target Gaia DR4 stars in cutout: {len(stars_info)-1}")
    for st in stars_info.values():
        if st["is_target"]: continue
        mf = st["moffat"]
        print(f"    sid={st['source_id']} G={st['phot_g_mean_mag']:.2f} BP-RP={st['bp_rp']} snr={st['det_snr_smooth']:.1f} "
              f"edge_dist={mf['dist_to_edge_pix']:.1f} pix, mof_err=({mf['err_x_pix']*201.7:.1f},{mf['err_y_pix']*201.7:.1f}) mas, gaia_err={st['gaia_sig_mas']}")
    print(f"  NE-SE pairwise separation: Gaia={sep_gaia_mas:.1f} mas vs HdrCD={sep_hdr_mas:.1f} mas (diff={sep_gaia_mas-sep_hdr_mas:+.1f} mas, +{(scale_ratio_nese-1)*100:.2f}% ZPN distortion)")
    print(f"  Uncalibrated shift-only (HdrCD) from SE (16.2\"): ({shift_from_se[0]:+.1f}, {shift_from_se[1]:+.1f}) mas | from NE (52.4\"): ({shift_from_ne[0]:+.1f}, {shift_from_ne[1]:+.1f}) mas")
    print(f"  Uncalibrated 2-star similarity (NE+SE, 0 dof):    ({sim2_res[0]:+.1f}, {sim2_res[1]:+.1f}) mas")
    print(f"  Uncalibrated 3-star affine (NE+SE+G20.9, 0 dof):  ({aff_res[0]:+.1f}, {aff_res[1]:+.1f}) mas (formal ref-only err=({sig_3ref_xi:.1f}, {sig_3ref_eta:.1f}) mas)")
    print("  VERDICT: Does NOT support a calibrated independent astrometric epoch test.")


if __name__ == "__main__":
    main()
