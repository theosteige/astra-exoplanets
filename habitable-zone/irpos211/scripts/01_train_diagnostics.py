#!/usr/bin/env python3
"""Stage A (Strict Train-Only) Astrometric Diagnostics for UKIRT WFCAM Cam 3.

STRICT BLINDING: Loads ONLY the 14 frozen wfcam211 TRAIN stars (zero Audit stars,
zero Target pixels). Also verifies the integer cutout origin and mod-2 microstep
parity of the target cutout using ONLY the non-target SE/NE field stars inside
211904757I-kc20160122.fits (masking out a 60x60 box around EPIC 211904757).
"""
from __future__ import annotations

import json
import math
import os
import sys
import warnings
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path("irpos211/cache/mpl").resolve()))
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import astropy.units as u
from scipy.optimize import least_squares
from scipy.stats import spearmanr

sys.path.insert(0, str(Path("long211/scripts").resolve()))
sys.path.insert(0, str(Path("wfcam211/scripts").resolve()))
from astrom_core import (
    MAS2RAD,
    TARGET_SID,
    propagate_gaia_cov_2x2,
    propagate_gaia_dr4,
    timing_and_geometry,
)
from wfcam_psf_core import (
    FIT_MASK,
    GAIN_EFF,
    H_SUB,
    PAR_MASKS_FIT,
    RR,
    UU,
    VV,
    eval_hybrid_val_and_grad,
    fit_single_4sub_hybrid,
    fit_star_moffat_4sub,
    moffat_val_and_grad,
    predict_hybrid_psf_at,
    prep_substamp_from_full,
    train_hybrid_psf_model,
)

ROOT = Path("irpos211")
CACHE_DIR = ROOT / "cache"
CACHE_DIR.mkdir(parents=True, exist_ok=True)


def theoretical_dcr_maunakea_K(tan_z: float, pressure_mb: float = 616.752, temp_c: float = 3.2) -> dict:
    """Edlen dry-air DCR across UKIRT WFCAM K band (~2.03 - 2.37 um, eff ~2.18 - 2.22 um)."""
    def n_minus_1(lam_um: float) -> float:
        s2 = 1.0 / (lam_um ** 2)
        std = (8060.51 + 2480990.0 / (132.274 - s2) + 17455.7 / (39.32957 - s2)) * 1e-8
        return std * (pressure_mb / 1013.25) * (288.15 / (temp_c + 273.15))

    # Effective wavelength shift in K band from F/G dwarf (BP-RP~0.9) to M3V (BP-RP~2.4) is ~+20-35 nm
    r_218 = n_minus_1(2.18) * 206265000.0 * tan_z
    r_222 = n_minus_1(2.22) * 206265000.0 * tan_z
    return {
        "tan_z": tan_z,
        "r_2180nm_mas": r_218,
        "r_2220nm_mas": r_222,
        "dcr_40nm_antizenith_mas": r_218 - r_222,
        "slope_per_mag_bprp_mas": (r_218 - r_222) / 1.5,
    }


def fit_single_naive_moffat(sub: np.ndarray, sky_rms: float) -> tuple[float, float, float, float]:
    """Naive single-lattice elliptical Moffat centroid (ignoring 4 microsteps)."""
    w = 1.0 / np.sqrt(sky_rms ** 2 + np.maximum(sub, 0.0) / GAIN_EFF)
    amp0 = float(np.max(sub))

    def rf(p):
        A, x0, y0, ax, ay, th, beta, b = p
        val, _, _ = moffat_val_and_grad(UU[FIT_MASK], VV[FIT_MASK], x0, y0, ax, ay, th, beta)
        return (sub[FIT_MASK] - (b + A * val)) * w[FIT_MASK]

    sol = least_squares(
        rf,
        [amp0, 0.0, 0.0, 2.5, 2.5, 0.0, 3.5, 0.0],
        bounds=([0.1 * amp0, -3.5, -3.5, 0.8, 0.8, -math.pi, 1.3, -20 * sky_rms],
                [3.0 * amp0, 3.5, 3.5, 8.0, 8.0, math.pi, 10.0, 20 * sky_rms]),
        xtol=1e-7, ftol=1e-7, max_nfev=300,
    )
    J = sol.jac
    cov = np.linalg.pinv(J.T @ J)
    return float(sol.x[1]), float(sol.x[2]), math.sqrt(max(cov[1, 1], 0.0)), math.sqrt(max(cov[2, 2], 0.0))


def fit_single_naive_hybrid(sub: np.ndarray, sky_rms: float, psf_params: dict) -> tuple[float, float, float, float]:
    """Naive single-lattice Hybrid v1.1 centroid (ignoring 4 microsteps)."""
    w = 1.0 / np.sqrt(sky_rms ** 2 + np.maximum(sub, 0.0) / GAIN_EFF)
    amp0 = float(np.max(sub))

    def rf(p):
        x0, y0, A, b = p
        pv, _, _ = eval_hybrid_val_and_grad(UU[FIT_MASK], VV[FIT_MASK], x0, y0, psf_params)
        return (sub[FIT_MASK] - (b + A * pv)) * w[FIT_MASK]

    sol = least_squares(
        rf, [0.0, 0.0, amp0, 0.0],
        bounds=([-3.5, -3.5, 0.1 * amp0, -20 * sky_rms], [3.5, 3.5, 3.0 * amp0, 20 * sky_rms]),
        xtol=1e-7, ftol=1e-7, max_nfev=150,
    )
    cov = np.linalg.pinv(sol.jac.T @ sol.jac)
    return float(sol.x[0]), float(sol.x[1]), math.sqrt(max(cov[0, 0], 0.0)), math.sqrt(max(cov[1, 1], 0.0))


def fit_4sub_hybrid_fixed_jit(
    sub: np.ndarray,
    sky_rms: float,
    psf_params: dict,
    px_cut: int,
    py_cut: int,
    px0: int,
    py0: int,
    global_jit: dict[tuple[int, int], tuple[float, float]],
) -> tuple[float, float, float, float]:
    """Fit shared centroid (xc, yc) + 4 sub-lattice amplitudes Ak + shared sky b with FIXED
    learned global full-frame microstep offsets (dx_fp, dy_fp)."""
    w = 1.0 / np.sqrt(sky_rms ** 2 + np.maximum(sub, 0.0) / GAIN_EFF)
    amp0 = float(np.max(sub))

    # Map k=(0..3) in PAR_MASKS_FIT -> full parity fp
    k_to_off = []
    for oy, ox in [(0, 0), (0, 1), (1, 0), (1, 1)]:
        fp = ((px_cut + ox + px0) % 2, (py_cut + oy + py0) % 2)
        k_to_off.append(global_jit[fp])

    def rf(p):
        xc, yc, A0, A1, A2, A3, b = p
        As = [A0, A1, A2, A3]
        out = []
        for k, pm in enumerate(PAR_MASKS_FIT):
            dxk, dyk = k_to_off[k]
            pv, _, _ = eval_hybrid_val_and_grad(UU[pm], VV[pm], xc + dxk, yc + dyk, psf_params)
            out.append((sub[pm] - (b + As[k] * pv)) * w[pm])
        return np.concatenate(out)

    sol = least_squares(
        rf, [0.0, 0.0, amp0, amp0, amp0, amp0, 0.0],
        bounds=([-3.5, -3.5, 0.1 * amp0, 0.1 * amp0, 0.1 * amp0, 0.1 * amp0, -20 * sky_rms],
                [3.5, 3.5, 3.0 * amp0, 3.0 * amp0, 3.0 * amp0, 3.0 * amp0, 20 * sky_rms]),
        xtol=1e-7, ftol=1e-7, max_nfev=150,
    )
    cov = np.linalg.pinv(sol.jac.T @ sol.jac)
    return float(sol.x[0]), float(sol.x[1]), math.sqrt(max(cov[0, 0], 0.0)), math.sqrt(max(cov[1, 1], 0.0))


def fit_4sub_hybrid_with_cov(sub: np.ndarray, sky_rms: float, psf_params: dict):
    """Run wfcam_psf_core.fit_single_4sub_hybrid and also return exact per-sublattice Fisher stds."""
    res = fit_single_4sub_hybrid(sub, sky_rms, psf_params)
    state = res["state"]
    var = sky_rms ** 2 + np.maximum(sub, 0.0) / GAIN_EFF
    inv_sig = 1.0 / np.sqrt(var)
    rows_J = []
    for k, pm in enumerate(PAR_MASKS_FIT):
        xk, yk, Ak = state[3 * k], state[3 * k + 1], state[3 * k + 2]
        uk, vk, wk = UU[pm], VV[pm], inv_sig[pm]
        pv, dpx, dpy = eval_hybrid_val_and_grad(uk, vk, xk, yk, psf_params)
        Jk = np.zeros((len(uk), 13), dtype=float)
        Jk[:, 3 * k] = (Ak * dpx) * wk
        Jk[:, 3 * k + 1] = (Ak * dpy) * wk
        Jk[:, 3 * k + 2] = pv * wk
        Jk[:, 12] = wk
        rows_J.append(Jk)
    J_all = np.vstack(rows_J)
    cov13 = np.linalg.pinv(J_all.T @ J_all)
    # Mean of 4 sub-lattices: linear combination c_x, c_y
    cx = np.zeros(13); cy = np.zeros(13)
    for k in range(4):
        cx[3 * k] = 0.25
        cy[3 * k + 1] = 0.25
    cov_mean = np.array([
        [cx @ cov13 @ cx, cx @ cov13 @ cy],
        [cy @ cov13 @ cx, cy @ cov13 @ cy],
    ], dtype=float)
    return res, cov13, cov_mean


def wcs_pix_to_tan_mas(w_cam3: WCS, x: np.ndarray, y: np.ndarray, rc: np.ndarray, pc: np.ndarray, qc: np.ndarray):
    sc = w_cam3.pixel_to_world(x, y).icrs
    ra_r = np.radians(sc.ra.deg)
    dec_r = np.radians(sc.dec.deg)
    uvec = np.stack([np.cos(dec_r) * np.cos(ra_r), np.cos(dec_r) * np.sin(ra_r), np.sin(dec_r)], axis=1)
    den = uvec @ rc
    xi = (uvec @ pc) / den / MAS2RAD
    eta = (uvec @ qc) / den / MAS2RAD
    return xi, eta


def physical_zpn_predict(params, X, Y, h1_ref, rc, pc, qc):
    """Physical ZPN Cam 3 forward model mapping full-frame detector (X, Y) -> tangent (xi, eta) in mas.
    Parameters:
      p[0..5]: d_crval_ra_mas, d_crval_dec_mas, d_cd11, d_cd12, d_cd21, d_cd22 (scaled)
      p[6]: d_pv2_3
      optional p[7..8]: d_crpix1, d_crpix2 (pix)
      optional p[9]: pv2_5
    Implemented directly in exact Calabretta & Greisen (2002) ZPN spherical projection.
    """
    npar = len(params)
    crpix1 = float(h1_ref["CRPIX1"]) + (params[7] if npar >= 9 else 0.0)
    crpix2 = float(h1_ref["CRPIX2"]) + (params[8] if npar >= 9 else 0.0)
    # 0-based pixel to FITS 1-based: (X + 1 - crpix1)
    dx = (X + 1.0) - crpix1
    dy = (Y + 1.0) - crpix2

    cd11 = float(h1_ref["CD1_1"]) + params[2] * 1e-8
    cd12 = float(h1_ref["CD1_2"]) + params[3] * 1e-8
    cd21 = float(h1_ref["CD2_1"]) + params[4] * 1e-8
    cd22 = float(h1_ref["CD2_2"]) + params[5] * 1e-8

    # Intermediate world coordinates (deg -> rad); in FITS WCS, +x_deg is East, +y_deg is North
    x_deg = cd11 * dx + cd12 * dy
    y_deg = cd21 * dx + cd22 * dy
    r_rad = np.radians(np.hypot(x_deg, y_deg))
    # Calabretta & Greisen (2002) Eq. (14): phi = arg(-y, x) = atan2(x, -y)
    phi = np.arctan2(x_deg, -y_deg)

    pv1 = 1.0
    pv3 = float(h1_ref["PV2_3"]) + params[6]
    pv5 = params[9] if npar >= 10 else 0.0
    gamma = r_rad.copy()
    for _ in range(6):
        f = pv1 * gamma + pv3 * (gamma ** 3) + pv5 * (gamma ** 5) - r_rad
        df = pv1 + 3.0 * pv3 * (gamma ** 2) + 5.0 * pv5 * (gamma ** 4)
        gamma = gamma - f / df
    theta = 0.5 * math.pi - gamma

    # Native (phi, theta) -> celestial (ra, dec) around zenithal pole (crval1, crval2) with phi_p = pi (180 deg)
    # Calabretta & Greisen (2002) Eq. (2):
    #   sin(dec) = sin(theta)*sin(dec0) - cos(theta)*cos(dec0)*cos(phi)
    #   ra = ra0 + atan2(-cos(theta)*sin(phi), sin(theta)*cos(dec0) + cos(theta)*sin(dec0)*cos(phi))
    # Note: at small gamma: x_deg = +r*sin(phi), y_deg = -r*cos(phi) -> d(dec) ~ +y_deg, cos(dec0)*d(ra) ~ -x_deg?
    # Wait: in FITS WCS, CD1_1 < 0 for standard East-left, here CD1_2 > 0 (+Y=East -> +x_deg = +East -> d(ra) > 0)!
    # In C&G Eq. (14), x = R_theta * sin(phi) and y = -R_theta * cos(phi), while spherical Eq. (2) has:
    #   alpha = alpha_p + arg(sin(theta)*cos(delta_p) - cos(theta)*sin(delta_p)*cos(phi - phi_p), -cos(theta)*sin(phi - phi_p))
    # With phi_p = pi: cos(phi - pi) = -cos(phi), sin(phi - pi) = -sin(phi) => -cos(theta)*sin(phi - pi) = +cos(theta)*sin(phi)!
    crval1 = math.radians(float(h1_ref["CRVAL1"]) + params[0] / (3.6e6 * math.cos(math.radians(float(h1_ref["CRVAL2"])))))
    crval2 = math.radians(float(h1_ref["CRVAL2"]) + params[1] / 3.6e6)
    st, ct = np.sin(theta), np.cos(theta)
    sd0, cd0 = math.sin(crval2), math.cos(crval2)
    sin_d = st * sd0 - ct * cd0 * np.cos(phi)
    cos_d_sin_da = ct * np.sin(phi)
    cos_d_cos_da = st * cd0 + ct * sd0 * np.cos(phi)
    da = np.arctan2(cos_d_sin_da, cos_d_cos_da)
    ra = crval1 + da
    dec = np.arcsin(np.clip(sin_d, -1.0, 1.0))

    uvec = np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], axis=1)
    den = uvec @ rc
    xi = (uvec @ pc) / den / MAS2RAD
    eta = (uvec @ qc) / den / MAS2RAD
    return xi, eta


def main():
    print("=== STAGE A: STRICT TRAIN-ONLY ASTROMETRIC DIAGNOSTICS (N=14 TRAIN STARS ONLY) ===")
    split = pd.read_csv("wfcam211/data/clean_train_audit_split.csv")
    train_df = split[split["split"] == "TRAIN"].copy().reset_index(drop=True)
    assert len(train_df) == 14
    assert "EPIC_211904757" not in set(train_df["star_id"])

    stamps = dict(np.load("wfcam211/data/cam3_stamps_121x121_f32.npz"))
    gaia = pd.read_parquet("long211/data/gaia_dr4_field_30arcmin.parquet")

    with fits.open("image211/data/exofop_ukirt/211904757I-kc20160122.fits") as hdul:
        h0 = dict(hdul[0].header)
        h1 = dict(hdul[1].header)
        w_cam3 = WCS(hdul[1].header)
        tgt_cut_img = hdul[1].data.astype(np.float64)

    # Mask out target 60x60 box immediately so ZERO target pixels can be accessed!
    tgt_cut_img[228 - 30 : 228 + 31, 231 - 30 : 231 + 31] = np.nan

    trow = gaia[gaia["source_id"] == TARGET_SID].iloc[0]
    ra0, dec0 = float(trow["ra"]), float(trow["dec"])
    mjd_obs = float(h0["MJD-OBS"])
    exptime = float(h0["EXP_TIME"])
    geom = timing_and_geometry(mjd_obs, exptime, ra0, dec0)
    dcr_th = theoretical_dcr_maunakea_K(geom["tan_z"], float(h0["BARPRESS"]), float(h0["AIRTEMP"]))
    print(f"Epoch: {geom['epoch_jyr_tcb']:.6f} Jyr TCB (dt={geom['dt_yr_from_2017_5']:+.6f} yr), "
          f"z={geom['zenith_dist_deg']:.2f} deg, tan(z)={geom['tan_z']:.5f}")
    print(f"Theoretical Mauna Kea K-band DCR (40 nm shift): {dcr_th['dcr_40nm_antizenith_mas']:.4f} mas "
          f"({dcr_th['slope_per_mag_bprp_mas']:.4f} mas/mag BP-RP)")

    # Verify our direct physical_zpn_predict matches astropy WCS to < 0.001 mas at params=0!
    a0, d0 = math.radians(ra0), math.radians(dec0)
    rc = np.array([math.cos(d0) * math.cos(a0), math.cos(d0) * math.sin(a0), math.sin(d0)])
    pc = np.array([-math.sin(a0), math.cos(a0), 0.0])
    qc = np.array([-math.sin(d0) * math.cos(a0), -math.sin(d0) * math.sin(a0), math.cos(d0)])

    test_x = np.array([157.6, 397.5, 2048.0, 3768.0])
    test_y = np.array([1428.7, 1691.4, 2048.0, 421.0])
    ra_raw, dec_raw = w_cam3.wcs_pix2world(test_x, test_y, 0)
    u_raw = np.stack([np.cos(np.radians(dec_raw))*np.cos(np.radians(ra_raw)),
                      np.cos(np.radians(dec_raw))*np.sin(np.radians(ra_raw)),
                      np.sin(np.radians(dec_raw))], axis=1)
    den_r = u_raw @ rc
    xi_w_raw = (u_raw @ pc) / den_r / MAS2RAD
    eta_w_raw = (u_raw @ qc) / den_r / MAS2RAD
    xi_z, eta_z = physical_zpn_predict(np.zeros(7), test_x, test_y, h1, rc, pc, qc)
    zpn_diff = float(np.max(np.hypot(xi_w_raw - xi_z, eta_w_raw - eta_z)))
    print(f"Physical ZPN implementation vs astropy raw ZPN WCS max diff: {zpn_diff:.6f} mas")
    assert zpn_diff < 0.01, f"ZPN mismatch: {zpn_diff}"

    # Propagate all Gaia DR4 stars to 2016.057370 TCB
    xi_all, eta_all, pf_ra, pf_dec, dt_yr = propagate_gaia_dr4(gaia, geom["mjd_mid_utc"], ra0, dec0)
    uvec = rc[None, :] + (xi_all * MAS2RAD)[:, None] * pc[None, :] + (eta_all * MAS2RAD)[:, None] * qc[None, :]
    uvec /= np.linalg.norm(uvec, axis=1, keepdims=True)
    dec16 = np.degrees(np.arcsin(uvec[:, 2]))
    ra16 = np.degrees(np.arctan2(uvec[:, 1], uvec[:, 0])) % 360.0
    x_wcs_all, y_wcs_all = w_cam3.world_to_pixel(SkyCoord(ra16 * u.deg, dec16 * u.deg))
    gaia["ra16"], gaia["dec16"] = ra16, dec16
    gaia["x_wcs"], gaia["y_wcs"] = x_wcs_all, y_wcs_all
    gaia["xi_mas"], gaia["eta_mas"] = xi_all, eta_all
    gaia["pf_ra"], gaia["pf_dec"] = pf_ra, pf_dec

    # Match 14 TRAIN stars to Gaia DR4
    sc_tr = SkyCoord(train_df["ra_2016"].values * u.deg, train_df["dec_2016"].values * u.deg)
    sc_g = SkyCoord(gaia["ra16"].values * u.deg, gaia["dec16"].values * u.deg)
    idx_g, sep_g, _ = sc_tr.match_to_catalog_sky(sc_g)
    assert np.all(sep_g.arcsec < 0.5)

    # Step 1: Fit 4-sublattice Moffat on all 14 TRAIN stars so we can train strict Train-LOO Hybrid v1.1 PSFs
    train_items = []
    for i, r in train_df.iterrows():
        sid = r["star_id"]
        g = gaia.iloc[int(idx_g[i])]
        sub, sky, sky_rms = prep_substamp_from_full(stamps[sid])
        mof4 = fit_star_moffat_4sub(sub, sky_rms)
        px_cut = int(round(r["cx_cutout"] - (r["cx_stamp"] - 60.0)))
        py_cut = int(round(r["cy_cutout"] - (r["cy_stamp"] - 60.0)))
        gcov = propagate_gaia_cov_2x2(g, dt_yr, float(g["pf_ra"]), float(g["pf_dec"]))
        train_items.append({
            "star_id": sid,
            "parent_cutout_epic": int(r["parent_cutout_epic"]),
            "source_id": int(g["source_id"]),
            "sub": sub,
            "sky": sky,
            "sky_rms": sky_rms,
            "moffat": mof4,
            "x_full": float(g["x_wcs"]),
            "y_full": float(g["y_wcs"]),
            "xi_gaia": float(g["xi_mas"]),
            "eta_gaia": float(g["eta_mas"]),
            "gaia_cov": gcov,
            "peak_snr": float(r["peak_snr"]),
            "bp_rp": float(r["bp_rp"]),
            "j_minus_k": float(r["j_minus_k"]),
            "px_cut": px_cut,
            "py_cut": py_cut,
        })

    # Compute strict Train-LOO Hybrid v1.1 PSF fits + naive Moffat + naive Hybrid on each of the 14 Train stars
    for i, it in enumerate(train_items):
        others = [x for j, x in enumerate(train_items) if j != i]
        model_loo = train_hybrid_psf_model(others, use_spatial=True, use_color=False)
        psf_p = predict_hybrid_psf_at(model_loo, it["x_full"], it["y_full"], it["bp_rp"])
        it["psf_loo"] = psf_p
        hres, cov13, cov_mean = fit_4sub_hybrid_with_cov(it["sub"], it["sky_rms"], psf_p)
        it["hyb4_res"] = hres
        it["hyb4_cov13"] = cov13
        it["hyb4_cov_mean"] = cov_mean
        # Naive centroids
        xm_n, ym_n, exm_n, eym_n = fit_single_naive_moffat(it["sub"], it["sky_rms"])
        xh_n, yh_n, exh_n, eyh_n = fit_single_naive_hybrid(it["sub"], it["sky_rms"], psf_p)
        it["naive_mof"] = (xm_n, ym_n, exm_n, eym_n)
        it["naive_hyb"] = (xh_n, yh_n, exh_n, eyh_n)

        # Sub-lattice positions by cutout parity (for both Hybrid and Moffat)
        for key_name, sub_list in [
            ("hyb_sub_cut", [(hres["state"][3 * k + 2], hres["state"][3 * k], hres["state"][3 * k + 1]) for k in range(4)]),
            ("mof_sub_cut", it["moffat"]["sub_fits"]),
        ]:
            dmap = {}
            for k, (oy, ox) in enumerate([(0, 0), (0, 1), (1, 0), (1, 1)]):
                Ak, xk, yk = sub_list[k]
                dmap[((it["px_cut"] + ox) % 2, (it["py_cut"] + oy) % 2)] = (Ak, it["px_cut"] + xk, it["py_cut"] + yk)
            it[key_name] = dmap

    # Anchor mod-2 microstep parity to EPIC_211905604 (X0_cut = 0 KNOWN from NAXIS1 = 382!)
    anchor = [x for x in train_items if x["star_id"] == "EPIC_211905604"][0]
    xm_a = np.mean([v[1] for v in anchor["hyb_sub_cut"].values()])
    ym_a = np.mean([v[2] for v in anchor["hyb_sub_cut"].values()])
    anchor_jit = {p: (anchor["hyb_sub_cut"][p][1] - xm_a, anchor["hyb_sub_cut"][p][2] - ym_a) for p in [(0, 0), (1, 0), (0, 1), (1, 1)]}

    print("\n=== 4-Microstep Parity Alignment (Hybrid v1.1 Train-LOO) ===")
    for it in train_items:
        xm = np.mean([v[1] for v in it["hyb_sub_cut"].values()])
        ym = np.mean([v[2] for v in it["hyb_sub_cut"].values()])
        jit = {p: (it["hyb_sub_cut"][p][1] - xm, it["hyb_sub_cut"][p][2] - ym) for p in [(0, 0), (1, 0), (0, 1), (1, 1)]}
        scores = []
        for px0 in (0, 1):
            for py0 in (0, 1):
                errs = []
                for cp in [(0, 0), (1, 0), (0, 1), (1, 1)]:
                    fp = ((cp[0] + px0) % 2, (cp[1] + py0) % 2)
                    errs.extend([jit[cp][0] - anchor_jit[fp][0], jit[cp][1] - anchor_jit[fp][1]])
                scores.append((float(np.sqrt(np.mean(np.square(errs)))), px0, py0))
        scores.sort()
        it["par_rms_best"], it["px0"], it["py0"] = scores[0]
        it["par_rms_2nd"] = scores[1][0]
        it["X0"] = int(2 * round((it["x_full"] - xm - it["px0"]) / 2.0) + it["px0"])
        it["Y0"] = int(2 * round((it["y_full"] - ym - it["py0"]) / 2.0) + it["py0"])
        it["hyb_full_sub"] = {}
        it["mof_full_sub"] = {}
        for cp in [(0, 0), (1, 0), (0, 1), (1, 1)]:
            fp = ((cp[0] + it["px0"]) % 2, (cp[1] + it["py0"]) % 2)
            Ak, xc, yc = it["hyb_sub_cut"][cp]
            it["hyb_full_sub"][fp] = (Ak, it["X0"] + xc, it["Y0"] + yc)
            Am, xcm, ycm = it["mof_sub_cut"][cp]
            it["mof_full_sub"][fp] = (Am, it["X0"] + xcm, it["Y0"] + ycm)
        it["X_hyb_mean"] = float(np.mean([v[1] for v in it["hyb_full_sub"].values()]))
        it["Y_hyb_mean"] = float(np.mean([v[2] for v in it["hyb_full_sub"].values()]))
        it["X_mof_mean"] = float(np.mean([v[1] for v in it["mof_full_sub"].values()]))
        it["Y_mof_mean"] = float(np.mean([v[2] for v in it["mof_full_sub"].values()]))
        it["X_naive_mof"] = it["X0"] + it["px_cut"] + it["naive_mof"][0]
        it["Y_naive_mof"] = it["Y0"] + it["py_cut"] + it["naive_mof"][1]
        it["X_naive_hyb"] = it["X0"] + it["px_cut"] + it["naive_hyb"][0]
        it["Y_naive_hyb"] = it["Y0"] + it["py_cut"] + it["naive_hyb"][1]

    # Now compute strict Train-LOO fixed-jitter Hybrid centroid
    for i, it in enumerate(train_items):
        others = [x for j, x in enumerate(train_items) if j != i]
        gj = {}
        for fp in [(0, 0), (1, 0), (0, 1), (1, 1)]:
            gj[fp] = (
                float(np.median([o["hyb_full_sub"][fp][1] - o["X_hyb_mean"] for o in others])),
                float(np.median([o["hyb_full_sub"][fp][2] - o["Y_hyb_mean"] for o in others])),
            )
        xc, yc, exc, eyc = fit_4sub_hybrid_fixed_jit(
            it["sub"], it["sky_rms"], it["psf_loo"], it["px_cut"], it["py_cut"], it["px0"], it["py0"], gj
        )
        it["X_hyb_fixjit"] = it["X0"] + it["px_cut"] + xc
        it["Y_hyb_fixjit"] = it["Y0"] + it["py_cut"] + yc
        it["err_hyb_fixjit"] = (exc, eyc)

    # Report global inter-sublattice microstep offsets & spatial dependence!
    print("\n=== Inter-Sublattice Microstep Jitter (Full-Frame Parity, Hybrid v1.1, N=14 Train) ===")
    xs_n = np.array([(it["x_full"] - 2048.0) / 2048.0 for it in train_items])
    ys_n = np.array([(it["y_full"] - 2048.0) / 2048.0 for it in train_items])
    for fp in [(0, 0), (1, 0), (0, 1), (1, 1)]:
        dx = np.array([(it["hyb_full_sub"][fp][1] - it["X_hyb_mean"]) * 201.6 for it in train_items])
        dy = np.array([(it["hyb_full_sub"][fp][2] - it["Y_hyb_mean"]) * 201.6 for it in train_items])
        rx_x, px_x = spearmanr(xs_n, dx); rx_y, px_y = spearmanr(ys_n, dx)
        ry_x, py_x = spearmanr(xs_n, dy); ry_y, py_y = spearmanr(ys_n, dy)
        # Pixel phase (X mod 2, Y mod 2) correlation!
        phx = np.array([it["X_hyb_mean"] % 2.0 for it in train_items])
        phy = np.array([it["Y_hyb_mean"] % 2.0 for it in train_items])
        rph_x, pph_x = spearmanr(phx, dx)
        rph_y, pph_y = spearmanr(phy, dy)
        print(f"  sub {fp}: dx = {np.mean(dx):+6.2f} +/- {np.std(dx, ddof=1):5.2f} mas (r_x={rx_x:+.2f} p={px_x:.2f}, r_y={rx_y:+.2f} p={px_y:.2f}, r_phx={rph_x:+.2f} p={pph_x:.2f})")
        print(f"           dy = {np.mean(dy):+6.2f} +/- {np.std(dy, ddof=1):5.2f} mas (r_x={ry_x:+.2f} p={py_x:.2f}, r_y={ry_y:+.2f} p={py_y:.2f}, r_phy={rph_y:+.2f} p={pph_y:.2f})")

    # Helper to evaluate LOO residuals for polynomial models on any (X, Y) centroid estimator
    xi_g = np.array([it["xi_gaia"] for it in train_items])
    eta_g = np.array([it["eta_gaia"] for it in train_items])
    bprp = np.array([it["bp_rp"] - 1.5 for it in train_items])
    jmk = np.array([it["j_minus_k"] - 0.6 for it in train_items])

    def eval_poly_loo(X, Y, deg, use_bprp=False, use_jmk=False, weights=None):
        xi_w, eta_w = wcs_pix_to_tan_mas(w_cam3, X, Y, rc, pc, qc)
        dxi = xi_g - xi_w
        deta = eta_g - eta_w
        xn = (X - 2048.0) / 2048.0
        yn = (Y - 2048.0) / 2048.0
        cols = [np.ones_like(xn)]
        if deg >= 1: cols += [xn, yn]
        if deg >= 2: cols += [xn**2, xn*yn, yn**2]
        if deg >= 3: cols += [xn**3, xn**2*yn, xn*yn**2, yn**3]
        if use_bprp: cols += [bprp]
        if use_jmk: cols += [jmk]
        A = np.column_stack(cols)
        if weights is None:
            weights = np.ones(len(X))
        rx, ry = np.zeros(len(X)), np.zeros(len(X))
        for i in range(len(X)):
            m = np.arange(len(X)) != i
            sw = np.sqrt(weights[m])
            bx = np.linalg.lstsq(A[m] * sw[:, None], dxi[m] * sw, rcond=None)[0]
            by = np.linalg.lstsq(A[m] * sw[:, None], deta[m] * sw, rcond=None)[0]
            rx[i] = dxi[i] - A[i] @ bx
            ry[i] = deta[i] - A[i] @ by
        return rx, ry, A, dxi, deta

    def eval_zpn_loo(X, Y, npar=7, use_bprp=False):
        rx, ry = np.zeros(len(X)), np.zeros(len(X))
        for i in range(len(X)):
            m = np.arange(len(X)) != i
            def rf(p):
                p_z = p[:npar]
                xp, yp = physical_zpn_predict(p_z, X[m], Y[m], h1, rc, pc, qc)
                if use_bprp:
                    xp = xp + p[npar] * bprp[m]
                    yp = yp + p[npar + 1] * bprp[m]
                return np.concatenate([xi_g[m] - xp, eta_g[m] - yp])
            p0 = np.zeros(npar + (2 if use_bprp else 0))
            sol = least_squares(rf, p0, method="lm", xtol=1e-11, ftol=1e-11)
            xp_i, yp_i = physical_zpn_predict(sol.x[:npar], X[i:i+1], Y[i:i+1], h1, rc, pc, qc)
            if use_bprp:
                xp_i = xp_i + sol.x[npar] * bprp[i]
                yp_i = yp_i + sol.x[npar + 1] * bprp[i]
            rx[i] = xi_g[i] - xp_i[0]
            ry[i] = eta_g[i] - yp_i[0]
        return rx, ry

    print("\n=== CENTROID ESTIMATOR COMPARISON (Train-LOO, deg=2 ZPN-residual plate, N=14) ===")
    estimators = {
        "C1_mof4_free": (np.array([it["X_mof_mean"] for it in train_items]), np.array([it["Y_mof_mean"] for it in train_items])),
        "C2_hyb4_free": (np.array([it["X_hyb_mean"] for it in train_items]), np.array([it["Y_hyb_mean"] for it in train_items])),
        "C3_hyb4_fixjit": (np.array([it["X_hyb_fixjit"] for it in train_items]), np.array([it["Y_hyb_fixjit"] for it in train_items])),
        "C6_naive_mof": (np.array([it["X_naive_mof"] for it in train_items]), np.array([it["Y_naive_mof"] for it in train_items])),
        "C7_naive_hyb": (np.array([it["X_naive_hyb"] for it in train_items]), np.array([it["Y_naive_hyb"] for it in train_items])),
    }
    for name, (Xc, Yc) in estimators.items():
        rx, ry, _, _, _ = eval_poly_loo(Xc, Yc, deg=2)
        print(f"  {name:16s}: LOO RMS=({np.sqrt(np.mean(rx**2)):5.2f}, {np.sqrt(np.mean(ry**2)):5.2f}) mas | "
              f"MAD=({1.4826*np.median(np.abs(rx)):5.2f}, {1.4826*np.median(np.abs(ry)):5.2f}) mas | "
              f"2D_RMS={np.sqrt(np.mean(rx**2+ry**2)):5.2f} mas")

    # Per-sublattice separate plate fits & 4x4 residual correlation matrix!
    print("\n=== PER-SUBLATTICE SEPARATE PLATE FITS (C2 Hybrid v1.1, deg=2, N=14) ===")
    sub_rx, sub_ry = [], []
    for fp in [(0, 0), (1, 0), (0, 1), (1, 1)]:
        Xf = np.array([it["hyb_full_sub"][fp][1] for it in train_items])
        Yf = np.array([it["hyb_full_sub"][fp][2] for it in train_items])
        rx, ry, _, _, _ = eval_poly_loo(Xf, Yf, deg=2)
        sub_rx.append(rx); sub_ry.append(ry)
        print(f"  Sub {fp}: LOO RMS=({np.sqrt(np.mean(rx**2)):5.2f}, {np.sqrt(np.mean(ry**2)):5.2f}) mas")
    sub_rx = np.array(sub_rx); sub_ry = np.array(sub_ry)
    rx_avg = np.mean(sub_rx, axis=0); ry_avg = np.mean(sub_ry, axis=0)
    print(f"  Mean of 4 separate sublattice plates: LOO RMS=({np.sqrt(np.mean(rx_avg**2)):5.2f}, {np.sqrt(np.mean(ry_avg**2)):5.2f}) mas")
    print("  4x4 sublattice LOO correlation (xi):")
    print(np.round(np.corrcoef(sub_rx), 3))
    print("  4x4 sublattice LOO correlation (eta):")
    print(np.round(np.corrcoef(sub_ry), 3))

    # Distortion & Color Model Comparison on best centroid (check both C2_hyb4_free and C3_hyb4_fixjit)
    for cname in ["C2_hyb4_free", "C3_hyb4_fixjit"]:
        Xc, Yc = estimators[cname]
        print(f"\n=== DISTORTION & COLOR MODEL COMPARISON ({cname}, N=14 Train-LOO) ===")
        for label, fn in [
            ("P1_lin (p=6)", lambda: eval_poly_loo(Xc, Yc, deg=1)[:2]),
            ("P_zpn7 (6+PV2_3, p=7)", lambda: eval_zpn_loo(Xc, Yc, npar=7)),
            ("P_zpn9 (6+PV2_3+CRPIX, p=9)", lambda: eval_zpn_loo(Xc, Yc, npar=9)),
            ("P_zpn9+bprp (p=11)", lambda: eval_zpn_loo(Xc, Yc, npar=9, use_bprp=True)),
            ("P_zpn10 (+PV2_5, p=10)", lambda: eval_zpn_loo(Xc, Yc, npar=10)),
            ("P2_quad (p=12)", lambda: eval_poly_loo(Xc, Yc, deg=2)[:2]),
            ("P2_quad+bprp (p=14)", lambda: eval_poly_loo(Xc, Yc, deg=2, use_bprp=True)[:2]),
            ("P2_quad+jmk (p=14)", lambda: eval_poly_loo(Xc, Yc, deg=2, use_jmk=True)[:2]),
            ("P3_cub (p=20)", lambda: eval_poly_loo(Xc, Yc, deg=3)[:2]),
        ]:
            rx, ry = fn()
            print(f"  {label:30s}: LOO RMS=({np.sqrt(np.mean(rx**2)):5.2f}, {np.sqrt(np.mean(ry**2)):5.2f}) mas | "
                  f"MAD=({1.4826*np.median(np.abs(rx)):5.2f}, {1.4826*np.median(np.abs(ry)):5.2f}) mas | "
                  f"max=({np.max(np.abs(rx)):5.1f}, {np.max(np.abs(ry)):5.1f})")

    # Fit full-Train P_zpn9 parameters & check color slope + Spearman systematics on LOO residuals!
    Xc, Yc = estimators["C2_hyb4_free"]
    rx_z9, ry_z9 = eval_zpn_loo(Xc, Yc, npar=9)
    rx_q2, ry_q2, A2, dxi_q2, deta_q2 = eval_poly_loo(Xc, Yc, deg=2)
    def rf_full9(p):
        xp, yp = physical_zpn_predict(p, Xc, Yc, h1, rc, pc, qc)
        return np.concatenate([xi_g - xp, eta_g - yp])
    sol9 = least_squares(rf_full9, np.zeros(9), method="lm", xtol=1e-12, ftol=1e-12)
    print("\n=== Full-Train Physical ZPN9 Fitted Parameters ===")
    print(f"  dCRVAL=({sol9.x[0]:+.2f}, {sol9.x[1]:+.2f}) mas, dPV2_3={sol9.x[6]:+.4f} (PV2_3_new={float(h1['PV2_3'])+sol9.x[6]:.4f}), "
          f"dCRPIX=({sol9.x[7]:+.2f}, {sol9.x[8]:+.2f}) pix")

    # Check empirical color slope in P_zpn9+bprp and P2_quad+bprp
    def rf_full9c(p):
        xp, yp = physical_zpn_predict(p[:9], Xc, Yc, h1, rc, pc, qc)
        return np.concatenate([xi_g - (xp + p[9]*bprp), eta_g - (yp + p[10]*bprp)])
    sol9c = least_squares(rf_full9c, np.zeros(11), method="lm", xtol=1e-12, ftol=1e-12)
    s2 = float(np.sum(sol9c.fun**2) / (len(sol9c.fun) - 11))
    cov9c = s2 * np.linalg.pinv(sol9c.jac.T @ sol9c.jac)
    print(f"  P_zpn9 BP-RP color slope: c_xi = {sol9c.x[9]:+.2f} +/- {math.sqrt(cov9c[9,9]):.2f} mas/mag, "
          f"c_eta = {sol9c.x[10]:+.2f} +/- {math.sqrt(cov9c[10,10]):.2f} mas/mag")

    # Edge-extrapolation test: hold out ALL Train stars with x < 500 (3 stars: 158, 164, 485) and predict!
    print("\n=== LEAVE-NEAR-EDGE-OUT TEST (Hold out all 3 Train stars at x < 500: x=158, 164, 485) ===")
    m_in = Xc >= 500.0
    m_edge = ~m_in
    # 1. P_zpn9
    sol_e9 = least_squares(
        lambda p: np.concatenate([xi_g[m_in] - physical_zpn_predict(p, Xc[m_in], Yc[m_in], h1, rc, pc, qc)[0],
                                  eta_g[m_in] - physical_zpn_predict(p, Xc[m_in], Yc[m_in], h1, rc, pc, qc)[1]]),
        np.zeros(9), method="lm"
    )
    xp9, yp9 = physical_zpn_predict(sol_e9.x, Xc[m_edge], Yc[m_edge], h1, rc, pc, qc)
    ex9, ey9 = xi_g[m_edge] - xp9, eta_g[m_edge] - yp9
    # 2. P_zpn7
    sol_e7 = least_squares(
        lambda p: np.concatenate([xi_g[m_in] - physical_zpn_predict(p, Xc[m_in], Yc[m_in], h1, rc, pc, qc)[0],
                                  eta_g[m_in] - physical_zpn_predict(p, Xc[m_in], Yc[m_in], h1, rc, pc, qc)[1]]),
        np.zeros(7), method="lm"
    )
    xp7, yp7 = physical_zpn_predict(sol_e7.x, Xc[m_edge], Yc[m_edge], h1, rc, pc, qc)
    ex7, ey7 = xi_g[m_edge] - xp7, eta_g[m_edge] - yp7
    # 3. P2_quad
    bx2 = np.linalg.lstsq(A2[m_in], dxi_q2[m_in], rcond=None)[0]
    by2 = np.linalg.lstsq(A2[m_in], deta_q2[m_in], rcond=None)[0]
    ex2 = dxi_q2[m_edge] - A2[m_edge] @ bx2
    ey2 = deta_q2[m_edge] - A2[m_edge] @ by2
    for label, ex, ey in [("P_zpn7", ex7, ey7), ("P_zpn9", ex9, ey9), ("P2_quad", ex2, ey2)]:
        print(f"  {label:8s}: Edge-holdout RMS=({np.sqrt(np.mean(ex**2)):5.2f}, {np.sqrt(np.mean(ey**2)):5.2f}) mas | per-star:")
        for j, idx_e in enumerate(np.where(m_edge)[0]):
            it = train_items[idx_e]
            print(f"    {it['star_id']:25s} (x={it['x_full']:5.0f}, y={it['y_full']:5.0f}): ({ex[j]:+6.2f}, {ey[j]:+6.2f}) mas")

    # Compute exact leverage at target coordinates (397.51, 1691.36) — coordinates ONLY, zero target data!
    xt_nom, yt_nom = 397.51, 1691.36
    xtn, ytn = (xt_nom - 2048.0) / 2048.0, (yt_nom - 2048.0) / 2048.0
    a2_t = np.array([1.0, xtn, ytn, xtn**2, xtn*ytn, ytn**2])
    h_q2 = float(a2_t @ np.linalg.inv(A2.T @ A2) @ a2_t)
    # Leverage for P_zpn9 via numerical Jacobian at sol9.x
    eps = 1e-6
    J_t = np.zeros((2, 9))
    xp0, yp0 = physical_zpn_predict(sol9.x, np.array([xt_nom]), np.array([yt_nom]), h1, rc, pc, qc)
    for k in range(9):
        dp = np.zeros(9); dp[k] = eps
        xpp, ypp = physical_zpn_predict(sol9.x + dp, np.array([xt_nom]), np.array([yt_nom]), h1, rc, pc, qc)
        J_t[0, k] = (xpp[0] - xp0[0]) / eps
        J_t[1, k] = (ypp[0] - yp0[0]) / eps
    # Remember sol9.jac is d(-pred)/dp so J^T J is identical
    H9_inv = np.linalg.pinv(sol9.jac.T @ sol9.jac)
    cov_lev9 = J_t @ H9_inv @ J_t.T
    print(f"\n=== Target Design-Matrix Leverage at (397.51, 1691.36) (N=14 Train) ===")
    print(f"  P2_quad: h_target = {h_q2:.4f} (sqrt(h) = {math.sqrt(h_q2):.3f}, pred_factor = sqrt(1+h) = {math.sqrt(1+h_q2):.3f})")
    print(f"  P_zpn9:  h_target = ({cov_lev9[0,0]:.4f}, {cov_lev9[1,1]:.4f}) (sqrt(h) = ({math.sqrt(cov_lev9[0,0]):.3f}, {math.sqrt(cov_lev9[1,1]):.3f}), pred_factor = ({math.sqrt(1+cov_lev9[0,0]):.3f}, {math.sqrt(1+cov_lev9[1,1]):.3f}))")

    # Spearman systematics audit on Train-LOO residuals (P_zpn9 and P2_quad)
    print("\n=== SYSTEMATICS AUDIT ON TRAIN-LOO RESIDUALS (N=14, C2_hyb4_free) ===")
    for mname, rx, ry in [("P_zpn9", rx_z9, ry_z9), ("P2_quad", rx_q2, ry_q2)]:
        print(f"  Model {mname}:")
        checks = {
            "x_full": Xc, "y_full": Yc, "bp_rp": bprp, "j_minus_k": jmk,
            "snr": np.array([it["peak_snr"] for it in train_items]),
            "x_mod2": Xc % 2.0, "y_mod2": Yc % 2.0, "x_mod1": Xc % 1.0, "y_mod1": Yc % 1.0,
        }
        for cname, vals in checks.items():
            r1, p1 = spearmanr(vals, rx); r2, p2 = spearmanr(vals, ry)
            if p1 < 0.15 or p2 < 0.15 or cname in ("bp_rp", "snr", "x_mod2", "y_mod2"):
                print(f"    vs {cname:10s}: xi r={r1:+.3f} (p={p1:.3f}) | eta r={r2:+.3f} (p={p2:.3f})")

    # Verify target cutout's EXACT integer origin (X0_tgt, Y0_tgt) and parity using ONLY SE non-target star 660995879171405952!
    print("\n=== TARGET CUTOUT ORIGIN VERIFICATION VIA NON-TARGET SE STAR 660995879171405952 (TARGET MASKED!) ===")
    g_se = gaia[gaia["source_id"] == 660995879171405952].iloc[0]
    # Approximate cutout location of SE star from long211 audit: near (299, 271)
    # Actually locate it via x_wcs relative to (397.51 - 231.42, 1691.36 - 228.79) ~ (166, 1463)
    x_se_est = float(g_se["x_wcs"]) - 166.0
    y_se_est = float(g_se["y_wcs"]) - 1463.0
    ix_se, iy_se = int(round(x_se_est)), int(round(y_se_est))
    # Refine peak in 11x11 box around (ix_se, iy_se)
    box = tgt_cut_img[iy_se - 6 : iy_se + 7, ix_se - 6 : ix_se + 7]
    ry_b, rx_b = np.unravel_index(int(np.nanargmax(box)), box.shape)
    px_se, py_se = ix_se - 6 + rx_b, iy_se - 6 + ry_b
    H = 60
    se_stamp = tgt_cut_img[py_se - H : py_se + H + 1, px_se - H : px_se + H + 1]
    sub_se, sky_se, sky_rms_se = prep_substamp_from_full(se_stamp)
    full_model = train_hybrid_psf_model(train_items, use_spatial=True, use_color=False)
    psf_se = predict_hybrid_psf_at(full_model, float(g_se["x_wcs"]), float(g_se["y_wcs"]), float(g_se["bp_rp"]))
    hres_se, _, _ = fit_4sub_hybrid_with_cov(sub_se, sky_rms_se, psf_se)
    se_sub_cut = {}
    for k, (oy, ox) in enumerate([(0, 0), (0, 1), (1, 0), (1, 1)]):
        Ak, xk, yk = hres_se["state"][3 * k + 2], hres_se["state"][3 * k], hres_se["state"][3 * k + 1]
        se_sub_cut[((px_se + ox) % 2, (py_se + oy) % 2)] = (Ak, px_se + xk, py_se + yk)
    xm_se = float(np.mean([v[1] for v in se_sub_cut.values()]))
    ym_se = float(np.mean([v[2] for v in se_sub_cut.values()]))
    jit_se = {p: (se_sub_cut[p][1] - xm_se, se_sub_cut[p][2] - ym_se) for p in [(0, 0), (1, 0), (0, 1), (1, 1)]}
    scores_se = []
    for px0 in (0, 1):
        for py0 in (0, 1):
            errs = []
            for cp in [(0, 0), (1, 0), (0, 1), (1, 1)]:
                fp = ((cp[0] + px0) % 2, (cp[1] + py0) % 2)
                errs.extend([jit_se[cp][0] - anchor_jit[fp][0], jit_se[cp][1] - anchor_jit[fp][1]])
            scores_se.append((float(np.sqrt(np.mean(np.square(errs)))), px0, py0))
    scores_se.sort()
    _, px0_se, py0_se = scores_se[0]
    X0_tgt = int(2 * round((float(g_se["x_wcs"]) - xm_se - px0_se) / 2.0) + px0_se)
    Y0_tgt = int(2 * round((float(g_se["y_wcs"]) - ym_se - py0_se) / 2.0) + py0_se)
    # Predict SE star's sky position via Train-only P_zpn9!
    xi_se_p, eta_se_p = physical_zpn_predict(sol9.x, np.array([X0_tgt + xm_se]), np.array([Y0_tgt + ym_se]), h1, rc, pc, qc)
    print(f"  SE star 660995879171405952 peak=({px_se},{py_se}), parity=({px0_se},{py0_se}) "
          f"[rms_best={scores_se[0][0]:.4f} vs 2nd={scores_se[1][0]:.4f}]")
    print(f"  Recovered EXACT target cutout integer origin: (X0_tgt, Y0_tgt) = ({X0_tgt}, {Y0_tgt})")
    print(f"  Blind Train-only P_zpn9 residual of SE star (16.2\" from target, SNR~67): "
          f"dxi={float(g_se['xi_mas'])-xi_se_p[0]:+.2f} mas, deta={float(g_se['eta_mas'])-eta_se_p[0]:+.2f} mas")


if __name__ == "__main__":
    main()
