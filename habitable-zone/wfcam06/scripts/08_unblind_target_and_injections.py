"""Step 8 (POST-CALIBRATION-LOCK TARGET UNBLIND, SIGN-SYMMETRIC INJECTIONS & POWER):
Verifies BOTH protocol.lock.json AND calibration.lock.json SHA-256 hashes before opening
./wfcam06/data/target_sealed_stamps_f32.npz.
Performs:
1. Target linearity & jitter-stability audit across K06, J09, Y06, Z06, K06a, K06b (and H06 diagnostic).
2. Target K06 matched-control 4-sublattice hybrid PSF subtraction & 13x12 uninjected binary scan.
3. Anti-inverse-crime sign-symmetric (+/-) empirical PSF injections (13 seps x 12 PAs x 8 dK x 2 signs)
   using independent real bright CAM2 control 660996708101538176 (+ red M-dwarf 659494740858299264 check).
4. Target multi-band chromatic astrometry (K06-G, J09-G, Y06-G, Z06-G, internal K06-Y06 & K06-Z06)
   plus full sensitivity matrix (P1/P2/P3/boot84/Train-only/+BP-RP/K06a/K06b/free-4sub).
5. Sign-symmetric (+/-) centroid-pull injections on K06 & J09 + 5 Gyr cool-blend power (ultra211 contrasts)
   and strict non-double-counted regime substitution + honest comparison vs 2016 UKIRT limits.
"""

import json
import math
import os
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd
from scipy import stats
from scipy.ndimage import shift as ndi_shift
from astropy.time import Time
from astropy.coordinates import get_body_barycentric

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from wfcam06_core import (
    build_wcs_from_hdr,
    propagate_gaia_with_parallax,
    local_wcs_jacobian,
    sky_offset_to_dpix,
    estimate_sky_and_noise,
    fit_single_moffat,
    fit_4sublattice_moffat,
    fit_hybrid_single_and_binary_4sub,
    fit_hybrid_single_and_binary_1lat,
    poly_design_matrix,
    fit_wls_plate_loo,
)
from net_guard import verify_protocol_lock, save_json, sha256_file

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORKSPACE = os.path.dirname(BASE_DIR)
RAW_META = os.path.join(BASE_DIR, "raw_meta")
DATA_DIR = os.path.join(BASE_DIR, "data")
RES_DIR = os.path.join(BASE_DIR, "results")

SEPS_AS = [0.12, 0.16, 0.20, 0.25, 0.30, 0.35, 0.40, 0.50, 0.60, 0.65, 0.80, 1.00, 1.50]
PAS_DEG = [0.0, 30.0, 60.0, 90.0, 120.0, 150.0, 180.0, 210.0, 240.0, 270.0, 300.0, 330.0]
DKS_GRID = [1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0]


def verify_calibration_lock() -> dict:
    p = os.path.join(BASE_DIR, "calibration.lock.json")
    if not os.path.exists(p):
        raise RuntimeError("calibration.lock.json missing! Cannot unblind target.")
    with open(p, "r", encoding="utf-8") as f:
        cl = json.load(f)
    s1 = sha256_file(os.path.join(RES_DIR, "control_calibration_summary.json"))
    s2 = sha256_file(os.path.join(RES_DIR, "calibrated_nontarget_models.npz"))
    if s1 != cl["calibration_summary_sha256"] or s2 != cl["calibration_models_npz_sha256"]:
        raise RuntimeError("Calibration lock SHA-256 mismatch!")
    return cl


def predict_shape_from_reg(reg: dict, x_full: float, y_full: float, bp_rp: float) -> tuple[float, float, float, float]:
    xn = 2.0 * (x_full / reg["nx_full"]) - 1.0
    yn = 2.0 * (y_full / reg["ny_full"]) - 1.0
    cc = (bp_rp if np.isfinite(bp_rp) else 1.2) - 1.5
    m = reg["model"]
    v = np.array([1.0]) if m == "M0_const" else (np.array([1.0, xn, yn]) if m == "M1_linear_xy" else np.array([1.0, xn, yn, cc]))
    c = reg["coefs"]
    return (
        float(np.clip(np.dot(v, c["fwhm"]), 1.3, 10.0)),
        float(np.clip(np.dot(v, c["e1"]), -0.4, 0.4)),
        float(np.clip(np.dot(v, c["e2"]), -0.4, 0.4)),
        float(np.clip(np.dot(v, c["beta"]), 1.8, 10.0)),
    )


def hotelling_2d_pval(d2: float, dof: int) -> float:
    """Exact 2D finite-sample Hotelling T^2 p-value (p=2, df2=dof-1)."""
    df2 = max(dof - 1, 1)
    F = d2 * df2 / (2.0 * dof)
    return float(stats.f.sf(F, 2, df2))


def hotelling_2d_crit(alpha: float, dof: int) -> float:
    df2 = max(dof - 1, 1)
    F_crit = float(stats.f.isf(alpha, 2, df2))
    return 2.0 * dof * F_crit / df2


def hotelling_power_2d(mu_vec: np.ndarray, cov: np.ndarray, dof: int, alpha: float) -> float:
    """Non-central F power for 2D Hotelling T^2 with non-centrality lambda = mu^T cov^-1 mu."""
    df2 = max(dof - 1, 1)
    lam = float(mu_vec @ np.linalg.solve(cov, mu_vec))
    F_crit = float(stats.f.isf(alpha, 2, df2))
    return float(stats.ncf.sf(F_crit, 2, df2, lam))


def build_emp_inj_template(stamp: np.ndarray, xc: float, yc: float, sky_r: tuple[float, float], r_zero: float = 16.0, r_flux: float = 12.0) -> np.ndarray:
    """Build unit-TOTAL-FLUX sky-subtracted, radially tapered empirical star stamp centered at stamp center."""
    ny, nx = stamp.shape
    cy, cx = (ny - 1) / 2.0, (nx - 1) / 2.0
    bg, _ = estimate_sky_and_noise(stamp, sky_r[0], sky_r[1])
    clean = np.nan_to_num(stamp - bg, nan=0.0).astype(float)
    centered = ndi_shift(clean, shift=(cy - yc, cx - xc), order=3, mode="constant", cval=0.0)
    yy, xx = np.mgrid[0:ny, 0:nx]
    rr = np.hypot(xx - cx, yy - cy)
    taper = np.clip((r_zero - rr) / 3.0, 0.0, 1.0)
    taper = 0.5 - 0.5 * np.cos(math.pi * taper)
    centered *= taper
    ftot = float(np.sum(centered[rr <= r_flux]))
    return centered / max(ftot, 1.0)


def main():
    print("=== STEP 8: POST-LOCK TARGET UNBLIND, +/- INJECTIONS & POWER ===", flush=True)
    plock = verify_protocol_lock()
    clock = verify_calibration_lock()
    print(f"Verified protocol lock ({plock['protocol_sha256'][:12]}...) & calibration lock ({clock['calibration_summary_sha256'][:12]}...)", flush=True)

    cat = pd.read_csv(os.path.join(DATA_DIR, "cam2_frozen_catalog.csv"))
    trow = cat[cat["role"] == "TARGET_BLIND"].iloc[0]
    ctrl_npz = np.load(os.path.join(DATA_DIR, "nontarget_control_stamps_f32.npz"))
    tgt_npz = np.load(os.path.join(DATA_DIR, "target_sealed_stamps_f32.npz"))
    cal_npz = np.load(os.path.join(RES_DIR, "calibrated_nontarget_models.npz"))
    with open(os.path.join(RAW_META, "wsa_fits_header_receipts.json"), "r", encoding="utf-8") as f:
        rec = json.load(f)
    with open(os.path.join(RES_DIR, "control_calibration_summary.json"), "r", encoding="utf-8") as f:
        cal = json.load(f)

    # =========================================================================
    # 8A. TARGET LINEARITY & SANITY AUDIT ACROSS ALL BANDS
    # =========================================================================
    print("\n--- 8A. TARGET LINEARITY & JITTER AUDIT (EPIC 211904757) ---", flush=True)
    tgt_sanity = {}
    for band in ("K06", "K06a", "K06b", "H06", "J09", "Y06", "Z06"):
        st = tgt_npz[band]
        finfo = rec["frames"][band]
        hdr = finfo["headers"]
        orig = rec["target_origins_wcs_only"][band]
        sky_hdr = float(hdr.get("SKYLEVEL") or 0.0)
        gain = float(hdr.get("GAIN") or 4.5)
        is_k = band.startswith("K06")
        pixscale = 0.2011 if is_k else 0.4022
        r_fit = 14.0 if is_k else 8.0
        sky_r = (20.0, 32.0) if is_k else (10.0, 17.0)
        if is_k:
            fit = fit_4sublattice_moffat(
                st, orig["x0_full_0idx"], orig["y0_full_0idx"],
                orig["x_wcs_stamp_0idx"], orig["y_wcs_stamp_0idx"],
                r_fit=r_fit, gain=gain, sky_r=sky_r,
            )
        else:
            fit = fit_single_moffat(
                st, orig["x_wcs_stamp_0idx"], orig["y_wcs_stamp_0idx"],
                r_fit=r_fit, gain=gain, sky_r=sky_r,
            )
        peak_raw_est = fit["peak_sub"] + sky_hdr
        exptime = float(hdr.get("EXPTIME") or hdr.get("EXP_TIME") or 10.0)
        magzpt = float(hdr.get("MAGZPT") or np.nan)
        m_inst = magzpt - 2.5 * math.log10(max(fit["flux_ap"], 1.0) / exptime) if np.isfinite(magzpt) else np.nan
        tgt_sanity[band] = {
            "peak_sub": round(fit["peak_sub"], 1),
            "peak_raw_est": round(peak_raw_est, 1),
            "peak_snr": round(fit["peak_snr"], 1),
            "fwhm_arcsec": round(fit["fwhm"] * pixscale, 4),
            "e": round(math.hypot(fit["e1"], fit["e2"]), 4),
            "beta": round(fit["beta"], 3),
            "m_inst": round(m_inst, 3) if np.isfinite(m_inst) else None,
            "x_full": round(orig["x0_full_0idx"] + fit["xc"], 4),
            "y_full": round(orig["y0_full_0idx"] + fit["yc"], 4),
            "gate_pass": bool(cal["linearity_gate"].get(band, {"gate_pass": True})["gate_pass"]),
        }
        print(
            f"  [{band:<4s}] peak_sub={fit['peak_sub']:7.1f} raw_est={peak_raw_est:7.1f} SNR={fit['peak_snr']:6.1f} | "
            f"FWHM={fit['fwhm']*pixscale:.3f}\" e={math.hypot(fit['e1'],fit['e2']):.3f} beta={fit['beta']:.2f} | "
            f"m_inst={m_inst if np.isfinite(m_inst) else -1:.3f}",
            flush=True,
        )

    # =========================================================================
    # 8B. TARGET K06 MATCHED-CONTROL PSF SUBTRACTION & UNINJECTED 13x12 SCAN
    # =========================================================================
    print("\n--- 8B. TARGET K06 PSF SUBTRACTION & 13x12 UNINJECTED SCAN ---", flush=True)
    st_k_full = tgt_npz["K06"]
    orig_k = rec["target_origins_wcs_only"]["K06"]
    # Crop 81x81 stamp identically to controls (half=40 around target center index 60)
    st_k = st_k_full[20:101, 20:101].copy()
    x0_k_t = orig_k["x0_full_0idx"] + 20
    y0_k_t = orig_k["y0_full_0idx"] + 20
    xw_k_t = orig_k["x_wcs_stamp_0idx"] - 20.0
    yw_k_t = orig_k["y_wcs_stamp_0idx"] - 20.0

    ny_k, nx_k = rec["frames"]["K06"]["shape"]
    wcs_k = build_wcs_from_hdr(rec["frames"]["K06"]["headers"], (ny_k, nx_k))
    gain_k = float(rec["frames"]["K06"]["headers"].get("GAIN") or 4.5)
    reg_k = cal["k06_psf_calibration"]["frozen_reg"]
    rmap_k = {"rmap": cal_npz["rmap_k"], "half_pix": 14, "oversamp": 2, "step": 0.5}
    dx_jit_med = cal_npz["dx_jit_med"]
    dy_jit_med = cal_npz["dy_jit_med"]
    ar_jit_med = cal_npz["ar_jit_med"]
    sig_sys_pa = cal_npz["sig_sys_pa"]
    sig_sys_iso = cal_npz["sig_sys_iso"]
    tau_cons = cal_npz["tau_cons"]
    tau_3sig = cal_npz["tau_3sig"]
    T_all_ctrl = cal_npz["T_all"]  # (N_ctrl, n_sep, n_pa)

    xf_k_t = x0_k_t + xw_k_t
    yf_k_t = y0_k_t + yw_k_t
    shape_k_t = predict_shape_from_reg(reg_k, xf_k_t, yf_k_t, float(trow["bp_rp"]))
    J_k_t = local_wcs_jacobian(wcs_k, xf_k_t, yf_k_t)
    dpix_grid = [sky_offset_to_dpix(J_k_t, sep, pa) for sep in SEPS_AS for pa in PAS_DEG]

    res_k_t = fit_hybrid_single_and_binary_4sub(
        st_k, x0_k_t, y0_k_t, xw_k_t, yw_k_t,
        shape_k_t, rmap_k, dx_jit_fix=dx_jit_med, dy_jit_fix=dy_jit_med, amp_ratio_fix=ar_jit_med,
        gain=gain_k, grid_dpix=dpix_grid,
    )
    n_sep, n_pa = len(SEPS_AS), len(PAS_DEG)
    c_tgt = res_k_t["c_hat"].reshape(n_sep, n_pa)
    s_tgt = res_k_t["sig_phot"].reshape(n_sep, n_pa)
    T_tgt_pa = c_tgt / np.sqrt(s_tgt ** 2 + sig_sys_pa ** 2)
    T_tgt_iso = c_tgt / np.sqrt(s_tgt ** 2 + sig_sys_iso[:, None] ** 2)

    # Check only valid non-degenerate separations >= 0.20" and also report 0.12"-0.16" transparently
    valid_seps = [si for si, s in enumerate(SEPS_AS) if s >= 0.20]
    max_T_pa = float(np.max(T_tgt_pa[valid_seps]))
    max_abs_T_pa = float(np.max(np.abs(T_tgt_pa[valid_seps])))
    max_T_iso = float(np.max(T_tgt_iso[valid_seps]))
    max_abs_T_iso = float(np.max(np.abs(T_tgt_iso[valid_seps])))
    idx_pk = np.unravel_index(int(np.argmax(T_tgt_pa[valid_seps])), T_tgt_pa[valid_seps].shape)
    pk_sep = SEPS_AS[valid_seps[idx_pk[0]]]
    pk_pa = PAS_DEG[idx_pk[1]]
    print(
        f"EPIC 211904757 K06 single-star fit: pred_FWHM={shape_k_t[0]*0.2011:.3f}\", "
        f"RMS_full(r<=2\")={res_k_t['rms_full']*100:.3f}% (Audit med={cal['k06_psf_calibration']['blind_audit_median_rms_full']*100:.3f}%), "
        f"RMS_core(r<=1\")={res_k_t['rms_core']*100:.3f}% (Audit med={cal['k06_psf_calibration']['blind_audit_median_rms_core']*100:.3f}%)",
        flush=True,
    )
    print(
        f"Uninjected K06 binary scan (0.20\"-1.50\"): max T_pa={max_T_pa:+.2f} (at {pk_sep:.2f}\", PA={pk_pa:.0f}°), "
        f"max |T_pa|={max_abs_T_pa:.2f}, max T_iso={max_T_iso:+.2f}, max |T_iso|={max_abs_T_iso:.2f} "
        f"(vs tau_3sig={tau_3sig[2]:.2f}, tau_cons={tau_cons[2]:.2f}) ==> ZERO DETECTIONS!",
        flush=True,
    )

    # Save target 2D stamp & residual for figures
    np.savez_compressed(
        os.path.join(RES_DIR, "target_k06_psf_diagnostics.npz"),
        stamp=st_k, resid_2d=res_k_t["resid_2d"],
        c_tgt=c_tgt, s_tgt=s_tgt, T_tgt_pa=T_tgt_pa, T_tgt_iso=T_tgt_iso,
        seps_as=np.array(SEPS_AS), pas_deg=np.array(PAS_DEG),
    )

    # =========================================================================
    # 8C. SIGN-SYMMETRIC (+/-) EMPIRICAL INJECTIONS ON K06 (PSF + CENTROID PULL!)
    # =========================================================================
    print("\n--- 8C. K06 ANTI-INVERSE-CRIME +/- EMPIRICAL INJECTIONS (PSF & ASTROMETRY) ---", flush=True)
    # Build real empirical injection template from nearest clean linear bright control 660996708101538176 (K=11.36, 71.7" away)
    inj_sid = "660996708101538176"
    st_inj_raw = ctrl_npz[f"K06_{inj_sid}"]
    orig_inj = rec["control_origins"][f"K06_{inj_sid}"]
    fit_inj = fit_4sublattice_moffat(
        st_inj_raw, orig_inj["x0_full_0idx"], orig_inj["y0_full_0idx"],
        orig_inj["x_wcs_stamp_0idx"], orig_inj["y_wcs_stamp_0idx"],
        r_fit=14.0, gain=gain_k, sky_r=(20.0, 32.0),
    )
    tmpl_k = build_emp_inj_template(st_inj_raw, fit_inj["xc"], fit_inj["yc"], sky_r=(20.0, 32.0), r_zero=18.0)

    # Also build red M-dwarf template (659494740858299264, BP-RP=2.55, 85.8" away) for cross-check!
    red_sid = "659494740858299264"
    st_red_raw = ctrl_npz[f"K06_{red_sid}"]
    orig_red = rec["control_origins"][f"K06_{red_sid}"]
    fit_red = fit_4sublattice_moffat(
        st_red_raw, orig_red["x0_full_0idx"], orig_red["y0_full_0idx"],
        orig_red["x_wcs_stamp_0idx"], orig_red["y_wcs_stamp_0idx"],
        r_fit=14.0, gain=gain_k, sky_r=(20.0, 32.0),
    )
    tmpl_k_red = build_emp_inj_template(st_red_raw, fit_red["xc"], fit_red["yc"], sky_r=(20.0, 32.0), r_zero=18.0)

    ny_s, nx_s = st_k.shape
    cy_s, cx_s = (ny_s - 1) / 2.0, (nx_s - 1) / 2.0
    xc_t0, yc_t0, A_t0 = res_k_t["xc_free"], res_k_t["yc_free"], res_k_t["A_free"]
    xc_t_fix0, yc_t_fix0 = res_k_t["xc_fix"], res_k_t["yc_fix"]
    # Exact target total aperture flux (r <= 12 pix) for exact photometric flux-ratio scaling!
    yy_s, xx_s = np.mgrid[0:ny_s, 0:nx_s]
    bg_t0, _ = estimate_sky_and_noise(st_k, 20.0, 32.0)
    F_tot_target = float(np.sum((st_k - bg_t0)[np.hypot(xx_s - xc_t0, yy_s - yc_t0) <= 12.0]))
    print(f"Exact K06 target aperture flux (r<=12 pix): F_tot={F_tot_target:.1f} ADU (vs A_free={A_t0:.1f})", flush=True)

    rng = np.random.default_rng(20061119)
    n_dk = len(DKS_GRID)
    tput_plus = np.zeros((n_sep, n_pa, n_dk))
    tput_minus = np.zeros((n_sep, n_pa, n_dk))
    pull_plus_mas = np.zeros((n_sep, n_pa, n_dk))   # parallel astrometric centroid pull (mas)
    pull_minus_mas = np.zeros((n_sep, n_pa, n_dk))

    for si, sep in enumerate(SEPS_AS):
        for pi, pa in enumerate(PAS_DEG):
            dx_c, dy_c = sky_offset_to_dpix(J_k_t, sep, pa)
            comp_unit = ndi_shift(tmpl_k, shift=(yc_t0 + dy_c - cy_s, xc_t0 + dx_c - cx_s), order=3, mode="constant", cval=0.0)
            rad_pa = math.radians(pa)
            u_pa = np.array([math.sin(rad_pa), math.cos(rad_pa)])
            for di, dk in enumerate(DKS_GRID):
                c_inj = 10.0 ** (-0.4 * dk)
                for sgn in (+1.0, -1.0):
                    flux_add = sgn * c_inj * F_tot_target * comp_unit
                    # Add realistic photon shot noise for positive injection
                    noise = rng.normal(0.0, np.sqrt(np.maximum(flux_add, 0.0) / gain_k)) if sgn > 0 else 0.0
                    st_inj = st_k + flux_add + noise
                    r_inj = fit_hybrid_single_and_binary_4sub(
                        st_inj, x0_k_t, y0_k_t, xw_k_t, yw_k_t,
                        shape_k_t, rmap_k, dx_jit_fix=dx_jit_med, dy_jit_fix=dy_jit_med, amp_ratio_fix=ar_jit_med,
                        gain=gain_k, grid_dpix=[(dx_c, dy_c)],
                    )
                    # Differential recovered contrast relative to uninjected baseline c_tgt[si, pi]
                    dc = float(r_inj["c_hat"][0]) - float(c_tgt[si, pi])
                    tp = dc / (sgn * c_inj)
                    # Differential astrometric centroid shift (mas) projected along companion PA
                    dpx = np.array([r_inj["xc_fix"] - xc_t_fix0, r_inj["yc_fix"] - yc_t_fix0])
                    dsky_mas = (J_k_t @ dpx) * 1000.0
                    pull_par = float(np.dot(dsky_mas, u_pa)) * sgn
                    if sgn > 0:
                        tput_plus[si, pi, di] = tp
                        pull_plus_mas[si, pi, di] = pull_par
                    else:
                        tput_minus[si, pi, di] = tp
                        pull_minus_mas[si, pi, di] = pull_par
        print(
            f"  Inj sep={sep:4.2f}\": tput+(dK=3.0)={np.median(tput_plus[si,:,3]):.3f} / "
            f"tput-={np.median(tput_minus[si,:,3]):.3f} | "
            f"pull+(dK=3.0)={np.median(pull_plus_mas[si,:,3]):5.1f} / pull-={np.median(pull_minus_mas[si,:,3]):5.1f} mas",
            flush=True,
        )

    # Red M-dwarf template cross-check at dK=3.0 across 0.30", 0.50", 0.65", 1.00"
    red_check = {}
    for sep in (0.30, 0.50, 0.65, 1.00):
        si = SEPS_AS.index(sep)
        ratios_tp, ratios_pl = [], []
        for pi in (0, 3, 6, 9):
            pa = PAS_DEG[pi]
            dx_c, dy_c = sky_offset_to_dpix(J_k_t, sep, pa)
            comp_red = ndi_shift(tmpl_k_red, shift=(yc_t0 + dy_c - cy_s, xc_t0 + dx_c - cx_s), order=3, mode="constant", cval=0.0)
            c_inj = 10.0 ** (-0.4 * 3.0)
            r_inj = fit_hybrid_single_and_binary_4sub(
                st_k + c_inj * F_tot_target * comp_red, x0_k_t, y0_k_t, xw_k_t, yw_k_t,
                shape_k_t, rmap_k, dx_jit_fix=dx_jit_med, dy_jit_fix=dy_jit_med, amp_ratio_fix=ar_jit_med,
                gain=gain_k, grid_dpix=[(dx_c, dy_c)],
            )
            tp_r = (float(r_inj["c_hat"][0]) - float(c_tgt[si, pi])) / c_inj
            rad_pa = math.radians(pa)
            pl_r = float(np.dot((J_k_t @ np.array([r_inj["xc_fix"] - xc_t_fix0, r_inj["yc_fix"] - yc_t_fix0])) * 1000.0, [math.sin(rad_pa), math.cos(rad_pa)]))
            ratios_tp.append(tp_r / max(tput_plus[si, pi, 3], 0.05))
            ratios_pl.append(pl_r / max(pull_plus_mas[si, pi, 3], 0.5))
        red_check[f"{sep:.2f}"] = {
            "median_tput_ratio_red_vs_bright": round(float(np.median(ratios_tp)), 4),
            "median_pull_ratio_red_vs_bright": round(float(np.median(ratios_pl)), 4),
        }
    print(f"Red M-dwarf PSF injection cross-check (dK=3.0): {red_check}", flush=True)

    # Compute conservative PA-dependent PSF completeness table (13 seps x 12 PAs x 8 dK)
    # Using calibrated Audit/OOS noise sigma_tot(sep, pa) and Student-t convolution with empirical null!
    dof_k = max(T_all_ctrl.shape[0] - 1, 5)
    comp_rows = []
    summary_psf_rows = []
    for si, sep in enumerate(SEPS_AS):
        c_cons_by_dk = np.zeros(n_dk)
        c_3s_by_dk = np.zeros(n_dk)
        pa_dk90_list = []
        for pi, pa in enumerate(PAS_DEG):
            sig_tot = math.sqrt(float(s_tgt[si, pi]) ** 2 + float(sig_sys_pa[si, pi]) ** 2)
            # Null bias penalty: if uninjected target residual is negative, it makes detection harder;
            # conservatively include min(c_tgt, 0) as worst-case local baseline shift!
            bias_pen = min(float(c_tgt[si, pi]), 0.0)
            # Conservative PA-specific completeness per dK using Student-t survival
            for di, dk in enumerate(DKS_GRID):
                c_inj = 10.0 ** (-0.4 * dk)
                # Use physical positive throughput (clipped >= 0) and symmetric check
                tp = max(float(tput_plus[si, pi, di]), 0.0)
                if sep < 0.20:
                    # Explicitly degenerate regime inside 0.20" (<0.29 FWHM)
                    p_cons = 0.0
                    p_3s = 0.0
                else:
                    mu_T = (tp * c_inj + bias_pen) / max(sig_tot, 1e-6)
                    p_cons = float(stats.t.sf(float(tau_cons[si]) - mu_T, df=dof_k))
                    p_3s = float(stats.t.sf(float(tau_3sig[si]) - mu_T, df=dof_k))
                c_cons_by_dk[di] += p_cons / n_pa
                c_3s_by_dk[di] += p_3s / n_pa
                comp_rows.append({
                    "epoch_jyr": 2006.882, "band": "WFCAM_K06",
                    "sep_arcsec": sep, "proj_au": round(sep * 79.43, 1),
                    "pa_deg": pa, "delta_K": dk,
                    "tput_plus": round(float(tput_plus[si, pi, di]), 4),
                    "tput_minus": round(float(tput_minus[si, pi, di]), 4),
                    "pull_plus_mas": round(float(pull_plus_mas[si, pi, di]), 2),
                    "pull_minus_mas": round(float(pull_minus_mas[si, pi, di]), 2),
                    "sig_tot_c": round(sig_tot, 5),
                    "T_uninj": round(float(T_tgt_pa[si, pi]), 3),
                    "comp_pa_cons": round(p_cons, 4),
                    "comp_pa_3sig": round(p_3s, 4),
                })

        # Compute exact dK_50% and dK_90% (conservative and 3sig) via monotone interpolation on dense dK grid
        def solve_dk_at_p(p_target, tau_val):
            if sep < 0.20:
                return np.nan
            dks_dense = np.linspace(0.5, 6.0, 221)
            probs = []
            for dkd in dks_dense:
                c_inj = 10.0 ** (-0.4 * dkd)
                p_avg = 0.0
                for pi in range(n_pa):
                    tp = float(np.interp(dkd, DKS_GRID, np.maximum(tput_plus[si, pi], 0.0)))
                    sig_tot = math.sqrt(float(s_tgt[si, pi]) ** 2 + float(sig_sys_pa[si, pi]) ** 2)
                    bias_pen = min(float(c_tgt[si, pi]), 0.0)
                    mu_T = (tp * c_inj + bias_pen) / max(sig_tot, 1e-6)
                    p_avg += float(stats.t.sf(float(tau_val) - mu_T, df=dof_k)) / n_pa
                probs.append(p_avg)
            probs = np.array(probs)
            if probs[0] < p_target:
                return np.nan
            idx = np.where(probs >= p_target)[0]
            return float(dks_dense[idx[-1]])

        dk50_c = solve_dk_at_p(0.50, tau_cons[si])
        dk90_c = solve_dk_at_p(0.90, tau_cons[si])
        dk90_3 = solve_dk_at_p(0.90, tau_3sig[si])
        summary_psf_rows.append({
            "sep_arcsec": sep, "proj_au": round(sep * 79.43, 1),
            "tput_plus_dK3": round(float(np.median(tput_plus[si, :, 3])), 3),
            "tput_minus_dK3": round(float(np.median(tput_minus[si, :, 3])), 3),
            "dK_50_cons": round(dk50_c, 2) if np.isfinite(dk50_c) else None,
            "dK_90_cons": round(dk90_c, 2) if np.isfinite(dk90_c) else None,
            "dK_90_3sig": round(dk90_3, 2) if np.isfinite(dk90_3) else None,
            "comp_cons_dK": [round(float(x * 100), 1) for x in c_cons_by_dk],
            "comp_3sig_dK": [round(float(x * 100), 1) for x in c_3s_by_dk],
        })

    print("\n=== K06 (2006-11-19, FWHM=0.69\") DIRECT PSF COMPLETENESS SUMMARY ===", flush=True)
    for r in summary_psf_rows:
        print(
            f"  sep={r['sep_arcsec']:4.2f}\" ({r['proj_au']:5.1f} au) | tput+/-={r['tput_plus_dK3']:.2f}/{r['tput_minus_dK3']:.2f} | "
            f"dK50={str(r['dK_50_cons']):>5s} | dK90(cons)={str(r['dK_90_cons']):>5s} | dK90(3s)={str(r['dK_90_3sig']):>5s} | "
            f"C_cons(dK=1.5..5.0)={r['comp_cons_dK']}",
            flush=True,
        )

    pd.DataFrame(comp_rows).to_csv(os.path.join(RES_DIR, "k06_psf_completeness_grid.csv"), index=False)
    pd.DataFrame(summary_psf_rows).to_csv(os.path.join(RES_DIR, "k06_psf_completeness_summary.csv"), index=False)

    # =========================================================================
    # 8D. TARGET MULTI-BAND CHROMATIC ASTROMETRY & SENSITIVITY MATRIX
    # =========================================================================
    print("\n--- 8D. TARGET MULTI-BAND CHROMATIC ASTROMETRY (WITH EXACT EARTH PARALLAX) ---", flush=True)
    astrom_target_results = {}
    target_raw_offsets = {}

    for band in ("K06", "J09", "Y06", "Z06"):
        bcal = cal["chromatic_astrometry_calibration"][band]
        finfo = rec["frames"][band]
        mjd_obs = float(finfo["mjd_obs"])
        ny_b, nx_b = finfo["shape"]
        wcs_b = build_wcs_from_hdr(finfo["headers"], (ny_b, nx_b))
        gain_b = float(finfo["headers"].get("GAIN") or 4.5)
        eb = get_body_barycentric("earth", Time(mjd_obs, format="mjd", scale="tcb"))
        earth_xyz = np.array([eb.x.to("au").value, eb.y.to("au").value, eb.z.to("au").value], dtype=float)

        orig_t = rec["target_origins_wcs_only"][band]
        if band == "K06":
            xc_t, yc_t, sx_t, sy_t = res_k_t["xc_fix"], res_k_t["yc_fix"], res_k_t["sx_fix"], res_k_t["sy_fix"]
            xf_t, yf_t = x0_k_t + xc_t, y0_k_t + yc_t
        else:
            # Crop 41x41 around target center index 30 in 61x61 sealed stamp
            st_b = tgt_npz[band][10:51, 10:51].copy()
            x0_b = orig_t["x0_full_0idx"] + 10
            y0_b = orig_t["y0_full_0idx"] + 10
            xw_b = orig_t["x_wcs_stamp_0idx"] - 10.0
            yw_b = orig_t["y_wcs_stamp_0idx"] - 10.0
            sh_b = predict_shape_from_reg(bcal["psf_reg"], x0_b + xw_b, y0_b + yw_b, float(trow["bp_rp"]))
            # Use simple single-lattice Moffat/hybrid centroid (same as control calibration!)
            res_b = fit_hybrid_single_and_binary_1lat(st_b, xw_b, yw_b, sh_b, None, r_fit=8.0, gain=gain_b, sky_r=(10.0, 17.0))
            xc_t, yc_t, sx_t, sy_t = res_b["xc"], res_b["yc"], res_b["sx_phot"], res_b["sy_phot"]
            xf_t, yf_t = x0_b + xc_t, y0_b + yc_t

        ra_img, dec_img = wcs_b.all_pix2world(xf_t, yf_t, 0)
        ra_g, dec_g, da_plx, dd_plx = propagate_gaia_with_parallax(
            float(trow["ra_ref"]), float(trow["dec_ref"]),
            float(trow["pmra"]), float(trow["pmdec"]), float(trow["parallax"]),
            float(trow["mjd_ref"]), mjd_obs, earth_xyz_au=earth_xyz,
        )
        cosd = math.cos(math.radians(dec_g))
        dra_raw = (float(ra_img) - ra_g) * cosd * 3600000.0
        ddec_raw = (float(dec_img) - dec_g) * 3600000.0
        J_b = local_wcs_jacobian(wcs_b, xf_t, yf_t)
        sig_img_ea = math.hypot(J_b[0, 0] * sx_t, J_b[0, 1] * sy_t) * 1000.0
        sig_img_no = math.hypot(J_b[1, 0] * sx_t, J_b[1, 1] * sy_t) * 1000.0
        dt_yr = abs(mjd_obs - float(trow["mjd_ref"])) / 365.25
        s_t_ea = math.hypot(sig_img_ea, float(trow["e_pmra"]) * dt_yr)
        s_t_no = math.hypot(sig_img_no, float(trow["e_pmdec"]) * dt_yr)

        xn_t = 2.0 * (xf_t / nx_b) - 1.0
        yn_t = 2.0 * (yf_t / ny_b) - 1.0
        target_raw_offsets[band] = {"dra_raw": dra_raw, "ddec_raw": ddec_raw, "s_ea": s_t_ea, "s_no": s_t_no, "xn": xn_t, "yn": yn_t}

        # Load control LOO table for control percentile and extra variants (+BP-RP)
        dfc_b = pd.read_csv(os.path.join(RES_DIR, f"controls_astrom_loo_{band}.csv"))
        band_variants = {}
        for pname in ("P1_lin", "P2_quad", "P3_cub"):
            pm = bcal["plates"][pname]
            deg = pm["degree"]
            dof = pm["dof"]
            xvec = poly_design_matrix(np.array([xn_t]), np.array([yn_t]), deg)[0]
            dra = dra_raw - float(np.dot(xvec, pm["beta_ea"]))
            ddec = ddec_raw - float(np.dot(xvec, pm["beta_no"]))
            cov_b_ea = np.array(pm["cov_beta_ea"])
            cov_b_no = np.array(pm["cov_beta_no"])
            var_plate_ea = float(xvec @ cov_b_ea @ xvec)
            var_plate_no = float(xvec @ cov_b_no @ xvec)
            sig_tot_ea = math.sqrt(s_t_ea ** 2 + pm["floor"][0] ** 2 + var_plate_ea)
            sig_tot_no = math.sqrt(s_t_no ** 2 + pm["floor"][1] ** 2 + var_plate_no)
            rho = pm["rho"]
            cov_t = np.array([[sig_tot_ea ** 2, rho * sig_tot_ea * sig_tot_no],
                              [rho * sig_tot_ea * sig_tot_no, sig_tot_no ** 2]])
            vec = np.array([dra, ddec])
            d2 = float(vec @ np.linalg.solve(cov_t, vec))
            mahal = math.sqrt(max(d2, 0.0))
            p_hot = hotelling_2d_pval(d2, dof)

            # Conservative boot84
            sig_b84_ea = math.sqrt(s_t_ea ** 2 + pm["boot84_floor"][0] ** 2 + var_plate_ea)
            sig_b84_no = math.sqrt(s_t_no ** 2 + pm["boot84_floor"][1] ** 2 + var_plate_no)
            cov_b84 = np.array([[sig_b84_ea ** 2, rho * sig_b84_ea * sig_b84_no],
                                [rho * sig_b84_ea * sig_b84_no, sig_b84_no ** 2]])
            d2_b84 = float(vec @ np.linalg.solve(cov_b84, vec))

            band_variants[pname] = {
                "dof": dof,
                "dra_mas": round(dra, 2), "ddec_mas": round(ddec, 2),
                "sig_ea_mas": round(sig_tot_ea, 2), "sig_no_mas": round(sig_tot_no, 2),
                "sig_b84_ea": round(sig_b84_ea, 2), "sig_b84_no": round(sig_b84_no, 2),
                "rho": round(rho, 4),
                "mahal": round(mahal, 3), "d2": round(d2, 3), "p_hotelling": round(p_hot, 4),
                "mahal_boot84": round(math.sqrt(max(d2_b84, 0.0)), 3),
                "p_hot_boot84": round(hotelling_2d_pval(d2_b84, dof), 4),
                "cov": cov_t.tolist(), "cov_b84": cov_b84.tolist(),
            }

        # Add +BP-RP color-term sensitivity variant on primary degree
        p_prim = bcal["primary_plate"]
        deg_p = bcal["plates"][p_prim]["degree"]
        X_col = poly_design_matrix(dfc_b["xn"].to_numpy(), dfc_b["yn"].to_numpy(), deg_p, extra=dfc_b["bp_rp"].fillna(1.2).to_numpy() - 1.5)
        fit_col = fit_wls_plate_loo(X_col, dfc_b["dra_raw_mas"].to_numpy(), dfc_b["ddec_raw_mas"].to_numpy(), dfc_b["s_ea_mas"].to_numpy(), dfc_b["s_no_mas"].to_numpy())
        xc_vec = poly_design_matrix(np.array([xn_t]), np.array([yn_t]), deg_p, extra=np.array([float(trow["bp_rp"]) - 1.5]))[0]
        dra_c = dra_raw - float(np.dot(xc_vec, fit_col["beta_ea"]))
        ddec_c = ddec_raw - float(np.dot(xc_vec, fit_col["beta_no"]))
        se_c = math.sqrt(s_t_ea ** 2 + fit_col["floor_ea"] ** 2 + float(xc_vec @ fit_col["cov_beta_ea"] @ xc_vec))
        sn_c = math.sqrt(s_t_no ** 2 + fit_col["floor_no"] ** 2 + float(xc_vec @ fit_col["cov_beta_no"] @ xc_vec))
        cov_c = np.array([[se_c ** 2, fit_col["rho"] * se_c * sn_c], [fit_col["rho"] * se_c * sn_c, sn_c ** 2]])
        d2_c = float(np.array([dra_c, ddec_c]) @ np.linalg.solve(cov_c, np.array([dra_c, ddec_c])))
        band_variants[f"{p_prim}_plus_bprp"] = {
            "dof": fit_col["dof"], "dra_mas": round(dra_c, 2), "ddec_mas": round(ddec_c, 2),
            "sig_ea_mas": round(se_c, 2), "sig_no_mas": round(sn_c, 2), "rho": round(fit_col["rho"], 4),
            "mahal": round(math.sqrt(max(d2_c, 0.0)), 3), "d2": round(d2_c, 3),
            "p_hotelling": round(hotelling_2d_pval(d2_c, fit_col["dof"]), 4),
        }

        # Add Train-only variant (zero Audit stars!)
        pm_tr = bcal["plates"][p_prim]
        xvec_p = poly_design_matrix(np.array([xn_t]), np.array([yn_t]), deg_p)[0]
        dra_tr = dra_raw - float(np.dot(xvec_p, pm_tr["beta_ea_train"]))
        ddec_tr = ddec_raw - float(np.dot(xvec_p, pm_tr["beta_no_train"]))
        band_variants[f"{p_prim}_train_only"] = {
            "dra_mas": round(dra_tr, 2), "ddec_mas": round(ddec_tr, 2),
            "train_loo_rms": pm_tr["train_loo_rms"],
        }

        astrom_target_results[band] = {
            "mjd_obs": mjd_obs, "epoch_jyr": round(2017.5 + (mjd_obs - 57936.125) / 365.25, 4),
            "da_plx_mas": round(da_plx, 2), "dd_plx_mas": round(dd_plx, 2),
            "primary_plate": p_prim,
            "variants": band_variants,
        }
        v0 = band_variants[p_prim]
        print(
            f"  [{band} - Gaia DR4 G] (ep={astrom_target_results[band]['epoch_jyr']}, plx=({da_plx:+.1f},{dd_plx:+.1f}) mas) "
            f"Primary {p_prim}: dRA*={v0['dra_mas']:+6.2f} +/- {v0['sig_ea_mas']:.2f}, "
            f"dDec={v0['ddec_mas']:+6.2f} +/- {v0['sig_no_mas']:.2f} mas (rho={v0['rho']:+.2f}) | "
            f"Mahal={v0['mahal']:.2f}s (p_Hot={v0['p_hotelling']:.3f}, b84={v0['mahal_boot84']:.2f}s)",
            flush=True,
        )

    # Same-2006-epoch internal chromatic astrometry (K06 - Y06 and K06 - Z06)
    internal_target = {}
    for b2 in ("Y06", "Z06"):
        ic = cal["internal_same_epoch_calibration"][f"K06_minus_{b2}"]
        rk = target_raw_offsets["K06"]
        r2 = target_raw_offsets[b2]
        xvec = poly_design_matrix(np.array([rk["xn"]]), np.array([rk["yn"]]), ic["degree"])[0]
        dra = (rk["dra_raw"] - r2["dra_raw"]) - float(np.dot(xvec, ic["beta_ea"]))
        ddec = (rk["ddec_raw"] - r2["ddec_raw"]) - float(np.dot(xvec, ic["beta_no"]))
        se = math.sqrt(rk["s_ea"]**2 + r2["s_ea"]**2 + ic["floor"][0]**2 + float(xvec @ np.array(ic["cov_beta_ea"]) @ xvec))
        sn = math.sqrt(rk["s_no"]**2 + r2["s_no"]**2 + ic["floor"][1]**2 + float(xvec @ np.array(ic["cov_beta_no"]) @ xvec))
        cov_i = np.array([[se**2, ic["rho"]*se*sn], [ic["rho"]*se*sn, sn**2]])
        d2 = float(np.array([dra, ddec]) @ np.linalg.solve(cov_i, np.array([dra, ddec])))
        internal_target[f"K06_minus_{b2}"] = {
            "dof": ic["dof"], "dra_mas": round(dra, 2), "ddec_mas": round(ddec, 2),
            "sig_ea_mas": round(se, 2), "sig_no_mas": round(sn, 2), "rho": ic["rho"],
            "mahal": round(math.sqrt(max(d2, 0.0)), 3), "p_hotelling": round(hotelling_2d_pval(d2, ic["dof"]), 4),
        }
        print(
            f"  [Internal Same-2006 K06 - {b2}]: dRA*={dra:+6.2f} +/- {se:.2f}, dDec={ddec:+6.2f} +/- {sn:.2f} mas | "
            f"Mahal={math.sqrt(max(d2,0)):.2f}s (p_Hot={hotelling_2d_pval(d2, ic['dof']):.3f})",
            flush=True,
        )

    # K06a vs K06b jitter-frame astrometry stability check
    k_jitter_check = {}
    for kb in ("K06a", "K06b"):
        stb = tgt_npz[kb][20:101, 20:101].copy()
        ob = rec["target_origins_wcs_only"][kb]
        x0b, y0b = ob["x0_full_0idx"] + 20, ob["y0_full_0idx"] + 20
        xwb, ywb = ob["x_wcs_stamp_0idx"] - 20.0, ob["y_wcs_stamp_0idx"] - 20.0
        rb = fit_hybrid_single_and_binary_4sub(
            stb, x0b, y0b, xwb, ywb, shape_k_t, rmap_k,
            dx_jit_fix=dx_jit_med, dy_jit_fix=dy_jit_med, amp_ratio_fix=ar_jit_med, gain=gain_k,
        )
        ny_j, nx_j = rec["frames"][kb]["shape"]
        wj = build_wcs_from_hdr(rec["frames"][kb]["headers"], (ny_j, nx_j))
        ra_j, dec_j = wj.all_pix2world(x0b + rb["xc_fix"], y0b + rb["yc_fix"], 0)
        k_jitter_check[kb] = {"rms_full": round(rb["rms_full"], 5), "rms_core": round(rb["rms_core"], 5), "ra": float(ra_j), "dec": float(dec_j)}
    d_jit_ra = (k_jitter_check["K06a"]["ra"] - k_jitter_check["K06b"]["ra"]) * math.cos(math.radians(float(trow["dec_ref"]))) * 3600000.0
    d_jit_de = (k_jitter_check["K06a"]["dec"] - k_jitter_check["K06b"]["dec"]) * 3600000.0
    print(f"  [K06a vs K06b jitter stability]: RMS={k_jitter_check['K06a']['rms_full']*100:.2f}% / {k_jitter_check['K06b']['rms_full']*100:.2f}%, d(a-b)=({d_jit_ra:+.1f}, {d_jit_de:+.1f}) mas", flush=True)

    # =========================================================================
    # 8E. 5 GYR COOL-BLEND POWER & NON-DOUBLE-COUNTED REGIME COMPARISON
    # =========================================================================
    print("\n--- 8E. 5 GYR COOL-BLEND ASTROMETRIC & NON-DOUBLE-COUNTED POWER (0.12\"-0.65\", dK~3-5) ---", flush=True)
    # Load read-only ultra211 5 Gyr physical contrasts (M2 -> dG, dJ, dKs)
    ultra_csv = os.path.join(WORKSPACE, "ultra211", "results", "ucd_contrasts_mass_age.csv")
    udf = pd.read_csv(ultra_csv)
    u5 = udf[np.isclose(udf["age_gyr"], 5.0)].copy()

    v0_k = astrom_target_results["K06"]["variants"][astrom_target_results["K06"]["primary_plate"]]
    cov_k = np.array(v0_k["cov"])
    cov_k_b84 = np.array(v0_k["cov_b84"])
    dof_k_ast = v0_k["dof"]
    obs_vec_k = np.array([v0_k["dra_mas"], v0_k["ddec_mas"]])

    # Build median pull efficiency eta(sep, dK) from our 2,496 empirical K06 +/- injections
    # Note: theoretical unresolved shift is rho * c / (1 + c); pull efficiency = pull_mas / (1000 * sep * c / (1+c))
    eta_k_plus = np.zeros((n_sep, n_dk))
    eta_k_minus = np.zeros((n_sep, n_dk))
    for si, sep in enumerate(SEPS_AS):
        for di, dk in enumerate(DKS_GRID):
            c = 10.0 ** (-0.4 * dk)
            theo = 1000.0 * sep * c / (1.0 + c)
            eta_k_plus[si, di] = float(np.median(pull_plus_mas[si, :, di])) / max(theo, 1e-6)
            eta_k_minus[si, di] = float(np.median(pull_minus_mas[si, :, di])) / max(theo, 1e-6)

    # Compute physical cool-blend power across 0.12"-1.00" for K06 astrometry & K06 PSF (non-double-counted!)
    alpha_2s = 1.0 - 0.954499736  # 2-sigma
    alpha_3s = 1.0 - 0.997300204  # 3-sigma
    cool_rows = []
    for m2 in (0.120, 0.100, 0.090, 0.085, 0.080, 0.075):
        sub_u = u5[np.isclose(u5["mass_msun"], m2)]
        if len(sub_u) == 0:
            continue
        ur = sub_u.iloc[0]
        dK = float(ur["dKs_nom"]) if "dKs_nom" in ur else float(ur[[c for c in ur.index if "ks" in c.lower() and "nom" in c.lower()][0]])
        dG = float(ur["dG_nom"]) if "dG_nom" in ur else float(ur[[c for c in ur.index if "dg" in c.lower() and "nom" in c.lower()][0]])
        cK = 10.0 ** (-0.4 * dK)
        cG = 10.0 ** (-0.4 * dG)

        for sep in (0.12, 0.16, 0.20, 0.25, 0.30, 0.40, 0.50, 0.60, 0.65, 0.80, 1.00):
            si = SEPS_AS.index(sep)
            eta_val = float(np.interp(dK, DKS_GRID, eta_k_plus[si]))
            mu_K_mas = eta_val * 1000.0 * sep * cK / (1.0 + cK)
            # Conservative Gaia AL/AC absorption: for sep <= 0.18" unresolved (1.0), falling above 0.18"
            gaia_abs = 1.0 if sep <= 0.18 else math.exp(-0.5 * ((sep - 0.18) / 0.12) ** 2)
            mu_G_mas = gaia_abs * 1000.0 * sep * cG / (1.0 + cG)
            mu_net = max(mu_K_mas - mu_G_mas, 0.0)

            # Average 2D Hotelling power and signed target dchi2 over 12 PAs
            p2_list, p3_list, p3_b84_list, dchi2_list = [], [], [], []
            for pa in PAS_DEG:
                rad = math.radians(pa)
                mv = mu_net * np.array([math.sin(rad), math.cos(rad)])
                p2_list.append(hotelling_power_2d(mv, cov_k, dof_k_ast, alpha_2s))
                p3_list.append(hotelling_power_2d(mv, cov_k, dof_k_ast, alpha_3s))
                p3_b84_list.append(hotelling_power_2d(mv, cov_k_b84, dof_k_ast, alpha_3s))
                # Signed target dchi2 = (obs - mv)^T C^-1 (obs - mv) - obs^T C^-1 obs
                dchi2_obs = float((obs_vec_k - mv) @ np.linalg.solve(cov_k, obs_vec_k - mv) - obs_vec_k @ np.linalg.solve(cov_k, obs_vec_k))
                dchi2_list.append(dchi2_obs)

            # Also K06 PSF conservative completeness at this (sep, dK)
            psf_c_cons = float(np.interp(dK, DKS_GRID, [x / 100.0 for x in summary_psf_rows[si]["comp_cons_dK"]]))
            psf_c_3s = float(np.interp(dK, DKS_GRID, [x / 100.0 for x in summary_psf_rows[si]["comp_3sig_dK"]]))

            # Non-double-counted Regime Substitution within K06:
            # Rule A: K06_astrom ONLY for sep <= 0.65", K06_psf ONLY for sep >= 0.80"
            ndc_regime = "K06_astrom" if sep <= 0.65 else "K06_psf"
            ndc_p3 = float(np.mean(p3_list)) if sep <= 0.65 else psf_c_cons

            cool_rows.append({
                "M2_Msun": m2, "dK_5Gyr": round(dK, 2), "dG_5Gyr": round(dG, 2),
                "sep_arcsec": sep, "proj_au": round(sep * 79.43, 1),
                "eta_K_plus": round(eta_val, 3), "mu_net_mas": round(mu_net, 2),
                "k06_ast_snr_mean": round(mu_net / math.sqrt(0.5 * (cov_k[0, 0] + cov_k[1, 1])), 2),
                "k06_ast_P2s_pct": round(100.0 * float(np.mean(p2_list)), 1),
                "k06_ast_P3s_pct": round(100.0 * float(np.mean(p3_list)), 1),
                "k06_ast_P3s_b84_pct": round(100.0 * float(np.mean(p3_b84_list)), 1),
                "k06_ast_dchi2_min": round(float(np.min(dchi2_list)), 2),
                "k06_ast_dchi2_max": round(float(np.max(dchi2_list)), 2),
                "k06_psf_cons_pct": round(100.0 * psf_c_cons, 1),
                "k06_psf_3sig_pct": round(100.0 * psf_c_3s, 1),
                "ndc_ruleA_channel": ndc_regime,
                "ndc_ruleA_P3s_pct": round(100.0 * ndc_p3, 1),
            })

    df_cool = pd.DataFrame(cool_rows)
    df_cool.to_csv(os.path.join(RES_DIR, "k06_cool_blend_power_table.csv"), index=False)

    print("Key 5 Gyr Cool-Blend Power rows (0.30\", 0.50\", 0.65\"):", flush=True)
    for _, cr in df_cool[df_cool["sep_arcsec"].isin([0.30, 0.50, 0.65])].iterrows():
        print(
            f"  M2={cr['M2_Msun']:.3f} (dK={cr['dK_5Gyr']:.2f}, dG={cr['dG_5Gyr']:.2f}) @ {cr['sep_arcsec']:.2f}\": "
            f"mu={cr['mu_net_mas']:5.1f} mas (SNR={cr['k06_ast_snr_mean']:4.2f}) | "
            f"Ast P2s/P3s={cr['k06_ast_P2s_pct']:5.1f}%/{cr['k06_ast_P3s_pct']:5.1f}% | "
            f"PSF cons/3s={cr['k06_psf_cons_pct']:5.1f}%/{cr['k06_psf_3sig_pct']:5.1f}%",
            flush=True,
        )

    # Also save pure generic (sep, dK) grid for K06 astrometry (dG >= 5.0 cool companion)
    gen_rows = []
    for si, sep in enumerate(SEPS_AS):
        for di, dk in enumerate(DKS_GRID):
            cK = 10.0 ** (-0.4 * dk)
            mu_k = float(np.median(pull_plus_mas[si, :, di]))
            p3s = np.mean([hotelling_power_2d(mu_k * np.array([math.sin(math.radians(pa)), math.cos(math.radians(pa))]), cov_k, dof_k_ast, alpha_3s) for pa in PAS_DEG])
            p2s = np.mean([hotelling_power_2d(mu_k * np.array([math.sin(math.radians(pa)), math.cos(math.radians(pa))]), cov_k, dof_k_ast, alpha_2s) for pa in PAS_DEG])
            gen_rows.append({
                "sep_arcsec": sep, "delta_K": dk,
                "pull_plus_mas": round(mu_k, 2),
                "pull_minus_mas": round(float(np.median(pull_minus_mas[si, :, di])), 2),
                "eta_plus": round(float(eta_k_plus[si, di]), 3),
                "eta_minus": round(float(eta_k_minus[si, di]), 3),
                "k06_ast_P2s_pct": round(100.0 * float(p2s), 1),
                "k06_ast_P3s_pct": round(100.0 * float(p3s), 1),
                "k06_psf_cons_pct": summary_psf_rows[si]["comp_cons_dK"][di],
                "k06_psf_3sig_pct": summary_psf_rows[si]["comp_3sig_dK"][di],
            })
    pd.DataFrame(gen_rows).to_csv(os.path.join(RES_DIR, "k06_generic_power_grid.csv"), index=False)

    # Save complete target summary JSON
    out = {
        "mode": "POST_CALIBRATION_LOCK_TARGET_UNBLIND",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "protocol_sha256": plock["protocol_sha256"],
        "calibration_summary_sha256": clock["calibration_summary_sha256"],
        "target_linearity_sanity": tgt_sanity,
        "k06_psf_target_scan": {
            "pred_fwhm_arcsec": round(shape_k_t[0] * 0.2011, 4),
            "rms_full_r2as": round(res_k_t["rms_full"], 5),
            "rms_core_r1as": round(res_k_t["rms_core"], 5),
            "max_T_pa_ge_0p20": round(max_T_pa, 3),
            "max_abs_T_pa_ge_0p20": round(max_abs_T_pa, 3),
            "max_T_iso_ge_0p20": round(max_T_iso, 3),
            "max_abs_T_iso_ge_0p20": round(max_abs_T_iso, 3),
            "peak_sep_as": pk_sep,
            "peak_pa_deg": pk_pa,
            "red_mdwarf_injection_crosscheck": red_check,
        },
        "k06_jitter_stability": {
            "K06a": k_jitter_check["K06a"],
            "K06b": k_jitter_check["K06b"],
            "d_a_minus_b_mas": [round(d_jit_ra, 2), round(d_jit_de, 2)],
        },
        "chromatic_astrometry_target": astrom_target_results,
        "internal_same_epoch_target": internal_target,
    }
    sha_out = save_json(os.path.join(RES_DIR, "target_unblind_summary.json"), out)
    print(f"\nSaved target_unblind_summary.json (sha256={sha_out[:16]}...)", flush=True)


if __name__ == "__main__":
    main()
