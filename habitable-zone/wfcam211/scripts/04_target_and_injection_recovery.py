#!/usr/bin/env python3
"""Step 5: Evaluate EPIC 211904757 / TIC 175264879 with the frozen Hybrid v1.1 same-exposure
Cam 3 PSF model, perform full artificial + and - companion injections with proper 14-parameter
joint binary PSF refits, compute conservative PA-dependent completeness (for direct orbital
simulation), cross-check on Held-Out Audit controls and sensitivity variants, and quantify
incremental power vs prior single-cutout azimuthal-median UKIRT analysis.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates, shift as nd_shift
from scipy.stats import t as student_t

sys.path.insert(0, str(Path("./wfcam211/scripts").resolve()))
import wfcam_psf_core as core

ROOT = Path("./wfcam211")
DATA_DIR = ROOT / "data"
RES_DIR = ROOT / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)

TARGET_FITS = Path("./image211/data/exofop_ukirt/211904757I-kc20160122.fits")
DIST_PC = 79.426  # Gaia DR4 parallax = 12.59034 mas

lock = json.loads((ROOT / "protocol.lock.json").read_text())
cal_v11 = json.loads((RES_DIR / "psf_training_and_audit_v11.json").read_text())
print(f"Running Step 5 under locked Protocol {lock['version']} ({lock['sha256'][:16]}...)")

with fits.open(TARGET_FITS) as hdul:
    wcs_cam3 = WCS(hdul[1].header)

# 1. Load trained Hybrid v1.1 model (frozen from 14 Train stars ONLY)
m_npz = np.load(DATA_DIR / "trained_hybrid_v11_model.npz")
model_v11 = {
    "remp": m_npz["remp"],
    "remp_du": m_npz["remp_du"],
    "remp_dv": m_npz["remp_dv"],
    "betas": {
        "fwhm": m_npz["beta_fwhm"].tolist(),
        "e1": m_npz["beta_e1"].tolist(),
        "e2": m_npz["beta_e2"].tolist(),
        "beta": m_npz["beta_beta"].tolist(),
    },
    "use_spatial": bool(m_npz["use_spatial"][0]),
    "use_color": bool(m_npz["use_color"][0]),
}

star_df = pd.read_csv(DATA_DIR / "cam3_same_exposure_stars.csv")
clean_df = pd.read_csv(DATA_DIR / "clean_train_audit_split.csv")
stamps_raw = dict(np.load(DATA_DIR / "cam3_stamps_121x121_f32.npz"))

t_row = star_df[star_df["role_source"] == "TARGET"].iloc[0]
t_xfull, t_yfull = float(t_row["x_full_cam3"]), float(t_row["y_full_cam3"])
t_bprp = float(t_row["bp_rp"])
t_sub, t_sky, t_sky_rms = core.prep_substamp_from_full(stamps_raw["EPIC_211904757"])

J_targ = core.local_jacobian_arcsec_per_pix(wcs_cam3, t_xfull, t_yfull)
J_targ_inv = np.linalg.inv(J_targ)
scale_geom = math.sqrt(abs(np.linalg.det(J_targ)))

# Predict frozen Hybrid v1.1 PSF at EPIC 211904757
pp_targ = core.predict_hybrid_psf_at(model_v11, t_xfull, t_yfull, t_bprp)
print(f"\nPredicted Hybrid v1.1 PSF at EPIC 211904757 ({t_xfull:.1f}, {t_yfull:.1f}): "
      f"FWHM={pp_targ['fwhm_pix']:.3f} pix ({pp_targ['fwhm_pix']*scale_geom:.3f}\"), "
      f"e=({pp_targ['e1']:+.3f},{pp_targ['e2']:+.3f}), beta={pp_targ['beta']:.2f}")

# 2. Target Single-Star Fit + Full 11 sep x 12 PA Binary PSF Refits (Uninjected)
sf_targ = core.fit_single_4sub_hybrid(t_sub, t_sky_rms, pp_targ)
pk_t = float(np.max(sf_targ["mod"]))
t_rms_core = float(np.sqrt(np.mean(sf_targ["resid"][core.CORE_MASK] ** 2)) / pk_t * 100.0)
t_rms_full = float(np.sqrt(np.mean(sf_targ["resid"][core.FULL_MASK] ** 2)) / pk_t * 100.0)
t_max_abs = float(np.max(np.abs(sf_targ["resid"][core.FULL_MASK])) / pk_t * 100.0)
t_chi2r = float(sf_targ["chi2"] / (int(np.sum(core.FIT_MASK)) - 13))
print(f"EPIC 211904757 single-star fit: A_mean={sf_targ['A_mean']:.1f}, sky_rms={t_sky_rms:.2f}, "
      f"RMS_core={t_rms_core:.3f}%, RMS_full={t_rms_full:.3f}%, max_abs={t_max_abs:.2f}%, chi2r={t_chi2r:.2f}")

cal_by_sep = {r["sep_arcsec"]: r for r in cal_v11["calibration_by_sep"]}
pa_sys_map = cal_v11["pa_dependent_sigma_sys"]

targ_uninj_rows = []
print("\n=== EPIC 211904757 UNINJECTED BINARY PSF REFIT SCAN (11 seps x 12 PAs) ===")
print(f"{'Sep\"':>5s} {'sig_phot':>8s} {'sig_sys':>8s} {'max_c+':>8s} {'min_c-':>8s} {'max|T|':>7s} {'maxT+':>7s} {'bestPA':>6s} {'tau_3s':>6s} {'tau_c':>6s}")
for sep in core.SEPS_ARCSEC:
    crow = cal_by_sep[sep]
    sig_sys_iso = crow["sigma_sys_adopted"]
    tau_3s = crow["tau_3sig_cal"]
    tau_c = crow["tau_cons_clean"]
    tau_all8 = crow["tau_cons_all8"]
    sep_rows = []
    for pa in core.PAS_DEG:
        d_xi = sep * math.sin(math.radians(pa))
        d_eta = sep * math.cos(math.radians(pa))
        off_x, off_y = [float(v) for v in (J_targ_inv @ np.array([d_xi, d_eta]))]
        bf = core.fit_binary_4sub_hybrid(t_sub, t_sky_rms, pp_targ, off_x, off_y, single_fit=sf_targ)
        sig_sys_pa = float(pa_sys_map[f"{sep:.2f}"][str(int(pa))])
        sig_tot_iso = math.hypot(bf["sig_c_phot"], sig_sys_iso)
        sig_tot_pa = math.hypot(bf["sig_c_phot"], sig_sys_pa)
        T_iso = bf["c_hat"] / sig_tot_iso
        T_pa = bf["c_hat"] / sig_tot_pa
        rec = {
            "sep_arcsec": sep,
            "sep_au": round(sep * DIST_PC, 1),
            "pa_deg": pa,
            "off_x_pix": round(off_x, 4),
            "off_y_pix": round(off_y, 4),
            "c_hat": bf["c_hat"],
            "sig_c_phot": bf["sig_c_phot"],
            "sig_sys_iso": sig_sys_iso,
            "sig_sys_pa": sig_sys_pa,
            "sig_tot_iso": sig_tot_iso,
            "sig_tot_pa": sig_tot_pa,
            "T_iso": T_iso,
            "T_pa": T_pa,
            "dchi2": bf["dchi2"],
            "tau_3sig": tau_3s,
            "tau_cons": tau_c,
            "tau_cons_all8": tau_all8,
        }
        targ_uninj_rows.append(rec)
        sep_rows.append(rec)
    c_arr = np.array([r["c_hat"] for r in sep_rows])
    t_arr = np.array([r["T_iso"] for r in sep_rows])
    sp_med = float(np.median([r["sig_c_phot"] for r in sep_rows]))
    imax = int(np.argmax(t_arr))
    print(f"{sep:5.2f} {sp_med:8.5f} {sig_sys_iso:8.5f} {np.max(c_arr):+8.4f} {np.min(c_arr):+8.4f} "
          f"{np.max(np.abs(t_arr)):7.2f} {t_arr[imax]:+7.2f} {sep_rows[imax]['pa_deg']:6.0f} {tau_3s:6.2f} {tau_c:6.2f}")

targ_uninj_df = pd.DataFrame(targ_uninj_rows)
targ_uninj_df.to_csv(RES_DIR / "target_uninjected_binary_scan.csv", index=False)

# 3. Build Anti-Inverse-Crime Empirical Injection PSFs from INDEPENDENT real same-exposure neighbors!
#    Primary: EPIC_211905604 (71.7" from target, K=11.36, SNR=1123, independent real star!)
#    Color-matched check: EPIC_211904735 (85.8" from target, BP-RP=2.56, Held-Out Red M-dwarf!)
def build_single_star_emp_psf(sid):
    sub_s, _, srms_s = core.prep_substamp_from_full(stamps_raw[sid])
    mf = core.fit_star_moffat_4sub(sub_s, srms_s)
    ell = float(np.clip(math.hypot(mf["e1"], mf["e2"]), 0.0, 0.4))
    th = 0.5 * math.atan2(mf["e2"], mf["e1"])
    ab = mf["fwhm"] / (2.0 * math.sqrt(2.0 ** (1.0 / mf["beta"]) - 1.0))
    ax = ab / math.sqrt(1.0 - ell)
    ay = ab * math.sqrt(1.0 - ell)
    # Build smooth empirical residual map from THIS real star's own 4 sub-exposures
    num = np.zeros_like(core.GGX)
    den = np.zeros_like(core.GGX)
    sig_k = 0.75
    for k, pm in enumerate(core.PAR_MASKS_FIT):
        Ak, xk, yk = mf["sub_fits"][k]
        mv, _, _ = core.moffat_val_and_grad(core.UU[pm], core.VV[pm], xk, yk, ax, ay, th, mf["beta"])
        rn = (sub_s[pm] - (mf["b"] + Ak * mv)) / Ak
        ux = core.UU[pm] - xk
        uy = core.VV[pm] - yk
        for xi, yi, vi in zip(ux, uy, rn):
            if abs(xi) > 14.5 or abs(yi) > 14.5:
                continue
            ixc = int(round((xi + 15.0) * 2.0))
            iyc = int(round((yi + 15.0) * 2.0))
            x1, x2 = max(0, ixc - 3), min(61, ixc + 4)
            y1, y2 = max(0, iyc - 3), min(61, iyc + 4)
            kw = np.exp(-0.5 * ((core.GGX[y1:y2, x1:x2] - xi) ** 2 + (core.GGY[y1:y2, x1:x2] - yi) ** 2) / (sig_k ** 2))
            num[y1:y2, x1:x2] += kw * vi
            den[y1:y2, x1:x2] += kw
    remp = np.where(den > 1e-12, num / np.maximum(den, 1e-12), 0.0)
    remp *= np.clip((14.5 - core.GRR) / 2.5, 0.0, 1.0)
    remp_dv, remp_du = np.gradient(remp, 0.5)
    # Normalize peak-to-flux ratio so flux inside r<=10 matches pp_targ!
    p_s = {"ax": ax, "ay": ay, "th": th, "beta": mf["beta"], "remp": remp, "remp_du": remp_du, "remp_dv": remp_dv}
    v_s, _, _ = core.eval_hybrid_val_and_grad(core.UU, core.VV, 0.0, 0.0, p_s)
    v_t, _, _ = core.eval_hybrid_val_and_grad(core.UU, core.VV, 0.0, 0.0, pp_targ)
    p_s["flux_scale_to_targ"] = float(np.sum(v_t[core.FULL_MASK]) / np.sum(v_s[core.FULL_MASK]))
    return p_s


inj_psf_5604 = build_single_star_emp_psf("EPIC_211905604")
inj_psf_4735 = build_single_star_emp_psf("EPIC_211904735")
inj_psf_model = dict(pp_targ)
inj_psf_model["flux_scale_to_targ"] = 1.0
print(f"\nBuilt independent real empirical injection PSFs: "
      f"EPIC_211905604 (flux_norm={inj_psf_5604['flux_scale_to_targ']:.4f}), "
      f"EPIC_211904735 (flux_norm={inj_psf_4735['flux_scale_to_targ']:.4f})")


def inject_companion_4sub(base_sub, single_fit_base, inj_psf, off_x, off_y, c_signed, rng=None):
    """Inject a +/- companion at exact offset (off_x, off_y) across all 4 microstep sub-lattices
    with exact flux ratio c_signed (scaled by flux_scale_to_targ) and optional Poisson shot noise.
    """
    out = base_sub.copy()
    fscale = inj_psf["flux_scale_to_targ"]
    st = single_fit_base["state"]
    for k, pm in enumerate(core.PAR_MASKS_ALL):
        xk, yk, Ak = st[3 * k], st[3 * k + 1], st[3 * k + 2]
        pv, _, _ = core.eval_hybrid_val_and_grad(core.UU[pm], core.VV[pm], xk + off_x, yk + off_y, inj_psf)
        add_adu = c_signed * Ak * fscale * pv
        if rng is not None and c_signed > 0:
            # Realistic photon shot noise for positive companion flux
            shot_std = np.sqrt(np.maximum(add_adu, 0.0) / core.GAIN_EFF)
            add_adu = add_adu + rng.normal(0.0, shot_std)
        out[pm] += add_adu
    return out


# 4. FULL + AND - ARTIFICIAL COMPANION INJECTION-RECOVERY ON EPIC 211904757!
#    Grid: 11 seps x 12 PAs x 10 contrasts (1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5) x 2 signs (+/-)
#    Proper FULL refits (M1 + M2) on every single injection!
DMAG_GRID = [1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5]
rng = np.random.default_rng(20160122)

# Load empirical Audit null standardized residuals for non-parametric conservative completeness convolution
audit_grid_v11 = pd.read_csv(RES_DIR / "audit_controls_grid_v11.csv")
oos22_grid_v11 = pd.read_csv(RES_DIR / "oos22_controls_grid_v11.csv")

print("\n=== RUNNING FULL + AND - INJECTION-RECOVERY ON EPIC 211904757 (11 seps x 12 PAs x 10 dK x +/-) ===")
cell_rows = []
uninj_lookup = {(r["sep_arcsec"], r["pa_deg"]): r for r in targ_uninj_rows}

for sep in core.SEPS_ARCSEC:
    crow = cal_by_sep[sep]
    sig_sys_iso = crow["sigma_sys_adopted"]
    tau_3s = crow["tau_3sig_cal"]
    tau_c = crow["tau_cons_clean"]
    tau_all8 = crow["tau_cons_all8"]
    df_eff = crow["df_eff"]

    # Empirical standardized null T distribution across Audit controls at this separation
    aud_sep = audit_grid_v11[audit_grid_v11["sep_arcsec"] == sep]
    t_null_aud = aud_sep["c_hat"].values / np.sqrt(aud_sep["sig_c_phot"].values ** 2 + sig_sys_iso ** 2)

    for pa in core.PAS_DEG:
        u0 = uninj_lookup[(sep, pa)]
        off_x, off_y = u0["off_x_pix"], u0["off_y_pix"]
        c0 = u0["c_hat"]
        T0_pa = u0["T_pa"]
        sig_sys_pa = u0["sig_sys_pa"]

        for dk in DMAG_GRID:
            c_inj = 10.0 ** (-0.4 * dk)

            # +c injection with FULL M1 + M2 refit
            img_p = inject_companion_4sub(t_sub, sf_targ, inj_psf_5604, off_x, off_y, +c_inj, rng=rng)
            sf_p = core.fit_single_4sub_hybrid(img_p, t_sky_rms, pp_targ)
            bf_p = core.fit_binary_4sub_hybrid(img_p, t_sky_rms, pp_targ, off_x, off_y, single_fit=sf_p)

            # -c injection with FULL M1 + M2 refit
            img_m = inject_companion_4sub(t_sub, sf_targ, inj_psf_5604, off_x, off_y, -c_inj, rng=None)
            sf_m = core.fit_single_4sub_hybrid(img_m, t_sky_rms, pp_targ)
            bf_m = core.fit_binary_4sub_hybrid(img_m, t_sky_rms, pp_targ, off_x, off_y, single_fit=sf_m)

            c_p, c_m = bf_p["c_hat"], bf_m["c_hat"]
            sig_tot_p_pa = math.hypot(bf_p["sig_c_phot"], sig_sys_pa)
            sig_tot_m_pa = math.hypot(bf_m["sig_c_phot"], sig_sys_pa)
            sig_tot_p_iso = math.hypot(bf_p["sig_c_phot"], sig_sys_iso)
            sig_tot_m_iso = math.hypot(bf_m["sig_c_phot"], sig_sys_iso)

            T_p_pa = c_p / sig_tot_p_pa
            T_m_pa = c_m / sig_tot_m_pa
            T_p_iso = c_p / sig_tot_p_iso
            T_m_iso = c_m / sig_tot_m_iso

            # Differential & one-sided throughputs
            tput_diff = (c_p - c_m) / (2.0 * c_inj)
            tput_plus = (c_p - c0) / c_inj
            tput_minus = (c0 - c_m) / c_inj
            # Guard against unphysical negative-core holes when injecting -c >= 0.15 inside <= 0.40"
            if sep <= 0.40 and c_inj > 0.15:
                tput_cons = max(0.0, tput_plus)
            else:
                tput_cons = max(0.0, min(tput_plus, tput_minus, tput_diff))
            asym_frac = abs((c_p + c_m) - 2.0 * c0) / (2.0 * c_inj)

            # Direct target recovery indicators (using conservative PA-dependent sigma_tot_pa!)
            rec_p_cons = int(T_p_pa >= tau_c)
            rec_m_cons = int(T_m_pa <= -tau_c)
            rec_both_cons = int(rec_p_cons and rec_m_cons)
            rec_p_all8 = int(T_p_pa >= tau_all8)
            rec_m_all8 = int(T_m_pa <= -tau_all8)
            rec_p_3s = int(T_p_pa >= tau_3s)
            rec_m_3s = int(T_m_pa <= -tau_3s)
            rec_both_3s = int(rec_p_3s and rec_m_3s)

            # Conservative probabilistic PA-dependent completeness:
            # Signal SNR contributed by companion = conservative throughput * c_inj / sig_tot_pa,
            # penalized by any negative local target residual min(0, T0_pa) (never rewarded by positive noise!)
            # Evaluated with BOTH Student-t(df=df_eff) tail AND empirical Audit null CDF, taking the MINIMUM (most conservative)!
            snr_sig_pa = (tput_cons * c_inj) / sig_tot_p_pa + min(0.0, T0_pa)
            # Probability that snr_sig_pa + Z_null >= tau
            p_stud_cons = float(student_t.cdf(snr_sig_pa - tau_c, df=min(df_eff, 30)))
            p_emp_cons = float(np.mean((snr_sig_pa + t_null_aud) >= tau_c))
            comp_pa_cons = min(p_stud_cons, p_emp_cons)

            p_stud_all8 = float(student_t.cdf(snr_sig_pa - tau_all8, df=min(df_eff, 30)))
            p_emp_all8 = float(np.mean((snr_sig_pa + t_null_aud) >= tau_all8))
            comp_pa_all8 = min(p_stud_all8, p_emp_all8)

            p_stud_3s = float(student_t.cdf(snr_sig_pa - tau_3s, df=min(df_eff, 30)))
            p_emp_3s = float(np.mean((snr_sig_pa + t_null_aud) >= tau_3s))
            comp_pa_3s = min(p_stud_3s, p_emp_3s)

            cell_rows.append({
                "sep_arcsec": sep,
                "sep_au": round(sep * DIST_PC, 1),
                "pa_deg": pa,
                "delta_K": dk,
                "c_inj": round(c_inj, 6),
                "c_uninj": round(c0, 6),
                "c_rec_plus": round(c_p, 6),
                "c_rec_minus": round(c_m, 6),
                "sig_tot_pa": round(sig_tot_p_pa, 6),
                "sig_tot_iso": round(sig_tot_p_iso, 6),
                "T_uninj_pa": round(T0_pa, 3),
                "T_plus_pa": round(T_p_pa, 3),
                "T_minus_pa": round(T_m_pa, 3),
                "tput_diff": round(tput_diff, 4),
                "tput_plus": round(tput_plus, 4),
                "tput_minus": round(tput_minus, 4),
                "tput_cons": round(tput_cons, 4),
                "pm_asym_frac": round(asym_frac, 4),
                "tau_3sig": tau_3s,
                "tau_cons": tau_c,
                "tau_cons_all8": tau_all8,
                "rec_target_plus_cons": rec_p_cons,
                "rec_target_minus_cons": rec_m_cons,
                "rec_target_both_cons": rec_both_cons,
                "rec_target_plus_all8": rec_p_all8,
                "rec_target_both_3sig": rec_both_3s,
                "comp_pa_cons": round(comp_pa_cons, 4),
                "comp_pa_all8": round(comp_pa_all8, 4),
                "comp_pa_3sig": round(comp_pa_3s, 4),
            })

    # Print compact progress summary per separation
    s_df = pd.DataFrame([r for r in cell_rows if r["sep_arcsec"] == sep])
    tp_med = float(s_df[s_df["delta_K"] == 2.5]["tput_diff"].median())
    asym_med = float(s_df[s_df["delta_K"] == 2.5]["pm_asym_frac"].median())
    c_str = " ".join(f"dK{dk:.1f}:{s_df[s_df['delta_K']==dk]['comp_pa_cons'].mean()*100:4.0f}%" for dk in [1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0])
    print(f"  sep={sep:4.2f}\" (tput={tp_med:.2f}, asym={asym_med:.3f}): {c_str}")

grid_df = pd.DataFrame(cell_rows)
grid_df.to_csv(RES_DIR / "target_pa_completeness_grid.csv", index=False)

# 5. Sensitivity Checks:
#    (A) Red M-dwarf neighbor injection PSF (EPIC_211904735, BP-RP=2.56) vs EPIC_211905604 vs Model PSF
#    (B) Direct +/- injection recovery on the 8 Held-Out Audit controls (checking conservative calibration!)
print("\n=== SENSITIVITY CHECK A: INJECTION PSF CHOICE (5604 vs Red M-dwarf 4735 vs Model PSF) ===")
sens_inj = []
for sep, dk in [(0.30, 1.5), (0.50, 2.5), (0.75, 3.0), (1.00, 3.5), (1.50, 4.5), (2.00, 4.5)]:
    c_inj = 10.0 ** (-0.4 * dk)
    row_s = {"sep_arcsec": sep, "delta_K": dk}
    for pname, ipsf in [("emp_5604", inj_psf_5604), ("emp_red_4735", inj_psf_4735), ("model_psf", inj_psf_model)]:
        tputs, recs_p, recs_m = [], [], []
        sig_sys_iso = cal_by_sep[sep]["sigma_sys_adopted"]
        tau_c = cal_by_sep[sep]["tau_cons_clean"]
        for pa in core.PAS_DEG[::2]:  # 6 PAs
            u0 = uninj_lookup[(sep, pa)]
            ox, oy = u0["off_x_pix"], u0["off_y_pix"]
            sig_sys_pa = u0["sig_sys_pa"]
            ip = inject_companion_4sub(t_sub, sf_targ, ipsf, ox, oy, +c_inj, rng=None)
            bfp = core.fit_binary_4sub_hybrid(ip, t_sky_rms, pp_targ, ox, oy, single_fit=core.fit_single_4sub_hybrid(ip, t_sky_rms, pp_targ))
            im = inject_companion_4sub(t_sub, sf_targ, ipsf, ox, oy, -c_inj, rng=None)
            bfm = core.fit_binary_4sub_hybrid(im, t_sky_rms, pp_targ, ox, oy, single_fit=core.fit_single_4sub_hybrid(im, t_sky_rms, pp_targ))
            tputs.append((bfp["c_hat"] - bfm["c_hat"]) / (2.0 * c_inj))
            recs_p.append(int(bfp["c_hat"] / math.hypot(bfp["sig_c_phot"], sig_sys_pa) >= tau_c))
            recs_m.append(int(bfm["c_hat"] / math.hypot(bfm["sig_c_phot"], sig_sys_pa) <= -tau_c))
        row_s[f"{pname}_tput"] = round(float(np.median(tputs)), 3)
        row_s[f"{pname}_rec_both"] = round(float(np.mean([a and b for a, b in zip(recs_p, recs_m)])), 3)
    sens_inj.append(row_s)
    print(f"  sep={sep:4.2f}\" dK={dk:.1f}: tput 5604={row_s['emp_5604_tput']:.3f} | red4735={row_s['emp_red_4735_tput']:.3f} | model={row_s['model_psf_tput']:.3f} || "
          f"rec_both: {row_s['emp_5604_rec_both']:.2f} / {row_s['emp_red_4735_rec_both']:.2f} / {row_s['model_psf_rec_both']:.2f}")

print("\n=== SENSITIVITY CHECK B: DIRECT +/- INJECTIONS ON BRIGHTEST HELD-OUT AUDIT CONTROLS ===")
# Test on the 3 brightest Audit controls (FIELD_659494156742749056 SNR=1000, EPIC_211896811 SNR=400, EPIC_211904735 red M-dwarf SNR=192)
audit_inj_checks = []
audit_subset = clean_df[clean_df["star_id"].isin(["FIELD_659494156742749056", "EPIC_211896811", "EPIC_211904735"])]
for sep, dk in [(0.40, 2.0), (0.60, 2.5), (1.00, 3.5), (1.50, 4.0)]:
    c_inj = 10.0 ** (-0.4 * dk)
    tau_c = cal_by_sep[sep]["tau_cons_clean"]
    hits_p, hits_m, tot_n = 0, 0, 0
    for _, arow in audit_subset.iterrows():
        asub, _, asrms = core.prep_substamp_from_full(stamps_raw[arow["star_id"]])
        app = core.predict_hybrid_psf_at(model_v11, float(arow["x_full_cam3"]), float(arow["y_full_cam3"]), float(arow["bp_rp"]))
        asf = core.fit_single_4sub_hybrid(asub, asrms, app)
        Ja_inv = np.linalg.inv(core.local_jacobian_arcsec_per_pix(wcs_cam3, float(arow["x_full_cam3"]), float(arow["y_full_cam3"])))
        for pa in core.PAS_DEG[::2]:  # 6 PAs x 3 stars = 18 injections each sign
            d_xi = sep * math.sin(math.radians(pa))
            d_eta = sep * math.cos(math.radians(pa))
            ox, oy = [float(v) for v in (Ja_inv @ np.array([d_xi, d_eta]))]
            sig_sys_pa = float(pa_sys_map[f"{sep:.2f}"][str(int(pa))])
            ip = inject_companion_4sub(asub, asf, inj_psf_5604, ox, oy, +c_inj, rng=None)
            bfp = core.fit_binary_4sub_hybrid(ip, asrms, app, ox, oy, single_fit=core.fit_single_4sub_hybrid(ip, asrms, app))
            im = inject_companion_4sub(asub, asf, inj_psf_5604, ox, oy, -c_inj, rng=None)
            bfm = core.fit_binary_4sub_hybrid(im, asrms, app, ox, oy, single_fit=core.fit_single_4sub_hybrid(im, asrms, app))
            if bfp["c_hat"] / math.hypot(bfp["sig_c_phot"], sig_sys_pa) >= tau_c:
                hits_p += 1
            if bfm["c_hat"] / math.hypot(bfm["sig_c_phot"], sig_sys_pa) <= -tau_c:
                hits_m += 1
            tot_n += 1
    targ_pred = float(grid_df[(grid_df["sep_arcsec"] == sep) & (grid_df["delta_K"] == dk)]["comp_pa_cons"].mean())
    rec_a = {
        "sep_arcsec": sep, "delta_K": dk, "n_trials_per_sign": tot_n,
        "audit_emp_rec_plus": round(hits_p / tot_n, 3),
        "audit_emp_rec_minus": round(hits_m / tot_n, 3),
        "target_comp_pa_cons_mean": round(targ_pred, 3),
    }
    audit_inj_checks.append(rec_a)
    print(f"  sep={sep:4.2f}\" dK={dk:.1f}: Audit empirical (+={rec_a['audit_emp_rec_plus']:.2f}, -={rec_a['audit_emp_rec_minus']:.2f}) vs target comp_pa_cons={rec_a['target_comp_pa_cons_mean']:.2f}")

# 6. Build Distance-Contrast Summary Table (including PA min / median / max 50% & 90% limits!)
#    AND Apples-to-Apples Incremental Power Comparison vs Prior Azimuthal-Median UKIRT Analysis!
def interp_contrast_limit(dks, comps, thresh):
    """Find faintest delta_K where completeness >= thresh (linear interpolation)."""
    order = np.argsort(dks)
    dks = np.asarray(dks)[order]
    comps = np.asarray(comps)[order]
    if comps[0] < thresh:
        return None
    last_ok = float(dks[0])
    for i in range(len(dks)):
        if comps[i] >= thresh:
            last_ok = float(dks[i])
        else:
            if i > 0 and comps[i - 1] > comps[i]:
                return round(float(dks[i - 1] + (thresh - comps[i - 1]) / (comps[i] - comps[i - 1]) * (dks[i] - dks[i - 1])), 3)
            return round(last_ok, 3)
    return round(last_ok, 3)


# Reproduce exact prior UKIRT azimuthal-median contrast curve on the SAME read-only target FITS
# using the exact algorithm from ./image211/scripts/contrast_and_injection_recovery.py (Mawet 3s/5s + 16-PA inj-rec)
with fits.open(TARGET_FITS) as hdul:
    uk_raw = np.asarray(hdul[1].data, dtype=float)
ny_u, nx_u = uk_raw.shape
yy_u, xx_u = np.mgrid[:ny_u, :nx_u]
r_t_u = np.hypot(xx_u - 232.0, yy_u - 229.0)
r_se_u = np.hypot(xx_u - 305.4, yy_u - 260.7)
uk_sky = float(np.median(uk_raw[(r_t_u > 35) & (r_t_u < 110) & (r_se_u > 18)]))
uk_sub = uk_raw - uk_sky

# Exact azimuthal-median subtraction + Mawet small-sample noise from image211 script
def run_prior_azmed_benchmark():
    cx, cy = 232.0, 229.0
    for _ in range(8):
        ix, iy = int(round(cx)), int(round(cy))
        p = uk_sub[iy - 6:iy + 7, ix - 6:ix + 7]
        py, px = np.mgrid[iy - 6:iy + 7, ix - 6:ix + 7]
        w = np.exp(-0.5 * ((px - cx) ** 2 + (py - cy) ** 2) / 4.0) * np.maximum(p, 0.0)
        cx, cy = float(np.sum(w * px) / np.sum(w)), float(np.sum(w * py) / np.sum(w))

    # Crop 101x101 around target for fast exact az-median
    hc = 50
    ixc, iyc = int(round(cx)), int(round(cy))
    crop = uk_sub[iyc - hc:iyc + hc + 1, ixc - hc:ixc + hc + 1].copy()
    cxc, cyc = cx - (ixc - hc), cy - (iyc - hc)
    yy_c, xx_c = np.mgrid[:2 * hc + 1, :2 * hc + 1]

    def az_sub(im, x0, y0):
        rr = np.hypot(xx_c - x0, yy_c - y0)
        rg = np.arange(0.0, 30.0, 0.5)
        pr = np.array([float(np.median(im[np.abs(rr - r) <= 0.55])) for r in rg])
        return im - np.interp(rr, rg, pr, left=pr[0], right=0.0)

    def ap_sum(im, x0, y0, rap):
        rr = np.hypot(xx_c - x0, yy_c - y0)
        # fast 4x oversampled in local box
        x1, x2 = max(0, int(math.floor(x0 - rap - 1))), min(im.shape[1], int(math.ceil(x0 + rap + 2)))
        y1, y2 = max(0, int(math.floor(y0 - rap - 1))), min(im.shape[0], int(math.ceil(y0 + rap + 2)))
        sub_g = np.linspace(-0.375, 0.375, 4)
        ox, oy = np.meshgrid(sub_g, sub_g)
        ox, oy = ox.ravel(), oy.ravel()
        tot = 0.0
        for y in range(y1, y2):
            dy2 = (y + oy - y0) ** 2
            for x in range(x1, x2):
                f = np.mean(((x + ox - x0) ** 2 + dy2) <= rap * rap)
                if f > 0:
                    tot += f * im[y, x]
        return float(tot)

    fwhm_pix = 0.880 / scale_geom
    rap = 0.5 * fwhm_pix
    f_targ = ap_sum(crop, cxc, cyc, rap)
    res0 = az_sub(crop, cxc, cyc)

    # Empirical target PSF stamp for self-subtraction injection benchmark
    sh = 20
    raw_st = crop[hc - sh:hc + sh + 1, hc - sh:hc + sh + 1].copy()
    psf_st = nd_shift(raw_st, shift=(hc - cyc, hc - cxc), order=3, mode="constant", cval=0.0)
    sy, sx = np.mgrid[:2 * sh + 1, :2 * sh + 1]
    psf_st *= np.clip((19.0 - np.hypot(sx - sh, sy - sh)) / 5.0, 0.0, 1.0)
    # Normalize stamp flux inside rap
    # quick ap sum at center (sh, sh)
    rr_s = np.hypot(sx - sh, sy - sh)
    # exact oversampled
    sub_g = np.linspace(-0.375, 0.375, 4)
    ox, oy = np.meshgrid(sub_g, sub_g)
    ox, oy = ox.ravel(), oy.ravel()
    fs = 0.0
    for y in range(sh - 4, sh + 5):
        for x in range(sh - 4, sh + 5):
            fr = np.mean(((x + ox - sh) ** 2 + (y + oy - sh) ** 2) <= rap * rap)
            if fr > 0:
                fs += fr * psf_st[y, x]
    psf_st *= (f_targ / fs)

    prior_map = {}
    for sep in core.SEPS_ARCSEC:
        rp = sep / scale_geom
        n_res = int(math.floor(2.0 * math.pi * rp / fwhm_pix))
        if n_res < 4:
            prior_map[sep] = {"n_res": n_res, "azmed_90pct_m3": None, "azmed_90pct_m5": None, "azmed_50pct_m5": None, "azmed_tput": None}
            continue
        t3 = float(student_t.ppf(1.0 - 1.349898e-3, n_res - 2) * math.sqrt(1.0 + 1.0 / (n_res - 1)))
        t5 = float(student_t.ppf(1.0 - 2.866516e-7, n_res - 2) * math.sqrt(1.0 + 1.0 / (n_res - 1)))
        # Run 12-PA injection-recovery on same dK grid [1.0..5.5]
        rm3, rm5, tps = [], [], []
        for dk in DMAG_GRID:
            sc = 10.0 ** (-0.4 * dk)
            h3, h5 = 0, 0
            for pa in core.PAS_DEG:
                ang = math.radians(pa)
                xi, yi = cxc + rp * math.cos(ang), cyc + rp * math.sin(ang)
                im_i = crop.copy()
                ix, iy = int(math.floor(xi)), int(math.floor(yi))
                fx, fy = xi - ix, yi - iy
                sh_p = nd_shift(psf_st, shift=(fy, fx), order=3, mode="constant", cval=0.0) * sc
                im_i[iy - sh:iy + sh + 1, ix - sh:ix + sh + 1] += sh_p
                # Re-centroid + re-subtract azimuthal median (exact image211 pipeline!)
                cx_i, cy_i = cxc, cyc
                for _ in range(5):
                    px_i, py_i = int(round(cx_i)), int(round(cy_i))
                    p = im_i[py_i - 5:py_i + 6, px_i - 5:px_i + 6]
                    pyg, pxg = np.mgrid[py_i - 5:py_i + 6, px_i - 5:px_i + 6]
                    w = np.exp(-0.5 * ((pxg - cx_i) ** 2 + (pyg - cy_i) ** 2) / 4.0) * np.maximum(p, 0.0)
                    cx_i, cy_i = float(np.sum(w * pxg) / np.sum(w)), float(np.sum(w * pyg) / np.sum(w))
                ri = az_sub(im_i, cx_i, cy_i)
                angs = ang + np.linspace(0.0, 2.0 * math.pi, n_res, endpoint=False)
                vals = np.array([ap_sum(ri, cx_i + rp * math.cos(a), cy_i + rp * math.sin(a), rap) for a in angs])
                f_det = max(vals[0], ap_sum(ri, xi, yi, rap))
                oth = vals[1:]
                s_o, m_o = float(np.std(oth, ddof=1)), float(np.mean(oth))
                snr = (f_det - m_o) / (s_o * math.sqrt(1.0 + 1.0 / len(oth))) if s_o > 0 else 0.0
                if abs(dk - 2.5) < 0.01:
                    tps.append((f_det - m_o) / (sc * f_targ))
                if snr >= t3: h3 += 1
                if snr >= t5: h5 += 1
            rm3.append(h3 / len(core.PAS_DEG))
            rm5.append(h5 / len(core.PAS_DEG))
        prior_map[sep] = {
            "n_res": n_res,
            "azmed_90pct_m3": interp_contrast_limit(DMAG_GRID, rm3, 0.90),
            "azmed_90pct_m5": interp_contrast_limit(DMAG_GRID, rm5, 0.90),
            "azmed_50pct_m5": interp_contrast_limit(DMAG_GRID, rm5, 0.50),
            "azmed_tput": round(float(np.median(tps)), 3) if tps else None,
        }
    return prior_map


print("\n=== RUNNING APPLES-TO-APPLES PRIOR UKIRT AZIMUTHAL-MEDIAN BENCHMARK ===")
prior_az = run_prior_azmed_benchmark()

# Assemble final distance-contrast summary table!
summary_rows = []
print("\n=== FINAL DISTANCE-CONTRAST SUMMARY: NEW SAME-EXPOSURE PSF REFIT vs PRIOR AZ-MEDIAN UKIRT ===")
print(f"{'Sep\"':>5s} {'AU':>5s} | {'Tput':>4s} {'dK50c':>6s} {'dK90c':>6s} {'PA_90_min':>9s} {'PA_90_max':>9s} {'dK90_3s':>7s} | {'Old_M5':>6s} {'Old_M3':>6s} {'Gain5s':>7s}")
for sep in core.SEPS_ARCSEC:
    s_df = grid_df[grid_df["sep_arcsec"] == sep]
    # Azimuth-averaged completeness vs dK
    by_dk = s_df.groupby("delta_K").agg(
        comp_cons=("comp_pa_cons", "mean"),
        comp_all8=("comp_pa_all8", "mean"),
        comp_3s=("comp_pa_3sig", "mean"),
        rec_both_cons=("rec_target_both_cons", "mean"),
        rec_plus_cons=("rec_target_plus_cons", "mean"),
        rec_minus_cons=("rec_target_minus_cons", "mean"),
        tput=("tput_diff", "median"),
    ).reset_index()

    dk50_c = interp_contrast_limit(by_dk["delta_K"], by_dk["comp_cons"], 0.50)
    dk90_c = interp_contrast_limit(by_dk["delta_K"], by_dk["comp_cons"], 0.90)
    dk90_all8 = interp_contrast_limit(by_dk["delta_K"], by_dk["comp_all8"], 0.90)
    dk90_3s = interp_contrast_limit(by_dk["delta_K"], by_dk["comp_3s"], 0.90)
    dk90_dir = interp_contrast_limit(by_dk["delta_K"], by_dk["rec_both_cons"], 0.90)

    # Per-PA 90% and 50% conservative limits
    pa_90s, pa_50s = [], []
    for pa in core.PAS_DEG:
        p_df = s_df[s_df["pa_deg"] == pa]
        l90 = interp_contrast_limit(p_df["delta_K"], p_df["comp_pa_cons"], 0.90)
        l50 = interp_contrast_limit(p_df["delta_K"], p_df["comp_pa_cons"], 0.50)
        if l90 is not None: pa_90s.append(l90)
        if l50 is not None: pa_50s.append(l50)
    pa90_min = min(pa_90s) if len(pa_90s) == len(core.PAS_DEG) else None
    pa90_max = max(pa_90s) if pa_90s else None
    pa50_min = min(pa_50s) if len(pa_50s) == len(core.PAS_DEG) else None
    pa50_max = max(pa_50s) if pa_50s else None

    pr = prior_az[sep]
    gain_5s = round(dk90_c - pr["azmed_90pct_m5"], 3) if (dk90_c is not None and pr["azmed_90pct_m5"] is not None) else None
    gain_3s = round(dk90_3s - pr["azmed_90pct_m3"], 3) if (dk90_3s is not None and pr["azmed_90pct_m3"] is not None) else None
    tp_med = round(float(s_df[s_df["delta_K"] == 2.5]["tput_diff"].median()), 3)

    print(f"{sep:5.2f} {sep*DIST_PC:5.1f} | {tp_med:4.2f} {str(dk50_c):>6s} {str(dk90_c):>6s} {str(pa90_min):>9s} {str(pa90_max):>9s} {str(dk90_3s):>7s} | "
          f"{str(pr['azmed_90pct_m5']):>6s} {str(pr['azmed_90pct_m3']):>6s} {str(gain_5s):>7s}")

    # Also store mean completeness at every requested Delta K = 1.5..5.0!
    dk_comps = {f"comp_cons_dK_{dk:.1f}".replace(".", "p"): round(float(by_dk[by_dk["delta_K"] == dk]["comp_cons"].iloc[0]), 4)
                for dk in [1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0]}
    row_sum = {
        "sep_arcsec": sep,
        "sep_au": round(sep * DIST_PC, 1),
        "r_pix": round(sep / scale_geom, 2),
        "sigma_sys_iso": cal_by_sep[sep]["sigma_sys_adopted"],
        "tau_cons": cal_by_sep[sep]["tau_cons_clean"],
        "tau_cons_all8": cal_by_sep[sep]["tau_cons_all8"],
        "tau_3sig": cal_by_sep[sep]["tau_3sig_cal"],
        "uninj_max_T_iso": round(float(targ_uninj_df[targ_uninj_df["sep_arcsec"] == sep]["T_iso"].max()), 3),
        "uninj_max_abs_T_iso": round(float(np.abs(targ_uninj_df[targ_uninj_df["sep_arcsec"] == sep]["T_iso"]).max()), 3),
        "tput_median_dK2p5": tp_med,
        "dK_50pct_cons": dk50_c,
        "dK_90pct_cons": dk90_c,
        "dK_90pct_cons_all8": dk90_all8,
        "dK_90pct_direct_both_pm": dk90_dir,
        "dK_90pct_pa_min": pa90_min,
        "dK_90pct_pa_max": pa90_max,
        "dK_50pct_pa_min": pa50_min,
        "dK_50pct_pa_max": pa50_max,
        "dK_90pct_3sig": dk90_3s,
        "prior_azmed_tput": pr["azmed_tput"],
        "prior_azmed_90pct_mawet5s": pr["azmed_90pct_m5"],
        "prior_azmed_90pct_mawet3s": pr["azmed_90pct_m3"],
        "incremental_gain_5s_mag": gain_5s,
        "incremental_gain_3s_mag": gain_3s,
    }
    row_sum.update(dk_comps)
    summary_rows.append(row_sum)

sum_df = pd.DataFrame(summary_rows)
sum_df.to_csv(RES_DIR / "distance_contrast_summary.csv", index=False)

# Save full target & completeness JSON bundle + compact residual map npz for diagnostics/figures
np.savez_compressed(
    RES_DIR / "target_psf_fit_maps.npz",
    t_sub=t_sub.astype(np.float32),
    t_mod=sf_targ["mod"].astype(np.float32),
    t_resid=sf_targ["resid"].astype(np.float32),
    remp=model_v11["remp"].astype(np.float32),
)

out_final = {
    "protocol_version": lock["version"],
    "protocol_sha256": lock["sha256"],
    "target": {
        "epic": 211904757,
        "tic": 175264879,
        "gaia_dr4_id": 660995883467817472,
        "K_mag_2mass": 11.249,
        "distance_pc": DIST_PC,
        "x_full_cam3": round(t_xfull, 2),
        "y_full_cam3": round(t_yfull, 2),
        "local_scale_arcsec_pix": round(scale_geom, 6),
        "pred_fwhm_arcsec": round(pp_targ["fwhm_pix"] * scale_geom, 4),
        "single_star_rms_core_pct": round(t_rms_core, 4),
        "single_star_rms_full_pct": round(t_rms_full, 4),
        "single_star_max_abs_pct": round(t_max_abs, 4),
        "single_star_chi2_red": round(t_chi2r, 3),
        "max_uninjected_T_iso_all_132": round(float(targ_uninj_df["T_iso"].max()), 3),
        "max_uninjected_abs_T_iso_all_132": round(float(np.abs(targ_uninj_df["T_iso"]).max()), 3),
        "any_detection_above_tau_cons": bool(np.any(targ_uninj_df["T_iso"] >= targ_uninj_df["tau_cons"])),
        "any_detection_above_tau_3sig": bool(np.any(targ_uninj_df["T_iso"] >= targ_uninj_df["tau_3sig"])),
    },
    "distance_contrast_summary": summary_rows,
    "sensitivity_injection_psf": sens_inj,
    "sensitivity_audit_direct_injections": audit_inj_checks,
}
(RES_DIR / "target_completeness_summary.json").write_text(json.dumps(out_final, indent=2) + "\n")
print("\nSaved ./wfcam211/results/target_pa_completeness_grid.csv, distance_contrast_summary.csv, and target_completeness_summary.json")
