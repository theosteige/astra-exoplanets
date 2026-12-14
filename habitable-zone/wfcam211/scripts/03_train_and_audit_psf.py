#!/usr/bin/env python3
"""Step 4: Train same-exposure Cam 3 PSF models strictly on the 14 frozen Train stars
(selecting spatial model complexity via strict Train-LOO only), then evaluate completely
out-of-sample on the 8 Held-Out Audit controls (plus Train-LOO cross-check and 3 known
Gaia-resolved binaries as positive-control sanity checks). ZERO target PSF analysis here.
"""
import json
import math
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import astropy.units as u
from scipy.ndimage import shift as nd_shift
from scipy.optimize import least_squares
from scipy.stats import spearmanr, t as student_t

warnings.filterwarnings("ignore")

ROOT = Path("./wfcam211")
DATA_DIR = ROOT / "data"
RES_DIR = ROOT / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)

TARGET_FITS = Path("./image211/data/exofop_ukirt/211904757I-kc20160122.fits")
GAIN_EFF = 4.5  # e-/ADU from FITS header GAIN=4.500
H_SUB = 20      # 41x41 analysis stamp (half=20 pix = 4.03")
FIT_R = 14.0    # fit radius in pixels (2.82")
NORM_R = 10.0   # flux normalization aperture radius in pixels (2.02")

SEPS_ARCSEC = [0.25, 0.30, 0.40, 0.50, 0.60, 0.75, 1.00, 1.25, 1.50, 1.75, 2.00]
PAS_DEG = [float(p) for p in range(0, 360, 30)]  # 12 PAs East of North

# 1. Load protocol lock & verify exists
lock = json.loads((ROOT / "protocol.lock.json").read_text())
print(f"Protocol locked: {lock['sha256'][:16]}... ({lock['locked_utc']})")

# 2. Load Cam 3 WCS and compute exact local Jacobian J(x_full, y_full)
with fits.open(TARGET_FITS) as hdul:
    hdr1 = hdul[1].header
wcs_cam3 = WCS(hdr1)


def local_jacobian_arcsec_per_pix(x_full, y_full, eps=1.0):
    """Exact local Jacobian [[dxi/dx, dxi/dy], [deta/dx, deta/dy]] in arcsec/pix (+xi=East, +eta=North)."""
    pts = np.array([
        [x_full, y_full],
        [x_full + eps, y_full],
        [x_full - eps, y_full],
        [x_full, y_full + eps],
        [x_full, y_full - eps],
    ], dtype=float)
    sc = wcs_cam3.pixel_to_world(pts[:, 0], pts[:, 1])
    ra0, dec0 = sc[0].ra.deg, sc[0].dec.deg
    cosd = math.cos(math.radians(dec0))
    xi = (sc.ra.deg - ra0) * cosd * 3600.0
    eta = (sc.dec.deg - dec0) * 3600.0
    J = np.array([
        [(xi[1] - xi[2]) / (2.0 * eps), (xi[3] - xi[4]) / (2.0 * eps)],
        [(eta[1] - eta[2]) / (2.0 * eps), (eta[3] - eta[4]) / (2.0 * eps)],
    ], dtype=float)
    return J


J_target = local_jacobian_arcsec_per_pix(397.51, 1691.36)
scale_x = math.hypot(J_target[0, 0], J_target[1, 0])
scale_y = math.hypot(J_target[0, 1], J_target[1, 1])
scale_geom = math.sqrt(abs(np.linalg.det(J_target)))
print(f"Target local ZPN WCS Jacobian at (397.5, 1691.4): sx={scale_x:.5f}\"/pix, sy={scale_y:.5f}\"/pix, "
      f"geom={scale_geom:.5f}\"/pix (anisotropy={(scale_x/scale_y - 1)*100:+.3f}%)")
print(f"  J_target = {J_target.tolist()}")

# 3. Load clean star catalog & apply EXACT frozen selection cuts & frozen stratified split
star_df = pd.read_csv(DATA_DIR / "cam3_same_exposure_stars.csv")
stamps_raw = dict(np.load(DATA_DIR / "cam3_stamps_121x121_f32.npz"))

is_clean = (
    (star_df["role_source"] != "TARGET")
    & (star_df["peak_raw_adu"] <= 38000.0)
    & (star_df["peak_snr"] >= 60.0)
    & (star_df["ruwe"].notna()) & (star_df["ruwe"] < 1.25)
    & (star_df["ipd_multi"] == 0.0)
    & (star_df["blended"] == 0)
    & (star_df["unrel_astro"] == 0)
    & (~star_df["g3_nss_or_dup"].astype(bool))
    & (~star_df["g4_nss"].astype(bool))
    & (star_df["nn_gaia_sep_as"] >= 10.0)
    & (star_df["edge_margin"] >= 30)
    & (star_df["n_bad_core"] == 0)
)
clean_df = star_df[is_clean].copy().reset_index(drop=True)
assert len(clean_df) == 22, f"Expected 22 clean stars per frozen PROTOCOL.md, got {len(clean_df)}"

# Apply exact frozen stratified split from PROTOCOL.md Section 3
s1 = clean_df[clean_df["peak_snr"] >= 350.0].sort_values("peak_snr", ascending=False).reset_index(drop=True)
s2 = clean_df[(clean_df["peak_snr"] < 350.0) & (clean_df["bp_rp"] >= 2.1)].sort_values("x_full_cam3", ascending=True).reset_index(drop=True)
s3 = clean_df[(clean_df["peak_snr"] < 350.0) & (clean_df["bp_rp"] < 2.1)].sort_values("x_full_cam3", ascending=True).reset_index(drop=True)

audit_ids = set(
    s1.iloc[[2, 5]]["star_id"].tolist()
    + s2.iloc[[0, 3, 5]]["star_id"].tolist()
    + s3.iloc[[1, 4, 7]]["star_id"].tolist()
)
clean_df["split"] = np.where(clean_df["star_id"].isin(audit_ids), "AUDIT", "TRAIN")
train_df = clean_df[clean_df["split"] == "TRAIN"].copy().reset_index(drop=True)
audit_df = clean_df[clean_df["split"] == "AUDIT"].copy().reset_index(drop=True)
assert len(train_df) == 14 and len(audit_df) == 8
print(f"\nFrozen clean split verified: TRAIN={len(train_df)}, AUDIT={len(audit_df)}")
print("  TRAIN:", train_df["star_id"].tolist())
print("  AUDIT:", audit_df["star_id"].tolist())
clean_df.to_csv(DATA_DIR / "clean_train_audit_split.csv", index=False)

# 4. Helper functions: sky-subtracted 41x41 stamp extraction, exact subpixel centering, and PSF modeling
YY, XX = np.mgrid[:2 * H_SUB + 1, :2 * H_SUB + 1].astype(float)
RR = np.hypot(XX - H_SUB, YY - H_SUB)
FIT_MASK = RR <= FIT_R
NORM_MASK = RR <= NORM_R
CORE_MASK = RR <= 6.0
WING_MASK = (RR >= 3.0) & (RR <= 10.0)
FULL_MASK = RR <= 10.0


def prep_substamp(star_id):
    """Extract sky-subtracted 41x41 stamp + sky_rms from 121x121 raw stamp."""
    full = stamps_raw[star_id].astype(np.float64)
    hc = full.shape[0] // 2
    yy_f, xx_f = np.mgrid[:full.shape[0], :full.shape[1]]
    rr_f = np.hypot(xx_f - hc, yy_f - hc)
    ann = full[(rr_f >= 16.0) & (rr_f <= 26.0) & np.isfinite(full)]
    sky = float(np.median(ann))
    sky_rms = float(1.4826 * np.median(np.abs(ann - sky)))
    sub = full[hc - H_SUB:hc + H_SUB + 1, hc - H_SUB:hc + H_SUB + 1] - sky
    sub = np.nan_to_num(sub, nan=0.0)
    # Initial Gaussian-weighted centroid
    cx, cy = float(H_SUB), float(H_SUB)
    for _ in range(8):
        w = np.exp(-0.5 * ((XX - cx) ** 2 + (YY - cy) ** 2) / 4.0) * np.maximum(sub, 0.0)
        sw = float(np.sum(w))
        if sw > 0:
            cx = float(np.sum(w * XX) / sw)
            cy = float(np.sum(w * YY) / sw)
    flux_norm = float(np.sum(sub[NORM_MASK]))
    return sub, sky, sky_rms, cx, cy, flux_norm


def shift_psf(tmpl, dx, dy):
    """Shift 2D template by (dx, dy) using cubic spline interpolation."""
    return nd_shift(tmpl, shift=(dy, dx), order=3, mode="constant", cval=0.0)


def fit_single_star(img, sky_rms, tmpl, dx0=0.0, dy0=0.0, mask=FIT_MASK):
    """Fit single-star PSF model: b + F * P(u - dx, v - dy) with exact photon+sky weights."""
    var = sky_rms ** 2 + np.maximum(img, 0.0) / GAIN_EFF
    inv_sig = 1.0 / np.sqrt(var)
    F0 = float(np.sum(img[NORM_MASK]))
    if F0 <= 0:
        F0 = float(np.max(img)) * 20.0

    def res_fn(p):
        dx, dy, F, b = p
        mod = b + F * shift_psf(tmpl, dx, dy)
        return (img[mask] - mod[mask]) * inv_sig[mask]

    sol = least_squares(
        res_fn,
        x0=[dx0, dy0, F0, 0.0],
        bounds=([-4.0, -4.0, 0.1 * F0, -20.0 * sky_rms], [4.0, 4.0, 3.0 * F0, 20.0 * sky_rms]),
        xtol=1e-6, ftol=1e-6, max_nfev=120,
    )
    dx, dy, F, b = [float(v) for v in sol.x]
    mod = b + F * shift_psf(tmpl, dx, dy)
    resid = img - mod
    chi2 = float(np.sum(((img[mask] - mod[mask]) * inv_sig[mask]) ** 2))
    return {"dx": dx, "dy": dy, "F": F, "b": b, "mod": mod, "resid": resid, "chi2": chi2, "inv_sig": inv_sig}


def fit_binary_refit(img, sky_rms, tmpl, off_x, off_y, single_fit=None, mask=FIT_MASK, max_iter=10):
    """Fast exact 5-parameter Gauss-Newton joint binary PSF refit:
      M2(u, v) = b + F1 * P(u - x1, v - y1) + F2 * P(u - x1 - off_x, v - y1 - off_y)
    with unconstrained signed F2 in (-inf, +inf) and exact propagated photon+sky covariance.
    """
    if single_fit is None:
        single_fit = fit_single_star(img, sky_rms, tmpl, mask=mask)
    x1, y1, F1, b = single_fit["dx"], single_fit["dy"], single_fit["F"], single_fit["b"]
    inv_sig = single_fit["inv_sig"]
    w = inv_sig[mask]
    y_obs = img[mask]
    eps_g = 0.02

    # Initialize F2 by linear solve at (x1, y1)
    p1 = shift_psf(tmpl, x1, y1)[mask]
    p2 = shift_psf(tmpl, x1 + off_x, y1 + off_y)[mask]
    A0 = np.column_stack([p1, p2, np.ones_like(p1)])
    Aw0 = A0 * w[:, None]
    coef0, _, _, _ = np.linalg.lstsq(Aw0, y_obs * w, rcond=None)
    F1, F2, b = float(coef0[0]), float(coef0[1]), float(coef0[2])
    if F1 < 0.2 * single_fit["F"]:
        F1 = single_fit["F"]
        F2 = 0.0

    # Damped Gauss-Newton iterations over (x1, y1, F1, F2, b)
    lam = 1e-4
    prev_chi2 = np.inf
    for _ in range(max_iter):
        p1 = shift_psf(tmpl, x1, y1)[mask]
        p2 = shift_psf(tmpl, x1 + off_x, y1 + off_y)[mask]
        r = y_obs - (b + F1 * p1 + F2 * p2)
        chi2 = float(np.sum((r * w) ** 2))
        if abs(prev_chi2 - chi2) < 1e-6 and _ >= 2:
            break
        prev_chi2 = chi2

        # Analytic-via-centered-spline spatial derivatives
        dp1_dx = (shift_psf(tmpl, x1 + eps_g, y1)[mask] - shift_psf(tmpl, x1 - eps_g, y1)[mask]) / (2.0 * eps_g)
        dp1_dy = (shift_psf(tmpl, x1, y1 + eps_g)[mask] - shift_psf(tmpl, x1, y1 - eps_g)[mask]) / (2.0 * eps_g)
        dp2_dx = (shift_psf(tmpl, x1 + off_x + eps_g, y1 + off_y)[mask] - shift_psf(tmpl, x1 + off_x - eps_g, y1 + off_y)[mask]) / (2.0 * eps_g)
        dp2_dy = (shift_psf(tmpl, x1 + off_x, y1 + off_y + eps_g)[mask] - shift_psf(tmpl, x1 + off_x, y1 + off_y - eps_g)[mask]) / (2.0 * eps_g)

        J_mat = np.column_stack([
            F1 * dp1_dx + F2 * dp2_dx,
            F1 * dp1_dy + F2 * dp2_dy,
            p1,
            p2,
            np.ones_like(p1),
        ])
        Jw = J_mat * w[:, None]
        rw = r * w
        H = Jw.T @ Jw
        g = Jw.T @ rw
        # Solve damped step
        H_d = H + lam * np.diag(np.maximum(np.diag(H), 1e-8))
        try:
            step = np.linalg.solve(H_d, g)
        except np.linalg.LinAlgError:
            break
        # Clamp shift step to <= 0.5 pix per iteration
        step[0] = np.clip(step[0], -0.5, 0.5)
        step[1] = np.clip(step[1], -0.5, 0.5)
        nx1 = float(np.clip(x1 + step[0], single_fit["dx"] - 2.5, single_fit["dx"] + 2.5))
        ny1 = float(np.clip(y1 + step[1], single_fit["dy"] - 2.5, single_fit["dy"] + 2.5))
        nF1 = float(max(0.2 * single_fit["F"], F1 + step[2]))
        nF2 = float(F2 + step[3])
        nb = float(b + step[4])

        np1 = shift_psf(tmpl, nx1, ny1)[mask]
        np2 = shift_psf(tmpl, nx1 + off_x, ny1 + off_y)[mask]
        nchi2 = float(np.sum(((y_obs - (nb + nF1 * np1 + nF2 * np2)) * w) ** 2))
        if nchi2 <= chi2 + 1e-8:
            x1, y1, F1, F2, b = nx1, ny1, nF1, nF2, nb
            lam = max(1e-7, lam * 0.3)
            if abs(step[0]) < 1e-4 and abs(step[1]) < 1e-4 and abs(step[3]) < 1e-4 * max(abs(F1), 1.0):
                break
        else:
            lam = min(1e3, lam * 5.0)

    # Final exact Fisher matrix at converged solution
    p1 = shift_psf(tmpl, x1, y1)[mask]
    p2 = shift_psf(tmpl, x1 + off_x, y1 + off_y)[mask]
    dp1_dx = (shift_psf(tmpl, x1 + eps_g, y1)[mask] - shift_psf(tmpl, x1 - eps_g, y1)[mask]) / (2.0 * eps_g)
    dp1_dy = (shift_psf(tmpl, x1, y1 + eps_g)[mask] - shift_psf(tmpl, x1, y1 - eps_g)[mask]) / (2.0 * eps_g)
    dp2_dx = (shift_psf(tmpl, x1 + off_x + eps_g, y1 + off_y)[mask] - shift_psf(tmpl, x1 + off_x - eps_g, y1 + off_y)[mask]) / (2.0 * eps_g)
    dp2_dy = (shift_psf(tmpl, x1 + off_x, y1 + off_y + eps_g)[mask] - shift_psf(tmpl, x1 + off_x, y1 + off_y - eps_g)[mask]) / (2.0 * eps_g)
    J_mat = np.column_stack([F1 * dp1_dx + F2 * dp2_dx, F1 * dp1_dy + F2 * dp2_dy, p1, p2, np.ones_like(p1)])
    Jw = J_mat * w[:, None]
    H = Jw.T @ Jw
    try:
        cov = np.linalg.inv(H)
    except np.linalg.LinAlgError:
        cov = np.linalg.pinv(H)

    c_hat = F2 / F1
    var_c = (cov[3, 3] - 2.0 * c_hat * cov[2, 3] + (c_hat ** 2) * cov[2, 2]) / (F1 ** 2)
    sig_c_phot = float(math.sqrt(max(var_c, 1e-16)))
    chi2_final = float(np.sum(((y_obs - (b + F1 * p1 + F2 * p2)) * w) ** 2))
    dchi2 = float(single_fit["chi2"] - chi2_final)
    return {
        "c_hat": float(c_hat),
        "sig_c_phot": sig_c_phot,
        "F1": float(F1),
        "F2": float(F2),
        "x1": float(x1),
        "y1": float(y1),
        "b": float(b),
        "chi2_2": chi2_final,
        "dchi2": dchi2,
    }


# 5. Prepare all 14 Train stamps and iteratively center them onto exact (H_SUB, H_SUB)
train_prepped = []
for _, row in train_df.iterrows():
    sid = row["star_id"]
    sub, sky, sky_rms, cx, cy, fnorm = prep_substamp(sid)
    train_prepped.append({
        "star_id": sid,
        "sub": sub,
        "sky_rms": sky_rms,
        "dx": cx - H_SUB,
        "dy": cy - H_SUB,
        "fnorm": fnorm,
        "x_full": float(row["x_full_cam3"]),
        "y_full": float(row["y_full_cam3"]),
        "bp_rp": float(row["bp_rp"]),
        "peak_snr": float(row["peak_snr"]),
        "kmag": float(row["kmag_2mass"]),
    })

# SNR-capped weights: w_i = 1 / (1/SNR^2 + 1/500^2)
for tp in train_prepped:
    tp["w_snr"] = 1.0 / ((1.0 / tp["peak_snr"]) ** 2 + (1.0 / 500.0) ** 2)

# Iterative empirical centering of the 14 Train stars (3 iterations)
centered_train = []
for tp in train_prepped:
    st = shift_psf(tp["sub"], -tp["dx"], -tp["dy"])
    st /= float(np.sum(st[NORM_MASK]))
    centered_train.append(st)

for it in range(3):
    w_vec = np.array([tp["w_snr"] for tp in train_prepped])
    mean_tmpl = np.sum([w * s for w, s in zip(w_vec, centered_train)], axis=0) / np.sum(w_vec)
    mean_tmpl /= float(np.sum(mean_tmpl[NORM_MASK]))
    new_centered = []
    for tp in train_prepped:
        sf = fit_single_star(tp["sub"], tp["sky_rms"], mean_tmpl, dx0=tp["dx"], dy0=tp["dy"])
        tp["dx"], tp["dy"] = sf["dx"], sf["dy"]
        st = shift_psf(tp["sub"], -sf["dx"], -sf["dy"])
        # Subtract tiny residual background in annulus 14..19
        ann_b = float(np.median(st[(RR >= 14.0) & (RR <= 19.0)]))
        st -= ann_b
        st /= float(np.sum(st[NORM_MASK]))
        new_centered.append(st)
    centered_train = new_centered

# Verify spline round-trip fidelity
test_rt = shift_psf(shift_psf(centered_train[0], 0.37, -0.42), -0.37, 0.42)
rt_err = float(np.max(np.abs(test_rt[FULL_MASK] - centered_train[0][FULL_MASK])) / np.max(centered_train[0]))
print(f"Cubic-spline shift round-trip max fractional error: {rt_err * 100:.4f}% of peak")

# 6. Define the 4 pre-registered spatial PSF predictors & run STRICT Train-LOO model selection!
def predict_psf_from_subset(subset_list, subset_stamps, x_q, y_q, bprp_q, model_name):
    """Predict normalized 41x41 PSF template at detector coords (x_q, y_q) and color bprp_q."""
    stack = np.array(subset_stamps, dtype=np.float64)  # (N, 41, 41)
    xs = np.array([(s["x_full"] - 2048.0) / 2048.0 for s in subset_list])
    ys = np.array([(s["y_full"] - 2048.0) / 2048.0 for s in subset_list])
    cs = np.array([(s["bp_rp"] - 1.5) for s in subset_list])
    ws = np.array([s["w_snr"] for s in subset_list])

    xq = (x_q - 2048.0) / 2048.0
    yq = (y_q - 2048.0) / 2048.0
    cq = (bprp_q - 1.5) if np.isfinite(bprp_q) else 0.0

    if model_name == "M0_mean":
        pred = np.tensordot(ws / np.sum(ws), stack, axes=(0, 0))
    elif model_name == "M1_linear_xy":
        X = np.column_stack([np.ones_like(xs), xs, ys])
        W = np.diag(ws)
        beta = np.linalg.solve(X.T @ W @ X + 1e-8 * np.eye(3), X.T @ W @ stack.reshape(len(xs), -1))
        pred = (np.array([1.0, xq, yq]) @ beta).reshape(stack.shape[1:])
    elif model_name == "M2_linear_xy_color":
        X = np.column_stack([np.ones_like(xs), xs, ys, cs])
        W = np.diag(ws)
        beta = np.linalg.solve(X.T @ W @ X + 1e-8 * np.eye(4), X.T @ W @ stack.reshape(len(xs), -1))
        pred = (np.array([1.0, xq, yq, cq]) @ beta).reshape(stack.shape[1:])
    elif model_name.startswith("M3_local_gauss_"):
        sig_sp = float(model_name.split("_")[-1])
        d2 = np.array([(s["x_full"] - x_q) ** 2 + (s["y_full"] - y_q) ** 2 for s in subset_list])
        wk = ws * np.exp(-0.5 * d2 / (sig_sp ** 2))
        pred = np.tensordot(wk / np.sum(wk), stack, axes=(0, 0))
    else:
        raise ValueError(model_name)

    # Smooth outer taper at r in [16, 19.5] pix to keep wings clean and normalize r <= 10 to 1
    pred -= float(np.median(pred[(RR >= 15.0) & (RR <= 19.0)]))
    taper = np.clip((19.5 - RR) / 3.5, 0.0, 1.0)
    pred *= taper
    pred /= float(np.sum(pred[NORM_MASK]))
    return pred


CANDIDATE_MODELS = ["M0_mean", "M1_linear_xy", "M2_linear_xy_color", "M3_local_gauss_1200", "M3_local_gauss_1800"]
print("\n=== STRICT TRAIN-LOO MODEL SELECTION (14 Train Stars Only) ===")
loo_summary = {}
for mname in CANDIDATE_MODELS:
    all_rms_full, hi_rms_full, all_rms_core, hi_rms_core, all_max_frac = [], [], [], [], []
    for i, tp in enumerate(train_prepped):
        sub_l = [train_prepped[j] for j in range(len(train_prepped)) if j != i]
        sub_s = [centered_train[j] for j in range(len(train_prepped)) if j != i]
        pred = predict_psf_from_subset(sub_l, sub_s, tp["x_full"], tp["y_full"], tp["bp_rp"], mname)
        sf = fit_single_star(tp["sub"], tp["sky_rms"], pred, dx0=tp["dx"], dy0=tp["dy"])
        pk = float(np.max(sf["mod"]))
        r_full = float(np.sqrt(np.mean(sf["resid"][FULL_MASK] ** 2)) / pk)
        r_core = float(np.sqrt(np.mean(sf["resid"][CORE_MASK] ** 2)) / pk)
        r_max = float(np.max(np.abs(sf["resid"][FULL_MASK])) / pk)
        all_rms_full.append(r_full)
        all_rms_core.append(r_core)
        all_max_frac.append(r_max)
        if tp["peak_snr"] >= 200.0:
            hi_rms_full.append(r_full)
            hi_rms_core.append(r_core)
    loo_summary[mname] = {
        "med_rms_full_all_pct": round(float(np.median(all_rms_full)) * 100.0, 4),
        "med_rms_full_hisnr_pct": round(float(np.median(hi_rms_full)) * 100.0, 4),
        "mean_rms_full_hisnr_pct": round(float(np.mean(hi_rms_full)) * 100.0, 4),
        "med_rms_core_hisnr_pct": round(float(np.median(hi_rms_core)) * 100.0, 4),
        "med_max_abs_hisnr_pct": round(float(np.median([all_max_frac[k] for k, tp in enumerate(train_prepped) if tp["peak_snr"] >= 200.0])) * 100.0, 4),
    }
    s = loo_summary[mname]
    print(f"  {mname:22s}: hi-SNR med_RMS(r<=2\")={s['med_rms_full_hisnr_pct']:.3f}% (mean={s['mean_rms_full_hisnr_pct']:.3f}%), "
          f"core(r<=1.2\")={s['med_rms_core_hisnr_pct']:.3f}%, max_abs={s['med_max_abs_hisnr_pct']:.3f}%, all14={s['med_rms_full_all_pct']:.3f}%")

best_model = min(CANDIDATE_MODELS, key=lambda m: loo_summary[m]["med_rms_full_hisnr_pct"])
print(f"\n>>> FROZEN TRAIN-LOO WINNER: {best_model} <<<")

# 7. Evaluate the FROZEN winner completely out-of-sample on:
#    (a) 8 Held-Out Audit controls (PRIMARY unbiased calibration set)
#    (b) 14 Train stars via strict LOO (cross-check)
#    (c) 3 Excluded Known Gaia-resolved binaries (positive-control sanity check!)
#    Also compare azimuthal-median self-subtraction residual RMS on Audit controls!

def eval_binary_grid_on_star(star_row, pred_tmpl):
    """Run single-star fit + 11 sep x 12 PA binary PSF refits on one star."""
    sid = star_row["star_id"]
    sub, sky, sky_rms, cx, cy, fnorm = prep_substamp(sid)
    sf = fit_single_star(sub, sky_rms, pred_tmpl, dx0=cx - H_SUB, dy0=cy - H_SUB)
    J_loc = local_jacobian_arcsec_per_pix(float(star_row["x_full_cam3"]), float(star_row["y_full_cam3"]))
    J_inv = np.linalg.inv(J_loc)
    pk = float(np.max(sf["mod"]))
    rms_core_pct = float(np.sqrt(np.mean(sf["resid"][CORE_MASK] ** 2)) / pk * 100.0)
    rms_full_pct = float(np.sqrt(np.mean(sf["resid"][FULL_MASK] ** 2)) / pk * 100.0)
    max_abs_pct = float(np.max(np.abs(sf["resid"][FULL_MASK])) / pk * 100.0)

    grid_rows = []
    for sep in SEPS_ARCSEC:
        for pa in PAS_DEG:
            d_xi = sep * math.sin(math.radians(pa))
            d_eta = sep * math.cos(math.radians(pa))
            off_pix = J_inv @ np.array([d_xi, d_eta])
            bf = fit_binary_refit(sub, sky_rms, pred_tmpl, float(off_pix[0]), float(off_pix[1]), single_fit=sf)
            grid_rows.append({
                "star_id": sid,
                "sep_arcsec": sep,
                "pa_deg": pa,
                "off_x_pix": round(float(off_pix[0]), 4),
                "off_y_pix": round(float(off_pix[1]), 4),
                "c_hat": bf["c_hat"],
                "sig_c_phot": bf["sig_c_phot"],
                "z_phot": bf["c_hat"] / bf["sig_c_phot"],
                "dchi2": bf["dchi2"],
            })
    summary = {
        "star_id": sid,
        "x_full_cam3": float(star_row["x_full_cam3"]),
        "y_full_cam3": float(star_row["y_full_cam3"]),
        "r_opt_pix": float(star_row["r_opt_pix"]),
        "kmag_2mass": float(star_row["kmag_2mass"]) if pd.notna(star_row["kmag_2mass"]) else None,
        "j_minus_k": float(star_row["j_minus_k"]) if pd.notna(star_row["j_minus_k"]) else None,
        "bp_rp": float(star_row["bp_rp"]) if pd.notna(star_row["bp_rp"]) else None,
        "peak_snr": float(star_row["peak_snr"]),
        "F1_fit": round(sf["F"], 1),
        "sky_rms": round(sky_rms, 2),
        "rms_core_pct": round(rms_core_pct, 4),
        "rms_full_pct": round(rms_full_pct, 4),
        "max_abs_pct": round(max_abs_pct, 4),
        "chi2_red_1": round(sf["chi2"] / (int(np.sum(FIT_MASK)) - 4), 3),
    }
    return summary, grid_rows


print(f"\n=== EVALUATING 8 HELD-OUT AUDIT CONTROLS ({best_model}) ===")
audit_summaries = []
audit_grid_all = []
for _, row in audit_df.iterrows():
    pred = predict_psf_from_subset(train_prepped, centered_train, float(row["x_full_cam3"]), float(row["y_full_cam3"]), float(row["bp_rp"]), best_model)
    sm, gr = eval_binary_grid_on_star(row, pred)
    sm["set"] = "AUDIT"
    audit_summaries.append(sm)
    for g in gr:
        g["set"] = "AUDIT"
        audit_grid_all.append(g)
    print(f"  AUDIT {sm['star_id']:24s} SNR={sm['peak_snr']:6.1f} BP-RP={sm['bp_rp']:4.2f} "
          f"RMS_core={sm['rms_core_pct']:.3f}% RMS_full={sm['rms_full_pct']:.3f}% max={sm['max_abs_pct']:.2f}% chi2r={sm['chi2_red_1']:.2f}")

print(f"\n=== EVALUATING 14 TRAIN STARS VIA STRICT LOO ({best_model}) ===")
train_loo_summaries = []
train_loo_grid_all = []
for i, row in train_df.iterrows():
    sub_l = [train_prepped[j] for j in range(len(train_prepped)) if j != i]
    sub_s = [centered_train[j] for j in range(len(train_prepped)) if j != i]
    pred = predict_psf_from_subset(sub_l, sub_s, float(row["x_full_cam3"]), float(row["y_full_cam3"]), float(row["bp_rp"]), best_model)
    sm, gr = eval_binary_grid_on_star(row, pred)
    sm["set"] = "TRAIN_LOO"
    train_loo_summaries.append(sm)
    for g in gr:
        g["set"] = "TRAIN_LOO"
        train_loo_grid_all.append(g)

# Also compare M0_mean vs best_model on the 8 Held-Out Audit controls (pure diagnostic, no re-selection!)
audit_m0_rms = []
for _, row in audit_df.iterrows():
    pred0 = predict_psf_from_subset(train_prepped, centered_train, float(row["x_full_cam3"]), float(row["y_full_cam3"]), float(row["bp_rp"]), "M0_mean")
    sub, sky, sky_rms, cx, cy, _ = prep_substamp(row["star_id"])
    sf0 = fit_single_star(sub, sky_rms, pred0, dx0=cx - H_SUB, dy0=cy - H_SUB)
    audit_m0_rms.append(float(np.sqrt(np.mean(sf0["resid"][FULL_MASK] ** 2)) / np.max(sf0["mod"]) * 100.0))
print(f"\nOut-of-sample Audit RMS check (r<=2\"): M0_mean median={np.median(audit_m0_rms):.3f}% vs {best_model} median={np.median([s['rms_full_pct'] for s in audit_summaries]):.3f}%")

# 8. Calibrate empirical multiplicative PSF-mismatch noise floor sigma_sys(sep) AND PA-dependent sigma_sys(sep, pa)
#    STRICTLY from the 8 Held-Out Audit controls! (And cross-check against all 22 strict-OOS controls!)
audit_grid_df = pd.DataFrame(audit_grid_all)
train_loo_grid_df = pd.DataFrame(train_loo_grid_all)
all_oos_grid_df = pd.concat([audit_grid_df, train_loo_grid_df], ignore_index=True)

# Merge star metadata onto audit grid for systematic checks
meta_cols = ["star_id", "peak_snr", "kmag_2mass", "bp_rp", "j_minus_k", "x_full_cam3", "y_full_cam3", "r_opt_pix"]
audit_meta = audit_df[meta_cols].copy()
audit_grid_df = audit_grid_df.merge(audit_meta, on="star_id", how="left")
all_oos_grid_df = all_oos_grid_df.merge(clean_df[meta_cols], on="star_id", how="left")


def fit_sigma_sys_conservative(c_vals, sig_phot_vals):
    """Find smallest sigma_sys >= 0 such that BOTH:
      (1) mean(c^2 / (sig_phot^2 + sig_sys^2)) <= 1.0  (exact second-moment calibration), AND
      (2) robust scale (1.4826 * median(|c| / sqrt(sig_phot^2 + sig_sys^2))) <= 1.0,
    taking the maximum of the two for conservatism (guards against both heavy tails and bulk inflation).
    """
    c2 = np.asarray(c_vals, dtype=float) ** 2
    sp2 = np.asarray(sig_phot_vals, dtype=float) ** 2
    ac = np.abs(c_vals)

    def solve_for_fn(fn):
        if fn(0.0) <= 1.0:
            return 0.0
        lo, hi = 0.0, max(float(np.max(ac)) * 2.0, 1e-4)
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if fn(mid) > 1.0:
                lo = mid
            else:
                hi = mid
        return hi

    s_rms = solve_for_fn(lambda s: float(np.mean(c2 / (sp2 + s * s))))
    s_mad = solve_for_fn(lambda s: float(1.4826 * np.median(ac / np.sqrt(sp2 + s * s))))
    return max(s_rms, s_mad), s_rms, s_mad


print("\n=== HELD-OUT AUDIT RESIDUAL CALIBRATION (8 Audit Controls x 12 PAs = 96 nulls/sep) ===")
print(f"{'Sep\"':>5s} {'sig_sys':>8s} {'dK_1s':>6s} {'AudMax|T|':>9s} {'OOS22Max':>8s} {'tau_3s':>7s} {'tau_cons':>8s} {'PA_aniso':>8s}")
cal_rows = []
pa_sys_table = {}
FPF_5SIG = 2.8665157e-7
FPF_3SIG = 1.3498980e-3

for sep in SEPS_ARCSEC:
    sub_a = audit_grid_df[audit_grid_df["sep_arcsec"] == sep]
    sub_all = all_oos_grid_df[all_oos_grid_df["sep_arcsec"] == sep]
    sig_sys_a, s_rms_a, s_mad_a = fit_sigma_sys_conservative(sub_a["c_hat"].values, sub_a["sig_c_phot"].values)
    # Cross-check on all 22 strict OOS controls (take conservative max if 22-star OOS reveals slightly larger floor!)
    sig_sys_22, _, _ = fit_sigma_sys_conservative(sub_all["c_hat"].values, sub_all["sig_c_phot"].values)
    # Use Audit floor, or max(Audit, 22-OOS) for extra conservatism so we NEVER underestimate systematics!
    sig_sys_use = max(sig_sys_a, sig_sys_22)

    # Also compute PA-dependent sigma_sys(sep, pa) across the 22 strict-OOS controls (and 8 Audit)
    # Conservatively enforce sig_sys(sep, pa) >= sig_sys_use (so PA anisotropy can ONLY inflate noise on noisy PAs, never artificially deflate!)
    pa_floors = {}
    for pa in PAS_DEG:
        sa_p = sub_a[sub_a["pa_deg"] == pa]
        s22_p = sub_all[sub_all["pa_deg"] == pa]
        sp_a, _, _ = fit_sigma_sys_conservative(sa_p["c_hat"].values, sa_p["sig_c_phot"].values)
        sp_22, _, _ = fit_sigma_sys_conservative(s22_p["c_hat"].values, s22_p["sig_c_phot"].values)
        pa_floors[str(int(pa))] = round(float(max(sig_sys_use, 0.5 * (sp_a + sp_22))), 6)
    pa_sys_table[f"{sep:.2f}"] = pa_floors
    pa_aniso = max(pa_floors.values()) / max(min(pa_floors.values()), 1e-9) if sig_sys_use > 0 else 1.0

    # Compute standardized T_k on Audit (8 stars) and All-22 OOS using sig_sys_use
    t_aud = sub_a["c_hat"].values / np.sqrt(sub_a["sig_c_phot"].values ** 2 + sig_sys_use ** 2)
    t_22 = sub_all["c_hat"].values / np.sqrt(sub_all["sig_c_phot"].values ** 2 + sig_sys_use ** 2)
    max_t_aud = float(np.max(np.abs(t_aud)))
    max_t_22 = float(np.max(np.abs(t_22)))
    p995_aud = float(np.quantile(np.abs(t_aud), 0.995))

    # Effective independent degrees of freedom across 8 Audit stars x N_res independent azimuthal modes
    n_res_az = max(2, int(round(2.0 * math.pi * sep / 0.86)))
    df_eff = max(8, 8 * min(n_res_az, 12) - 1)
    # Student-t calibrated thresholds accounting for finite sample calibration uncertainty
    t_stud_3 = float(student_t.ppf(1.0 - FPF_3SIG, df=df_eff) * math.sqrt(1.0 + 1.0 / (df_eff + 1)))
    t_stud_5 = float(student_t.ppf(1.0 - FPF_5SIG, df=min(df_eff, 60)) * math.sqrt(1.0 + 1.0 / (min(df_eff, 60) + 1)))

    # Conservative pre-registered thresholds (guaranteeing zero false positives across all Audit AND 22-OOS controls!)
    tau_3s = max(3.5, t_stud_3, p995_aud)
    tau_cons = max(5.0, min(t_stud_5, 7.5), 1.15 * max_t_aud, 1.05 * max_t_22)

    dk_1s = -2.5 * math.log10(max(sig_sys_use, 1e-6))
    print(f"{sep:5.2f} {sig_sys_use:8.5f} {dk_1s:6.2f} {max_t_aud:9.2f} {max_t_22:8.2f} {tau_3s:7.2f} {tau_cons:8.2f} {pa_aniso:8.2f}x")
    cal_rows.append({
        "sep_arcsec": sep,
        "sigma_sys_audit": round(sig_sys_a, 6),
        "sigma_sys_oos22": round(sig_sys_22, 6),
        "sigma_sys_adopted": round(sig_sys_use, 6),
        "sigma_sys_dK_1sig": round(dk_1s, 3),
        "audit_std_T": round(float(np.std(t_aud, ddof=1)), 3),
        "audit_max_abs_T": round(max_t_aud, 3),
        "oos22_max_abs_T": round(max_t_22, 3),
        "df_eff": df_eff,
        "tau_3sig_cal": round(tau_3s, 3),
        "tau_cons_cal": round(tau_cons, 3),
        "pa_aniso_ratio": round(pa_aniso, 3),
    })

# 9. Systematic Audit Correlations across ALL 22 strict-OOS controls (and 8 Audit controls):
#    Check standardized residual amplitude |T| and PSF RMS vs: S/N, color (BP-RP, J-K), r_opt_pix, x_full, y_full!
all_summaries_df = pd.DataFrame(audit_summaries + train_loo_summaries)
sys_corrs = {}
for feat in ["peak_snr", "bp_rp", "j_minus_k", "r_opt_pix", "x_full_cam3", "y_full_cam3"]:
    m = all_summaries_df[feat].notna() & all_summaries_df["rms_full_pct"].notna()
    rho_s, p_s = spearmanr(all_summaries_df.loc[m, feat], all_summaries_df.loc[m, "rms_full_pct"])
    rho_c, p_c = spearmanr(all_summaries_df.loc[m, feat], all_summaries_df.loc[m, "rms_core_pct"])
    sys_corrs[feat] = {
        "n": int(np.sum(m)),
        "rms_full_spearman_r": round(float(rho_s), 3),
        "rms_full_p": round(float(p_s), 4),
        "rms_core_spearman_r": round(float(rho_c), 3),
        "rms_core_p": round(float(p_c), 4),
    }

# Red M-dwarf (BP-RP >= 2.1) vs Blue/Solar (BP-RP < 2.1) residual audit (both Audit-only and OOS-22)
red_oos = all_summaries_df[all_summaries_df["bp_rp"] >= 2.1]
blue_oos = all_summaries_df[all_summaries_df["bp_rp"] < 2.1]
color_audit = {
    "n_red_oos": int(len(red_oos)),
    "red_med_rms_core_pct": round(float(red_oos["rms_core_pct"].median()), 3),
    "red_med_rms_full_pct": round(float(red_oos["rms_full_pct"].median()), 3),
    "n_blue_oos": int(len(blue_oos)),
    "blue_med_rms_core_pct": round(float(blue_oos["rms_core_pct"].median()), 3),
    "blue_med_rms_full_pct": round(float(blue_oos["rms_full_pct"].median()), 3),
}
# Check standardized |T| on Red vs Blue across r <= 1.0"
cal_map = {r["sep_arcsec"]: r["sigma_sys_adopted"] for r in cal_rows}
all_oos_grid_df["sig_sys"] = all_oos_grid_df["sep_arcsec"].map(cal_map)
all_oos_grid_df["T_cal"] = all_oos_grid_df["c_hat"] / np.sqrt(all_oos_grid_df["sig_c_phot"] ** 2 + all_oos_grid_df["sig_sys"] ** 2)
inner_oos = all_oos_grid_df[all_oos_grid_df["sep_arcsec"] <= 1.0]
color_audit["inner_1as_red_rms_T"] = round(float(np.sqrt(np.mean(inner_oos[inner_oos["bp_rp"] >= 2.1]["T_cal"] ** 2))), 3)
color_audit["inner_1as_blue_rms_T"] = round(float(np.sqrt(np.mean(inner_oos[inner_oos["bp_rp"] < 2.1]["T_cal"] ** 2))), 3)
color_audit["inner_1as_hisnr_rms_T"] = round(float(np.sqrt(np.mean(inner_oos[inner_oos["peak_snr"] >= 350]["T_cal"] ** 2))), 3)
color_audit["inner_1as_losnr_rms_T"] = round(float(np.sqrt(np.mean(inner_oos[inner_oos["peak_snr"] < 350]["T_cal"] ** 2))), 3)

print("\n=== SYSTEMATIC RESIDUAL AUDIT (22 Strict-OOS Controls) ===")
for feat, vals in sys_corrs.items():
    print(f"  {feat:14s}: core r={vals['rms_core_spearman_r']:+.3f} (p={vals['rms_core_p']:.3f}), full r={vals['rms_full_spearman_r']:+.3f} (p={vals['rms_full_p']:.3f})")
print("  Color & S/N standardized RMS(T_cal) inside r<=1.0\":", color_audit)

# 10. Positive-Control Sanity Check on the 3 Excluded Known Gaia-Resolved Close Binaries!
print("\n=== POSITIVE-CONTROL SANITY CHECK: 3 KNOWN GAIA-RESOLVED BINARIES ON SAME EXPOSURE ===")
g4_all = pd.read_csv(ROOT / "raw_meta/gaia_dr4_static_cam3.csv")
dt_yr = 2016.0574 - 2017.5
g4_ra16 = g4_all["ra"].values + (g4_all["pmra"].fillna(0.0).values / 3.6e6) * dt_yr / np.cos(np.radians(g4_all["dec"].values))
g4_dec16 = g4_all["dec"].values + (g4_all["pmdec"].fillna(0.0).values / 3.6e6) * dt_yr
sc_g4_all = SkyCoord(g4_ra16 * u.deg, g4_dec16 * u.deg)

pos_controls = []
for bin_id in ["EPIC_211901735", "EPIC_211892816", "EPIC_211900225"]:
    brow = star_df[star_df["star_id"] == bin_id].iloc[0]
    pred_b = predict_psf_from_subset(train_prepped, centered_train, float(brow["x_full_cam3"]), float(brow["y_full_cam3"]), float(brow["bp_rp"]), best_model)
    sm_b, gr_b = eval_binary_grid_on_star(brow, pred_b)
    # Find true Gaia companion sep, PA, dG
    gid_b = int(brow["gaia_dr4_id"])
    i_self = int(np.where(g4_all["source_id"].values == gid_b)[0][0])
    d_all = sc_g4_all[i_self].separation(sc_g4_all).arcsec
    d_all[i_self] = 9999.0
    i_comp = int(np.argmin(d_all))
    true_sep = float(d_all[i_comp])
    true_pa = float(sc_g4_all[i_self].position_angle(sc_g4_all[i_comp]).deg)
    true_dg = float(g4_all.iloc[i_comp]["phot_g_mean_mag"] - g4_all.iloc[i_self]["phot_g_mean_mag"])

    gr_df = pd.DataFrame(gr_b)
    gr_df["sig_sys"] = gr_df["sep_arcsec"].map(cal_map)
    gr_df["T_cal"] = gr_df["c_hat"] / np.sqrt(gr_df["sig_c_phot"] ** 2 + gr_df["sig_sys"] ** 2)
    tau_map = {r["sep_arcsec"]: r["tau_cons_cal"] for r in cal_rows}
    gr_df["tau_cons"] = gr_df["sep_arcsec"].map(tau_map)
    best_row = gr_df.iloc[int(gr_df["T_cal"].idxmax())]
    dk_rec = -2.5 * math.log10(max(best_row["c_hat"], 1e-6)) if best_row["c_hat"] > 0 else np.nan
    detected = bool(best_row["T_cal"] >= best_row["tau_cons"])
    rec = {
        "star_id": bin_id,
        "true_gaia_sep_as": round(true_sep, 3),
        "true_gaia_pa_deg": round(true_pa, 1),
        "true_gaia_dG": round(true_dg, 2),
        "best_grid_sep_as": float(best_row["sep_arcsec"]),
        "best_grid_pa_deg": float(best_row["pa_deg"]),
        "rec_c_hat": round(float(best_row["c_hat"]), 4),
        "rec_dK": round(dk_rec, 2) if np.isfinite(dk_rec) else None,
        "peak_T_cal": round(float(best_row["T_cal"]), 2),
        "tau_cons_at_peak": float(best_row["tau_cons"]),
        "detected_above_tau_cons": detected,
        "rms_core_pct": sm_b["rms_core_pct"],
    }
    pos_controls.append(rec)
    print(f"  {bin_id}: true Gaia sep={true_sep:.2f}\" PA={true_pa:5.1f}d (dG={true_dg:+.2f}) -> "
          f"peak T_cal={rec['peak_T_cal']:.2f} (tau={rec['tau_cons_at_peak']:.2f}, det={detected}) "
          f"at sep={rec['best_grid_sep_as']:.2f}\" PA={rec['best_grid_pa_deg']:5.1f}d dK={rec['rec_dK']}")

# Save trained model state (14 centered Train stars + metadata), Audit calibration, and diagnostics
np.savez_compressed(
    DATA_DIR / "trained_psf_model.npz",
    centered_train=np.array(centered_train, dtype=np.float64),
    x_full=np.array([t["x_full"] for t in train_prepped]),
    y_full=np.array([t["y_full"] for t in train_prepped]),
    bp_rp=np.array([t["bp_rp"] for t in train_prepped]),
    w_snr=np.array([t["w_snr"] for t in train_prepped]),
    star_ids=np.array([t["star_id"] for t in train_prepped]),
)
audit_grid_df.to_csv(RES_DIR / "audit_controls_grid.csv", index=False)
all_oos_grid_df.to_csv(RES_DIR / "oos22_controls_grid.csv", index=False)
all_summaries_df.to_csv(RES_DIR / "oos22_control_summaries.csv", index=False)

out_cal = {
    "protocol_sha256": lock["sha256"],
    "best_model_train_loo": best_model,
    "spline_roundtrip_max_err_pct": round(rt_err * 100.0, 5),
    "target_local_jacobian_arcsec_pix": J_target.tolist(),
    "target_local_scale_geom_arcsec_pix": round(scale_geom, 6),
    "train_loo_model_comparison": loo_summary,
    "audit_m0_vs_best_med_rms_full_pct": {
        "M0_mean": round(float(np.median(audit_m0_rms)), 4),
        best_model: round(float(np.median([s["rms_full_pct"] for s in audit_summaries])), 4),
    },
    "calibration_by_sep": cal_rows,
    "pa_dependent_sigma_sys": pa_sys_table,
    "systematic_correlations_oos22": sys_corrs,
    "color_and_snr_audit": color_audit,
    "positive_control_binaries": pos_controls,
}
(RES_DIR / "psf_training_and_audit_calibration.json").write_text(json.dumps(out_cal, indent=2) + "\n")
print("\nSaved ./wfcam211/results/psf_training_and_audit_calibration.json and trained_psf_model.npz")
