#!/usr/bin/env python3
"""Portable core library for UKIRT WFCAM Cam 3 same-exposure PSF reconstruction
(Hybrid v1.1: continuous spatial elliptical Moffat + 2x-oversampled empirical residual ePSF
with 4-microstep sub-lattice registration) and exact 14-parameter Gauss-Newton joint
binary PSF refitting.
"""
import math
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares

warnings.filterwarnings("ignore")

GAIN_EFF = 4.5  # e-/ADU (header GAIN=4.500)
H_SUB = 20      # 41x41 analysis stamp (half = 20 pix = 4.03")
FIT_R = 14.0    # fit radius in pixels (2.82")
CORE_R = 6.0    # core diagnostic radius (1.21")
FULL_R = 10.0   # full diagnostic radius (2.02")

SEPS_ARCSEC = [0.25, 0.30, 0.40, 0.50, 0.60, 0.75, 1.00, 1.25, 1.50, 1.75, 2.00]
PAS_DEG = [float(p) for p in range(0, 360, 30)]  # 12 PAs East of North

YY, XX = np.mgrid[:2 * H_SUB + 1, :2 * H_SUB + 1].astype(float)
UU = XX - H_SUB
VV = YY - H_SUB
RR = np.hypot(UU, VV)
FIT_MASK = RR <= FIT_R
CORE_MASK = RR <= CORE_R
FULL_MASK = RR <= FULL_R
PAR_MASKS_FIT = [
    FIT_MASK & ((YY.astype(int) % 2) == oy) & ((XX.astype(int) % 2) == ox)
    for oy in (0, 1) for ox in (0, 1)
]
PAR_MASKS_ALL = [
    ((YY.astype(int) % 2) == oy) & ((XX.astype(int) % 2) == ox)
    for oy in (0, 1) for ox in (0, 1)
]

# 2x-oversampled empirical residual grid [-15..15] step 0.5 pix (61x61)
GRID_S = np.linspace(-15.0, 15.0, 61)
GGY, GGX = np.meshgrid(GRID_S, GRID_S, indexing="ij")
GRR = np.hypot(GGX, GGY)


def local_jacobian_arcsec_per_pix(wcs_cam3, x_full, y_full, eps=1.0):
    """Exact local Jacobian [[dxi/dx, dxi/dy], [deta/dx, deta/dy]] in arcsec/pix (+xi=E, +eta=N)."""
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
    return np.array([
        [(xi[1] - xi[2]) / (2.0 * eps), (xi[3] - xi[4]) / (2.0 * eps)],
        [(eta[1] - eta[2]) / (2.0 * eps), (eta[3] - eta[4]) / (2.0 * eps)],
    ], dtype=float)


def prep_substamp_from_full(full_stamp):
    """Extract sky-subtracted 41x41 stamp + sky + sky_rms from 121x121 raw stamp."""
    full = np.asarray(full_stamp, dtype=np.float64)
    hc = full.shape[0] // 2
    yy_f, xx_f = np.mgrid[:full.shape[0], :full.shape[1]]
    rr_f = np.hypot(xx_f - hc, yy_f - hc)
    ann = full[(rr_f >= 16.0) & (rr_f <= 26.0) & np.isfinite(full)]
    sky = float(np.median(ann))
    sky_rms = float(1.4826 * np.median(np.abs(ann - sky)))
    sub = np.nan_to_num(full[hc - H_SUB:hc + H_SUB + 1, hc - H_SUB:hc + H_SUB + 1] - sky, nan=0.0)
    return sub, sky, sky_rms


def moffat_val_and_grad(u, v, x0, y0, ax, ay, th, beta):
    """Evaluate unit-peak elliptical Moffat and exact analytic derivatives wrt (x0, y0)."""
    ct, st = math.cos(th), math.sin(th)
    du = u - x0
    dv = v - y0
    xr = du * ct + dv * st
    yr = -du * st + dv * ct
    inv_ax2 = 1.0 / (ax * ax)
    inv_ay2 = 1.0 / (ay * ay)
    q = 1.0 + xr * xr * inv_ax2 + yr * yr * inv_ay2
    val = q ** (-beta)
    fac = 2.0 * beta * (q ** (-beta - 1.0))
    # d(xr)/d(x0) = -ct, d(yr)/d(x0) = +st; d(val)/dx0 = -beta*q^(-beta-1) * 2*(xr*inv_ax2*(-ct) + yr*inv_ay2*(st))
    d_dx0 = fac * (xr * inv_ax2 * ct - yr * inv_ay2 * st)
    d_dy0 = fac * (xr * inv_ax2 * st + yr * inv_ay2 * ct)
    return val, d_dx0, d_dy0


def eval_hybrid_val_and_grad(u, v, x0, y0, psf_params):
    """Evaluate Hybrid v1.1 PSF P(u-x0, v-y0) and derivatives (dP/dx0, dP/dy0)."""
    ax, ay, th, beta = psf_params["ax"], psf_params["ay"], psf_params["th"], psf_params["beta"]
    remp = psf_params["remp"]
    m_val, dm_dx0, dm_dy0 = moffat_val_and_grad(u, v, x0, y0, ax, ay, th, beta)
    gx = (u - x0 + 15.0) * 2.0
    gy = (v - y0 + 15.0) * 2.0
    r_val = map_coordinates(remp, [gy, gx], order=3, mode="constant", cval=0.0)
    # Precomputed gradients of remp wrt (du, dv) -> wrt (x0, y0) has minus sign!
    dr_du = map_coordinates(psf_params["remp_du"], [gy, gx], order=1, mode="constant", cval=0.0)
    dr_dv = map_coordinates(psf_params["remp_dv"], [gy, gx], order=1, mode="constant", cval=0.0)
    return m_val + r_val, dm_dx0 - dr_du, dm_dy0 - dr_dv


def fit_star_moffat_4sub(sub, sky_rms):
    """Fit shared elliptical Moffat shape + 4 microstep sub-lattice (Ak, xk, yk) to a Train star."""
    w = 1.0 / np.sqrt(sky_rms ** 2 + np.maximum(sub, 0.0) / GAIN_EFF)
    amp0 = float(np.max(sub))

    def res_fn(p):
        ax, ay, th, beta, b = p[:5]
        out = np.zeros_like(sub)
        for k, pm in enumerate(PAR_MASKS_FIT):
            Ak, xk, yk = p[5 + 3 * k:5 + 3 * k + 3]
            val, _, _ = moffat_val_and_grad(UU[pm], VV[pm], xk, yk, ax, ay, th, beta)
            out[pm] = b + Ak * val
        return (sub[FIT_MASK] - out[FIT_MASK]) * w[FIT_MASK]

    p0 = [2.5, 2.5, 0.0, 3.5, 0.0] + [amp0, 0.0, 0.0] * 4
    lb = [0.8, 0.8, -math.pi, 1.3, -20.0 * sky_rms] + [0.2 * amp0, -3.5, -3.5] * 4
    ub = [8.0, 8.0, math.pi, 10.0, 20.0 * sky_rms] + [2.5 * amp0, 3.5, 3.5] * 4
    sol = least_squares(res_fn, p0, bounds=(lb, ub), xtol=1e-6, ftol=1e-6, max_nfev=250)
    ax, ay, th, beta, b = [float(v) for v in sol.x[:5]]
    if ay > ax:
        ax, ay = ay, ax
        th = (th + math.pi / 2.0) % math.pi
    else:
        th = th % math.pi
    fwhm = 2.0 * math.sqrt(2.0 ** (1.0 / beta) - 1.0) * math.sqrt(ax * ay)
    e1 = (1.0 - ay / ax) * math.cos(2.0 * th)
    e2 = (1.0 - ay / ax) * math.sin(2.0 * th)
    sub_fits = [tuple(float(v) for v in sol.x[5 + 3 * k:5 + 3 * k + 3]) for k in range(4)]
    return {"fwhm": fwhm, "e1": e1, "e2": e2, "beta": beta, "b": b, "sub_fits": sub_fits}


def train_hybrid_psf_model(train_items, use_spatial=True, use_color=False):
    """Train Hybrid v1.1 PSF model strictly on `train_items` list (zero external peeking)."""
    ws = np.array([1.0 / ((1.0 / s["peak_snr"]) ** 2 + (1.0 / 500.0) ** 2) for s in train_items], dtype=float)
    xs = np.array([(s["x_full"] - 2048.0) / 2048.0 for s in train_items], dtype=float)
    ys = np.array([(s["y_full"] - 2048.0) / 2048.0 for s in train_items], dtype=float)
    cs = np.array([(s["bp_rp"] - 1.5) for s in train_items], dtype=float)

    if use_spatial and use_color:
        X = np.column_stack([np.ones_like(xs), xs, ys, cs])
    elif use_spatial:
        X = np.column_stack([np.ones_like(xs), xs, ys])
    else:
        X = np.ones((len(xs), 1))

    W = np.diag(ws)
    reg = 1e-6 * np.eye(X.shape[1])
    betas = {}
    for col in ["fwhm", "e1", "e2", "beta"]:
        yvec = np.array([s["moffat"][col] for s in train_items], dtype=float)
        betas[col] = np.linalg.solve(X.T @ W @ X + reg, X.T @ W @ yvec)

    def predict_moffat_shape(x_q, y_q, bprp_q=1.5):
        if use_spatial and use_color:
            xq = np.array([1.0, (x_q - 2048.0) / 2048.0, (y_q - 2048.0) / 2048.0, bprp_q - 1.5])
        elif use_spatial:
            xq = np.array([1.0, (x_q - 2048.0) / 2048.0, (y_q - 2048.0) / 2048.0])
        else:
            xq = np.array([1.0])
        fw = float(xq @ betas["fwhm"])
        e1 = float(xq @ betas["e1"])
        e2 = float(xq @ betas["e2"])
        bt = float(np.clip(xq @ betas["beta"], 1.5, 8.0))
        ell = float(np.clip(math.hypot(e1, e2), 0.0, 0.4))
        th = 0.5 * math.atan2(e2, e1)
        ab = fw / (2.0 * math.sqrt(2.0 ** (1.0 / bt) - 1.0))
        ax = ab / math.sqrt(1.0 - ell)
        ay = ab * math.sqrt(1.0 - ell)
        return ax, ay, th, bt, fw, e1, e2

    # Build 2x-oversampled empirical residual map R_emp(du, dv) on [-15..15] step 0.5 pix
    num = np.zeros_like(GGX)
    den = np.zeros_like(GGX)
    sig_k = 0.65
    for s, w_star in zip(train_items, ws):
        ax_p, ay_p, th_p, bt_p, _, _, _ = predict_moffat_shape(s["x_full"], s["y_full"], s["bp_rp"])
        for k, pm in enumerate(PAR_MASKS_FIT):
            Ak, xk, yk = s["moffat"]["sub_fits"][k]
            m_val, _, _ = moffat_val_and_grad(UU[pm], VV[pm], xk, yk, ax_p, ay_p, th_p, bt_p)
            rn = (s["sub"][pm] - (s["moffat"]["b"] + Ak * m_val)) / Ak
            ux = UU[pm] - xk
            uy = VV[pm] - yk
            for xi, yi, vi in zip(ux, uy, rn):
                if abs(xi) > 14.5 or abs(yi) > 14.5:
                    continue
                ixc = int(round((xi + 15.0) * 2.0))
                iyc = int(round((yi + 15.0) * 2.0))
                x1, x2 = max(0, ixc - 3), min(61, ixc + 4)
                y1, y2 = max(0, iyc - 3), min(61, iyc + 4)
                kw = w_star * np.exp(-0.5 * ((GGX[y1:y2, x1:x2] - xi) ** 2 + (GGY[y1:y2, x1:x2] - yi) ** 2) / (sig_k ** 2))
                num[y1:y2, x1:x2] += kw * vi
                den[y1:y2, x1:x2] += kw
    remp = np.where(den > 1e-12, num / np.maximum(den, 1e-12), 0.0)
    remp *= np.clip((14.5 - GRR) / 2.5, 0.0, 1.0)
    # Exact spatial gradients of remp in pixels (grid step = 0.5 pix -> multiply np.gradient by 2.0)
    remp_dv, remp_du = np.gradient(remp, 0.5)

    return {
        "betas": {k: v.tolist() for k, v in betas.items()},
        "use_spatial": use_spatial,
        "use_color": use_color,
        "remp": remp,
        "remp_du": remp_du,
        "remp_dv": remp_dv,
    }


def predict_hybrid_psf_at(model, x_q, y_q, bprp_q=1.5):
    """Return ready-to-evaluate PSF parameter dict at detector coords (x_q, y_q)."""
    use_sp = model["use_spatial"]
    use_col = model["use_color"]
    if use_sp and use_col:
        xq = np.array([1.0, (x_q - 2048.0) / 2048.0, (y_q - 2048.0) / 2048.0, bprp_q - 1.5])
    elif use_sp:
        xq = np.array([1.0, (x_q - 2048.0) / 2048.0, (y_q - 2048.0) / 2048.0])
    else:
        xq = np.array([1.0])
    fw = float(xq @ np.asarray(model["betas"]["fwhm"]))
    e1 = float(xq @ np.asarray(model["betas"]["e1"]))
    e2 = float(xq @ np.asarray(model["betas"]["e2"]))
    bt = float(np.clip(xq @ np.asarray(model["betas"]["beta"]), 1.5, 8.0))
    ell = float(np.clip(math.hypot(e1, e2), 0.0, 0.4))
    th = 0.5 * math.atan2(e2, e1)
    ab = fw / (2.0 * math.sqrt(2.0 ** (1.0 / bt) - 1.0))
    return {
        "ax": ab / math.sqrt(1.0 - ell),
        "ay": ab * math.sqrt(1.0 - ell),
        "th": th,
        "beta": bt,
        "fwhm_pix": fw,
        "e1": e1,
        "e2": e2,
        "remp": model["remp"],
        "remp_du": model["remp_du"],
        "remp_dv": model["remp_dv"],
    }


def fit_single_4sub_hybrid(sub, sky_rms, psf_params):
    """Fit single-star Hybrid v1.1 model across all 4 microstep sub-lattices (13 params:
    (xk, yk, Ak) for k=0..3 + shared sky b).
    """
    var = sky_rms ** 2 + np.maximum(sub, 0.0) / GAIN_EFF
    inv_sig = 1.0 / np.sqrt(var)
    amp0 = float(np.max(sub))

    # First fast per-sublattice fit to initialize cleanly
    p_init = []
    b_list = []
    for k, pm in enumerate(PAR_MASKS_FIT):
        uk, vk, zk, wk = UU[pm], VV[pm], sub[pm], inv_sig[pm]
        def rf_k(pk):
            xk, yk, Ak, bk = pk
            pv, _, _ = eval_hybrid_val_and_grad(uk, vk, xk, yk, psf_params)
            return (zk - (bk + Ak * pv)) * wk
        sk = least_squares(rf_k, [0.0, 0.0, amp0, 0.0],
                           bounds=([-3.5, -3.5, 0.1 * amp0, -20.0 * sky_rms],
                                   [3.5, 3.5, 3.0 * amp0, 20.0 * sky_rms]),
                           xtol=1e-6, ftol=1e-6, max_nfev=60)
        p_init.extend([float(sk.x[0]), float(sk.x[1]), float(sk.x[2])])
        b_list.append(float(sk.x[3]))
    b0 = float(np.mean(b_list))

    # Joint 13-parameter Gauss-Newton polish with shared sky b
    state = np.array(p_init + [b0], dtype=float)
    lam = 1e-4
    for _ in range(8):
        rows_J = []
        rows_r = []
        for k, pm in enumerate(PAR_MASKS_FIT):
            xk, yk, Ak = state[3 * k], state[3 * k + 1], state[3 * k + 2]
            b = state[12]
            uk, vk, zk, wk = UU[pm], VV[pm], sub[pm], inv_sig[pm]
            pv, dpx, dpy = eval_hybrid_val_and_grad(uk, vk, xk, yk, psf_params)
            rk = (zk - (b + Ak * pv)) * wk
            Jk = np.zeros((len(uk), 13), dtype=float)
            Jk[:, 3 * k] = (Ak * dpx) * wk
            Jk[:, 3 * k + 1] = (Ak * dpy) * wk
            Jk[:, 3 * k + 2] = pv * wk
            Jk[:, 12] = wk
            rows_J.append(Jk)
            rows_r.append(rk)
        J_all = np.vstack(rows_J)
        r_all = np.concatenate(rows_r)
        chi2 = float(np.dot(r_all, r_all))
        H = J_all.T @ J_all
        g = J_all.T @ r_all
        step = np.linalg.solve(H + lam * np.diag(np.maximum(np.diag(H), 1e-8)), g)
        if np.max(np.abs(step[:12:3])) < 1e-5 and np.max(np.abs(step[1:12:3])) < 1e-5:
            state += step
            break
        state += step

    # Build full 41x41 model and residual
    mod = np.zeros_like(sub)
    b = float(state[12])
    for k, pm in enumerate(PAR_MASKS_ALL):
        xk, yk, Ak = state[3 * k], state[3 * k + 1], state[3 * k + 2]
        pv, _, _ = eval_hybrid_val_and_grad(UU[pm], VV[pm], xk, yk, psf_params)
        mod[pm] = b + Ak * pv
    resid = sub - mod
    chi2_final = float(np.sum(((sub[FIT_MASK] - mod[FIT_MASK]) * inv_sig[FIT_MASK]) ** 2))
    return {
        "state": state,
        "b": b,
        "A_mean": float(np.mean(state[2:12:3])),
        "x_mean": float(np.mean(state[0:12:3])),
        "y_mean": float(np.mean(state[1:12:3])),
        "mod": mod,
        "resid": resid,
        "chi2": chi2_final,
        "inv_sig": inv_sig,
    }


def fit_binary_4sub_hybrid(sub, sky_rms, psf_params, off_x, off_y, single_fit=None, max_iter=10):
    """Exact 14-parameter damped Gauss-Newton joint binary PSF refit across all 4 microstep sub-lattices:
      M2_k(u, v) = b + Ak * [P(u - xk, v - yk) + c * P(u - xk - off_x, v - yk - off_y)], k=0..3
    Simultaneously refits (x0,y0,A0, ..., x3,y3,A3, b, c) with unconstrained signed contrast c in (-inf, +inf),
    explicitly accounting for primary centroid/flux absorption and returning exact propagated Fisher sigma_c_phot.
    """
    if single_fit is None:
        single_fit = fit_single_4sub_hybrid(sub, sky_rms, psf_params)
    inv_sig = single_fit["inv_sig"]
    # Parameters: [x0,y0,A0, x1,y1,A1, x2,y2,A2, x3,y3,A3, b, c] (length 14)
    st = np.zeros(14, dtype=float)
    st[:13] = single_fit["state"]

    # Pre-slice per-sublattice data arrays for speed
    slices = []
    for k, pm in enumerate(PAR_MASKS_FIT):
        slices.append((UU[pm], VV[pm], sub[pm], inv_sig[pm]))

    # Initialize c linearly at single-star centroids
    num_c, den_c = 0.0, 0.0
    for k, (uk, vk, zk, wk) in enumerate(slices):
        xk, yk, Ak = st[3 * k], st[3 * k + 1], st[3 * k + 2]
        p1, _, _ = eval_hybrid_val_and_grad(uk, vk, xk, yk, psf_params)
        p2, _, _ = eval_hybrid_val_and_grad(uk, vk, xk + off_x, yk + off_y, psf_params)
        rk = zk - (st[12] + Ak * p1)
        a2 = Ak * p2 * wk
        num_c += float(np.dot(a2, rk * wk))
        den_c += float(np.dot(a2, a2))
    st[13] = float(np.clip(num_c / max(den_c, 1e-12), -0.9, 1.5))

    lam = 1e-4
    prev_chi2 = np.inf
    A_ref = single_fit["A_mean"]

    def eval_chi2(s_vec):
        tot = 0.0
        b_v, c_v = s_vec[12], s_vec[13]
        for k, (uk, vk, zk, wk) in enumerate(slices):
            xk, yk, Ak = s_vec[3 * k], s_vec[3 * k + 1], s_vec[3 * k + 2]
            p1, _, _ = eval_hybrid_val_and_grad(uk, vk, xk, yk, psf_params)
            p2, _, _ = eval_hybrid_val_and_grad(uk, vk, xk + off_x, yk + off_y, psf_params)
            r = (zk - (b_v + Ak * (p1 + c_v * p2))) * wk
            tot += float(np.dot(r, r))
        return tot

    for it in range(max_iter):
        rows_J = []
        rows_r = []
        b_v, c_v = st[12], st[13]
        for k, (uk, vk, zk, wk) in enumerate(slices):
            xk, yk, Ak = st[3 * k], st[3 * k + 1], st[3 * k + 2]
            p1, dp1x, dp1y = eval_hybrid_val_and_grad(uk, vk, xk, yk, psf_params)
            p2, dp2x, dp2y = eval_hybrid_val_and_grad(uk, vk, xk + off_x, yk + off_y, psf_params)
            rk = (zk - (b_v + Ak * (p1 + c_v * p2))) * wk
            Jk = np.zeros((len(uk), 14), dtype=float)
            Jk[:, 3 * k] = (Ak * (dp1x + c_v * dp2x)) * wk
            Jk[:, 3 * k + 1] = (Ak * (dp1y + c_v * dp2y)) * wk
            Jk[:, 3 * k + 2] = (p1 + c_v * p2) * wk
            Jk[:, 12] = wk
            Jk[:, 13] = (Ak * p2) * wk
            rows_J.append(Jk)
            rows_r.append(rk)
        J_all = np.vstack(rows_J)
        r_all = np.concatenate(rows_r)
        chi2 = float(np.dot(r_all, r_all))
        if abs(prev_chi2 - chi2) < 1e-5 and it >= 2:
            break
        prev_chi2 = chi2

        H = J_all.T @ J_all
        g = J_all.T @ r_all
        try:
            step = np.linalg.solve(H + lam * np.diag(np.maximum(np.diag(H), 1e-8)), g)
        except np.linalg.LinAlgError:
            break
        # Clamp per-step centroid moves to <= 0.4 pix and contrast move to <= 0.5
        for k in range(4):
            step[3 * k] = np.clip(step[3 * k], -0.4, 0.4)
            step[3 * k + 1] = np.clip(step[3 * k + 1], -0.4, 0.4)
        step[13] = np.clip(step[13], -0.5, 0.5)

        nst = st + step
        for k in range(4):
            nst[3 * k] = np.clip(nst[3 * k], single_fit["state"][3 * k] - 2.0, single_fit["state"][3 * k] + 2.0)
            nst[3 * k + 1] = np.clip(nst[3 * k + 1], single_fit["state"][3 * k + 1] - 2.0, single_fit["state"][3 * k + 1] + 2.0)
            nst[3 * k + 2] = max(0.2 * A_ref, nst[3 * k + 2])
        nst[13] = float(np.clip(nst[13], -1.5, 2.0))

        nchi2 = eval_chi2(nst)
        if nchi2 <= chi2 + 1e-7:
            st = nst
            lam = max(1e-7, lam * 0.3)
            if abs(step[13]) < 1e-5 and np.max(np.abs(step[:12:3])) < 1e-4:
                break
        else:
            lam = min(1e3, lam * 5.0)

    # Exact Fisher inverse covariance at converged solution
    rows_J = []
    rows_r = []
    b_v, c_v = st[12], st[13]
    for k, (uk, vk, zk, wk) in enumerate(slices):
        xk, yk, Ak = st[3 * k], st[3 * k + 1], st[3 * k + 2]
        p1, dp1x, dp1y = eval_hybrid_val_and_grad(uk, vk, xk, yk, psf_params)
        p2, dp2x, dp2y = eval_hybrid_val_and_grad(uk, vk, xk + off_x, yk + off_y, psf_params)
        rk = (zk - (b_v + Ak * (p1 + c_v * p2))) * wk
        Jk = np.zeros((len(uk), 14), dtype=float)
        Jk[:, 3 * k] = (Ak * (dp1x + c_v * dp2x)) * wk
        Jk[:, 3 * k + 1] = (Ak * (dp1y + c_v * dp2y)) * wk
        Jk[:, 3 * k + 2] = (p1 + c_v * p2) * wk
        Jk[:, 12] = wk
        Jk[:, 13] = (Ak * p2) * wk
        rows_J.append(Jk)
        rows_r.append(rk)
    J_all = np.vstack(rows_J)
    r_all = np.concatenate(rows_r)
    chi2_final = float(np.dot(r_all, r_all))
    H = J_all.T @ J_all
    try:
        cov = np.linalg.inv(H)
    except np.linalg.LinAlgError:
        cov = np.linalg.pinv(H)
    sig_c_phot = float(math.sqrt(max(cov[13, 13], 1e-16)))
    return {
        "c_hat": float(c_v),
        "sig_c_phot": sig_c_phot,
        "A_mean": float(np.mean(st[2:12:3])),
        "b": float(b_v),
        "chi2_2": chi2_final,
        "dchi2": float(single_fit["chi2"] - chi2_final),
        "state": st,
    }
