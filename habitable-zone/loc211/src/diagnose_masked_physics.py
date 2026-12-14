"""Strictly blinded physics diagnostic on masked C5/C16/C18 data:
1. Inspect POS_CORR trajectory, local vs global empirical gradients vs Kepler PRF.
2. Measure spatio-temporal residual structure (spatial modes x temporal lags)
   after local pointing+time modeling on masked windows.
3. Check thruster-reset / cadence-anomaly effects on dipole residuals.
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import least_squares

from k2_data import ALL_EVENTS, load_all_campaigns


def main() -> None:
    camps = load_all_campaigns(allow_unblind=False)
    for c in (5, 16, 18):
        d = camps[c]
        safe = d.safe_train_mask
        core = d.in_core36
        t = d.time[safe]
        pos = d.pos[safe]
        cad = d.cadence[safe]
        thr = d.thruster_flag[safe]
        imp = d.impulse_flag[safe]

        sky_med = float(np.nanmedian(d.flux[safe][:, d.outer_sky]))
        F = d.flux[safe][:, core] - sky_med
        E = d.sigma_phys[safe][:, core]
        grid = d.grid[core]

        print(f"\n================ CAMPAIGN {c} (Ch {d.channel}) ================")
        print(f"  Time span: {t.min():.2f} .. {t.max():.2f} ({t.max()-t.min():.1f} d), N_safe={len(t)}")
        print(f"  POS_CORR1 range: [{pos[:,0].min():+.3f}, {pos[:,0].max():+.3f}], std={pos[:,0].std():.4f}")
        print(f"  POS_CORR2 range: [{pos[:,1].min():+.3f}, {pos[:,1].max():+.3f}], std={pos[:,1].std():.4f}")
        print(f"  Thruster flagged: {int(thr.sum())} ({100*thr.mean():.1f}%), Impulse flagged: {int(imp.sum())}")

        # Check local vs global POS_CORR variation (1-day running detrended POS_CORR)
        # Compute high-pass POS_CORR (subtract 2-day rolling median)
        pos_hp = np.zeros_like(pos)
        for i in range(len(t)):
            m = np.abs(t - t[i]) < 1.0
            pos_hp[i] = pos[i] - np.median(pos[m], axis=0)
        evals_hp, evecs_hp = np.linalg.eigh(np.cov(pos_hp.T))
        ord_hp = np.argsort(evals_hp)[::-1]
        print(f"  High-pass (<2d) POS_CORR std: major={np.sqrt(evals_hp[ord_hp[0]]):.4f} pix, minor={np.sqrt(evals_hp[ord_hp[1]]):.4f} pix")
        print(f"  High-pass roll vec: [{evecs_hp[0, ord_hp[0]]:+.4f}, {evecs_hp[1, ord_hp[0]]:+.4f}]")

        # Measure empirical flux-weighted centroid (pipeline aperture) vs POS_CORR on masked data
        ap_c = d.in_pipeline_ap[core]
        F_ap = np.maximum(F[:, ap_c], 0.0)
        tot_ap = np.sum(F_ap, axis=1)
        cx = (F_ap @ grid[ap_c, 0]) / tot_ap
        cy = (F_ap @ grid[ap_c, 1]) / tot_ap
        cx -= np.median(cx)
        cy -= np.median(cy)
        # Correlation of (cx, cy) with (pos[:,0], pos[:,1])
        r11 = np.corrcoef(cx, pos[:, 0])[0, 1]
        r22 = np.corrcoef(cy, pos[:, 1])[0, 1]
        r12 = np.corrcoef(cx, pos[:, 1])[0, 1]
        r21 = np.corrcoef(cy, pos[:, 0])[0, 1]
        # Slope d(cx)/d(pos1) and d(cy)/d(pos2)
        s1 = np.polyfit(pos[:, 0] - np.median(pos[:, 0]), cx, 1)[0]
        s2 = np.polyfit(pos[:, 1] - np.median(pos[:, 1]), cy, 1)[0]
        print(f"  Centroid vs POS_CORR corr: (cx,p1)={r11:+.4f} (slope {s1:+.3f}), (cy,p2)={r22:+.4f} (slope {s2:+.3f}), cross=({r12:+.3f},{r21:+.3f})")

        # Check why C16 had negative xroll grad: compute empirical gradient with NO time polynomial vs local 5d vs global 1st-order time!
        med_img = np.median(F, axis=0)
        tot_flux = float(np.sum(med_img))
        ref_norm = med_img / tot_flux
        pos_med = np.median(pos, axis=0)
        start = d.ref_pix + pos_med
        opt = least_squares(
            lambda p: (d.prf.evaluate(grid, p) / np.sum(d.prf.evaluate(grid, p)) - ref_norm) / np.sqrt(np.maximum(ref_norm, 0.004)),
            start,
            bounds=(start - 1.5, start + 1.5),
        )
        prf_cen = opt.x
        prf_img = d.prf.evaluate(grid, prf_cen)
        scale_f = tot_flux / np.sum(prf_img)
        eps = 0.02
        g_prf_x = (d.prf.evaluate(grid, prf_cen + [eps, 0]) - d.prf.evaluate(grid, prf_cen - [eps, 0])) / (2 * eps) * scale_f
        g_prf_y = (d.prf.evaluate(grid, prf_cen + [0, eps]) - d.prf.evaluate(grid, prf_cen - [0, eps])) / (2 * eps) * scale_f

        # Fit F_norm = a0 + gx*dx + gy*dy + poly2(dx,dy) + linear(t) (using raw POS_CORR x,y directly)
        F_norm = F / np.sum(F, axis=1, keepdims=True)
        dx = pos[:, 0] - pos_med[0]
        dy = pos[:, 1] - pos_med[1]
        tn = (t - np.median(t)) / (0.5 * (t.max() - t.min()))
        for label, X in [
            ("poly2(dx,dy) + lin(t)", np.column_stack([np.ones(len(t)), dx, dy, dx**2, dx*dy, dy**2, tn])),
            ("poly3(dx,dy) + leg3(t)", np.column_stack([np.ones(len(t)), dx, dy, dx**2, dx*dy, dy**2, dx**3, dx**2*dy, dx*dy**2, dy**3, tn, tn**2, tn**3])),
        ]:
            # Robust fit
            w = np.ones(len(t))
            for _ in range(4):
                coef = np.linalg.lstsq(X * w[:, None], F_norm * w[:, None], rcond=None)[0]
                res = F_norm - X @ coef
                rms = np.sqrt(np.mean(res**2, axis=1))
                mr = 1.4826 * np.median(np.abs(rms - np.median(rms)))
                w = 1.0 / (1.0 + (rms / max(3.0 * mr, 1e-6)) ** 4)
            gx = coef[1] * tot_flux
            gy = coef[2] * tot_flux
            cx_cos = np.dot(gx, g_prf_x) / (np.linalg.norm(gx) * np.linalg.norm(g_prf_x))
            cy_cos = np.dot(gy, g_prf_y) / (np.linalg.norm(gy) * np.linalg.norm(g_prf_y))
            print(f"  Global {label:24s}: cos(gx,PRF)={cx_cos:+.4f} (rat {np.linalg.norm(gx)/np.linalg.norm(g_prf_x):.3f}), cos(gy,PRF)={cy_cos:+.4f} (rat {np.linalg.norm(gy)/np.linalg.norm(g_prf_y):.3f})")

        # Now check LOCAL 5.5-day window residuals (like difference_211904757.py) on 15 masked test centers!
        # Measure: (a) local residual MAD vs physical error, (b) lag-1..4 autocorrelation of monopole & dipole modes,
        # (c) whether thruster-flagged cadences have much higher dipole scatter!
        centers = np.linspace(t.min() + 6.0, t.max() - 6.0, 12)
        ac_mono, ac_dx, ac_dy = {k: [] for k in (1, 2, 3, 4)}, {k: [] for k in (1, 2, 3, 4)}, {k: [] for k in (1, 2, 3, 4)}
        rms_thr_yes, rms_thr_no = [], []
        jit_dx_all, jit_dy_all = [], []
        med_err = np.median(E, axis=0)
        iv = 1.0 / (med_err ** 2)
        norm_gx = float(np.sum(iv * g_prf_x ** 2))
        norm_gy = float(np.sum(iv * g_prf_y ** 2))

        for tc in centers:
            sel = np.abs(t - tc) < 5.5
            if sel.sum() < 150:
                continue
            tw = t[sel]
            Fw = F[sel]
            posw = pos[sel]
            cadw = cad[sel]
            thrw = thr[sel]
            # Local PCA of pointing
            dpw = posw - np.median(posw, axis=0)
            ev, evec = np.linalg.eigh(dpw.T @ dpw)
            uv = dpw @ evec
            uv = uv / np.maximum(0.001, np.std(uv, axis=0))
            u, b = uv[:, 0], uv[:, 1]
            # Smooth time + pointing polynomial (same structure as difference_211904757)
            P = np.polynomial.legendre.legvander((tw - tc) / 5.5, 3)
            Xw = np.column_stack([P, u, b, b**2, b**3, b**4, u*b, u**2, (tw - tc)*b, b[:, None]*P[:, 2:4], u[:, None]*P[:, 1:3]])
            kern = (1.0 - ((tw - tc) / 5.5) ** 2) ** 2
            alpha = kern.copy()
            for _ in range(5):
                r = Xw.T * alpha
                Q = np.linalg.solve(r @ Xw + 1e-6 * np.eye(Xw.shape[1]), r)
                R = Fw - Xw @ (Q @ Fw)
                tot_r = np.sum(R[:, ap_c], axis=1)
                sx = max(1e-5, 1.4826 * np.median(np.abs(tot_r - np.median(tot_r))))
                wt = 1.0 / (1.0 + (tot_r / (3.7 * sx)) ** 4)
                alpha = kern * wt
            # Project R onto monopole, g_prf_x, g_prf_y
            s_m = np.sum(R[:, ap_c], axis=1) / tot_flux * 1e6  # ppm
            s_x = ((R * iv) @ g_prf_x) / norm_gx * 1e3  # mpix
            s_y = ((R * iv) @ g_prf_y) / norm_gy * 1e3  # mpix
            good_w = (wt > 0.5) & (kern > 0.1)
            jit_dx_all.append(1.4826 * np.median(np.abs(s_x[good_w])))
            jit_dy_all.append(1.4826 * np.median(np.abs(s_y[good_w])))
            if np.any(thrw & (kern > 0.1)):
                rms_thr_yes.append(np.median(np.hypot(s_x[thrw & (kern > 0.1)], s_y[thrw & (kern > 0.1)])))
                rms_thr_no.append(np.median(np.hypot(s_x[(~thrw) & (kern > 0.1)], s_y[(~thrw) & (kern > 0.1)])))

            idx_map = {int(cc): i for i, cc in enumerate(cadw) if good_w[i]}
            for lag in (1, 2, 3, 4):
                p1, p2 = [], []
                for i, cc in enumerate(cadw):
                    if not good_w[i]:
                        continue
                    j = idx_map.get(int(cc) + lag)
                    if j is not None:
                        p1.append(i)
                        p2.append(j)
                if len(p1) > 30:
                    p1, p2 = np.array(p1), np.array(p2)
                    ac_mono[lag].append(np.corrcoef(s_m[p1], s_m[p2])[0, 1])
                    ac_dx[lag].append(np.corrcoef(s_x[p1], s_x[p2])[0, 1])
                    ac_dy[lag].append(np.corrcoef(s_y[p1], s_y[p2])[0, 1])

        print(f"  LOCAL 5.5d model residual jitter (MAD): dx={np.median(jit_dx_all):.3f} mpix, dy={np.median(jit_dy_all):.3f} mpix")
        if rms_thr_yes:
            print(f"  Median |dipole| (mpix): thruster_flag=1: {np.median(rms_thr_yes):.3f} vs thruster_flag=0: {np.median(rms_thr_no):.3f}")
        print(f"  LOCAL 5.5d lag-1..4 autocorr:")
        print(f"    monopole : {[round(float(np.median(ac_mono[k])), 3) for k in (1,2,3,4)]}")
        print(f"    dipole_x : {[round(float(np.median(ac_dx[k])), 3) for k in (1,2,3,4)]}")
        print(f"    dipole_y : {[round(float(np.median(ac_dy[k])), 3) for k in (1,2,3,4)]}")


if __name__ == "__main__":
    main()
