"""Strictly blinded inspection of masked K2 C5/C16/C18 TPFs, geometry, roll axes,
empirical OOT gradients vs Kepler PRF, temporal noise structure, and analytic CRLB.

Hard guard: allow_unblind=False (target windows are NaN in memory).
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from k2_data import (
    ALL_EVENTS,
    CADENCE_D,
    CYCLES,
    DURATION_D,
    FORMER_BKJD,
    GAIA_CSV_PATH,
    GAIA_DR4,
    INGRESS_FRAC,
    LOC_DIR,
    PRF_MAP,
    REF_EPOCHS,
    TPF_PATHS,
    bg_relative_offset_arcsec,
    bkjd_to_jyear,
    earth_parallax_offset_arcsec,
    load_all_campaigns,
    sha256_file,
    target_pm_offset_arcsec,
    transit_shape,
)


def main() -> None:
    print("=== INPUT SHA-256 RECEIPTS ===")
    receipts = {}
    for c, p in TPF_PATHS.items():
        s = sha256_file(p)
        receipts[f"tpf_{c}"] = {"path": str(p.relative_to(LOC_DIR.parent)), "sha256": s, "bytes": p.stat().st_size}
        print(f"  tpf_{c}: {s} ({p.stat().st_size} B)")
    seen_prf = set()
    for c, (m, o, p) in PRF_MAP.items():
        if p in seen_prf:
            continue
        seen_prf.add(p)
        s = sha256_file(p)
        receipts[f"prf_{m:02d}_{o}"] = {"path": str(p.relative_to(LOC_DIR.parent)), "sha256": s, "bytes": p.stat().st_size}
        print(f"  prf_{m:02d}.{o}: {s}")
    receipts["gaia_csv"] = {
        "path": str(GAIA_CSV_PATH.relative_to(LOC_DIR.parent)),
        "sha256": sha256_file(GAIA_CSV_PATH),
        "bytes": GAIA_CSV_PATH.stat().st_size,
    }
    print(f"  gaia_csv: {receipts['gaia_csv']['sha256']}")

    # Strictly blinded load
    camps = load_all_campaigns(allow_unblind=False)
    for c, d in camps.items():
        assert d.blinded is True
        assert np.isnan(d.flux[d.near_target_mask]).all(), "Blinding guard failed!"

    summary = {"receipts": receipts, "campaigns": {}, "events": [], "crlb": {}}

    print("\n=== CAMPAIGN GEOMETRY, ROLL AXES & POINTING COVERAGE (MASKED DATA) ===")
    # Also accumulate Fisher matrices for CRLB
    F_pure_comoving = np.zeros((3, 3))    # [delta, dE, dN]
    F_pure_bg = np.zeros((3, 3))          # [delta, dE_bg2017.5, dN_bg2017.5]
    F_rollfree_comoving = np.zeros((3, 3))  # marginalizing free per-cadence 1D roll shift
    F_emp_white_comoving = np.zeros((3, 3))
    F_emp_corr_comoving = np.zeros((3, 3))
    F_per_camp_pure = {}
    F_per_camp_rollfree = {}

    for c in (5, 16, 18):
        d = camps[c]
        safe = d.safe_train_mask
        core = d.in_core36
        t_safe = d.time[safe]
        pos_safe = d.pos[safe]
        pos_med = np.median(pos_safe, axis=0)
        dpos = pos_safe - pos_med

        # PCA of pointing variations in detector coordinates
        cov_pos = np.cov(dpos.T)
        evals, evecs = np.linalg.eigh(cov_pos)
        # Sort descending: major = roll axis, minor = cross-roll axis
        order = np.argsort(evals)[::-1]
        evals = evals[order]
        evecs = evecs[:, order]
        roll_pix = evecs[:, 0]
        xroll_pix = evecs[:, 1]
        # Sky directions of roll and cross-roll axes
        roll_sky = d.wcs_mat @ roll_pix
        roll_sky /= np.linalg.norm(roll_sky)
        xroll_sky = d.wcs_mat @ xroll_pix
        xroll_sky /= np.linalg.norm(xroll_sky)
        roll_pa_deg = math.degrees(math.atan2(roll_sky[0], roll_sky[1])) % 180.0

        # Projections along roll and cross-roll
        u_roll = dpos @ roll_pix
        u_xroll = dpos @ xroll_pix
        r_p5_95 = np.percentile(u_roll, [5, 95])
        xr_p5_95 = np.percentile(u_xroll, [5, 95])

        # Local sky offset check on outer_sky pixels
        if np.any(d.outer_sky):
            sky_med = float(np.nanmedian(d.flux[safe][:, d.outer_sky]))
        else:
            sky_med = 0.0

        # Median OOT core flux image and PRF fit on masked data
        F_core = d.flux[safe][:, core] - sky_med
        E_core = d.sigma_phys[safe][:, core]
        grid_core = d.grid[core]
        med_img = np.median(F_core, axis=0)
        tot_flux = float(np.sum(med_img))
        med_err = np.median(E_core, axis=0)

        # Fit PRF center to median OOT image
        start = d.ref_pix + pos_med
        ref_norm = med_img / tot_flux

        def _prf_res(p):
            y = d.prf.evaluate(grid_core, p)
            return (y / np.sum(y) - ref_norm) / np.sqrt(np.maximum(ref_norm, 0.004))

        opt = least_squares(_prf_res, start, bounds=(start - 1.5, start + 1.5))
        prf_cen = opt.x
        prf_img = d.prf.evaluate(grid_core, prf_cen)
        prf_norm = prf_img / np.sum(prf_img)
        prf_rel_mismatch = float(np.linalg.norm(prf_norm - ref_norm) / np.linalg.norm(ref_norm))

        # Compare PRF spatial derivatives vs empirical OOT derivatives (dM/d(pos_x), dM/d(pos_y))
        # Fit smooth time + 2D pointing model to masked F_core (normalized by total core flux)
        tot_t = np.sum(F_core, axis=1)
        F_norm = F_core / tot_t[:, None]
        # Wait: fit polynomial in (u_roll, u_xroll) + Legendre(t) of degree 5
        t_norm = (t_safe - 0.5 * (t_safe.min() + t_safe.max())) / (0.5 * (t_safe.max() - t_safe.min()))
        P_t = np.polynomial.legendre.legvander(t_norm, 5)
        ur = u_roll
        ux = u_xroll
        X_emp = np.column_stack([
            P_t,
            ur, ux,
            ur ** 2, ur * ux, ux ** 2,
            ur ** 3, (ur ** 2) * ux,
            t_norm * ur, t_norm * ux,
        ])
        # Robust Huber-like IRLS fit
        w_fit = np.ones(len(t_safe))
        for _ in range(4):
            Xw = X_emp * w_fit[:, None]
            coef = np.linalg.lstsq(Xw, F_norm * w_fit[:, None], rcond=None)[0]
            res_emp = F_norm - X_emp @ coef
            r_rms = np.sqrt(np.mean(res_emp ** 2, axis=1))
            mad_r = 1.4826 * np.median(np.abs(r_rms - np.median(r_rms)))
            w_fit = 1.0 / (1.0 + (r_rms / max(3.0 * mad_r, 1e-6)) ** 4)

        # Empirical gradients in (u_roll, u_xroll) at median pointing (ur=0, ux=0, t_norm=0):
        # Remember: when spacecraft pointing shifts by +dpos, the star moves to ref + dpos,
        # so d(M(grid; cen + dpos))/d(dpos) = +d(PRF)/d(cen) = -d(PRF)/d(grid).
        # Specifically: an offset source at +dtheta_pix relative to star has center cen + dtheta_pix,
        # which has the EXACT SAME sign as +dpos!
        grad_emp_ur = coef[6, :] * tot_flux  # e-/s per pix shift along roll
        grad_emp_ux = coef[7, :] * tot_flux  # e-/s per pix shift along cross-roll
        # Transform to detector (x, y) then to sky (E, N)
        # dM/du_r = roll_pix . grad_pix, dM/du_x = xroll_pix . grad_pix
        # Since [roll_pix, xroll_pix] is orthogonal: grad_pix = roll_pix * g_ur + xroll_pix * g_ux
        grad_emp_pix = np.outer(grad_emp_ur, roll_pix) + np.outer(grad_emp_ux, xroll_pix)  # (Npix, 2)
        grad_emp_sky = grad_emp_pix @ d.wcs_inv  # dM/d(E,N) in e-/s per arcsec

        # PRF spatial gradients at prf_cen
        eps = 0.02  # pix
        g_prf_x = (d.prf.evaluate(grid_core, prf_cen + [eps, 0]) - d.prf.evaluate(grid_core, prf_cen - [eps, 0])) / (2 * eps)
        g_prf_y = (d.prf.evaluate(grid_core, prf_cen + [0, eps]) - d.prf.evaluate(grid_core, prf_cen - [0, eps])) / (2 * eps)
        scale_f = tot_flux / np.sum(prf_img)
        grad_prf_pix = np.column_stack([g_prf_x, g_prf_y]) * scale_f
        grad_prf_ur = grad_prf_pix @ roll_pix
        grad_prf_ux = grad_prf_pix @ xroll_pix
        grad_prf_sky = grad_prf_pix @ d.wcs_inv

        cos_ur = float(np.dot(grad_emp_ur, grad_prf_ur) / (np.linalg.norm(grad_emp_ur) * np.linalg.norm(grad_prf_ur)))
        cos_ux = float(np.dot(grad_emp_ux, grad_prf_ux) / (np.linalg.norm(grad_emp_ux) * np.linalg.norm(grad_prf_ux)))
        ratio_ur = float(np.linalg.norm(grad_emp_ur) / np.linalg.norm(grad_prf_ur))
        ratio_ux = float(np.linalg.norm(grad_emp_ux) / np.linalg.norm(grad_prf_ux))

        # Residual pixel covariance & lag-1..3 temporal autocorrelation of monopole & dipole modes
        # Build flux residuals in e-/s
        res_flux = (F_norm - X_emp @ coef) * tot_flux
        # Project onto monopole (ref_norm), roll dipole, cross-roll dipole
        u_mono = ref_norm / np.linalg.norm(ref_norm)
        u_dip_r = grad_emp_ur / np.linalg.norm(grad_emp_ur)
        u_dip_x = grad_emp_ux / np.linalg.norm(grad_emp_ux)
        s_dip_r = res_flux @ u_dip_r
        s_dip_x = res_flux @ u_dip_x

        # Compute lag-1, lag-2, lag-3 autocorrelation on contiguous cadence pairs
        cad_safe = d.cadence[safe]
        ac_r, ac_x = {}, {}
        good_r = w_fit > 0.5
        for lag in (1, 2, 3, 4):
            # find pairs with cad_safe[i+lag] - cad_safe[i] == lag
            idx_map = {int(cc): i for i, cc in enumerate(cad_safe) if good_r[i]}
            p1, p2 = [], []
            for i, cc in enumerate(cad_safe):
                if not good_r[i]:
                    continue
                j = idx_map.get(int(cc) + lag)
                if j is not None:
                    p1.append(i)
                    p2.append(j)
            p1, p2 = np.array(p1), np.array(p2)
            ac_r[lag] = float(np.corrcoef(s_dip_r[p1], s_dip_r[p2])[0, 1])
            ac_x[lag] = float(np.corrcoef(s_dip_x[p1], s_dip_x[p2])[0, 1])

        # Also compare empirical OOT pixel residual RMS vs physical photon+read floor
        med_emp_pix_rms = float(np.median(1.4826 * np.median(np.abs(res_flux[good_r]), axis=0)))
        med_phys_pix_err = float(np.median(med_err))
        # Equivalent pointing-jitter std along roll and cross-roll in millipixels
        # d(res_flux) ~ grad_emp_ur * dr_roll
        inv_var_p = 1.0 / (med_err ** 2)
        jitter_roll_mpix = float(1e3 * 1.4826 * np.median(np.abs((res_flux[good_r] * inv_var_p) @ grad_emp_ur / np.sum(inv_var_p * grad_emp_ur ** 2))))
        jitter_xroll_mpix = float(1e3 * 1.4826 * np.median(np.abs((res_flux[good_r] * inv_var_p) @ grad_emp_ux / np.sum(inv_var_p * grad_emp_ux ** 2))))

        pix_scale = math.sqrt(abs(np.linalg.det(d.wcs_mat)))
        print(f"\nCampaign {c} (Ch {d.channel}, Mod {d.module}.{d.output}, stamp {d.stamp_shape}, core_pix={int(core.sum())}, outer_sky={int(d.outer_sky.sum())}):")
        print(f"  Cadences: total={len(d.time)}, safe={int(safe.sum())}, train_safe={int((safe & d.is_train_block).sum())}, audit_safe={int((safe & d.is_audit_block).sum())}")
        print(f"  Pix scale: {pix_scale:.4f}\"/pix, WCS det={np.linalg.det(d.wcs_mat):.3f}, total core flux={tot_flux:.1f} e-/s, outer sky={sky_med:+.2f} e-/s/pix")
        print(f"  Roll axis (pix): [{roll_pix[0]:+.4f}, {roll_pix[1]:+.4f}] -> Sky PA={roll_pa_deg:.1f} deg (E={roll_sky[0]:+.3f}, N={roll_sky[1]:+.3f})")
        print(f"  Pointing std (pix): roll={math.sqrt(evals[0]):.4f} (p5-95: {r_p5_95[0]:+.3f}..{r_p5_95[1]:+.3f}), xroll={math.sqrt(evals[1]):.4f} (p5-95: {xr_p5_95[0]:+.3f}..{xr_p5_95[1]:+.3f})")
        print(f"  PRF mismatch vs median OOT: {prf_rel_mismatch*100:.2f}% | Grad cos(emp, PRF): roll={cos_ur:.4f} (amp ratio {ratio_ur:.3f}), xroll={cos_ux:.4f} (amp ratio {ratio_ux:.3f})")
        print(f"  OOT residual pointing jitter (MAD): roll={jitter_roll_mpix:.3f} mpix ({jitter_roll_mpix*1e-3*pix_scale*1e3:.2f} mas), xroll={jitter_xroll_mpix:.3f} mpix ({jitter_xroll_mpix*1e-3*pix_scale*1e3:.2f} mas)")
        print(f"  Dipole lag-1..4 autocorr: roll={[round(ac_r[k], 3) for k in (1,2,3,4)]}, xroll={[round(ac_x[k], 3) for k in (1,2,3,4)]}")

        # Analytic Fisher matrix for each event in this campaign (at 1000 ppm nominal depth)
        # Note: we ONLY use event times (from ephemeris) and masked OOT noise/PRF — zero target flux!
        F_c_pure = np.zeros((3, 3))
        F_c_rf = np.zeros((3, 3))
        delta0 = 1.0e-3  # 1000 ppm
        # Empirical spatial covariance of masked OOT residuals (in e-/s)
        C_emp = np.cov(res_flux[good_r].T) + np.diag(0.05 * med_err ** 2)
        W_phys = np.diag(1.0 / (med_err ** 2))
        # Project out spatially uniform sky in W_phys and W_emp
        u1 = np.ones(len(med_err))
        def proj_sky(W):
            w1 = W @ u1
            return W - np.outer(w1, w1) / (u1 @ w1)

        Wp_sky = proj_sky(W_phys)
        Wemp_sky = proj_sky(np.linalg.inv(C_emp))

        # Also roll-marginalized precision (project out both sky AND roll-dipole mode per cadence!)
        G_nuis = np.column_stack([u1, grad_prf_ur])
        GW = W_phys @ G_nuis
        Wp_rf = W_phys - GW @ np.linalg.inv(G_nuis.T @ GW) @ GW.T

        # Design matrix per cadence for [delta, dE_arcsec, dN_arcsec] around target (delta=delta0, dE=0, dN=0):
        # Missing light = delta * M_0 + delta0 * (dM/dE * dE + dM/dN * dN)
        # Use empirical median image M_0 and PRF sky gradients (and check empirical sky gradients too)
        J_sky = np.column_stack([med_img, delta0 * grad_prf_sky[:, 0], delta0 * grad_prf_sky[:, 1]])

        # Compute exact cadence sampling around each event center (using timestamps ONLY, no flux!)
        for j in CYCLES[c]:
            tc = ALL_EVENTS[[ev[1] for ev in ALL_EVENTS].index(j)][2]
            in_win = np.abs(d.time - tc) < 0.16
            dt = d.time[in_win] - tc
            h = transit_shape(dt, DURATION_D, INGRESS_FRAC, CADENCE_D)
            # Local linear baseline projection over +/-0.16 d window
            B_t = np.column_stack([np.ones(len(dt)), dt / 0.16])
            h_perp = h - B_t @ np.linalg.lstsq(B_t, h, rcond=None)[0]
            s_t = float(h_perp @ h_perp)  # effective number of full-depth cadences after linear baseline projection!

            # Also check temporal correlation penalty for lag-1..4 autocorrelation in dipole
            # Approximate AR(1) / empirical Toeplitz temporal correlation for roll dipole
            w_t = h_perp / max(s_t, 1e-12)
            # Build empirical lag-k correlation matrix on dt
            n_t = len(dt)
            cads_w = d.cadence[in_win]
            R_t = np.eye(n_t)
            for a_i in range(n_t):
                for b_i in range(n_t):
                    lag = abs(int(cads_w[a_i] - cads_w[b_i]))
                    if 1 <= lag <= 4:
                        R_t[a_i, b_i] = ac_r[lag]
            # Make PSD
            ev_rt, evec_rt = np.linalg.eigh(R_t)
            R_t = evec_rt @ np.diag(np.maximum(ev_rt, 0.05)) @ evec_rt.T
            corr_infl = float((w_t @ R_t @ w_t) / (w_t @ w_t))

            F_ev_pure = s_t * (J_sky.T @ Wp_sky @ J_sky)
            F_ev_rf = s_t * (J_sky.T @ Wp_rf @ J_sky)
            F_ev_emp_w = s_t * (J_sky.T @ Wemp_sky @ J_sky)
            F_ev_emp_c = (s_t / max(corr_infl, 1.0)) * (J_sky.T @ Wemp_sky @ J_sky)

            F_c_pure += F_ev_pure
            F_c_rf += F_ev_rf
            F_pure_comoving += F_ev_pure
            F_rollfree_comoving += F_ev_rf
            F_emp_white_comoving += F_ev_emp_w
            F_emp_corr_comoving += F_ev_emp_c

            # Also record PM & parallax shift at this event
            pm_en = target_pm_offset_arcsec(tc, ref_jyear=2017.5)
            plx_en = earth_parallax_offset_arcsec(tc)
            n_thr = int(d.thruster_flag[in_win].sum())
            n_imp = int(d.impulse_flag[in_win].sum())
            summary["events"].append({
                "campaign": c,
                "cycle": j,
                "tc_bkjd": tc,
                "jyear": float(bkjd_to_jyear(tc)),
                "n_cad_win": int(len(dt)),
                "eff_cad_s_t": s_t,
                "sum_h": float(h.sum()),
                "n_thruster_win": n_thr,
                "n_impulse_win": n_imp,
                "roll_corr_infl": corr_infl,
                "target_pm_vs_2017p5_E": float(pm_en[0]),
                "target_pm_vs_2017p5_N": float(pm_en[1]),
                "earth_plx_E": float(plx_en[0]),
                "earth_plx_N": float(plx_en[1]),
            })

        F_per_camp_pure[c] = F_c_pure
        F_per_camp_rollfree[c] = F_c_rf

        summary["campaigns"][str(c)] = {
            "channel": d.channel,
            "module": d.module,
            "output": d.output,
            "n_cad_total": int(len(d.time)),
            "n_cad_safe": int(safe.sum()),
            "n_cad_train_safe": int((safe & d.is_train_block).sum()),
            "n_cad_audit_safe": int((safe & d.is_audit_block).sum()),
            "n_core_pix": int(core.sum()),
            "n_outer_sky_pix": int(d.outer_sky.sum()),
            "pix_scale_arcsec": pix_scale,
            "wcs_mat": d.wcs_mat.tolist(),
            "roll_pix": roll_pix.tolist(),
            "roll_sky_EN": roll_sky.tolist(),
            "roll_pa_deg": roll_pa_deg,
            "pos_std_roll_pix": float(math.sqrt(evals[0])),
            "pos_std_xroll_pix": float(math.sqrt(evals[1])),
            "pos_p5_95_roll_pix": [float(r_p5_95[0]), float(r_p5_95[1])],
            "pos_p5_95_xroll_pix": [float(xr_p5_95[0]), float(xr_p5_95[1])],
            "tot_flux_es": tot_flux,
            "outer_sky_es_pix": sky_med,
            "prf_rel_mismatch": prf_rel_mismatch,
            "grad_cos_roll": cos_ur,
            "grad_cos_xroll": cos_ux,
            "grad_amp_ratio_roll": ratio_ur,
            "grad_amp_ratio_xroll": ratio_ux,
            "oot_jitter_roll_mpix": jitter_roll_mpix,
            "oot_jitter_xroll_mpix": jitter_xroll_mpix,
            "dipole_ac_roll": ac_r,
            "dipole_ac_xroll": ac_x,
        }

    print("\n=== ANALYTIC CRAMÉR-RAO LOWER BOUNDS (8 EVENTS, 1000 PPM, ZERO TARGET FLUX USED) ===")
    def summarize_fisher(name: str, F: np.ndarray):
        cov = np.linalg.inv(F)
        s_del = math.sqrt(cov[0, 0]) * 1e6
        cov_xy = cov[1:, 1:]
        sE = math.sqrt(cov_xy[0, 0])
        sN = math.sqrt(cov_xy[1, 1])
        rho = cov_xy[0, 1] / (sE * sN)
        evals_xy = np.linalg.eigvalsh(cov_xy)
        # Exact 95% radial quantile for 2D zero-mean Gaussian with cov_xy via MC
        rng = np.random.default_rng(42)
        draws = rng.multivariate_normal([0.0, 0.0], cov_xy, size=200000)
        r95 = float(np.percentile(np.hypot(draws[:, 0], draws[:, 1]), 95))
        r68 = float(np.percentile(np.hypot(draws[:, 0], draws[:, 1]), 68))
        print(f"  {name:34s}: sigma_d={s_del:5.1f} ppm | sigma_E={sE:.3f}\" sigma_N={sN:.3f}\" (rho={rho:+.3f}) | r68={r68:.3f}\" r95={r95:.3f}\"")
        return {
            "sigma_depth_ppm": s_del,
            "sigma_E_arcsec": sE,
            "sigma_N_arcsec": sN,
            "corr_EN": rho,
            "major_sigma_arcsec": float(math.sqrt(evals_xy[1])),
            "minor_sigma_arcsec": float(math.sqrt(evals_xy[0])),
            "r68_arcsec": r68,
            "r95_arcsec": r95,
        }

    summary["crlb"]["pure_photon_read_sky_8ev"] = summarize_fisher("CRLB-0 Pure photon+read+sky (8ev)", F_pure_comoving)
    summary["crlb"]["photon_plus_free_1d_roll_8ev"] = summarize_fisher("CRLB-1 Photon + free 1D roll (8ev)", F_rollfree_comoving)
    summary["crlb"]["emp_spatial_cov_white_8ev"] = summarize_fisher("CRLB-2 Emp spatial cov, white (8ev)", F_emp_white_comoving)
    summary["crlb"]["emp_spatial_cov_corr_8ev"] = summarize_fisher("CRLB-3 Emp spatial+roll-corr (8ev)", F_emp_corr_comoving)
    for c in (5, 16, 18):
        summary["crlb"][f"pure_photon_c{c}"] = summarize_fisher(f"  Pure photon+read+sky C{c}", F_per_camp_pure[c])

    # Proper-motion discrimination bound: fixed background star at 2017.5 target position vs comoving target!
    # At each event e, fixed BG at target(2017.5) is at offset d_e = -mu*(t_e - 2017.5)
    # Wait: if you allow free constant offset (dE0, dN0) of the BG star, what is the differential PM signal?
    # For a fixed BG star with unknown sky position (E_bg, N_bg), its offset in target frame at epoch t_e is
    #   theta_e = (E_bg, N_bg) - mu*(t_e - t_ref).
    # Subtracting the inverse-variance-weighted mean offset across epochs leaves residual differential drift
    #   r_e = -mu*(t_e - t_bar) -> max possible delta_chi2 between ANY fixed-BG star and ANY comoving star!
    F_xy_ev = []
    mu_vec = np.array([GAIA_DR4["pmra_mas_yr"] * 1e-3, GAIA_DR4["pmdec_mas_yr"] * 1e-3])
    t_evs = []
    # Compute with pure photon Fisher per campaign (per event)
    # Using exact event Fisher blocks from above:
    tot_I = np.zeros((2, 2))
    tot_It = np.zeros((2, 2))
    tot_It2 = np.zeros((2, 2))
    for ev in summary["events"]:
        c = ev["campaign"]
        # Event share of campaign pure Fisher
        s_camp = sum(e["eff_cad_s_t"] for e in summary["events"] if e["campaign"] == c)
        frac = ev["eff_cad_s_t"] / s_camp
        I_e = (F_per_camp_pure[c][1:, 1:]) * frac
        dt = ev["jyear"] - 2017.5
        tot_I += I_e
        tot_It += I_e * dt
        tot_It2 += I_e * (dt ** 2)
    # Profile over unknown constant offset theta_0:
    # min_theta0 sum_e (theta0 - mu*dt_e)^T I_e (theta0 - mu*dt_e)
    # = mu^T [ tot_It2 - tot_It @ inv(tot_I) @ tot_It ] mu
    M_diff = tot_It2 - tot_It @ np.linalg.inv(tot_I) @ tot_It
    dchi2_pm_crlb = float(mu_vec @ M_diff @ mu_vec)
    # Also compute for fixed BG specifically at the 2017.5 / 2016.06 / 2007.86 target positions vs target at (0,0)
    print(f"\n=== PROPER MOTION DIFFERENTIAL DISCRIMINATION BOUND (PURE PHOTON CRLB) ===")
    print(f"  Max noiseless E[Delta chi2] between ANY comoving source and ANY fixed-BG star (pure PM drift ~0.31\"): {dchi2_pm_crlb:.3f} (SNR={math.sqrt(max(0, dchi2_pm_crlb)):.2f} sigma)")
    for label, ep in [("2017.5 (Gaia DR4)", 2017.5), ("2016.059 (UKIRT)", 2016.0587), ("2007.858 (CFHT)", 2007.8576)]:
        chi2_at_zero = 0.0
        for ev in summary["events"]:
            c = ev["campaign"]
            s_camp = sum(e["eff_cad_s_t"] for e in summary["events"] if e["campaign"] == c)
            I_e = (F_per_camp_pure[c][1:, 1:]) * (ev["eff_cad_s_t"] / s_camp)
            off = -mu_vec * (ev["jyear"] - ep)
            chi2_at_zero += float(off @ I_e @ off)
        print(f"  Fixed BG at {label:18s} target pos vs comoving target(0,0): CRLB E[Delta chi2] = {chi2_at_zero:.3f}")
    summary["crlb"]["pm_diff_max_dchi2_crlb"] = dchi2_pm_crlb

    out_path = LOC_DIR / "outputs/blinded_inspection.json"
    out_path.write_text(json.dumps(summary, indent=2))
    print(f"\nSaved blinded inspection to {out_path}")


if __name__ == "__main__":
    main()
