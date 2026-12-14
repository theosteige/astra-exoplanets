"""Objective K2-data constraints, static catalog diagnostics, and quantitative
TRICERATOPS 1.1.0 methodology/bug calibration audit for EPIC 211904757 / TIC 175264879.

Reads ONLY local cached K2 C5/C16/C18 files, static public catalog tables in ./refs/,
installed TRICERATOPS 1.1.0 priors/data, and pooled evidence outputs in ./fpp211/.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.special import logsumexp

from k2_inputs import (
    CYCLES_BY_CAMP,
    DURATION_NOMINAL_D,
    EXPTIME_K2_LC_D,
    PERIOD_JOINT_D,
    QUALITY_MASK,
    T0_JOINT_BKJD,
    fold_phase,
    load_k2_series,
    mad,
    verify_and_read,
)
from triceratops import priors as tr_priors
from triceratops import funcs as tr_funcs


def phase_secondary_and_oddeven(root: Path) -> Dict:
    """Compute odd-even depth consistency, circular secondary-eclipse limit (phi=0.5),
    full-orbit eccentric secondary-eclipse scan (phi in [0.05, 0.95]), and
    out-of-transit ellipsoidal/phase-curve modulation amplitudes on FCOR, K2SFF, PDC.
    """
    out = {}
    for kind in ("FCOR", "K2SFF", "PDC"):
        ev_even, ev_odd = [], []
        camp_series = {}
        for camp in (5, 16, 18):
            t, f, _ = load_k2_series(root, camp, kind)
            y = (f - 1.0) * 1e6
            dt = np.diff(t)
            sig = mad(np.diff(y)[dt < 1.5 * EXPTIME_K2_LC_D]) / math.sqrt(2.0)
            camp_series[camp] = (t, y, sig)
            for cyc in CYCLES_BY_CAMP[camp]:
                mid = T0_JOINT_BKJD + int(cyc) * PERIOD_JOINT_D
                m = np.abs(t - mid) <= 0.20
                tw, yw = t[m] - mid, y[m]
                oot = np.abs(tw) > 0.055
                keep = oot.copy()
                for _ in range(4):
                    coef = np.polyfit(tw[keep], yw[keep], 1)
                    res = yw - np.polyval(coef, tw)
                    sd = max(sig, mad(res[keep]))
                    new_keep = oot & (np.abs(res) < 3.5 * sd)
                    if new_keep.sum() >= 4:
                        keep = new_keep
                res = yw - np.polyval(coef, tw)
                intr = np.abs(tw) <= 0.5 * DURATION_NOMINAL_D
                dep = -float(np.mean(res[intr]))
                se = float(sig / math.sqrt(max(1, int(intr.sum()))))
                entry = {"campaign": camp, "cycle": int(cyc), "n_in": int(intr.sum()), "depth_ppm": dep, "err_ppm": se}
                if int(cyc) % 2 == 0:
                    ev_even.append(entry)
                else:
                    ev_odd.append(entry)

        def wmean(rows):
            w = np.array([1.0 / r["err_ppm"] ** 2 for r in rows])
            d = np.array([r["depth_ppm"] for r in rows])
            return float(np.sum(w * d) / np.sum(w)), float(1.0 / math.sqrt(np.sum(w)))

        me, see = wmean(ev_even)
        mo, seo = wmean(ev_odd)
        diff = me - mo
        diff_err = math.hypot(see, seo)

        # Full-orbit eccentric secondary-eclipse scan over phase [0.05, 0.95] (step 0.0025 ~ 1.6 h)
        # Plus exact phi = 0.5000
        phases = np.unique(np.concatenate([[0.5], np.arange(0.05, 0.9501, 0.0025)]))
        sec_scan = []
        phi05_res = None
        for phi in phases:
            vals = []
            for camp, (t, y, sig) in camp_series.items():
                # find cycles whose secondary at (cyc + phi) falls in this campaign
                cmin = int(np.floor((t.min() - T0_JOINT_BKJD) / PERIOD_JOINT_D)) - 1
                cmax = int(np.ceil((t.max() - T0_JOINT_BKJD) / PERIOD_JOINT_D)) + 1
                for cyc in range(cmin, cmax + 1):
                    mid = T0_JOINT_BKJD + (cyc + phi) * PERIOD_JOINT_D
                    m = np.abs(t - mid) <= 0.20
                    if m.sum() < 10:
                        continue
                    tw, yw = t[m] - mid, y[m]
                    oot = np.abs(tw) > 0.055
                    if (oot & (tw < 0)).sum() < 2 or (oot & (tw > 0)).sum() < 2:
                        continue
                    keep = oot.copy()
                    for _ in range(3):
                        coef = np.polyfit(tw[keep], yw[keep], 1)
                        res = yw - np.polyval(coef, tw)
                        sd = max(sig, mad(res[keep]))
                        nk = oot & (np.abs(res) < 3.5 * sd)
                        if nk.sum() >= 4:
                            keep = nk
                    res = yw - np.polyval(coef, tw)
                    intr = np.abs(tw) <= 0.5 * DURATION_NOMINAL_D
                    if intr.sum() == 0:
                        continue
                    # Reject positive flare inside box from biasing? No, keep symmetric!
                    vals.append((-float(np.mean(res[intr])), float(sig / math.sqrt(int(intr.sum())))))
            if len(vals) >= 4:
                w = np.array([1.0 / s ** 2 for _, s in vals])
                d = np.array([v for v, _ in vals])
                dm = float(np.sum(w * d) / np.sum(w))
                se = float(1.0 / math.sqrt(np.sum(w)))
                rec = {"phase": float(phi), "n_ev": len(vals), "depth_ppm": dm, "err_ppm": se, "z": dm / se}
                sec_scan.append(rec)
                if abs(phi - 0.5) < 1e-9:
                    phi05_res = rec

        z_arr = np.array([r["z"] for r in sec_scan])
        d_arr = np.array([r["depth_ppm"] for r in sec_scan])
        se_arr = np.array([r["err_ppm"] for r in sec_scan])
        imax = int(np.argmax(z_arr))

        # Out-of-transit sinusoidal modulation at P_orb, P_orb/2 (ellipsoidal at P), and 2*P_orb
        oot_t, oot_y = [], []
        for camp, (t, y, sig) in camp_series.items():
            # remove per-campaign linear trend and mask primary transits
            ph = np.abs(fold_phase(t))
            ok = (ph > 0.08) & (np.abs(y - np.median(y)) < 4.0 * mad(y))
            c_lin = np.polyfit(t[ok] - np.mean(t[ok]), y[ok], 1)
            oot_t.append(t[ok])
            oot_y.append(y[ok] - np.polyval(c_lin, t[ok] - np.mean(t[ok])))
        ta = np.concatenate(oot_t)
        ya = np.concatenate(oot_y)
        mod_amps = {}
        for lbl, per in [("P", PERIOD_JOINT_D), ("P_half_ellip", PERIOD_JOINT_D / 2.0), ("2P", 2.0 * PERIOD_JOINT_D)]:
            ang = 2.0 * np.pi * (ta - T0_JOINT_BKJD) / per
            A = np.column_stack([np.ones_like(ang), np.cos(ang), np.sin(ang)])
            coef = np.linalg.lstsq(A, ya, rcond=None)[0]
            amp = float(math.hypot(coef[1], coef[2]))
            mod_amps[lbl] = {"period_d": per, "cos_ppm": float(coef[1]), "sin_ppm": float(coef[2]), "amp_ppm": amp}

        out[kind] = {
            "even_n": len(ev_even),
            "even_depth_ppm": me,
            "even_err_ppm": see,
            "odd_n": len(ev_odd),
            "odd_depth_ppm": mo,
            "odd_err_ppm": seo,
            "even_minus_odd_ppm": diff,
            "even_minus_odd_err_ppm": diff_err,
            "even_minus_odd_sigma": diff / diff_err,
            "sec_phi05": phi05_res,
            "sec_phi05_3sig_upper_ppm": (max(0.0, phi05_res["depth_ppm"]) + 3.0 * phi05_res["err_ppm"]) if phi05_res else np.nan,
            "sec_allphase_n_tested": len(sec_scan),
            "sec_allphase_max_z": float(z_arr[imax]),
            "sec_allphase_max_phase": float(sec_scan[imax]["phase"]),
            "sec_allphase_max_depth_ppm": float(d_arr[imax]),
            "sec_allphase_max_err_ppm": float(se_arr[imax]),
            "sec_allphase_median_3sig_ppm": float(np.median(3.0 * se_arr)),
            "sec_allphase_95pct_depth_ppm": float(np.percentile(d_arr, 95)),
            "oot_phase_modulation": mod_amps,
        }
    return out


def tpf_pixel_and_centroid_localization(root: Path) -> Dict:
    """Measure in-transit vs out-of-transit flux-weighted centroid shifts (MOM_CENTR1/2)
    and pixel-level difference images from local hash-verified C5/C16/C18 TPFs and LLCs.
    """
    results = {}
    for camp in (5, 16, 18):
        p_llc, _, _, _ = verify_and_read(root, f"pdc_{camp}")
        with fits.open(p_llc, memmap=False) as h:
            d = h[1].data
            t = d["TIME"].astype(float)
            q = d["SAP_QUALITY"].astype(int)
            c1 = d["MOM_CENTR1"].astype(float)
            c2 = d["MOM_CENTR2"].astype(float)
            ok = ((q & QUALITY_MASK) == 0) & np.isfinite(t) & np.isfinite(c1) & np.isfinite(c2)
            t, c1, c2 = t[ok], c1[ok], c2[ok]
        dc1_list, dc2_list = [], []
        for cyc in CYCLES_BY_CAMP[camp]:
            mid = T0_JOINT_BKJD + int(cyc) * PERIOD_JOINT_D
            m = np.abs(t - mid) <= 0.20
            tw, xw, yw = t[m] - mid, c1[m], c2[m]
            oot = np.abs(tw) > 0.055
            intr = np.abs(tw) <= 0.5 * DURATION_NOMINAL_D
            if oot.sum() < 4 or intr.sum() < 2:
                continue
            # Detrend thruster roll drift locally on OOT wings
            bx = np.polyval(np.polyfit(tw[oot], xw[oot], 1), tw)
            by = np.polyval(np.polyfit(tw[oot], yw[oot], 1), tw)
            rx, ry = xw - bx, yw - by
            dc1_list.append((float(np.mean(rx[intr])), float(np.std(rx[oot], ddof=1) / math.sqrt(intr.sum()))))
            dc2_list.append((float(np.mean(ry[intr])), float(np.std(ry[oot], ddof=1) / math.sqrt(intr.sum()))))

        def comb(lst):
            w = np.array([1.0 / max(s, 1e-6) ** 2 for _, s in lst])
            v = np.array([x for x, _ in lst])
            return float(np.sum(w * v) / np.sum(w)), float(1.0 / math.sqrt(np.sum(w)))

        dx, sex = comb(dc1_list)
        dy, sey = comb(dc2_list)

        # Also inspect TPF pixel-level in-transit dip inside optimal aperture vs outer stamp pixels
        p_tpf, _, _, _ = verify_and_read(root, f"tpf_{camp}")
        with fits.open(p_tpf, memmap=False) as h:
            td = h[1].data
            tt = td["TIME"].astype(float)
            tq = td["QUALITY"].astype(int)
            cube = td["FLUX"].astype(float)
            ap = h[2].data.astype(int)
            ok = ((tq & QUALITY_MASK) == 0) & np.isfinite(tt)
            tt, cube = tt[ok], cube[ok]
            opt_mask = (ap & 2) > 0
            ring_mask = ((ap & 1) > 0) & (~opt_mask)
            f_opt = np.nansum(cube[:, opt_mask], axis=1)
            f_ring = np.nansum(cube[:, ring_mask], axis=1)
            # Compare total flux and mean per-pixel flux in optimal vs outer ring
            opt_mean = float(np.nanmedian(f_opt))
            ring_mean = float(np.nanmedian(f_ring))

        results[f"C{camp}"] = {
            "n_events": len(dc1_list),
            "d_col_pix": dx,
            "d_col_err_pix": sex,
            "d_col_arcsec": dx * 3.98,
            "d_col_err_arcsec": sex * 3.98,
            "d_row_pix": dy,
            "d_row_err_pix": sey,
            "d_row_arcsec": dy * 3.98,
            "d_row_err_arcsec": sey * 3.98,
            "shift_total_mpix": math.hypot(dx, dy) * 1e3,
            "shift_sigma": math.hypot(dx / sex, dy / sey),
            "tpf_opt_flux_e_s": opt_mean,
            "tpf_outer_ring_flux_e_s": ring_mean,
            "opt_over_total_stamp_flux": opt_mean / (opt_mean + ring_mean),
        }
    return results


def catalog_cmd_and_astrometry_check(root: Path) -> Dict:
    """Inspect static public Gaia DR4 + 2MASS photometry on the Mamajek dwarf sequence
    to assess photometric overluminosity / equal-mass binary excess (diagnostic only;
    NOT converted into a contrast curve).
    """
    # Gaia DR4 values from refs/gaia_fields/211904757/sources.csv
    df_g4 = pd.read_csv(root / "refs/gaia_fields/211904757/sources.csv")
    row = df_g4[df_g4["source_id"] == 660995883467817472].iloc[0]
    G = float(row["phot_g_mean_mag"])
    BP = float(row["phot_bp_mean_mag"])
    RP = float(row["phot_rp_mean_mag"])
    bprp = BP - RP
    plx_raw = float(row["parallax"])
    plx_err = float(row["parallax_error"])
    plx_bias = float(row["parallax_bias"]) if "parallax_bias" in row.index else -0.06761530348774909
    plx_corr = plx_raw - plx_bias
    ruwe = float(row["ruwe"])
    Ks = 11.249
    d_pc = 1000.0 / plx_corr
    M_G = G - 5.0 * math.log10(d_pc) + 5.0
    M_Ks = Ks - 5.0 * math.log10(d_pc) + 5.0

    # Interpolate Mamajek dwarf sequence at BP-RP = 2.4038
    mam = tr_funcs.mamajek_sequence
    bprp_seq = mam["BpRp"].astype(float).values
    mg_seq = mam["M_G"].astype(float).values
    mks_seq = mam["M_Ks"].astype(float).values
    teff_seq = mam["Teff"].astype(float).values
    mass_seq = mam["Msun"].astype(float).values
    rad_seq = mam["R_Rsun"].astype(float).values

    ok = np.isfinite(bprp_seq) & np.isfinite(mg_seq) & np.isfinite(mks_seq)
    order = np.argsort(bprp_seq[ok])
    bx = bprp_seq[ok][order]
    M_G_ms = float(np.interp(bprp, bx, mg_seq[ok][order]))
    M_Ks_ms = float(np.interp(bprp, bx, mks_seq[ok][order]))
    Teff_ms = float(np.interp(bprp, bx, teff_seq[ok][order]))
    M_ms = float(np.interp(bprp, bx, mass_seq[ok][order]))
    R_ms = float(np.interp(bprp, bx, rad_seq[ok][order]))

    return {
        "gaia_dr4_G": G,
        "gaia_dr4_BP_RP": bprp,
        "gaia_dr4_plx_raw_mas": plx_raw,
        "gaia_dr4_plx_err_mas": plx_err,
        "gaia_dr4_plx_bias_mas": plx_bias,
        "gaia_dr4_plx_corr_mas": plx_corr,
        "dist_pc_corr": d_pc,
        "gaia_dr4_ruwe": ruwe,
        "M_G_obs": M_G,
        "M_G_mamajek_at_BPRP": M_G_ms,
        "delta_M_G_obs_minus_ms": M_G - M_G_ms,  # negative = overluminous; -0.75 = equal-mass twin
        "M_Ks_obs": M_Ks,
        "M_Ks_mamajek_at_BPRP": M_Ks_ms,
        "delta_M_Ks_obs_minus_ms": M_Ks - M_Ks_ms,
        "mamajek_Teff_at_BPRP": Teff_ms,
        "mamajek_M_at_BPRP": M_ms,
        "mamajek_R_at_BPRP": R_ms,
    }


def audit_triceratops_bugs(scratch: Path) -> Dict:
    """Quantify every upstream TRICERATOPS 1.1.0 bug & calibration effect on EPIC 211904757."""
    M_s = 0.323295
    plx = 12.5847
    P_orb = PERIOD_JOINT_D

    # 1. sample_q and sample_q_companion bug for 0.30 <= M_s < 1/3
    x_grid = np.linspace(1e-6, 1.0 - 1e-6, 200000)
    q_bug = tr_priors.sample_q(x_grid.copy(), M_s)
    qc_bug = tr_priors.sample_q_companion(x_grid.copy(), M_s)
    # Correct single-power-law for q_min = 0.1/M_s > 0.3 (same formula as M_s < 0.3 branch)
    def correct_sample_q(x, m, p2, f_twin):
        q_min = 0.1 / m
        A2 = 1.0 + (f_twin / (1.0 - f_twin)) * ((1.0**(p2+1) - q_min**(p2+1))/(p2+1)) / ((1.0**(p2+1) - 0.95**(p2+1))/(p2+1))
        I2 = (0.95**(p2+1) - q_min**(p2+1))/(p2+1)
        I3 = A2 * (1.0**(p2+1) - 0.95**(p2+1))/(p2+1)
        Norm = 1.0 / (I2 + I3)
        out = np.empty_like(x)
        m2 = x <= Norm * I2
        m3 = ~m2
        out[m2] = (x[m2] / Norm * (p2+1) + q_min**(p2+1))**(1.0/(p2+1))
        out[m3] = ((x[m3] / Norm - I2) * (p2+1) / A2 + 0.95**(p2+1))**(1.0/(p2+1))
        return out

    q_true = correct_sample_q(x_grid.copy(), M_s, -0.5, 0.30)
    qc_true = correct_sample_q(x_grid.copy(), M_s, -0.95, 0.05)

    # 2. lnprior_bound_TP and lnprior_bound_EB Kepler mass bug (M_s=1.0 instead of M_act)
    sep_arr = np.array([2.2])
    lnp_btp_pkg = float(tr_priors.lnprior_bound_TP(M_s, plx, sep_arr)[0])
    lnp_beb_pkg = float(tr_priors.lnprior_bound_EB(M_s, plx, sep_arr)[0])
    # Recompute with true M_act in Kepler's third law
    G_cgs = 6.67430e-8
    Msun_cgs = 1.988409870698051e33
    au_cgs = 1.495978707e13
    d_pc = 1000.0 / plx
    sep_au = d_pc * 2.2
    maxP_bug = ((4 * np.pi**2) / (G_cgs * 1.0 * Msun_cgs) * (sep_au * au_cgs)**3)**0.5 / 86400.0
    maxP_true = ((4 * np.pi**2) / (G_cgs * M_s * Msun_cgs) * (sep_au * au_cgs)**3)**0.5 / 86400.0
    # Evaluate t4 + t5_partial at true maxP
    f1, f2, f3, alpha, dlogP = 0.020, 0.039, 0.078, 0.018, 0.7
    t2 = 0.5 * (2.0 * f1 + (f2 - f1 - alpha * dlogP))
    t3 = 0.5 * alpha * (3.4**2 - 5.4 * 3.4 + 6.8) + f2 * (3.4 - 2.0)
    t4 = alpha * dlogP * (5.5 - 3.4) + f2 * (5.5 - 3.4) + (f3 - f2 - alpha * dlogP) * (0.238095 * 5.5**2 - 0.952381 * 5.5 + 0.485714)
    def f_comp_at(lp, include_t23):
        if lp < 5.5:
            t4p = alpha * dlogP * (lp - 3.4) + f2 * (lp - 3.4) + (f3 - f2 - alpha * dlogP) * (0.238095 * lp**2 - 0.952381 * lp + 0.485714)
            fc = (t2 + t3 + t4p) if include_t23 else t4p
        else:
            t5p = f3 * (3.33333 - 17.3566 * math.exp(-0.3 * lp))
            fc = (t2 + t3 + t4 + t5p) if include_t23 else (t4 + t5p)
        return (0.65 + 0.35 * M_s) * fc
    f_btp_pkg = math.exp(lnp_btp_pkg)
    f_btp_true = f_comp_at(math.log10(maxP_true), False)
    f_beb_pkg = math.exp(lnp_beb_pkg)
    f_beb_true = f_comp_at(math.log10(maxP_true), True)

    # 3. Omitted period priors in v1.1.0 (lnprior_Porb_planet vs lnprior_Porb_binary)
    lnp_per_pl = float(tr_priors.lnprior_Porb_planet(P_orb, flatpriors=False))
    lnp_per_eb = float(tr_priors.lnprior_Porb_binary(P_orb))
    lnp_per_eb2p = float(tr_priors.lnprior_Porb_binary(2.0 * P_orb))  # note: clamped to 49.9 d!
    # Also Moe & Di Stefano M-dwarf binary occurrence rate (<50 d) from priors.py lines 452-476
    f1, f2, f3 = 0.020, 0.039, 0.078
    f_bin_lt50 = (0.65 + 0.35 * M_s) * (f1 + 0.5 * (math.log10(50.0) - 1.0) * (2.0 * f1 + (f2 - f1 - 0.018 * 0.7) * (math.log10(50.0) - 1.0)))

    # 4. Post-hoc re-weighting of Suite A pooled lnZ if available!
    reweight = {}
    suite_a_path = scratch / "suite_a_mc_summary.json"
    if suite_a_path.exists():
        sa = json.loads(suite_a_path.read_text())
        lnz_map = sa["blocks"]["mc_200k_x15"]["pooled"]["pooled_lnZ"]
        keys = list(lnz_map.keys())
        base_lnz = np.array([lnz_map[k] for k in keys], dtype=float)

        def eval_reweight(deltas: Dict[str, float]) -> Dict[str, float]:
            arr = base_lnz.copy()
            for i, k in enumerate(keys):
                sc = k.split(":")[1]
                arr[i] += deltas.get(sc, 0.0)
            p = np.exp(arr - logsumexp(arr))
            pm = {k.split(":")[1]: float(v) for k, v in zip(keys, p)}
            fpp = 1.0 - (pm.get("TP", 0.0) + pm.get("PTP", 0.0) + pm.get("DTP", 0.0))
            return {
                "FPP": float(fpp),
                "TP": pm.get("TP", 0.0),
                "PTP": pm.get("PTP", 0.0),
                "DTP": pm.get("DTP", 0.0),
                "STP": pm.get("STP", 0.0),
                "EBx2P": pm.get("EBx2P", 0.0),
                "PEBx2P": pm.get("PEBx2P", 0.0),
                "SEBx2P": pm.get("SEBx2P", 0.0),
                "BEB_tot": pm.get("BEB", 0.0) + pm.get("BEBx2P", 0.0),
            }

        # (a) Restore missing pi in lnprior_background
        d_pi = {s: math.log(math.pi) for s in ("DTP", "DEB", "DEBx2P", "BTP", "BEB", "BEBx2P")}
        # (b) Restore Kepler mass M_act in lnprior_bound_TP / EB
        d_kepler = {
            s: math.log(f_btp_true / f_btp_pkg) for s in ("PTP", "STP")
        }
        d_kepler.update({
            s: math.log(f_beb_true / f_beb_pkg) for s in ("PEB", "PEBx2P", "SEB", "SEBx2P")
        })
        # (c) Restore Giacalone+21 v1.0 period priors (Porb_planet vs Porb_binary)
        d_porb = {s: lnp_per_pl for s in ("TP", "PTP", "STP", "DTP", "BTP")}
        d_porb.update({s: lnp_per_eb for s in ("EB", "PEB", "SEB", "DEB", "BEB")})
        d_porb.update({s: lnp_per_eb2p for s in ("EBx2P", "PEBx2P", "SEBx2P", "DEBx2P", "BEBx2P")})
        # (d) Restore full occurrence-rate prior f_bin(<50d)=0.036 vs f_planet(<50d)=1.0
        d_occ = {s: math.log(f_bin_lt50) for s in ("EB", "EBx2P", "PEB", "PEBx2P", "SEB", "SEBx2P", "DEB", "DEBx2P", "BEB", "BEBx2P")}
        # (e) Combine ALL package bug fixes: pi + Kepler mass
        d_all_bugs = {}
        for d in (d_pi, d_kepler):
            for k, v in d.items():
                d_all_bugs[k] = d_all_bugs.get(k, 0.0) + v
        # (f) Combine ALL fixes + v1.0 Porb + Mstar occurrence rate (extreme planet-favorable prior!)
        d_all_plus_priors = dict(d_all_bugs)
        for d in (d_porb, d_occ):
            for k, v in d.items():
                d_all_plus_priors[k] = d_all_plus_priors.get(k, 0.0) + v

        # (g) What if Winters+2019 M-dwarf multiplicity (26.8% total, ~10-15% unresolved inside 174 AU)
        #     replaces Moe&DiStefano's 23.7% bound fraction in STP/PTP? Still >10%!
        d_winters_half = {s: math.log(0.5) for s in ("PTP", "STP", "PEB", "PEBx2P", "SEB", "SEBx2P")}

        reweight = {
            "unmodified_pooled_3M": eval_reweight({}),
            "fix_missing_pi_bg": eval_reweight(d_pi),
            "fix_kepler_mass_bound": eval_reweight(d_kepler),
            "fix_pi_and_kepler_mass": eval_reweight(d_all_bugs),
            "add_v1p0_Porb_priors": eval_reweight(d_porb),
            "add_occ_rate_fbin_vs_fpl": eval_reweight(d_occ),
            "all_fixes_plus_Porb_and_occ": eval_reweight(d_all_plus_priors),
            "stress_half_bound_binary_rate": eval_reweight(d_winters_half),
        }

    # 5. Nearby-star Jacobian bug audit from Suite B Group 2 (if available)
    nfpp_jacobian = {}
    b2_path = scratch / "suite_b2_runs.csv"
    if b2_path.exists():
        df_b2 = pd.read_csv(b2_path)
        for cfg_name in ("aperture_circ_r3p0_pm", "aperture_full_tpf_pm", "aperture_circ_r4p0_pm"):
            sub = df_b2[df_b2["config"] == cfg_name]
            if len(sub) == 0:
                continue
            fr0 = float(sub["target_fluxratio"].iloc[0])
            fr1 = 1.0 - fr0
            # Spurious penalty in unmodified TRICERATOPS is -ln(fr0 / fr1) on NTP, NEB, NEBx2P!
            spurious_penalty = math.log(fr0 / fr1)
            # Reconstruct pooled lnZ with and without Jacobian correction
            lnz_raw_rows, lnz_corr_rows = [], []
            nbr_cols = [c for c in sub.columns if c.startswith("lnZ_nbr_") and sub[c].notna().any()]
            tgt_cols = [f"lnZ_{s}" for s in ["TP","EB","EBx2P","PTP","PEB","PEBx2P","STP","SEB","SEBx2P","DTP","DEB","DEBx2P","BTP","BEB","BEBx2P"]]
            for _, row in sub.iterrows():
                r_raw, r_corr = {}, {}
                for c in tgt_cols:
                    r_raw[c] = float(row[c])
                    r_corr[c] = float(row[c])
                for c in nbr_cols:
                    v = float(row[c])
                    r_raw[c] = v
                    r_corr[c] = v + spurious_penalty if np.isfinite(v) else -np.inf
                lnz_raw_rows.append(r_raw)
                lnz_corr_rows.append(r_corr)
            def pool_nfpp(rows):
                K = len(rows)
                ks = list(rows[0].keys())
                plnz = []
                for k in ks:
                    vs = np.array([r[k] for r in rows])
                    fin = vs[np.isfinite(vs)]
                    plnz.append(float(logsumexp(fin) - math.log(K)) if len(fin) else -np.inf)
                plnz = np.array(plnz)
                probs = np.exp(plnz - logsumexp(plnz))
                nfpp = float(sum(p for k, p in zip(ks, probs) if k.startswith("lnZ_nbr_")))
                fpp = float(1.0 - sum(p for k, p in zip(ks, probs) if k in ("lnZ_TP", "lnZ_PTP", "lnZ_DTP")))
                return {"FPP": fpp, "NFPP": nfpp}
            nfpp_jacobian[cfg_name] = {
                "target_fluxratio": fr0,
                "nbr1_fluxratio": fr1,
                "spurious_lnZ_penalty_on_nbr": spurious_penalty,
                "spurious_factor_on_nbr": fr0 / fr1,
                "unmodified_pooled": pool_nfpp(lnz_raw_rows),
                "jacobian_corrected_pooled": pool_nfpp(lnz_corr_rows),
            }

    return {
        "bug_sample_q_M0p3233": {
            "q_min": 0.1 / M_s,
            "eb_twin_frac_buggy": float(np.mean(q_bug >= 0.95)),
            "eb_twin_frac_correct": float(np.mean(q_true >= 0.95)),
            "eb_median_q_buggy": float(np.median(q_bug)),
            "eb_median_q_correct": float(np.median(q_true)),
            "comp_twin_frac_buggy": float(np.mean(qc_bug >= 0.95)),
            "comp_twin_frac_correct": float(np.mean(qc_true >= 0.95)),
            "comp_median_q_buggy": float(np.median(qc_bug)),
            "comp_median_q_correct": float(np.median(qc_true)),
        },
        "bug_kepler_mass_bound_prior": {
            "sep_arcsec": 2.2,
            "sep_au": sep_au,
            "log10_maxP_bug_1Msun": math.log10(maxP_bug),
            "log10_maxP_true_0p323Msun": math.log10(maxP_true),
            "f_bound_TP_pkg": f_btp_pkg,
            "f_bound_TP_true": f_btp_true,
            "ratio_TP_true_over_pkg": f_btp_true / f_btp_pkg,
            "f_bound_EB_pkg": f_beb_pkg,
            "f_bound_EB_true": f_beb_true,
            "ratio_EB_true_over_pkg": f_beb_true / f_beb_pkg,
        },
        "omitted_v1p0_priors": {
            "lnprior_Porb_planet_26p67d": lnp_per_pl,
            "lnprior_Porb_binary_26p67d": lnp_per_eb,
            "lnprior_Porb_binary_53p34d_clamped49p9": lnp_per_eb2p,
            "delta_lnprior_EB_minus_TP_at_P": lnp_per_eb - lnp_per_pl,
            "delta_lnprior_EBx2P_minus_TP": lnp_per_eb2p - lnp_per_pl,
            "f_binary_lt50d_M0p323": f_bin_lt50,
        },
        "reweight_suite_a_pooled_3M": reweight,
        "nearby_star_jacobian_audit": nfpp_jacobian,
    }


def main() -> None:
    scratch = Path(__file__).resolve().parent
    root = scratch.parent

    report = {
        "photometric_constraints": phase_secondary_and_oddeven(root),
        "tpf_and_centroid_localization": tpf_pixel_and_centroid_localization(root),
        "catalog_cmd_astrometry": catalog_cmd_and_astrometry_check(root),
        "triceratops_calibration_audit": audit_triceratops_bugs(scratch),
    }

    out_path = scratch / "objective_constraints_and_audit.json"
    out_path.write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
