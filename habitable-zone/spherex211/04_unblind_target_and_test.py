"""Step 4 (Unblinding & Frozen Test Execution): Verify SHA-256 checksum of the
pre-registered test_design.json, extract EPIC 211904757's static coadded
SPHEREx DR1 All-Sky Cube sub-cube (DOI: 10.26131/IRSA679), and execute the
exact frozen incremental test + robustness variants (sub_ap1p50, sub_ap2p00,
psf2_prior). Strictly zero individual Level 2 exposures.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import resource
import sys

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
import astropy.units as u

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spherex_cube_io as sio
from importlib import import_module
step2 = import_module("02_characterize_controls_and_psf")
step3 = import_module("03_injection_recovery_and_freeze")


def verify_frozen_design() -> tuple[dict, str]:
    with open("spherex211/test_design.sha256") as f:
        expected_sha = f.read().strip().split()[0]
    with open("spherex211/test_design.json", "rb") as f:
        raw = f.read()
    actual_sha = hashlib.sha256(raw).hexdigest()
    if actual_sha != expected_sha:
        raise RuntimeError(f"CHECKSUM MISMATCH: expected {expected_sha}, got {actual_sha}")
    return json.loads(raw.decode("utf-8")), actual_sha


def main():
    design, design_sha = verify_frozen_design()
    print(f"VERIFIED frozen test_design.json SHA-256: {design_sha}")

    with open("spherex211/data/target_and_neighbor_static.json") as f:
        static_meta = json.load(f)
    ctrl_d = np.load("spherex211/results/control_spectra_and_psf.npz")
    frozen = np.load("spherex211/results/frozen_test_model.npz")

    # 1. Extract EPIC 211904757 sub-cube from official public SPHEREx DR1 All-Sky Cube
    t_meta = static_meta["target"]
    n_meta = static_meta["neighbor_16as_se"]

    # Fetch 15x15 sub-cube (half_size=7, 193"x193") around target so we see target, 15.2" SE star, and 52.4" NE star clearly!
    sub = sio.extract_subcube_cutout(
        t_meta["ra_2025p85"], t_meta["dec_2025p85"],
        half_size=7, fetch_nhits=True, fetch_flags=True,
        use_s3=True, io_workers=8, blind_exclude_target=False,
    )
    print(f"Unblinded target DR1 tile: ipix={sub['ipix']} ({sub['url']})")
    print(f"  Tile dates: {sub['date_beg']} to {sub['date_end']} (MJD {sub['mjd_beg']:.2f} - {sub['mjd_end']:.2f}, ver={sub['version']})")
    print(f"  Target tile pixel: ({sub['x_tile']:.3f}, {sub['y_tile']:.3f}), pixscale={sub['pixscale_arcsec']:.3f} arcsec/pix")
    print(f"  Network bytes for target: {sio.NETWORK_BYTES_TRANSFERRED / 1e6:.2f} MB")

    # Re-propagate target & neighbors to exact midpoint MJD of this DR1 tile
    mjd_mid = 0.5 * (sub["mjd_beg"] + sub["mjd_end"])
    epoch_mid = 2000.0 + (mjd_mid - 51544.5) / 365.25
    dt_mid = epoch_mid - 2016.0

    def prop_pos(ra0, dec0, pmra, pmdec):
        ra = ra0 + (pmra * dt_mid / 3.6e6) / math.cos(math.radians(dec0))
        dec = dec0 + (pmdec * dt_mid / 3.6e6)
        return ra, dec

    t_ra_mid, t_dec_mid = prop_pos(t_meta["ra_2016"], t_meta["dec_2016"], t_meta["pmra_mas_yr"], t_meta["pmdec_mas_yr"])
    n_ra_mid, n_dec_mid = prop_pos(n_meta["ra_2016"], n_meta["dec_2016"], n_meta["pmra_mas_yr"], n_meta["pmdec_mas_yr"])
    # 52.4" NE bright star (Gaia 660995917827555584, DR3 2016.0: 130.15940745, 18.80471283)
    ne_ra_mid, ne_dec_mid = prop_pos(130.1594074498, 18.8047128288, -6.07, 0.43)

    wcs_cel = sio.make_celestial_wcs(fits.Header.fromstring(sub["wcs_header_str"]))
    def world_to_sub(ra, dec):
        xf, yf = wcs_cel.world_to_pixel(SkyCoord(ra * u.deg, dec * u.deg, frame="icrs"))
        return float(xf) - sub["x0"], float(yf) - sub["y0"]

    xt, yt = world_to_sub(t_ra_mid, t_dec_mid)
    xn, yn = world_to_sub(n_ra_mid, n_dec_mid)
    xne, yne = world_to_sub(ne_ra_mid, ne_dec_mid)
    sep_mid_pix = math.hypot(xn - xt, yn - yt)
    sep_mid_arcsec = sep_mid_pix * sub["pixscale_arcsec"]
    print(f"  Exact tile midpoint epoch = {epoch_mid:.3f} (MJD {mjd_mid:.1f})")
    print(f"  Target sub-pixel: ({xt:.3f}, {yt:.3f}); SE neighbor: ({xn:.3f}, {yn:.3f}), sep={sep_mid_pix:.3f} pix ({sep_mid_arcsec:.2f}\")")
    print(f"  NE bright star sub-pixel: ({xne:.3f}, {yne:.3f}), sep={math.hypot(xne-xt, yne-yt):.2f} pix ({math.hypot(xne-xt, yne-yt)*sub['pixscale_arcsec']:.1f}\")")

    img = sub["image"]
    nhits = sub["nhits"]
    flags = sub["flags"]
    wave = sub["spectral_channels"]["WAVELENGTH"].astype(np.float64)
    det = sub["spectral_channels"]["DETECTOR"].astype(int)
    nz, ny, nx = img.shape
    act_all = np.ones(nz, dtype=bool)
    act_all[[50, 51]] = False

    # Inspect target NHITS and FLAGS in central pixel & 3x3
    ixt, iyt = int(round(xt)), int(round(yt))
    nh_c = nhits[act_all, iyt, ixt]
    fg_c = flags[act_all, iyt, ixt]
    uniq_fg, cnt_fg = np.unique(fg_c, return_counts=True)
    print(f"  Target center pixel NHITS: min={nh_c.min()}, med={np.median(nh_c):.1f}, max={nh_c.max()}")
    print(f"  Target center pixel FLAGS counts: {dict(zip(uniq_fg.tolist(), cnt_fg.tolist()))}")
    n_nan_core = int(np.isnan(img[act_all, iyt - 1 : iyt + 2, ixt - 1 : ixt + 2]).sum())
    print(f"  Target 3x3 core NaN pixel-planes (active): {n_nan_core} / {int(act_all.sum())*9}")

    # Mask the 52.4" NE bright star (r <= 2.2 pix around NE star) from the sky annulus!
    yy, xx = np.mgrid[0:ny, 0:nx]
    mask_ne = np.hypot(xx - xne, yy - yne) <= 2.2
    # Also mask 15.2" SE neighbor from sky annulus (already inside r < 3.2, but explicit)
    mask_sky = mask_ne | (np.hypot(xx - xn, yy - yn) <= 2.0)

    # 2. Extract target spectrum using frozen primary & robustness methods!
    sigma_smooth = ctrl_d["sigma_pix_smooth"].astype(np.float64)
    f_nbr_mjy = ctrl_d["f_nbr_pred_mjy"].astype(np.float64)
    f_nbr_sig = ctrl_d["f_nbr_pred_sig_mjy"].astype(np.float64)
    leak_15 = ctrl_d["leak_15p24as_ap1p50"].astype(np.float64)
    leak_20 = ctrl_d["leak_15p24as_ap2p00"].astype(np.float64)

    f_raw15, err_15, bkg_15 = step2.extract_aperture_spectrum(
        img, xt, yt, sub["pix_area_sr"], r_ap=1.50, r_in=3.2, r_out=5.2, mask_2d=mask_sky
    )
    f_raw20, err_20, _ = step2.extract_aperture_spectrum(
        img, xt, yt, sub["pix_area_sr"], r_ap=2.00, r_in=3.2, r_out=5.2, mask_2d=mask_sky
    )
    f_sub15 = f_raw15 - leak_15 * f_nbr_mjy
    f_sub20 = f_raw20 - leak_20 * f_nbr_mjy
    f_psf2_pr, err_psf2_pr = step2.extract_psf_forced_spectrum(
        img, xt, yt, sub["pix_area_sr"], sigma_smooth,
        nbr_xy=(xn, yn), nbr_flux_prior_mjy=f_nbr_mjy, nbr_flux_prior_sig_mjy=f_nbr_sig,
        r_in=3.2, r_out=5.2, mask_2d=mask_sky,
    )
    f_psf2_fr, _ = step2.extract_psf_forced_spectrum(
        img, xt, yt, sub["pix_area_sr"], sigma_smooth,
        nbr_xy=(xn, yn), r_in=3.2, r_out=5.2, mask_2d=mask_sky,
    )

    # 3. Cross-check target SPHEREx DR1 broadband fluxes vs 2MASS (J, H, Ks) & AllWISE (W1, W2)
    tp = t_meta["photometry_static"]
    bb_sub15 = step2.synth_broadband_from_spherex(wave, f_sub15)
    bb_sub20 = step2.synth_broadband_from_spherex(wave, f_sub20)
    print("\n=== Target EPIC 211904757 Broadband Cross-Calibration vs 2MASS/AllWISE ===")
    bb_check = {}
    for band, pkey in [("J", "J"), ("H", "H"), ("Ks", "Ks"), ("W1", "W1"), ("W2", "W2")]:
        f_cat = step2.ZP_MJY[band] * (10.0 ** (-0.4 * tp[pkey]))
        r15 = bb_sub15[band] / f_cat
        r20 = bb_sub20[band] / f_cat
        bb_check[band] = {
            "cat_mjy": round(f_cat, 3),
            "spherex_sub15_mjy": round(bb_sub15[band], 3),
            "spherex_sub20_mjy": round(bb_sub20[band], 3),
            "ratio_sub15": round(r15, 4),
            "ratio_sub20": round(r20, 4),
        }
        print(f"  {band:2s}: cat={f_cat:6.2f} mJy | sub_ap1p50={bb_sub15[band]:6.2f} ({r15:.3f}x) | sub_ap2p00={bb_sub20[band]:6.2f} ({r20:.3f}x)")

    # 4. Run EXACT frozen incremental test on the 82 active channels!
    good_idx = frozen["good_idx"].astype(int)
    mu_ctrl = frozen["mu_ctrl"].astype(np.float64)
    Y_ctrl = np.nan_to_num(frozen["Y_ctrl"].astype(np.float64), nan=0.0)
    cov_dr1 = frozen["cov_dr1"].astype(np.float64)
    cov_dr1_inv = frozen["cov_dr1_inv"].astype(np.float64)
    cov_dr1_nom_inv = frozen["cov_dr1_nom_inv"].astype(np.float64)
    _, logdet_dr1 = step3.spd_inv_logdet(cov_dr1)

    variants = {
        "sub_ap1p50_primary": f_sub15,
        "raw_ap1p50_unsub": f_raw15,
        "sub_ap2p00": f_sub20,
        "psf2_prior": f_psf2_pr,
    }

    # Global single-star goodness-of-fit chi2 of target vs 31 matched single controls
    chi2_ctrl = np.array([float(Y_ctrl[i] @ cov_dr1_inv @ Y_ctrl[i]) for i in range(len(Y_ctrl))])
    y_by_var = {}
    gof_summary = {}
    print("\n=== Target Incremental Residual Goodness-of-Fit (82 active channels, 0.98-4.99 um) ===")
    for vname, fl_v in variants.items():
        r_v = step2.compute_incremental_residual(wave, fl_v, act_all)
        y_v = r_v[good_idx] - mu_ctrl
        n_fin = int(np.isfinite(y_v).sum())
        y_clean = np.nan_to_num(y_v, nan=0.0)
        y_by_var[vname] = y_clean
        chi2_v = float(y_clean @ cov_dr1_inv @ y_clean)
        rms_v = float(np.sqrt(np.mean(y_clean ** 2)))
        mad_v = float(1.4826 * np.median(np.abs(y_clean)))
        pct_v = float(100.0 * np.mean(chi2_ctrl <= chi2_v))
        gof_summary[vname] = {
            "n_finite": n_fin,
            "chi2_con": round(chi2_v, 3),
            "red_chi2_con": round(chi2_v / len(good_idx), 4),
            "ctrl_chi2_median": round(float(np.median(chi2_ctrl)), 3),
            "target_chi2_ctrl_percentile": round(pct_v, 1),
            "rms_resid_pct": round(100.0 * rms_v, 3),
            "mad_resid_pct": round(100.0 * mad_v, 3),
        }
        print(f"  {vname:20s}: chi2={chi2_v:6.2f} (ctrl med={np.median(chi2_ctrl):5.2f}, pct={pct_v:4.1f}%), MAD={100*mad_v:.2f}%, RMS={100*rms_v:.2f}%")

    # 5. Evaluate the 6 frozen molecular windows on target vs 31 matched controls
    mol_windows = {
        "H2O_1p4": [1.34, 1.48],
        "H2O_1p9": [1.80, 2.00],
        "CO_2p3":  [2.28, 2.38],
        "H2O_2p7": [2.55, 2.98],
        "CH4_3p3": [3.20, 3.50],
        "CO_4p7":  [4.55, 4.85],
    }
    mol_results = {}
    y_pri = y_by_var["sub_ap1p50_primary"]
    print("\n=== Target Frozen Molecular-Window Incremental Residuals (primary sub_ap1p50) ===")
    for wname, (l0, l1) in mol_windows.items():
        wm = (wave[good_idx] >= l0) & (wave[good_idx] <= l1)
        c_vals = np.nanmean(Y_ctrl[:, wm], axis=1)
        c_mad = 1.4826 * float(np.nanmedian(np.abs(c_vals - np.nanmedian(c_vals))))
        c_std = float(np.nanstd(c_vals, ddof=1))
        t_val = float(np.mean(y_pri[wm]))
        t_val20 = float(np.mean(y_by_var["sub_ap2p00"][wm]))
        z_mol = t_val / max(c_std, 1e-6)
        pct_mol = float(100.0 * np.mean(c_vals <= t_val))
        mol_results[wname] = {
            "n_ch": int(wm.sum()),
            "target_sub15_pct": round(100.0 * t_val, 3),
            "target_sub20_pct": round(100.0 * t_val20, 3),
            "ctrl_mad_pct": round(100.0 * c_mad, 3),
            "ctrl_std_pct": round(100.0 * c_std, 3),
            "z_score": round(z_mol, 3),
            "ctrl_percentile": round(pct_mol, 1),
        }
        print(f"  {wname:8s} ({wm.sum():2d} ch): target={100*t_val:+6.2f}% (sub20={100*t_val20:+6.2f}%) vs ctrl_std={100*c_std:5.2f}% -> Z={z_mol:+5.2f} (pct={pct_mol:4.1f}%)")

    # 6. Evaluate matched-filter Z, empirical control p-value, and conservative Student-t LR across all 30 (M2, Age) points!
    comp_ages = frozen["comp_ages"]
    comp_masses = frozen["comp_masses"]
    templates = frozen["comp_templates_shifted"]  # (30, 82)
    inj_df = pd.read_csv("spherex211/results/injection_recovery_power.csv")

    grid_rows = []
    for k in range(len(comp_masses)):
        t_vec = templates[k]
        w_mf = cov_dr1_inv @ t_vec
        norm_mf = math.sqrt(max(float(t_vec @ w_mf), 1e-18))

        # Control Z distribution for empirical p-value
        z_ctrl_k = (Y_ctrl @ w_mf) / norm_mf

        row_out = {
            "age_gyr": float(comp_ages[k]),
            "m2_msun": float(comp_masses[k]),
            "q": round(float(comp_masses[k]) / 0.323, 4),
            "snr_dr1_cube_con": float(inj_df.loc[k, "snr_dr1_cube_con"]),
            "emp_tpr_fpr05_dr1": float(inj_df.loc[k, "emp_tpr_fpr05_dr1"]),
        }
        for vname in ["sub_ap1p50_primary", "raw_ap1p50_unsub", "sub_ap2p00", "psf2_prior"]:
            yv = y_by_var[vname]
            z_v = float(w_mf @ yv) / norm_mf
            a_hat = float(w_mf @ yv) / max(float(t_vec @ w_mf), 1e-18)
            ll0 = step3.student_t_logpdf(yv, cov_dr1_inv, logdet_dr1, nu=8.0)
            ll1 = step3.student_t_logpdf(yv - t_vec, cov_dr1_inv, logdet_dr1, nu=8.0)
            lr_con = math.exp(ll1 - ll0)
            # Empirical upper-tail p-value on controls
            emp_p = float((np.sum(z_ctrl_k >= z_v) + 1.0) / (len(z_ctrl_k) + 1.0))
            short = vname.replace("_primary", "").replace("_unsub", "")
            row_out[f"Z_{short}"] = round(z_v, 4)
            row_out[f"LR_con_{short}"] = round(lr_con, 4)
            if vname == "sub_ap1p50_primary":
                row_out["a_hat_primary"] = round(a_hat, 3)
                row_out["emp_p_upper_primary"] = round(emp_p, 4)
                # Pre-registered decision rule check
                det_pass = (z_v >= 3.5) and (emp_p < 0.01)
                excl_pass = (lr_con < 0.10) and (float(inj_df.loc[k, "emp_tpr_fpr05_dr1"]) >= 0.80)
                if det_pass:
                    verdict = "DETECTION"
                elif excl_pass:
                    verdict = "EXCLUDED"
                else:
                    verdict = "NON_CONSTRAINING"
                row_out["pre_registered_verdict"] = verdict
        grid_rows.append(row_out)

    grid_df = pd.DataFrame(grid_rows)
    grid_df.to_csv("spherex211/results/target_lr_and_z_grid.csv", index=False)

    print("\n=== Unblinded Target Matched-Filter Z & Conservative Incremental LR (Age = 5 Gyr) ===")
    cols_p = ["m2_msun", "q", "snr_dr1_cube_con", "Z_sub_ap1p50", "emp_p_upper_primary",
              "LR_con_sub_ap1p50", "Z_sub_ap2p00", "Z_psf2_prior", "pre_registered_verdict"]
    print(grid_df[grid_df["age_gyr"] == 5.0][cols_p].to_string(index=False))

    print("\n=== Same at Age = 1 Gyr (0.06-0.08 Msun) ===")
    print(grid_df[(grid_df["age_gyr"] == 1.0) & (grid_df["m2_msun"] <= 0.085)][cols_p].to_string(index=False))

    # Save target sub-cube and target 1D spectrum CSV
    np.savez_compressed(
        "spherex211/data/target_subcube.npz",
        image=img.astype(np.float32),
        nhits=nhits.astype(np.int16),
        flags=flags.astype(np.int32),
        wavelength=wave.astype(np.float32),
        detector=det.astype(np.int16),
        xt=xt, yt=yt, xn=xn, yn=yn, xne=xne, yne=yne,
        pixscale_arcsec=sub["pixscale_arcsec"],
        pix_area_sr=sub["pix_area_sr"],
        ipix=sub["ipix"],
        mjd_beg=sub["mjd_beg"],
        mjd_end=sub["mjd_end"],
    )

    # Full 102-channel target spectrum table
    r_inc_full = step2.compute_incremental_residual(wave, f_sub15, act_all)
    is_good = np.zeros(nz, dtype=bool)
    is_good[good_idx] = True
    mu_full = np.full(nz, np.nan)
    mu_full[good_idx] = mu_ctrl
    sig_full = np.full(nz, np.nan)
    sig_full[good_idx] = np.sqrt(np.diag(cov_dr1))
    spec_tbl = pd.DataFrame({
        "channel_idx": np.arange(nz),
        "detector": det,
        "wavelength_um": np.round(wave, 4),
        "active_in_test": is_good,
        "nhits_center": nhits[:, iyt, ixt],
        "flags_center": flags[:, iyt, ixt],
        "flux_raw_ap1p50_mjy": np.round(f_raw15, 4),
        "nbr_sub_ap1p50_mjy": np.round(leak_15 * f_nbr_mjy, 4),
        "flux_sub_ap1p50_mjy": np.round(f_sub15, 4),
        "err_sky_ap1p50_mjy": np.round(err_15, 4),
        "flux_sub_ap2p00_mjy": np.round(f_sub20, 4),
        "flux_psf2_prior_mjy": np.round(f_psf2_pr, 4),
        "inc_resid_target_minus_ctrl": np.round(r_inc_full - mu_full, 5),
        "inc_sigma_dr1_con": np.round(sig_full, 5),
    })
    spec_tbl.to_csv("spherex211/results/target_spectrum_table.csv", index=False)

    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024.0 * 1024.0)
    summary = {
        "verified_test_design_sha256": design_sha,
        "target_tile": {
            "ipix": int(sub["ipix"]),
            "url": sub["url"],
            "version": sub["version"],
            "date_beg": sub["date_beg"],
            "date_end": sub["date_end"],
            "mjd_beg": round(sub["mjd_beg"], 3),
            "mjd_end": round(sub["mjd_end"], 3),
            "epoch_midpoint": round(epoch_mid, 3),
            "pixscale_arcsec": round(sub["pixscale_arcsec"], 4),
            "target_tile_xy": [round(sub["x_tile"], 3), round(sub["y_tile"], 3)],
            "se_neighbor_sep_arcsec_at_epoch": round(sep_mid_arcsec, 3),
            "se_neighbor_sep_pix_at_epoch": round(sep_mid_pix, 3),
            "center_nhits_min_med_max": [int(nh_c.min()), float(np.median(nh_c)), int(nh_c.max())],
            "center_flags_counts": {str(k): int(v) for k, v in zip(uniq_fg.tolist(), cnt_fg.tolist())},
            "core_3x3_nan_planes": n_nan_core,
        },
        "broadband_cross_calibration": bb_check,
        "goodness_of_fit": gof_summary,
        "molecular_windows": mol_results,
        "max_abs_Z_primary_across_grid": round(float(grid_df["Z_sub_ap1p50"].abs().max()), 4),
        "min_LR_con_primary_across_grid": round(float(grid_df["LR_con_sub_ap1p50"].min()), 4),
        "max_LR_con_primary_across_grid": round(float(grid_df["LR_con_sub_ap1p50"].max()), 4),
        "any_detection_claimed": bool((grid_df["pre_registered_verdict"] == "DETECTION").any()),
        "any_exclusion_claimed": bool((grid_df["pre_registered_verdict"] == "EXCLUDED").any()),
        "network_mb_target": round(sio.NETWORK_BYTES_TRANSFERRED / 1e6, 2),
        "peak_rss_mb": round(rss_mb, 1),
    }
    with open("spherex211/results/target_unblinded_results.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nUNBLINDED SUMMARY: max|Z|={summary['max_abs_Z_primary_across_grid']}, "
          f"LR_con range=[{summary['min_LR_con_primary_across_grid']}, {summary['max_LR_con_primary_across_grid']}], "
          f"detections={summary['any_detection_claimed']}, exclusions={summary['any_exclusion_claimed']}, RSS={rss_mb:.1f} MB")


if __name__ == "__main__":
    main()
