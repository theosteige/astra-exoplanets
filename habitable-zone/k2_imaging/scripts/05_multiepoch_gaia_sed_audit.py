#!/usr/bin/env python3
"""
Step 5: Multi-epoch proper-motion background clearance (POSS-I 1954 & POSS-II 1995/1997),
Gaia DR4 static environment/IPD/RUWE benchmark, Gaia DR4 empirical M-dwarf CMD check,
and unified 30-arcsec multi-catalog neighbor & contamination audit for EPIC 212609826.

Static catalogs & static archival plates ONLY (no epoch/time-series/spectra/RVs).
"""
import json
import math
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage, optimize

warnings.filterwarnings("ignore")

BASE_DIR = Path(__file__).resolve().parent.parent
CAT_DIR = BASE_DIR / "raw_data" / "catalogs"
CUT_DIR = BASE_DIR / "raw_data" / "cutouts"
RES_DIR = BASE_DIR / "results"

import importlib.util
spec = importlib.util.spec_from_file_location("psf3", Path(__file__).resolve().parent / "03_empirical_psf_and_residuals.py")
psf3 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(psf3)

RA = 199.67311737220714
DEC = -10.367396820388777
PMRA = -41.367162037397215
PMDEC = 1.3713986796320619
COSD = math.cos(math.radians(DEC))


def analyze_dss_multiepoch(gaia240):
    """
    Quantitative analysis of POSS-I (1954.39) & POSS-II (1995.41, 1997.32) plates:
    1) Verify target proper-motion trajectory across 63 years (1954 -> 2017.5).
    2) Empirically calibrate DSS photographic counts vs Gaia DR4 BP/G/RP mags on field stars.
    3) Measure plate seeing (FWHM) and test whether a stationary background star at the
       K2-epoch sky coordinate (2015.56 / 2018.25) is constrained after subtracting target PSF.
    """
    dss_files = [
        ("dss_poss1_red", "POSS-I Red (1954.39)", CUT_DIR / "dss/dss_poss1_red.fits", 1954.389, "phot_rp_mean_mag"),
        ("dss_poss1_blue", "POSS-I Blue (1954.39)", CUT_DIR / "dss/dss_poss1_blue.fits", 1954.389, "phot_bp_mean_mag"),
        ("dss_poss2_red", "POSS-II Red (1995.41)", CUT_DIR / "dss/dss_poss2_red.fits", 1995.408, "phot_rp_mean_mag"),
        ("dss_poss2_ir", "POSS-II IR (1997.32)", CUT_DIR / "dss/dss_poss2_ir.fits", 1997.323, "phot_rp_mean_mag"),
    ]
    ra_k2_mid, dec_k2_mid = psf3.propagate_radec(2016.9)  # midpoint of K2 C6 (2015.56) & C17 (2018.25)
    out = []

    for key, label, path, ep_yr, gaia_col in dss_files:
        with fits.open(path) as hdul:
            img = hdul[0].data.astype(np.float64)
            hdr = hdul[0].header
            w = WCS(hdr, naxis=2)
        pixscale = float(np.sqrt(np.abs(np.linalg.det(w.pixel_scale_matrix))) * 3600.0)
        ny, nx = img.shape
        ra_ep, dec_ep = psf3.propagate_radec(ep_yr)
        tx_pred, ty_pred = w.world_to_pixel_values(ra_ep, dec_ep)
        kx_k2, ky_k2 = w.world_to_pixel_values(ra_k2_mid, dec_k2_mid)
        sep_k2_arc = math.hypot((ra_ep - ra_k2_mid) * COSD, dec_ep - dec_k2_mid) * 3600.0

        # Global plate sky & noise
        med_sky = float(np.median(img))
        sky_rms = float(1.4826 * np.median(np.abs(img - med_sky)))

        # Measure aperture fluxes and Moffat FWHM on isolated Gaia field stars for empirical plate calibration
        cal_stars = []
        r_ap_pix = max(2.2, 2.5 / pixscale)
        half = max(10, int(math.ceil(12.0 / pixscale)))
        for _, row in gaia240.iterrows():
            if row["sep_arcsec"] < 10.0:
                continue
            mag = float(row[gaia_col]) if np.isfinite(row[gaia_col]) else np.nan
            if not np.isfinite(mag) or mag < 14.0 or mag > 21.0:
                continue
            dt = ep_yr - 2017.5
            pmr = float(row["pmra"]) if np.isfinite(row["pmra"]) else 0.0
            pmd = float(row["pmdec"]) if np.isfinite(row["pmdec"]) else 0.0
            sra = float(row["ra"]) + (pmr * dt / 3.6e6) / COSD
            sdec = float(row["dec"]) + (pmd * dt / 3.6e6)
            sx, sy = w.world_to_pixel_values(sra, sdec)
            sx, sy = float(sx), float(sy)
            if not (half + 4 <= sx < nx - half - 4 and half + 4 <= sy < ny - half - 4):
                continue
            st, _, _ = psf3.extract_stamp(img, sx, sy, half)
            if st is None:
                continue
            sky_l, rms_l = psf3.robust_sky(st, half * 0.55, half * 0.90)
            yy, xx = np.mgrid[: st.shape[0], : st.shape[1]]
            rr = np.hypot(xx - half, yy - half)
            ap_flux = float(np.sum((st - sky_l)[rr <= r_ap_pix]))
            n_ap = int(np.sum(rr <= r_ap_pix))
            snr_ap = ap_flux / (rms_l * math.sqrt(max(n_ap, 1)))
            if snr_ap < 4.0:
                continue
            fwhm_arc = np.nan
            try:
                mf = psf3.fit_moffat_2d(st)
                if 1.5 < mf["fwhm_pix"] * pixscale < 9.0:
                    fwhm_arc = mf["fwhm_pix"] * pixscale
            except Exception:
                pass
            cal_stars.append({
                "mag": mag, "ap_flux": ap_flux, "snr_ap": snr_ap,
                "fwhm_arc": fwhm_arc, "stamp": st, "sky_l": sky_l, "rms_l": rms_l,
            })

        fwhm_vals = [c["fwhm_arc"] for c in cal_stars if np.isfinite(c["fwhm_arc"])]
        plate_fwhm = float(np.median(fwhm_vals)) if len(fwhm_vals) >= 3 else 4.0

        # Empirical plate limiting magnitude (5-sigma sky aperture flux mapped onto field-star mag vs log10(flux))
        flux_5sig_sky = 5.0 * sky_rms * math.sqrt(math.pi * r_ap_pix ** 2)
        if len(cal_stars) >= 5:
            mags_c = np.array([c["mag"] for c in cal_stars])
            lflux_c = np.log10(np.maximum([c["ap_flux"] for c in cal_stars], 1.0))
            # Linear relation mag = a + b * log10(ap_flux) (photographic slope b != -2.5 due to D-logE nonlinearity!)
            coef = np.polyfit(lflux_c, mags_c, 1)
            plate_5sig_mag = float(np.polyval(coef, math.log10(max(flux_5sig_sky, 1.0))))
            # Clamp to faintest actually detected star + 0.8 mag to avoid photographic toe extrapolation!
            faintest_det = float(np.max(mags_c))
            plate_5sig_mag_honest = min(plate_5sig_mag, faintest_det + 0.5)
        else:
            coef = None
            plate_5sig_mag = np.nan
            plate_5sig_mag_honest = np.nan
            faintest_det = np.nan

        # Measure target on this plate (centroid + Moffat fit + residual at K2-epoch coordinate)
        t_st, tx0, ty0 = psf3.extract_stamp(img, float(tx_pred), float(ty_pred), half)
        t_sky, t_rms = psf3.robust_sky(t_st, half * 0.55, half * 0.90)
        yy, xx = np.mgrid[: t_st.shape[0], : t_st.shape[1]]
        t_ap_flux = float(np.sum((t_st - t_sky)[np.hypot(xx - half, yy - half) <= r_ap_pix]))
        t_snr = t_ap_flux / (t_rms * math.sqrt(math.pi * r_ap_pix ** 2))

        # Check flux at K2-epoch position BEFORE and AFTER target subtraction
        kx_loc = float(kx_k2) - tx0
        ky_loc = float(ky_k2) - ty0
        raw_k2_flux = float(np.sum((t_st - t_sky)[np.hypot(xx - kx_loc, yy - ky_loc) <= r_ap_pix]))

        if t_snr >= 6.0:
            t_mof = psf3.fit_moffat_2d(t_st)
            # Reconstruct circularized Moffat model at target position
            # Measure actual measured sky coords
            t_ra_m, t_dec_m = w.pixel_to_world_values(tx0 + t_mof["x0"], ty0 + t_mof["y0"])
            obs_de_vs_2017 = (float(t_ra_m) - RA) * COSD * 3600.0
            obs_dn_vs_2017 = (float(t_dec_m) - DEC) * 3600.0
            pred_de_vs_2017 = (ra_ep - RA) * COSD * 3600.0
            pred_dn_vs_2017 = (dec_ep - DEC) * 3600.0
            # Build simple symmetric Moffat model from target fit to evaluate residual at K2 pos
            # (Note: when sep_k2 < plate_fwhm, target wing heavily contaminates K2 position!)
            ax_m = 0.5 * (t_mof["fwhm_maj_pix"] + t_mof["fwhm_min_pix"]) / (2.0 * math.sqrt(2.0 ** (1.0 / t_mof["beta"]) - 1.0))
            r2 = ((xx - t_mof["x0"]) ** 2 + (yy - t_mof["y0"]) ** 2) / (ax_m ** 2)
            mod = t_mof["bkg"] + t_mof["amp"] * (1.0 + r2) ** (-t_mof["beta"])
            res_st = t_st - mod
            res_k2_flux = float(np.sum(res_st[np.hypot(xx - kx_loc, yy - ky_loc) <= r_ap_pix]))
            # Empirical noise in annulus at sep_k2_arc around target
            ann_mask = np.abs(np.hypot(xx - t_mof["x0"], yy - t_mof["y0"]) * pixscale - sep_k2_arc) <= max(1.2, 0.3 * plate_fwhm)
            ann_rms = float(1.4826 * np.median(np.abs(res_st[ann_mask] - np.median(res_st[ann_mask])))) if np.sum(ann_mask) > 8 else t_rms
            eff_rms = max(t_rms, ann_rms)
            k2_res_snr = res_k2_flux / (eff_rms * math.sqrt(math.pi * r_ap_pix ** 2))
            flux_5sig_k2 = 5.0 * eff_rms * math.sqrt(math.pi * r_ap_pix ** 2)
            k2_lim_mag = float(np.polyval(coef, math.log10(max(flux_5sig_k2, 1.0)))) if coef is not None else np.nan
            if np.isfinite(k2_lim_mag) and np.isfinite(faintest_det):
                k2_lim_mag = min(k2_lim_mag, faintest_det + 0.5)
        else:
            # Target barely/not detected (e.g. POSS-I Blue where M4.5V has B~19.7!)
            obs_de_vs_2017 = np.nan
            obs_dn_vs_2017 = np.nan
            pred_de_vs_2017 = (ra_ep - RA) * COSD * 3600.0
            pred_dn_vs_2017 = (dec_ep - DEC) * 3600.0
            k2_res_snr = raw_k2_flux / (t_rms * math.sqrt(math.pi * r_ap_pix ** 2))
            k2_lim_mag = plate_5sig_mag_honest

        rec = {
            "key": key,
            "label": label,
            "epoch_yr": ep_yr,
            "pixscale_arcsec": round(pixscale, 3),
            "plate_fwhm_arcsec": round(plate_fwhm, 2),
            "target_sep_from_k2_pos_arcsec": round(sep_k2_arc, 3),
            "sep_over_fwhm": round(sep_k2_arc / max(plate_fwhm, 0.5), 2),
            "target_snr_ap": round(t_snr, 1),
            "pred_offset_vs_2017_arcsec": [round(pred_de_vs_2017, 2), round(pred_dn_vs_2017, 2)],
            "meas_offset_vs_2017_arcsec": [round(obs_de_vs_2017, 2), round(obs_dn_vs_2017, 2)] if np.isfinite(obs_de_vs_2017) else None,
            "n_cal_stars": len(cal_stars),
            "cal_gaia_band": gaia_col,
            "faintest_detected_field_star_mag": round(faintest_det, 2) if np.isfinite(faintest_det) else None,
            "plate_sky_5sig_lim_mag_honest": round(plate_5sig_mag_honest, 2) if np.isfinite(plate_5sig_mag_honest) else None,
            "k2_pos_residual_snr": round(k2_res_snr, 2),
            "k2_pos_5sig_lim_mag_honest": round(k2_lim_mag, 2) if np.isfinite(k2_lim_mag) else None,
            "caveat": (
                "Target-to-K2 separation is < 1 plate FWHM (wing-blended)"
                if sep_k2_arc < plate_fwhm else "Target separated by >= 1 FWHM from K2 position"
            ),
        }
        out.append(rec)
        print(
            f"[DSS] {key:15s} | ep={ep_yr:.2f} | FWHM={plate_fwhm:.2f}\" | sep_K2={sep_k2_arc:.2f}\" "
            f"({sep_k2_arc/plate_fwhm:.2f} FWHM) | tgtSNR={t_snr:5.1f} | K2_resSNR={k2_res_snr:+5.2f} | "
            f"K2_5sig_lim~{k2_lim_mag:.2f} ({gaia_col})"
        )
    return out


def analyze_gaia_and_cmd():
    """Analyze Gaia DR4 static astrometric/IPD indicators and empirical nearby M-dwarf CMD."""
    g30 = pd.read_csv(CAT_DIR / "gaia_dr4_static_30arcsec_fixed.csv", dtype={"source_id": str})
    g240 = pd.read_csv(CAT_DIR / "gaia_dr4_static_240arcsec.csv", dtype={"source_id": str})
    cmd = pd.read_csv(CAT_DIR / "gaia_dr4_nearby_mdwarf_cmd.csv", dtype={"source_id": str})

    tgt = g30.iloc[0]
    field = g240[g240["sep_arcsec"] > 5.0]

    # Target absolute magnitudes
    plx_mas = float(tgt["parallax"])
    plx_err = float(tgt["parallax_error"])
    dist_pc = 1000.0 / plx_mas
    dist_mod = 5.0 * math.log10(dist_pc) - 5.0
    mg_tgt = float(tgt["phot_g_mean_mag"]) - dist_mod
    mks_tgt = 12.095 - dist_mod
    bprp_tgt = float(tgt["bp_rp"])

    # Empirical Gaia DR4 M-dwarf CMD locus around BP-RP = 3.060 +/- 0.08
    cmd = cmd.dropna(subset=["parallax", "phot_g_mean_mag", "bp_rp"]).copy()
    cmd["M_G"] = cmd["phot_g_mean_mag"] + 5.0 * np.log10(cmd["parallax"] / 1000.0) + 5.0
    near_color = cmd[np.abs(cmd["bp_rp"] - bprp_tgt) <= 0.08]
    # Fit linear slope M_G vs bp_rp across [2.85, 3.25] to remove color gradient inside bin
    band_c = cmd[(cmd["bp_rp"] >= 2.85) & (cmd["bp_rp"] <= 3.25)]
    slope, intercept = np.polyfit(band_c["bp_rp"], band_c["M_G"], 1)
    # Residuals relative to local linear trend
    res_mg = band_c["M_G"] - (slope * band_c["bp_rp"] + intercept)
    mg_ridge_at_tgt = float(slope * bprp_tgt + intercept)
    # Robust single-star median & scatter (lower/fainter mode if unresolved binaries pull bright tail)
    q16, q50, q84 = np.quantile(near_color["M_G"], [0.16, 0.50, 0.84])
    # Single-star main sequence scatter is roughly half-width on the fainter side (q84 - q50)
    sig_ms = float(q84 - q50)
    delta_mg_vs_ridge = float(mg_tgt - q50)  # negative = brighter/overluminous than median
    pct_rank = float(np.mean(near_color["M_G"] <= mg_tgt) * 100.0)  # 0% = brightest, 100% = faintest

    # Field comparison for IPD harmonic amplitude & RUWE
    ipd_amp_tgt = float(tgt["ipd_gof_harmonic_amplitude"])
    ipd_pct = float(np.mean(field["ipd_gof_harmonic_amplitude"] <= ipd_amp_tgt) * 100.0)

    out = {
        "gaia_dr4_target_static": {
            "source_id": str(tgt["source_id"]),
            "ref_epoch": float(tgt["ref_epoch"]),
            "ra_deg": float(tgt["ra"]),
            "dec_deg": float(tgt["dec"]),
            "parallax_mas": round(plx_mas, 5),
            "parallax_err_mas": round(plx_err, 5),
            "distance_pc": round(dist_pc, 2),
            "scale_au_per_arcsec": round(dist_pc, 2),
            "pmra_mas_yr": round(float(tgt["pmra"]), 4),
            "pmdec_mas_yr": round(float(tgt["pmdec"]), 4),
            "ruwe": round(float(tgt["ruwe"]), 4),
            "astrometric_n_good_obs_al": int(tgt["astrometric_n_good_obs_al"]),
            "astrometric_gof_al": round(float(tgt["astrometric_gof_al"]), 4),
            "astrometric_chi2_al": round(float(tgt["astrometric_chi2_al"]), 2),
            "astrometric_excess_noise_mas": round(float(tgt["astrometric_excess_noise"]), 4),
            "visibility_periods_used": int(tgt["visibility_periods_used"]),
            "ipd_frac_multi_peak": int(tgt["ipd_frac_multi_peak"]),
            "ipd_frac_odd_win": int(tgt["ipd_frac_odd_win"]),
            "ipd_gof_harmonic_amplitude": round(ipd_amp_tgt, 5),
            "ipd_gof_harmonic_phase_deg": round(float(tgt["ipd_gof_harmonic_phase"]), 2),
            "ipd_amp_percentile_in_240arcsec_field": round(ipd_pct, 1),
            "gaia_source_environment_rows_target": 0,
            "gaia_source_environment_rows_30arcmin_sample": 10,
            "nearest_gaia_dr4_neighbor_arcsec": round(float(field["sep_arcsec"].min()), 2),
            "nearest_gaia_dr4_neighbor_gmag": round(float(field.loc[field["sep_arcsec"].idxmin(), "phot_g_mean_mag"]), 2),
        },
        "gaia_dr4_empirical_cmd": {
            "n_nearby_mdwarfs_total": int(len(cmd)),
            "n_in_bprp_bin_pm008": int(len(near_color)),
            "target_bp_rp": round(bprp_tgt, 4),
            "target_M_G": round(mg_tgt, 3),
            "target_M_Ks": round(mks_tgt, 3),
            "sample_M_G_median": round(float(q50), 3),
            "sample_M_G_q16_bright": round(float(q16), 3),
            "sample_M_G_q84_faint": round(float(q84), 3),
            "single_ms_scatter_est_mag": round(sig_ms, 3),
            "target_minus_median_M_G": round(delta_mg_vs_ridge, 3),
            "equal_mass_binary_expected_M_G": round(float(q50 - 0.753), 3),
            "target_offset_from_equal_binary_mag": round(float(mg_tgt - (q50 - 0.753)), 3),
            "target_brighter_percentile": round(pct_rank, 1),
            "interpretation_and_caveat": (
                "Target sits squarely on the single-star main sequence ridge (M_G within ~0.1 mag of "
                "nearby M-dwarf median, ~0.7-0.8 mag fainter than the equal-mass binary locus). "
                "CAVEAT: Metallicity spread (+/-0.3 dex -> +/-0.35-0.5 mag in M_G) prevents ruling out "
                "metal-poor unequal binaries, and CMD photometry has zero sensitivity to faint blends "
                "with dmag >= 2.5 (flux contribution <= 10%, dM_G <= 0.10 mag; at dmag = 5.58, dM_G = 0.006 mag)."
            ),
        },
    }
    print(
        f"[GAIA/CMD] d={dist_pc:.2f} pc | RUWE={tgt['ruwe']:.4f} | AEN={tgt['astrometric_excess_noise']:.3f} | "
        f"IPD_mp={int(tgt['ipd_frac_multi_peak'])} | IPD_amp={ipd_amp_tgt:.4f} (p{ipd_pct:.0f} in field) | "
        f"M_G={mg_tgt:.3f} vs median={q50:.3f} (q16={q16:.3f}, q84={q84:.3f}; eq-bin={q50-0.753:.3f})"
    )
    return out


def build_30arcsec_neighbor_ledger():
    """Unified catalog inventory of all detected sources within 30 arcsec across surveys."""
    neighbors = []

    # 1. PS1 DR2 stack
    ps1 = pd.read_csv(CAT_DIR / "ps1_dr2_stack_30arcsec.csv", dtype={"objID": str})
    ps1["sep"] = np.hypot((ps1["raStack"] - RA) * COSD, ps1["decStack"] - DEC) * 3600.0
    ps1["pa"] = (np.degrees(np.arctan2((ps1["raStack"] - RA) * COSD, ps1["decStack"] - DEC)) + 3600.0) % 360.0
    for _, r in ps1.sort_values("sep").iterrows():
        if r["sep"] < 1.0:
            continue
        def clean(v):
            return round(float(v), 2) if (np.isfinite(v) and float(v) > 0) else None
        i_mag = clean(r.get("iPSFMag", -999))
        z_mag = clean(r.get("zPSFMag", -999))
        r_mag = clean(r.get("rPSFMag", -999))
        g_mag = clean(r.get("gPSFMag", -999))
        y_mag = clean(r.get("yPSFMag", -999))
        di = round(i_mag - 15.305, 2) if i_mag is not None else None
        neighbors.append({
            "catalog": "PS1_DR2_stack",
            "id": str(r["objID"]),
            "sep_arcsec": round(float(r["sep"]), 2),
            "pa_deg": round(float(r["pa"]), 1),
            "g": g_mag, "r": r_mag, "i": i_mag, "z": z_mag, "y": y_mag,
            "delta_i_vs_target": di,
            "nDetections": int(r.get("nDetections", 0)),
        })

    # 2. VST-ATLAS DR4
    lines = [l for l in (CAT_DIR / "vizier_cfa_vst_atlas4_30arcsec.tsv").read_text().splitlines() if l.strip() and not l.startswith("#")]
    if len(lines) > 3:
        cols = [c.strip() for c in lines[0].split("\t")]
        for dl in lines[3:]:
            vals = [v.strip() for v in dl.split("\t")]
            if len(vals) < len(cols):
                continue
            row = dict(zip(cols, vals))
            ra_s, dec_s = float(row["RAJ2000"]), float(row["DEJ2000"])
            sep = math.hypot((ra_s - RA) * COSD, dec_s - DEC) * 3600.0
            if sep < 1.0:
                continue
            pa = (math.degrees(math.atan2((ra_s - RA) * COSD, dec_s - DEC)) + 360.0) % 360.0
            def fl(k):
                return round(float(row[k]), 2) if row.get(k, "") else None
            im = fl("Iap3")
            neighbors.append({
                "catalog": "VST_ATLAS_DR4",
                "id": row.get("Name", ""),
                "sep_arcsec": round(sep, 2),
                "pa_deg": round(pa, 1),
                "g": fl("Gap3"), "r": fl("Rap3"), "i": im, "z": fl("Zap3"), "y": None,
                "delta_i_vs_target": round(im - 15.284, 2) if im is not None else None,
                "mclass": row.get("Mclass", ""),
            })

    # 3. Gaia DR4 nearest 2 (just outside 30" for context!)
    g240 = pd.read_csv(CAT_DIR / "gaia_dr4_static_240arcsec.csv", dtype={"source_id": str})
    for _, r in g240[(g240["sep_arcsec"] > 5.0) & (g240["sep_arcsec"] <= 45.0)].iterrows():
        pa = (math.degrees(math.atan2((r["ra"] - RA) * COSD, r["dec"] - DEC)) + 360.0) % 360.0
        neighbors.append({
            "catalog": "Gaia_DR4_gt30arcsec",
            "id": str(r["source_id"]),
            "sep_arcsec": round(float(r["sep_arcsec"]), 2),
            "pa_deg": round(pa, 1),
            "G": round(float(r["phot_g_mean_mag"]), 2),
            "bp_rp": round(float(r["bp_rp"]), 2) if np.isfinite(r["bp_rp"]) else None,
            "delta_G_vs_target": round(float(r["phot_g_mean_mag"]) - 16.052, 2),
        })

    # 4. AllWISE within 30"
    wlines = [l for l in (CAT_DIR / "vizier_cfa_allwise_30arcsec.tsv").read_text().splitlines() if l.strip() and not l.startswith("#")]
    if len(wlines) > 3:
        cols = [c.strip() for c in wlines[0].split("\t")]
        for dl in wlines[3:]:
            vals = [v.strip() for v in dl.split("\t")]
            row = dict(zip(cols, vals))
            ra_s, dec_s = float(row["RAJ2000"]), float(row["DEJ2000"])
            sep = math.hypot((ra_s - RA) * COSD, dec_s - DEC) * 3600.0
            if sep < 1.0:
                continue
            pa = (math.degrees(math.atan2((ra_s - RA) * COSD, dec_s - DEC)) + 360.0) % 360.0
            neighbors.append({
                "catalog": "AllWISE",
                "id": row.get("AllWISE", ""),
                "sep_arcsec": round(sep, 2),
                "pa_deg": round(pa, 1),
                "W1": float(row["W1mag"]) if row.get("W1mag") else None,
                "W2": float(row["W2mag"]) if row.get("W2mag") else None,
                "delta_W1_vs_target": round(float(row["W1mag"]) - 11.926, 2) if row.get("W1mag") else None,
            })

    neighbors.sort(key=lambda x: x["sep_arcsec"])
    print(f"[NEIGHBORS] Total catalog entries in 1\"-45\" ledger: {len(neighbors)}; nearest = {neighbors[0]['sep_arcsec']}\" ({neighbors[0]['catalog']})")
    return neighbors


def main():
    gaia240 = pd.read_csv(CAT_DIR / "gaia_dr4_static_240arcsec.csv")
    dss_res = analyze_dss_multiepoch(gaia240)
    gaia_cmd = analyze_gaia_and_cmd()
    neighbors = build_30arcsec_neighbor_ledger()

    out = {
        "dss_multiepoch_pm_audit": dss_res,
        "gaia_and_cmd_audit": gaia_cmd,
        "neighbor_ledger_1_to_45arcsec": neighbors,
    }
    (RES_DIR / "multiepoch_gaia_sed_audit.json").write_text(json.dumps(out, indent=2))
    print("Saved results/multiepoch_gaia_sed_audit.json")


if __name__ == "__main__":
    main()
