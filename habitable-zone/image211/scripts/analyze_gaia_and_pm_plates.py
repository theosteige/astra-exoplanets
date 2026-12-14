#!/usr/bin/env python3
"""1. Quantitative Gaia DR2/DR3/DR4 catalog metadata analysis (comparing target
   against local field stars in ../refs/gaia_fields/211904757/sources.csv).
2. High-PM historical plate & multi-epoch background-star check at the exact
   2016.06-2017.5 sky position of EPIC 211904757 (POSS-I 1954.97 -> 6.36" PM!).
3. Save multi-epoch visual inspection panel figure.
"""
import json
import math
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u

warnings.filterwarnings("ignore")

RA0 = 130.14671082072243
DEC0 = 18.796492301973693
EPOCH0 = 2017.5
PMRA = 48.2784432323149
PMDEC = -92.23222284471991
PM_TOT = math.hypot(PMRA, PMDEC)
PLX = 12.590340666508022
DIST_PC = 1000.0 / PLX

def gaia_pos(epoch):
    dt = epoch - EPOCH0
    ra = RA0 + (PMRA / 3.6e6) * dt / math.cos(math.radians(DEC0))
    dec = DEC0 + (PMDEC / 3.6e6) * dt
    return ra, dec

# -------------------------------------------------------------------------
# PART 1: Gaia DR2/DR3/DR4 catalog metadata analysis
# -------------------------------------------------------------------------
p3 = json.loads(Path("outputs/archive_search_part3.json").read_text())
dr2 = p3["dr2_full"]
dr3 = p3["dr3_full"]
dr4 = p3["dr4_full"]
field_df = pd.read_csv("../refs/gaia_fields/211904757/sources.csv")

# Compare target DR4 metrics to the 18 other field stars within 100"
others = field_df[field_df["source_id"] != 660995883467817472].copy()
bright_others = others[others["phot_g_mean_mag"] < 18.0]

# Compute Riello+2021 corrected BP/RP excess factor C* for DR3
bp_rp_dr3 = float(dr3["phot_bp_mean_mag"]) - float(dr3["phot_rp_mean_mag"])
c_raw_dr3 = float(dr3["phot_bp_rp_excess_factor"])
# Riello et al. (2021) Table 2 polynomial for 0.5 <= BP-RP < 4.0:
c_poly = 1.154360 + 0.033772 * bp_rp_dr3 + 0.032277 * (bp_rp_dr3**2)
c_star_dr3 = c_raw_dr3 - c_poly

# Proper motion consistency DR3 vs DR4
dpmra = float(dr4["pmra"]) - float(dr3["pmra"])
epmra = math.hypot(float(dr4["pmra_error"]), float(dr3["pmra_error"]))
dpmdec = float(dr4["pmdec"]) - float(dr3["pmdec"])
epmdec = math.hypot(float(dr4["pmdec_error"]), float(dr3["pmdec_error"]))
dplx = float(dr4["parallax"]) - float(dr3["parallax"])
eplx = math.hypot(float(dr4["parallax_error"]), float(dr3["parallax_error"]))

# Check nearest Gaia DR4 neighbors & comoving companion search within 100"
neighbors = []
for _, row in field_df.iterrows():
    if int(row["source_id"]) == 660995883467817472:
        continue
    dra = (row["ra"] - RA0) * math.cos(math.radians(DEC0)) * 3600.0
    ddec = (row["dec"] - DEC0) * 3600.0
    sep = math.hypot(dra, ddec)
    pa = (math.degrees(math.atan2(dra, ddec)) + 360.0) % 360.0
    dpm = math.hypot(row["pmra"] - PMRA, row["pmdec"] - PMDEC) if np.isfinite(row["pmra"]) else float("nan")
    neighbors.append({
        "source_id": str(int(row["source_id"])),
        "sep_arcsec": round(sep, 3),
        "pa_deg": round(pa, 2),
        "g_mag": round(float(row["phot_g_mean_mag"]), 3),
        "delta_g": round(float(row["phot_g_mean_mag"]) - float(dr4["phot_g_mean_mag"]), 3),
        "parallax_mas": round(float(row["parallax"]), 3) if np.isfinite(row["parallax"]) else None,
        "pmra": round(float(row["pmra"]), 2) if np.isfinite(row["pmra"]) else None,
        "pmdec": round(float(row["pmdec"]), 2) if np.isfinite(row["pmdec"]) else None,
        "delta_pm_mas_yr": round(dpm, 2) if np.isfinite(dpm) else None,
        "ruwe": round(float(row["ruwe"]), 3) if np.isfinite(row["ruwe"]) else None,
    })
neighbors.sort(key=lambda x: x["sep_arcsec"])

gaia_analysis = {
    "target_id": "660995883467817472",
    "distance_pc": round(DIST_PC, 3),
    "arcsec_to_au": round(DIST_PC, 2),
    "total_pm_mas_yr": round(PM_TOT, 3),
    "pm_pa_deg": round((math.degrees(math.atan2(PMRA, PMDEC)) + 360.0) % 360.0, 2),
    "dr3_metrics": {
        "ruwe": float(dr3["ruwe"]),
        "astrometric_gof_al": float(dr3["astrometric_gof_al"]),
        "astrometric_chi2_al": float(dr3["astrometric_chi2_al"]),
        "astrometric_n_good_obs_al": int(dr3["astrometric_n_good_obs_al"]),
        "astrometric_excess_noise_mas": float(dr3["astrometric_excess_noise"]),
        "astrometric_excess_noise_sig": float(dr3["astrometric_excess_noise_sig"]),
        "ipd_gof_harmonic_amplitude": float(dr3["ipd_gof_harmonic_amplitude"]),
        "ipd_frac_multi_peak": int(dr3["ipd_frac_multi_peak"]),
        "ipd_frac_odd_win": int(dr3["ipd_frac_odd_win"]),
        "duplicated_source": dr3["duplicated_source"],
        "non_single_star": int(dr3["non_single_star"]),
        "bp_rp": round(bp_rp_dr3, 4),
        "phot_bp_rp_excess_factor": round(c_raw_dr3, 4),
        "riello2021_c_star": round(c_star_dr3, 4),
    },
    "dr4_metrics": {
        "ruwe": float(dr4["ruwe"]),
        "astrometric_gof_al": float(dr4["astrometric_gof_al"]),
        "astrometric_chi2_al": float(dr4["astrometric_chi2_al"]),
        "astrometric_n_good_obs_al": int(dr4["astrometric_n_good_obs_al"]),
        "astrometric_excess_noise_mas": float(dr4["astrometric_excess_noise"]),
        "astrometric_sigma5d_max_mas": float(dr4["astrometric_sigma5d_max"]),
        "ipd_gof_harmonic_amplitude": float(dr4["ipd_gof_harmonic_amplitude"]),
        "ipd_gof_harmonic_phase_deg": float(dr4["ipd_gof_harmonic_phase"]),
        "ipd_frac_multi_peak": int(dr4["ipd_frac_multi_peak"]),
        "ipd_frac_odd_win": int(dr4["ipd_frac_odd_win"]),
        "ipd_frac_high_gof": int(dr4["ipd_frac_high_gof"]),
        "blended": int(dr4["blended"]),
        "unreliable_astrometry": dr4["unreliable_astrometry"],
        "unreliable_g_photometry": dr4["unreliable_g_photometry"],
        "gaia_source_environment_rows": 0,
        "nss_two_body_orbit_rows": 0,
        "nss_acceleration_astro_rows": 0,
    },
    "dr4_field_comparison": {
        "n_field_stars_100arcsec": len(others),
        "field_ipd_harm_amp_median": round(float(others["ipd_gof_harmonic_amplitude"].median()), 4),
        "field_ipd_harm_amp_iqr": [
            round(float(others["ipd_gof_harmonic_amplitude"].quantile(0.25)), 4),
            round(float(others["ipd_gof_harmonic_amplitude"].quantile(0.75)), 4),
        ],
        "bright_field_Glt18_n": len(bright_others),
        "bright_field_ipd_harm_amp_values": [round(float(x), 4) for x in sorted(bright_others["ipd_gof_harmonic_amplitude"])],
        "target_ipd_harm_amp_percentile_all": round(float((others["ipd_gof_harmonic_amplitude"] <= float(dr4["ipd_gof_harmonic_amplitude"])).mean() * 100.0), 1),
    },
    "dr3_to_dr4_astrometric_consistency": {
        "delta_pmra_mas_yr": round(dpmra, 4),
        "sigma_pmra": round(dpmra / epmra, 2),
        "delta_pmdec_mas_yr": round(dpmdec, 4),
        "sigma_pmdec": round(dpmdec / epmdec, 2),
        "delta_plx_mas": round(dplx, 4),
        "sigma_plx": round(dplx / eplx, 2),
    },
    "nearest_gaia_dr4_neighbors": neighbors[:10],
    "comoving_companions_within_100arcsec": [n for n in neighbors if n["delta_pm_mas_yr"] is not None and n["delta_pm_mas_yr"] < 15.0],
}

print("=== GAIA ANALYSIS SUMMARY ===")
print(json.dumps(gaia_analysis, indent=2))
Path("outputs/gaia_metadata_analysis.json").write_text(json.dumps(gaia_analysis, indent=2) + "\n")

# -------------------------------------------------------------------------
# PART 2: Quantitative Historical POSS-I (1954.97) & POSS-II (1990/1996)
#         background check at the 2016.06 / 2017.5 sky position!
# -------------------------------------------------------------------------
ra_16, dec_16 = gaia_pos(2016.059)
ra_17, dec_17 = gaia_pos(2017.5)

dss_results = {}
for label, fname, ep_default, band in [
    ("POSS-I Red (1954.97)", "data/cutouts/dss_poss1_red.fits", 1954.97, "POSS1-E (~R)"),
    ("POSS-I Blue (1954.97)", "data/cutouts/dss_poss1_blue.fits", 1954.97, "POSS1-O (~B)"),
    ("POSS-II Red (1990.0)", "data/cutouts/dss_poss2ukstu_red.fits", 1990.0, "POSS2-F (~R)"),
    ("POSS-II IR (1996.84)", "data/cutouts/dss_poss2ukstu_ir.fits", 1996.84, "POSS2-N (~I)"),
]:
    with fits.open(fname) as hdul:
        d = np.asarray(hdul[0].data, dtype=float)
        h = hdul[0].header
        w = WCS(h)
        ep = float(h.get("DATE-OBS-EP", h.get("EPOCH", ep_default)))
        date_obs = str(h.get("DATE-OBS", ""))
        plate_id = str(h.get("PLATEID", h.get("PLTLABEL", "")))
        # Parse DATE-OBS accurately if present
        if "DATE-OBS" in h:
            from astropy.time import Time
            try:
                ep = Time(str(h["DATE-OBS"])).jyear
            except Exception:
                pass
        # Pixel scale
        ny, nx = d.shape
        c0 = w.pixel_to_world(nx/2, ny/2)
        c1 = w.pixel_to_world(nx/2+1, ny/2)
        pix = c0.separation(c1).arcsec

        # Sky background and robust RMS in empty annulus (25"-50" from center)
        yy, xx = np.mgrid[:ny, :nx]
        x_t, y_t = w.world_to_pixel(SkyCoord(*gaia_pos(ep), unit="deg"))
        x_16, y_16 = w.world_to_pixel(SkyCoord(ra_16, dec_16, unit="deg"))
        # Nearest known neighbor (16" SE, G=17.82, R~17.3)
        x_nb, y_nb = w.world_to_pixel(SkyCoord(130.148557, 18.792380, unit="deg"))
        r_from_t = np.hypot(xx - x_t, yy - y_t) * pix
        r_from_nb = np.hypot(xx - x_nb, yy - y_nb) * pix
        sky_mask = (r_from_t > 20.0) & (r_from_t < 45.0) & (r_from_nb > 10.0)
        sky_vals = d[sky_mask]
        sky_med = float(np.median(sky_vals))
        sky_mad = float(1.4826 * np.median(np.abs(sky_vals - sky_med)))
        # Measure value at exact 2016.06 sky position (aperture radius 2.5")
        r_from_16 = np.hypot(xx - x_16, yy - y_16) * pix
        ap16 = d[r_from_16 <= 2.5]
        # Compare against same radius from target at opposite PA (180 deg) to account for photographic plate halo/wings!
        dx_pm = x_16 - x_t
        dy_pm = y_16 - y_t
        x_opp = x_t - dx_pm
        y_opp = y_t - dy_pm
        r_from_opp = np.hypot(xx - x_opp, yy - y_opp) * pix
        ap_opp = d[r_from_opp <= 2.5]

        # Measure 16" SE neighbor (G=17.82, USNO-B1 R1=17.28, B1=18.92, R2=17.65, I=17.43)
        ap_nb = d[r_from_nb <= 2.5]
        ap_t = d[r_from_t <= 2.5]
        pm_shift = math.hypot(dx_pm, dy_pm) * pix

        # Check SNR of 2016 position minus opposite-PA wing reference
        flux_16_net = float(np.mean(ap16) - np.mean(ap_opp))
        snr_16_vs_opp = flux_16_net / (sky_mad / math.sqrt(max(1, len(ap16))))
        # Check SNR of 16" neighbor above sky
        flux_nb_net = float(np.mean(ap_nb) - sky_med)
        snr_nb = flux_nb_net / (sky_mad / math.sqrt(max(1, len(ap_nb))))

        dss_results[label] = {
            "date_obs": date_obs,
            "plate_id": plate_id,
            "epoch": round(float(ep), 3),
            "pixscale_arcsec": round(float(pix), 3),
            "pm_shift_to_2016_arcsec": round(float(pm_shift), 2),
            "sky_median": round(sky_med, 1),
            "sky_rms_pix": round(sky_mad, 1),
            "mean_target_core": round(float(np.mean(ap_t)), 1),
            "mean_2016_pos": round(float(np.mean(ap16)), 1),
            "mean_opposite_pa_ref": round(float(np.mean(ap_opp)), 1),
            "diff_2016_minus_opp": round(flux_16_net, 1),
            "snr_2016_vs_opp": round(snr_16_vs_opp, 2),
            "neighbor_16arcsec_mean": round(float(np.mean(ap_nb)), 1),
            "neighbor_16arcsec_snr": round(snr_nb, 1),
        }

print("\n=== HISTORICAL PLATE BACKGROUND CHECK AT 2016.06 POSITION ===")
print(json.dumps(dss_results, indent=2))
Path("outputs/historical_plates_check.json").write_text(json.dumps(dss_results, indent=2) + "\n")

# -------------------------------------------------------------------------
# PART 3: Plot 6-panel multi-epoch proper-motion figure (1955 -> 2017)
# -------------------------------------------------------------------------
fig, axes = plt.subplots(2, 3, figsize=(13.5, 8.8), dpi=160)
panels = [
    ("POSS-I Red (1954.97)\nΔPM = 6.36\"", "data/cutouts/dss_poss1_red.fits", 1954.97, 0, False),
    ("POSS-I Blue (1954.97)\nΔPM = 6.36\"", "data/cutouts/dss_poss1_blue.fits", 1954.97, 0, False),
    ("POSS-II Red (1990.0)\nΔPM = 2.71\"", "data/cutouts/dss_poss2ukstu_red.fits", 1990.0, 0, False),
    ("CFHT MegaPrime i 5.1s (2007.86)\nΔPM = 0.85\"", "data/cutouts/cfht_mp_i_5s_955441.fits", 2007.86, 0, False),
    ("PS1 i-band stack (~2013.2)\nΔPM = 0.29\"", "data/cutouts/ps1_i.fits", 2013.24, 0, False),
    ("DESI Legacy DR10 r-band (~2017)\nΔPM = 0.10\"", "data/cutouts/ls_dr10_r.fits", 2017.0, 0, False),
]

half_arcsec = 22.0
for ax, (title, fpath, ep, hidx, _) in zip(axes.flat, panels):
    with fits.open(fpath) as hdul:
        d = np.asarray(hdul[hidx].data, dtype=float)
        h = hdul[hidx].header
        w = WCS(h, naxis=2)
        ny, nx = d.shape
        c0 = w.pixel_to_world(nx/2, ny/2)
        c1 = w.pixel_to_world(nx/2+1, ny/2)
        pix = c0.separation(c1).arcsec
        # Project onto regular North-up, East-left tangent grid around 2016.06 pos
        grid_n = 111
        offs = np.linspace(-half_arcsec, half_arcsec, grid_n) # +x = West -> let's do East left: dRA goes +22 to -22
        dra_grid = np.linspace(half_arcsec, -half_arcsec, grid_n) # left = East (+RA), right = West (-RA)
        ddec_grid = np.linspace(-half_arcsec, half_arcsec, grid_n) # bottom = South, top = North
        DRA, DDEC = np.meshgrid(dra_grid, ddec_grid)
        RA_G = ra_16 + (DRA / 3600.0) / math.cos(math.radians(dec_16))
        DEC_G = dec_16 + (DDEC / 3600.0)
        sc_g = SkyCoord(RA_G, DEC_G, unit="deg")
        px_g, py_g = w.world_to_pixel(sc_g)
        from scipy.ndimage import map_coordinates
        img = map_coordinates(np.nan_to_num(d, nan=np.nanmedian(d)), [py_g, px_g], order=1, mode="nearest")
        med = np.median(img)
        mad = 1.4826 * np.median(np.abs(img - med))
        vmin = med - 2 * mad
        vmax = np.percentile(img, 99.6)
        if vmax <= vmin:
            vmax = med + 10 * mad
        # Asinh stretch for wide dynamic range
        stretch = np.arcsinh((img - med) / (3.0 * max(mad, 1e-6)))
        smin = np.arcsinh(-2.0 / 3.0)
        smax = np.arcsinh((vmax - med) / (3.0 * max(mad, 1e-6)))
        ax.imshow(stretch, origin="lower", extent=[half_arcsec, -half_arcsec, -half_arcsec, half_arcsec], cmap="gray_r", vmin=smin, vmax=smax)
        # Mark 2016.06 position (cyan crosshair / circle)
        ax.add_patch(Circle((0, 0), 1.8, fill=False, edgecolor="cyan", lw=1.4, ls="-", label="2016.06 pos"))
        # Mark star's predicted epoch position (magenta)
        ra_e, dec_e = gaia_pos(ep)
        dra_e = (ra_e - ra_16) * math.cos(math.radians(dec_16)) * 3600.0
        ddec_e = (dec_e - dec_16) * 3600.0
        ax.plot(dra_e, ddec_e, "+", color="magenta", ms=9, mew=1.5, label="Epoch pos")
        # Mark 16.2" SE neighbor
        dra_nb = (130.148557 - ra_16) * math.cos(math.radians(dec_16)) * 3600.0
        ddec_nb = (18.792380 - dec_16) * 3600.0
        ax.add_patch(Circle((dra_nb, ddec_nb), 2.2, fill=False, edgecolor="orange", lw=1.0, ls="--"))
        ax.set_title(title, fontsize=10)
        ax.set_xlabel("ΔRA (arcsec, East left)", fontsize=8)
        ax.set_ylabel("ΔDec (arcsec, North up)", fontsize=8)
        ax.tick_params(labelsize=8)

fig.suptitle("EPIC 211904757 / TIC 175264879: Multi-Epoch High-Proper-Motion Static Imaging (1955–2017)\nCyan circle = 2016.06 UKIRT epoch position; Magenta '+' = Gaia DR4 propagated position; Orange circle = 16.2\" SE field star (G=17.82)", fontsize=11)
plt.tight_layout(rect=[0, 0, 1, 0.93])
plt.savefig("figures/multi_epoch_pm_plates.png", dpi=160)
plt.close()
print("Saved figures/multi_epoch_pm_plates.png")
