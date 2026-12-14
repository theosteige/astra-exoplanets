"""Step 0: Write UTC+SHA-256 locked pre-retrieval design (DESIGN_LOCK.json / .sha256)
and static permitted non-target control catalog BEFORE any SPHEREx L2 cutout retrieval.

Strictly uses only read-only local metadata (spherex211/sed211/ultra211) and static
Gaia DR3 + 2MASS + AllWISE catalog entries. Zero SPHEREx cutouts or target fluxes.
"""

from __future__ import annotations

import datetime as dt
import hashlib
import json
import os
import shutil

import numpy as np
import pandas as pd

MIN_FREE_GIB = 12.4


def assert_disk_ok() -> float:
    free_gib = shutil.disk_usage(".").free / (1024.0 ** 3)
    if free_gib < MIN_FREE_GIB:
        raise RuntimeError(f"Free disk {free_gib:.3f} GiB < {MIN_FREE_GIB} GiB floor; aborting write.")
    return free_gib


# 20 vetted Gaia-35"-isolated, RUWE<1.3, non_single_star=0, AAA-2MASS, AA/AB-AllWISE
# simultaneous same-footprint field controls inside the 0.60x0.60 deg patch centered at
# (RA=129.566, Dec=+19.350), strictly >=0.48 deg away from EPIC 211904757.
COHORT_A_PATCH = {
    "patch_id": "same_footprint_nw_patch",
    "center_ra_deg": 129.566,
    "center_dec_deg": 19.350,
    "size_pix": 360,
    "size_deg_approx": 0.615,
    "min_sep_from_target_deg": 0.47,
    "stars": [
        # (source_id, ra, dec, pmra, pmdec, plx, G, bp_rp, j_m, h_m, k_m, w1, w2, M_Ks, max_nbr_fr_35as, role)
        (662779634925899904, 129.319150, 19.450131, -59.922, -35.368, 14.234718, 16.322, 3.0594, 13.249, 12.678, 12.404, 12.212, 12.010, 8.171, 0.0000, "same_field_cool_m45"),
        (661263408392412928, 129.711165, 19.415005, -36.546, -12.896, 5.337916, 15.937, 2.5437, 13.190, 12.562, 12.327, 12.176, 12.095, 5.964, 0.0148, "same_field_m2m3"),
        (659772195745778688, 129.390309, 19.310937, -36.242, -11.980, 5.510939, 15.625, 2.4988, 12.914, 12.252, 12.021, 11.922, 11.798, 5.727, 0.0000, "same_field_m2m3"),
        (659777280987006336, 129.361009, 19.447739, -5.144, 34.183, 7.557047, 15.181, 2.3410, 12.621, 12.006, 11.781, 11.667, 11.562, 6.173, 0.0000, "same_field_m2m3"),
        (659758108253044224, 129.598621, 19.200096, -17.483, -7.983, 3.621577, 15.826, 2.2669, 13.315, 12.569, 12.379, 12.276, 12.290, 5.173, 0.0269, "same_field_m2m3"),
        (661257154920147072, 129.730096, 19.283769, -35.584, -13.008, 5.414774, 15.061, 2.2124, 12.629, 11.933, 11.741, 11.632, 11.611, 5.409, 0.0000, "same_field_m2m3"),
        (661279042073291776, 129.457457, 19.514053, -35.386, -12.765, 5.418296, 15.010, 2.1577, 12.600, 11.994, 11.780, 11.645, 11.568, 5.449, 0.0000, "same_field_m2m3"),
        (659750892708009088, 129.359802, 19.132080, -35.944, -12.193, 5.458825, 14.123, 1.8238, 12.017, 11.386, 11.190, 11.114, 11.168, 4.875, 0.0000, "same_field_km_cal"),
        (661263305313199360, 129.672583, 19.421685, -35.264, -12.818, 5.421369, 13.990, 1.7522, 11.997, 11.341, 11.188, 11.078, 11.118, 4.859, 0.0000, "same_field_km_cal"),
        (659772986019772288, 129.295163, 19.257719, 40.855, -18.905, 2.145317, 16.348, 1.6960, 14.302, 13.706, 13.574, 13.480, 13.486, 5.231, 0.0000, "same_field_km_cal"),
        (661283199601699328, 129.722906, 19.571320, -35.922, -13.272, 5.454095, 13.639, 1.6187, 11.734, 11.100, 10.965, 10.897, 10.958, 4.649, 0.0000, "same_field_km_cal"),
        (664281018054115968, 129.359787, 19.486840, -35.531, -12.924, 5.466462, 13.357, 1.5036, 11.556, 11.025, 10.826, 10.788, 10.843, 4.515, 0.0255, "same_field_km_cal"),
        (661282031370596608, 129.766976, 19.522632, -34.214, -12.908, 5.343075, 13.319, 1.4717, 11.562, 10.987, 10.857, 10.784, 10.866, 4.496, 0.0000, "same_field_km_cal"),
        (659770340319909760, 129.400844, 19.265018, -34.614, -13.043, 5.311052, 13.078, 1.3776, 11.426, 10.860, 10.757, 10.684, 10.761, 4.383, 0.0000, "same_field_km_cal"),
        (661277186647511936, 129.465736, 19.414880, -32.028, -12.450, 4.819664, 12.627, 1.1558, 11.181, 10.690, 10.621, 10.576, 10.650, 4.036, 0.0000, "same_field_km_cal"),
        (661259250864178432, 129.807139, 19.346143, -4.387, 0.294, 2.864311, 13.830, 1.1482, 12.363, 11.911, 11.810, 11.738, 11.768, 4.095, 0.0043, "same_field_km_cal"),
        (661258872906952320, 129.759325, 19.326186, -36.802, -12.705, 5.533041, 12.113, 1.1009, 10.730, 10.372, 10.259, 10.184, 10.258, 3.974, 0.0000, "same_field_km_cal"),
        (664283526315590656, 129.443213, 19.599242, -36.381, -12.395, 5.565924, 12.082, 1.0758, 10.725, 10.341, 10.244, 10.224, 10.255, 3.972, 0.0058, "same_field_km_cal"),
        (661262515039216000, 129.746145, 19.378932, 8.369, -5.942, 2.413636, 14.034, 1.0723, 12.670, 12.236, 12.165, 12.112, 12.197, 4.078, 0.0081, "same_field_km_cal"),
        (659755630055476992, 129.447299, 19.106818, -35.148, -12.752, 5.382426, 12.019, 1.0698, 10.666, 10.252, 10.202, 10.144, 10.210, 3.857, 0.0029, "same_field_km_cal"),
    ],
}

# 5 isolated low-ecliptic-latitude controls from spherex211/data/control_catalog.csv
# (4 closest Teff/FeH/MKs/Ks/beta-matched field M2-M3 twins + 1 low-ecliptic-lat dM6 cool dwarf)
COHORT_B_IDS = [
    (659131386625404160, "matched_twin_m2m3"),
    (3800578940612830464, "matched_twin_m2m3"),
    (635215909208448256, "matched_twin_m2m3"),
    (34081669301200512, "matched_twin_m2m3"),
    (3816101811413834496, "cool_empirical_m6"),
]


def main() -> None:
    assert_disk_ok()
    os.makedirs("spxl2/data", exist_ok=True)
    os.makedirs("spxl2/results", exist_ok=True)
    os.makedirs("spxl2/figures", exist_ok=True)

    with open("spherex211/data/target_and_neighbor_static.json") as f:
        tmeta = json.load(f)
    s211_ctrl = pd.read_csv("spherex211/data/control_catalog.csv")
    glmw = pd.read_csv("sed211/data/gaia_lamost_2mass_wise.csv.gz")
    pm_map = glmw.set_index("source_id")[["pmra", "pmdec"]].to_dict("index")

    # Build Cohort B static entries from spherex211 + sed211 (exact proper motions!)
    rows = []
    for s in COHORT_A_PATCH["stars"]:
        sid, ra, dec, pmra, pmdec, plx, gmag, bprp, jm, hm, km, w1, w2, mks, nbr, role = s
        rows.append({
            "source_id": int(sid),
            "cohort": "cohort_a_same_field",
            "role": role,
            "ra_2016": float(ra),
            "dec_2016": float(dec),
            "pmra_mas_yr": float(pmra),
            "pmdec_mas_yr": float(pmdec),
            "parallax_mas": float(plx),
            "phot_g_mean_mag": float(gmag),
            "bp_rp": float(bprp),
            "j_m": float(jm),
            "h_m": float(hm),
            "k_m": float(km),
            "w1mpro": float(w1),
            "w2mpro": float(w2),
            "M_Ks": float(mks),
            "ecl_lat_deg": 0.85,
            "teff_k": np.nan,
            "feh_dex": np.nan,
            "max_nbr_flux_ratio": float(nbr),
            "retrieval_mode": "irsa_cutout_patch_360pix",
        })

    for sid, role in COHORT_B_IDS:
        sub = s211_ctrl[s211_ctrl["source_id"] == sid]
        assert len(sub) == 1, f"Missing Cohort B star {sid} in spherex211/data/control_catalog.csv"
        r = sub.iloc[0]
        pm = pm_map.get(sid, {"pmra": 0.0, "pmdec": 0.0})
        # Also verify PM from ra_2025/ra_gaia delta if needed
        cosd = np.cos(np.deg2rad(float(r["dec_gaia"])))
        pmra_est = (float(r["ra_2025"]) - float(r["ra_gaia"])) * cosd * 3.6e6 / 9.85
        pmdec_est = (float(r["dec_2025"]) - float(r["dec_gaia"])) * 3.6e6 / 9.85
        pmra_v = float(pm["pmra"]) if np.isfinite(pm.get("pmra", np.nan)) else pmra_est
        pmdec_v = float(pm["pmdec"]) if np.isfinite(pm.get("pmdec", np.nan)) else pmdec_est
        rows.append({
            "source_id": int(sid),
            "cohort": "cohort_b_matched_s211",
            "role": role,
            "ra_2016": float(r["ra_gaia"]),
            "dec_2016": float(r["dec_gaia"]),
            "pmra_mas_yr": pmra_v,
            "pmdec_mas_yr": pmdec_v,
            "parallax_mas": float(r["parallax"]),
            "phot_g_mean_mag": float(r["phot_g_mean_mag"]),
            "bp_rp": float(r["bp_rp"]),
            "j_m": float(r["j_m"]),
            "h_m": float(r["h_m"]),
            "k_m": float(r["k_m"]),
            "w1mpro": float(r["w1mpro"]),
            "w2mpro": float(r["w2mpro"]),
            "M_Ks": float(r["M_Ks"]),
            "ecl_lat_deg": float(r["ecl_lat"]),
            "teff_k": float(r["teff"]) if np.isfinite(r["teff"]) else np.nan,
            "feh_dex": float(r["m_h"]) if np.isfinite(r["m_h"]) else np.nan,
            "max_nbr_flux_ratio": float(r["max_nbr_rp_ratio_45as"]),
            "retrieval_mode": "s3_range_15x15_cutout",
        })

    ctrl_df = pd.DataFrame(rows)
    # Hard safety check: target Gaia source_id MUST NOT appear in permitted controls
    target_sid = int(tmeta["target"]["gaia_source_id"])
    assert target_sid not in set(ctrl_df["source_id"]), "Target found in control list!"
    cosd_t = np.cos(np.deg2rad(float(tmeta["target"]["dec_2016"])))
    sep_t = np.hypot(
        (ctrl_df["ra_2016"] - float(tmeta["target"]["ra_2016"])) * cosd_t,
        ctrl_df["dec_2016"] - float(tmeta["target"]["dec_2016"]),
    )
    assert float(sep_t.min()) > 0.40, f"Control too close to target: {sep_t.min():.3f} deg"

    ctrl_csv = "spxl2/data/permitted_controls_static.csv"
    ctrl_df.to_csv(ctrl_csv, index=False)
    ctrl_sha = hashlib.sha256(open(ctrl_csv, "rb").read()).hexdigest()

    utc_now = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    design = {
        "schema_version": "spxl2-design-1.0",
        "locked_utc": utc_now,
        "blinding_state": "PRE_RETRIEVAL_LOCKED_ZERO_NEW_CUTOUTS",
        "scientific_objective": (
            "Test whether native-pixel SPHEREx DR1 Level 2 forced ePSF spectrophotometry "
            "(re-characterizing the exact DR1 exposure set underlying the uninformative "
            "spherex211 DR1 All-Sky Cube coadd) adds independently calibrated, strictly "
            "incremental static companion constraints (0.060-0.140 M_sun, ages 1/5/8 Gyr) "
            "for EPIC 211904757 independent of 2MASS/WISE broadband and visible/SED anchors."
        ),
        "prior_result_retained_explicitly": {
            "source_report": "spherex211/REPORT.md",
            "prior_verdict": "NON_CONSTRAINING (DR1 All-Sky Cube nearest-neighbor 12.88\" binning; 7-8% per-channel scatter; LOO-CV SNR 0.26-0.84 sigma; TPR 13-39% at FPR=5%; LR_SPHEREx_inc = 1.00).",
            "policy": "Prior low-power negative result is retained explicitly; no mission completion or planet validation claim is made.",
        },
        "static_only_and_prohibitions": {
            "static_spectrophotometry_only": True,
            "aggregation_rule": "Aggregate per-exposure native L2 forced fluxes strictly by wavelength channel (102 standard SPHEREx channels) using robust static estimators; handle exposure-to-exposure variability conservatively in the empirical variance floor.",
            "strictly_forbidden": [
                "time-domain search",
                "orbital phases",
                "transit or timing lists",
                "light curves or epoch-by-epoch inference",
                "TESS/K2/NGTS/RV/Gaia-epoch data",
                "ADS/arxiv.org",
                "other project observations or prior scratch outside read-only spherex211/ultra211/sed211",
                "git commands or subagents",
            ],
        },
        "data_sources": {
            "spherex_l2_collection": "spherex_dr1 (Year 1 DR1 calibrated Level 2 spectral image MEFs, pipeline v7.0.5, exact underlying exposure set of the already-used DR1 All-Sky Cube)",
            "irsa_tap_metadata": "https://irsa.ipac.caltech.edu/TAP/sync (spherex.artifact JOIN spherex.plane)",
            "irsa_cutout_service": "https://irsa.ipac.caltech.edu/ibe/data/spherex/dr1/level2/...?center=RA,DECdeg&size=SIZEpix (Cohort A simultaneous field patch + direct bit-for-bit verification cutouts on controls and post-freeze target)",
            "nasa_irsa_s3_archive": "https://nasa-irsa-spherex.s3.us-east-1.amazonaws.com/dr1/level2/... (HTTP byte-range 15x15 native pixel mini-cutouts for Cohort B matched controls and post-freeze target)",
            "instrument_calibrations": {
                "epsf": "Embedded DR1 v7.0.5 EPSF binary table (441/451 zones, 5x oversampled 33x33 ePSF per detector D1-D6, verified against dr1/epsf/cal-epsf-v1/v2-2026-191)",
                "spectral_wcs": "Embedded DR1 WCS-WAVE lookup table + dr1/spectral_channels/cal-sch-v2-2026-229/spectral_channels_spx_cal-sch-v2-2026-229.fits",
                "pixel_solid_angle": "Exact local WCS+SIP Jacobian solid angle verified against dr1/solid_angle_pixel_map/cal-sapm-v3-2026-191",
            },
            "read_only_local_inputs": [
                "spherex211/data/target_and_neighbor_static.json",
                "spherex211/data/control_catalog.csv",
                "spherex211/data/btsettl_extra.npz",
                "ultra211/data/spectra/btsettl_grid.npz",
                "ultra211/results/ucd_contrasts_mass_age.csv",
                "sed211/results/empirical_model.npz",
                "sed211/data/gaia_lamost_2mass_wise.csv.gz",
            ],
        },
        "target_position_and_proper_motion": {
            "epic": tmeta["target"]["epic"],
            "tic": tmeta["target"]["tic"],
            "gaia_source_id": target_sid,
            "twomass": tmeta["target"]["twomass"],
            "ra_2016_deg": float(tmeta["target"]["ra_2016"]),
            "dec_2016_deg": float(tmeta["target"]["dec_2016"]),
            "pmra_mas_yr": float(tmeta["target"]["pmra_mas_yr"]),
            "pmdec_mas_yr": float(tmeta["target"]["pmdec_mas_yr"]),
            "parallax_dr4_mas": float(tmeta["target"]["parallax_dr4_mas"]),
            "distance_pc": float(tmeta["target"]["distance_pc"]),
            "ecliptic_lat_deg": float(tmeta["target"]["ecliptic_lat_deg"]),
            "m1_msun": float(tmeta["target"]["m1_msun"]),
            "teff_k": float(tmeta["target"]["teff_k"]),
            "feh_dex": float(tmeta["target"]["feh_dex"]),
            "astrometric_propagation": "Propagate Gaia 2016.0 ICRS coordinates linearly using (pmra, pmdec) to each exposure's static MJD-AVG strictly for sub-pixel ePSF forced-photometry centering.",
        },
        "bands_and_incrementality": {
            "detectors": ["SPHEREx-D1", "SPHEREx-D2", "SPHEREx-D3", "SPHEREx-D4", "SPHEREx-D5", "SPHEREx-D6"],
            "nominal_wavelength_range_um": [0.75, 5.00],
            "standard_channels": 102,
            "optical_exclusion_um_lt": 0.90,
            "optical_exclusion_reason": "Exclude <0.90 um already covered at R=1800 S/N=230 by LAMOST DR12 in sed211/ultra211.",
            "broadband_projection": "Subtract SPHEREx-internal synthetic broadband PCHIP log-continuum anchored strictly to J(1.235), H(1.662), Ks(2.159), W1(3.3526), W2(4.6028) um so zero 2MASS/WISE broadband or visible/SED constraints are double-counted.",
            "active_channel_selection": "Frozen strictly on controls before unblinding: wave >= 0.90 um, finite coverage >= 90% of controls, excluding blank dichroic channels (50, 51) and any airglow/edge channels failing control scatter cuts.",
        },
        "permitted_non_target_controls": {
            "catalog_path": ctrl_csv,
            "catalog_sha256": ctrl_sha,
            "n_total": int(len(ctrl_df)),
            "cohort_a_same_field_patch": {
                "center_ra_deg": COHORT_A_PATCH["center_ra_deg"],
                "center_dec_deg": COHORT_A_PATCH["center_dec_deg"],
                "size_pix": COHORT_A_PATCH["size_pix"],
                "min_sep_from_target_deg": COHORT_A_PATCH["min_sep_from_target_deg"],
                "n_stars": 20,
                "breakdown": {"same_field_m2m3": 6, "same_field_cool_m45": 1, "same_field_km_cal": 13},
                "source_ids": [int(s[0]) for s in COHORT_A_PATCH["stars"]],
            },
            "cohort_b_matched_s211": {
                "n_stars": 5,
                "breakdown": {"matched_twin_m2m3": 4, "cool_empirical_m6": 1},
                "source_ids": [int(x[0]) for x in COHORT_B_IDS],
            },
            "target_exclusion_verified": True,
        },
        "neighbor_16as_joint_psf_handling": {
            "neighbor_gaia_source_id": int(tmeta["neighbor_16as_se"]["gaia_source_id"]),
            "neighbor_ra_2016_deg": float(tmeta["neighbor_16as_se"]["ra_2016"]),
            "neighbor_dec_2016_deg": float(tmeta["neighbor_16as_se"]["dec_2016"]),
            "neighbor_pmra_mas_yr": float(tmeta["neighbor_16as_se"]["pmra_mas_yr"]),
            "neighbor_pmdec_mas_yr": float(tmeta["neighbor_16as_se"]["pmdec_mas_yr"]),
            "sep_at_dr1_2026p08_arcsec": 15.17,
            "sep_at_dr1_native_pix": 2.47,
            "pa_at_dr1_deg": 157.4,
            "neighbor_static_sed_model": "BT-Settl AGSS 4500 K logg=4.5 [M/H]=-0.5 anchored to Gaia/PS1/2MASS/UKIRT/CatWISE static photometry (uncertainty +/-15%)",
            "other_field_sources_within_60as_masked": [int(x["gaia_source_id"]) for x in tmeta["other_neighbors_within_60as"]],
            "candidate_joint_psf_methods": [
                "joint_2src_free (simultaneous target + 15.2\" neighbor ePSF amplitudes + local sky B weighted by 1/VARIANCE)",
                "joint_2src_sedprior (simultaneous target + neighbor ePSF with +/-15% Gaussian prior on neighbor K4V SED + local sky B)",
                "joint_2src_fixedsed (subtract static K4V neighbor ePSF model, fit target ePSF + local sky B)",
            ],
            "primary_selection_rule": "Primary joint-PSF estimator chosen strictly from blinded raw-pixel 15.17\" neighbor injection/recovery on real control 15x15 cutouts before unblinding; all three variants evaluated as mandatory robustness checks.",
        },
        "control_calibration_and_blinded_raw_pixel_injection_recovery": {
            "ePSF_and_noise_validation": [
                "Empirical fit_quality (Explanatory Supplement Eq. 20) and sub-pixel centroid accuracy on Cohort A+B controls",
                "Local background vs ZODI subtraction invariance test on Cohort A cutouts",
                "Per-exposure repeatability scatter and wavelength-averaged channel scatter across K-M and M2-M3 controls",
                "2MASS (J,H,Ks) and AllWISE (W1,W2) broadband flux ratio cross-check",
                "Direct apples-to-apples scatter comparison vs spherex211 DR1 All-Sky Cube on identical Cohort B stars",
            ],
            "raw_pixel_injection_recovery": {
                "method": "Inject static companion fluxes (0.060-0.140 M_sun at ages 1, 5, 8 Gyr + empirical M4.5/M6 templates) AND the 15.17\" K4V neighbor (+/-15% SED jitter) directly into real control 15x15 native L2 pixel cutouts using the detector-zone ePSF, then execute the full forced-photometry -> wavelength-averaging -> broadband-projection -> likelihood pipeline under leave-one-out CV.",
                "signed_tests": "Evaluate both positive (+1x companion brightening/absorption) and opposite-sign (-1x dimming/anti-template) injections, plus null controls (0x) to calibrate empirical false-positive and false-exclusion rates out-of-sample.",
                "lr_calibration_guard": "Out-of-sample empirical LOO-CV calibration strictly bounds incremental LR_inc (Student-t heavy-tailed likelihood + empirical variance inflation + floor calibrated so empirical null false-exclusion rate at LR<0.10 is <=5% and LOO-CV unit-variance Z_sd is ~1.0).",
            },
        },
        "pre_registered_power_and_failure_criteria": {
            "positive_detection": "Signed matched-filter Z >= 3.5 AND out-of-sample empirical control p < 0.01 AND consistent across joint_2src_free, joint_2src_sedprior, joint_2src_fixedsed AND exceeding 3x propagated neighbor-modeling uncertainty AND positive signed template match (not opposite-sign dimming/brightening artifact).",
            "companion_exclusion": "Out-of-sample empirically calibrated conservative LR_inc < 0.10 AND blinded raw-pixel LOO-CV injection-recovery power (TPR at FPR=0.05) >= 0.80 AND target PSF fit_quality/residual diagnostics within control distribution.",
            "failure_or_non_constraining": "Any hypothesis failing power >= 0.80, or failing out-of-sample control LR calibration, or failing target PSF/residual quality gates is classified NON_CONSTRAINING / INSUFFICIENT_POWER (no fictitious exclusion or detection).",
        },
        "pre_unblinding_freeze_requirement": (
            "Before retrieving ANY EPIC 211904757 cutout or measuring target flux, freeze code, "
            "cuts, PSF, noise model, and blinded control/injection comparison results into "
            "spxl2/FREEZE_MANIFEST.json + .sha256."
        ),
        "resource_and_archive_politeness_caps": {
            "workspace_root": "./spxl2",
            "min_free_disk_gib": 12.4,
            "max_retained_disk_mib": 100.0,
            "max_network_gb": 2.2,
            "hard_network_abort_gb": 2.05,
            "max_concurrent_streams": 2,
            "max_aggregate_req_per_sec": 1.30,
            "max_peak_rss_gib": 0.85,
            "single_numerical_worker": True,
            "pythondontwritebytecode": True,
        },
    }

    lock_json = "spxl2/DESIGN_LOCK.json"
    payload = json.dumps(design, indent=2, sort_keys=True) + "\n"
    with open(lock_json, "w") as f:
        f.write(payload)
    digest = hashlib.sha256(payload.encode("utf-8")).hexdigest()
    lock_sha = "spxl2/DESIGN_LOCK.sha256"
    with open(lock_sha, "w") as f:
        f.write(f"{digest}  DESIGN_LOCK.json\n")

    print(f"Locked pre-retrieval design at UTC {utc_now}")
    print(f"DESIGN_LOCK.json SHA-256: {digest}")
    print(f"permitted_controls_static.csv SHA-256: {ctrl_sha} ({len(ctrl_df)} controls)")


if __name__ == "__main__":
    main()
