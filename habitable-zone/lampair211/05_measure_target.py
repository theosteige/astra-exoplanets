"""Step 5: Measure the 4 already-measured LAMOST DR12 spectra of EPIC 211904757 under the FROZEN design.

Verifies cryptographic integrity of lampair211/lamost_engine.py, lampair211/design_log.json,
and the 4 read-only target FITS files before measurement.
Checks BOTH DATE-OBS (as_written) and corrected UTC midpoint (bjd_tdb) timestamps.
Preserves all nulls, sub-band checks, LSF broadening, temperature/activity diagnostics,
and circular 1P/2P bounded K_obs / K1 sensitivity fits.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers
from scipy.optimize import brentq
from scipy.stats import chi2

iers.conf.auto_download = False

sys.path.insert(0, str(Path("lampair211").resolve()))
import lamost_engine as le

RES_DIR = Path("lampair211/results")
LAM_DIR = Path("external_pixels/211904757/extra/lamost")
TARGET_OBSIDS = [627806052, 714406052, 980002189, 995602189]
PLATE_TAGS = ["P1", "P2", "P3", "P4"]
SITE = EarthLocation.from_geodetic(117.58 * u.deg, 40.39 * u.deg, 960 * u.m)
RA_T, DEC_T = 130.14671082072243, 18.796492301973693
POS = SkyCoord(RA_T * u.deg, DEC_T * u.deg)


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def verify_frozen_seal():
    design_path = Path("lampair211/design_log.json")
    seal_sha = Path("lampair211/design_log.sha256").read_text().split()[0]
    actual_sha = sha256_file(design_path)
    assert actual_sha == seal_sha, f"design_log.json seal mismatch: {actual_sha} != {seal_sha}"
    design = json.loads(design_path.read_text())
    eng_sha = sha256_file(Path(design["engine_file"]))
    assert eng_sha == design["engine_sha256"], f"lamost_engine.py changed after freeze!"
    # Verify 4 target FITS files against their existing .fits.meta receipts
    target_hashes = {}
    for o in TARGET_OBSIDS:
        fp = LAM_DIR / f"{o}.fits"
        meta = json.loads((LAM_DIR / f"{o}.fits.meta").read_text())
        h = sha256_file(fp)
        assert h == meta["sha256"], f"Target FITS {o} SHA-256 mismatch!"
        target_hashes[str(o)] = h
    print(f"Verified frozen design_log.json ({actual_sha[:12]}...), lamost_engine.py ({eng_sha[:12]}...), and all 4 target FITS SHA-256 hashes.", flush=True)
    return design, target_hashes


def check_target_timestamps(specs: list[dict], lam_csv: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for i, (o, pt, sp) in enumerate(zip(TARGET_OBSIDS, PLATE_TAGS, specs)):
        h = sp["header"]
        obs = Time(h["DATE-OBS"], scale="utc", location=SITE)
        beg = Time(h["DATE-BEG"], scale="utc", location=SITE) - 8.0 * u.hour
        end = Time(h["DATE-END"], scale="utc", location=SITE) - 8.0 * u.hour
        med = beg + 0.5 * (end - beg)
        res_obs = float(h["HELIO_RV"]) + POS.radial_velocity_correction("heliocentric", obstime=obs).to_value(u.km / u.s)
        res_med = float(h["HELIO_RV"]) + POS.radial_velocity_correction("heliocentric", obstime=med).to_value(u.km / u.s)
        bjd_obs = float(obs.tdb.jd + obs.light_travel_time(POS, "barycentric").to_value(u.day))
        bjd_med = float(med.tdb.jd + med.light_travel_time(POS, "barycentric").to_value(u.day))
        suspect = bool(obs < beg or obs > end)
        chosen_bjd = bjd_med if suspect else bjd_obs
        # Cross-check against lamost_rv.csv
        assert abs(chosen_bjd - float(lam_csv.iloc[i]["bjd_tdb"])) < 1e-6
        assert abs(bjd_obs - float(lam_csv.iloc[i]["as_written"])) < 1e-6
        rows.append({
            "plate_tag": pt, "obsid": o, "planid": h["PLANID"], "lmjd": int(h["LMJD"]),
            "spid": int(h["SPID"]), "fiberid": int(h["FIBERID"]),
            "date_obs_hdr": h["DATE-OBS"], "date_beg_hdr": h["DATE-BEG"], "date_end_hdr": h["DATE-END"],
            "dates_disagree": suspect,
            "bjd_tdb_corr": chosen_bjd, "bjd_tdb_as_written": bjd_obs,
            "dt_hours_written_minus_corr": (bjd_obs - chosen_bjd) * 24.0,
            "helio_rv_hdr": float(h["HELIO_RV"]),
            "helio_res_corr_kms": res_med if suspect else res_obs,
            "helio_res_written_kms": res_obs,
            "snrg": float(h["SNRG"]), "snrr": float(h["SNRR"]), "snri": float(h["SNRI"]), "snrz": float(h["SNRZ"]),
            "seeing": float(h["SEEING"]), "temp_fp": float(h["TEMP_FP"]), "tempccdr": float(h["TEMPCCDR"]),
            "skychi2": float(h["SKYCHI2"]),
            "v_pipe_kms": float(h["Z"]) * le.C_KMS, "v_pipe_err_kms": float(h["Z_ERR"]) * le.C_KMS,
        })
    return pd.DataFrame(rows)


def fit_circular_k(y_obs: np.ndarray, cov: np.ndarray, x_phase: np.ndarray,
                   period_d: float, m1_msun: float = 0.3233, signed: bool = True) -> dict:
    """GLS fit of y = gamma + K_obs * x_phase with calibrated 4x4 covariance matrix.
    Distinguishes observed centroid semi-amplitude K_obs from true primary reflex K1 and mass M2!
    """
    cinv = np.linalg.inv(cov)
    D = np.column_stack([np.ones(len(y_obs)), x_phase])
    info = D.T @ cinv @ D
    cov_par = np.linalg.inv(info)
    par = cov_par @ (D.T @ cinv @ y_obs)
    gamma, k_hat = float(par[0]), float(par[1])
    se_k = float(np.sqrt(cov_par[1, 1]))
    res = y_obs - D @ par
    q_fit = float(res @ cinv @ res)
    # Null (K=0) chi2 (3 dof)
    ones = np.ones(len(y_obs))
    g0 = float((ones @ cinv @ y_obs) / (ones @ cinv @ ones))
    q_null = float((y_obs - g0) @ cinv @ (y_obs - g0))
    dof_fit = len(y_obs) - 2
    dof_null = len(y_obs) - 1
    # Profile 95% and 99.7% (3-sigma) upper bounds on |K_obs| (or positive K_obs for 1P)
    # Note: for a dark companion on 1P circular orbit, primary RV sign is fixed (-sin(2pi(t-t0)/P) = x_phase, K_1 > 0);
    # for 2P twin either star can be eclipsed at T0 so sign of K is unconstrained -> use |K_hat|!
    k_eff = max(0.0, k_hat) if signed else abs(k_hat)
    k_up_95 = k_eff + 1.96 * se_k
    k_up_3sig = k_eff + 3.0 * se_k

    # Convert dark-companion K1 upper bound to true companion mass M2 (ONLY valid if q_L = 0, dark secondary!)
    def k1_to_m2_msun(k_kms):
        if k_kms <= 0:
            return 0.0
        G_SI = 6.67430e-11
        MSUN = 1.98847e30
        def f(m2):
            k_pred = (2.0 * np.pi * G_SI / (86400.0 * period_d))**(1.0 / 3.0) * (m2 * MSUN) / ((m1_msun + m2) * MSUN)**(2.0 / 3.0) / 1000.0
            return k_pred - k_kms
        return float(brentq(f, 0.0, 5.0))

    return {
        "k_obs_kms": k_hat,
        "se_kms": se_k,
        "z_score": k_hat / se_k,
        "chi2_null_3dof": q_null,
        "p_null_3dof": float(chi2.sf(q_null, dof_null)),
        "chi2_fit_2dof": q_fit,
        "p_fit_2dof": float(chi2.sf(q_fit, dof_fit)),
        "delta_chi2": q_null - q_fit,
        "k_obs_up95_kms": k_up_95,
        "k_obs_up3sig_kms": k_up_3sig,
        "m2_dark_up95_msun": k1_to_m2_msun(k_up_95),
        "m2_dark_up3sig_msun": k1_to_m2_msun(k_up_3sig),
    }


def main():
    design, target_hashes = verify_frozen_seal()
    lam_csv = pd.read_csv("astra-exoplanets/habitable-zone/reports/epic211904757/external/lamost_rv.csv")

    # Load the 4 target spectra
    specs = [le.load_lamost_fits(LAM_DIR / f"{o}.fits") for o in TARGET_OBSIDS]
    df_meta = check_target_timestamps(specs, lam_csv)

    # 1. Measure frozen 6-pair unitary-FFT graph RVs across ALL bands!
    print("\n=== 1. TARGET 6-PAIR UNITARY-FFT DIFFERENTIAL RVs & TRIANGLE CLOSURES ===")
    band_graphs = {}
    for band in ["red_full", "mid_red", "far_red", "blue_arm", "tell_o2a"]:
        gr = le.graph_multiepoch_rv(specs, band=band)
        band_graphs[band] = gr
        print(f"  {band:10s}: v_raw = {[round(float(x), 2) for x in gr['dv']]} km/s | closure_rms = {gr['closure_rms']:.2f} km/s")

    # Save exact 6 pairwise measurements for transparency
    pair_records = []
    for (i, j) in sorted(band_graphs["red_full"]["pairs"].keys()):
        rec = {
            "pair": f"{PLATE_TAGS[i]}->{PLATE_TAGS[j]}",
            "obsid_1": TARGET_OBSIDS[i], "obsid_2": TARGET_OBSIDS[j],
            "same_spid": int(df_meta.iloc[i]["spid"] == df_meta.iloc[j]["spid"]),
            "same_fiber": int((df_meta.iloc[i]["spid"] == df_meta.iloc[j]["spid"]) and (df_meta.iloc[i]["fiberid"] == df_meta.iloc[j]["fiberid"])),
            "dhelio_kms": float(df_meta.iloc[j]["helio_rv_hdr"] - df_meta.iloc[i]["helio_rv_hdr"]),
            "dv_pipe_kms": float(df_meta.iloc[j]["v_pipe_kms"] - df_meta.iloc[i]["v_pipe_kms"]),
        }
        for band in ["red_full", "mid_red", "far_red", "blue_arm", "tell_o2a"]:
            pr = band_graphs[band]["pairs"][(i, j)]
            rec[f"dv_{band}"] = pr["dv"]
            rec[f"err_{band}"] = pr["err"]
        rec["dv_chrom_far_minus_mid"] = rec["dv_far_red"] - rec["dv_mid_red"]
        # Apply frozen plate zero-point correction for red_full
        zp = design["plate_rv_offsets_kms"]
        rec["zp_offset_pair"] = float(zp[PLATE_TAGS[j]] - zp[PLATE_TAGS[i]])
        rec["dv_red_anchored"] = rec["dv_red_full"] - rec["zp_offset_pair"]
        pair_records.append(rec)
    df_tpairs = pd.DataFrame(pair_records)
    df_tpairs.to_csv(RES_DIR / "target_pairwise_rvs.csv", index=False)
    print("\n  Target pairwise summary:")
    print(df_tpairs[["pair", "same_fiber", "dv_pipe_kms", "dv_red_full", "zp_offset_pair", "dv_red_anchored", "dv_chrom_far_minus_mid", "dv_blue_arm", "dv_tell_o2a", "dhelio_kms"]].round(2).to_string(index=False))

    # 2. Per-epoch independent M2 template RV, PHOENIX Ca II IRT widths (3500K, 3300K, solar Z), Na I width, indices & activity
    print("\n=== 2. TARGET PER-EPOCH RVs, LSF BROADENING, INDICES & ACTIVITY ===")
    m2_tmpl = le.EmpiricalM2TemplateRV()
    irt_3500 = le.PhoenixIRTEngine("t3500_g50_m05")
    irt_3300 = le.PhoenixIRTEngine("t3300_g50_m05")
    irt_3500_z0 = le.PhoenixIRTEngine("t3500_g50_m00")

    zp_vec = np.array([design["plate_rv_offsets_kms"][pt] for pt in PLATE_TAGS], dtype=np.float64)
    v_red_raw = band_graphs["red_full"]["dv"].copy()
    v_red_anch = v_red_raw - zp_vec
    v_red_anch -= np.mean(v_red_anch)

    ep_rows = []
    lsf_anchors = design["lsf_irt_plate_anchors"]
    for i, (o, pt, sp) in enumerate(zip(TARGET_OBSIDS, PLATE_TAGS, specs)):
        v0 = float(df_meta.iloc[i]["v_pipe_kms"])
        z0 = v0 / le.C_KMS
        trv = m2_tmpl.fit_epoch(sp, v_init=v0)
        i35 = irt_3500.fit_single_epoch(sp, v_init=v0)
        i33 = irt_3300.fit_single_epoch(sp, v_init=v0)
        iz0 = irt_3500_z0.fit_single_epoch(sp, v_init=v0)
        na = le.fit_na8189_doublet_width(sp, v_init=v0)
        act = le.measure_indices_and_activity(sp, z_est=z0)

        sp_key = f"{pt}_sp{int(df_meta.iloc[i]['spid'])}"
        plate_sig2 = float(lsf_anchors[sp_key]["sig2_med"])
        plate_sig = float(lsf_anchors[sp_key]["sig_med_kms"])
        ep_rows.append({
            **df_meta.iloc[i].to_dict(),
            "v_red_raw_kms": float(v_red_raw[i]),
            "zp_plate_kms": float(zp_vec[i]),
            "v_red_anch_kms": float(v_red_anch[i]),
            "v_mid_raw_kms": float(band_graphs["mid_red"]["dv"][i]),
            "v_far_raw_kms": float(band_graphs["far_red"]["dv"][i]),
            "v_blu_raw_kms": float(band_graphs["blue_arm"]["dv"][i]),
            "v_tmplM2_kms": float(trv["v_tmpl"]),
            "err_tmplM2_kms": float(trv["err_tmpl"]),
            "v_irt35_kms": float(i35["v_irt"]),
            "sig_irt35_kms": float(i35["sig_irt"]),
            "sig_irt35_err_kms": float(i35["sig_irt_err"]),
            "alpha_irt35": float(i35["alpha_irt"]),
            "rchi2_irt35": float(i35["rchi2_irt"]),
            "sig_irt33_kms": float(i33["sig_irt"]),
            "sig_irt35_z0_kms": float(iz0["sig_irt"]),
            "plate_sig_med_kms": plate_sig,
            "plate_sig2_med": plate_sig2,
            "sig2_irt35": float(i35["sig_irt"] ** 2),
            "sig2_irt35_anch": float(i35["sig_irt"] ** 2 - plate_sig2),
            **na, **act,
        })

    df_ep = pd.DataFrame(ep_rows)
    # Add zero-centered tmplM2 and pipeline dev for direct comparison
    df_ep["dv_tmplM2_raw"] = df_ep["v_tmplM2_kms"] - df_ep["v_tmplM2_kms"].mean()
    df_ep["dv_pipe_raw"] = df_ep["v_pipe_kms"] - df_ep["v_pipe_kms"].mean()
    df_ep.to_csv(RES_DIR / "target_epoch_measurements.csv", index=False)

    print(df_ep[["plate_tag", "obsid", "snri", "dv_pipe_raw", "v_red_raw_kms", "zp_plate_kms", "v_red_anch_kms", "dv_tmplM2_raw", "sig_irt35_kms", "plate_sig_med_kms", "sig2_irt35_anch", "sig_na"]].round(2).to_string(index=False))
    print("\n  Target spectral-type & chromospheric activity across 4 epochs:")
    print(df_ep[["plate_tag", "obsid", "tio5", "cah2", "cah3", "na8189", "ew_ha", "err_ha", "ew_ca_sum", "err_ca_sum", "snr_ca_hk"]].round(3).to_string(index=False))

    # 3. Circular 1P (26.67152436 d) and 2P (53.34304872 d) GLS amplitude sensitivity fits
    # Evaluate BOTH corrected bjd_tdb AND as-written DATE-OBS header!
    print("\n=== 3. CIRCULAR 1P & 2P BOUNDED AMPLITUDE SENSITIVITY (BOTH DATE HEADERS) ===")
    # Recompute exact phases using epic211_archive.radial for both bjd_tdb and as_written
    sys.path.insert(0, str(Path("src").resolve()))
    import epic211_archive as ea
    t_corr = df_ep["bjd_tdb_corr"].to_numpy() - 2457000.0
    t_writ = df_ep["bjd_tdb_as_written"].to_numpy() - 2457000.0
    phases = {
        ("corr", "1P"): (ea.radial(t_corr, twin=False).mean(axis=1), 26.67152436, True),
        ("corr", "2P"): (ea.radial(t_corr, twin=True).mean(axis=1), 53.34304872, False),
        ("written", "1P"): (ea.radial(t_writ, twin=False).mean(axis=1), 26.67152436, True),
        ("written", "2P"): (ea.radial(t_writ, twin=True).mean(axis=1), 53.34304872, False),
    }

    rv_series = {
        "hp_fft_anch": df_ep["v_red_anch_kms"].to_numpy(),
        "hp_fft_raw": df_ep["v_red_raw_kms"].to_numpy(),
        "tmplM2_anch": df_ep["dv_tmplM2_raw"].to_numpy() - zp_vec,
        "tmplM2_raw": df_ep["dv_tmplM2_raw"].to_numpy(),
        "pipe_Zc_raw": df_ep["dv_pipe_raw"].to_numpy(),
    }
    cov_models = {
        k: np.array(v["cov"], dtype=np.float64)
        for k, v in design["rv_covariance_models"].items()
    }

    fit_rows = []
    for rv_name, y_vec in rv_series.items():
        for cov_name, cov_mat in cov_models.items():
            for (t_mode, per_tag), (x_ph, P_d, is_signed) in phases.items():
                if rv_name != "hp_fft_anch" and t_mode == "written" and cov_name != "full4_cons":
                    continue
                res = fit_circular_k(y_vec, cov_mat, x_ph, P_d, m1_msun=0.3233, signed=is_signed)
                fit_rows.append({
                    "rv_series": rv_name, "cov_model": cov_name, "time_header": t_mode, "period_tag": per_tag,
                    "phase_min": float(x_ph.min()), "phase_max": float(x_ph.max()),
                    **res,
                })
    df_fits = pd.DataFrame(fit_rows)
    df_fits.to_csv(RES_DIR / "target_circular_k_fits.csv", index=False)

    show = df_fits[(df_fits["rv_series"].isin(["hp_fft_anch", "hp_fft_raw", "tmplM2_raw", "pipe_Zc_raw"])) & (df_fits["cov_model"].isin(["full4_nom", "full4_cons", "pairs_only_cons"]))]
    print(show[["rv_series", "cov_model", "time_header", "period_tag", "k_obs_kms", "se_kms", "z_score", "chi2_null_3dof", "p_null_3dof", "k_obs_up95_kms", "k_obs_up3sig_kms", "m2_dark_up3sig_msun"]].round(3).to_string(index=False))

    # Save target provenance & summary json
    summary = {
        "target_obsids": TARGET_OBSIDS,
        "target_fits_sha256": target_hashes,
        "design_sha256": sha256_file(Path("lampair211/design_log.json")),
        "red_full_closure_rms_kms": float(band_graphs["red_full"]["closure_rms"]),
        "red_full_closures": [{"tri": list(t), "kms": v} for t, v in band_graphs["red_full"]["closures"]],
        "v_red_raw_kms": v_red_raw.tolist(),
        "v_red_anch_kms": v_red_anch.tolist(),
        "span_red_raw_kms": float(v_red_raw.max() - v_red_raw.min()),
        "span_red_anch_kms": float(v_red_anch.max() - v_red_anch.min()),
        "dv_P1P2_anch_kms": float(df_tpairs[df_tpairs["pair"] == "P1->P2"].iloc[0]["dv_red_anchored"]),
        "dv_P3P4_anch_kms": float(df_tpairs[df_tpairs["pair"] == "P3->P4"].iloc[0]["dv_red_anchored"]),
        "sig_irt35_kms": df_ep["sig_irt35_kms"].tolist(),
        "sig2_irt35_anch": df_ep["sig2_irt35_anch"].tolist(),
        "dsig2_P1P2_raw": float(df_ep.iloc[1]["sig2_irt35"] - df_ep.iloc[0]["sig2_irt35"]),
        "dsig2_P1P2_anch": float(df_ep.iloc[1]["sig2_irt35_anch"] - df_ep.iloc[0]["sig2_irt35_anch"]),
        "dsig2_P3P4_raw": float(df_ep.iloc[3]["sig2_irt35"] - df_ep.iloc[2]["sig2_irt35"]),
        "dsig2_P3P4_anch": float(df_ep.iloc[3]["sig2_irt35_anch"] - df_ep.iloc[2]["sig2_irt35_anch"]),
    }
    (RES_DIR / "target_measurement_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("\nSaved target_measurement_summary.json, target_epoch_measurements.csv, target_pairwise_rvs.csv, target_circular_k_fits.csv.")


if __name__ == "__main__":
    main()
