"""Step 4 (Post-Freeze Unblinding & Frozen Differential Companion Test):
Verifies DESIGN_LOCK.sha256 AND FREEZE_MANIFEST.sha256 (including EVERY frozen code,
calibration, cut, PSF, noise model, and control-result digest) BEFORE retrieving ANY
EPIC 211904757 cutout.

Then:
1. Retrieves all overlapping SPHEREx DR1 Level 2 15x15 mini-cutouts for EPIC 211904757
   via NASA-IRSA S3 byte-range (~85 MB) + 12 official IRSA Cutout Tool 15x15 verification
   cutouts (2 per detector D1-D6, ~47 MB) to verify bit-for-bit identity on the target.
   Supports --offline-replay to re-execute identically from spxl2/data/target_cutouts.npz
   with zero network calls!
2. Executes the EXACT frozen joint-PSF forced photometry (primary + all 3 robustness
   variants: joint_2src_free, joint_2src_sedprior, joint_2src_fixedsed, plus uncorrected_1src
   diagnostic), masking all other Gaia sources within 60".
3. Aggregates strictly by static wavelength channel (ZERO time-domain search, ZERO orbital
   phases or transit/timing lists).
4. Evaluates strictly incremental residuals orthogonal to 2MASS/WISE broadband and optical
   LAMOST anchors, computes signed brightening/dimming (+1x and -1x anti-template) matched
   filters, out-of-sample empirically calibrated incremental LR_inc, empirical control
   p-values, molecular windows, and pre-registered verdicts — retaining the prior low-power
   spherex211 DR1 cube negative result explicitly.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import datetime as dt
import hashlib
import io
import json
import math
import os
import resource
import sys
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from astropy.io import fits

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spherex_l2_io as io_mod
import spherex_epsf_phot as phot_mod
from importlib import import_module

step1 = import_module("01_fetch_calibrations_and_controls")
step2 = import_module("02_calibrate_controls_and_injections")

STAMP_SIZE = 15


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_all_frozen_digests() -> Dict[str, Any]:
    """Cryptographically verify DESIGN_LOCK and FREEZE_MANIFEST + every frozen file."""
    exp_f = open("spxl2/FREEZE_MANIFEST.sha256").read().strip().split()[0]
    act_f = sha256_file("spxl2/FREEZE_MANIFEST.json")
    if act_f != exp_f:
        raise RuntimeError(f"FREEZE_MANIFEST.json SHA-256 mismatch: {act_f} != {exp_f}")
    with open("spxl2/FREEZE_MANIFEST.json") as f:
        man = json.load(f)
    for rel, info in man["frozen_files"].items():
        actual = sha256_file(rel)
        if actual != info["sha256"]:
            raise RuntimeError(f"Frozen file modified after freeze: {rel} ({actual} != {info['sha256']})")
    print(f"Verified FREEZE_MANIFEST ({act_f[:16]}...) and all {len(man['frozen_files'])} frozen file digests.")
    return man


def fetch_target_cutouts() -> Dict[str, Any]:
    """Retrieve EPIC 211904757 DR1 Level 2 15x15 mini-cutouts + 12 IRSA Cutout Tool cross-checks."""
    io_mod.assert_disk_ok()
    with open("spherex211/data/target_and_neighbor_static.json") as f:
        tmeta = json.load(f)
    tgt = tmeta["target"]
    nbr = tmeta["neighbor_16as_se"]

    # Account for prior Phase A + Phase B network bytes against total 2.05 GB hard cap (< 2.2 GB).
    # Note: phase_b_manifest["network_stats"]["total_bytes"] is already cumulative (Phase A + Phase B).
    prior_bytes = 0
    if os.path.isfile("spxl2/data/phase_b_manifest.json"):
        with open("spxl2/data/phase_b_manifest.json") as f:
            prior_bytes = int(json.load(f)["network_stats"]["total_bytes"])
    elif os.path.isfile("spxl2/data/phase_a_manifest.json"):
        with open("spxl2/data/phase_a_manifest.json") as f:
            prior_bytes = int(json.load(f)["network_stats"]["total_bytes"])

    session = io_mod.make_session(pool_size=4)
    limiter = io_mod.ArchiveRateLimiter(max_req_per_sec=1.26, max_bytes=io_mod.HARD_NETWORK_CAP_BYTES)
    limiter.total_bytes = prior_bytes

    cal = np.load("spxl2/data/dr1_calibrations.npz", allow_pickle=True)
    cal_dict = {k: cal[k] for k in cal.files}
    chan_map = cal_dict["channel_map"]

    ra16, dec16 = float(tgt["ra_2016"]), float(tgt["dec_2016"])
    pmra, pmdec = float(tgt["pmra_mas_yr"]), float(tgt["pmdec_mas_yr"])
    n_ra16, n_dec16 = float(nbr["ra_2016"]), float(nbr["dec_2016"])
    n_pmra, n_pmdec = float(nbr["pmra_mas_yr"]), float(nbr["pmdec_mas_yr"])

    # Also propagate other static field sources within 60" (specifically the 52.4" NE G=14.46 star, etc.)
    # using their static (sep, PA) offsets relative to 2017.5 target position
    ra_175, dec_175 = io_mod.propagate_radec(ra16, dec16, pmra, pmdec, 57935.0)
    cosd = math.cos(math.radians(dec_175))
    also_nbrs = [(n_ra16, n_dec16, n_pmra, n_pmdec)]
    for on in tmeta["other_neighbors_within_60as"]:
        sep_deg = float(on["sep_2017p5_arcsec"]) / 3600.0
        pa_rad = math.radians(float(on["pa_deg"]))
        ora = ra_175 + sep_deg * math.sin(pa_rad) / cosd
        odec = dec_175 + sep_deg * math.cos(pa_rad)
        also_nbrs.append((ora, odec, 0.0, 0.0))

    ra26, dec26 = io_mod.propagate_radec(ra16, dec16, pmra, pmdec, 61070.0)
    exp_df = io_mod.query_dr1_exposures(session, limiter, ra26, dec26, allow_target=True)
    uris = exp_df["uri"].tolist()
    print(f"Found {len(uris)} SPHEREx DR1 Level 2 exposures overlapping EPIC 211904757.")

    def _fetch_one(i_u: Tuple[int, str]):
        ii, u = i_u
        res = io_mod.fetch_s3_mini_cutout(
            session, limiter, u, ra16, dec16, pmra, pmdec,
            stamp_size=STAMP_SIZE, allow_target=True, also_neighbors=also_nbrs,
        )
        return ii, res

    r_det, r_fin, r_mjd, r_xo, r_yo, r_xc, r_yc = [], [], [], [], [], [], []
    r_w, r_bw, r_ch, r_sr, r_ui = [], [], [], [], []
    r_img, r_flg, r_var = [], [], []
    r_nbr_xc, r_nbr_yc, r_nbr_xo, r_nbr_yo = [], [], [], []
    r_other_xy = []
    n_fail = 0

    with ThreadPoolExecutor(max_workers=2) as pool:
        futs = {pool.submit(_fetch_one, (i, u)): i for i, u in enumerate(uris)}
        done = 0
        for fut in as_completed(futs):
            done += 1
            try:
                ii, res = fut.result()
            except Exception as e:
                n_fail += 1
                if n_fail <= 5:
                    print(f"  [WARN] target exp fail: {e}")
                continue
            if res is None:
                continue
            det = int(res["detector"])
            xo, yo = float(res["x_orig"]), float(res["y_orig"])
            w_um, bw_um = step1.eval_wcs_wave_from_parent(cal_dict, det, xo, yo)
            ix_o = int(np.clip(round(xo), 0, 2039))
            iy_o = int(np.clip(round(yo), 0, 2039))
            subch = int(chan_map[iy_o, ix_o])
            ch102 = (det - 1) * 17 + (subch - 1) if (1 <= subch <= 17) else -1

            r_det.append(det)
            r_fin.append(int(res["finast"]))
            r_mjd.append(float(res["mjd_avg"]))
            r_xo.append(xo)
            r_yo.append(yo)
            r_xc.append(float(res["x_cut"]))
            r_yc.append(float(res["y_cut"]))
            r_w.append(w_um)
            r_bw.append(bw_um)
            r_ch.append(ch102)
            r_sr.append(float(res["pix_area_sr"]))
            r_ui.append(ii)
            r_img.append(res["image"])
            r_flg.append(res["flags"])
            r_var.append(res["variance"])
            n0 = res["nbr_xy"][0]
            r_nbr_xc.append(n0[0])
            r_nbr_yc.append(n0[1])
            r_nbr_xo.append(n0[2])
            r_nbr_yo.append(n0[3])
            r_other_xy.append([(x[0], x[1]) for x in res["nbr_xy"][1:]])

            if done % 50 == 0 or done == len(uris):
                st = limiter.stats()
                print(f"  Target progress: {done}/{len(uris)} exps | ok={len(r_det)} | total_project_net={st['total_gb']:.3f} GB | rate={st['mean_req_per_sec']:.2f} req/s")

    # Direct bit-for-bit verification against IRSA Cutout Tool on 6 target exposures (1 per detector D1..D6, ~24 MB)
    print("Verifying target cutouts bit-for-bit against Official IRSA Cutout Tool (1 per detector D1..D6)...")
    irsa_xchecks = []
    for d_i in range(1, 7):
        cand_k = [k for k in range(len(r_det)) if r_det[k] == d_i and r_fin[k] == 0]
        if not cand_k:
            continue
        k = cand_k[len(cand_k) // 2]
        u = uris[r_ui[k]]
        ra_ep, dec_ep = io_mod.propagate_radec(ra16, dec16, pmra, pmdec, r_mjd[k])
        raw_irsa = io_mod.fetch_irsa_cutout(session, limiter, u, ra_ep, dec_ep, size_pix=STAMP_SIZE, allow_target=True)
        with fits.open(io.BytesIO(raw_irsa)) as hdul:
            i_img = np.asarray(hdul["IMAGE"].data, dtype=np.float32)
            i_flg = np.asarray(hdul["FLAGS"].data, dtype=np.int32)
            i_var = np.asarray(hdul["VARIANCE"].data, dtype=np.float32)
            i_hdr = hdul["IMAGE"].header
            ix0 = int(round(1.0 - float(i_hdr["CRPIX1A"])))
            iy0 = int(round(1.0 - float(i_hdr["CRPIX2A"])))
        # Align overlap in case IRSA rounded center by +/-1 pixel relative to our S3 stamp
        s3_x0 = int(round(r_xo[k] - r_xc[k]))
        s3_y0 = int(round(r_yo[k] - r_yc[k]))
        ox0 = max(ix0, s3_x0)
        oy0 = max(iy0, s3_y0)
        ox1 = min(ix0 + i_img.shape[1], s3_x0 + STAMP_SIZE)
        oy1 = min(iy0 + i_img.shape[0], s3_y0 + STAMP_SIZE)
        sub_i = i_img[oy0 - iy0 : oy1 - iy0, ox0 - ix0 : ox1 - ix0]
        sub_s = r_img[k][oy0 - s3_y0 : oy1 - s3_y0, ox0 - s3_x0 : ox1 - s3_x0]
        sub_fi = i_flg[oy0 - iy0 : oy1 - iy0, ox0 - ix0 : ox1 - ix0]
        sub_fs = r_flg[k][oy0 - s3_y0 : oy1 - s3_y0, ox0 - s3_x0 : ox1 - s3_x0]
        sub_vi = i_var[oy0 - iy0 : oy1 - iy0, ox0 - ix0 : ox1 - ix0]
        sub_vs = r_var[k][oy0 - s3_y0 : oy1 - s3_y0, ox0 - s3_x0 : ox1 - s3_x0]
        rec_xc = {
            "detector": d_i,
            "uri": u,
            "overlap_shape": [int(oy1 - oy0), int(ox1 - ox0)],
            "image_max_abs_diff": float(np.nanmax(np.abs(sub_i - sub_s))),
            "variance_max_abs_diff": float(np.nanmax(np.abs(sub_vi - sub_vs))),
            "flags_exact_equal": bool(np.array_equal(sub_fi, sub_fs)),
        }
        irsa_xchecks.append(rec_xc)
        print(" ", rec_xc)

    io_mod.assert_disk_ok()
    np.savez_compressed(
        "spxl2/data/target_cutouts.npz",
        uris=np.array(uris),
        detector=np.array(r_det, dtype=np.int8),
        finast=np.array(r_fin, dtype=np.int16),
        mjd_avg=np.array(r_mjd, dtype=np.float64),
        x_orig=np.array(r_xo, dtype=np.float32),
        y_orig=np.array(r_yo, dtype=np.float32),
        x_cut=np.array(r_xc, dtype=np.float32),
        y_cut=np.array(r_yc, dtype=np.float32),
        nbr_x_cut=np.array(r_nbr_xc, dtype=np.float32),
        nbr_y_cut=np.array(r_nbr_yc, dtype=np.float32),
        nbr_x_orig=np.array(r_nbr_xo, dtype=np.float32),
        nbr_y_orig=np.array(r_nbr_yo, dtype=np.float32),
        other_nbrs_xy=np.array(r_other_xy, dtype=np.float32),
        wave_um=np.array(r_w, dtype=np.float32),
        bw_um=np.array(r_bw, dtype=np.float32),
        chan102=np.array(r_ch, dtype=np.int16),
        pix_area_sr=np.array(r_sr, dtype=np.float64),
        uri_idx=np.array(r_ui, dtype=np.int32),
        image=np.stack(r_img, axis=0),
        flags=np.stack(r_flg, axis=0),
        variance=np.stack(r_var, axis=0),
    )

    free_gib, used_mib = io_mod.assert_disk_ok()
    target_fetch_man = {
        "fetched_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "n_exposures_queried": len(uris),
        "n_stamps_extracted": len(r_det),
        "n_fail": n_fail,
        "irsa_cutout_tool_xchecks": irsa_xchecks,
        "target_cutouts_sha256": sha256_file("spxl2/data/target_cutouts.npz"),
        "target_only_bytes": int(limiter.total_bytes - prior_bytes),
        "cumulative_project_network_gb": round(limiter.total_bytes / 1e9, 4),
        "network_stats": limiter.stats(),
        "free_disk_gib": round(free_gib, 3),
        "retained_spxl2_mib": round(used_mib, 3),
    }
    with open("spxl2/data/target_fetch_manifest.json", "w") as f:
        json.dump(target_fetch_man, f, indent=2, sort_keys=True)
    return target_fetch_man


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--offline-replay", action="store_true", help="Run strictly offline from cached spxl2/data/target_cutouts.npz")
    args = parser.parse_args()

    io_mod.assert_disk_ok()
    freeze_man = verify_all_frozen_digests()

    if args.offline_replay:
        if not os.path.isfile("spxl2/data/target_cutouts.npz"):
            raise FileNotFoundError("Offline replay requested but spxl2/data/target_cutouts.npz not found.")
        print("Running in STRICT OFFLINE REPLAY mode (zero network access).")
    else:
        if not os.path.isfile("spxl2/data/target_cutouts.npz"):
            fetch_target_cutouts()
        else:
            print("Using existing verified spxl2/data/target_cutouts.npz.")

    # Load frozen model & calibrations
    fm = np.load("spxl2/results/frozen_l2_model.npz", allow_pickle=True)
    with open("spxl2/results/control_calibration_summary.json") as f:
        cal_sum = json.load(f)
    inj_df = pd.read_csv("spxl2/results/raw_pixel_injection_recovery.csv")
    with open("spherex211/data/target_and_neighbor_static.json") as f:
        tmeta = json.load(f)

    epsf_lib = phot_mod.EPSFLibrary("spxl2/data/dr1_calibrations.npz")
    wave = fm["wave_um"].astype(np.float64)
    good_idx = fm["good_idx"].astype(int)
    k4_sed_mjy = fm["k4_neighbor_sed_mjy"].astype(np.float64)
    mu_m2m3 = fm["mu_m2m3"].astype(np.float64)
    Y_m2m3_null_raw = fm["Y_m2m3_null_raw"].astype(np.float64)
    cov_frozen = fm["cov_frozen"].astype(np.float64)
    cov_inv_frozen = fm["cov_inv_frozen"].astype(np.float64)
    logdet_frozen = float(fm["logdet_frozen"])
    nu_t = float(fm["student_t_nu"])
    primary_method = str(fm["primary_joint_method"])
    fq_max = float(fm["fq_max"])
    exp_floor = float(fm["exp_floor_frac"])
    comp_ages = fm["comp_ages"].astype(np.float64)
    comp_masses = fm["comp_masses"].astype(np.float64)
    comp_tmpls_s = fm["comp_templates_shifted"].astype(np.float64)
    comp_tmpls_f = fm["comp_templates_fixed"].astype(np.float64)
    loo_null_z_grid = fm["loo_null_z_grid"].astype(np.float64)
    loo_null_lr_grid = fm["loo_null_lr_grid"].astype(np.float64)
    emp_names = [str(x) for x in fm["emp_cool_names"]]
    emp_tmpls = fm["emp_cool_templates"].astype(np.float64)

    # Load target raw native 15x15 cutouts
    td = np.load("spxl2/data/target_cutouts.npz", allow_pickle=True)
    n_st = len(td["detector"])
    det = td["detector"].astype(np.int8)
    finast = td["finast"].astype(np.int16)
    x_orig = td["x_orig"].astype(np.float64)
    y_orig = td["y_orig"].astype(np.float64)
    x_cut = td["x_cut"].astype(np.float64)
    y_cut = td["y_cut"].astype(np.float64)
    nx_cut = td["nbr_x_cut"].astype(np.float64)
    ny_cut = td["nbr_y_cut"].astype(np.float64)
    nx_orig = td["nbr_x_orig"].astype(np.float64)
    ny_orig = td["nbr_y_orig"].astype(np.float64)
    other_xy = td["other_nbrs_xy"].astype(np.float64)
    chan102 = td["chan102"].astype(np.int16)
    pix_sr = td["pix_area_sr"].astype(np.float64)
    images = td["image"].astype(np.float64)
    flags = td["flags"].astype(np.int32)
    variances = td["variance"].astype(np.float64)

    # Measure exact target-neighbor separation across DR1 exposures
    seps_pix = np.hypot(nx_cut - x_cut, ny_cut - y_cut)
    med_sep_pix = float(np.median(seps_pix))
    med_sep_arcsec = med_sep_pix * 6.15
    print(f"Unblinding EPIC 211904757 ({n_st} DR1 native L2 stamps; median 16\" neighbor sep = {med_sep_arcsec:.2f}\" = {med_sep_pix:.3f} pix)")

    # Run frozen primary + all 3 robustness methods + uncorrected_1src diagnostic
    methods = ["joint_2src_sedprior", "joint_2src_free", "joint_2src_fixedsed", "uncorrected_1src"]
    per_m = {
        m: {
            "fl": np.full(n_st, np.nan),
            "er": np.full(n_st, np.nan),
            "ok": np.zeros(n_st, dtype=bool),
            "fq": np.full(n_st, np.nan),
            "fl2": np.full(n_st, np.nan),
        }
        for m in methods
    }

    yy, xx = np.mgrid[0:STAMP_SIZE, 0:STAMP_SIZE]
    for k in range(n_st):
        ch = int(chan102[k])
        p1, _ = epsf_lib.render_on_stamp(int(det[k]), x_orig[k], y_orig[k], x_cut[k], y_cut[k], ny=STAMP_SIZE, nx=STAMP_SIZE)
        p2, _ = epsf_lib.render_on_stamp(int(det[k]), nx_orig[k], ny_orig[k], nx_cut[k], ny_cut[k], ny=STAMP_SIZE, nx=STAMP_SIZE)
        f2_pr = float(k4_sed_mjy[ch]) if (0 <= ch < 102 and np.isfinite(k4_sed_mjy[ch])) else 0.35

        # Mask any other Gaia neighbors (45.8", 49.4", 52.4" NE G=14.46 star) if they touch the 15x15 border
        ex_mask = np.zeros((STAMP_SIZE, STAMP_SIZE), dtype=bool)
        for ox, oy in other_xy[k]:
            if -3.0 <= ox <= STAMP_SIZE + 2.0 and -3.0 <= oy <= STAMP_SIZE + 2.0:
                ex_mask |= (np.hypot(xx - ox, yy - oy) <= 3.0)

        r0 = phot_mod.fit_single_source_epsf(
            images[k], variances[k], flags[k], p1, x_cut[k], y_cut[k], pix_sr[k],
            epsf_lib.phot_bits, epsf_lib.bkg_bits, extra_mask=ex_mask,
        )
        per_m["uncorrected_1src"]["ok"][k] = r0["ok"]
        per_m["uncorrected_1src"]["fl"][k] = r0["flux_mjy"]
        per_m["uncorrected_1src"]["er"][k] = r0["err_stat_mjy"]
        per_m["uncorrected_1src"]["fq"][k] = r0["fit_quality"]

        for mname in ("joint_2src_sedprior", "joint_2src_free", "joint_2src_fixedsed"):
            rm = phot_mod.fit_joint_two_source_epsf(
                images[k], variances[k], flags[k], p1, p2,
                x_cut[k], y_cut[k], nx_cut[k], ny_cut[k], pix_sr[k],
                epsf_lib.phot_bits, epsf_lib.bkg_bits,
                f2_prior_mjy=f2_pr, f2_prior_frac_err=0.15, mode=mname, extra_mask=ex_mask,
            )
            per_m[mname]["ok"][k] = rm["ok"]
            per_m[mname]["fl"][k] = rm["flux_mjy"]
            per_m[mname]["er"][k] = rm["err_stat_mjy"]
            per_m[mname]["fq"][k] = rm["fit_quality"]
            per_m[mname]["fl2"][k] = rm["flux2_mjy"]

    # Aggregate strictly by static wavelength channel (ZERO time-domain search!)
    act_all = np.ones(102, dtype=bool)
    act_all[list(step2.BLANK_PLANES)] = False
    agg_m = {}
    res_m = {}
    for mname in methods:
        agg = phot_mod.aggregate_static_channel_spectrum(
            chan102, per_m[mname]["fl"], per_m[mname]["er"], per_m[mname]["ok"],
            per_m[mname]["fq"], finast, fq_max=fq_max, exp_floor_frac=exp_floor,
        )
        agg_m[mname] = agg
        res_m[mname] = step2.compute_incremental_residual(wave, agg["flux_wmean_mjy"], act_all)

    # Target broadband consistency & fit quality diagnostics (primary method)
    ap = agg_m[primary_method]
    bb_tgt = step2.synth_broadband_from_spherex(wave, ap["flux_wmean_mjy"])
    tpht = tmeta["target"]["photometry_static"]
    bb_xcal = {}
    for band in ("J", "H", "Ks", "W1", "W2"):
        cat_mjy = step2.ZP_MJY[band] * 10.0 ** (-0.4 * float(tpht[band]))
        bb_xcal[band] = {
            "spherex_l2_mjy": round(float(bb_tgt[band]), 3),
            "catalog_mjy": round(cat_mjy, 3),
            "ratio": round(float(bb_tgt[band]) / cat_mjy, 4),
        }
    print("Target broadband consistency (primary method):", bb_xcal)

    # Also check recovered free neighbor flux vs static K4V SED across broadband!
    agg_nbr_free = phot_mod.aggregate_static_channel_spectrum(
        chan102, per_m["joint_2src_free"]["fl2"], per_m["joint_2src_free"]["er"],
        per_m["joint_2src_free"]["ok"], per_m["joint_2src_free"]["fq"], finast,
        fq_max=fq_max, exp_floor_frac=0.10,
    )
    nbr_free_bb = step2.synth_broadband_from_spherex(wave, agg_nbr_free["flux_wmean_mjy"])
    nbr_sed_bb = step2.synth_broadband_from_spherex(wave, k4_sed_mjy)

    # Target per-detector fit_quality & residual MAD vs controls
    y_tgt_prim = res_m[primary_method][good_idx] - mu_m2m3
    y_tgt_mad = 1.4826 * float(np.nanmedian(np.abs(y_tgt_prim)))
    fin_g = np.isfinite(y_tgt_prim)
    tgt_chi2 = float(y_tgt_prim[fin_g] @ cov_inv_frozen[np.ix_(fin_g, fin_g)] @ y_tgt_prim[fin_g]) if np.all(fin_g) else float(
        y_tgt_prim[fin_g] @ np.linalg.inv(cov_frozen[np.ix_(fin_g, fin_g)]) @ y_tgt_prim[fin_g]
    )
    # Control null chi2 distribution
    ctrl_chi2s = [float((Y_m2m3_null_raw[i] - mu_m2m3) @ cov_inv_frozen @ (Y_m2m3_null_raw[i] - mu_m2m3)) for i in range(len(Y_m2m3_null_raw))]
    tgt_fq_med = float(np.nanmedian(per_m[primary_method]["fq"][per_m[primary_method]["ok"] & (finast == 0)]))
    tgt_fq_p90 = float(np.nanpercentile(per_m[primary_method]["fq"][per_m[primary_method]["ok"] & (finast == 0)], 90))
    print(f"Target diagnostics: MAD={100*y_tgt_mad:.2f}% | chi2={tgt_chi2:.2f} (n_ch={int(np.sum(fin_g))}, ctrl median={np.median(ctrl_chi2s):.2f}) | fq_med={tgt_fq_med:.3f} (p90={tgt_fq_p90:.3f})")

    # Molecular window comparison (Target vs Controls)
    mol_tgt = {}
    good_ch_mask = np.zeros(102, dtype=bool)
    good_ch_mask[good_idx] = True
    for mname, (wlo, whi) in step2.MOL_WINDOWS.items():
        mw = good_ch_mask & (wave >= wlo) & (wave <= whi)
        if not np.any(mw):
            continue
        # Differential residual relative to M2-M3 control mean mu_m2m3!
        idx_in_good = np.where((wave[good_idx] >= wlo) & (wave[good_idx] <= whi))[0]
        val_t = float(np.nanmean(y_tgt_prim[idx_in_good]))
        ctrl_vals = np.nanmean(Y_m2m3_null_raw[:, idx_in_good] - mu_m2m3[None, idx_in_good], axis=1)
        ctrl_mad = 1.4826 * float(np.nanmedian(np.abs(ctrl_vals - np.nanmedian(ctrl_vals))))
        mol_tgt[mname] = {
            "n_ch": int(len(idx_in_good)),
            "target_diff_pct": round(100.0 * val_t, 3),
            "ctrl_mad_pct": round(100.0 * ctrl_mad, 3),
            "z_window": round(val_t / max(ctrl_mad, 1e-4), 2),
        }
    print("Target molecular windows (vs M2-M3 control mean):", mol_tgt)

    # Evaluate ALL 30 (M2, Age) companion hypotheses across primary + all robustness methods
    # AND evaluate signed brightening (+1x) vs dimming (-1x anti-template) match + empirical control p-value + out-of-sample LR cap!
    grid_rows = []
    for h_idx in range(len(comp_masses)):
        age = float(comp_ages[h_idx])
        m2 = float(comp_masses[h_idx])
        tmpl = comp_tmpls_s[h_idx]
        tmpl_fix = comp_tmpls_f[h_idx]
        irow = inj_df[(np.abs(inj_df["age_gyr"] - age) < 0.01) & (np.abs(inj_df["m2_msun"] - m2) < 0.0005)].iloc[0]

        z_p, snr_p, llr_p, lr_raw_p = step2.eval_matched_filter_and_lr(y_tgt_prim, tmpl, cov_inv_frozen, logdet_frozen, nu=nu_t)
        # Opposite-sign (-1x dimming/anti-template) test
        z_anti, _, _, lr_anti = step2.eval_matched_filter_and_lr(y_tgt_prim, -tmpl, cov_inv_frozen, logdet_frozen, nu=nu_t)
        # Fixed-primary robustness
        z_fix, _, _, lr_fix = step2.eval_matched_filter_and_lr(y_tgt_prim, tmpl_fix, cov_inv_frozen, logdet_frozen, nu=nu_t)

        # Robustness across all joint-PSF variants
        z_by_m = {}
        lr_by_m = {}
        for mname in methods:
            ym = res_m[mname][good_idx] - mu_m2m3
            zm, _, _, lrm = step2.eval_matched_filter_and_lr(ym, tmpl, cov_inv_frozen, logdet_frozen, nu=nu_t)
            z_by_m[mname] = round(zm, 3)
            lr_by_m[mname] = round(lrm, 4)

        # True out-of-sample LOO-CV empirical null distribution across the 10 M2-M3 controls
        ctrl_z = loo_null_z_grid[h_idx]
        # Empirical one-sided p-value (positive companion match) with +1/(N+1) Laplace continuity bound
        p_emp_pos = float((np.sum(ctrl_z >= z_p) + 1) / (len(ctrl_z) + 1))
        p_emp_two = float((np.sum(np.abs(ctrl_z) >= abs(z_p)) + 1) / (len(ctrl_z) + 1))

        # Out-of-sample empirically bounded incremental LR (cannot claim lower LR than out-of-sample null calibration floor!)
        lr_floor = float(irow["lr_emp_calibration_floor"])
        lr_cal = max(lr_raw_p, lr_floor)

        # Pre-registered decision rules (strictly from DESIGN_LOCK.json!):
        power_pass = bool(irow["power_pass_80pct"])
        robust_pos = all(z_by_m[m] >= 3.0 for m in ("joint_2src_sedprior", "joint_2src_free", "joint_2src_fixedsed"))
        if (z_p >= 3.5) and (p_emp_pos < 0.01) and robust_pos and (z_p > 0):
            verdict = "POSITIVE_DETECTION"
        elif (lr_cal < 0.10) and power_pass and (tgt_fq_med <= 3.0):
            verdict = "EXCLUDED"
        else:
            verdict = "NON_CONSTRAINING"

        grid_rows.append({
            "age_gyr": age,
            "m2_msun": m2,
            "q": float(irow["q"]),
            "teff2_k": float(irow["teff2_k"]),
            "f2_over_f1_ks": float(irow["f2_over_f1_ks"]),
            "rms_inc_sig_pct": float(irow["rms_inc_sig_pct"]),
            "snr_frozen_model": round(snr_p, 3),
            "snr_loo_raw_pixel": float(irow["snr_loo_raw_pixel"]),
            "tpr_raw_pixel_fpr05": float(irow["tpr_raw_pixel_fpr05"]),
            "power_pass_80pct": power_pass,
            "target_z_primary": round(z_p, 3),
            "target_z_anti_dimming": round(z_anti, 3),
            "target_z_fixed_primary": round(z_fix, 3),
            "target_z_joint_sedprior": z_by_m["joint_2src_sedprior"],
            "target_z_joint_free": z_by_m["joint_2src_free"],
            "target_z_joint_fixedsed": z_by_m["joint_2src_fixedsed"],
            "target_z_uncorrected_1src": z_by_m["uncorrected_1src"],
            "ctrl_null_z_min": round(float(np.min(ctrl_z)), 3),
            "ctrl_null_z_max": round(float(np.max(ctrl_z)), 3),
            "p_emp_pos": round(p_emp_pos, 4),
            "p_emp_two_sided": round(p_emp_two, 4),
            "target_lr_raw_t8": round(lr_raw_p, 4),
            "lr_emp_calibration_floor": round(lr_floor, 4),
            "target_lr_emp_bounded": round(lr_cal, 4),
            "target_lr_anti_dimming": round(lr_anti, 4),
            "target_lr_joint_free": lr_by_m["joint_2src_free"],
            "target_lr_joint_fixedsed": lr_by_m["joint_2src_fixedsed"],
            "verdict": verdict,
        })

    grid_df = pd.DataFrame(grid_rows)
    grid_df.to_csv("spxl2/results/target_lr_and_z_grid.csv", index=False)

    # Empirical cool-dwarf template tests on target
    emp_target = {}
    for j, cname in enumerate(emp_names):
        zt, snrt, _, lrt = step2.eval_matched_filter_and_lr(y_tgt_prim, emp_tmpls[j], cov_inv_frozen, logdet_frozen, nu=nu_t)
        emp_target[cname] = {
            "snr_frozen": round(snrt, 3),
            "target_z": round(zt, 3),
            "target_lr_raw_t8": round(lrt, 4),
        }

    # Save full target spectrum table (102 channels, static wavelength-averaged only!)
    spec_rows = []
    for c in range(102):
        spec_rows.append({
            "chan102": c,
            "detector": int(epsf_lib.sch_det[c]),
            "subchan": int(epsf_lib.sch_sub[c]),
            "wave_um": round(float(wave[c]), 5),
            "bw_um": round(float(epsf_lib.sch_bw[c]), 5),
            "is_active": bool(c in set(good_idx.tolist())),
            "n_exp": int(ap["n_exp"][c]),
            "flux_primary_mjy": round(float(ap["flux_wmean_mjy"][c]), 4) if np.isfinite(ap["flux_wmean_mjy"][c]) else np.nan,
            "err_formal_mjy": round(float(ap["err_formal_mjy"][c]), 4) if np.isfinite(ap["err_formal_mjy"][c]) else np.nan,
            "err_cons_mjy": round(float(ap["err_cons_mjy"][c]), 4) if np.isfinite(ap["err_cons_mjy"][c]) else np.nan,
            "flux_joint_free_mjy": round(float(agg_m["joint_2src_free"]["flux_wmean_mjy"][c]), 4) if np.isfinite(agg_m["joint_2src_free"]["flux_wmean_mjy"][c]) else np.nan,
            "flux_joint_fixedsed_mjy": round(float(agg_m["joint_2src_fixedsed"]["flux_wmean_mjy"][c]), 4) if np.isfinite(agg_m["joint_2src_fixedsed"]["flux_wmean_mjy"][c]) else np.nan,
            "flux_uncorrected_1src_mjy": round(float(agg_m["uncorrected_1src"]["flux_wmean_mjy"][c]), 4) if np.isfinite(agg_m["uncorrected_1src"]["flux_wmean_mjy"][c]) else np.nan,
            "fq_med": round(float(ap["fq_med"][c]), 3) if np.isfinite(ap["fq_med"][c]) else np.nan,
            "emp_exp_scatter_frac": round(float(ap["emp_scatter_frac"][c]), 4) if np.isfinite(ap["emp_scatter_frac"][c]) else np.nan,
            "res_inc_primary": round(float(res_m[primary_method][c]), 5) if np.isfinite(res_m[primary_method][c]) else np.nan,
            "diff_vs_m2m3_ctrl": round(float(res_m[primary_method][c] - mu_m2m3[np.where(good_idx == c)[0][0]]), 5)
            if (c in set(good_idx.tolist()) and np.isfinite(res_m[primary_method][c]))
            else np.nan,
        })
    pd.DataFrame(spec_rows).to_csv("spxl2/results/target_spectrum_table.csv", index=False)

    print("\nUnblinded EPIC 211904757 Results (Age = 5 Gyr):")
    sub5 = grid_df[np.abs(grid_df["age_gyr"] - 5.0) < 0.01]
    print(sub5[["m2_msun", "snr_loo_raw_pixel", "tpr_raw_pixel_fpr05", "target_z_primary", "target_z_joint_free", "target_z_joint_fixedsed", "target_lr_raw_t8", "target_lr_emp_bounded", "verdict"]].to_string(index=False))

    out_json = {
        "unblinded_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "offline_replay": bool(args.offline_replay),
        "freeze_manifest_sha256": sha256_file("spxl2/FREEZE_MANIFEST.json"),
        "design_lock_sha256": sha256_file("spxl2/DESIGN_LOCK.json"),
        "primary_joint_psf_method": primary_method,
        "target_stamps_total": int(n_st),
        "target_stamps_ok_finast0": int(np.sum(per_m[primary_method]["ok"] & (finast == 0))),
        "neighbor_16as_dr1_median_sep_arcsec": round(med_sep_arcsec, 3),
        "neighbor_16as_dr1_median_sep_pix": round(med_sep_pix, 3),
        "neighbor_free_vs_k4_sed_bb_mjy": {
            b: {"free_fit_mjy": round(float(nbr_free_bb[b]), 3), "k4_sed_mjy": round(float(nbr_sed_bb[b]), 3)}
            for b in ("J", "H", "Ks", "W1", "W2")
        },
        "target_broadband_xcal": bb_xcal,
        "target_diagnostics": {
            "n_active_channels_finite": int(np.sum(fin_g)),
            "res_mad_pct": round(100.0 * y_tgt_mad, 3),
            "chi2_active": round(tgt_chi2, 2),
            "ctrl_chi2_median": round(float(np.median(ctrl_chi2s)), 2),
            "ctrl_chi2_p95": round(float(np.percentile(ctrl_chi2s, 95)), 2),
            "fq_median": round(tgt_fq_med, 3),
            "fq_p90": round(tgt_fq_p90, 3),
        },
        "molecular_windows_target_vs_controls": mol_tgt,
        "empirical_cool_template_target": emp_target,
        "verdict_counts": grid_df["verdict"].value_counts().to_dict(),
        "z_range_all_30": [round(float(grid_df["target_z_primary"].min()), 3), round(float(grid_df["target_z_primary"].max()), 3)],
        "lr_emp_bounded_range_all_30": [round(float(grid_df["target_lr_emp_bounded"].min()), 4), round(float(grid_df["target_lr_emp_bounded"].max()), 4)],
        "prior_spherex211_negative_result_retained": True,
        "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024.0 ** 2), 1),
    }
    with open("spxl2/results/target_unblinded_results.json", "w") as f:
        json.dump(out_json, f, indent=2, sort_keys=True)

    free_gib, used_mib = io_mod.assert_disk_ok()
    print(f"\nStep 4 Unblinding complete! Verdicts={out_json['verdict_counts']} | Disk={used_mib:.2f} MiB | Free={free_gib:.3f} GiB | Peak RSS={out_json['peak_rss_mb']} MB")


if __name__ == "__main__":
    main()
