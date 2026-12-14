"""Step 1 (Control-Only Retrieval): Fetch official SPHEREx DR1 calibrations and
native Level 2 15x15 pixel cutouts for all 25 permitted non-target controls
(Cohort A: 20 simultaneous same-footprint field stars via IRSA Cutout Tool;
Cohort B: 5 matched low-ecliptic-latitude twins + cool M6 dwarf via NASA-IRSA S3
HTTP byte-range mini-cutouts).

STRICT BLINDING: Zero access to EPIC 211904757 or any coordinate within 0.40 deg.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import datetime as dt
import hashlib
import io
import json
import os
import resource
import sys
import time
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spherex_l2_io as io_mod

STAMP_SIZE = 15
PATCH_RA = 129.566
PATCH_DEC = 19.350
PATCH_SIZE_PIX = 360

SPECTRAL_CHANNELS_S3 = (
    "https://nasa-irsa-spherex.s3.us-east-1.amazonaws.com/"
    "dr1/spectral_channels/cal-sch-v2-2026-229/spectral_channels_spx_cal-sch-v2-2026-229.fits"
)
SOLID_ANGLE_D2_S3 = (
    "https://nasa-irsa-spherex.s3.us-east-1.amazonaws.com/"
    "dr1/solid_angle_pixel_map/cal-sapm-v3-2026-191/2/solid_angle_pixel_map_D2_spx_cal-sapm-v3-2026-191.fits"
)

# Reserve >= 0.32 GB for post-freeze Target EPIC 211904757 retrieval + IRSA cross-checks
CONTROLS_NET_BUDGET_BYTES = int(1.88 * (1024 ** 3))


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_design_lock() -> Dict[str, Any]:
    with open("spxl2/DESIGN_LOCK.sha256") as f:
        expected = f.read().strip().split()[0]
    actual = sha256_file("spxl2/DESIGN_LOCK.json")
    if actual != expected:
        raise RuntimeError(f"DESIGN_LOCK.json SHA-256 mismatch: {actual} != {expected}")
    with open("spxl2/DESIGN_LOCK.json") as f:
        return json.load(f)


def eval_wcs_wave_from_parent(
    wcs_wave_cache: Dict[str, Any], det: int, x_orig: float, y_orig: float
) -> Tuple[float, float]:
    """Evaluate exact (wavelength_um, bandwidth_um) at 0-based parent detector pixel (x_orig, y_orig)."""
    # Cached bilinear/cubic grid from WCS-WAVE lookup table: coords are 1-based FITS pixels
    key = f"d{det}"
    xg = wcs_wave_cache[f"{key}_wave_x"]  # shape (nx,) 1-based FITS pixel coords
    yg = wcs_wave_cache[f"{key}_wave_y"]  # shape (ny,) 1-based FITS pixel coords
    wg = wcs_wave_cache[f"{key}_wave_grid"]  # shape (ny, nx, 2) -> (wave_um, bw_um)
    # Bilinear interpolation matching FITS -TAB WCS exact piecewise linear lookup
    xf = float(x_orig) + 1.0
    yf = float(y_orig) + 1.0
    ix = int(np.clip(np.searchsorted(xg, xf) - 1, 0, len(xg) - 2))
    iy = int(np.clip(np.searchsorted(yg, yf) - 1, 0, len(yg) - 2))
    tx = np.clip((xf - xg[ix]) / max(float(xg[ix + 1] - xg[ix]), 1e-12), 0.0, 1.0)
    ty = np.clip((yf - yg[iy]) / max(float(yg[iy + 1] - yg[iy]), 1e-12), 0.0, 1.0)
    v00 = wg[iy, ix]
    v10 = wg[iy, ix + 1]
    v01 = wg[iy + 1, ix]
    v11 = wg[iy + 1, ix + 1]
    val = (1 - tx) * (1 - ty) * v00 + tx * (1 - ty) * v10 + (1 - tx) * ty * v01 + tx * ty * v11
    return float(val[0]), float(val[1])


def extract_wcs_wave_arrays(hdul: fits.HDUList) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Extract (xg_1based, yg_1based, wave_bw_grid[ny, nx, 2]) from WCS-WAVE BinTableHDU."""
    t = hdul["WCS-WAVE"].data
    names = hdul["WCS-WAVE"].columns.names
    # Columns are typically X, Y, VALUES (shape (1, ny, nx, 2) or flattened)
    xg = np.asarray(t[names[0]][0], dtype=np.float64).ravel()
    yg = np.asarray(t[names[1]][0], dtype=np.float64).ravel()
    vals = np.asarray(t[names[2]][0], dtype=np.float64)
    wg = vals.reshape(len(yg), len(xg), 2)
    return xg, yg, wg


def run_phase_a(session, limiter, ctrl_df: pd.DataFrame) -> Dict[str, Any]:
    io_mod.assert_disk_ok()
    print("=== Phase 1A: DR1 Calibrations + Cohort A (20 Simultaneous Same-Field Controls) ===")

    # 1. Fetch official spectral_channels calibration (4.2 MB)
    print("Fetching official DR1 spectral_channels calibration...")
    r_sch = io_mod.polite_get(session, limiter, SPECTRAL_CHANNELS_S3, timeout=45.0)
    with fits.open(io.BytesIO(r_sch.content)) as hdul:
        chan_map = np.asarray(hdul["CHANNEL_MAP"].data, dtype=np.uint8)  # (2040, 2040), values 0..18
        sch_tbl = hdul["SPECTRAL_CHANNELS"].data
        sch_det = np.asarray(sch_tbl["DETECTOR"], dtype=np.int16)
        sch_sub = np.asarray(sch_tbl["SUBCHAN"], dtype=np.int16)
        sch_wave = np.asarray(sch_tbl["WAVELENGTH"], dtype=np.float64)
        sch_wmin = np.asarray(sch_tbl["WL_MIN"], dtype=np.float64)
        sch_wmax = np.asarray(sch_tbl["WL_MAX"], dtype=np.float64)
        sch_bw = np.asarray(sch_tbl["BANDWIDTH"], dtype=np.float64)
        sch_r = np.asarray(sch_tbl["R"], dtype=np.float64)
    print(f"  Loaded CHANNEL_MAP {chan_map.shape}, {len(sch_wave)} standard channels.")

    # 2. Fetch D2 solid_angle_pixel_map ONCE to verify our WCS+SIP Jacobian accuracy (not saved raw to disk!)
    print("Fetching D2 solid_angle_pixel_map for WCS Jacobian verification...")
    r_sa = io_mod.polite_get(session, limiter, SOLID_ANGLE_D2_S3, timeout=45.0)
    with fits.open(io.BytesIO(r_sa.content)) as hdul:
        sapm_d2_arcsec2 = np.asarray(hdul[1].data, dtype=np.float32)
    print(f"  Loaded D2 solid_angle_pixel_map {sapm_d2_arcsec2.shape}, median={np.nanmedian(sapm_d2_arcsec2):.4f} arcsec^2")

    # 3. Query DR1 exposures overlapping Cohort A patch center
    exp_df = io_mod.query_dr1_exposures(session, limiter, PATCH_RA, PATCH_DEC, allow_target=False)
    print(f"Found {len(exp_df)} DR1 exposures covering Cohort A patch ({PATCH_RA}, {PATCH_DEC}).")

    cohort_a = ctrl_df[ctrl_df["cohort"] == "cohort_a_same_field"].reset_index(drop=True)
    n_stars = len(cohort_a)
    sids = cohort_a["source_id"].values.astype(np.int64)
    ra16 = cohort_a["ra_2016"].values.astype(np.float64)
    dec16 = cohort_a["dec_2016"].values.astype(np.float64)
    pmra = cohort_a["pmra_mas_yr"].values.astype(np.float64)
    pmdec = cohort_a["pmdec_mas_yr"].values.astype(np.float64)

    cal_store: Dict[str, Any] = {
        "channel_map": chan_map,
        "sch_det": sch_det,
        "sch_sub": sch_sub,
        "sch_wave": sch_wave,
        "sch_wmin": sch_wmin,
        "sch_wmax": sch_wmax,
        "sch_bw": sch_bw,
        "sch_r": sch_r,
    }
    cal_have_det: set[int] = set()
    sa_ratios: List[float] = []
    wave_diffs: List[float] = []
    flag_bit_names: Dict[str, int] = {}

    # Storage lists for compact 15x15 cutouts across all 20 Cohort A stars
    rec_star_idx: List[int] = []
    rec_det: List[int] = []
    rec_finast: List[int] = []
    rec_mjd: List[float] = []
    rec_x_orig: List[float] = []
    rec_y_orig: List[float] = []
    rec_x_cut: List[float] = []
    rec_y_cut: List[float] = []
    rec_wave: List[float] = []
    rec_bw: List[float] = []
    rec_chan: List[int] = []
    rec_pix_sr: List[float] = []
    rec_uri_idx: List[int] = []
    rec_img: List[np.ndarray] = []
    rec_flg: List[np.ndarray] = []
    rec_var: List[np.ndarray] = []
    rec_zodi: List[np.ndarray] = []

    uris = exp_df["uri"].tolist()

    def _download_one(idx_uri: Tuple[int, str]) -> Tuple[int, str, bytes]:
        i, u = idx_uri
        data = io_mod.fetch_irsa_cutout(session, limiter, u, PATCH_RA, PATCH_DEC, size_pix=PATCH_SIZE_PIX, allow_target=False)
        return i, u, data

    half = STAMP_SIZE // 2
    n_ok_exp = 0
    n_fail_exp = 0
    t0 = time.monotonic()

    with ThreadPoolExecutor(max_workers=2) as pool:
        futs = {pool.submit(_download_one, (i, u)): (i, u) for i, u in enumerate(uris)}
        done_cnt = 0
        for fut in as_completed(futs):
            done_cnt += 1
            i_u, u = futs[fut]
            try:
                _, _, raw_bytes = fut.result()
            except Exception as e:
                n_fail_exp += 1
                print(f"  [WARN] Failed exp {i_u} {u}: {e}")
                continue
            n_ok_exp += 1
            with fits.open(io.BytesIO(raw_bytes)) as hdul:
                ihdr = hdul["IMAGE"].header
                fhdr = hdul["FLAGS"].header
                det = int(ihdr["DETECTOR"])
                finast = int(ihdr.get("FINAST", 99))
                mjd_avg = float(ihdr.get("MJD-AVG", 61050.0))
                cr1a = float(ihdr["CRPIX1A"])
                cr2a = float(ihdr["CRPIX2A"])
                dx_orig = 1.0 - cr1a
                dy_orig = 1.0 - cr2a

                if not flag_bit_names:
                    for k in fhdr.keys():
                        if k.startswith("MSKN"):
                            bit = int(k[4:])
                            flag_bit_names[str(fhdr[k]).strip()] = bit

                img = np.asarray(hdul["IMAGE"].data, dtype=np.float32)
                flg = np.asarray(hdul["FLAGS"].data, dtype=np.int32)
                var = np.asarray(hdul["VARIANCE"].data, dtype=np.float32)
                zodi = np.asarray(hdul["ZODI"].data, dtype=np.float32)
                ny_c, nx_c = img.shape

                w_sky = WCS(ihdr)
                w_wav = WCS(ihdr, hdul, key="W")

                # Cache EPSF + WCS-WAVE once per detector (D1..D6)
                if det not in cal_have_det:
                    ehdu = hdul["EPSF"]
                    etbl = ehdu.data
                    ehdr = ehdu.header
                    cal_store[f"d{det}_epsf_binx"] = np.asarray(etbl["BINX"], dtype=np.int16)
                    cal_store[f"d{det}_epsf_biny"] = np.asarray(etbl["BINY"], dtype=np.int16)
                    cal_store[f"d{det}_epsf_xctr"] = np.asarray(etbl["XCENTER"], dtype=np.float32)
                    cal_store[f"d{det}_epsf_yctr"] = np.asarray(etbl["YCENTER"], dtype=np.float32)
                    cal_store[f"d{det}_epsf_neff"] = np.asarray(etbl["NEFF_MEAN"], dtype=np.float32)
                    cal_store[f"d{det}_epsf_cwave"] = np.asarray(etbl["CWAVE"], dtype=np.float32)
                    cal_store[f"d{det}_epsf_arr"] = np.asarray(etbl["EPSF"], dtype=np.float32)
                    cal_store[f"d{det}_epsf_ovs"] = np.array([int(ehdr.get("OVSMPY", 5)), int(ehdr.get("OVSMPX", 5))], dtype=np.int16)
                    xg, yg, wg = extract_wcs_wave_arrays(hdul)
                    cal_store[f"d{det}_wave_x"] = xg
                    cal_store[f"d{det}_wave_y"] = yg
                    cal_store[f"d{det}_wave_grid"] = wg
                    cal_have_det.add(det)

                # Slice 15x15 mini-cutouts for all Cohort A stars inside this cutout
                for s_idx in range(n_stars):
                    ra_ep, dec_ep = io_mod.propagate_radec(ra16[s_idx], dec16[s_idx], pmra[s_idx], pmdec[s_idx], mjd_avg)
                    xc, yc = [float(v) for v in w_sky.world_to_pixel_values(ra_ep, dec_ep)]
                    ix = int(round(xc))
                    iy = int(round(yc))
                    x0 = ix - half
                    y0 = iy - half
                    if x0 < 0 or y0 < 0 or (x0 + STAMP_SIZE) > nx_c or (y0 + STAMP_SIZE) > ny_c:
                        continue
                    x_orig = xc + dx_orig
                    y_orig = yc + dy_orig
                    ix_o = int(np.clip(round(x_orig), 0, 2039))
                    iy_o = int(np.clip(round(y_orig), 0, 2039))
                    subch = int(chan_map[iy_o, ix_o])
                    ch102 = (det - 1) * 17 + (subch - 1) if (1 <= subch <= 17) else -1

                    w_um, bw_um = [float(v) for v in w_wav.pixel_to_world_values(xc, yc)]
                    # Cross-check cached WCS-WAVE evaluator vs FITS WCS-WAVE
                    if det in cal_have_det and len(wave_diffs) < 200:
                        wc_um, bwc_um = eval_wcs_wave_from_parent(cal_store, det, x_orig, y_orig)
                        wave_diffs.append(abs(wc_um - w_um))

                    pix_sr = io_mod.local_pixel_solid_angle_sr(w_sky, xc, yc)
                    if det == 2 and len(sa_ratios) < 200:
                        ref_sr = float(sapm_d2_arcsec2[iy_o, ix_o]) * (np.pi / (180.0 * 3600.0)) ** 2
                        if np.isfinite(ref_sr) and ref_sr > 0:
                            sa_ratios.append(pix_sr / ref_sr)

                    rec_star_idx.append(s_idx)
                    rec_det.append(det)
                    rec_finast.append(finast)
                    rec_mjd.append(mjd_avg)
                    rec_x_orig.append(x_orig)
                    rec_y_orig.append(y_orig)
                    rec_x_cut.append(xc - x0)
                    rec_y_cut.append(yc - y0)
                    rec_wave.append(w_um)
                    rec_bw.append(bw_um)
                    rec_chan.append(ch102)
                    rec_pix_sr.append(pix_sr)
                    rec_uri_idx.append(i_u)
                    rec_img.append(img[y0 : y0 + STAMP_SIZE, x0 : x0 + STAMP_SIZE].copy())
                    rec_flg.append(flg[y0 : y0 + STAMP_SIZE, x0 : x0 + STAMP_SIZE].copy())
                    rec_var.append(var[y0 : y0 + STAMP_SIZE, x0 : x0 + STAMP_SIZE].copy())
                    rec_zodi.append(zodi[y0 : y0 + STAMP_SIZE, x0 : x0 + STAMP_SIZE].copy())

            if done_cnt % 40 == 0 or done_cnt == len(uris):
                st = limiter.stats()
                print(f"  Cohort A progress: {done_cnt}/{len(uris)} exps | stamps={len(rec_star_idx)} | net={st['total_mb']:.1f} MB | rate={st['mean_req_per_sec']:.2f} req/s")

    # Verify S3 byte-range bit-for-bit identity on first D2 exposure against Cohort A star 0
    print("Running bit-for-bit verification: S3 byte-range vs IRSA Cutout Tool...")
    s3_verify = {}
    for k in range(len(rec_star_idx)):
        if rec_det[k] == 2 and rec_finast[k] == 0:
            s_idx = rec_star_idx[k]
            u = uris[rec_uri_idx[k]]
            s3_res = io_mod.fetch_s3_mini_cutout(
                session, limiter, u, ra16[s_idx], dec16[s_idx], pmra[s_idx], pmdec[s_idx],
                stamp_size=STAMP_SIZE, allow_target=False
            )
            if s3_res is not None:
                img_diff = float(np.nanmax(np.abs(s3_res["image"] - rec_img[k])))
                var_diff = float(np.nanmax(np.abs(s3_res["variance"] - rec_var[k])))
                flg_eq = bool(np.array_equal(s3_res["flags"], rec_flg[k]))
                s3_verify = {
                    "uri": u,
                    "source_id": int(sids[s_idx]),
                    "image_max_abs_diff": img_diff,
                    "variance_max_abs_diff": var_diff,
                    "flags_exact_equal": flg_eq,
                    "x_cut_diff": abs(float(s3_res["x_cut"]) - rec_x_cut[k]),
                    "y_cut_diff": abs(float(s3_res["y_cut"]) - rec_y_cut[k]),
                }
                print("  S3 vs IRSA verify:", s3_verify)
                break

    io_mod.assert_disk_ok()
    cal_store["flag_bit_names_json"] = np.array(json.dumps(flag_bit_names, sort_keys=True))
    np.savez_compressed("spxl2/data/dr1_calibrations.npz", **cal_store)

    np.savez_compressed(
        "spxl2/data/cohort_a_cutouts.npz",
        source_ids=sids,
        uris=np.array(uris),
        star_idx=np.array(rec_star_idx, dtype=np.int16),
        detector=np.array(rec_det, dtype=np.int8),
        finast=np.array(rec_finast, dtype=np.int16),
        mjd_avg=np.array(rec_mjd, dtype=np.float64),
        x_orig=np.array(rec_x_orig, dtype=np.float32),
        y_orig=np.array(rec_y_orig, dtype=np.float32),
        x_cut=np.array(rec_x_cut, dtype=np.float32),
        y_cut=np.array(rec_y_cut, dtype=np.float32),
        wave_um=np.array(rec_wave, dtype=np.float32),
        bw_um=np.array(rec_bw, dtype=np.float32),
        chan102=np.array(rec_chan, dtype=np.int16),
        pix_area_sr=np.array(rec_pix_sr, dtype=np.float64),
        uri_idx=np.array(rec_uri_idx, dtype=np.int32),
        image=np.stack(rec_img, axis=0),
        flags=np.stack(rec_flg, axis=0),
        variance=np.stack(rec_var, axis=0),
        zodi=np.stack(rec_zodi, axis=0),
    )

    free_gib, used_mib = io_mod.assert_disk_ok()
    summary = {
        "phase_a_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "n_exposures_queried": len(uris),
        "n_exposures_ok": n_ok_exp,
        "n_exposures_fail": n_fail_exp,
        "n_stamps_extracted": len(rec_star_idx),
        "detectors_cached": sorted(list(cal_have_det)),
        "wcs_wave_cache_max_diff_um": float(np.max(wave_diffs)) if wave_diffs else None,
        "solid_angle_wcs_over_sapm_median": float(np.median(sa_ratios)) if sa_ratios else None,
        "solid_angle_wcs_over_sapm_std": float(np.std(sa_ratios)) if sa_ratios else None,
        "s3_vs_irsa_bit_verify": s3_verify,
        "dr1_calibrations_sha256": sha256_file("spxl2/data/dr1_calibrations.npz"),
        "cohort_a_cutouts_sha256": sha256_file("spxl2/data/cohort_a_cutouts.npz"),
        "network_stats": limiter.stats(),
        "free_disk_gib": round(free_gib, 3),
        "retained_spxl2_mib": round(used_mib, 3),
    }
    with open("spxl2/data/phase_a_manifest.json", "w") as f:
        json.dump(summary, f, indent=2, sort_keys=True)
    print(f"Phase 1A complete in {time.monotonic()-t0:.1f}s | retained={used_mib:.2f} MiB | free={free_gib:.3f} GiB")
    return summary


def run_phase_b(session, limiter, ctrl_df: pd.DataFrame) -> Dict[str, Any]:
    io_mod.assert_disk_ok()
    print("=== Phase 1B: Cohort B (5 Matched Low-Ecliptic-Lat Controls via S3 Range 15x15) ===")
    cal = np.load("spxl2/data/dr1_calibrations.npz", allow_pickle=True)
    cal_dict = {k: cal[k] for k in cal.files}
    chan_map = cal_dict["channel_map"]

    cohort_b = ctrl_df[ctrl_df["cohort"] == "cohort_b_matched_s211"].reset_index(drop=True)
    sids = cohort_b["source_id"].values.astype(np.int64)

    all_star_idx: List[np.ndarray] = []
    all_det: List[np.ndarray] = []
    all_finast: List[np.ndarray] = []
    all_mjd: List[np.ndarray] = []
    all_x_orig: List[np.ndarray] = []
    all_y_orig: List[np.ndarray] = []
    all_x_cut: List[np.ndarray] = []
    all_y_cut: List[np.ndarray] = []
    all_wave: List[np.ndarray] = []
    all_bw: List[np.ndarray] = []
    all_chan: List[np.ndarray] = []
    all_pix_sr: List[np.ndarray] = []
    all_img: List[np.ndarray] = []
    all_flg: List[np.ndarray] = []
    all_var: List[np.ndarray] = []
    all_uris: List[str] = []
    all_uri_idx: List[np.ndarray] = []

    star_summaries = []
    for s_idx, row in cohort_b.iterrows():
        sid = int(row["source_id"])
        ckpt = f"spxl2/data/_ckpt_b_{sid}.npz"
        if os.path.isfile(ckpt):
            print(f"  [RESUME] Loading cached star {s_idx+1}/{len(cohort_b)} ({sid}) from {ckpt}")
            c = np.load(ckpt, allow_pickle=True)
            u_base = len(all_uris)
            u_list = [str(x) for x in c["uris"]]
            all_uris.extend(u_list)
            n = len(c["detector"])
            all_star_idx.append(np.full(n, s_idx, dtype=np.int16))
            all_det.append(c["detector"])
            all_finast.append(c["finast"])
            all_mjd.append(c["mjd_avg"])
            all_x_orig.append(c["x_orig"])
            all_y_orig.append(c["y_orig"])
            all_x_cut.append(c["x_cut"])
            all_y_cut.append(c["y_cut"])
            all_wave.append(c["wave_um"])
            all_bw.append(c["bw_um"])
            all_chan.append(c["chan102"])
            all_pix_sr.append(c["pix_area_sr"])
            all_img.append(c["image"])
            all_flg.append(c["flags"])
            all_var.append(c["variance"])
            all_uri_idx.append(c["uri_idx"] + u_base)
            star_summaries.append({"source_id": sid, "role": str(row["role"]), "n_stamps": int(n), "resumed": True})
            continue

        ra16 = float(row["ra_2016"])
        dec16 = float(row["dec_2016"])
        pmra = float(row["pmra_mas_yr"])
        pmdec = float(row["pmdec_mas_yr"])
        ra26, dec26 = io_mod.propagate_radec(ra16, dec16, pmra, pmdec, 61070.0)
        exp_df = io_mod.query_dr1_exposures(session, limiter, ra26, dec26, allow_target=False)
        uris = exp_df["uri"].tolist()
        print(f"  Star {s_idx+1}/{len(cohort_b)} ({sid}, {row['role']}): {len(uris)} DR1 exposures...")

        def _fetch_one(i_u: Tuple[int, str]):
            ii, u = i_u
            res = io_mod.fetch_s3_mini_cutout(
                session, limiter, u, ra16, dec16, pmra, pmdec,
                stamp_size=STAMP_SIZE, allow_target=False
            )
            return ii, res

        r_det, r_fin, r_mjd, r_xo, r_yo, r_xc, r_yc = [], [], [], [], [], [], []
        r_w, r_bw, r_ch, r_sr, r_ui = [], [], [], [], []
        r_img, r_flg, r_var = [], [], []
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
                        print(f"    [WARN] exp fail: {e}")
                    continue
                if res is None:
                    continue
                det = int(res["detector"])
                xo, yo = float(res["x_orig"]), float(res["y_orig"])
                w_um, bw_um = eval_wcs_wave_from_parent(cal_dict, det, xo, yo)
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

                if done % 60 == 0 or done == len(uris):
                    st = limiter.stats()
                    print(f"    [{sid}] {done}/{len(uris)} exps | ok={len(r_det)} | net={st['total_mb']:.1f} MB | rate={st['mean_req_per_sec']:.2f} req/s")

        io_mod.assert_disk_ok()
        np.savez_compressed(
            ckpt,
            uris=np.array(uris),
            detector=np.array(r_det, dtype=np.int8),
            finast=np.array(r_fin, dtype=np.int16),
            mjd_avg=np.array(r_mjd, dtype=np.float64),
            x_orig=np.array(r_xo, dtype=np.float32),
            y_orig=np.array(r_yo, dtype=np.float32),
            x_cut=np.array(r_xc, dtype=np.float32),
            y_cut=np.array(r_yc, dtype=np.float32),
            wave_um=np.array(r_w, dtype=np.float32),
            bw_um=np.array(r_bw, dtype=np.float32),
            chan102=np.array(r_ch, dtype=np.int16),
            pix_area_sr=np.array(r_sr, dtype=np.float64),
            uri_idx=np.array(r_ui, dtype=np.int32),
            image=np.stack(r_img, axis=0),
            flags=np.stack(r_flg, axis=0),
            variance=np.stack(r_var, axis=0),
        )
        u_base = len(all_uris)
        all_uris.extend(uris)
        n = len(r_det)
        all_star_idx.append(np.full(n, s_idx, dtype=np.int16))
        all_det.append(np.array(r_det, dtype=np.int8))
        all_finast.append(np.array(r_fin, dtype=np.int16))
        all_mjd.append(np.array(r_mjd, dtype=np.float64))
        all_x_orig.append(np.array(r_xo, dtype=np.float32))
        all_y_orig.append(np.array(r_yo, dtype=np.float32))
        all_x_cut.append(np.array(r_xc, dtype=np.float32))
        all_y_cut.append(np.array(r_yc, dtype=np.float32))
        all_wave.append(np.array(r_w, dtype=np.float32))
        all_bw.append(np.array(r_bw, dtype=np.float32))
        all_chan.append(np.array(r_ch, dtype=np.int16))
        all_pix_sr.append(np.array(r_sr, dtype=np.float64))
        all_img.append(np.stack(r_img, axis=0))
        all_flg.append(np.stack(r_flg, axis=0))
        all_var.append(np.stack(r_var, axis=0))
        all_uri_idx.append(np.array(r_ui, dtype=np.int32) + u_base)
        star_summaries.append({"source_id": sid, "role": str(row["role"]), "n_queried": len(uris), "n_stamps": int(n), "n_fail": n_fail})

    io_mod.assert_disk_ok()
    np.savez_compressed(
        "spxl2/data/cohort_b_cutouts.npz",
        source_ids=sids,
        uris=np.array(all_uris),
        star_idx=np.concatenate(all_star_idx),
        detector=np.concatenate(all_det),
        finast=np.concatenate(all_finast),
        mjd_avg=np.concatenate(all_mjd),
        x_orig=np.concatenate(all_x_orig),
        y_orig=np.concatenate(all_y_orig),
        x_cut=np.concatenate(all_x_cut),
        y_cut=np.concatenate(all_y_cut),
        wave_um=np.concatenate(all_wave),
        bw_um=np.concatenate(all_bw),
        chan102=np.concatenate(all_chan),
        pix_area_sr=np.concatenate(all_pix_sr),
        uri_idx=np.concatenate(all_uri_idx),
        image=np.concatenate(all_img, axis=0),
        flags=np.concatenate(all_flg, axis=0),
        variance=np.concatenate(all_var, axis=0),
    )

    # Clean up per-star checkpoint files after merged archive is written & verified
    for sid in sids:
        ckpt = f"spxl2/data/_ckpt_b_{int(sid)}.npz"
        if os.path.isfile(ckpt):
            os.remove(ckpt)

    free_gib, used_mib = io_mod.assert_disk_ok()
    summary = {
        "phase_b_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "stars": star_summaries,
        "total_stamps": int(sum(len(x) for x in all_det)),
        "cohort_b_cutouts_sha256": sha256_file("spxl2/data/cohort_b_cutouts.npz"),
        "network_stats": limiter.stats(),
        "free_disk_gib": round(free_gib, 3),
        "retained_spxl2_mib": round(used_mib, 3),
    }
    with open("spxl2/data/phase_b_manifest.json", "w") as f:
        json.dump(summary, f, indent=2, sort_keys=True)
    print(f"Phase 1B complete | stamps={summary['total_stamps']} | retained={used_mib:.2f} MiB | free={free_gib:.3f} GiB")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--phase", choices=["a", "b", "all"], default="all")
    args = parser.parse_args()

    verify_design_lock()
    ctrl_df = pd.read_csv("spxl2/data/permitted_controls_static.csv")
    session = io_mod.make_session(pool_size=4)
    limiter = io_mod.ArchiveRateLimiter(max_req_per_sec=1.26, max_bytes=CONTROLS_NET_BUDGET_BYTES)

    if args.phase in ("a", "all"):
        run_phase_a(session, limiter, ctrl_df)
    if args.phase in ("b", "all"):
        # If running Phase B separately, account for Phase A bytes against combined cap
        if args.phase == "b" and os.path.isfile("spxl2/data/phase_a_manifest.json"):
            with open("spxl2/data/phase_a_manifest.json") as f:
                pa = json.load(f)
            limiter.total_bytes = int(pa["network_stats"]["total_bytes"])
        run_phase_b(session, limiter, ctrl_df)

    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024.0 ** 2)
    print(f"Peak RSS: {rss_mb:.1f} MB")


if __name__ == "__main__":
    main()
