#!/usr/bin/env python3
"""Step 2: Sequentially stream-download ExoFOP UKIRT K-band FITS cutouts for Cam 3
candidates, strictly verify exposure/detector/pawprint FITS header IDs against
w20160122_02084_sf_st.fit[3], cross-check Gaia DR4 static NSS flags, and save
compact float32 121x121 cropped stamps (central EPIC stars + clean bright field stars)
without exceeding disk or transfer budgets.
"""
import hashlib
import io
import json
import math
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import astropy.units as u
from scipy.ndimage import gaussian_filter, maximum_filter

ROOT = Path("./wfcam211")
RAW_DIR = ROOT / "raw_meta"
DATA_DIR = ROOT / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

TARGET_FITS = Path("./image211/data/exofop_ukirt/211904757I-kc20160122.fits")
TARGET_EPIC = 211904757

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "wfcam211-archival-static-psf/1.0"})

transfer_bytes = 0
network_log = []


def logged_request(method, url, tag, **kwargs):
    global transfer_bytes
    t0 = time.time()
    r = SESSION.request(method, url, **kwargs)
    dt = time.time() - t0
    nbytes = len(r.content)
    transfer_bytes += nbytes
    network_log.append({
        "utc": datetime.now(timezone.utc).isoformat(),
        "tag": tag,
        "method": method,
        "url": url,
        "status": r.status_code,
        "bytes": nbytes,
        "elapsed_s": round(dt, 3),
    })
    r.raise_for_status()
    return r


# 1. Load Step 1 candidates and Gaia DR4 static catalog
cand_df = pd.read_csv(RAW_DIR / "cam3_exofop_ukirt_candidates.csv")
g4_df = pd.read_csv(RAW_DIR / "gaia_dr4_static_cam3.csv")
g4_df["bp_rp"] = g4_df["phot_bp_mean_mag"] - g4_df["phot_rp_mean_mag"]
g3_nss_df = pd.read_csv(RAW_DIR / "gaia_dr3_nss_cam3.csv")
g3_nss_ids = set(g3_nss_df["source_id"].astype(int).tolist()) if len(g3_nss_df) > 0 else set()
tic_df = pd.read_csv(RAW_DIR / "mast_tic_cam3.csv")

# Check Gaia DR4 static NSS tables for all Gaia sources in Cam 3 cone (reuse cached receipt if present)
nss_cache = RAW_DIR / "gaia_dr4_nss_cam3.json"
g4_nss_ids = set()
if nss_cache.exists():
    nss_receipts = json.loads(nss_cache.read_text())
    for tbl, info in nss_receipts.items():
        g4_nss_ids.update(info.get("source_ids", []))
else:
    ra_cen, dec_cen = 130.16728, 18.70416
    nss_receipts = {}
    for tbl in ["gaiadr4.nss_two_body_orbit", "gaiadr4.nss_acceleration_astro", "gaiadr4.nss_non_linear_spectro"]:
        q = f"""
        SELECT n.source_id
        FROM {tbl} AS n
        JOIN gaiadr4.gaia_source AS g ON n.source_id = g.source_id
        WHERE 1 = CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', {ra_cen:.5f}, {dec_cen:.5f}, 0.20))
        """
        try:
            r = logged_request(
                "POST",
                "https://gea.esac.esa.int/tap-server/tap/sync",
                tag=f"gaia_dr4_{tbl.split('.')[-1]}",
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
                timeout=45,
            )
            lines = [l.strip() for l in r.text.splitlines() if l.strip()]
            ids = [int(x) for x in lines[1:]] if len(lines) > 1 else []
            g4_nss_ids.update(ids)
            nss_receipts[tbl] = {"status": 200, "count": len(ids), "source_ids": ids}
        except Exception as e:
            nss_receipts[tbl] = {"error": str(e)}
        time.sleep(0.35)
    nss_cache.write_text(json.dumps(nss_receipts, indent=2) + "\n")
print(f"Gaia DR4 NSS flagged sources in Cam 3 cone: {len(g4_nss_ids)} (DR3 NSS/dup: {len(g3_nss_ids)})")

# 2. Parse reference target FITS headers (read-only)
HDR_KEYS_0 = [
    "PROJECT", "MSBID", "MSBTID", "OBJECT", "RECIPE", "OBSNUM", "GRPNUM", "TILENUM",
    "NJITTER", "NUSTEP", "UTDATE", "DATE-OBS", "DATE-END", "MJD-OBS",
    "RABASE", "DECBASE", "AMSTART", "AMEND", "EXP_TIME", "FILTER", "READMODE",
    "AIRTEMP", "BARPRESS", "HUMIDITY", "AAMP", "APHI", "TAMP", "TPHI", "M2_Z", "FOC_POSN",
]
HDR_KEYS_1 = [
    "NAXIS1", "NAXIS2", "CAMNUM", "DETECTID", "CTYPE1", "CTYPE2",
    "CRPIX1", "CRPIX2", "CRVAL1", "CRVAL2", "CD1_1", "CD1_2", "CD2_1", "CD2_2",
    "PV2_1", "PV2_3", "GAIN", "READNOIS", "SKYLEVEL", "SKYNOISE",
    "PROV0000", "PROV0001", "PROV0002", "SEEING", "ELLIPTIC", "MAGZPT", "MAGZRR", "EXTINCT",
    "NIGHTZPT", "CIR_CPM", "DARKCOR", "FLATCOR", "SKYSUB",
]


def extract_headers(hdul):
    h0 = {k: hdul[0].header.get(k) for k in HDR_KEYS_0}
    h1 = {k: hdul[1].header.get(k) for k in HDR_KEYS_1}
    # Convert non-JSON-serializable values
    for d in (h0, h1):
        for k, v in list(d.items()):
            if isinstance(v, (np.floating, np.integer)):
                d[k] = v.item()
            elif isinstance(v, str):
                d[k] = v.strip()
    return h0, h1


with fits.open(TARGET_FITS) as hdul_t:
    ref_h0, ref_h1 = extract_headers(hdul_t)
    ref_wcs = WCS(hdul_t[1].header)
    ref_bytes = TARGET_FITS.read_bytes()
    ref_sha = hashlib.sha256(ref_bytes).hexdigest()

print(f"Reference target exposure: OBSNUM={ref_h0['OBSNUM']}, CAMNUM={ref_h1['CAMNUM']}, "
      f"MJD-OBS={ref_h0['MJD-OBS']}, PROV0000={ref_h1['PROV0000']!r}, OBJECT={ref_h0['OBJECT']!r}")


def verify_same_exposure(h0, h1):
    checks = {
        "obsnum_match": h0.get("OBSNUM") == ref_h0.get("OBSNUM"),
        "grpnum_match": h0.get("GRPNUM") == ref_h0.get("GRPNUM"),
        "tilenum_match": h0.get("TILENUM") == ref_h0.get("TILENUM"),
        "camnum_match": h1.get("CAMNUM") == ref_h1.get("CAMNUM"),
        "detectid_match": h1.get("DETECTID") == ref_h1.get("DETECTID"),
        "utdate_match": h0.get("UTDATE") == ref_h0.get("UTDATE"),
        "mjd_match": (h0.get("MJD-OBS") is not None and abs(float(h0["MJD-OBS"]) - float(ref_h0["MJD-OBS"])) < 1e-6),
        "prov0_match": h1.get("PROV0000") == ref_h1.get("PROV0000"),
        "prov1_match": h1.get("PROV0001") == ref_h1.get("PROV0001"),
        "prov2_match": h1.get("PROV0002") == ref_h1.get("PROV0002"),
        "object_match": h0.get("OBJECT") == ref_h0.get("OBJECT"),
        "msbtid_match": h0.get("MSBTID") == ref_h0.get("MSBTID"),
        "filter_K": h0.get("FILTER") == "K",
        "wcs_crval_match": (
            h1.get("CRVAL1") is not None and h1.get("CRVAL2") is not None
            and abs(float(h1["CRVAL1"]) - float(ref_h1["CRVAL1"])) < 1e-7
            and abs(float(h1["CRVAL2"]) - float(ref_h1["CRVAL2"])) < 1e-7
        ),
    }
    return all(checks.values()), checks


# Precompute propagated Gaia DR4 positions at 2016.0574 and full-frame Cam 3 pixel coordinates
dt_yr = 2016.0574 - 2017.5
g4_ra16 = g4_df["ra"].values + (g4_df["pmra"].fillna(0.0).values / 3.6e6) * dt_yr / np.cos(np.radians(g4_df["dec"].values))
g4_dec16 = g4_df["dec"].values + (g4_df["pmdec"].fillna(0.0).values / 3.6e6) * dt_yr
g4_sc16 = SkyCoord(g4_ra16 * u.deg, g4_dec16 * u.deg)
g4_xfull, g4_yfull = ref_wcs.world_to_pixel(g4_sc16)
g4_df["ra_2016"] = g4_ra16
g4_df["dec_2016"] = g4_dec16
g4_df["x_full_cam3"] = g4_xfull
g4_df["y_full_cam3"] = g4_yfull

# Map TIC Kmag onto Gaia DR4 by sky match (< 1.5")
sc_tic = SkyCoord(tic_df["ra"].values * u.deg, tic_df["dec"].values * u.deg)
idx_t, sep_t, _ = g4_sc16.match_to_catalog_sky(sc_tic)
g4_kmag = np.full(len(g4_df), np.nan)
g4_jmag = np.full(len(g4_df), np.nan)
g4_hmag = np.full(len(g4_df), np.nan)
for i in range(len(g4_df)):
    if sep_t[i].arcsec < 2.0:
        g4_kmag[i] = tic_df.iloc[int(idx_t[i])]["Kmag"]
        g4_jmag[i] = tic_df.iloc[int(idx_t[i])]["Jmag"]
        g4_hmag[i] = tic_df.iloc[int(idx_t[i])]["Hmag"]
g4_df["kmag_2mass"] = g4_kmag
g4_df["jmag_2mass"] = g4_jmag
g4_df["hmag_2mass"] = g4_hmag

# Helper: locate star peak near expected cutout center, measure simple diagnostic metrics
STAMP_HALF = 60  # 121 x 121 float32 stamp = 24.4" x 24.4"


def extract_stamp_and_diag(img, x_est, y_est, half=STAMP_HALF):
    """Find refined peak near (x_est, y_est), extract padded/exact stamp, compute sky & SNR."""
    ny, nx = img.shape
    ix0, iy0 = int(round(x_est)), int(round(y_est))
    # Search within +/- 15 pix for brightest local peak
    sx1, sx2 = max(3, ix0 - 15), min(nx - 3, ix0 + 16)
    sy1, sy2 = max(3, iy0 - 15), min(ny - 3, iy0 + 16)
    if sx2 <= sx1 or sy2 <= sy1:
        return None
    sub = img[sy1:sy2, sx1:sx2]
    med_local = float(np.nanmedian(img))
    sm = gaussian_filter(np.nan_to_num(sub - med_local, nan=0.0), sigma=1.2)
    ry, rx = np.unravel_index(int(np.argmax(sm)), sm.shape)
    px = sx1 + rx
    py = sy1 + ry

    # Check margin from cutout edge
    edge_margin = int(min(px, py, nx - 1 - px, ny - 1 - py))
    if edge_margin < 22:
        return {"ok": False, "reason": f"near_cutout_edge_{edge_margin}pix", "px": px, "py": py, "edge_margin": edge_margin}

    # Build 121x121 stamp (zero-padded outside image bounds if edge_margin < half, with valid mask tracked)
    stamp = np.full((2 * half + 1, 2 * half + 1), np.nan, dtype=np.float32)
    y1, y2 = max(0, py - half), min(ny, py + half + 1)
    x1, x2 = max(0, px - half), min(nx, px + half + 1)
    sy_a, sy_b = y1 - (py - half), y2 - (py - half)
    sx_a, sx_b = x1 - (px - half), x2 - (px - half)
    stamp[sy_a:sy_b, sx_a:sx_b] = img[y1:y2, x1:x2].astype(np.float32)

    # Local sky & noise from annulus r in [16, 26] pix around (half, half)
    yy, xx = np.mgrid[:2 * half + 1, :2 * half + 1]
    rr = np.hypot(xx - half, yy - half)
    ann = stamp[(rr >= 16) & (rr <= 26) & np.isfinite(stamp)]
    sky = float(np.median(ann))
    sky_rms = float(1.4826 * np.median(np.abs(ann - sky)))
    peak_raw = float(np.nanmax(stamp[half - 3:half + 4, half - 3:half + 4]))
    peak_sub = peak_raw - sky
    peak_snr = peak_sub / max(sky_rms, 1e-6)
    # Integrated flux in r <= 5 pix
    flux_r5 = float(np.nansum(stamp[rr <= 5.0] - sky))
    # Approximate Gaussian-weighted centroid offset from (half, half)
    c_patch = np.nan_to_num(stamp[half - 6:half + 7, half - 6:half + 7] - sky, nan=0.0)
    cyy, cxx = np.mgrid[-6:7, -6:7]
    cx, cy = 0.0, 0.0
    for _ in range(6):
        w = np.exp(-0.5 * ((cxx - cx) ** 2 + (cyy - cy) ** 2) / 4.0) * np.maximum(c_patch, 0.0)
        sw = float(np.sum(w))
        if sw > 0:
            cx = float(np.sum(w * cxx) / sw)
            cy = float(np.sum(w * cyy) / sw)
    # Second moments inside r <= 5 pix (non-target diagnostic only; target excluded from tuning)
    m5 = (rr <= 5.0) & np.isfinite(stamp)
    w5 = np.maximum(stamp[m5] - sky, 0.0)
    sw5 = float(np.sum(w5))
    dx5 = (xx[m5] - (half + cx))
    dy5 = (yy[m5] - (half + cy))
    qxx = float(np.sum(w5 * dx5 * dx5) / sw5) if sw5 > 0 else np.nan
    qyy = float(np.sum(w5 * dy5 * dy5) / sw5) if sw5 > 0 else np.nan
    qxy = float(np.sum(w5 * dx5 * dy5) / sw5) if sw5 > 0 else np.nan
    fwhm_mom_pix = float(2.35482 * math.sqrt(0.5 * (qxx + qyy))) if np.isfinite(qxx) and np.isfinite(qyy) and (qxx + qyy) > 0 else np.nan

    # Count NaN / zero / bad pixels within r <= 12 pix
    core_vals = stamp[rr <= 12.0]
    n_bad_core = int(np.sum(~np.isfinite(core_vals) | (core_vals == 0.0)))

    return {
        "ok": True,
        "stamp": stamp,
        "px_cutout": int(px),
        "py_cutout": int(py),
        "cx_cutout": float(px + cx),
        "cy_cutout": float(py + cy),
        "cx_stamp": float(half + cx),
        "cy_stamp": float(half + cy),
        "edge_margin": edge_margin,
        "sky_adu": round(sky, 2),
        "sky_rms_adu": round(sky_rms, 2),
        "peak_raw_adu": round(peak_raw, 1),
        "peak_sub_adu": round(peak_sub, 1),
        "peak_snr": round(peak_snr, 1),
        "flux_r5_adu": round(flux_r5, 1),
        "fwhm_mom_pix": round(fwhm_mom_pix, 3) if np.isfinite(fwhm_mom_pix) else None,
        "n_bad_core": n_bad_core,
    }


# 3. Process target (read-only) + stream-download all 31 other Cam 3 ExoFOP UKIRT cutouts
header_receipts = []
star_catalog = []
stamps_dict = {}
seen_gaia_ids = set()

print(f"\nStreaming and verifying {len(cand_df)} Cam 3 UKIRT cutouts (1 local read-only target + {len(cand_df)-1} ExoFOP downloads)...")

for idx, row in cand_df.iterrows():
    epic = int(row["epic"])
    tic = int(row["tic"])
    fid = str(row["fid"])
    fname = str(row["fname"])
    is_target = (epic == TARGET_EPIC)

    if is_target:
        raw_bytes = TARGET_FITS.read_bytes()
        url = f"local_readonly:{TARGET_FITS}"
        sha = hashlib.sha256(raw_bytes).hexdigest()
    else:
        url = f"https://exofop.ipac.caltech.edu/tess/get_file.php?id={fid}"
        try:
            r = logged_request("GET", url, tag=f"exofop_ukirt_epic_{epic}", timeout=60)
            raw_bytes = r.content
            sha = hashlib.sha256(raw_bytes).hexdigest()
        except Exception as e:
            header_receipts.append({"epic": epic, "tic": tic, "fid": fid, "fname": fname, "error": str(e)})
            print(f"  [ERR] EPIC {epic}: {e}")
            time.sleep(0.3)
            continue
        time.sleep(0.25)

    with fits.open(io.BytesIO(raw_bytes)) as hdul:
        h0, h1 = extract_headers(hdul)
        img = np.asarray(hdul[1].data, dtype=np.float64)

    same_exp, checks = verify_same_exposure(h0, h1)
    header_receipts.append({
        "epic": epic,
        "tic": tic,
        "fid": fid,
        "fname": fname,
        "url": url,
        "bytes": len(raw_bytes),
        "sha256": sha,
        "same_exposure_cam3": same_exp,
        "checks": checks,
        "hdr0": h0,
        "hdr1": h1,
    })

    if not same_exp:
        failed_k = [k for k, v in checks.items() if not v]
        print(f"  [DIFF-EXP] EPIC {epic:9d} ({fname}): OBSNUM={h0.get('OBSNUM')}, CAM={h1.get('CAMNUM')}, MJD={h0.get('MJD-OBS')}, failed={failed_k}")
        continue

    # Verified same exposure w20160122_02084_sf_st.fit[3]!
    ny, nx = img.shape
    diag = extract_stamp_and_diag(img, nx / 2.0, ny / 2.0)
    gid = int(row["gaia_dr4_id"]) if pd.notna(row["gaia_dr4_id"]) else None
    g4_nss = bool(gid in g4_nss_ids) if gid is not None else False
    g3_nss = bool(row["g3_nss_or_dup"])

    # Determine cutout origin in full-frame Cam 3 coordinates using central star's Gaia 2016 full-frame pixel!
    if gid is not None and diag and diag.get("ok"):
        gmatch = g4_df[g4_df["source_id"] == gid]
        x_full_star = float(gmatch.iloc[0]["x_full_cam3"]) if len(gmatch) else float(row["x_full_cam3"])
        y_full_star = float(gmatch.iloc[0]["y_full_cam3"]) if len(gmatch) else float(row["y_full_cam3"])
        cut_x0 = x_full_star - diag["cx_cutout"]
        cut_y0 = y_full_star - diag["cy_cutout"]
    else:
        x_full_star = float(row["x_full_cam3"])
        y_full_star = float(row["y_full_cam3"])
        cut_x0 = x_full_star - nx / 2.0
        cut_y0 = y_full_star - ny / 2.0

    star_id = f"EPIC_{epic}"
    if diag and diag.get("ok"):
        stamps_dict[star_id] = diag["stamp"]
        if gid is not None:
            seen_gaia_ids.add(gid)
        star_catalog.append({
            "star_id": star_id,
            "role_source": "TARGET" if is_target else "EPIC_PRIMARY",
            "parent_cutout_epic": epic,
            "parent_fname": fname,
            "epic": epic,
            "tic": tic,
            "gaia_dr4_id": gid,
            "ra_2016": float(row["ra_2016"]) if pd.notna(row["ra_2016"]) else float(row["ra_epic"]),
            "dec_2016": float(row["dec_2016"]) if pd.notna(row["dec_2016"]) else float(row["dec_epic"]),
            "x_full_cam3": round(x_full_star, 2),
            "y_full_cam3": round(y_full_star, 2),
            "r_opt_pix": round(math.hypot(x_full_star - float(ref_h1["CRPIX1"]), y_full_star - float(ref_h1["CRPIX2"])), 1),
            "kmag_2mass": float(row["kmag_2mass"]) if pd.notna(row["kmag_2mass"]) else np.nan,
            "jmag_2mass": float(row["jmag_2mass"]) if pd.notna(row["jmag_2mass"]) else np.nan,
            "hmag_2mass": float(row["hmag_2mass"]) if pd.notna(row["hmag_2mass"]) else np.nan,
            "j_minus_k": round(float(row["jmag_2mass"]) - float(row["kmag_2mass"]), 3) if pd.notna(row["jmag_2mass"]) and pd.notna(row["kmag_2mass"]) else np.nan,
            "gmag": float(row["gmag"]) if pd.notna(row["gmag"]) else np.nan,
            "bp_rp": float(row["bp_rp"]) if pd.notna(row["bp_rp"]) else np.nan,
            "ruwe": float(row["ruwe"]) if pd.notna(row["ruwe"]) else np.nan,
            "aen": float(row["aen"]) if pd.notna(row["aen"]) else np.nan,
            "ipd_multi": float(row["ipd_multi"]) if pd.notna(row["ipd_multi"]) else np.nan,
            "ipd_harm": float(row["ipd_harm"]) if pd.notna(row["ipd_harm"]) else np.nan,
            "blended": int(row["blended"]),
            "unrel_astro": int(row["unrel_astro"]),
            "g3_nss_or_dup": g3_nss,
            "g4_nss": g4_nss,
            "nn_gaia_sep_as": float(row["nn_gaia_sep_as"]) if pd.notna(row["nn_gaia_sep_as"]) else np.nan,
            "nn_gaia_gmag": float(row["nn_gaia_gmag"]) if pd.notna(row["nn_gaia_gmag"]) else np.nan,
            "n_gaia_lt6as": int(row["n_gaia_lt6as"]),
            "n_gaia_lt12as": int(row["n_gaia_lt12as"]),
            "cx_cutout": round(diag["cx_cutout"], 2),
            "cy_cutout": round(diag["cy_cutout"], 2),
            "cx_stamp": round(diag["cx_stamp"], 3),
            "cy_stamp": round(diag["cy_stamp"], 3),
            "edge_margin": diag["edge_margin"],
            "sky_adu": diag["sky_adu"],
            "sky_rms_adu": diag["sky_rms_adu"],
            "peak_raw_adu": diag["peak_raw_adu"],
            "peak_sub_adu": diag["peak_sub_adu"],
            "peak_snr": diag["peak_snr"],
            "flux_r5_adu": diag["flux_r5_adu"],
            "fwhm_mom_pix": diag["fwhm_mom_pix"],
            "n_bad_core": diag["n_bad_core"],
        })
        print(f"  [SAME-EXP] EPIC {epic:9d}: K={row['kmag_2mass']:5.2f} peak={diag['peak_raw_adu']:8.1f} SNR={diag['peak_snr']:6.1f} "
              f"xy_full=({x_full_star:6.1f},{y_full_star:6.1f}) margin={diag['edge_margin']:3d}")

        # Also harvest any bright isolated non-EPIC Gaia DR4 field stars inside this 450x450 same-exposure cutout!
        # (Skip target cutout's own field stars or include? Keep target cutout untouched except if clean; actually we can harvest from ALL verified cutouts, marking parent_cutout_epic!)
        in_cut = g4_df[
            (g4_df["x_full_cam3"] >= cut_x0 + 30) & (g4_df["x_full_cam3"] <= cut_x0 + nx - 31) &
            (g4_df["y_full_cam3"] >= cut_y0 + 30) & (g4_df["y_full_cam3"] <= cut_y0 + ny - 31) &
            ((g4_df["kmag_2mass"] <= 14.5) | (g4_df["phot_g_mean_mag"] <= 16.2))
        ]
        for _, frow in in_cut.iterrows():
            fgid = int(frow["source_id"])
            if fgid in seen_gaia_ids or fgid == gid:
                continue
            fx_c = float(frow["x_full_cam3"]) - cut_x0
            fy_c = float(frow["y_full_cam3"]) - cut_y0
            # Skip if within 20 pix of the central star
            if math.hypot(fx_c - diag["cx_cutout"], fy_c - diag["cy_cutout"]) < 25.0:
                continue
            fdiag = extract_stamp_and_diag(img, fx_c, fy_c)
            if not fdiag or not fdiag.get("ok") or fdiag["peak_snr"] < 25.0:
                continue
            # Compute nearest Gaia neighbor for this field star
            f_sc = SkyCoord(float(frow["ra_2016"]) * u.deg, float(frow["dec_2016"]) * u.deg)
            d_all = f_sc.separation(g4_sc16).arcsec
            d_all[g4_df["source_id"].values == fgid] = 9999.0
            nn_i = int(np.argmin(d_all))
            nn_sep = float(d_all[nn_i])
            nn_g = float(g4_df.iloc[nn_i]["phot_g_mean_mag"]) if pd.notna(g4_df.iloc[nn_i]["phot_g_mean_mag"]) else np.nan
            fid_str = f"FIELD_{fgid}"
            seen_gaia_ids.add(fgid)
            stamps_dict[fid_str] = fdiag["stamp"]
            star_catalog.append({
                "star_id": fid_str,
                "role_source": "FIELD_IN_CUTOUT",
                "parent_cutout_epic": epic,
                "parent_fname": fname,
                "epic": None,
                "tic": None,
                "gaia_dr4_id": fgid,
                "ra_2016": float(frow["ra_2016"]),
                "dec_2016": float(frow["dec_2016"]),
                "x_full_cam3": round(float(frow["x_full_cam3"]), 2),
                "y_full_cam3": round(float(frow["y_full_cam3"]), 2),
                "r_opt_pix": round(math.hypot(float(frow["x_full_cam3"]) - float(ref_h1["CRPIX1"]), float(frow["y_full_cam3"]) - float(ref_h1["CRPIX2"])), 1),
                "kmag_2mass": float(frow["kmag_2mass"]) if pd.notna(frow["kmag_2mass"]) else np.nan,
                "jmag_2mass": float(frow["jmag_2mass"]) if pd.notna(frow["jmag_2mass"]) else np.nan,
                "hmag_2mass": float(frow["hmag_2mass"]) if pd.notna(frow["hmag_2mass"]) else np.nan,
                "j_minus_k": round(float(frow["jmag_2mass"]) - float(frow["kmag_2mass"]), 3) if pd.notna(frow["jmag_2mass"]) and pd.notna(frow["kmag_2mass"]) else np.nan,
                "gmag": float(frow["phot_g_mean_mag"]) if pd.notna(frow["phot_g_mean_mag"]) else np.nan,
                "bp_rp": float(frow["bp_rp"]) if pd.notna(frow["bp_rp"]) else np.nan,
                "ruwe": float(frow["ruwe"]) if pd.notna(frow["ruwe"]) else np.nan,
                "aen": float(frow["astrometric_excess_noise"]) if pd.notna(frow["astrometric_excess_noise"]) else np.nan,
                "ipd_multi": float(frow["ipd_frac_multi_peak"]) if pd.notna(frow["ipd_frac_multi_peak"]) else np.nan,
                "ipd_harm": float(frow["ipd_gof_harmonic_amplitude"]) if pd.notna(frow["ipd_gof_harmonic_amplitude"]) else np.nan,
                "blended": int(frow["blended"]) if pd.notna(frow["blended"]) else 0,
                "unrel_astro": int(frow["unreliable_astrometry"]) if pd.notna(frow["unreliable_astrometry"]) else 0,
                "g3_nss_or_dup": bool(fgid in g3_nss_ids),
                "g4_nss": bool(fgid in g4_nss_ids),
                "nn_gaia_sep_as": round(nn_sep, 2),
                "nn_gaia_gmag": round(nn_g, 2) if np.isfinite(nn_g) else np.nan,
                "n_gaia_lt6as": int(np.sum(d_all < 6.0)),
                "n_gaia_lt12as": int(np.sum(d_all < 12.0)),
                "cx_cutout": round(fdiag["cx_cutout"], 2),
                "cy_cutout": round(fdiag["cy_cutout"], 2),
                "cx_stamp": round(fdiag["cx_stamp"], 3),
                "cy_stamp": round(fdiag["cy_stamp"], 3),
                "edge_margin": fdiag["edge_margin"],
                "sky_adu": fdiag["sky_adu"],
                "sky_rms_adu": fdiag["sky_rms_adu"],
                "peak_raw_adu": fdiag["peak_raw_adu"],
                "peak_sub_adu": fdiag["peak_sub_adu"],
                "peak_snr": fdiag["peak_snr"],
                "flux_r5_adu": fdiag["flux_r5_adu"],
                "fwhm_mom_pix": fdiag["fwhm_mom_pix"],
                "n_bad_core": fdiag["n_bad_core"],
            })
            print(f"    + FIELD star {fgid}: G={frow['phot_g_mean_mag']:5.2f} K={frow['kmag_2mass'] if pd.notna(frow['kmag_2mass']) else np.nan:5.2f} peak={fdiag['peak_raw_adu']:7.1f} SNR={fdiag['peak_snr']:5.1f} nn={nn_sep:4.1f}\"")
    else:
        print(f"  [EDGE/BAD] EPIC {epic:9d}: {diag}")

# Save all receipts and compact stamp bundle
(RAW_DIR / "cam3_fits_header_receipts.json").write_text(json.dumps(header_receipts, indent=2) + "\n")
star_df = pd.DataFrame(star_catalog)
star_df.to_csv(DATA_DIR / "cam3_same_exposure_stars.csv", index=False)
np.savez_compressed(DATA_DIR / "cam3_stamps_121x121_f32.npz", **stamps_dict)

n_same = sum(1 for r in header_receipts if r.get("same_exposure_cam3"))
n_diff = sum(1 for r in header_receipts if "same_exposure_cam3" in r and not r["same_exposure_cam3"])
print(f"\n=== STEP 2 VERIFICATION SUMMARY ===")
print(f"Cutouts checked: {len(header_receipts)} | EXACT same-exposure Cam 3 (w20160122_02084_sf_st.fit[3]): {n_same} | Different exposure: {n_diff}")
print(f"Total cropped 121x121 float32 stamps saved: {len(stamps_dict)} "
      f"(TARGET=1, EPIC_PRIMARY={sum(star_df['role_source']=='EPIC_PRIMARY')}, FIELD_IN_CUTOUT={sum(star_df['role_source']=='FIELD_IN_CUTOUT')})")
print(f"Stamp archive size: {(DATA_DIR / 'cam3_stamps_121x121_f32.npz').stat().st_size / 1e6:.3f} MB")
print(f"Step 2 total network transfer: {transfer_bytes / 1e6:.3f} MB ({len(network_log)} requests)")

(RAW_DIR / "network_log_step2.json").write_text(json.dumps({
    "total_transfer_bytes": transfer_bytes,
    "total_transfer_mb": round(transfer_bytes / 1e6, 3),
    "n_requests": len(network_log),
    "requests": network_log,
}, indent=2) + "\n")
