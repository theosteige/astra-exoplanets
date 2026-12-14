#!/usr/bin/env python3
"""Step 2b: Recover off-center edge-clamped star EPIC 211905604 (x_full=157.6 < 225,
only 70" from target!), verify bit-for-bit pixel identity on overlapping cutouts,
deduplicate by Gaia DR4 source_id, and inspect non-target linearity & clean-sample pool.
"""
import hashlib
import io
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from scipy.ndimage import gaussian_filter

ROOT = Path("./wfcam211")
RAW_DIR = ROOT / "raw_meta"
DATA_DIR = ROOT / "data"

star_df = pd.read_csv(DATA_DIR / "cam3_same_exposure_stars.csv")
stamps = dict(np.load(DATA_DIR / "cam3_stamps_121x121_f32.npz"))
cand_df = pd.read_csv(RAW_DIR / "cam3_exofop_ukirt_candidates.csv")

# 1. Verify bit-for-bit pixel equality on the 3 overlapping star pairs before deduplication!
dups = star_df[star_df["gaia_dr4_id"].notna() & star_df.duplicated(subset=["gaia_dr4_id"], keep=False)]
overlap_checks = []
for gid, grp in dups.groupby("gaia_dr4_id"):
    ids = grp["star_id"].tolist()
    if len(ids) == 2:
        a = stamps[ids[0]]
        b = stamps[ids[1]]
        m = np.isfinite(a) & np.isfinite(b)
        max_abs_diff = float(np.max(np.abs(a[m] - b[m]))) if np.any(m) else np.nan
        overlap_checks.append({
            "gaia_dr4_id": int(gid),
            "star_ids": ids,
            "parent_epics": grp["parent_cutout_epic"].tolist(),
            "n_overlap_pix": int(np.sum(m)),
            "max_abs_diff_adu": max_abs_diff,
        })
print("Overlapping-cutout bit-for-bit identity check:")
for oc in overlap_checks:
    print(" ", oc)

# 2. Recover EPIC 211905604 (K=11.36, x_full=157.6 -> cutout clamped to x=0..450!)
row_5604 = cand_df[cand_df["epic"] == 211905604].iloc[0]
fid_5604 = str(row_5604["fid"])
url_5604 = f"https://exofop.ipac.caltech.edu/tess/get_file.php?id={fid_5604}"
r = requests.get(url_5604, timeout=60, headers={"User-Agent": "wfcam211-archival-static-psf/1.0"})
r.raise_for_status()
with fits.open(io.BytesIO(r.content)) as hdul:
    img = np.asarray(hdul[1].data, dtype=np.float64)
ny, nx = img.shape
# Search around x_est = 157.6, y_est = 225 (and scan whole image for brightest star near x~157)
med = float(np.median(img))
sm = gaussian_filter(img - med, sigma=1.2)
# Check brightest peak in x in [120, 200], y in [180, 270]
sub = sm[180:270, 120:200]
ry, rx = np.unravel_index(int(np.argmax(sub)), sub.shape)
px, py = 120 + rx, 180 + ry
print(f"\nRecovered EPIC 211905604 peak inside clamped cutout: (px={px}, py={py}), raw={img[py, px]:.1f}, sky={med:.1f}")

# Extract 121x121 stamp centered on (px, py)
H = 60
stamp = img[py - H:py + H + 1, px - H:px + H + 1].astype(np.float32)
yy, xx = np.mgrid[:2 * H + 1, :2 * H + 1]
rr = np.hypot(xx - H, yy - H)
ann = stamp[(rr >= 16) & (rr <= 26)]
sky = float(np.median(ann))
sky_rms = float(1.4826 * np.median(np.abs(ann - sky)))
peak_raw = float(np.max(stamp[H - 3:H + 4, H - 3:H + 4]))
peak_sub = peak_raw - sky
peak_snr = peak_sub / max(sky_rms, 1e-6)
flux_r5 = float(np.sum(stamp[rr <= 5.0] - sky))
c_patch = stamp[H - 6:H + 7, H - 6:H + 7] - sky
cyy, cxx = np.mgrid[-6:7, -6:7]
cx, cy = 0.0, 0.0
for _ in range(6):
    w = np.exp(-0.5 * ((cxx - cx) ** 2 + (cyy - cy) ** 2) / 4.0) * np.maximum(c_patch, 0.0)
    sw = float(np.sum(w))
    if sw > 0:
        cx = float(np.sum(w * cxx) / sw)
        cy = float(np.sum(w * cyy) / sw)
m5 = rr <= 5.0
w5 = np.maximum(stamp[m5] - sky, 0.0)
sw5 = float(np.sum(w5))
qxx = float(np.sum(w5 * (xx[m5] - (H + cx)) ** 2) / sw5)
qyy = float(np.sum(w5 * (yy[m5] - (H + cy)) ** 2) / sw5)
fwhm_mom = float(2.35482 * math.sqrt(0.5 * (qxx + qyy)))
n_bad = int(np.sum(~np.isfinite(stamp[rr <= 12.0]) | (stamp[rr <= 12.0] == 0.0)))

stamps["EPIC_211905604"] = stamp
m_idx = star_df["star_id"] == "EPIC_211905604"
star_df.loc[m_idx, "cx_cutout"] = round(px + cx, 2)
star_df.loc[m_idx, "cy_cutout"] = round(py + cy, 2)
star_df.loc[m_idx, "cx_stamp"] = round(H + cx, 3)
star_df.loc[m_idx, "cy_stamp"] = round(H + cy, 3)
star_df.loc[m_idx, "edge_margin"] = int(min(px, py, nx - 1 - px, ny - 1 - py))
star_df.loc[m_idx, "sky_adu"] = round(sky, 2)
star_df.loc[m_idx, "sky_rms_adu"] = round(sky_rms, 2)
star_df.loc[m_idx, "peak_raw_adu"] = round(peak_raw, 1)
star_df.loc[m_idx, "peak_sub_adu"] = round(peak_sub, 1)
star_df.loc[m_idx, "peak_snr"] = round(peak_snr, 1)
star_df.loc[m_idx, "flux_r5_adu"] = round(flux_r5, 1)
star_df.loc[m_idx, "fwhm_mom_pix"] = round(fwhm_mom, 3)
star_df.loc[m_idx, "n_bad_core"] = n_bad
print(f"  Updated EPIC_211905604: peak={peak_raw:.1f}, SNR={peak_snr:.1f}, flux_r5={flux_r5:.1f}, fwhm_mom={fwhm_mom:.3f} pix")

# 3. Deduplicate strictly by gaia_dr4_id (preferring TARGET > EPIC_PRIMARY > FIELD_IN_CUTOUT)
role_prio = {"TARGET": 0, "EPIC_PRIMARY": 1, "FIELD_IN_CUTOUT": 2}
star_df["_prio"] = star_df["role_source"].map(role_prio)
star_df = star_df.sort_values(["_prio", "star_id"]).reset_index(drop=True)
keep_mask = ~star_df["gaia_dr4_id"].notna() | ~star_df.duplicated(subset=["gaia_dr4_id"], keep="first")
dropped_ids = star_df.loc[~keep_mask, "star_id"].tolist()
star_df = star_df.loc[keep_mask].drop(columns=["_prio"]).reset_index(drop=True)
for did in dropped_ids:
    stamps.pop(did, None)
print(f"\nDeduplicated {len(dropped_ids)} duplicate field-star entries: {dropped_ids}")
print(f"Unique verified same-exposure Cam 3 stars: {len(star_df)}")

# Add distance to target on Cam 3 (arcsec, using 0.20168"/pix) and implied r=5 pix zero-point (linearity diagnostic!)
t_row = star_df[star_df["role_source"] == "TARGET"].iloc[0]
tx_full, ty_full = float(t_row["x_full_cam3"]), float(t_row["y_full_cam3"])
star_df["dist_to_target_arcsec"] = np.round(np.hypot(star_df["x_full_cam3"] - tx_full, star_df["y_full_cam3"] - ty_full) * 0.20168, 1)
star_df["zp_r5_check"] = np.round(star_df["kmag_2mass"] + 2.5 * np.log10(np.maximum(star_df["flux_r5_adu"], 1.0)), 3)

# Save updated clean catalog, stamps, and overlap proof receipt
star_df.to_csv(DATA_DIR / "cam3_same_exposure_stars.csv", index=False)
np.savez_compressed(DATA_DIR / "cam3_stamps_121x121_f32.npz", **stamps)
(RAW_DIR / "overlap_identity_check.json").write_text(json.dumps({
    "overlap_pairs": overlap_checks,
    "epic_211905604_refetch_bytes": len(r.content),
    "epic_211905604_sha256": hashlib.sha256(r.content).hexdigest(),
}, indent=2) + "\n")

# Print NON-TARGET table sorted by Kmag so we can inspect linearity, SNR, and catalog cuts before freezing PROTOCOL.md!
nt = star_df[star_df["role_source"] != "TARGET"].sort_values("kmag_2mass")
cols = ["star_id", "role_source", "dist_to_target_arcsec", "x_full_cam3", "y_full_cam3",
        "kmag_2mass", "j_minus_k", "bp_rp", "peak_raw_adu", "peak_snr", "zp_r5_check",
        "fwhm_mom_pix", "ruwe", "ipd_multi", "blended", "g3_nss_or_dup", "g4_nss", "nn_gaia_sep_as"]
pd.set_option("display.max_columns", 25)
pd.set_option("display.width", 240)
pd.set_option("display.max_rows", 60)
print("\n=== NON-TARGET SAME-EXPOSURE CAM 3 STAR POOL (sorted by 2MASS Kmag) ===")
print(nt[cols].to_string(index=False))
