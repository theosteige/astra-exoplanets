"""
Step 4: Stream NEWFIRM instcal image (ooi) and dqmask (ood) files one-by-one from
NOIRLab Astro Data Archive, extract compact 51x51 cutouts for all frozen non-target
controls into control_cutouts_<tier>.npz, seal the target cutout untouched into
target_sealed_<tier>.npz (printing ZERO target pixel values), and immediately delete
each raw .fits.fz file so peak scratch stays <= 30 MB.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time

sys.path.insert(0, str(Path(__file__).resolve().parent))
import net_guard

DATA_DIR = Path("newfirm211/data")
RAW_META = Path("newfirm211/raw_meta")
SCRATCH = Path("newfirm211/scratch")
SCRATCH.mkdir(parents=True, exist_ok=True)

TGT_ID = 660995883467817472
HALF_BOX = 25  # 51x51 cutouts (20.4" x 20.4")
STRIP_KEYS = {"NOCPIE", "NOCAOE", "NOCOAE", "OBSERVER", "TELOP", "DTPIAFFL"}


def approx_chip_xy_vec(hdr, ra_deg: np.ndarray, dec_deg: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    crval1 = float(hdr["CRVAL1"])
    crval2 = float(hdr["CRVAL2"])
    crpix1 = float(hdr["CRPIX1"])
    crpix2 = float(hdr["CRPIX2"])
    M = np.array([
        [float(hdr["CD1_1"]), float(hdr["CD1_2"])],
        [float(hdr["CD2_1"]), float(hdr["CD2_2"])],
    ], dtype=float)
    a0, d0 = math.radians(crval1), math.radians(crval2)
    a = np.radians(ra_deg)
    d = np.radians(dec_deg)
    cos_c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    xi = np.degrees(np.cos(d) * np.sin(a - a0) / cos_c)
    eta = np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / cos_c)
    Minv = np.linalg.inv(M)
    dx = Minv[0, 0] * xi + Minv[0, 1] * eta
    dy = Minv[1, 0] * xi + Minv[1, 1] * eta
    # FITS 1-indexed -> 0-indexed pixel coordinate
    return (crpix1 + dx) - 1.0, (crpix2 + dy) - 1.0


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for ch in iter(lambda: fh.read(65536), b""):
            h.update(ch)
    return h.hexdigest()


def extract_tier(tier: str, bands: list[str] | None = None):
    exps = pd.read_csv(DATA_DIR / "frozen_36_exposures.csv")
    exps = exps[exps["tier"] == tier].copy()
    if bands:
        exps = exps[exps["filter"].isin(bands)].copy()
    exps = exps.reset_index(drop=True)
    cat = pd.read_csv(DATA_DIR / "frozen_control_catalog.csv")

    # Propagate catalog roughly to 2015.184 for cutout centering (exact propagation happens in astrometry!)
    t_ref = Time(2017.5, format="jyear", scale="tcb")
    t_obs = Time(57090.15, format="mjd", scale="utc")
    dt_yr = (t_obs.tcb.mjd - t_ref.tcb.mjd) / 365.25
    dec_rad = np.radians(cat["dec"].to_numpy())
    ra_15 = cat["ra"].to_numpy() + (cat["pmra"].fillna(0.0).to_numpy() * dt_yr / 3600000.0) / np.cos(dec_rad)
    dec_15 = cat["dec"].to_numpy() + (cat["pmdec"].fillna(0.0).to_numpy() * dt_yr / 365.25 / 3600000.0) * 365.25
    # Fix exact formula
    dec_15 = cat["dec"].to_numpy() + (cat["pmdec"].fillna(0.0).to_numpy() * dt_yr / 3600000.0)

    ctrl_imgs = []
    ctrl_dqs = []
    ctrl_meta_rows = []

    tgt_imgs = []
    tgt_dqs = []
    tgt_meta_rows = []

    receipts = []

    print(f"Streaming {len(exps)} exposures for tier={tier} (bands={bands or 'ALL'})...")
    for idx, r in exps.iterrows():
        ooi_name = r["archive_name"]
        ood_name = r["ood_archive_name"]
        chip_name = r["best_chip"]
        hdu_idx = int(chip_name[-1])

        ooi_tmp = SCRATCH / ooi_name
        ood_tmp = SCRATCH / ood_name
        try:
            ooi_rec = net_guard.stream_to_file(r["url"], ooi_tmp, note=f"stream_{tier}_{ooi_name}")
            ood_rec = net_guard.stream_to_file(r["ood_url"], ood_tmp, note=f"stream_{tier}_{ood_name}")

            with fits.open(ooi_tmp) as hdul_i, fits.open(ood_tmp) as hdul_d:
                h0 = hdul_i[0].header
                hi = hdul_i[hdu_idx].header
                img = np.asarray(hdul_i[hdu_idx].data, dtype=np.float32)
                dq = np.asarray(hdul_d[hdu_idx].data, dtype=np.uint16)

            ny, nx = img.shape
            x0_pred, y0_pred = approx_chip_xy_vec(hi, ra_15, dec_15)

            n_ctrl_this = 0
            n_tgt_this = 0
            for ci, crow in cat.iterrows():
                xc = float(x0_pred[ci])
                yc = float(y0_pred[ci])
                ix = int(round(xc))
                iy = int(round(yc))
                if ix - HALF_BOX < 0 or ix + HALF_BOX + 1 > nx or iy - HALF_BOX < 0 or iy + HALF_BOX + 1 > ny:
                    continue
                sub_img = img[iy - HALF_BOX : iy + HALF_BOX + 1, ix - HALF_BOX : ix + HALF_BOX + 1].copy()
                sub_dq = dq[iy - HALF_BOX : iy + HALF_BOX + 1, ix - HALF_BOX : ix + HALF_BOX + 1].copy()
                mrec = {
                    "archive_name": ooi_name,
                    "filter": r["filter"],
                    "chip": chip_name,
                    "mjd_obs": float(h0.get("MJD-OBS", r["mjd_obs"])),
                    "exptime": float(h0.get("EXPTIME", 10.0)),
                    "source_id": int(crow["source_id"]),
                    "role": str(crow["role"]),
                    "stratum": str(crow["stratum"]),
                    "x_origin": ix - HALF_BOX,
                    "y_origin": iy - HALF_BOX,
                    "x_pred_0idx": round(xc, 4),
                    "y_pred_0idx": round(yc, 4),
                }
                if int(crow["source_id"]) == TGT_ID:
                    tgt_imgs.append(sub_img)
                    tgt_dqs.append(sub_dq)
                    tgt_meta_rows.append(mrec)
                    n_tgt_this += 1
                else:
                    ctrl_imgs.append(sub_img)
                    ctrl_dqs.append(sub_dq)
                    ctrl_meta_rows.append(mrec)
                    n_ctrl_this += 1

            # Extract sanitized header summary for astrometry & photometry
            wcs_dict = {
                k: hi[k]
                for k in (
                    "NAXIS1", "NAXIS2", "EXTNAME", "DETECTOR", "CTYPE1", "CTYPE2",
                    "CRVAL1", "CRVAL2", "CRPIX1", "CRPIX2", "CD1_1", "CD1_2", "CD2_1", "CD2_2",
                    "SKYMODE", "RAWBCKLV", f"MAGZERO{hdu_idx}", f"MAGZERR{hdu_idx}", f"SEEING{hdu_idx}",
                    f"SKYNOIS{hdu_idx}", "LINCOEFF",
                )
                if k in hi
            }
            p_dict = {
                k: h0[k]
                for k in (
                    "MJD-OBS", "MJDEND", "DATE-OBS", "EXPTIME", "NCOADD", "FSAMPLE", "GAIN",
                    "SATURATE", "AIRMASS", "ZD", "HA", "SEEING", "MAGZERO", "SKYBG", "SKYNOISE",
                    "FILTER", "SEQID", "RAWFILE", "BUNIT",
                )
                if k in h0 and k not in STRIP_KEYS
            }
            # Also save chip-level robust image stats (strictly excluding target 40x40 box!)
            receipts.append({
                "archive_name": ooi_name,
                "ood_archive_name": ood_name,
                "filter": r["filter"],
                "chip": chip_name,
                "ooi_url": ooi_rec["url"],
                "ooi_bytes": ooi_rec["bytes"],
                "ooi_sha256": ooi_rec["sha256"],
                "ood_url": ood_rec["url"],
                "ood_bytes": ood_rec["bytes"],
                "ood_sha256": ood_rec["sha256"],
                "n_ctrl_cutouts": n_ctrl_this,
                "n_tgt_cutouts": n_tgt_this,
                "dq_unique_bits_chip_sample": sorted(int(x) for x in np.unique(dq)),
                "primary_hdr": p_dict,
                "chip_hdr": wcs_dict,
            })
            print(
                f"  [{idx+1}/{len(exps)}] {ooi_name} ({r['filter']} {chip_name}): "
                f"n_ctrl={n_ctrl_this}, n_tgt_sealed={n_tgt_this}, dq_vals={sorted(int(x) for x in np.unique(dq))[:12]}, "
                f"cum_net={ood_rec['cum_bytes']/1e6:.1f} MB"
            )
        finally:
            if ooi_tmp.exists():
                ooi_tmp.unlink()
            if ood_tmp.exists():
                ood_tmp.unlink()

    suffix = tier.lower()
    if bands:
        suffix += "_" + "_".join(sorted(bands))

    ctrl_npz = DATA_DIR / f"control_cutouts_{suffix}.npz"
    np.savez_compressed(
        ctrl_npz,
        imgs=np.asarray(ctrl_imgs, dtype=np.float32),
        dqs=np.asarray(ctrl_dqs, dtype=np.uint16),
    )
    pd.DataFrame(ctrl_meta_rows).to_csv(DATA_DIR / f"control_cutouts_{suffix}_index.csv", index=False)

    tgt_npz = DATA_DIR / f"target_sealed_{suffix}.npz"
    np.savez_compressed(
        tgt_npz,
        imgs=np.asarray(tgt_imgs, dtype=np.float32),
        dqs=np.asarray(tgt_dqs, dtype=np.uint16),
    )
    pd.DataFrame(tgt_meta_rows).to_csv(DATA_DIR / f"target_sealed_{suffix}_index.csv", index=False)

    rec_path = RAW_META / f"cutout_receipts_{suffix}.json"
    rec_path.write_text(json.dumps(receipts, indent=2) + "\n")

    print(f"\nSaved non-target controls: {ctrl_npz} ({ctrl_npz.stat().st_size/1e6:.2f} MB, N={len(ctrl_imgs)})")
    print(f"Saved SEALED target:       {tgt_npz} ({tgt_npz.stat().st_size/1e6:.3f} MB, N={len(tgt_imgs)}, sha256={sha256_file(tgt_npz)})")
    print(f"Free disk: {net_guard.check_disk_floor():.2f} GiB")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--tier", required=True, choices=["TIER1A_PROBE", "TIER1B_FULL"])
    ap.add_argument("--bands", nargs="*", default=None)
    args = ap.parse_args()
    extract_tier(args.tier, args.bands)
