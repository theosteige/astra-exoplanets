"""Step 6 (PIXEL_POST_LOCK):
Verifies protocol.lock.json SHA-256, then downloads each in-scope 2006/2009 Praesepe:2_3:1_0
WSA UKIDSSDR11PLUS RICE-compressed FITS file ONE AT A TIME into a transient temp directory,
verifies CAMNUM == 2 and full provenance headers, extracts:
  1) Strictly non-target control stamps (41 stars) -> ./wfcam06/data/nontarget_control_stamps_f32.npz
  2) Sealed target stamps (EPIC 211904757, ZERO inspection/stats printed) -> ./wfcam06/data/target_sealed_stamps_f32.npz
and immediately deletes each transient FITS file to keep transient disk << 240 MiB and retained << 85 MiB.
"""

import hashlib
import json
import math
import os
import shutil
import sys
import tempfile
import warnings
from datetime import datetime, timezone

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from net_guard import (
    guarded_request,
    verify_protocol_lock,
    log_network_event,
    save_json,
    get_cumulative_network_bytes,
    check_disk_free,
    MAX_TOTAL_BYTES,
)

warnings.filterwarnings("ignore", category=FITSFixedWarning)

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW_META = os.path.join(BASE_DIR, "raw_meta")
DATA_DIR = os.path.join(BASE_DIR, "data")

IN_SCOPE_URLS = [
    ("K06",  1581972, "K", 40, 60, "http://wsa.roe.ac.uk/cgi-bin/fits_download.cgi?file=/disk03/wsa/ingest/fits/20061119_v1/w20061119_02439_sf_st.fit&MFID=1581972"),
    ("H06",  1584106, "H", 20, 30, "http://wsa.roe.ac.uk/cgi-bin/fits_download.cgi?file=/disk03/wsa/ingest/fits/20061119_v1/w20061119_02334_st.fit&MFID=1584106"),
    ("J09",  2448817, "J", 20, 30, "http://wsa.roe.ac.uk/cgi-bin/fits_download.cgi?file=/disk31/wsa/ingest/fits/20090503_v1/w20090503_00543_st.fit&MFID=2448817"),
    ("Y06",  1587808, "Y", 20, 30, "http://wsa.roe.ac.uk/cgi-bin/fits_download.cgi?file=/disk02/wsa/ingest/fits/20061120_v1/w20061120_02125_st.fit&MFID=1587808"),
    ("Z06",  1585478, "Z", 20, 30, "http://wsa.roe.ac.uk/cgi-bin/fits_download.cgi?file=/disk02/wsa/ingest/fits/20061120_v1/w20061120_02092_st.fit&MFID=1585478"),
    ("K06a", 1584063, "K", 40, 60, "http://wsa.roe.ac.uk/cgi-bin/fits_download.cgi?file=/disk03/wsa/ingest/fits/20061119_v1/w20061119_02439_sf.fit&MFID=1584063"),
    ("K06b", 1584581, "K", 40, 60, "http://wsa.roe.ac.uk/cgi-bin/fits_download.cgi?file=/disk03/wsa/ingest/fits/20061119_v1/w20061119_02443_sf.fit&MFID=1584581"),
]

HEADER_KEYS_TO_RECORD = (
    "OBJECT", "PROJECT", "FILTER", "UTDATE", "DATE-OBS", "DATE-END", "MJD-OBS",
    "OBSNUM", "GRPNUM", "TILENUM", "EXPTIME", "EXP_TIME", "NJITTER", "NUSTEP",
    "AMSTART", "AMEND", "CSOTAU", "Z7", "Z8", "Z11", "AAMP", "APHI", "TAMP", "TPHI",
    "CAMNUM", "DETECTID", "GAIN", "READNOIS", "SEEING", "ELLIPTIC", "SKYLEVEL", "SKYNOISE",
    "MAGZPT", "MAGZRR", "SATURATE", "CTYPE1", "CTYPE2", "CRPIX1", "CRPIX2",
    "CRVAL1", "CRVAL2", "CD1_1", "CD1_2", "CD2_1", "CD2_2", "PV2_1", "PV2_2", "PV2_3",
    "STDCRMS", "NUMBRMS", "PROV0000", "PROV0001", "PROV0002", "PROV0003", "PROV0004",
)


def stream_download_fits(url: str, dst_path: str, note: str) -> tuple[int, str]:
    cum_before = get_cumulative_network_bytes()
    resp = guarded_request("GET", url, mode="PIXEL_POST_LOCK", note=note, timeout=240, stream=True)
    resp.raise_for_status()
    h = hashlib.sha256()
    nbytes = 0
    with open(dst_path, "wb") as f:
        for chunk in resp.iter_content(chunk_size=1 << 18):
            if chunk:
                f.write(chunk)
                h.update(chunk)
                nbytes += len(chunk)
                if nbytes > 220 * 1024 * 1024:
                    raise RuntimeError(f"Single transient FITS exceeded 220 MiB cap: {nbytes} B")
                if cum_before + nbytes > MAX_TOTAL_BYTES:
                    raise RuntimeError(f"Network budget exceeded during stream: {cum_before + nbytes} B")
    log_network_event("PIXEL_POST_LOCK", "GET", resp.url, resp.status_code, nbytes, note=note)
    return nbytes, h.hexdigest()


def extract_stamp(img: np.ndarray, x_f: float, y_f: float, half: int) -> tuple[np.ndarray, int, int]:
    ny, nx = img.shape
    ix = int(round(x_f))
    iy = int(round(y_f))
    sz = 2 * half + 1
    stamp = np.full((sz, sz), np.nan, dtype=np.float32)
    x0 = max(0, ix - half)
    x1 = min(nx, ix + half + 1)
    y0 = max(0, iy - half)
    y1 = min(ny, iy + half + 1)
    stamp[y0 - (iy - half):y1 - (iy - half), x0 - (ix - half):x1 - (ix - half)] = img[y0:y1, x0:x1]
    return stamp, ix - half, iy - half


def main():
    print("=== STEP 6: STREAM WSA CAM2 FITS & EXTRACT SEPARATED CONTROL / SEALED-TARGET STAMPS ===", flush=True)
    lock = verify_protocol_lock()
    print(f"Protocol lock verified: sha256={lock['protocol_sha256'][:16]}...", flush=True)
    free_gib = check_disk_free()
    print(f"Free disk: {free_gib:.2f} GiB", flush=True)

    cat = pd.read_csv(os.path.join(DATA_DIR, "cam2_frozen_catalog.csv"))
    ctrl = cat[cat["role"] != "TARGET_BLIND"].copy().reset_index(drop=True)
    tgt = cat[cat["role"] == "TARGET_BLIND"].copy().reset_index(drop=True)
    assert len(tgt) == 1, f"Expected 1 target row, got {len(tgt)}"
    print(f"Catalog loaded: {len(ctrl)} non-target controls + 1 sealed target", flush=True)

    ctrl_stamps = {}
    tgt_stamps = {}
    frame_receipts = {}
    ctrl_origins = {}
    tgt_origins = {}

    tmp_dir = tempfile.mkdtemp(prefix="wfcam06_fits_")
    try:
        for lbl, mfid, filt_exp, half_c, half_t, url in IN_SCOPE_URLS:
            check_disk_free()
            tmp_fits = os.path.join(tmp_dir, f"{lbl}_{mfid}.fit")
            nbytes, sha_fits = stream_download_fits(url, tmp_fits, note=f"WSA {lbl} mfid={mfid} full FITS")
            print(f"\n[{lbl}] Downloaded {nbytes/1e6:.2f} MiB (sha256={sha_fits[:16]}...)", flush=True)

            with fits.open(tmp_fits) as hdul:
                pri_hdr = hdul[0].header
                # Locate CAMNUM == 2 extension explicitly
                cam2_hdu = None
                cam2_idx = None
                for idx, hdu in enumerate(hdul):
                    if idx == 0:
                        continue
                    if int(hdu.header.get("CAMNUM", -1)) == 2:
                        cam2_hdu = hdu
                        cam2_idx = idx
                        break
                if cam2_hdu is None:
                    raise RuntimeError(f"CAMNUM=2 not found in {lbl} ({mfid})")

                hdr = cam2_hdu.header
                img = np.asarray(cam2_hdu.data, dtype=np.float32)
                ny, nx = img.shape
                w = WCS(hdr)
                mjd_obs = float(pri_hdr.get("MJD-OBS", hdr.get("MJD-OBS")))
                filt_h = str(pri_hdr.get("FILTER", hdr.get("FILTER", ""))).strip()
                obj_h = str(pri_hdr.get("OBJECT", "")).strip()
                proj_h = str(pri_hdr.get("PROJECT", "")).strip()
                assert filt_h == filt_exp, f"Filter mismatch: {filt_h} != {filt_exp}"
                assert "PRAESEPE:2_3:1_0" in obj_h.upper(), f"Unexpected OBJECT={obj_h}"

                rec_hdr = {}
                for k in HEADER_KEYS_TO_RECORD:
                    if k in hdr:
                        rec_hdr[k] = hdr[k] if not isinstance(hdr[k], (np.generic,)) else hdr[k].item()
                    elif k in pri_hdr:
                        rec_hdr[k] = pri_hdr[k] if not isinstance(pri_hdr[k], (np.generic,)) else pri_hdr[k].item()

                frame_receipts[lbl] = {
                    "mfid": mfid,
                    "url": url,
                    "fits_bytes": nbytes,
                    "fits_sha256": sha_fits,
                    "cam2_hdu_index_0idx": cam2_idx,
                    "shape": [int(ny), int(nx)],
                    "mjd_obs": mjd_obs,
                    "headers": rec_hdr,
                }
                print(
                    f"  Verified CAM2 (HDU {cam2_idx}): shape={nx}x{ny}, obj={obj_h}, proj={proj_h}, "
                    f"filt={filt_h}, MJD={mjd_obs:.5f}, SEEING={rec_hdr.get('SEEING')}, MAGZPT={rec_hdr.get('MAGZPT')}",
                    flush=True,
                )

                # Extract 41 non-target controls
                n_ok = 0
                for _, row in ctrl.iterrows():
                    sid = str(row["source_id"])
                    cosd = math.cos(math.radians(float(row["dec_ref"])))
                    dt_yr = (mjd_obs - float(row["mjd_ref"])) / 365.25
                    ra_ep = float(row["ra_ref"]) + (float(row["pmra"]) * dt_yr) / (3600000.0 * cosd)
                    dec_ep = float(row["dec_ref"]) + (float(row["pmdec"]) * dt_yr) / 3600000.0
                    xf, yf = w.all_world2pix(ra_ep, dec_ep, 0)
                    xf, yf = float(xf), float(yf)
                    st, x0, y0 = extract_stamp(img, xf, yf, half_c)
                    k = f"{lbl}_{sid}"
                    ctrl_stamps[k] = st
                    ctrl_origins[k] = {
                        "x0_full_0idx": int(x0),
                        "y0_full_0idx": int(y0),
                        "x_wcs_full_0idx": round(xf, 5),
                        "y_wcs_full_0idx": round(yf, 5),
                        "x_wcs_stamp_0idx": round(xf - x0, 5),
                        "y_wcs_stamp_0idx": round(yf - y0, 5),
                        "n_nan": int(np.isnan(st).sum()),
                    }
                    n_ok += 1
                print(f"  Extracted {n_ok} non-target control stamps (half={half_c})", flush=True)

                # Extract SEALED target stamp (ZERO target pixel statistics computed or printed!)
                trow = tgt.iloc[0]
                cosd = math.cos(math.radians(float(trow["dec_ref"])))
                dt_yr = (mjd_obs - float(trow["mjd_ref"])) / 365.25
                ra_ep = float(trow["ra_ref"]) + (float(trow["pmra"]) * dt_yr) / (3600000.0 * cosd)
                dec_ep = float(trow["dec_ref"]) + (float(trow["pmdec"]) * dt_yr) / 3600000.0
                xf, yf = w.all_world2pix(ra_ep, dec_ep, 0)
                xf, yf = float(xf), float(yf)
                st_t, x0_t, y0_t = extract_stamp(img, xf, yf, half_t)
                tgt_stamps[lbl] = st_t
                tgt_origins[lbl] = {
                    "x0_full_0idx": int(x0_t),
                    "y0_full_0idx": int(y0_t),
                    "x_wcs_full_0idx": round(xf, 5),
                    "y_wcs_full_0idx": round(yf, 5),
                    "x_wcs_stamp_0idx": round(xf - x0_t, 5),
                    "y_wcs_stamp_0idx": round(yf - y0_t, 5),
                }
                print(f"  Sealed target stamp saved untouched (WCS xy=({xf:.2f},{yf:.2f}), origin=({x0_t},{y0_t}))", flush=True)

            # Immediately remove transient FITS file!
            os.remove(tmp_fits)
            print(f"  Deleted transient {os.path.basename(tmp_fits)} (free={check_disk_free():.2f} GiB)", flush=True)

        p_ctrl = os.path.join(DATA_DIR, "nontarget_control_stamps_f32.npz")
        p_tgt = os.path.join(DATA_DIR, "target_sealed_stamps_f32.npz")
        np.savez_compressed(p_ctrl, **ctrl_stamps)
        np.savez_compressed(p_tgt, **tgt_stamps)

        sha_rec = save_json(os.path.join(RAW_META, "wsa_fits_header_receipts.json"), {
            "mode": "PIXEL_POST_LOCK",
            "generated_utc": datetime.now(timezone.utc).isoformat(),
            "protocol_sha256": lock["protocol_sha256"],
            "cumulative_network_bytes": get_cumulative_network_bytes(),
            "frames": frame_receipts,
            "control_origins": ctrl_origins,
            "target_origins_wcs_only": tgt_origins,
        })
        print(
            f"\nDone! Control stamps: {os.path.getsize(p_ctrl)/1e6:.2f} MB | "
            f"Sealed target stamps: {os.path.getsize(p_tgt)/1e6:.2f} MB | "
            f"Total network: {get_cumulative_network_bytes()/1e6:.2f} MB | "
            f"Receipts sha256={sha_rec[:16]}...",
            flush=True,
        )
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
