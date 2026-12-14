"""Stage 2/3 bounded Sinistro stamp retrieval.

Strictly guards phase access:
  - 'train' requires verified Stage 1 pre_retrieval_manifest.json SHA256.
  - 'closed' requires BOTH Stage 1 SHA256 AND verified Stage 2 pre_unblind_lock.json SHA256.
Never writes full FITS files, signed URLs, tokens, or local filesystem paths to disk.
Paces every HTTP request at >= 1.68 s (<= 0.595 req/s < 0.65 req/s).
"""
import gc
import hashlib
import io
import json
import sys
import time
from pathlib import Path
from urllib.parse import urlparse

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.wcs import WCS

from common import (
    ALLOWED_S3_HOSTS,
    DATA,
    LCO_FRAMES_URL,
    PACE_SEC,
    PROTO,
    RECEIPTS,
    emit_json,
    peak_rss_mb,
    sha256_bytes,
    sha256_file,
    stamp_digest,
    utc_now,
    write_immutable,
)
from plan_control import TARGET_GAIA_DR3, verify_stage1

STAGE1_SEAL = "a365baaad5ee982bbfe031d553609156506b3729c819cf743d8a1bff8fd766cc"
STAMP_HALF = 36  # 73x73 pixel cutouts around predeclared target + comparison stars
HEADER_KEYS = (
    "DATE-OBS",
    "WCSERR",
    "CCDSUM",
    "CRVAL1",
    "CRVAL2",
    "GAIN",
    "RDNOISE",
    "SATURATE",
    "L1FWHM",
    "AIRMASS",
    "SKYBRITE",
    "MOONILLF",
    "MOONDIST",
    "MJD-OBS",
    "EXPTIME",
    "L1SKYBRTL",
    "L1SKYBR",
    "L1SKYSIG",
    "FOCOBOFF",
    "WMSHUMID",
    "WMSTEMP",
)


def verify_stage2_lock(proof: str) -> dict:
    lock_path = PROTO / "pre_unblind_lock.json"
    sha_path = PROTO / "pre_unblind_lock.sha256"
    assert lock_path.is_file() and sha_path.is_file(), "Stage 2 pre-unblind lock missing!"
    actual = sha256_file(lock_path)
    recorded = sha_path.read_text().strip().split()[0]
    assert actual == recorded == proof, f"Stage 2 lock SHA mismatch: {actual} vs {proof}"
    lock = json.loads(lock_path.read_bytes())
    assert lock["stage1_seal_sha256"] == STAGE1_SEAL
    for rel, expected in lock["inputs_sha256"].items():
        got = sha256_file(Path(rel))
        assert got == expected, f"Locked file changed since Stage 2 seal: {rel}"
    return lock


def check_allocation(frame_id: int, phase: str, proof: str = None):
    h1, _ = verify_stage1()
    assert h1 == STAGE1_SEAL, f"Stage 1 seal mismatch: {h1}"
    fids = json.loads((PROTO / "frame_ids.json").read_bytes())
    frames = pd.read_csv(PROTO / "frames.csv")
    roster = pd.read_csv(PROTO / "positions.csv")
    sub = frames[frames["id"] == int(frame_id)]
    assert len(sub) == 1, f"Frame {frame_id} not in frames.csv"
    row = sub.iloc[0]
    assert row["role"] == phase, f"Frame {frame_id} role={row['role']} != requested {phase}"
    if phase == "train":
        assert int(frame_id) in fids["train_ids"]
        assert float(row["pred_loss_ppm"]) == 0.0
    elif phase == "closed":
        assert int(frame_id) in fids["closed_ids"]
        assert proof is not None, "Refusing to access closed frames without Stage 2 proof SHA256!"
        lock = verify_stage2_lock(proof)
        assert sorted(lock["closed_ids"]) == sorted(fids["closed_ids"])
    else:
        raise ValueError(f"Unsupported phase: {phase}")
    return row, roster


def _paced_get(url: str, timeout, last_t: list):
    wait = PACE_SEC - (time.monotonic() - last_t[0])
    if wait > 0:
        time.sleep(wait)
    last_t[0] = time.monotonic()
    return requests.get(url, timeout=timeout, allow_redirects=False)


def fetch_one_frame(frame_id: int, phase: str, proof: str, last_t: list):
    row, roster = check_allocation(frame_id, phase, proof)
    meta_url = f"{LCO_FRAMES_URL}{int(frame_id)}/"
    r_meta = _paced_get(meta_url, timeout=(10, 30), last_t=last_t)
    assert r_meta.status_code == 200, f"Metadata HTTP {r_meta.status_code} for {frame_id}"
    z = r_meta.json()

    # Cross-check metadata against sealed Stage 1 frame table
    for k in ("id", "basename", "SITEID", "RLEVEL", "OBJECT", "INSTRUME", "FILTER", "PROPID", "DATE_OBS"):
        assert str(z[k]) == str(row[k]), f"Mismatch on {k} for {frame_id}: {z[k]} vs {row[k]}"
    assert abs(float(z["EXPTIME"]) - float(row["EXPTIME"])) < 0.05
    assert pd.to_datetime(z["public_date"], utc=True, format="ISO8601") < pd.Timestamp(utc_now())

    # Validate signed S3 URL strictly in memory; NEVER persist signed_url anywhere
    signed_url = z["url"]
    parsed = urlparse(signed_url)
    assert parsed.scheme == "https" and parsed.hostname in ALLOWED_S3_HOSTS, parsed.hostname

    t_start = utc_now()
    try:
        r_img = _paced_get(signed_url, timeout=(15, 120), last_t=last_t)
        assert r_img.status_code == 200, f"Image HTTP {r_img.status_code}"
        raw = r_img.content
        etag = r_img.headers.get("ETag", "").strip('"')
    except Exception as exc:
        # Never leak signed URL in exception traceback
        raise RuntimeError(f"Image fetch error for frame {frame_id}: {type(exc).__name__}") from None
    finally:
        signed_url = ""
        del z

    t_end = utc_now()
    md5_hex = hashlib.md5(raw).hexdigest()
    sha_hex = sha256_bytes(raw)
    if len(etag) == 32:
        assert md5_hex == etag, f"MD5/ETag mismatch for {frame_id}"

    # Extract only 73x73 cutouts around predeclared target + comparison stars
    with fits.open(io.BytesIO(raw), memmap=False, lazy_load_hdus=True) as hdul:
        h = hdul["SCI"].header
        shape = hdul["SCI"].shape
        assert h.get("WCSERR") == 0, f"WCSERR={h.get('WCSERR')} on {frame_id}"
        assert shape[0] >= 1000 and shape[1] >= 1000 and hdul["BPM"].shape == shape, shape
        assert float(h["GAIN"]) > 0.0
        w = WCS(h).celestial
        loc = w.all_world2pix(roster[["a23", "d23"]].to_numpy(float), 0)
        ij = np.rint(loc).astype(int)
        ny, nx = shape
        keep = (
            (ij[:, 0] >= STAMP_HALF)
            & (ij[:, 0] <= nx - 1 - STAMP_HALF)
            & (ij[:, 1] >= STAMP_HALF)
            & (ij[:, 1] <= ny - 1 - STAMP_HALF)
        )
        ij = ij[keep]
        loc = loc[keep]

        sci_plane = hdul["SCI"].data
        bpm_plane = hdul["BPM"].data
        sci_boxes = np.stack(
            [sci_plane[y - STAMP_HALF : y + STAMP_HALF + 1, x - STAMP_HALF : x + STAMP_HALF + 1] for x, y in ij]
        ).astype("<f4")
        bpm_boxes = np.stack(
            [bpm_plane[y - STAMP_HALF : y + STAMP_HALF + 1, x - STAMP_HALF : x + STAMP_HALF + 1] for x, y in ij]
        ).astype("u1")
        del sci_plane, bpm_plane

        header_meta = {}
        for k in HEADER_KEYS:
            val = h.get(k)
            if isinstance(val, (np.generic,)):
                val = val.item()
            header_meta[k] = val

    stamps = {
        "sid": roster["source_id"].to_numpy("<i8")[keep],
        "xy": loc.astype("<f8"),
        "data": sci_boxes,
        "bpm": bpm_boxes,
    }
    assert int((stamps["sid"] == TARGET_GAIA_DR3).sum()) == 1, f"Target missing from stamps on {frame_id}"

    receipt = {
        "frame_id": int(frame_id),
        "basename": str(row["basename"]),
        "phase": phase,
        "public_date": str(row["public_date"]),
        "metadata_endpoint": meta_url,
        "stage1_seal_sha256": STAGE1_SEAL,
        "stage2_proof_sha256": proof,
        "start_utc": t_start,
        "end_utc": t_end,
        "fits_bytes": len(raw),
        "meta_bytes": len(r_meta.content),
        "fits_sha256": sha_hex,
        "fits_md5": md5_hex,
        "etag": etag,
        "n_stamps": int(keep.sum()),
        "target_present": True,
        "stamps_ordhash": stamp_digest(stamps),
        "header": header_meta,
    }
    del raw
    gc.collect()
    return stamps, receipt


def verify_saved_stamps(npz_path: Path, receipt: dict):
    with np.load(npz_path, allow_pickle=False) as a:
        assert a.files == ["sid", "xy", "data", "bpm"]
        assert stamp_digest(a) == receipt["stamps_ordhash"]


def obtain_phase(phase: str, proof: str = None):
    h1, _ = verify_stage1()
    assert h1 == STAGE1_SEAL
    if phase == "closed":
        verify_stage2_lock(proof)
    fids = json.loads((PROTO / "frame_ids.json").read_bytes())
    ids = fids["train_ids"] if phase == "train" else fids["closed_ids"]

    out_dir = DATA / phase
    rec_dir = RECEIPTS / phase
    out_dir.mkdir(parents=True, exist_ok=True)
    rec_dir.mkdir(parents=True, exist_ok=True)

    last_t = [0.0]
    total_fits_bytes = 0
    total_meta_bytes = 0
    for idx, fid in enumerate(ids, 1):
        npz_path = out_dir / f"{fid}.npz"
        rec_path = rec_dir / f"{fid}.json"
        if npz_path.exists() and rec_path.exists():
            rec = json.loads(rec_path.read_bytes())
            verify_saved_stamps(npz_path, rec)
            total_fits_bytes += rec["fits_bytes"]
            total_meta_bytes += rec["meta_bytes"]
            print(f"[{idx:2d}/{len(ids)}] CACHED {fid} stamps={rec['n_stamps']} fwhm={rec['header'].get('L1FWHM')}", flush=True)
            continue

        for attempt in range(3):
            try:
                stamps, rec = fetch_one_frame(fid, phase, proof, last_t)
                break
            except (RuntimeError, requests.RequestException) as exc:
                if attempt == 2:
                    raise
                print(f"  Retry {attempt+1} for {fid}: {exc}", flush=True)
                time.sleep(8 * (attempt + 1))

        tmp_npz = npz_path.with_suffix(".tmp.npz")
        np.savez_compressed(tmp_npz, **stamps)
        tmp_npz.replace(npz_path)
        rec["npz_bytes"] = npz_path.stat().st_size
        rec["npz_sha256"] = sha256_file(npz_path)
        write_immutable(rec_path, emit_json(rec))
        verify_saved_stamps(npz_path, rec)

        total_fits_bytes += rec["fits_bytes"]
        total_meta_bytes += rec["meta_bytes"]
        h = rec["header"]
        print(
            f"[{idx:2d}/{len(ids)}] {fid} ({phase}) stamps={rec['n_stamps']} "
            f"fwhm={h.get('L1FWHM')} air={h.get('AIRMASS')} foc={h.get('FOCOBOFF')} "
            f"mb={rec['fits_bytes']/1e6:.1f} rss={peak_rss_mb():.0f}MB",
            flush=True,
        )
        del stamps
        gc.collect()

    print(
        f"Phase '{phase}' complete: n={len(ids)}, transfer={(total_fits_bytes+total_meta_bytes)/1e6:.1f} MB, "
        f"peak_rss={peak_rss_mb():.1f} MB"
    )


if __name__ == "__main__":
    assert __debug__
    phase = sys.argv[1]
    proof = sys.argv[2] if len(sys.argv) > 2 else None
    obtain_phase(phase, proof)
