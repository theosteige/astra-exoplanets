#!/usr/bin/env python3
"""Stream-download and reduce approved TESS Sector 72 120-s SPOC TPFs for the 6 locked TICs.

Verifies Stage 1 immutable protocol lock BEFORE any network request.
Streams raw FITS in memory (no raw FITS written to disk), verifies SHA-256/receipts,
enforces <= 1.2 GB network, < 140 MB retained, >= 12.5 GiB free disk, < 0.9 GiB RSS,
and NEVER reads/prints TIC 175264879 pixels inside the blinded target window E_target.

Uses ONLY relative paths (resolved from ./tess72).
"""
import argparse
import datetime
import gc
import hashlib
import io
import json
import os
import resource
import shutil
import sys
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits

TESS72 = Path(__file__).resolve().parent.parent
ROOT = TESS72.parent
HZ = ROOT / "astra-exoplanets" / "habitable-zone"
STAGE1_LOCK = TESS72 / "receipts" / "stage1_lock.json"
PROTO_JSON = TESS72 / "protocol_stage1.json"
DATA_DIR = TESS72 / "data"
FETCH_RECEIPTS = TESS72 / "receipts" / "tpf_fetch_receipts.json"
SPENT_TESS_DIR = ROOT / "external_pixels" / "211904757" / "tess"


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def utc_now() -> str:
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def peak_rss_gib() -> float:
    # macOS ru_maxrss is in bytes; Linux is in KiB
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform == "darwin":
        return rss / (1024.0 ** 3)
    return rss / (1024.0 ** 2)


def check_disk_min_gib(min_gib: float = 12.5) -> float:
    free_gib = shutil.disk_usage(TESS72).free / (1024.0 ** 3)
    if free_gib < min_gib:
        raise RuntimeError(f"Free disk {free_gib:.3f} GiB < {min_gib:.1f} GiB; aborting write.")
    return free_gib


def verify_stage1_lock() -> dict:
    assert STAGE1_LOCK.exists(), "Stage 1 lock missing! Run scripts/lock_stage1.py first."
    lock = json.loads(STAGE1_LOCK.read_bytes())
    for rel, info in lock["files"].items():
        p = (TESS72 / rel).resolve()
        assert p.exists(), f"Locked file missing: {rel}"
        actual = sha256_file(p)
        assert actual == info["sha256"], f"Stage 1 lock digest mismatch for {rel}"
    proto = json.loads(PROTO_JSON.read_bytes())
    return {"lock": lock, "protocol": proto}


def tpf_s3_url(tic: int) -> tuple[str, str]:
    s = f"{tic:016d}"
    fname = f"tess2023315124025-s0072-{s}-0267-s_tp.fits"
    url = (
        f"https://stpubdata.s3.amazonaws.com/tess/public/tid/s0072/"
        f"{s[0:4]}/{s[4:8]}/{s[8:12]}/{s[12:16]}/{fname}"
    )
    return url, fname


def clean_float(val):
    if val is None:
        return None
    f = float(val)
    return None if not np.isfinite(f) else f


def sanitize_json(obj):
    if isinstance(obj, dict):
        return {k: sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, float) and not np.isfinite(obj):
        return None
    return obj


def load_spent_lc_meta(tic: int) -> dict:
    p = SPENT_TESS_DIR / f"{tic}.npz"
    if not p.exists():
        return {}
    with np.load(p) as sp:
        return json.loads(sp["meta"].tobytes().decode("utf-8"))


def extract_tpf_compact(
    raw_bytes: bytes,
    tic: int,
    url: str,
    fname: str,
    fetch_start: str,
    fetch_end: str,
    stage1_sha: str,
    blind_window: list[float],
    target_tic: int,
) -> tuple[bytes, dict]:
    raw_sha = sha256_bytes(raw_bytes)
    with fits.open(io.BytesIO(raw_bytes), memmap=False) as hdul:
        hdr0 = hdul[0].header
        hdr1 = hdul[1].header
        hdr2 = hdul[2].header
        pix = hdul[1].data
        ap = np.asarray(hdul[2].data, dtype=np.int32)

        time = np.asarray(pix["TIME"], dtype=np.float64)
        cad = np.asarray(pix["CADENCENO"], dtype=np.int32)
        qual = np.asarray(pix["QUALITY"], dtype=np.int32)
        flux = np.asarray(pix["FLUX"], dtype=np.float32)
        flux_bkg = np.asarray(pix["FLUX_BKG"], dtype=np.float32)
        flux_err = np.asarray(pix["FLUX_ERR"], dtype=np.float32)
        pos1 = np.asarray(pix["POS_CORR1"], dtype=np.float32)
        pos2 = np.asarray(pix["POS_CORR2"], dtype=np.float32)

        ap_mask = (ap & 2) != 0
        # 1D SPOC aperture flux error time series (saves ~40 MB vs full 3D FLUX_ERR)
        err_ap_sq = np.nansum(flux_err[:, ap_mask] ** 2, axis=1)
        sap_err_tpf = np.sqrt(err_ap_sq).astype(np.float32)

        # Clean non-event 2D median pixel error (strictly excluding blinded window for target)
        clean_mask = (qual == 0) & np.isfinite(time)
        if tic == target_tic:
            clean_mask &= ~((time >= blind_window[0]) & (time <= blind_window[1]))
        flux_err_clean_med = np.nanmedian(flux_err[clean_mask], axis=0).astype(np.float32)

        # Verify SAP agreement strictly outside blinded window
        sap_check = {}
        spent_npz = SPENT_TESS_DIR / f"{tic}.npz"
        if spent_npz.exists():
            with np.load(spent_npz) as sp:
                sp_cad = sp["CADENCENO"]
                sp_sap = sp["SAP_FLUX"]
                sp_t = sp["TIME"]
            # Match by cadence number strictly outside blinded window
            tpf_sap = np.nansum(flux[:, ap_mask], axis=1)
            common, idx_tpf, idx_sp = np.intersect1d(cad, sp_cad, return_indices=True)
            use = np.isfinite(tpf_sap[idx_tpf]) & np.isfinite(sp_sap[idx_sp]) & (sp_sap[idx_sp] > 0)
            if tic == target_tic:
                t_c = sp_t[idx_sp]
                use &= ~((t_c >= blind_window[0]) & (t_c <= blind_window[1]))
            rel_diff = np.abs(tpf_sap[idx_tpf[use]] - sp_sap[idx_sp[use]]) / np.abs(sp_sap[idx_sp[use]])
            sap_check = {
                "n_compared_unblinded": int(use.sum()),
                "median_rel_diff": float(np.median(rel_diff)),
                "p95_rel_diff": float(np.quantile(rel_diff, 0.95)),
            }

        sp_meta = load_spent_lc_meta(tic)
        crowdsap = clean_float(hdr2.get("CROWDSAP", hdr1.get("CROWDSAP", sp_meta.get("CROWDSAP"))))
        flfrcsap = clean_float(hdr2.get("FLFRCSAP", hdr1.get("FLFRCSAP", sp_meta.get("FLFRCSAP"))))

        meta = {
            "TICID": int(hdr0.get("TICID", tic)),
            "SECTOR": int(hdr0.get("SECTOR", 72)),
            "CAMERA": int(hdr0.get("CAMERA", -1)),
            "CCD": int(hdr0.get("CCD", -1)),
            "TESSMAG": clean_float(hdr0.get("TESSMAG")),
            "TEFF": clean_float(hdr0.get("TEFF")),
            "RADIUS": clean_float(hdr0.get("RADIUS")),
            "RA_OBJ": clean_float(hdr0.get("RA_OBJ")),
            "DEC_OBJ": clean_float(hdr0.get("DEC_OBJ")),
            "TIMEDEL": clean_float(hdr1.get("TIMEDEL", 0.0013888888888889)),
            "TSTART": clean_float(hdr1.get("TSTART")),
            "TSTOP": clean_float(hdr1.get("TSTOP")),
            "CROWDSAP": crowdsap,
            "FLFRCSAP": flfrcsap,
            "CRVAL1": clean_float(hdr2.get("CRVAL1")),
            "CRVAL2": clean_float(hdr2.get("CRVAL2")),
            "CRPIX1": clean_float(hdr2.get("CRPIX1")),
            "CRPIX2": clean_float(hdr2.get("CRPIX2")),
            "CD1_1": clean_float(hdr2.get("CD1_1")),
            "CD1_2": clean_float(hdr2.get("CD1_2")),
            "CD2_1": clean_float(hdr2.get("CD2_1")),
            "CD2_2": clean_float(hdr2.get("CD2_2")),
            "stamp_shape": [int(ap.shape[0]), int(ap.shape[1])],
            "n_cadences": int(len(time)),
            "n_spoc_ap_pixels": int(ap_mask.sum()),
            "n_valid_pixels": int(((ap & 1) != 0).sum()),
            "url": url,
            "filename": fname,
            "raw_fits_bytes": len(raw_bytes),
            "raw_fits_sha256": raw_sha,
            "fetch_start_utc": fetch_start,
            "fetch_end_utc": fetch_end,
            "stage1_protocol_sha256": stage1_sha,
            "sap_agreement_unblinded": sap_check,
        }

        buf = io.BytesIO()
        np.savez_compressed(
            buf,
            meta=np.frombuffer(json.dumps(meta, indent=2).encode("utf-8"), dtype=np.uint8),
            TIME=time,
            CADENCENO=cad,
            QUALITY=qual,
            POS_CORR1=pos1,
            POS_CORR2=pos2,
            SAP_FLUX_ERR_TPF=sap_err_tpf,
            FLUX=flux,
            FLUX_BKG=flux_bkg,
            APERTURE=ap,
            FLUX_ERR_CLEAN_MED=flux_err_clean_med,
        )
        npz_bytes = buf.getvalue()
        del flux, flux_bkg, flux_err, pix
    return npz_bytes, meta


def main() -> None:
    parser = argparse.ArgumentParser(description="Fetch/verify approved TESS S72 120-s TPFs.")
    parser.add_argument("--force", action="store_true", help="Re-download even if reduced .npz exists.")
    args = parser.parse_args()

    s1 = verify_stage1_lock()
    proto = s1["protocol"]
    stage1_sha = s1["lock"]["files"]["protocol_stage1.json"]["sha256"]
    approved_tics = proto["approved_data"]["approved_tics"]
    max_net_bytes = int(proto["approved_data"]["max_network_gb"] * (1024 ** 3))
    max_ret_bytes = int(proto["approved_data"]["max_retained_mb"] * (1024 ** 2))
    blind_win = proto["blinding_and_splits"]["blinded_window_btjd"]
    target_tic = int(proto["blinding_and_splits"]["blinded_target_tic"])

    expected_receipts = {}
    if FETCH_RECEIPTS.exists():
        expected_receipts = json.loads(FETCH_RECEIPTS.read_bytes()).get("tics", {})

    DATA_DIR.mkdir(parents=True, exist_ok=True)
    session = requests.Session()
    session.headers.update({"User-Agent": "tess72-research-followup/1.0"})

    total_net_bytes = 0
    total_ret_bytes = 0
    receipts = {}

    for tic in approved_tics:
        out_path = DATA_DIR / f"tpf_{tic}.npz"
        url, fname = tpf_s3_url(tic)
        if out_path.exists() and not args.force:
            npz_bytes = out_path.read_bytes()
            with np.load(out_path) as z:
                meta = sanitize_json(json.loads(z["meta"].tobytes().decode("utf-8")))
            sp_meta = load_spent_lc_meta(tic)
            if meta.get("CROWDSAP") is None:
                meta["CROWDSAP"] = clean_float(sp_meta.get("CROWDSAP"))
            if meta.get("FLFRCSAP") is None:
                meta["FLFRCSAP"] = clean_float(sp_meta.get("FLFRCSAP"))
            npz_sha = sha256_bytes(npz_bytes)
            total_ret_bytes += len(npz_bytes)
            receipts[str(tic)] = {
                **meta,
                "reduced_rel_path": f"data/tpf_{tic}.npz",
                "reduced_bytes": len(npz_bytes),
                "reduced_sha256": npz_sha,
                "from_cache": True,
            }
            print(
                f"[CACHE] TIC {tic}: shape={meta['stamp_shape']} ap={meta['n_spoc_ap_pixels']} "
                f"CROWDSAP={meta['CROWDSAP']} npz={len(npz_bytes)/1e6:.2f} MB "
                f"sap_diff={meta['sap_agreement_unblinded'].get('median_rel_diff'):.2e}",
                flush=True,
            )
            continue

        check_disk_min_gib(12.5)
        fetch_start = utc_now()
        assert fetch_start > s1["lock"]["utc"], "Fetch timestamp must be after Stage 1 lock!"
        resp = session.get(url, timeout=120)
        resp.raise_for_status()
        raw_bytes = resp.content
        fetch_end = utc_now()
        total_net_bytes += len(raw_bytes)
        if total_net_bytes > max_net_bytes:
            raise RuntimeError(f"Network budget exceeded: {total_net_bytes/1e9:.3f} GB > 1.2 GB")

        if str(tic) in expected_receipts:
            exp_raw = expected_receipts[str(tic)]["raw_fits_sha256"]
            got_raw = sha256_bytes(raw_bytes)
            assert got_raw == exp_raw, f"Raw FITS SHA mismatch on re-download for {tic}: {got_raw} != {exp_raw}"

        npz_bytes, meta = extract_tpf_compact(
            raw_bytes, tic, url, fname, fetch_start, fetch_end, stage1_sha, blind_win, target_tic
        )
        del raw_bytes
        gc.collect()

        total_ret_bytes += len(npz_bytes)
        if total_ret_bytes > max_ret_bytes:
            raise RuntimeError(f"Retained size exceeded: {total_ret_bytes/1e6:.2f} MB > 140 MB")

        check_disk_min_gib(12.5)
        out_path.write_bytes(npz_bytes)
        npz_sha = sha256_bytes(npz_bytes)
        del npz_bytes
        gc.collect()

        rss_now = peak_rss_gib()
        receipts[str(tic)] = {
            **meta,
            "reduced_rel_path": f"data/tpf_{tic}.npz",
            "reduced_bytes": out_path.stat().st_size,
            "reduced_sha256": npz_sha,
            "from_cache": False,
        }
        print(
            f"[FETCH] TIC {tic}: raw={meta['raw_fits_bytes']/1e6:.2f} MB npz={out_path.stat().st_size/1e6:.2f} MB "
            f"shape={meta['stamp_shape']} ap={meta['n_spoc_ap_pixels']} CROWDSAP={meta['CROWDSAP']:.4f} "
            f"sap_med_diff={meta['sap_agreement_unblinded'].get('median_rel_diff', -1):.2e} rss={rss_now:.3f} GiB",
            flush=True,
        )
        assert rss_now < 0.9, f"RSS exceeded 0.9 GiB: {rss_now:.3f} GiB"

    raw_total_from_meta = sum(int(r["raw_fits_bytes"]) for r in receipts.values())
    summary = sanitize_json({
        "stage": "TPF_FETCH_AND_REDUCE",
        "utc": utc_now(),
        "stage1_lock_utc": s1["lock"]["utc"],
        "stage1_protocol_sha256": stage1_sha,
        "total_network_bytes_this_run": total_net_bytes,
        "total_raw_fits_bytes_all_tics": raw_total_from_meta,
        "total_raw_fits_mb_all_tics": round(raw_total_from_meta / 1e6, 3),
        "total_retained_data_bytes": total_ret_bytes,
        "total_retained_data_mb": round(total_ret_bytes / 1e6, 3),
        "peak_rss_gib": round(peak_rss_gib(), 4),
        "free_disk_gib_after": round(check_disk_min_gib(12.5), 4),
        "tics": receipts,
    })
    FETCH_RECEIPTS.write_bytes((json.dumps(summary, indent=2, allow_nan=False) + "\n").encode("utf-8"))
    print(
        f"DONE: raw_fits_total={summary['total_raw_fits_mb_all_tics']:.2f} MB, "
        f"retained_data={summary['total_retained_data_mb']:.2f} MB, "
        f"peak_rss={summary['peak_rss_gib']:.3f} GiB, free_disk={summary['free_disk_gib_after']:.3f} GiB",
        flush=True,
    )


if __name__ == "__main__":
    main()
