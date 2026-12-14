#!/usr/bin/env python3
"""Phase 3c: Stream-parse the three 1999-02-11 raw CFH12K mosaics (476857o.fits, 476869o.fits,
476881o.fits) one 17.2 MB CCD extension at a time directly from CADC HTTP stream WITHOUT writing
the 206 MB raw mosaics to disk (peak disk < 50 MB, peak RAM < 150 MB).

Audits all 12 CCD headers & footprints strictly on non-target Gaia DR4 stars, saves ONLY the
target-covering chip losslessly with RICE_1 (~4-5 MB each).
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS

sys.path.insert(0, str(Path(__file__).resolve().parent))
from net_guard import (
    LOG_PATH,
    MAX_TRANSFER_BYTES,
    _SESSION,
    _load_budget,
    _save_budget,
    _throttle,
    check_disk_guards,
    validate_url,
)

RAVEN_BASE = "https://cadc-west-01.canfar.net/raven/files/cadc:CFHT/"
RA_J2000 = 130.146463
DEC_J2000 = 18.796941
TARGET_SID = 660995883467817472


def verify_lock() -> dict:
    lock = json.loads(Path("cfh2000/protocol.lock.json").read_text())
    h = hashlib.sha256(Path("cfh2000/PROTOCOL.md").read_bytes()).hexdigest()
    assert h == lock["protocol_sha256"], "Protocol SHA-256 mismatch!"
    return lock


class StreamReader:
    def __init__(self, resp, budget_start: int):
        self.it = resp.iter_content(chunk_size=65536)
        self.buf = bytearray()
        self.eof = False
        self.hasher = hashlib.sha256()
        self.nbytes = 0
        self.budget_start = budget_start

    def read_exact(self, n: int) -> bytes:
        while len(self.buf) < n and not self.eof:
            try:
                chunk = next(self.it)
                if chunk:
                    self.nbytes += len(chunk)
                    if self.budget_start + self.nbytes > MAX_TRANSFER_BYTES:
                        raise RuntimeError("Transfer budget exceeded mid-stream")
                    self.hasher.update(chunk)
                    self.buf.extend(chunk)
            except StopIteration:
                self.eof = True
        if len(self.buf) < n:
            out = bytes(self.buf)
            self.buf.clear()
            return out
        out = bytes(self.buf[:n])
        del self.buf[:n]
        return out


def read_fits_header_from_stream(sr: StreamReader) -> fits.Header | None:
    blocks = []
    while True:
        blk = sr.read_exact(2880)
        if not blk:
            return None
        if len(blk) < 2880:
            raise EOFError(f"Truncated FITS header block ({len(blk)} bytes)")
        blocks.append(blk)
        # Check for END card at any 80-byte boundary in this block
        found_end = False
        for i in range(0, 2880, 80):
            if blk[i : i + 8] == b"END     ":
                found_end = True
                break
        if found_end:
            break
    raw_hdr = b"".join(blocks).decode("ascii", errors="replace")
    return fits.Header.fromstring(raw_hdr)


def check_chip_wcs(img: np.ndarray, hdr: fits.Header, gaia: pd.DataFrame) -> dict:
    ny, nx = img.shape
    try:
        w = WCS(hdr)
        tx, ty = w.all_world2pix(RA_J2000, DEC_J2000, 0)
        c_ra, c_dec = w.all_pix2world(nx / 2.0, ny / 2.0, 0)
        cra, cdec = w.all_pix2world([0, nx - 1, nx - 1, 0], [0, 0, ny - 1, ny - 1], 0)
    except Exception as e:
        return {"wcs_ok": False, "error": str(e)}

    # Check non-target bright Gaia stars (allowing up to 150 pix raw telescope pointing offset!)
    g_nt = gaia[(~gaia["is_target"]) & (gaia["phot_g_mean_mag"] < 16.0)]
    gx, gy = w.all_world2pix(g_nt["ra"].to_numpy(), g_nt["dec"].to_numpy(), 0)
    m = (gx >= 60) & (gx < nx - 60) & (gy >= 60) & (gy < ny - 60)
    gx_in, gy_in = gx[m], gy[m]
    hits_25 = 0
    hits_120 = 0
    n_test = min(len(gx_in), 20)
    if n_test > 0:
        sub = img[::4, ::4].astype(np.float64)
        med = float(np.nanmedian(sub))
        mad = max(float(1.4826 * np.nanmedian(np.abs(sub - med))), 1.0)
        for px, py in zip(gx_in[:n_test], gy_in[:n_test]):
            ix, iy = int(round(px)), int(round(py))
            p25 = img[max(0, iy - 25) : min(ny, iy + 26), max(0, ix - 25) : min(nx, ix + 26)] - med
            if np.max(p25) > 12.0 * mad:
                hits_25 += 1
            p120 = img[max(0, iy - 120) : min(ny, iy + 121), max(0, ix - 120) : min(nx, ix + 121)] - med
            if np.max(p120) > 12.0 * mad:
                hits_120 += 1

    inside = bool(0 <= tx < nx and 0 <= ty < ny)
    return {
        "wcs_ok": True,
        "wcs_center_radec": [float(c_ra), float(c_dec)],
        "wcs_ra_range": [float(np.min(cra)), float(np.max(cra))],
        "wcs_dec_range": [float(np.min(cdec)), float(np.max(cdec))],
        "wcs_target_j2000_pix": [float(tx), float(ty)],
        "wcs_target_inside": inside,
        "n_bright_gaia_tested": int(n_test),
        "n_bright_gaia_hits_25pix": int(hits_25),
        "n_bright_gaia_hits_120pix": int(hits_120),
    }


def stream_mosaic(filename: str, gaia: pd.DataFrame) -> dict:
    url = RAVEN_BASE + filename
    validate_url(url)
    check_disk_guards()
    budget = _load_budget()
    if budget["total_bytes"] >= MAX_TRANSFER_BYTES:
        raise RuntimeError("Transfer budget exceeded")

    _throttle()
    ts_utc = datetime.now(timezone.utc).isoformat()
    print(f"\n=== Streaming {filename} ({url}) ===")
    print("  Pre-stream disk:", check_disk_guards())

    resp = _SESSION.get(url, timeout=300, stream=True, allow_redirects=True)
    validate_url(resp.url)
    if resp.status_code != 200:
        raise RuntimeError(f"HTTP {resp.status_code} for {url}")

    sr = StreamReader(resp, budget["total_bytes"])
    chip_dir = Path("cfh2000/data/chips")
    chip_dir.mkdir(parents=True, exist_ok=True)
    stem = filename.split(".")[0]

    audit = {
        "filename": filename,
        "url": resp.url,
        "fetched_utc": ts_utc,
        "primary_header": {},
        "chips": [],
        "extracted_chips": [],
    }

    phdr = None
    hdu_idx = 0
    while True:
        hdr = read_fits_header_from_stream(sr)
        if hdr is None:
            break
        naxis = int(hdr.get("NAXIS", 0))
        bitpix = int(hdr.get("BITPIX", 8))
        nbytes_data = 0
        if naxis > 0:
            nelem = 1
            for ax in range(1, naxis + 1):
                nelem *= int(hdr.get(f"NAXIS{ax}", 0))
            nbytes_data = nelem * (abs(bitpix) // 8)
        pad = (2880 - (nbytes_data % 2880)) % 2880

        if hdu_idx == 0:
            phdr = hdr
            for k in (
                "OBSID", "EXPNUM", "OBJECT", "PI_NAME", "RUNID", "OBSERVER",
                "FILTER", "EXPTIME", "DARKTIME", "DATE-OBS", "UTC-OBS", "MJD-OBS",
                "AIRMASS", "TELFOCUS", "ROTANGLE", "RA", "DEC", "WRA", "WDEC",
                "SHUTOPEN", "SHUTCLOS",
            ):
                if k in phdr:
                    audit["primary_header"][k] = phdr[k]
            if nbytes_data + pad > 0:
                sr.read_exact(nbytes_data + pad)
        elif naxis == 2 and bitpix == 16:
            nx = int(hdr["NAXIS1"])
            ny = int(hdr["NAXIS2"])
            raw_bytes = sr.read_exact(nbytes_data)
            if pad > 0:
                sr.read_exact(pad)
            arr_i16 = np.frombuffer(raw_bytes, dtype=">i2").reshape((ny, nx))
            bzero = float(hdr.get("BZERO", 0.0))
            bscale = float(hdr.get("BSCALE", 1.0))
            # Convert to int32/uint16 for accurate pixel stats
            img_val = arr_i16.astype(np.int32) * int(round(bscale)) + int(round(bzero))

            wcs_chk = check_chip_wcs(img_val, hdr, gaia)
            tx, ty = wcs_chk.get("wcs_target_j2000_pix", [1e9, 1e9])
            dx_out = max(0.0, -tx, tx - (nx - 1))
            dy_out = max(0.0, -ty, ty - (ny - 1))
            dist_out = math.hypot(dx_out, dy_out)

            extname = str(hdr.get("EXTNAME", f"hdu{hdu_idx:02d}")).strip()
            chipid = hdr.get("CHIPID", hdr.get("IMAGEID"))
            ci = {
                "hdu_index": hdu_idx,
                "extname": extname,
                "chipid": chipid,
                "shape": [ny, nx],
                "bzero": bzero,
                "datasec": hdr.get("DATASEC"),
                "detsec": hdr.get("DETSEC"),
                "biassec": hdr.get("BIASSEC"),
                "exptime": hdr.get("EXPTIME", phdr.get("EXPTIME") if phdr else None),
                "mjd_obs": hdr.get("MJD-OBS", phdr.get("MJD-OBS") if phdr else None),
                "airmass": hdr.get("AIRMASS", phdr.get("AIRMASS") if phdr else None),
                "saturate": hdr.get("SATURATE"),
                "gain": hdr.get("GAIN"),
                "crval": [hdr.get("CRVAL1"), hdr.get("CRVAL2")],
                "crpix": [hdr.get("CRPIX1"), hdr.get("CRPIX2")],
                "cd": [hdr.get("CD1_1"), hdr.get("CD1_2"), hdr.get("CD2_1"), hdr.get("CD2_2")],
                "wcs_audit": wcs_chk,
            }
            audit["chips"].append(ci)
            print(
                f"  HDU {hdu_idx:2d} ({extname:6s}, chip={str(chipid):>2s}) "
                f"WCS_tgt=({tx:7.1f},{ty:7.1f}) in={wcs_chk.get('wcs_target_inside')} "
                f"dist_out={dist_out:6.1f} hits25={wcs_chk.get('n_bright_gaia_hits_25pix')}/{wcs_chk.get('n_bright_gaia_tested')} "
                f"cen=({wcs_chk.get('wcs_center_radec',[0,0])[0]:.3f},{wcs_chk.get('wcs_center_radec',[0,0])[1]:.3f})"
            )

            # Save ONLY the target-covering chip (dist_out <= 50 pix) to stay lean
            if dist_out <= 50.0:
                out_chip = chip_dir / f"{stem}_{extname.lower()}.fits.fz"
                hdr_out = hdr.copy()
                # Strip BZERO/BSCALE when saving uint16->int32 or preserve exact uint16 via BZERO=32768
                for pk in ("OBSID", "OBJECT", "EXPTIME", "MJD-OBS", "DATE-OBS", "UTC-OBS", "AIRMASS", "FILTER", "TELFOCUS", "ROTANGLE"):
                    if pk not in hdr_out and phdr is not None and pk in phdr:
                        hdr_out[pk] = phdr[pk]
                # Save as lossless RICE_1 uint16 (exact raw ADU counts!)
                for rk in ("XTENSION", "BITPIX", "NAXIS", "NAXIS1", "NAXIS2", "PCOUNT", "GCOUNT", "BZERO", "BSCALE"):
                    if rk in hdr_out:
                        del hdr_out[rk]
                comp = fits.CompImageHDU(data=img_val.astype(np.uint16), header=hdr_out, compression_type="RICE_1")
                fits.HDUList([fits.PrimaryHDU(), comp]).writeto(out_chip, overwrite=True)
                c_sha = hashlib.sha256(out_chip.read_bytes()).hexdigest()
                audit["extracted_chips"].append({
                    "hdu_index": hdu_idx,
                    "extname": extname,
                    "file": str(out_chip),
                    "bytes": out_chip.stat().st_size,
                    "sha256": c_sha,
                })
                print(f"  -> Saved {out_chip} ({out_chip.stat().st_size/1e6:.2f} MB)")
        else:
            if nbytes_data + pad > 0:
                sr.read_exact(nbytes_data + pad)
        hdu_idx += 1

    resp.close()
    audit["download_bytes"] = sr.nbytes
    audit["download_sha256"] = sr.hasher.hexdigest()

    budget["total_bytes"] += sr.nbytes
    budget["request_count"] += 1
    _save_budget(budget)
    with open(LOG_PATH, "a") as lf:
        lf.write(json.dumps({
            "utc": ts_utc,
            "method": "GET",
            "url": resp.url,
            "status_code": resp.status_code,
            "bytes": sr.nbytes,
            "sha256": audit["download_sha256"],
            "purpose": f"stream_mosaic_{filename}",
            "saved_to": [c["file"] for c in audit["extracted_chips"]],
            "cumulative_bytes": budget["total_bytes"],
        }) + "\n")
    print("  Post-stream disk:", check_disk_guards(), "cum_MB:", round(budget["total_bytes"] / 1e6, 2))
    return audit


def main() -> None:
    verify_lock()
    gaia = pd.read_parquet("cfh2000/data/gaia_dr4_field_cfh12k.parquet")
    gaia["is_target"] = gaia["source_id"] == TARGET_SID

    files = sys.argv[1:] if len(sys.argv) > 1 else [
        "476857o.fits",
        "476869o.fits",
        "476881o.fits",
    ]
    audit_path = Path("cfh2000/data/05_mosaic_chip_audit.json")
    all_audits = json.loads(audit_path.read_text()) if audit_path.exists() else {"mosaics": {}}

    for fn in files:
        all_audits["mosaics"][fn] = stream_mosaic(fn, gaia)
        all_audits["updated_utc"] = datetime.now(timezone.utc).isoformat()
        audit_path.write_text(json.dumps(all_audits, indent=2) + "\n")
    print(f"\nUpdated {audit_path}")


if __name__ == "__main__":
    main()
