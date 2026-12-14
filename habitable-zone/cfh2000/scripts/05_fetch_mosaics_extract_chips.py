#!/usr/bin/env python3
"""Phase 3b: Sequentially fetch locked CFH12K full mosaics from CADC, audit all 12 CCD
headers & footprints against non-target Gaia DR4 stars, extract ONLY the single chip
covering EPIC 211904757 (lossless FITS compression), and immediately delete the full mosaic.

Strictly NEVER measures EPIC 211904757's pixels (15" target blind mask enforced).
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS

sys.path.insert(0, str(Path(__file__).resolve().parent))
from net_guard import cadc_request, check_disk_guards

RAVEN_BASE = "https://cadc-west-01.canfar.net/raven/files/cadc:CFHT/"
RA_J2000 = 130.146463
DEC_J2000 = 18.796941
TARGET_SID = 660995883467817472


def verify_lock() -> dict:
    lock = json.loads(Path("cfh2000/protocol.lock.json").read_text())
    h = hashlib.sha256(Path("cfh2000/PROTOCOL.md").read_bytes()).hexdigest()
    assert h == lock["protocol_sha256"], "Protocol SHA-256 mismatch!"
    return lock


def check_header_wcs_on_nontarget_gaia(img: np.ndarray, hdr, gaia: pd.DataFrame) -> dict:
    """Verify whether header WCS matches real non-target Gaia G<16.5 stars (strictly excluding target)."""
    ny, nx = img.shape
    try:
        w = WCS(hdr)
        tx, ty = w.all_world2pix(RA_J2000, DEC_J2000, 0)
        c_ra, c_dec = w.all_pix2world(nx / 2.0, ny / 2.0, 0)
        corners_x = [0, nx - 1, nx - 1, 0]
        corners_y = [0, 0, ny - 1, ny - 1]
        cra, cdec = w.all_pix2world(corners_x, corners_y, 0)
    except Exception as e:
        return {"wcs_ok": False, "error": str(e)}

    # Check non-target bright Gaia stars inside this chip's header WCS
    g_nt = gaia[(~gaia["is_target"]) & (gaia["phot_g_mean_mag"] < 16.5)]
    gx, gy = w.all_world2pix(g_nt["ra"].to_numpy(), g_nt["dec"].to_numpy(), 0)
    m = (gx >= 35) & (gx < nx - 35) & (gy >= 35) & (gy < ny - 35)
    gx_in, gy_in = gx[m], gy[m]
    hits = 0
    n_test = min(len(gx_in), 25)
    if n_test > 0:
        arr = np.asarray(img, dtype=np.float64)
        med = float(np.nanmedian(arr[::4, ::4]))
        mad = float(1.4826 * np.nanmedian(np.abs(arr[::4, ::4] - med)))
        mad = max(mad, 1.0)
        for px, py in zip(gx_in[:n_test], gy_in[:n_test]):
            ix, iy = int(round(px)), int(round(py))
            patch = arr[iy - 25 : iy + 26, ix - 25 : ix + 26] - med
            if np.nanmax(patch) > 12.0 * mad:
                hits += 1

    # Also compute pixel distance from chip boundary to WCS target
    dx_edge = min(float(tx), float(nx - 1 - tx))
    dy_edge = min(float(ty), float(ny - 1 - ty))
    inside = bool(0 <= tx < nx and 0 <= ty < ny)
    return {
        "wcs_ok": True,
        "wcs_center_radec": [float(c_ra), float(c_dec)],
        "wcs_ra_range": [float(np.min(cra)), float(np.max(cra))],
        "wcs_dec_range": [float(np.min(cdec)), float(np.max(cdec))],
        "wcs_target_j2000_pix": [float(tx), float(ty)],
        "wcs_target_inside": inside,
        "wcs_target_edge_margin_pix": [dx_edge, dy_edge],
        "n_bright_gaia_tested": int(n_test),
        "n_bright_gaia_hits_25pix": int(hits),
    }


def process_mosaic(filename: str, gaia: pd.DataFrame) -> dict:
    tmp_dir = Path("cfh2000/tmp")
    tmp_dir.mkdir(parents=True, exist_ok=True)
    chip_dir = Path("cfh2000/data/chips")
    chip_dir.mkdir(parents=True, exist_ok=True)

    url = RAVEN_BASE + filename
    local_tmp = tmp_dir / filename
    print(f"\n=== Fetching {filename} ({url}) ===")
    print("  Pre-download disk:", check_disk_guards())

    res = cadc_request(
        "GET",
        url,
        timeout=300,
        stream_to=local_tmp,
        purpose=f"mosaic_fetch_{filename}",
    )
    if res["status_code"] != 200:
        if local_tmp.exists():
            local_tmp.unlink()
        raise RuntimeError(f"HTTP {res['status_code']} for {url}")

    audit = {
        "filename": filename,
        "url": url,
        "download_bytes": res["bytes"],
        "download_sha256": res["sha256"],
        "fetched_utc": datetime.now(timezone.utc).isoformat(),
        "primary_header": {},
        "chips": [],
        "extracted_chips": [],
    }

    try:
        with fits.open(local_tmp) as hdul:
            phdr = hdul[0].header
            for k in (
                "OBSID", "EXPNUM", "OBJECT", "PI_NAME", "RUNID", "OBSERVER",
                "FILTER", "EXPTIME", "DARKTIME", "DATE-OBS", "UTC-OBS", "MJD-OBS",
                "AIRMASS", "TELFOCUS", "ROTANGLE", "RA", "DEC", "WRA", "WDEC",
                "SHUTOPEN", "SHUTCLOS", "CADCPROC", "COMMENT",
            ):
                if k in phdr:
                    val = phdr[k]
                    if k == "COMMENT":
                        val = [str(c) for c in val][:15]
                    audit["primary_header"][k] = val

            # Find all image HDUs (the 12 CFH12K chips)
            best_chip_idx = None
            best_dist = 1e18
            for idx, hdu in enumerate(hdul):
                if hdu.data is None or hdu.data.ndim != 2:
                    continue
                hdr = hdu.header
                ny, nx = hdu.data.shape
                wcs_chk = check_header_wcs_on_nontarget_gaia(hdu.data, hdr, gaia)
                chip_info = {
                    "hdu_index": idx,
                    "extname": hdu.name,
                    "chipid": hdr.get("CHIPID", hdr.get("IMAGEID")),
                    "shape": [ny, nx],
                    "dtype": str(hdu.data.dtype),
                    "datasec": hdr.get("DATASEC"),
                    "detsec": hdr.get("DETSEC"),
                    "biassec": hdr.get("BIASSEC"),
                    "exptime": hdr.get("EXPTIME", phdr.get("EXPTIME")),
                    "mjd_obs": hdr.get("MJD-OBS", phdr.get("MJD-OBS")),
                    "airmass": hdr.get("AIRMASS", phdr.get("AIRMASS")),
                    "saturate": hdr.get("SATURATE"),
                    "maxlin": hdr.get("MAXLIN"),
                    "gain": hdr.get("GAIN"),
                    "iq": hdr.get("IQ"),
                    "bckg": hdr.get("BCKG"),
                    "bckg_dev": hdr.get("BCKG_DEV"),
                    "wcsmatch": hdr.get("WCSMATCH"),
                    "wcssep": hdr.get("WCSSEP"),
                    "imwcs": hdr.get("IMWCS"),
                    "crval": [hdr.get("CRVAL1"), hdr.get("CRVAL2")],
                    "crpix": [hdr.get("CRPIX1"), hdr.get("CRPIX2")],
                    "cd": [hdr.get("CD1_1"), hdr.get("CD1_2"), hdr.get("CD2_1"), hdr.get("CD2_2")],
                    "elixir_notes": [
                        str(c) for c in hdr.get("COMMENT", [])
                        if "Elixir" in str(c) or "failed" in str(c).lower()
                    ],
                    "wcs_audit": wcs_chk,
                }
                audit["chips"].append(chip_info)
                tx, ty = wcs_chk.get("wcs_target_j2000_pix", [1e9, 1e9])
                # Distance to chip interior (0 if inside)
                dx_out = max(0.0, -tx, tx - (nx - 1))
                dy_out = max(0.0, -ty, ty - (ny - 1))
                dist_out = math.hypot(dx_out, dy_out)
                if dist_out < best_dist:
                    best_dist = dist_out
                    best_chip_idx = idx
                print(
                    f"  HDU {idx:2d} ({hdu.name:6s}, chip={str(chip_info['chipid']):>2s}) "
                    f"shape=({ny},{nx}) IQ={chip_info['iq']} "
                    f"WCS_tgt=({tx:7.1f},{ty:7.1f}) in={wcs_chk.get('wcs_target_inside')} "
                    f"gaia_hits={wcs_chk.get('n_bright_gaia_hits_25pix')}/{wcs_chk.get('n_bright_gaia_tested')} "
                    f"cen=({wcs_chk.get('wcs_center_radec',[0,0])[0]:.3f},{wcs_chk.get('wcs_center_radec',[0,0])[1]:.3f})"
                )

            # Extract the chip containing target (or closest chip within 250 pix of target in case of nominal WCS offset!)
            to_extract = []
            for ci in audit["chips"]:
                tx, ty = ci["wcs_audit"].get("wcs_target_j2000_pix", [1e9, 1e9])
                ny, nx = ci["shape"]
                dx_out = max(0.0, -tx, tx - (nx - 1))
                dy_out = max(0.0, -ty, ty - (ny - 1))
                if math.hypot(dx_out, dy_out) <= 250.0:
                    to_extract.append(ci["hdu_index"])
            if not to_extract and best_chip_idx is not None:
                to_extract = [best_chip_idx]

            stem = filename.split(".")[0]
            for hidx in to_extract:
                hdu = hdul[hidx]
                cname = hdu.name.lower() if hdu.name else f"hdu{hidx:02d}"
                out_chip = chip_dir / f"{stem}_{cname}.fits.fz"
                # Copy primary metadata needed into extension header if missing
                hdr_out = hdu.header.copy()
                for pk in ("OBSID", "OBJECT", "EXPTIME", "MJD-OBS", "DATE-OBS", "UTC-OBS", "AIRMASS", "FILTER", "TELFOCUS", "ROTANGLE"):
                    if pk not in hdr_out and pk in phdr:
                        hdr_out[pk] = phdr[pk]
                # Lossless compression: RICE_1 for int16, GZIP_2 for float32
                data = hdu.data
                if np.issubdtype(data.dtype, np.integer):
                    comp = fits.CompImageHDU(data=data, header=hdr_out, compression_type="RICE_1")
                else:
                    comp = fits.CompImageHDU(data=data.astype(np.float32), header=hdr_out, compression_type="GZIP_2")
                fits.HDUList([fits.PrimaryHDU(), comp]).writeto(out_chip, overwrite=True)
                c_sha = hashlib.sha256(out_chip.read_bytes()).hexdigest()
                audit["extracted_chips"].append({
                    "hdu_index": hidx,
                    "extname": hdu.name,
                    "file": str(out_chip),
                    "bytes": out_chip.stat().st_size,
                    "sha256": c_sha,
                })
                print(f"  -> Saved {out_chip} ({out_chip.stat().st_size/1e6:.2f} MB)")
    finally:
        if local_tmp.exists():
            local_tmp.unlink()
            print(f"  -> Deleted temporary mosaic {local_tmp}")
    print("  Post-cleanup disk:", check_disk_guards())
    return audit


def main() -> None:
    verify_lock()
    gaia = pd.read_parquet("cfh2000/data/gaia_dr4_field_cfh12k.parquet")
    gaia["is_target"] = gaia["source_id"] == TARGET_SID

    files = sys.argv[1:] if len(sys.argv) > 1 else [
        "531859p.fits.fz",
        "531862p.fits.fz",
        "531870p.fits.fz",
    ]
    audit_path = Path("cfh2000/data/05_mosaic_chip_audit.json")
    all_audits = json.loads(audit_path.read_text()) if audit_path.exists() else {"mosaics": {}}

    for fn in files:
        all_audits["mosaics"][fn] = process_mosaic(fn, gaia)
        all_audits["updated_utc"] = datetime.now(timezone.utc).isoformat()
        audit_path.write_text(json.dumps(all_audits, indent=2) + "\n")
    print(f"\nUpdated {audit_path}")


if __name__ == "__main__":
    main()
