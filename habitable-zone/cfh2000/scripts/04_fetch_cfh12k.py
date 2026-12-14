#!/usr/bin/env python3
"""Phase 3a: Fetch CADC SODA CIRCLE cutouts (5 arcmin radius) for the 6 locked
1999-2000 CFH12K exposures, verifying protocol lock and checking HDU/WCS/footprint metadata
strictly WITHOUT measuring EPIC 211904757's pixels.
"""

from __future__ import annotations

import hashlib
import json
import sys
import urllib.parse
from datetime import datetime, timezone
from pathlib import Path

from astropy.io import fits
from astropy.wcs import WCS

sys.path.insert(0, str(Path(__file__).resolve().parent))
from net_guard import cadc_request, check_disk_guards

SODA_SYNC = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync"
RA_J2000 = 130.146463
DEC_J2000 = 18.796941
RAD_DEG = 0.083333  # 5.0 arcmin radius (~10' x 10' box covering full chip width)


def verify_lock() -> dict:
    lock = json.loads(Path("cfh2000/protocol.lock.json").read_text())
    h = hashlib.sha256(Path("cfh2000/PROTOCOL.md").read_bytes()).hexdigest()
    assert h == lock["protocol_sha256"], "Protocol SHA-256 mismatch!"
    return lock


def inspect_fits_headers(path: Path) -> dict:
    info = {"file": str(path), "bytes": path.stat().st_size, "hdus": []}
    with fits.open(path) as hdul:
        for idx, hdu in enumerate(hdul):
            hdr = hdu.header
            entry = {
                "index": idx,
                "name": hdu.name,
                "shape": list(hdu.data.shape) if hdu.data is not None else None,
                "dtype": str(hdu.data.dtype) if hdu.data is not None else None,
            }
            for k in (
                "OBSID", "EXPNUM", "OBJECT", "PI_NAME", "RUNID", "FILTER",
                "EXPTIME", "DARKTIME", "DATE-OBS", "UTC-OBS", "MJD-OBS", "AIRMASS",
                "IMAGEID", "CHIPID", "EXTNAME", "SATURATE", "MAXLIN", "GAIN", "RDNOISE",
                "DATASEC", "DETSEC", "BIASSEC", "TELFOCUS", "ROTANGLE",
                "IQ", "BCKG", "BCKG_DEV", "IMWCS", "WCSMATCH", "WCSSEP",
                "CRVAL1", "CRVAL2", "CRPIX1", "CRPIX2", "CD1_1", "CD1_2", "CD2_1", "CD2_2",
                "CTYPE1", "CTYPE2", "WRA", "WDEC",
            ):
                if k in hdr:
                    entry[k] = hdr[k]
            comments = [str(c) for c in hdr.get("COMMENT", []) if "Elixir" in str(c) or "failed" in str(c).lower()]
            if comments:
                entry["elixir_comments"] = comments
            if hdu.data is not None and hdu.data.ndim == 2:
                try:
                    w = WCS(hdr)
                    ny, nx = hdu.data.shape
                    c_ra, c_dec = w.all_pix2world(nx / 2.0, ny / 2.0, 0)
                    r0, d0 = w.all_pix2world(0.0, 0.0, 0)
                    r1, d1 = w.all_pix2world(nx - 1.0, ny - 1.0, 0)
                    tx, ty = w.all_world2pix(RA_J2000, DEC_J2000, 0)
                    entry["wcs_center_radec"] = [float(c_ra), float(c_dec)]
                    entry["wcs_ra_range"] = [float(min(r0, r1)), float(max(r0, r1))]
                    entry["wcs_dec_range"] = [float(min(d0, d1)), float(max(d0, d1))]
                    entry["wcs_target_j2000_pix"] = [float(tx), float(ty)]
                    entry["wcs_target_inside"] = bool(0 <= tx < nx and 0 <= ty < ny)
                except Exception as e:
                    entry["wcs_error"] = str(e)
            info["hdus"].append(entry)
    return info


def main() -> None:
    lock = verify_lock()
    print(f"Verified protocol lock: {lock['locked_utc']} (SHA={lock['protocol_sha256'][:12]}...)")
    print("Disk check:", check_disk_guards())

    cut_dir = Path("cfh2000/data/soda_cutouts")
    cut_dir.mkdir(parents=True, exist_ok=True)

    results = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "soda_circle": f"{RA_J2000:.6f} {DEC_J2000:.6f} {RAD_DEG:.6f}",
        "exposures": {},
    }

    for item in lock["planned_cadc_observations"]:
        prod = item["product_id"]
        uri = item["uri"]
        out_f = cut_dir / f"{prod}_soda5arcmin.fits"
        print(f"\nFetching SODA cutout for {prod} ({uri})...")
        params = {
            "ID": uri,
            "CIRCLE": f"{RA_J2000:.6f} {DEC_J2000:.6f} {RAD_DEG:.6f}",
        }
        res = cadc_request(
            "GET",
            SODA_SYNC,
            params=params,
            timeout=120,
            stream_to=out_f,
            purpose=f"soda_cutout_{prod}",
        )
        status = res["status_code"]
        head = out_f.read_bytes()[:80] if out_f.exists() else b""
        is_fits = head.startswith(b"SIMPLE  =")
        if status == 200 and is_fits:
            hdr_info = inspect_fits_headers(out_f)
            results["exposures"][prod] = {
                "status": "ok",
                "uri": uri,
                "http_status": status,
                "bytes": res["bytes"],
                "sha256": res["sha256"],
                "file": str(out_f),
                "header_audit": hdr_info,
            }
            for h in hdr_info["hdus"]:
                if h.get("shape"):
                    print(
                        f"  [OK] {prod} HDU {h['index']} ({h['name']}) shape={h['shape']} "
                        f"chip={h.get('CHIPID')} exp={h.get('EXPTIME')} IQ={h.get('IQ')} "
                        f"wcs_cen={h.get('wcs_center_radec')} tgt_pix={h.get('wcs_target_j2000_pix')} "
                        f"inside={h.get('wcs_target_inside')}"
                    )
        else:
            preview = out_f.read_text(errors="replace")[:300] if out_f.exists() else ""
            if out_f.exists():
                out_f.unlink()
            results["exposures"][prod] = {
                "status": "fail",
                "uri": uri,
                "http_status": status,
                "bytes": res["bytes"],
                "preview": preview,
            }
            print(f"  [FAIL] {prod}: HTTP {status}, {res['bytes']} B -> {preview[:160].strip()}")

    out_json = Path("cfh2000/data/04_soda_fetch_audit.json")
    out_json.write_text(json.dumps(results, indent=2) + "\n")
    print(f"\nSaved {out_json}; disk:", check_disk_guards())


if __name__ == "__main__":
    main()
