#!/usr/bin/env python3
"""Step 1: Acquire official Göttingen PHOENIX-ACES HiRes (R=500,000, vacuum)
M-dwarf atmosphere grid (Teff 2600-3600 K, logg 4.5/5.0/5.5, [Fe/H] -1.0/-0.5/0.0/+0.5)
for retrospective adversarial calibration of Gaia DR4 RVS spectra on EPIC 211904757.

- Strictly uses official Göttingen PHOENIX mirror only (same source as rvs211/fetch_templates.py).
- Streams each ~6.3 MB FITS file into a temporary file inside ./rvsgrid211/tmp_fits/,
  computes exact raw SHA-256 and byte count, crops to 835-880 nm vacuum (matching rvs211),
  computes exact RVS-bandpass (846-870 nm) mean surface flux, and immediately unlinks
  the raw FITS file to keep disk usage tiny (<30 MB) and preserve >=12 GiB free disk.
- Reuses rvs211's already-downloaded t3500_g50_m00 and t3500_g50_m05 after verifying
  exact wavelength-grid identity against freshly hashed WAVE_PHOENIX-ACES-AGSS-COND-2011.fits.
- Total transfer budget: ~346 MB (strictly < 650 MB).
"""
from __future__ import annotations

import datetime
import hashlib
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits

ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = Path(__file__).resolve().parent
TPL_DIR = OUT_DIR / "templates"
TMP_DIR = OUT_DIR / "tmp_fits"
TPL_DIR.mkdir(parents=True, exist_ok=True)
TMP_DIR.mkdir(parents=True, exist_ok=True)

BASE = "https://phoenix.astro.physik.uni-goettingen.de/data/v2.0/HiResFITS/"
WAVE_URL = BASE + "WAVE_PHOENIX-ACES-AGSS-COND-2011.fits"
EXPECTED_WAVE_SHA256 = "9befb317a6d37bf8cf031e9ef1ba8a942f2f13786c953348f437aaffadf60f73"

# Grid specification: (teff, logg, feh)
# Covers:
#   - logg=5.0 across Teff=2600..3600 K (100 K steps) for [Fe/H] = 0.0 and -0.5
#   - logg=5.5 across Teff=2600..3200 K (cooler compact low-mass secondaries) for [Fe/H] = 0.0, -0.5
#   - logg=4.5 across Teff=3200..3500 K (lower-gravity / inflated primary bracket) for [Fe/H] = 0.0, -0.5
#   - logg=5.0 at [Fe/H] = -1.0 (metal-poor GSP-Spec bracket) for Teff=2800,3000,3200,3300,3400,3500
#   - logg=5.0 at [Fe/H] = +0.5 (metal-rich adversarial bracket) for Teff=3000,3200,3300,3400,3500
GRID_SPECS: list[tuple[int, float, float]] = []
for feh in (0.0, -0.5):
    for teff in range(2600, 3700, 100):
        GRID_SPECS.append((teff, 5.0, feh))
    for teff in range(2600, 3300, 100):
        GRID_SPECS.append((teff, 5.5, feh))
    for teff in range(3200, 3600, 100):
        GRID_SPECS.append((teff, 4.5, feh))
for teff in (2800, 3000, 3200, 3300, 3400, 3500):
    GRID_SPECS.append((teff, 5.0, -1.0))
for teff in (3000, 3200, 3300, 3400, 3500):
    GRID_SPECS.append((teff, 5.0, +0.5))


def utc_now() -> str:
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def key_name(teff: int, logg: float, feh: float) -> str:
    g_str = f"g{int(round(logg * 10)):02d}"
    if feh < 0:
        z_str = f"m{int(round(abs(feh) * 10)):02d}"
    elif feh > 0:
        z_str = f"p{int(round(feh * 10)):02d}"
    else:
        z_str = "m00"
    return f"t{teff:04d}_{g_str}_{z_str}"


def phoenix_url(teff: int, logg: float, feh: float) -> str:
    if feh < 0:
        z_dir = f"Z-{abs(feh):.1f}"
        z_fn = f"-{abs(feh):.1f}"
    elif feh > 0:
        z_dir = f"Z+{feh:.1f}"
        z_fn = f"+{feh:.1f}"
    else:
        z_dir = "Z-0.0"
        z_fn = "-0.0"
    fname = f"lte{teff:05d}-{logg:.2f}{z_fn}.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits"
    return f"{BASE}PHOENIX-ACES-AGSS-COND-2011/{z_dir}/{fname}"


def fetch_to_tmp(session: requests.Session, url: str, key: str, retries: int = 3) -> tuple[Path, dict]:
    fname = url.split("/")[-1]
    out_path = TMP_DIR / fname
    last_err = None
    for attempt in range(retries):
        try:
            start = utc_now()
            r = session.get(url, timeout=120)
            r.raise_for_status()
            end = utc_now()
            raw = r.content
            digest = hashlib.sha256(raw).hexdigest()
            out_path.write_bytes(raw)
            meta = {
                "key": key,
                "file": fname,
                "url": url,
                "final_url": r.url,
                "status": r.status_code,
                "bytes": len(raw),
                "sha256": digest,
                "start_utc": start,
                "end_utc": end,
            }
            return out_path, meta
        except Exception as exc:
            last_err = exc
            time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Failed to download {url}: {last_err}")


def main() -> None:
    npz_path = TPL_DIR / "phoenix_rvsgrid_hires.npz"
    receipt_path = TPL_DIR / "grid_receipts.json"

    # Load existing rvs211 NPZ for cross-verification & reuse of already-downloaded 3500 K models
    rvs_npz = np.load(ROOT / "rvs211/templates/phoenix_rvs_templates.npz")
    rvs_wl = rvs_npz["wl_hires_nm"].astype(np.float64)
    rvs_receipts = json.loads((ROOT / "rvs211/templates/template_receipts.json").read_text())

    session = requests.Session()
    session.headers["User-Agent"] = "epic211904757-rvsgrid211-calibration/1.0"

    receipts: list[dict] = []
    total_bytes = 0

    # 1. Download and verify wavelength grid
    print("Downloading PHOENIX-ACES wavelength grid ...", flush=True)
    wave_path, wave_meta = fetch_to_tmp(session, WAVE_URL, "wave")
    total_bytes += wave_meta["bytes"]
    receipts.append(wave_meta)
    assert wave_meta["sha256"] == EXPECTED_WAVE_SHA256, (
        f"Wave SHA-256 mismatch: {wave_meta['sha256']} != {EXPECTED_WAVE_SHA256}"
    )
    with fits.open(wave_path) as hdul:
        wl_nm = np.asarray(hdul[0].data, dtype=np.float64) / 10.0
    wave_path.unlink()

    mask = (wl_nm >= 835.0) & (wl_nm <= 880.0)
    wl_sub = wl_nm[mask]
    assert np.array_equal(wl_sub, rvs_wl), "Cropped wavelength grid does not match rvs211 bit-for-bit!"
    in_rvs = (wl_sub >= 846.0) & (wl_sub <= 870.0)
    print(f"Verified wavelength grid: {len(wl_sub)} points in 835-880 nm (exact match to rvs211).", flush=True)

    # 2. Download or reuse each template
    arrays: dict[str, np.ndarray] = {"wl_hires_nm": wl_sub}
    catalog_rows: list[dict] = []

    reusable = {
        "t3500_g50_m00": "t3500_g50_m00_hires",
        "t3500_g50_m05": "t3500_g50_m05_hires",
    }

    t_start = time.monotonic()
    for idx, (teff, logg, feh) in enumerate(GRID_SPECS, start=1):
        k = key_name(teff, logg, feh)
        if k in reusable:
            fl = rvs_npz[reusable[k]].astype(np.float64)
            # Copy provenance receipt from rvs211
            src_meta = [d for d in rvs_receipts["downloads"] if d["key"] == k][0]
            meta = dict(src_meta)
            meta["reused_from"] = "rvs211/templates/phoenix_rvs_templates.npz"
            meta["transferred_now_bytes"] = 0
            receipts.append(meta)
            print(f"[{idx:02d}/{len(GRID_SPECS)}] Reused {k} from rvs211", flush=True)
        else:
            url = phoenix_url(teff, logg, feh)
            fpath, meta = fetch_to_tmp(session, url, k)
            total_bytes += meta["bytes"]
            meta["transferred_now_bytes"] = meta["bytes"]
            assert total_bytes < 650 * 1024 * 1024, f"Transfer budget exceeded: {total_bytes}"
            with fits.open(fpath) as hdul:
                hdr = hdul[0].header
                fl = np.asarray(hdul[0].data, dtype=np.float64)[mask]
                meta["phx_teff"] = float(hdr.get("PHXTEFF", teff))
                meta["phx_logg"] = float(hdr.get("PHXLOGG", logg))
                meta["phx_mh"] = float(hdr.get("PHXM_H", feh))
            fpath.unlink()
            receipts.append(meta)
            print(
                f"[{idx:02d}/{len(GRID_SPECS)}] {k}: {meta['bytes']/1e6:.2f} MB "
                f"(cum {total_bytes/1e6:.1f} MB) sha256={meta['sha256'][:12]}",
                flush=True,
            )

        # Store as float32 to keep NPZ compact (~10-15 MB); precision ~1e-7 >> RVS noise ~0.1
        arrays[k] = fl.astype(np.float32)

        # Compute physical RVS-band surface flux (erg/s/cm^2/cm in PHOENIX HiRes units)
        mean_fl_rvs = float(np.mean(fl[in_rvs]))
        med_fl_rvs = float(np.median(fl[in_rvs]))
        # Continuum slope across 846-870 nm
        c_lin = np.polyfit(wl_sub[in_rvs] - 858.0, fl[in_rvs] / med_fl_rvs, 1)
        catalog_rows.append({
            "key": k,
            "teff": teff,
            "logg": logg,
            "feh": feh,
            "mean_flux_rvs": mean_fl_rvs,
            "median_flux_rvs": med_fl_rvs,
            "slope_per_10nm": float(c_lin[0] * 10.0),
        })

    # Clean up empty temp directory
    if TMP_DIR.exists() and not any(TMP_DIR.iterdir()):
        TMP_DIR.rmdir()

    np.savez_compressed(npz_path, **arrays)
    npz_bytes = npz_path.stat().st_size
    npz_sha = hashlib.sha256(npz_path.read_bytes()).hexdigest()

    # Check disk space remaining
    st = os.statvfs(OUT_DIR)
    free_gib = (st.f_bavail * st.f_frsize) / (1024 ** 3)

    summary = {
        "generated_utc": utc_now(),
        "elapsed_sec": round(time.monotonic() - t_start, 2),
        "n_templates_total": len(GRID_SPECS),
        "n_downloaded_new": sum(1 for r in receipts if r.get("transferred_now_bytes", r["bytes"]) > 0) - 1,
        "total_transfer_bytes": total_bytes,
        "total_transfer_mb": round(total_bytes / 1e6, 2),
        "npz_file": npz_path.name,
        "npz_bytes": npz_bytes,
        "npz_mb": round(npz_bytes / 1e6, 2),
        "npz_sha256": npz_sha,
        "free_disk_gib_after": round(free_gib, 3),
        "catalog": catalog_rows,
        "downloads": receipts,
    }
    receipt_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(
        f"DONE: {len(GRID_SPECS)} templates saved to {npz_path} ({npz_bytes/1e6:.2f} MB), "
        f"total transfer={total_bytes/1e6:.2f} MB (<650 MB), free disk={free_gib:.2f} GiB.",
        flush=True,
    )


if __name__ == "__main__":
    main()
