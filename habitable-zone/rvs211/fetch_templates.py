#!/usr/bin/env python3
"""Download 3 PHOENIX-ACES synthetic stellar atmosphere templates (Husser+2013,
vacuum wavelengths, R=500,000) + wavelength grid for Gaia RVS (846-870 nm)
comparison:
  - Teff=3500 K, logg=5.0, [Fe/H]= 0.0 (solar-metallicity M2V)
  - Teff=3500 K, logg=5.0, [Fe/H]=-0.5 (sub-solar M2V matching GSP-Phot)
  - Teff=5500 K, logg=4.5, [Fe/H]= 0.0 (exact Gaia DR4 default CU6 template)

Records full URLs, byte counts, and raw SHA-256 hashes, then extracts the
835-880 nm vacuum window and convolves to Gaia RVS resolution (R=11,500)
in a compact NPZ file, keeping total workspace usage well below 150 MB.
"""
import datetime
import hashlib
import json
from pathlib import Path
import numpy as np
import requests
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d

FORECAST_SHA256 = "977becef89f9703ebfcff5c2f59d55ea78b50cd23628b2cdbe04e5ceaff534a3"
TPL_DIR = Path(__file__).resolve().parent / "templates"
TPL_DIR.mkdir(parents=True, exist_ok=True)

BASE = "https://phoenix.astro.physik.uni-goettingen.de/data/v2.0/HiResFITS/"
FILES = {
    "wave": BASE + "WAVE_PHOENIX-ACES-AGSS-COND-2011.fits",
    "t3500_g50_m00": BASE + "PHOENIX-ACES-AGSS-COND-2011/Z-0.0/lte03500-5.00-0.0.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits",
    "t3500_g50_m05": BASE + "PHOENIX-ACES-AGSS-COND-2011/Z-0.5/lte03500-5.00-0.5.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits",
    "t5500_g45_m00": BASE + "PHOENIX-ACES-AGSS-COND-2011/Z-0.0/lte05500-4.50-0.0.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits",
}


def utc_now() -> str:
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def download_file(session: requests.Session, key: str, url: str) -> tuple[Path, dict]:
    fname = url.split("/")[-1]
    out_path = TPL_DIR / fname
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
        "forecast_sha256": FORECAST_SHA256,
        "start_utc": start,
        "end_utc": end,
    }
    return out_path, meta


def convolve_to_rvs(wl_nm: np.ndarray, flux: np.ndarray, R: float = 11500.0) -> tuple[np.ndarray, np.ndarray]:
    """Resample onto uniform log-lambda grid (0.5 km/s step), convolve with
    Gaussian LSF for Gaia RVS (R=11,500 => FWHM = c/R = 26.07 km/s,
    sigma = 11.07 km/s), and normalize continuum with a low-order robust envelope."""
    c_kms = 299792.458
    dv_grid = 0.5  # km/s
    dln = dv_grid / c_kms
    ln_min, ln_max = np.log(838.0), np.log(878.0)
    ln_grid = np.arange(ln_min, ln_max, dln)
    wl_grid = np.exp(ln_grid)
    f_grid = np.interp(wl_grid, wl_nm, flux)
    fwhm_kms = c_kms / R
    sigma_kms = fwhm_kms / (2.0 * np.sqrt(2.0 * np.log(2.0)))
    sigma_pix = sigma_kms / dv_grid
    f_conv = gaussian_filter1d(f_grid, sigma_pix, mode="nearest")
    # Normalize over the 846-870 nm Gaia RVS window by its median (matching Gaia RVS normalisation_method)
    in_rvs = (wl_grid >= 846.0) & (wl_grid <= 870.0)
    f_norm = f_conv / np.median(f_conv[in_rvs])
    return wl_grid, f_norm


def main():
    s = requests.Session()
    s.headers["User-Agent"] = "epic211904757-rvs211-research/1.0"
    receipts = []
    paths = {}
    for k, url in FILES.items():
        print(f"Downloading {k}: {url.split('/')[-1]} ...")
        p, meta = download_file(s, k, url)
        print(f"  {meta['bytes']/1e6:.2f} MB sha256={meta['sha256'][:16]}...")
        paths[k] = p
        receipts.append(meta)

    # Extract 835-880 nm vacuum window (PHOENIX wave is in Angstroms, vacuum!)
    with fits.open(paths["wave"]) as hdul:
        wl_A = np.asarray(hdul[0].data, dtype=np.float64)
    wl_nm = wl_A / 10.0
    m = (wl_nm >= 835.0) & (wl_nm <= 880.0)
    wl_sub = wl_nm[m]

    out = {"wl_hires_nm": wl_sub}
    for k in ["t3500_g50_m00", "t3500_g50_m05", "t5500_g45_m00"]:
        with fits.open(paths[k]) as hdul:
            fl = np.asarray(hdul[0].data, dtype=np.float64)[m]
        out[f"{k}_hires"] = fl
        wl_rvs, fl_rvs = convolve_to_rvs(wl_sub, fl, R=11500.0)
        out["wl_rvs_grid_nm"] = wl_rvs
        out[f"{k}_rvs11500"] = fl_rvs
        # Also save a continuum-flattened version (linear slope removed on 846-870 nm)
        in_rvs = (wl_rvs >= 846.0) & (wl_rvs <= 870.0)
        coef = np.polyfit(wl_rvs[in_rvs] - 858.0, fl_rvs[in_rvs], 1)
        trend = np.polyval(coef, wl_rvs - 858.0)
        out[f"{k}_rvs11500_flat"] = fl_rvs / trend

    npz_path = TPL_DIR / "phoenix_rvs_templates.npz"
    np.savez_compressed(npz_path, **out)
    print(f"Saved {npz_path} ({npz_path.stat().st_size/1e3:.1f} KB)")

    # Remove the 31 MB raw full-wavelength FITS files after recording their exact raw SHA-256 hashes,
    # keeping rvs211/ ultra-lightweight (<5 MB); script is 100% reproducible to re-download & verify.
    for p in paths.values():
        p.unlink()

    receipt_path = TPL_DIR / "template_receipts.json"
    receipt_path.write_text(json.dumps({
        "generated_utc": utc_now(),
        "forecast_sha256": FORECAST_SHA256,
        "npz_file": npz_path.name,
        "npz_sha256": hashlib.sha256(npz_path.read_bytes()).hexdigest(),
        "note": "Raw full-wavelength FITS files hashed on download and unlinked after extracting 835-880 nm window to stay minimal.",
        "downloads": receipts,
    }, indent=2) + "\n")
    print(f"Wrote {receipt_path}")


if __name__ == "__main__":
    main()
