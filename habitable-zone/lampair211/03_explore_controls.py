"""Step 3a: Exploratory diagnostic strictly on the 134 non-target control spectra.

Investigates:
1. DATE-OBS / DATE-BEG / HELIO_RV header consistency across P1, P2, P3, P4 controls
2. Telluric bands (O2 B-band, O2 A-band, H2O) and skyline mask/residuals in LAMOST DR12 FITS
3. Pipeline Z*c vs direct pairwise cross-correlation RV offsets on:
   - Cohort A (P1-P2 SPID=6 same-fiber repeats)
   - Cohort B (P3-P4 SPID=2 same-fiber repeats)
   - Cohort C (Cross-field 3- and 4-plate repeats)
   - Cohort D (P1-P2 all-SPID dM repeats)
4. Chromatic RV (blue vs mid-red vs far-red), LSF broadening (differential Gaussian sigma^2),
   and spectral-index / activity (Halpha, Ca II IRT, TiO5) repeat stability on controls.

ZERO target spectra are read or touched in this script.
"""
import gzip
import io
from pathlib import Path

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize_scalar

iers.conf.auto_download = False

CACHE_DIR = Path("lampair211/cache")
FITS_DIR = CACHE_DIR / "fits"
C_KMS = 299792.458
SITE = EarthLocation.from_geodetic(117.58 * u.deg, 40.39 * u.deg, 960 * u.m)


def load_control_spectrum(obsid: int):
    raw = gzip.decompress((FITS_DIR / f"{obsid}.fits.gz").read_bytes())
    with fits.open(io.BytesIO(raw)) as hdul:
        h = hdul[0].header
        d = hdul[1].data
        wl = np.asarray(d["WAVELENGTH"][0], dtype=np.float64)
        fl = np.asarray(d["FLUX"][0], dtype=np.float64)
        iv = np.asarray(d["IVAR"][0], dtype=np.float64)
        andm = np.asarray(d["ANDMASK"][0], dtype=np.int64)
        orm = np.asarray(d["ORMASK"][0], dtype=np.int64)
    return wl, fl, iv, andm, orm, h


def check_date_headers(man: pd.DataFrame):
    print("=== 1. DATE-OBS / DATE-BEG / HELIO_RV CHECK ON CONTROLS ===")
    for tag, grp in man.groupby("plate_tag"):
        r = grp.iloc[0]
        pos = SkyCoord(r["ra"] * u.deg, r["dec"] * u.deg)
        obs = Time(r["date_obs"], scale="utc", location=SITE)
        beg = Time(r["date_beg"], scale="utc", location=SITE) - 8.0 * u.hour
        end = Time(r["date_end"], scale="utc", location=SITE) - 8.0 * u.hour
        med = beg + 0.5 * (end - beg)
        res_obs = r["helio_rv"] + pos.radial_velocity_correction("heliocentric", obstime=obs).to_value(u.km / u.s)
        res_med = r["helio_rv"] + pos.radial_velocity_correction("heliocentric", obstime=med).to_value(u.km / u.s)
        same_str = (grp["date_obs"] == grp["date_beg"]).mean()
        print(
            f"  {tag} ({r['planid']} lmjd={r['lmjd']}): frac(DATE-OBS==DATE-BEG)={same_str:.2f} | "
            f"obs_res={res_obs:+.4f} km/s | med_res={res_med:+.4f} km/s | "
            f"HELIO_RV range=[{grp['helio_rv'].min():.2f}, {grp['helio_rv'].max():.2f}] | "
            f"TEMPCCDR={grp['tempccdr'].dropna().unique()[:4]}"
        )


def norm_segment(wl, fl, iv, mask, deg=3):
    """Continuum-normalize a spectral segment using iteratively clipped polynomial."""
    good = mask & np.isfinite(fl) & np.isfinite(iv) & (iv > 0) & (fl > 0)
    if good.sum() < 20:
        return None, None, good
    x = (wl - wl[good].mean()) / max(1.0, wl[good].std())
    w = np.sqrt(iv[good])
    # 2-pass sigma clip for continuum
    use = good.copy()
    for _ in range(2):
        idx = np.flatnonzero(use)
        coef = np.polyfit(x[idx], fl[idx], deg, w=np.sqrt(iv[idx]))
        cont = np.polyval(coef, x)
        res = (fl[idx] - cont[idx]) * np.sqrt(iv[idx])
        mad = np.median(np.abs(res - np.median(res))) * 1.4826 + 1e-6
        keep = np.abs(res - np.median(res)) < 4.0 * mad
        if keep.sum() >= 20:
            use[idx[~keep]] = False
    coef = np.polyfit(x[use], fl[use], deg, w=np.sqrt(iv[use]))
    cont = np.polyval(coef, x)
    # Safe positive continuum
    ok = good & (cont > 0.05 * np.median(cont[good]))
    nf = np.ones_like(fl)
    niv = np.zeros_like(iv)
    nf[ok] = fl[ok] / cont[ok]
    niv[ok] = iv[ok] * (cont[ok] ** 2)
    return nf, niv, ok


def pairwise_rv_shift(wl1, fl1, iv1, m1, wl2, fl2, iv2, m2, wmin, wmax, exclude_ranges, vmax=80.0):
    """Measure relative velocity shift dv (km/s) such that spec2(lambda * (1 + dv/c)) ~ spec1(lambda).
    So positive dv means spec2 is REDSHIFTED relative to spec1 (v2 - v1 = +dv).
    Uses uniform log-lambda grid with exact linear interpolation & weighted chi2 minimization.
    """
    # Build mask on common log-lambda grid (native step ~0.0001 in log10 -> 69.03 km/s; oversample 4x -> 17.26 km/s)
    l0 = np.log(wmin)
    l1 = np.log(wmax)
    dl = np.log(10.0) * 0.0001  # native pixel spacing in ln(lambda)
    grid_ln = np.arange(l0, l1, dl)
    grid_wl = np.exp(grid_ln)

    # Continuum normalize both on [wmin, wmax]
    seg1 = (wl1 >= wmin - 20) & (wl1 <= wmax + 20) & m1
    seg2 = (wl2 >= wmin - 20) & (wl2 <= wmax + 20) & m2
    for a, b in exclude_ranges:
        seg1 &= ~((wl1 >= a) & (wl1 <= b))
        seg2 &= ~((wl2 >= a) & (wl2 <= b))
    nf1, niv1, ok1 = norm_segment(wl1, fl1, iv1, seg1, deg=3)
    nf2, niv2, ok2 = norm_segment(wl2, fl2, iv2, seg2, deg=3)
    if nf1 is None or nf2 is None:
        return np.nan, np.nan, 0

    # Interpolate spec1 and its mask onto common grid
    ln1 = np.log(wl1)
    ln2 = np.log(wl2)
    f1_g = np.interp(grid_ln, ln1, nf1)
    iv1_g = np.interp(grid_ln, ln1, niv1)
    ok1_g = np.interp(grid_ln, ln1, ok1.astype(float)) > 0.99
    # Also check spec2 validity around grid
    ok2_g = np.interp(grid_ln, ln2, ok2.astype(float)) > 0.99
    # Exclude gaps + margins
    valid = ok1_g & ok2_g & (iv1_g > 0)
    for a, b in exclude_ranges:
        valid &= ~((grid_wl >= a - 4.0) & (grid_wl <= b + 4.0))
    # Trim edges by 4 pixels for shift margin
    valid[:4] = False
    valid[-4:] = False
    n_pix = int(valid.sum())
    if n_pix < 30:
        return np.nan, np.nan, n_pix

    # Pre-extract valid indices
    gln_v = grid_ln[valid]
    f1_v = f1_g[valid]
    iv1_v = iv1_g[valid]

    def chi2_of_dv(dv):
        # If spec2 is shifted by +dv relative to spec1: features in spec2 are at ln2 = ln1 + dv/c
        # So to match f1(ln1), sample f2 at ln2 = ln1 + dv/c
        shift_ln = dv / C_KMS
        f2_s = np.interp(gln_v + shift_ln, ln2, nf2)
        iv2_s = np.interp(gln_v + shift_ln, ln2, niv2)
        w = (iv1_v * iv2_s) / np.maximum(1e-12, iv1_v + iv2_s)
        # Remove tiny residual linear continuum ratio
        diff = f2_s - f1_v
        # Weighted mean & slope removal
        x = (gln_v - gln_v.mean()) / (gln_v.std() + 1e-12)
        sw = np.sum(w)
        if sw <= 0:
            return 1e18
        m0 = np.sum(w * diff) / sw
        m1_s = np.sum(w * diff * x) / np.sum(w * x * x)
        r = diff - m0 - m1_s * x
        return float(np.sum(w * r * r))

    # Coarse grid search first to avoid local minima
    coarse = np.linspace(-vmax, vmax, 81)
    vals = [chi2_of_dv(v) for v in coarse]
    best_i = int(np.argmin(vals))
    lo = coarse[max(0, best_i - 2)]
    hi = coarse[min(len(coarse) - 1, best_i + 2)]
    res = minimize_scalar(chi2_of_dv, bounds=(lo, hi), method="bounded", options={"xatol": 1e-3})
    dv_best = float(res.x)
    # Curvature-based formal error (1/sqrt(0.5 * d2chi2/dv2))
    h = 1.0
    c0 = chi2_of_dv(dv_best)
    cp = chi2_of_dv(dv_best + h)
    cm = chi2_of_dv(dv_best - h)
    d2 = (cp - 2.0 * c0 + cm) / (h * h)
    red_chi2 = c0 / max(1, n_pix - 3)
    err = np.sqrt(2.0 / d2) * np.sqrt(max(1.0, red_chi2)) if d2 > 0 else np.nan
    return dv_best, err, n_pix


def check_tellurics_and_skylines(man: pd.DataFrame, cache_spec: dict):
    print("\n=== 2. TELLURIC & SKYLINE DIAGNOSTIC ON HIGH-SNR CONTROLS ===")
    # Check O2 A-band (7585-7685 A) and O2 B-band (6860-6930 A) depth in observed (topocentric) frame!
    # In heliocentric vacuum wavelengths, topocentric wavelength = wl_helio * (1 - helio_rv/c) or (1 + helio_rv/c)?
    # Let's test BOTH signs directly on high-SNR P3 vs P4 pairs (where HELIO_RV shifts by +14 km/s!)
    p3 = man[man["plate_tag"] == "P3"]
    p4 = man[man["plate_tag"] == "P4"]
    m34 = p3.merge(p4, on="uid", suffixes=("_3", "_4"))
    hi = m34[(m34["snri_3"] >= 80) & (m34["snri_4"] >= 80)].head(15)

    depths_A = []
    depths_B = []
    shifts_A = []
    d_helio = []
    andmask_A_frac = []
    for _, r in hi.iterrows():
        wl3, fl3, iv3, am3, _, _ = cache_spec[int(r["obsid_3"])]
        wl4, fl4, iv4, am4, _, _ = cache_spec[int(r["obsid_4"])]
        # Measure fractional dip around 7605 A relative to 7550-7580 & 7700-7740
        cont3 = np.median(fl3[((wl3 > 7540) & (wl3 < 7580)) | ((wl3 > 7700) & (wl3 < 7740))])
        minA3 = np.min(fl3[(wl3 > 7590) & (wl3 < 7640)]) / cont3
        depths_A.append(1.0 - minA3)
        andmask_A_frac.append(np.mean(am3[(wl3 > 7590) & (wl3 < 7670)] > 0))
        contB3 = np.median(fl3[((wl3 > 6820) & (wl3 < 6855)) | ((wl3 > 6945) & (wl3 < 6980))])
        minB3 = np.min(fl3[(wl3 > 6865) & (wl3 < 6910)]) / contB3
        depths_B.append(1.0 - minB3)
        # Measure apparent shift of 7580-7685 (O2 A-band) between P3 and P4 WITHOUT masking tellurics
        dvA, _, _ = pairwise_rv_shift(
            wl3, fl3, iv3, (iv3 > 0), wl4, fl4, iv4, (iv4 > 0),
            7575.0, 7690.0, [], vmax=60.0
        )
        shifts_A.append(dvA)
        d_helio.append(r["helio_rv_4"] - r["helio_rv_3"])

    print(f"  High-SNR P3-P4 controls (N={len(hi)}):")
    print(f"  O2 A-band (7590-7640 A) fractional dip: median={np.nanmedian(depths_A):.3f}, range=[{np.nanmin(depths_A):.3f}, {np.nanmax(depths_A):.3f}]")
    print(f"  O2 A-band ANDMASK>0 frac: median={np.nanmedian(andmask_A_frac):.3f}")
    print(f"  O2 B-band (6865-6910 A) fractional dip: median={np.nanmedian(depths_B):.3f}, range=[{np.nanmin(depths_B):.3f}, {np.nanmax(depths_B):.3f}]")
    print(f"  O2 A-band apparent shift dv(P4-P3): median={np.nanmedian(shifts_A):+.2f} km/s, MAD={np.nanmedian(np.abs(np.array(shifts_A)-np.nanmedian(shifts_A)))*1.4826:.2f} km/s")
    print(f"  Mean delta HELIO_RV (P4 - P3): {np.mean(d_helio):+.2f} km/s")

    # Also check residual sky emission around 5577, 6300, 6364, 7246, 8344 A
    for lam_sky, name in [(5578.9, "OI5577_vac"), (6302.0, "OI6300_vac"), (6365.5, "OI6364_vac")]:
        spks = []
        mfrac = []
        for _, r in hi.iterrows():
            wl3, fl3, iv3, am3, _, _ = cache_spec[int(r["obsid_3"])]
            win = (wl3 > lam_sky - 15) & (wl3 < lam_sky + 15)
            cont = np.median(fl3[((wl3 > lam_sky - 35) & (wl3 < lam_sky - 15)) | ((wl3 > lam_sky + 15) & (wl3 < lam_sky + 35))])
            spks.append(np.max(np.abs(fl3[win] - cont)) / max(1e-6, cont))
            mfrac.append(np.mean(am3[win] > 0))
        print(f"  Sky {name} ({lam_sky} A): median max|res|/cont={np.median(spks):.3f}, ANDMASK>0 frac={np.median(mfrac):.3f}")


def measure_differential_broadening(wl1, fl1, iv1, m1, wl2, fl2, iv2, m2, dv_init, wmin, wmax, exclude_ranges):
    """Fit differential Gaussian broadening dsig2 (in (km/s)^2) between spec1 and spec2
    after aligning spec2 by dv_init.
    Positive dsig2 means spec2 is BROADER than spec1 (convolve spec1 by sqrt(dsig2) to match spec2).
    Negative dsig2 means spec1 is BROADER than spec2 (convolve spec2 by sqrt(-dsig2) to match spec1).
    """
    dl = np.log(10.0) * 0.0001
    grid_ln = np.arange(np.log(wmin), np.log(wmax), dl)
    grid_wl = np.exp(grid_ln)
    pix_kms = dl * C_KMS  # 69.03 km/s per pixel

    seg1 = (wl1 >= wmin - 20) & (wl1 <= wmax + 20) & m1
    seg2 = (wl2 >= wmin - 20) & (wl2 <= wmax + 20) & m2
    for a, b in exclude_ranges:
        seg1 &= ~((wl1 >= a) & (wl1 <= b))
        seg2 &= ~((wl2 >= a) & (wl2 <= b))
    nf1, niv1, ok1 = norm_segment(wl1, fl1, iv1, seg1, deg=3)
    nf2, niv2, ok2 = norm_segment(wl2, fl2, iv2, seg2, deg=3)
    if nf1 is None or nf2 is None:
        return np.nan, np.nan

    ln1 = np.log(wl1)
    ln2 = np.log(wl2)
    f1_g = np.interp(grid_ln, ln1, nf1)
    iv1_g = np.interp(grid_ln, ln1, niv1)
    ok1_g = np.interp(grid_ln, ln1, ok1.astype(float)) > 0.99

    shift_ln = dv_init / C_KMS
    f2_g = np.interp(grid_ln + shift_ln, ln2, nf2)
    iv2_g = np.interp(grid_ln + shift_ln, ln2, niv2)
    ok2_g = np.interp(grid_ln + shift_ln, ln2, ok2.astype(float)) > 0.99

    valid = ok1_g & ok2_g & (iv1_g > 0) & (iv2_g > 0)
    for a, b in exclude_ranges:
        valid &= ~((grid_wl >= a - 8.0) & (grid_wl <= b + 8.0))
    valid[:8] = False
    valid[-8:] = False
    if valid.sum() < 40:
        return np.nan, np.nan

    w_v = (iv1_g[valid] * iv2_g[valid]) / np.maximum(1e-12, iv1_g[valid] + iv2_g[valid])
    x_v = (grid_ln[valid] - grid_ln[valid].mean()) / (grid_ln[valid].std() + 1e-12)

    # Oversample 4x for smooth sub-pixel Gaussian convolution
    ov = 4
    grid_hi = np.linspace(grid_ln[0], grid_ln[-1], (len(grid_ln) - 1) * ov + 1)
    pix_hi_kms = pix_kms / ov
    f1_hi = np.interp(grid_hi, ln1, nf1)
    f2_hi = np.interp(grid_hi + shift_ln, ln2, nf2)
    idx_v = np.flatnonzero(valid) * ov

    def loss(s_signed):
        # s_signed in km/s; dsig2 = sign(s)*s^2
        if abs(s_signed) < 0.5:
            a1 = f1_hi[idx_v]
            a2 = f2_hi[idx_v]
        elif s_signed > 0:
            sig_px = s_signed / pix_hi_kms
            a1 = gaussian_filter1d(f1_hi, sig_px, mode="nearest")[idx_v]
            a2 = f2_hi[idx_v]
        else:
            sig_px = (-s_signed) / pix_hi_kms
            a1 = f1_hi[idx_v]
            a2 = gaussian_filter1d(f2_hi, sig_px, mode="nearest")[idx_v]
        diff = a2 - a1
        sw = np.sum(w_v)
        m0 = np.sum(w_v * diff) / sw
        m1_s = np.sum(w_v * diff * x_v) / np.sum(w_v * x_v * x_v)
        r = diff - m0 - m1_s * x_v
        return float(np.sum(w_v * r * r))

    grid_s = np.linspace(-90.0, 90.0, 37)
    vals = [loss(s) for s in grid_s]
    bi = int(np.argmin(vals))
    lo = grid_s[max(0, bi - 2)]
    hi = grid_s[min(len(grid_s) - 1, bi + 2)]
    res = minimize_scalar(loss, bounds=(lo, hi), method="bounded", options={"xatol": 0.1})
    s_best = float(res.x)
    dsig2 = np.sign(s_best) * (s_best ** 2)
    return s_best, dsig2


def main():
    man = pd.read_csv(CACHE_DIR / "control_manifest.csv")
    print(f"Loaded manifest: {len(man)} spectra, {man['uid'].nunique()} stars")
    check_date_headers(man)

    cache_spec = {}
    for o in man["obsid"]:
        cache_spec[int(o)] = load_control_spectrum(int(o))

    check_tellurics_and_skylines(man, cache_spec)

    # Standard telluric + skyline + Halpha exclusion windows (vacuum Angstrom)
    EXCL_STD = [
        (5560, 5600),  # OI 5577
        (5860, 5930),  # Na D (also interstellar/sky) - wait, keep Na D separate; test excluding first
        (6280, 6380),  # OI 6300, 6364 + O2 gamma
        (6545, 6585),  # Halpha (activity!)
        (6855, 6960),  # O2 B-band
        (7150, 7350),  # H2O
        (7580, 7705),  # O2 A-band
        (8120, 8175),  # H2O near Na I (careful: Na I 8183/8195 is at 8185.5, 8197.0 vac!)
        (8215, 8380),  # H2O
    ]
    # Note: red-arm atomic + molecular clean region: 6000-8850 with EXCL_STD
    # Also test: red-mid (6000-7570) vs red-far (7710-8850) vs blue-arm (4400-5550)

    print("\n=== 3. PAIRWISE DIFFERENTIAL RV & BROADENING ON REPEAT CONTROLS ===")
    pairs_to_test = [
        ("P1->P2 SPID=6 (same fiber!)", "P1", "P2", 6, 6),
        ("P1->P2 all SPID (dM)", "P1", "P2", None, None),
        ("P3->P4 SPID=2 (dM same fiber)", "P3", "P4", 2, 2),
        ("P3->P4 SPID=2 (K same fiber)", "P3", "P4", 2, 2),
        ("P1->P3 cross-field", "P1", "P3", None, None),
        ("P2->P3 cross-field", "P2", "P3", None, None),
        ("P2->P4 cross-field", "P2", "P4", None, None),
    ]

    all_pair_rows = []
    for label, t1, t2, sp1, sp2 in pairs_to_test:
        d1 = man[man["plate_tag"] == t1]
        d2 = man[man["plate_tag"] == t2]
        m = d1.merge(d2, on="uid", suffixes=("_1", "_2"))
        if sp1 is not None:
            m = m[(m["spid_1"] == sp1) & (m["spid_2"] == sp2)]
        if "(dM" in label:
            m = m[m["subclass_1"].astype(str).str.startswith("dM")]
        if "(K " in label:
            m = m[m["subclass_1"].astype(str).str.startswith("K")]
        rows = []
        for _, r in m.iterrows():
            o1, o2 = int(r["obsid_1"]), int(r["obsid_2"])
            wl1, fl1, iv1, am1, _, _ = cache_spec[o1]
            wl2, fl2, iv2, am2, _, _ = cache_spec[o2]
            m1 = (iv1 > 0) & (am1 == 0)
            m2 = (iv2 > 0) & (am2 == 0)
            dv_pipe = (r["z_hdr_2"] - r["z_hdr_1"]) * C_KMS
            dv_red, err_red, npix = pairwise_rv_shift(wl1, fl1, iv1, m1, wl2, fl2, iv2, m2, 6000.0, 8850.0, EXCL_STD)
            dv_mid, _, _ = pairwise_rv_shift(wl1, fl1, iv1, m1, wl2, fl2, iv2, m2, 6000.0, 7560.0, EXCL_STD)
            dv_far, _, _ = pairwise_rv_shift(wl1, fl1, iv1, m1, wl2, fl2, iv2, m2, 7710.0, 8850.0, EXCL_STD)
            dv_blu, _, _ = pairwise_rv_shift(wl1, fl1, iv1, m1, wl2, fl2, iv2, m2, 4400.0, 5540.0, EXCL_STD)
            # Differential broadening on red arm
            s_br, dsig2 = measure_differential_broadening(wl1, fl1, iv1, m1, wl2, fl2, iv2, m2, dv_red if np.isfinite(dv_red) else 0.0, 6000.0, 8850.0, EXCL_STD)
            # Telluric O2 A-band shift (without masking tellurics)
            dv_tell, _, _ = pairwise_rv_shift(wl1, fl1, iv1, (iv1 > 0), wl2, fl2, iv2, (iv2 > 0), 7575.0, 7690.0, [], vmax=60.0)
            dhelio = r["helio_rv_2"] - r["helio_rv_1"]
            # If telluric is at Earth rest frame: check both dv_tell - dhelio and dv_tell + dhelio
            rows.append({
                "group": label, "uid": r["uid"], "sub": r["subclass_1"],
                "sp1": int(r["spid_1"]), "sp2": int(r["spid_2"]),
                "fib1": int(r["fiberid_1"]), "fib2": int(r["fiberid_2"]),
                "snri1": r["snri_1"], "snri2": r["snri_2"],
                "dv_pipe": dv_pipe, "dv_red": dv_red, "err_red": err_red,
                "dv_mid": dv_mid, "dv_far": dv_far, "dv_blu": dv_blu,
                "dv_chrom": dv_far - dv_mid,
                "s_broad": s_br, "dsig2": dsig2,
                "dv_tell": dv_tell, "dhelio": dhelio,
            })
        df_r = pd.DataFrame(rows)
        all_pair_rows.append(df_r)
        if len(df_r) == 0:
            continue
        def stats(arr):
            a = np.asarray(arr, float)
            a = a[np.isfinite(a)]
            if len(a) == 0:
                return "nan"
            med = np.median(a)
            mad = np.median(np.abs(a - med)) * 1.4826
            return f"med={med:+6.2f}, MAD={mad:5.2f} (N={len(a)})"
        print(f"\n  [{label}] (N={len(df_r)})")
        print(f"    dv_pipe (Z*c): {stats(df_r['dv_pipe'])}")
        print(f"    dv_red  (6-8.8): {stats(df_r['dv_red'])}")
        print(f"    dv_mid  (6-7.5): {stats(df_r['dv_mid'])}")
        print(f"    dv_far  (7.7-8.8): {stats(df_r['dv_far'])}")
        print(f"    dv_blu  (4.4-5.5): {stats(df_r['dv_blu'])}")
        print(f"    dv_chrom(far-mid): {stats(df_r['dv_chrom'])}")
        print(f"    dv_tell (O2-A): {stats(df_r['dv_tell'])} | dhelio={df_r['dhelio'].mean():+.2f}")
        print(f"    dv_tell + dhelio: {stats(df_r['dv_tell'] + df_r['dhelio'])} | dv_tell - dhelio: {stats(df_r['dv_tell'] - df_r['dhelio'])}")
        print(f"    s_broad (km/s): {stats(df_r['s_broad'])} | dsig2: {stats(df_r['dsig2'])}")

    df_all = pd.concat(all_pair_rows, ignore_index=True)
    df_all.to_csv("lampair211/results/control_exploratory_pairs.csv", index=False)

    # Print individual rows of P1->P2 SPID=6 so we see fiber dependence and exact offsets!
    print("\n=== 4. INDIVIDUAL ROWS: P1->P2 SPID=6 (same spectrograph as target visits 1 & 2) ===")
    sub_a = df_all[df_all["group"] == "P1->P2 SPID=6 (same fiber!)"].sort_values("fib1")
    print(sub_a[["uid", "sub", "fib1", "snri1", "snri2", "dv_pipe", "dv_red", "dv_mid", "dv_far", "dv_tell", "s_broad"]].round(2).to_string(index=False))

    print("\n=== 5. INDIVIDUAL ROWS: P3->P4 SPID=2 dM (same spectrograph as target visits 3 & 4) ===")
    sub_b = df_all[df_all["group"] == "P3->P4 SPID=2 (dM same fiber)"].sort_values("fib1")
    print(sub_b[["uid", "sub", "fib1", "snri1", "snri2", "dv_pipe", "dv_red", "dv_mid", "dv_far", "dv_tell", "s_broad"]].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
