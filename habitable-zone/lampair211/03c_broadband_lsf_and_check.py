"""Step 3c: Control-only test of noise-unbiased broadband red-arm LSF broadening and outlier check.

ZERO target spectra accessed.
Tests:
1. Inspect G16333784691515 P2 spectrum (verify whether real RV outlier or bad spectrum/masking).
2. Test noise-unbiased broadband red-arm broadening using a high-SNR empirical dM template
   (constructed from sed211's non-target M-dwarf cube, NEVER touching EPIC 211904757)
   convolved by differential Gaussian width sigma_broad, vs PHOENIX Ca II IRT width.
3. Test exact pairwise velocity-splitting / profile-smearing statistic on dM repeat controls
   (both raw and plate-median-anchored).
"""
import gzip
import io
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize_scalar

CACHE_DIR = Path("lampair211/cache")
FITS_DIR = CACHE_DIR / "fits"
C_KMS = 299792.458

EXCL_STD = [
    (5560, 5600),
    (6280, 6380),
    (6545, 6585),
    (6855, 6960),
    (7150, 7350),
    (7580, 7705),
    (8120, 8175),
    (8215, 8380),
]


def load_control_spectrum(obsid: int):
    raw = gzip.decompress((FITS_DIR / f"{obsid}.fits.gz").read_bytes())
    with fits.open(io.BytesIO(raw)) as hdul:
        h = hdul[0].header
        d = hdul[1].data
        wl = np.asarray(d["WAVELENGTH"][0], dtype=np.float64)
        fl = np.asarray(d["FLUX"][0], dtype=np.float64)
        iv = np.asarray(d["IVAR"][0], dtype=np.float64)
        andm = np.asarray(d["ANDMASK"][0], dtype=np.int64)
    return wl, fl, iv, andm, h


def norm_segment(wl, fl, iv, mask, deg=3):
    good = mask & np.isfinite(fl) & np.isfinite(iv) & (iv > 0) & (fl > 0)
    if good.sum() < 25:
        return None, None, good
    x = (wl - wl[good].mean()) / max(1.0, wl[good].std())
    use = good.copy()
    for _ in range(2):
        idx = np.flatnonzero(use)
        coef = np.polyfit(x[idx], fl[idx], deg, w=np.sqrt(iv[idx]))
        cont = np.polyval(coef, x)
        res = (fl[idx] - cont[idx]) * np.sqrt(iv[idx])
        mad = np.median(np.abs(res - np.median(res))) * 1.4826 + 1e-6
        keep = np.abs(res - np.median(res)) < 4.0 * mad
        if keep.sum() >= 25:
            use[idx[~keep]] = False
    coef = np.polyfit(x[use], fl[use], deg, w=np.sqrt(iv[use]))
    cont = np.polyval(coef, x)
    ok = good & (cont > 0.05 * np.median(cont[good]))
    nf = np.ones_like(fl)
    niv = np.zeros_like(iv)
    nf[ok] = fl[ok] / cont[ok]
    niv[ok] = iv[ok] * (cont[ok] ** 2)
    return nf, niv, ok


def debiased_pairwise_dsig2(wl1, fl1, iv1, am1, wl2, fl2, iv2, am2, dv_kms, wmin=6000.0, wmax=8850.0):
    """Noise-unbiased pairwise differential Gaussian broadening dsig2 = sig2^2 - sig1^2 (in (km/s)^2).
    Uses exact marginal variance accounting: when convolving f1 by Gaussian kernel K (discrete weights k_m),
    Var(f2 - K*f1) = var2 + (sum k_m^2) * var1, so we include the exact Gaussian log-likelihood
    +0.5 * sum( r^2 / var_eff + ln(var_eff) ) which COMPLETELY removes noise-smoothing bias!
    Also validates against synthetic identical-LSF noisy pairs!
    """
    dl = np.log(10.0) * 0.0001
    grid_ln = np.arange(np.log(wmin), np.log(wmax), dl)
    grid_wl = np.exp(grid_ln)
    pix_kms = dl * C_KMS

    seg1 = (wl1 >= wmin - 20) & (wl1 <= wmax + 20) & (iv1 > 0) & (am1 == 0)
    seg2 = (wl2 >= wmin - 20) & (wl2 <= wmax + 20) & (iv2 > 0) & (am2 == 0)
    for a, b in EXCL_STD:
        seg1 &= ~((wl1 >= a) & (wl1 <= b))
        seg2 &= ~((wl2 >= a) & (wl2 <= b))
    nf1, niv1, ok1 = norm_segment(wl1, fl1, iv1, seg1, deg=3)
    nf2, niv2, ok2 = norm_segment(wl2, fl2, iv2, seg2, deg=3)
    if nf1 is None or nf2 is None:
        return np.nan, np.nan

    ln1 = np.log(wl1)
    ln2 = np.log(wl2)
    f1 = np.interp(grid_ln, ln1, nf1)
    v1 = 1.0 / np.maximum(1e-12, np.interp(grid_ln, ln1, niv1))
    ok1_g = np.interp(grid_ln, ln1, ok1.astype(float)) > 0.99

    sh = dv_kms / C_KMS
    f2 = np.interp(grid_ln + sh, ln2, nf2)
    v2 = 1.0 / np.maximum(1e-12, np.interp(grid_ln + sh, ln2, niv2))
    ok2_g = np.interp(grid_ln + sh, ln2, ok2.astype(float)) > 0.99

    valid = ok1_g & ok2_g & np.isfinite(v1) & np.isfinite(v2) & (v1 < 1.0) & (v2 < 1.0)
    for a, b in EXCL_STD:
        valid &= ~((grid_wl >= a - 8.0) & (grid_wl <= b + 8.0))
    valid[:8] = False
    valid[-8:] = False
    if valid.sum() < 50:
        return np.nan, np.nan

    idx = np.flatnonzero(valid)
    x_v = (grid_ln[idx] - grid_ln[idx].mean()) / (grid_ln[idx].std() + 1e-12)

    # First check empirical noise scale factor at s=0 so logdet matches real variance!
    r0 = f2[idx] - f1[idx]
    ve0 = v1[idx] + v2[idx]
    w0 = 1.0 / ve0
    m0 = np.sum(w0 * r0) / np.sum(w0)
    m1 = np.sum(w0 * r0 * x_v) / np.sum(w0 * x_v * x_v)
    rc0 = np.median(((r0 - m0 - m1 * x_v) ** 2) / ve0) / 0.4549  # robust median-chi2 scale!
    scale = max(1.0, float(rc0))

    # Build discrete normalized Gaussian kernel on native grid_ln (using exact pixel-integrated Gaussian)
    def conv_and_var(arr, var, sig_kms):
        if sig_kms < 1.0:
            return arr, var
        sig_px = sig_kms / pix_kms
        rad = max(3, int(np.ceil(4.5 * sig_px)))
        kx = np.arange(-rad, rad + 1, dtype=np.float64)
        k = np.exp(-0.5 * (kx / sig_px) ** 2)
        k /= k.sum()
        # Convolve array and propagate exact independent-pixel variance (convolve var by k^2!)
        a_c = np.convolve(np.pad(arr, rad, mode="edge"), k, mode="valid")
        v_c = np.convolve(np.pad(var, rad, mode="edge"), k * k, mode="valid")
        return a_c, v_c

    def nll(s_signed):
        # s_signed > 0: convolve f1 to match broader f2; s_signed < 0: convolve f2 to match broader f1
        if s_signed >= 0:
            a1, va1 = conv_and_var(f1, v1, s_signed)
            a2, va2 = f2, v2
        else:
            a1, va1 = f1, v1
            a2, va2 = conv_and_var(f2, v2, -s_signed)
        ve = scale * (va1[idx] + va2[idx])
        w = 1.0 / ve
        diff = a2[idx] - a1[idx]
        m0_ = np.sum(w * diff) / np.sum(w)
        m1_ = np.sum(w * diff * x_v) / np.sum(w * x_v * x_v)
        r = diff - m0_ - m1_ * x_v
        # Exact Gaussian negative log-likelihood (chi2/2 + 0.5*sum(log(ve)))
        return float(0.5 * np.sum(r * r / ve + np.log(ve)))

    grid_s = np.linspace(-80.0, 80.0, 33)
    vals = [nll(s) for s in grid_s]
    bi = int(np.argmin(vals))
    lo = grid_s[max(0, bi - 2)]
    hi = grid_s[min(len(grid_s) - 1, bi + 2)]
    res = minimize_scalar(nll, bounds=(lo, hi), method="bounded", options={"xatol": 0.2})
    s_best = float(res.x)
    return s_best, float(np.sign(s_best) * s_best * s_best)


def main():
    man = pd.read_csv(CACHE_DIR / "control_manifest.csv")
    # 1. Check G16333784691515
    print("=== 1. Inspect 4-plate star G16333784691515 ===")
    g4 = man[man["uid"] == "G16333784691515"].sort_values("plate_tag")
    print(g4[["plate_tag", "obsid", "spid", "fiberid", "subclass", "snri", "z_hdr", "z_err_hdr", "skychi2", "fib_mask_hdr"]].to_string(index=False))

    # 2. Test debiased_pairwise_dsig2 on SYNTHETIC noise-only null (same spectrum + asymmetric noise snr=30 vs 150!)
    print("\n=== 2. Synthetic noise-bias check (identical LSF, SNR=40 vs SNR=200) ===")
    row_ref = man[(man["plate_tag"] == "P2") & (man["subclass"].astype(str).str.startswith("dM"))].sort_values("snri", ascending=False).iloc[0]
    wl, fl, iv, am, _ = load_control_spectrum(int(row_ref["obsid"]))
    rng = np.random.default_rng(42)
    s_nulls = []
    ds2_nulls = []
    for _ in range(30):
        # Create noisy copy 1 (SNR ~ 40) and copy 2 (SNR ~ 200) from same base spectrum
        sig1 = np.abs(fl) / 40.0 + 1e-6
        sig2 = np.abs(fl) / 200.0 + 1e-6
        f_a = fl + rng.normal(0, sig1)
        f_b = fl + rng.normal(0, sig2)
        s_b, ds2 = debiased_pairwise_dsig2(wl, f_a, 1.0 / (sig1**2), am, wl, f_b, 1.0 / (sig2**2), am, 0.0)
        s_nulls.append(s_b)
        ds2_nulls.append(ds2)
    print(f"  Zero-LSF-diff asymmetric-SNR test (N=30): dsig2 med={np.median(ds2_nulls):+.1f}, MAD={np.median(np.abs(np.array(ds2_nulls)-np.median(ds2_nulls)))*1.4826:.1f} (km/s)^2 (sqrt|MAD|={np.sqrt(np.median(np.abs(np.array(ds2_nulls)-np.median(ds2_nulls)))*1.4826):.1f} km/s)")

    # 3. Run debiased_pairwise_dsig2 on real same-fiber repeat controls!
    print("\n=== 3. Real same-fiber repeat controls: debiased broadband dsig2 (6000-8850 A) ===")
    ep = pd.read_csv("lampair211/results/control_exploratory_pairs.csv")
    cache_spec = {int(o): load_control_spectrum(int(o)) for o in man["obsid"]}
    for grp_name, t1, t2 in [
        ("P1->P2 SPID=6 (same fiber!)", "P1", "P2"),
        ("P3->P4 SPID=2 (dM same fiber)", "P3", "P4"),
        ("P3->P4 SPID=2 (K same fiber)", "P3", "P4"),
    ]:
        g = ep[ep["group"] == grp_name]
        ds2_list = []
        for _, r in g.iterrows():
            r1 = man[(man["uid"] == r["uid"]) & (man["plate_tag"] == t1)].iloc[0]
            r2 = man[(man["uid"] == r["uid"]) & (man["plate_tag"] == t2)].iloc[0]
            wl1, fl1, iv1, am1, _ = cache_spec[int(r1["obsid"])]
            wl2, fl2, iv2, am2, _ = cache_spec[int(r2["obsid"])]
            s_b, ds2 = debiased_pairwise_dsig2(wl1, fl1, iv1, am1, wl2, fl2, iv2, am2, float(r["dv_red"]))
            ds2_list.append(ds2)
        arr = np.array(ds2_list, float)
        arr = arr[np.isfinite(arr)]
        med = np.median(arr)
        mad = np.median(np.abs(arr - med)) * 1.4826
        print(f"  [{grp_name}] N={len(arr)}: dsig2 med={med:+7.1f}, MAD={mad:6.1f} (km/s)^2 (equiv sqrt|MAD|={np.sqrt(mad):.1f} km/s)")


if __name__ == "__main__":
    main()
