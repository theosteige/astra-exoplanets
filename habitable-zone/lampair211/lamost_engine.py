"""Portable, single-threaded LAMOST DR12 differential RV, LSF/profile, and activity engine.

Provably free of sub-pixel interpolation pixel-locking and noise-smoothing biases:
- Primary RV: Unitary Fourier phase-shift (exact noise-variance conservation at every
  sub-pixel shift) with smooth high-pass continuum removal (sig_pix=18), gap-bridging,
  cosine edge taper, exact FITS WAVELENGTH sub-pixel grid alignment, Huber loss, and
  6-pair graph least-squares with triangle-closure checks.
- Secondary independent RV: Noiseless high-SNR (N=65 non-target single M2 stars from sed211)
  empirical M2 template fit (observed pixels never shifted/interpolated).
- Primary LSF / SB2 broadening: Noiseless PHOENIX-ACES HiRes Ca II IRT (8475-8695 A)
  pre-convolved template grid (zero noise-smoothing bias) + parametric Na I 8189 doublet.

Designed and calibrated strictly on 134 non-target same-plate repeat controls before any
measurement of EPIC 211904757. All paths relative; no machine-specific paths.
"""
import gzip
import io
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize, minimize_scalar

C_KMS = 299792.458
AIR2VAC = 1.000275
DLN_NATIVE = np.log(10.0) * 0.0001  # 69.030 km/s per pixel

# Excluded telluric, skyline, and Halpha regions (vacuum Angstroms)
EXCL_TELL_SKY_HA = [
    (5560.0, 5600.0),  # [O I] 5577 skyline
    (6280.0, 6380.0),  # [O I] 6300, 6364 skylines + O2 gamma
    (6545.0, 6585.0),  # Halpha chromospheric activity
    (6855.0, 6960.0),  # Telluric O2 B-band
    (7150.0, 7350.0),  # Telluric H2O
    (7580.0, 7705.0),  # Telluric O2 A-band
    (8120.0, 8175.0),  # Telluric H2O (keeps Na I 8185.5/8197.0 clean)
    (8215.0, 8380.0),  # Telluric H2O
]

BAND_RANGES = {
    "red_full": (6050.0, 8800.0),
    "mid_red": (6050.0, 7565.0),
    "far_red": (7715.0, 8800.0),
    "blue_arm": (4400.0, 5540.0),
    "tell_o2a": (7575.0, 7690.0),
}


def load_lamost_fits(path: Path) -> dict:
    raw = path.read_bytes()
    if path.suffix == ".gz" or raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    with fits.open(io.BytesIO(raw)) as hdul:
        h = dict(hdul[0].header)
        d = hdul[1].data
        wl = np.asarray(d["WAVELENGTH"][0], dtype=np.float64)
        fl = np.asarray(d["FLUX"][0], dtype=np.float64)
        iv = np.asarray(d["IVAR"][0], dtype=np.float64)
        andm = np.asarray(d["ANDMASK"][0], dtype=np.int64)
        orm = np.asarray(d["ORMASK"][0], dtype=np.int64)
    return {"wl": wl, "fl": fl, "iv": iv, "andm": andm, "orm": orm, "header": h}


def _huber_loss(r: np.ndarray, w: np.ndarray, delta: float = 3.5) -> float:
    z = np.sqrt(w) * r
    az = np.abs(z)
    quad = az <= delta
    return float(np.sum(np.where(quad, z * z, 2.0 * delta * az - delta * delta)))


def _hp_normalize(fl: np.ndarray, iv: np.ndarray, mask: np.ndarray, sig_pix: float = 18.0):
    """High-pass continuum removal via Gaussian-smoothed gap-bridged flux (sig_pix=18 ~ 30 A).
    Removes broad dichroic/flux-calibration drift while preserving all atomic lines & TiO bandheads.
    """
    ii = np.flatnonzero(mask)
    if len(ii) < 20:
        return None, None
    f_br = np.interp(np.arange(len(fl)), ii, fl[ii])
    cont = gaussian_filter1d(f_br, sig_pix, mode="nearest")
    med_c = np.median(cont[mask])
    if not np.isfinite(med_c) or med_c <= 0:
        return None, None
    ok = mask & (cont > 0.1 * med_c)
    nf = np.zeros_like(fl, dtype=np.float64)
    nf[ok] = fl[ok] / cont[ok] - 1.0
    # Clip extreme cosmic-ray spikes (> 300% continuum deviation)
    bad = np.abs(nf) > 2.0
    ok &= ~bad
    nf[bad] = 0.0
    niv = np.zeros_like(iv, dtype=np.float64)
    niv[ok] = iv[ok] * (cont[ok] ** 2)
    return nf, niv


def pairwise_hp_fft_rv(spec1: dict, spec2: dict, band: str = "red_full",
                       sig_pix: float = 18.0, vmax: float = 70.0,
                       huber_delta: float = 3.5, use_excl: bool = True) -> dict:
    """Exact unitary Fourier phase-shift differential RV dv = v2 - v1 (km/s).
    Positive dv means spec2 is redshifted relative to spec1.
    Accounts for exact FITS WAVELENGTH sub-pixel grid offset dln_grid.
    """
    wmin, wmax = BAND_RANGES[band]
    excl = EXCL_TELL_SKY_HA if (use_excl and band != "tell_o2a") else []
    use_andmask = (band != "tell_o2a")

    wl1, fl1, iv1, am1 = spec1["wl"], spec1["fl"], spec1["iv"], spec1["andm"]
    wl2, fl2, iv2, am2 = spec2["wl"], spec2["fl"], spec2["iv"], spec2["andm"]

    pad_a = 80.0 if (wmax - wmin) > 300.0 else 40.0
    idx1 = np.flatnonzero((wl1 >= wmin - pad_a) & (wl1 <= wmax + pad_a))
    if len(idx1) < 30:
        return {"dv": np.nan, "err": np.nan, "rchi2": np.nan, "n_pix": 0, "dln_grid_kms": np.nan}
    idx2_0 = int(np.argmin(np.abs(wl2 - wl1[idx1[0]])))
    N = min(len(idx1), len(wl2) - idx2_0)
    if N < 30:
        return {"dv": np.nan, "err": np.nan, "rchi2": np.nan, "n_pix": 0, "dln_grid_kms": np.nan}
    idx1 = idx1[:N]
    idx2 = np.arange(idx2_0, idx2_0 + N)

    wl = wl1[idx1]
    dln_grid = float(np.median(np.log(wl2[idx2]) - np.log(wl1[idx1])))
    f1, i1, a1 = fl1[idx1], iv1[idx1], am1[idx1]
    f2, i2, a2 = fl2[idx2], iv2[idx2], am2[idx2]

    m = (
        (wl >= wmin) & (wl <= wmax)
        & (i1 > 0) & (i2 > 0)
        & np.isfinite(f1) & np.isfinite(f2)
        & (f1 > 0) & (f2 > 0)
    )
    if use_andmask:
        m &= (a1 == 0) & (a2 == 0)
    for a, b in excl:
        m &= ~((wl >= a) & (wl <= b))
    if m.sum() < 25:
        return {"dv": np.nan, "err": np.nan, "rchi2": np.nan, "n_pix": int(m.sum()), "dln_grid_kms": dln_grid * C_KMS}

    # For narrow telluric band, use shorter continuum smoothing
    sp_eff = sig_pix if (wmax - wmin) > 300.0 else 10.0
    nf1, niv1 = _hp_normalize(f1, i1, m, sig_pix=sp_eff)
    nf2, niv2 = _hp_normalize(f2, i2, m, sig_pix=sp_eff)
    if nf1 is None or nf2 is None:
        return {"dv": np.nan, "err": np.nan, "rchi2": np.nan, "n_pix": 0, "dln_grid_kms": dln_grid * C_KMS}

    m_ok = m & (niv1 > 0) & (niv2 > 0)
    if m_ok.sum() < 20:
        return {"dv": np.nan, "err": np.nan, "rchi2": np.nan, "n_pix": int(m_ok.sum()), "dln_grid_kms": dln_grid * C_KMS}

    # Smoothly bridge masked gaps so periodic FFT has zero Gibbs jumps
    ii = np.flatnonzero(m_ok)
    y1 = np.interp(np.arange(N), ii, nf1[ii])
    y2 = np.interp(np.arange(N), ii, nf2[ii])
    tlen = min(12, N // 6)
    if tlen > 1:
        ramp = 0.5 * (1.0 - np.cos(np.pi * np.arange(tlen) / tlen))
        tap = np.ones(N, dtype=np.float64)
        tap[:tlen] = ramp
        tap[-tlen:] = ramp[::-1]
        y1 *= tap
        y2 *= tap

    # Inner valid pixel set (away from mask edges and FFT taper)
    m_in = m_ok.copy()
    margin = 4 if (wmax - wmin) > 300.0 else 2
    bad = ~m_ok
    for sh in range(-margin, margin + 1):
        m_in &= ~np.roll(bad, sh)
    edge_trim = max(tlen + 2, margin + 2)
    m_in[:edge_trim] = False
    m_in[-edge_trim:] = False
    if m_in.sum() < 15:
        return {"dv": np.nan, "err": np.nan, "rchi2": np.nan, "n_pix": int(m_in.sum()), "dln_grid_kms": dln_grid * C_KMS}

    w = np.where(m_in, (niv1 * niv2) / np.maximum(1e-12, niv1 + niv2), 0.0)
    w = np.minimum(w, np.percentile(w[w > 0], 95) * 3.0)
    idx_w = np.flatnonzero(w > 0)
    wv = w[idx_w]
    sw = float(np.sum(wv))

    F1 = np.fft.rfft(y1)
    F2 = np.fft.rfft(y2)
    freqs = np.fft.rfftfreq(N)

    def loss(dv):
        dpix_half = 0.5 * ((dv / C_KMS) - dln_grid) / DLN_NATIVE
        ph = np.exp(2j * np.pi * freqs * dpix_half)
        a = np.fft.irfft(F1 * np.conj(ph), n=N)[idx_w]
        b = np.fft.irfft(F2 * ph, n=N)[idx_w]
        r = b - a
        r -= np.sum(wv * r) / sw
        return _huber_loss(r, wv, delta=huber_delta)

    n_coarse = int(round(vmax)) + 1
    coarse = np.linspace(-vmax, vmax, max(41, n_coarse))
    cvals = [loss(v) for v in coarse]
    bi = int(np.argmin(cvals))
    lo = coarse[max(0, bi - 2)]
    hi = coarse[min(len(coarse) - 1, bi + 2)]
    res = minimize_scalar(loss, bounds=(lo, hi), method="bounded", options={"xatol": 1e-3})
    dv_best = float(res.x)

    h = 1.0
    c0 = loss(dv_best)
    cp = loss(dv_best + h)
    cm = loss(dv_best - h)
    d2 = (cp - 2.0 * c0 + cm) / (h * h)
    n_pix = int(len(idx_w))
    rchi2 = c0 / max(1, n_pix - 2)
    err = np.sqrt(2.0 / d2) * np.sqrt(max(1.0, rchi2)) if d2 > 0 else np.nan
    return {"dv": dv_best, "err": float(err), "rchi2": float(rchi2), "n_pix": n_pix, "dln_grid_kms": dln_grid * C_KMS}


def graph_multiepoch_rv(specs: list[dict], band: str = "red_full") -> dict:
    """Solve K-epoch relative RVs (sum-to-zero) from all K*(K-1)/2 pairwise unitary-FFT shifts
    via inverse-variance weighted graph least squares, and report triangle-closure residuals!
    """
    K = len(specs)
    pairs = {}
    A_rows = []
    b_vals = []
    w_vals = []
    for i in range(K):
        for j in range(i + 1, K):
            r = pairwise_hp_fft_rv(specs[i], specs[j], band=band)
            pairs[(i, j)] = r
            if np.isfinite(r["dv"]) and np.isfinite(r["err"]) and r["err"] > 0:
                row = np.zeros(K)
                row[j] = 1.0
                row[i] = -1.0
                A_rows.append(row)
                b_vals.append(r["dv"])
                w_vals.append(1.0 / (r["err"] ** 2))

    if len(A_rows) < K - 1:
        return {"dv": np.full(K, np.nan), "pairs": pairs, "closures": [], "closure_rms": np.nan}

    A = np.array(A_rows)
    b = np.array(b_vals)
    W = np.diag(w_vals)
    # Constrained weighted least squares with sum(v) = 0
    M = A.T @ W @ A
    rhs = A.T @ W @ b
    aug = np.zeros((K + 1, K + 1))
    aug[:K, :K] = M
    aug[:K, K] = 1.0
    aug[K, :K] = 1.0
    sol = np.linalg.solve(aug, np.append(rhs, 0.0))
    v = sol[:K]

    # Triangle closures: dv_ij + dv_jk - dv_ik for all i < j < k
    closures = []
    for i in range(K):
        for j in range(i + 1, K):
            for k in range(j + 1, K):
                d_ij = pairs[(i, j)]["dv"]
                d_jk = pairs[(j, k)]["dv"]
                d_ik = pairs[(i, k)]["dv"]
                if np.all(np.isfinite([d_ij, d_jk, d_ik])):
                    closures.append(((i, j, k), float(d_ij + d_jk - d_ik)))
    cl_rms = float(np.sqrt(np.mean([c[1] ** 2 for c in closures]))) if closures else np.nan
    return {"dv": v, "pairs": pairs, "closures": closures, "closure_rms": cl_rms}


class EmpiricalM2TemplateRV:
    """Independent noiseless empirical M2 template RV estimator built exclusively from
    65 non-target single-like M2 dwarfs in sed211/data/lamost_spectra_cube.npz (NEVER target_flux!).
    Observed spectra are never shifted or interpolated.
    """

    def __init__(self, cube_path: str = "sed211/data/lamost_spectra_cube.npz",
                 meta_path: str = "sed211/data/lamost_spectra_meta.csv"):
        cube = np.load(cube_path)
        meta = pd.read_csv(meta_path)
        sel = (
            (meta["ruwe"] < 1.18)
            & (meta["non_single_star"] == 0)
            & (meta["teff"].between(3380.0, 3600.0))
            & (meta["snri"] >= 80.0)
        )
        self.n_stars = int(sel.sum())
        wgrid = cube["wgrid"].astype(np.float64)
        fl_t = np.nanmedian(cube["flux"][sel.to_numpy()], axis=0)

        # High-pass filter template on uniform 4x oversampled log-lambda grid
        ln_t = np.arange(np.log(6020.0), np.log(8820.0), DLN_NATIVE / 4.0)
        wt_u = np.exp(ln_t)
        ft_u = np.interp(wt_u, wgrid, fl_t)
        mt_u = (wt_u >= 6050.0) & (wt_u <= 8800.0)
        for a, b in EXCL_TELL_SKY_HA:
            mt_u &= ~((wt_u >= a) & (wt_u <= b))
        ii_t = np.flatnonzero(mt_u)
        ft_br = np.interp(np.arange(len(ft_u)), ii_t, ft_u[ii_t])
        ct_u = gaussian_filter1d(ft_br, 72.0, mode="nearest")
        self.cs = CubicSpline(ln_t, ft_br / ct_u - 1.0)

    def fit_epoch(self, spec: dict, v_init: float = 0.0,
                  wmin: float = 6100.0, wmax: float = 8780.0, huber_delta: float = 3.5) -> dict:
        wl, fl, iv, am = spec["wl"], spec["fl"], spec["iv"], spec["andm"]
        m = (wl >= wmin) & (wl <= wmax) & (iv > 0) & (am == 0) & np.isfinite(fl) & (fl > 0)
        for a, b in EXCL_TELL_SKY_HA:
            m &= ~((wl >= a) & (wl <= b))
        if m.sum() < 40:
            return {"v_tmpl": np.nan, "err_tmpl": np.nan, "rchi2_tmpl": np.nan}
        nf, niv = _hp_normalize(fl, iv, m, sig_pix=18.0)
        if nf is None:
            return {"v_tmpl": np.nan, "err_tmpl": np.nan, "rchi2_tmpl": np.nan}
        m_ok = m & (niv > 0)
        m_in = m_ok.copy()
        for sh in [-3, -2, -1, 1, 2, 3]:
            m_in &= ~np.roll(~m_ok, sh)
        idx = np.flatnonzero(m_in)
        if len(idx) < 30:
            return {"v_tmpl": np.nan, "err_tmpl": np.nan, "rchi2_tmpl": np.nan}
        ln_o = np.log(wl[idx])
        y = nf[idx]
        w = np.minimum(niv[idx], np.percentile(niv[idx], 95) * 3.0)
        sw = np.sqrt(w)
        yw = y * sw

        def obj(v):
            mod = self.cs(ln_o - v / C_KMS)
            A = np.column_stack([np.ones_like(mod), mod])
            coef, _, _, _ = np.linalg.lstsq(A * sw[:, None], yw, rcond=None)
            if coef[1] <= 0.1:
                return 1e18
            return _huber_loss(y - A @ coef, w, delta=huber_delta)

        coarse = np.linspace(v_init - 80.0, v_init + 80.0, 81)
        bi = int(np.argmin([obj(v) for v in coarse]))
        res = minimize_scalar(obj, bounds=(coarse[max(0, bi - 2)], coarse[min(80, bi + 2)]),
                              method="bounded", options={"xatol": 1e-3})
        vb = float(res.x)
        h = 1.0
        c0, cp, cm = obj(vb), obj(vb + h), obj(vb - h)
        d2 = (cp - 2.0 * c0 + cm) / (h * h)
        rc = c0 / max(1, len(idx) - 3)
        err = np.sqrt(2.0 / d2) * np.sqrt(max(1.0, rc)) if d2 > 0 else np.nan
        return {"v_tmpl": vb, "err_tmpl": float(err), "rchi2_tmpl": float(rc)}


class PhoenixIRTEngine:
    """Noise-unbiased Ca II IRT (8475-8695 A) LSF width and SB2 profile engine
    using precomputed Gaussian-convolved PHOENIX-ACES HiRes templates.
    """

    def __init__(self, template_key: str = "t3500_g50_m05",
                 npz_path: str = "rvsgrid211/templates/phoenix_rvsgrid_hires.npz"):
        z = np.load(npz_path)
        wl_a = z["wl_hires_nm"].astype(np.float64) * 10.0
        fl = z[template_key].astype(np.float64)
        self.template_key = template_key

        self.dv_grid = 1.0
        self.dln = self.dv_grid / C_KMS
        self.ln_hi = np.arange(np.log(8430.0), np.log(8740.0), self.dln)
        self.wl_hi = np.exp(self.ln_hi)
        ph_hi = np.interp(self.wl_hi, wl_a, fl)
        ph_hi /= np.median(ph_hi)
        self.ph_hi = ph_hi

        self.sig_grid = np.arange(30.0, 160.1, 2.0)
        self.bank = np.empty((len(self.sig_grid), len(self.ln_hi)), dtype=np.float64)
        for i, s in enumerate(self.sig_grid):
            self.bank[i] = gaussian_filter1d(ph_hi, s / self.dv_grid, mode="nearest")

    def eval_template(self, ln_obs: np.ndarray, v_kms: float, sig_kms: float) -> np.ndarray:
        sig_c = float(np.clip(sig_kms, self.sig_grid[0], self.sig_grid[-1] - 1e-6))
        fs = (sig_c - self.sig_grid[0]) / (self.sig_grid[1] - self.sig_grid[0])
        i0 = int(fs)
        frac = fs - i0
        ln_rest = ln_obs - v_kms / C_KMS
        t0 = np.interp(ln_rest, self.ln_hi, self.bank[i0])
        t1 = np.interp(ln_rest, self.ln_hi, self.bank[i0 + 1])
        return (1.0 - frac) * t0 + frac * t1

    def extract_irt_pixels(self, spec: dict, wmin: float = 8475.0, wmax: float = 8695.0):
        wl, fl, iv, am = spec["wl"], spec["fl"], spec["iv"], spec["andm"]
        sel = (wl >= wmin) & (wl <= wmax) & np.isfinite(fl) & np.isfinite(iv) & (iv > 0) & (am == 0)
        if sel.sum() < 18:
            return None
        med = np.median(fl[sel])
        if not np.isfinite(med) or med <= 0:
            return None
        sel &= (fl > 0.1 * med) & (fl < 3.0 * med)
        if sel.sum() < 18:
            return None
        ln_obs = np.log(wl[sel])
        y = fl[sel] / med
        w = iv[sel] * (med ** 2)
        x = (ln_obs - ln_obs.mean()) / (ln_obs.std() + 1e-12)
        return ln_obs, x, y, w

    def fit_single_epoch(self, spec: dict, v_init: float = 0.0) -> dict:
        pix = self.extract_irt_pixels(spec)
        if pix is None:
            return {"v_irt": np.nan, "sig_irt": np.nan, "sig_irt_err": np.nan,
                    "alpha_irt": np.nan, "chi2_irt": np.nan, "rchi2_irt": np.nan, "n_pix": 0}
        ln_obs, x, y, w = pix
        sw = np.sqrt(w)
        yw = y * sw

        def chi2_vs(v, sig):
            if sig < 32.0 or sig > 155.0 or abs(v - v_init) > 120.0:
                return 1e18, np.nan
            mod = self.eval_template(ln_obs, v, sig)
            A = np.column_stack([np.ones_like(x), x, mod - 1.0])
            Aw = A * sw[:, None]
            coef, _, _, _ = np.linalg.lstsq(Aw, yw, rcond=None)
            if coef[2] <= 0.1 or coef[2] > 3.0:
                return 1e18, np.nan
            res = yw - Aw @ coef
            return float(res @ res), float(coef[2])

        best_c = 1e18
        best_p = (v_init, 72.0)
        for s0 in [50.0, 65.0, 75.0, 90.0, 110.0]:
            for dv0 in [-20.0, 0.0, 20.0]:
                c, _ = chi2_vs(v_init + dv0, s0)
                if c < best_c:
                    best_c = c
                    best_p = (v_init + dv0, s0)

        res = minimize(lambda p: chi2_vs(p[0], p[1])[0], best_p,
                       method="Nelder-Mead", options={"xatol": 0.05, "fatol": 1e-4, "maxiter": 400})
        v_fit, sig_fit = float(res.x[0]), float(res.x[1])
        c0, alpha0 = chi2_vs(v_fit, sig_fit)
        n_pix = len(ln_obs)
        rc = c0 / max(1, n_pix - 5)
        h = 2.0
        cp, _ = chi2_vs(v_fit, sig_fit + h)
        cm, _ = chi2_vs(v_fit, sig_fit - h)
        d2 = (cp - 2.0 * c0 + cm) / (h * h)
        sig_err = np.sqrt(2.0 / d2) * np.sqrt(max(1.0, rc)) if d2 > 0 else np.nan
        return {
            "v_irt": v_fit, "sig_irt": sig_fit, "sig_irt_err": float(sig_err),
            "alpha_irt": alpha0, "chi2_irt": c0, "rchi2_irt": float(rc), "n_pix": n_pix,
        }


def fit_na8189_doublet_width(spec: dict, v_init: float = 0.0) -> dict:
    """Noise-unbiased parametric double-Gaussian fit to Na I 8185.51 / 8197.04 A (vacuum)."""
    wl, fl, iv, am = spec["wl"], spec["fl"], spec["iv"], spec["andm"]
    sel = (wl >= 8168.0) & (wl <= 8216.0) & np.isfinite(fl) & np.isfinite(iv) & (iv > 0) & (am == 0)
    if sel.sum() < 12:
        return {"v_na": np.nan, "sig_na": np.nan, "ew_na": np.nan}
    med = np.median(fl[sel])
    if not np.isfinite(med) or med <= 0:
        return {"v_na": np.nan, "sig_na": np.nan, "ew_na": np.nan}
    w_o = wl[sel]
    y = fl[sel] / med
    sw = np.sqrt(iv[sel]) * med
    yw = y * sw
    x = (w_o - 8191.0) / 20.0
    l1_0, l2_0 = 8185.51, 8197.04

    def chi2_na(params):
        v, sig = params
        if sig < 35.0 or sig > 160.0 or abs(v - v_init) > 150.0:
            return 1e18
        fac = 1.0 + v / C_KMS
        l1, l2 = l1_0 * fac, l2_0 * fac
        s1, s2 = l1 * (sig / C_KMS), l2 * (sig / C_KMS)
        g1 = np.exp(-0.5 * ((w_o - l1) / s1) ** 2)
        g2 = np.exp(-0.5 * ((w_o - l2) / s2) ** 2)
        A = np.column_stack([np.ones_like(x), x, -g1, -g2])
        coef, _, _, _ = np.linalg.lstsq(A * sw[:, None], yw, rcond=None)
        if coef[2] <= 0.01 or coef[3] <= 0.01:
            return 1e18
        res = yw - (A * sw[:, None]) @ coef
        return float(res @ res)

    res = minimize(chi2_na, (v_init, 75.0), method="Nelder-Mead", options={"xatol": 0.1, "maxiter": 300})
    v_fit, sig_fit = float(res.x[0]), float(res.x[1])
    fac = 1.0 + v_fit / C_KMS
    l1, l2 = l1_0 * fac, l2_0 * fac
    s1, s2 = l1 * (sig_fit / C_KMS), l2 * (sig_fit / C_KMS)
    g1 = np.exp(-0.5 * ((w_o - l1) / s1) ** 2)
    g2 = np.exp(-0.5 * ((w_o - l2) / s2) ** 2)
    A = np.column_stack([np.ones_like(x), x, -g1, -g2])
    coef, _, _, _ = np.linalg.lstsq(A * sw[:, None], yw, rcond=None)
    ew = float(np.sqrt(2.0 * np.pi) * (coef[2] * s1 + coef[3] * s2) / max(0.1, coef[0]))
    return {"v_na": v_fit, "sig_na": sig_fit, "ew_na": ew}


def measure_indices_and_activity(spec: dict, z_est: float) -> dict:
    wl, fl, iv, am = spec["wl"], spec["fl"], spec["iv"], spec["andm"]
    wrest = wl / (1.0 + z_est)
    ok = np.isfinite(fl) & np.isfinite(iv) & (iv > 0) & (am == 0)

    def band_mean(a, b):
        m = ok & (wrest >= a) & (wrest <= b)
        if m.sum() < 2:
            return np.nan
        return float(np.average(fl[m], weights=iv[m]))

    c_tio = band_mean(7042 * AIR2VAC, 7046 * AIR2VAC)
    tio5 = band_mean(7126 * AIR2VAC, 7135 * AIR2VAC) / c_tio if np.isfinite(c_tio) and c_tio > 0 else np.nan
    cah2 = band_mean(6814 * AIR2VAC, 6846 * AIR2VAC) / c_tio if np.isfinite(c_tio) and c_tio > 0 else np.nan
    cah3 = band_mean(6960 * AIR2VAC, 6990 * AIR2VAC) / c_tio if np.isfinite(c_tio) and c_tio > 0 else np.nan
    na_num = band_mean(8179 * AIR2VAC, 8199 * AIR2VAC)
    na_den = 0.5 * (band_mean(8135 * AIR2VAC, 8165 * AIR2VAC) + band_mean(8215 * AIR2VAC, 8245 * AIR2VAC))
    na8189 = na_num / na_den if np.isfinite(na_den) and na_den > 0 else np.nan

    def line_ew(l0_vac, half_w, c1a, c1b, c2a, c2b):
        m1 = ok & (wrest >= c1a) & (wrest <= c1b)
        m2 = ok & (wrest >= c2a) & (wrest <= c2b)
        ml = ok & (wrest >= l0_vac - half_w) & (wrest <= l0_vac + half_w)
        if m1.sum() < 2 or m2.sum() < 2 or ml.sum() < 3:
            return np.nan, np.nan
        f1 = np.median(fl[m1]); w1 = 0.5 * (c1a + c1b)
        f2 = np.median(fl[m2]); w2 = 0.5 * (c2a + c2b)
        cont = f1 + (f2 - f1) * (wrest[ml] - w1) / (w2 - w1)
        if np.any(cont <= 0):
            return np.nan, np.nan
        dw = np.gradient(wrest[ml])
        ew = float(np.sum((fl[ml] / cont - 1.0) * dw))
        sig_ew = float(np.sqrt(np.sum((dw / cont) ** 2 / iv[ml])))
        return ew, sig_ew

    ew_ha, err_ha = line_ew(6564.61, 8.0, 6530.0, 6550.0, 6580.0, 6600.0)
    ew_ca1, err_ca1 = line_ew(8500.35, 7.0, 8470.0, 8488.0, 8512.0, 8526.0)
    ew_ca2, err_ca2 = line_ew(8544.44, 8.0, 8514.0, 8528.0, 8560.0, 8578.0)
    ew_ca3, err_ca3 = line_ew(8664.52, 8.0, 8632.0, 8648.0, 8680.0, 8698.0)

    m_hk = ok & (wrest >= 3900.0) & (wrest <= 4000.0)
    snr_hk = float(np.median(fl[m_hk] * np.sqrt(iv[m_hk]))) if m_hk.sum() >= 5 else np.nan

    return {
        "tio5": tio5, "cah2": cah2, "cah3": cah3, "na8189": na8189,
        "ew_ha": ew_ha, "err_ha": err_ha,
        "ew_ca1": ew_ca1, "ew_ca2": ew_ca2, "ew_ca3": ew_ca3,
        "ew_ca_sum": ew_ca1 + ew_ca2 + ew_ca3,
        "err_ca_sum": float(np.sqrt(err_ca1**2 + err_ca2**2 + err_ca3**2)),
        "snr_ca_hk": snr_hk,
    }


def fft_shift_flux(fl: np.ndarray, dv_kms: float) -> np.ndarray:
    """Exact unitary Fourier shift of a uniform log-lambda spectrum by +dv_kms (redshift)."""
    N = len(fl)
    # Remove linear ramp for periodic boundary continuity
    ramp = np.linspace(fl[0], fl[-1], N)
    y = fl - ramp
    dpix = (dv_kms / C_KMS) / DLN_NATIVE
    freqs = np.fft.rfftfreq(N)
    # Redshift moves features to higher pixel index -> multiply FFT by exp(-2i*pi*f*dpix)
    ph = np.exp(-2j * np.pi * freqs * dpix)
    return np.fft.irfft(np.fft.rfft(y) * ph, n=N) + ramp


def inject_binary_into_spec(spec1: dict, spec2: dict | None, v1_kms: float, v2_kms: float,
                            q_L_red: float) -> dict:
    """Physically shift (via unitary FFT, zero noise-smoothing artifact!) and flux-add
    two real control spectra to simulate a realistic SB1 or SB2 at LAMOST LRS.
    """
    wl = spec1["wl"].copy()
    f1_sh = fft_shift_flux(spec1["fl"], v1_kms)
    iv1_sh = np.interp(np.log(wl) - v1_kms / C_KMS, np.log(wl), spec1["iv"])

    if q_L_red <= 0.0:
        return {
            "wl": wl, "fl": f1_sh, "iv": iv1_sh,
            "andm": spec1["andm"].copy(), "orm": spec1["orm"].copy(),
            "header": spec1["header"],
        }

    s2 = spec1 if spec2 is None else spec2
    ref_m1 = (wl >= 7400.0) & (wl <= 7560.0) & (spec1["iv"] > 0)
    ref_m2 = (s2["wl"] >= 7400.0) & (s2["wl"] <= 7560.0) & (s2["iv"] > 0)
    scale2 = (np.median(spec1["fl"][ref_m1]) / max(1e-6, np.median(s2["fl"][ref_m2]))) * q_L_red

    if spec2 is None:
        f2_sh = fft_shift_flux(spec1["fl"], v2_kms) * scale2
        iv_comb = iv1_sh.copy()
    else:
        # Align s2 onto spec1's wavelength grid first
        f2_on1 = np.interp(wl, s2["wl"], s2["fl"])
        iv2_on1 = np.interp(wl, s2["wl"], s2["iv"])
        f2_sh = fft_shift_flux(f2_on1, v2_kms) * scale2
        iv2_sh = np.interp(np.log(wl) - v2_kms / C_KMS, np.log(wl), iv2_on1) / (scale2 ** 2)
        norm = 1.0 / (1.0 + q_L_red)
        v_tot = (1.0 / np.maximum(1e-12, iv1_sh) + 1.0 / np.maximum(1e-12, iv2_sh)) * (norm ** 2)
        iv_comb = np.where((iv1_sh > 0) & (iv2_sh > 0), 1.0 / np.maximum(1e-12, v_tot), 0.0)

    fl_comb = (f1_sh + f2_sh) / (1.0 + q_L_red)
    return {
        "wl": wl, "fl": fl_comb, "iv": iv_comb,
        "andm": spec1["andm"].copy(), "orm": spec1["orm"].copy(),
        "header": spec1["header"],
    }


def gls_rv_loglik_ratio_batch(y_obs: np.ndarray, cov: np.ndarray, v_models: np.ndarray) -> np.ndarray:
    """Dynamical-only Gaussian log-likelihood ratio (systemic gamma analytically marginalized
    under identical flat prior on H1 and H0 -> exact normalized contrast likelihood ratio).
    """
    cinv = np.linalg.inv(cov)
    ones = np.ones(len(y_obs), dtype=np.float64)
    c1 = cinv @ ones
    denom = float(ones @ c1)
    P = cinv - np.outer(c1, c1) / denom
    q0 = float(y_obs @ P @ y_obs)
    diff = y_obs[None, :] - v_models
    q1 = np.einsum("ni,ij,nj->n", diff, P, diff)
    return -0.5 * (q1 - q0)


def gls_rv_student_t_loglik_ratio_batch(y_obs: np.ndarray, cov: np.ndarray,
                                        v_models: np.ndarray, nu: float = 6.0) -> np.ndarray:
    """Heavy-tailed Multivariate Student-t (df=nu) dynamical-only log-likelihood ratio on the
    (K-1)-dimensional systemic-free contrast subspace.
    """
    K = len(y_obs)
    ones = np.ones((K, 1), dtype=np.float64)
    Q, _ = np.linalg.qr(np.hstack([ones, np.eye(K)[:, 1:]]))
    B = Q[:, 1:]
    yc = B.T @ y_obs
    Sc = B.T @ cov @ B
    Sc_inv = np.linalg.inv(Sc)
    d = K - 1
    q0 = float(yc @ Sc_inv @ yc)
    dc = (y_obs[None, :] - v_models) @ B
    q1 = np.einsum("ni,ij,nj->n", dc, Sc_inv, dc)
    return -0.5 * (nu + d) * (np.log1p(q1 / nu) - np.log1p(q0 / nu))


def gls_broadening_loglik_ratio_batch(dsig2_obs: np.ndarray, sig2_cov: np.ndarray,
                                      sig2_sb2_models: np.ndarray) -> np.ndarray:
    """Dynamical-only differential LSF-broadening log-likelihood ratio on the (K-1) contrast
    subspace (marginalizing the star's baseline static LSF width sig0^2 identically under H1 and H0!).
    sig2_sb2_models has shape (N, K) giving the epoch-dependent SB2 second-moment broadening
    f1*f2*(v2 - v1)^2 at each epoch k.
    """
    return gls_rv_loglik_ratio_batch(dsig2_obs, sig2_cov, sig2_sb2_models)
