"""Native SPHEREx DR1 Level 2 ePSF forced photometry & joint multi-source deblending engine.

Implements SPHEREx Explanatory Supplement (SSDC-DP-017 v2.1) Section 3.3 & 4.2.3:
- Position-dependent 5x oversampled 33x33 ePSF evaluation via cubic RectBivariateSpline
- Exact pixel-level flag masking (photometry mask vs sky background mask)
- Exact analytic weighted least-squares forced photometry:
    * single_1src       : isolated source + local sky background B
    * joint_2src_free   : simultaneous target + 15.2" neighbor ePSF + local sky B
    * joint_2src_sedprior: simultaneous target + neighbor ePSF with Gaussian SED prior + B
    * joint_2src_fixedsed: fixed K4V neighbor ePSF subtraction + target ePSF + B
- Local pixel solid angle conversion (MJy/sr -> mJy)
- Fit quality metric (Eq. 20) and static wavelength-channel aggregation (zero time-domain search).
"""

from __future__ import annotations

import json
import math
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.interpolate import RectBivariateSpline

# Explanatory Supplement Sec 3.3 (p. 44-45) bad-pixel flag names
PHOT_MASK_NAMES = (
    "SUR_ERROR",
    "NONFUNC",
    "MISSING_DATA",
    "HOT",
    "COLD",
    "NONLINEAR",
    "PERSIST",
    "BLOOM",
    "SNOWBALL",
    "HALO",
    "SATELLITE_HALO",
    "TRANSIENT",
    "DICHROIC",
    "STREAK",
    "OVERFLOW",
)

BKG_EXTRA_MASK_NAMES = (
    "SOURCE",
    "OUTLIER",
)


def build_flag_bitmasks(flag_bit_names: Dict[str, int]) -> Tuple[int, int]:
    """Return (phot_mask_bits, bkg_mask_bits) integer bitmasks."""
    phot_bits = 0
    for name in PHOT_MASK_NAMES:
        if name in flag_bit_names:
            phot_bits |= (1 << int(flag_bit_names[name]))
    bkg_bits = phot_bits
    for name in BKG_EXTRA_MASK_NAMES:
        if name in flag_bit_names:
            bkg_bits |= (1 << int(flag_bit_names[name]))
    return phot_bits, bkg_bits


class EPSFLibrary:
    """Fast cached evaluator for SPHEREx DR1 position-dependent 5x oversampled ePSF tables."""

    def __init__(self, cal_npz_path: str = "spxl2/data/dr1_calibrations.npz"):
        cal = np.load(cal_npz_path, allow_pickle=True)
        self.flag_bit_names: Dict[str, int] = json.loads(str(cal["flag_bit_names_json"]))
        self.phot_bits, self.bkg_bits = build_flag_bitmasks(self.flag_bit_names)
        self.sch_wave = np.asarray(cal["sch_wave"], dtype=np.float64)
        self.sch_bw = np.asarray(cal["sch_bw"], dtype=np.float64)
        self.sch_det = np.asarray(cal["sch_det"], dtype=np.int16)
        self.sch_sub = np.asarray(cal["sch_sub"], dtype=np.int16)

        self._zones: Dict[int, Dict[str, np.ndarray]] = {}
        self._splines: Dict[Tuple[int, int], RectBivariateSpline] = {}
        for det in range(1, 7):
            k = f"d{det}_epsf_arr"
            if k not in cal.files:
                continue
            ovs = cal[f"d{det}_epsf_ovs"]
            self._zones[det] = {
                "xctr": np.asarray(cal[f"d{det}_epsf_xctr"], dtype=np.float64),
                "yctr": np.asarray(cal[f"d{det}_epsf_yctr"], dtype=np.float64),
                "neff": np.asarray(cal[f"d{det}_epsf_neff"], dtype=np.float64),
                "arr": np.asarray(cal[k], dtype=np.float64),
                "ovs_y": int(ovs[0]),
                "ovs_x": int(ovs[1]),
            }

    def nearest_zone(self, det: int, x_orig: float, y_orig: float) -> int:
        z = self._zones[det]
        d2 = (x_orig - z["xctr"]) ** 2 + (y_orig - z["yctr"]) ** 2
        return int(np.argmin(d2))

    def _get_spline(self, det: int, zone: int) -> Tuple[RectBivariateSpline, float, float]:
        key = (det, zone)
        z = self._zones[det]
        arr = z["arr"][zone]
        ny_o, nx_o = arr.shape
        ovs_y, ovs_x = z["ovs_y"], z["ovs_x"]
        half_y = 0.5 * (ny_o - 1) / ovs_y
        half_x = 0.5 * (nx_o - 1) / ovs_x
        if key not in self._splines:
            ys = (np.arange(ny_o, dtype=np.float64) - 0.5 * (ny_o - 1)) / ovs_y
            xs = (np.arange(nx_o, dtype=np.float64) - 0.5 * (nx_o - 1)) / ovs_x
            self._splines[key] = RectBivariateSpline(ys, xs, arr, kx=3, ky=3)
        return self._splines[key], half_y, half_x

    def render_on_stamp(
        self,
        det: int,
        x_orig: float,
        y_orig: float,
        x_cut: float,
        y_cut: float,
        ny: int = 15,
        nx: int = 15,
    ) -> Tuple[np.ndarray, float]:
        """Render unit-flux native-pixel ePSF on a (ny, nx) stamp centered at (x_cut, y_cut).

        Returns (psf_stamp[ny, nx], neff_zone).
        Normalizes over a full 11x11 native grid centered on (x_cut, y_cut) so edge/mask
        truncation never biases flux normalization.
        """
        zone = self.nearest_zone(det, x_orig, y_orig)
        spl, half_y, half_x = self._get_spline(det, zone)
        neff = float(self._zones[det]["neff"][zone])

        # Compute full native normalization on an 11x11 native pixel grid around (x_cut, y_cut)
        ix0 = int(round(x_cut))
        iy0 = int(round(y_cut))
        gx = np.arange(ix0 - 5, ix0 + 6, dtype=np.float64) - x_cut
        gy = np.arange(iy0 - 5, iy0 + 6, dtype=np.float64) - y_cut
        mx = np.abs(gx) <= half_x
        my = np.abs(gy) <= half_y
        full_vals = spl(gy[my], gx[mx], grid=True)
        norm = float(np.sum(full_vals))
        if not np.isfinite(norm) or norm <= 0:
            norm = 1.0

        # Evaluate on actual stamp pixels (0..ny-1, 0..nx-1)
        dx = np.arange(nx, dtype=np.float64) - x_cut
        dy = np.arange(ny, dtype=np.float64) - y_cut
        sx = np.abs(dx) <= half_x
        sy = np.abs(dy) <= half_y
        stamp = np.zeros((ny, nx), dtype=np.float64)
        if np.any(sy) and np.any(sx):
            sub = spl(dy[sy], dx[sx], grid=True) / norm
            stamp[np.ix_(sy, sx)] = sub
        return stamp, neff


def fit_single_source_epsf(
    image: np.ndarray,
    variance: np.ndarray,
    flags: np.ndarray,
    psf: np.ndarray,
    x_cut: float,
    y_cut: float,
    pix_area_sr: float,
    phot_bits: int,
    bkg_bits: int,
    zodi: Optional[np.ndarray] = None,
    extra_mask: Optional[np.ndarray] = None,
    r_fit: float = 5.5,
    r_bkg_in: float = 4.0,
    r_bkg_out: float = 7.2,
    min_psf_cov: float = 0.70,
) -> Dict[str, Any]:
    """Weighted linear forced ePSF photometry for an isolated point source + local sky B."""
    ny, nx = image.shape
    data = np.asarray(image, dtype=np.float64)
    if zodi is not None:
        data = data - np.asarray(zodi, dtype=np.float64)
    var = np.asarray(variance, dtype=np.float64)
    flg = np.asarray(flags, dtype=np.int32)

    yy, xx = np.mgrid[0:ny, 0:nx]
    rr = np.hypot(xx - x_cut, yy - y_cut)

    good_base = np.isfinite(data) & np.isfinite(var) & (var > 0) & ((flg & phot_bits) == 0)
    if extra_mask is not None:
        good_base = good_base & (~extra_mask)

    # Fit region: core (rr <= r_fit) with photometry mask, plus clean sky annulus (rr in [r_bkg_in, r_bkg_out]) with bkg mask
    in_core = rr <= r_fit
    in_sky = (rr >= r_bkg_in) & (rr <= r_bkg_out) & ((flg & bkg_bits) == 0)
    fit_mask = good_base & (in_core | in_sky)

    # Reject extreme >5-sigma background outliers in sky annulus only (unmasked cosmic rays/faint stars)
    sky_only = good_base & in_sky & (rr >= 3.8)
    if np.sum(sky_only) >= 8:
        sv = data[sky_only]
        smed = float(np.median(sv))
        smad = 1.4826 * float(np.median(np.abs(sv - smed)))
        if smad > 0:
            bad_sky = sky_only & (np.abs(data - smed) > 4.5 * smad)
            fit_mask = fit_mask & (~bad_sky)

    psf_cov = float(np.sum(np.maximum(psf[fit_mask], 0.0)))
    if psf_cov < min_psf_cov or int(np.sum(fit_mask)) < 12:
        return {"ok": False, "psf_cov": psf_cov, "flux_mjy": np.nan, "err_stat_mjy": np.nan, "fit_quality": np.nan}

    p = psf[fit_mask]
    y = data[fit_mask]
    w = 1.0 / var[fit_mask]

    # 2x2 weighted normal equations for [F, B]
    a00 = float(np.sum(w * p * p))
    a01 = float(np.sum(w * p))
    a11 = float(np.sum(w))
    b0 = float(np.sum(w * p * y))
    b1 = float(np.sum(w * y))
    det_m = a00 * a11 - a01 * a01
    if det_m <= 0:
        return {"ok": False, "psf_cov": psf_cov, "flux_mjy": np.nan, "err_stat_mjy": np.nan, "fit_quality": np.nan}

    f_surf = (a11 * b0 - a01 * b1) / det_m
    bkg = (-a01 * b0 + a00 * b1) / det_m
    var_f = a11 / det_m

    mjy_conv = pix_area_sr * 1.0e9
    flux_mjy = f_surf * mjy_conv
    err_stat_mjy = math.sqrt(max(var_f, 0.0)) * mjy_conv

    # Explanatory Supplement Eq. 20 fit_quality within r <= 2.5 pix
    q_mask = good_base & (rr <= 2.5)
    if np.sum(q_mask) >= 4:
        model = f_surf * psf + bkg
        fq = float(np.mean(np.abs(data[q_mask] - model[q_mask]) / np.sqrt(var[q_mask])))
        chi2_red = float(np.mean(((data[q_mask] - model[q_mask]) ** 2) / var[q_mask]))
    else:
        fq, chi2_red = np.nan, np.nan

    return {
        "ok": True,
        "psf_cov": psf_cov,
        "flux_mjy": float(flux_mjy),
        "err_stat_mjy": float(err_stat_mjy),
        "bkg_mjysr": float(bkg),
        "fit_quality": fq,
        "chi2_red_core": chi2_red,
        "n_fit_pix": int(np.sum(fit_mask)),
    }


def fit_joint_two_source_epsf(
    image: np.ndarray,
    variance: np.ndarray,
    flags: np.ndarray,
    psf1: np.ndarray,
    psf2: np.ndarray,
    x1: float,
    y1: float,
    x2: float,
    y2: float,
    pix_area_sr: float,
    phot_bits: int,
    bkg_bits: int,
    f2_prior_mjy: Optional[float] = None,
    f2_prior_frac_err: float = 0.15,
    mode: str = "joint_2src_sedprior",
    zodi: Optional[np.ndarray] = None,
    extra_mask: Optional[np.ndarray] = None,
    r_fit: float = 5.5,
    r_bkg_out: float = 7.2,
    min_psf_cov: float = 0.70,
) -> Dict[str, Any]:
    """Joint 2-source forced ePSF photometry for target + 15.2" neighbor + local sky B.

    Modes:
      - 'joint_2src_free'     : F1, F2, B all free
      - 'joint_2src_sedprior' : F1, F2, B jointly fitted with Gaussian prior on F2 (f2_prior_mjy +/- frac_err)
      - 'joint_2src_fixedsed' : subtract f2_prior_mjy * psf2, then fit F1, B
    """
    ny, nx = image.shape
    data = np.asarray(image, dtype=np.float64)
    if zodi is not None:
        data = data - np.asarray(zodi, dtype=np.float64)
    var = np.asarray(variance, dtype=np.float64)
    flg = np.asarray(flags, dtype=np.int32)
    mjy_conv = pix_area_sr * 1.0e9

    yy, xx = np.mgrid[0:ny, 0:nx]
    rr1 = np.hypot(xx - x1, yy - y1)
    rr2 = np.hypot(xx - x2, yy - y2)

    good_base = np.isfinite(data) & np.isfinite(var) & (var > 0) & ((flg & phot_bits) == 0)
    if extra_mask is not None:
        good_base = good_base & (~extra_mask)

    in_core = (rr1 <= r_fit) | (rr2 <= 3.5)
    in_sky = (rr1 >= 4.0) & (rr2 >= 3.5) & (rr1 <= r_bkg_out) & ((flg & bkg_bits) == 0)
    fit_mask = good_base & (in_core | in_sky)

    sky_only = good_base & in_sky & (rr1 >= 4.0) & (rr2 >= 3.8)
    if np.sum(sky_only) >= 8:
        sv = data[sky_only]
        smed = float(np.median(sv))
        smad = 1.4826 * float(np.median(np.abs(sv - smed)))
        if smad > 0:
            bad_sky = sky_only & (np.abs(data - smed) > 4.5 * smad)
            fit_mask = fit_mask & (~bad_sky)

    psf_cov = float(np.sum(np.maximum(psf1[fit_mask], 0.0)))
    if psf_cov < min_psf_cov or int(np.sum(fit_mask)) < 14:
        return {"ok": False, "psf_cov": psf_cov, "flux_mjy": np.nan, "err_stat_mjy": np.nan, "flux2_mjy": np.nan, "fit_quality": np.nan}

    p1 = psf1[fit_mask]
    p2 = psf2[fit_mask]
    y = data[fit_mask]
    w = 1.0 / var[fit_mask]

    if mode == "joint_2src_fixedsed":
        assert f2_prior_mjy is not None
        f2_surf = float(f2_prior_mjy) / mjy_conv
        y_sub = y - f2_surf * p2
        A = np.column_stack([p1, np.ones_like(p1)])
        Aw = A * w[:, None]
        M = A.T @ Aw
        rhs = Aw.T @ y_sub
        try:
            cov = np.linalg.inv(M)
            theta = cov @ rhs
        except np.linalg.LinAlgError:
            return {"ok": False, "psf_cov": psf_cov, "flux_mjy": np.nan, "err_stat_mjy": np.nan, "flux2_mjy": np.nan, "fit_quality": np.nan}
        f1_surf, bkg = float(theta[0]), float(theta[1])
        var_f1 = float(cov[0, 0])
    else:
        A = np.column_stack([p1, p2, np.ones_like(p1)])
        Aw = A * w[:, None]
        M = A.T @ Aw
        rhs = Aw.T @ y
        if mode == "joint_2src_sedprior":
            assert f2_prior_mjy is not None
            f2_surf_pr = float(f2_prior_mjy) / mjy_conv
            sig_f2_surf = max(abs(f2_surf_pr) * f2_prior_frac_err, 1e-6)
            prec = 1.0 / (sig_f2_surf ** 2)
            M[1, 1] += prec
            rhs[1] += prec * f2_surf_pr
        try:
            cov = np.linalg.inv(M)
            theta = cov @ rhs
        except np.linalg.LinAlgError:
            return {"ok": False, "psf_cov": psf_cov, "flux_mjy": np.nan, "err_stat_mjy": np.nan, "flux2_mjy": np.nan, "fit_quality": np.nan}
        f1_surf, f2_surf, bkg = float(theta[0]), float(theta[1]), float(theta[2])
        var_f1 = float(cov[0, 0])

    flux_mjy = f1_surf * mjy_conv
    err_stat_mjy = math.sqrt(max(var_f1, 0.0)) * mjy_conv
    flux2_mjy = f2_surf * mjy_conv

    q_mask = good_base & (rr1 <= 2.5)
    if np.sum(q_mask) >= 4:
        model = f1_surf * psf1 + f2_surf * psf2 + bkg
        fq = float(np.mean(np.abs(data[q_mask] - model[q_mask]) / np.sqrt(var[q_mask])))
        chi2_red = float(np.mean(((data[q_mask] - model[q_mask]) ** 2) / var[q_mask]))
    else:
        fq, chi2_red = np.nan, np.nan

    return {
        "ok": True,
        "psf_cov": psf_cov,
        "flux_mjy": float(flux_mjy),
        "err_stat_mjy": float(err_stat_mjy),
        "flux2_mjy": float(flux2_mjy),
        "bkg_mjysr": float(bkg),
        "fit_quality": fq,
        "chi2_red_core": chi2_red,
        "n_fit_pix": int(np.sum(fit_mask)),
    }


def aggregate_static_channel_spectrum(
    chan102: np.ndarray,
    flux_mjy: np.ndarray,
    err_stat_mjy: np.ndarray,
    ok_mask: np.ndarray,
    fit_quality: np.ndarray,
    finast: np.ndarray,
    fq_max: float = 6.0,
    exp_floor_frac: float = 0.03,
    n_channels: int = 102,
) -> Dict[str, np.ndarray]:
    """Aggregate per-exposure native L2 fluxes strictly by static spectral channel (0..101).

    ZERO time-domain search: exposures in each channel are combined purely as static
    spectrophotometry using inverse-variance weights (with Eq. 19 exposure floor) and
    conservative empirical dispersion tracking.
    """
    fl_wmean = np.full(n_channels, np.nan, dtype=np.float64)
    fl_med = np.full(n_channels, np.nan, dtype=np.float64)
    err_formal = np.full(n_channels, np.nan, dtype=np.float64)
    err_cons = np.full(n_channels, np.nan, dtype=np.float64)
    n_exp = np.zeros(n_channels, dtype=np.int16)
    fq_med = np.full(n_channels, np.nan, dtype=np.float64)
    emp_scatter_frac = np.full(n_channels, np.nan, dtype=np.float64)

    valid = (
        ok_mask
        & (finast == 0)
        & np.isfinite(flux_mjy)
        & np.isfinite(err_stat_mjy)
        & (err_stat_mjy > 0)
        & (chan102 >= 0)
        & (chan102 < n_channels)
        & (np.isnan(fit_quality) | (fit_quality <= fq_max))
    )

    for c in range(n_channels):
        m = valid & (chan102 == c)
        cnt = int(np.sum(m))
        if cnt == 0:
            continue
        vals = flux_mjy[m]
        errs = err_stat_mjy[m]
        fqs = fit_quality[m]

        # Robust outlier rejection if >= 3 exposures in a channel (reject >4*MAD cosmic/transient glitch)
        if cnt >= 3:
            med0 = float(np.median(vals))
            mad0 = 1.4826 * float(np.median(np.abs(vals - med0)))
            scale0 = max(mad0, float(np.median(errs)), abs(med0) * exp_floor_frac)
            keep = np.abs(vals - med0) <= 4.0 * scale0
            if int(np.sum(keep)) >= 2:
                vals = vals[keep]
                errs = errs[keep]
                fqs = fqs[keep]
                cnt = len(vals)

        med = float(np.median(vals))
        # Eq. 19 exposure-level total variance for weighting (use median flux for scale so weighting is unbiased!)
        scale_f = max(abs(med), 1e-6)
        tot_var = errs ** 2 + (exp_floor_frac * scale_f) ** 2
        w = 1.0 / tot_var
        wsum = float(np.sum(w))
        wm = float(np.sum(w * vals) / wsum)
        e_form = math.sqrt(1.0 / wsum)

        # Conservative uncertainty: max of formal error and empirical SEM across exposures
        if cnt >= 2:
            sd_emp = float(np.std(vals, ddof=1))
            sem_emp = sd_emp / math.sqrt(cnt)
            e_con = max(e_form, sem_emp)
            emp_scatter_frac[c] = sd_emp / max(abs(wm), 1e-6)
        else:
            e_con = e_form

        fl_wmean[c] = wm
        fl_med[c] = med
        err_formal[c] = e_form
        err_cons[c] = e_con
        n_exp[c] = cnt
        fq_med[c] = float(np.nanmedian(fqs))

    return {
        "flux_wmean_mjy": fl_wmean,
        "flux_med_mjy": fl_med,
        "err_formal_mjy": err_formal,
        "err_cons_mjy": err_cons,
        "n_exp": n_exp,
        "fq_med": fq_med,
        "emp_scatter_frac": emp_scatter_frac,
    }
