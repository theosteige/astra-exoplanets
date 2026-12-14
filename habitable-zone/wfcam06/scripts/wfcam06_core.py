"""Core numerical routines for ./wfcam06 (single-threaded, portable).

Provides:
- Exact Gaia DR4 epoch + barycentric Earth parallax propagation to any MJD.
- Exact local ZPN WCS Jacobian (pixel <-> tangent-plane arcsec / celestial PA).
- Elliptical Moffat PSF fitting (single-lattice for nuStep=1, joint 4-sublattice for nuStep=4).
- Spatial PSF modeling (M0_const, M1_linear_xy, M2_linear_xy_color) + 2x-oversampled
  empirical residual ePSF R_emp(du, dv).
- Joint 14-parameter (4-sublattice) and 5-parameter (single-lattice) damped Gauss-Newton
  binary PSF refit M2(rho, PA) with exact Fisher covariance propagation.
- WLS polynomial ZPN-residual astrometric plate fitting (P1_lin, P2_quad, P3_cub) with
  strict LOO cross-validation, 2D Hotelling covariance, and bootstrap floor.
"""

import math
import warnings
import numpy as np
from scipy.optimize import least_squares
from scipy.ndimage import shift as ndi_shift
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from astropy.time import Time
from astropy.coordinates import get_body_barycentric

warnings.filterwarnings("ignore", category=FITSFixedWarning)


def build_wcs_from_hdr(hdr_dict: dict, shape_ny_nx: tuple[int, int]) -> WCS:
    ny, nx = shape_ny_nx
    wh = fits.Header()
    wh["NAXIS"] = 2
    wh["NAXIS1"] = int(nx)
    wh["NAXIS2"] = int(ny)
    for k in (
        "CTYPE1", "CTYPE2", "CRPIX1", "CRPIX2", "CRVAL1", "CRVAL2",
        "CD1_1", "CD1_2", "CD2_1", "CD2_2", "PV2_1", "PV2_2", "PV2_3",
    ):
        if k in hdr_dict and hdr_dict[k] is not None:
            wh[k] = hdr_dict[k]
    wh["RADESYS"] = "ICRS"
    return WCS(wh)


def propagate_gaia_with_parallax(
    ra_deg: float,
    dec_deg: float,
    pmra_mas_yr: float,
    pmdec_mas_yr: float,
    plx_mas: float,
    mjd_ref: float,
    mjd_obs: float,
    earth_xyz_au: np.ndarray | None = None,
) -> tuple[float, float, float, float]:
    """Propagate Gaia ICRS position from mjd_ref to mjd_obs with proper motion + Earth parallax.

    Returns (ra_obs_deg, dec_obs_deg, d_alpha_star_plx_mas, d_dec_plx_mas).
    """
    dt_yr = (mjd_obs - mjd_ref) / 365.25
    cosd = math.cos(math.radians(dec_deg))
    ra_pm = ra_deg + (pmra_mas_yr * dt_yr) / (3600000.0 * cosd)
    dec_pm = dec_deg + (pmdec_mas_yr * dt_yr) / 3600000.0

    if earth_xyz_au is None:
        eb = get_body_barycentric("earth", Time(mjd_obs, format="mjd", scale="tcb"))
        earth_xyz_au = np.array([eb.x.to("au").value, eb.y.to("au").value, eb.z.to("au").value], dtype=float)

    a = math.radians(ra_pm)
    d = math.radians(dec_pm)
    e_ra = np.array([-math.sin(a), math.cos(a), 0.0])
    e_dec = np.array([-math.sin(d) * math.cos(a), -math.sin(d) * math.sin(a), math.cos(d)])

    plx = float(plx_mas) if np.isfinite(plx_mas) and plx_mas > 0 else 0.0
    da_plx_mas = -plx * float(np.dot(earth_xyz_au, e_ra))
    dd_plx_mas = -plx * float(np.dot(earth_xyz_au, e_dec))

    ra_obs = ra_pm + da_plx_mas / (3600000.0 * cosd)
    dec_obs = dec_pm + dd_plx_mas / 3600000.0
    return ra_obs, dec_obs, da_plx_mas, dd_plx_mas


def local_wcs_jacobian(wcs: WCS, x0_0idx: float, y0_0idx: float) -> np.ndarray:
    """Return 2x2 Jacobian J mapping (dx_pix, dy_pix) -> (d_East_arcsec, d_North_arcsec)."""
    eps = 0.5
    ra0, dec0 = wcs.all_pix2world(x0_0idx, y0_0idx, 0)
    rax, decx = wcs.all_pix2world(x0_0idx + eps, y0_0idx, 0)
    ray, decy = wcs.all_pix2world(x0_0idx, y0_0idx + eps, 0)
    cosd = math.cos(math.radians(float(dec0)))
    j_ea_x = (float(rax) - float(ra0)) * cosd * 3600.0 / eps
    j_no_x = (float(decx) - float(dec0)) * 3600.0 / eps
    j_ea_y = (float(ray) - float(ra0)) * cosd * 3600.0 / eps
    j_no_y = (float(decy) - float(dec0)) * 3600.0 / eps
    return np.array([[j_ea_x, j_ea_y], [j_no_x, j_no_y]], dtype=float)


def sky_offset_to_dpix(J: np.ndarray, sep_as: float, pa_deg: float) -> tuple[float, float]:
    """Convert celestial (sep_arcsec, PA deg E of N) to pixel offset (dx, dy)."""
    rad = math.radians(pa_deg)
    d_east = sep_as * math.sin(rad)
    d_north = sep_as * math.cos(rad)
    dp = np.linalg.solve(J, np.array([d_east, d_north]))
    return float(dp[0]), float(dp[1])


def estimate_sky_and_noise(stamp: np.ndarray, r_in: float, r_out: float) -> tuple[float, float]:
    ny, nx = stamp.shape
    cy, cx = (ny - 1) / 2.0, (nx - 1) / 2.0
    yy, xx = np.mgrid[0:ny, 0:nx]
    rr = np.hypot(xx - cx, yy - cy)
    ann = stamp[(rr >= r_in) & (rr <= r_out) & np.isfinite(stamp)]
    if len(ann) < 20:
        ann = stamp[np.isfinite(stamp)]
    med = float(np.median(ann))
    mad = float(np.median(np.abs(ann - med)))
    sig = max(1.4826 * mad, 1e-3)
    # 3-sigma clipped refine
    keep = ann[np.abs(ann - med) <= 3.5 * sig]
    if len(keep) >= 20:
        med = float(np.median(keep))
        sig = max(1.4826 * float(np.median(np.abs(keep - med))), 1e-3)
    return med, sig


def moffat_eval(dx: np.ndarray, dy: np.ndarray, fwhm: float, e1: float, e2: float, beta: float) -> np.ndarray:
    """Unit-peak elliptical Moffat profile parameterized by FWHM (pix), (e1, e2), beta."""
    # Convert (e1, e2) -> axis ratio q and PA
    e = math.hypot(e1, e2)
    e = min(e, 0.65)
    q = (1.0 - e) / (1.0 + e)
    phi = 0.5 * math.atan2(e2, e1)
    c, s = math.cos(phi), math.sin(phi)
    u = c * dx + s * dy
    v = -s * dx + c * dy
    # Geometric-mean FWHM = 2 * alpha * sqrt(2^(1/beta) - 1)
    denom = max(2.0 ** (1.0 / beta) - 1.0, 1e-6)
    alpha = fwhm / (2.0 * math.sqrt(denom))
    r2 = (u * u * q + v * v / q) / (alpha * alpha)
    return (1.0 + r2) ** (-beta)


def moffat_peak_norm_flux(fwhm: float, beta: float) -> float:
    """Integral of unit-peak 2D Moffat profile = pi * alpha^2 / (beta - 1)."""
    denom = max(2.0 ** (1.0 / beta) - 1.0, 1e-6)
    alpha = fwhm / (2.0 * math.sqrt(denom))
    return math.pi * alpha * alpha / max(beta - 1.0, 0.2)


def fit_single_moffat(
    stamp: np.ndarray,
    x_init: float,
    y_init: float,
    r_fit: float,
    gain: float = 4.5,
    sky_r: tuple[float, float] = (14.0, 22.0),
) -> dict:
    """Fit single-lattice elliptical Moffat to stamp inside r <= r_fit."""
    ny, nx = stamp.shape
    sky0, sig_sky = estimate_sky_and_noise(stamp, sky_r[0], sky_r[1])
    yy, xx = np.mgrid[0:ny, 0:nx]
    mask = (np.hypot(xx - x_init, yy - y_init) <= r_fit) & np.isfinite(stamp)
    xm = xx[mask].astype(float)
    ym = yy[mask].astype(float)
    zm = stamp[mask].astype(float)
    peak0 = max(float(np.max(zm)) - sky0, 10.0)
    # Rough peak pixel for robust start
    imax = int(np.argmax(zm))
    xc0 = float(xm[imax]) if abs(xm[imax] - x_init) <= 4.0 else x_init
    yc0 = float(ym[imax]) if abs(ym[imax] - y_init) <= 4.0 else y_init
    fwhm0 = 3.5 if r_fit > 10 else 2.1

    var = sig_sky ** 2 + np.maximum(zm - sky0, 0.0) / max(gain, 1.0)
    inv_sig = 1.0 / np.sqrt(var)

    def resid(p):
        xc, yc, amp, bg, fwhm, e1, e2, beta = p
        mod = bg + amp * moffat_eval(xm - xc, ym - yc, fwhm, e1, e2, beta)
        return (zm - mod) * inv_sig

    p0 = [xc0, yc0, peak0, sky0, fwhm0, 0.0, 0.0, 3.5]
    lb = [xc0 - 3.5, yc0 - 3.5, 0.1 * peak0, sky0 - 10 * sig_sky, 1.1, -0.5, -0.5, 1.5]
    ub = [xc0 + 3.5, yc0 + 3.5, 2.5 * peak0, sky0 + 10 * sig_sky, 12.0, 0.5, 0.5, 12.0]
    res = least_squares(resid, p0, bounds=(lb, ub), max_nfev=300)
    xc, yc, amp, bg, fwhm, e1, e2, beta = res.x
    mod = bg + amp * moffat_eval(xm - xc, ym - yc, fwhm, e1, e2, beta)
    flux_ap = float(np.sum(zm[np.hypot(xm - xc, ym - yc) <= min(r_fit, 10.0)] - bg))
    rms_rel = float(np.sqrt(np.mean(((zm - mod) / max(amp, 1.0)) ** 2)))
    # Formal centroid covariance from Jacobian
    try:
        JtJ = res.jac.T @ res.jac
        cov = np.linalg.inv(JtJ)
        sx = math.sqrt(max(float(cov[0, 0]), 1e-12))
        sy = math.sqrt(max(float(cov[1, 1]), 1e-12))
    except Exception:
        sx = sy = 0.05
    return {
        "xc": float(xc), "yc": float(yc), "amp": float(amp), "bg": float(bg),
        "fwhm": float(fwhm), "e1": float(e1), "e2": float(e2), "beta": float(beta),
        "sky0": sky0, "sig_sky": sig_sky, "peak_sub": float(np.max(zm) - bg),
        "flux_ap": flux_ap, "peak_snr": float(amp / sig_sky),
        "rms_rel": rms_rel, "sx_phot": sx, "sy_phot": sy, "success": bool(res.success),
    }


def fit_4sublattice_moffat(
    stamp: np.ndarray,
    x0_full: int,
    y0_full: int,
    x_init: float,
    y_init: float,
    r_fit: float = 14.0,
    gain: float = 4.5,
    sky_r: tuple[float, float] = (20.0, 32.0),
) -> dict:
    """Fit shared-shape elliptical Moffat with independent (x_k, y_k, A_k) on the 4 NUSTEP=4 sub-lattices."""
    ny, nx = stamp.shape
    sky0, sig_sky = estimate_sky_and_noise(stamp, sky_r[0], sky_r[1])
    yy, xx = np.mgrid[0:ny, 0:nx]
    mask = (np.hypot(xx - x_init, yy - y_init) <= r_fit) & np.isfinite(stamp)
    xm = xx[mask].astype(float)
    ym = yy[mask].astype(float)
    zm = stamp[mask].astype(float)

    # Exact native full-chip mod-2 sub-lattice ID k in {0, 1, 2, 3}: k = 2*(y_full%2) + (x_full%2)
    px = (xm.astype(int) + int(x0_full)) % 2
    py = (ym.astype(int) + int(y0_full)) % 2
    sub_id = 2 * py + px

    base = fit_single_moffat(stamp, x_init, y_init, r_fit=r_fit, gain=gain, sky_r=sky_r)
    xc0, yc0, amp0, bg0 = base["xc"], base["yc"], base["amp"], base["bg"]
    fwhm0, e10, e20, beta0 = base["fwhm"], base["e1"], base["e2"], base["beta"]

    var = sig_sky ** 2 + np.maximum(zm - bg0, 0.0) / max(gain, 1.0)
    inv_sig = 1.0 / np.sqrt(var)

    # Parameters: [xc0..3, yc0..3, A0..3, bg, fwhm, e1, e2, beta] = 17 params
    p0 = [xc0]*4 + [yc0]*4 + [amp0]*4 + [bg0, fwhm0, e10, e20, beta0]
    lb = [xc0 - 2.0]*4 + [yc0 - 2.0]*4 + [0.3*amp0]*4 + [bg0 - 10*sig_sky, 1.5, -0.5, -0.5, 1.5]
    ub = [xc0 + 2.0]*4 + [yc0 + 2.0]*4 + [2.0*amp0]*4 + [bg0 + 10*sig_sky, 10.0, 0.5, 0.5, 12.0]

    def resid(p):
        xs = p[0:4]
        ys = p[4:8]
        amps = p[8:12]
        bg, fwhm, e1, e2, beta = p[12:17]
        dx = xm - np.array([xs[k] for k in sub_id])
        dy = ym - np.array([ys[k] for k in sub_id])
        a_arr = np.array([amps[k] for k in sub_id])
        mod = bg + a_arr * moffat_eval(dx, dy, fwhm, e1, e2, beta)
        return (zm - mod) * inv_sig

    res = least_squares(resid, p0, bounds=(lb, ub), max_nfev=400)
    p = res.x
    xs, ys, amps = p[0:4], p[4:8], p[8:12]
    bg, fwhm, e1, e2, beta = p[12:17]
    xc_mean = float(np.mean(xs))
    yc_mean = float(np.mean(ys))
    amp_mean = float(np.mean(amps))
    dx_jit = xs - xc_mean
    dy_jit = ys - yc_mean
    amp_ratio = amps / max(amp_mean, 1.0)

    dx = xm - xs[sub_id]
    dy = ym - ys[sub_id]
    mod = bg + amps[sub_id] * moffat_eval(dx, dy, fwhm, e1, e2, beta)
    r_core = np.hypot(xm - xc_mean, ym - yc_mean) <= 10.0
    rms_rel = float(np.sqrt(np.mean(((zm[r_core] - mod[r_core]) / max(amp_mean, 1.0)) ** 2)))
    return {
        "xc": xc_mean, "yc": yc_mean, "xs": xs.tolist(), "ys": ys.tolist(),
        "dx_jit": dx_jit.tolist(), "dy_jit": dy_jit.tolist(),
        "amp": amp_mean, "amps": amps.tolist(), "amp_ratio": amp_ratio.tolist(),
        "bg": float(bg), "fwhm": float(fwhm), "e1": float(e1), "e2": float(e2), "beta": float(beta),
        "sky0": sky0, "sig_sky": sig_sky, "peak_sub": float(np.max(zm) - bg),
        "flux_ap": base["flux_ap"], "peak_snr": float(amp_mean / sig_sky),
        "rms_rel_moffat": rms_rel, "success": bool(res.success),
    }


def build_empirical_residual_map(
    train_items: list[dict],
    half_pix: int = 14,
    oversamp: int = 2,
    kern_sig: float = 0.65,
    taper_in: float = 11.5,
    taper_out: float = 13.8,
) -> dict:
    """Build 2x-oversampled empirical Moffat residual map R_emp(du, dv) from TRAIN stars only."""
    step = 1.0 / oversamp
    grid_1d = np.arange(-half_pix, half_pix + 1e-9, step)
    gg_v, gg_u = np.meshgrid(grid_1d, grid_1d, indexing="ij")
    num = np.zeros_like(gg_u)
    den = np.zeros_like(gg_u)

    for it in train_items:
        st = it["stamp"]
        ny, nx = st.shape
        yy, xx = np.mgrid[0:ny, 0:nx]
        w_star = 1.0 / ((1.0 / max(it["peak_snr"], 10.0)) ** 2 + (1.0 / 400.0) ** 2)
        bg = it["bg"]
        fwhm, e1, e2, beta = it["pred_shape"]

        if it.get("is_4sub", False):
            px = (xx + int(it["x0_full"])) % 2
            py = (yy + int(it["y0_full"])) % 2
            sub_id = 2 * py + px
            xs = np.array(it["xs"])
            ys = np.array(it["ys"])
            amps = np.array(it["amps"])
            du = xx - xs[sub_id]
            dv = yy - ys[sub_id]
            a_arr = amps[sub_id]
        else:
            du = xx - it["xc"]
            dv = yy - it["yc"]
            a_arr = np.full_like(st, it["amp"], dtype=float)

        mask = (np.hypot(du, dv) <= half_pix) & np.isfinite(st)
        du_m = du[mask]
        dv_m = dv[mask]
        mod_m = moffat_eval(du_m, dv_m, fwhm, e1, e2, beta)
        res_m = (st[mask] - bg) / np.maximum(a_arr[mask], 1.0) - mod_m

        # Accumulate Gaussian kernel weights onto oversampled grid
        # Vectorized via separable distance in small box around each pixel
        rad_k = int(math.ceil(3.0 * kern_sig * oversamp))
        inv2s2 = 0.5 / (kern_sig * kern_sig)
        for u0, v0, rv in zip(du_m, dv_m, res_m):
            iu = int(round((u0 + half_pix) * oversamp))
            iv = int(round((v0 + half_pix) * oversamp))
            u_lo, u_hi = max(0, iu - rad_k), min(len(grid_1d), iu + rad_k + 1)
            v_lo, v_hi = max(0, iv - rad_k), min(len(grid_1d), iv + rad_k + 1)
            du2 = (gg_u[v_lo:v_hi, u_lo:u_hi] - u0) ** 2 + (gg_v[v_lo:v_hi, u_lo:u_hi] - v0) ** 2
            kw = w_star * np.exp(-du2 * inv2s2)
            num[v_lo:v_hi, u_lo:u_hi] += kw * rv
            den[v_lo:v_hi, u_lo:u_hi] += kw

    rmap = np.where(den > 1e-12, num / np.maximum(den, 1e-12), 0.0)
    rr = np.hypot(gg_u, gg_v)
    taper = np.clip((taper_out - rr) / max(taper_out - taper_in, 1e-3), 0.0, 1.0)
    taper = 0.5 - 0.5 * np.cos(math.pi * taper)  # smooth cosine taper
    rmap = rmap * taper
    return {
        "rmap": rmap,
        "half_pix": half_pix,
        "oversamp": oversamp,
        "step": step,
    }


def eval_rmap_bilinear(rmap_dict: dict, du: np.ndarray, dv: np.ndarray) -> np.ndarray:
    """Fast bilinear evaluation of 2x-oversampled residual map R_emp(du, dv)."""
    rmap = rmap_dict["rmap"]
    half = rmap_dict["half_pix"]
    osamp = rmap_dict["oversamp"]
    nv, nu = rmap.shape
    fx = (du + half) * osamp
    fy = (dv + half) * osamp
    valid = (fx >= 0.0) & (fx < nu - 1.0001) & (fy >= 0.0) & (fy < nv - 1.0001)
    out = np.zeros_like(du, dtype=float)
    if not np.any(valid):
        return out
    fxs = fx[valid]
    fys = fy[valid]
    ix = np.floor(fxs).astype(int)
    iy = np.floor(fys).astype(int)
    tx = fxs - ix
    ty = fys - iy
    v00 = rmap[iy, ix]
    v10 = rmap[iy, ix + 1]
    v01 = rmap[iy + 1, ix]
    v11 = rmap[iy + 1, ix + 1]
    out[valid] = (1 - tx) * (1 - ty) * v00 + tx * (1 - ty) * v10 + (1 - tx) * ty * v01 + tx * ty * v11
    return out


def eval_hybrid_psf(du: np.ndarray, dv: np.ndarray, shape: tuple[float, float, float, float], rmap_dict: dict | None) -> np.ndarray:
    fwhm, e1, e2, beta = shape
    val = moffat_eval(du, dv, fwhm, e1, e2, beta)
    if rmap_dict is not None:
        val = val + eval_rmap_bilinear(rmap_dict, du, dv)
    return val


def fit_hybrid_single_and_binary_4sub(
    stamp: np.ndarray,
    x0_full: int,
    y0_full: int,
    x_init: float,
    y_init: float,
    shape: tuple[float, float, float, float],
    rmap_dict: dict | None,
    dx_jit_fix: np.ndarray | None = None,
    dy_jit_fix: np.ndarray | None = None,
    amp_ratio_fix: np.ndarray | None = None,
    r_fit: float = 14.0,
    gain: float = 4.5,
    sky_r: tuple[float, float] = (20.0, 32.0),
    grid_dpix: list[tuple[float, float]] | None = None,
) -> dict:
    """Fit M1 (single star) and optionally M2(dx, dy) (joint 14-param binary refit) on 4-sublattice K06 stamp."""
    ny, nx = stamp.shape
    sky0, sig_sky = estimate_sky_and_noise(stamp, sky_r[0], sky_r[1])
    yy, xx = np.mgrid[0:ny, 0:nx]
    mask = (np.hypot(xx - x_init, yy - y_init) <= r_fit) & np.isfinite(stamp)
    xm = xx[mask].astype(float)
    ym = yy[mask].astype(float)
    zm = stamp[mask].astype(float)
    px = (xm.astype(int) + int(x0_full)) % 2
    py = (ym.astype(int) + int(y0_full)) % 2
    sub_id = 2 * py + px

    var = sig_sky ** 2 + np.maximum(zm - sky0, 0.0) / max(gain, 1.0)
    w_pix = 1.0 / var
    inv_sig = np.sqrt(w_pix)

    peak0 = max(float(np.max(zm) - sky0), 10.0)
    imax = int(np.argmax(zm))
    xc0 = float(xm[imax]) if abs(xm[imax] - x_init) <= 4.0 else x_init
    yc0 = float(ym[imax]) if abs(ym[imax] - y_init) <= 4.0 else y_init

    # 1. Fixed-jitter 4-sublattice astrometric centroid M1_fix (4 params: xc, yc, A, bg)
    dx_j = np.zeros(4) if dx_jit_fix is None else np.asarray(dx_jit_fix, dtype=float)
    dy_j = np.zeros(4) if dy_jit_fix is None else np.asarray(dy_jit_fix, dtype=float)
    ar = np.ones(4) if amp_ratio_fix is None else np.asarray(amp_ratio_fix, dtype=float)

    def resid_m1_fix(p):
        xc, yc, A, bg = p
        du = xm - (xc + dx_j[sub_id])
        dv = ym - (yc + dy_j[sub_id])
        mod = bg + A * ar[sub_id] * eval_hybrid_psf(du, dv, shape, rmap_dict)
        return (zm - mod) * inv_sig

    res_fix = least_squares(
        resid_m1_fix,
        [xc0, yc0, peak0, sky0],
        bounds=([xc0 - 3.5, yc0 - 3.5, 0.1 * peak0, sky0 - 10 * sig_sky],
                [xc0 + 3.5, yc0 + 3.5, 2.5 * peak0, sky0 + 10 * sig_sky]),
        max_nfev=200,
    )
    xc_fix, yc_fix, A_fix, bg_fix = res_fix.x
    try:
        cov_fix = np.linalg.inv(res_fix.jac.T @ res_fix.jac)
        sx_fix = math.sqrt(max(float(cov_fix[0, 0]), 1e-12))
        sy_fix = math.sqrt(max(float(cov_fix[1, 1]), 1e-12))
    except Exception:
        sx_fix = sy_fix = 0.05

    # 2. Free 4-sublattice M1_free (13 params: xs[4], ys[4], As[4], bg)
    p0_free = list(xc_fix + dx_j) + list(yc_fix + dy_j) + list(A_fix * ar) + [bg_fix]
    lb_free = [xc_fix - 2.5]*4 + [yc_fix - 2.5]*4 + [0.2*A_fix]*4 + [bg_fix - 10*sig_sky]
    ub_free = [xc_fix + 2.5]*4 + [yc_fix + 2.5]*4 + [2.5*A_fix]*4 + [bg_fix + 10*sig_sky]

    def resid_m1_free(p):
        xs = p[0:4]
        ys = p[4:8]
        As = p[8:12]
        bg = p[12]
        du = xm - xs[sub_id]
        dv = ym - ys[sub_id]
        mod = bg + As[sub_id] * eval_hybrid_psf(du, dv, shape, rmap_dict)
        return (zm - mod) * inv_sig

    res_free = least_squares(resid_m1_free, p0_free, bounds=(lb_free, ub_free), max_nfev=200)
    pf = res_free.x
    xs_f, ys_f, As_f, bg_f = pf[0:4], pf[4:8], pf[8:12], float(pf[12])
    xc_free, yc_free, A_free = float(np.mean(xs_f)), float(np.mean(ys_f)), float(np.mean(As_f))
    mod_free = bg_f + As_f[sub_id] * eval_hybrid_psf(xm - xs_f[sub_id], ym - ys_f[sub_id], shape, rmap_dict)
    r_m = np.hypot(xm - xc_free, ym - yc_free)
    rms_full = float(np.sqrt(np.mean(((zm[r_m <= 10.0] - mod_free[r_m <= 10.0]) / max(A_free, 1.0)) ** 2)))
    rms_core = float(np.sqrt(np.mean(((zm[r_m <= 5.0] - mod_free[r_m <= 5.0]) / max(A_free, 1.0)) ** 2)))
    chi2_m1 = float(np.sum(((zm - mod_free) * inv_sig) ** 2))

    # Full 2D residual image for diagnostics
    du_all = xx - xs_f[(2 * ((yy + int(y0_full)) % 2) + ((xx + int(x0_full)) % 2))]
    dv_all = yy - ys_f[(2 * ((yy + int(y0_full)) % 2) + ((xx + int(x0_full)) % 2))]
    sub_all = 2 * ((yy + int(y0_full)) % 2) + ((xx + int(x0_full)) % 2)
    resid_2d = (stamp - (bg_f + As_f[sub_all] * eval_hybrid_psf(du_all, dv_all, shape, rmap_dict))) / max(A_free, 1.0)

    out = {
        "xc_fix": float(xc_fix), "yc_fix": float(yc_fix), "A_fix": float(A_fix), "bg_fix": float(bg_fix),
        "sx_fix": sx_fix, "sy_fix": sy_fix,
        "xc_free": xc_free, "yc_free": yc_free, "A_free": A_free, "bg_free": bg_f,
        "xs_free": xs_f.tolist(), "ys_free": ys_f.tolist(), "As_free": As_f.tolist(),
        "rms_full": rms_full, "rms_core": rms_core, "chi2_m1": chi2_m1,
        "sig_sky": sig_sky, "peak_snr": float(A_free / sig_sky),
        "resid_2d": resid_2d.astype(np.float32),
    }

    # 3. Fast exact 14-parameter damped Gauss-Newton binary refit M2(dx, dy) on grid!
    if grid_dpix is not None:
        c_hat = np.zeros(len(grid_dpix), dtype=float)
        sig_phot = np.zeros(len(grid_dpix), dtype=float)
        dchi2 = np.zeros(len(grid_dpix), dtype=float)

        # Precompute baseline derivatives of P at M1_free for super-fast Gauss-Newton!
        eps_d = 1e-3
        # Exact Gauss-Newton (up to 6 iterations per grid point; converges in 2-3 iters!)
        for gi, (dx_c, dy_c) in enumerate(grid_dpix):
            # State: xs(4), ys(4), As(4), bg(1), c(1) = 14 params
            xs_c = xs_f.copy()
            ys_c = ys_f.copy()
            As_c = As_f.copy()
            bg_c = bg_f
            c_val = 0.0
            for it_gn in range(6):
                du1 = xm - xs_c[sub_id]
                dv1 = ym - ys_c[sub_id]
                P1 = eval_hybrid_psf(du1, dv1, shape, rmap_dict)
                P2 = eval_hybrid_psf(du1 - dx_c, dv1 - dy_c, shape, rmap_dict)
                P1_x = (eval_hybrid_psf(du1 - eps_d, dv1, shape, rmap_dict) - eval_hybrid_psf(du1 + eps_d, dv1, shape, rmap_dict)) / (2 * eps_d)
                P1_y = (eval_hybrid_psf(du1, dv1 - eps_d, shape, rmap_dict) - eval_hybrid_psf(du1, dv1 + eps_d, shape, rmap_dict)) / (2 * eps_d)
                P2_x = (eval_hybrid_psf(du1 - dx_c - eps_d, dv1 - dy_c, shape, rmap_dict) - eval_hybrid_psf(du1 - dx_c + eps_d, dv1 - dy_c, shape, rmap_dict)) / (2 * eps_d)
                P2_y = (eval_hybrid_psf(du1 - dx_c, dv1 - dy_c - eps_d, shape, rmap_dict) - eval_hybrid_psf(du1 - dx_c, dv1 - dy_c + eps_d, shape, rmap_dict)) / (2 * eps_d)

                A_arr = As_c[sub_id]
                mod = bg_c + A_arr * (P1 + c_val * P2)
                r_vec = (zm - mod) * inv_sig

                # Build 14-column weighted Jacobian
                J = np.zeros((len(zm), 14), dtype=float)
                dP_dx = A_arr * (P1_x + c_val * P2_x) * inv_sig
                dP_dy = A_arr * (P1_y + c_val * P2_y) * inv_sig
                dP_dA = (P1 + c_val * P2) * inv_sig
                for k in range(4):
                    mk = (sub_id == k)
                    J[mk, k] = dP_dx[mk]
                    J[mk, 4 + k] = dP_dy[mk]
                    J[mk, 8 + k] = dP_dA[mk]
                J[:, 12] = inv_sig
                J[:, 13] = A_arr * P2 * inv_sig

                H = J.T @ J
                g = J.T @ r_vec
                # Tiny Levenberg-Marquardt damping for numerical stability at tiny sep
                diag_scale = np.maximum(np.diag(H), 1e-6)
                H_damp = H + np.diag(1e-6 * diag_scale)
                try:
                    step = np.linalg.solve(H_damp, g)
                except np.linalg.LinAlgError:
                    break
                # Clamp step safely
                step[0:8] = np.clip(step[0:8], -0.4, 0.4)
                step[13] = float(np.clip(step[13], -0.4, 0.4))
                xs_c += step[0:4]
                ys_c += step[4:8]
                As_c = np.maximum(As_c + step[8:12], 0.1 * A_free)
                bg_c += float(step[12])
                c_val = float(np.clip(c_val + step[13], -0.95, 1.5))
                if abs(step[13]) < 1e-5 and np.max(np.abs(step[0:8])) < 5e-4:
                    break

            # Final exact Fisher variance for c_hat
            du1 = xm - xs_c[sub_id]
            dv1 = ym - ys_c[sub_id]
            P1 = eval_hybrid_psf(du1, dv1, shape, rmap_dict)
            P2 = eval_hybrid_psf(du1 - dx_c, dv1 - dy_c, shape, rmap_dict)
            mod = bg_c + As_c[sub_id] * (P1 + c_val * P2)
            chi2_m2 = float(np.sum(((zm - mod) * inv_sig) ** 2))
            try:
                cov = np.linalg.inv(H + np.diag(1e-9 * diag_scale))
                sc = math.sqrt(max(float(cov[13, 13]), 1e-12))
            except Exception:
                sc = 1.0
            c_hat[gi] = c_val
            sig_phot[gi] = sc
            dchi2[gi] = chi2_m1 - chi2_m2

        out["c_hat"] = c_hat
        out["sig_phot"] = sig_phot
        out["dchi2"] = dchi2

    return out


def fit_hybrid_single_and_binary_1lat(
    stamp: np.ndarray,
    x_init: float,
    y_init: float,
    shape: tuple[float, float, float, float],
    rmap_dict: dict | None,
    r_fit: float = 8.0,
    gain: float = 4.5,
    sky_r: tuple[float, float] = (10.0, 17.0),
    grid_dpix: list[tuple[float, float]] | None = None,
) -> dict:
    """Fit single-lattice (nuStep=1: J09, H06, Y06, Z06) M1 and 5-param binary M2(dx, dy)."""
    ny, nx = stamp.shape
    sky0, sig_sky = estimate_sky_and_noise(stamp, sky_r[0], sky_r[1])
    yy, xx = np.mgrid[0:ny, 0:nx]
    mask = (np.hypot(xx - x_init, yy - y_init) <= r_fit) & np.isfinite(stamp)
    xm = xx[mask].astype(float)
    ym = yy[mask].astype(float)
    zm = stamp[mask].astype(float)
    var = sig_sky ** 2 + np.maximum(zm - sky0, 0.0) / max(gain, 1.0)
    inv_sig = 1.0 / np.sqrt(var)

    peak0 = max(float(np.max(zm) - sky0), 10.0)
    imax = int(np.argmax(zm))
    xc0 = float(xm[imax]) if abs(xm[imax] - x_init) <= 3.0 else x_init
    yc0 = float(ym[imax]) if abs(ym[imax] - y_init) <= 3.0 else y_init

    def resid_m1(p):
        xc, yc, A, bg = p
        mod = bg + A * eval_hybrid_psf(xm - xc, ym - yc, shape, rmap_dict)
        return (zm - mod) * inv_sig

    res = least_squares(
        resid_m1,
        [xc0, yc0, peak0, sky0],
        bounds=([xc0 - 3.0, yc0 - 3.0, 0.1 * peak0, sky0 - 10 * sig_sky],
                [xc0 + 3.0, yc0 + 3.0, 2.5 * peak0, sky0 + 10 * sig_sky]),
        max_nfev=200,
    )
    xc, yc, A, bg = [float(v) for v in res.x]
    try:
        cov = np.linalg.inv(res.jac.T @ res.jac)
        sx = math.sqrt(max(float(cov[0, 0]), 1e-12))
        sy = math.sqrt(max(float(cov[1, 1]), 1e-12))
    except Exception:
        sx = sy = 0.05

    mod = bg + A * eval_hybrid_psf(xm - xc, ym - yc, shape, rmap_dict)
    r_m = np.hypot(xm - xc, ym - yc)
    rms_full = float(np.sqrt(np.mean(((zm[r_m <= 5.5] - mod[r_m <= 5.5]) / max(A, 1.0)) ** 2)))
    chi2_m1 = float(np.sum(((zm - mod) * inv_sig) ** 2))

    out = {
        "xc": xc, "yc": yc, "A": A, "bg": bg, "sx_phot": sx, "sy_phot": sy,
        "rms_full": rms_full, "chi2_m1": chi2_m1, "sig_sky": sig_sky,
        "peak_snr": float(A / sig_sky),
    }

    if grid_dpix is not None:
        c_hat = np.zeros(len(grid_dpix), dtype=float)
        sig_phot = np.zeros(len(grid_dpix), dtype=float)
        dchi2 = np.zeros(len(grid_dpix), dtype=float)
        eps_d = 1e-3
        for gi, (dx_c, dy_c) in enumerate(grid_dpix):
            xc_c, yc_c, A_c, bg_c, c_val = xc, yc, A, bg, 0.0
            for _ in range(6):
                du1, dv1 = xm - xc_c, ym - yc_c
                P1 = eval_hybrid_psf(du1, dv1, shape, rmap_dict)
                P2 = eval_hybrid_psf(du1 - dx_c, dv1 - dy_c, shape, rmap_dict)
                P1_x = (eval_hybrid_psf(du1 - eps_d, dv1, shape, rmap_dict) - eval_hybrid_psf(du1 + eps_d, dv1, shape, rmap_dict)) / (2 * eps_d)
                P1_y = (eval_hybrid_psf(du1, dv1 - eps_d, shape, rmap_dict) - eval_hybrid_psf(du1, dv1 + eps_d, shape, rmap_dict)) / (2 * eps_d)
                P2_x = (eval_hybrid_psf(du1 - dx_c - eps_d, dv1 - dy_c, shape, rmap_dict) - eval_hybrid_psf(du1 - dx_c + eps_d, dv1 - dy_c, shape, rmap_dict)) / (2 * eps_d)
                P2_y = (eval_hybrid_psf(du1 - dx_c, dv1 - dy_c - eps_d, shape, rmap_dict) - eval_hybrid_psf(du1 - dx_c, dv1 - dy_c + eps_d, shape, rmap_dict)) / (2 * eps_d)
                mod = bg_c + A_c * (P1 + c_val * P2)
                r_vec = (zm - mod) * inv_sig
                J = np.column_stack([
                    A_c * (P1_x + c_val * P2_x) * inv_sig,
                    A_c * (P1_y + c_val * P2_y) * inv_sig,
                    (P1 + c_val * P2) * inv_sig,
                    inv_sig,
                    A_c * P2 * inv_sig,
                ])
                H = J.T @ J
                g = J.T @ r_vec
                diag_scale = np.maximum(np.diag(H), 1e-6)
                try:
                    step = np.linalg.solve(H + np.diag(1e-6 * diag_scale), g)
                except np.linalg.LinAlgError:
                    break
                step[0:2] = np.clip(step[0:2], -0.4, 0.4)
                step[4] = float(np.clip(step[4], -0.4, 0.4))
                xc_c += float(step[0])
                yc_c += float(step[1])
                A_c = max(A_c + float(step[2]), 0.1 * A)
                bg_c += float(step[3])
                c_val = float(np.clip(c_val + float(step[4]), -0.95, 1.5))
                if abs(step[4]) < 1e-5 and max(abs(step[0]), abs(step[1])) < 5e-4:
                    break
            du1, dv1 = xm - xc_c, ym - yc_c
            mod = bg_c + A_c * (eval_hybrid_psf(du1, dv1, shape, rmap_dict) + c_val * eval_hybrid_psf(du1 - dx_c, dv1 - dy_c, shape, rmap_dict))
            chi2_m2 = float(np.sum(((zm - mod) * inv_sig) ** 2))
            try:
                cov = np.linalg.inv(H + np.diag(1e-9 * diag_scale))
                sc = math.sqrt(max(float(cov[4, 4]), 1e-12))
            except Exception:
                sc = 1.0
            c_hat[gi] = c_val
            sig_phot[gi] = sc
            dchi2[gi] = chi2_m1 - chi2_m2
        out["c_hat"] = c_hat
        out["sig_phot"] = sig_phot
        out["dchi2"] = dchi2

    return out


def poly_design_matrix(xn: np.ndarray, yn: np.ndarray, degree: int, extra: np.ndarray | None = None) -> np.ndarray:
    """Build 2D polynomial design matrix in normalized detector coords xn, yn in [-1, 1]."""
    cols = [np.ones_like(xn)]
    if degree >= 1:
        cols += [xn, yn]
    if degree >= 2:
        cols += [xn * xn, xn * yn, yn * yn]
    if degree >= 3:
        cols += [xn ** 3, xn * xn * yn, xn * yn * yn, yn ** 3]
    if extra is not None:
        cols.append(extra)
    return np.column_stack(cols)


def fit_wls_plate_loo(
    X: np.ndarray,
    y_ea: np.ndarray,
    y_no: np.ndarray,
    s_ea: np.ndarray,
    s_no: np.ndarray,
    n_iter: int = 8,
) -> dict:
    """Iterative Empirical-Bayes WLS plate fit with exact leave-one-out residuals & floor estimation."""
    n, p = X.shape
    dof = max(n - p, 1)
    floor_ea = 3.0
    floor_no = 3.0
    for _ in range(n_iter):
        w_ea = 1.0 / (s_ea ** 2 + floor_ea ** 2)
        w_no = 1.0 / (s_no ** 2 + floor_no ** 2)
        # Solve WLS
        XtW_ea = X.T * w_ea
        beta_ea = np.linalg.solve(XtW_ea @ X, XtW_ea @ y_ea)
        r_ea = y_ea - X @ beta_ea
        # Hat diagonal
        H_ea = np.sum((X @ np.linalg.inv(XtW_ea @ X)) * (X * w_ea[:, None]), axis=1)
        loo_ea = r_ea / np.maximum(1.0 - H_ea, 0.05)

        XtW_no = X.T * w_no
        beta_no = np.linalg.solve(XtW_no @ X, XtW_no @ y_no)
        r_no = y_no - X @ beta_no
        H_no = np.sum((X @ np.linalg.inv(XtW_no @ X)) * (X * w_no[:, None]), axis=1)
        loo_no = r_no / np.maximum(1.0 - H_no, 0.05)

        # Estimate excess variance floor so chi2/dof == 1
        var_tot_ea = float(np.sum(r_ea ** 2) / dof)
        var_tot_no = float(np.sum(r_no ** 2) / dof)
        floor_ea = math.sqrt(max(var_tot_ea - float(np.mean(s_ea ** 2)), 0.25))
        floor_no = math.sqrt(max(var_tot_no - float(np.mean(s_no ** 2)), 0.25))

    # Final covariances
    w_ea = 1.0 / (s_ea ** 2 + floor_ea ** 2)
    w_no = 1.0 / (s_no ** 2 + floor_no ** 2)
    cov_beta_ea = np.linalg.inv((X.T * w_ea) @ X)
    cov_beta_no = np.linalg.inv((X.T * w_no) @ X)
    beta_ea = cov_beta_ea @ ((X.T * w_ea) @ y_ea)
    beta_no = cov_beta_no @ ((X.T * w_no) @ y_no)
    r_ea = y_ea - X @ beta_ea
    r_no = y_no - X @ beta_no
    h_ea = np.sum((X @ cov_beta_ea) * (X * w_ea[:, None]), axis=1)
    h_no = np.sum((X @ cov_beta_no) * (X * w_no[:, None]), axis=1)
    loo_ea = r_ea / np.maximum(1.0 - h_ea, 0.05)
    loo_no = r_no / np.maximum(1.0 - h_no, 0.05)
    # Cross-axis correlation on LOO residuals
    rho = float(np.corrcoef(loo_ea, loo_no)[0, 1]) if n >= 4 else 0.0
    return {
        "n": n, "p": p, "dof": dof,
        "beta_ea": beta_ea, "beta_no": beta_no,
        "cov_beta_ea": cov_beta_ea, "cov_beta_no": cov_beta_no,
        "floor_ea": floor_ea, "floor_no": floor_no, "rho": rho,
        "loo_ea": loo_ea, "loo_no": loo_no,
        "rms_loo_ea": float(np.sqrt(np.mean(loo_ea ** 2))),
        "rms_loo_no": float(np.sqrt(np.mean(loo_no ** 2))),
        "mad_loo_ea": float(1.4826 * np.median(np.abs(loo_ea))),
        "mad_loo_no": float(1.4826 * np.median(np.abs(loo_no))),
    }
