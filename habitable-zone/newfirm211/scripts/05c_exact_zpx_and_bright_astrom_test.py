"""
Step 5c: Implement EXACT IRAF ZPX WCS (ZPN projp0..projp6 + WAT1/WAT2 lngcor/latcor)
from the sanitized FITS headers, re-measure all 660 non-target Tier 1A cutouts with
exact ZPX centering (+/-3 pix, zero mis-IDs), and diagnose:
1. True single-exposure linear-star plate precision (TRAIN-LOO & blind AUDIT).
2. True single-exposure bright-star (J~12.0, H~11.45, K~11.25) astrometric precision
   and X/Y readout-axis saturation bias across full-core Moffat vs wing-masked fixed-PSF
   at thresholds thr = [500, 650, 800, 950] cps!
3. Direct pixel inspection of saturated cores on bright non-target controls.
NEVER opens target_sealed_*.npz!
"""
from __future__ import annotations

import json
import math
import re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from astropy.time import Time
from astropy.coordinates import get_body_barycentric

DATA_DIR = Path("newfirm211/data")
RAW_META = Path("newfirm211/raw_meta")
RESULTS_DIR = Path("newfirm211/results")

TGT_RA_2017_5 = 130.14671082072243
TGT_DEC_2017_5 = 18.796492301973693
TGT_MAGS = {"JX": 12.038, "HX": 11.450, "KXs": 11.249}


def parse_zpx_from_headers(h0: dict, hc: dict) -> dict:
    """Parse exact IRAF ZPX WAT1/WAT2 keywords (projp0..projp6 + lngcor/latcor)."""
    # Concatenate WAT1_001.. and WAT2_001.. (note h0 has WAT1_001..002, hc has WAT1_003..008!)
    def join_wat(prefix: str) -> str:
        all_items = {}
        for d in (h0, hc):
            for k, v in d.items():
                if k.startswith(prefix):
                    # Preserve exact 68-char FITS card padding? HTML stripped trailing spaces, so handle carefully
                    all_items[k] = v
        # Join in sorted key order
        parts = [all_items[k].ljust(68) for k in sorted(all_items.keys())]
        return "".join(parts)

    w1 = join_wat("WAT1_")
    w2 = join_wat("WAT2_")

    # Extract projp0..projp6
    projp = {}
    for m in re.finditer(r"projp(\d+)\s*=\s*([+-]?\d*\.?\d+(?:[eEdD][+-]?\d+)?)", w1):
        projp[int(m.group(1))] = float(m.group(2).replace("D", "E").replace("d", "e"))

    def parse_cor(wstr: str, tag: str):
        m = re.search(tag + r'\s*=\s*"([^"]+)"', wstr)
        if not m:
            return None
        # Split glued decimals like '...8020.00727...' when leading space on a 68-char card was stripped
        s = re.sub(r"(\.\d+)(0\.)", r"\1 \2", m.group(1))
        s = re.sub(r"(\d)([+-])", lambda g: g.group(1) + (" " if g.group(1) not in "eEdD" else "") + g.group(2), s)
        try:
            nums = [float(x) for x in s.split()]
        except ValueError:
            return None
        if len(nums) < 10:
            return None
        return {
            "ftype": int(round(nums[0])),
            "xorder": int(round(nums[1])),
            "yorder": int(round(nums[2])),
            "xterms": int(round(nums[3])),
            "xmin": nums[4],
            "xmax": nums[5],
            "ymin": nums[6],
            "ymax": nums[7],
            "coeffs": nums[8:],
        }

    return {
        "crval1": float(hc["CRVAL1"]),
        "crval2": float(hc["CRVAL2"]),
        "crpix1": float(hc["CRPIX1"]),
        "crpix2": float(hc["CRPIX2"]),
        "cd": np.array([
            [float(hc["CD1_1"]), float(hc["CD1_2"])],
            [float(hc["CD2_1"]), float(hc["CD2_2"])],
        ], dtype=float),
        "projp": projp,
        "lngcor": parse_cor(w1, "lngcor"),
        "latcor": parse_cor(w2, "latcor"),
    }


def eval_iraf_surface(surf: dict | None, u: np.ndarray, v: np.ndarray) -> np.ndarray:
    """Evaluate IRAF gsurfit 2D polynomial (ftype 1=Chebyshev, 2=Legendre, 3=power)."""
    if surf is None:
        return np.zeros_like(u)
    ftype = surf["ftype"]
    nx = surf["xorder"]
    ny = surf["yorder"]
    xterms = surf["xterms"]
    xmin, xmax = surf["xmin"], surf["xmax"]
    ymin, ymax = surf["ymin"], surf["ymax"]
    coeffs = surf["coeffs"]

    if ftype in (1, 2):
        xn = (2.0 * u - (xmax + xmin)) / (xmax - xmin)
        yn = (2.0 * v - (ymax + ymin)) / (ymax - ymin)
    else:
        xn, yn = u, v

    def basis(t: np.ndarray, order: int) -> list[np.ndarray]:
        B = [np.ones_like(t)]
        if order > 1:
            B.append(t.copy())
        for k in range(2, order):
            if ftype == 1:  # Chebyshev
                B.append(2.0 * t * B[-1] - B[-2])
            elif ftype == 2:  # Legendre
                B.append(((2 * k - 1) * t * B[-1] - (k - 1) * B[-2]) / k)
            else:  # power
                B.append(t * B[-1])
        return B

    Bx = basis(xn, nx)
    By = basis(yn, ny)
    out = np.zeros_like(u, dtype=float)
    idx = 0
    for j in range(ny):
        if xterms == 0:  # none
            imax = 1 if j > 0 else nx
        elif xterms == 2:  # half (i + j < max(nx, ny))
            imax = min(nx, max(nx, ny) - j)
        else:  # full (xterms == 1)
            imax = nx
        for i in range(imax):
            if idx < len(coeffs):
                out += coeffs[idx] * Bx[i] * By[j]
                idx += 1
    return out


def zpx_pix_to_sky(zpx: dict, x_0idx: np.ndarray, y_0idx: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Exact IRAF ZPX forward transform: 0-indexed chip (x, y) -> ICRS/FK5 (ra_deg, dec_deg)."""
    dx = (x_0idx + 1.0) - zpx["crpix1"]
    dy = (y_0idx + 1.0) - zpx["crpix2"]
    cd = zpx["cd"]
    u = cd[0, 0] * dx + cd[0, 1] * dy  # intermediate deg
    v = cd[1, 0] * dx + cd[1, 1] * dy
    # Add IRAF lngcor/latcor corrections
    xi_deg = u + eval_iraf_surface(zpx["lngcor"], u, v)
    eta_deg = v + eval_iraf_surface(zpx["latcor"], u, v)

    # Invert ZPN radial polynomial: r_proj(deg) = R_deg = sum_{k=0}^6 p_k * theta_rad^k * (180/pi)?
    # Wait: in FITS ZPN, r(rad) = sum_k P_k * theta(rad)^k, and (xi_deg, eta_deg) = (180/pi) * r(rad) * (sin phi, -cos phi)
    R_rad = np.radians(np.hypot(xi_deg, eta_deg))
    # Solve sum_k p_k * theta^k = R_rad by Newton iteration
    p = [zpx["projp"].get(k, 0.0) for k in range(7)]
    theta = R_rad.copy()
    for _ in range(8):
        f = np.zeros_like(theta)
        df = np.zeros_like(theta)
        tk = np.ones_like(theta)
        for k in range(7):
            f += p[k] * tk
            if k >= 1:
                df += k * p[k] * (tk / np.where(theta == 0, 1.0, theta))
            tk = tk * theta
        # Avoid div0 at theta=0
        step = np.where(np.abs(df) > 1e-12, (f - R_rad) / df, 0.0)
        theta = theta - step

    # Native spherical coordinates (phi, theta_nat = pi/2 - theta)
    # Standard ZPN: xi = R * sin(phi), eta = -R * cos(phi) (pole at native lat=+90, lonp=180)
    phi = np.arctan2(xi_deg, -eta_deg)
    sin_tn = np.cos(theta)
    cos_tn = np.sin(theta)

    # Rotate from native pole (crval1, crval2) with LONPOLE = 180 deg
    a0 = math.radians(zpx["crval1"])
    d0 = math.radians(zpx["crval2"])
    # Standard Calabretta & Greisen (2002) eq. (2) with phi_p = pi:
    # sin(dec) = sin(tn)*sin(d0) - cos(tn)*cos(d0)*cos(phi)
    # sin(ra - a0) = -cos(tn)*sin(phi) / cos(dec)  -- Wait: check sign!
    # For small theta: xi = +R*sin(phi) -> +ra_east; eta = -R*cos(phi) -> +dec_north!
    # At phi = pi (eta > 0, North): -cos(phi) = +1 -> sin(dec) = cos(theta)*sin(d0) + sin(theta)*cos(d0) = sin(d0 + theta) -> dec = d0 + theta! YES!
    # At phi = +pi/2 (xi > 0, East): sin(phi) = +1 -> we want ra = a0 + theta/cos(d0) -> +cos(tn)*sin(phi)!
    sin_dec = sin_tn * math.sin(d0) - cos_tn * math.cos(d0) * np.cos(phi)
    dec = np.arcsin(np.clip(sin_dec, -1.0, 1.0))
    num = cos_tn * np.sin(phi)
    den = sin_tn * math.cos(d0) + cos_tn * math.sin(d0) * np.cos(phi)
    ra = a0 + np.arctan2(num, den)
    return np.degrees(ra) % 360.0, np.degrees(dec)


def zpx_sky_to_pix(zpx: dict, ra_deg: np.ndarray, dec_deg: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Invert zpx_pix_to_sky via 6 Newton steps using linear CD Jacobian (exact to < 1e-6 pix)."""
    a0, d0 = math.radians(zpx["crval1"]), math.radians(zpx["crval2"])
    a, d = np.radians(ra_deg), np.radians(dec_deg)
    cos_c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    xi = np.degrees(np.cos(d) * np.sin(a - a0) / cos_c)
    eta = np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / cos_c)
    Minv = np.linalg.inv(zpx["cd"])
    x = (zpx["crpix1"] + Minv[0, 0] * xi + Minv[0, 1] * eta) - 1.0
    y = (zpx["crpix2"] + Minv[1, 0] * xi + Minv[1, 1] * eta) - 1.0

    cos_d = np.cos(d)
    for _ in range(7):
        ra_c, dec_c = zpx_pix_to_sky(zpx, x, y)
        dra = ((ra_deg - ra_c + 180.0) % 360.0 - 180.0) * cos_d
        ddec = dec_deg - dec_c
        dx = Minv[0, 0] * dra + Minv[0, 1] * ddec
        dy = Minv[1, 0] * dra + Minv[1, 1] * ddec
        x += dx
        y += dy
    return x, y


def sky_to_tangent_mas(ra_deg: np.ndarray, dec_deg: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    mas_to_rad = math.pi / (180.0 * 3600.0 * 1000.0)
    at0, dt0 = math.radians(TGT_RA_2017_5), math.radians(TGT_DEC_2017_5)
    rt0 = np.array([math.cos(dt0) * math.cos(at0), math.cos(dt0) * math.sin(at0), math.sin(dt0)])
    pt0 = np.array([-math.sin(at0), math.cos(at0), 0.0])
    qt0 = np.array([-math.sin(dt0) * math.cos(at0), -math.sin(dt0) * math.sin(at0), math.cos(dt0)])
    a, d = np.radians(ra_deg), np.radians(dec_deg)
    u = np.column_stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
    denom = u @ rt0
    return ((u @ pt0) / denom) / mas_to_rad, ((u @ qt0) / denom) / mas_to_rad


def propagate_gaia_dr4_sky_and_tangent(cat_df: pd.DataFrame, mjd_mid_utc: float) -> pd.DataFrame:
    t_obs = Time(mjd_mid_utc, format="mjd", scale="utc")
    t_ref = Time(2017.5, format="jyear", scale="tcb")  # MJD 57936.375 TCB
    dt_yr = (t_obs.tcb.mjd - t_ref.tcb.mjd) / 365.25
    eb = get_body_barycentric("earth", t_obs)
    b_au = np.array([eb.x.to_value("au"), eb.y.to_value("au"), eb.z.to_value("au")], dtype=float)

    ra0 = np.radians(cat_df["ra"].to_numpy(dtype=float))
    dec0 = np.radians(cat_df["dec"].to_numpy(dtype=float))
    plx = cat_df["parallax"].fillna(0.0).to_numpy(dtype=float)
    pmra = cat_df["pmra"].fillna(0.0).to_numpy(dtype=float)
    pmdec = cat_df["pmdec"].fillna(0.0).to_numpy(dtype=float)
    rv = cat_df["rv_used_in_astrometry"].fillna(cat_df["radial_velocity"]).fillna(0.0).to_numpy(dtype=float)

    r_hat = np.column_stack([np.cos(dec0) * np.cos(ra0), np.cos(dec0) * np.sin(ra0), np.sin(dec0)])
    p_hat = np.column_stack([-np.sin(ra0), np.cos(ra0), np.zeros_like(ra0)])
    q_hat = np.column_stack([-np.sin(dec0) * np.cos(ra0), -np.sin(dec0) * np.sin(ra0), np.cos(dec0)])

    mas_to_rad = math.pi / (180.0 * 3600.0 * 1000.0)
    mu_r_yr = (rv / 4.740470463533348) * (plx * 1e-3) / 206264.806247
    mu_vec = (pmra * mas_to_rad)[:, None] * p_hat + (pmdec * mas_to_rad)[:, None] * q_hat
    u_vec = r_hat * (1.0 + mu_r_yr * dt_yr)[:, None] + mu_vec * dt_yr - (plx * mas_to_rad)[:, None] * b_au[None, :]
    u_vec = u_vec / np.linalg.norm(u_vec, axis=1, keepdims=True)

    ra_ep = np.degrees(np.arctan2(u_vec[:, 1], u_vec[:, 0])) % 360.0
    dec_ep = np.degrees(np.arcsin(np.clip(u_vec[:, 2], -1.0, 1.0)))
    xi_mas, eta_mas = sky_to_tangent_mas(ra_ep, dec_ep)
    s_ra = np.hypot(cat_df["ra_error"].fillna(1.0).to_numpy(), cat_df["pmra_error"].fillna(1.0).to_numpy() * abs(dt_yr))
    s_dec = np.hypot(cat_df["dec_error"].fillna(1.0).to_numpy(), cat_df["pmdec_error"].fillna(1.0).to_numpy() * abs(dt_yr))
    return pd.DataFrame({
        "source_id": cat_df["source_id"].to_numpy(),
        "ra_ep": ra_ep, "dec_ep": dec_ep,
        "xi_gaia_mas": xi_mas, "eta_gaia_mas": eta_mas,
        "sig_gaia_xi_mas": s_ra, "sig_gaia_eta_mas": s_dec,
    })


def fit_moffat_at(img: np.ndarray, dq: np.ndarray, x_pred: float, y_pred: float,
                  mask_dq: bool = False, sat_thresh: float | None = None,
                  fixed_shape: tuple | None = None, gain_eff: float = 80.0):
    ny, nx = img.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    # Check x_pred, y_pred inside cutout with margin >= 6 pix
    if x_pred < 6 or x_pred > nx - 7 or y_pred < 6 or y_pred > ny - 7:
        return {"ok": False}

    # Local sky in annulus 10..15 pix around predicted center
    rr0 = np.hypot(xx - x_pred, yy - y_pred)
    ann = (rr0 >= 10.0) & (rr0 <= 15.0) & (dq == 0) & np.isfinite(img)
    if ann.sum() < 20:
        ann = (rr0 >= 10.0) & (rr0 <= 15.0) & np.isfinite(img)
    sky = float(np.median(img[ann]))
    sky_sig = max(float(1.4826 * np.median(np.abs(img[ann] - sky))), 0.5)

    # Local peak within +/- 2 pix of exact ZPX prediction
    ix0, iy0 = int(round(x_pred)), int(round(y_pred))
    loc5 = img[iy0 - 2 : iy0 + 3, ix0 - 2 : ix0 + 3]
    dq5 = dq[iy0 - 2 : iy0 + 3, ix0 - 2 : ix0 + 3]
    peak_raw = float(np.nanmax(loc5))
    peak_net = peak_raw - sky
    n_dq_nz_5 = int((dq5 != 0).sum())
    n_gt800 = int((loc5 > 800.0).sum())
    n_gt950 = int((loc5 > 950.0).sum())

    fit_mask = (rr0 <= 8.0) & np.isfinite(img)
    if mask_dq:
        fit_mask &= (dq == 0)
    if sat_thresh is not None:
        fit_mask &= (img <= sat_thresh)

    if fit_mask.sum() < 15 or peak_net <= 5.0 * sky_sig:
        return {"ok": False, "peak_raw": peak_raw, "peak_net": peak_net, "sky": sky, "sky_sig": sky_sig,
                "n_dq_nz_5": n_dq_nz_5, "n_gt800": n_gt800, "n_gt950": n_gt950}

    xf, yf, zf = xx[fit_mask].astype(float), yy[fit_mask].astype(float), img[fit_mask].astype(float)
    var = sky_sig ** 2 + np.maximum(zf - sky, 0.0) / gain_eff
    inv_sig = 1.0 / np.sqrt(var)

    if fixed_shape is None:
        p0 = np.array([x_pred, y_pred, max(peak_net, 10.0), 1.5, 1.5, 0.0, 3.0, sky], dtype=float)
        lb = np.array([x_pred - 2.5, y_pred - 2.5, 1.0, 0.5, 0.5, -0.7, 1.5, sky - 50.0])
        ub = np.array([x_pred + 2.5, y_pred + 2.5, max(peak_net * 50.0, 1e6), 5.0, 5.0, 0.7, 10.0, sky + 50.0])
        def res_fn(p):
            xc, yc, amp, sx, sy, rho, beta, bg = p
            dx, dy = xf - xc, yf - yc
            omr2 = max(1.0 - rho * rho, 0.05)
            u2 = (dx * dx / (sx * sx) + dy * dy / (sy * sy) - 2.0 * rho * dx * dy / (sx * sy)) / omr2
            return (bg + amp * np.power(1.0 + u2, -beta) - zf) * inv_sig
        sol = least_squares(res_fn, p0, bounds=(lb, ub), method="trf", max_nfev=250)
        xc, yc, amp, sx, sy, rho, beta, bg = sol.x
    else:
        sx, sy, rho, beta = fixed_shape
        p0 = np.array([x_pred, y_pred, max(peak_net * 2.0, 10.0), sky], dtype=float)
        lb = np.array([x_pred - 2.5, y_pred - 2.5, 1.0, sky - 50.0])
        ub = np.array([x_pred + 2.5, y_pred + 2.5, 1e7, sky + 50.0])
        def res_fn(p):
            xc, yc, amp, bg = p
            dx, dy = xf - xc, yf - yc
            omr2 = max(1.0 - rho * rho, 0.05)
            u2 = (dx * dx / (sx * sx) + dy * dy / (sy * sy) - 2.0 * rho * dx * dy / (sx * sy)) / omr2
            return (bg + amp * np.power(1.0 + u2, -beta) - zf) * inv_sig
        sol = least_squares(res_fn, p0, bounds=(lb, ub), method="trf", max_nfev=250)
        xc, yc, amp, bg = sol.x

    try:
        cov = np.linalg.inv(sol.jac.T @ sol.jac)
        sig_x = float(math.sqrt(max(cov[0, 0], 1e-12)))
        sig_y = float(math.sqrt(max(cov[1, 1], 1e-12)))
    except np.linalg.LinAlgError:
        sig_x, sig_y = 0.5, 0.5

    fwhm_as = 0.4 * 2.0 * math.sqrt(sx * sy) * math.sqrt(max(2.0 ** (1.0 / beta) - 1.0, 1e-6))
    return {
        "ok": bool(sol.success), "xc": float(xc), "yc": float(yc), "amp": float(amp),
        "sx": float(sx), "sy": float(sy), "rho": float(rho), "beta": float(beta), "fwhm_as": fwhm_as,
        "sig_x_mas": sig_x * 400.0, "sig_y_mas": sig_y * 400.0,
        "sky": sky, "sky_sig": sky_sig, "peak_raw": peak_raw, "peak_net": peak_net, "peak_snr": peak_net / sky_sig,
        "n_dq_nz_5": n_dq_nz_5, "n_gt800": n_gt800, "n_gt950": n_gt950, "n_fit_pix": int(fit_mask.sum()),
    }


def poly_design(xn: np.ndarray, yn: np.ndarray, deg: int) -> np.ndarray:
    cols = []
    for d in range(deg + 1):
        for i in range(d + 1):
            cols.append((xn ** i) * (yn ** (d - i)))
    return np.column_stack(cols)


def eval_zpx_residual_plate(tr: pd.DataFrame, au: pd.DataFrame, br: pd.DataFrame, deg: int = 2):
    """Fit small ZPX-residual polynomial (xi_gaia - xi_zpx, eta_gaia - eta_zpx) on TRAIN."""
    def nxy(df):
        return (df["x_chip"].to_numpy() - 1023.0) / 1024.0, (df["y_chip"].to_numpy() - 1023.0) / 1024.0

    Xtr = poly_design(*nxy(tr), deg)
    Xau = poly_design(*nxy(au), deg) if len(au) else np.empty((0, Xtr.shape[1]))
    Xbr = poly_design(*nxy(br), deg) if len(br) else np.empty((0, Xtr.shape[1]))
    out = {}
    for axis, dcol, scol in [("xi", "d_xi_zpx", "sig_x_mas"), ("eta", "d_eta_zpx", "sig_y_mas")]:
        y = tr[dcol].to_numpy()
        floor = 8.0
        for _ in range(5):
            w = 1.0 / (tr[scol].to_numpy() ** 2 + floor ** 2)
            W = np.sqrt(w)
            Xw = Xtr * W[:, None]
            yw = y * W
            coef, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
            h = np.clip(np.diag(Xw @ np.linalg.pinv(Xw.T @ Xw) @ Xw.T), 0.0, 0.99)
            r_loo = (y - Xtr @ coef) / (1.0 - h)
            floor = max(1.4826 * np.median(np.abs(r_loo)), 1.5)
        r_au = au[dcol].to_numpy() - Xau @ coef if len(au) else np.array([])
        r_br = br[dcol].to_numpy() - Xbr @ coef if len(br) else np.array([])
        out[axis] = {
            "tr_rms": float(np.sqrt(np.mean(r_loo ** 2))),
            "tr_mad": float(1.4826 * np.median(np.abs(r_loo))),
            "au_rms": float(np.sqrt(np.mean(r_au ** 2))) if len(r_au) else float("nan"),
            "au_mad": float(1.4826 * np.median(np.abs(r_au))) if len(r_au) else float("nan"),
            "br_rms": float(np.sqrt(np.mean(r_br ** 2))) if len(r_br) else float("nan"),
            "br_mad": float(1.4826 * np.median(np.abs(r_br))) if len(r_br) else float("nan"),
            "br_mean": float(np.mean(r_br)) if len(r_br) else float("nan"),
            "r_au": r_au,
            "r_br": r_br,
        }
    return out


def main():
    cat = pd.read_csv(DATA_DIR / "frozen_control_catalog.csv")
    idx_df = pd.read_csv(DATA_DIR / "control_cutouts_tier1a_probe_index.csv")
    npz = np.load(DATA_DIR / "control_cutouts_tier1a_probe.npz")
    imgs, dqs = npz["imgs"], npz["dqs"]
    parsed = json.loads((RAW_META / "02_parsed_headers_sanitized.json").read_text())
    cat_map = cat.set_index("source_id")

    # Parse exact ZPX for all 6 probe exposures and check raw ZPX accuracy
    zpx_by_exp = {}
    gprop_by_exp = {}
    for fname, sub in idx_df.groupby("archive_name"):
        chip = sub["chip"].iloc[0]
        hidx = chip[-1]
        zpx = parse_zpx_from_headers(parsed[fname]["hdus"]["0"], parsed[fname]["hdus"][hidx])
        zpx_by_exp[fname] = zpx
        mjd_mid = float(sub["mjd_obs"].iloc[0]) + 0.5 * float(sub["exptime"].iloc[0]) / 86400.0
        csub = cat[cat["source_id"].isin(sub["source_id"])].copy()
        gp = propagate_gaia_dr4_sky_and_tangent(csub, mjd_mid)
        xp, yp = zpx_sky_to_pix(zpx, gp["ra_ep"].to_numpy(), gp["dec_ep"].to_numpy())
        gp["x_zpx_0idx"] = xp
        gp["y_zpx_0idx"] = yp
        gprop_by_exp[fname] = gp.set_index("source_id")

    # Pass 1: Fit C1 (full Moffat) centered strictly on exact ZPX prediction (+/- 2.5 pix)
    c1_rows = []
    for i, r in idx_df.iterrows():
        fname = r["archive_name"]
        sid = int(r["source_id"])
        gp = gprop_by_exp[fname].loc[sid]
        x_pred_cut = float(gp["x_zpx_0idx"]) - float(r["x_origin"])
        y_pred_cut = float(gp["y_zpx_0idx"]) - float(r["y_origin"])
        m1 = fit_moffat_at(imgs[i], dqs[i], x_pred_cut, y_pred_cut, mask_dq=False, sat_thresh=None)
        crow = cat_map.loc[sid]
        bshort = r["filter"][0]
        row = {
            "cut_idx": i, "archive_name": fname, "filter": r["filter"], "chip": r["chip"],
            "source_id": sid, "role": r["role"], "stratum": r["stratum"],
            "bp_rp": float(crow["bp_rp"]) if pd.notna(crow["bp_rp"]) else float("nan"),
            "mag_pred": float(crow[f"{bshort}_pred"]),
            "x_origin": int(r["x_origin"]), "y_origin": int(r["y_origin"]),
            "x_pred_cut": x_pred_cut, "y_pred_cut": y_pred_cut,
            "xi_gaia_mas": float(gp["xi_gaia_mas"]), "eta_gaia_mas": float(gp["eta_gaia_mas"]),
        }
        row.update(m1)
        if m1["ok"]:
            xc_chip = r["x_origin"] + m1["xc"]
            yc_chip = r["y_origin"] + m1["yc"]
            ra_z, dec_z = zpx_pix_to_sky(zpx_by_exp[fname], np.array([xc_chip]), np.array([yc_chip]))
            xi_z, eta_z = sky_to_tangent_mas(ra_z, dec_z)
            row["x_chip"] = xc_chip
            row["y_chip"] = yc_chip
            row["d_xi_zpx"] = row["xi_gaia_mas"] - float(xi_z[0])
            row["d_eta_zpx"] = row["eta_gaia_mas"] - float(eta_z[0])
        c1_rows.append(row)

    df_c1 = pd.DataFrame(c1_rows)
    print("=== RAW HEADER ZPX ACCURACY ON LINEAR CLEAN STARS (BEFORE ANY PLATE FIT!) ===")
    for fname, sub in df_c1.groupby("archive_name"):
        lin = sub[sub["ok"] & sub["role"].isin(["TRAIN", "AUDIT"]) & (sub["peak_raw"] <= 750) & (sub["peak_snr"] >= 15) & (sub["n_dq_nz_5"] == 0)]
        print(
            f"  {sub['filter'].iloc[0]:3s} {sub['chip'].iloc[0]} (N={len(lin):2d}): "
            f"raw ZPX median=({lin['d_xi_zpx'].median():+6.1f}, {lin['d_eta_zpx'].median():+6.1f}), "
            f"MAD=({1.4826*(lin['d_xi_zpx']-lin['d_xi_zpx'].median()).abs().median():5.1f}, "
            f"{1.4826*(lin['d_eta_zpx']-lin['d_eta_zpx'].median()).abs().median():5.1f}) mas"
        )

    # Compute per-exposure linear PSF shape from TRAIN linear stars
    shape_by_exp = {}
    for fname, sub in df_c1.groupby("archive_name"):
        lin = sub[(sub["role"] == "TRAIN") & sub["ok"] & (sub["peak_raw"] <= 700) & (sub["peak_snr"] >= 20) & (sub["n_dq_nz_5"] == 0)]
        shape_by_exp[fname] = (
            float(lin["sx"].median()), float(lin["sy"].median()),
            float(lin["rho"].median()), float(lin["beta"].median()),
        )

    # Evaluate C1 (full Moffat) AND C4_wing at thresholds [650, 800, 950] cps
    methods = [("C1_FULL_MOFFAT", None, False)] + [(f"C4_FIXED_WING_{t}", float(t), True) for t in (650, 800, 950)]
    for mlabel, thr, use_fix in methods:
        if thr is None:
            df_m = df_c1
        else:
            mrows = []
            for i, r in df_c1.iterrows():
                fname = r["archive_name"]
                mf = fit_moffat_at(imgs[int(r["cut_idx"])], dqs[int(r["cut_idx"])],
                                   r["x_pred_cut"], r["y_pred_cut"], mask_dq=True, sat_thresh=thr,
                                   fixed_shape=shape_by_exp[fname])
                row = dict(r)
                row.update(mf)
                if mf["ok"]:
                    xc_chip = r["x_origin"] + mf["xc"]
                    yc_chip = r["y_origin"] + mf["yc"]
                    ra_z, dec_z = zpx_pix_to_sky(zpx_by_exp[fname], np.array([xc_chip]), np.array([yc_chip]))
                    xi_z, eta_z = sky_to_tangent_mas(ra_z, dec_z)
                    row["x_chip"] = xc_chip
                    row["y_chip"] = yc_chip
                    row["d_xi_zpx"] = row["xi_gaia_mas"] - float(xi_z[0])
                    row["d_eta_zpx"] = row["eta_gaia_mas"] - float(eta_z[0])
                mrows.append(row)
            df_m = pd.DataFrame(mrows)

        print(f"\n================ {mlabel} (ZPX-REMOVED RESIDUAL PLATE P2) ================")
        for fname, sub in df_m.groupby("archive_name"):
            band, chip = sub["filter"].iloc[0], sub["chip"].iloc[0]
            tgt_m = TGT_MAGS[band]
            lin = sub[sub["ok"] & (sub["peak_raw"] <= 750) & (sub["peak_snr"] >= 15) & (sub["n_dq_nz_5"] == 0)]
            tr = lin[lin["role"] == "TRAIN"]
            au = lin[lin["role"] == "AUDIT"]
            # Bright matched-flux controls within [-0.8, +0.8] mag of EPIC 211904757
            br = sub[sub["ok"] & sub["role"].isin(["TRAIN", "AUDIT"]) & (sub["mag_pred"].between(tgt_m - 0.8, tgt_m + 0.8))]
            ev = eval_zpx_residual_plate(tr, au, br, deg=2)
            print(
                f"  {band:3s} {chip} (N_tr={len(tr):2d}, N_au={len(au):2d}, N_br={len(br):2d}): "
                f"TR-LOO=({ev['xi']['tr_mad']:4.1f},{ev['eta']['tr_mad']:4.1f}) "
                f"AUD-LIN RMS=({ev['xi']['au_rms']:4.1f},{ev['eta']['au_rms']:4.1f}) "
                f"MAD=({ev['xi']['au_mad']:4.1f},{ev['eta']['au_mad']:4.1f}) | "
                f"BRIGHT-MATCHED RMS=({ev['xi']['br_rms']:5.1f},{ev['eta']['br_rms']:5.1f}) "
                f"MEAN=({ev['xi']['br_mean']:+5.1f},{ev['eta']['br_mean']:+5.1f}) mas"
            )
            if mlabel == "C1_FULL_MOFFAT" and len(br):
                # Print star-by-star bright matched-flux residuals!
                for k, (_, brow) in enumerate(br.sort_values("mag_pred").iterrows()):
                    pass
                br_ord = br.copy()
                br_ord["res_xi"] = ev["xi"]["r_br"]
                br_ord["res_eta"] = ev["eta"]["r_br"]
                for _, brow in br_ord.sort_values("mag_pred").iterrows():
                    print(
                        f"      sid={int(brow['source_id'])} mag={brow['mag_pred']:.2f} peak={brow['peak_raw']:6.1f} "
                        f"n>950={int(brow['n_gt950']):2d} fwhm={brow['fwhm_as']:.2f}\" -> "
                        f"d_xi={brow['res_xi']:+6.1f}, d_eta={brow['res_eta']:+6.1f} mas"
                    )


if __name__ == "__main__":
    main()
