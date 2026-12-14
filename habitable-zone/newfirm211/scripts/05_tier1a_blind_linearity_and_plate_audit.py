"""
Step 5 (Tier 1A Blind Probe Audit): Strictly NON-TARGET analysis of the 6 probe
exposures (1 im4 + 1 im3 per band JX, HX, KXs). NEVER opens target_sealed_*.npz!
Measures:
1. Exact DQMASK code meanings and empirical Orion InSb saturation/nonlinearity knee
   (peak_raw_cps, core-vs-wing flux compression, FWHM broadening) across K_pred = 8.7..16.2.
2. Exact Gaia DR4 J2017.5 (MJD 57936.375 TCB) 3D + barycentric parallax propagation.
3. Single-exposure TRAIN-LOO and blind AUDIT astrometric plate error for:
   (a) linear unsaturated stars,
   (b) bright matched-flux stars around EPIC 211904757's brightness (J=12.04, H=11.45, K=11.25),
   using both full-core Moffat and DQ/threshold wing-masked Moffat.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from astropy.time import Time
from astropy.coordinates import get_body_barycentric

DATA_DIR = Path("newfirm211/data")
RAW_META = Path("newfirm211/raw_meta")
RESULTS_DIR = Path("newfirm211/results")
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

TGT_RA_2017_5 = 130.14671082072243
TGT_DEC_2017_5 = 18.796492301973693
TGT_MAGS = {"JX": 12.038, "HX": 11.450, "KXs": 11.249}


def propagate_gaia_dr4_tangent(cat_df: pd.DataFrame, mjd_mid_utc: float) -> pd.DataFrame:
    """Exact 3D + Earth barycentric parallax propagation from Gaia DR4 J2017.5 TCB (MJD 57936.375)
    to mjd_mid_utc, projected into ICRS gnomonic tangent plane centered on EPIC 211904757 (J2017.5)."""
    t_obs = Time(mjd_mid_utc, format="mjd", scale="utc")
    t_ref = Time(2017.5, format="jyear", scale="tcb")  # MJD 57936.375 TCB
    dt_yr = (t_obs.tcb.mjd - t_ref.tcb.mjd) / 365.25

    eb = get_body_barycentric("earth", t_obs)
    b_au = np.array([eb.x.to_value("au"), eb.y.to_value("au"), eb.z.to_value("au")], dtype=float)

    ra0 = np.radians(cat_df["ra"].to_numpy(dtype=float))
    dec0 = np.radians(cat_df["dec"].to_numpy(dtype=float))
    plx = cat_df["parallax"].fillna(0.0).to_numpy(dtype=float)  # mas
    pmra = cat_df["pmra"].fillna(0.0).to_numpy(dtype=float)     # mas/yr
    pmdec = cat_df["pmdec"].fillna(0.0).to_numpy(dtype=float)   # mas/yr
    # RV for perspective acceleration (km/s -> yr^-1 factor: 1.022712165e-6 pc/yr per km/s -> radial pm = rv*plx*1.0227e-6*... mas/yr^2)
    rv = cat_df["rv_used_in_astrometry"].fillna(cat_df["radial_velocity"]).fillna(0.0).to_numpy(dtype=float)

    # Unit basis at each star's J2017.5 position
    r_hat = np.column_stack([np.cos(dec0) * np.cos(ra0), np.cos(dec0) * np.sin(ra0), np.sin(dec0)])
    p_hat = np.column_stack([-np.sin(ra0), np.cos(ra0), np.zeros_like(ra0)])
    q_hat = np.column_stack([-np.sin(dec0) * np.cos(ra0), -np.sin(dec0) * np.sin(ra0), np.cos(dec0)])

    mas_to_rad = math.pi / (180.0 * 3600.0 * 1000.0)
    # Linear space motion + perspective acceleration (ESA Gaia DR3/DR4 eq.)
    # mu_r [rad/yr] = rv [km/s] * plx [mas] * (1.022712165e-6 pc/yr / (1e3 pc)) -> actually A_v = 4.740470463533348 km/s/(au/yr)
    mu_r_yr = (rv / 4.740470463533348) * (plx * 1e-3) / 206264.806247  # yr^-1
    mu_vec = (pmra * mas_to_rad)[:, None] * p_hat + (pmdec * mas_to_rad)[:, None] * q_hat
    # Barycentric direction at t_obs
    u_vec = (
        r_hat * (1.0 + mu_r_yr * dt_yr)[:, None]
        + mu_vec * dt_yr
        - (plx * mas_to_rad)[:, None] * (-b_au[None, :])
    )
    # Wait: check parallax sign! Apparent direction = r_hat + plx*(b_au - (b_au.r_hat)r_hat) -> YES! +plx * b_au!
    # Verify: for RA=130 deg (8.7h) on Mar 9, Earth is at ~(-1, 0, 0)? Let's check exact sign:
    # Star direction from Earth = R_star - b_earth = d*r_hat - b_earth -> unit vec ~ r_hat - (b_earth/d)_perp = r_hat - plx * b_earth_perp!
    # WAIT A SECOND!! CHECK THAT SIGN CAREFULLY!!
    # At vernal equinox (Mar 21), Sun is at RA=0h -> Earth is at RA=12h (x=-1 AU, y=0).
    # For a star at RA=6h (0, +1, 0): Vector from Earth (-1,0,0) to Star (0,d,0) is (+1, d, 0) -> shifts toward RA=0h (NEGATIVE RA)!
    # u_ra at RA=6h is (-sin 90, cos 90, 0) = (-1, 0, 0).
    # Dot(b_au, u_ra) = (-1)*(-1) = +1 -> so -plx * Dot(b_au, u_ra) = -plx (NEGATIVE RA)!!
    # YES!! Vector from Earth to star is (d*r_hat - b_earth), so apparent shift is NEGATIVE b_earth!!
    # Wait: let's double check! For a star at RA=8.7h (130 deg) on Mar 9:
    # Sun is at ~348 deg (11.2h) -> Earth is at ~168 deg (11.2h), which is EAST of 8.7h -> Star seen from Earth is shifted WEST (NEGATIVE RA)!!
    # Let's check: b_au at Mar 9 has RA~168 deg -> (-0.98, +0.21, +0.09). u_ra at 130 deg = (-0.766, -0.643, 0).
    # Dot(b_au, u_ra) = (-0.98)(-0.766) + (0.21)(-0.643) = +0.75 - 0.13 = +0.62 -> -Dot(b_au, u_ra) = -0.62 -> NEGATIVE RA!
    # THANK GOODNESS WE CHECKED THE PARALLAX SIGN FROM FIRST PRINCIPLES!!
    u_vec = (
        r_hat * (1.0 + mu_r_yr * dt_yr)[:, None]
        + mu_vec * dt_yr
        - (plx * mas_to_rad)[:, None] * b_au[None, :]
    )
    u_vec = u_vec / np.linalg.norm(u_vec, axis=1, keepdims=True)

    # Project into gnomonic tangent plane centered on EPIC 211904757 (J2017.5)
    at0 = math.radians(TGT_RA_2017_5)
    dt0 = math.radians(TGT_DEC_2017_5)
    rt0 = np.array([math.cos(dt0) * math.cos(at0), math.cos(dt0) * math.sin(at0), math.sin(dt0)])
    pt0 = np.array([-math.sin(at0), math.cos(at0), 0.0])
    qt0 = np.array([-math.sin(dt0) * math.cos(at0), -math.sin(dt0) * math.sin(at0), math.cos(dt0)])

    denom = u_vec @ rt0
    xi_mas = ((u_vec @ pt0) / denom) / mas_to_rad
    eta_mas = ((u_vec @ qt0) / denom) / mas_to_rad

    # Approximate 2x2 Gaia variance (mas^2) at epoch
    s_ra = np.hypot(cat_df["ra_error"].fillna(1.0).to_numpy(), cat_df["pmra_error"].fillna(1.0).to_numpy() * abs(dt_yr))
    s_dec = np.hypot(cat_df["dec_error"].fillna(1.0).to_numpy(), cat_df["pmdec_error"].fillna(1.0).to_numpy() * abs(dt_yr))

    return pd.DataFrame({
        "source_id": cat_df["source_id"].to_numpy(),
        "xi_gaia_mas": xi_mas,
        "eta_gaia_mas": eta_mas,
        "sig_gaia_xi_mas": s_ra,
        "sig_gaia_eta_mas": s_dec,
    })


def fit_moffat_cutout(img: np.ndarray, dq: np.ndarray, mask_dq: bool = False, sat_thresh: float | None = None,
                      sky_noise: float = 2.5, gain_eff: float = 80.0):
    """Fit elliptical Moffat PSF to 51x51 cutout. Returns dict of centroid, FWHM, flux, peak, DQ stats."""
    ny, nx = img.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    cy0, cx0 = ny // 2, nx // 2

    # Annulus sky estimate (13..22 pix) using clean pixels
    rr0 = np.hypot(xx - cx0, yy - cy0)
    ann = (rr0 >= 13.0) & (rr0 <= 22.0) & (dq == 0) & np.isfinite(img)
    if ann.sum() < 20:
        ann = (rr0 >= 13.0) & (rr0 <= 22.0) & np.isfinite(img)
    sky = float(np.median(img[ann]))
    mad_sky = float(1.4826 * np.median(np.abs(img[ann] - sky)))
    sky_sig = max(mad_sky, sky_noise, 0.5)

    # Initial peak search in 9x9 box around center
    core9 = img[cy0 - 4 : cy0 + 5, cx0 - 4 : cx0 + 5]
    dq9 = dq[cy0 - 4 : cy0 + 5, cx0 - 4 : cx0 + 5]
    py_rel, px_rel = np.unravel_index(np.nanargmax(core9), core9.shape)
    x_init = float(cx0 - 4 + px_rel)
    y_init = float(cy0 - 4 + py_rel)
    peak_raw = float(np.nanmax(core9))
    peak_net = peak_raw - sky

    # Core 5x5 DQ stats centered on peak
    iy0, ix0 = int(round(y_init)), int(round(x_init))
    dq5 = dq[max(0, iy0 - 2) : min(ny, iy0 + 3), max(0, ix0 - 2) : min(nx, ix0 + 3)]
    n_dq_nz_5 = int((dq5 != 0).sum())
    dq_vals_5 = sorted(int(v) for v in np.unique(dq5) if v != 0)
    # Count pixels above 800, 900, 1000 cps
    img5 = img[max(0, iy0 - 2) : min(ny, iy0 + 3), max(0, ix0 - 2) : min(nx, ix0 + 3)]
    n_gt900 = int((img5 > 900.0).sum())
    n_gt1000 = int((img5 > 1000.0).sum())

    # Aperture photometry (core r<=2.5, wing 3.0<=r<=6.0, total r<=6.0)
    rr = np.hypot(xx - x_init, yy - y_init)
    f_core = float(np.nansum((img - sky)[rr <= 2.5]))
    f_wing = float(np.nansum((img - sky)[(rr >= 3.0) & (rr <= 6.0)]))
    f_tot = float(np.nansum((img - sky)[rr <= 6.0]))

    # Fit region: r <= 9 pix
    fit_mask = (rr <= 9.0) & np.isfinite(img)
    if mask_dq:
        fit_mask &= (dq == 0)
    if sat_thresh is not None:
        fit_mask &= (img <= sat_thresh)

    if fit_mask.sum() < 15 or peak_net <= 3.0 * sky_sig:
        return {
            "ok": False, "sky": sky, "sky_sig": sky_sig, "peak_raw": peak_raw, "peak_net": peak_net,
            "n_dq_nz_5": n_dq_nz_5, "dq_vals_5": str(dq_vals_5), "n_gt900": n_gt900, "n_gt1000": n_gt1000,
            "f_core": f_core, "f_wing": f_wing, "f_tot": f_tot,
        }

    xf = xx[fit_mask].astype(float)
    yf = yy[fit_mask].astype(float)
    zf = img[fit_mask].astype(float)
    # Variance: sky_sig^2 + max(z - sky, 0) / gain_eff (where gain_eff = GAIN * EXPTIME = 80 e-/(cps))
    var = sky_sig ** 2 + np.maximum(zf - sky, 0.0) / gain_eff
    inv_sig = 1.0 / np.sqrt(var)

    # Elliptical Moffat: p = [xc, yc, amp, sx, sy, rho, beta, bg]
    p0 = np.array([x_init, y_init, max(peak_net, 10.0), 1.5, 1.5, 0.0, 3.0, sky], dtype=float)
    lb = np.array([x_init - 4.0, y_init - 4.0, 1.0, 0.4, 0.4, -0.8, 1.5, sky - 50.0])
    ub = np.array([x_init + 4.0, y_init + 4.0, max(peak_net * 20.0, 1e6), 6.0, 6.0, 0.8, 10.0, sky + 50.0])

    def res_fn(p):
        xc, yc, amp, sx, sy, rho, beta, bg = p
        dx = xf - xc
        dy = yf - yc
        omr2 = max(1.0 - rho * rho, 0.05)
        u2 = (dx * dx / (sx * sx) + dy * dy / (sy * sy) - 2.0 * rho * dx * dy / (sx * sy)) / omr2
        mod = bg + amp * np.power(1.0 + u2, -beta)
        return (mod - zf) * inv_sig

    sol = least_squares(res_fn, p0, bounds=(lb, ub), method="trf", max_nfev=200)
    xc, yc, amp, sx, sy, rho, beta, bg = sol.x
    # Compute FWHM (geometric mean of semi-axes * 2 * sqrt(2^(1/beta) - 1))
    fwhm_pix = 2.0 * math.sqrt(sx * sy) * math.sqrt(max(2.0 ** (1.0 / beta) - 1.0, 1e-6))
    # Fisher centroid uncertainty from Jacobian
    J = sol.jac
    try:
        cov = np.linalg.inv(J.T @ J)
        red_chi2 = float(np.sum(sol.fun ** 2) / max(len(zf) - 8, 1))
        sig_x = float(math.sqrt(max(cov[0, 0], 1e-12)))
        sig_y = float(math.sqrt(max(cov[1, 1], 1e-12)))
    except np.linalg.LinAlgError:
        red_chi2 = float("nan")
        sig_x, sig_y = 0.5, 0.5

    return {
        "ok": bool(sol.success),
        "xc": float(xc), "yc": float(yc), "amp": float(amp),
        "fwhm_pix": float(fwhm_pix), "fwhm_as": float(fwhm_pix * 0.4),
        "beta": float(beta), "bg": float(bg),
        "sig_x_pix": sig_x, "sig_y_pix": sig_y, "red_chi2": red_chi2,
        "sky": sky, "sky_sig": sky_sig, "peak_raw": peak_raw, "peak_net": peak_net,
        "peak_snr": peak_net / sky_sig,
        "n_dq_nz_5": n_dq_nz_5, "dq_vals_5": str(dq_vals_5),
        "n_gt900": n_gt900, "n_gt1000": n_gt1000,
        "n_fit_pix": int(fit_mask.sum()),
        "f_core": f_core, "f_wing": f_wing, "f_tot": f_tot,
    }


def poly_design(xn: np.ndarray, yn: np.ndarray, deg: int) -> np.ndarray:
    cols = []
    for d in range(deg + 1):
        for i in range(d + 1):
            j = d - i
            cols.append((xn ** i) * (yn ** j))
    return np.column_stack(cols)


def fit_eval_plate(train_df: pd.DataFrame, audit_df: pd.DataFrame, bright_df: pd.DataFrame, deg: int = 3):
    """Fit 2D polynomial plate from chip pixel (x, y) to Gaia tangent-plane (xi, eta) on TRAIN,
    compute exact LOO RMS on TRAIN, blind RMS on AUDIT, and blind RMS on bright matched-flux controls."""
    def norm_xy(df):
        return (df["x_chip"].to_numpy() - 1023.0) / 1024.0, (df["y_chip"].to_numpy() - 1023.0) / 1024.0

    xtr, ytr = norm_xy(train_df)
    Xtr = poly_design(xtr, ytr, deg)
    if len(train_df) <= Xtr.shape[1] + 4:
        return None

    res = {}
    for axis, gcol, scol in [("xi", "xi_gaia_mas", "sig_x_mas"), ("eta", "eta_gaia_mas", "sig_y_mas")]:
        y = train_df[gcol].to_numpy()
        # Iterative WLS with empirical floor
        floor = 10.0
        for _ in range(4):
            w = 1.0 / (train_df[scol].to_numpy() ** 2 + floor ** 2)
            W = np.sqrt(w)
            Xw = Xtr * W[:, None]
            yw = y * W
            coef, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
            H = Xw @ np.linalg.pinv(Xw.T @ Xw) @ Xw.T
            h = np.clip(np.diag(H), 0.0, 0.99)
            r_in = y - Xtr @ coef
            r_loo = r_in / (1.0 - h)
            mad_loo = 1.4826 * np.median(np.abs(r_loo))
            floor = max(mad_loo, 2.0)

        # Evaluate blindly on AUDIT and BRIGHT
        xau, yau = norm_xy(audit_df)
        r_aud = audit_df[gcol].to_numpy() - poly_design(xau, yau, deg) @ coef if len(audit_df) else np.array([])
        xbr, ybr = norm_xy(bright_df)
        r_br = bright_df[gcol].to_numpy() - poly_design(xbr, ybr, deg) @ coef if len(bright_df) else np.array([])

        res[axis] = {
            "coef": coef,
            "train_loo_rms": float(np.sqrt(np.mean(r_loo ** 2))),
            "train_loo_mad": float(1.4826 * np.median(np.abs(r_loo))),
            "audit_rms": float(np.sqrt(np.mean(r_aud ** 2))) if len(r_aud) else float("nan"),
            "audit_mad": float(1.4826 * np.median(np.abs(r_aud))) if len(r_aud) else float("nan"),
            "bright_rms": float(np.sqrt(np.mean(r_br ** 2))) if len(r_br) else float("nan"),
            "bright_mad": float(1.4826 * np.median(np.abs(r_br))) if len(r_br) else float("nan"),
            "r_aud": r_aud,
            "r_br": r_br,
        }
    return res


def main():
    cat = pd.read_csv(DATA_DIR / "frozen_control_catalog.csv")
    idx_df = pd.read_csv(DATA_DIR / "control_cutouts_tier1a_probe_index.csv")
    npz = np.load(DATA_DIR / "control_cutouts_tier1a_probe.npz")
    imgs = npz["imgs"]
    dqs = npz["dqs"]
    receipts = {r["archive_name"]: r for r in json.loads((RAW_META / "cutout_receipts_tier1a_probe.json").read_text())}

    cat_map = cat.set_index("source_id")
    rows_mof = []
    rows_wing = []

    print(f"Analyzing {len(idx_df)} strictly non-target control cutouts across 6 Tier 1A probe exposures...")
    for i, r in idx_df.iterrows():
        rec = receipts[r["archive_name"]]
        chdr = rec["chip_hdr"]
        phdr = rec["primary_hdr"]
        hidx = r["chip"][-1]
        mz = float(chdr.get(f"MAGZERO{hidx}", phdr.get("MAGZERO", 22.0)))
        sky_n = float(chdr.get(f"SKYNOIS{hidx}", phdr.get("SKYNOISE", 2.5)))

        m1 = fit_moffat_cutout(imgs[i], dqs[i], mask_dq=False, sat_thresh=None, sky_noise=sky_n)
        m3 = fit_moffat_cutout(imgs[i], dqs[i], mask_dq=True, sat_thresh=800.0, sky_noise=sky_n)

        sid = int(r["source_id"])
        crow = cat_map.loc[sid]
        band_short = r["filter"][0]  # J, H, K
        m_tot = mz - 2.5 * math.log10(m1["f_tot"]) if m1["f_tot"] > 0 else float("nan")
        m_core = mz - 2.5 * math.log10(m1["f_core"]) if m1["f_core"] > 0 else float("nan")
        m_wing = mz - 2.5 * math.log10(m1["f_wing"]) if m1["f_wing"] > 0 else float("nan")

        base = {
            "archive_name": r["archive_name"],
            "filter": r["filter"],
            "chip": r["chip"],
            "mjd_mid": float(r["mjd_obs"]) + 0.5 * float(r["exptime"]) / 86400.0,
            "source_id": sid,
            "role": r["role"],
            "stratum": r["stratum"],
            "Gmag": float(crow["phot_g_mean_mag"]),
            "bp_rp": float(crow["bp_rp"]) if pd.notna(crow["bp_rp"]) else float("nan"),
            "mag_pred": float(crow[f"{band_short}_pred"]),
            "nn_gaia_as": float(crow["nn_gaia_arcsec"]),
            "ruwe": float(crow["ruwe"]) if pd.notna(crow["ruwe"]) else float("nan"),
            "m_tot": m_tot,
            "m_core": m_core,
            "m_wing": m_wing,
            "core_minus_wing": m_core - m_wing,
            "x_origin": int(r["x_origin"]),
            "y_origin": int(r["y_origin"]),
        }
        r1 = dict(base, **m1)
        if m1["ok"]:
            r1["x_chip"] = r["x_origin"] + m1["xc"]
            r1["y_chip"] = r["y_origin"] + m1["yc"]
            r1["sig_x_mas"] = m1["sig_x_pix"] * 400.0
            r1["sig_y_mas"] = m1["sig_y_pix"] * 400.0
        rows_mof.append(r1)

        r3 = dict(base, **m3)
        if m3["ok"]:
            r3["x_chip"] = r["x_origin"] + m3["xc"]
            r3["y_chip"] = r["y_origin"] + m3["yc"]
            r3["sig_x_mas"] = m3["sig_x_pix"] * 400.0
            r3["sig_y_mas"] = m3["sig_y_pix"] * 400.0
        rows_wing.append(r3)

    df_mof = pd.DataFrame(rows_mof)
    df_wing = pd.DataFrame(rows_wing)
    df_mof.to_csv(RESULTS_DIR / "tier1a_controls_moffat.csv", index=False)
    df_wing.to_csv(RESULTS_DIR / "tier1a_controls_wingmasked.csv", index=False)

    # 1. LINEARITY & SATURATION AUDIT PER EXPOSURE
    print("\n================ LINEARITY & SATURATION AUDIT (STRICTLY NON-TARGET CONTROLS) ================")
    for fname, sub in df_mof.groupby("archive_name"):
        band = sub["filter"].iloc[0]
        chip = sub["chip"].iloc[0]
        tgt_m = TGT_MAGS[band]
        clean = sub[sub["role"].isin(["TRAIN", "AUDIT"]) & sub["ok"]].copy()
        # Faint linear baseline: mag_pred in [13.5, 15.5]
        faint = clean[(clean["m_tot"] >= 13.5) & (clean["m_tot"] <= 15.5) & (clean["n_dq_nz_5"] == 0)]
        fwhm0 = float(faint["fwhm_as"].median())
        cmw0 = float(faint["core_minus_wing"].median())
        print(f"\n--- {fname} ({band} {chip}) | Target {band}={tgt_m:.3f} | Faint linear baseline: FWHM={fwhm0:.3f}\", core-wing={cmw0:+.3f} mag (N={len(faint)}) ---")
        # Show all bright stars (mag_pred <= 13.5) sorted by mag_pred!
        bright = clean[clean["mag_pred"] <= 13.6].sort_values("mag_pred")
        bright_disp = bright[["source_id", "role", "bp_rp", "mag_pred", "m_tot", "peak_raw", "n_dq_nz_5", "dq_vals_5", "fwhm_as", "core_minus_wing"]].copy()
        bright_disp["d_cmw"] = bright_disp["core_minus_wing"] - cmw0
        bright_disp["fwhm_rat"] = bright_disp["fwhm_as"] / fwhm0
        print(bright_disp[["source_id", "role", "bp_rp", "mag_pred", "m_tot", "peak_raw", "n_dq_nz_5", "dq_vals_5", "fwhm_rat", "d_cmw"]].to_string(index=False))

    # 2. SINGLE-EXPOSURE HELD-OUT ASTROMETRIC PLATE AUDIT
    print("\n================ SINGLE-EXPOSURE HELD-OUT ASTROMETRY AUDIT (STRICTLY NON-TARGET) ================")
    for label, df_use in [("FULL_CORE_MOFFAT (C1)", df_mof), ("WING_MASKED_DQ0_LT800 (C3)", df_wing)]:
        print(f"\n*** {label} ***")
        for fname, sub in df_use.groupby("archive_name"):
            band = sub["filter"].iloc[0]
            chip = sub["chip"].iloc[0]
            tgt_m = TGT_MAGS[band]
            mjd_mid = float(sub["mjd_mid"].iloc[0])
            # Exact Gaia DR4 propagation for all stars in this exposure
            csub = cat[cat["source_id"].isin(sub["source_id"])].copy()
            gprop = propagate_gaia_dr4_tangent(csub, mjd_mid)
            m = sub.merge(gprop, on="source_id", how="inner")

            # Linear unsaturated stars: clean, ok, n_dq_nz_5 == 0, peak_raw <= 800, peak_snr >= 25
            lin = m[m["ok"] & (m["n_dq_nz_5"] == 0) & (m["peak_raw"] <= 800.0) & (m["peak_snr"] >= 25.0)]
            tr = lin[lin["role"] == "TRAIN"]
            au = lin[lin["role"] == "AUDIT"]
            # Bright matched-flux controls: clean TRAIN+AUDIT within +/- 1.0 mag of target (NEVER in linear TRAIN!)
            br = m[m["ok"] & m["role"].isin(["TRAIN", "AUDIT"]) & (m["mag_pred"].between(tgt_m - 1.0, tgt_m + 1.0)) & (m["peak_raw"] > 800.0)]

            for deg in (2, 3):
                ev = fit_eval_plate(tr, au, br, deg=deg)
                if ev is None:
                    continue
                print(
                    f"  {band:3s} {chip} P{deg} (N_tr={len(tr):2d}, N_au={len(au):2d}, N_br_sat={len(br):2d}): "
                    f"TR-LOO MAD=({ev['xi']['train_loo_mad']:5.1f},{ev['eta']['train_loo_mad']:5.1f}) "
                    f"AUD-LIN RMS=({ev['xi']['audit_rms']:5.1f},{ev['eta']['audit_rms']:5.1f}) "
                    f"AUD-LIN MAD=({ev['xi']['audit_mad']:5.1f},{ev['eta']['audit_mad']:5.1f}) | "
                    f"BRIGHT-SAT RMS=({ev['xi']['bright_rms']:5.1f},{ev['eta']['bright_rms']:5.1f}) mas"
                )


if __name__ == "__main__":
    main()
