"""
Step 5b (Tier 1A Blind Probe Audit, ZPX-corrected):
Strictly NON-TARGET analysis of all 660 cutouts across the 6 probe exposures.
NEVER opens target_sealed_*.npz!
Fixes the +/-4 pix search box (NEWFIRM ZPX distortion reaches ~10-20 pix from linear CD!)
by using a 2-pass search (+/-20 pix peak detection + linear-fit refinement), then measures:
1. Exact Orion InSb saturation & nonlinearity curve (peak_raw, flat-top/clipping,
   core-vs-wing compression, FWHM broadening, DQMASK codes) across K/H/J = 8.7..16.2.
2. Exact single-exposure TRAIN-LOO and blind AUDIT plate error (P2/P3/P4) for:
   (a) linear unsaturated controls (peak_raw <= 750 cps),
   (b) bright matched-flux controls around EPIC 211904757's J=12.04, H=11.45, K=11.25,
   comparing:
     - C1: free elliptical Moffat (full core),
     - C3_free: wing-masked Moffat (pix <= thr, dq==0),
     - C4_fixed_psf_wing: fixed-shape linear Moffat (shape frozen from faint TRAIN stars)
       fit ONLY to unsaturated linear wing pixels (pix <= thr, dq==0)!
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.ndimage import maximum_filter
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
    # Apparent direction from Earth = r_hat + PM*dt - plx * b_earth_au (verified sign)
    u_vec = (
        r_hat * (1.0 + mu_r_yr * dt_yr)[:, None]
        + mu_vec * dt_yr
        - (plx * mas_to_rad)[:, None] * b_au[None, :]
    )
    u_vec = u_vec / np.linalg.norm(u_vec, axis=1, keepdims=True)

    at0 = math.radians(TGT_RA_2017_5)
    dt0 = math.radians(TGT_DEC_2017_5)
    rt0 = np.array([math.cos(dt0) * math.cos(at0), math.cos(dt0) * math.sin(at0), math.sin(dt0)])
    pt0 = np.array([-math.sin(at0), math.cos(at0), 0.0])
    qt0 = np.array([-math.sin(dt0) * math.cos(at0), -math.sin(dt0) * math.sin(at0), math.cos(dt0)])

    denom = u_vec @ rt0
    xi_mas = ((u_vec @ pt0) / denom) / mas_to_rad
    eta_mas = ((u_vec @ qt0) / denom) / mas_to_rad

    s_ra = np.hypot(cat_df["ra_error"].fillna(1.0).to_numpy(), cat_df["pmra_error"].fillna(1.0).to_numpy() * abs(dt_yr))
    s_dec = np.hypot(cat_df["dec_error"].fillna(1.0).to_numpy(), cat_df["pmdec_error"].fillna(1.0).to_numpy() * abs(dt_yr))
    return pd.DataFrame({
        "source_id": cat_df["source_id"].to_numpy(),
        "xi_gaia_mas": xi_mas,
        "eta_gaia_mas": eta_mas,
        "sig_gaia_xi_mas": s_ra,
        "sig_gaia_eta_mas": s_dec,
    })


def find_star_center(img: np.ndarray, dq: np.ndarray, search_r: int = 18):
    """Find star peak within +/- search_r of cutout center (handles up to ~18 pix ZPX distortion)."""
    ny, nx = img.shape
    cy0, cx0 = ny // 2, nx // 2
    # Sky from outer border (margin <= 5 pix from cutout edge)
    border = np.zeros((ny, nx), dtype=bool)
    border[:5, :] = True; border[-5:, :] = True; border[:, :5] = True; border[:, -5:] = True
    bvals = img[border & (dq == 0) & np.isfinite(img)]
    if len(bvals) < 30:
        bvals = img[border & np.isfinite(img)]
    sky = float(np.median(bvals))
    sky_sig = max(float(1.4826 * np.median(np.abs(bvals - sky))), 0.5)

    # Smooth 3x3 box sum to avoid hot single pixels
    y1, y2 = max(3, cy0 - search_r), min(ny - 3, cy0 + search_r + 1)
    x1, x2 = max(3, cx0 - search_r), min(nx - 3, cx0 + search_r + 1)
    from scipy.ndimage import uniform_filter
    sm = uniform_filter(np.nan_to_num(img - sky, nan=0.0), size=3)
    sub = sm[y1:y2, x1:x2]
    py, px = np.unravel_index(np.argmax(sub), sub.shape)
    yc = float(y1 + py)
    xc = float(x1 + px)
    # Refine to local raw peak in 5x5 around (xc, yc)
    iy, ix = int(yc), int(xc)
    loc = img[max(0, iy - 2) : min(ny, iy + 3), max(0, ix - 2) : min(nx, ix + 3)]
    ly, lx = np.unravel_index(np.nanargmax(loc), loc.shape)
    xc = float(max(0, ix - 2) + lx)
    yc = float(max(0, iy - 2) + ly)
    return xc, yc, sky, sky_sig


def fit_moffat(img: np.ndarray, dq: np.ndarray, x_init: float, y_init: float, sky_init: float, sky_sig: float,
               mask_dq: bool = False, sat_thresh: float | None = None, fixed_shape: tuple | None = None,
               gain_eff: float = 80.0):
    ny, nx = img.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    rr = np.hypot(xx - x_init, yy - y_init)

    # Local sky in annulus 10..16 pix around star
    ann = (rr >= 10.0) & (rr <= 16.0) & (dq == 0) & np.isfinite(img)
    if ann.sum() >= 25:
        sky = float(np.median(img[ann]))
        sky_sig = max(float(1.4826 * np.median(np.abs(img[ann] - sky))), 0.5)
    else:
        sky = sky_init

    iy0, ix0 = int(round(y_init)), int(round(x_init))
    loc5 = img[max(0, iy0 - 2) : min(ny, iy0 + 3), max(0, ix0 - 2) : min(nx, ix0 + 3)]
    dq5 = dq[max(0, iy0 - 2) : min(ny, iy0 + 3), max(0, ix0 - 2) : min(nx, ix0 + 3)]
    peak_raw = float(np.nanmax(loc5))
    peak_net = peak_raw - sky
    n_dq_nz_5 = int((dq5 != 0).sum())
    dq_vals_5 = sorted(int(v) for v in np.unique(dq5) if v != 0)
    n_gt800 = int((loc5 > 800.0).sum())
    n_gt950 = int((loc5 > 950.0).sum())

    # Aperture photometry (core r<=2.5, wing 3.0<=r<=6.0, total r<=6.0)
    f_core = float(np.nansum((img - sky)[rr <= 2.5]))
    f_wing = float(np.nansum((img - sky)[(rr >= 3.0) & (rr <= 6.0)]))
    f_tot = float(np.nansum((img - sky)[rr <= 6.0]))

    fit_mask = (rr <= 9.0) & np.isfinite(img)
    if mask_dq:
        fit_mask &= (dq == 0)
    if sat_thresh is not None:
        fit_mask &= (img <= sat_thresh)

    if fit_mask.sum() < 15 or peak_net <= 4.0 * sky_sig:
        return {"ok": False, "peak_raw": peak_raw, "peak_net": peak_net, "sky": sky, "sky_sig": sky_sig,
                "n_dq_nz_5": n_dq_nz_5, "dq_vals_5": str(dq_vals_5), "n_gt800": n_gt800, "n_gt950": n_gt950,
                "f_core": f_core, "f_wing": f_wing, "f_tot": f_tot, "n_fit_pix": int(fit_mask.sum())}

    xf = xx[fit_mask].astype(float)
    yf = yy[fit_mask].astype(float)
    zf = img[fit_mask].astype(float)
    var = sky_sig ** 2 + np.maximum(zf - sky, 0.0) / gain_eff
    inv_sig = 1.0 / np.sqrt(var)

    if fixed_shape is None:
        p0 = np.array([x_init, y_init, max(peak_net, 10.0), 1.5, 1.5, 0.0, 3.0, sky], dtype=float)
        lb = np.array([x_init - 4.0, y_init - 4.0, 1.0, 0.5, 0.5, -0.7, 1.5, sky - 50.0])
        ub = np.array([x_init + 4.0, y_init + 4.0, max(peak_net * 50.0, 1e6), 5.0, 5.0, 0.7, 10.0, sky + 50.0])

        def res_fn(p):
            xc, yc, amp, sx, sy, rho, beta, bg = p
            dx, dy = xf - xc, yf - yc
            omr2 = max(1.0 - rho * rho, 0.05)
            u2 = (dx * dx / (sx * sx) + dy * dy / (sy * sy) - 2.0 * rho * dx * dy / (sx * sy)) / omr2
            return (bg + amp * np.power(1.0 + u2, -beta) - zf) * inv_sig

        sol = least_squares(res_fn, p0, bounds=(lb, ub), method="trf", max_nfev=250)
        xc, yc, amp, sx, sy, rho, beta, bg = sol.x
        npar = 8
    else:
        sx, sy, rho, beta = fixed_shape
        p0 = np.array([x_init, y_init, max(peak_net * 2.0, 10.0), sky], dtype=float)
        lb = np.array([x_init - 4.0, y_init - 4.0, 1.0, sky - 50.0])
        ub = np.array([x_init + 4.0, y_init + 4.0, 1e7, sky + 50.0])

        def res_fn(p):
            xc, yc, amp, bg = p
            dx, dy = xf - xc, yf - yc
            omr2 = max(1.0 - rho * rho, 0.05)
            u2 = (dx * dx / (sx * sx) + dy * dy / (sy * sy) - 2.0 * rho * dx * dy / (sx * sy)) / omr2
            return (bg + amp * np.power(1.0 + u2, -beta) - zf) * inv_sig

        sol = least_squares(res_fn, p0, bounds=(lb, ub), method="trf", max_nfev=250)
        xc, yc, amp, bg = sol.x
        npar = 4

    fwhm_pix = 2.0 * math.sqrt(sx * sy) * math.sqrt(max(2.0 ** (1.0 / beta) - 1.0, 1e-6))
    J = sol.jac
    try:
        cov = np.linalg.inv(J.T @ J)
        red_chi2 = float(np.sum(sol.fun ** 2) / max(len(zf) - npar, 1))
        sig_x = float(math.sqrt(max(cov[0, 0], 1e-12)))
        sig_y = float(math.sqrt(max(cov[1, 1], 1e-12)))
    except np.linalg.LinAlgError:
        red_chi2, sig_x, sig_y = float("nan"), 0.5, 0.5

    return {
        "ok": bool(sol.success),
        "xc": float(xc), "yc": float(yc), "amp": float(amp),
        "sx": float(sx), "sy": float(sy), "rho": float(rho), "beta": float(beta), "bg": float(bg),
        "fwhm_pix": float(fwhm_pix), "fwhm_as": float(fwhm_pix * 0.4),
        "sig_x_pix": sig_x, "sig_y_pix": sig_y, "red_chi2": red_chi2,
        "sky": sky, "sky_sig": sky_sig, "peak_raw": peak_raw, "peak_net": peak_net,
        "peak_snr": peak_net / sky_sig,
        "n_dq_nz_5": n_dq_nz_5, "dq_vals_5": str(dq_vals_5),
        "n_gt800": n_gt800, "n_gt950": n_gt950,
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
    def norm_xy(df):
        return (df["x_chip"].to_numpy() - 1023.0) / 1024.0, (df["y_chip"].to_numpy() - 1023.0) / 1024.0

    xtr, ytr = norm_xy(train_df)
    Xtr = poly_design(xtr, ytr, deg)
    if len(train_df) <= Xtr.shape[1] + 3:
        return None

    res = {}
    for axis, gcol, scol in [("xi", "xi_gaia_mas", "sig_x_mas"), ("eta", "eta_gaia_mas", "sig_y_mas")]:
        y = train_df[gcol].to_numpy()
        floor = 8.0
        for _ in range(5):
            w = 1.0 / (train_df[scol].to_numpy() ** 2 + floor ** 2)
            W = np.sqrt(w)
            Xw = Xtr * W[:, None]
            yw = y * W
            coef, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
            H = Xw @ np.linalg.pinv(Xw.T @ Xw) @ Xw.T
            h = np.clip(np.diag(H), 0.0, 0.99)
            r_loo = (y - Xtr @ coef) / (1.0 - h)
            floor = max(1.4826 * np.median(np.abs(r_loo)), 1.5)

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

    # Pass 1: find star centers (+/-18 pix) and fit free Moffat (C1)
    c1_rows = []
    centers = []
    for i, r in idx_df.iterrows():
        rec = receipts[r["archive_name"]]
        chdr = rec["chip_hdr"]
        phdr = rec["primary_hdr"]
        hidx = r["chip"][-1]
        mz = float(chdr.get(f"MAGZERO{hidx}", phdr.get("MAGZERO", 22.0)))
        xc0, yc0, sky0, skysig0 = find_star_center(imgs[i], dqs[i], search_r=18)
        centers.append((xc0, yc0, sky0, skysig0, mz))
        m1 = fit_moffat(imgs[i], dqs[i], xc0, yc0, sky0, skysig0, mask_dq=False, sat_thresh=None)
        sid = int(r["source_id"])
        crow = cat_map.loc[sid]
        bshort = r["filter"][0]
        m_tot = mz - 2.5 * math.log10(m1["f_tot"]) if m1["f_tot"] > 0 else float("nan")
        m_core = mz - 2.5 * math.log10(m1["f_core"]) if m1["f_core"] > 0 else float("nan")
        m_wing = mz - 2.5 * math.log10(m1["f_wing"]) if m1["f_wing"] > 0 else float("nan")
        row = {
            "cut_idx": i,
            "archive_name": r["archive_name"], "filter": r["filter"], "chip": r["chip"],
            "mjd_mid": float(r["mjd_obs"]) + 0.5 * float(r["exptime"]) / 86400.0,
            "source_id": sid, "role": r["role"], "stratum": r["stratum"],
            "Gmag": float(crow["phot_g_mean_mag"]),
            "bp_rp": float(crow["bp_rp"]) if pd.notna(crow["bp_rp"]) else float("nan"),
            "mag_pred": float(crow[f"{bshort}_pred"]),
            "nn_gaia_as": float(crow["nn_gaia_arcsec"]),
            "ruwe": float(crow["ruwe"]) if pd.notna(crow["ruwe"]) else float("nan"),
            "m_tot": m_tot, "m_core": m_core, "m_wing": m_wing, "core_minus_wing": m_core - m_wing,
            "dx_from_lin_cd": xc0 - 25.0, "dy_from_lin_cd": yc0 - 25.0,
            "x_origin": int(r["x_origin"]), "y_origin": int(r["y_origin"]),
        }
        row.update(m1)
        if m1["ok"]:
            row["x_chip"] = r["x_origin"] + m1["xc"]
            row["y_chip"] = r["y_origin"] + m1["yc"]
            row["sig_x_mas"] = m1["sig_x_pix"] * 400.0
            row["sig_y_mas"] = m1["sig_y_pix"] * 400.0
        c1_rows.append(row)

    df_c1 = pd.DataFrame(c1_rows)
    print(f"ZPX shift |dx|, |dy| from linear CD across 660 cutouts: median=({df_c1['dx_from_lin_cd'].abs().median():.1f}, {df_c1['dy_from_lin_cd'].abs().median():.1f}) pix, max=({df_c1['dx_from_lin_cd'].abs().max():.1f}, {df_c1['dy_from_lin_cd'].abs().max():.1f}) pix")

    # Compute per-exposure median linear Moffat shape from TRAIN linear stars (peak_raw in [100, 700])
    shape_by_exp = {}
    for fname, sub in df_c1.groupby("archive_name"):
        lin_tr = sub[(sub["role"] == "TRAIN") & sub["ok"] & (sub["n_dq_nz_5"] == 0) & (sub["peak_net"] >= 40.0) & (sub["peak_raw"] <= 700.0)]
        shape_by_exp[fname] = (
            float(lin_tr["sx"].median()), float(lin_tr["sy"].median()),
            float(lin_tr["rho"].median()), float(lin_tr["beta"].median()),
        )

    # Pass 2: Fixed-shape linear wing-masked Moffat (C4, pix <= 700 cps, dq == 0)
    c4_rows = []
    for i, r in idx_df.iterrows():
        xc0, yc0, sky0, skysig0, mz = centers[i]
        m4 = fit_moffat(imgs[i], dqs[i], xc0, yc0, sky0, skysig0, mask_dq=True, sat_thresh=700.0,
                        fixed_shape=shape_by_exp[r["archive_name"]])
        base = {k: df_c1.iloc[i][k] for k in ["cut_idx","archive_name","filter","chip","mjd_mid","source_id","role","stratum","Gmag","bp_rp","mag_pred","nn_gaia_as","ruwe","m_tot","m_core","m_wing","core_minus_wing","x_origin","y_origin"]}
        base.update(m4)
        if m4["ok"]:
            base["x_chip"] = r["x_origin"] + m4["xc"]
            base["y_chip"] = r["y_origin"] + m4["yc"]
            base["sig_x_mas"] = m4["sig_x_pix"] * 400.0
            base["sig_y_mas"] = m4["sig_y_pix"] * 400.0
        c4_rows.append(base)
    df_c4 = pd.DataFrame(c4_rows)

    df_c1.to_csv(RESULTS_DIR / "tier1a_zpx_c1_moffat.csv", index=False)
    df_c4.to_csv(RESULTS_DIR / "tier1a_zpx_c4_wing700.csv", index=False)

    # 1. LINEARITY CURVE SUMMARY
    print("\n================ ZPX-CORRECTED LINEARITY & SATURATION CURVE (NON-TARGET CONTROLS) ================")
    for fname, sub in df_c1.groupby("archive_name"):
        band, chip = sub["filter"].iloc[0], sub["chip"].iloc[0]
        tgt_m = TGT_MAGS[band]
        clean = sub[sub["role"].isin(["TRAIN", "AUDIT"]) & sub["ok"] & (sub["peak_snr"] >= 15)].copy()
        faint = clean[(clean["peak_raw"] <= 650.0) & (clean["peak_net"] >= 40.0) & (clean["n_dq_nz_5"] == 0)]
        fwhm0 = float(faint["fwhm_as"].median())
        cmw0 = float(faint["core_minus_wing"].median())
        print(f"\n--- {fname} ({band} {chip}) | Target {band}={tgt_m:.3f} | Faint linear (N={len(faint)}): FWHM={fwhm0:.3f}\", core-wing={cmw0:+.3f} ---")
        br = clean[clean["mag_pred"] <= 13.8].sort_values("mag_pred").copy()
        br["d_cmw"] = br["core_minus_wing"] - cmw0
        br["fwhm_rat"] = br["fwhm_as"] / fwhm0
        print(br[["source_id","role","bp_rp","mag_pred","m_tot","peak_raw","n_gt800","n_gt950","n_dq_nz_5","fwhm_rat","d_cmw"]].to_string(index=False))

    # 2. SINGLE-EXPOSURE HELD-OUT ASTROMETRY AUDIT
    print("\n================ SINGLE-EXPOSURE HELD-OUT ASTROMETRY AUDIT (ZPX-CORRECTED, NON-TARGET) ================")
    for label, df_use in [("C1_FREE_MOFFAT (Full Core)", df_c1), ("C4_FIXED_PSF_WING (pix<=700, DQ=0)", df_c4)]:
        print(f"\n*** {label} ***")
        for fname, sub in df_use.groupby("archive_name"):
            band, chip = sub["filter"].iloc[0], sub["chip"].iloc[0]
            tgt_m = TGT_MAGS[band]
            mjd_mid = float(sub["mjd_mid"].iloc[0])
            csub = cat[cat["source_id"].isin(sub["source_id"])].copy()
            gprop = propagate_gaia_dr4_tangent(csub, mjd_mid)
            m = sub.merge(gprop, on="source_id", how="inner")

            # Linear stars: peak_raw <= 750 cps, peak_snr >= 15, n_dq_nz_5 == 0
            lin = m[m["ok"] & (m["n_dq_nz_5"] == 0) & (m["peak_raw"] <= 750.0) & (m["peak_snr"] >= 15.0)]
            tr = lin[lin["role"] == "TRAIN"]
            au = lin[lin["role"] == "AUDIT"]
            # Bright matched-flux controls: clean TRAIN+AUDIT within [-1.0, +0.9] mag of target
            br = m[m["ok"] & m["role"].isin(["TRAIN", "AUDIT"]) & (m["mag_pred"].between(tgt_m - 1.0, tgt_m + 0.9)) & (m["peak_raw"] > 750.0)]

            for deg in (2, 3, 4):
                ev = fit_eval_plate(tr, au, br, deg=deg)
                if ev is None:
                    continue
                print(
                    f"  {band:3s} {chip} P{deg} (N_tr={len(tr):2d}, N_au={len(au):2d}, N_br={len(br):2d}): "
                    f"TR-LOO MAD=({ev['xi']['train_loo_mad']:5.1f},{ev['eta']['train_loo_mad']:5.1f}) "
                    f"AUD-LIN RMS=({ev['xi']['audit_rms']:5.1f},{ev['eta']['audit_rms']:5.1f}) "
                    f"AUD-LIN MAD=({ev['xi']['audit_mad']:5.1f},{ev['eta']['audit_mad']:5.1f}) | "
                    f"BRIGHT-SAT RMS=({ev['xi']['bright_rms']:5.1f},{ev['eta']['bright_rms']:5.1f}) "
                    f"MAD=({ev['xi']['bright_mad']:5.1f},{ev['eta']['bright_mad']:5.1f}) mas"
                )


if __name__ == "__main__":
    main()
