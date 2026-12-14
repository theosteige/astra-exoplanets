"""
Step 5e (Strictly Non-Target Diagnostic): Test whether building an EMPIRICAL ASYMMETRIC
2D ePSF from unsaturated TRAIN linear stars (capturing the real +100..215 mas +Y coma flare)
and fitting it strictly to unsaturated linear wing pixels (pix <= thr, dq==0) eliminates the
-20 to -93 mas bright-star d_eta bias on NEWFIRM im3 & im4!
Tests both:
- Constant empirical 2x-oversampled ePSF (E1)
- Spatially linear empirical ePSF P(u,v) = P0(u,v) + X*Px(u,v) + Y*Py(u,v) (E2)
across wing thresholds thr in [500, 650, 800] cps, evaluated BLINDLY on:
  - AUDIT linear controls
  - BRIGHT matched-flux saturated controls (J~12.0, H~11.45, K~11.25).
NEVER opens target_sealed_*.npz!
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib
m5c = importlib.import_module("05c_exact_zpx_and_bright_astrom_test")

DATA_DIR = Path("newfirm211/data")
RAW_META = Path("newfirm211/raw_meta")
RESULTS_DIR = Path("newfirm211/results")
TGT_MAGS = {"JX": 12.038, "HX": 11.450, "KXs": 11.249}


def build_epsf_2x(imgs: np.ndarray, dqs: np.ndarray, df_tr: pd.DataFrame, half_r: int = 10, ovs: int = 2):
    """Build 2x-oversampled empirical asymmetric 2D ePSF from unsaturated TRAIN stars
    by spline-shifting each normalized clean star to a common center and taking sigma-clipped median.
    Also fits linear spatial derivatives (Px, Py) if enough stars."""
    size = 2 * half_r * ovs + 1
    c_ov = half_r * ovs
    grid = (np.arange(size) - c_ov) / float(ovs)
    gx, gy = np.meshgrid(grid, grid)

    stamps = []
    xs_n = []
    ys_n = []
    for _, r in df_tr.iterrows():
        im = imgs[int(r["cut_idx"])].astype(float) - float(r["sky"])
        dq = dqs[int(r["cut_idx"])]
        xc, yc = float(r["xc"]), float(r["yc"])
        # Sample on oversampled grid centered at (xc, yc)
        coords = np.array([gy + yc, gx + xc])
        sh = map_coordinates(im, coords, order=3, mode="nearest")
        # Normalize by flux inside r <= 5 pix
        rr = np.hypot(gx, gy)
        norm = float(np.sum(sh[rr <= 5.0])) / (ovs * ovs)
        if not math.isfinite(norm) or norm <= 0:
            continue
        sh_n = sh / norm
        # Reject stars with bad pixels in r <= 6
        ny, nx = dq.shape
        yy, xx = np.mgrid[0:ny, 0:nx]
        if (dq[np.hypot(xx - xc, yy - yc) <= 6.0] != 0).any():
            continue
        stamps.append(sh_n)
        xs_n.append((float(r["x_chip"]) - 1023.0) / 1024.0)
        ys_n.append((float(r["y_chip"]) - 1023.0) / 1024.0)

    stack = np.asarray(stamps, dtype=float)  # (N, size, size)
    p0 = np.median(stack, axis=0)
    # Re-center p0 peak/core so its unweighted Moffat centroid is at (c_ov, c_ov)?
    # Even better: keep exact TRAIN Moffat centroid convention so linear stars have 0 shift!
    # Also compute linear spatial model per pixel via robust Huber/OLS if N >= 12
    px = np.zeros_like(p0)
    py = np.zeros_like(p0)
    if len(stamps) >= 12:
        X = np.column_stack([np.ones(len(stamps)), np.array(xs_n), np.array(ys_n)])
        # Clip outliers > 3 MAD per pixel before OLS
        med = p0[None, :, :]
        mad = np.maximum(1.4826 * np.median(np.abs(stack - med), axis=0), 1e-6)
        clip_stack = np.clip(stack, p0 - 3.5 * mad, p0 + 3.5 * mad)
        # Solve (3, N) @ (N, size*size)
        pinv = np.linalg.pinv(X)
        coefs = pinv @ clip_stack.reshape(len(stamps), -1)
        p0_s = coefs[0].reshape(size, size)
        px = coefs[1].reshape(size, size)
        py = coefs[2].reshape(size, size)
        return {"p0_med": p0, "p0_lin": p0_s, "px": px, "py": py, "half_r": half_r, "ovs": ovs, "n_stars": len(stamps)}
    return {"p0_med": p0, "p0_lin": p0, "px": px, "py": py, "half_r": half_r, "ovs": ovs, "n_stars": len(stamps)}


def fit_epsf_wing(img: np.ndarray, dq: np.ndarray, x_pred: float, y_pred: float,
                  x_chip_approx: float, y_chip_approx: float,
                  epsf: dict, sat_thresh: float | None = 750.0, spatial: bool = True,
                  r_max: float = 8.0, gain_eff: float = 80.0):
    ny, nx = img.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    if x_pred < 6 or x_pred > nx - 7 or y_pred < 6 or y_pred > ny - 7:
        return {"ok": False}

    rr0 = np.hypot(xx - x_pred, yy - y_pred)
    ann = (rr0 >= 10.0) & (rr0 <= 15.0) & (dq == 0) & np.isfinite(img)
    if ann.sum() < 20:
        ann = (rr0 >= 10.0) & (rr0 <= 15.0) & np.isfinite(img)
    sky = float(np.median(img[ann]))
    sky_sig = max(float(1.4826 * np.median(np.abs(img[ann] - sky))), 0.5)

    ix0, iy0 = int(round(x_pred)), int(round(y_pred))
    loc5 = img[iy0 - 2 : iy0 + 3, ix0 - 2 : ix0 + 3]
    dq5 = dq[iy0 - 2 : iy0 + 3, ix0 - 2 : ix0 + 3]
    peak_raw = float(np.nanmax(loc5))
    peak_net = peak_raw - sky
    n_dq_nz_5 = int((dq5 != 0).sum())

    fit_mask = (rr0 <= r_max) & np.isfinite(img) & (dq == 0)
    if sat_thresh is not None:
        fit_mask &= (img <= sat_thresh)
    if fit_mask.sum() < 15 or peak_net <= 5.0 * sky_sig:
        return {"ok": False, "peak_raw": peak_raw, "peak_net": peak_net, "n_dq_nz_5": n_dq_nz_5}

    xf, yf, zf = xx[fit_mask].astype(float), yy[fit_mask].astype(float), img[fit_mask].astype(float)
    var = sky_sig ** 2 + np.maximum(zf - sky, 0.0) / gain_eff
    inv_sig = 1.0 / np.sqrt(var)

    ovs = epsf["ovs"]
    c_ov = epsf["half_r"] * ovs
    if spatial:
        xn = (x_chip_approx - 1023.0) / 1024.0
        yn = (y_chip_approx - 1023.0) / 1024.0
        tmpl = epsf["p0_lin"] + xn * epsf["px"] + yn * epsf["py"]
    else:
        tmpl = epsf["p0_med"]

    # Initial flux guess from wing sum
    f_init = max(float(np.sum(np.maximum(zf - sky, 0.0))) * 2.0, 100.0)
    p0 = np.array([x_pred, y_pred, f_init, sky], dtype=float)
    lb = np.array([x_pred - 2.5, y_pred - 2.5, 1.0, sky - 50.0])
    ub = np.array([x_pred + 2.5, y_pred + 2.5, 1e8, sky + 50.0])

    def res_fn(p):
        xc, yc, flux, bg = p
        u = (xf - xc) * ovs + c_ov
        v = (yf - yc) * ovs + c_ov
        vals = map_coordinates(tmpl, [v, u], order=3, mode="constant", cval=0.0)
        return (bg + flux * vals - zf) * inv_sig

    sol = least_squares(res_fn, p0, bounds=(lb, ub), method="trf", max_nfev=150)
    xc, yc, flux, bg = sol.x
    try:
        cov = np.linalg.inv(sol.jac.T @ sol.jac)
        sig_x = float(math.sqrt(max(cov[0, 0], 1e-12)))
        sig_y = float(math.sqrt(max(cov[1, 1], 1e-12)))
        red_chi2 = float(np.sum(sol.fun ** 2) / max(len(zf) - 4, 1))
    except np.linalg.LinAlgError:
        sig_x, sig_y, red_chi2 = 0.5, 0.5, float("nan")

    return {
        "ok": bool(sol.success), "xc": float(xc), "yc": float(yc), "flux": float(flux), "bg": float(bg),
        "sig_x_mas": sig_x * 400.0, "sig_y_mas": sig_y * 400.0, "red_chi2": red_chi2,
        "peak_raw": peak_raw, "peak_net": peak_net, "peak_snr": peak_net / sky_sig,
        "n_dq_nz_5": n_dq_nz_5, "n_fit_pix": int(fit_mask.sum()),
    }


def main():
    cat = pd.read_csv(DATA_DIR / "frozen_control_catalog.csv")
    idx_df = pd.read_csv(DATA_DIR / "control_cutouts_tier1a_probe_index.csv")
    npz = np.load(DATA_DIR / "control_cutouts_tier1a_probe.npz")
    imgs, dqs = npz["imgs"], npz["dqs"]
    parsed = json.loads((RAW_META / "02_parsed_headers_sanitized.json").read_text())
    cat_map = cat.set_index("source_id")

    # Precompute ZPX & initial linear Moffat centers on TRAIN stars to build the asymmetric ePSF
    zpx_by_exp = {}
    gprop_by_exp = {}
    c1_rows = []
    for fname, sub in idx_df.groupby("archive_name"):
        chip, band = sub["chip"].iloc[0], sub["filter"].iloc[0]
        zpx = m5c.parse_zpx_from_headers(parsed[fname]["hdus"]["0"], parsed[fname]["hdus"][chip[-1]])
        zpx_by_exp[fname] = zpx
        mjd_mid = float(sub["mjd_obs"].iloc[0]) + 0.5 * float(sub["exptime"].iloc[0]) / 86400.0
        csub = cat[cat["source_id"].isin(sub["source_id"])].copy()
        gp = m5c.propagate_gaia_dr4_sky_and_tangent(csub, mjd_mid)
        xp, yp = m5c.zpx_sky_to_pix(zpx, gp["ra_ep"].to_numpy(), gp["dec_ep"].to_numpy())
        gp["x_zpx_0idx"], gp["y_zpx_0idx"] = xp, yp
        gmap = gp.set_index("source_id")
        gprop_by_exp[fname] = gmap

        for i, r in sub.iterrows():
            sid = int(r["source_id"])
            g = gmap.loc[sid]
            xpc = float(g["x_zpx_0idx"]) - float(r["x_origin"])
            ypc = float(g["y_zpx_0idx"]) - float(r["y_origin"])
            m1 = m5c.fit_moffat_at(imgs[i], dqs[i], xpc, ypc, mask_dq=False, sat_thresh=None)
            crow = cat_map.loc[sid]
            row = {
                "cut_idx": i, "archive_name": fname, "filter": band, "chip": chip,
                "source_id": sid, "role": r["role"],
                "mag_pred": float(crow[f"{band[0]}_pred"]),
                "bp_rp": float(crow["bp_rp"]) if pd.notna(crow["bp_rp"]) else np.nan,
                "x_origin": int(r["x_origin"]), "y_origin": int(r["y_origin"]),
                "x_pred_cut": xpc, "y_pred_cut": ypc,
                "x_zpx_0idx": float(g["x_zpx_0idx"]), "y_zpx_0idx": float(g["y_zpx_0idx"]),
                "xi_gaia_mas": float(g["xi_gaia_mas"]), "eta_gaia_mas": float(g["eta_gaia_mas"]),
            }
            row.update(m1)
            if m1["ok"]:
                row["x_chip"] = r["x_origin"] + m1["xc"]
                row["y_chip"] = r["y_origin"] + m1["yc"]
            c1_rows.append(row)
    df_c1 = pd.DataFrame(c1_rows)

    # Build empirical asymmetric 2x ePSF strictly from TRAIN linear unsaturated stars (peak_raw <= 700, peak_snr >= 20)
    epsf_by_exp = {}
    for fname, sub in df_c1.groupby("archive_name"):
        tr_lin = sub[(sub["role"] == "TRAIN") & sub["ok"] & (sub["peak_raw"] <= 700.0) & (sub["peak_snr"] >= 20.0) & (sub["n_dq_nz_5"] == 0)]
        epsf_by_exp[fname] = build_epsf_2x(imgs, dqs, tr_lin, half_r=10, ovs=2)
        print(f"Built empirical asymmetric 2x ePSF for {sub['filter'].iloc[0]:3s} {sub['chip'].iloc[0]}: N_train_psf={epsf_by_exp[fname]['n_stars']}")

    # Evaluate E1 (const ePSF) & E2 (spatial linear ePSF) at thresholds [650, 800] cps
    for label, spatial, thr in [
        ("E1_CONST_EPSF_WING_650", False, 650.0),
        ("E2_SPATIAL_EPSF_WING_650", True, 650.0),
        ("E2_SPATIAL_EPSF_WING_800", True, 800.0),
        ("E2_SPATIAL_EPSF_WING_500", True, 500.0),
    ]:
        print(f"\n================ {label} (ZPX-REMOVED PLATE P2) ================")
        for fname, sub in df_c1.groupby("archive_name"):
            band, chip = sub["filter"].iloc[0], sub["chip"].iloc[0]
            tgt_m = TGT_MAGS[band]
            epsf = epsf_by_exp[fname]
            zpx = zpx_by_exp[fname]
            erows = []
            for _, r in sub.iterrows():
                mf = fit_epsf_wing(
                    imgs[int(r["cut_idx"])], dqs[int(r["cut_idx"])],
                    r["x_pred_cut"], r["y_pred_cut"], r["x_zpx_0idx"], r["y_zpx_0idx"],
                    epsf, sat_thresh=thr, spatial=spatial, r_max=8.0,
                )
                row = dict(r)
                row.update(mf)
                if mf["ok"]:
                    xc_chip = r["x_origin"] + mf["xc"]
                    yc_chip = r["y_origin"] + mf["yc"]
                    ra_z, dec_z = m5c.zpx_pix_to_sky(zpx, np.array([xc_chip]), np.array([yc_chip]))
                    xi_z, eta_z = m5c.sky_to_tangent_mas(ra_z, dec_z)
                    row["x_chip"], row["y_chip"] = xc_chip, yc_chip
                    row["d_xi_zpx"] = row["xi_gaia_mas"] - float(xi_z[0])
                    row["d_eta_zpx"] = row["eta_gaia_mas"] - float(eta_z[0])
                erows.append(row)
            edf = pd.DataFrame(erows)
            lin = edf[edf["ok"] & (edf["peak_raw"] <= 750.0) & (edf["peak_snr"] >= 15.0) & (edf["n_dq_nz_5"] == 0)]
            tr = lin[lin["role"] == "TRAIN"]
            au = lin[lin["role"] == "AUDIT"]
            br = edf[edf["ok"] & edf["role"].isin(["TRAIN", "AUDIT"]) & (edf["mag_pred"].between(tgt_m - 0.8, tgt_m + 0.8))]
            ev = m5c.eval_zpx_residual_plate(tr, au, br, deg=2)
            # Also compute bright scatter around bright mean (std) vs total RMS (bias + scatter)
            br_std_xi = float(np.std(ev["xi"]["r_br"])) if len(br) > 1 else float("nan")
            br_std_eta = float(np.std(ev["eta"]["r_br"])) if len(br) > 1 else float("nan")
            print(
                f"  {band:3s} {chip} (N_tr={len(tr):2d}, N_au={len(au):2d}, N_br={len(br):2d}): "
                f"TR-LOO=({ev['xi']['tr_mad']:4.1f},{ev['eta']['tr_mad']:4.1f}) "
                f"AUD-LIN RMS=({ev['xi']['au_rms']:4.1f},{ev['eta']['au_rms']:4.1f}) | "
                f"BRIGHT RMS=({ev['xi']['br_rms']:5.1f},{ev['eta']['br_rms']:5.1f}) "
                f"MEAN=({ev['xi']['br_mean']:+5.1f},{ev['eta']['br_mean']:+5.1f}) "
                f"STD=({br_std_xi:4.1f},{br_std_eta:4.1f}) mas"
            )


if __name__ == "__main__":
    main()
