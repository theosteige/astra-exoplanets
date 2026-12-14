"""
Step 5g (Strictly Non-Target Model Selection on TRAIN-LOO + Disk Check):
Compare ePSF & plate variants strictly on TRAIN-LOO (then verify on AUDIT & BRIGHT):
- E1_const (constant 2x asymmetric ePSF) vs E2_ridge (regularized spatial 2x ePSF)
- Saturation wing masks: thr in [600, 650, 750], optional 1-pix dilation around pix>950 (IPC test!)
- Plate models: P1_lin, P2_quad, P3_cub, P2+BP-RP
- Stratified AUDIT RMS by SNR (SNR>=40 bright-linear vs 15..40 faint-linear)
NEVER opens target_sealed_*.npz!
"""
from __future__ import annotations

import json
import math
import shutil
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import binary_dilation, map_coordinates
from scipy.optimize import least_squares

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib
m5c = importlib.import_module("05c_exact_zpx_and_bright_astrom_test")
m5e = importlib.import_module("05e_test_asymmetric_epsf_wing")

DATA_DIR = Path("newfirm211/data")
RAW_META = Path("newfirm211/raw_meta")
TGT_MAGS = {"JX": 12.038, "HX": 11.450, "KXs": 11.249}


def build_epsf_ridge(imgs, dqs, df_tr, half_r=10, ovs=2, ridge_lam=4.0):
    """Build 2x-oversampled asymmetric ePSF with ridge-regularized spatial (X,Y) gradients."""
    size = 2 * half_r * ovs + 1
    c_ov = half_r * ovs
    grid = (np.arange(size) - c_ov) / float(ovs)
    gx, gy = np.meshgrid(grid, grid)

    stamps, xs_n, ys_n, wts = [], [], [], []
    for _, r in df_tr.iterrows():
        im = imgs[int(r["cut_idx"])].astype(float) - float(r["sky"])
        dq = dqs[int(r["cut_idx"])]
        xc, yc = float(r["xc"]), float(r["yc"])
        ny, nx = dq.shape
        yy, xx = np.mgrid[0:ny, 0:nx]
        if (dq[np.hypot(xx - xc, yy - yc) <= 6.0] != 0).any():
            continue
        sh = map_coordinates(im, [gy + yc, gx + xc], order=3, mode="nearest")
        rr = np.hypot(gx, gy)
        norm = float(np.sum(sh[rr <= 5.0])) / (ovs * ovs)
        if not math.isfinite(norm) or norm <= 0:
            continue
        stamps.append(sh / norm)
        xs_n.append((float(r["x_chip"]) - 1023.0) / 1024.0)
        ys_n.append((float(r["y_chip"]) - 1023.0) / 1024.0)
        wts.append(min(float(r["peak_snr"]), 150.0))

    stack = np.asarray(stamps, dtype=float)
    w = np.asarray(wts, dtype=float)
    p0_med = np.median(stack, axis=0)
    mad = np.maximum(1.4826 * np.median(np.abs(stack - p0_med[None, :, :]), axis=0), 1e-6)
    clip = np.clip(stack, p0_med - 3.0 * mad, p0_med + 3.0 * mad)

    X = np.column_stack([np.ones(len(stamps)), np.array(xs_n), np.array(ys_n)])
    W = np.diag(w / np.mean(w))
    reg = np.diag([0.0, ridge_lam, ridge_lam])
    A = X.T @ W @ X + reg
    B = X.T @ W @ clip.reshape(len(stamps), -1)
    coefs = np.linalg.solve(A, B)
    return {
        "p0_med": p0_med,
        "p0_lin": coefs[0].reshape(size, size),
        "px": coefs[1].reshape(size, size),
        "py": coefs[2].reshape(size, size),
        "half_r": half_r, "ovs": ovs, "n_stars": len(stamps),
    }


def fit_epsf_variant(img, dq, x_pred, y_pred, x_chip_approx, y_chip_approx, epsf,
                     sat_thresh=650.0, spatial=True, dilate_sat=False, r_max=8.0, gain_eff=80.0):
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
        sat_bad = img > sat_thresh
        if dilate_sat:
            # Dilate only hard-saturated pixels (>950 cps) by 1-pixel cross (4-neighbors IPC!)
            hard_sat = img > 950.0
            struct = np.array([[0, 1, 0], [1, 1, 1], [0, 1, 0]], dtype=bool)
            sat_bad = sat_bad | binary_dilation(hard_sat, structure=struct)
        fit_mask &= (~sat_bad)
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
    except np.linalg.LinAlgError:
        sig_x, sig_y = 0.5, 0.5

    return {
        "ok": bool(sol.success), "xc": float(xc), "yc": float(yc), "flux": float(flux),
        "sig_x_mas": sig_x * 400.0, "sig_y_mas": sig_y * 400.0,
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

    # Seed Moffat on TRAIN linear stars
    zpx_by_exp, seed_by_exp, base_by_exp = {}, {}, {}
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

        seeds, bases = [], []
        for i, r in sub.iterrows():
            sid = int(r["source_id"])
            g = gmap.loc[sid]
            xpc = float(g["x_zpx_0idx"]) - float(r["x_origin"])
            ypc = float(g["y_zpx_0idx"]) - float(r["y_origin"])
            crow = cat_map.loc[sid]
            b = {
                "cut_idx": i, "archive_name": fname, "filter": band, "chip": chip,
                "source_id": sid, "role": r["role"], "mag_pred": float(crow[f"{band[0]}_pred"]),
                "bp_rp": float(crow["bp_rp"]) if pd.notna(crow["bp_rp"]) else np.nan,
                "x_origin": int(r["x_origin"]), "y_origin": int(r["y_origin"]),
                "x_pred_cut": xpc, "y_pred_cut": ypc,
                "x_zpx_0idx": float(g["x_zpx_0idx"]), "y_zpx_0idx": float(g["y_zpx_0idx"]),
                "xi_gaia_mas": float(g["xi_gaia_mas"]), "eta_gaia_mas": float(g["eta_gaia_mas"]),
            }
            bases.append(b)
            if r["role"] == "TRAIN":
                m1 = m5c.fit_moffat_at(imgs[i], dqs[i], xpc, ypc)
                if m1["ok"] and m1["peak_raw"] <= 700 and m1["peak_snr"] >= 20 and m1["n_dq_nz_5"] == 0:
                    s = dict(b, **m1)
                    s["x_chip"], s["y_chip"] = r["x_origin"] + m1["xc"], r["y_origin"] + m1["yc"]
                    seeds.append(s)
        seed_by_exp[fname] = pd.DataFrame(seeds)
        base_by_exp[fname] = bases

    configs = [
        ("E1_CONST_650", False, 650.0, False, 0.0, 2),
        ("E2_RIDGE4_650", True, 650.0, False, 4.0, 2),
        ("E2_RIDGE4_650_IPC", True, 650.0, True, 4.0, 2),
        ("E2_RIDGE4_700_IPC", True, 700.0, True, 4.0, 2),
        ("E2_RIDGE4_650_P3", True, 650.0, False, 4.0, 3),
    ]
    for cname, spatial, thr, dilate, lam, deg in configs:
        print(f"\n================ {cname} ================")
        for fname in sorted(seed_by_exp.keys()):
            epsf = build_epsf_ridge(imgs, dqs, seed_by_exp[fname], half_r=10, ovs=2, ridge_lam=lam)
            zpx = zpx_by_exp[fname]
            erows = []
            for b in base_by_exp[fname]:
                mf = fit_epsf_variant(imgs[int(b["cut_idx"])], dqs[int(b["cut_idx"])],
                                      b["x_pred_cut"], b["y_pred_cut"], b["x_zpx_0idx"], b["y_zpx_0idx"],
                                      epsf, sat_thresh=thr, spatial=spatial, dilate_sat=dilate, r_max=8.0)
                row = dict(b, **mf)
                if mf["ok"]:
                    xc_chip, yc_chip = b["x_origin"] + mf["xc"], b["y_origin"] + mf["yc"]
                    ra_z, dec_z = m5c.zpx_pix_to_sky(zpx, np.array([xc_chip]), np.array([yc_chip]))
                    xi_z, eta_z = m5c.sky_to_tangent_mas(ra_z, dec_z)
                    row["x_chip"], row["y_chip"] = xc_chip, yc_chip
                    row["d_xi_zpx"] = row["xi_gaia_mas"] - float(xi_z[0])
                    row["d_eta_zpx"] = row["eta_gaia_mas"] - float(eta_z[0])
                erows.append(row)
            edf = pd.DataFrame(erows)
            band, chip = edf["filter"].iloc[0], edf["chip"].iloc[0]
            tgt_m = TGT_MAGS[band]
            lin = edf[edf["ok"] & (edf["peak_raw"] <= 750) & (edf["peak_snr"] >= 15) & (edf["n_dq_nz_5"] == 0)]
            tr = lin[lin["role"] == "TRAIN"]
            au_hi = lin[(lin["role"] == "AUDIT") & (lin["peak_snr"] >= 35)]
            au_all = lin[lin["role"] == "AUDIT"]
            br = edf[edf["ok"] & edf["role"].isin(["TRAIN", "AUDIT"]) & edf["mag_pred"].between(tgt_m - 0.8, tgt_m + 0.8)]
            ev_hi = m5c.eval_zpx_residual_plate(tr, au_hi, br, deg=deg)
            ev_all = m5c.eval_zpx_residual_plate(tr, au_all, br, deg=deg)
            print(
                f"  {band:3s} {chip}: TR-LOO=({ev_all['xi']['tr_mad']:4.1f},{ev_all['eta']['tr_mad']:4.1f}) "
                f"AUD-HI(N={len(au_hi):2d})=({ev_hi['xi']['au_rms']:4.1f},{ev_hi['eta']['au_rms']:4.1f}) "
                f"AUD-ALL(N={len(au_all):2d})=({ev_all['xi']['au_rms']:4.1f},{ev_all['eta']['au_rms']:4.1f}) | "
                f"BRIGHT(N={len(br):2d}) RMS=({ev_all['xi']['br_rms']:4.1f},{ev_all['eta']['br_rms']:4.1f}) "
                f"MEAN=({ev_all['xi']['br_mean']:+5.1f},{ev_all['eta']['br_mean']:+5.1f}) mas"
            )

    print(f"\nFree disk: {shutil.disk_usage('.').free / 1024**3:.3f} GiB")


if __name__ == "__main__":
    main()
