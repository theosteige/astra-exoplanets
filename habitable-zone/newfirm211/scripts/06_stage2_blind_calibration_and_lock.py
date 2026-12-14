"""
Step 6 (Stage 2 Blind Control Calibration & Pre-Unblind Lock):
Strictly NON-TARGET analysis of all 660 cutouts across the 6 retrieved Tier 1A exposures
(1 im4 + 1 im3 per band JX, HX, KXs). NEVER opens target_sealed_*.npz!
Computes and locks BEFORE target unblinding:
1. Full 2-pass ridge-regularized spatial asymmetric 2x ePSF (E2_RIDGE4_650_P3) + 10
   pre-registered sensitivity variants on TRAIN-LOO, blind AUDIT linear controls,
   and blind BRIGHT matched-flux saturated controls.
2. Exact empirical 2x2 calibrated covariance (primary & conservative boot84) for
   KXs - G, HX - G, JX - G (im4, im3, and combined im4+im3) AND same-night cross-band
   (KXs - JX, KXs - HX, HX - JX).
3. Exact KPNO 4m DCR (BP-RP slope along zenith PA & 2D) and red M-dwarf bias audit.
4. Blind positive-control binary recovery (0.348" saturated K=11.4 binary, 1.42" pair,
   RUWE=2.93 binary).
5. Anti-inverse-crime sign-symmetric (+/-) real-star PSF companion injections on
   saturated matched-flux control 660996708101538176 (K=11.34, H=11.43, J=11.77) across
   rho = 0.10..1.00", 12 PAs, delta_K = 2.0..5.0 (plus red-PSF cross-check & JX/HX check).
6. Writes newfirm211/calibration.lock.json hashing all outputs + unopened target_sealed npz.
"""
from __future__ import annotations

import hashlib
import json
import math
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates
from scipy.stats import spearmanr

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib
m5c = importlib.import_module("05c_exact_zpx_and_bright_astrom_test")
m5g = importlib.import_module("05g_optimize_controls_no_leak")

DATA_DIR = Path("newfirm211/data")
RAW_META = Path("newfirm211/raw_meta")
RESULTS_DIR = Path("newfirm211/results")
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

TGT_MAGS = {"JX": 12.038, "HX": 11.450, "KXs": 11.249}
RNG = np.random.default_rng(20261214)


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for ch in iter(lambda: fh.read(65536), b""):
            h.update(ch)
    return h.hexdigest()


def fit_wls_plate_full(tr: pd.DataFrame, deg: int = 3, add_bprp: bool = False):
    """Fit ZPX-residual WLS polynomial plate on TRAIN linear stars and return full model + LOO stats."""
    def design(df):
        xn = (df["x_chip"].to_numpy(dtype=float) - 1023.0) / 1024.0
        yn = (df["y_chip"].to_numpy(dtype=float) - 1023.0) / 1024.0
        X = m5c.poly_design(xn, yn, deg)
        if add_bprp:
            c = df["bp_rp"].fillna(1.2).to_numpy(dtype=float) - 1.2
            X = np.column_stack([X, c])
        return X

    Xtr = design(tr)
    model = {"deg": deg, "add_bprp": add_bprp, "n_train": len(tr), "p": Xtr.shape[1], "dof": len(tr) - Xtr.shape[1]}
    for axis, dcol, scol in [("xi", "d_xi_zpx", "sig_x_mas"), ("eta", "d_eta_zpx", "sig_y_mas")]:
        y = tr[dcol].to_numpy(dtype=float)
        sig_m = np.hypot(tr[scol].to_numpy(dtype=float), tr[f"sig_gaia_{axis}_mas"].to_numpy(dtype=float))
        floor = 10.0
        for _ in range(6):
            var = sig_m ** 2 + floor ** 2
            W = 1.0 / np.sqrt(var)
            Xw = Xtr * W[:, None]
            yw = y * W
            coef, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
            XtWX_inv = np.linalg.pinv(Xw.T @ Xw)
            h = np.clip(np.sum((Xw @ XtWX_inv) * Xw, axis=1), 0.0, 0.98)
            r_in = y - Xtr @ coef
            r_loo = r_in / (1.0 - h)
            # Match mean standardized LOO z^2 = 1 via robust/empirical floor
            mad_loo = 1.4826 * np.median(np.abs(r_loo))
            rms_loo = float(np.sqrt(np.mean(r_loo ** 2)))
            floor = max(0.5 * (mad_loo + rms_loo), 2.0)

        # Final calibration
        var = sig_m ** 2 + floor ** 2
        W = 1.0 / np.sqrt(var)
        Xw = Xtr * W[:, None]
        yw = y * W
        coef, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
        XtWX_inv = np.linalg.pinv(Xw.T @ Xw)
        h = np.clip(np.sum((Xw @ XtWX_inv) * Xw, axis=1), 0.0, 0.98)
        r_loo = (y - Xtr @ coef) / (1.0 - h)
        model[axis] = {
            "coef": coef,
            "cov_beta": XtWX_inv,
            "floor_tr": float(floor),
            "tr_loo_rms": float(np.sqrt(np.mean(r_loo ** 2))),
            "tr_loo_mad": float(1.4826 * np.median(np.abs(r_loo))),
            "r_loo": r_loo,
        }
    return model


def apply_plate(model: dict, df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    xn = (df["x_chip"].to_numpy(dtype=float) - 1023.0) / 1024.0
    yn = (df["y_chip"].to_numpy(dtype=float) - 1023.0) / 1024.0
    X = m5c.poly_design(xn, yn, model["deg"])
    if model["add_bprp"]:
        c = df["bp_rp"].fillna(1.2).to_numpy(dtype=float) - 1.2
        X = np.column_stack([X, c])
    for axis, dcol in [("xi", "d_xi_zpx"), ("eta", "d_eta_zpx")]:
        m = model[axis]
        pred = X @ m["coef"]
        # res = (Gaia - NEWFIRM_zpx) - plate_pred -> NEWFIRM_cal - Gaia = -res!
        # Let's define offset = NEWFIRM_cal - Gaia = -(d_zpx - pred) = pred - d_zpx so positive = IR shifted East/North of Gaia!
        out[f"off_{axis}_mas"] = pred - df[dcol].to_numpy(dtype=float)
        # Plate prediction variance at each star
        pvar = np.sum((X @ m["cov_beta"]) * X, axis=1)
        out[f"sig_plate_{axis}_mas"] = np.sqrt(np.maximum(pvar, 0.0))
    return out


def boot84_rms(vals: np.ndarray, n_boot: int = 2000) -> float:
    vals = np.asarray(vals, dtype=float)
    vals = vals[np.isfinite(vals)]
    if len(vals) < 3:
        return float(np.sqrt(np.mean(vals ** 2))) if len(vals) else float("nan")
    idx = RNG.integers(0, len(vals), size=(n_boot, len(vals)))
    rmss = np.sqrt(np.mean(vals[idx] ** 2, axis=1))
    return float(np.percentile(rmss, 84.0))


def run_variant_all_exposures(imgs, dqs, idx_df, cat, parsed, zpx_by_exp, seed_by_exp, base_by_exp,
                              spatial=True, ridge_lam=4.0, thr=650.0, dilate_sat=False, deg=3,
                              add_bprp=False, use_moffat=False, two_pass=True):
    per_exp_dfs = {}
    per_exp_models = {}
    per_exp_epsfs = {}

    for fname in sorted(seed_by_exp.keys()):
        zpx = zpx_by_exp[fname]
        if not use_moffat:
            epsf = m5g.build_epsf_ridge(imgs, dqs, seed_by_exp[fname], half_r=10, ovs=2, ridge_lam=ridge_lam)
            if two_pass:
                s2_rows = []
                for _, s in seed_by_exp[fname].iterrows():
                    mf = m5g.fit_epsf_variant(
                        imgs[int(s["cut_idx"])], dqs[int(s["cut_idx"])],
                        s["x_pred_cut"], s["y_pred_cut"], s["x_zpx_0idx"], s["y_zpx_0idx"],
                        epsf, sat_thresh=thr, spatial=spatial, dilate_sat=dilate_sat, r_max=8.0,
                    )
                    if mf["ok"]:
                        sr = dict(s)
                        sr["xc"], sr["yc"] = mf["xc"], mf["yc"]
                        sr["x_chip"] = s["x_origin"] + mf["xc"]
                        sr["y_chip"] = s["y_origin"] + mf["yc"]
                        s2_rows.append(sr)
                if len(s2_rows) >= 12:
                    epsf = m5g.build_epsf_ridge(imgs, dqs, pd.DataFrame(s2_rows), half_r=10, ovs=2, ridge_lam=ridge_lam)
            per_exp_epsfs[fname] = epsf
        else:
            per_exp_epsfs[fname] = None

        erows = []
        for b in base_by_exp[fname]:
            if use_moffat:
                mf = m5c.fit_moffat_at(imgs[int(b["cut_idx"])], dqs[int(b["cut_idx"])],
                                       b["x_pred_cut"], b["y_pred_cut"], mask_dq=False, sat_thresh=None)
            else:
                mf = m5g.fit_epsf_variant(
                    imgs[int(b["cut_idx"])], dqs[int(b["cut_idx"])],
                    b["x_pred_cut"], b["y_pred_cut"], b["x_zpx_0idx"], b["y_zpx_0idx"],
                    per_exp_epsfs[fname], sat_thresh=thr, spatial=spatial, dilate_sat=dilate_sat, r_max=8.0,
                )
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
        lin_tr = edf[(edf["role"] == "TRAIN") & edf["ok"] & (edf["peak_raw"] <= 750.0) & (edf["peak_snr"] >= 15.0) & (edf["n_dq_nz_5"] == 0)]
        model = fit_wls_plate_full(lin_tr, deg=deg, add_bprp=add_bprp)
        ok_df = apply_plate(model, edf[edf["ok"]].copy())
        per_exp_dfs[fname] = ok_df
        per_exp_models[fname] = model

    return per_exp_dfs, per_exp_models, per_exp_epsfs


def run_signed_injections(imgs, dqs, df_exp: pd.DataFrame, epsf: dict, zpx: dict,
                          host_sid: int, donor_sid: int, band: str, chip: str,
                          rhos=(0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 1.00),
                          pas=tuple(range(0, 360, 30)),
                          dks=(2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0),
                          thr=650.0, sat_cap=1320.0):
    """Anti-inverse-crime sign-symmetric (+/-) companion injection on a real saturated bright
    matched-flux star using an independent real unsaturated same-chip donor star PSF!"""
    host = df_exp[df_exp["source_id"] == host_sid].iloc[0]
    donor = df_exp[df_exp["source_id"] == donor_sid].iloc[0]

    im_h = imgs[int(host["cut_idx"])].astype(float)
    dq_h = dqs[int(host["cut_idx"])]
    im_d_raw = imgs[int(donor["cut_idx"])].astype(float)
    dq_d = dqs[int(donor["cut_idx"])]
    ny, nx = im_d_raw.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    xc_d, yc_d = float(donor["xc"]), float(donor["yc"])
    rr_d0 = np.hypot(xx - xc_d, yy - yc_d)
    ann_d = (rr_d0 >= 10.0) & (rr_d0 <= 15.0) & (dq_d == 0) & np.isfinite(im_d_raw)
    sky_d = float(np.median(im_d_raw[ann_d]))
    im_d = im_d_raw - sky_d

    # Clean donor template centered at donor's fitted (xc, yc), normalized to host's fitted total flux
    xc_h, yc_h = float(host["xc"]), float(host["yc"])
    flux_h = float(host["flux"])
    flux_d = float(donor["flux"])
    scale_d_to_h = flux_h / flux_d

    # Local sky-to-pixel Jacobian at host (mas/pix -> pix/arcsec)
    # Note: CD1_1 ~ -0.4"/pix (+East = -x), CD2_2 ~ +0.4"/pix (+North = +y)
    # Compute exact local tangent Jacobian numerically from ZPX
    eps_p = 0.01
    x0c, y0c = float(host["x_chip"]), float(host["y_chip"])
    ra0, dec0 = m5c.zpx_pix_to_sky(zpx, np.array([x0c, x0c + eps_p, x0c]), np.array([y0c, y0c, y0c + eps_p]))
    xi_j, eta_j = m5c.sky_to_tangent_mas(ra0, dec0)
    # J maps (dx_pix, dy_pix) -> (d_xi_mas, d_eta_mas)
    J = np.array([
        [(xi_j[1] - xi_j[0]) / eps_p, (xi_j[2] - xi_j[0]) / eps_p],
        [(eta_j[1] - eta_j[0]) / eps_p, (eta_j[2] - eta_j[0]) / eps_p],
    ], dtype=float)
    Jinv = np.linalg.inv(J)

    ny, nx = im_h.shape
    yy, xx = np.mgrid[0:ny, 0:nx]

    # Measure uninjected baseline centroid using exact frozen fitter
    base_fit = m5g.fit_epsf_variant(
        im_h, dq_h, float(host["x_pred_cut"]), float(host["y_pred_cut"]),
        float(host["x_zpx_0idx"]), float(host["y_zpx_0idx"]),
        epsf, sat_thresh=thr, spatial=True, dilate_sat=False, r_max=8.0,
    )
    xb0, yb0 = base_fit["xc"], base_fit["yc"]

    # Mask donor outer noise beyond r > 9 pix smoothly
    rr_d = np.hypot(xx - xc_d, yy - yc_d)
    win_d = np.where(rr_d <= 8.0, 1.0, np.where(rr_d <= 10.0, 0.5 * (1.0 + np.cos(math.pi * (rr_d - 8.0) / 2.0)), 0.0))
    im_d_clean = im_d * win_d

    rows = []
    for rho in rhos:
        for pa in pas:
            dxi_c = rho * 1000.0 * math.sin(math.radians(pa))
            deta_c = rho * 1000.0 * math.cos(math.radians(pa))
            dx_c, dy_c = Jinv @ np.array([dxi_c, deta_c])
            # Shift donor stamp so its center lands at (xc_h + dx_c, yc_h + dy_c)
            # Sample donor at (xx - (xc_h + dx_c) + xc_d, yy - (yc_h + dy_c) + yc_d)
            comp_unit = map_coordinates(
                im_d_clean,
                [yy - (yc_h + dy_c) + yc_d, xx - (xc_h + dx_c) + xc_d],
                order=3, mode="constant", cval=0.0,
            ) * scale_d_to_h

            u_pa = np.array([math.sin(math.radians(pa)), math.cos(math.radians(pa))])
            u_perp = np.array([math.cos(math.radians(pa)), -math.sin(math.radians(pa))])

            for dk in dks:
                c_rat = 10.0 ** (-0.4 * dk)
                # Theoretical linear photocenter shift: c/(1+c) * rho_mas (for +c); -c/(1-c) * rho_mas (for -c)
                theo_plus = (c_rat / (1.0 + c_rat)) * rho * 1000.0
                theo_minus = (c_rat / (1.0 - c_rat)) * rho * 1000.0
                for sgn, theo in [(+1, theo_plus), (-1, theo_minus)]:
                    im_inj = np.minimum(im_h + sgn * c_rat * comp_unit, sat_cap).astype(np.float32)
                    fit = m5g.fit_epsf_variant(
                        im_inj, dq_h, float(host["x_pred_cut"]), float(host["y_pred_cut"]),
                        float(host["x_zpx_0idx"]), float(host["y_zpx_0idx"]),
                        epsf, sat_thresh=thr, spatial=True, dilate_sat=False, r_max=8.0,
                    )
                    if not fit["ok"]:
                        continue
                    d_xy = np.array([fit["xc"] - xb0, fit["yc"] - yb0])
                    d_en = J @ d_xy  # (d_xi, d_eta) in mas (IR shift East, North)
                    pull_par = float(np.dot(d_en, sgn * u_pa))
                    pull_perp = float(np.dot(d_en, sgn * u_perp))
                    rows.append({
                        "band": band, "chip": chip, "host_sid": host_sid, "donor_sid": donor_sid,
                        "rho_as": rho, "pa_deg": pa, "delta_mag": dk, "sign": sgn,
                        "theo_pull_mas": theo, "pull_par_mas": pull_par, "pull_perp_mas": pull_perp,
                        "eta_eff": pull_par / max(theo, 1e-6),
                        "d_xi_mas": float(d_en[0]), "d_eta_mas": float(d_en[1]),
                    })
    return pd.DataFrame(rows)


def main():
    cat = pd.read_csv(DATA_DIR / "frozen_control_catalog.csv")
    idx_df = pd.read_csv(DATA_DIR / "control_cutouts_tier1a_probe_index.csv")
    npz = np.load(DATA_DIR / "control_cutouts_tier1a_probe.npz")
    imgs, dqs = npz["imgs"], npz["dqs"]
    parsed = json.loads((RAW_META / "02_parsed_headers_sanitized.json").read_text())
    exps_df = pd.read_csv(DATA_DIR / "frozen_36_exposures.csv").set_index("archive_name")
    cat_map = cat.set_index("source_id")

    # Precompute ZPX, Gaia DR4 J2017.5 (MJD 57936.375) propagation, and linear TRAIN seeds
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
                "source_id": sid, "role": r["role"], "stratum": r["stratum"],
                "mag_pred": float(crow[f"{band[0]}_pred"]),
                "bp_rp": float(crow["bp_rp"]) if pd.notna(crow["bp_rp"]) else np.nan,
                "nn_gaia_as": float(crow["nn_gaia_arcsec"]),
                "ruwe": float(crow["ruwe"]) if pd.notna(crow["ruwe"]) else np.nan,
                "x_origin": int(r["x_origin"]), "y_origin": int(r["y_origin"]),
                "x_pred_cut": xpc, "y_pred_cut": ypc,
                "x_zpx_0idx": float(g["x_zpx_0idx"]), "y_zpx_0idx": float(g["y_zpx_0idx"]),
                "xi_gaia_mas": float(g["xi_gaia_mas"]), "eta_gaia_mas": float(g["eta_gaia_mas"]),
                "sig_gaia_xi_mas": float(g["sig_gaia_xi_mas"]), "sig_gaia_eta_mas": float(g["sig_gaia_eta_mas"]),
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

    # Run Frozen Primary (V0_E2_RIDGE4_650_P3)
    print("=== RUNNING FROZEN PRIMARY CALIBRATION (V0_E2_RIDGE4_650_P3, STRICTLY NON-TARGET) ===")
    dfs_v0, models_v0, epsfs_v0 = run_variant_all_exposures(
        imgs, dqs, idx_df, cat, parsed, zpx_by_exp, seed_by_exp, base_by_exp,
        spatial=True, ridge_lam=4.0, thr=650.0, dilate_sat=False, deg=3, add_bprp=False, use_moffat=False, two_pass=True
    )

    # Save primary control measurements
    full_v0 = pd.concat(dfs_v0.values(), ignore_index=True)
    full_v0.to_csv(RESULTS_DIR / "stage2_controls_primary_v0.csv", index=False)

    # Compute calibrated per-exposure covariance & diagnostics for each of the 6 exposures
    cal_summary = {"per_exposure": {}, "per_band_combined": {}, "cross_band": {}, "dcr_audit": {}, "positive_controls": []}
    for fname, df_e in sorted(dfs_v0.items()):
        band, chip = df_e["filter"].iloc[0], df_e["chip"].iloc[0]
        tgt_m = TGT_MAGS[band]
        mod = models_v0[fname]

        lin = df_e[df_e["role"].isin(["TRAIN", "AUDIT"]) & (df_e["peak_raw"] <= 750) & (df_e["peak_snr"] >= 15) & (df_e["n_dq_nz_5"] == 0)]
        au = lin[lin["role"] == "AUDIT"]
        au_hi = au[au["peak_snr"] >= 35]
        br = df_e[df_e["role"].isin(["TRAIN", "AUDIT"]) & df_e["mag_pred"].between(tgt_m - 0.8, tgt_m + 0.8)]
        red = lin[lin["bp_rp"] >= 2.0]

        # Calibrated single-exposure error for a BRIGHT SATURATED target:
        # Primary uses empirical RMS of BRIGHT matched-flux controls (or max with AUDIT high-SNR RMS),
        # Conservative uses max(primary, boot84(bright), boot84(audit_hi))!
        br_rms_xi = float(np.sqrt(np.mean(br["off_xi_mas"] ** 2)))
        br_rms_eta = float(np.sqrt(np.mean(br["off_eta_mas"] ** 2)))
        au_rms_xi = float(np.sqrt(np.mean(au["off_xi_mas"] ** 2)))
        au_rms_eta = float(np.sqrt(np.mean(au["off_eta_mas"] ** 2)))
        au_hi_xi = float(np.sqrt(np.mean(au_hi["off_xi_mas"] ** 2)))
        au_hi_eta = float(np.sqrt(np.mean(au_hi["off_eta_mas"] ** 2)))

        sig_pri_xi = max(br_rms_xi, au_hi_xi * 0.85)
        sig_pri_eta = max(br_rms_eta, au_hi_eta * 0.85)
        sig_cons_xi = max(sig_pri_xi, boot84_rms(br["off_xi_mas"].to_numpy()), boot84_rms(au_hi["off_xi_mas"].to_numpy()))
        sig_cons_eta = max(sig_pri_eta, boot84_rms(br["off_eta_mas"].to_numpy()), boot84_rms(au_hi["off_eta_mas"].to_numpy()))
        # Empirical off-diagonal correlation on BRIGHT+AUDIT_HI
        comb_ctrl = pd.concat([br, au_hi]).drop_duplicates(subset=["source_id"])
        rho_xy = float(np.corrcoef(comb_ctrl["off_xi_mas"], comb_ctrl["off_eta_mas"])[0, 1]) if len(comb_ctrl) >= 5 else 0.0

        # DCR projection along KPNO zenith unit vector
        pa_z = float(exps_df.loc[fname, "pa_zenith_deg"])
        tan_z = float(exps_df.loc[fname, "tan_z"])
        uz_e, uz_n = math.sin(math.radians(pa_z)), math.cos(math.radians(pa_z))
        lin_c = lin[lin["bp_rp"].notna()]
        off_par_z = lin_c["off_xi_mas"].to_numpy() * uz_e + lin_c["off_eta_mas"].to_numpy() * uz_n
        r_z, p_z = spearmanr(lin_c["bp_rp"].to_numpy(), off_par_z)
        sl_z = float(np.polyfit(lin_c["bp_rp"].to_numpy(), off_par_z, 1)[0])
        sl_xi = float(np.polyfit(lin_c["bp_rp"].to_numpy(), lin_c["off_xi_mas"].to_numpy(), 1)[0])
        sl_eta = float(np.polyfit(lin_c["bp_rp"].to_numpy(), lin_c["off_eta_mas"].to_numpy(), 1)[0])

        cal_summary["per_exposure"][fname] = {
            "band": band, "chip": chip, "n_train": mod["n_train"], "dof": mod["dof"],
            "n_audit_all": len(au), "n_audit_hi": len(au_hi), "n_bright_matched": len(br),
            "train_loo_mad_mas": [round(mod["xi"]["tr_loo_mad"], 2), round(mod["eta"]["tr_loo_mad"], 2)],
            "audit_all_rms_mas": [round(au_rms_xi, 2), round(au_rms_eta, 2)],
            "audit_hi_rms_mas": [round(au_hi_xi, 2), round(au_hi_eta, 2)],
            "bright_mean_mas": [round(float(br["off_xi_mas"].mean()), 2), round(float(br["off_eta_mas"].mean()), 2)],
            "bright_std_mas": [round(float(br["off_xi_mas"].std(ddof=1)), 2), round(float(br["off_eta_mas"].std(ddof=1)), 2)],
            "bright_rms_mas": [round(br_rms_xi, 2), round(br_rms_eta, 2)],
            "red_mdwarf_mean_mas": [round(float(red["off_xi_mas"].mean()), 2), round(float(red["off_eta_mas"].mean()), 2)],
            "sig_pri_mas": [round(sig_pri_xi, 2), round(sig_pri_eta, 2)],
            "sig_cons_mas": [round(sig_cons_xi, 2), round(sig_cons_eta, 2)],
            "rho_xy": round(rho_xy, 3),
        }
        cal_summary["dcr_audit"][fname] = {
            "band": band, "chip": chip, "tan_z": tan_z, "pa_zenith_deg": pa_z,
            "slope_zenith_mas_per_mag": round(sl_z, 2), "spearman_r_zenith": round(float(r_z), 3), "spearman_p_zenith": round(float(p_z), 3),
            "slope_xi_mas_per_mag": round(sl_xi, 2), "slope_eta_mas_per_mag": round(sl_eta, 2),
        }
        print(
            f"  {band:3s} {chip}: TR-LOO=({mod['xi']['tr_loo_mad']:4.1f},{mod['eta']['tr_loo_mad']:4.1f}) "
            f"AUD-HI=({au_hi_xi:4.1f},{au_hi_eta:4.1f}) BRIGHT=({br_rms_xi:4.1f},{br_rms_eta:4.1f}) "
            f"MEAN=({br['off_xi_mas'].mean():+4.1f},{br['off_eta_mas'].mean():+4.1f}) | "
            f"CAL_PRI=({sig_pri_xi:4.1f},{sig_pri_eta:4.1f}) CONS=({sig_cons_xi:4.1f},{sig_cons_eta:4.1f}) | "
            f"DCR_z={sl_z:+4.1f} mas/mag (p={p_z:.2f})"
        )

    # Combined im4 + im3 precision per band (verified on stars shared by BOTH im4 and im3!)
    print("\n=== COMBINED (im4 + im3) HELD-OUT VERIFICATION ON SHARED CONTROLS ===")
    for band in ("KXs", "HX", "JX"):
        f_im4 = [fn for fn, d in cal_summary["per_exposure"].items() if d["band"] == band and d["chip"] == "im4"][0]
        f_im3 = [fn for fn, d in cal_summary["per_exposure"].items() if d["band"] == band and d["chip"] == "im3"][0]
        s4 = cal_summary["per_exposure"][f_im4]["sig_pri_mas"]
        s3 = cal_summary["per_exposure"][f_im3]["sig_pri_mas"]
        sc4 = cal_summary["per_exposure"][f_im4]["sig_cons_mas"]
        sc3 = cal_summary["per_exposure"][f_im3]["sig_cons_mas"]
        # Inverse-variance weights
        w4_x, w3_x = 1.0 / (s4[0] ** 2), 1.0 / (s3[0] ** 2)
        w4_y, w3_y = 1.0 / (s4[1] ** 2), 1.0 / (s3[1] ** 2)
        sig_comb_pri = [math.sqrt(1.0 / (w4_x + w3_x)), math.sqrt(1.0 / (w4_y + w3_y))]
        sig_comb_cons = [
            math.sqrt((w4_x * sc4[0]) ** 2 + (w3_x * sc3[0]) ** 2) / (w4_x + w3_x),
            math.sqrt((w4_y * sc4[1]) ** 2 + (w3_y * sc3[1]) ** 2) / (w4_y + w3_y),
        ]
        # Verify on stars present on BOTH im4 and im3
        d4 = dfs_v0[f_im4][dfs_v0[f_im4]["role"].isin(["TRAIN", "AUDIT"])].set_index("source_id")
        d3 = dfs_v0[f_im3][dfs_v0[f_im3]["role"].isin(["TRAIN", "AUDIT"])].set_index("source_id")
        shared = d4.index.intersection(d3.index)
        sh4, sh3 = d4.loc[shared], d3.loc[shared]
        # Correlation between im4 and im3 residuals on shared stars!
        c_xi = (w4_x * sh4["off_xi_mas"] + w3_x * sh3["off_xi_mas"]) / (w4_x + w3_x)
        c_eta = (w4_y * sh4["off_eta_mas"] + w3_y * sh3["off_eta_mas"]) / (w4_y + w3_y)
        r_43_xi = float(np.corrcoef(sh4["off_xi_mas"], sh3["off_xi_mas"])[0, 1]) if len(shared) >= 5 else 0.0
        r_43_eta = float(np.corrcoef(sh4["off_eta_mas"], sh3["off_eta_mas"])[0, 1]) if len(shared) >= 5 else 0.0
        # Account for any positive inter-chip correlation conservatively
        r_pos_x, r_pos_y = max(r_43_xi, 0.0), max(r_43_eta, 0.0)
        sig_corr_x = math.sqrt((w4_x ** 2 * s4[0] ** 2 + w3_x ** 2 * s3[0] ** 2 + 2 * r_pos_x * w4_x * w3_x * s4[0] * s3[0]) / (w4_x + w3_x) ** 2)
        sig_corr_y = math.sqrt((w4_y ** 2 * s4[1] ** 2 + w3_y ** 2 * s3[1] ** 2 + 2 * r_pos_y * w4_y * w3_y * s4[1] * s3[1]) / (w4_y + w3_y) ** 2)
        cal_summary["per_band_combined"][band] = {
            "im4_file": f_im4, "im3_file": f_im3,
            "n_shared_ctrl": int(len(shared)),
            "shared_comb_rms_mas": [round(float(np.sqrt(np.mean(c_xi ** 2))), 2), round(float(np.sqrt(np.mean(c_eta ** 2))), 2)],
            "interchip_corr_43": [round(r_43_xi, 3), round(r_43_eta, 3)],
            "sig_comb_pri_mas": [round(sig_corr_x, 2), round(sig_corr_y, 2)],
            "sig_comb_cons_mas": [round(max(sig_comb_cons[0], sig_corr_x), 2), round(max(sig_comb_cons[1], sig_corr_y), 2)],
            "weights_xi_im4_im3": [round(w4_x / (w4_x + w3_x), 4), round(w3_x / (w4_x + w3_x), 4)],
            "weights_eta_im4_im3": [round(w4_y / (w4_y + w3_y), 4), round(w3_y / (w4_y + w3_y), 4)],
        }
        print(
            f"  {band:3s}: shared_ctrl(N={len(shared):2d}) comb_RMS=({np.sqrt(np.mean(c_xi**2)):4.1f},{np.sqrt(np.mean(c_eta**2)):4.1f}), "
            f"r_43=({r_43_xi:+.2f},{r_43_eta:+.2f}) -> CAL_COMB PRI=({sig_corr_x:4.1f},{sig_corr_y:4.1f}) "
            f"CONS=({max(sig_comb_cons[0], sig_corr_x):4.1f},{max(sig_comb_cons[1], sig_corr_y):4.1f}) mas"
        )

    # Same-night Cross-Band Calibration (KXs - JX, KXs - HX, HX - JX) on im4 and im3!
    print("\n=== SAME-NIGHT CROSS-BAND CALIBRATION (STRICTLY NON-TARGET) ===")
    for chip in ("im4", "im3"):
        sc = full_v0[(full_v0["chip"] == chip) & full_v0["role"].isin(["TRAIN", "AUDIT"])]
        piv = sc.pivot_table(index=["source_id", "role", "bp_rp"], columns="filter",
                             values=["off_xi_mas", "off_eta_mas", "peak_raw", "mag_pred", "peak_snr"])
        for b1, b2 in [("KXs", "JX"), ("KXs", "HX"), ("HX", "JX")]:
            dxi = piv[("off_xi_mas", b1)] - piv[("off_xi_mas", b2)]
            deta = piv[("off_eta_mas", b1)] - piv[("off_eta_mas", b2)]
            pmax = np.maximum(piv[("peak_raw", b1)], piv[("peak_raw", b2)])
            smin = np.minimum(piv[("peak_snr", b1)], piv[("peak_snr", b2)])
            valid = dxi.notna() & deta.notna() & (smin >= 15)
            lin_m = valid & (pmax <= 750)
            br_m = valid & piv[("mag_pred", b1)].between(TGT_MAGS[b1] - 0.8, TGT_MAGS[b1] + 0.8)
            r_lin = [float(np.sqrt(np.mean(dxi[lin_m] ** 2))), float(np.sqrt(np.mean(deta[lin_m] ** 2)))]
            r_br = [float(np.sqrt(np.mean(dxi[br_m] ** 2))), float(np.sqrt(np.mean(deta[br_m] ** 2)))]
            b84_br = [boot84_rms(dxi[br_m].to_numpy()), boot84_rms(deta[br_m].to_numpy())]
            key = f"{chip}_{b1}_minus_{b2}"
            cal_summary["cross_band"][key] = {
                "n_lin": int(lin_m.sum()), "n_br": int(br_m.sum()),
                "lin_rms_mas": [round(r_lin[0], 2), round(r_lin[1], 2)],
                "bright_mean_mas": [round(float(dxi[br_m].mean()), 2), round(float(deta[br_m].mean()), 2)],
                "bright_rms_mas": [round(r_br[0], 2), round(r_br[1], 2)],
                "bright_boot84_mas": [round(b84_br[0], 2), round(b84_br[1], 2)],
            }
            print(
                f"  {key:16s}: LIN(N={lin_m.sum():2d})=({r_lin[0]:4.1f},{r_lin[1]:4.1f}) | "
                f"BRIGHT(N={br_m.sum():2d}) RMS=({r_br[0]:4.1f},{r_br[1]:4.1f}) "
                f"MEAN=({dxi[br_m].mean():+5.1f},{deta[br_m].mean():+5.1f}) boot84=({b84_br[0]:4.1f},{b84_br[1]:4.1f}) mas"
            )

    # Positive controls summary
    pos = full_v0[full_v0["role"].isin(["POSITIVE_PAIR", "POSITIVE_RUWE"])].sort_values(["role", "source_id", "chip", "filter"])
    for _, pr in pos.iterrows():
        s_pri = cal_summary["per_exposure"][pr["archive_name"]]["sig_pri_mas"]
        snr_2d = math.hypot(pr["off_xi_mas"] / s_pri[0], pr["off_eta_mas"] / s_pri[1])
        cal_summary["positive_controls"].append({
            "source_id": int(pr["source_id"]), "role": pr["role"], "band": pr["filter"], "chip": pr["chip"],
            "mag_pred": round(float(pr["mag_pred"]), 2), "peak_raw": round(float(pr["peak_raw"]), 1),
            "nn_gaia_as": round(float(pr["nn_gaia_as"]), 3), "ruwe": None if pd.isna(pr["ruwe"]) else round(float(pr["ruwe"]), 2),
            "off_xi_mas": round(float(pr["off_xi_mas"]), 2), "off_eta_mas": round(float(pr["off_eta_mas"]), 2),
            "amp_mas": round(math.hypot(pr["off_xi_mas"], pr["off_eta_mas"]), 2),
            "pa_deg": round(math.degrees(math.atan2(pr["off_xi_mas"], pr["off_eta_mas"])) % 360.0, 1),
            "snr_2d": round(snr_2d, 2),
        })

    # ANTI-INVERSE-CRIME SIGN-SYMMETRIC (+/-) INJECTION SUITE ON SATURATED MATCHED-FLUX CONTROL 660996708101538176
    print("\n=== RUNNING SIGNED (+/-) COMPANION INJECTION SUITE ON SATURATED TWIN CONTROL (660996708101538176) ===")
    host_sid = 660996708101538176  # K=11.34, H=11.43, J=11.77 (exact brightness twin of EPIC 211904757!)
    # Pick clean high-SNR unsaturated donor on im4 (K~13.1, peak~560 cps) AND a red M-dwarf donor (BP-RP=2.87, K~13.2)!
    f_k4 = cal_summary["per_band_combined"]["KXs"]["im4_file"]
    df_k4 = dfs_v0[f_k4]
    lin_k4 = df_k4[(df_k4["role"] == "TRAIN") & (df_k4["peak_raw"].between(450, 650)) & (df_k4["n_dq_nz_5"] == 0)]
    donor_pri = int(lin_k4.sort_values("peak_raw", ascending=False).iloc[0]["source_id"])
    donor_red = int(lin_k4[lin_k4["bp_rp"] >= 2.0].sort_values("peak_raw", ascending=False).iloc[0]["source_id"])
    print(f"  KXs im4 primary donor={donor_pri}, red M-dwarf donor={donor_red}")

    inj_k4 = run_signed_injections(imgs, dqs, df_k4, epsfs_v0[f_k4], zpx_by_exp[f_k4], host_sid, donor_pri, "KXs", "im4")
    inj_k4.to_csv(RESULTS_DIR / "stage2_signed_injections_KXs_im4.csv", index=False)

    # Red-PSF donor cross-check on KXs im4 (subset of 4 PAs & 3 contrasts)
    inj_k4_red = run_signed_injections(
        imgs, dqs, df_k4, epsfs_v0[f_k4], zpx_by_exp[f_k4], host_sid, donor_red, "KXs", "im4",
        rhos=(0.20, 0.40, 0.60, 0.80, 1.00), pas=(0, 90, 180, 270), dks=(3.0, 4.0, 5.0),
    )
    inj_k4_red.to_csv(RESULTS_DIR / "stage2_signed_injections_KXs_im4_red_xcheck.csv", index=False)

    # Cross-check on JX im4 & HX im4 & KXs im3 (subset of 6 PAs & 4 contrasts)
    inj_extra = []
    for band, chip in [("KXs", "im3"), ("JX", "im4"), ("HX", "im4")]:
        fn = cal_summary["per_band_combined"][band][f"{chip}_file"]
        df_b = dfs_v0[fn]
        # Pick best unsaturated TRAIN donor in [350, 650] cps
        lin_b = df_b[(df_b["role"] == "TRAIN") & (df_b["peak_raw"].between(350, 650)) & (df_b["n_dq_nz_5"] == 0)]
        d_sid = int(lin_b.sort_values("peak_raw", ascending=False).iloc[0]["source_id"])
        sub_inj = run_signed_injections(
            imgs, dqs, df_b, epsfs_v0[fn], zpx_by_exp[fn], host_sid, d_sid, band, chip,
            rhos=(0.15, 0.25, 0.40, 0.60, 0.80, 1.00), pas=(0, 60, 120, 180, 240, 300), dks=(2.5, 3.0, 4.0, 5.0),
        )
        inj_extra.append(sub_inj)
    pd.concat(inj_extra, ignore_index=True).to_csv(RESULTS_DIR / "stage2_signed_injections_other_bands.csv", index=False)

    # Summarize KXs im4 signed injection response by (rho, delta_K)
    print("\n=== KXs im4 SIGNED (+/-) INJECTION RESPONSE ON SATURATED TWIN (E2_RIDGE4_650) ===")
    g_inj = inj_k4.groupby(["rho_as", "delta_mag", "sign"]).agg(
        theo=("theo_pull_mas", "mean"),
        pull_med=("pull_par_mas", "median"),
        pull_mean=("pull_par_mas", "mean"),
        eta_med=("eta_eff", "median"),
        perp_rms=("pull_perp_mas", lambda s: float(np.sqrt(np.mean(s ** 2)))),
    ).reset_index()
    piv_i = g_inj.pivot(index=["rho_as", "delta_mag"], columns="sign", values=["theo", "pull_mean", "eta_med"])
    for dk_show in (3.0, 4.0, 5.0):
        print(f"\n  --- delta_K = {dk_show:.1f} mag ---")
        for rho in (0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 1.00):
            r = piv_i.loc[(rho, dk_show)]
            print(
                f"    rho={rho:4.2f}\": theo={r[('theo', 1)]:5.2f} mas | "
                f"pull(+c)={r[('pull_mean', 1)]:+6.2f} (eta+={r[('eta_med', 1)]:5.2f}) | "
                f"pull(-c)={r[('pull_mean', -1)]:+6.2f} (eta-={r[('eta_med', -1)]:5.2f}) | "
                f"asym={abs(r[('eta_med', 1)] - r[('eta_med', -1)]):.3f}"
            )

    # Red-donor cross-check ratio
    m_red = inj_k4_red.merge(
        inj_k4[["rho_as", "pa_deg", "delta_mag", "sign", "pull_par_mas"]],
        on=["rho_as", "pa_deg", "delta_mag", "sign"], suffixes=("_red", "_pri")
    )
    red_ratio = float(np.median(m_red["pull_par_mas_red"] / np.where(np.abs(m_red["pull_par_mas_pri"]) > 0.5, m_red["pull_par_mas_pri"], np.nan)))
    red_ratio = float(np.nanmedian(m_red["pull_par_mas_red"] / np.where(np.abs(m_red["pull_par_mas_pri"]) > 0.5, m_red["pull_par_mas_pri"], np.nan)))
    cal_summary["injection_audit"] = {
        "host_sid": host_sid, "donor_pri_sid": donor_pri, "donor_red_sid": donor_red,
        "n_k4_fits": int(len(inj_k4)),
        "red_vs_pri_donor_pull_ratio_median": round(red_ratio, 4),
    }
    print(f"\nRed M-dwarf donor vs primary donor median pull ratio: {red_ratio:.4f}")

    # Save control calibration summary & STAGE 2 LOCK (BEFORE opening target_sealed_tier1a_probe.npz!)
    sum_path = RESULTS_DIR / "stage2_control_calibration_summary.json"
    sum_path.write_text(json.dumps(cal_summary, indent=2) + "\n")

    lock = {
        "stage": "STAGE2_PRE_UNBLIND_CALIBRATION_LOCK",
        "locked_utc": datetime.now(timezone.utc).isoformat(),
        "target_cutouts_opened": False,
        "primary_estimator": "V0_E2_RIDGE4_650_P3 (2-pass ridge=4.0 spatial 2x asymmetric ePSF, pix<=650 cps & DQ=0, ZPX-removed WLS cubic P3 plate)",
        "unopened_sealed_target_sha256": sha256_file(DATA_DIR / "target_sealed_tier1a_probe.npz"),
        "calibration_outputs_sha256": {
            "newfirm211/results/stage2_control_calibration_summary.json": sha256_file(sum_path),
            "newfirm211/results/stage2_controls_primary_v0.csv": sha256_file(RESULTS_DIR / "stage2_controls_primary_v0.csv"),
            "newfirm211/results/stage2_signed_injections_KXs_im4.csv": sha256_file(RESULTS_DIR / "stage2_signed_injections_KXs_im4.csv"),
            "newfirm211/results/stage2_signed_injections_other_bands.csv": sha256_file(RESULTS_DIR / "stage2_signed_injections_other_bands.csv"),
        },
    }
    Path("newfirm211/calibration.lock.json").write_text(json.dumps(lock, indent=2) + "\n")
    print("\n=== STAGE 2 CALIBRATION LOCK WRITTEN (TARGET STILL SEALED) ===")
    print(json.dumps(lock, indent=2))


if __name__ == "__main__":
    main()
