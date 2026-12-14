"""
Step 7 (Post-Lock Target Unblinding, 10-Variant Sensitivity Matrix, Direct Target
Signed (+/-) Injections, and Power Benchmark vs Earlier Work):
1. Verifies Stage 2 calibration.lock.json SHA-256 of target_sealed_tier1a_probe.npz
   before opening it.
2. Verifies EPIC 211904757 saturation state across all 6 exposures (JX/HX/KXs x im4/im3).
3. Measures KXs/HX/JX - Gaia DR4 (J2017.5 TCB MJD 57936.375) and same-night cross-band
   (KXs - JX, KXs - HX, HX - JX) offsets with calibrated primary & conservative covariances
   and exact finite-DOF Hotelling T^2 statistics.
4. Evaluates full 10-variant pre-registered signed sensitivity matrix (including naive
   full-core Moffat failure comparison).
5. Runs direct +/- signed real-PSF companion injections on EPIC 211904757 KXs im4 stamp
   (rho=0.10..1.00", 12 PAs, delta_K=2.0..5.0) and evaluates 2-sigma / 3-sigma Hotelling
   detection power & signed target delta_chi2 for both achieved (2-exp) and projected
   (12-exp ceiling) precision vs earlier irpos211 and wfcam06 benchmarks (side-by-side
   only, NEVER combined).
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates
from scipy.stats import f as f_dist, chi2, ncf

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib
m5c = importlib.import_module("05c_exact_zpx_and_bright_astrom_test")
m5g = importlib.import_module("05g_optimize_controls_no_leak")
m6 = importlib.import_module("06_stage2_blind_calibration_and_lock")

DATA_DIR = Path("newfirm211/data")
RAW_META = Path("newfirm211/raw_meta")
RESULTS_DIR = Path("newfirm211/results")
TGT_ID = 660995883467817472
TGT_MAGS = {"JX": 12.038, "HX": 11.450, "KXs": 11.249}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for ch in iter(lambda: fh.read(65536), b""):
            h.update(ch)
    return h.hexdigest()


def hotelling_stats(dx: float, dy: float, sx: float, sy: float, rho: float = 0.0, dof: int = 20) -> dict:
    cov = np.array([[sx * sx, rho * sx * sy], [rho * sx * sy, sy * sy]], dtype=float)
    v = np.array([dx, dy], dtype=float)
    d2 = float(v @ np.linalg.inv(cov) @ v)
    p_chi2 = float(chi2.sf(d2, df=2))
    # Finite-DOF Hotelling T^2 ~ 2*nu / (nu - 1) * F_{2, nu-1}
    nu = max(dof, 4)
    f_val = d2 * (nu - 1.0) / (2.0 * nu)
    p_hot = float(f_dist.sf(f_val, 2, nu - 1))
    return {
        "d2": round(d2, 4),
        "mahal_sig": round(math.sqrt(d2), 3),
        "p_chi2": round(p_chi2, 4),
        "p_hotelling": round(p_hot, 4),
        "dof": int(nu),
    }


def hotelling_power(mu_x: float, mu_y: float, sx: float, sy: float, rho: float = 0.0, dof: int = 20, alpha: float = 0.0027) -> float:
    """Exact non-central F power for 2D Hotelling T^2 test at significance alpha."""
    cov = np.array([[sx * sx, rho * sx * sy], [rho * sx * sy, sy * sy]], dtype=float)
    mu = np.array([mu_x, mu_y], dtype=float)
    lam = float(mu @ np.linalg.inv(cov) @ mu)  # non-centrality parameter
    nu = max(dof, 4)
    f_crit = float(f_dist.isf(alpha, 2, nu - 1))
    return float(ncf.sf(f_crit, 2, nu - 1, lam))


def main():
    # 1. Verify Stage 2 calibration lock BEFORE opening target_sealed_tier1a_probe.npz
    lock = json.loads(Path("newfirm211/calibration.lock.json").read_text())
    tgt_npz_path = DATA_DIR / "target_sealed_tier1a_probe.npz"
    actual_sha = sha256_file(tgt_npz_path)
    assert actual_sha == lock["unopened_sealed_target_sha256"], "Target seal SHA-256 mismatch!"
    print(f"Verified Stage 2 lock SHA-256 ({actual_sha[:16]}...) -> UNBLINDING EPIC 211904757!")

    cal = json.loads((RESULTS_DIR / "stage2_control_calibration_summary.json").read_text())
    cat = pd.read_csv(DATA_DIR / "frozen_control_catalog.csv")
    ctrl_idx = pd.read_csv(DATA_DIR / "control_cutouts_tier1a_probe_index.csv")
    ctrl_npz = np.load(DATA_DIR / "control_cutouts_tier1a_probe.npz")
    c_imgs, c_dqs = ctrl_npz["imgs"], ctrl_npz["dqs"]

    tgt_idx = pd.read_csv(DATA_DIR / "target_sealed_tier1a_probe_index.csv")
    tgt_npz = np.load(tgt_npz_path)
    t_imgs, t_dqs = tgt_npz["imgs"], tgt_npz["dqs"]

    parsed = json.loads((RAW_META / "02_parsed_headers_sanitized.json").read_text())
    cat_map = cat.set_index("source_id")
    tgt_cat_row = cat[cat["source_id"] == TGT_ID].copy()

    # Precompute ZPX, Gaia propagation, and TRAIN linear seeds (identical to Stage 2!)
    zpx_by_exp, seed_by_exp, base_by_exp = {}, {}, {}
    tgt_prop_by_exp = {}
    for fname, sub in ctrl_idx.groupby("archive_name"):
        chip, band = sub["chip"].iloc[0], sub["filter"].iloc[0]
        zpx = m5c.parse_zpx_from_headers(parsed[fname]["hdus"]["0"], parsed[fname]["hdus"][chip[-1]])
        zpx_by_exp[fname] = zpx
        mjd_mid = float(sub["mjd_obs"].iloc[0]) + 0.5 * float(sub["exptime"].iloc[0]) / 86400.0
        csub = cat[cat["source_id"].isin(sub["source_id"])].copy()
        gp = m5c.propagate_gaia_dr4_sky_and_tangent(csub, mjd_mid)
        xp, yp = m5c.zpx_sky_to_pix(zpx, gp["ra_ep"].to_numpy(), gp["dec_ep"].to_numpy())
        gp["x_zpx_0idx"], gp["y_zpx_0idx"] = xp, yp
        gmap = gp.set_index("source_id")

        # Propagate target identically from Gaia DR4 J2017.5 TCB (MJD 57936.375)
        tgp = m5c.propagate_gaia_dr4_sky_and_tangent(tgt_cat_row, mjd_mid)
        txp, typ = m5c.zpx_sky_to_pix(zpx, tgp["ra_ep"].to_numpy(), tgp["dec_ep"].to_numpy())
        tgp["x_zpx_0idx"], tgp["y_zpx_0idx"] = txp, typ
        tgt_prop_by_exp[fname] = tgp.iloc[0].to_dict()

        seeds, bases = [], []
        for i, r in sub.iterrows():
            sid = int(r["source_id"])
            g = gmap.loc[sid]
            xpc, ypc = float(g["x_zpx_0idx"]) - float(r["x_origin"]), float(g["y_zpx_0idx"]) - float(r["y_origin"])
            crow = cat_map.loc[sid]
            b = {
                "cut_idx": i, "archive_name": fname, "filter": band, "chip": chip,
                "source_id": sid, "role": r["role"], "stratum": r["stratum"],
                "mag_pred": float(crow[f"{band[0]}_pred"]),
                "bp_rp": float(crow["bp_rp"]) if pd.notna(crow["bp_rp"]) else np.nan,
                "x_origin": int(r["x_origin"]), "y_origin": int(r["y_origin"]),
                "x_pred_cut": xpc, "y_pred_cut": ypc,
                "x_zpx_0idx": float(g["x_zpx_0idx"]), "y_zpx_0idx": float(g["y_zpx_0idx"]),
                "xi_gaia_mas": float(g["xi_gaia_mas"]), "eta_gaia_mas": float(g["eta_gaia_mas"]),
                "sig_gaia_xi_mas": float(g["sig_gaia_xi_mas"]), "sig_gaia_eta_mas": float(g["sig_gaia_eta_mas"]),
            }
            bases.append(b)
            if r["role"] == "TRAIN":
                m1 = m5c.fit_moffat_at(c_imgs[i], c_dqs[i], xpc, ypc)
                if m1["ok"] and m1["peak_raw"] <= 700 and m1["peak_snr"] >= 20 and m1["n_dq_nz_5"] == 0:
                    s = dict(b, **m1)
                    s["x_chip"], s["y_chip"] = r["x_origin"] + m1["xc"], r["y_origin"] + m1["yc"]
                    seeds.append(s)
        seed_by_exp[fname] = pd.DataFrame(seeds)
        base_by_exp[fname] = bases

    # 2. Direct Target Saturation & Detector Audit across all 6 exposures
    print("\n================ POST-UNBLIND TARGET SATURATION VERIFICATION (EPIC 211904757) ================")
    tgt_sat_rows = []
    for ti, tr in tgt_idx.iterrows():
        fname = tr["archive_name"]
        band, chip = tr["filter"], tr["chip"]
        tg = tgt_prop_by_exp[fname]
        xpc = float(tg["x_zpx_0idx"]) - float(tr["x_origin"])
        ypc = float(tg["y_zpx_0idx"]) - float(tr["y_origin"])
        m1 = m5c.fit_moffat_at(t_imgs[ti], t_dqs[ti], xpc, ypc)
        # Measure sky, core flux, wing asymmetry, pixel counts
        ny, nx = t_imgs[ti].shape
        yy, xx = np.mgrid[0:ny, 0:nx]
        dx, dy = xx - m1["xc"], yy - m1["yc"]
        rr = np.hypot(dx, dy)
        net = np.maximum(t_imgs[ti] - m1["sky"], 0.0)
        wr = (rr >= 2.5) & (rr <= 5.5) & (t_dqs[ti] == 0)
        wdy = float(np.sum(dy[wr] * net[wr]) / np.sum(net[wr]) * 400.0)
        wdx = float(np.sum(dx[wr] * net[wr]) / np.sum(net[wr]) * 400.0)
        hc = parsed[fname]["hdus"][chip[-1]]
        mz = float(hc.get(f"MAGZERO{chip[-1]}", parsed[fname]["hdus"]["0"]["MAGZERO"]))
        f_tot = float(np.sum((t_imgs[ti] - m1["sky"])[rr <= 6.0]))
        m_tot = mz - 2.5 * math.log10(f_tot) if f_tot > 0 else float("nan")
        srow = {
            "archive_name": fname, "filter": band, "chip": chip,
            "mag_2mass": TGT_MAGS[band], "m_tot_inst": round(m_tot, 3),
            "flux_loss_mag": round(m_tot - TGT_MAGS[band], 3),
            "peak_raw_cps": round(m1["peak_raw"], 1), "sky_cps": round(m1["sky"], 1),
            "n_gt800": int(m1["n_gt800"]), "n_gt950": int(m1["n_gt950"]),
            "n_dq_nz_5": int(m1["n_dq_nz_5"]), "fwhm_moffat_as": round(m1["fwhm_as"], 3),
            "wing_dx_mas": round(wdx, 1), "wing_dy_mas": round(wdy, 1),
        }
        tgt_sat_rows.append(srow)
        print(
            f"  {band:3s} {chip}: 2MASS={TGT_MAGS[band]:.3f} vs m_inst={m_tot:.3f} (loss={m_tot-TGT_MAGS[band]:+.3f}) | "
            f"peak={m1['peak_raw']:6.1f} cps, n>800={m1['n_gt800']:2d}, n>950={m1['n_gt950']:2d}, DQ_nz={m1['n_dq_nz_5']} | "
            f"FWHM={m1['fwhm_as']:.2f}\", wing_dy={wdy:+5.1f} mas"
        )
    pd.DataFrame(tgt_sat_rows).to_csv(RESULTS_DIR / "target_saturation_verification.csv", index=False)

    # 3. Evaluate Primary + 10-Variant Pre-Registered Sensitivity Matrix on Target!
    variants = [
        ("V0_primary_E2_650_P3",   dict(spatial=True,  ridge_lam=4.0, thr=650.0, dilate_sat=False, deg=3, add_bprp=False, use_moffat=False)),
        ("V3_P2_quad",             dict(spatial=True,  ridge_lam=4.0, thr=650.0, dilate_sat=False, deg=2, add_bprp=False, use_moffat=False)),
        ("V4_P3_plus_bprp",        dict(spatial=True,  ridge_lam=4.0, thr=650.0, dilate_sat=False, deg=3, add_bprp=True,  use_moffat=False)),
        ("V5_E1_const_650_P3",     dict(spatial=False, ridge_lam=4.0, thr=650.0, dilate_sat=False, deg=3, add_bprp=False, use_moffat=False)),
        ("V6_E2_650_IPC_P3",       dict(spatial=True,  ridge_lam=4.0, thr=650.0, dilate_sat=True,  deg=3, add_bprp=False, use_moffat=False)),
        ("V7_E2_550_P3",           dict(spatial=True,  ridge_lam=4.0, thr=550.0, dilate_sat=False, deg=3, add_bprp=False, use_moffat=False)),
        ("V8_E2_750_P3",           dict(spatial=True,  ridge_lam=4.0, thr=750.0, dilate_sat=False, deg=3, add_bprp=False, use_moffat=False)),
        ("V9_naive_C1_moffat_P3",  dict(spatial=False, ridge_lam=4.0, thr=None,  dilate_sat=False, deg=3, add_bprp=False, use_moffat=True)),
    ]

    sens_rows = []
    primary_tgt_by_exp = {}
    primary_epsfs = {}
    primary_dfs = {}

    print("\n================ TARGET ASTROMETRY & 10-VARIANT SIGNED SENSITIVITY MATRIX ================")
    for vname, kw in variants:
        dfs_v, mods_v, epsfs_v = m6.run_variant_all_exposures(
            c_imgs, c_dqs, ctrl_idx, cat, parsed, zpx_by_exp, seed_by_exp, base_by_exp, **kw
        )
        if vname == "V0_primary_E2_650_P3":
            primary_epsfs = epsfs_v
            primary_dfs = dfs_v

        per_exp_tgt = {}
        for ti, tr in tgt_idx.iterrows():
            fname, band, chip = tr["archive_name"], tr["filter"], tr["chip"]
            tg = tgt_prop_by_exp[fname]
            xpc = float(tg["x_zpx_0idx"]) - float(tr["x_origin"])
            ypc = float(tg["y_zpx_0idx"]) - float(tr["y_origin"])
            if kw["use_moffat"]:
                mf = m5c.fit_moffat_at(t_imgs[ti], t_dqs[ti], xpc, ypc)
            else:
                mf = m5g.fit_epsf_variant(
                    t_imgs[ti], t_dqs[ti], xpc, ypc,
                    float(tg["x_zpx_0idx"]), float(tg["y_zpx_0idx"]),
                    epsfs_v[fname], sat_thresh=kw["thr"], spatial=kw["spatial"],
                    dilate_sat=kw["dilate_sat"], r_max=8.0,
                )
            xc_chip = tr["x_origin"] + mf["xc"]
            yc_chip = tr["y_origin"] + mf["yc"]
            ra_z, dec_z = m5c.zpx_pix_to_sky(zpx_by_exp[fname], np.array([xc_chip]), np.array([yc_chip]))
            xi_z, eta_z = m5c.sky_to_tangent_mas(ra_z, dec_z)
            tdf = pd.DataFrame([{
                "x_chip": xc_chip, "y_chip": yc_chip, "bp_rp": float(tgt_cat_row["bp_rp"].iloc[0]),
                "d_xi_zpx": float(tg["xi_gaia_mas"]) - float(xi_z[0]),
                "d_eta_zpx": float(tg["eta_gaia_mas"]) - float(eta_z[0]),
            }])
            res_t = m6.apply_plate(mods_v[fname], tdf).iloc[0]

            # Calibrated bright-control RMS for this variant/exposure
            df_e = dfs_v[fname]
            br = df_e[df_e["role"].isin(["TRAIN", "AUDIT"]) & df_e["mag_pred"].between(TGT_MAGS[band] - 0.8, TGT_MAGS[band] + 0.8)]
            au_hi = df_e[(df_e["role"] == "AUDIT") & (df_e["peak_raw"] <= 750) & (df_e["peak_snr"] >= 35) & (df_e["n_dq_nz_5"] == 0)]
            sx = max(float(np.sqrt(np.mean(br["off_xi_mas"] ** 2))), float(np.sqrt(np.mean(au_hi["off_xi_mas"] ** 2))) * 0.85)
            sy = max(float(np.sqrt(np.mean(br["off_eta_mas"] ** 2))), float(np.sqrt(np.mean(au_hi["off_eta_mas"] ** 2))) * 0.85)
            # Add plate prediction uncertainty in quadrature (note bright controls already sit across chip, so take max)
            sx_tot = math.hypot(sx, float(res_t["sig_plate_xi_mas"]) * 0.5)
            sy_tot = math.hypot(sy, float(res_t["sig_plate_eta_mas"]) * 0.5)
            if vname == "V0_primary_E2_650_P3":
                # Use EXACT locked Stage 2 calibration sigmas!
                sx_tot, sy_tot = cal["per_exposure"][fname]["sig_pri_mas"]

            per_exp_tgt[(band, chip)] = {
                "fname": fname, "off_xi": float(res_t["off_xi_mas"]), "off_eta": float(res_t["off_eta_mas"]),
                "sig_xi": sx_tot, "sig_eta": sy_tot,
                "sig_plate_xi": float(res_t["sig_plate_xi_mas"]), "sig_plate_eta": float(res_t["sig_plate_eta_mas"]),
                "dof": mods_v[fname]["dof"], "xc": mf["xc"], "yc": mf["yc"], "flux": mf.get("flux", np.nan),
                "x_chip": xc_chip, "y_chip": yc_chip, "x_pred_cut": xpc, "y_pred_cut": ypc,
                "x_zpx_0idx": float(tg["x_zpx_0idx"]), "y_zpx_0idx": float(tg["y_zpx_0idx"]),
                "cut_idx": ti,
            }
            if vname == "V0_primary_E2_650_P3":
                primary_tgt_by_exp[(band, chip)] = per_exp_tgt[(band, chip)]

        # Combine im4 + im3 per band using locked Stage 2 weights (for V0) or inverse variance
        for band in ("KXs", "HX", "JX"):
            e4, e3 = per_exp_tgt[(band, "im4")], per_exp_tgt[(band, "im3")]
            if vname == "V0_primary_E2_650_P3":
                w4x, w3x = cal["per_band_combined"][band]["weights_xi_im4_im3"]
                w4y, w3y = cal["per_band_combined"][band]["weights_eta_im4_im3"]
                sc_x, sc_y = cal["per_band_combined"][band]["sig_comb_pri_mas"]
                sc_xc, sc_yc = cal["per_band_combined"][band]["sig_comb_cons_mas"]
            else:
                w4x = 1.0 / (e4["sig_xi"] ** 2); w3x = 1.0 / (e3["sig_xi"] ** 2)
                w4x, w3x = w4x / (w4x + w3x), w3x / (w4x + w3x)
                w4y = 1.0 / (e4["sig_eta"] ** 2); w3y = 1.0 / (e3["sig_eta"] ** 2)
                w4y, w3y = w4y / (w4y + w3y), w3y / (w4y + w3y)
                sc_x = math.sqrt((w4x * e4["sig_xi"]) ** 2 + (w3x * e3["sig_xi"]) ** 2)
                sc_y = math.sqrt((w4y * e4["sig_eta"]) ** 2 + (w3y * e3["sig_eta"]) ** 2)
                sc_xc, sc_yc = sc_x, sc_y

            c_xi = w4x * e4["off_xi"] + w3x * e3["off_xi"]
            c_eta = w4y * e4["off_eta"] + w3y * e3["off_eta"]
            hs = hotelling_stats(c_xi, c_eta, sc_x, sc_y, rho=0.0, dof=min(e4["dof"], e3["dof"]))
            sens_rows.append({
                "variant": vname, "band": band, "scope": "im4+im3",
                "off_xi_mas": round(c_xi, 2), "off_eta_mas": round(c_eta, 2),
                "sig_xi_mas": round(sc_x, 2), "sig_eta_mas": round(sc_y, 2),
                "mahal_sig": hs["mahal_sig"], "p_hotelling": hs["p_hotelling"],
                "im4_off_xi": round(e4["off_xi"], 2), "im4_off_eta": round(e4["off_eta"], 2),
                "im3_off_xi": round(e3["off_xi"], 2), "im3_off_eta": round(e3["off_eta"], 2),
            })
            if vname == "V0_primary_E2_650_P3":
                # Also record V0b_cons, V1_im4_only, V2_im3_only!
                hs_c = hotelling_stats(c_xi, c_eta, sc_xc, sc_yc, rho=0.0, dof=min(e4["dof"], e3["dof"]))
                sens_rows.append({
                    "variant": "V0b_primary_cons_boot84", "band": band, "scope": "im4+im3",
                    "off_xi_mas": round(c_xi, 2), "off_eta_mas": round(c_eta, 2),
                    "sig_xi_mas": round(sc_xc, 2), "sig_eta_mas": round(sc_yc, 2),
                    "mahal_sig": hs_c["mahal_sig"], "p_hotelling": hs_c["p_hotelling"],
                    "im4_off_xi": round(e4["off_xi"], 2), "im4_off_eta": round(e4["off_eta"], 2),
                    "im3_off_xi": round(e3["off_xi"], 2), "im3_off_eta": round(e3["off_eta"], 2),
                })
                for tag, ep in [("V1_im4_only", e4), ("V2_im3_only", e3)]:
                    rho_e = cal["per_exposure"][ep["fname"]]["rho_xy"]
                    hse = hotelling_stats(ep["off_xi"], ep["off_eta"], ep["sig_xi"], ep["sig_eta"], rho=rho_e, dof=ep["dof"])
                    sens_rows.append({
                        "variant": tag, "band": band, "scope": tag.split("_")[1],
                        "off_xi_mas": round(ep["off_xi"], 2), "off_eta_mas": round(ep["off_eta"], 2),
                        "sig_xi_mas": round(ep["sig_xi"], 2), "sig_eta_mas": round(ep["sig_eta"], 2),
                        "mahal_sig": hse["mahal_sig"], "p_hotelling": hse["p_hotelling"],
                        "im4_off_xi": round(e4["off_xi"], 2), "im4_off_eta": round(e4["off_eta"], 2),
                        "im3_off_xi": round(e3["off_xi"], 2), "im3_off_eta": round(e3["off_eta"], 2),
                    })

    sens_df = pd.DataFrame(sens_rows)
    sens_df.to_csv(RESULTS_DIR / "target_sensitivity_matrix.csv", index=False)
    for band in ("KXs", "HX", "JX"):
        print(f"\n--- {band} - Gaia DR4 (NEWFIRM minus Gaia DR4 J2017.5 propagated to 2015-03-09) ---")
        sub = sens_df[sens_df["band"] == band]
        print(sub[["variant", "scope", "off_xi_mas", "off_eta_mas", "sig_xi_mas", "sig_eta_mas", "mahal_sig", "p_hotelling"]].to_string(index=False))

    # 4. Same-Night Cross-Band Target Offsets (KXs - JX, KXs - HX, HX - JX)
    print("\n================ SAME-NIGHT CROSS-BAND TARGET OFFSETS (V0 PRIMARY) ================")
    xb_rows = []
    for chip in ("im4", "im3"):
        for b1, b2 in [("KXs", "JX"), ("KXs", "HX"), ("HX", "JX")]:
            t1, t2 = primary_tgt_by_exp[(b1, chip)], primary_tgt_by_exp[(b2, chip)]
            dxi = t1["off_xi"] - t2["off_xi"]
            deta = t1["off_eta"] - t2["off_eta"]
            cb = cal["cross_band"][f"{chip}_{b1}_minus_{b2}"]
            sx, sy = cb["bright_rms_mas"]
            sxc, syc = cb["bright_boot84_mas"]
            hs = hotelling_stats(dxi, deta, sx, sy, rho=0.0, dof=min(t1["dof"], t2["dof"]))
            hsc = hotelling_stats(dxi, deta, sxc, syc, rho=0.0, dof=min(t1["dof"], t2["dof"]))
            xb_rows.append({
                "chip": chip, "pair": f"{b1}-{b2}",
                "d_xi_mas": round(dxi, 2), "d_eta_mas": round(deta, 2),
                "sig_pri_xi": sx, "sig_pri_eta": sy, "mahal_pri": hs["mahal_sig"], "p_hot_pri": hs["p_hotelling"],
                "sig_cons_xi": sxc, "sig_cons_eta": syc, "mahal_cons": hsc["mahal_sig"], "p_hot_cons": hsc["p_hotelling"],
            })
    xb_df = pd.DataFrame(xb_rows)
    xb_df.to_csv(RESULTS_DIR / "target_crossband_offsets.csv", index=False)
    print(xb_df.to_string(index=False))

    # 5. Direct Signed (+/-) Real-PSF Companion Injections on EPIC 211904757's Own KXs im4 Cutout!
    print("\n================ DIRECT TARGET-STAMP SIGNED (+/-) INJECTIONS (KXs im4) ================")
    tk4 = primary_tgt_by_exp[("KXs", "im4")]
    f_k4 = tk4["fname"]
    df_k4 = primary_dfs[f_k4]
    donor_pri = cal["injection_audit"]["donor_pri_sid"]
    donor = df_k4[df_k4["source_id"] == donor_pri].iloc[0]

    im_h = t_imgs[tk4["cut_idx"]].astype(float)
    dq_h = t_dqs[tk4["cut_idx"]]
    im_d_raw = c_imgs[int(donor["cut_idx"])].astype(float)
    dq_d = c_dqs[int(donor["cut_idx"])]
    ny, nx = im_d_raw.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    xc_d, yc_d = float(donor["xc"]), float(donor["yc"])
    ann_d = (np.hypot(xx - xc_d, yy - yc_d) >= 10.0) & (np.hypot(xx - xc_d, yy - yc_d) <= 15.0) & (dq_d == 0)
    im_d = im_d_raw - float(np.median(im_d_raw[ann_d]))
    rr_d = np.hypot(xx - xc_d, yy - yc_d)
    win_d = np.where(rr_d <= 8.0, 1.0, np.where(rr_d <= 10.0, 0.5 * (1.0 + np.cos(math.pi * (rr_d - 8.0) / 2.0)), 0.0))
    im_d_clean = im_d * win_d

    scale_d_to_h = float(tk4["flux"]) / float(donor["flux"])
    eps_p = 0.01
    x0c, y0c = float(tk4["x_chip"]), float(tk4["y_chip"])
    ra0, dec0 = m5c.zpx_pix_to_sky(zpx_by_exp[f_k4], np.array([x0c, x0c + eps_p, x0c]), np.array([y0c, y0c, y0c + eps_p]))
    xi_j, eta_j = m5c.sky_to_tangent_mas(ra0, dec0)
    J = np.array([[(xi_j[1] - xi_j[0]) / eps_p, (xi_j[2] - xi_j[0]) / eps_p],
                  [(eta_j[1] - eta_j[0]) / eps_p, (eta_j[2] - eta_j[0]) / eps_p]], dtype=float)
    Jinv = np.linalg.inv(J)

    rhos = (0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 1.00)
    pas = tuple(range(0, 360, 30))
    dks = (2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0)
    t_inj_rows = []
    for rho in rhos:
        for pa in pas:
            dxi_c = rho * 1000.0 * math.sin(math.radians(pa))
            deta_c = rho * 1000.0 * math.cos(math.radians(pa))
            dx_c, dy_c = Jinv @ np.array([dxi_c, deta_c])
            comp_unit = map_coordinates(
                im_d_clean, [yy - (tk4["yc"] + dy_c) + yc_d, xx - (tk4["xc"] + dx_c) + xc_d],
                order=3, mode="constant", cval=0.0,
            ) * scale_d_to_h
            u_pa = np.array([math.sin(math.radians(pa)), math.cos(math.radians(pa))])
            for dk in dks:
                c_rat = 10.0 ** (-0.4 * dk)
                theo_p = (c_rat / (1.0 + c_rat)) * rho * 1000.0
                theo_m = (c_rat / (1.0 - c_rat)) * rho * 1000.0
                for sgn, theo in [(+1, theo_p), (-1, theo_m)]:
                    im_inj = np.minimum(im_h + sgn * c_rat * comp_unit, 1320.0).astype(np.float32)
                    fit = m5g.fit_epsf_variant(
                        im_inj, dq_h, tk4["x_pred_cut"], tk4["y_pred_cut"],
                        tk4["x_zpx_0idx"], tk4["y_zpx_0idx"],
                        primary_epsfs[f_k4], sat_thresh=650.0, spatial=True, dilate_sat=False, r_max=8.0,
                    )
                    if not fit["ok"]:
                        continue
                    d_en = J @ np.array([fit["xc"] - tk4["xc"], fit["yc"] - tk4["yc"]])
                    pull_par = float(np.dot(d_en, sgn * u_pa))
                    t_inj_rows.append({
                        "rho_as": rho, "pa_deg": pa, "delta_K": dk, "sign": sgn,
                        "theo_mas": theo, "pull_par_mas": pull_par, "eta": pull_par / max(theo, 1e-6),
                        "d_xi_mas": float(d_en[0]), "d_eta_mas": float(d_en[1]),
                    })
    t_inj_df = pd.DataFrame(t_inj_rows)
    t_inj_df.to_csv(RESULTS_DIR / "target_signed_injections_KXs_im4.csv", index=False)

    # 6. Power & Benchmark Table (Achieved 2-exp KXs vs Projected 12-exp Ceiling vs Earlier Work)
    # Note: Earlier irpos211 achieved (4.80, 4.36) mas (P3) / (6.26, 6.10) mas (P2); wfcam06 K06 achieved (6.84, 6.23) mas.
    # For NEWFIRM KXs:
    # - Achieved Tier 1A (1 im4 + 1 im3): CAL_COMB PRI = (14.3, 12.7) mas (im4 alone = (13.1, 12.1) mas, BRIGHT im4 = (8.9, 11.1) mas).
    # - Projected 12-exp (8 im4 + 4 im3) ceiling:
    #     (a) Optimistic uncorrelated (r=0): ~10 / sqrt(8) combined with 4x25 -> ~3.4 mas/axis
    #     (b) Realistic empirically correlated (using r_43 = +0.54 measured across im4 vs im3!):
    #         sigma_12_corr = sigma_1 * sqrt((1 + (N-1)*r)/N) -> ~10.0 * sqrt((1 + 7*0.54)/8) = ~7.7 mas/axis!
    s_ach = cal["per_band_combined"]["KXs"]["sig_comb_pri_mas"]  # (14.3, 12.7) mas
    s_im4 = cal["per_exposure"][f_k4]["sig_pri_mas"]              # (13.1, 12.1) mas
    k_tgt = sens_df[(sens_df["variant"] == "V0_primary_E2_650_P3") & (sens_df["band"] == "KXs")].iloc[0]

    power_rows = []
    pos_only = t_inj_df[t_inj_df["sign"] == +1]
    neg_only = t_inj_df[t_inj_df["sign"] == -1]
    for dk in (2.5, 3.0, 3.5, 4.0, 4.5, 5.0):
        for rho in (0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.80, 1.00):
            sp = pos_only[(pos_only["delta_K"] == dk) & (pos_only["rho_as"] == rho)]
            sm = neg_only[(neg_only["delta_K"] == dk) & (neg_only["rho_as"] == rho)]
            p2_ach, p3_ach, p3_proj_corr, p3_proj_uncorr = [], [], [], []
            dchi2_list = []
            for _, row in sp.iterrows():
                mx, my = row["d_xi_mas"], row["d_eta_mas"]
                # Achieved (14.3, 12.7) mas, dof=20
                p2_ach.append(hotelling_power(mx, my, s_ach[0], s_ach[1], 0.0, 20, alpha=0.0455))
                p3_ach.append(hotelling_power(mx, my, s_ach[0], s_ach[1], 0.0, 20, alpha=0.0027))
                # Projected 12-exp realistic correlated (~7.7 mas/axis) & optimistic uncorrelated (~3.5 mas/axis)
                p3_proj_corr.append(hotelling_power(mx, my, 7.7, 7.7, 0.0, 20, alpha=0.0027))
                p3_proj_uncorr.append(hotelling_power(mx, my, 3.5, 3.5, 0.0, 20, alpha=0.0027))
                # Signed target delta chi2 = chi2(obs - mu) - chi2(obs)
                c0 = (k_tgt["off_xi_mas"] / s_ach[0]) ** 2 + (k_tgt["off_eta_mas"] / s_ach[1]) ** 2
                c1 = ((k_tgt["off_xi_mas"] - mx) / s_ach[0]) ** 2 + ((k_tgt["off_eta_mas"] - my) / s_ach[1]) ** 2
                dchi2_list.append(c1 - c0)
            power_rows.append({
                "delta_K": dk, "rho_as": rho,
                "pull_plus_mas": round(float(sp["pull_par_mas"].mean()), 2),
                "pull_minus_mas": round(float(sm["pull_par_mas"].mean()), 2),
                "eta_plus": round(float(sp["eta"].median()), 3),
                "eta_minus": round(float(sm["eta"].median()), 3),
                "P2s_achieved_2exp": round(100.0 * float(np.mean(p2_ach)), 1),
                "P3s_achieved_2exp": round(100.0 * float(np.mean(p3_ach)), 1),
                "P3s_proj12_corr7p7": round(100.0 * float(np.mean(p3_proj_corr)), 1),
                "P3s_proj12_uncorr3p5": round(100.0 * float(np.mean(p3_proj_uncorr)), 1),
                "target_dchi2_min": round(float(np.min(dchi2_list)), 2),
                "target_dchi2_med": round(float(np.median(dchi2_list)), 2),
                "target_dchi2_max": round(float(np.max(dchi2_list)), 2),
            })
    pwr_df = pd.DataFrame(power_rows)
    pwr_df.to_csv(RESULTS_DIR / "target_companion_power_grid.csv", index=False)

    print("\n=== TARGET KXs COMPANION POWER SUMMARY (delta_K = 3.0, 4.0, 5.0) ===")
    print(pwr_df[pwr_df["delta_K"].isin([3.0, 4.0, 5.0])].to_string(index=False))

    # Save master JSON summary
    master = {
        "target_id": TGT_ID,
        "epoch_utc": "2015-03-09",
        "gaia_ref_epoch_tcb": "J2017.5 (MJD 57936.375)",
        "target_saturation_verified": tgt_sat_rows,
        "primary_results_by_band": sens_df[sens_df["variant"].isin(["V0_primary_E2_650_P3", "V0b_primary_cons_boot84", "V1_im4_only", "V2_im3_only", "V9_naive_C1_moffat_P3"])].to_dict(orient="records"),
        "crossband_results": xb_rows,
    }
    (RESULTS_DIR / "target_unblind_summary.json").write_text(json.dumps(master, indent=2) + "\n")
    print("\nSaved target_unblind_summary.json, target_sensitivity_matrix.csv, target_crossband_offsets.csv, target_companion_power_grid.csv")


if __name__ == "__main__":
    main()
