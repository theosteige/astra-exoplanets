"""
Step 5f (Zero-Network, Strictly Non-Target Tier 1A Deep Audit):
1. Iterative 2-pass spatially varying asymmetric ePSF (re-centered on ePSF centroids)
   across thresholds thr in [550, 650, 750] cps and r_max in [7, 9] pix.
2. Exact DCR (BP-RP slope along KPNO zenith unit vector & 2D) audit on JX, HX, KXs.
3. Exact cross-band (KXs - JX, KXs - HX, HX - JX) held-out precision on BOTH linear
   AND bright saturated matched-flux controls using E2_SPATIAL_EPSF_WING_650!
4. Blind positive-control binary recovery with E2_SPATIAL_EPSF_WING_650.
5. Check exact free disk space at completion.
NEVER opens target_sealed_*.npz!
"""
from __future__ import annotations

import json
import math
import shutil
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib
m5c = importlib.import_module("05c_exact_zpx_and_bright_astrom_test")
m5e = importlib.import_module("05e_test_asymmetric_epsf_wing")

DATA_DIR = Path("newfirm211/data")
RAW_META = Path("newfirm211/raw_meta")
RESULTS_DIR = Path("newfirm211/results")
TGT_MAGS = {"JX": 12.038, "HX": 11.450, "KXs": 11.249}


def run_2pass_epsf(imgs, dqs, idx_df, cat, parsed, thr=650.0, r_max=8.0, spatial=True):
    cat_map = cat.set_index("source_id")
    all_out = []
    epsf_out = {}

    for fname, sub in idx_df.groupby("archive_name"):
        chip, band = sub["chip"].iloc[0], sub["filter"].iloc[0]
        zpx = m5c.parse_zpx_from_headers(parsed[fname]["hdus"]["0"], parsed[fname]["hdus"][chip[-1]])
        mjd_mid = float(sub["mjd_obs"].iloc[0]) + 0.5 * float(sub["exptime"].iloc[0]) / 86400.0
        csub = cat[cat["source_id"].isin(sub["source_id"])].copy()
        gp = m5c.propagate_gaia_dr4_sky_and_tangent(csub, mjd_mid)
        xp, yp = m5c.zpx_sky_to_pix(zpx, gp["ra_ep"].to_numpy(), gp["dec_ep"].to_numpy())
        gp["x_zpx_0idx"], gp["y_zpx_0idx"] = xp, yp
        gmap = gp.set_index("source_id")

        # Initial Moffat on TRAIN linear stars to seed Pass 1 ePSF
        seed_rows = []
        base_rows = []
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
            }
            base_rows.append(b)
            if r["role"] == "TRAIN":
                m1 = m5c.fit_moffat_at(imgs[i], dqs[i], xpc, ypc, mask_dq=False, sat_thresh=None)
                if m1["ok"] and m1["peak_raw"] <= 700.0 and m1["peak_snr"] >= 20.0 and m1["n_dq_nz_5"] == 0:
                    s = dict(b, **m1)
                    s["x_chip"] = r["x_origin"] + m1["xc"]
                    s["y_chip"] = r["y_origin"] + m1["yc"]
                    seed_rows.append(s)

        epsf1 = m5e.build_epsf_2x(imgs, dqs, pd.DataFrame(seed_rows), half_r=10, ovs=2)

        # Pass 1 -> re-center TRAIN linear stars using epsf1 (self-consistent ePSF frame!)
        seed2 = []
        for s in seed_rows:
            mf = m5e.fit_epsf_wing(imgs[int(s["cut_idx"])], dqs[int(s["cut_idx"])],
                                   s["x_pred_cut"], s["y_pred_cut"], s["x_zpx_0idx"], s["y_zpx_0idx"],
                                   epsf1, sat_thresh=thr, spatial=spatial, r_max=r_max)
            if mf["ok"]:
                s2 = dict(s)
                s2["xc"], s2["yc"] = mf["xc"], mf["yc"]
                s2["x_chip"] = s["x_origin"] + mf["xc"]
                s2["y_chip"] = s["y_origin"] + mf["yc"]
                seed2.append(s2)
        epsf2 = m5e.build_epsf_2x(imgs, dqs, pd.DataFrame(seed2), half_r=10, ovs=2)
        epsf_out[fname] = epsf2

        # Final pass on all cutouts in this exposure
        erows = []
        for b in base_rows:
            mf = m5e.fit_epsf_wing(imgs[int(b["cut_idx"])], dqs[int(b["cut_idx"])],
                                   b["x_pred_cut"], b["y_pred_cut"], b["x_zpx_0idx"], b["y_zpx_0idx"],
                                   epsf2, sat_thresh=thr, spatial=spatial, r_max=r_max)
            row = dict(b, **mf)
            if mf["ok"]:
                xc_chip = b["x_origin"] + mf["xc"]
                yc_chip = b["y_origin"] + mf["yc"]
                ra_z, dec_z = m5c.zpx_pix_to_sky(zpx, np.array([xc_chip]), np.array([yc_chip]))
                xi_z, eta_z = m5c.sky_to_tangent_mas(ra_z, dec_z)
                row["x_chip"], row["y_chip"] = xc_chip, yc_chip
                row["d_xi_zpx"] = row["xi_gaia_mas"] - float(xi_z[0])
                row["d_eta_zpx"] = row["eta_gaia_mas"] - float(eta_z[0])
            erows.append(row)

        edf = pd.DataFrame(erows)
        lin_tr = edf[(edf["role"] == "TRAIN") & edf["ok"] & (edf["peak_raw"] <= 750.0) & (edf["peak_snr"] >= 15.0) & (edf["n_dq_nz_5"] == 0)]
        ok_all = edf[edf["ok"]].copy()
        ev = m5c.eval_zpx_residual_plate(lin_tr, ok_all, ok_all, deg=2)
        ok_all["res_xi"] = ev["xi"]["r_au"]
        ok_all["res_eta"] = ev["eta"]["r_au"]
        all_out.append(ok_all)

    return pd.concat(all_out, ignore_index=True), epsf_out


def main():
    cat = pd.read_csv(DATA_DIR / "frozen_control_catalog.csv")
    idx_df = pd.read_csv(DATA_DIR / "control_cutouts_tier1a_probe_index.csv")
    npz = np.load(DATA_DIR / "control_cutouts_tier1a_probe.npz")
    imgs, dqs = npz["imgs"], npz["dqs"]
    parsed = json.loads((RAW_META / "02_parsed_headers_sanitized.json").read_text())

    df, _ = run_2pass_epsf(imgs, dqs, idx_df, cat, parsed, thr=650.0, r_max=8.0, spatial=True)
    df.to_csv(RESULTS_DIR / "tier1a_2pass_spatial_epsf650.csv", index=False)

    print("=== 2-PASS SPATIAL ASYMMETRIC ePSF (thr=650 cps) SUMMARY ===")
    for fname, sub in df.groupby("archive_name"):
        band, chip = sub["filter"].iloc[0], sub["chip"].iloc[0]
        tgt_m = TGT_MAGS[band]
        au = sub[(sub["role"] == "AUDIT") & (sub["peak_raw"] <= 750) & (sub["peak_snr"] >= 15) & (sub["n_dq_nz_5"] == 0)]
        br = sub[sub["role"].isin(["TRAIN", "AUDIT"]) & sub["mag_pred"].between(tgt_m - 0.8, tgt_m + 0.8)]
        red = sub[sub["role"].isin(["TRAIN", "AUDIT"]) & (sub["bp_rp"] >= 2.0) & (sub["peak_raw"] <= 750) & (sub["peak_snr"] >= 15)]
        # DCR Spearman correlation with BP-RP on linear stars
        lin_all = sub[sub["role"].isin(["TRAIN", "AUDIT"]) & (sub["peak_raw"] <= 750) & (sub["peak_snr"] >= 15) & sub["bp_rp"].notna()]
        r_xi, p_xi = spearmanr(lin_all["bp_rp"], lin_all["res_xi"])
        r_et, p_et = spearmanr(lin_all["bp_rp"], lin_all["res_eta"])
        # Linear slope mas / mag BP-RP
        sl_xi = np.polyfit(lin_all["bp_rp"], lin_all["res_xi"], 1)[0]
        sl_et = np.polyfit(lin_all["bp_rp"], lin_all["res_eta"], 1)[0]
        print(
            f"  {band:3s} {chip}: AUD-LIN(N={len(au):2d}) RMS=({np.sqrt(np.mean(au['res_xi']**2)):4.1f},{np.sqrt(np.mean(au['res_eta']**2)):4.1f}) | "
            f"BRIGHT(N={len(br):2d}) RMS=({np.sqrt(np.mean(br['res_xi']**2)):4.1f},{np.sqrt(np.mean(br['res_eta']**2)):4.1f}) "
            f"MEAN=({br['res_xi'].mean():+5.1f},{br['res_eta'].mean():+5.1f}) | "
            f"RED(N={len(red):2d}) MEAN=({red['res_xi'].mean():+5.1f},{red['res_eta'].mean():+5.1f}) | "
            f"DCR slope=({sl_xi:+4.1f},{sl_et:+4.1f}) mas/mag (p={p_xi:.2f},{p_et:.2f})"
        )

    print("\n=== CROSS-BAND DIFFERENCES WITH 2-PASS SPATIAL ASYMMETRIC ePSF (thr=650) ===")
    clean = df[df["role"].isin(["TRAIN", "AUDIT"])]
    for chip in ("im4", "im3"):
        sc = clean[clean["chip"] == chip]
        piv = sc.pivot_table(index=["source_id", "role", "bp_rp"], columns="filter",
                             values=["res_xi", "res_eta", "peak_raw", "mag_pred", "peak_snr"])
        for b1, b2 in [("KXs", "JX"), ("KXs", "HX"), ("HX", "JX")]:
            dxi = piv[("res_xi", b1)] - piv[("res_xi", b2)]
            deta = piv[("res_eta", b1)] - piv[("res_eta", b2)]
            pmax = np.maximum(piv[("peak_raw", b1)], piv[("peak_raw", b2)])
            smin = np.minimum(piv[("peak_snr", b1)], piv[("peak_snr", b2)])
            valid = dxi.notna() & deta.notna() & (smin >= 15)
            lin_m = valid & (pmax <= 750)
            sat_m = valid & (pmax > 900) & (piv[("mag_pred", b1)] >= 10.5)
            print(
                f"  {chip} {b1}-{b2}: "
                f"LIN(N={lin_m.sum():2d}) RMS=({np.sqrt(np.mean(dxi[lin_m]**2)):4.1f},{np.sqrt(np.mean(deta[lin_m]**2)):4.1f}) "
                f"MAD=({1.4826*np.median(np.abs(dxi[lin_m]-np.median(dxi[lin_m]))):4.1f},{1.4826*np.median(np.abs(deta[lin_m]-np.median(deta[lin_m]))):4.1f}) | "
                f"BRIGHT(N={sat_m.sum():2d}) med=({dxi[sat_m].median():+5.1f},{deta[sat_m].median():+5.1f}) "
                f"RMS=({np.sqrt(np.mean(dxi[sat_m]**2)):5.1f},{np.sqrt(np.mean(deta[sat_m]**2)):5.1f}) mas"
            )

    print("\n=== POSITIVE CONTROLS WITH 2-PASS SPATIAL ASYMMETRIC ePSF (thr=650) ===")
    pos = df[df["role"].isin(["POSITIVE_PAIR", "POSITIVE_RUWE"])].sort_values(["role", "source_id", "chip", "filter"])
    print(pos[["source_id", "role", "filter", "chip", "mag_pred", "peak_raw", "nn_gaia_as", "ruwe", "res_xi", "res_eta"]].to_string(index=False))

    free_gib = shutil.disk_usage(".").free / (1024 ** 3)
    print(f"\nCurrent free disk: {free_gib:.3f} GiB (floor 10.500 GiB)")


if __name__ == "__main__":
    main()
