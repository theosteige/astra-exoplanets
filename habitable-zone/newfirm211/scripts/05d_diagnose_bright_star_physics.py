"""
Step 5d: Deep physical diagnosis of the coherent -20 to -93 mas d_eta (+Y) bright-star
astrometric bias on NEWFIRM im3 & im4 (strictly NON-TARGET cutouts, zero network!).
Checks:
1. Continuous trend of (d_xi, d_eta) vs peak_raw (100..1500 cps) & magnitude (m=10..16).
2. 2D PSF asymmetry (I(+dy) - I(-dy) and I(+dx) - I(-dx)) of faint linear stars vs
   bright saturated stars — is the linear PSF itself asymmetric (coma/guiding) so
   clipping the peak shifts the centroid, OR is there an asymmetric saturated wing/trail?
3. CD matrix orientation of im3 vs im4 (detector Y vs sky Dec!).
4. Cross-band (KXs - JX, KXs - HX, HX - JX) residuals on linear vs bright matched-flux stars!
5. Positive-control binary recovery check on the 0.348" Gaia pair (661185514867704320/448).
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import numpy as np
import pandas as pd

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib
m5c = importlib.import_module("05c_exact_zpx_and_bright_astrom_test")

DATA_DIR = Path("newfirm211/data")
RAW_META = Path("newfirm211/raw_meta")
RESULTS_DIR = Path("newfirm211/results")


def main():
    cat = pd.read_csv(DATA_DIR / "frozen_control_catalog.csv")
    idx_df = pd.read_csv(DATA_DIR / "control_cutouts_tier1a_probe_index.csv")
    npz = np.load(DATA_DIR / "control_cutouts_tier1a_probe.npz")
    imgs, dqs = npz["imgs"], npz["dqs"]
    parsed = json.loads((RAW_META / "02_parsed_headers_sanitized.json").read_text())
    cat_map = cat.set_index("source_id")

    print("=== CHIP ORIENTATION (CD MATRIX) im3 vs im4 ===")
    for fname, sub in idx_df.groupby("archive_name"):
        chip = sub["chip"].iloc[0]
        hc = parsed[fname]["hdus"][chip[-1]]
        print(f"  {fname} ({sub['filter'].iloc[0]:3s} {chip}, det={hc.get('DETECTOR')}): "
              f"CD11={float(hc['CD1_1']):+.2e}, CD12={float(hc['CD1_2']):+.2e}, "
              f"CD21={float(hc['CD2_1']):+.2e}, CD22={float(hc['CD2_2']):+.2e}")

    # Recompute exact ZPX residuals for all 660 cutouts with C1
    all_rows = []
    for fname, sub in idx_df.groupby("archive_name"):
        chip = sub["chip"].iloc[0]
        band = sub["filter"].iloc[0]
        hidx = chip[-1]
        zpx = m5c.parse_zpx_from_headers(parsed[fname]["hdus"]["0"], parsed[fname]["hdus"][hidx])
        mjd_mid = float(sub["mjd_obs"].iloc[0]) + 0.5 * float(sub["exptime"].iloc[0]) / 86400.0
        csub = cat[cat["source_id"].isin(sub["source_id"])].copy()
        gp = m5c.propagate_gaia_dr4_sky_and_tangent(csub, mjd_mid)
        xp, yp = m5c.zpx_sky_to_pix(zpx, gp["ra_ep"].to_numpy(), gp["dec_ep"].to_numpy())
        gp["x_zpx_0idx"], gp["y_zpx_0idx"] = xp, yp
        gmap = gp.set_index("source_id")

        erows = []
        for i, r in sub.iterrows():
            sid = int(r["source_id"])
            g = gmap.loc[sid]
            xpc = float(g["x_zpx_0idx"]) - float(r["x_origin"])
            ypc = float(g["y_zpx_0idx"]) - float(r["y_origin"])
            m1 = m5c.fit_moffat_at(imgs[i], dqs[i], xpc, ypc, mask_dq=False, sat_thresh=None)
            crow = cat_map.loc[sid]
            row = {
                "cut_idx": i, "archive_name": fname, "filter": band, "chip": chip,
                "source_id": sid, "role": r["role"], "bp_rp": float(crow["bp_rp"]) if pd.notna(crow["bp_rp"]) else np.nan,
                "mag_pred": float(crow[f"{band[0]}_pred"]),
                "x_origin": int(r["x_origin"]), "y_origin": int(r["y_origin"]),
                "x_pred_cut": xpc, "y_pred_cut": ypc,
                "xi_gaia_mas": float(g["xi_gaia_mas"]), "eta_gaia_mas": float(g["eta_gaia_mas"]),
            }
            row.update(m1)
            if m1["ok"]:
                xc_chip = r["x_origin"] + m1["xc"]
                yc_chip = r["y_origin"] + m1["yc"]
                ra_z, dec_z = m5c.zpx_pix_to_sky(zpx, np.array([xc_chip]), np.array([yc_chip]))
                xi_z, eta_z = m5c.sky_to_tangent_mas(ra_z, dec_z)
                row["x_chip"], row["y_chip"] = xc_chip, yc_chip
                row["d_xi_zpx"] = row["xi_gaia_mas"] - float(xi_z[0])
                row["d_eta_zpx"] = row["eta_gaia_mas"] - float(eta_z[0])
                # Compute wing centroid asymmetry: compare flux-weighted centroid in core r<=2 vs annulus 2.5<=r<=5.5
                ny, nx = imgs[i].shape
                yy, xx = np.mgrid[0:ny, 0:nx]
                dx = xx - m1["xc"]
                dy = yy - m1["yc"]
                rr = np.hypot(dx, dy)
                net = np.maximum(imgs[i] - m1["sky"], 0.0)
                w_ring = (rr >= 2.5) & (rr <= 5.5) & (dqs[i] == 0)
                if w_ring.sum() > 5 and net[w_ring].sum() > 0:
                    row["wing_dx_mas"] = float(np.sum(dx[w_ring] * net[w_ring]) / np.sum(net[w_ring]) * 400.0)
                    row["wing_dy_mas"] = float(np.sum(dy[w_ring] * net[w_ring]) / np.sum(net[w_ring]) * 400.0)
                else:
                    row["wing_dx_mas"], row["wing_dy_mas"] = np.nan, np.nan
            erows.append(row)

        edf = pd.DataFrame(erows)
        # Fit P2 on TRAIN linear stars (peak_raw <= 700, peak_snr >= 15, n_dq_nz_5 == 0)
        lin_tr = edf[(edf["role"] == "TRAIN") & edf["ok"] & (edf["peak_raw"] <= 700) & (edf["peak_snr"] >= 15) & (edf["n_dq_nz_5"] == 0)]
        ok_all = edf[edf["ok"]].copy()
        ev = m5c.eval_zpx_residual_plate(lin_tr, ok_all, ok_all, deg=2)
        ok_all["res_xi"] = ev["xi"]["r_au"]
        ok_all["res_eta"] = ev["eta"]["r_au"]
        all_rows.append(ok_all)

    full = pd.concat(all_rows, ignore_index=True)

    print("\n=== RESIDUAL (Gaia - NEWFIRM) & WING ASYMMETRY BY PEAK_RAW BIN (CLEAN TRAIN+AUDIT) ===")
    clean = full[full["role"].isin(["TRAIN", "AUDIT"])].copy()
    bins = [0, 300, 500, 700, 900, 1100, 1300, 2000]
    clean["pbin"] = pd.cut(clean["peak_raw"], bins=bins)
    for (band, chip), sub in clean.groupby(["filter", "chip"]):
        print(f"\n--- {band} {chip} ---")
        g = sub.groupby("pbin", observed=True).agg(
            n=("source_id", "count"),
            mag_med=("mag_pred", "median"),
            med_dxi=("res_xi", "median"),
            med_deta=("res_eta", "median"),
            mad_dxi=("res_xi", lambda s: 1.4826 * np.median(np.abs(s - np.median(s)))),
            mad_deta=("res_eta", lambda s: 1.4826 * np.median(np.abs(s - np.median(s)))),
            wing_dx=("wing_dx_mas", "median"),
            wing_dy=("wing_dy_mas", "median"),
        )
        print(g.to_string())

    # Check pixel stamps of ONE faint linear star and ONE bright saturated star on JX im4
    print("\n=== 9x9 PIXEL STAMP COMPARISON ON JX im4 (NET COUNTS/S) ===")
    j4 = clean[(clean["filter"] == "JX") & (clean["chip"] == "im4")]
    faint_ex = j4[(j4["peak_raw"].between(450, 650)) & (j4["n_dq_nz_5"] == 0)].iloc[0]
    bright_ex = j4[j4["mag_pred"].between(11.9, 12.1)].iloc[0]
    for tag, ex in [("FAINT LINEAR", faint_ex), ("BRIGHT MATCHED-FLUX (J~12.0)", bright_ex)]:
        im = imgs[int(ex["cut_idx"])] - ex["sky"]
        ix, iy = int(round(ex["xc"])), int(round(ex["yc"]))
        st = im[iy - 4 : iy + 5, ix - 4 : ix + 5]
        print(f"\n{tag}: sid={int(ex['source_id'])}, mag={ex['mag_pred']:.2f}, peak_raw={ex['peak_raw']:.1f}, "
              f"res=({ex['res_xi']:+.1f}, {ex['res_eta']:+.1f}) mas, wing_d=({ex['wing_dx_mas']:+.1f}, {ex['wing_dy_mas']:+.1f}) mas")
        # Print rows from y+4 (top, +Dec) down to y-4 (bottom, -Dec)
        for dy in range(4, -5, -1):
            row_vals = st[4 + dy, :]
            print(f"  dy={dy:+d}: " + " ".join(f"{v:6.1f}" for v in row_vals))

    # Cross-band check on im4 and im3: KXs - JX and KXs - HX!
    print("\n=== SAME-NIGHT CROSS-BAND RESIDUAL DIFFERENCES (KXs - JX) & (KXs - HX) ON MATCHED STARS ===")
    for chip in ("im4", "im3"):
        sc = clean[clean["chip"] == chip]
        piv = sc.pivot_table(index=["source_id", "role", "bp_rp"], columns="filter",
                             values=["res_xi", "res_eta", "peak_raw", "mag_pred"])
        for b1, b2 in [("KXs", "JX"), ("KXs", "HX"), ("HX", "JX")]:
            dxi = piv[("res_xi", b1)] - piv[("res_xi", b2)]
            deta = piv[("res_eta", b1)] - piv[("res_eta", b2)]
            pmax = np.maximum(piv[("peak_raw", b1)], piv[("peak_raw", b2)])
            valid = dxi.notna() & deta.notna()
            lin_m = valid & (pmax <= 750)
            sat_m = valid & (pmax > 1000)
            print(
                f"  {chip} {b1}-{b2}: "
                f"LIN(N={lin_m.sum():2d}) med=({dxi[lin_m].median():+5.1f},{deta[lin_m].median():+5.1f}) "
                f"RMS=({np.sqrt(np.mean(dxi[lin_m]**2)):4.1f},{np.sqrt(np.mean(deta[lin_m]**2)):4.1f}) | "
                f"SAT(N={sat_m.sum():2d}) med=({dxi[sat_m].median():+5.1f},{deta[sat_m].median():+5.1f}) "
                f"RMS=({np.sqrt(np.mean(dxi[sat_m]**2)):4.1f},{np.sqrt(np.mean(deta[sat_m]**2)):4.1f}) mas"
            )

    # Check positive controls!
    print("\n=== BLIND POSITIVE CONTROLS (TIER 1A PROBE) ===")
    pos = full[full["role"].isin(["POSITIVE_PAIR", "POSITIVE_RUWE"])].sort_values(["role", "source_id", "filter", "chip"])
    print(pos[["source_id", "role", "filter", "chip", "mag_pred", "peak_raw", "fwhm_as", "res_xi", "res_eta"]].to_string(index=False))


if __name__ == "__main__":
    main()
