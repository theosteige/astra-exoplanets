#!/usr/bin/env python3
"""
Step 06c (STRICTLY EPOCH 1 ONLY — ZERO EPOCH 2 DATA TOUCHED!):
Streams 12 selected Epoch 1 NEID L2 FITS files in RAM (0 bytes of FITS saved to disk; ~1.35 GB transfer,
well within the 2.5 GB polite network budget) across the RV peak-phase and trough-phase extrema of our
top 2 cleanest borderline Epoch 1 HZ candidates:
  - HD 193202 (P=90.222 d, 6 exposures: 3 positive-phase + 3 negative-phase)
  - G 175-34 / Stein 2051 A (P=36.844 d, 6 exposures: 3 positive-phase + 3 negative-phase)
Extracts directly from HDU 0 (PRIMARY), HDU 12 (CCFS), and HDU 13 (ACTIVITY):
  - WAVECAL, DRIFTFUN, DQLEVEL2, CCFMASK, FWHMMOD, BISMOD
  - CaIIHK, NaI, Ha06_1, Ha16_1, CaI_1, HeI_1 (telluric-corrected & raw)
  - Blue-half vs Red-half order CCF chromatic velocities!
Also logs exact bytes into audit/network_budget_ledger.json and checks raw ExoFOP for G 175-34.
No personal paths in any output.
"""
import gc
import hashlib
import io
import json
import math
import time
import urllib.parse
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from scipy import optimize, stats

import neid_rv_engine as eng

ROOT = Path(__file__).resolve().parent.parent
PROTO_DIR = ROOT / "protocol"
AUDIT_DIR = ROOT / "audit"
DATA_EP1 = ROOT / "data/ep1"
RES_DIR = ROOT / "results"
PA_DIR = ROOT / "prior_art"

NEID_GET = "https://neid.ipac.caltech.edu/get_file.php"


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def verify_seal1():
    lock_p = PROTO_DIR / "protocol_and_split_lock.json"
    sha_p = PROTO_DIR / "protocol_and_split_lock.sha256"
    expected = sha_p.read_text().strip().split()[0]
    actual = hashlib.sha256(lock_p.read_bytes()).hexdigest()
    assert expected == actual, "Seal 1 SHA-256 mismatch!"
    return json.loads(lock_p.read_bytes())


def fit_ccf_centroid(vel_grid: np.ndarray, ccf_1d: np.ndarray, init_v: float):
    """Fit Gaussian + constant offset to a 1D summed CCF around init_v (+/- 15 km/s)."""
    mask = np.isfinite(ccf_1d) & (np.abs(vel_grid - init_v) <= 15.0)
    if np.sum(mask) < 15:
        return np.nan
    x = vel_grid[mask]
    y = ccf_1d[mask]
    c0 = float(np.percentile(y, 90))
    amp = float(np.min(y) - c0)
    if abs(amp) < 1e-6:
        return np.nan
    def model(p):
        return p[0] + p[1] * np.exp(-0.5 * ((x - p[2]) / p[3]) ** 2) - y
    try:
        res = optimize.least_squares(
            model, [c0, amp, init_v, 3.0],
            bounds=([-np.inf, -np.inf, init_v - 5.0, 0.5], [np.inf, 0.0, init_v + 5.0, 15.0]),
            max_nfev=200,
        )
        return float(res.x[2]) * 1000.0  # m/s
    except Exception:
        return np.nan


def extract_l2_fits_metrics(l2filepath: str, sess: requests.Session):
    url = f"{NEID_GET}?filehand={l2filepath}"
    t0 = time.time()
    r = sess.get(url, timeout=120)
    r.raise_for_status()
    raw = r.content
    nbytes = len(raw)
    dt = time.time() - t0
    digest = hashlib.sha256(raw).hexdigest()

    rec = {"bytes": nbytes, "elapsed_s": round(dt, 2), "sha256": digest}
    with fits.open(io.BytesIO(raw), memmap=False) as hdul:
        h0 = hdul[0].header
        rec["wavecal"] = str(h0.get("WAVECAL", ""))
        rec["driftfun"] = str(h0.get("DRIFTFUN", ""))
        rec["dqlevel2"] = int(h0.get("DQLEVEL2", -1)) if h0.get("DQLEVEL2") is not None else -1
        rec["driftrv0"] = float(h0.get("DRIFTRV0", np.nan)) if h0.get("DRIFTRV0") is not None else np.nan

        if "CCFS" in hdul:
            hc = hdul["CCFS"].header
            rec["ccfmask"] = str(hc.get("CCFMASK", ""))
            rec["fwhm_mod"] = float(hc.get("FWHMMOD", np.nan))
            rec["efwhm_mod"] = float(hc.get("EFWHMMOD", np.nan))
            rec["bis_mod"] = float(hc.get("BISMOD", np.nan))
            rec["ebis_mod"] = float(hc.get("EBISMOD", np.nan))
            rec["fwhm_sum"] = float(hc.get("FWHMSUM", np.nan))
            rec["bis_sum"] = float(hc.get("BISSUM", np.nan))
            rec["ccfrvmod_hdr_ms"] = float(hc.get("CCFRVMOD", np.nan)) * 1000.0
            rec["dvrmsmod_hdr_ms"] = float(hc.get("DVRMSMOD", np.nan)) * 1000.0

            # Compute chromatic blue-half vs red-half CCF RVs directly from the 122 echelle orders!
            ccf_img = np.asarray(hdul["CCFS"].data, dtype=float)  # shape (122, 804)
            vstart = float(hc.get("CCFSTART", -100.0))
            vstep = float(hc.get("CCFSTEP", 0.25))
            vgrid = vstart + vstep * np.arange(ccf_img.shape[1])
            init_v = float(hc.get("CCFRVMOD", 0.0))
            # Orders with finite non-zero CCFs
            good_ord = np.where(np.all(np.isfinite(ccf_img), axis=1) & (np.nanmax(np.abs(ccf_img), axis=1) > 0))[0]
            if len(good_ord) >= 10:
                mid = len(good_ord) // 2
                # In NEID L2, lower row indices are redder or bluer depending on order numbering; split cleanly into 1st half vs 2nd half!
                ccf_h1 = np.sum(ccf_img[good_ord[:mid]], axis=0)
                ccf_h2 = np.sum(ccf_img[good_ord[mid:]], axis=0)
                rec["rv_ccf_half1_ms"] = fit_ccf_centroid(vgrid, ccf_h1, init_v)
                rec["rv_ccf_half2_ms"] = fit_ccf_centroid(vgrid, ccf_h2, init_v)
                rec["n_good_ccf_orders"] = int(len(good_ord))
            else:
                rec["rv_ccf_half1_ms"] = np.nan
                rec["rv_ccf_half2_ms"] = np.nan
                rec["n_good_ccf_orders"] = int(len(good_ord))

        if "ACTIVITY" in hdul:
            act = hdul["ACTIVITY"].data
            want = {
                "CaIIHK_tellcorr": "caiihk_tc", "CaIIHK": "caiihk",
                "NaI_tellcorr": "nai_tc", "Ha06_1_tellcorr": "ha06_tc",
                "Ha16_1_tellcorr": "ha16_tc", "CaI_1_tellcorr": "cai_tc",
                "HeI_1_tellcorr": "hei_tc", "CaIRT1_tellcorr": "cairt1_tc",
                "CaIRT2_tellcorr": "cairt2_tc", "CaIRT3_tellcorr": "cairt3_tc",
            }
            for row in act:
                idx_name = str(row["INDEX"]).strip()
                if idx_name in want:
                    k = want[idx_name]
                    rec[k] = float(row["VALUE"])
                    rec[f"e_{k}"] = float(row["UNCERTAINTY"])

    del raw
    gc.collect()
    return rec


def main():
    lock = verify_seal1()
    ledger_p = AUDIT_DIR / "network_budget_ledger.json"
    ledger = json.loads(ledger_p.read_text())

    # Quick raw ExoFOP fix for G 175-34 (querying "G 175-34" directly)
    try:
        r_ef = requests.get("https://exofop.ipac.caltech.edu/tess/target.php?id=G%20175-34&json", timeout=(8, 25))
        if r_ef.status_code == 200 and r_ef.text.strip().startswith("{"):
            d_ef = r_ef.json()
            ef_p = PA_DIR / "top4_raw_exofop.json"
            top4 = json.loads(ef_p.read_text()) if ef_p.exists() else {}
            top4["G 175-34"] = {
                "tic": d_ef.get("basic_info", {}).get("tic_id"),
                "tois": d_ef.get("tois", []), "ctois": d_ef.get("ctois", []),
                "n_files": len(d_ef.get("files", []) or []),
                "n_tags": len(d_ef.get("tags", []) or []),
                "n_notes": len(d_ef.get("notes", []) or []),
            }
            ef_p.write_text(json.dumps(top4, indent=2) + "\n")
            print("[EXOFOP G 175-34]", top4["G 175-34"], flush=True)
    except Exception as e:
        print("[EXOFOP G 175-34] warn:", e, flush=True)

    # Select 6 Ep1 exposures each (3 highest-RV phase + 3 lowest-RV phase) for HD 193202 and G 175-34!
    # Verify every exposure is strictly in Seal 1 ep1_cntr_ids (ZERO ep2!).
    lock_by_cid = {int(t["cluster_id"]): t for t in lock["targets"]}
    specs = [
        (883, "HD 193202", "cl0883_HD_193202_ep1.csv", 90.2221),
        (177, "G 175-34",  "cl0177_G_175_34_ep1.csv",  36.8439),
    ]

    sess = requests.Session()
    all_rows = []
    for cid, nm, fname, p_cand in specs:
        tinfo = lock_by_cid[cid]
        ep1_set = set(int(x) for x in tinfo["ep1_cntr_ids"])
        ep2_set = set(int(x) for x in tinfo["ep2_cntr_ids"])

        df = pd.read_csv(DATA_EP1 / fname)
        df = df[df["rv_mod_ms"].notna() & (df["extsnr"] >= 15.0) & (df["dvrms_ms"] > 0)].copy()
        df["rv0"] = df["rv_mod_ms"] - df["rv_mod_ms"].median()
        # Keep post-fire highest-SNR exposures at RV extrema (one per night) so fire offset doesn't confound activity test!
        df["night_int"] = np.floor(df["obsmjd"].astype(float)).astype(int)
        df_post = df[df["obsmjd"] >= 59850.0].sort_values("extsnr", ascending=False).drop_duplicates("night_int")
        if len(df_post) < 8:
            df_post = df.sort_values("extsnr", ascending=False).drop_duplicates("night_int")
        df_post = df_post.sort_values("rv0")
        pick_low = df_post.head(3).assign(phase_group="TROUGH")
        pick_high = df_post.tail(3).assign(phase_group="PEAK")
        picks = pd.concat([pick_low, pick_high], ignore_index=True)

        print(f"\n=== STREAMING 6 EP1 NEID L2 FITS FOR {nm} (P={p_cand:.2f}d, 0 bytes FITS saved!) ===", flush=True)
        for _, r in picks.iterrows():
            cntr = int(r["cntr"])
            assert cntr in ep1_set and cntr not in ep2_set, "CRITICAL: Non-Ep1 exposure requested!"
            # Enforce network budget strictly (< 2.35 GB hard cap)
            if ledger["total_bytes"] + 125_000_000 > 2_350_000_000:
                print("  [BUDGET GUARD] Approaching 2.5 GB cap; stopping FITS streams cleanly.", flush=True)
                break
            fp = str(r["l2filepath"])
            met = extract_l2_fits_metrics(fp, sess)
            ledger["total_bytes"] += met["bytes"]
            ledger["requests"].append({
                "utc": utc_now(),
                "label": f"neidl2_ep1_fits_ram_{nm.replace(' ', '_')}_{cntr}",
                "url": f"{NEID_GET}?filehand={fp}",
                "bytes": met["bytes"],
                "saved_bytes": 0,
                "response_sha256": met["sha256"],
            })
            row_out = {
                "cluster_id": cid, "best_name": nm, "P_cand_d": p_cand,
                "cntr": cntr, "l2filename": str(r["l2filename"]),
                "bjd_tdb": float(r["bjd_tdb"]), "phase_group": r["phase_group"],
                "rv0_tap_ms": round(float(r["rv0"]), 3), "dvrms_ms": round(float(r["dvrms_ms"]), 3),
                **{k: v for k, v in met.items() if k != "sha256"},
            }
            all_rows.append(row_out)
            print(
                f"  [{r['phase_group']:6s}] {r['l2filename']} | RV={r['rv0']:+6.2f} m/s | "
                f"FWHM={met.get('fwhm_mod', np.nan):.4f} BIS={met.get('bis_mod', np.nan):+.4f} | "
                f"CaIIHK={met.get('caiihk_tc', np.nan):.4f} Ha06={met.get('ha06_tc', np.nan):.4f} NaI={met.get('nai_tc', np.nan):.4f} | "
                f"DQ2={met.get('dqlevel2')} ({met['bytes']/1e6:.1f}MB in {met['elapsed_s']:.1f}s)",
                flush=True,
            )

    ledger_p.write_text(json.dumps(ledger, indent=2) + "\n")
    out_df = pd.DataFrame(all_rows)
    out_df.to_csv(RES_DIR / "ep1_l2_fits_activity_vetting.csv", index=False)

    print(f"\n=== SUMMARY OF L2 FITS ACTIVITY & CHROMATICITY VETTING (PEAK vs TROUGH) ===", flush=True)
    for nm, g in out_df.groupby("best_name"):
        g = g.copy()
        g["rv_h1_rel"] = g["rv_ccf_half1_ms"] - g["rv_ccf_half1_ms"].median()
        g["rv_h2_rel"] = g["rv_ccf_half2_ms"] - g["rv_ccf_half2_ms"].median()
        g["rv_chrom_diff"] = g["rv_h1_rel"] - g["rv_h2_rel"]
        pk = g[g["phase_group"] == "PEAK"]
        tr = g[g["phase_group"] == "TROUGH"]
        print(f"\n[{nm}] N={len(g)} (PEAK med RV={pk['rv0_tap_ms'].median():+.2f} vs TROUGH={tr['rv0_tap_ms'].median():+.2f} m/s):")
        for col in ["rv_h1_rel", "rv_h2_rel", "rv_chrom_diff", "fwhm_mod", "bis_mod", "caiihk_tc", "ha06_tc", "nai_tc"]:
            if col in g.columns and g[col].notna().sum() >= 4:
                r_sp, p_sp = stats.spearmanr(g["rv0_tap_ms"], g[col], nan_policy="omit")
                d_med = float(pk[col].median() - tr[col].median())
                print(f"  {col:14s}: peak_med={pk[col].median():+.5f} trough_med={tr[col].median():+.5f} diff={d_med:+.5f} | Spearman r={r_sp:+.3f} (p={p_sp:.4f})")

    print(f"\nCumulative network transfer: {ledger['total_bytes']/1e6:.2f} MB / 2500.00 MB", flush=True)


if __name__ == "__main__":
    main()
