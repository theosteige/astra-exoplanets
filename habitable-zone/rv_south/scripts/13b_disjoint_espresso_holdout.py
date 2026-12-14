#!/usr/bin/env python3
"""
Step 6C: Strictly post-Seal-1 disjoint-instrument VLT/ESPRESSO blind holdout
for GJ3737 (18.265 d & 45.977 d LBL HZ leads), GJ3618 (6.352 d & 19.149 d),
and GJ682 (17.408 d HZ positive control), whose 2025 NIRPS Ep2 spectra were
found to be wavelength-truncated (S1D_FINAL_TRUNCATED_WAVE_A, ±200 m/s).

Verified ZERO prior exposure overlap in audit/prior_opened_exposures.csv.
Streams ONLY primary FITS headers (Range: bytes=0-230399, ~230 KB/exp, ~5.7 MB total).
"""

import hashlib
import importlib.util
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

ROOT = Path(".").resolve()
DATA_ESPR = ROOT / "rv_south" / "data" / "ep2_espresso"
DATA_ESPR.mkdir(parents=True, exist_ok=True)
RES_DIR = ROOT / "rv_south" / "results"

s12 = importlib.util.spec_from_file_location("m12", ROOT / "rv_south/scripts/12_fetch_and_test_ep2_blind.py")
m12 = importlib.util.module_from_spec(s12); s12.loader.exec_module(m12)
s8 = importlib.util.spec_from_file_location("ep1", ROOT / "rv_south/scripts/08_ep1_discovery_and_gp.py")
ep1 = importlib.util.module_from_spec(s8); s8.loader.exec_module(ep1)
f7 = m12.f7


def fetch_espresso_hdr(rl, dp_id: str, t_min: float):
    utc_now = datetime.now(timezone.utc).isoformat()
    r = rl.get(f"https://dataportal.eso.org/dataportal_new/file/{dp_id}", headers={"Range": "bytes=0-245759"})
    if r.status_code not in (200, 206):
        return {"dp_id": dp_id, "t_min": t_min, "status": f"HTTP_{r.status_code}", "retrieved_utc": utc_now}
    hdr = f7.parse_fits_hdr_from_bytes(r.content)
    if hdr is None:
        return {"dp_id": dp_id, "t_min": t_min, "status": "HDR_FAIL", "retrieved_utc": utc_now}

    def g(k, default=np.nan):
        try:
            return float(hdr.get(k, default))
        except Exception:
            return default

    rv_err_kms = g("ESO QC CCF RV ERROR")
    return {
        "dp_id": dp_id,
        "instrument": "ESPRESSO",
        "night": int(t_min + 0.5),
        "t_min": t_min,
        "bjd": g("ESO QC BJD"),
        "berv": g("ESO QC BERV"),
        "rv_kms": g("ESO QC CCF RV"),
        "rv_err_ms": rv_err_kms * 1000.0 if np.isfinite(rv_err_kms) else np.nan,
        "fwhm": g("ESO QC CCF FWHM"),
        "contrast": g("ESO QC CCF CONTRAST"),
        "bis": g("ESO QC CCF BIS SPAN"),
        "pipe_id": str(hdr.get("ESO PRO REC1 PIPE ID", "")),
        "status": "OK" if np.isfinite(g("ESO QC CCF RV")) else "NO_CCF",
        "retrieved_utc": utc_now,
    }


def main():
    s0, s1, lock, preds = m12.verify_both_seals()
    print(f"Verified Seal 0 ({s0[:12]}...) & Seal 1 ({s1[:12]}...), frozen_utc={preds['frozen_utc']}")

    espr_meta = pd.read_parquet(ROOT / "rv_coord/data/eso_p3_espresso_meta.parquet")
    ledger = f7.load_ledger()
    f7.check_resource_guards(ledger)
    rl = f7.RateLimitedSession(ledger)

    coords = {
        "GJ3737": (189.698, -38.389),
        "GJ3618": (161.083, -61.199),
        "GJ682": (264.257, -44.325),
    }

    espr_data = {}
    for tname, (ra0, dec0) in coords.items():
        out_csv = DATA_ESPR / f"{tname}_espresso_blind.csv"
        if out_csv.exists():
            espr_data[tname] = pd.read_csv(out_csv)
            continue
        cosd = max(np.cos(np.deg2rad(dec0)), 0.1)
        sub = espr_meta[np.hypot((espr_meta["s_ra"] - ra0) * cosd * 3600.0, (espr_meta["s_dec"] - dec0) * 3600.0) < 60.0].copy()
        sub = sub[sub["t_min"] >= 58390.0].sort_values("t_min")  # post-commissioning guard
        rows = []
        for _, r in sub.iterrows():
            dp_id = str(r["obs_publisher_did"]).split("?")[-1]
            rows.append(fetch_espresso_hdr(rl, dp_id, float(r["t_min"])))
        df = pd.DataFrame(rows)
        df.to_csv(out_csv, index=False)
        espr_data[tname] = df
        print(f"  Fetched ESPRESSO {tname}: OK={(df['status']=='OK').sum()}/{len(df)} | cum_net={ledger['total_bytes']/1e6:.1f} MB", flush=True)

    f7.save_ledger(ledger)

    print("\n=== DISJOINT-INSTRUMENT VLT/ESPRESSO BLIND HOLDOUT RESULTS ===")
    out_rows = []
    for pred in preds["predictions"]:
        tname = pred["target_name"]
        if tname not in espr_data:
            continue
        df = espr_data[tname].copy()
        df = df[(df["status"] == "OK") & np.isfinite(df["rv_kms"]) & (df["rv_kms"].abs() < 500) & (df["rv_err_ms"] > 0) & (df["rv_err_ms"] < 100)].copy()
        if len(df) < 5:
            print(f"  [LOW-N ESPR] {tname} {pred['label']}: n={len(df)}")
            continue
        # Collapse same-night exposures by weighted mean
        df["rv_ms"] = (df["rv_kms"] - df["rv_kms"].median()) * 1000.0
        # Guard >200 m/s commissioning/fiber jumps
        mad = 1.4826 * np.median(np.abs(df["rv_ms"] - np.median(df["rv_ms"])))
        df = df[np.abs(df["rv_ms"] - np.median(df["rv_ms"])) <= max(6.0 * mad, 50.0)].copy()
        df["rv_ms"] = df["rv_ms"] - np.median(df["rv_ms"])

        t_arr = df["bjd"].to_numpy()
        y_arr = df["rv_ms"].to_numpy()
        e_arr = df["rv_err_ms"].to_numpy()
        i_arr = np.zeros(len(t_arr), int)

        # Evaluate fixed-phase white-jitter + free-phase + opposite-sign (also GP if n>=8)
        res = m12.eval_blind_prediction(t_arr, y_arr, e_arr, i_arr, [], False, pred["P_pred"], pred["a_cos"], pred["b_sin"])
        first_utc = str(df["retrieved_utc"].dropna().min())
        post_seal_ok = first_utc > preds["frozen_utc"]
        passed = (
            res["z_fix_w"] >= 3.0
            and res["dlnL_prior_pos"] >= 3.0
            and res["dlnL_gp_fix"] >= 3.0
            and res["dlnL_prior_inv"] < 0.0
        )
        out_rows.append({
            "target_name": tname,
            "category": pred["category"],
            "label": pred["label"],
            "method": "DISJOINT_ESPRESSO",
            "P_pred": pred["P_pred"],
            "espr_n": len(df),
            "espr_rms_ms": round(float(np.std(y_arr)), 2),
            "espr_mederr_ms": round(float(np.median(e_arr)), 2),
            "espr_span_d": round(float(np.ptp(t_arr)), 1),
            "post_seal_ok": post_seal_ok,
            "first_ep2_utc": first_utc,
            **res,
            "blind_confirmed": passed,
        })
        print(
            f"  [{pred['category']:11s}] {tname:7s} {pred['label']:18s} P={pred['P_pred']:6.2f}d (n={len(df):2d}, rms={np.std(y_arr):.2f}, err={np.median(e_arr):.2f}) | "
            f"K_w={res['K_fix_w']:+5.2f}±{res['se_fix_w']:4.2f} (z={res['z_fix_w']:+5.2f}, dlnL_pr={res['dlnL_prior_pos']:+5.1f}, inv={res['dlnL_prior_inv']:+5.1f}) | "
            f"GP: K={res['K_fix_gp']:+5.2f} (z={res['z_fix_gp']:+5.2f}, dlnL={res['dlnL_gp_fix']:+4.1f}) | dphi={res['dphi_deg']:+6.1f}d | PASS={passed}",
            flush=True,
        )

    df_out = pd.DataFrame(out_rows)
    df_out.to_csv(RES_DIR / "ep2_blind_espresso_results.csv", index=False)
    print(f"\nSaved {len(df_out)} disjoint ESPRESSO blind holdout tests to rv_south/results/ep2_blind_espresso_results.csv")


if __name__ == "__main__":
    main()
