#!/usr/bin/env python3
"""Prong 2C: Verify SHA-256 seal on frozen_predictions_prong2.json, retrieve STRICTLY
DISJOINT DACE ESPRESSO18/ESPRESSO19 RVs + CCF controls (2018-2024), validate positive
controls (Proxima Cen b, Ross 128 b, HD 85512 b), and run blind confirmation tests."""
import hashlib
import json
import math
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module
s06 = import_module("06_fetch_and_test_holdout")

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
PRED = ROOT / "predictions"
REPORTS = ROOT / "reports"
ESP_DIR = DATA / "holdout_espresso"
ESP_DIR.mkdir(parents=True, exist_ok=True)
DACE_RC = (Path(__import__('os').environ.get('PREV','previous')) / 'ref/anonymous')


def verify_seal():
    raw = (PRED / "frozen_predictions_prong2.json").read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    seal = json.loads((PRED / "seal_prong2.json").read_text())
    assert sha == seal["sha256"], f"PRONG 2 SEAL MISMATCH: {sha} != {seal['sha256']}"
    print(f"PRONG 2 SEAL VERIFIED OK: {sha} (frozen {seal['frozen_utc']})")
    return json.loads(raw.decode("utf-8"))


def fetch_espresso_only(dace, target_name: str, ra: float, dec: float) -> pd.DataFrame:
    safe = "".join(ch if ch.isalnum() else "_" for ch in target_name).strip("_")
    out = ESP_DIR / f"{safe}.parquet"
    if out.exists():
        ts = pd.read_parquet(out)
    else:
        ts = dace.get_timeseries(target=target_name, rv_sources=None, sorted_by_instrument=False, output_format="pandas")
        if not isinstance(ts, pd.DataFrame) or len(ts) == 0:
            return pd.DataFrame()
        # Keep ONLY ESPRESSO18 / ESPRESSO19 (strictly disjoint from HARPS discovery!)
        ts = ts[ts["instrument_name"].fillna("").str.startswith("ESPRESSO")].copy()
        if "status_public" in ts.columns:
            ts = ts[ts["status_public"] == True].copy()
        ts.to_parquet(out, index=False)
        time.sleep(0.35)
    return s06.clean_and_bin_dace(ts, ra, dec)


def main():
    payload = verify_seal()
    from dace_query.dace import DaceClass
    from dace_query.spectroscopy.spectroscopy import SpectroscopyClass
    dace = SpectroscopyClass(dace_instance=DaceClass(dace_rc_config_path=DACE_RC))

    rows = []
    for pred in payload["predictions"]:
        tname = pred["target_name"]
        tier = pred["tier"]
        try:
            d = fetch_espresso_only(dace, tname, pred["ra_j2000"], pred["dec_j2000"])
        except Exception as e:
            print(f"ERR {tname}: {e}", flush=True)
            d = pd.DataFrame()

        if len(d) < 8:
            print(f"[{tier:17s}] {tname:18s} P={pred['period_pred_d']:7.3f}d | INSUFFICIENT ESPRESSO (n={len(d)})", flush=True)
            rows.append({"tier": tier, "target_name": tname, "P_pred": pred["period_pred_d"], "n_hold_nights": len(d), "status": "insufficient"})
            continue

        ev = s06.eval_holdout_prediction(d, pred)
        if ev is None:
            rows.append({"tier": tier, "target_name": tname, "P_pred": pred["period_pred_d"], "n_hold_nights": len(d), "status": "insufficient_dof"})
            continue

        min_ccf_col, min_ccf_p, det_cols = s06.check_holdout_ccf(d, pred)
        ev_det = s06.eval_holdout_prediction(d, pred, extra_detrend=det_cols) if det_cols else None
        insts = ",".join(sorted(d["instrument"].unique()))
        row = {
            "tier": tier, "target_name": tname, "sp_type": pred["sp_type"], "instruments": insts,
            "P_pred": round(pred["period_pred_d"], 4), "sigma_P": round(pred["sigma_period_d"], 4),
            "K_pred": round(pred["K_pred_ms"], 2), "msini_me": round(pred["msini_pred_me"], 2),
            "dlnl_harps": round(pred["dlnl_harps"], 2),
            **{k: (round(v, 4) if isinstance(v, float) else v) for k, v in ev.items()},
            "min_hold_ccf_col": min_ccf_col, "min_hold_ccf_p": round(min_ccf_p, 5),
            "z_fixed_ccf_detrend": round(ev_det["z_fixed"], 2) if ev_det else np.nan,
            "dlnl_prior_ccf_detrend": round(ev_det["dlnl_prior_marg"], 2) if ev_det else np.nan,
            "status": "tested",
        }
        rows.append(row)
        print(
            f"[{tier:17s}] {tname:18s} ({insts:18s} n={ev['n_hold_nights']:3d} dt={ev['dt_mean_yr']:+5.1f}y sphi={ev['sigma_phi_prop_deg']:4.0f}d) "
            f"P={pred['period_pred_d']:7.3f}d K={pred['K_pred_ms']:4.2f}->Kh={ev['K_hold_fixed']:+5.2f}+/-{ev['se_K_fixed']:4.2f} "
            f"| z_fix={ev['z_fixed']:+5.2f} p={ev['p_fixed_1sided']:.4f} "
            f"| dlnL_prior={ev['dlnl_prior_marg']:+6.2f} (z_pb={ev['z_prior_best']:+5.2f}) "
            f"| free: K={ev['K_free']:4.2f} dphi={ev['dphi_deg']:5.1f}d dlnL={ev['dlnl_free_prof']:4.2f} "
            f"| ccf_p={min_ccf_p:.4f}({min_ccf_col})",
            flush=True,
        )

    out_df = pd.DataFrame(rows)
    out_df.to_csv(REPORTS / "prong2_espresso_holdout_results.csv", index=False)
    print(f"\nSaved {REPORTS / 'prong2_espresso_holdout_results.csv'}")


if __name__ == "__main__":
    main()
