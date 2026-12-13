#!/usr/bin/env python3
"""Step 20: Verify SHA-256 cryptographic seal on frozen_predictions_prongG.json,
read STRICTLY DISJOINT HARPS Epoch 2 RVs (mjd_obs >= split_mjd), assert zero temporal overlap,
and run blind confirmation + sign/quadrature controls + CCF/GP checks."""
import hashlib
import json
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import importlib.util

warnings.filterwarnings("ignore")

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import rv_engine as rve

ROOT = Path(__file__).resolve().parent.parent
PRED = ROOT / "predictions"
REPORTS = ROOT / "reports"
PRIOR_RV = (Path(__import__('os').environ['PREV']) / 'data' / 'rv')

spec18 = importlib.util.spec_from_file_location("s18", Path(__file__).resolve().parent / "18_prongG_harps_temporal_discovery.py")
s18 = importlib.util.module_from_spec(spec18)
spec18.loader.exec_module(s18)


def verify_seal() -> dict:
    p_path = PRED / "frozen_predictions_prongG.json"
    s_path = PRED / "seal_prongG.json"
    raw = p_path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    seal = json.loads(s_path.read_text())
    assert sha == seal["sha256"], f"SEAL MISMATCH! {sha} != {seal['sha256']}"
    print(f"SEAL PRONG G VERIFIED OK: {sha} (frozen {seal['frozen_utc']})", flush=True)
    return json.loads(raw.decode("utf-8"))


def main():
    payload = verify_seal()
    need_ids = {p["main_id"] for p in payload["predictions"]}
    hp = pd.read_parquet(PRIOR_RV / "harps.parquet")
    hp = hp[hp["main_id_simbad"].isin(need_ids)].copy()

    rows = []
    for pred in payload["predictions"]:
        mid = pred["main_id"]
        sub = hp[(hp["main_id_simbad"] == mid) & (hp["mjd_obs"] >= float(pred["split_mjd"]))].copy()
        d = s18.prep_harps_slice(sub)
        if len(d) < 12:
            print(f"  [SKIP] {mid} ep2 n={len(d)}", flush=True)
            continue
        assert float(d["bjd"].min()) > float(pred["bjd_max_ep1"]), f"EP2 OVERLAP on {mid}!"
        ev = rve.eval_holdout_prediction(d, pred, run_sign_controls=True, run_gp_check=(len(d) >= 20))
        if ev is None:
            continue
        mc, mp = rve.check_holdout_indicators(d, pred)
        det_cols = [c for c in ["ccf_fwhm", "ccf_bispan", "ccf_contrast"] if c in d.columns and d[c].notna().sum() >= 0.75 * len(d)]
        ev_det = rve.eval_holdout_prediction(d, pred, extra_detrend=det_cols, run_sign_controls=False, run_gp_check=False) if det_cols else None
        rec = {
            "tier": pred["tier"], "main_id": mid, "n_ep1": pred["n_ep1_nights"],
            "P_pred": round(pred["period_pred_d"], 4), "sigma_P": round(pred["sigma_period_d"], 4),
            "K_pred": round(pred["K_pred_ms"], 2), "msini_me": round(pred["msini_pred_me"], 2),
            "dlnl_disc": round(pred["dlnl_disc"], 2),
            **{k: (round(v, 4) if isinstance(v, float) else v) for k, v in ev.items()},
            "min_ccf_col": mc, "min_ccf_p": round(mp, 5),
            "z_fixed_ccf_det": round(ev_det["z_fixed"], 2) if ev_det else np.nan,
        }
        rows.append(rec)
        print(
            f"  [{pred['tier']:20s}] {mid:21s} (EP2 n={ev['n_hold_nights']:3d} dt={ev['dt_mean_yr']:+4.1f}y) "
            f"| P={pred['period_pred_d']:6.2f}d K={pred['K_pred_ms']:4.2f}->{ev['K_hold_fixed']:+5.2f}+/-{ev['se_K_fixed']:4.2f} "
            f"| z={ev['z_fixed']:+5.2f} (p={ev['p_fixed_1sided']:.4f}) dlnL_pr={ev['dlnl_prior_marg']:+6.2f} (z_pb={ev['z_prior_best']:+5.2f}) "
            f"| flip={ev['ctrl_z_signflip']:+5.2f} quad={ev['ctrl_z_quad90']:+5.2f} GP={ev.get('dlnl_fixed_gp', np.nan):+5.2f} "
            f"| ccf_p={mp:.4f}({mc}) det_z={rec['z_fixed_ccf_det']}",
            flush=True,
        )

    df = pd.DataFrame(rows)
    df.to_csv(REPORTS / "prongG_blind_holdout_results.csv", index=False)
    print(f"\nSaved {REPORTS / 'prongG_blind_holdout_results.csv'} ({len(df)} tests)", flush=True)


if __name__ == "__main__":
    main()
