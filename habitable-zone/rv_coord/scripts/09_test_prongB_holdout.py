#!/usr/bin/env python3
"""Step 9: Verify SHA-256 cryptographic seal on frozen_predictions_prongB.json,
retrieve STRICTLY DISJOINT Epoch 2 ESPRESSO RVs (MJD >= split_mjd from DACE + ESO Phase 3 2024-2026),
assert zero temporal overlap, and run blind confirmation + sign/quadrature controls + CCF/GP checks."""
import hashlib
import json
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import rv_engine as rve

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
PRED = ROOT / "predictions"
REPORTS = ROOT / "reports"
EP2_DIR = DATA / "holdout_prongB_epoch2"
EP2_DIR.mkdir(parents=True, exist_ok=True)
PRIOR = Path(__import__('os').environ['PREV'])
DACE_RC = PRIOR / "ref/anonymous"


def verify_seal() -> dict:
    p_path = PRED / "frozen_predictions_prongB.json"
    s_path = PRED / "seal_prongB.json"
    raw = p_path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    seal = json.loads(s_path.read_text())
    assert sha == seal["sha256"], f"SEAL MISMATCH! {sha} != {seal['sha256']}"
    print(f"SEAL PRONG B VERIFIED OK: {sha} (frozen {seal['frozen_utc']})", flush=True)
    return json.loads(raw.decode("utf-8"))


def fetch_ep2(dace, pred: dict) -> pd.DataFrame:
    safe = "".join(c if c.isalnum() else "_" for c in pred["star_id"]).strip("_")
    split_mjd = float(pred["split_mjd"])
    parts = []
    mjd_max_dace = split_mjd

    if pred["ep1_source"] == "DACE" and pred.get("dace_target", "").strip():
        cpath = EP2_DIR / f"{safe}_dace_ep2.parquet"
        if cpath.exists():
            raw = pd.read_parquet(cpath)
        else:
            try:
                raw = dace.get_timeseries(
                    target=pred["dace_target"],
                    filters={"rjd": {"min": split_mjd + 0.05}},
                    rv_sources=None,
                    sorted_by_instrument=False,
                    output_format="pandas",
                )
                if isinstance(raw, pd.DataFrame) and len(raw):
                    raw.to_parquet(cpath, index=False)
                else:
                    raw = pd.DataFrame()
            except Exception as e:
                print(f"  [DACE EP2 ERR] {pred['star_id']}: {e}", flush=True)
                raw = pd.DataFrame()
            time.sleep(0.2)
        if len(raw):
            assert float(raw["rjd"].min()) >= split_mjd, f"EP2 OVERLAP on {pred['star_id']}!"
            d_d = rve.clean_and_bin_dace(
                raw, pred["ra_deg"], pred["dec_deg"],
                inst_allow=["ESPRESSO18", "ESPRESSO19"],
                rjd_min=split_mjd,
            )
            if len(d_d):
                d_d["group"] = "DACE_EP2|" + d_d["group"]
                parts.append(d_d)
                mjd_max_dace = float(d_d["bjd"].max()) - 2400000.5

    # Also fetch ESO Phase 3 ESPRESSO strictly beyond max(split_mjd, mjd_max_dace + 1)
    cpath_eso = EP2_DIR / f"{safe}_esop3_ep2.csv"
    m_start = split_mjd + 0.05 if pred["ep1_source"] == "ESO_P3" else max(split_mjd + 0.05, mjd_max_dace + 1.0)
    raw_eso = rve.fetch_eso_p3_ccf_series(
        "ESPRESSO", pred["ra_deg"], pred["dec_deg"], cpath_eso,
        mjd_min=m_start, max_sep_arcsec=45.0, max_workers=4,
    )
    if len(raw_eso):
        assert float(raw_eso["bjd"].min()) >= split_mjd + 2400000.0, f"ESO EP2 OVERLAP on {pred['star_id']}!"
        d_e = rve.prep_eso_p3_ccf(raw_eso)
        if len(d_e):
            d_e["group"] = "ESO_EP2|" + d_e["group"]
            parts.append(d_e)

    if not parts:
        return pd.DataFrame()
    out = pd.concat(parts, ignore_index=True).sort_values("bjd").reset_index(drop=True)
    assert float(out["bjd"].min()) > float(pred["bjd_max_ep1"]), f"STRICT DISJOINT FAILED on {pred['star_id']}!"
    return out


def main():
    payload = verify_seal()
    from dace_query.dace import DaceClass
    from dace_query.spectroscopy.spectroscopy import SpectroscopyClass
    dace = SpectroscopyClass(dace_instance=DaceClass(dace_rc_config_path=DACE_RC))

    cache = {}
    rows = []
    for pred in payload["predictions"]:
        sid = pred["star_id"]
        if sid not in cache:
            cache[sid] = fetch_ep2(dace, pred)
        d = cache[sid]
        if len(d) < 8:
            print(f"  [SKIP] {sid} ep2 n={len(d)}", flush=True)
            continue
        pred_eval = dict(pred)
        pred_eval["known_periods_subtracted"] = pred.get("known_periods_subtracted", pred.get("known_p_subtracted", []))
        ev = rve.eval_holdout_prediction(d, pred_eval, run_sign_controls=True, run_gp_check=(len(d) >= 20))
        if ev is None:
            continue
        mc, mp = rve.check_holdout_indicators(d, pred_eval)
        det_cols = [c for c in ["ccf_fwhm", "ccf_bispan", "ccf_contrast"] if c in d.columns and d[c].notna().sum() >= 0.75 * len(d)]
        ev_det = rve.eval_holdout_prediction(d, pred_eval, extra_detrend=det_cols, run_sign_controls=False, run_gp_check=False) if det_cols else None
        rec = {
            "tier": pred["tier"], "star_id": sid, "ep1_source": pred["ep1_source"],
            "n_ep1": pred["n_ep1_nights"], "P_pred": round(pred["period_pred_d"], 4),
            "sigma_P": round(pred["sigma_period_d"], 4), "K_pred": round(pred["K_pred_ms"], 2),
            "msini_me": round(pred["msini_pred_me"], 2), "dlnl_disc": round(pred["dlnl_disc"], 2),
            **{k: (round(v, 4) if isinstance(v, float) else v) for k, v in ev.items()},
            "min_hold_ccf_col": mc, "min_hold_ccf_p": round(mp, 5),
            "z_fixed_ccf_det": round(ev_det["z_fixed"], 2) if ev_det else np.nan,
        }
        rows.append(rec)
        print(
            f"  [{pred['tier']:22s}] {sid:12s} (EP2 n={ev['n_hold_nights']:3d} dt={ev['dt_mean_yr']:+4.1f}y) "
            f"| P={pred['period_pred_d']:6.2f}d K={pred['K_pred_ms']:4.2f}->{ev['K_hold_fixed']:+5.2f}+/-{ev['se_K_fixed']:4.2f} "
            f"| z={ev['z_fixed']:+5.2f} (p={ev['p_fixed_1sided']:.4f}) dlnL_pr={ev['dlnl_prior_marg']:+6.2f} (z_pb={ev['z_prior_best']:+5.2f}) "
            f"| flip={ev['ctrl_z_signflip']:+5.2f} quad={ev['ctrl_z_quad90']:+5.2f} GP={ev.get('dlnl_fixed_gp', np.nan):+5.2f} "
            f"| ccf_p={mp:.4f}({mc}) det_z={rec['z_fixed_ccf_det']}",
            flush=True,
        )

    df = pd.DataFrame(rows)
    df.to_csv(REPORTS / "prongB_blind_holdout_results.csv", index=False)
    print(f"\nSaved {REPORTS / 'prongB_blind_holdout_results.csv'} ({len(df)} tests)", flush=True)


if __name__ == "__main__":
    main()
