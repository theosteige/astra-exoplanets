#!/usr/bin/env python3
"""Step 7: Verify SHA-256 cryptographic seal on frozen_predictions_prongA.json,
retrieve strictly disjoint holdout RVs (DACE ESPRESSO + ESO Phase 3 ESPRESSO 2024-2026
and/or ESO Phase 3 HARPS 2021-2026), and execute blind confirmation tests +
sign-flip & quadrature negative controls + CCF/activity vetting + GP holdout checks."""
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
HOLD_ESP = DATA / "holdout_prongA_espresso"
HOLD_H21 = DATA / "holdout_prongA_harps21"
HOLD_ESP.mkdir(parents=True, exist_ok=True)
HOLD_H21.mkdir(parents=True, exist_ok=True)
PRIOR = Path(__import__('os').environ['PREV'])
RV_NEON = Path(__file__).resolve().parent.parent.parent / "rv_neon"
DACE_RC = PRIOR / "ref/anonymous"


def verify_seal() -> dict:
    p_path = PRED / "frozen_predictions_prongA.json"
    s_path = PRED / "seal_prongA.json"
    raw = p_path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    seal = json.loads(s_path.read_text())
    assert sha == seal["sha256"], f"SEAL MISMATCH! {sha} != {seal['sha256']}"
    print(f"SEAL PRONG A VERIFIED OK: {sha} (frozen {seal['frozen_utc']})", flush=True)
    return json.loads(raw.decode("utf-8"))


def get_dace_espresso_holdout(dace, pred: dict) -> pd.DataFrame:
    safe = "".join(c if c.isalnum() else "_" for c in pred["main_id"]).strip("_")
    # For HD 85512 positive control, reuse already-cached rv_neon file to verify commissioning fix!
    if pred["holdout_mode"] == "ESPRESSO_DACE_FIX":
        p = RV_NEON / "data/holdout_espresso/HD_85512.parquet"
        raw = pd.read_parquet(p)
        return rve.clean_and_bin_dace(raw, pred["ra_j2000"], pred["dec_j2000"], inst_allow=["ESPRESSO18", "ESPRESSO19"])

    dace_t = pred.get("dace_target", "").strip()
    parts = []
    # 1) DACE ESPRESSO (2018-2023/24)
    if dace_t:
        cpath = HOLD_ESP / f"{safe}_dace.parquet"
        if cpath.exists():
            raw = pd.read_parquet(cpath)
        else:
            try:
                raw = dace.get_timeseries(
                    target=dace_t,
                    filters={"instrument_name": {"contains": ["ESPRESSO"]}},
                    rv_sources=None,
                    sorted_by_instrument=False,
                    output_format="pandas",
                )
                if isinstance(raw, pd.DataFrame) and len(raw):
                    raw.to_parquet(cpath, index=False)
                else:
                    raw = pd.DataFrame()
            except Exception as e:
                print(f"  [DACE ERR] {pred['main_id']}: {e}", flush=True)
                raw = pd.DataFrame()
            time.sleep(0.25)
        d_dace = rve.clean_and_bin_dace(raw, pred["ra_j2000"], pred["dec_j2000"], inst_allow=["ESPRESSO18", "ESPRESSO19"])
        if len(d_dace):
            d_dace["group"] = "DACE|" + d_dace["group"]
            parts.append(d_dace)
            mjd_max_dace = float(d_dace["bjd"].max()) - 2400000.5
        else:
            mjd_max_dace = rve.ESPRESSO_SCIENCE_MJD_MIN
    else:
        mjd_max_dace = rve.ESPRESSO_SCIENCE_MJD_MIN

    # 2) ESO Phase 3 ESPRESSO beyond DACE max MJD (catches 2024-2026 ESPRESSO nights, zero overlap!)
    cpath_eso = HOLD_ESP / f"{safe}_esop3_postdace.csv"
    raw_eso = rve.fetch_eso_p3_ccf_series(
        "ESPRESSO", pred["ra_j2000"], pred["dec_j2000"], cpath_eso,
        mjd_min=max(rve.ESPRESSO_SCIENCE_MJD_MIN, mjd_max_dace + 1.0),
        max_sep_arcsec=45.0, max_workers=3,
    )
    d_eso = rve.prep_eso_p3_ccf(raw_eso)
    if len(d_eso):
        d_eso["group"] = "ESO_P3|" + d_eso["group"]
        parts.append(d_eso)

    if not parts:
        return pd.DataFrame()
    return pd.concat(parts, ignore_index=True).sort_values("bjd").reset_index(drop=True)


def get_harps21_holdout(dace, pred: dict) -> pd.DataFrame:
    safe = "".join(c if c.isalnum() else "_" for c in pred["main_id"]).strip("_")
    cpath = HOLD_H21 / f"{safe}_harps21_dace.parquet"
    mjd_min = float(pred["harps21_mjd_min"])
    if cpath.exists():
        raw = pd.read_parquet(cpath)
    else:
        raw = pd.DataFrame()
        # Try DACE target variants (main_id without spaces, eso_name, etc.)
        cands = []
        for s in [pred.get("eso_name", ""), pred["main_id"].replace(" ", ""), pred["main_id"]]:
            s = s.strip()
            if s and s not in cands:
                cands.append(s)
        for tgt in cands:
            try:
                tmp = dace.get_timeseries(
                    target=tgt,
                    filters={"rjd": {"min": mjd_min}},
                    rv_sources=None,
                    sorted_by_instrument=False,
                    output_format="pandas",
                )
                if isinstance(tmp, pd.DataFrame) and len(tmp):
                    raw = tmp
                    raw.to_parquet(cpath, index=False)
                    break
            except Exception:
                continue
    if len(raw) == 0:
        return pd.DataFrame()
    assert float(raw["rjd"].min()) >= mjd_min - 0.5, f"OVERLAP on {pred['main_id']}!"
    d = rve.clean_and_bin_dace(raw, pred["ra_j2000"], pred["dec_j2000"], inst_allow=["HARPS15"], rjd_min=mjd_min)
    if len(d):
        d["group"] = "H21_DACE|" + d["group"]
    return d


def run_eval(d: pd.DataFrame, pred: dict, tag: str) -> dict:
    if len(d) < 8:
        return None
    ev = rve.eval_holdout_prediction(d, pred, run_sign_controls=True, run_gp_check=(len(d) >= 20))
    if ev is None:
        return None
    mc, mp = rve.check_holdout_indicators(d, pred)
    det_cols = [c for c in ["ccf_fwhm", "ccf_bispan", "ccf_contrast"] if c in d.columns and d[c].notna().sum() >= 0.75 * len(d)]
    ev_det = rve.eval_holdout_prediction(d, pred, extra_detrend=det_cols, run_sign_controls=False, run_gp_check=False) if det_cols else None
    rec = {
        "tier": pred["tier"], "main_id": pred["main_id"], "eso_name": pred["eso_name"],
        "holdout_set": tag, "P_pred": round(pred["period_pred_d"], 4),
        "sigma_P": round(pred["sigma_period_d"], 4), "K_pred": round(pred["K_pred_ms"], 2),
        "msini_me": round(pred["msini_pred_me"], 2), "dlnl_disc": round(pred["dlnl_disc"], 2),
        **{k: (round(v, 4) if isinstance(v, float) else v) for k, v in ev.items()},
        "min_hold_ccf_col": mc, "min_hold_ccf_p": round(mp, 5),
        "z_fixed_ccf_det": round(ev_det["z_fixed"], 2) if ev_det else np.nan,
        "dlnl_prior_ccf_det": round(ev_det["dlnl_prior_marg"], 2) if ev_det else np.nan,
    }
    print(
        f"  [{pred['tier']:20s}] {pred['main_id']:12s} ({tag:8s} n={ev['n_hold_nights']:3d} dt={ev['dt_mean_yr']:+4.1f}y) "
        f"| P={pred['period_pred_d']:6.2f}d K={pred['K_pred_ms']:4.2f}->{ev['K_hold_fixed']:+5.2f}+/-{ev['se_K_fixed']:4.2f} "
        f"| z={ev['z_fixed']:+5.2f} (p={ev['p_fixed_1sided']:.4f}) dlnL_pr={ev['dlnl_prior_marg']:+6.2f} (z_pb={ev['z_prior_best']:+5.2f}) "
        f"| flip={ev['ctrl_z_signflip']:+5.2f} quad={ev['ctrl_z_quad90']:+5.2f} GP={ev.get('dlnl_fixed_gp', np.nan):+5.2f} "
        f"| ccf_p={mp:.4f}({mc}) det_z={rec['z_fixed_ccf_det']}",
        flush=True,
    )
    return rec


def main():
    payload = verify_seal()
    from dace_query.dace import DaceClass
    from dace_query.spectroscopy.spectroscopy import SpectroscopyClass
    dace = SpectroscopyClass(dace_instance=DaceClass(dace_rc_config_path=DACE_RC))

    # Cache per-star holdout series so multi-peak stars (YZ Cet, LHS 1140) aren't re-fetched
    esp_cache = {}
    h21_cache = {}
    rows = []

    for pred in payload["predictions"]:
        mid = pred["main_id"]
        hmode = pred["holdout_mode"]
        if "ESPRESSO" in hmode:
            if mid not in esp_cache:
                esp_cache[mid] = get_dace_espresso_holdout(dace, pred)
            rec = run_eval(esp_cache[mid], pred, "ESPRESSO")
            if rec:
                rows.append(rec)
        if "HARPS21" in hmode:
            if mid not in h21_cache:
                h21_cache[mid] = get_harps21_holdout(dace, pred)
            rec = run_eval(h21_cache[mid], pred, "HARPS21")
            if rec:
                rows.append(rec)
        # Also combined strictly disjoint ESPRESSO + HARPS21 if both available!
        if "ESPRESSO" in hmode and "HARPS21" in hmode:
            d1 = esp_cache.get(mid, pd.DataFrame())
            d2 = h21_cache.get(mid, pd.DataFrame())
            if len(d1) >= 6 and len(d2) >= 6:
                comb = pd.concat([d1, d2], ignore_index=True).sort_values("bjd").reset_index(drop=True)
                rec = run_eval(comb, pred, "ESP+H21")
                if rec:
                    rows.append(rec)

    df_out = pd.DataFrame(rows)
    df_out.to_csv(REPORTS / "prongA_blind_holdout_results.csv", index=False)
    print(f"\nSaved {REPORTS / 'prongA_blind_holdout_results.csv'} ({len(df_out)} tests)", flush=True)


if __name__ == "__main__":
    main()
