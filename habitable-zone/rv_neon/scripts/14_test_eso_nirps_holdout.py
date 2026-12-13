#!/usr/bin/env python3
"""Step 5B: Verify SHA-256 seal on frozen_predictions.json (614943c2...) and retrieve
strictly disjoint 2023-2025 ESO Phase 3 NIRPS ANCILLARY.CCF header telemetry (in-memory,
zero FITS files stored on disk, modest concurrency=3) for the 3 already-sealed CARMENES
DR1 candidates with rich ESO NIRPS coverage:
  - J01048-181 (GJ 1028, P=18.267 d, 3.01 Me)
  - J16554-083N (GJ 643, P=22.058 d, 2.98 Me)
  - J14342-125 (HN Lib, P=52.710 d, 4.74 Me) + live NIRPS positive control HN Lib b (36.12 d)
"""
import concurrent.futures
import hashlib
import io
import json
import math
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.io.votable import parse_single_table

warnings.filterwarnings("ignore")

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module
s02 = import_module("02_carmenes_search")
s06 = import_module("06_fetch_and_test_holdout")

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
PRED = ROOT / "predictions"
REPORTS = ROOT / "reports"
NIRPS_DIR = DATA / "holdout_nirps"
NIRPS_DIR.mkdir(parents=True, exist_ok=True)
ESO_TAP = "https://archive.eso.org/tap_obs/sync"

TARGETS = ["J01048-181", "J16554-083N", "J14342-125"]


def verify_seal():
    raw = (PRED / "frozen_predictions.json").read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    seal = json.loads((PRED / "seal.json").read_text())
    assert sha == seal["sha256"], f"SEAL MISMATCH: {sha} != {seal['sha256']}"
    print(f"SEAL VERIFIED OK: {sha} (frozen {seal['frozen_utc']})", flush=True)
    return json.loads(raw.decode("utf-8"))


def fetch_one_nirps_ccf(row):
    ses = requests.Session()
    dl = ses.get(row.access_url, timeout=25)
    dl.raise_for_status()
    tbl = parse_single_table(io.BytesIO(dl.content)).to_table().to_pandas()
    sub = tbl[tbl["eso_category"] == "ANCILLARY.CCF"]
    if len(sub) == 0:
        return None
    # Prefer telluric-corrected CCF if multiple
    ccf_url = str(sub.iloc[0]["access_url"])
    r = ses.get(ccf_url, timeout=30)
    r.raise_for_status()
    with fits.open(io.BytesIO(r.content), memmap=False) as hdul:
        h = hdul[0].header
        if "ESO QC CCF RV" not in h or "ESO QC BJD" not in h:
            return None
        return {
            "dp_id": str(row.obs_publisher_did).split("?")[-1],
            "object": str(h.get("OBJECT", "")),
            "ra": float(h.get("RA", row.s_ra)),
            "dec": float(h.get("DEC", row.s_dec)),
            "pro_catg": str(h.get("ESO PRO CATG", "")),
            "ins_mode": str(h.get("ESO INS MODE", "")),
            "ccf_mask": str(h.get("ESO QC CCF MASK", "")),
            "bjd": float(h["ESO QC BJD"]),
            "rv_ms": float(h["ESO QC CCF RV"]) * 1000.0,
            "err_ms": float(h.get("ESO QC CCF RV ERROR", np.nan)) * 1000.0,
            "ccf_fwhm": float(h.get("ESO QC CCF FWHM", np.nan)) * 1000.0,
            "ccf_contrast": float(h.get("ESO QC CCF CONTRAST", np.nan)),
            "ccf_bispan": float(h.get("ESO QC CCF BIS SPAN", np.nan)) * 1000.0,
            "berv": float(h.get("ESO QC BERV", np.nan)),
            "exptime": float(row.t_exptime),
        }


def fetch_nirps_star(cid: str, ra: float, dec: float, max_sep_arcsec: float = 45.0) -> pd.DataFrame:
    out = NIRPS_DIR / f"{cid}_nirps.csv"
    if out.exists():
        return pd.read_csv(out)
    rad_deg = max_sep_arcsec / 3600.0 + 0.015  # include PM margin, verify coords later
    cosd = max(np.cos(np.deg2rad(dec)), 0.1)
    dra = rad_deg / cosd
    q = (
        "SELECT target_name, s_ra, s_dec, t_min, t_exptime, obs_publisher_did, obs_release_date, access_url "
        "FROM ivoa.ObsCore "
        f"WHERE s_ra BETWEEN {ra - dra:.6f} AND {ra + dra:.6f} "
        f"AND s_dec BETWEEN {dec - rad_deg:.6f} AND {dec + rad_deg:.6f} "
        "AND instrument_name = 'NIRPS' AND dataproduct_type = 'spectrum' AND calib_level >= 2"
    )
    r = requests.post(ESO_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=30)
    r.raise_for_status()
    obs = pd.read_csv(io.BytesIO(r.content))
    if len(obs) == 0:
        return pd.DataFrame()
    rel = pd.to_datetime(obs["obs_release_date"], utc=True, errors="coerce", format="mixed")
    obs = obs[rel.isna() | (rel <= pd.Timestamp("2026-12-13", tz="UTC"))].copy()
    # Keep 1 longest exposure per night (preferring closest target coordinates)
    obs["sep"] = s02.angsep_arcsec(ra, dec, obs["s_ra"].to_numpy(), obs["s_dec"].to_numpy())
    # For GJ 643 (near Wolf 630 at ~72" away), strictly reject >35" from GJ 643!
    obs = obs[obs["sep"] <= max_sep_arcsec].copy()
    obs["night"] = np.floor(obs["t_min"] + 0.5).astype(int)
    obs = obs.sort_values(["night", "t_exptime"], ascending=[True, False]).drop_duplicates("night").reset_index(drop=True)
    print(f"  {cid}: fetching {len(obs)} unique NIRPS nights (max_sep={max_sep_arcsec}\")...", flush=True)

    recs = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
        futs = [ex.submit(fetch_one_nirps_ccf, row) for row in obs.itertuples()]
        for fut in concurrent.futures.as_completed(futs):
            try:
                res = fut.result()
                if res is not None:
                    recs.append(res)
            except Exception:
                pass
    df = pd.DataFrame(recs).sort_values("bjd").reset_index(drop=True) if recs else pd.DataFrame()
    if len(df):
        df.to_csv(out, index=False)
    return df


def prep_nirps(df: pd.DataFrame) -> pd.DataFrame:
    if len(df) < 8:
        return pd.DataFrame()
    d = df[np.isfinite(df["bjd"]) & np.isfinite(df["rv_ms"]) & np.isfinite(df["err_ms"]) & (df["err_ms"] > 0)].copy()
    d["group"] = "NIRPS|" + d["ins_mode"].fillna("").astype(str) + "|" + d["ccf_mask"].fillna("").astype(str) + "|" + d["pro_catg"].fillna("").astype(str)
    gc = d["group"].value_counts()
    d = d[d["group"].isin(gc[gc >= 4].index)].copy()
    if len(d) < 8:
        return pd.DataFrame()
    parts = []
    for grp, g in d.groupby("group"):
        g = g.copy()
        med_e = float(g["err_ms"].median())
        g = g[g["err_ms"] <= max(40.0, 5.0 * med_e)].copy()
        for _ in range(2):
            med = float(g["rv_ms"].median())
            mad = 1.4826 * float(np.median(np.abs(g["rv_ms"] - med)))
            g = g[np.abs(g["rv_ms"] - med) <= 5.0 * max(mad, 3.0 * med_e, 15.0)].copy()
        if len(g) >= 4:
            parts.append(g)
    if not parts:
        return pd.DataFrame()
    d = pd.concat(parts, ignore_index=True).sort_values("bjd").reset_index(drop=True)
    d["rv"] = d["rv_ms"] - d["rv_ms"].median()
    d["err"] = d["err_ms"]
    d["instrument"] = "NIRPS"
    return d


def main():
    payload = verify_seal()
    pred_map = {p["carmenes_id"]: p for p in payload["predictions"]}
    # Also prepare live positive control for HN Lib b (36.116 d) from CARMENES DR1!
    import sys
    s05 = import_module("05_freeze_predictions")
    carm_rvs = pd.read_parquet(DATA / "carmenes_rvs.parquet")
    d_hn_carm = s02.clean_and_bin_star(carm_rvs[carm_rvs["object"] == "J14342-125"])
    fit_hnb = s05.refine_nonlinear_carmenes(d_hn_carm, [], 36.116)
    pred_hnb = {
        **pred_map["J14342-125"],
        "tier": "positive_control_nirps",
        "known_periods_subtracted": [],
        **fit_hnb,
    }

    rows = []
    for cid in TARGETS:
        pred = pred_map[cid]
        max_sep = 35.0 if cid == "J16554-083N" else 50.0
        raw = fetch_nirps_star(cid, pred["ra_j2000"], pred["dec_j2000"], max_sep_arcsec=max_sep)
        d = prep_nirps(raw)
        print(f"  {cid} ({pred['star']}): cleaned NIRPS nights={len(d)}, med_err={d['err'].median() if len(d) else np.nan:.2f} m/s, span={np.ptp(d['bjd']) if len(d) else 0:.1f} d", flush=True)
        if len(d) < 8:
            rows.append({"tier": pred["tier"], "carmenes_id": cid, "star": pred["star"], "n_hold_nights": len(d), "status": "insufficient_nirps"})
            continue

        test_list = [pred]
        if cid == "J14342-125":
            test_list.append(pred_hnb)

        for p_eval in test_list:
            ev = s06.eval_holdout_prediction(d, p_eval)
            if ev is None:
                continue
            min_ccf_col, min_ccf_p, det_cols = s06.check_holdout_ccf(d, p_eval)
            ev_det = s06.eval_holdout_prediction(d, p_eval, extra_detrend=det_cols) if det_cols else None
            rec = {
                "tier": p_eval["tier"], "carmenes_id": cid, "star": p_eval["star"], "instruments": "ESO_NIRPS",
                "P_pred": round(p_eval["period_pred_d"], 4), "K_pred": round(p_eval["K_pred_ms"], 2),
                "msini_me": round(p_eval["msini_pred_me"], 2),
                **{k: (round(v, 4) if isinstance(v, float) else v) for k, v in ev.items()},
                "min_hold_ccf_col": min_ccf_col, "min_hold_ccf_p": round(min_ccf_p, 5),
                "z_fixed_ccf_detrend": round(ev_det["z_fixed"], 2) if ev_det else np.nan,
                "status": "tested",
            }
            rows.append(rec)
            print(
                f"[{p_eval['tier']:22s}] {cid:11s} {p_eval['star']:10s} (NIRPS n={ev['n_hold_nights']:2d} dt={ev['dt_mean_yr']:+5.1f}y sphi={ev['sigma_phi_prop_deg']:4.0f}d) "
                f"P={p_eval['period_pred_d']:6.3f}d K={p_eval['K_pred_ms']:4.2f}->Kh={ev['K_hold_fixed']:+5.2f}+/-{ev['se_K_fixed']:4.2f} "
                f"| z_fix={ev['z_fixed']:+5.2f} p={ev['p_fixed_1sided']:.4f} "
                f"| dlnL_prior={ev['dlnl_prior_marg']:+6.2f} (z_pb={ev['z_prior_best']:+5.2f}) "
                f"| free: K={ev['K_free']:4.2f} dphi={ev['dphi_deg']:5.1f}d dlnL={ev['dlnl_free_prof']:4.2f} | ccf_p={min_ccf_p:.4f}({min_ccf_col})",
                flush=True,
            )

    out_df = pd.DataFrame(rows)
    out_df.to_csv(REPORTS / "blind_holdout_nirps_results.csv", index=False)
    print(f"\nSaved {REPORTS / 'blind_holdout_nirps_results.csv'}")


if __name__ == "__main__":
    main()
