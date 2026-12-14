#!/usr/bin/env python3
"""
Step 08: STRICTLY POST-SEAL-2 BLIND HOLDOUT EXECUTION (Epoch 2)!
ENFORCES:
  1) Both Seal 1 (protocol_and_split_lock.sha256) AND Seal 2 (frozen_predictions_ep1.sha256)
     MUST exist and pass exact SHA-256 verification before a single Epoch 2 byte is requested!
  2) Queries ONLY the locked ep2_cntr_ids from neidl2 TAP (strictly later disjoint nights!).
  3) Evaluates ALL Track A (Positive Controls) and ALL Track B (Exploratory Sub-Threshold HZ Checks)
     strictly blindly against their frozen Seal 2 ephemerides — reported BOTH raw AND Epoch-2 LOSO-NZP!
  4) Logs exact network transfer bytes & SHA-256 into audit/network_budget_ledger.json.
No personal paths in any output.
"""
import hashlib
import io
import json
import math
import time
from datetime import datetime, timezone
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time

import neid_rv_engine as eng

ROOT = Path(__file__).resolve().parent.parent
PROTO_DIR = ROOT / "protocol"
AUDIT_DIR = ROOT / "audit"
DATA_EP2 = ROOT / "data/ep2"
RES_DIR = ROOT / "results"
DATA_EP2.mkdir(parents=True, exist_ok=True)

NEID_TAP = "https://neid.ipac.caltech.edu/TAP/sync"
KPNO = EarthLocation.of_site("Kitt Peak")

RV_COLS = [
    "cntr", "expid", "l2pid", "l2filename", "l2filepath", "swversion",
    "obsdate", "obsmjd", "exptime", "obsmode", "calobj", "skyobj",
    "extsnr", "seeing", "airmass", "flagged", "rejected", "l2infobits",
    "ccfjdsum", "ccfrvmod", "ccfrvsum", "dvrms", "ccfnoise", "ccflines", "driftval",
]


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def verify_seals():
    for fname, sname in [
        ("protocol_and_split_lock.json", "protocol_and_split_lock.sha256"),
        ("frozen_predictions_ep1.json", "frozen_predictions_ep1.sha256"),
    ]:
        fp = PROTO_DIR / fname
        sp = PROTO_DIR / sname
        assert fp.exists() and sp.exists(), f"Missing seal file: {fname}"
        exp = sp.read_text().strip().split()[0]
        act = hashlib.sha256(fp.read_bytes()).hexdigest()
        assert exp == act, f"SHA-256 mismatch for {fname}: {exp} != {act}"
        print(f"[SEAL VERIFIED] {fname}: {act}", flush=True)
    lock = json.loads((PROTO_DIR / "protocol_and_split_lock.json").read_bytes())
    seal2 = json.loads((PROTO_DIR / "frozen_predictions_ep1.json").read_bytes())
    return lock, seal2


def safe_slug(name: str) -> str:
    return "".join(c if c.isalnum() else "_" for c in name).strip("_")


def compute_berv_kms(ra_deg: float, dec_deg: float, bjd_arr: np.ndarray) -> np.ndarray:
    sc = SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg, frame="icrs")
    valid = np.isfinite(bjd_arr) & (bjd_arr > 2400000.0)
    out = np.full(len(bjd_arr), np.nan)
    if np.any(valid):
        t = Time(bjd_arr[valid], format="jd", scale="tdb")
        berv = sc.radial_velocity_correction(kind="barycentric", obstime=t, location=KPNO)
        out[valid] = berv.to_value(u.km / u.s)
    return out


def weighted_median(values: np.ndarray, weights: np.ndarray) -> float:
    order = np.argsort(values)
    v, w = values[order], weights[order]
    cw = np.cumsum(w)
    idx = int(np.searchsorted(cw, 0.5 * cw[-1]))
    return float(v[min(idx, len(v) - 1)])


def compute_ep2_loso_nzp(target_cid: int, target_mjds: np.ndarray, ref_bank: pd.DataFrame,
                         sigma_days: float = 20.0, max_window_days: float = 60.0):
    sub = ref_bank[ref_bank["cluster_id"] != target_cid]
    nzp = np.zeros(len(target_mjds), dtype=float)
    nzp_err = np.full(len(target_mjds), 0.3, dtype=float)
    if len(sub) < 5:
        return nzp, nzp_err
    rm = sub["mjd"].to_numpy(dtype=float)
    rr = sub["rv_ref"].to_numpy(dtype=float)
    re_w = 1.0 / (sub["err"].to_numpy(dtype=float) ** 2 + 1.0 ** 2)
    for idx, t0 in enumerate(target_mjds):
        dt = np.abs(rm - t0)
        in_w = dt <= max_window_days
        if np.sum(in_w) < 6:
            in_w = dt <= 120.0
        if np.sum(in_w) < 4:
            continue
        w = re_w[in_w] * np.exp(-0.5 * (dt[in_w] / sigma_days) ** 2)
        if np.sum(w) <= 0:
            continue
        val = weighted_median(rr[in_w], w)
        mad = 1.4826 * weighted_median(np.abs(rr[in_w] - val), w)
        neff = float((np.sum(w) ** 2) / np.sum(w * w))
        nzp[idx] = val
        nzp_err[idx] = max(1.253 * mad / math.sqrt(max(neff, 1.0)), 0.15)
    return nzp, nzp_err


def main():
    lock, seal2 = verify_seals()
    ledger_p = AUDIT_DIR / "network_budget_ledger.json"
    ledger = json.loads(ledger_p.read_text())

    # Fetch ALL locked Ep2 exposures (strictly Ep2 IDs ONLY!) if not already cached
    all_ep2_ids = {}
    all_ep1_ids = set()
    for t in lock["targets"]:
        for c in t["ep2_cntr_ids"]:
            all_ep2_ids[int(c)] = t["cluster_id"]
        for c in t["ep1_cntr_ids"]:
            all_ep1_ids.add(int(c))
    assert set(all_ep2_ids.keys()).isdisjoint(all_ep1_ids), "CRITICAL: Ep1/Ep2 cntr overlap!"

    ep2_summary_p = DATA_EP2 / "_ep2_fetch_summary.csv"
    if not ep2_summary_p.exists():
        print(f"[EP2 FETCH] Fetching {len(all_ep2_ids)} locked Epoch 2 holdout exposures across {len(lock['targets'])} stars...", flush=True)
        ep2_list = sorted(all_ep2_ids.keys())
        chunks = []
        cols_sql = ", ".join(RV_COLS)
        sess = requests.Session()
        tot_bytes = 0
        for i in range(0, len(ep2_list), 400):
            batch = ep2_list[i:i + 400]
            assert set(batch).isdisjoint(all_ep1_ids)
            q = f"SELECT {cols_sql} FROM neidl2 WHERE cntr IN ({','.join(str(x) for x in batch)}) ORDER BY obsmjd ASC"
            r = sess.post(NEID_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=60)
            r.raise_for_status()
            raw = r.content
            tot_bytes += len(raw)
            df_b = pd.read_csv(io.BytesIO(raw), low_memory=False)
            ret_ids = set(df_b["cntr"].astype(int).tolist())
            assert ret_ids.issubset(set(batch)) and ret_ids.isdisjoint(all_ep1_ids)
            chunks.append(df_b)
            ledger["total_bytes"] += len(raw)
            ledger["requests"].append({
                "utc": utc_now(),
                "label": f"neidl2_ep2_holdout_batch_{i//400:02d}",
                "url": NEID_TAP,
                "query_summary": f"SELECT {len(RV_COLS)} cols FROM neidl2 WHERE cntr IN ({len(batch)} locked Ep2 IDs)",
                "bytes": len(raw),
                "rows": len(df_b),
                "response_sha256": hashlib.sha256(raw).hexdigest(),
            })
            time.sleep(0.2)

        all_ep2_df = pd.concat(chunks, ignore_index=True)
        all_ep2_df["cluster_id"] = all_ep2_df["cntr"].astype(int).map(all_ep2_ids)
        ledger_p.write_text(json.dumps(ledger, indent=2) + "\n")
        print(f"[EP2 FETCH] Retrieved {len(all_ep2_df)}/{len(all_ep2_ids)} Ep2 rows ({tot_bytes/1e6:.2f} MB).", flush=True)

        summ = []
        for t in lock["targets"]:
            cid = int(t["cluster_id"])
            nm = t["best_name"]
            slug = f"cl{cid:04d}_{safe_slug(nm)}"
            sub = all_ep2_df[all_ep2_df["cluster_id"] == cid].sort_values("obsmjd").reset_index(drop=True)
            assert set(sub["cntr"].astype(int)).issubset(set(t["ep2_cntr_ids"]))
            bjd_use = pd.to_numeric(sub["ccfjdsum"], errors="coerce").fillna(
                pd.to_numeric(sub["obsmjd"], errors="coerce") + 2400000.5 + pd.to_numeric(sub["exptime"], errors="coerce").fillna(0.0) / 172800.0
            )
            sub["bjd_tdb"] = bjd_use
            sub["berv_kms"] = compute_berv_kms(t["ra_deg"], t["dec_deg"], bjd_use.to_numpy())
            sub["rv_mod_ms"] = pd.to_numeric(sub["ccfrvmod"], errors="coerce") * 1000.0
            sub["rv_sum_ms"] = pd.to_numeric(sub["ccfrvsum"], errors="coerce") * 1000.0
            sub["dvrms_ms"] = pd.to_numeric(sub["dvrms"], errors="coerce") * 1000.0
            sub["ccfnoise_ms"] = pd.to_numeric(sub["ccfnoise"], errors="coerce") * 1000.0
            sub["night_int"] = np.floor(sub["obsmjd"].astype(float)).astype(int)
            sub.to_csv(DATA_EP2 / f"{slug}_ep2.csv", index=False)
            summ.append({"cluster_id": cid, "best_name": nm, "slug": slug, "n_ep2_exp": len(sub), "n_ep2_nights": int(sub["night_int"].nunique())})
        pd.DataFrame(summ).to_csv(ep2_summary_p, index=False)

    # Build Epoch-2 LOSO-NZP reference bank from the exact same 17 quiet Ep1 reference star IDs!
    ep1_ref_cids = set(pd.read_csv(RES_DIR / "ep1_nzp_reference_bank.csv")["cluster_id"].astype(int).unique().tolist())
    lock_by_cid = {int(t["cluster_id"]): t for t in lock["targets"]}
    ep2_ref_rows = []
    for cid in sorted(ep1_ref_cids):
        t = lock_by_cid[cid]
        slug = f"cl{cid:04d}_{safe_slug(t['best_name'])}"
        raw2 = pd.read_csv(DATA_EP2 / f"{slug}_ep2.csv")
        ndf2 = eng.prepare_nightly_series(raw2)
        if len(ndf2) >= 5:
            rv0 = ndf2["rv"].to_numpy(dtype=float) - np.median(ndf2["rv"].to_numpy(dtype=float))
            for k in range(len(ndf2)):
                ep2_ref_rows.append({
                    "cluster_id": cid, "star": t["best_name"],
                    "mjd": float(ndf2["bjd"].iloc[k] - 2400000.5),
                    "rv_ref": float(rv0[k]),
                    "err": float(ndf2["err"].iloc[k]),
                })
    ep2_ref_bank = pd.DataFrame(ep2_ref_rows)
    print(f"[EP2 NZP BANK] {len(ep2_ref_bank)} Ep2 star-nights across {ep2_ref_bank['cluster_id'].nunique()} quiet stars.", flush=True)

    # Evaluate ALL frozen predictions from Seal 2 (Track A + Track B) strictly blindly!
    all_preds = seal2["track_a_positive_controls"] + seal2["track_b_exploratory_subthreshold_hz"]
    results = []
    for pred in all_preds:
        cid = int(pred["cluster_id"])
        nm = pred["best_name"]
        t = lock_by_cid[cid]
        slug = f"cl{cid:04d}_{safe_slug(nm)}"
        raw2 = pd.read_csv(DATA_EP2 / f"{slug}_ep2.csv")
        skip_clip = (pred["K_pred"] > 20.0) or (nm in {"*  54 Psc", "* rho CrB", "HD 190360"})
        ndf2_raw = eng.prepare_nightly_series(raw2, skip_mad_clip=skip_clip)
        if len(ndf2_raw) < 6:
            print(f"  [SKIP EP2] {pred['label']}: only {len(ndf2_raw)} valid Ep2 nights", flush=True)
            continue

        # Build Ep2 LOSO-NZP version
        ndf2_nzp = ndf2_raw.copy()
        mjds2 = ndf2_nzp["bjd"].to_numpy(dtype=float) - 2400000.5
        nzp2, nzp2_err = compute_ep2_loso_nzp(cid, mjds2, ep2_ref_bank)
        ndf2_nzp["rv"] = ndf2_nzp["rv"] - nzp2
        ndf2_nzp["err"] = np.hypot(ndf2_nzp["err"].to_numpy(dtype=float), nzp2_err)

        extra_p = pred.get("other_known_periods", [])
        ev_raw = eng.eval_blind_holdout(ndf2_raw, pred, extra_periods=extra_p)
        ev_nzp = eng.eval_blind_holdout(ndf2_nzp, pred, extra_periods=extra_p)

        # Check strict Seal 1 blind confirmation criteria on NZP (and raw):
        # z_fix >= 3.0, alpha in [0.4, 2.0], dlnl_prior_marg >= 3.0, dlnl_gp_hold >= 3.0, z_signflip <= -3.0, |z_quad| < z_fix, p_berv >= 0.005, p_diff >= 0.005
        passed_nzp = (
            ev_nzp["z_fix"] >= 3.0
            and 0.4 <= ev_nzp["alpha_hat"] <= 2.0
            and ev_nzp["dlnl_prior_marg"] >= 3.0
            and (np.isfinite(ev_nzp["dlnl_gp_hold"]) and ev_nzp["dlnl_gp_hold"] >= 3.0)
            and ev_nzp["z_signflip"] <= -3.0
            and abs(ev_nzp["z_quad90"]) < ev_nzp["z_fix"]
            and ev_nzp["p_berv_ep2"] >= 0.005
            and ev_nzp["p_diff_ep2"] >= 0.005
        )
        results.append({
            "track": pred["track"],
            "cluster_id": cid,
            "best_name": nm,
            "label": pred["label"],
            "P_pred_d": round(pred["P_pred"], 4),
            "K_pred_ms": round(pred["K_pred"], 3),
            "ep1_dlnl_w": pred["ep1_dlnl_white"],
            "ep1_dlnl_gp": pred["ep1_dlnl_gp"],
            "n_ep2_nights": ev_nzp["n_ep2_nights"],
            "ep2_span_d": ev_nzp["ep2_span_d"],
            # Raw Ep2
            "z_fix_raw": ev_raw["z_fix"],
            "alpha_raw": ev_raw["alpha_hat"],
            "dlnl_prior_raw": ev_raw["dlnl_prior_marg"],
            # LOSO-NZP Ep2
            "z_fix_nzp": ev_nzp["z_fix"],
            "p_fix_1s_nzp": ev_nzp["p_fix_1sided"],
            "alpha_nzp": ev_nzp["alpha_hat"],
            "K_hold_nzp": ev_nzp["K_hold_fix"],
            "se_K_hold_nzp": ev_nzp["se_K_hold_fix"],
            "dlnl_fix_nzp": ev_nzp["dlnl_fix"],
            "dlnl_prior_nzp": ev_nzp["dlnl_prior_marg"],
            "z_prior_best_nzp": ev_nzp["z_prior_best"],
            "z_gp_fix_nzp": ev_nzp["z_gp_fix"],
            "dlnl_gp_hold_nzp": ev_nzp["dlnl_gp_hold"],
            "z_signflip_nzp": ev_nzp["z_signflip"],
            "z_quad90_nzp": ev_nzp["z_quad90"],
            "dphi_deg_nzp": ev_nzp["dphi_deg"],
            "p_berv_ep2": ev_nzp["p_berv_ep2"],
            "p_diff_ep2": ev_nzp["p_diff_ep2"],
            "passed_blind_confirm_nzp": bool(passed_nzp),
        })

    res_df = pd.DataFrame(results)
    res_df.to_csv(RES_DIR / "ep2_blind_holdout_results.csv", index=False)

    cols_show = [
        "label", "P_pred_d", "K_pred_ms", "n_ep2_nights",
        "z_fix_raw", "z_fix_nzp", "alpha_nzp", "dlnl_prior_nzp", "dlnl_gp_hold_nzp",
        "z_signflip_nzp", "z_quad90_nzp", "dphi_deg_nzp", "passed_blind_confirm_nzp"
    ]
    print("\n=== TRACK A: POSITIVE CONTROLS BLIND HOLDOUT RESULTS (Epoch 2) ===", flush=True)
    print(res_df[res_df["track"] == "TRACK_A_POSITIVE_CONTROL"][cols_show].to_string(index=False), flush=True)

    print("\n=== TRACK B: EXPLORATORY SUB-THRESHOLD HZ BLIND HOLDOUT RESULTS (Epoch 2) ===", flush=True)
    print(res_df[res_df["track"] == "TRACK_B_EXPLORATORY_SUBTHRESHOLD_HZ"][cols_show].to_string(index=False), flush=True)
    print(f"\nCumulative network transfer: {ledger['total_bytes']/1e6:.2f} MB / 2500.00 MB", flush=True)


if __name__ == "__main__":
    main()
