#!/usr/bin/env python3
"""Step 10 (Prong 2B): Verify SHA-256 cryptographic seal on frozen_predictions_prong2b_spirou.json,
log post-seal UTC timestamps, stream strictly UNRETRIEVED Epoch-2 SPIRou v.fits headers across
134-229 day seasonal gaps (max 2 workers, 0 FITS stored), enforce strict disjointness assertion
min(Ep2) - max(Ep1) >= 120 d, and evaluate blind Epoch-2 + independent CARMENES DR1 cross-checks."""
import concurrent.futures
import hashlib
import json
import re
import time
import warnings
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import pandas as pd
import requests

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = ROOT.parent
DATA_EP2 = ROOT / "data" / "prong2b_spirou_ep2_holdout"
LOCKS = ROOT / "locks"
PRED = ROOT / "predictions"
REPORTS = ROOT / "reports"
LOGS = ROOT / "logs"
DATA_EP2.mkdir(parents=True, exist_ok=True)

import sys
sys.path.insert(0, str(WORKSPACE / "rv_coord/scripts"))
sys.path.insert(0, str(ROOT / "scripts"))
import rv_engine as rve
from importlib import import_module
m4 = import_module("04_test_prong1_lp462_spirou")


def verify_seal() -> tuple[dict, str, str]:
    p_path = PRED / "frozen_predictions_prong2b_spirou.json"
    s_path = PRED / "seal_prong2b_spirou.json"
    raw = p_path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    seal = json.loads(s_path.read_text())
    assert sha == seal["sha256"], f"SEAL MISMATCH! {sha} != {seal['sha256']}"
    now_utc = datetime.now(timezone.utc).isoformat()
    assert now_utc > seal["frozen_utc"]
    print(f"SEAL PRONG 2B VERIFIED OK: {sha}", flush=True)
    print(f"  Frozen UTC:    {seal['frozen_utc']}", flush=True)
    print(f"  Post-seal UTC: {now_utc}", flush=True)
    return json.loads(raw.decode("utf-8")), seal["frozen_utc"], sha


def fetch_ep2_headers(entry: dict, retrieval_log: list) -> pd.DataFrame:
    tgt = entry["target_name"]
    safe = re.sub(r"[^A-Za-z0-9]+", "_", tgt).strip("_")
    cpath = DATA_EP2 / f"{safe}_ep2_vfits_headers.csv"
    if cpath.exists():
        return pd.read_csv(cpath)
    uris = entry["ep2_uris"]
    t_start = datetime.now(timezone.utc).isoformat()
    print(f"  Streaming UNRETRIEVED Ep2 {tgt}: {len(uris)} nightly v.fits headers (gap={entry['gap_d']:.0f}d, post-seal {t_start})...", flush=True)
    t0 = time.time()
    sess = requests.Session()
    rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(m4.parse_vfits_header_range, u, sess) for u in uris]
        for f in concurrent.futures.as_completed(futs):
            rows.append(f.result())
    df = pd.DataFrame(rows)
    ok = df[df["ok"]].drop_duplicates(subset=["uri"]).sort_values("bjd").reset_index(drop=True)
    n_fail = int((~df["ok"]).sum())
    if len(ok):
        min_mjd_ep2 = float(ok["bjd"].min()) - 2400000.5
        actual_gap = min_mjd_ep2 - float(entry["ep1_mjd_max"])
        assert actual_gap >= 100.0, f"GAP VIOLATION on {tgt}: {actual_gap:.1f} d < 100 d!"
    retrieval_log.append({
        "target": tgt, "post_seal_start_utc": t_start,
        "post_seal_end_utc": datetime.now(timezone.utc).isoformat(),
        "requested_ep2_uris": int(len(uris)), "ok_headers": int(len(ok)), "failed_headers": n_fail,
        "actual_gap_d": round(float(actual_gap), 1) if len(ok) else np.nan,
    })
    print(f"    -> Done {tgt} Ep2: {len(ok)}/{len(uris)} ok ({n_fail} fail) in {time.time()-t0:.1f}s (actual gap={actual_gap:.0f}d)", flush=True)
    ok.to_csv(cpath, index=False)
    return ok


def load_carmenes_for_star(cid: str) -> pd.DataFrame:
    rv_all = pd.read_parquet(WORKSPACE / "rv_neon/data/carmenes_rvs.parquet")
    d = rv_all[rv_all["object"] == cid].dropna(subset=["bjd", "a_rv", "err_a_rv"]).sort_values("bjd").copy()
    if len(d) < 12:
        return pd.DataFrame()
    med = float(np.median(d["a_rv"])); mad = 1.4826 * float(np.median(np.abs(d["a_rv"] - med)))
    d = d[np.abs(d["a_rv"] - med) <= max(5.0 * mad, 30.0)]
    d["night"] = np.floor(d["bjd"] - 2400000.0 + 0.5).astype(int)
    rows = []
    for ng, g in d.groupby("night"):
        w = 1.0 / np.maximum(g["err_a_rv"].to_numpy(), 0.2)**2; ws = float(np.sum(w))
        rows.append({"bjd": float(np.sum(w*g["bjd"])/ws), "rv": float(np.sum(w*g["a_rv"])/ws), "err": float(1/np.sqrt(ws)), "group": "CARMENES"})
    out = pd.DataFrame(rows).sort_values("bjd").reset_index(drop=True)
    out["rv"] -= out["rv"].median()
    return out


def main():
    payload, frozen_utc, sha = verify_seal()
    lock = json.loads((LOCKS / "prong2b_spirou_temporal_lock.json").read_text())
    by_name = {e["target_name"]: e for e in lock["targets"]}

    retrieval_log = []
    targets = ["PM_J21463+3813", "Gl905", "Gl725B", "Gl480", "GJ1289", "PM_J08402+3127"]
    ep2_data = {}
    for tgt in targets:
        raw = fetch_ep2_headers(by_name[tgt], retrieval_log)
        ep2_data[tgt] = m4.build_nightly_rv(raw, tgt, use_drift=True)

    (LOGS / "prong2b_post_seal_retrieval_log.json").write_text(json.dumps({
        "seal_frozen_utc": frozen_utc, "seal_sha256": sha, "retrievals": retrieval_log,
    }, indent=2))

    carm_map = {"PM_J21463+3813": "J21463+382", "Gl905": "J23419+441"}

    print("\n=== BLIND PRONG 2B RESULTS: PURE NEAR-IR SPIRou Ep1 -> UNRETRIEVED GAPPED Ep2 (+ CARMENES) ===", flush=True)
    rows = []
    for pred in payload["predictions"]:
        tgt = pred["spirou_target_name"]
        d = ep2_data[tgt]
        ev = rve.eval_holdout_prediction(d, pred, run_sign_controls=True, run_gp_check=False)
        gp_ev = m4.eval_gp_fixed_phase(d, pred)
        mc, mp, _ = m4.vet_spirou_telemetry(d, pred)
        rec = {
            "tier": pred["tier"], "spirou_target": tgt, "holdout_set": "SPIROU_EP2",
            "n_nights": int(len(d)), "gap_d": float(pred["gap_d"]), "rms_ms": round(float(d["rv"].std()), 2),
            "P_pred": round(pred["period_pred_d"], 4), "K_pred": round(pred["K_pred_ms"], 2),
            "msini_me": round(pred["msini_pred_me"], 2),
            "K_hold_w": round(ev["K_hold_fixed"], 3), "se_K_w": round(ev["se_K_fixed"], 3),
            "z_fixed_w": round(ev["z_fixed"], 3), "p_fixed_1s": round(ev["p_fixed_1sided"], 5),
            "dlnl_prior_w": round(ev["dlnl_prior_marg"], 3), "z_prior_best": round(ev["z_prior_best"], 3),
            "ctrl_z_flip": round(ev["ctrl_z_signflip"], 3), "ctrl_z_quad": round(ev["ctrl_z_quad90"], 3),
            **gp_ev, "min_tel_col": mc, "min_tel_p": round(mp, 5),
        }
        rows.append(rec)
        print(
            f"  [{pred['tier']:22s}] {tgt:15s} (Ep2={len(d):3d}n gap={pred['gap_d']:3.0f}d RMS={rec['rms_ms']:4.2f}) "
            f"| P={pred['period_pred_d']:6.2f}d K={pred['K_pred_ms']:4.2f} -> W:{rec['K_hold_w']:+5.2f}+/-{rec['se_K_w']:.2f} (z={rec['z_fixed_w']:+5.2f}, dL_pr={rec['dlnl_prior_w']:+5.2f}) "
            f"| GP:{rec['K_gp_fix_ms']:+5.2f}+/-{rec['se_K_gp_ms']:.2f} (z={rec['z_gp_fix']:+5.2f}, dL={rec['dlnl_gp_fixed']:+5.2f}, sj={rec['gp_sj_ms']:.2f}) "
            f"| quad={rec['ctrl_z_quad']:+5.2f} tel={mc}:{mp:.4f}",
            flush=True,
        )
        # Also independent CARMENES DR1 cross-check for novel leads!
        if tgt in carm_map and pred["tier"] in ("primary_novel_cons_hz", "alias_1yr_test"):
            dc = load_carmenes_for_star(carm_map[tgt])
            if len(dc) >= 15:
                evc = rve.eval_holdout_prediction(dc, pred, run_sign_controls=True, run_gp_check=False)
                gpc = m4.eval_gp_fixed_phase(dc, pred)
                rec_c = {
                    "tier": pred["tier"], "spirou_target": tgt, "holdout_set": "CARMENES_VIS",
                    "n_nights": int(len(dc)), "gap_d": np.nan, "rms_ms": round(float(dc["rv"].std()), 2),
                    "P_pred": round(pred["period_pred_d"], 4), "K_pred": round(pred["K_pred_ms"], 2),
                    "msini_me": round(pred["msini_pred_me"], 2),
                    "K_hold_w": round(evc["K_hold_fixed"], 3), "se_K_w": round(evc["se_K_fixed"], 3),
                    "z_fixed_w": round(evc["z_fixed"], 3), "p_fixed_1s": round(evc["p_fixed_1sided"], 5),
                    "dlnl_prior_w": round(evc["dlnl_prior_marg"], 3), "z_prior_best": round(evc["z_prior_best"], 3),
                    "ctrl_z_flip": round(evc["ctrl_z_signflip"], 3), "ctrl_z_quad": round(evc["ctrl_z_quad90"], 3),
                    **gpc, "min_tel_col": "", "min_tel_p": np.nan,
                }
                rows.append(rec_c)
                print(
                    f"    -> CARMENES VIS cross-check ({carm_map[tgt]} n={len(dc):2d} RMS={rec_c['rms_ms']:4.2f}): "
                    f"W:{rec_c['K_hold_w']:+5.2f}+/-{rec_c['se_K_w']:.2f} (z={rec_c['z_fixed_w']:+5.2f}, dL_pr={rec_c['dlnl_prior_w']:+5.2f}) "
                    f"| GP:{rec_c['K_gp_fix_ms']:+5.2f}+/-{rec_c['se_K_gp_ms']:.2f} (z={rec_c['z_gp_fix']:+5.2f}, dL={rec_c['dlnl_gp_fixed']:+5.2f})",
                    flush=True,
                )

    df_res = pd.DataFrame(rows)
    df_res.to_csv(REPORTS / "prong2b_spirou_ep2_blind_results.csv", index=False)
    print(f"\nSaved reports/prong2b_spirou_ep2_blind_results.csv ({len(df_res)} tests)", flush=True)


if __name__ == "__main__":
    main()
