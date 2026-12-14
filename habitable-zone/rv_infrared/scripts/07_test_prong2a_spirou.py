#!/usr/bin/env python3
"""Step 7: Verify SHA-256 cryptographic seal on frozen_predictions_prong2a_spirou.json,
log post-seal UTC timestamps, stream strictly UNOPENED CADC SPIRou APERO 0.7.295 v.fits headers
(max 2 workers, 0 FITS stored), and execute blind confirmation tests on GJ 1093, Gl 15 B, Gl 408,
PM_J22114+4059, Gl 687 b, and Gl 725 A b."""
import hashlib
import json
import warnings
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = ROOT.parent
PRED = ROOT / "predictions"
REPORTS = ROOT / "reports"
LOGS = ROOT / "logs"

import sys
sys.path.insert(0, str(WORKSPACE / "rv_coord/scripts"))
sys.path.insert(0, str(ROOT / "scripts"))
import rv_engine as rve
from importlib import import_module
m4 = import_module("04_test_prong1_lp462_spirou")


def verify_seal() -> tuple[dict, str, str]:
    p_path = PRED / "frozen_predictions_prong2a_spirou.json"
    s_path = PRED / "seal_prong2a_spirou.json"
    raw = p_path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    seal = json.loads(s_path.read_text())
    assert sha == seal["sha256"], f"SEAL MISMATCH! {sha} != {seal['sha256']}"
    now_utc = datetime.now(timezone.utc).isoformat()
    assert now_utc > seal["frozen_utc"]
    print(f"SEAL PRONG 2A VERIFIED OK: {sha}", flush=True)
    print(f"  Frozen UTC:    {seal['frozen_utc']}", flush=True)
    print(f"  Post-seal UTC: {now_utc}", flush=True)
    return json.loads(raw.decode("utf-8")), seal["frozen_utc"], sha


def main():
    payload, frozen_utc, sha = verify_seal()
    retrieval_log = []
    targets = ["GJ1093", "Gl15B", "Gl408", "PM_J22114+4059", "Gl687", "Gl725A"]
    sp_data = {}
    for tgt in targets:
        # 2 unique exposures per night (fast ~2.5 min/star, 0 FITS stored, max 2 workers)
        raw = m4.fetch_spirou_target_headers(tgt, max_per_night=2, retrieval_log=retrieval_log)
        sp_data[tgt] = m4.build_nightly_rv(raw, tgt, use_drift=True)

    (LOGS / "prong2a_post_seal_retrieval_log.json").write_text(json.dumps({
        "seal_frozen_utc": frozen_utc,
        "seal_sha256": sha,
        "retrievals": retrieval_log,
    }, indent=2))

    print("\n=== BLIND PRONG 2A RESULTS: NOVEL CARMENES GP HZ -> UNOPENED CADC SPIRou ===", flush=True)
    rows = []
    for pred in payload["predictions"]:
        tgt = pred["spirou_target_name"]
        d = sp_data.get(tgt)
        if d is None or len(d) < 12:
            print(f"  [SKIP] {pred['star_name']} ({tgt}): insufficient SPIRou nights", flush=True)
            continue
        ev = rve.eval_holdout_prediction(d, pred, run_sign_controls=True, run_gp_check=False)
        gp_ev = m4.eval_gp_fixed_phase(d, pred)
        mc, mp, pvals = m4.vet_spirou_telemetry(d, pred)
        rec = {
            "tier": pred["tier"], "carmenes_id": pred["carmenes_id"], "star_name": pred["star_name"],
            "spirou_target": tgt, "n_nights": int(len(d)), "n_exp_total": int(d["n_exp"].sum()),
            "rms_ms": round(float(d["rv"].std()), 2), "mad_ms": round(float(1.4826 * np.median(np.abs(d["rv"]))), 2),
            "P_pred": round(pred["period_pred_d"], 4), "sigma_P": round(pred["sigma_period_d"], 4),
            "K_pred": round(pred["K_pred_ms"], 2), "msini_me": round(pred["msini_pred_me"], 2),
            "K_hold_w": round(ev["K_hold_fixed"], 3), "se_K_w": round(ev["se_K_fixed"], 3),
            "z_fixed_w": round(ev["z_fixed"], 3), "p_fixed_1s": round(ev["p_fixed_1sided"], 5),
            "dlnl_prior_w": round(ev["dlnl_prior_marg"], 3), "z_prior_best": round(ev["z_prior_best"], 3),
            "ctrl_z_flip": round(ev["ctrl_z_signflip"], 3), "ctrl_z_quad": round(ev["ctrl_z_quad90"], 3),
            **gp_ev, "min_tel_col": mc, "min_tel_p": round(mp, 5),
        }
        rows.append(rec)
        print(
            f"  [{pred['tier']:24s}] {pred['star_name']:14s} ({tgt:14s} n={len(d):3d} RMS={rec['rms_ms']:5.2f}) "
            f"| P={pred['period_pred_d']:6.2f}d K={pred['K_pred_ms']:4.2f} -> W:{rec['K_hold_w']:+5.2f}+/-{rec['se_K_w']:.2f} (z={rec['z_fixed_w']:+5.2f}, dL_pr={rec['dlnl_prior_w']:+5.2f}) "
            f"| GP:{rec['K_gp_fix_ms']:+5.2f}+/-{rec['se_K_gp_ms']:.2f} (z={rec['z_gp_fix']:+5.2f}, dL={rec['dlnl_gp_fixed']:+5.2f}, sj={rec['gp_sj_ms']:.2f}) "
            f"| quad={rec['ctrl_z_quad']:+5.2f} tel={mc}:{mp:.4f}",
            flush=True,
        )

    df_res = pd.DataFrame(rows)
    df_res.to_csv(REPORTS / "prong2a_spirou_blind_results.csv", index=False)
    print(f"\nSaved reports/prong2a_spirou_blind_results.csv ({len(df_res)} tests)", flush=True)


if __name__ == "__main__":
    main()
