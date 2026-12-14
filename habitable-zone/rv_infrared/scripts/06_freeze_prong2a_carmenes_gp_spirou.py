#!/usr/bin/env python3
"""Step 6: Explicitly freeze and SHA-256 seal Prong 2A blind predictions
(Novel CARMENES DR1 GP Conservative/Optimistic HZ leads on GJ 1093, Gl 15 B, Gl 408,
and Prot/3 caution test PM_J22114+4059 + strictly unopened positive controls Gl 687 b & Gl 725 A b)
BEFORE opening ANY SPIRou velocities for these stars!"""
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = ROOT.parent
PRED = ROOT / "predictions"
PRED.mkdir(parents=True, exist_ok=True)

import sys
sys.path.insert(0, str(ROOT / "scripts"))
from importlib import import_module
m3 = import_module("03_freeze_prong1_lp462_spirou")


def main():
    cat = pd.read_parquet(WORKSPACE / "rv_neon/data/carmenes_catalog_hz.parquet")
    rv_all = pd.read_parquet(WORKSPACE / "rv_neon/data/carmenes_rvs.parquet")

    specs = [
        # Novel Cons-HZ CARMENES GP leads with deep UNOPENED CADC SPIRou (664-774 obs!)
        ("J06594+193", 13.93, "primary_novel_cons_hz", "GJ1093", True, [],
         "GJ 1093 (M5V): 100% novel Cons HZ (2.15 Me, K=2.38 m/s, dlnL_GP=10.11, all 8 act clean min_p=0.276, half-split cos=+0.96; 664 unopened SPIRou obs)"),
        ("J06594+193", 14.47, "alias_1yr_test", "GJ1093", True, [],
         "GJ 1093 1-yr alias (14.47d) companion peak"),
        ("J00184+440", 24.48, "primary_novel_cons_hz", "Gl15B", True, [],
         "Gl 15 B / GQ And: 100% novel Cons HZ (1.35 Me, K=1.00 m/s, dlnL_GP=10.34, all 8 act clean min_p=0.101, half-split cos=+0.97; 771 unopened SPIRou obs)"),
        ("J00184+440", 15.23, "secondary_novel_cons_hz", "Gl15B", False, [],
         "Gl 15 B / GQ And 15.23d Cons HZ lead (1.08 Me; previously noisy CLS only; 771 unopened SPIRou obs)"),
        ("J11000+228", 50.30, "secondary_caution_hz", "Gl408", True, [],
         "Gl 408 Cons HZ 50.30d GP lead (3.72 Me, dlnL_GP=8.04, ccf_fwhm p=0.036; 724 unopened SPIRou obs)"),
        ("J22114+409", 10.77, "caution_prot3_test", "PM_J22114+4059", True, [],
         "PM J22114+4059 10.77d Opt HZ GP peak (3.42 Me, K=3.35 m/s, caution: near Prot/3 = 30/3 = 10.0d; 774 unopened SPIRou obs)"),
        # Strictly unopened positive controls in Prong 2A
        ("J17364+683", 38.14, "positive_control", "Gl687", False, [],
         "Known Neptune-mass planet GJ 687 b (38.14d, K=6.4 m/s; 913 unopened SPIRou obs)"),
        ("J18427+596N", 11.22, "positive_control", "Gl725A", False, [],
         "Known super-Earth Gl 725 A b (11.22d, K=1.7 m/s; 892 unopened SPIRou obs)"),
    ]

    preds = []
    for cid, p0, tier, sp_tgt, use_gp, kp, note in specs:
        p = m3.fit_carmenes_ephem(cid, p0, tier, sp_tgt, use_gp, kp, note, cat, rv_all)
        preds.append(p)
        print(
            f"  [{tier:24s}] {cid:11s} {p['star_name']:14s} -> SPIRou={sp_tgt:14s} | "
            f"P={p['period_pred_d']:7.4f}+/-{p['sigma_period_d']:.4f}d K={p['K_pred_ms']:4.2f}+/-{p['se_K_pred_ms']:.2f} "
            f"dlnL={p['dlnl_disc']:5.2f} (GP={p['dlnl_gp']:5.2f})",
            flush=True,
        )

    payload = {
        "campaign": "rv_infrared_prong2a_CARMENES_GP_to_Unopened_SPIRou",
        "frozen_utc": datetime.now(timezone.utc).isoformat(),
        "sign_convention": "v_pred(t) = A_pred * cos(2*pi*(t - t_ref_bjd)/P) + B_pred * sin(2*pi*(t - t_ref_bjd)/P), positive RV receding (m/s), t in BJD TDB.",
        "disjoint_data_choice": {
            "archive": "CADC CFHT/SPIRou public APERO 0.7.295 v.fits (HTTP Range header streaming, zero FITS stored)",
            "rv_estimator": "Nightly IVW MKT_ARV + RV_DRIFT*1000.0 (VERSION == 0.7.295, exact DRSOBJN match, 5-MAD clip), evaluated under white + celerite2 RotationTerm GP + telemetry vetting.",
            "secondary_trigger": "Any novel lead reaching z_fixed >= 2.5 or z_gp >= 2.5 triggers independent streaming t.fits Line-by-Line (LBL) + YJ/H/K chromatic verification.",
        },
        "blind_assertion": "ALL predictions fit exclusively on local discovery-only CARMENES DR1. ZERO CADC SPIRou velocities have been retrieved or inspected for GJ1093, Gl15B, Gl408, PM_J22114+4059, Gl687, or Gl725A.",
        "n_predictions": len(preds),
        "predictions": preds,
    }
    raw = json.dumps(payload, indent=2).encode("utf-8")
    p_path = PRED / "frozen_predictions_prong2a_spirou.json"
    p_path.write_bytes(raw)
    sha = hashlib.sha256(raw).hexdigest()
    seal = {"file": p_path.name, "sha256": sha, "frozen_utc": payload["frozen_utc"], "n_predictions": len(preds)}
    (PRED / "seal_prong2a_spirou.json").write_text(json.dumps(seal, indent=2))
    (PRED / "seal_prong2a_spirou.sha256").write_text(f"{sha}  {p_path.name}\n")
    print(f"\nCRYPTOGRAPHIC SEAL FROZEN (PRONG 2A): {sha} ({len(preds)} predictions)", flush=True)


if __name__ == "__main__":
    main()
