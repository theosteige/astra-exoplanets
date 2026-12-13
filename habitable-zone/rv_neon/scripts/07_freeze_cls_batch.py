#!/usr/bin/env python3
"""Prong 1A: CARMENES-only chromatic vetting + SHA-256 prediction freeze for the 4
northern CARMENES DR1 HZ candidates with Keck/HIRES CLS coverage (and 0 DACE coverage),
plus 2 CLS positive controls, BEFORE reading any Keck/HIRES RV values."""
import datetime
import hashlib
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module
s02 = import_module("02_carmenes_search")
s04 = import_module("04_carmenes_chromatic_vet")
s05 = import_module("05_freeze_predictions")

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
PRED = ROOT / "predictions"

CLS_FREEZE_LIST = [
    ("J00184+440", "GQ And", 15.2396, "primary_clean", "GJ 15 B, 1.49 Me, N_carm=104, CLS 1326b n=30"),
    ("J16167+672N", "EW Dra", 42.2798, "primary_clean", "GJ 617 B, 5.56 Me, N_carm=98, CLS 147379b n=39"),
    ("J18346+401", "LP 229-17", 31.1906, "primary_clean", "GJ 4063, 3.43 Me, N_carm=75, CLS gl4063 n=19"),
    ("J16167+672S", "HD 147379", 59.9013, "primary_clean", "GJ 617 A, 8.16 Me, N_carm=177, CLS 147379a n=90"),
    # Positive controls in CLS (known temperate planets predicted from CARMENES DR1 alone)
    ("J07274+052", "Luyten's Star", 18.6739, "positive_control", "Known planet GJ 273 b (18.650 d) — CLS check"),
    ("J13299+102", "BD+11 2576", 140.4300, "positive_control", "Known planet GJ 514 b (140.43 d) — CLS check"),
]


def main():
    cat = pd.read_parquet(DATA / "carmenes_catalog_hz.parquet").set_index("carmenes_id")
    rvs = pd.read_parquet(DATA / "carmenes_rvs.parquet")
    with open(DATA / "strict_known_planets.json") as f:
        known_map = json.load(f)

    preds = []
    for cid, name, P_init, tier, note in CLS_FREEZE_LIST:
        # 1. Fetch CAB CSV for CRX check (CARMENES only!)
        p_crx, r_crx = np.nan, np.nan
        try:
            cab = s04.fetch_cab_summary(cid)
            dc = cab[(cab["FLAG"] == 0) & np.isfinite(cab["BJD"]) & np.isfinite(cab["AVC"]) & np.isfinite(cab["CRX"])].copy()
            dc["night"] = np.floor(dc["BJD"]).astype(np.int64)
            gc = dc.groupby("night", as_index=False).mean(numeric_only=True).sort_values("BJD")
            tc = gc["BJD"].to_numpy() - float(gc["BJD"].mean())
            X0c = np.column_stack([np.ones_like(tc), tc / max(float(np.ptp(tc)), 1.0)])
            _, _, _, _, _, p_crx = s04.fit_sin_fixed_p(tc, gc["CRX"].to_numpy(), gc["E_CRX"].clip(lower=1.0).to_numpy(), X0c, P_init)
            r_crx = float(np.corrcoef(gc["CRX"], gc["AVC"])[0, 1])
        except Exception as e:
            print(f"  CAB note {cid}: {e}")

        star = cat.loc[cid]
        d = s02.clean_and_bin_star(rvs[rvs["object"] == cid])
        plist = known_map.get(cid, [])
        if tier == "positive_control":
            known_p = [p["period"] for p in plist if p["period"] is not None and abs(p["period"] - P_init) / P_init > 0.05]
        else:
            known_p = [p["period"] for p in plist if p["period"] is not None and p["period"] < 1.5 * float(np.ptp(d["bjd"]))]

        fit = s05.refine_nonlinear_carmenes(d, known_p, P_init)
        msini = s02.rv_amp_to_mearth(fit["K_pred_ms"], fit["period_pred_d"], float(star["mass"]))
        if tier == "primary_clean" and np.isfinite(p_crx) and p_crx < 0.001:
            tier_eff = "secondary_vetoed_crx"
        else:
            tier_eff = tier
        rec = {
            "carmenes_id": cid, "star": name,
            "ra_j2000": float(star["ra"]), "dec_j2000": float(star["dec"]),
            "mass_msun": float(star["mass"]),
            "p_hz_in_opt": float(star["p_hz_in_opt"]), "p_hz_out_opt": float(star["p_hz_out_opt"]),
            "tier": tier_eff, "note": note,
            "known_periods_subtracted": known_p,
            "msini_pred_me": float(msini),
            "carmenes_p_crx": None if not np.isfinite(p_crx) else float(p_crx),
            "carmenes_r_crx": None if not np.isfinite(r_crx) else float(r_crx),
            **fit,
        }
        preds.append(rec)
        print(f"FROZEN_CLS [{tier_eff:20s}] {cid:11s} {name:14s} P={fit['period_pred_d']:8.4f}+/-{fit['sigma_period_d']:6.4f}d K={fit['K_pred_ms']:5.2f} m/s ({msini:4.2f} Me) dlnL={fit['dlnl_carmenes']:5.2f} p_crx={p_crx:.4f}")

    payload = {
        "protocol_version": "rv_neon_blind_holdout_cls_v1",
        "frozen_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "discovery_dataset": "CARMENES DR1 (GAVO TAP + CAB CRX)",
        "holdout_rule": "Strictly disjoint Keck/HIRES + APF (CLS Rosenthal et al. 2021, cls6.parquet) with SVal activity vetting.",
        "sign_convention": "v_pred(t) = a_cos * cos(2*pi*(t - t_ref_bjd)/P) + b_sin * sin(2*pi*(t - t_ref_bjd)/P), t in BJD TDB, v in m/s.",
        "predictions": preds,
    }
    raw = json.dumps(payload, indent=2).encode("utf-8")
    p_out = PRED / "frozen_predictions_cls.json"
    p_out.write_bytes(raw)
    sha = hashlib.sha256(raw).hexdigest()
    (PRED / "seal_cls.json").write_text(json.dumps({"file": str(p_out), "sha256": sha, "frozen_utc": payload["frozen_utc"], "n": len(preds)}, indent=2) + "\n")
    (PRED / "seal_cls.sha256").write_text(f"{sha}  frozen_predictions_cls.json\n")
    print(f"\nCLS SEAL WRITTEN: {sha} ({payload['frozen_utc']})")


if __name__ == "__main__":
    main()
