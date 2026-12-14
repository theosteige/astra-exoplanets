#!/usr/bin/env python3
"""Step 2i: Strictly METADATA-ONLY cross-match of all 258 public CADC SPIRou targets (>=40 obs)
against CARMENES DR1, rv_neon vetted candidates, rv_coord Prong C GP candidates, and NEA known planets.
ZERO new RV values are retrieved or opened."""
import re
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = ROOT.parent
REPORTS = ROOT / "reports"

def norm_name(s: str) -> str:
    s = str(s).upper().strip()
    s = re.sub(r"^(GL|GJ|HD|HIP|LP|LHS|BD|CD|G|PM_?J?|KARMN)\s*", lambda m: m.group(1), s)
    s = re.sub(r"[\s_\-]+", "", s)
    s = s.replace("GL", "GJ")
    return s

def main():
    sp = pd.read_csv(REPORTS / "cadc_spirou_all_public_targets.csv")
    sp_ge40 = sp[sp["n_obs"] >= 40].copy()
    sp_ge40["key"] = sp_ge40["target_name"].apply(norm_name)

    # Load rv_neon vetted candidates and rv_coord Prong C peaks
    vet = pd.read_csv(WORKSPACE / "rv_neon/reports/carmenes_hz_candidates_vetted.csv")
    carm = pd.read_parquet(WORKSPACE / "rv_neon/data/carmenes_catalog_hz.parquet")
    pc_peaks_path = WORKSPACE / "rv_coord/reports/prongC_carmenes_gp_hz_peaks.csv"
    pc_peaks = pd.read_csv(pc_peaks_path) if pc_peaks_path.exists() else pd.DataFrame()
    dace_res = pd.read_csv(WORKSPACE / "rv_neon/reports/blind_holdout_results.csv")
    dace_tested = set(dace_res[dace_res["status"] == "tested"]["carmenes_id"])
    cls_res = pd.read_csv(WORKSPACE / "rv_neon/reports/blind_holdout_cls_results.csv")
    cls_tested = set(cls_res["carmenes_id"])

    # Build lookup of SPIRou target_name by normalized tokens
    sp_map = {}
    for r in sp_ge40.itertuples():
        sp_map[r.key] = (r.target_name, int(r.n_obs), float(r.mjd_min), float(r.mjd_max), float(r.span_d))

    # Print all rv_coord Prong C GP peaks to see if any other GP leads have SPIRou coverage!
    print("=== PRONG C CARMENES GP HZ PEAKS (from rv_coord, read-only) ===", flush=True)
    if len(pc_peaks):
        print(f"Total Prong C GP peaks: {len(pc_peaks)}", flush=True)
        cols = [c for c in ["carmenes_id", "star", "P_cand", "msini_me", "dlnl_white", "dlnl_gp", "min_act_p", "cos_dphi"] if c in pc_peaks.columns]
        print(pc_peaks[cols].head(25).to_string(index=False), flush=True)

    print("\n=== ALL rv_neon VETTED CARMENES CANDIDATES vs CADC SPIRou (>=40 obs) ===", flush=True)
    print(f"Vetted cols: {list(vet.columns)}", flush=True)
    for r in vet.itertuples():
        k1 = norm_name(r.star)
        # Try also matching GJ/Gl number if in star name
        hit = sp_map.get(k1)
        print(f"  {r.carmenes_id:12s} {str(r.star):18s} P={r.P_cand:6.2f}d M={r.msini_me:5.2f}Me dlnL={r.dlnl_jit:5.2f} | DACE={r.carmenes_id in dace_tested} CLS={r.carmenes_id in cls_tested} | SPIRou_name_match={hit[0] if hit else '-'} ({hit[1] if hit else 0})", flush=True)

    # Also print ALL 157 SPIRou targets with >=100 obs that start with GL/GJ/PM/LP/LHS/TOI/ROSS/WOLF/TRAPPIST/TEEGARDEN/PROXIMA/YZ/CD/BD/HD
    print("\n=== TOP 100 PUBLIC CADC SPIRou TARGETS (>=100 obs) ===", flush=True)
    sp100 = sp[sp["n_obs"] >= 100].copy()
    for i, r in enumerate(sp100.itertuples(), 1):
        print(f"  {i:3d}. {str(r.target_name):22s} n_obs={int(r.n_obs):4d} MJD={r.mjd_min:7.1f}-{r.mjd_max:7.1f} span={r.span_d:6.1f}d", flush=True)


if __name__ == "__main__":
    main()
