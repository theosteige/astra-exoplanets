#!/usr/bin/env python3
"""Step 5c: Early novelty & prior-art audit for the 4 new Prong 2A CARMENES-GP HZ leads
(GJ 1093, Gl 15 B, PM_J22114+4059, Gl 408) BEFORE sealing or opening any SPIRou RVs."""
import json
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = ROOT.parent
REPORTS = ROOT / "reports"

import sys
sys.path.insert(0, str(WORKSPACE / "rv_coord/scripts"))
import novelty_check as nc


def main():
    cat = pd.read_parquet(WORKSPACE / "rv_neon/data/carmenes_catalog_hz.parquet")
    targets = [
        ("J06594+193", ["GJ 1093", "Gl 1093", "J06594+193", "LHS 223"], 13.93),
        ("J00184+440", ["Gl 15 B", "GJ 15 B", "GQ And", "J00184+440"], 24.48),
        ("J22114+409", ["PM J22114+4059", "J22114+409", "G 215-30", "1RXS J221124.3+410000"], 10.77),
        ("J11000+228", ["Gl 408", "GJ 408", "Ross 104", "J11000+228"], 50.30),
    ]
    out = {}
    for cid, names, per in targets:
        s = cat[cat["carmenes_id"] == cid].iloc[0]
        rep = nc.full_novelty_report(names, float(s["ra"]), float(s["dec"]), tic=-1, period_d=per)
        out[cid] = rep
        print(f"\n=== NOVELTY AUDIT: {names[0]} ({cid}, P={per}d, Prot_cat={s['p_rot']}) ===", flush=True)
        print(f"  NEA ps: {len(rep['nea_ps_all'])} rows -> {rep['nea_ps_all'][:3]}", flush=True)
        print(f"  arXiv hits: {len(rep['arxiv'])}", flush=True)
        for h in rep["arxiv"][:5]:
            print(f"    [{h['published']}] {h['id']} (P_hit={h['period_mentioned']}): {h['title'][:95]}", flush=True)
        print(f"  Trees: {rep['local_trees']}", flush=True)
    (REPORTS / "prong2a_novelty_audit.json").write_text(json.dumps(out, indent=2, default=str))
    print("\nSaved reports/prong2a_novelty_audit.json", flush=True)


if __name__ == "__main__":
    main()
