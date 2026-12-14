#!/usr/bin/env python3
"""Finish the 6 large multi-sector TESS SPOC TCE CSV runs in parallel (strictly catalog CSVs, zero flux/LC)."""
import concurrent.futures
import json
import subprocess
from pathlib import Path

OUT_DIR = Path("./bib211/data")
TIC_ID = "175264879"
tic_rows = json.loads((OUT_DIR / "02_mast_tic_120arcsec.json").read_text())
NEIGHBOR_TICS = {TIC_ID} | {str(r.get("ID")) for r in tic_rows if r.get("ID")}

FILES = [
    ("tess2018206190142-s0001-s0065_dvr-tcestats.csv", "s0001-s0065"),
    ("tess2018206190142-s0001-s0069_dvr-tcestats.csv", "s0001-s0069"),
    ("tess2018206190142-s0001-s0096_dvr-tcestats.csv", "s0001-s0096"),
    ("tess2019199201929-s0014-s0055_dvr-tcestats.csv", "s0014-s0055"),
    ("tess2019199201929-s0014-s0060_dvr-tcestats.csv", "s0014-s0060"),
    ("tess2019199201929-s0014-s0086_dvr-tcestats.csv", "s0014-s0086"),
]

def scan_one(fn, sectors):
    u = f"https://archive.stsci.edu/missions/tess/catalogs/tce/{fn}"
    proc = subprocess.Popen(["curl", "-fsSL", "--max-time", "240", "-A", "k2-biblio-audit/1.0", u], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    n = 0
    hits = []
    for raw in proc.stdout:
        ln = raw.strip()
        if not ln or ln.startswith("#"):
            continue
        n += 1
        parts = ln.split(",")
        for p in parts[:3]:
            ps = p.strip().strip('"').lstrip("0")
            if ps in NEIGHBOR_TICS:
                hits.append({"tic": ps, "is_target": ps == TIC_ID, "line": ln[:350]})
                break
    _, err = proc.communicate()
    if proc.returncode != 0:
        return {"file": fn, "sectors": sectors, "error": f"curl rc={proc.returncode}: {err[:200]}"}
    return {"file": fn, "sectors": sectors, "rows": max(0, n - 1), "hits": hits}

with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
    futs = [ex.submit(scan_one, fn, sec) for fn, sec in FILES]
    results = [f.result() for f in futs]

tot = sum(r.get("rows", 0) for r in results)
all_hits = [h for r in results for h in r.get("hits", [])]
(OUT_DIR / "02d_tess_spoc_tce_remaining6.json").write_text(json.dumps({"total_rows": tot, "hits": all_hits, "runs": results}, indent=2))
for r in results:
    print(f"  {r['file']}: rows={r.get('rows')} hits={len(r.get('hits',[]))} err={r.get('error')}")
print(f"Remaining 6 runs complete: {tot:,} TCEs scanned, hits={len(all_hits)}")
