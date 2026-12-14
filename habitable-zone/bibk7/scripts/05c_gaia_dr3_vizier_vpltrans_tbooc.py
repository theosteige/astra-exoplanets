#!/usr/bin/env python3
"""
Step 5c: Query exact VizieR Gaia DR3 static non-RV tables I/358/vpltrans (planetary transits, 180"),
I/358/varisum (variability summary, 60"), and I/357/tbooc (astrometric two-body orbital solutions, 60")
for all 7 targets + neighbors (closing the two table-name gaps spotted in Step 5b).
"""
import json
import os
import re
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bibk7/data", exist_ok=True)


def parse_vizier_tsv(text):
    rows, hdr, skip_units = [], None, False
    for ln in text.splitlines():
        if not ln.strip() or ln.startswith("#"):
            continue
        parts = [p.strip() for p in ln.split("\t")]
        if hdr is None:
            hdr = parts
            skip_units = True
            continue
        if set(ln.replace("\t", "").strip()) <= {"-"}:
            skip_units = False
            continue
        if skip_units:
            skip_units = False
            if not any(re.search(r"\d+\.\d+", p) for p in parts[:3]):
                continue
        rows.append(dict(zip(hdr, parts)))
    return rows


def q_viz(src, ra, dec, rs, out_cols):
    params = {
        "-source": src,
        "-c": f"{ra:.7f} {dec:+.7f}",
        "-c.rs": str(rs),
        "-out": out_cols,
        "-out.max": "50",
        "-sort": "_r",
    }
    url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": "bibk7-c5c6-prior-art-audit/1.0"})
    with urllib.request.urlopen(req, timeout=22) as r:
        rows = parse_vizier_tsv(r.read().decode("utf-8", errors="replace"))
    return {"ok": True, "n_rows": len(rows), "rows": rows}


def main():
    d1 = json.load(open("bibk7/data/01_ephem_simbad_static_aliases.json"))
    targets = d1["targets_resolved_coords"]
    out = {"generated_utc": datetime.now(timezone.utc).isoformat(), "targets": {}}
    specs = [
        ("I/358/vpltrans", 180, "_r,Source,Per,e_Per,Depth,Dur,Ntrans"),
        ("I/358/varisum", 60, "_r,Source,Gmagmean,inEB,inRotMod,inPlanTrans,inShortTS"),
        ("I/357/tbooc", 60, "_r,Source,NSS,Per,e_Per,ecc,GoF,Signi"),
    ]
    for t in targets:
        k = t["key"]
        out["targets"][k] = {}
        for src, rs, cols in specs:
            res = q_viz(src, t["ra"], t["dec"], rs, cols)
            out["targets"][k][src] = res
            if res["n_rows"] > 0:
                print(f"  HIT {k} {src}: {res['n_rows']} rows -> {res['rows'][:2]}", flush=True)
            time.sleep(0.06)
    with open("bibk7/data/05c_gaia_dr3_vizier_vpltrans_tbooc.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Wrote bibk7/data/05c_gaia_dr3_vizier_vpltrans_tbooc.json", flush=True)


if __name__ == "__main__":
    main()
