#!/usr/bin/env python3
"""Fetch lightweight CADC SODA FITS cutouts for CFHT MegaPrime, CFH12K, and Subaru Suprime-Cam."""
import hashlib
import json
import urllib.parse
from pathlib import Path
import requests

RA_C = 130.14660
DEC_C = 18.79670
BASE = Path("data/cutouts")
S = requests.Session()
S.headers.update({"User-Agent": "Mozilla/5.0 (compatible; archival-imaging-research/1.0)"})

# Exact SODA IDs from CADC DataLink
targets = [
    ("cfht_mp_i_5s_955441", "cadc:CFHT/955441p.fits.fz"),
    ("cfht_mp_i_5s_955442", "cadc:CFHT/955442p.fits.fz"),
    ("cfht_mp_i_30s_955444", "cadc:CFHT/955444p.fits.fz"),
    ("cfht_cfh12k_R_5s_531859", "cadc:CFHT/531859p.fits.fz"),
    ("subaru_sc_10s_52855", "cadc:SUBARUCADC/SUPA0052855p.fits.fz"),
    ("cfht_megapipe_i_mp9702", "cadc:CFHTSG/MegaPipe.246.218.I.MP9702.fits"),
    ("cfht_megapipe_r_mp9601", "cadc:CFHTSG/MegaPipe.246.218.R.MP9601.fits"),
]

res = {}
for key, soda_id in targets:
    url = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync?" + urllib.parse.urlencode({
        "ID": soda_id,
        "CIRCLE": f"{RA_C:.6f} {DEC_C:.6f} 0.014", # ~50" radius -> ~100" cutout
    })
    try:
        r = S.get(url, timeout=60)
        if r.status_code == 200 and len(r.content) > 1000 and (b"SIMPLE  =" in r.content[:2880] or r.content[:2] == b"\x1f\x8b"):
            outp = BASE / f"{key}.fits"
            outp.write_bytes(r.content)
            sha = hashlib.sha256(r.content).hexdigest()
            res[key] = {"status": "ok", "bytes": len(r.content), "sha256": sha, "soda_id": soda_id, "file": str(outp)}
            print(f"[OK] {key}: {len(r.content)/1024:.1f} KB")
        else:
            res[key] = {"status": "fail", "http": r.status_code, "bytes": len(r.content), "preview": r.text[:250], "soda_id": soda_id}
            print(f"[FAIL] {key}: HTTP {r.status_code}, {len(r.content)} B -> {r.text[:120].strip()}")
    except Exception as e:
        res[key] = {"status": "error", "error": str(e), "soda_id": soda_id}
        print(f"[ERR] {key}: {e}")

Path("outputs/cadc_cutouts_manifest.json").write_text(json.dumps(res, indent=2) + "\n")
