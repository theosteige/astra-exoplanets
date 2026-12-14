#!/usr/bin/env python3
"""Fetch lightweight static direct-imaging FITS cutouts for EPIC 211904757 / TIC 175264879:
- DSS1 (POSS-I red/blue) & DSS2 (POSS-II red/ir) historical plates
- 2MASS Ks cutout (via IRSA SIA)
- Pan-STARRS1 (PS1) g, r, i, z, y stack cutouts (60"x60")
- DESI Legacy Imaging Survey DR10 (g, r, i, z) cutout (67"x67")
- SDSS cutout (67"x67")
- CFHT MegaPrime (5.1s i-band 955441p, 955442p; 30s 955444p; CFH12K 5s R 531859p) & Subaru Suprime-Cam (10s W-J-VR SUPA0052855p) via CADC SODA cutouts
- Full PS1 DR2 mean catalog within 30"
"""
import hashlib
import json
import math
import urllib.parse
from pathlib import Path
import requests

RA_2017 = 130.14671082072243
DEC_2017 = 18.796492301973693
dt = -17.5
RA_J2000 = RA_2017 + (48.27844 / 1000.0 / 3600.0) * dt / math.cos(math.radians(DEC_2017))
DEC_J2000 = DEC_2017 + (-92.23222 / 1000.0 / 3600.0) * dt

# Use midpoint ~2010 coords for centering cutouts so star is near center at all epochs
RA_C = 130.14660
DEC_C = 18.79670

S = requests.Session()
S.headers.update({"User-Agent": "Mozilla/5.0 (compatible; archival-imaging-research/1.0)"})

BASE = Path("data/cutouts")
BASE.mkdir(parents=True, exist_ok=True)
manifest = {}

def save_url(key, url, outpath, timeout=45):
    try:
        r = S.get(url, timeout=timeout)
        if r.status_code == 200 and len(r.content) > 500:
            # Verify it's actually FITS or CSV if expected
            if str(outpath).endswith(".fits") and not r.content[:6] in (b"SIMPLE", b"\x1f\x8b\x08\x00\x00\x00") and b"SIMPLE  =" not in r.content[:2880]:
                manifest[key] = {"status": "not_fits", "http": r.status_code, "bytes": len(r.content), "preview": r.content[:200].decode("latin1", errors="ignore"), "url": url}
                print(f"[SKIP-NOT-FITS] {key}: {len(r.content)} B")
                return
            outpath.parent.mkdir(parents=True, exist_ok=True)
            outpath.write_bytes(r.content)
            sha = hashlib.sha256(r.content).hexdigest()
            manifest[key] = {"status": "ok", "bytes": len(r.content), "sha256": sha, "file": str(outpath), "url": url}
            print(f"[OK] {key}: {len(r.content)/1024:.1f} KB -> {outpath}")
        else:
            manifest[key] = {"status": "fail", "http": r.status_code, "bytes": len(r.content), "preview": r.text[:200], "url": url}
            print(f"[FAIL] {key}: HTTP {r.status_code} ({len(r.content)} B)")
    except Exception as e:
        manifest[key] = {"status": "error", "error": str(e), "url": url}
        print(f"[ERR] {key}: {e}")

# 1. DSS1 & DSS2 historical plates (2'x2')
for surv in ["poss1_red", "poss1_blue", "poss2ukstu_red", "poss2ukstu_ir"]:
    u = f"https://archive.stsci.edu/cgi-bin/dss_search?v={surv}&r={RA_C:.6f}&d={DEC_C:.6f}&e=J2000&h=2.0&w=2.0&f=fits&c=none"
    save_url(f"dss_{surv}", u, BASE / f"dss_{surv}.fits")

# 2. Pan-STARRS1 stack cutouts (240x240 pix = 60"x60" at 0.25"/pix)
ps1_list_url = f"https://ps1images.stsci.edu/cgi-bin/ps1filenames.py?ra={RA_C:.6f}&dec={DEC_C:.6f}&filters=grizy"
r = S.get(ps1_list_url, timeout=30)
r.raise_for_status()
for line in r.text.strip().splitlines()[1:]:
    parts = line.split()
    filt = parts[4]
    fname = parts[7]
    u = f"https://ps1images.stsci.edu/cgi-bin/fitscut.cgi?ra={RA_C:.6f}&dec={DEC_C:.6f}&size=240&format=fits&red={urllib.parse.quote(fname)}"
    save_url(f"ps1_{filt}", u, BASE / f"ps1_{filt}.fits")

# 3. DESI Legacy Survey DR10 (g,r,i,z) & SDSS cutouts (256x256 pix = 67"x67")
for band in ["g", "r", "i", "z"]:
    u = f"https://www.legacysurvey.org/viewer/cutout.fits?ra={RA_C:.6f}&dec={DEC_C:.6f}&size=256&layer=ls-dr10&pixscale=0.262&bands={band}"
    save_url(f"ls_dr10_{band}", u, BASE / f"ls_dr10_{band}.fits")
for band in ["g", "r", "i", "z"]:
    u = f"https://www.legacysurvey.org/viewer/cutout.fits?ra={RA_C:.6f}&dec={DEC_C:.6f}&size=180&layer=sdss&pixscale=0.396&bands={band}"
    save_url(f"sdss_{band}", u, BASE / f"sdss_{band}.fits")

# 4. 2MASS Ks & J cutouts via IRSA SIA (check image URLs)
import xml.etree.ElementTree as ET
sia_url = f"https://irsa.ipac.caltech.edu/SIA?COLLECTION=twomass_allsky&POS=circle+{RA_C:.6f}+{DEC_C:.6f}+0.01"
r = S.get(sia_url, timeout=30)
if r.status_code == 200:
    # parse access_url and bandpass from VOTable
    import re
    urls_2m = re.findall(r"https://irsa\.ipac\.caltech\.edu/ibe/data/twomass/allsky/allsky/[^\s<\"]+\.fits(?:\.gz)?", r.text)
    seen_band = set()
    for u in urls_2m:
        # determine band from filename (/aJ, /aH, /aK or j/h/k)
        b = "K" if "/k" in u.lower() or "_k" in u.lower() or "ki" in u.split("/")[-1].lower() else (
            "J" if "/j" in u.lower() or "ji" in u.split("/")[-1].lower() else (
            "H" if "/h" in u.lower() or "hi" in u.split("/")[-1].lower() else None))
        if b in ("J", "K") and b not in seen_band:
            seen_band.add(b)
            # IRSA IBE supports cutout via ?center=RA,DEC&size=120arcsec!
            cu = f"{u}?center={RA_C:.6f},{DEC_C:.6f}&size=120arcsec"
            save_url(f"2mass_{b}", cu, BASE / f"2mass_{b}.fits")

# 5. CADC SODA cutouts for CFHT MegaPrime 5.1s i-band (955441p, 955442p), 30s i-band (955444p),
#    CFHT CFH12K 5s R-band (531859p), Subaru Suprime-Cam 10s W-J-VR (SUPA0052855p)
#    First look up exact DataLink / SODA publisherID from CADC caom2.Artifact
cadc_targets = [
    ("cfht_mp_i_5s_955441", "CFHT", "955441", "955441p"),
    ("cfht_mp_i_5s_955442", "CFHT", "955442", "955442p"),
    ("cfht_mp_i_30s_955444", "CFHT", "955444", "955444p"),
    ("cfht_cfh12k_R_5s_531859", "CFHT", "531859", "531859p"),
    ("subaru_sc_10s_52855", "SUBARUCADC", "SUPA0052855", "SUPA0052855p"),
    ("subaru_sc_45s_132724", "SUBARUCADC", "SUPA0132724", "SUPA0132724p"),
]
for key, col, obsid, prodid in cadc_targets:
    pub_id = f"ivo://cadc.nrc.ca/{col}?{obsid}/{prodid}"
    soda_url = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync"
    params = {
        "ID": pub_id,
        "CIRCLE": f"{RA_C:.6f} {DEC_C:.6f} 0.012", # ~43" radius -> ~86" box
    }
    full_u = soda_url + "?" + urllib.parse.urlencode(params)
    save_url(key, full_u, BASE / f"{key}.fits", timeout=60)

# 6. Full PS1 DR2 mean catalog within 30"
ps1_cat_url = f"https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv?ra={RA_C:.6f}&dec={DEC_C:.6f}&radius={30.0/3600.0:.6f}"
save_url("ps1_dr2_cat_30arcsec", ps1_cat_url, BASE / "ps1_dr2_cat_30arcsec.csv")

Path("outputs/cutouts_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
print("Saved outputs/cutouts_manifest.json")
