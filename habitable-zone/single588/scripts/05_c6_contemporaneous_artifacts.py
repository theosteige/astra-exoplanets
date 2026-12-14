#!/usr/bin/env python3
"""05_c6_contemporaneous_artifacts.py
Stage 5: Audit known K2 Campaign 6 contemporaneous campaign-wide artifacts around BKJD 2411.29219
(BJD_TDB 2457244.29219 = 2015-08-09 19:00:45 UTC; duration 2.67 h -> BKJD 2411.2366 - 2411.3478).

Checks:
1. Official NASA/MAST K2 Campaign 6 Data Release Notes (DRN8 & global reprocessing DRN35 / Kepler Science docs)
   - Safe modes, loss of fine point, coarse point, attitude tweaks, argabrightening, Spica saturation/crosstalk,
     rolling band, momentum dumps, roll-reversal epoch.
2. Proximity to Spica (alpha Vir) and K2 C6 channel/module geometry (static metadata / spherical trigonometry).
3. Solar System small bodies / asteroids near (199.995, -10.100) at 2015-08-09 19:00 UTC via IMCCE SkyBoT
   (static orbital-element cone search; note Kepler's heliocentric offset parallax caveat!).
4. arXiv / NASA ADS / literature search for K2 Campaign 6 artifacts/anomalies around BKJD 2411 / Aug 9 2015.

STRICT EMBARGO:
- ZERO raw/processed time series, epoch measurements, pixels/images, spectra, or RV files.
- Campaign 6 ONLY — DO NOT fetch or mention K2 Campaign 17 observation windows or DRNs.
"""
import json
import math
import re
import ssl
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

OUT_DIR = Path("./single588/data")
OUT_DIR.mkdir(parents=True, exist_ok=True)
CTX = ssl.create_default_context()
UA = "single588-prior-art-audit/1.0 (metadata-only bibliographic check)"

RA = 199.995148
DEC = -10.100322
T0_BKJD = 2411.29219
T0_BJD = 2454833.0 + T0_BKJD  # 2457244.29219
SPICA_RA = 201.298247
SPICA_DEC = -11.161319


def fetch_text(url, timeout=30):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    try:
        with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
            raw = r.read(2_000_000)
            return {"ok": True, "status": r.status, "url": r.geturl(), "text": raw.decode("utf-8", "replace")}
    except urllib.error.HTTPError as e:
        return {"ok": False, "status": e.code, "url": url, "error": str(e)}
    except Exception as e:
        return {"ok": False, "status": None, "url": url, "error": str(e)}


def ang_sep_deg(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, [ra1, dec1, ra2, dec2])
    cos_t = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)
    return math.degrees(math.acos(max(-1.0, min(1.0, cos_t))))


def audit_k2_c6_drn():
    print("[1/4] Fetching official K2 Campaign 6 Data Release Notes & static mission docs...")
    # Try multiple known official NASA/MAST/GitHub static mirrors of K2 C6 DRN
    urls = [
        "https://keplerscience.arc.nasa.gov/k2-data-release-notes.html",
        "https://keplergo.github.io/KeplerScienceWebsite/k2-data-release-notes.html",
        "https://archive.stsci.edu/k2/data_release_notes/",
        "https://archive.stsci.edu/missions/k2/doc/K2_C6_DRN8.txt",
        "https://raw.githubusercontent.com/KeplerGO/KeplerScienceWebsite/master/content/pages/k2-data-release-notes.md",
        "https://raw.githubusercontent.com/KeplerGO/KeplerScienceWebsite/master/content/pages/k2-fields.md",
        "https://raw.githubusercontent.com/KeplerGO/KeplerScienceWebsite/master/content/pages/k2-c6-drn.md",
    ]
    out = {"fetched": {}, "c6_sections": [], "keyword_snippets": []}
    for u in urls:
        r = fetch_text(u, timeout=25)
        if not r["ok"]:
            out["fetched"][u] = {"ok": False, "status": r["status"], "error": r.get("error")}
            continue
        txt = r["text"]
        out["fetched"][u] = {"ok": True, "status": r["status"], "len": len(txt), "final_url": r["url"]}
        print(f"  OK {u} ({len(txt)} chars)")
        # Extract ONLY Campaign 6 text (strictly stop before Campaign 7 or any later campaign!)
        # Look for Campaign 6 / Data Release 8 / Data Release 35 sections
        clean = re.sub(r'<script.*?</script>', ' ', txt, flags=re.S | re.I)
        clean = re.sub(r'<style.*?</style>', ' ', clean, flags=re.S | re.I)
        clean = re.sub(r'<[^>]+>', '\n', clean)
        clean = re.sub(r'\n{2,}', '\n', clean)
        for m in re.finditer(r'(?i)(campaign\s*6\b|data release\s*8\b|drn\s*8\b|c6\b)', clean):
            s = max(0, m.start() - 200)
            e = min(len(clean), m.end() + 2500)
            chunk = clean[s:e]
            # Truncate if Campaign 7 or Campaign 17 appears
            cut = re.search(r'(?i)campaign\s*(7|8|9|10|11|12|13|14|15|16|17|18)', chunk[100:])
            if cut:
                chunk = chunk[:100 + cut.start()]
            # Double-check no C17 text leaked
            if not re.search(r'(?i)campaign\s*17', chunk):
                out["c6_sections"].append({"source": u, "match": m.group(0), "text": chunk[:2600]})
        # Also search for specific dates/BKJDs around Aug 2015 / 2411 / Spica / thruster / coarse / argabrightening
        for kw in ["2411", "2410", "2412", "Aug 9", "Aug 10", "August 9", "August 10", "2015-08-09", "2015-08-10", "Spica", "channel 63", "module 18", "roll", "coarse", "safe mode", "argabright"]:
            for m in re.finditer(re.escape(kw), clean, flags=re.I):
                s = max(0, m.start() - 180)
                e = min(len(clean), m.end() + 280)
                snip = re.sub(r'\s+', ' ', clean[s:e]).strip()
                if not re.search(r'(?i)campaign\s*17|\bc17\b', snip):
                    out["keyword_snippets"].append({"source": u, "kw": kw, "snippet": snip})
    # Also check KeplerGO GitHub repo tree for K2 C6 DRN files (not C17!)
    r_gh = fetch_text("https://api.github.com/repos/KeplerGO/KeplerScienceWebsite/git/trees/master?recursive=1", timeout=25)
    if r_gh["ok"]:
        tree = json.loads(r_gh["text"]).get("tree", [])
        c6_paths = [t["path"] for t in tree if ("c6" in t["path"].lower() or "drn" in t["path"].lower() or "release-notes" in t["path"].lower() or "campaign-6" in t["path"].lower()) and "17" not in t["path"]]
        out["keplergo_c6_repo_paths"] = c6_paths[:40]
        print(f"  KeplerGO C6/DRN paths: {c6_paths[:10]}")
        for p in c6_paths[:8]:
            if p.endswith((".md", ".txt", ".html", ".csv")) and "17" not in p:
                ru = f"https://raw.githubusercontent.com/KeplerGO/KeplerScienceWebsite/master/{p}"
                rf = fetch_text(ru, timeout=20)
                if rf["ok"] and len(rf["text"]) < 500_000:
                    out["fetched"][ru] = {"ok": True, "len": len(rf["text"])}
                    # Save C6-only excerpts
                    if "c6" in p.lower() or "drn8" in p.lower() or "campaign-6" in p.lower():
                        out["c6_sections"].append({"source": ru, "match": p, "text": rf["text"][:12000]})
    return out


def audit_spica_and_c6_channel():
    print("[2/4] Checking target-to-Spica geometry & static K2 C6 channel/module metadata...")
    sep_spica = ang_sep_deg(RA, DEC, SPICA_RA, SPICA_DEC)
    out = {
        "target_ra_dec": [RA, DEC],
        "spica_ra_dec": [SPICA_RA, SPICA_DEC],
        "sep_from_spica_deg": round(sep_spica, 4),
        "sep_from_spica_arcmin": round(sep_spica * 60.0, 2),
        "t0_bkjd": T0_BKJD,
        "t0_bjd": T0_BJD,
        "t0_utc_approx": "2015-08-09T19:00:45Z (TDB; UTC ~ 18:59:37Z, TDB-UTC ~ 68.184 s)",
        "duration_hr": 2.67,
        "event_window_bkjd": [round(T0_BKJD - 2.67 / 48.0, 5), round(T0_BKJD + 2.67 / 48.0, 5)],
    }
    # Check static C6 target list from KeplerGO (C6 ONLY! Never C17!) to find channel/module of EPIC 212621588
    c6_target_urls = [
        "https://raw.githubusercontent.com/KeplerGO/KeplerScienceWebsite/master/content/data/campaigns/c6/K2Campaign6targets.csv",
        "https://keplergo.github.io/KeplerScienceWebsite/data/campaigns/c6/K2Campaign6targets.csv",
    ]
    for u in c6_target_urls:
        r = fetch_text(u, timeout=30)
        if r["ok"]:
            lines = r["text"].splitlines()
            hdr = lines[0] if lines else ""
            hits = [ln for ln in lines if "212621588" in ln]
            out["c6_official_target_list"] = {"url": u, "header": hdr, "total_c6_targets": len(lines) - 1, "target_row": hits}
            print(f"  K2 C6 target list ({u}): {len(lines)-1} targets, target_row={hits}")
            break
    # Also check NEA k2targets STRICTLY WHERE k2_campaign = 6 (never C17!) to get C6 module/output/channel & GO proposals
    ep = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
    q = f"SELECT epic_number, k2_campaign, k2_campaign_str, k2_propid, k2_lcflag, k2_scflag, ra, dec, k2_kepmag FROM k2targets WHERE epic_number = 212621588 AND k2_campaign = 6"
    r_nea = fetch_text(f"{ep}?query={urllib.parse.quote(q)}&format=json", timeout=30)
    if r_nea["ok"]:
        out["nea_k2targets_c6_only"] = json.loads(r_nea["text"])
        print(f"  NEA k2targets (C6 ONLY): {out['nea_k2targets_c6_only']}")
    else:
        out["nea_k2targets_c6_only_error"] = r_nea.get("error")
    return out


def audit_skybot_asteroids():
    print("[3/4] Checking IMCCE SkyBoT small-body catalog near (199.995, -10.100) at 2015-08-09 19:00 UTC...")
    # NOTE: SkyBoT computes geocentric/topocentric positions; Kepler was ~0.7-0.9 AU behind Earth in an Earth-trailing orbit
    # in August 2015, so parallax for main-belt asteroids (~2-3 AU) is ~15-25 degrees! We still check geocentric 1-deg cone
    # AND document the heliocentric parallax caveat explicitly!
    u = (
        f"https://vo.imcce.fr/webservices/skybot/skybotconesearch_query.php?"
        f"-ep={T0_BJD:.5f}&-ra={RA}&-dec={DEC}&-rd=1.0&-mime=text&-output=basic&-loc=500"
    )
    r = fetch_text(u, timeout=45)
    out = {"query_url": u, "kepler_parallax_caveat": "SkyBoT uses geocentric observer (loc=500); in Aug 2015 Kepler trailed Earth by ~0.7-0.8 AU along its heliocentric orbit, causing ~10-30 deg parallax for main-belt/Trojan asteroids relative to geocentric coordinates. Exact Kepler-centric asteroid crossing requires JPL Horizons/k2ephem from Kepler's state vector."}
    if r["ok"]:
        lines = [ln for ln in r["text"].splitlines() if ln.strip()]
        out["ok"] = True
        out["n_lines"] = len(lines)
        out["lines"] = lines[:40]
        print(f"  SkyBoT geocentric 1 deg cone: {len(lines)} lines")
    else:
        out["ok"] = False
        out["error"] = r.get("error")
        print(f"  SkyBoT ERR: {r.get('error')}")
    return out


def audit_c6_artifact_literature():
    print("[4/4] Checking OpenAlex/arXiv literature for K2 Campaign 6 anomalies / BKJD 2411 / Spica / thruster artifacts...")
    out = {}
    queries = [
        ("c6_spica_artifact", 'K2 "Campaign 6" Spica crosstalk OR bleed OR artifact'),
        ("c6_bkjd_2411", 'K2 "Campaign 6" "2411"'),
        ("c6_trojan_dip", 'K2 "Campaign 6" asteroid OR Trojan background dip'),
        ("c6_rolling_band", 'K2 "Campaign 6" "rolling band" OR "argabrightening" OR "coarse point"'),
    ]
    for label, q in queries:
        u = "https://api.openalex.org/works?" + urllib.parse.urlencode({"search": q, "per-page": 5})
        r = fetch_text(u, timeout=25)
        if r["ok"]:
            d = json.loads(r["text"])
            res = d.get("results", [])
            out[label] = {
                "count": d.get("meta", {}).get("count", 0),
                "top": [{"title": w.get("title"), "year": w.get("publication_year"), "doi": w.get("doi")} for w in res[:5]],
            }
            print(f"  OpenAlex {label}: count={out[label]['count']}")
        else:
            out[label] = {"error": r.get("error")}
    return out


def main():
    report = {
        "audit_utc": datetime.now(timezone.utc).isoformat(),
        "target": {"epic": "212621588", "ra": RA, "dec": DEC, "t0_bkjd": T0_BKJD, "t0_bjd": T0_BJD},
        "k2_c6_drn": audit_k2_c6_drn(),
        "spica_and_c6_channel": audit_spica_and_c6_channel(),
        "skybot_geocentric_1deg": audit_skybot_asteroids(),
        "c6_artifact_literature": audit_c6_artifact_literature(),
    }
    p = OUT_DIR / "05_c6_contemporaneous_artifacts.json"
    p.write_text(json.dumps(report, indent=2))
    print(f"\nSaved {p} ({p.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
