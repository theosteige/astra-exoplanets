#!/usr/bin/env python3
"""
07_deep_k2_tce_vsg_datacite.py
Deep independent audit of:
  1. NASA Exoplanet Archive Scaling K2 / K2 TCE bulk catalog tables (Zink+2020/2021, Christiansen+2022)
  2. Visual Survey Group (Kristiansen+2022, LaCourse+2019, Incha+2023, Rappaport+2019) &
     additional K2/TESS catalogs in VizieR CfA
  3. DataCite REST API (Figshare, Dryad, Zenodo, CDS, AAS supplements, institutional repos)
  4. Gaia Photometric Science Alerts catalog (alerts.csv metadata table)
  5. ALeRCE ZTF broker object cone metadata (classification/object summary ONLY, NO light curves/flux!)
  6. MAST K2 TCE / HLSP catalog index check (archive.stsci.edu/missions/k2/ and hlsp/)

STRICT POLICY: Metadata and catalog tables ONLY. Zero flux, light curve, pixel, or RV downloads.
"""

import csv
import io
import json
import math
import re
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

RA = 199.67312
DEC = -10.36740
EPIC_ID = "212609826"
TIC_ID = "178927572"
GAIA_ID = "3623596635563322112"
ALL_IDS = [EPIC_ID, TIC_ID, GAIA_ID, "13184159-1022026", "131841.56-102202.6", "212608294", "178927571"]

OUT_DIR = Path(__file__).resolve().parent.parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "k2-biblio-audit/1.0 (metadata-only bibliographic check)"}


def ang_sep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, [ra1, dec1, ra2, dec2])
    c = max(-1.0, min(1.0, math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)))
    return math.degrees(math.acos(c)) * 3600.0


def http_get(url: str, timeout: int = 60, max_bytes: int = 30 * 1024 * 1024) -> str:
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        chunks = []
        total = 0
        while True:
            b = resp.read(65536)
            if not b:
                break
            chunks.append(b)
            total += len(b)
            if total > max_bytes:
                raise ValueError(f"Exceeded {max_bytes} bytes")
        return b"".join(chunks).decode("utf-8", errors="replace")


def check_scaling_k2_and_nea_contributed():
    print("[1/5] Checking NASA Exoplanet Archive contributed K2 TCE / Scaling K2 / EDI-Vetter tables...")
    # Discover links on NEA K2 / Scaling K2 documentation pages
    pages = [
        "https://exoplanetarchive.ipac.caltech.edu/docs/K2_ScalingK2_data.html",
        "https://exoplanetarchive.ipac.caltech.edu/docs/contributed_data.html",
        "https://exoplanetarchive.ipac.caltech.edu/docs/K2Mission.html",
    ]
    found_table_urls = []
    for p in pages:
        try:
            html = http_get(p, timeout=45)
            links = re.findall(r'href="([^"]+)"', html)
            for ln in links:
                if any(k in ln.lower() for k in ["scaling", "zink", "k2", "tce", "cand", "edi", "vetter"]) and any(
                    ext in ln.lower() for ext in [".csv", ".tbl", ".txt", ".tsv", ".dat"]
                ):
                    full = urllib.parse.urljoin(p, ln)
                    if full not in found_table_urls:
                        found_table_urls.append(full)
        except Exception as e:
            print(f"  Page {p} err: {e}")

    print(f"  Found {len(found_table_urls)} contributed K2 tabular links on NEA:")
    for u in found_table_urls:
        print(f"    {u}")

    scanned = []
    hits = []
    for u in found_table_urls:
        if any(bad in u.lower() for bad in ["lc", "lightcurve", "flux", ".fits", "tpf"]):
            continue
        try:
            txt = http_get(u, timeout=60, max_bytes=30 * 1024 * 1024)
            lines = txt.splitlines()
            h = []
            for i, line in enumerate(lines, 1):
                for tid in ALL_IDS:
                    if tid in line:
                        h.append({"line": i, "id": tid, "text": line[:300]})
                        break
            scanned.append({"url": u, "n_lines": len(lines), "n_hits": len(h)})
            print(f"  Scanned {u.split('/')[-1]}: {len(lines)} lines, hits={len(h)}")
            if h:
                print(f"    *** HIT in {u}: {h[:5]} ***")
                hits.append({"url": u, "matches": h[:20]})
        except Exception as e:
            scanned.append({"url": u, "error": str(e)})
            print(f"  Err {u}: {e}")

    (OUT_DIR / "nea_contributed_k2_tce_scan.json").write_text(json.dumps({"scanned": scanned, "hits": hits}, indent=2))


def check_vsg_and_more_vizier():
    print("\n[2/5] Checking Visual Survey Group & additional K2/TESS/M-dwarf catalogs on VizieR CfA...")
    viz = "https://vizier.cfa.harvard.edu/viz-bin"
    # Search VizieR catalog directory (-meta) for any catalogs mentioning Campaign 6, Campaign 17, K2 transit, Visual Survey Group, Guzik, etc.
    out = {}
    for label, words in [
        ("vsg_visual_survey", "Visual Survey Group"),
        ("k2_campaign_17", "K2 Campaign 17"),
        ("k2_campaign_6", "K2 Campaign 6"),
        ("guzik_k2", "Guzik K2"),
        ("single_transit_k2", "K2 single transit"),
        ("k2_m_dwarf", "K2 M dwarf"),
        ("scaling_k2", "Scaling K2"),
        ("tess_faint_qlp", "QLP faint"),
        ("tess_eb", "TESS eclipsing binary"),
    ]:
        u = f"{viz}/asu-tsv?-words={urllib.parse.quote(words)}&-c={RA}%20{DEC}&-c.rs=180&-out.max=10"
        try:
            tsv = http_get(u, timeout=45)
            dlines = [ln for ln in tsv.splitlines() if ln and not ln.startswith("#") and not ln.startswith("---")]
            out[label] = {"non_comment_lines": len(dlines), "preview": dlines[:12]}
            print(f"  VizieR words='{words}' (180\" cone): {len(dlines)} lines")
            if len(dlines) > 0:
                for dl in dlines[:4]:
                    print(f"    {dl[:140]}")
        except Exception as e:
            out[label] = {"error": str(e)}
            print(f"  VizieR words='{words}' err: {e}")

    # Direct full-table grep of Visual Survey Group & additional K2 catalogs if on VizieR
    more_cats = [
        ("J/PASP/134/074401", "Kristiansen+2022 Visual Survey Group K2/TESS"),
        ("J/MNRAS/523/3069", "Incha+2023 Visual Survey Group K2 single/duo transits"),
        ("J/MNRAS/488/2455", "Rappaport+2019 Visual Survey Group"),
        ("J/A+A/625/A31", "Heller+2019 K2 TLS"),
        ("J/AJ/158/25", "Dressing+2019 K2 M-dwarfs"),
        ("J/AJ/156/22", "Yu+2018 K2 C16 candidates"),
        ("J/ApJS/247/28", "Hardegree-Ullman+2020 K2"),
        ("J/AJ/163/290", "Kunimoto+2022 QLP faint star search"),
        ("J/MNRAS/501/4669", "Eisner+2021 Planet Hunters TESS II"),
        ("J/ApJS/258/16", "Prsa+2022 TESS Eclipsing Binaries"),
    ]
    out["direct_cat_checks"] = {}
    for cid, desc in more_cats:
        u = f"{viz}/asu-tsv?-source={urllib.parse.quote(cid)}&-out.max=unlimited"
        try:
            tsv = http_get(u, timeout=60, max_bytes=20 * 1024 * 1024)
            lines = [ln for ln in tsv.splitlines() if ln and not ln.startswith("#")]
            hits = [ln[:250] for ln in lines if any(tid in ln for tid in [EPIC_ID, TIC_ID, "212608294", "178927571"])]
            out["direct_cat_checks"][cid] = {"desc": desc, "lines": len(lines), "hits": hits}
            print(f"  Full-table [{cid}] ({desc}): {len(lines)} lines, hits={len(hits)}")
            if hits:
                print(f"    *** HIT in {cid}: {hits} ***")
        except Exception as e:
            out["direct_cat_checks"][cid] = {"desc": desc, "error": str(e)}
            print(f"  Full-table [{cid}] err: {e}")

    (OUT_DIR / "vsg_and_extra_vizier_audit.json").write_text(json.dumps(out, indent=2))


def check_datacite_and_crossref():
    print("\n[3/5] Querying DataCite API (Figshare, Dryad, Zenodo, CDS, AAS supplements) & Crossref...")
    res = {"datacite": {}, "crossref": {}}
    for term in [EPIC_ID, TIC_ID, GAIA_ID, "13184159-1022026", "131841.56-102202.6"]:
        # DataCite
        try:
            u = f"https://api.datacite.org/dois?query=%22{urllib.parse.quote(term)}%22&page[size]=10"
            d = json.loads(http_get(u, timeout=30))
            items = [
                {
                    "doi": it.get("id"),
                    "title": (it.get("attributes", {}).get("titles") or [{}])[0].get("title"),
                    "publisher": it.get("attributes", {}).get("publisher"),
                    "year": it.get("attributes", {}).get("publicationYear"),
                }
                for it in d.get("data", [])
            ]
            res["datacite"][term] = {"total": d.get("meta", {}).get("total"), "items": items}
            print(f"  DataCite [{term}]: total={d.get('meta', {}).get('total')}")
            if items:
                print(f"    *** DataCite HIT: {items[:3]} ***")
        except Exception as e:
            res["datacite"][term] = {"error": str(e)}

        # Crossref
        try:
            u = f"https://api.crossref.org/works?query=%22{urllib.parse.quote(term)}%22&rows=5"
            d = json.loads(http_get(u, timeout=30))
            items = [
                {
                    "doi": it.get("DOI"),
                    "title": (it.get("title") or [""])[0],
                    "journal": (it.get("container-title") or [""])[0],
                }
                for it in d.get("message", {}).get("items", [])
            ]
            # Check if term literally appears in title/abstract/metadata
            exact = [it for it in items if term in json.dumps(it)]
            res["crossref"][term] = {"total_results": d.get("message", {}).get("total-results"), "exact_meta_hits": exact, "top5": items}
            print(f"  Crossref [{term}]: total={d.get('message', {}).get('total-results')}, exact_meta={len(exact)}")
        except Exception as e:
            res["crossref"][term] = {"error": str(e)}
        time.sleep(0.2)
    (OUT_DIR / "datacite_crossref_audit.json").write_text(json.dumps(res, indent=2))


def check_gaia_alerts_and_alerce():
    print("\n[4/5] Checking Gaia Photometric Science Alerts (alerts.csv) & ALeRCE ZTF object metadata...")
    res = {}
    # Gaia Photometric Science Alerts metadata table
    try:
        csv_txt = http_get("http://gsaweb.ast.cam.ac.uk/alerts/alerts.csv", timeout=45, max_bytes=20 * 1024 * 1024)
        reader = csv.DictReader(io.StringIO(csv_txt))
        n = 0
        hits = []
        for row in reader:
            n += 1
            try:
                r = float(row.get("RaDeg", row.get("RA", "")))
                d = float(row.get("DecDeg", row.get("Dec", "")))
                sep = ang_sep_arcsec(RA, DEC, r, d)
                if sep <= 300.0:
                    hits.append({"sep_arcsec": round(sep, 2), "row": row})
            except Exception:
                pass
        res["gaia_science_alerts"] = {"total_alerts_scanned": n, "hits_within_300arcsec": hits}
        print(f"  Gaia Science Alerts: scanned {n} alerts, hits within 300\" = {len(hits)}")
    except Exception as e:
        res["gaia_science_alerts"] = {"error": str(e)}
        print(f"  Gaia Science Alerts err: {e}")

    # ALeRCE ZTF broker object summary metadata ONLY (NO detections/flux/lightcurve!)
    try:
        u = f"https://api.alerce.online/ztf/v1/objects/?ra={RA}&dec={DEC}&radius=60&page_size=20"
        d = json.loads(http_get(u, timeout=30))
        items = d.get("items", [])
        # Strip any magnitude/flux arrays if present; keep only object ID, coords, ndet, class
        summary = [
            {
                "oid": it.get("oid"),
                "meanra": it.get("meanra"),
                "meandec": it.get("meandec"),
                "ndet": it.get("ndet"),
                "class": it.get("class"),
                "probability": it.get("probability"),
            }
            for it in items
        ]
        res["alerce_ztf_objects_60arcsec"] = {"total": d.get("total", len(items)), "items": summary}
        print(f"  ALeRCE ZTF alert objects within 60\": {len(summary)}")
        for s in summary:
            print(f"    -> {s}")
    except Exception as e:
        res["alerce_ztf_objects_60arcsec"] = {"error": str(e)}
        print(f"  ALeRCE ZTF err: {e}")

    (OUT_DIR / "gaia_alerts_alerce_audit.json").write_text(json.dumps(res, indent=2))


def check_vanderburg_and_mast_k2_indexes():
    print("\n[5/5] Checking MAST K2 TCE / K2SFF / K2SC / EVEREST HLSP catalog pages (metadata only)...")
    res = {}
    urls = {
        "vanderburg_k2_candidates": "https://lweb.cfa.harvard.edu/~avanderb/k2.html",
        "mast_k2_hlsp": "https://archive.stsci.edu/hlsp/",
        "mast_k2_tce_dir": "https://archive.stsci.edu/missions/k2/catalogs/",
    }
    for name, u in urls.items():
        try:
            txt = http_get(u, timeout=30)
            has_id = any(tid in txt for tid in [EPIC_ID, TIC_ID])
            csv_links = re.findall(r'href="([^"]*(?:csv|txt|tbl|dat|tsv)[^"]*)"', txt, re.I)
            res[name] = {"url": u, "len": len(txt), "has_id": has_id, "table_links": csv_links[:30]}
            print(f"  {name}: len={len(txt)}, has_id={has_id}, table_links={len(csv_links)}")
        except Exception as e:
            res[name] = {"url": u, "error": str(e)}
            print(f"  {name} err: {e}")
    (OUT_DIR / "mast_k2_catalogs_index.json").write_text(json.dumps(res, indent=2))


if __name__ == "__main__":
    for fn in [
        check_scaling_k2_and_nea_contributed,
        check_vsg_and_more_vizier,
        check_datacite_and_crossref,
        check_gaia_alerts_and_alerce,
        check_vanderburg_and_mast_k2_indexes,
    ]:
        try:
            fn()
        except Exception as exc:
            print(f"  [WARN] {fn.__name__} failed: {exc}", file=sys.stderr)
    print("\nDone step 7.")
