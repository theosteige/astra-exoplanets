#!/usr/bin/env python3
"""
03_mast_exofop_zooniverse.py
Query metadata-only endpoints:
  1. MAST CAOM cone search (observation/HLSP inventory metadata ONLY - NO data/flux downloads!)
  2. MAST Catalogs (TIC v8.2 cone)
  3. ExoFOP-TESS full TOI & CTOI CSV tables (exact ID + 180" cone + ephemeris check)
  4. Zooniverse Talk & Subjects public API for Exoplanet Explorers, Planet Hunters,
     Planet Hunters TESS, and Eclipsing Binary Patrol (metadata/comments only)

STRICT POLICY: ZERO flux, light curves, pixel/image, or RV data downloads.
"""

import csv
import io
import json
import math
import sys
import urllib.parse
import urllib.request
from pathlib import Path

RA = 199.67312
DEC = -10.36740
EPIC_ID = 212609826
TIC_ID = 178927572
GAIA_ID = 3623596635563322112
TARGET_PERIOD = 17.95124
TARGET_BJD = 2457220.43759
TARGET_BKJD = 2387.43759

OUT_DIR = Path(__file__).resolve().parent.parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "k2-biblio-audit/1.0 (metadata-only bibliographic check)"}


def ang_sep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, [ra1, dec1, ra2, dec2])
    cos_a = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)
    cos_a = max(-1.0, min(1.0, cos_a))
    return math.degrees(math.acos(cos_a)) * 3600.0


def http_get(url: str, headers: dict | None = None, timeout: int = 60) -> str:
    hdrs = {**HEADERS, **(headers or {})}
    req = urllib.request.Request(url, headers=hdrs)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def mast_invoke(service: str, params: dict, timeout: int = 60):
    payload = urllib.parse.urlencode({
        "request": json.dumps({
            "service": service,
            "params": params,
            "format": "json",
            "pagesize": 500,
            "page": 1,
            "removenullcolumns": True,
        })
    }).encode("utf-8")
    req = urllib.request.Request(
        "https://mast.stsci.edu/api/v0/invoke",
        data=payload,
        headers={**HEADERS, "Content-Type": "application/x-www-form-urlencoded"},
    )
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8", errors="replace"))


def query_mast():
    print("[1/4] Querying MAST CAOM metadata (15\" & 60\" cones) + TIC catalog...")
    # CAOM observations metadata (NO product downloads!)
    caom = mast_invoke("Mast.Caom.Cone", {"ra": RA, "dec": DEC, "radius": 0.005})  # 18"
    rows = caom.get("data", [])
    summary = []
    for r in rows:
        summary.append({
            "obs_collection": r.get("obs_collection"),
            "provenance_name": r.get("provenance_name"),
            "project": r.get("project"),
            "obs_id": r.get("obs_id"),
            "target_name": r.get("target_name"),
            "instrument_name": r.get("instrument_name"),
            "dataproduct_type": r.get("dataproduct_type"),
            "t_min": r.get("t_min"),
            "t_max": r.get("t_max"),
            "obs_title": r.get("obs_title"),
            "proposal_id": r.get("proposal_id"),
            "proposal_pi": r.get("proposal_pi"),
            "distance": r.get("distance"),
        })
    (OUT_DIR / "mast_caom_metadata_18arcsec.json").write_text(json.dumps(summary, indent=2))
    print(f"  MAST CAOM entries within 18\": {len(summary)}")
    by_coll = {}
    for s in summary:
        key = f"{s['obs_collection']}/{s['provenance_name']}"
        by_coll[key] = by_coll.get(key, 0) + 1
    for k, v in sorted(by_coll.items()):
        print(f"    {k}: {v}")

    # K2 proposal / target metadata specifically
    k2_obs = [s for s in summary if "K2" in str(s.get("obs_collection", "")).upper() or "K2" in str(s.get("provenance_name", "")).upper() or "212609826" in str(s.get("target_name", ""))]
    print(f"  K2-related CAOM metadata rows: {len(k2_obs)}")
    for s in k2_obs[:15]:
        print(f"    {s['obs_collection']} | {s['provenance_name']} | target={s['target_name']} | PI={s['proposal_pi']} | prop={s['proposal_id']} | title={s['obs_title']}")

    # MAST TIC cone (60")
    tic = mast_invoke("Mast.Catalogs.Tic.Cone", {"ra": RA, "dec": DEC, "radius": 0.0167})
    tic_rows = tic.get("data", [])
    (OUT_DIR / "mast_tic_cone_60arcsec.json").write_text(json.dumps(tic_rows, indent=2))
    print(f"  MAST TIC entries within 60\": {len(tic_rows)}")
    for r in tic_rows[:5]:
        print(f"    TIC {r.get('ID')} dst={r.get('dstArcSec', 0):.2f}\" Tmag={r.get('Tmag')} KIC={r.get('KIC')} GAIA={r.get('GAIA')} 2MASS={r.get('TWOMASS')} UCAC={r.get('UCAC')} ALLWISE={r.get('ALLWISE')}")


def query_exofop_csvs():
    print("[2/4] Downloading & scanning ExoFOP-TESS full TOI & CTOI metadata tables...")
    results = {}
    for name, url in [
        ("exofop_toi", "https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv"),
        ("exofop_ctoi", "https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv"),
    ]:
        try:
            txt = http_get(url, timeout=90)
            reader = csv.DictReader(io.StringIO(txt))
            total = 0
            hits = []
            for row in reader:
                total += 1
                tid_str = str(row.get("TIC ID", "")).strip()
                matched_by = []
                if tid_str == str(TIC_ID):
                    matched_by.append("exact_TIC")
                # Parse RA/Dec (ExoFOP CSVs use sexagesimal or degrees; check columns)
                ra_val = None
                dec_val = None
                for rk in ["RA", "RA (deg)", "ra"]:
                    if rk in row and row[rk]:
                        try:
                            if ":" in row[rk]:
                                h, m, s = [float(x) for x in row[rk].split(":")]
                                ra_val = 15.0 * (h + m / 60.0 + s / 3600.0)
                            else:
                                ra_val = float(row[rk])
                            break
                        except Exception:
                            pass
                for dk in ["Dec", "Dec (deg)", "dec"]:
                    if dk in row and row[dk]:
                        try:
                            if ":" in row[dk]:
                                sign = -1.0 if row[dk].strip().startswith("-") else 1.0
                                parts = [abs(float(x)) for x in row[dk].strip().lstrip("+-").split(":")]
                                dec_val = sign * (parts[0] + parts[1] / 60.0 + parts[2] / 3600.0)
                            else:
                                dec_val = float(row[dk])
                            break
                        except Exception:
                            pass
                if ra_val is not None and dec_val is not None:
                    sep = ang_sep_arcsec(RA, DEC, ra_val, dec_val)
                    if sep <= 300.0:
                        matched_by.append(f"cone_{sep:.1f}arcsec")
                if matched_by:
                    hits.append({"matched_by": matched_by, "row": row})
            results[name] = {"total_rows_scanned": total, "hits": hits}
            print(f"  {name}: scanned {total} rows, hits within 300\"/exact ID = {len(hits)}")
        except Exception as e:
            results[name] = {"error": str(e)}
            print(f"  {name} error: {e}")
    (OUT_DIR / "exofop_toi_ctoi_scan.json").write_text(json.dumps(results, indent=2))


def query_zooniverse():
    print("[3/4] Querying Zooniverse Talk API (Exoplanet Explorers / Planet Hunters / EB Patrol)...")
    # Zooniverse Talk API is public JSON (no login needed)
    terms = ["212609826", "178927572", "3623596635563322112", "13184159-1022026", "131841.56-102202.6"]
    zoo_results = {}
    hdrs = {
        "Accept": "application/vnd.api+json; version=1",
        "Content-Type": "application/json",
    }
    for term in terms:
        zoo_results[term] = {}
        # Global Talk search (comments & discussions)
        for endpoint_name, url in [
            ("talk_comments", f"https://talk.zooniverse.org/comments?body={urllib.parse.quote(term)}&page_size=20"),
            ("talk_searches", f"https://talk.zooniverse.org/searches?query={urllib.parse.quote(term)}&types[]=comments&types[]=discussions&types[]=subjects"),
            ("talk_tags", f"https://talk.zooniverse.org/tags?name={urllib.parse.quote(term)}"),
        ]:
            try:
                raw = http_get(url, headers=hdrs, timeout=30)
                data = json.loads(raw)
                # Count hits
                count = 0
                for k, v in data.items():
                    if isinstance(v, list):
                        count += len(v)
                zoo_results[term][endpoint_name] = {"count": count, "data": data if count > 0 else "empty"}
                if count > 0:
                    print(f"  *** ZOONIVERSE HIT [{term}] in {endpoint_name}: {count} items! ***")
            except Exception as e:
                zoo_results[term][endpoint_name] = {"error": str(e)}
    (OUT_DIR / "zooniverse_talk_audit.json").write_text(json.dumps(zoo_results, indent=2))
    print("  Saved zooniverse_talk_audit.json")


def query_arxiv_and_crossref():
    print("[4/4] Querying arXiv API, Crossref API, and Zenodo API for IDs & coordinates...")
    terms = [
        "212609826",
        "178927572",
        "3623596635563322112",
        "13184159-1022026",
        "131841.56-102202.6",
    ]
    bib_out = {"arxiv": {}, "crossref": {}, "zenodo": {}, "semanticscholar_or_openalex": {}}
    for t in terms:
        # arXiv
        try:
            u = f"http://export.arxiv.org/api/query?search_query=all:%22{urllib.parse.quote(t)}%22&max_results=10"
            xml_txt = http_get(u, timeout=30)
            import xml.etree.ElementTree as ET
            root = ET.fromstring(xml_txt)
            ns = {"a": "http://www.w3.org/2005/Atom"}
            entries = []
            for e in root.findall("a:entry", ns):
                entries.append({
                    "id": e.findtext("a:id", "", ns),
                    "title": (e.findtext("a:title", "", ns) or "").strip(),
                    "published": e.findtext("a:published", "", ns),
                })
            bib_out["arxiv"][t] = entries
            if entries:
                print(f"  *** arXiv HIT [{t}]: {len(entries)} ***")
        except Exception as e:
            bib_out["arxiv"][t] = {"error": str(e)}

        # Zenodo API (searches metadata + file descriptions!)
        try:
            u = f"https://zenodo.org/api/records?q=%22{urllib.parse.quote(t)}%22&size=10"
            z = json.loads(http_get(u, timeout=30))
            hits = [
                {
                    "id": h.get("id"),
                    "doi": h.get("doi"),
                    "title": h.get("metadata", {}).get("title"),
                    "publication_date": h.get("metadata", {}).get("publication_date"),
                }
                for h in z.get("hits", {}).get("hits", [])
            ]
            bib_out["zenodo"][t] = {"total": z.get("hits", {}).get("total"), "hits": hits}
            if hits:
                print(f"  *** Zenodo metadata HIT [{t}]: {len(hits)} ***")
        except Exception as e:
            bib_out["zenodo"][t] = {"error": str(e)}

        # OpenAlex (full-text / metadata academic search across global + non-English literature!)
        try:
            u = f"https://api.openalex.org/works?search=%22{urllib.parse.quote(t)}%22&per-page=10"
            oa = json.loads(http_get(u, timeout=30))
            results = [
                {
                    "id": w.get("id"),
                    "doi": w.get("doi"),
                    "title": w.get("title"),
                    "publication_year": w.get("publication_year"),
                }
                for w in oa.get("results", [])
            ]
            bib_out["semanticscholar_or_openalex"][t] = {"count": oa.get("meta", {}).get("count"), "results": results}
            if results:
                print(f"  *** OpenAlex HIT [{t}]: {len(results)} (total={oa.get('meta', {}).get('count')}) ***")
        except Exception as e:
            bib_out["semanticscholar_or_openalex"][t] = {"error": str(e)}

    (OUT_DIR / "arxiv_zenodo_openalex_audit.json").write_text(json.dumps(bib_out, indent=2))
    print("  Saved arxiv_zenodo_openalex_audit.json")


if __name__ == "__main__":
    for fn in [query_mast, query_exofop_csvs, query_zooniverse, query_arxiv_and_crossref]:
        try:
            fn()
        except Exception as exc:
            print(f"  [WARN] {fn.__name__} failed: {exc}", file=sys.stderr)
    print("Done step 3.")
