#!/usr/bin/env python3
"""
14_exominer_tfaw_jointk2.py
1. Stream-scan ExoMiner++ TESS SPOC 2-min S1-S67 vetting catalogs (Zenodo 15466293,
   Martinho & Valizadegan 2025, AJ) for TIC 178927572 and neighbors (CSV catalog tables ONLY).
2. Search Zenodo & OpenAlex specifically for 2020-2026 K2 C6+C17 joint searches,
   TFAW survey I/II/III, and recent K2 M-dwarf transit searches.
3. Check TFAW survey I/II VizieR/arXiv tables & RNAAS K2 single-transit notes.

STRICT POLICY: Strictly metadata and catalog tables ONLY. Zero flux/lightcurve/pixel/RV downloads.
"""

import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

EPIC_ID = "212609826"
TIC_ID = "178927572"
GAIA_ID = "3623596635563322112"
CHECK_IDS = [EPIC_ID, TIC_ID, GAIA_ID, "212608294", "178927571", "952846215", "178927576"]

OUT_DIR = Path(__file__).resolve().parent.parent / "data"
HEADERS = {"User-Agent": "k2-biblio-audit/1.0 (metadata-only bibliographic check)"}


def stream_scan_csv(url: str, label: str, timeout: int = 120):
    req = urllib.request.Request(url, headers=HEADERS)
    n_lines = 0
    hits = []
    header = ""
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        for raw_line in resp:
            line = raw_line.decode("utf-8", errors="replace").rstrip("\r\n")
            n_lines += 1
            if n_lines == 1:
                header = line
                continue
            for cid in CHECK_IDS:
                if cid in line:
                    hits.append({"line": n_lines, "id": cid, "text": line[:300]})
                    break
    print(f"  Stream-scanned {label}: {n_lines:,} lines, hits={len(hits)}")
    if hits:
        print(f"    *** HIT in {label}: {hits[:5]} ***")
    return {"label": label, "url": url, "n_lines": n_lines, "header": header[:200], "hits": hits}


def main():
    out = {"exominer_plusplus": [], "c6_c17_searches": {"zenodo": {}, "openalex": {}}, "tfaw_vizier": {}}

    print("[1/3] Stream-scanning ExoMiner++ TESS S1-S67 vetting catalog CSVs (Zenodo 15466293)...")
    # Resolve exact file URLs from Zenodo API
    rec = json.loads(urllib.request.urlopen(
        urllib.request.Request("https://zenodo.org/api/records/15466293", headers=HEADERS), timeout=30
    ).read().decode())
    for f in rec.get("files", []):
        if f["key"].endswith(".csv"):
            res = stream_scan_csv(f["links"]["self"], f["key"])
            out["exominer_plusplus"].append(res)

    print("\n[2/3] Searching Zenodo & OpenAlex for K2 C6+C17 joint searches, TFAW, and late-2026 K2 papers...")
    zen_queries = [
        '"Campaigns 6 and 17" OR "Campaign 6" "Campaign 17" K2',
        '"C6" "C17" K2 transit OR planet OR candidate',
        '"joint search" K2 transit OR planet',
        '"TFAW" K2',
        '"K2" "M dwarf" OR "M-dwarf" transit candidate 2024 OR 2025 OR 2026',
    ]
    for q in zen_queries:
        try:
            u = f"https://zenodo.org/api/records?q={urllib.parse.quote(q)}&size=15&sort=mostrecent"
            d = json.loads(urllib.request.urlopen(urllib.request.Request(u, headers=HEADERS), timeout=30).read().decode())
            items = [
                {
                    "doi": h.get("doi"),
                    "date": h.get("metadata", {}).get("publication_date"),
                    "title": h.get("metadata", {}).get("title"),
                    "files": [f["key"] for f in h.get("files", [])[:5]],
                }
                for h in d.get("hits", {}).get("hits", [])
            ]
            out["c6_c17_searches"]["zenodo"][q] = {"total": d.get("hits", {}).get("total"), "items": items}
            print(f"  Zenodo '{q[:45]}': total={d['hits']['total']}")
            for it in items[:4]:
                if any(w in (it["title"] or "").lower() for w in ["k2", "transit", "planet", "epic", "tess", "dwarf", "eclips", "tfaw"]):
                    print(f"    -> {it['doi']} | {it['date']} | {it['title'][:75]}")
        except Exception as e:
            out["c6_c17_searches"]["zenodo"][q] = {"error": str(e)}
        time.sleep(0.25)

    oa_queries = [
        'K2 "Campaign 6" "Campaign 17" transit OR planet',
        'K2 "C6" "C17" planet candidate',
        '"TFAW survey" K2',
    ]
    for q in oa_queries:
        try:
            u = f"https://api.openalex.org/works?search={urllib.parse.quote(q)}&per-page=10&sort=publication_year:desc"
            d = json.loads(urllib.request.urlopen(urllib.request.Request(u, headers=HEADERS), timeout=30).read().decode())
            items = [
                {"year": w.get("publication_year"), "doi": w.get("doi"), "title": w.get("title")}
                for w in d.get("results", [])
            ]
            out["c6_c17_searches"]["openalex"][q] = {"count": d.get("meta", {}).get("count"), "items": items}
            print(f"  OpenAlex '{q[:45]}': count={d.get('meta', {}).get('count')}")
            for it in items[:4]:
                print(f"    -> {it['year']} | {it['doi']} | {str(it['title'])[:75]}")
        except Exception as e:
            out["c6_c17_searches"]["openalex"][q] = {"error": str(e)}

    print("\n[3/3] Checking TFAW Survey I (J/MNRAS/498/2778) & II (J/MNRAS/518/669) on VizieR CfA...")
    for cid, desc in [
        ("J/MNRAS/498/2778", "TFAW Survey I (del Ser+2020)"),
        ("J/MNRAS/518/669", "TFAW Survey II (del Ser+2022)"),
        ("J/MNRAS/452/3561", "Kepler/K2 Eclipsing Binary Stars VI"),
    ]:
        try:
            u = f"https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source={urllib.parse.quote(cid)}&-out.max=unlimited"
            txt = urllib.request.urlopen(urllib.request.Request(u, headers=HEADERS), timeout=35).read().decode("utf-8", "replace")
            dlines = [ln for ln in txt.splitlines() if ln and not ln.startswith("#") and not ln.startswith("---")]
            hits = [ln[:250] for ln in dlines if any(c in ln for c in CHECK_IDS)]
            out["tfaw_vizier"][cid] = {"desc": desc, "lines": len(dlines), "hits": hits}
            print(f"  VizieR [{cid}] ({desc}): {len(dlines)} lines, hits={len(hits)}")
        except Exception as e:
            out["tfaw_vizier"][cid] = {"desc": desc, "error": str(e)}

    (OUT_DIR / "exominer_tfaw_jointk2_audit.json").write_text(json.dumps(out, indent=2))
    print("\nSaved exominer_tfaw_jointk2_audit.json")


if __name__ == "__main__":
    main()
