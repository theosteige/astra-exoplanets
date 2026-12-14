#!/usr/bin/env python3
"""Audit H Company Zenodo deposits (24031885, 24031982, 24033274),
occulta candidate catalogue (24440416, K2 rows only — excluding TESS/C18 epochs),
and additional non-TESS Skydex exoplanet index pages.
Strictly anonymous public GET, in-memory filtering to protect held-out epochs.
"""
import csv
import io
import json
import re
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

UA = {"User-Agent": "bibjoint-metadata-audit/1.0 (anonymous)"}

NEEDLES = {
    "EPIC_211510580": ["211510580", "6997053", "651099797781625728", "08254434", "517-047087"],
    "EPIC_210933299": ["210933299", "61145203", "63975088358948864", "03465708", "560-007769"],
    "GJ_393": ["248432941", "277888583", "3855208897392952192", "gj 393", "gj393", "gl 393", "gl393", "bd+01 2447", "hip 51317", "10285555"],
}


def fetch_text(url: str, max_bytes: int = 3_000_000) -> str:
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=30) as resp:
        return resp.read(max_bytes).decode("utf-8", errors="replace")


def scan_text(text: str) -> dict[str, list[str]]:
    low = text.lower()
    found = {}
    for target, keys in NEEDLES.items():
        hits = []
        for k in keys:
            if k in low:
                if k.isdigit():
                    if re.search(rf"(?<!\d){re.escape(k)}(?!\d)", low):
                        hits.append(k)
                else:
                    hits.append(k)
        if hits:
            found[target] = hits
    return found


def safe_row_summary(row: dict) -> dict:
    """Keep ONLY non-epoch identity/period/mission columns to protect all held-out dates."""
    keep_keys = re.compile(r"(id|name|epic|tic|gaia|mission|survey|campaign|period|p_orb|porb|type|class|disp|flag|ra|dec|status|source)", re.I)
    epoch_keys = re.compile(r"(t0|epoch|bkjd|btjd|bjd|jd|time|sector|obs|date)", re.I)
    out = {}
    for k, v in row.items():
        if epoch_keys.search(k):
            continue
        if keep_keys.search(k):
            out[k] = v
    return out


def main() -> None:
    out = {"queried_utc": datetime.now(timezone.utc).isoformat(), "hcompany_zenodo": {}, "occulta_zenodo": {}, "skydex_non_tess": {}, "zenodo_extra_search": {}}

    # 1. Inspect H Company Zenodo deposits
    for zid in (24031885, 24031982, 24033274):
        rec = json.loads(fetch_text(f"https://zenodo.org/api/records/{zid}"))
        md = rec.get("metadata", {})
        desc = re.sub(r"<[^>]+>", " ", md.get("description") or "")
        files = [{"key": f.get("key"), "size": f.get("size"), "url": f.get("links", {}).get("self")} for f in rec.get("files", [])]
        meta_hits = scan_text(json.dumps(md))
        file_hits = {}
        # Scan small text/csv/json/md files (< 2 MB) in memory, redacting any epoch fields
        for f in files:
            key = (f["key"] or "").lower()
            if f["size"] and f["size"] <= 2_500_000 and any(key.endswith(ext) for ext in (".csv", ".tsv", ".json", ".txt", ".md")):
                try:
                    txt = fetch_text(f["url"], max_bytes=2_600_000)
                    h = scan_text(txt)
                    if h:
                        file_hits[f["key"]] = {"hits": h}
                        # If CSV, extract safe_row_summary for matching rows
                        if key.endswith(".csv"):
                            reader = csv.DictReader(io.StringIO(txt))
                            matched_rows = []
                            for row in reader:
                                if scan_text(json.dumps(row)):
                                    matched_rows.append(safe_row_summary(row))
                            file_hits[f["key"]]["matched_rows_safe"] = matched_rows
                    else:
                        file_hits[f["key"]] = {"hits": {}}
                except Exception as e:
                    file_hits[f["key"]] = {"error": str(e)}
        out["hcompany_zenodo"][str(zid)] = {
            "doi": rec.get("doi"),
            "title": md.get("title"),
            "publication_date": md.get("publication_date"),
            "creators": [c.get("name") for c in md.get("creators", [])[:8]],
            "description_excerpt": desc[:800],
            "files": [{"key": f["key"], "size": f["size"]} for f in files],
            "meta_hits": meta_hits,
            "file_hits": file_hits,
        }
        print(f"=== H COMPANY ZENODO {zid} ===")
        print(f"  title={md.get('title')} ({md.get('publication_date')})")
        print(f"  files={[f['key'] for f in files]}")
        print(f"  meta_hits={meta_hits}, file_hits={file_hits}")

    # 2. Check occulta candidate catalogue (24440416) CSVs in memory, safe columns only
    rec_occ = json.loads(fetch_text("https://zenodo.org/api/records/24440416"))
    for f in rec_occ.get("files", []):
        if f["size"] <= 500_000 and f["key"].endswith(".csv"):
            txt = fetch_text(f["links"]["self"], max_bytes=500_000)
            hits = scan_text(txt)
            reader = csv.DictReader(io.StringIO(txt))
            total_rows = 0
            k2_rows = 0
            matched_rows = []
            for row in reader:
                total_rows += 1
                row_s = json.dumps(row)
                if "k2" in row_s.lower() or "epic" in row_s.lower():
                    k2_rows += 1
                if scan_text(row_s):
                    matched_rows.append(safe_row_summary(row))
            out["occulta_zenodo"][f["key"]] = {
                "total_rows": total_rows,
                "k2_rows": k2_rows,
                "needle_hits": hits,
                "matched_rows_safe": matched_rows,
            }
            print(f"=== OCCULTA {f['key']} === rows={total_rows}, k2_rows={k2_rows}, hits={hits}, matched={matched_rows}")

    # 3. Check additional non-TESS Skydex pages
    for u in (
        "https://skydex.org/t/exoplanets",
        "https://skydex.org/kbonus-validated-planets",
        "https://skydex.org/gaia-dr4-transit-audit",
        "https://skydex.org/gdr4-mdwarf-astrometric-bd-candidates",
        "https://skydex.org/kepler-ai-search-two-planet-candidates-recheck",
    ):
        try:
            html = fetch_text(u, max_bytes=1_000_000)
            hits = scan_text(html)
            tm = re.search(r"<title>([^<]+)</title>", html)
            out["skydex_non_tess"][u] = {"title": tm.group(1) if tm else "", "hits": hits}
            print(f"=== SKYDEX {u} === title={out['skydex_non_tess'][u]['title']!r} hits={hits}")
        except Exception as e:
            out["skydex_non_tess"][u] = {"error": str(e)}

    # 4. Also check Zenodo for "H Company" OR "The Astronomists" OR "Holo" exoplanet OR "K2" candidate catalogs 2024-2026
    for q in ('"The Astronomists" exoplanet', '"H Company" OR "Hcompany" astronomy OR exoplanet', 'K2 "planet candidates" 2025 OR 2026', 'K2 "single transit" OR "single-transit"'):
        url = "https://zenodo.org/api/records?" + urllib.parse.urlencode({"q": q, "size": 10})
        try:
            data = json.loads(fetch_text(url))
            hits = [
                {
                    "id": h.get("id"),
                    "doi": h.get("doi"),
                    "date": h.get("metadata", {}).get("publication_date"),
                    "title": h.get("metadata", {}).get("title"),
                }
                for h in data.get("hits", {}).get("hits", [])
            ]
            out["zenodo_extra_search"][q] = hits
            print(f"=== ZENODO SEARCH {q} ({len(hits)}) ===")
            for h in hits[:5]:
                print(f"  [{h['date']}] {h['id']} {h['title']}")
        except Exception as e:
            out["zenodo_extra_search"][q] = {"error": str(e)}

    out_path = Path("bibjoint/receipts/zenodo_hcompany_occulta.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
