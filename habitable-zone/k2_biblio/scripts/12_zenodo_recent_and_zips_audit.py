#!/usr/bin/env python3
"""
12_zenodo_recent_and_zips_audit.py
1. Verify exact scan counts of key Zenodo 2025-2026 catalogs already scanned
   (occulta, FBLS, candidate_table/tce_table, etc.)
2. Run targeted Zenodo API searches for 2024-2026 automated/community K2 & TESS
   candidate deposits (PHANTOM, occulta, FBLS, ExoMiner, TESS/K2 M-dwarf catalogs,
   Scaling K2, K2 C6/C17, etc.)
3. Safely inspect metadata & tabular CSV/TXT/JSON catalog files inside relevant
   small (<15 MB) Zenodo ZIP supplements in memory (STRICTLY skipping any flux,
   lightcurve, FITS, image, or RV files).

STRICT POLICY: Catalog/candidate tables and metadata ONLY.
"""

import io
import json
import time
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path

EPIC_ID = "212609826"
TIC_ID = "178927572"
GAIA_ID = "3623596635563322112"
CHECK_IDS = [EPIC_ID, TIC_ID, GAIA_ID, "13184159-1022026", "131841.56-102202.6", "212608294", "178927571", "952846215"]

OUT_DIR = Path(__file__).resolve().parent.parent / "data"
HEADERS = {"User-Agent": "k2-biblio-audit/1.0 (metadata-only bibliographic check)"}

BAD_SUBS = [".fits", ".fit", "lightcurve", "light_curve", "_lc", "lc_", "flux", "tpf", "pixel", ".png", ".jpg", ".pdf", "spectra", "rv_"]
TAB_EXTS = (".csv", ".tsv", ".txt", ".dat", ".tbl", ".json", ".md")


def http_get_bytes(url: str, timeout: int = 45, max_bytes: int = 15 * 1024 * 1024) -> bytes:
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        cl = r.headers.get("Content-Length")
        if cl and int(cl) > max_bytes:
            raise ValueError(f"File too large: {cl} bytes")
        chunks = []
        tot = 0
        while True:
            b = r.read(65536)
            if not b:
                break
            chunks.append(b)
            tot += len(b)
            if tot > max_bytes:
                raise ValueError("Exceeded max_bytes")
        return b"".join(chunks)


def main():
    # 1. Verify key records from previous Zenodo scan
    prev = json.load(open(OUT_DIR / "zenodo_k2_catalog_scan.json"))
    print("=== VERIFYING KEY CATALOGS ALREADY SCANNED IN zenodo_k2_catalog_scan.json ===")
    key_dois = ["24440416", "24093964", "23504163", "23609657", "15660705", "13840760", "20123193"]
    for sf in prev["scanned_files"]:
        if any(k in str(sf.get("record_id", "")) for k in key_dois):
            print(f"  DOI={sf.get('doi')} | {sf.get('file')} | lines={sf.get('n_lines')} | hits={sf.get('n_hits')} | err={sf.get('error')}")

    # 2. Additional targeted Zenodo queries (2024-2026 catalogs + K2-specific)
    queries = [
        'PHANTOM Candidate "TIC" OR "EPIC"',
        '"occulta" catalog OR candidates',
        '"FBLS" transit candidates',
        '"ExoMiner" catalog OR candidates',
        '"K2" "EPIC" "period" "epoch" catalog',
        '"M dwarf" OR "M-dwarf" transit candidates K2 OR TESS',
        '"17.951" OR "17.9512" transit OR eclipse OR K2',
        '"2387.43" OR "2457220.43" transit OR K2',
        '"Gaia DR4" exoplanet OR eclipsing OR transit catalog',
        '"TESS" "Sector 46" OR "Sector 91" transit candidates',
    ]
    records = {}
    for q in queries:
        try:
            u = f"https://zenodo.org/api/records?q={urllib.parse.quote(q)}&size=25&sort=mostrecent"
            d = json.loads(http_get_bytes(u, timeout=35).decode("utf-8", "replace"))
            for h in d.get("hits", {}).get("hits", []):
                rid = h["id"]
                if rid not in records:
                    records[rid] = {
                        "id": rid,
                        "doi": h.get("doi"),
                        "title": h.get("metadata", {}).get("title"),
                        "publication_date": h.get("metadata", {}).get("publication_date"),
                        "description": (h.get("metadata", {}).get("description") or "")[:400],
                        "files": [
                            {"key": f.get("key"), "size": f.get("size"), "url": f.get("links", {}).get("self")}
                            for f in h.get("files", [])
                        ],
                    }
            time.sleep(0.25)
        except Exception as e:
            print(f"  Query err ({q[:40]}): {e}")

    print(f"\nDiscovered {len(records)} records in targeted 2024-2026 Zenodo sweep.")
    # Check titles + descriptions first
    meta_hits = []
    for rid, r in records.items():
        blob = f"{r['title']} {r['description']}"
        for cid in CHECK_IDS:
            if cid in blob:
                meta_hits.append({"id": rid, "doi": r["doi"], "matched": cid, "title": r["title"]})
                print(f"  *** ZENODO METADATA HIT: {r['doi']} ({r['title']}) matched {cid}! ***")

    # Scan safe tabular files & safe tabular entries inside small (<15MB) ZIPs for astronomy transit/EB records
    scanned = []
    file_hits = []
    astro_words = ["transit", "exoplanet", "eclips", "k2", "tess", "epic", "tic", "occulta", "fbls", "exominer", "phantom", "gaia dr4", "candidate"]
    for rid, r in sorted(records.items()):
        tl = (r["title"] or "").lower()
        if not any(w in tl for w in astro_words):
            continue
        for f in r["files"]:
            fn = f["key"] or ""
            fnl = fn.lower()
            sz = f["size"] or 0
            if sz == 0 or sz > 15 * 1024 * 1024:
                continue
            if any(b in fnl for b in BAD_SUBS):
                continue
            if fnl.endswith(TAB_EXTS):
                try:
                    txt = http_get_bytes(f["url"], timeout=35).decode("utf-8", "replace")
                    hits = [cid for cid in CHECK_IDS if cid in txt]
                    scanned.append({"doi": r["doi"], "file": fn, "lines": txt.count("\n") + 1, "hits": hits, "title": r["title"][:60]})
                    if hits:
                        print(f"  *** ZENODO FILE HIT: {r['doi']} {fn} matched {hits}! ***")
                        file_hits.append({"doi": r["doi"], "file": fn, "hits": hits, "title": r["title"]})
                except Exception as e:
                    scanned.append({"doi": r["doi"], "file": fn, "error": str(e)})
            elif fnl.endswith(".zip"):
                try:
                    zbytes = http_get_bytes(f["url"], timeout=45, max_bytes=15 * 1024 * 1024)
                    with zipfile.ZipFile(io.BytesIO(zbytes)) as zf:
                        n_tab = 0
                        for info in zf.infolist():
                            inl = info.filename.lower()
                            if info.is_dir() or info.file_size > 10 * 1024 * 1024:
                                continue
                            if any(b in inl for b in BAD_SUBS) or not inl.endswith(TAB_EXTS):
                                continue
                            n_tab += 1
                            txt = zf.read(info.filename).decode("utf-8", "replace")
                            hits = [cid for cid in CHECK_IDS if cid in txt]
                            if hits:
                                print(f"  *** ZENODO ZIP HIT: {r['doi']} {fn}::{info.filename} matched {hits}! ***")
                                file_hits.append({"doi": r["doi"], "file": f"{fn}::{info.filename}", "hits": hits, "title": r["title"]})
                        scanned.append({"doi": r["doi"], "file": fn, "zip_tabular_members_scanned": n_tab, "hits": [], "title": r["title"][:60]})
                except Exception as e:
                    scanned.append({"doi": r["doi"], "file": fn, "error": str(e)})

    out = {
        "n_records": len(records),
        "meta_hits": meta_hits,
        "file_hits": file_hits,
        "scanned": scanned,
    }
    (OUT_DIR / "zenodo_recent_and_zips_audit.json").write_text(json.dumps(out, indent=2))
    print(f"\nRecent Zenodo & ZIP audit complete: {len(scanned)} files/zips scanned, meta_hits={len(meta_hits)}, file_hits={len(file_hits)}.")


if __name__ == "__main__":
    main()
