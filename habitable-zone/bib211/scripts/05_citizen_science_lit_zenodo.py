#!/usr/bin/env python3
"""05_citizen_science_lit_zenodo.py
1. Project-scoped Zooniverse Talk searches (Exoplanet Explorers, Planet Hunters TESS,
   Eclipsing Binary Patrol, SuperWASP Variable Stars, Planet Hunters NGTS, Black Hole Hunters)
   + Zooniverse Talk tag checks
2. arXiv full-text source tarball scans (in-memory, zero permanent bloat) across 24 key
   K2 C5/C16/C18, Praesepe, M-dwarf, single-transit, Visual Survey Group, TFAW, Scaling K2 papers
3. Global bibliographic API searches: OpenAlex, Crossref, DataCite, arXiv API for ALL aliases
4. Zenodo machine-readable catalog/supplement sweep:
   - ExoMiner++ (Zenodo 15466293) full stream-scan of ALL CSVs (204,731+ TCEs!)
   - occulta (24440416), FBLS (24093964), Lastovka (23504163), H (24033274), 23609657,
     15660705, 13840760, 20123193
   - Targeted Zenodo REST discovery for PHANTOM, K2 C5/C16/C18, Praesepe, single-transit,
     period 26.671, BKJD 2318.29, and tabular/ZIP in-memory scanning (strictly NO flux/FITS/images!)

STRICT POLICY: Metadata & catalog tables ONLY. Zero flux, light curve, pixel, image, or RV downloads.
"""
import gzip
import io
import json
import re
import ssl
import tarfile
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path

OUT_DIR = Path("./bib211/data")
OUT_DIR.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "k2-biblio-audit/1.0 (metadata-only bibliographic check)"}
CTX = ssl.create_default_context()

EPIC_ID = "211904757"
TIC_ID = "175264879"
GAIA_ID = "660995883467817472"
ALIASES = [
    EPIC_ID, TIC_ID, GAIA_ID,
    "08403514+1847490", "084035.18+184748.0",
    "544-046594", "43581339", "1237667106891301002",
    "m44-ch-46-id-008223",
]
# Close bright/K2 neighbors
NEIGHBORS = ["175264881", "175264875", "175264883", "175264872", "175264877", "175241705", "175264871"]
CHECK_IDS = [EPIC_ID, TIC_ID, GAIA_ID, "08403514+1847490", "084035.18+184748.0", "m44-ch-46-id-008223"] + NEIGHBORS

BAD_SUBS = [".fits", ".fit", "lightcurve", "light_curve", "_lc", "lc_", "flux", "tpf", "pixel", ".png", ".jpg", ".jpeg", ".webp", ".pdf", "spectra", "rv_", "transit_windows", "epoch_phot"]
TAB_EXTS = (".csv", ".tsv", ".txt", ".dat", ".tbl", ".json", ".md", ".tex")

def http_get_bytes(url, headers=None, timeout=45, max_bytes=20_000_000):
    hdrs = {**HEADERS, **(headers or {})}
    req = urllib.request.Request(url, headers=hdrs)
    with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
        cl = r.headers.get("Content-Length")
        if cl and int(cl) > max_bytes:
            raise ValueError(f"Too large: {cl}")
        chunks, tot = [], 0
        while True:
            b = r.read(65536)
            if not b:
                break
            chunks.append(b)
            tot += len(b)
            if tot > max_bytes:
                raise ValueError("Exceeded max_bytes")
        return b"".join(chunks)

def audit_zooniverse():
    print("[1/4] Auditing Zooniverse Talk across 6 exoplanet/variable projects...")
    z_hdrs = {"Accept": "application/vnd.api+json; version=1"}
    slugs = [
        "ianc2/exoplanet-explorers",
        "nora-dot-eisner/planet-hunters-tess",
        "vbkostov/eclipsing-binary-patrol",
        "ajnorton/superwasp-variable-stars",
        "mschwamb/planet-hunters-ngts",
        "hughdickinson/superwasp-black-hole-hunters",
    ]
    projects = {}
    for slug in slugs:
        try:
            d = json.loads(http_get_bytes(f"https://www.zooniverse.org/api/projects?slug={urllib.parse.quote(slug)}", headers=z_hdrs, timeout=25).decode())
            if d.get("projects"):
                p = d["projects"][0]
                projects[slug] = {"id": p["id"], "display_name": p.get("display_name")}
        except Exception as e:
            projects[slug] = {"error": str(e)}

    terms = [EPIC_ID, TIC_ID, GAIA_ID, "08403514+1847490"] + NEIGHBORS[:5]
    out = {"projects": projects, "searches": {}, "tags": {}}
    total_hits = 0
    for slug, info in projects.items():
        if "id" not in info:
            continue
        pid = info["id"]
        out["searches"][slug] = {}
        for t in terms:
            u = f"https://talk.zooniverse.org/searches?section=project-{pid}&query={urllib.parse.quote(t)}&types[]=comments&types[]=discussions&page_size=20"
            try:
                d = json.loads(http_get_bytes(u, headers=z_hdrs, timeout=25).decode())
                hits = d.get("searches", [])
                out["searches"][slug][t] = {"count": len(hits), "hits": hits[:10]}
                if hits:
                    total_hits += len(hits)
                    print(f"  *** ZOONIVERSE HIT in {slug} for '{t}': {len(hits)} hits!")
                    for h in hits[:3]:
                        print(f"      -> {json.dumps(h)[:250]}")
            except Exception as e:
                out["searches"][slug][t] = {"error": str(e)}
            time.sleep(0.12)
    # Global tag check on talk.zooniverse.org
    for tag in [EPIC_ID, f"epic-{EPIC_ID}", TIC_ID, f"tic-{TIC_ID}"]:
        try:
            d = json.loads(http_get_bytes(f"https://talk.zooniverse.org/tags/popular?name={urllib.parse.quote(tag)}", headers=z_hdrs, timeout=20).decode())
            out["tags"][tag] = d
        except Exception as e:
            out["tags"][tag] = {"error": str(e)}
    (OUT_DIR / "05_zooniverse_audit.json").write_text(json.dumps(out, indent=2))
    print(f"  Zooniverse Talk complete: projects={len(projects)}, total_hits={total_hits}")

def audit_arxiv_fulltext():
    print("\n[2/4] Scanning full arXiv source tarballs for 24 key K2 C5/C16/C18/Praesepe/VSG/single-transit papers...")
    papers = [
        ("1512.03722", "Osborn+2016 K2 single transits"),
        ("1606.01264", "Pope+2016 K2 C5-C6 (K2SC)"),
        ("1607.01899", "Barros+2016 K2 C1-C6 PCs & EBs"),
        ("1609.05182", "Libralato+2016 K2 C5 M35/Praesepe PSF"),
        ("1707.05817", "Rizzuto+2017 K2 C5 Praesepe Notch"),
        ("1710.05400", "Petigura+2018 K2 C5-C8 PCs"),
        ("1802.01563", "LaCourse+2018 K2 single transits"),
        ("1802.05277", "Mayo+2018 K2 C0-C10"),
        ("1803.02858", "Yu+2018 K2 C16 PCs, EBs & variables"),
        ("1806.03127", "Crossfield+2018 K2 C17"),
        ("1808.07068", "Rizzuto+2018 K2 C16 Praesepe"),
        ("1810.02350", "LaCourse+2019 K2 single transit candidates"),
        ("1810.04074", "Livingston+2018 K2 C5-C8"),
        ("1901.07072", "Dattilo+2019 AstroNet-K2"),
        ("1902.07853", "Heller+2019 K2 TLS"),
        ("1907.10806", "Kruse+2019 K2 C0-C8 EVEREST"),
        ("2005.00013", "Zink+2020 Scaling K2 II (C5)"),
        ("2007.12744", "Castro Gonzalez+2020 K2 C12-C18"),
        ("2008.05749", "del Ser+2020 TFAW Survey I"),
        ("2010.02944", "Eisner+2021 Planet Hunters TESS II"),
        ("2108.05900", "Zink+2021 Scaling K2 IV (C1-C18)"),
        ("2108.11127", "Castro Gonzalez+2022 K2-OjOS (C5/C16/C18)"),
        ("2203.02087", "Christiansen+2022 Scaling K2 V"),
        ("2204.07065", "Kristiansen+2022 Visual Survey Group"),
        ("2210.12141", "del Ser+2022 TFAW Survey II"),
        ("2305.13426", "Incha+2023 VSG K2 single transits"),
    ]
    search_terms = [EPIC_ID, TIC_ID, GAIA_ID, "08403514", "2318.29", "26.671", "m44-ch-46-id-008223"]
    out = {}
    for aid, desc in papers:
        try:
            raw = http_get_bytes(f"https://arxiv.org/e-print/{aid}", timeout=45, max_bytes=20_000_000)
            hits = []
            n_files = 0
            # Try tarfile first, fallback to single gzipped tex or raw tex
            try:
                with tarfile.open(fileobj=io.BytesIO(raw), mode="r:*") as tf:
                    for m in tf.getmembers():
                        if not m.isfile() or m.size > 10_000_000:
                            continue
                        nl = m.name.lower()
                        if not nl.endswith((".tex", ".tbl", ".txt", ".dat", ".csv", ".tsv", ".bbl", ".bib", ".inc", ".tab")):
                            continue
                        n_files += 1
                        txt = tf.extractfile(m).read().decode("utf-8", "replace")
                        for t in search_terms:
                            if t in txt:
                                idx = txt.find(t)
                                hits.append({"file": m.name, "term": t, "snippet": txt[max(0, idx-120):idx+180].replace("\n", " ")})
            except tarfile.ReadError:
                try:
                    txt = gzip.decompress(raw).decode("utf-8", "replace")
                except Exception:
                    txt = raw.decode("utf-8", "replace")
                n_files = 1
                for t in search_terms:
                    if t in txt:
                        idx = txt.find(t)
                        hits.append({"file": "single_file", "term": t, "snippet": txt[max(0, idx-120):idx+180].replace("\n", " ")})
            out[aid] = {"desc": desc, "files_scanned": n_files, "hits": hits}
            if hits:
                print(f"  *** ARXIV SOURCE HIT {aid} ({desc}): {hits}")
            else:
                print(f"  0   arXiv:{aid} ({desc}) [{n_files} files]")
        except Exception as e:
            out[aid] = {"desc": desc, "error": str(e)}
            print(f"  ERR arXiv:{aid}: {e}")
        time.sleep(0.35)
    (OUT_DIR / "05_arxiv_fulltext_audit.json").write_text(json.dumps(out, indent=2))

def audit_biblio_indexes():
    print("\n[3/4] Querying OpenAlex, Crossref, DataCite, and arXiv API for all primary & legacy aliases...")
    terms = [
        f"EPIC {EPIC_ID}", EPIC_ID, f"TIC {TIC_ID}", f"Gaia {GAIA_ID}", GAIA_ID,
        "08403514+1847490", "084035.18+184748.0", "UCAC4 544-046594", "1237667106891301002",
        "m44-ch-46-id-008223",
    ]
    out = {"openalex": {}, "crossref": {}, "datacite": {}, "arxiv_api": {}}
    for t in terms:
        # OpenAlex
        try:
            u = f"https://api.openalex.org/works?search={urllib.parse.quote(t)}&per-page=10"
            d = json.loads(http_get_bytes(u, timeout=25).decode())
            cnt = d.get("meta", {}).get("count", 0)
            items = [{"year": w.get("publication_year"), "doi": w.get("doi"), "title": w.get("title")} for w in d.get("results", [])[:5]]
            out["openalex"][t] = {"count": cnt, "items": items}
            if cnt > 0 and t in (f"EPIC {EPIC_ID}", EPIC_ID, f"TIC {TIC_ID}", GAIA_ID, "08403514+1847490", "m44-ch-46-id-008223"):
                print(f"  OpenAlex '{t}': count={cnt} -> {items[:2]}")
        except Exception as e:
            out["openalex"][t] = {"error": str(e)}
        # Crossref
        try:
            u = f"https://api.crossref.org/works?query={urllib.parse.quote(f'\"{t}\"')}&rows=5"
            d = json.loads(http_get_bytes(u, timeout=25).decode())
            cnt = d.get("message", {}).get("total-results", 0)
            items = [{"doi": w.get("DOI"), "title": (w.get("title") or [""])[0][:100]} for w in d.get("message", {}).get("items", [])]
            out["crossref"][t] = {"count": cnt, "items": items}
            if cnt > 0:
                print(f"  Crossref '\"{t}\"': count={cnt} -> {items[:2]}")
        except Exception as e:
            out["crossref"][t] = {"error": str(e)}
        # DataCite
        try:
            u = f"https://api.datacite.org/dois?query={urllib.parse.quote(f'\"{t}\"')}&page[size]=5"
            d = json.loads(http_get_bytes(u, timeout=25).decode())
            cnt = d.get("meta", {}).get("total", 0)
            items = [{"doi": w.get("id"), "title": (w.get("attributes", {}).get("titles") or [{}])[0].get("title", "")[:100]} for w in d.get("data", [])]
            out["datacite"][t] = {"count": cnt, "items": items}
            if cnt > 0:
                print(f"  DataCite '\"{t}\"': count={cnt} -> {items[:2]}")
        except Exception as e:
            out["datacite"][t] = {"error": str(e)}
        # arXiv API
        try:
            u = f"https://export.arxiv.org/api/query?search_query=all:%22{urllib.parse.quote(t)}%22&max_results=5"
            xml = http_get_bytes(u, timeout=25).decode("utf-8", "replace")
            entries = re.findall(r'<entry>.*?<title>(.*?)</title>.*?</entry>', xml, flags=re.S)
            out["arxiv_api"][t] = {"count": len(entries), "titles": [re.sub(r'\s+', ' ', e).strip() for e in entries]}
            if entries:
                print(f"  arXiv API '{t}': {len(entries)} hits -> {out['arxiv_api'][t]['titles']}")
        except Exception as e:
            out["arxiv_api"][t] = {"error": str(e)}
        time.sleep(0.15)
    (OUT_DIR / "05_biblio_indexes_audit.json").write_text(json.dumps(out, indent=2))

def audit_zenodo_supplements():
    print("\n[4/4] Auditing ExoMiner++ (15466293) + key Zenodo K2/TESS/PHANTOM supplements...")
    out = {"exominer_plusplus": [], "known_zenodo_records": [], "discovered_records": {}, "file_hits": []}

    # 1. Stream-scan ExoMiner++ (Zenodo 15466293) CSVs
    try:
        rec = json.loads(http_get_bytes("https://zenodo.org/api/records/15466293", timeout=30).decode())
        for f in rec.get("files", []):
            if f["key"].endswith(".csv"):
                url = f["links"]["self"]
                req = urllib.request.Request(url, headers=HEADERS)
                n_lines, hits = 0, []
                with urllib.request.urlopen(req, timeout=120, context=CTX) as resp:
                    for raw_line in resp:
                        ln = raw_line.decode("utf-8", "replace").rstrip("\r\n")
                        n_lines += 1
                        if n_lines == 1:
                            continue
                        for cid in CHECK_IDS:
                            if cid in ln:
                                hits.append({"line": n_lines, "id": cid, "text": ln[:300]})
                                break
                out["exominer_plusplus"].append({"file": f["key"], "lines": n_lines, "hits": hits})
                print(f"  ExoMiner++ {f['key']}: {n_lines:,} lines, hits={len(hits)}")
                if hits:
                    print(f"    *** EXOMINER++ HIT: {hits[:5]}")
    except Exception as e:
        out["exominer_plusplus"].append({"error": str(e)})

    # 2. Known high-value Zenodo deposits (occulta, FBLS, Lastovka, H, etc.)
    known_ids = [
        ("24440416", "occulta"),
        ("24093964", "FBLS"),
        ("23504163", "Lastovka TESS faint-star"),
        ("24033274", "H (Zenodo 24033274)"),
        ("23609657", "Zenodo 23609657"),
        ("15660705", "Zenodo 15660705"),
        ("13840760", "Zenodo 13840760"),
        ("20123193", "Zenodo 20123193"),
        ("24897893", "PHANTOM Candidate example"),
    ]
    for rid, label in known_ids:
        try:
            rec = json.loads(http_get_bytes(f"https://zenodo.org/api/records/{rid}", timeout=25).decode())
            title = rec.get("metadata", {}).get("title", "")
            rec_info = {"id": rid, "label": label, "doi": rec.get("doi"), "date": rec.get("metadata", {}).get("publication_date"), "title": title, "files": []}
            for f in rec.get("files", []):
                fn = f.get("key", "")
                fl = fn.lower()
                sz = f.get("size", 0)
                if sz == 0 or sz > 18_000_000 or any(b in fl for b in BAD_SUBS):
                    continue
                if fl.endswith(TAB_EXTS):
                    txt = http_get_bytes(f["links"]["self"], timeout=45).decode("utf-8", "replace")
                    hits = [c for c in CHECK_IDS if c in txt]
                    rec_info["files"].append({"file": fn, "lines": txt.count("\n")+1, "hits": hits})
                    if hits:
                        print(f"  *** ZENODO HIT {rid}/{fn}: {hits}")
                        out["file_hits"].append({"rid": rid, "file": fn, "hits": hits})
                elif fl.endswith(".zip"):
                    zb = http_get_bytes(f["links"]["self"], timeout=45, max_bytes=18_000_000)
                    with zipfile.ZipFile(io.BytesIO(zb)) as zf:
                        n_tab, zhits = 0, []
                        for zi in zf.infolist():
                            zl = zi.filename.lower()
                            if zi.is_dir() or zi.file_size > 10_000_000 or any(b in zl for b in BAD_SUBS) or not zl.endswith(TAB_EXTS):
                                continue
                            n_tab += 1
                            txt = zf.read(zi).decode("utf-8", "replace")
                            h = [c for c in CHECK_IDS if c in txt]
                            if h:
                                zhits.append({"member": zi.filename, "hits": h})
                                out["file_hits"].append({"rid": rid, "file": f"{fn}::{zi.filename}", "hits": h})
                        rec_info["files"].append({"file": fn, "zip_tab_scanned": n_tab, "hits": zhits})
                        if zhits:
                            print(f"  *** ZENODO ZIP HIT {rid}/{fn}: {zhits}")
            out["known_zenodo_records"].append(rec_info)
            print(f"  Zenodo {rid} ({label}): {len(rec_info['files'])} tabular/zip files scanned")
        except Exception as e:
            out["known_zenodo_records"].append({"id": rid, "label": label, "error": str(e)})

    # 3. Targeted Zenodo discovery queries for PHANTOM, K2 C5/C16/C18, Praesepe, single transits, 26.671
    queries = [
        'PHANTOM EPIC OR TIC OR transit',
        '"K2" "Campaign 5" OR "Campaign 16" OR "Campaign 18" transit OR candidate',
        '"K2" "single transit" OR "monotransit" OR "duo-transit"',
        '"Praesepe" K2 transit OR eclipsing OR candidate',
        '"26.671" OR "2318.29" OR "3268.67" transit OR K2',
        '"Scaling K2" OR "K2-OjOS" OR "AstroNet-K2"',
        '"Gaia DR4" transit OR exoplanet OR eclipsing',
    ]
    seen_ids = {int(x[0]) for x in known_ids} | {15466293, 25024946}
    for q in queries:
        try:
            u = f"https://zenodo.org/api/records?q={urllib.parse.quote(q)}&size=25&sort=mostrecent"
            d = json.loads(http_get_bytes(u, timeout=30).decode())
            hits_list = d.get("hits", {}).get("hits", [])
            items = []
            for h in hits_list:
                rid = h["id"]
                title = h.get("metadata", {}).get("title") or ""
                desc = h.get("metadata", {}).get("description") or ""
                blob = f"{title} {desc}"
                meta_hit = [c for c in CHECK_IDS if c in blob]
                items.append({"id": rid, "doi": h.get("doi"), "date": h.get("metadata", {}).get("publication_date"), "title": title[:100], "meta_hit": meta_hit})
                if meta_hit:
                    print(f"  *** ZENODO DISCOVERY META HIT {rid}: {meta_hit} | {title}")
                # Scan small safe tabular files on newly discovered astro records
                if rid not in seen_ids and any(w in title.lower() for w in ["k2", "epic", "transit", "exoplanet", "eclips", "phantom", "praesepe", "tess", "candidate", "gaia dr4"]):
                    seen_ids.add(rid)
                    for f in h.get("files", [])[:6]:
                        fn = f.get("key", "")
                        fl = fn.lower()
                        sz = f.get("size", 0)
                        if 0 < sz <= 10_000_000 and not any(b in fl for b in BAD_SUBS) and fl.endswith(TAB_EXTS):
                            try:
                                txt = http_get_bytes(f["links"]["self"], timeout=25).decode("utf-8", "replace")
                                fh = [c for c in CHECK_IDS if c in txt]
                                if fh:
                                    print(f"  *** ZENODO DISCOVERY FILE HIT {rid}/{fn}: {fh}")
                                    out["file_hits"].append({"rid": rid, "title": title, "file": fn, "hits": fh})
                            except Exception:
                                pass
            out["discovered_records"][q] = {"total": d.get("hits", {}).get("total"), "items": items}
            print(f"  Zenodo query '{q[:45]}': total={d.get('hits',{}).get('total')}, inspected={len(items)}")
        except Exception as e:
            out["discovered_records"][q] = {"error": str(e)}
        time.sleep(0.25)

    (OUT_DIR / "05_zenodo_supplements_audit.json").write_text(json.dumps(out, indent=2))
    print(f"  Zenodo supplements complete: file_hits={len(out['file_hits'])}")

def main():
    audit_zooniverse()
    audit_arxiv_fulltext()
    audit_biblio_indexes()
    audit_zenodo_supplements()
    print("\nStep 5 complete.")

if __name__ == "__main__":
    main()
