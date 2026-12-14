#!/usr/bin/env python3
"""04_forums_zenodo_lit_sweep.py
Stage 4: Exhaustive audit of:
1. Zooniverse Talk across 6 exoplanet/variable projects (comments, discussions, tags).
2. Remaining Planet Hunters Talk BPH0000007 threads (49-98) so 100% of K2 board threads are checked.
3. Zenodo: ExoMiner++ (15466293, 204k TCEs), ALL PHANTOM Candidate deposits (paginated),
   occulta (24440416), FBLS (24093964), Lastovka (23504163), H (24033274), Santoni (25024946 + all),
   23609657, plus targeted Zenodo REST searches for K2 C6/C17/single-transit catalogs (strictly tabular/text only!).
4. Global bibliographic indexes: OpenAlex, DataCite, Crossref, arXiv API for ALL target aliases.
5. Skydex (`macrogrants/skydex`) full `findings/` tree + recent PRs, Vanderburg K2 candidate index HTML (NO light curves/images!).

STRICT EMBARGO:
- ZERO raw/processed time series, epoch measurements, pixels/images, spectra, or RV files.
- DO NOT open or indicate when K2 Campaign 17 has observations for this star.
"""
import html as htmllib
import io
import json
import re
import ssl
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from datetime import datetime, timezone
from pathlib import Path

OUT_DIR = Path("./single588/data")
OUT_DIR.mkdir(parents=True, exist_ok=True)
CTX = ssl.create_default_context()
UA = "single588-prior-art-audit/1.0 (metadata-only bibliographic check)"

EPIC = "212621588"
TIC = "178943458"
GAIA = "3623631304539376512"
TWOMASS = "13195883-1006012"
WISE = "131958.76-100601.6"
UCAC4 = "400-055300"
APASS = "6162731"
ALIASES = [EPIC, TIC, GAIA, TWOMASS, WISE, UCAC4]
SCAN_TERMS = [EPIC, TIC, GAIA, TWOMASS, WISE, "2411.292", "2457244.29"]

BAD_SUBS = [
    ".fits", ".fit", "lightcurve", "light_curve", "_lc", "lc_", "flux",
    "tpf", "pixel", ".png", ".jpg", ".jpeg", ".webp", ".pdf", "spectra",
    "rv_", "epoch_phot", "time_series", "timeseries"
]
TAB_EXTS = (".csv", ".tsv", ".txt", ".dat", ".tbl", ".json", ".md", ".tex")


def http_get_bytes(url, headers=None, timeout=45, max_bytes=25_000_000):
    hdrs = {"User-Agent": UA, **(headers or {})}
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
    print("[1/5] Auditing Zooniverse Talk across 6 projects (discussions, comments, tags)...")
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

    terms = [EPIC, TIC, GAIA, TWOMASS, "2411.29"]
    out = {"projects": projects, "searches": {}, "tags": {}, "total_hits": 0}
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
                out["total_hits"] += len(hits)
                if hits:
                    print(f"  *** ZOONIVERSE HIT {slug} '{t}': {len(hits)} -> {json.dumps(hits[0])[:220]}")
            except Exception as e:
                out["searches"][slug][t] = {"error": str(e)[:150]}
            time.sleep(0.12)
        for tag in [EPIC, f"epic-{EPIC}", TIC, f"tic-{TIC}", f"tic{TIC}"]:
            u = f"https://talk.zooniverse.org/tags?section=project-{pid}&name={urllib.parse.quote(tag)}"
            try:
                d = json.loads(http_get_bytes(u, headers=z_hdrs, timeout=20).decode())
                tgs = d.get("tags", [])
                if tgs:
                    out["tags"][f"{slug}:{tag}"] = tgs
                    out["total_hits"] += len(tgs)
                    print(f"  *** ZOONIVERSE TAG HIT {slug} '{tag}': {len(tgs)}")
            except Exception:
                pass
    print(f"  Zooniverse total hits across 6 projects: {out['total_hits']}")
    return out


def audit_planethunters_remaining():
    print("\n[2/5] Checking remaining Planet Hunters Talk BPH0000007 threads (all 98 threads complete coverage)...")
    # Load already audited threads from 01_triage_leads.json
    already = set()
    p1 = OUT_DIR / "01_triage_leads.json"
    if p1.exists():
        d1 = json.loads(p1.read_text())
        already = set(d1.get("planethunters", {}).get("threads_audited", {}).keys())
    all_threads = {}
    for pg in range(1, 13):
        u = "https://talk.planethunters.org/boards/BPH0000007/" if pg == 1 else f"https://talk.planethunters.org/boards/BPH0000007/?page={pg}"
        try:
            ht = http_get_bytes(u, timeout=20).decode("utf-8", "replace")
            links = re.findall(r'href="(/boards/BPH0000007/discussions/(DPH[0-9a-zA-Z]+)/?)"[^>]*>([^<]+)<', ht)
            new_c = 0
            for _, did, title in links:
                if did not in all_threads:
                    all_threads[did] = htmllib.unescape(title).strip()
                    new_c += 1
            if new_c == 0 and pg > 1:
                break
        except Exception:
            break
    rem = [(d, t) for d, t in sorted(all_threads.items()) if d not in already]
    print(f"  Total BPH0000007 threads: {len(all_threads)}; already audited: {len(already)}; checking remaining {len(rem)}...")
    out = {"total_board_threads": len(all_threads), "remaining_checked": 0, "hits": [], "titles_sample": []}
    for did, title in rem:
        out["titles_sample"].append([did, title])
        u = f"https://talk.planethunters.org/boards/BPH0000007/discussions/{did}/"
        try:
            ht = http_get_bytes(u, timeout=20).decode("utf-8", "replace")
            out["remaining_checked"] += 1
            for term in [EPIC, TIC, GAIA, TWOMASS, "2411.29", "2411.30"]:
                if term in ht:
                    idx = ht.find(term)
                    ctx = htmllib.unescape(re.sub(r'<[^>]+>', ' ', ht[max(0, idx - 300):idx + 300]))
                    ctx = re.sub(r'\s+', ' ', ctx).strip()
                    out["hits"].append({"did": did, "title": title, "term": term, "context": ctx[:500]})
                    print(f"  *** PH REMAINING HIT {did} ({title}) [{term}]: {ctx[:180]}")
        except Exception:
            pass
    print(f"  Remaining Planet Hunters threads checked: {out['remaining_checked']}, hits={len(out['hits'])}")
    return out


def safe_scan_zenodo_record(rec_id, max_file_bytes=20_000_000):
    u = f"https://zenodo.org/api/records/{rec_id}"
    rec = json.loads(http_get_bytes(u, timeout=30).decode("utf-8", "replace"))
    meta = rec.get("metadata", {})
    title = meta.get("title", "")
    desc = meta.get("description", "")
    hits = []
    for t in SCAN_TERMS:
        if t in title or t in desc:
            hits.append({"where": "metadata", "term": t})
    files_scanned = []
    for f in rec.get("files", []):
        fn = f.get("key", "")
        fl = fn.lower()
        sz = f.get("size", 0)
        if any(b in fl for b in BAD_SUBS):
            continue
        if sz > max_file_bytes:
            files_scanned.append({"file": fn, "skipped": f"size={sz}"})
            continue
        dl = f.get("links", {}).get("self")
        if not dl:
            continue
        if fl.endswith(TAB_EXTS):
            try:
                raw = http_get_bytes(dl, timeout=60, max_bytes=max_file_bytes).decode("utf-8", "replace")
                nlines = raw.count("\n")
                fhits = [t for t in SCAN_TERMS if t in raw]
                files_scanned.append({"file": fn, "lines": nlines, "hits": fhits})
                for t in fhits:
                    idx = raw.find(t)
                    hits.append({"where": fn, "term": t, "snippet": raw[max(0, idx - 120):idx + 180].replace("\n", " ")})
            except Exception as e:
                files_scanned.append({"file": fn, "error": str(e)[:120]})
        elif fl.endswith(".zip"):
            try:
                zbytes = http_get_bytes(dl, timeout=60, max_bytes=max_file_bytes)
                zlines = 0
                zentries = 0
                with zipfile.ZipFile(io.BytesIO(zbytes)) as zf:
                    for zi in zf.infolist():
                        zl = zi.filename.lower()
                        if zi.is_dir() or zi.file_size > 10_000_000:
                            continue
                        if any(b in zl for b in BAD_SUBS) or not zl.endswith(TAB_EXTS):
                            continue
                        zentries += 1
                        txt = zf.read(zi).decode("utf-8", "replace")
                        zlines += txt.count("\n")
                        for t in SCAN_TERMS:
                            if t in txt:
                                idx = txt.find(t)
                                hits.append({"where": f"{fn}::{zi.filename}", "term": t, "snippet": txt[max(0, idx - 120):idx + 180].replace("\n", " ")})
                files_scanned.append({"file": fn, "zip_entries": zentries, "lines": zlines})
            except Exception as e:
                files_scanned.append({"file": fn, "error": str(e)[:120]})
    return {"id": rec_id, "doi": rec.get("doi"), "title": title, "files_scanned": files_scanned, "hits": hits}


def audit_zenodo_deep():
    print("\n[3/5] Deep Zenodo audit (ExoMiner++ 204k TCEs, ALL PHANTOM deposits, occulta, FBLS, Lastovka, H, Santoni, K2 single-transit)...")
    out = {"known_records": {}, "phantom_all": {}, "discovery_queries": {}}

    # 1. Known high-value catalog deposits
    known_ids = [
        ("15466293", "ExoMiner++ TESS SPOC 2-min S1-S67 (204k TCEs)", 25_000_000),
        ("24440416", "occulta", 20_000_000),
        ("24093964", "FBLS", 20_000_000),
        ("23504163", "Lastovka", 20_000_000),
        ("24033274", "H", 20_000_000),
        ("25024946", "Santoni K2 C5/16/18", 20_000_000),
        ("23609657", "Zenodo 23609657 (224k lines)", 20_000_000),
    ]
    for rid, label, cap in known_ids:
        try:
            # For ExoMiner++ (large CSVs up to ~80 MB), stream line-by-line instead of holding full file
            if rid == "15466293":
                rec = json.loads(http_get_bytes(f"https://zenodo.org/api/records/{rid}", timeout=30).decode())
                ex_files = []
                ex_hits = []
                for f in rec.get("files", []):
                    fn = f.get("key", "")
                    if not fn.lower().endswith(".csv"):
                        continue
                    dl = f.get("links", {}).get("self")
                    req = urllib.request.Request(dl, headers={"User-Agent": UA})
                    nrows = 0
                    with urllib.request.urlopen(req, timeout=120, context=CTX) as r:
                        for raw_ln in r:
                            nrows += 1
                            if TIC.encode() in raw_ln or EPIC.encode() in raw_ln:
                                ex_hits.append({"file": fn, "line": nrows, "text": raw_ln.decode("utf-8", "replace")[:300]})
                    ex_files.append({"file": fn, "lines": nrows})
                    print(f"  ExoMiner++ {fn}: streamed {nrows} lines, hits={len(ex_hits)}")
                out["known_records"][rid] = {"label": label, "files": ex_files, "hits": ex_hits}
            else:
                res = safe_scan_zenodo_record(rid, max_file_bytes=cap)
                out["known_records"][rid] = {"label": label, **res}
                print(f"  Zenodo {rid} ({label}): files={len(res['files_scanned'])}, hits={len(res['hits'])}")
                if res["hits"]:
                    print(f"    *** HIT: {res['hits'][:3]}")
        except Exception as e:
            out["known_records"][rid] = {"label": label, "error": str(e)[:180]}
            print(f"  Zenodo {rid} ERR: {e}")

    # 2. Exhaustive pagination of ALL PHANTOM Candidate deposits
    phantom_items = []
    phantom_hits = []
    for pg in range(1, 10):
        u = "https://zenodo.org/api/records?" + urllib.parse.urlencode({"q": '"PHANTOM Candidate"', "size": 25, "page": pg})
        try:
            d = json.loads(http_get_bytes(u, timeout=30).decode())
            hs = d.get("hits", {}).get("hits", [])
            if not hs:
                break
            for h in hs:
                title = h.get("metadata", {}).get("title", "")
                desc = h.get("metadata", {}).get("description", "")
                fnames = [f.get("key", "") for f in h.get("files", [])]
                phantom_items.append({"id": h.get("id"), "doi": h.get("doi"), "title": title})
                blob = title + " " + desc + " " + " ".join(fnames)
                if any(t in blob for t in [EPIC, TIC, GAIA, TWOMASS]):
                    phantom_hits.append({"id": h.get("id"), "doi": h.get("doi"), "title": title})
            if len(hs) < 25:
                break
        except Exception as e:
            out["phantom_all"]["error"] = str(e)
            break
    out["phantom_all"] = {"total_checked": len(phantom_items), "hits": phantom_hits}
    print(f"  PHANTOM Candidate deposits checked: {len(phantom_items)}, hits={len(phantom_hits)}")

    # 3. Targeted Zenodo discovery for K2 C6 / single transit / Santoni
    for q in ['"K2" "single transit"', '"K2" "Campaign 6" transit', '"Giorgio Santoni" K2', '"EPIC 21262"']:
        u = "https://zenodo.org/api/records?" + urllib.parse.urlencode({"q": q, "size": 20})
        try:
            d = json.loads(http_get_bytes(u, timeout=25).decode())
            hs = d.get("hits", {}).get("hits", [])
            matched = []
            for h in hs:
                rid = str(h.get("id"))
                title = h.get("metadata", {}).get("title", "")
                desc = h.get("metadata", {}).get("description", "")
                if any(t in (title + " " + desc) for t in [EPIC, TIC, GAIA]):
                    matched.append({"id": rid, "title": title})
            out["discovery_queries"][q] = {
                "total": d.get("hits", {}).get("total", len(hs)),
                "top_titles": [{"id": h.get("id"), "title": h.get("metadata", {}).get("title")} for h in hs[:8]],
                "meta_hits": matched,
            }
        except Exception as e:
            out["discovery_queries"][q] = {"error": str(e)[:150]}
    return out


def audit_biblio_indexes():
    print("\n[4/5] Global bibliographic indexes: OpenAlex, DataCite, Crossref, arXiv API for ALL aliases...")
    out = {"openalex": {}, "datacite": {}, "crossref": {}, "arxiv_api": {}}
    for term in ALIASES:
        # OpenAlex
        try:
            u = "https://api.openalex.org/works?" + urllib.parse.urlencode({"search": f'"{term}"', "per-page": 5})
            d = json.loads(http_get_bytes(u, timeout=25).decode())
            cnt = d.get("meta", {}).get("count", 0)
            out["openalex"][term] = {"count": cnt, "items": [{"title": w.get("title"), "year": w.get("publication_year"), "doi": w.get("doi")} for w in d.get("results", [])[:5]]}
            if cnt:
                print(f"  OpenAlex HIT '{term}': {cnt}")
        except Exception as e:
            out["openalex"][term] = {"error": str(e)[:150]}
        # DataCite
        try:
            u = "https://api.datacite.org/dois?" + urllib.parse.urlencode({"query": f'"{term}"', "page[size]": 5})
            d = json.loads(http_get_bytes(u, timeout=25).decode())
            cnt = d.get("meta", {}).get("total", 0)
            out["datacite"][term] = {"count": cnt, "items": [{"doi": w.get("id"), "title": (w.get("attributes", {}).get("titles") or [{}])[0].get("title")} for w in d.get("data", [])[:5]]}
            if cnt:
                print(f"  DataCite HIT '{term}': {cnt}")
        except Exception as e:
            out["datacite"][term] = {"error": str(e)[:150]}
        # Crossref
        try:
            u = "https://api.crossref.org/works?" + urllib.parse.urlencode({"query": f'"{term}"', "rows": 5})
            d = json.loads(http_get_bytes(u, timeout=25).decode())
            items = d.get("message", {}).get("items", [])
            exact = [it for it in items if term in json.dumps(it)]
            out["crossref"][term] = {"total": d.get("message", {}).get("total-results", 0), "exact_in_top5": len(exact), "top": [{"doi": it.get("DOI"), "title": (it.get("title") or [""])[0]} for it in exact[:5]]}
            if exact:
                print(f"  Crossref EXACT HIT '{term}': {len(exact)}")
        except Exception as e:
            out["crossref"][term] = {"error": str(e)[:150]}
        # arXiv API
        try:
            u = "https://export.arxiv.org/api/query?" + urllib.parse.urlencode({"search_query": f'all:"{term}"', "max_results": 5})
            xml = http_get_bytes(u, timeout=25).decode("utf-8", "replace")
            entries = re.findall(r'<entry>.*?</entry>', xml, flags=re.S)
            out["arxiv_api"][term] = {"count": len(entries)}
            if entries:
                print(f"  arXiv API HIT '{term}': {len(entries)}")
        except Exception as e:
            out["arxiv_api"][term] = {"error": str(e)[:150]}
        time.sleep(0.15)
    return out


def audit_skydex_and_vanderburg():
    print("\n[5/5] Auditing Skydex (full findings/ tree + recent PRs), Exofinder, and Vanderburg K2 C6 candidate HTML...")
    out = {}
    gh_hdrs = {"Accept": "application/vnd.github+json"}
    # 1. Skydex full findings tree + last 50 PRs
    try:
        tr = json.loads(http_get_bytes("https://api.github.com/repos/macrogrants/skydex/git/trees/HEAD?recursive=1", headers=gh_hdrs, timeout=30).decode())
        paths = [t["path"] for t in tr.get("tree", [])]
        hits = [p for p in paths if any(t in p for t in [EPIC, TIC, GAIA, "131958", "212621"])]
        out["skydex_tree"] = {"total_files": len(paths), "hits": hits}
        print(f"  Skydex HEAD tree: {len(paths)} paths, hits={len(hits)}")
    except Exception as e:
        out["skydex_tree"] = {"error": str(e)[:150]}

    try:
        prs = json.loads(http_get_bytes("https://api.github.com/repos/macrogrants/skydex/pulls?state=all&per_page=50", headers=gh_hdrs, timeout=30).decode())
        pr_hits = [
            {"number": pr.get("number"), "title": pr.get("title"), "url": pr.get("html_url")}
            for pr in prs
            if any(t in ((pr.get("title") or "") + " " + (pr.get("body") or "")) for t in [EPIC, TIC, GAIA, TWOMASS])
        ]
        out["skydex_prs_50"] = {"checked": len(prs), "hits": pr_hits}
        print(f"  Skydex last 50 PRs: hits={len(pr_hits)}")
    except Exception as e:
        out["skydex_prs_50"] = {"error": str(e)[:150]}

    # 2. Andrew Vanderburg public K2 candidates HTML page (static table HTML ONLY, zero LC/PNG downloads!)
    for vu in [
        "https://lweb.cfa.harvard.edu/~avanderb/k2.html",
        "https://lweb.cfa.harvard.edu/~avanderb/allk2c6candidates.html",
        "https://lweb.cfa.harvard.edu/~avanderb/k2c6candidates.html",
    ]:
        try:
            ht = http_get_bytes(vu, timeout=25).decode("utf-8", "replace")
            hits = [t for t in [EPIC, TIC, "212621588"] if t in ht]
            out[vu] = {"ok": True, "len": len(ht), "hits": hits}
            print(f"  Vanderburg {vu}: len={len(ht)}, hits={hits}")
        except Exception as e:
            out[vu] = {"ok": False, "error": str(e)[:120]}
    return out


def main():
    rep = {
        "audit_utc": datetime.now(timezone.utc).isoformat(),
        "target": {"epic": EPIC, "tic": TIC, "gaia": GAIA},
        "zooniverse": audit_zooniverse(),
        "planethunters_remaining": audit_planethunters_remaining(),
        "zenodo_deep": audit_zenodo_deep(),
        "biblio_indexes": audit_biblio_indexes(),
        "skydex_vanderburg": audit_skydex_and_vanderburg(),
    }
    p = OUT_DIR / "04_forums_zenodo_lit_sweep.json"
    p.write_text(json.dumps(rep, indent=2))
    print(f"\nSaved {p} ({p.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
