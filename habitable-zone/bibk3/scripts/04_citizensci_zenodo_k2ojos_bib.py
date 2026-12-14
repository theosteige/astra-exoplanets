#!/usr/bin/env python3
"""
Step 4:
1. Two-step SIMBAD TAP bibliography (C16-scrubbed) for T1-T4 using exact target OIDs.
2. Full published K2-OjOS (Castro-Gonzalez+2022, MNRAS 509, 1075) PDF text scan
   via digibuo.uniovi.es (temp file deleted immediately; NO arxiv.org; C16-scrubbed).
3. Planet Hunters Talk (STRICTLY C5 & C18 non-C16 threads only; skips DPH0001l71, DPH0001ici).
4. Zooniverse Talk API across 6 citizen-science projects for all 4 targets + aliases.
5. Live Zenodo (IDs, aliases, Santoni 2026 deep check, PHANTOM live count, recent K2 C5/C18).
6. OpenAlex, Crossref, and DataCite across all 4 targets + key aliases (C16-scrubbed).

Strict compliance: single-threaded, no bytecode, C16-blind, zero arxiv.org/MAST/ExoFOP,
zero time series/pixels/spectra/RV/epochs.
"""
import io
import json
import os
import re
import subprocess
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from datetime import datetime, timezone

os.makedirs("bibk3/data", exist_ok=True)

TARGETS = [
    {
        "key": "T1_211423671",
        "epic": "211423671",
        "tic": "337608147",
        "gaia": "602129783262924544",
        "twomass": "08405682+1159436",
        "aliases": ["LP 485-40", "LP  485-40", "NLTT 20029", "LSPM J0840+1159", "PM I08409+1159", "1237670965381234931"],
        "ephem_pats": ["35.588", "35.589", "35.59", "17.794", "17.79", "2311.02", "2346.61", "2382.20", "3449.87"],
    },
    {
        "key": "T2_211908826",
        "epic": "211908826",
        "tic": "175231884",
        "gaia": "659698219229186688",
        "twomass": "08385694+1851293",
        "aliases": ["JS 260", "JS260", "HSHJ 239", "NGC 2632 JS 260", "083856.91+185129.2"],
        "ephem_pats": ["49.268", "49.27", "24.634", "24.63", "2331.63", "2380.90", "3464.80"],
    },
    {
        "key": "T3_211934092",
        "epic": "211934092",
        "tic": "184914188",
        "gaia": "661068932271565696",
        "twomass": "08452663+1914127",
        "aliases": ["AD 3413", "AD3413", "1237667254530998558"],
        "ephem_pats": ["35.508", "35.51", "17.754", "2342.50", "2342.49", "2378.00", "3443.25", "1.033", "1.034", "2.067"],
    },
    {
        "key": "T4_211642289",
        "epic": "211642289",
        "tic": "21336595",
        "gaia": "657573550446835712",
        "twomass": "08400489+1507452",
        "aliases": ["PM I08400+1507", "1237667537998643547"],
        "ephem_pats": ["27.173", "27.17", "13.586", "13.59", "2319.64", "2346.81", "2373.99", "3433.73", "3460.90"],
    },
]

BANNED_PH_THREADS = {"DPH0001l71", "DPH0001ici"}
C16_BIBCODES = {"2018AJ....156...78Y"}
C16_TEXT_RE = re.compile(
    r"\b(?:C16|Campaign\s*16|GO16\d{3}|C5\s*[-–]\s*C16|C16\s*[-–]\s*C18)\b",
    re.IGNORECASE,
)
FORBIDDEN_EXT_RE = re.compile(
    r"\.(?:png|jpg|jpeg|gif|svg|pdf|mp4|webm|fits|fit|npy|npz|h5|hdf5|parquet|pkl|tar|gz|woff2?)$",
    re.IGNORECASE,
)
FORBIDDEN_NAME_RE = re.compile(
    r"(?:lightcurve|light_curve|_lc\b|/lc/|flux|pixel|tpf|ffi|spec|rv_|rvs|epoch|c16|campaign16)",
    re.IGNORECASE,
)


def scrub_c16_text(s):
    if not s:
        return s
    out_lines = []
    for line in str(s).splitlines():
        if C16_TEXT_RE.search(line):
            out_lines.append("[C16-REDACTED]")
            continue
        if re.search(r"\b3(?:2[6-9]\d|3[0-4]\d)\.\d+", line):
            out_lines.append("[C16-EPOCH-REDACTED]")
            continue
        out_lines.append(line)
    return "\n".join(out_lines)


def is_c16_title(bibcode, title):
    if bibcode and bibcode.strip() in C16_BIBCODES:
        return True
    t = title or ""
    if C16_TEXT_RE.search(t) and not re.search(r"\bC5\b|\bC18\b|Campaign\s*5|Campaign\s*18", t, re.I):
        return True
    return False


def fetch_url(url, data=None, headers=None, max_bytes=3_500_000, timeout=22):
    low = url.lower()
    if any(b in low for b in ("arxiv.org", "mast.stsci.edu", "exofop.ipac.caltech.edu")):
        return 0, b"BLOCKED by policy", False
    hdrs = {"User-Agent": "bibk3-priority-audit/1.0 (metadata-only; c16-blind)"}
    if headers:
        hdrs.update(headers)
    if data is not None:
        req = urllib.request.Request(url, data=urllib.parse.urlencode(data).encode("utf-8"), headers=hdrs)
    else:
        req = urllib.request.Request(url, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            raw = r.read(max_bytes + 1)
            return r.status, raw[:max_bytes], len(raw) > max_bytes
    except urllib.error.HTTPError as e:
        return e.code, e.read()[:400], False
    except Exception as e:
        return 0, str(e).encode("utf-8"), False


def fetch_json(url, data=None, headers=None, timeout=22):
    st, raw, _ = fetch_url(url, data=data, headers=headers, timeout=timeout)
    txt = raw.decode("utf-8", errors="replace") if isinstance(raw, bytes) else str(raw)
    if st == 200:
        try:
            return st, json.loads(txt)
        except Exception as e:
            return st, {"parse_error": str(e), "preview": txt[:250]}
    return st, {"error": txt[:250]}


def build_target_regexes():
    # Load any extra aliases from Step 1 SIMBAD if available
    extra = {}
    if os.path.exists("bibk3/data/01_ident_ephem_simbad_local.json"):
        d1 = json.load(open("bibk3/data/01_ident_ephem_simbad_local.json"))
        for k, v in d1.get("targets", {}).items():
            ti = v.get("simbad", {}).get("target_idents", {})
            if ti.get("ok"):
                extra[k] = [r["id"] for r in ti["rows"]]
    id_terms_by_t = {}
    for t in TARGETS:
        terms = [t["epic"], t["tic"], t["gaia"], t["twomass"]] + list(t["aliases"])
        for x in extra.get(t["key"], []):
            xs = re.sub(r"\s+", " ", x).strip()
            if len(xs) >= 6 and xs not in terms:
                terms.append(xs)
        id_terms_by_t[t["key"]] = terms
    return id_terms_by_t


def scan_text_for_targets(text, id_terms_by_t):
    hits = {}
    for t in TARGETS:
        k = t["key"]
        # Use strict IDs (EPIC, TIC, Gaia, 2MASS) + distinctive aliases (LP 485-40, NLTT 20029, JS 260, HSHJ 239)
        core_pats = [t["epic"], t["tic"], t["gaia"], t["twomass"]] + [
            a for a in t["aliases"] if len(a) >= 6 and not a.startswith("12376")
        ]
        found = []
        for p in core_pats:
            # For shorter alias like "JS 260" require word boundaries
            pat_re = re.compile(r"(?<![A-Za-z0-9])" + re.escape(p) + r"(?![A-Za-z0-9])", re.IGNORECASE)
            for m in pat_re.finditer(text):
                s = max(0, m.start() - 160)
                e = min(len(text), m.end() + 180)
                snip = re.sub(r"<[^>]+>", " ", text[s:e])
                snip = re.sub(r"\s+", " ", snip).strip()
                found.append({"match": p, "snippet": scrub_c16_text(snip)})
                if len(found) >= 15:
                    break
        if found:
            hits[k] = found[:15]
    return hits


def audit_simbad_bib_twostep():
    out = {}
    if not os.path.exists("bibk3/data/01_ident_ephem_simbad_local.json"):
        return {"error": "Step 1 JSON missing"}
    d1 = json.load(open("bibk3/data/01_ident_ephem_simbad_local.json"))
    ep = "https://simbad.harvard.edu/simbad/sim-tap/sync"
    for t in TARGETS:
        k = t["key"]
        oids = d1["targets"][k]["simbad"].get("target_oids", [])
        if not oids:
            out[k] = {"oids": [], "n_refs": 0, "refs": []}
            continue
        oid_list = ",".join(str(x) for x in oids)
        st, d_hr = fetch_json(
            ep,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": f"SELECT oidref, oidbibref FROM has_ref WHERE oidref IN ({oid_list})"},
        )
        if st != 200 or "data" not in d_hr:
            out[k] = {"oids": oids, "error": d_hr}
            continue
        oidbibs = sorted({str(row[1]) for row in d_hr["data"] if row[1] is not None})
        if not oidbibs:
            out[k] = {"oids": oids, "n_refs": 0, "refs": []}
            continue
        st2, d_ref = fetch_json(
            ep,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": f"SELECT oidbib, bibcode, title FROM ref WHERE oidbib IN ({','.join(oidbibs)}) ORDER BY bibcode DESC"},
        )
        if st2 != 200 or "data" not in d_ref:
            out[k] = {"oids": oids, "n_oidbibs": len(oidbibs), "error": d_ref}
            continue
        cols = [c["name"] for c in d_ref.get("metadata", [])]
        refs = []
        for row in d_ref["data"]:
            r = dict(zip(cols, row))
            if is_c16_title(r.get("bibcode"), r.get("title")):
                continue
            refs.append(r)
        out[k] = {"oids": oids, "n_refs": len(refs), "refs": refs}
    return out


def audit_k2ojos_full_pdf(id_terms_by_t):
    pdf_url = "https://digibuo.uniovi.es/dspace/bitstream/handle/10651/63043/MNRAS-published.pdf?sequence=1&isAllowed=y"
    with tempfile.NamedTemporaryFile(suffix=".pdf", delete=True) as tf:
        dl = subprocess.run(["curl", "-sL", "--max-time", "45", "-o", tf.name, pdf_url], capture_output=True, text=True)
        sz = os.path.getsize(tf.name)
        if dl.returncode != 0 or sz < 50000:
            return {"ok": False, "stage": "download", "rc": dl.returncode, "bytes": sz}
        text = ""
        method = None
        for cmd in (["pdftotext", tf.name, "-"], ["gs", "-q", "-dNOPAUSE", "-dBATCH", "-sDEVICE=txtwrite", "-sOutputFile=-", tf.name]):
            try:
                p = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
                if p.returncode == 0 and len(p.stdout) > 5000:
                    text = p.stdout
                    method = cmd[0]
                    break
            except Exception:
                continue
        if not text:
            swift_code = f'''
import Foundation
import PDFKit
let url = URL(fileURLWithPath: "{tf.name}")
if let doc = PDFDocument(url: url) {{
    for i in 0..<doc.pageCount {{
        if let s = doc.page(at: i)?.string {{ print(s) }}
    }}
}}
'''
            p = subprocess.run(["swift", "-e", swift_code], capture_output=True, text=True, timeout=35)
            if p.returncode == 0 and len(p.stdout) > 5000:
                text = p.stdout
                method = "macos_pdfkit_swift"
        if not text:
            return {"ok": False, "stage": "extract", "bytes": sz}

    epics = sorted(set(re.findall(r"\b21\d{7}\b", text)))
    hits = scan_text_for_targets(text, id_terms_by_t)
    return {
        "ok": True,
        "source_url": pdf_url,
        "pdf_bytes": sz,
        "extract_method": method,
        "text_chars": len(text),
        "unique_epic_21x_count": len(epics),
        "sample_epics_positive_control": epics[:12],
        "target_hits": hits,
    }


def audit_planethunters_c5_c18(id_terms_by_t):
    res = {"threads_scanned": {}, "skipped_c16_threads": []}
    disc_map = {}

    def parse_board(html_txt):
        for m in re.finditer(r'href="(/boards/BPH[0-9a-zA-Z]+/discussions/(DPH[0-9a-zA-Z]+))"[^>]*>([^<]+)<', html_txt):
            path, did, title = m.group(1), m.group(2), m.group(3).strip()
            disc_map[did] = {"path": path, "title": title}

    for url in (
        "https://talk.planethunters.org/boards/BPH0000007/",
        "https://talk.planethunters.org/boards/BPH0000007/1/",
        "https://talk.planethunters.org/boards/BPH0000007/2/",
        "https://talk.planethunters.org/boards/BPH0000007/3/",
    ):
        st, raw, _ = fetch_url(url, max_bytes=1_500_000)
        if st == 200:
            parse_board(raw.decode("utf-8", errors="replace"))
        time.sleep(0.15)

    for did, title in (
        ("DPH00019on", "C5 K2 Finds"),
        ("DPH0001l84", "C18 K2 Finds"),
        ("DPH0001ien", "C17 - C18 overlap"),
    ):
        if did not in disc_map:
            disc_map[did] = {"path": f"/boards/BPH0000007/discussions/{did}", "title": title}

    selected = {}
    for did, info in disc_map.items():
        title = info["title"]
        if did in BANNED_PH_THREADS or C16_TEXT_RE.search(title):
            res["skipped_c16_threads"].append(did)
            continue
        if re.search(r"\bC5\b|\bC18\b|Campaign\s*5|Campaign\s*18|single|overlap|K2\s*Finds|Praesepe|M44|211423671|211908826|211934092|211642289", title, re.I):
            selected[did] = info

    for did, info in sorted(selected.items())[:20]:
        base_url = f"https://talk.planethunters.org{info['path']}/"
        st, raw, _ = fetch_url(base_url, max_bytes=3_500_000)
        if st != 200:
            res["threads_scanned"][did] = {"title": info["title"], "status": st}
            continue
        html = raw.decode("utf-8", errors="replace")
        tm = re.search(r"<title>([^<]+)</title>", html)
        real_title = tm.group(1).strip() if tm else info["title"]
        if C16_TEXT_RE.search(real_title):
            res["skipped_c16_threads"].append(did)
            continue
        pages = [(base_url, html)]
        if did in ("DPH00019on", "DPH0001l84"):
            for pg in range(2, 10):
                u2 = f"https://talk.planethunters.org{info['path']}/{pg}/"
                st2, raw2, _ = fetch_url(u2, max_bytes=3_500_000)
                if st2 != 200:
                    break
                h2 = raw2.decode("utf-8", errors="replace")
                if len(h2) < 2000 or h2 == html:
                    break
                pages.append((u2, h2))
                time.sleep(0.15)
        combined = "\n".join(h for _, h in pages)
        thits = scan_text_for_targets(combined, id_terms_by_t)
        res["threads_scanned"][did] = {
            "title": real_title,
            "pages_scanned": len(pages),
            "target_hits": thits,
        }
        time.sleep(0.15)
    return res


def audit_zooniverse_talk():
    projects = {
        "Exoplanet_Explorers": 3757,
        "Planet_Hunters_TESS": 7929,
        "Eclipsing_Binary_Patrol": 22939,
        "Planet_Patrol": 12894,
        "SuperWASP": 6767,
        "NGTS": 11435,
    }
    headers = {"Accept": "application/vnd.api+json; version=1"}
    out = {}
    for t in TARGETS:
        k = t["key"]
        out[k] = {}
        terms = [t["epic"], t["tic"], t["gaia"]]
        for proj, pid in projects.items():
            proj_hits = []
            for term in terms:
                u = f"https://talk.zooniverse.org/comments?section=project-{pid}&search={urllib.parse.quote(term)}&page_size=10"
                st, data = fetch_json(u, headers=headers, timeout=18)
                if st == 200 and isinstance(data, dict):
                    comments = data.get("comments", [])
                    for c in comments:
                        body = scrub_c16_text(c.get("body", ""))
                        proj_hits.append({
                            "term": term,
                            "discussion_id": c.get("discussion_id"),
                            "created_at": c.get("created_at"),
                            "body_snippet": body[:300],
                        })
                time.sleep(0.12)
            out[k][proj] = {"n_hits": len(proj_hits), "hits": proj_hits[:10]}
    return out


def audit_zenodo_and_biblio(id_terms_by_t):
    out = {"zenodo_ids": {}, "zenodo_santoni_25024946": {}, "phantom_live": {}, "openalex": {}, "crossref": {}, "datacite": {}}

    # 1. Zenodo IDs
    for t in TARGETS:
        k = t["key"]
        q = f'"{t["epic"]}" OR "{t["tic"]}" OR "{t["gaia"]}" OR "{t["twomass"]}"'
        if k == "T1_211423671":
            q += ' OR "LP 485-40" OR "NLTT 20029"'
        elif k == "T2_211908826":
            q += ' OR "JS 260" OR "JS260" OR "HSHJ 239"'
        elif k == "T3_211934092":
            q += ' OR "AD 3413" OR "AD3413"'
        u = f"https://zenodo.org/api/records?q={urllib.parse.quote(q)}&sort=mostrecent&size=20"
        st, d = fetch_json(u)
        if st == 200 and isinstance(d, dict):
            recs = []
            for h in d.get("hits", {}).get("hits", []):
                meta = h.get("metadata", {})
                title = meta.get("title", "")
                if is_c16_title("", title):
                    continue
                recs.append({
                    "id": h.get("id"),
                    "doi": h.get("doi"),
                    "pub_date": meta.get("publication_date"),
                    "title": title,
                    "creators": [c.get("name", "") for c in meta.get("creators", [])[:4]],
                })
            out["zenodo_ids"][k] = {"total": d.get("hits", {}).get("total"), "records": recs}
        else:
            out["zenodo_ids"][k] = {"status": st, "error": d}
        time.sleep(0.3)

    # 2. Santoni 2026 record 25024946 live check (safe CSV/MD/ZIP text only)
    st_r, rec = fetch_json("https://zenodo.org/api/records/25024946")
    if st_r == 200 and isinstance(rec, dict):
        files_checked = []
        for fobj in rec.get("files", []):
            key = fobj.get("key", "")
            sz = fobj.get("size", 0)
            link = fobj.get("links", {}).get("self")
            low = key.lower()
            if not link or FORBIDDEN_EXT_RE.search(low) or FORBIDDEN_NAME_RE.search(low) or sz > 4_000_000:
                continue
            if low.endswith((".md", ".txt", ".csv", ".tsv", ".json", ".py")):
                st_f, raw, _ = fetch_url(link, max_bytes=3_500_000)
                if st_f == 200:
                    txt = raw.decode("utf-8", errors="replace")
                    files_checked.append({"file": key, "hits": scan_text_for_targets(txt, id_terms_by_t)})
            elif low.endswith(".zip"):
                st_f, raw, trunc = fetch_url(link, max_bytes=4_100_000)
                if st_f == 200 and not trunc:
                    zhits = {}
                    nmem = 0
                    with zipfile.ZipFile(io.BytesIO(raw)) as zf:
                        for zi in zf.infolist():
                            nm = zi.filename
                            if zi.is_dir() or FORBIDDEN_EXT_RE.search(nm) or FORBIDDEN_NAME_RE.search(nm) or zi.file_size > 2_000_000:
                                continue
                            if not nm.lower().endswith((".md", ".txt", ".csv", ".tsv", ".json", ".py", ".tex", ".html")):
                                continue
                            nmem += 1
                            content = zf.read(nm).decode("utf-8", errors="replace")
                            h = scan_text_for_targets(content, id_terms_by_t)
                            if h:
                                zhits[nm] = h
                    files_checked.append({"file": key, "zip_members_checked": nmem, "hits": zhits})
        out["zenodo_santoni_25024946"] = {"doi": rec.get("doi"), "files_checked": files_checked}

    # 3. PHANTOM live count check
    st_p, pdata = fetch_json("https://zenodo.org/api/records?q=%22PHANTOM%20Candidate%22&sort=mostrecent&size=10")
    if st_p == 200 and isinstance(pdata, dict):
        out["phantom_live"] = {
            "total": pdata.get("hits", {}).get("total"),
            "recent_titles": [h.get("metadata", {}).get("title") for h in pdata.get("hits", {}).get("hits", [])],
        }

    # 4. OpenAlex, Crossref, DataCite for each target
    for t in TARGETS:
        k = t["key"]
        queries = [t["epic"], f"TIC {t['tic']}", t["gaia"], t["twomass"]]
        if k == "T1_211423671":
            queries.append("LP 485-40")
        elif k == "T2_211908826":
            queries.extend(["NGC 2632 JS 260", "HSHJ 239"])
        elif k == "T3_211934092":
            queries.append("AD 3413")

        oa_hits = []
        for q in queries:
            st, d = fetch_json(f"https://api.openalex.org/works?search={urllib.parse.quote(f'\"{q}\"')}&per-page=10")
            if st == 200 and isinstance(d, dict):
                for w in d.get("results", []):
                    title = w.get("title") or ""
                    if is_c16_title("", title):
                        continue
                    oa_hits.append({
                        "query": q,
                        "year": w.get("publication_year"),
                        "doi": w.get("doi"),
                        "title": title,
                    })
            time.sleep(0.15)
        out["openalex"][k] = oa_hits

        cr_hits = []
        for q in (t["epic"], f"TIC {t['tic']}", t["twomass"]):
            st, d = fetch_json(f"https://api.crossref.org/works?query={urllib.parse.quote(f'\"{q}\"')}&rows=8")
            if st == 200 and isinstance(d, dict):
                for item in d.get("message", {}).get("items", []):
                    title = (item.get("title") or [""])[0]
                    if is_c16_title("", title):
                        continue
                    # Keep only astronomy / target-relevant items
                    blob = json.dumps(item)
                    if q in blob or any(w in title.lower() for w in ("k2", "praesepe", "planet", "transit", "epic", "m44", "cluster", "dwarf", "rotation", "flare", "binary")):
                        cr_hits.append({"query": q, "doi": item.get("DOI"), "title": title})
            time.sleep(0.15)
        out["crossref"][k] = cr_hits

        dc_q = f'"{t["epic"]}" OR "{t["tic"]}" OR "{t["gaia"]}" OR "{t["twomass"]}"'
        st, d = fetch_json(f"https://api.datacite.org/dois?query={urllib.parse.quote(dc_q)}&page[size]=15")
        dc_hits = []
        if st == 200 and isinstance(d, dict):
            for item in d.get("data", []):
                attrs = item.get("attributes", {})
                titles = [x.get("title", "") for x in attrs.get("titles", [])]
                t0 = titles[0] if titles else ""
                if is_c16_title("", t0):
                    continue
                dc_hits.append({"doi": item.get("id"), "year": attrs.get("publicationYear"), "title": t0})
        out["datacite"][k] = dc_hits
        time.sleep(0.15)

    return out


def main():
    id_terms_by_t = build_target_regexes()
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "C16-blind, metadata-only, no arxiv.org/MAST/ExoFOP, single-threaded",
    }

    print("[Step 4.1] Two-step SIMBAD TAP bibliography (C16-scrubbed)...", flush=True)
    out["simbad_bib"] = audit_simbad_bib_twostep()
    for k, v in out["simbad_bib"].items():
        print(f"  SIMBAD {k}: {v.get('n_refs', v.get('error'))} non-C16 refs", flush=True)
        for r in v.get("refs", [])[:12]:
            print(f"    {r['bibcode']} | {(r['title'] or '')[:95]}", flush=True)

    print("\n[Step 4.2] Full published K2-OjOS (Castro-Gonzalez+2022) PDF scan...", flush=True)
    out["k2_ojos_full_pdf"] = audit_k2ojos_full_pdf(id_terms_by_t)
    print(f"  K2-OjOS: ok={out['k2_ojos_full_pdf'].get('ok')} epics={out['k2_ojos_full_pdf'].get('unique_epic_21x_count')} hits={out['k2_ojos_full_pdf'].get('target_hits')}", flush=True)

    print("\n[Step 4.3] Planet Hunters Talk C5 & C18 (strictly C16-blind)...", flush=True)
    out["planethunters_c5_c18"] = audit_planethunters_c5_c18(id_terms_by_t)
    print(f"  PH scanned={len(out['planethunters_c5_c18']['threads_scanned'])} skipped_c16={out['planethunters_c5_c18']['skipped_c16_threads']}", flush=True)
    for did, info in out["planethunters_c5_c18"]["threads_scanned"].items():
        if info.get("target_hits"):
            print(f"  PH HIT {did} ({info['title']}): {info['target_hits']}", flush=True)

    print("\n[Step 4.4] Zooniverse Talk API (6 projects)...", flush=True)
    out["zooniverse_talk"] = audit_zooniverse_talk()
    for k, pm in out["zooniverse_talk"].items():
        tot = sum(v["n_hits"] for v in pm.values())
        print(f"  Zooniverse {k}: total_hits={tot}", flush=True)
        if tot:
            print("   ", {p: v["hits"] for p, v in pm.items() if v["n_hits"] > 0}, flush=True)

    print("\n[Step 4.5] Zenodo, Santoni 2026, PHANTOM, OpenAlex, Crossref, DataCite...", flush=True)
    out["zenodo_and_biblio"] = audit_zenodo_and_biblio(id_terms_by_t)
    print("  Zenodo IDs:", {k: len(v.get("records", [])) for k, v in out["zenodo_and_biblio"]["zenodo_ids"].items()}, flush=True)
    print("  Santoni 25024946:", out["zenodo_and_biblio"]["zenodo_santoni_25024946"], flush=True)
    print("  PHANTOM live total:", out["zenodo_and_biblio"]["phantom_live"].get("total"), flush=True)
    for k in [t["key"] for t in TARGETS]:
        print(f"  OpenAlex {k}: {len(out['zenodo_and_biblio']['openalex'][k])} hits -> {[(x['year'], (x['title'] or '')[:70]) for x in out['zenodo_and_biblio']['openalex'][k][:5]]}", flush=True)
        print(f"  DataCite {k}: {len(out['zenodo_and_biblio']['datacite'][k])} hits", flush=True)

    out_path = "bibk3/data/04_citizensci_zenodo_k2ojos_bib.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
