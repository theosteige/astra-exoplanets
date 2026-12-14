#!/usr/bin/env python3
"""
Step 3: Community, Citizen Science, Zenodo, K2-OjOS full PDF, Planet Hunters C5/C18,
Zooniverse Talk (6 projects), OpenAlex, Crossref, DataCite, and GitHub issues audit
for all 7 targets + positive controls.

Strict compliance:
- Single-threaded, no bytecode (PYTHONDONTWRITEBYTECODE=1 python3 -B)
- Writes strictly inside ./bibres7 (including temp PDF inside ./bibres7/.tmp, deleted immediately)
- Strictly C16-blind (skips DPH0001l71, DPH0001ici, and all C16 threads/records/epochs)
- ZERO arxiv.org, ESA TAP, MAST, ExoFOP
"""
import io
import json
import os
import re
import subprocess
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from datetime import datetime, timezone

os.makedirs("bibres7/data", exist_ok=True)
os.makedirs("bibres7/.tmp", exist_ok=True)

BLOCKED_HOSTS = ("arxiv.org", "gea.esac.esa.int", "mast.stsci.edu", "exofop.ipac.caltech.edu")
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
    if any(b in low for b in BLOCKED_HOSTS):
        return 0, b"BLOCKED by policy", False
    hdrs = {"User-Agent": "bibres7-audit/1.0 (c16-blind; metadata-only)"}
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
        return e.code, e.read(400), False
    except Exception as e:
        return 0, str(e).encode("utf-8"), False


def fetch_json(url, data=None, headers=None, timeout=22):
    st, raw, _ = fetch_url(url, data=data, headers=headers, timeout=timeout)
    txt = raw.decode("utf-8", errors="replace") if isinstance(raw, bytes) else str(raw)
    if st == 200:
        try:
            return st, json.loads(txt)
        except Exception as e:
            return st, {"parse_error": str(e), "preview": txt[:200]}
    return st, {"error": txt[:200]}


def load_targets_with_aliases():
    d1 = json.load(open("bibres7/data/01_ident_ephem_simbad_bibk3.json"))
    targets = []
    for key, info in d1["targets"].items():
        s = info["sample"]
        tm = s["tm_name"].replace("2MASS ", "").lstrip("J")
        aliases = []
        ti = info.get("simbad", {}).get("target_idents", {})
        if ti.get("ok"):
            for r in ti["rows"]:
                a = re.sub(r"\s+", " ", r["id"]).strip()
                if a and a not in aliases:
                    aliases.append(a)
        # Keep distinctive aliases (exclude generic/redundant prefixes)
        distinctive = []
        for a in aliases:
            if any(a.startswith(p) for p in ("LP ", "NLTT ", "LSPM ", "PM ", "Cl* NGC 2632", "UCAC")):
                distinctive.append(a)
                if "JS 525" in a and "JS 525" not in distinctive:
                    distinctive.extend(["JS 525", "JS525"])
                if "HSHJ 447" in a and "HSHJ 447" not in distinctive:
                    distinctive.append("HSHJ 447")
        if s["epic"] == "211642289" and "PM I08400+1507" not in distinctive:
            distinctive.append("PM I08400+1507")
        targets.append({
            "key": key,
            "epic": s["epic"],
            "tic": s["tid"],
            "gaia": s["gaia"],
            "twomass": tm,
            "distinctive_aliases": sorted(set(distinctive)),
        })
    return targets


def scan_text(text, targets):
    hits = {}
    for t in targets:
        pats = [t["epic"], t["tic"], t["gaia"], t["twomass"]] + [
            a for a in t["distinctive_aliases"] if len(a) >= 6 and not a.startswith("UCAC")
        ]
        found = []
        for p in pats:
            rx = re.compile(r"(?<![A-Za-z0-9])" + re.escape(p) + r"(?![A-Za-z0-9])", re.IGNORECASE)
            for m in rx.finditer(text):
                s = max(0, m.start() - 150)
                e = min(len(text), m.end() + 180)
                snip = re.sub(r"<[^>]+>", " ", text[s:e])
                snip = re.sub(r"\s+", " ", snip).strip()
                found.append({"match": p, "snippet": scrub_c16_text(snip)})
                if len(found) >= 12:
                    break
        if found:
            hits[t["key"]] = found[:12]
    return hits


def audit_k2ojos_pdf(targets):
    pdf_url = "https://digibuo.uniovi.es/dspace/bitstream/handle/10651/63043/MNRAS-published.pdf?sequence=1&isAllowed=y"
    tmp_pdf = "bibres7/.tmp/k2ojos_temp.pdf"
    try:
        dl = subprocess.run(["curl", "-sL", "--max-time", "45", "-o", tmp_pdf, pdf_url], capture_output=True, text=True)
        sz = os.path.getsize(tmp_pdf) if os.path.exists(tmp_pdf) else 0
        if dl.returncode != 0 or sz < 50000:
            return {"ok": False, "stage": "download", "rc": dl.returncode, "bytes": sz}
        text = ""
        method = None
        for cmd in (["pdftotext", tmp_pdf, "-"], ["gs", "-q", "-dNOPAUSE", "-dBATCH", "-sDEVICE=txtwrite", "-sOutputFile=-", tmp_pdf]):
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
let url = URL(fileURLWithPath: "{os.path.abspath(tmp_pdf)}")
if let doc = PDFDocument(url: url) {{
    for i in 0..<doc.pageCount {{
        if let s = doc.page(at: i)?.string {{ print(s) }}
    }}
}}
'''
            p = subprocess.run(["swift", "-e", swift_code], capture_output=True, text=True, timeout=40)
            if p.returncode == 0 and len(p.stdout) > 5000:
                text = p.stdout
                method = "macos_pdfkit_swift"
        if not text:
            return {"ok": False, "stage": "extract", "bytes": sz}
        epics = sorted(set(re.findall(r"\b21\d{7}\b", text)))
        hits = scan_text(text, targets)
        return {
            "ok": True,
            "source_url": pdf_url,
            "pdf_bytes": sz,
            "extract_method": method,
            "text_chars": len(text),
            "positive_control_unique_epic_21x_count": len(epics),
            "positive_control_sample_epics": epics[:10],
            "target_hits": hits,
        }
    finally:
        if os.path.exists(tmp_pdf):
            os.remove(tmp_pdf)


def audit_planethunters_c5_c18(targets):
    res = {"threads_scanned": {}, "skipped_c16_threads": [], "positive_control_epics_found": {}}
    disc_map = {}

    def parse_board(html_txt):
        for m in re.finditer(r'href="(/boards/BPH[0-9a-zA-Z]+/discussions/(DPH[0-9a-zA-Z]+))"[^>]*>([^<]+)<', html_txt):
            disc_map[m.group(2)] = {"path": m.group(1), "title": m.group(3).strip()}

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

    target_epics_re = "|".join(t["epic"] for t in targets)
    selected = {}
    for did, info in disc_map.items():
        title = info["title"]
        if did in BANNED_PH_THREADS or C16_TEXT_RE.search(title):
            res["skipped_c16_threads"].append(did)
            continue
        if re.search(rf"\bC5\b|\bC18\b|Campaign\s*5|Campaign\s*18|single|overlap|K2\s*Finds|Praesepe|M44|{target_epics_re}", title, re.I):
            selected[did] = info

    for did, info in sorted(selected.items())[:22]:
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
            for pg in range(2, 12):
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
        epics_in_thread = sorted(set(re.findall(r"\b21\d{7}\b", combined)))
        if did in ("DPH00019on", "DPH0001l84"):
            res["positive_control_epics_found"][did] = {
                "title": real_title,
                "pages": len(pages),
                "n_unique_epic_21x": len(epics_in_thread),
                "sample_epics": epics_in_thread[:8],
            }
        thits = scan_text(combined, targets)
        res["threads_scanned"][did] = {
            "title": real_title,
            "pages_scanned": len(pages),
            "n_unique_epics": len(epics_in_thread),
            "target_hits": thits,
        }
        time.sleep(0.15)
    return res


def audit_zooniverse_searches(targets):
    headers = {
        "Accept": "application/vnd.api+json; version=1",
        "Content-Type": "application/json",
    }
    projects = {
        "Exoplanet_Explorers": "3757",
        "Planet_Hunters_TESS": "7929",
        "Eclipsing_Binary_Patrol": "22939",
        "Planet_Patrol": "12894",
        "SuperWASP": "6767",
        "NGTS": "11435",
    }
    out = {"positive_control": {}, "targets": {}}
    # Positive control: known C5 EPIC 211916756 in Exoplanet Explorers (3757)
    st_pc, d_pc = fetch_json(
        "https://talk.zooniverse.org/searches?section=project-3757&query=211916756&page_size=5",
        headers=headers,
        timeout=18,
    )
    out["positive_control"]["Exoplanet_Explorers_211916756"] = {
        "status": st_pc,
        "count": len(d_pc.get("searches", [])) if isinstance(d_pc, dict) else 0,
    }
    # Also check a known TIC on Planet Hunters TESS (7929)
    st_pc2, d_pc2 = fetch_json(
        "https://talk.zooniverse.org/searches?section=project-7929&query=175262756&page_size=5",
        headers=headers,
        timeout=18,
    )
    out["positive_control"]["PHT_TIC_175262756"] = {
        "status": st_pc2,
        "count": len(d_pc2.get("searches", [])) if isinstance(d_pc2, dict) else 0,
    }

    for t in targets:
        k = t["key"]
        out["targets"][k] = {}
        queries = [t["epic"], t["tic"], t["gaia"]] + [
            a for a in t["distinctive_aliases"] if a in ("LP 426-58", "NLTT 21017", "JS 525", "HSHJ 447")
        ]
        for pname, pid in projects.items():
            hits = []
            errs = []
            for q in queries:
                u = f"https://talk.zooniverse.org/searches?section=project-{pid}&query={urllib.parse.quote(q)}&page_size=10"
                st, data = fetch_json(u, headers=headers, timeout=18)
                if st == 200 and isinstance(data, dict):
                    for s in data.get("searches", []):
                        hits.append({
                            "query": q,
                            "type": s.get("type"),
                            "discussion_id": s.get("discussion_id"),
                            "title": scrub_c16_text(s.get("title") or ""),
                            "body": scrub_c16_text((s.get("body") or "")[:240]),
                        })
                else:
                    errs.append({"query": q, "status": st})
                time.sleep(0.12)
            out["targets"][k][pname] = {"count": len(hits), "hits": hits[:10], "errors": errs[:5]}
    return out


def audit_zenodo_biblio_github(targets):
    out = {
        "zenodo_ids": {},
        "zenodo_santoni_25024946": {},
        "phantom_live": {},
        "openalex": {},
        "crossref": {},
        "datacite": {},
        "github_issues": {},
        "positive_control_biblio_211916756": {},
    }

    # Positive control: OpenAlex + Crossref + Zenodo for EPIC 211916756 (K2-95)
    st_oa, d_oa = fetch_json('https://api.openalex.org/works?search="211916756"&per-page=5')
    st_cr, d_cr = fetch_json('https://api.crossref.org/works?query="211916756"&rows=5')
    st_zn, d_zn = fetch_json('https://zenodo.org/api/records?q="211916756"&size=5')
    out["positive_control_biblio_211916756"] = {
        "openalex_count": len(d_oa.get("results", [])) if st_oa == 200 and isinstance(d_oa, dict) else -1,
        "crossref_count": len(d_cr.get("message", {}).get("items", [])) if st_cr == 200 and isinstance(d_cr, dict) else -1,
        "zenodo_total": d_zn.get("hits", {}).get("total") if st_zn == 200 and isinstance(d_zn, dict) else -1,
    }

    # 1. Zenodo per-target ID/alias search
    for t in targets:
        k = t["key"]
        parts = [f'"{t["epic"]}"', f'"{t["tic"]}"', f'"{t["gaia"]}"', f'"{t["twomass"]}"']
        for a in t["distinctive_aliases"]:
            if a in ("LP 426-58", "NLTT 21017", "LSPM J0907+1445", "JS 525", "JS525", "HSHJ 447", "PM I08400+1507"):
                parts.append(f'"{a}"')
        q = " OR ".join(parts)
        st, d = fetch_json(f"https://zenodo.org/api/records?q={urllib.parse.quote(q)}&sort=mostrecent&size=20")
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
        time.sleep(0.25)

    # 2. Santoni 2026 record 25024946 live deep text check (in memory!)
    st_r, rec = fetch_json("https://zenodo.org/api/records/25024946")
    if st_r == 200 and isinstance(rec, dict):
        files_checked = []
        epics_pc = set()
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
                    epics_pc.update(re.findall(r"\b21\d{7}\b", txt))
                    files_checked.append({"file": key, "hits": scan_text(txt, targets)})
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
                            epics_pc.update(re.findall(r"\b21\d{7}\b", content))
                            h = scan_text(content, targets)
                            if h:
                                zhits[nm] = h
                    files_checked.append({"file": key, "zip_members_checked": nmem, "hits": zhits})
        out["zenodo_santoni_25024946"] = {
            "doi": rec.get("doi"),
            "positive_control_epics_count": len(epics_pc),
            "positive_control_epics": sorted(epics_pc)[:12],
            "files_checked": files_checked,
        }

    # 3. PHANTOM live count check
    st_p, pdata = fetch_json("https://zenodo.org/api/records?q=%22PHANTOM%20Candidate%22&sort=mostrecent&size=10")
    if st_p == 200 and isinstance(pdata, dict):
        out["phantom_live"] = {
            "total": pdata.get("hits", {}).get("total"),
            "recent_titles": [h.get("metadata", {}).get("title") for h in pdata.get("hits", {}).get("hits", [])[:5]],
        }

    # 4. OpenAlex, Crossref, DataCite, GitHub issues
    gh_hdrs = {"Accept": "application/vnd.github+json"}
    for t in targets:
        k = t["key"]
        queries = [t["epic"], f"TIC {t['tic']}", t["gaia"], t["twomass"]]
        for a in t["distinctive_aliases"]:
            if a in ("LP 426-58", "NLTT 21017", "JS 525", "HSHJ 447", "PM I08400+1507"):
                queries.append(a)

        oa_hits = []
        for q in queries:
            st, d = fetch_json(f"https://api.openalex.org/works?search={urllib.parse.quote(f'\"{q}\"')}&per-page=10")
            if st == 200 and isinstance(d, dict):
                for w in d.get("results", []):
                    title = w.get("title") or ""
                    if is_c16_title("", title):
                        continue
                    oa_hits.append({"query": q, "year": w.get("publication_year"), "doi": w.get("doi"), "title": title})
            time.sleep(0.12)
        out["openalex"][k] = oa_hits

        cr_hits = []
        for q in (t["epic"], f"TIC {t['tic']}", t["twomass"]):
            st, d = fetch_json(f"https://api.crossref.org/works?query={urllib.parse.quote(f'\"{q}\"')}&rows=8")
            if st == 200 and isinstance(d, dict):
                for item in d.get("message", {}).get("items", []):
                    title = (item.get("title") or [""])[0]
                    if is_c16_title("", title):
                        continue
                    blob = json.dumps(item)
                    if q in blob or any(w in title.lower() for w in ("k2", "praesepe", "planet", "transit", "epic", "m44", "cluster", "dwarf", "rotation", "flare", "binary")):
                        cr_hits.append({"query": q, "doi": item.get("DOI"), "title": title})
            time.sleep(0.12)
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

        gh = {}
        for term in (t["epic"], t["tic"]):
            st, d = fetch_json(f"https://api.github.com/search/issues?q={urllib.parse.quote(term)}&per-page=5", headers=gh_hdrs)
            items = []
            if st == 200 and isinstance(d, dict):
                for it in d.get("items", []):
                    items.append({"repo_url": it.get("html_url"), "title": scrub_c16_text(it.get("title") or "")})
            gh[term] = {"status": st, "total_count": d.get("total_count") if isinstance(d, dict) else None, "items": items}
            time.sleep(0.35)
        out["github_issues"][k] = gh

    return out


def main():
    targets = load_targets_with_aliases()
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "C16-blind, metadata-only, no arxiv.org/ESA TAP/MAST/ExoFOP, single-threaded, writes inside ./bibres7 only",
        "targets_scanned": targets,
    }

    print("[Step 3.1] Full published K2-OjOS (Castro-Gonzalez+2022) PDF scan...", flush=True)
    out["k2_ojos_full_pdf"] = audit_k2ojos_pdf(targets)
    print(f"  K2-OjOS: ok={out['k2_ojos_full_pdf'].get('ok')} pc_epics={out['k2_ojos_full_pdf'].get('positive_control_unique_epic_21x_count')} hits={out['k2_ojos_full_pdf'].get('target_hits')}", flush=True)

    print("\n[Step 3.2] Planet Hunters Talk C5 & C18 (strictly C16-blind)...", flush=True)
    out["planethunters_c5_c18"] = audit_planethunters_c5_c18(targets)
    print(f"  PH scanned={len(out['planethunters_c5_c18']['threads_scanned'])} skipped_c16={out['planethunters_c5_c18']['skipped_c16_threads']}", flush=True)
    print(f"  PH positive control: {out['planethunters_c5_c18']['positive_control_epics_found']}", flush=True)
    for did, info in out["planethunters_c5_c18"]["threads_scanned"].items():
        if info.get("target_hits"):
            print(f"  PH HIT {did} ({info['title']}): {info['target_hits']}", flush=True)

    print("\n[Step 3.3] Zooniverse Talk /searches (6 projects)...", flush=True)
    out["zooniverse_searches"] = audit_zooniverse_searches(targets)
    print("  Zooniverse positive control:", out["zooniverse_searches"]["positive_control"], flush=True)
    for k, pm in out["zooniverse_searches"]["targets"].items():
        tot = sum(v["count"] for v in pm.values())
        errs = sum(len(v["errors"]) for v in pm.values())
        print(f"  Zooniverse {k}: hits={tot}, errs={errs}", flush=True)
        if tot:
            print("   ", {p: v["hits"] for p, v in pm.items() if v["count"] > 0}, flush=True)

    print("\n[Step 3.4] Zenodo, Santoni 2026, PHANTOM, OpenAlex, Crossref, DataCite, GitHub...", flush=True)
    out["zenodo_biblio_github"] = audit_zenodo_biblio_github(targets)
    print("  Biblio positive control (211916756):", out["zenodo_biblio_github"]["positive_control_biblio_211916756"], flush=True)
    print("  Santoni 25024946:", {k: v for k, v in out["zenodo_biblio_github"]["zenodo_santoni_25024946"].items() if k != "files_checked"}, flush=True)
    for fc in out["zenodo_biblio_github"]["zenodo_santoni_25024946"].get("files_checked", []):
        if fc.get("hits"):
            print("  SANTONI HIT:", fc, flush=True)
    print("  PHANTOM live:", out["zenodo_biblio_github"]["phantom_live"].get("total"), flush=True)
    for t in targets:
        k = t["key"]
        zn = out["zenodo_biblio_github"]["zenodo_ids"].get(k, {})
        oa = out["zenodo_biblio_github"]["openalex"].get(k, [])
        cr = out["zenodo_biblio_github"]["crossref"].get(k, [])
        dc = out["zenodo_biblio_github"]["datacite"].get(k, [])
        gh = out["zenodo_biblio_github"]["github_issues"].get(k, {})
        print(f"  {k}: zenodo={len(zn.get('records',[]))} openalex={len(oa)} crossref={len(cr)} datacite={len(dc)} gh={ {x:y.get('total_count') for x,y in gh.items()} }", flush=True)

    out_path = "bibres7/data/03_citizensci_zenodo_k2ojos_bib.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path} ({os.path.getsize(out_path)} bytes)", flush=True)


if __name__ == "__main__":
    main()
