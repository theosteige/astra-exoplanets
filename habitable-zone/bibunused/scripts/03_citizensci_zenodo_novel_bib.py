#!/usr/bin/env python3
"""
Step 3: Citizen Science, Published Literature (Crossref/DataCite/K2-OjOS), Zenodo,
and Novel Discovery Catalogs (H Company, Skydex, Exofinder, PHANTOM) audit for all 3 targets
+ positive controls.

Strict compliance:
- ZERO ESA TAP, ExoFOP, MAST, arxiv.org, OpenAlex (cooldown)
- ZERO light curves, fluxes, images, pixels, RVs, individual epochs/timestamps,
  TESS/K2 coverage/timing tables, or later-campaign / C19 protected-interval data
- Redacts any timestamp-like numbers (BJD/BKJD/BTJD/HJD/MJD) or C19 strings in snippets
- Single-threaded, no bytecode (PYTHONDONTWRITEBYTECODE=1 python3 -B)
- Writes strictly under ./bibunused (temp PDF deleted immediately)
"""
import html as htmllib
import json
import os
import re
import subprocess
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bibunused/data", exist_ok=True)
os.makedirs("bibunused/.tmp", exist_ok=True)

BLOCKED_HOSTS = (
    "arxiv.org",
    "gea.esac.esa.int",
    "mast.stsci.edu",
    "exofop.ipac.caltech.edu",
    "openalex.org",
)

PROTECTED_RE = re.compile(r"\b(?:C19|Campaign\s*19|GO19\d{3})\b", re.IGNORECASE)
EPOCH_NUM_RE = re.compile(
    r"\b(?:24[56]\d{4}\.\d+|5[5-9]\d{3}\.\d+|60\d{3}\.\d+|[123]\d{3}\.\d{3,})\b"
)


def scrub_text(s):
    if not s:
        return s
    out = []
    for ln in str(s).splitlines():
        if PROTECTED_RE.search(ln):
            out.append("[PROTECTED-C19-REDACTED]")
            continue
        ln2 = EPOCH_NUM_RE.sub("[TIMESTAMP-REDACTED]", ln)
        out.append(ln2)
    return "\n".join(out)


def fetch_url(url, headers=None, max_bytes=3_000_000, timeout=22):
    low = url.lower()
    if any(b in low for b in BLOCKED_HOSTS):
        return 0, b"BLOCKED by policy", False
    hdrs = {"User-Agent": "bibunused-audit/1.0 (static-metadata-only; no-epochs)"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            raw = r.read(max_bytes + 1)
            return r.status, raw[:max_bytes], len(raw) > max_bytes
    except urllib.error.HTTPError as e:
        return e.code, e.read(500), False
    except Exception as e:
        return 0, str(e).encode("utf-8"), False


def fetch_json(url, headers=None, timeout=22):
    st, raw, _ = fetch_url(url, headers=headers, timeout=timeout)
    txt = raw.decode("utf-8", errors="replace") if isinstance(raw, bytes) else str(raw)
    if st == 200:
        try:
            return st, json.loads(txt)
        except Exception as e:
            return st, {"parse_error": str(e), "preview": txt[:200]}
    return st, {"error": txt[:240]}


def load_targets():
    d0 = json.load(open("bibunused/data/00_targets_and_schemas.json"))
    d1 = json.load(open("bibunused/data/01_simbad_audit.json"))
    targets = []
    for key, tinfo in d0["targets"].items():
        spec = tinfo["spec"]
        sr = tinfo["sample_static"]
        tm = sr["tm_name"].replace("2MASS ", "").lstrip("J")
        aliases = []
        ti = d1["targets"][key].get("target_idents", {})
        if ti.get("ok"):
            for r in ti["rows"]:
                a = re.sub(r"\s+", " ", r["id"]).strip()
                if a and a not in aliases:
                    aliases.append(a)
        distinctive = []
        for a in aliases:
            if any(a.startswith(p) for p in ("LP ", "NLTT ", "SIPS ", "AP ", "LSPM ", "PM ", "UCAC", "TYC ", "HD ", "BD")):
                distinctive.append(a)
                # Also compact space variant (e.g. LP 762-78)
                a_one = re.sub(r"\s+", " ", a)
                if a_one not in distinctive:
                    distinctive.append(a_one)
        targets.append({
            "key": key,
            "epic": spec["epic"],
            "tic": spec["tic"],
            "gaia": spec["gaia"],
            "twomass": tm,
            "camp": spec["epic_campaign"],
            "period_d": spec["period_d"],
            "period_aliases_d": tinfo["period_aliases_d"],
            "distinctive_aliases": sorted(set(distinctive)),
        })
    return targets


def scan_text(text, targets):
    hits = {}
    for t in targets:
        pats = [t["epic"], t["tic"], t["gaia"], t["twomass"]] + [
            a for a in t["distinctive_aliases"] if len(a) >= 6
        ]
        found = []
        for p in pats:
            rx = re.compile(r"(?<![A-Za-z0-9])" + re.escape(p) + r"(?![A-Za-z0-9])", re.IGNORECASE)
            for m in rx.finditer(text):
                s = max(0, m.start() - 150)
                e = min(len(text), m.end() + 180)
                snip = re.sub(r"<[^>]+>", " ", text[s:e])
                snip = htmllib.unescape(re.sub(r"\s+", " ", snip)).strip()
                found.append({"match": p, "snippet": scrub_text(snip)})
                if len(found) >= 10:
                    break
        if found:
            hits[t["key"]] = found[:10]
    return hits


def audit_k2ojos_pdf(targets):
    pdf_url = "https://digibuo.uniovi.es/dspace/bitstream/handle/10651/63043/MNRAS-published.pdf?sequence=1&isAllowed=y"
    tmp_pdf = "bibunused/.tmp/k2ojos_temp.pdf"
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
        epics = sorted(set(re.findall(r"\b2\d{8}\b", text)))
        hits = scan_text(text, targets)
        return {
            "ok": True,
            "source_url": pdf_url,
            "pdf_bytes": sz,
            "extract_method": method,
            "text_chars": len(text),
            "positive_control_unique_epics": len(epics),
            "positive_control_sample": epics[:10],
            "target_hits": hits,
        }
    finally:
        if os.path.exists(tmp_pdf):
            os.remove(tmp_pdf)


def audit_planethunters(targets):
    """Scan Planet Hunters Talk BPH0000007 strictly for C3, C7, C12 & general K2 threads (NEVER C19!)."""
    all_threads = {}
    for pg in range(1, 13):
        u = "https://talk.planethunters.org/boards/BPH0000007/" if pg == 1 else f"https://talk.planethunters.org/boards/BPH0000007/?page={pg}"
        st, raw, _ = fetch_url(u, max_bytes=1_500_000, timeout=20)
        if st != 200:
            break
        ht = raw.decode("utf-8", errors="replace")
        links = re.findall(r'href="(/boards/BPH0000007/discussions/(DPH[0-9a-zA-Z]+)/?)"[^>]*>([^<]+)<', ht)
        new_c = 0
        for path, did, title in links:
            if did not in all_threads:
                all_threads[did] = {"path": path.rstrip("/"), "title": htmllib.unescape(title).strip()}
                new_c += 1
        if new_c == 0 and pg > 1:
            break
        time.sleep(0.12)

    selected = {}
    skipped_protected = []
    epic_re = re.compile("|".join(t["epic"] for t in targets))

    for did, info in sorted(all_threads.items()):
        title = info["title"]
        if PROTECTED_RE.search(title) or re.search(r"overlap|C1[3-9]|Campaign\s*1[3-9]", title, re.I):
            skipped_protected.append({"did": did, "title": scrub_text(title)})
            continue
        is_target_camp = bool(re.search(r"\bC3\b|\bC7\b|\bC12\b|Campaign\s*(?:3|7|12)\b", title, re.I))
        is_other_camp = bool(re.search(r"\bC(?:0|1|2|4|5|6|8|9|10|11)\b|Campaign\s*(?:0|1|2|4|5|6|8|9|10|11)\b", title, re.I))
        is_general = (not is_other_camp) and bool(re.search(r"K2|single|transit|binary|EB|planet|candidate|find|EPIC", title, re.I))
        if is_target_camp or is_general or epic_re.search(title):
            selected[did] = info

    scanned = {}
    pc_counts = {"C3_205x": set(), "C7_213x": set(), "C12_245x": set()}
    for did, info in sorted(selected.items())[:24]:
        base_url = f"https://talk.planethunters.org{info['path']}/"
        st, raw, _ = fetch_url(base_url, max_bytes=3_000_000, timeout=22)
        if st != 200:
            scanned[did] = {"title": info["title"], "status": st}
            continue
        ht = raw.decode("utf-8", errors="replace")
        tm = re.search(r"<title>([^<]+)</title>", ht)
        real_title = htmllib.unescape(tm.group(1)).strip() if tm else info["title"]
        if PROTECTED_RE.search(real_title):
            skipped_protected.append({"did": did, "title": "[PROTECTED-SKIPPED]"})
            continue
        pages = [ht]
        seen_h = {hash(ht[:3000] + ht[-3000:])}
        max_pg = 1
        for m in re.finditer(r'(?:\?page=|/discussions/' + re.escape(did) + r'/)(\d+)', ht):
            try:
                max_pg = max(max_pg, int(m.group(1)))
            except Exception:
                pass
        max_pg = min(max_pg, 18)
        for pg in range(2, max_pg + 1):
            got = None
            for cand in (f"{base_url}?page={pg}", f"{base_url}{pg}/"):
                st2, raw2, _ = fetch_url(cand, max_bytes=3_000_000, timeout=20)
                if st2 == 200 and len(raw2) > 3000:
                    h2 = raw2.decode("utf-8", errors="replace")
                    hv = hash(h2[:3000] + h2[-3000:])
                    if hv not in seen_h:
                        seen_h.add(hv)
                        got = h2
                        break
                time.sleep(0.08)
            if not got:
                break
            pages.append(got)
        comb = "\n".join(pages)
        pc_counts["C3_205x"].update(re.findall(r"\b205\d{6}\b", comb))
        pc_counts["C7_213x"].update(re.findall(r"\b213\d{6}\b", comb))
        pc_counts["C12_245x"].update(re.findall(r"\b245\d{6}\b", comb))
        thits = scan_text(comb, targets)
        scanned[did] = {
            "title": scrub_text(real_title),
            "pages_scanned": len(pages),
            "target_hits": thits,
        }
        if thits:
            print(f"  *** PH TALK HIT in {did} ({real_title}): {list(thits.keys())}", flush=True)
        time.sleep(0.1)

    return {
        "total_board_threads": len(all_threads),
        "n_selected_scanned": len(scanned),
        "n_skipped_protected": len(skipped_protected),
        "positive_control_epic_counts": {k: len(v) for k, v in pc_counts.items()},
        "positive_control_samples": {k: sorted(v)[:6] for k, v in pc_counts.items()},
        "threads_scanned": scanned,
    }


def audit_zooniverse(targets):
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
    # Positive control: K2-138 (EPIC 245950175) on Exoplanet Explorers (3757)
    st_pc, d_pc = fetch_json("https://talk.zooniverse.org/searches?section=project-3757&query=245950175&page_size=5", headers=headers)
    out["positive_control"]["Exoplanet_Explorers_K2_138_245950175"] = {
        "status": st_pc,
        "count": len(d_pc.get("searches", [])) if isinstance(d_pc, dict) else 0,
    }
    st_pc2, d_pc2 = fetch_json("https://talk.zooniverse.org/searches?section=project-7929&query=175262756&page_size=5", headers=headers)
    out["positive_control"]["PHT_TIC_175262756"] = {
        "status": st_pc2,
        "count": len(d_pc2.get("searches", [])) if isinstance(d_pc2, dict) else 0,
    }

    for t in targets:
        k = t["key"]
        out["targets"][k] = {}
        queries = [t["epic"], t["tic"], t["gaia"]] + [a for a in t["distinctive_aliases"] if len(a) >= 7][:3]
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
                            "title": scrub_text(s.get("title") or ""),
                            "body": scrub_text((s.get("body") or "")[:240]),
                        })
                else:
                    errs.append({"query": q, "status": st})
                time.sleep(0.10)
            if pname in ("Exoplanet_Explorers", "Planet_Hunters_TESS", "Eclipsing_Binary_Patrol"):
                for tag in (t["epic"], f"epic-{t['epic']}", t["tic"], f"tic-{t['tic']}"):
                    ut = f"https://talk.zooniverse.org/tags?section=project-{pid}&name={urllib.parse.quote(tag)}"
                    st_t, dt = fetch_json(ut, headers=headers, timeout=15)
                    if st_t == 200 and isinstance(dt, dict) and dt.get("tags"):
                        hits.append({"query": f"tag:{tag}", "type": "tag", "tags": dt["tags"][:5]})
                    time.sleep(0.08)
            out["targets"][k][pname] = {"count": len(hits), "hits": hits[:10], "errors": errs[:5]}
            if hits:
                print(f"  *** ZOONIVERSE HIT [{k}] {pname}: {len(hits)} -> {hits[0]}", flush=True)
    return out


def audit_zenodo_crossref_datacite_github(targets):
    """NO OpenAlex (cooldown), NO arxiv.org!"""
    out = {
        "positive_controls": {},
        "zenodo": {},
        "phantom_live": {},
        "crossref": {},
        "datacite": {},
        "github_issues": {},
    }

    # Positive controls: K2-138 / 245950175
    st_cr, d_cr = fetch_json(f"https://api.crossref.org/works?query={urllib.parse.quote('\"K2-138\"')}&rows=5")
    st_dc, d_dc = fetch_json(f"https://api.datacite.org/dois?query={urllib.parse.quote('\"K2-138\" OR \"245950175\"')}&page[size]=5")
    st_zn, d_zn = fetch_json(f"https://zenodo.org/api/records?q={urllib.parse.quote('\"K2-138\" OR \"245950175\"')}&size=5")
    out["positive_controls"] = {
        "crossref_K2_138": {"status": st_cr, "count": len(d_cr.get("message", {}).get("items", [])) if st_cr == 200 and isinstance(d_cr, dict) else None},
        "datacite_K2_138": {"status": st_dc, "total": d_dc.get("meta", {}).get("total") if st_dc == 200 and isinstance(d_dc, dict) else None},
        "zenodo_K2_138": {"status": st_zn, "total": d_zn.get("hits", {}).get("total") if st_zn == 200 and isinstance(d_zn, dict) else None},
    }

    # PHANTOM live check
    st_p, pdata = fetch_json("https://zenodo.org/api/records?q=%22PHANTOM%20Candidate%22&sort=mostrecent&size=10")
    if st_p == 200 and isinstance(pdata, dict):
        out["phantom_live"] = {
            "total": pdata.get("hits", {}).get("total"),
            "recent_titles": [scrub_text(h.get("metadata", {}).get("title")) for h in pdata.get("hits", {}).get("hits", [])[:5]],
        }

    gh_hdrs = {"Accept": "application/vnd.github+json"}
    for t in targets:
        k = t["key"]
        aliases = t["distinctive_aliases"]

        # Zenodo search
        z_parts = [f'"{t["epic"]}"', f'"{t["tic"]}"', f'"{t["gaia"]}"', f'"{t["twomass"]}"'] + [f'"{a}"' for a in aliases[:3]]
        zq = " OR ".join(z_parts)
        st, d = fetch_json(f"https://zenodo.org/api/records?q={urllib.parse.quote(zq)}&sort=mostrecent&size=20")
        if st == 200 and isinstance(d, dict):
            recs = []
            for h in d.get("hits", {}).get("hits", []):
                meta = h.get("metadata", {})
                title = meta.get("title", "")
                if PROTECTED_RE.search(title):
                    continue
                recs.append({
                    "id": h.get("id"),
                    "doi": h.get("doi"),
                    "pub_date": meta.get("publication_date"),
                    "title": scrub_text(title),
                    "creators": [c.get("name", "") for c in meta.get("creators", [])[:4]],
                })
            out["zenodo"][k] = {"total": d.get("hits", {}).get("total"), "records": recs}
        else:
            out["zenodo"][k] = {"status": st, "error": d}
        time.sleep(0.25)

        # Crossref search
        cr_hits = []
        cr_terms = [t["epic"], f"EPIC {t['epic']}", f"TIC {t['tic']}", t["twomass"]] + aliases[:2]
        for q in cr_terms:
            st, d = fetch_json(f"https://api.crossref.org/works?query={urllib.parse.quote(f'\"{q}\"')}&rows=6&select=DOI,title,container-title,published")
            if st == 200 and isinstance(d, dict):
                for item in d.get("message", {}).get("items", []):
                    title = (item.get("title") or [""])[0]
                    if PROTECTED_RE.search(title):
                        continue
                    blob = json.dumps(item)
                    if q.lower() in blob.lower() or any(w in title.lower() for w in ("k2", "planet", "transit", "epic", "dwarf", "luyten", "sips", "nltt", "proper motion", "binary", "eclips", "variab")):
                        cr_hits.append({"query": q, "doi": item.get("DOI"), "title": scrub_text(title), "journal": (item.get("container-title") or [""])[0]})
            time.sleep(0.15)
        out["crossref"][k] = cr_hits

        # DataCite search
        dc_q = " OR ".join([f'"{t["epic"]}"', f'"{t["tic"]}"', f'"{t["gaia"]}"', f'"{t["twomass"]}"'] + [f'"{a}"' for a in aliases[:2]])
        st, d = fetch_json(f"https://api.datacite.org/dois?query={urllib.parse.quote(dc_q)}&page[size]=15")
        dc_hits = []
        if st == 200 and isinstance(d, dict):
            for item in d.get("data", []):
                attrs = item.get("attributes", {})
                titles = [x.get("title", "") for x in attrs.get("titles", [])]
                t0 = titles[0] if titles else ""
                if PROTECTED_RE.search(t0):
                    continue
                dc_hits.append({"doi": item.get("id"), "year": attrs.get("publicationYear"), "title": scrub_text(t0)})
        out["datacite"][k] = dc_hits
        time.sleep(0.15)

        # GitHub Issues search (respect rate limit!)
        gh = {}
        for term in (t["epic"], t["tic"]):
            st, d = fetch_json(f"https://api.github.com/search/issues?q={urllib.parse.quote(term)}&per-page=5", headers=gh_hdrs)
            items = []
            if st == 200 and isinstance(d, dict):
                for it in d.get("items", []):
                    items.append({"repo_url": it.get("html_url"), "title": scrub_text(it.get("title") or "")})
            gh[term] = {"status": st, "total_count": d.get("total_count") if isinstance(d, dict) else None, "items": items}
            time.sleep(2.2)
        out["github_issues"][k] = gh

    return out


def audit_novel_discoveries(targets):
    """
    Explicitly check novel AI/community exoplanet discovery catalogs:
    1) Skydex (skydex.org + GitHub macrogrants/skydex)
    2) Exofinder (exofinder.com + GitHub colindm/exofinder)
    3) H Company ("A thousand pairs of eyes on the sky" / hcompany.ai + paulbarbaste.com)
    """
    gh_hdrs = {"Accept": "application/vnd.github+json"}
    out = {"skydex": {}, "exofinder": {}, "h_company": {}}

    # 1. Skydex: GitHub macrogrants/skydex tree + PRs + skydex.org
    sky = {"repo": "macrogrants/skydex", "tree_files_checked": 0, "pr_count": 0, "id_hits": {}, "sample_entries": []}
    st_r, repo_info = fetch_json("https://api.github.com/repos/macrogrants/skydex", headers=gh_hdrs)
    sky["repo_status"] = st_r
    if st_r == 200 and isinstance(repo_info, dict):
        branch = repo_info.get("default_branch", "main")
        st_t, tree = fetch_json(f"https://api.github.com/repos/macrogrants/skydex/git/trees/{branch}?recursive=1", headers=gh_hdrs)
        sky["tree_status"] = st_t
        if st_t == 200 and isinstance(tree, dict):
            paths = [x.get("path", "") for x in tree.get("tree", []) if x.get("type") == "blob"]
            sky["total_repo_files"] = len(paths)
            # Scan all paths themselves first (often filenames include TIC/EPIC IDs!)
            paths_blob = "\n".join(paths)
            sky["path_hits"] = scan_text(paths_blob, targets)
            # Identify candidate index JSON/CSV/MD/YAML files (no light curves/images/fits!)
            cand_files = [
                p for p in paths
                if p.lower().endswith((".json", ".csv", ".tsv", ".md", ".yaml", ".yml", ".txt"))
                and not re.search(r"lightcurve|flux|pixel|tpf|lc\.|package-lock|yarn\.lock", p, re.I)
            ]
            sky["candidate_text_files_count"] = len(cand_files)
            sky["sample_entries"] = [p for p in paths if re.search(r"exoplanet|discover|catalog|tic|epic|vultur|candidate", p, re.I)][:20]
            # Prioritize catalog/index/discovery JSON/CSV files (up to 25 files max, bounded bytes)
            priority_files = [
                p for p in cand_files
                if re.search(r"catalog|index|discover|exoplanet|candidate|planet|vultur|registry|data", p, re.I)
            ][:25]
            checked = []
            for p in priority_files:
                raw_url = f"https://raw.githubusercontent.com/macrogrants/skydex/{branch}/{urllib.parse.quote(p)}"
                st_f, raw_b, _ = fetch_url(raw_url, max_bytes=2_500_000, timeout=18)
                if st_f == 200:
                    txt = raw_b.decode("utf-8", errors="replace")
                    sky["tree_files_checked"] += 1
                    h = scan_text(txt, targets)
                    epics_n = len(set(re.findall(r"\b2\d{8}\b", txt)))
                    tics_n = len(set(re.findall(r"TIC[\s_-]*(\d{6,10})", txt, re.I)))
                    checked.append({"file": p, "bytes": len(raw_b), "pc_tics": tics_n, "pc_epics": epics_n, "hits": h})
                    if h:
                        sky["id_hits"][p] = h
                time.sleep(0.1)
            sky["files_scanned"] = checked
        # Check open/all PRs on macrogrants/skydex
        st_pr, prs = fetch_json("https://api.github.com/repos/macrogrants/skydex/pulls?state=all&per_page=100", headers=gh_hdrs)
        if st_pr == 200 and isinstance(prs, list):
            sky["pr_count"] = len(prs)
            pr_text = "\n".join(f"PR#{p.get('number')}: {p.get('title','')} {(p.get('body') or '')[:300]}" for p in prs)
            sky["pr_hits"] = scan_text(pr_text, targets)
            sky["sample_pr_titles"] = [scrub_text(p.get("title", "")) for p in prs[:8]]
    # Also fetch skydex.org homepage/catalog text
    st_w, raw_w, _ = fetch_url("https://skydex.org/", max_bytes=1_500_000, timeout=18)
    sky["web_status"] = st_w
    if st_w == 200:
        wtxt = raw_w.decode("utf-8", errors="replace")
        sky["web_hits"] = scan_text(wtxt, targets)
    out["skydex"] = sky

    # 2. Exofinder: GitHub colindm/exofinder tree + PRs + exofinder.com
    exo = {"repo": "colindm/exofinder", "tree_files_checked": 0, "pr_count": 0, "id_hits": {}, "sample_entries": []}
    st_r, repo_info = fetch_json("https://api.github.com/repos/colindm/exofinder", headers=gh_hdrs)
    exo["repo_status"] = st_r
    if st_r == 200 and isinstance(repo_info, dict):
        branch = repo_info.get("default_branch", "main")
        st_t, tree = fetch_json(f"https://api.github.com/repos/colindm/exofinder/git/trees/{branch}?recursive=1", headers=gh_hdrs)
        exo["tree_status"] = st_t
        if st_t == 200 and isinstance(tree, dict):
            paths = [x.get("path", "") for x in tree.get("tree", []) if x.get("type") == "blob"]
            exo["total_repo_files"] = len(paths)
            exo["path_hits"] = scan_text("\n".join(paths), targets)
            exo["sample_entries"] = [p for p in paths if re.search(r"cand|result|vet|tic|epic|planet|data|catalog|json|csv", p, re.I)][:20]
            priority_files = [
                p for p in paths
                if p.lower().endswith((".json", ".csv", ".tsv", ".md", ".txt"))
                and re.search(r"cand|result|vet|planet|data|catalog|discover|readme|list|summary", p, re.I)
                and not re.search(r"lightcurve|flux|pixel|package-lock", p, re.I)
            ][:25]
            checked = []
            for p in priority_files:
                raw_url = f"https://raw.githubusercontent.com/colindm/exofinder/{branch}/{urllib.parse.quote(p)}"
                st_f, raw_b, _ = fetch_url(raw_url, max_bytes=2_500_000, timeout=18)
                if st_f == 200:
                    txt = raw_b.decode("utf-8", errors="replace")
                    exo["tree_files_checked"] += 1
                    h = scan_text(txt, targets)
                    tics_n = len(set(re.findall(r"TIC[\s_-]*(\d{6,10})", txt, re.I)))
                    checked.append({"file": p, "bytes": len(raw_b), "pc_tics": tics_n, "hits": h})
                    if h:
                        exo["id_hits"][p] = h
                time.sleep(0.1)
            exo["files_scanned"] = checked
        st_pr, prs = fetch_json("https://api.github.com/repos/colindm/exofinder/pulls?state=all&per_page=100", headers=gh_hdrs)
        if st_pr == 200 and isinstance(prs, list):
            exo["pr_count"] = len(prs)
            pr_text = "\n".join(f"PR#{p.get('number')}: {p.get('title','')} {(p.get('body') or '')[:300]}" for p in prs)
            exo["pr_hits"] = scan_text(pr_text, targets)
            exo["sample_pr_titles"] = [scrub_text(p.get("title", "")) for p in prs[:8]]
    st_w, raw_w, _ = fetch_url("https://exofinder.com/", max_bytes=1_500_000, timeout=18)
    exo["web_status"] = st_w
    if st_w == 200:
        wtxt = raw_w.decode("utf-8", errors="replace")
        exo["web_hits"] = scan_text(wtxt, targets)
        # Check for API/JSON endpoints mentioned in HTML
        exo["web_json_links"] = sorted(set(re.findall(r'["\']([^"\']+\.(?:json|csv))["\']', wtxt)))[:10]
    out["exofinder"] = exo

    # 3. H Company ("A thousand pairs of eyes on the sky" / hcompany.ai + paulbarbaste.com)
    hco = {"pages_checked": [], "candidate_ids_mentioned": [], "id_hits": {}}
    urls_to_check = [
        "https://www.hcompany.ai/blog",
        "https://hcompany.ai/blog",
        "https://www.hcompany.ai/sitemap.xml",
        "https://paulbarbaste.com/",
    ]
    discovered_urls = []
    for u in urls_to_check:
        st, raw, _ = fetch_url(u, max_bytes=1_500_000, timeout=18)
        entry = {"url": u, "status": st, "bytes": len(raw)}
        if st == 200:
            txt = raw.decode("utf-8", errors="replace")
            entry["hits"] = scan_text(txt, targets)
            if entry["hits"]:
                hco["id_hits"][u] = entry["hits"]
            # Find blog links mentioning sky / eyes / astronom / planet / exoplanet
            for m in re.finditer(r'(https?://[^"\s<>]+(?:sky|eyes|astronom|planet|exoplanet|holo)[^"\s<>]*|/[a-zA-Z0-9_/-]*(?:sky|eyes|astronom|planet|exoplanet)[a-zA-Z0-9_/-]*)', txt, re.I):
                lnk = m.group(1)
                if lnk.startswith("/"):
                    base = "https://www.hcompany.ai" if "hcompany.ai" in u else "https://paulbarbaste.com"
                    lnk = base + lnk
                if lnk not in discovered_urls and not any(b in lnk.lower() for b in BLOCKED_HOSTS):
                    if not re.search(r"\.(?:png|jpg|jpeg|svg|webp|css|js|ico|woff)$", lnk, re.I):
                        discovered_urls.append(lnk)
        hco["pages_checked"].append(entry)
        time.sleep(0.15)

    for u in discovered_urls[:10]:
        st, raw, _ = fetch_url(u, max_bytes=1_500_000, timeout=18)
        entry = {"url": u, "status": st, "bytes": len(raw)}
        if st == 200:
            txt = raw.decode("utf-8", errors="replace")
            plain = re.sub(r"<[^>]+>", " ", txt)
            plain = htmllib.unescape(re.sub(r"\s+", " ", plain))
            entry["hits"] = scan_text(plain, targets)
            if entry["hits"]:
                hco["id_hits"][u] = entry["hits"]
            # Extract any TIC / EPIC / TOI / KOI / Gaia IDs mentioned on the page as positive control!
            ids_found = sorted(set(re.findall(r"\b(?:TIC|EPIC|TOI|KOI|KIC|Gaia\s+DR[23]|HD|HIP)\s*[-:]?\s*\d+(?:\.\d+)?\b", plain, re.I)))
            if ids_found:
                entry["ids_mentioned"] = ids_found[:25]
                hco["candidate_ids_mentioned"].extend(ids_found[:25])
            # Extract any GitHub/Zenodo/HF links
            ext_links = sorted(set(re.findall(r"https?://(?:github\.com|zenodo\.org|huggingface\.co)/[^\s\"'<>]+", txt, re.I)))
            if ext_links:
                entry["external_links"] = ext_links[:15]
        hco["pages_checked"].append(entry)
        time.sleep(0.15)

    hco["candidate_ids_mentioned"] = sorted(set(hco["candidate_ids_mentioned"]))
    out["h_company"] = hco
    return out


def main():
    targets = load_targets()
    print("Loaded targets & SIMBAD aliases:", json.dumps([{k: t[k] for k in ("key", "epic", "tic", "camp", "distinctive_aliases")} for t in targets], indent=2), flush=True)

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "Static metadata only; NO OpenAlex/arxiv/ESA TAP/MAST/ExoFOP; NO epochs/lightcurves/C19; timestamps redacted",
        "targets_scanned": targets,
    }

    print("\n[3.1] K2-OjOS (Castro-Gonzalez+2022) published PDF scan...", flush=True)
    out["k2_ojos_pdf"] = audit_k2ojos_pdf(targets)
    print(f"  K2-OjOS: ok={out['k2_ojos_pdf'].get('ok')} pc_epics={out['k2_ojos_pdf'].get('positive_control_unique_epics')} hits={out['k2_ojos_pdf'].get('target_hits')}", flush=True)

    print("\n[3.2] Planet Hunters Talk (C3/C7/C12 & general K2; C19 excluded)...", flush=True)
    out["planethunters"] = audit_planethunters(targets)
    print(f"  PH: scanned={out['planethunters']['n_selected_scanned']} skipped_prot={out['planethunters']['n_skipped_protected']} pc={out['planethunters']['positive_control_epic_counts']}", flush=True)

    print("\n[3.3] Zooniverse Talk (6 projects)...", flush=True)
    out["zooniverse"] = audit_zooniverse(targets)
    print("  Zooniverse PC:", out["zooniverse"]["positive_control"], flush=True)
    for k, pm in out["zooniverse"]["targets"].items():
        tot = sum(v["count"] for v in pm.values())
        errs = sum(len(v["errors"]) for v in pm.values())
        print(f"  Zooniverse {k}: hits={tot} errs={errs}", flush=True)

    print("\n[3.4] Zenodo, PHANTOM, Crossref, DataCite, GitHub Issues (NO OpenAlex)...", flush=True)
    out["biblio_zenodo_gh"] = audit_zenodo_crossref_datacite_github(targets)
    print("  Biblio PC:", out["biblio_zenodo_gh"]["positive_controls"], flush=True)
    print("  PHANTOM live:", out["biblio_zenodo_gh"]["phantom_live"].get("total"), flush=True)
    for t in targets:
        k = t["key"]
        zn = out["biblio_zenodo_gh"]["zenodo"].get(k, {})
        cr = out["biblio_zenodo_gh"]["crossref"].get(k, [])
        dc = out["biblio_zenodo_gh"]["datacite"].get(k, [])
        gh = out["biblio_zenodo_gh"]["github_issues"].get(k, {})
        print(f"  {k}: zenodo={len(zn.get('records',[]))} crossref={len(cr)} datacite={len(dc)} gh={ {x:y.get('total_count') for x,y in gh.items()} }", flush=True)

    print("\n[3.5] Novel Discoveries: Skydex, Exofinder, H Company...", flush=True)
    out["novel_discoveries"] = audit_novel_discoveries(targets)
    sky = out["novel_discoveries"]["skydex"]
    exo = out["novel_discoveries"]["exofinder"]
    hco = out["novel_discoveries"]["h_company"]
    print(f"  Skydex: repo_st={sky.get('repo_status')} files={sky.get('total_repo_files')} checked={sky.get('tree_files_checked')} prs={sky.get('pr_count')} hits={sky.get('id_hits')} pr_hits={sky.get('pr_hits')}", flush=True)
    print(f"  Exofinder: repo_st={exo.get('repo_status')} files={exo.get('total_repo_files')} checked={exo.get('tree_files_checked')} prs={exo.get('pr_count')} hits={exo.get('id_hits')} pr_hits={exo.get('pr_hits')}", flush=True)
    print(f"  H Company: pages={len(hco.get('pages_checked',[]))} ids_found={len(hco.get('candidate_ids_mentioned',[]))} hits={hco.get('id_hits')}", flush=True)

    out_path = "bibunused/data/03_citizensci_zenodo_novel_bib.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path} ({os.path.getsize(out_path)} bytes)", flush=True)


if __name__ == "__main__":
    main()
