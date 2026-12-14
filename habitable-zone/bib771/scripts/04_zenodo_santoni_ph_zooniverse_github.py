#!/usr/bin/env python3
"""
Step 4 for EPIC 211410771 / LP 485-39 / TIC 443965408:
1. Live Zenodo search (all target aliases, ALL Giorgio Santoni deposits deep-scanned,
   PHANTOM Candidate deposits, ExoMiner++ TESS SPOC Zenodo 15466293 stream-checked,
   K2/single-transit/AstroNet/TCE deposits).
2. Planet Hunters Talk static archive (STRICTLY C5 & C18 & non-C16 K2 threads ONLY;
   DPH0001l71, DPH0001ici, and any C16 thread strictly excluded!).
3. Zooniverse Talk API across 6 exoplanet/EB/variable projects (all aliases + C5/C18 epochs).
4. Citizen / Developer GitHub ledgers: eumemic/exoplanets deep audit + GitHub REST API
   global search (issues + repos) across all aliases. (Parent already ran Skydex/Exofinder/H.)

Strict policy: C16-blind, NO arxiv.org, NO MAST, NO git CLI, NO light curves/flux/images/
spectra/RV/Gaia epochs, single-threaded, PYTHONDONTWRITEBYTECODE=1.
"""
import io
import json
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from datetime import datetime, timezone

os.makedirs("bib771/data", exist_ok=True)

TARGET = {
    "epic": "211410771",
    "tic": "443965408",
    "gaia": "602102879587825536",
    "twomass": "08400985+1148136",
    "lp": "LP 485-39",
    "nltt": "NLTT 20009",
    "lspm": "LSPM J0840+1148",
    "ucac4": "510-047878",
    "wise": "084009.73+114812.8",
}

ID_TERMS = [
    "211410771",
    "443965408",
    "602102879587825536",
    "08400985+1148136",
    "LP 485-39",
    "LP485-39",
    "LP  485-39",
    "NLTT 20009",
    "LSPM J0840+1148",
    "510-047878",
    "084009.73+114812.8",
    "084009.85+114813.5",
    "PM I08401+1148",
    "PM_I08401+1148",
    "Sp0840+1148",
]
ID_RE = re.compile("|".join(re.escape(x) for x in ID_TERMS), re.IGNORECASE)

# Strictly C5 & C18 epochs and period aliases ONLY (ZERO C16 dates!)
EPHEM_RE = re.compile(
    r"(?:35\.215|35\.22\b|17\.608|17\.61\b|11\.738|70\.431|2329\.47|2329\.5\b|2364\.69|2364\.7\b|3421\.15|3421\.1\b|3456\.36|3456\.4\b)",
    re.IGNORECASE,
)

# Strictly banned Planet Hunters Talk threads (C16 or C5-C16 overlap)
BANNED_PH_THREADS = {"DPH0001l71", "DPH0001ici"}
C16_TEXT_RE = re.compile(r"\b(?:C16|Campaign\s*16|GO16\d{3}|C5\s*[-–]\s*C16|C16\s*[-–]\s*C18)\b", re.IGNORECASE)

FORBIDDEN_EXT_RE = re.compile(
    r"\.(?:png|jpg|jpeg|gif|svg|pdf|mp4|webm|fits|fit|npy|npz|h5|hdf5|parquet|pkl|tar|gz|woff2?)$",
    re.IGNORECASE,
)
FORBIDDEN_NAME_RE = re.compile(
    r"(?:lightcurve|light_curve|_lc\b|/lc/|flux|pixel|tpf|ffi|spec|rv_|rvs|epoch|c16|campaign16|transit_time|ephem|schedule)",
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


def fetch_url(url, headers=None, max_bytes=3_500_000, timeout=22):
    if "arxiv.org" in url.lower():
        return 0, b"BLOCKED: arxiv.org prohibited", False
    hdrs = {"User-Agent": "bib771-prior-art-audit/1.0 (metadata-only; c16-blind)"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            raw = r.read(max_bytes + 1)
            return r.status, raw[:max_bytes], len(raw) > max_bytes
    except urllib.error.HTTPError as e:
        return e.code, e.read()[:500], False
    except Exception as e:
        return 0, str(e).encode("utf-8"), False


def fetch_json(url, headers=None, timeout=22):
    st, raw, _ = fetch_url(url, headers=headers, timeout=timeout)
    txt = raw.decode("utf-8", errors="replace") if isinstance(raw, bytes) else str(raw)
    if st == 200:
        try:
            return st, json.loads(txt)
        except Exception as e:
            return st, {"parse_error": str(e), "preview": txt[:300]}
    return st, {"error": txt[:300]}


def find_hits_clean(text, require_context_for_ephem=True):
    id_hits = []
    for m in ID_RE.finditer(text):
        s = max(0, m.start() - 180)
        e = min(len(text), m.end() + 200)
        snip = re.sub(r"<[^>]+>", " ", text[s:e])
        snip = re.sub(r"\s+", " ", snip).strip()
        id_hits.append({"match": m.group(0), "snippet": scrub_c16_text(snip)})
    ephem_hits = []
    for m in EPHEM_RE.finditer(text):
        s = max(0, m.start() - 140)
        e = min(len(text), m.end() + 140)
        snip = re.sub(r"<[^>]+>", " ", text[s:e])
        snip = re.sub(r"\s+", " ", snip).strip()
        if (not require_context_for_ephem) or re.search(r"211410|443965|LP\s*485|NLTT\s*20009|EPIC|K2|BKJD|C5|C18|transit|dip", snip, re.I):
            ephem_hits.append({"match": m.group(0), "snippet": scrub_c16_text(snip)})
    return id_hits[:30], ephem_hits[:20]


def audit_zenodo_and_santoni():
    out = {"queries": {}, "santoni_deep_records": [], "phantom_recent_check": {}, "exominer_plusplus_tess": {}}
    queries = [
        ("id_epic", '"211410771"'),
        ("id_tic", '"443965408"'),
        ("id_gaia", '"602102879587825536"'),
        ("id_2mass", '"08400985+1148136"'),
        ("id_lp", '"LP 485-39"'),
        ("id_nltt", '"NLTT 20009"'),
        ("santoni_creator", 'creators.name:"Santoni, Giorgio"'),
        ("santoni_k2", "Santoni K2"),
        ("k2_c5_c18", 'K2 ("Campaign 5" OR "C5") ("Campaign 18" OR "C18")'),
        ("k2_single_transit", 'K2 ("single transit" OR "single-transit" OR "monotransit" OR "duotransit")'),
        ("k2_astronet_tce", 'K2 ("AstroNet" OR "TCE" OR "threshold crossing")'),
    ]
    santoni_ids = set()
    for label, q in queries:
        url = f"https://zenodo.org/api/records?q={urllib.parse.quote(q)}&sort=mostrecent&size=30"
        st, data = fetch_json(url)
        if st == 200 and isinstance(data, dict):
            hits = data.get("hits", {}).get("hits", [])
            total = data.get("hits", {}).get("total", 0)
            summaries = []
            for h in hits:
                meta = h.get("metadata", {})
                title = meta.get("title", "")
                desc = meta.get("description", "") or ""
                rec_id = h.get("id")
                creators = [c.get("name", "") for c in meta.get("creators", [])]
                id_h, ep_h = find_hits_clean(title + "\n" + desc)
                summaries.append({
                    "id": rec_id,
                    "doi": h.get("doi"),
                    "pub_date": meta.get("publication_date"),
                    "title": scrub_c16_text(title),
                    "creators": creators[:5],
                    "file_names": [f.get("key") for f in h.get("files", [])][:20],
                    "id_hits": id_h,
                    "ephem_hits": ep_h,
                })
                if any("santoni" in c.lower() for c in creators) and re.search(
                    r"k2|tess|planet|transit|toi|epic|exoplanet|candidate|hd\s*\d", title + " " + desc, re.I
                ):
                    santoni_ids.add(rec_id)
            out["queries"][label] = {"status": st, "total": total, "shown": len(summaries), "records": summaries}
        else:
            out["queries"][label] = {"status": st, "error": data}
        time.sleep(0.25)
    print(f"  Zenodo queries done; Santoni exoplanet IDs to deep-scan: {sorted(santoni_ids | {25024946})}", flush=True)

    # PHANTOM Candidate recent check
    p_url = "https://zenodo.org/api/records?q=%22PHANTOM%20Candidate%22&sort=mostrecent&size=25"
    st_p, p_data = fetch_json(p_url)
    if st_p == 200 and isinstance(p_data, dict):
        phits = p_data.get("hits", {}).get("hits", [])
        out["phantom_recent_check"] = {
            "total": p_data.get("hits", {}).get("total"),
            "recent_titles": [
                {
                    "id": h.get("id"),
                    "pub_date": h.get("metadata", {}).get("publication_date"),
                    "title": h.get("metadata", {}).get("title"),
                    "id_hit": bool(ID_RE.search(json.dumps(h.get("metadata", {})))),
                }
                for h in phits
            ],
        }
    else:
        out["phantom_recent_check"] = {"status": st_p, "error": p_data}

    # Deep scan EVERY Santoni Zenodo record (safe text/csv/md/py/json/zip metadata only; zero LC/image/C16!)
    santoni_ids.add(25024946)
    for rid in sorted(santoni_ids):
        st_r, rec = fetch_json(f"https://zenodo.org/api/records/{rid}")
        if st_r != 200 or not isinstance(rec, dict):
            out["santoni_deep_records"].append({"id": rid, "status": st_r})
            continue
        meta = rec.get("metadata", {})
        title = meta.get("title") or ""
        desc = meta.get("description") or ""
        rec_entry = {
            "id": rid,
            "doi": rec.get("doi"),
            "pub_date": meta.get("publication_date"),
            "title": scrub_c16_text(title),
            "c16_prior_disclosure_flag": bool(C16_TEXT_RE.search(title + " " + desc)),
            "description_id_hits": find_hits_clean(desc)[0],
            "files_audited": [],
        }
        for fobj in rec.get("files", []):
            key = fobj.get("key", "")
            sz = fobj.get("size", 0)
            link = fobj.get("links", {}).get("self")
            if not link:
                continue
            low = key.lower()
            if FORBIDDEN_EXT_RE.search(low) or FORBIDDEN_NAME_RE.search(low):
                rec_entry["files_audited"].append({"file": key, "skipped": "forbidden_type_or_name", "size": sz})
                continue
            if sz > 5_000_000:
                rec_entry["files_audited"].append({"file": key, "skipped": "size_limit", "size": sz})
                continue
            if low.endswith((".md", ".txt", ".csv", ".tsv", ".json", ".py")):
                st_f, raw, trunc = fetch_url(link, max_bytes=3_500_000)
                if st_f == 200:
                    txt = raw.decode("utf-8", errors="replace")
                    id_h, ep_h = find_hits_clean(txt, require_context_for_ephem=True)
                    epics_found = sorted(set(re.findall(r"\b21\d{7}\b", txt)))[:30]
                    rec_entry["files_audited"].append({
                        "file": key,
                        "size": sz,
                        "id_hits": id_h,
                        "ephem_hits": ep_h,
                        "epic_ids_mentioned": epics_found,
                    })
                else:
                    rec_entry["files_audited"].append({"file": key, "status": st_f})
            elif low.endswith(".zip") and sz <= 4_500_000:
                st_f, raw, trunc = fetch_url(link, max_bytes=4_600_000)
                if st_f == 200 and not trunc:
                    z_hits = []
                    z_epics = set()
                    z_members_checked = 0
                    try:
                        with zipfile.ZipFile(io.BytesIO(raw)) as zf:
                            for zi in zf.infolist():
                                nm = zi.filename
                                if zi.is_dir() or FORBIDDEN_EXT_RE.search(nm) or FORBIDDEN_NAME_RE.search(nm):
                                    continue
                                if not nm.lower().endswith((".md", ".txt", ".csv", ".tsv", ".json", ".py", ".tex", ".html")):
                                    continue
                                if zi.file_size > 2_000_000:
                                    continue
                                content = zf.read(nm).decode("utf-8", errors="replace")
                                z_members_checked += 1
                                id_h, ep_h = find_hits_clean(content, require_context_for_ephem=True)
                                for ep in re.findall(r"\b21\d{7}\b", content):
                                    z_epics.add(ep)
                                if id_h or ep_h:
                                    z_hits.append({"member": nm, "id_hits": id_h, "ephem_hits": ep_h})
                    except Exception as e:
                        z_hits.append({"zip_error": str(e)})
                    rec_entry["files_audited"].append({
                        "file": key,
                        "size": sz,
                        "zip_text_members_checked": z_members_checked,
                        "hits": z_hits,
                        "epic_ids_mentioned": sorted(z_epics)[:40],
                    })
                else:
                    rec_entry["files_audited"].append({"file": key, "status": st_f, "truncated": trunc})
            else:
                rec_entry["files_audited"].append({"file": key, "skipped": "unhandled_ext", "size": sz})
        out["santoni_deep_records"].append(rec_entry)
        time.sleep(0.3)

    # Stream-check ExoMiner++ TESS SPOC (Zenodo 15466293) CSVs for TIC 443965408
    print("  Checking ExoMiner++ Zenodo 15466293...", flush=True)
    st_em, em_rec = fetch_json("https://zenodo.org/api/records/15466293", timeout=20)
    if st_em == 200 and isinstance(em_rec, dict):
        em_out = {"record_id": 15466293, "doi": em_rec.get("doi"), "files_checked": []}
        for fobj in em_rec.get("files", []):
            key = fobj.get("key", "")
            sz = fobj.get("size", 0)
            link = fobj.get("links", {}).get("self")
            if not key.lower().endswith(".csv") or not link or sz > 35_000_000:
                em_out["files_checked"].append({"file": key, "size": sz, "skipped": "size_or_ext"})
                continue
            try:
                req = urllib.request.Request(link, headers={"User-Agent": "bib771-prior-art-audit/1.0"})
                hits = []
                nrows = 0
                header = None
                with urllib.request.urlopen(req, timeout=25) as resp:
                    for raw_line in resp:
                        line = raw_line.decode("utf-8", errors="replace").strip()
                        if header is None:
                            header = line
                            continue
                        nrows += 1
                        if "443965408" in line:
                            hits.append(line[:400])
                em_out["files_checked"].append({"file": key, "rows_scanned": nrows, "header": (header or "")[:200], "tic_443965408_hits": hits})
            except Exception as e:
                em_out["files_checked"].append({"file": key, "error": str(e)})
        out["exominer_plusplus_tess"] = em_out
    else:
        out["exominer_plusplus_tess"] = {"status": st_em, "error": em_rec}

    return out


def audit_planethunters_c5_c18():
    """Strictly C5, C18, and non-C16 K2 Planet Hunters Talk archive audit (DPH0001l71 & DPH0001ici banned)."""
    res = {"board_discussions_discovered": 0, "threads_scanned": {}, "skipped_c16_threads": []}
    disc_map = {}

    def parse_board(html_txt):
        for m in re.finditer(r'href="(/boards/BPH[0-9a-zA-Z]+/discussions/(DPH[0-9a-zA-Z]+))"[^>]*>([^<]+)<', html_txt):
            path, did, title = m.group(1), m.group(2), m.group(3).strip()
            disc_map[did] = {"path": path, "title": title}

    for url in [
        "https://talk.planethunters.org/boards/BPH0000007/",
        "https://talk.planethunters.org/boards/BPH0000007/1/",
        "https://talk.planethunters.org/boards/BPH0000007/2/",
        "https://talk.planethunters.org/boards/BPH0000007/3/",
        "https://talk.planethunters.org/boards/BPH0000007/4/",
        "https://talk.planethunters.org/boards/BPH0000007/5/",
    ]:
        st, raw, _ = fetch_url(url, max_bytes=1_500_000)
        if st == 200:
            parse_board(raw.decode("utf-8", errors="replace"))
        time.sleep(0.2)

    for did, title in [
        ("DPH00019on", "C5 K2 Finds"),
        ("DPH0001l84", "C18 K2 Finds"),
        ("DPH0001ien", "C17 - C18 overlap"),
    ]:
        if did not in disc_map:
            disc_map[did] = {"path": f"/boards/BPH0000007/discussions/{did}", "title": title}

    res["board_discussions_discovered"] = len(disc_map)

    selected = {}
    for did, info in disc_map.items():
        title = info["title"]
        if did in BANNED_PH_THREADS or C16_TEXT_RE.search(title):
            res["skipped_c16_threads"].append(did)
            continue
        if re.search(r"\bC5\b|\bC18\b|Campaign\s*5|Campaign\s*18|single|overlap|K2\s*Finds|multi|211410771|M\s*dwarf", title, re.I):
            selected[did] = info

    for did, info in sorted(selected.items())[:25]:
        base_url = f"https://talk.planethunters.org{info['path']}/"
        st, raw, _ = fetch_url(base_url, max_bytes=3_500_000)
        if st != 200:
            res["threads_scanned"][did] = {"title": info["title"], "url": base_url, "status": st}
            continue
        html = raw.decode("utf-8", errors="replace")
        tm = re.search(r"<title>([^<]+)</title>", html)
        real_title = tm.group(1).strip() if tm else info["title"]
        if C16_TEXT_RE.search(real_title):
            res["skipped_c16_threads"].append(did)
            continue

        sub_hrefs = sorted(set(re.findall(rf'href="([^"]*{did}[^"]*)"', html)))
        pages_html = [(base_url, html)]
        extra_urls = []
        for h in sub_hrefs:
            if re.search(r"(?:page|/\d+/?$)", h, re.I):
                full_u = h if h.startswith("http") else f"https://talk.planethunters.org{h}"
                if full_u != base_url and full_u not in extra_urls:
                    extra_urls.append(full_u)
        if did in ("DPH00019on", "DPH0001l84"):
            for pg in range(2, 16):
                cand_u = f"https://talk.planethunters.org{info['path']}/{pg}/"
                if cand_u not in extra_urls:
                    extra_urls.append(cand_u)

        for eu in extra_urls[:20]:
            st_e, raw_e, _ = fetch_url(eu, max_bytes=2_500_000)
            if st_e == 200 and len(raw_e) > 2000:
                pages_html.append((eu, raw_e.decode("utf-8", errors="replace")))
            elif st_e == 404:
                break
            time.sleep(0.15)

        all_id_hits = []
        all_ep_hits = []
        total_comments = 0
        for pu, phtml in pages_html:
            total_comments += len(re.findall(r'class="comment"', phtml))
            ih, eh = find_hits_clean(phtml, require_context_for_ephem=True)
            for h in ih:
                h["page"] = pu
                all_id_hits.append(h)
            for h in eh:
                h["page"] = pu
                all_ep_hits.append(h)

        res["threads_scanned"][did] = {
            "title": real_title,
            "url": base_url,
            "pages_fetched": len(pages_html),
            "n_comments": total_comments,
            "id_hits": all_id_hits[:30],
            "ephem_hits": all_ep_hits[:20],
        }
        time.sleep(0.2)

    return res


def audit_zooniverse_talk():
    out = {}
    headers = {
        "Accept": "application/vnd.api+json; version=1",
        "Content-Type": "application/json",
        "User-Agent": "bib771-prior-art-audit/1.0",
    }
    projects = {
        "exoplanet_explorers": "3757",
        "planet_hunters_tess": "7929",
        "eclipsing_binary_patrol": "22939",
        "planet_patrol": "12894",
        "superwasp_variables": "6767",
        "planet_hunters_ngts": "11435",
    }
    queries = [
        "211410771",
        "443965408",
        "602102879587825536",
        "08400985+1148136",
        "LP 485-39",
        "NLTT 20009",
        "35.215",
        "2329.47",
        "2364.69",
        "3421.15",
        "3456.36",
    ]
    for pname, pid in projects.items():
        out[pname] = {}
        for q in queries:
            url = f"https://talk.zooniverse.org/searches?section=project-{pid}&query={urllib.parse.quote(q)}&page_size=10"
            st, data = fetch_json(url, headers=headers)
            if st == 200 and isinstance(data, dict):
                searches = data.get("searches", [])
                out[pname][q] = {
                    "count": len(searches),
                    "samples": [
                        {
                            "type": s.get("type"),
                            "title": scrub_c16_text(s.get("title") or ""),
                            "body": scrub_c16_text((s.get("body") or "")[:250]),
                            "discussion_id": s.get("discussion_id"),
                        }
                        for s in searches[:5]
                    ],
                }
            else:
                out[pname][q] = {"status": st}
            time.sleep(0.18)
    return out


def audit_github_ledgers():
    out = {"global_search": {}, "eumemic_exoplanets": {}}
    gh_hdrs = {"Accept": "application/vnd.github+json", "User-Agent": "bib771-prior-art-audit/1.0"}

    for q in ["211410771", "443965408", "602102879587825536", '"LP 485-39"', '"NLTT 20009"']:
        st_i, d_i = fetch_json(f"https://api.github.com/search/issues?q={urllib.parse.quote(q)}&per_page=10", headers=gh_hdrs)
        st_r, d_r = fetch_json(f"https://api.github.com/search/repositories?q={urllib.parse.quote(q)}&per_page=10", headers=gh_hdrs)
        out["global_search"][q] = {
            "issues_status": st_i,
            "issues_total": d_i.get("total_count") if isinstance(d_i, dict) else None,
            "issues_items": [x.get("html_url") for x in (d_i.get("items") or [])[:5]] if isinstance(d_i, dict) else [],
            "repos_status": st_r,
            "repos_total": d_r.get("total_count") if isinstance(d_r, dict) else None,
            "repos_items": [x.get("html_url") for x in (d_r.get("items") or [])[:5]] if isinstance(d_r, dict) else [],
        }
        time.sleep(0.6)

    # Deep audit eumemic/exoplanets (tree + safe catalog/README/results_public/site/validation files)
    repo = "eumemic/exoplanets"
    st_c, commits = fetch_json(f"https://api.github.com/repos/{repo}/commits?per_page=1", headers=gh_hdrs)
    if st_c == 200 and isinstance(commits, list) and commits:
        head = commits[0]["sha"]
        st_t, tdata = fetch_json(f"https://api.github.com/repos/{repo}/git/trees/{head}?recursive=1", headers=gh_hdrs)
        tree = tdata.get("tree", []) if st_t == 200 and isinstance(tdata, dict) else []
        path_hits = [it["path"] for it in tree if ID_RE.search(it.get("path", ""))]
        cand_dirs = set()
        non_cand = []
        for it in tree:
            if it.get("type") != "blob":
                continue
            p = it["path"]
            if p.startswith("candidates/"):
                parts = p.split("/")
                if len(parts) >= 2:
                    cand_dirs.add(parts[1])
            else:
                non_cand.append({"path": p, "size": it.get("size", 0)})

        scanned = []
        for it in non_cand:
            p = it["path"]
            sz = it["size"]
            low = p.lower()
            if sz > 3_000_000 or FORBIDDEN_EXT_RE.search(low) or FORBIDDEN_NAME_RE.search(low):
                continue
            if low.startswith(("results_public/", "validation/", "site/")) or low in ("readme.md", "reviewing.md"):
                if low.endswith((".md", ".csv", ".tsv", ".json", ".txt", ".html", ".js")):
                    raw_url = f"https://raw.githubusercontent.com/{repo}/{head}/{urllib.parse.quote(p)}"
                    st_f, raw, _ = fetch_url(raw_url, max_bytes=3_000_000)
                    if st_f == 200:
                        txt = raw.decode("utf-8", errors="replace")
                        ih, eh = find_hits_clean(txt, require_context_for_ephem=True)
                        scanned.append({"path": p, "len": len(txt), "id_hits": ih, "ephem_hits": eh})
        out["eumemic_exoplanets"] = {
            "head": head,
            "tree_entries": len(tree),
            "candidate_dirs_count": len(cand_dirs),
            "path_hits": path_hits,
            "files_scanned": len(scanned),
            "file_hits": [x for x in scanned if x["id_hits"] or x["ephem_hits"]],
        }
    else:
        out["eumemic_exoplanets"] = {"status": st_c}

    return out


def main():
    print("[Step 4.1] Auditing Zenodo, Santoni, PHANTOM, ExoMiner++...", flush=True)
    zen = audit_zenodo_and_santoni()
    print("[Step 4.2] Auditing Planet Hunters Talk C5/C18 (strictly C16-blind)...", flush=True)
    ph = audit_planethunters_c5_c18()
    print("[Step 4.3] Auditing Zooniverse Talk API (6 projects)...", flush=True)
    zoo = audit_zooniverse_talk()
    print("[Step 4.4] Auditing GitHub citizen/dev ledgers...", flush=True)
    gh = audit_github_ledgers()

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target": TARGET,
        "policy": "C16-blind, no arxiv.org, no MAST, no git CLI, no LC/flux/images/spectra/RV/Gaia epochs.",
        "zenodo_and_santoni": zen,
        "planethunters_c5_c18": ph,
        "zooniverse_talk": zoo,
        "github_ledgers": gh,
    }
    out_path = "bib771/data/04_zenodo_santoni_ph_zooniverse_github.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path}", flush=True)

    print("=== ZENODO / SANTONI / EXOMINER++ ===")
    for k, v in zen["queries"].items():
        print(f"  {k}: total={v.get('total')} status={v.get('status')}")
    for sr in zen["santoni_deep_records"]:
        flag = " [C16-FLAG]" if sr.get("c16_prior_disclosure_flag") else ""
        print(f"  SANTONI {sr.get('id')} ({sr.get('pub_date')}){flag}: {sr.get('title')}")
        for fa in sr.get("files_audited", []):
            if fa.get("id_hits") or fa.get("ephem_hits") or fa.get("hits") or fa.get("epic_ids_mentioned"):
                print("    FILE:", fa.get("file"), "id_hits:", len(fa.get("id_hits") or []), "hits:", len(fa.get("hits") or []), "epics_sample:", (fa.get("epic_ids_mentioned") or [])[:10])
    print("  PHANTOM total:", zen["phantom_recent_check"].get("total"))
    print("  ExoMiner++ TESS:", zen["exominer_plusplus_tess"])

    print("=== PLANET HUNTERS C5/C18 (C16-BLIND) ===")
    print("  Skipped C16 threads:", ph.get("skipped_c16_threads"))
    for did, info in ph["threads_scanned"].items():
        if info.get("id_hits") or info.get("ephem_hits"):
            print(f"  PH HIT {did} ({info.get('title')}): id_hits={len(info.get('id_hits',[]))} ephem_hits={len(info.get('ephem_hits',[]))}")
            for h in info.get("id_hits", [])[:5]:
                print("    ID:", h["snippet"][:220])
            for h in info.get("ephem_hits", [])[:5]:
                print("    EP:", h["snippet"][:220])
        else:
            print(f"  PH CLEAN {did} ({info.get('title')}): pages={info.get('pages_fetched')} comments={info.get('n_comments')}")

    print("=== ZOONIVERSE TALK ===")
    for proj, qmap in zoo.items():
        hits = {q: v.get("count") for q, v in qmap.items() if v.get("count", 0) > 0}
        print(f"  {proj}: {hits if hits else '0 hits'}")

    print("=== GITHUB LEDGERS ===")
    print("  global_search:", gh["global_search"])
    print("  eumemic:", {k: v for k, v in gh["eumemic_exoplanets"].items() if k != "file_hits"}, "file_hits_count:", len(gh["eumemic_exoplanets"].get("file_hits", [])))


if __name__ == "__main__":
    main()
