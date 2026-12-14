#!/usr/bin/env python3
"""
Deep audit of:
1. eumemic/exoplanets (results_public, site, validation, README; strictly skipping
   any light curve, flux, image, pixel, spectrum, RV, or transit-time-list files).
2. macrogrants/skydex (delta since 4964fa4e + K2/EPIC/Praesepe/single-transit slug sweep).
3. colindm/exofinder (web/ index files).
4. Planet Hunters Talk static archive: board pagination discovery, K2 C5/C16/C18
   threads, and volunteer user pages (Dolorous_Edd, Shellface, zoo3hans, ajamyajax).
5. Zooniverse Talk API broader queries (target IDs + epoch/GO terms).
6. NASA K2 GO16015 / GO18027 approved proposal abstracts/descriptions.

Strictly metadata/catalog/text only; zero time series, zero images, zero git CLI,
portable relative paths only.
"""

import json
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone

OUT_PATH = os.path.join("bib75", "data", "02_github_deep_and_community.json")

TARGET_IDS = [
    "211904757",
    "175264879",
    "660995883467817472",
    "08403514+1847490",
    "084035.18+184748.0",
    "08405+1847",
    "544-046594",
    "m44-ch-46-id-008223",
    "ZTF18aafaztr",
    "211904458", "175264881",
    "211905264", "175264875",
    "211905604", "175264872",
    "211904735", "175241705",
    "211906187", "175264871",
]
TARGET_RE = re.compile("|".join(re.escape(x) for x in TARGET_IDS), re.IGNORECASE)
CONTEXT_NUM_RE = re.compile(
    r"(?:75\.6[567]|37\.8[234]|151\.3[0123]|26\.67[12]|2318\.29|2318\.31|3301\.96|3301\.97|3453\.2[789]|3281\.11|20\.852)",
    re.IGNORECASE,
)
FORBIDDEN_FILE_RE = re.compile(
    r"(?:lightcurve|light_curve|_lc\b|/lc/|flux|pixel|tpf|ffi|spec|rv_|rvs|epoch|"
    r"transit_time|transits_predicted|predicted_transit|ephem|schedule|ttv|o_minus_c|"
    r"\.(?:png|jpg|jpeg|gif|svg|pdf|mp4|webm|fits|fit|npy|npz|h5|hdf5|parquet|pkl|zip|tar|gz|woff2?)$)",
    re.IGNORECASE,
)


def fetch_url(url, headers=None, max_bytes=3_000_000, timeout=30):
    hdrs = {"User-Agent": "bib75-novelty-audit"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            raw = r.read(max_bytes + 1)
            return r.status, raw[:max_bytes].decode("utf-8", errors="replace"), len(raw) > max_bytes
    except urllib.error.HTTPError as e:
        return e.code, e.read().decode("utf-8", errors="replace")[:500], False
    except Exception as e:
        return 0, str(e), False


def fetch_json(url, headers=None):
    hdrs = {"Accept": "application/vnd.github+json", "User-Agent": "bib75-novelty-audit"}
    if headers:
        hdrs.update(headers)
    st, txt, _ = fetch_url(url, headers=hdrs)
    if st == 200:
        try:
            return st, json.loads(txt)
        except Exception as e:
            return st, {"parse_error": str(e), "preview": txt[:300]}
    return st, {"error": txt[:300]}


def find_hits(text):
    id_hits = []
    for m in TARGET_RE.finditer(text):
        s = max(0, m.start() - 160)
        e = min(len(text), m.end() + 160)
        id_hits.append({"match": m.group(0), "snippet": text[s:e].replace("\n", " ")})
    num_hits = []
    for m in CONTEXT_NUM_RE.finditer(text):
        s = max(0, m.start() - 120)
        e = min(len(text), m.end() + 120)
        snip = text[s:e].replace("\n", " ")
        if re.search(r"2119|17526|K2|EPIC|C5|C16|C18|BKJD|Praesepe", snip, re.IGNORECASE):
            num_hits.append({"match": m.group(0), "snippet": snip})
    return id_hits[:40], num_hits[:20]


def audit_eumemic_deep():
    repo = "eumemic/exoplanets"
    st, commits = fetch_json(f"https://api.github.com/repos/{repo}/commits?per_page=1")
    head = commits[0]["sha"] if st == 200 and isinstance(commits, list) else "main"
    st_t, tree_data = fetch_json(f"https://api.github.com/repos/{repo}/git/trees/{head}?recursive=1")
    tree = tree_data.get("tree", []) if st_t == 200 else []

    non_cand_files = []
    cand_dirs = set()
    for it in tree:
        if it.get("type") != "blob":
            continue
        p = it["path"]
        if p.startswith("candidates/"):
            parts = p.split("/")
            if len(parts) >= 2:
                cand_dirs.add(parts[1])
        else:
            non_cand_files.append({"path": p, "size": it.get("size", 0)})

    # Check candidate directory names for target ID or period ~75.66 / 37.83 / 26.67
    cand_dir_hits = [
        d for d in sorted(cand_dirs)
        if TARGET_RE.search(d) or re.search(r"P(?:75\.6|37\.8|26\.67|151\.3)", d)
    ]

    # Inspect safe files in results_public/, validation/, site/, root (excluding forbidden names!)
    scanned = []
    skipped = []
    for it in non_cand_files:
        p = it["path"]
        sz = it["size"]
        low = p.lower()
        if FORBIDDEN_FILE_RE.search(p):
            skipped.append(p)
            continue
        if sz > 3_000_000:
            skipped.append(f"{p} (size={sz})")
            continue
        if low.startswith(("results_public/", "validation/", "site/")) or low in ("readme.md", "reviewing.md"):
            if low.endswith((".md", ".csv", ".tsv", ".json", ".txt", ".html", ".js")):
                raw_url = f"https://raw.githubusercontent.com/{repo}/{head}/{urllib.parse.quote(p)}"
                st_f, txt, trunc = fetch_url(raw_url, max_bytes=3_000_000)
                if st_f == 200:
                    id_h, num_h = find_hits(txt)
                    scanned.append({
                        "path": p,
                        "len": len(txt),
                        "truncated": trunc,
                        "id_hits": id_h,
                        "num_hits": num_h,
                    })
                else:
                    scanned.append({"path": p, "error": st_f})

    return {
        "head": head,
        "total_candidate_dirs": len(cand_dirs),
        "cand_dir_hits": cand_dir_hits,
        "non_cand_paths_summary": [x["path"] for x in non_cand_files[:120]],
        "skipped_count": len(skipped),
        "skipped_sample": skipped[:40],
        "scanned_files": scanned,
        "total_id_hits": sum(len(x.get("id_hits", [])) for x in scanned),
        "total_num_hits": sum(len(x.get("num_hits", [])) for x in scanned),
    }


def audit_skydex_deep():
    repo = "macrogrants/skydex"
    st_c, comp = fetch_json(f"https://api.github.com/repos/{repo}/compare/4964fa4e...main")
    delta_commits = []
    delta_files_scanned = []
    if st_c == 200:
        for c in comp.get("commits", []):
            delta_commits.append({
                "sha": c["sha"][:10],
                "date": c["commit"]["committer"]["date"],
                "msg": c["commit"]["message"].splitlines()[0][:160],
            })
        for f in comp.get("files", []):
            fn = f.get("filename", "")
            patch = f.get("patch", "")
            id_h, num_h = find_hits(fn + "\n" + patch)
            if id_h or num_h:
                delta_files_scanned.append({"filename": fn, "id_hits": id_h, "num_hits": num_h})

    # Also sweep all findings/*.md whose slug looks K2 / Praesepe / single-transit / EPIC / C5 / C16 / C18 related
    st_h, commits = fetch_json(f"https://api.github.com/repos/{repo}/commits?per_page=1")
    head = commits[0]["sha"] if st_h == 200 and isinstance(commits, list) else "main"
    st_t, tree_data = fetch_json(f"https://api.github.com/repos/{repo}/git/trees/{head}?recursive=1")
    tree = tree_data.get("tree", []) if st_t == 200 else []
    slug_re = re.compile(
        r"(?:epic|k2[-_]|praesepe|m44|c16|c18|c5|2119|17526|660995|0840|single[-_]transit|duotransit|monotransit|planethunter)",
        re.IGNORECASE,
    )
    interesting_findings = [
        it["path"] for it in tree
        if it.get("type") == "blob" and it["path"].startswith("findings/") and it["path"].endswith(".md")
        and slug_re.search(it["path"])
    ]
    scanned_findings = []
    for p in interesting_findings[:80]:
        raw_url = f"https://raw.githubusercontent.com/{repo}/{head}/{urllib.parse.quote(p)}"
        st_f, txt, _ = fetch_url(raw_url, max_bytes=500_000)
        if st_f == 200:
            id_h, num_h = find_hits(txt)
            scanned_findings.append({"path": p, "len": len(txt), "id_hits": id_h, "num_hits": num_h})
    return {
        "head": head,
        "compare_4964fa4e_to_main_status": st_c,
        "delta_commit_count": len(delta_commits),
        "delta_commits": delta_commits,
        "delta_hits": delta_files_scanned,
        "interesting_k2_slug_count": len(interesting_findings),
        "interesting_k2_slugs": interesting_findings[:80],
        "scanned_k2_findings_hits": [x for x in scanned_findings if x["id_hits"] or x["num_hits"]],
    }


def audit_exofinder_web():
    repo = "colindm/exofinder"
    st_h, commits = fetch_json(f"https://api.github.com/repos/{repo}/commits?per_page=1")
    head = commits[0]["sha"] if st_h == 200 and isinstance(commits, list) else "main"
    st_t, tree_data = fetch_json(f"https://api.github.com/repos/{repo}/git/trees/{head}?recursive=1")
    tree = tree_data.get("tree", []) if st_t == 200 else []
    web_files = [
        it for it in tree
        if it.get("type") == "blob" and (it["path"].startswith("web/") or it["path"] in ("README.md",))
        and not FORBIDDEN_FILE_RE.search(it["path"])
        and it.get("size", 0) < 3_000_000
    ]
    scanned = []
    for it in web_files[:30]:
        p = it["path"]
        raw_url = f"https://raw.githubusercontent.com/{repo}/{head}/{urllib.parse.quote(p)}"
        st_f, txt, _ = fetch_url(raw_url, max_bytes=3_000_000)
        if st_f == 200:
            id_h, num_h = find_hits(txt)
            scanned.append({"path": p, "len": len(txt), "id_hits": id_h, "num_hits": num_h})
    return {
        "head": head,
        "web_files_scanned": len(scanned),
        "hits": [x for x in scanned if x["id_hits"] or x["num_hits"]],
        "files": [x["path"] for x in scanned],
    }


def audit_planethunters_deep():
    res = {"boards": {}, "users": {}, "threads_scanned": {}}
    # 1. Inspect /boards and /boards/BPH0000007 to find real pagination links
    st_b, b_html, _ = fetch_url("https://talk.planethunters.org/boards")
    res["boards_index_status"] = st_b
    board_links = sorted(set(re.findall(r'/boards/BPH[0-9a-zA-Z]+', b_html)))
    res["board_links"] = board_links

    st_7, b7_html, _ = fetch_url("https://talk.planethunters.org/boards/BPH0000007/")
    res["BPH0000007_status"] = st_7
    # Extract pagination links and discussion links from BPH0000007
    page_hrefs = sorted(set(re.findall(r'href="([^"]*BPH0000007[^"]*)"', b7_html)))
    res["BPH0000007_hrefs_sample"] = page_hrefs[:60]

    # Discover pagination pattern (e.g. /boards/BPH0000007/1/, /boards/BPH0000007/2/ or page-2)
    extra_pages = [h for h in page_hrefs if re.search(r'BPH0000007/(?:\d+|page)', h)]
    res["BPH0000007_detected_page_links"] = extra_pages[:30]

    # Collect all K2 / C16 / C18 / overlap / single-transit discussions from BPH0000007 page 1..5 using real pagination
    disc_map = {}
    def parse_board_discs(html_txt):
        # Match <a href="/boards/BPH0000007/discussions/DPH...">Title</a>
        for m in re.finditer(r'href="(/boards/BPH[0-9a-zA-Z]+/discussions/(DPH[0-9a-zA-Z]+))"[^>]*>([^<]+)<', html_txt):
            path, did, title = m.group(1), m.group(2), m.group(3).strip()
            disc_map[did] = {"path": path, "title": title}

    parse_board_discs(b7_html)
    # Try pages 1..6 if /boards/BPH0000007/1/ etc exist
    for pg in range(1, 10):
        for pat in [f"https://talk.planethunters.org/boards/BPH0000007/{pg}/", f"https://talk.planethunters.org/boards/BPH0000007/page/{pg}/"]:
            st_p, p_html, _ = fetch_url(pat)
            if st_p == 200 and len(p_html) > 2000:
                parse_board_discs(p_html)
                res.setdefault("BPH0000007_extra_pages_ok", []).append(pat)
                break

    res["BPH0000007_discussions_found"] = len(disc_map)

    # 2. Check volunteer user pages on talk.planethunters.org!
    for user in ["Dolorous_Edd", "Shellface", "zoo3hans", "ajamyajax", "libmar96", "shutcheon", "Martti", "daryll", "mase22"]:
        u_url = f"https://talk.planethunters.org/users/{user}/"
        st_u, u_html, _ = fetch_url(u_url)
        if st_u == 200:
            id_h, num_h = find_hits(u_html)
            u_discs = sorted(set(re.findall(r'/boards/BPH[0-9a-zA-Z]+/discussions/(DPH[0-9a-zA-Z]+)', u_html)))
            # Grab any links mentioning C16, C18, overlap, single, GO16015, GO18027
            k2_snips = []
            for m in re.finditer(r'(?:C16|C18|GO16015|GO18027|211904757|overlap|single[- ]transit)', u_html, re.IGNORECASE):
                s = max(0, m.start() - 100)
                e = min(len(u_html), m.end() + 100)
                k2_snips.append(re.sub(r'<[^>]+>', ' ', u_html[s:e]).replace("\n", " "))
            res["users"][user] = {
                "status": st_u,
                "len": len(u_html),
                "id_hits": id_h,
                "num_hits": num_h,
                "n_discussions_linked": len(u_discs),
                "k2_snips": k2_snips[:15],
                "discussion_ids_sample": u_discs[:40],
            }
            # Add C16/C18-era discussions (DPH0001...) to check!
            for did in u_discs:
                if did not in disc_map and did >= "DPH0001ici":
                    disc_map[did] = {"path": f"/boards/BPH0000007/discussions/{did}", "title": f"(from user {user})"}
        else:
            res["users"][user] = {"status": st_u}
        time.sleep(0.3)

    # 3. Inspect all discussions with C5/C16/C18/overlap/single/K2/proposal/transit in title OR ID >= DPH0001ici
    target_discs = {}
    for did, info in disc_map.items():
        t = info["title"]
        if re.search(r"C5|C16|C17|C18|C19|overlap|single|proposal|GO16|GO18|K2|Praesepe|from user", t, re.IGNORECASE) or did >= "DPH0001ici":
            target_discs[did] = info

    # Ensure key known threads are included
    for did, title in [
        ("DPH0001l71", "C16 K2 Finds"),
        ("DPH0001l84", "C18 K2 Finds"),
        ("DPH0001ien", "C17 - C18 overlap"),
        ("DPH0001l6i", "C15 K2 Finds"),
        ("DPH0001l5s", "C14 K2 Finds"),
        ("DPH0001ici", "C5 - C16 overlap targets"),
    ]:
        if did not in target_discs:
            target_discs[did] = {"path": f"/boards/BPH0000007/discussions/{did}", "title": title}

    for did, info in sorted(target_discs.items())[:45]:
        url = f"https://talk.planethunters.org{info['path']}/"
        st_d, d_html, trunc = fetch_url(url, max_bytes=3_000_000)
        if st_d == 200:
            # Strip HTML tags for clean text search
            title_m = re.search(r'<title>([^<]+)</title>', d_html)
            real_title = title_m.group(1).strip() if title_m else info["title"]
            # Check if thread has multiple pages in archive
            sub_pages = sorted(set(re.findall(rf'href="([^"]*{did}[^"]*)"', d_html)))
            times = re.findall(r'datetime="?([0-9T:\-Z]+)"?', d_html)
            id_h, num_h = find_hits(d_html)
            res["threads_scanned"][did] = {
                "title": real_title,
                "url": url,
                "len": len(d_html),
                "truncated": trunc,
                "n_comments": len(re.findall(r'class="comment"', d_html)),
                "date_min": min(times) if times else None,
                "date_max": max(times) if times else None,
                "sub_pages": sub_pages[:10],
                "id_hits": id_h,
                "num_hits": num_h,
            }
        else:
            res["threads_scanned"][did] = {"title": info["title"], "url": url, "status": st_d}
        time.sleep(0.25)

    return res


def audit_zooniverse_broader():
    out = {}
    headers = {
        "Accept": "application/vnd.api+json; version=1",
        "Content-Type": "application/json",
        "User-Agent": "bib75-novelty-audit",
    }
    # Search across key projects + global talk
    projects = {
        "exoplanet_explorers": "3757",
        "planet_hunters_tess": "7929",
        "eclipsing_binary_patrol": "22939",
        "planet_patrol": "12894",
    }
    queries = ["211904757", "175264879", "660995883467817472", "GO16015", "GO18027", "3301.96", "3453.28", "75.665"]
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
                            "title": s.get("title"),
                            "body": (s.get("body") or "")[:200],
                            "discussion_id": s.get("discussion_id"),
                        }
                        for s in searches[:5]
                    ],
                }
            else:
                out[pname][q] = {"status": st}
            time.sleep(0.25)
    return out


def audit_go_abstracts():
    out = {}
    urls = [
        "https://heasarc.gsfc.nasa.gov/docs/kepler/k2/approved-programs.html",
        "https://keplerscience.arc.nasa.gov/k2-approved-programs.html",
        "https://archive.stsci.edu/k2/approved_programs.html",
    ]
    for u in urls:
        st, txt, _ = fetch_url(u, max_bytes=1_000_000)
        if st == 200:
            hits = {}
            for code in ["GO16015", "GO18027"]:
                m = re.search(code, txt)
                if m:
                    s = max(0, m.start() - 200)
                    e = min(len(txt), m.end() + 1200)
                    hits[code] = re.sub(r"\s+", " ", txt[s:e])
            out[u] = {"status": st, "len": len(txt), "hits": hits}
        else:
            out[u] = {"status": st}
    # Also fetch actual proposal text PDFs/TXTs if plain .txt abstract exists on keplerscience/heasarc
    for code in ["GO16015", "GO18027"]:
        for base in [
            f"https://keplerscience.arc.nasa.gov/data/k2-programs/{code}.txt",
            f"https://heasarc.gsfc.nasa.gov/docs/kepler/k2/data/k2-programs/{code}.txt",
        ]:
            st, txt, _ = fetch_url(base, max_bytes=200_000)
            out[f"abstract_{code}_{base}"] = {
                "status": st,
                "len": len(txt) if st == 200 else 0,
                "preview": txt[:1500] if st == 200 else txt[:200],
                "has_211904757": "211904757" in txt if st == 200 else False,
            }
            if st == 200:
                break
    return out


def main():
    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
    report = {"generated_utc": datetime.now(timezone.utc).isoformat()}
    print("1/5 Auditing eumemic/exoplanets deep...")
    report["eumemic_deep"] = audit_eumemic_deep()
    print(f"  cand_dirs={report['eumemic_deep']['total_candidate_dirs']} dir_hits={report['eumemic_deep']['cand_dir_hits']} scanned={len(report['eumemic_deep']['scanned_files'])} id_hits={report['eumemic_deep']['total_id_hits']}")

    print("2/5 Auditing macrogrants/skydex delta & K2 slugs...")
    report["skydex_deep"] = audit_skydex_deep()
    print(f"  delta_commits={report['skydex_deep']['delta_commit_count']} delta_hits={len(report['skydex_deep']['delta_hits'])} k2_slugs={report['skydex_deep']['interesting_k2_slug_count']} k2_hits={len(report['skydex_deep']['scanned_k2_findings_hits'])}")

    print("3/5 Auditing colindm/exofinder web index...")
    report["exofinder_web"] = audit_exofinder_web()
    print(f"  web_scanned={report['exofinder_web']['web_files_scanned']} hits={len(report['exofinder_web']['hits'])}")

    print("4/5 Auditing Planet Hunters Talk (boards, pagination, volunteer users, C5/C16/C18 threads)...")
    report["planethunters_deep"] = audit_planethunters_deep()
    ph = report["planethunters_deep"]
    ph_hits = {k: len(v.get("id_hits", [])) for k, v in ph["threads_scanned"].items() if v.get("id_hits")}
    print(f"  boards={len(ph.get('board_links',[]))} discs_found={ph.get('BPH0000007_discussions_found')} threads_scanned={len(ph['threads_scanned'])} id_hit_threads={ph_hits}")

    print("5/5 Auditing Zooniverse broader & K2 GO proposal metadata...")
    report["zooniverse_broader"] = audit_zooniverse_broader()
    report["go_abstracts"] = audit_go_abstracts()

    with open(OUT_PATH, "w") as f:
        json.dump(report, f, indent=2)
    print(f"Wrote {OUT_PATH}")


if __name__ == "__main__":
    main()
