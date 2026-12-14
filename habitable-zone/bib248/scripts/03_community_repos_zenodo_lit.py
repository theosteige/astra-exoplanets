#!/usr/bin/env python3
"""03_community_repos_zenodo_lit.py
1. Quick Gaia DR4 static gaia_source + vari_summary retry, NEA TAP_SCHEMA check, & K2 GO8031/GO8056 metadata
2. Old Planet Hunters Talk (talk.planethunters.org): discover & scan Campaign 8 (C8) / K2 / single-transit threads + volunteer user pages
3. Zooniverse Talk API: project-scoped searches across 7 exoplanet/variable projects + tag checks
4. GitHub repos: macrogrants/skydex, colindm/exofinder, eumemic/exoplanets (metadata/trees/indexes/PRs/issues; ZERO flux/LC/images/transit times) + global GitHub search
5. Zenodo & H company (24033274 + latest version), ExoMiner++ (15466293), Lastovka (23504163), occulta (24440416), FBLS (24093964), PHANTOM records, & direct ID queries
6. Global bibliographic APIs (OpenAlex, Crossref, DataCite, arXiv API) for all aliases (incl. SIPS J0105-0119, PM I01057-0119) + Vanderburg K2 page + 16 K2 C8/TESS arXiv source tarball scans

STRICT POLICY: Metadata, static catalogs, and bibliography ONLY. Single-threaded, portable relative paths.
"""
import gzip
import html as htmllib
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
from datetime import datetime, timezone
from pathlib import Path

OUT_DIR = Path("./bib248/data")
OUT_DIR.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "bib248-prior-art-audit/1.0 (metadata-only bibliographic check)"}
CTX = ssl.create_default_context()

TIC_ID = "248342667"
EPIC_ID = "220166618"
GAIA_ID = "2533034551400953728"
TWOMASS = "01054507-0119550"
SIPS_ID = "0105-0119"
PM_ID = "I01057-0119"
UCAC4_ID = "444-001349"
WISE_ID = "010545.21-011955.4"

NEIGHBOR_EPICS = ["220166704", "220166801", "220166326", "220166847", "220166209"]
NEIGHBOR_TICS = ["248342668", "248342666", "610752644", "610752638", "610752643"]

TARGET_PATTERNS = [
    EPIC_ID, TIC_ID, GAIA_ID, TWOMASS, WISE_ID, UCAC4_ID,
    "SIPS J0105-0119", "SIPS 0105-0119", "PM I01057-0119", "PM_I01057-0119",
    "AP J01054507-0119550", "2M01054507-0119550",
] + NEIGHBOR_EPICS + NEIGHBOR_TICS

TARGET_RE = re.compile("|".join(re.escape(p) for p in TARGET_PATTERNS), re.IGNORECASE)
CHECK_IDS = [EPIC_ID, TIC_ID, GAIA_ID, TWOMASS, "SIPS J0105-0119", "PM I01057-0119"] + NEIGHBOR_EPICS[:3] + NEIGHBOR_TICS[:3]

BAD_FILE_RE = re.compile(
    r"(?:lightcurve|light_curve|_lc\b|/lc/|flux|pixel|tpf|ffi|spec|rv_|rvs|epoch_phot|"
    r"transit_time|transits_predicted|predicted_transit|ephem|schedule|ttv|o_minus_c|transit_windows|"
    r"\.(?:png|jpg|jpeg|gif|svg|webp|pdf|mp4|webm|fits|fit|npy|npz|h5|hdf5|parquet|pkl|pickle|woff2?)$)",
    re.IGNORECASE,
)
TAB_EXTS = (".csv", ".tsv", ".txt", ".dat", ".tbl", ".json", ".md", ".tex")


def fetch_bytes(url, headers=None, timeout=45, max_bytes=25_000_000):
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
        return r.status, b"".join(chunks)


def fetch_text(url, headers=None, timeout=40, max_bytes=5_000_000):
    try:
        st, raw = fetch_bytes(url, headers=headers, timeout=timeout, max_bytes=max_bytes)
        return st, raw.decode("utf-8", errors="replace")
    except urllib.error.HTTPError as e:
        return e.code, e.read().decode("utf-8", errors="replace")[:400]
    except Exception as e:
        return 0, str(e)


def fetch_json(url, headers=None, timeout=35):
    st, txt = fetch_text(url, headers=headers, timeout=timeout, max_bytes=10_000_000)
    if st == 200:
        try:
            return st, json.loads(txt)
        except Exception as e:
            return st, {"parse_error": str(e), "preview": txt[:200]}
    return st, {"error": txt[:300]}


def find_hits(text, max_hits=20):
    hits = []
    for m in TARGET_RE.finditer(text):
        s = max(0, m.start() - 160)
        e = min(len(text), m.end() + 160)
        hits.append({"match": m.group(0), "snippet": re.sub(r'\s+', ' ', text[s:e]).strip()})
        if len(hits) >= max_hits:
            break
    return hits


def step1_gaia_nea_go_cleanup():
    print("[1/6] Gaia DR4 static gaia_source + vari_summary single-row check, NEA TAP_SCHEMA, & K2 GO8031/GO8056...")
    out = {"gaiadr4_gaia_source": None, "gaiadr4_vari_summary": None, "nea_k2_tables": None, "k2_go_proposals": {}}
    ep = "https://gea.esac.esa.int/tap-server/tap/sync"

    def gaia_tap(adql):
        payload = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql}).encode()
        req = urllib.request.Request(ep, data=payload, headers={**HEADERS, "Content-Type": "application/x-www-form-urlencoded"})
        with urllib.request.urlopen(req, timeout=60, context=CTX) as r:
            d = json.loads(r.read().decode("utf-8", errors="replace"))
        cols = [c["name"] for c in d.get("metadata", [])]
        return [dict(zip(cols, row)) for row in d.get("data", [])]

    try:
        rows = gaia_tap(f"SELECT source_id, designation, ref_epoch, ra, dec, parallax, parallax_error, pmra, pmdec, ruwe, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, phot_variable_flag, non_single_star, duplicated_source, astrometric_excess_noise, astrometric_excess_noise_sig, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude FROM gaiadr4.gaia_source WHERE source_id = {GAIA_ID}")
        out["gaiadr4_gaia_source"] = rows
        print(f"  gaiadr4.gaia_source: {rows}")
    except Exception as e:
        out["gaiadr4_gaia_source"] = {"error": str(e)}
        print(f"  gaiadr4.gaia_source ERR: {str(e)[:150]}")

    try:
        rows = gaia_tap(f"SELECT * FROM gaiadr4.vari_summary WHERE source_id = {GAIA_ID}")
        clean = [{k: v for k, v in r.items() if "rv" not in k.lower() and "radial_vel" not in k.lower()} for r in rows]
        out["gaiadr4_vari_summary"] = clean
        print(f"  gaiadr4.vari_summary: {json.dumps(clean)[:350]}")
    except Exception as e:
        out["gaiadr4_vari_summary"] = {"error": str(e)}
        print(f"  gaiadr4.vari_summary ERR: {str(e)[:150]}")

    # Check NEA TAP_SCHEMA for K2 tables
    try:
        q = "SELECT table_name, description FROM TAP_SCHEMA.tables WHERE table_name LIKE '%k2%' OR table_name LIKE '%toi%'"
        st, rows = fetch_json("https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=" + urllib.parse.quote(q) + "&format=json")
        out["nea_k2_tables"] = rows if st == 200 else {"status": st, "detail": rows}
        print(f"  NEA K2/TOI tables: {[r.get('table_name') for r in rows] if isinstance(rows, list) else rows}")
    except Exception as e:
        out["nea_k2_tables"] = {"error": str(e)}

    # Check K2 GO8031 and GO8056 proposal metadata via NASA K2 campaign 8 approved programs / GitHub / OpenAlex
    for url in [
        "https://keplerscience.arc.nasa.gov/k2-approved-programs.html",
        "https://heasarc.gsfc.nasa.gov/docs/kepler/k2/k2-approved-programs.html",
        "https://heasarc.gsfc.nasa.gov/docs/kepler/k2/approved-programs.html",
        "https://raw.githubusercontent.com/KeplerGO/KeplerScienceWebsite/master/content/pages/k2-approved-programs.md",
        "https://raw.githubusercontent.com/KeplerGO/KeplerScienceWebsite/master/content/data/k2-programs/GO8031.txt",
        "https://raw.githubusercontent.com/KeplerGO/KeplerScienceWebsite/master/content/data/k2-programs/GO8056.txt",
        "https://raw.githubusercontent.com/KeplerGO/KeplerScienceWebsite/master/content/data/k2-c8-programs.csv",
    ]:
        st, txt = fetch_text(url, timeout=20, max_bytes=1_000_000)
        if st == 200:
            if "GO8031" in url or "GO8056" in url:
                out["k2_go_proposals"][url] = txt[:1500]
                print(f"  Fetched {url.split('/')[-1]}: {txt[:160].replace(chr(10), ' ')}")
            else:
                hits = {}
                for pid in ("GO8031", "GO8056"):
                    m = re.search(pid, txt)
                    if m:
                        s = max(0, m.start() - 100)
                        e = min(len(txt), m.end() + 500)
                        hits[pid] = re.sub(r'\s+', ' ', htmllib.unescape(re.sub(r'<[^>]+>', ' ', txt[s:e]))).strip()
                if hits:
                    out["k2_go_proposals"][url] = hits
                    print(f"  K2 GO hits in {url}: {list(hits.keys())}")
    (OUT_DIR / "03_gaia_nea_go_cleanup.json").write_text(json.dumps(out, indent=2))
    return out


def step2_planethunters_c8():
    print("[2/6] Auditing old Planet Hunters Talk (talk.planethunters.org) for K2 Campaign 8 (C8) threads & volunteers...")
    res = {"boards": [], "c8_discussions": {}, "users_checked": {}, "all_hits": []}
    st_b, b_html = fetch_text("https://talk.planethunters.org/boards/", timeout=20)
    if st_b == 200:
        res["boards"] = re.findall(r'href="(/boards/BPH[0-9a-zA-Z]+/?)"[^>]*>([^<]+)<', b_html)

    disc_map = {}
    def collect_discs(html_txt):
        for m in re.finditer(r'href="(/boards/BPH[0-9a-zA-Z]+/discussions/(DPH[0-9a-zA-Z]+)/?)"[^>]*>([^<]+)<', html_txt):
            path, did, title = m.group(1), m.group(2), htmllib.unescape(m.group(3)).strip()
            disc_map[did] = {"path": path.rstrip("/"), "title": title}

    # Fetch BPH0000007 (K2 / Interesting Transits board) pages 1..15 to catch C8 era (2016)!
    st_7, b7 = fetch_text("https://talk.planethunters.org/boards/BPH0000007/", timeout=20)
    if st_7 == 200:
        collect_discs(b7)
        for pg in range(2, 16):
            st_p, ph = fetch_text(f"https://talk.planethunters.org/boards/BPH0000007/?page={pg}", timeout=15)
            if st_p == 200 and len(ph) > 2000:
                prev_n = len(disc_map)
                collect_discs(ph)
                if len(disc_map) == prev_n and pg > 3:
                    break
            else:
                break
            time.sleep(0.15)

    # Check active K2 volunteer user pages for C8 thread links
    for user in ["Dolorous_Edd", "Shellface", "zoo3hans", "ajamyajax", "libmar96", "shutcheon", "Martti", "daryll", "mase22"]:
        st_u, u_html = fetch_text(f"https://talk.planethunters.org/users/{user}/", timeout=20, max_bytes=3_000_000)
        if st_u == 200:
            hits = find_hits(u_html)
            u_discs = re.findall(r'href="(/boards/BPH[0-9a-zA-Z]+/discussions/(DPH[0-9a-zA-Z]+)/?)"[^>]*>([^<]*)<', u_html)
            for path, did, title in u_discs:
                if did not in disc_map:
                    disc_map[did] = {"path": path.rstrip("/"), "title": htmllib.unescape(title).strip() or f"(from {user})"}
            res["users_checked"][user] = {"status": st_u, "len": len(u_html), "hits": hits, "n_discs": len(u_discs)}
            if hits:
                res["all_hits"].append({"source": f"user:{user}", "hits": hits})
                print(f"  *** PH USER HIT ({user}): {hits[:2]}")
        else:
            res["users_checked"][user] = {"status": st_u}
        time.sleep(0.15)

    # Filter discussions relevant to C8 / K2 / single transits / M-dwarfs / EPIC 2201
    c8_re = re.compile(r"\bc8\b|campaign\s*8|k2\s*(?:finds|cand|single|transit|overlap|list|eb|m-?dwarf)|single[- ]transit|22016", re.IGNORECASE)
    selected = {did: info for did, info in disc_map.items() if c8_re.search(info["title"])}
    print(f"  PH Talk BPH0000007 + users: {len(disc_map)} total discussions discovered, {len(selected)} C8/K2-relevant selected")

    for did, info in sorted(selected.items())[:35]:
        u = f"https://talk.planethunters.org{info['path']}/"
        st_d, d_html = fetch_text(u, timeout=20, max_bytes=3_000_000)
        if st_d == 200:
            hits = find_hits(d_html)
            p_links = sorted(set(re.findall(rf'href="([^"]*{did}[^"]*page=\d+[^"]*)"', d_html, flags=re.I)))
            pages_checked = 1
            for pl in p_links[:15]:
                pu = pl if pl.startswith("http") else "https://talk.planethunters.org" + pl
                st_p, p_html = fetch_text(pu, timeout=15, max_bytes=3_000_000)
                if st_p == 200:
                    pages_checked += 1
                    hits.extend(find_hits(p_html))
            res["c8_discussions"][did] = {
                "title": info["title"], "url": u, "pages_checked": pages_checked,
                "len_p1": len(d_html), "hit_count": len(hits), "hits": hits[:10],
            }
            if hits:
                res["all_hits"].append({"source": f"thread:{did}", "title": info["title"], "hits": hits[:10]})
                print(f"  *** PH THREAD HIT {did} ({info['title'][:50]}): {hits[:2]}")
        else:
            res["c8_discussions"][did] = {"title": info["title"], "url": u, "status": st_d}
        time.sleep(0.15)

    (OUT_DIR / "03_planethunters_c8.json").write_text(json.dumps(res, indent=2))
    print(f"  PH Talk complete: {len(res['c8_discussions'])} threads scanned, total hits={len(res['all_hits'])}")
    return res


def step3_zooniverse():
    print("[3/6] Auditing Zooniverse Talk across 7 exoplanet/variable projects + tags...")
    z_hdrs = {"Accept": "application/vnd.api+json; version=1"}
    slugs = [
        "ianc2/exoplanet-explorers",
        "nora-dot-eisner/planet-hunters-tess",
        "vbkostov/eclipsing-binary-patrol",
        "marckuchner/planet-patrol",
        "ajnorton/superwasp-variable-stars",
        "mschwamb/planet-hunters-ngts",
        "hughdickinson/superwasp-black-hole-hunters",
    ]
    projects = {}
    for slug in slugs:
        st, d = fetch_json(f"https://www.zooniverse.org/api/projects?slug={urllib.parse.quote(slug)}", headers=z_hdrs, timeout=20)
        if st == 200 and d.get("projects"):
            p = d["projects"][0]
            projects[slug] = {"id": p["id"], "display_name": p.get("display_name")}
        else:
            projects[slug] = {"status": st}
    # Ensure Planet Patrol (12894) is included if slug differs
    if "id" not in projects.get("marckuchner/planet-patrol", {}):
        projects["planet-patrol"] = {"id": "12894", "display_name": "Planet Patrol"}

    terms = [EPIC_ID, TIC_ID, GAIA_ID, TWOMASS, "SIPS J0105-0119", "248342668", "248342666"]
    out = {"projects": projects, "searches": {}, "tags": {}, "total_hits": 0}
    for slug, info in projects.items():
        pid = info.get("id")
        if not pid:
            continue
        out["searches"][slug] = {}
        for t in terms:
            u = f"https://talk.zooniverse.org/searches?section=project-{pid}&query={urllib.parse.quote(t)}&types[]=comments&types[]=discussions&page_size=20"
            st, d = fetch_json(u, headers=z_hdrs, timeout=20)
            if st == 200 and isinstance(d, dict):
                hits = d.get("searches", [])
                out["searches"][slug][t] = {"count": len(hits), "hits": hits[:10]}
                if hits:
                    out["total_hits"] += len(hits)
                    print(f"  *** ZOONIVERSE HIT {slug} '{t}': {len(hits)} hits!")
            else:
                out["searches"][slug][t] = {"status": st}
            time.sleep(0.1)

    for tag in [EPIC_ID, f"epic-{EPIC_ID}", TIC_ID, f"tic-{TIC_ID}"]:
        st, d = fetch_json(f"https://talk.zooniverse.org/tags/popular?name={urllib.parse.quote(tag)}", headers=z_hdrs, timeout=20)
        out["tags"][tag] = d if st == 200 else {"status": st}

    (OUT_DIR / "03_zooniverse_audit.json").write_text(json.dumps(out, indent=2))
    print(f"  Zooniverse complete: {len(projects)} projects, total_hits={out['total_hits']}")
    return out


def step4_github_repos():
    print("[4/6] Auditing macrogrants/skydex, colindm/exofinder, eumemic/exoplanets, & global GitHub search...")
    gh_hdrs = {"Accept": "application/vnd.github+json"}
    out = {"repos": {}, "global_search": {}}

    for repo in ["macrogrants/skydex", "colindm/exofinder", "eumemic/exoplanets"]:
        rinfo = {"repo": repo}
        st, info = fetch_json(f"https://api.github.com/repos/{repo}", headers=gh_hdrs)
        rinfo["status"] = st
        if st == 200 and isinstance(info, dict):
            rinfo["pushed_at"] = info.get("pushed_at")
            rinfo["default_branch"] = info.get("default_branch", "main")
            st_c, commits = fetch_json(f"https://api.github.com/repos/{repo}/commits?per_page=5", headers=gh_hdrs)
            head = commits[0]["sha"] if st_c == 200 and isinstance(commits, list) and commits else rinfo["default_branch"]
            rinfo["head_sha"] = head
            rinfo["latest_commits"] = [
                {"sha": c["sha"][:10], "date": c["commit"]["committer"]["date"], "msg": c["commit"]["message"].splitlines()[0][:140]}
                for c in (commits if isinstance(commits, list) else [])
            ]
            st_t, tree_d = fetch_json(f"https://api.github.com/repos/{repo}/git/trees/{head}?recursive=1", headers=gh_hdrs)
            tree = tree_d.get("tree", []) if st_t == 200 and isinstance(tree_d, dict) else []
            rinfo["tree_count"] = len(tree)
            rinfo["tree_truncated"] = tree_d.get("truncated") if isinstance(tree_d, dict) else None
            path_hits = [it["path"] for it in tree if it.get("type") == "blob" and TARGET_RE.search(it["path"])]
            rinfo["path_hits"] = path_hits

            # Scan safe index/README/web/results metadata files (skipping forbidden lightcurve/image/transit-time paths)
            to_scan = []
            for it in tree:
                if it.get("type") != "blob" or it.get("size", 0) > 2_500_000:
                    continue
                p = it["path"]
                low = p.lower()
                if BAD_FILE_RE.search(p):
                    continue
                if repo == "macrogrants/skydex":
                    if low in ("readme.md", "findings/_timestamps.json") or (low.startswith("findings/") and re.search(r"24834|22016|c8|s42|0105|sips", low)):
                        to_scan.append(p)
                elif repo == "colindm/exofinder":
                    if low in ("readme.md",) or (low.startswith(("web/", "candidates/", "checked/", "reviews/")) and low.endswith((".md", ".csv", ".tsv", ".json", ".txt", ".html", ".js"))):
                        to_scan.append(p)
                elif repo == "eumemic/exoplanets":
                    if low in ("readme.md", "reviewing.md") or (low.startswith(("results_public/", "site/", "validation/")) and low.endswith((".md", ".csv", ".tsv", ".json", ".txt", ".html", ".js"))):
                        to_scan.append(p)
            scanned = []
            total_hits = 0
            for p in to_scan[:50]:
                raw_url = f"https://raw.githubusercontent.com/{repo}/{head}/{urllib.parse.quote(p)}"
                st_f, txt = fetch_text(raw_url, timeout=25, max_bytes=3_000_000)
                if st_f == 200:
                    h = find_hits(txt)
                    total_hits += len(h)
                    scanned.append({"path": p, "len": len(txt), "hits": h})
                    if h:
                        print(f"  *** GITHUB FILE HIT {repo}/{p}: {h[:2]}")
            rinfo["files_scanned_count"] = len(scanned)
            rinfo["files_with_hits"] = [x for x in scanned if x["hits"]]
            rinfo["total_content_hits"] = total_hits

            # Check recent 50 issues & PRs
            st_i, issues = fetch_json(f"https://api.github.com/repos/{repo}/issues?state=all&per_page=50", headers=gh_hdrs)
            ihits = []
            if st_i == 200 and isinstance(issues, list):
                for iss in issues:
                    blob = f"{iss.get('title','')} {iss.get('body') or ''}"
                    if TARGET_RE.search(blob):
                        ihits.append({"number": iss.get("number"), "title": iss.get("title"), "url": iss.get("html_url")})
                rinfo["issues_prs_checked"] = len(issues)
            rinfo["issue_pr_hits"] = ihits
            print(f"  {repo} (HEAD {head[:8]}, pushed {rinfo['pushed_at']}): tree={len(tree)}, path_hits={len(path_hits)}, scanned={len(scanned)}, content_hits={total_hits}, issue_hits={len(ihits)}")
        out["repos"][repo] = rinfo
        time.sleep(0.4)

    for kind in ("repositories", "issues"):
        for q in [TIC_ID, EPIC_ID, GAIA_ID, TWOMASS, '"SIPS J0105-0119"']:
            st, d = fetch_json(f"https://api.github.com/search/{kind}?q={urllib.parse.quote(q)}&per_page=10", headers=gh_hdrs)
            key = f"{kind}:{q}"
            if st == 200 and isinstance(d, dict):
                out["global_search"][key] = {
                    "total_count": d.get("total_count", 0),
                    "items": [{"name": it.get("full_name") or it.get("html_url"), "title": it.get("title") or it.get("description")} for it in d.get("items", [])[:5]],
                }
                if d.get("total_count", 0) > 0:
                    print(f"  GitHub {key}: total={d['total_count']}")
            else:
                out["global_search"][key] = {"status": st}
            time.sleep(1.2)

    (OUT_DIR / "03_github_repos_audit.json").write_text(json.dumps(out, indent=2))
    return out


def step5_zenodo_h_exominer():
    print("[5/6] Auditing Zenodo: H company (24033274 + latest), ExoMiner++ (15466293), Lastovka (23504163), occulta, FBLS, PHANTOM, & direct ID queries...")
    out = {"direct_queries": {}, "exominer_plusplus": [], "known_records": [], "phantom_records": {"count": 0, "hits": []}, "file_hits": []}

    # 1. Direct Zenodo REST queries
    for q in [f'"{TIC_ID}"', f'"{EPIC_ID}"', f'"{GAIA_ID}"', f'"{TWOMASS}"', '"SIPS J0105-0119"', '"GO8031" OR "GO8056"']:
        st, d = fetch_json(f"https://zenodo.org/api/records?q={urllib.parse.quote(q)}&size=15", timeout=25)
        if st == 200 and isinstance(d, dict):
            hits = d.get("hits", {}).get("hits", [])
            out["direct_queries"][q] = {
                "total": d.get("hits", {}).get("total"),
                "items": [{"id": h.get("id"), "doi": h.get("doi"), "date": h.get("metadata", {}).get("publication_date"), "title": h.get("metadata", {}).get("title")} for h in hits],
            }
            if hits:
                print(f"  *** ZENODO DIRECT HIT {q}: total={d.get('hits', {}).get('total')} -> {out['direct_queries'][q]['items'][:2]}")
        else:
            out["direct_queries"][q] = {"status": st}
        time.sleep(0.2)

    # 2. Check H company (24033274) and resolve latest version if newer exists!
    known_ids = [
        ("24033274", "H_company_catalog"),
        ("23504163", "Lastovka_TESS_faint_star"),
        ("24440416", "occulta"),
        ("24093964", "FBLS"),
        ("23609657", "Zenodo_23609657"),
        ("15660705", "Zenodo_15660705"),
    ]
    seen_rids = set()
    idx = 0
    while idx < len(known_ids):
        rid, label = known_ids[idx]
        idx += 1
        if rid in seen_rids:
            continue
        seen_rids.add(rid)
        st, rec = fetch_json(f"https://zenodo.org/api/records/{rid}", timeout=25)
        if st != 200 or not isinstance(rec, dict):
            out["known_records"].append({"id": rid, "label": label, "status": st})
            continue
        # Check if a newer version exists via links.latest!
        latest_url = rec.get("links", {}).get("latest", "")
        m_lat = re.search(r'/records/(\d+)', latest_url)
        if m_lat and m_lat.group(1) not in seen_rids:
            known_ids.append((m_lat.group(1), f"{label}_LATEST"))
        meta = rec.get("metadata", {})
        rec_info = {
            "id": rid, "label": label, "doi": rec.get("doi"), "conceptdoi": rec.get("conceptdoi"),
            "date": meta.get("publication_date"), "title": meta.get("title"),
            "latest_link": latest_url, "files_scanned": [],
        }
        # Scan safe tabular/zip files only (ZERO flux/LC/images/PDFs!)
        for f in rec.get("files", []):
            fn = f.get("key", "")
            fl = fn.lower()
            sz = f.get("size", 0)
            if sz == 0 or sz > 20_000_000 or BAD_FILE_RE.search(fn):
                rec_info["files_scanned"].append({"file": fn, "skipped": "size_or_policy", "size": sz})
                continue
            if fl.endswith(TAB_EXTS):
                st_f, txt = fetch_text(f["links"]["self"], timeout=45, max_bytes=20_000_000)
                if st_f == 200:
                    hits = [c for c in CHECK_IDS if c in txt]
                    rec_info["files_scanned"].append({"file": fn, "lines": txt.count("\n") + 1, "hits": hits})
                    if hits:
                        out["file_hits"].append({"rid": rid, "label": label, "file": fn, "hits": hits})
                        print(f"  *** ZENODO FILE HIT {rid} ({label})/{fn}: {hits}")
            elif fl.endswith(".zip"):
                try:
                    _, zb = fetch_bytes(f["links"]["self"], timeout=45, max_bytes=20_000_000)
                    with zipfile.ZipFile(io.BytesIO(zb)) as zf:
                        ntab, zhits = 0, []
                        for zi in zf.infolist():
                            zl = zi.filename.lower()
                            if zi.is_dir() or zi.file_size > 10_000_000 or BAD_FILE_RE.search(zi.filename) or not zl.endswith(TAB_EXTS):
                                continue
                            ntab += 1
                            txt = zf.read(zi).decode("utf-8", "replace")
                            h = [c for c in CHECK_IDS if c in txt]
                            if h:
                                zhits.append({"member": zi.filename, "hits": h})
                                out["file_hits"].append({"rid": rid, "label": label, "file": f"{fn}::{zi.filename}", "hits": h})
                        rec_info["files_scanned"].append({"file": fn, "zip_tab_scanned": ntab, "hits": zhits})
                        if zhits:
                            print(f"  *** ZENODO ZIP HIT {rid} ({label})/{fn}: {zhits}")
                except Exception as e:
                    rec_info["files_scanned"].append({"file": fn, "error": str(e)[:120]})
        out["known_records"].append(rec_info)
        print(f"  Zenodo {rid} ({label}, {rec_info['date']}): {len(rec_info['files_scanned'])} files checked")

    # 3. Stream-scan ExoMiner++ (Zenodo 15466293) CSVs for TIC 248342667 & neighbor TICs!
    try:
        st, rec = fetch_json("https://zenodo.org/api/records/15466293", timeout=30)
        if st == 200 and isinstance(rec, dict):
            for f in rec.get("files", []):
                if f["key"].endswith(".csv"):
                    req = urllib.request.Request(f["links"]["self"], headers=HEADERS)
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
                        out["file_hits"].append({"rid": "15466293", "label": "ExoMiner++", "file": f["key"], "hits": hits})
                        print(f"    *** EXOMINER++ HIT: {hits[:3]}")
    except Exception as e:
        out["exominer_plusplus"].append({"error": str(e)})

    # 4. Check PHANTOM Candidate Zenodo records (titles/descriptions/filenames)
    for page in range(1, 5):
        st, d = fetch_json(f"https://zenodo.org/api/records?q={urllib.parse.quote('PHANTOM Candidate')}&size=50&page={page}&sort=mostrecent", timeout=25)
        if st != 200 or not isinstance(d, dict):
            break
        hl = d.get("hits", {}).get("hits", [])
        if not hl:
            break
        out["phantom_records"]["count"] += len(hl)
        for h in hl:
            title = h.get("metadata", {}).get("title") or ""
            desc = h.get("metadata", {}).get("description") or ""
            files = " ".join(f.get("key", "") for f in h.get("files", [])[:10])
            blob = f"{title} {desc} {files}"
            for cid in CHECK_IDS:
                if cid in blob:
                    out["phantom_records"]["hits"].append({"id": h.get("id"), "doi": h.get("doi"), "title": title, "matched": cid})
                    print(f"  *** PHANTOM HIT {h.get('doi')}: {title} ({cid})")
        if len(hl) < 50:
            break
        time.sleep(0.2)
    print(f"  PHANTOM Candidate records checked: {out['phantom_records']['count']}, hits={len(out['phantom_records']['hits'])}")

    (OUT_DIR / "03_zenodo_h_exominer.json").write_text(json.dumps(out, indent=2))
    return out


def step6_biblio_and_arxiv():
    print("[6/6] Auditing OpenAlex, Crossref, DataCite, arXiv API, Vanderburg K2 page, & 16 K2 C8/TESS arXiv source tarballs...")
    out = {"openalex": {}, "crossref": {}, "datacite": {}, "arxiv_api": {}, "vanderburg": {}, "arxiv_fulltext": {}}

    terms = [
        f"EPIC {EPIC_ID}", EPIC_ID, f"TIC {TIC_ID}", TIC_ID, GAIA_ID,
        TWOMASS, "SIPS J0105-0119", "PM I01057-0119", f"UCAC4 {UCAC4_ID}", WISE_ID,
        "GO8031", "GO8056",
    ]
    for t in terms:
        st, d = fetch_json(f"https://api.openalex.org/works?search={urllib.parse.quote(t)}&per-page=5", timeout=20)
        if st == 200 and isinstance(d, dict):
            cnt = d.get("meta", {}).get("count", 0)
            items = [{"year": w.get("publication_year"), "doi": w.get("doi"), "title": w.get("title")} for w in d.get("results", [])[:5]]
            out["openalex"][t] = {"count": cnt, "items": items}
            if cnt > 0 and t not in ("GO8031", "GO8056"):
                print(f"  OpenAlex '{t}': count={cnt} -> {items[:2]}")
        else:
            out["openalex"][t] = {"status": st}

        st, d = fetch_json(f"https://api.crossref.org/works?query={urllib.parse.quote(f'\"{t}\"')}&rows=5", timeout=20)
        if st == 200 and isinstance(d, dict):
            cnt = d.get("message", {}).get("total-results", 0)
            items = [{"doi": w.get("DOI"), "title": (w.get("title") or [""])[0][:100]} for w in d.get("message", {}).get("items", [])]
            out["crossref"][t] = {"count": cnt, "items": items}
            if cnt > 0:
                print(f"  Crossref '\"{t}\"': count={cnt} -> {items[:2]}")
        else:
            out["crossref"][t] = {"status": st}

        st, d = fetch_json(f"https://api.datacite.org/dois?query={urllib.parse.quote(f'\"{t}\"')}&page[size]=5", timeout=20)
        if st == 200 and isinstance(d, dict):
            cnt = d.get("meta", {}).get("total", 0)
            items = [{"doi": w.get("id"), "title": (w.get("attributes", {}).get("titles") or [{}])[0].get("title", "")[:100]} for w in d.get("data", [])]
            out["datacite"][t] = {"count": cnt, "items": items}
            if cnt > 0:
                print(f"  DataCite '\"{t}\"': count={cnt} -> {items[:2]}")
        else:
            out["datacite"][t] = {"status": st}

        st, xml = fetch_text(f"https://export.arxiv.org/api/query?search_query=all:%22{urllib.parse.quote(t)}%22&max_results=5", timeout=20)
        if st == 200:
            entries = re.findall(r'<entry>.*?<title>(.*?)</title>.*?</entry>', xml, flags=re.S)
            out["arxiv_api"][t] = {"count": len(entries), "titles": [re.sub(r'\s+', ' ', e).strip() for e in entries]}
            if entries:
                print(f"  arXiv API '{t}': {len(entries)} hits -> {out['arxiv_api'][t]['titles']}")
        else:
            out["arxiv_api"][t] = {"status": st}
        time.sleep(0.15)

    # Vanderburg K2 public candidate list (metadata HTML only)
    for u in ["https://lweb.cfa.harvard.edu/~avanderb/k2.html", "https://www.cfa.harvard.edu/~avanderb/k2.html"]:
        st, txt = fetch_text(u, timeout=20)
        if st == 200:
            hits = [c for c in CHECK_IDS if c in txt]
            out["vanderburg"][u] = {"len": len(txt), "hits": hits}
            print(f"  Vanderburg K2 page ({u}): len={len(txt)}, hits={hits}")
            break
        else:
            out["vanderburg"][u] = {"status": st}

    # In-memory arXiv source tarball scan for key K2 C8, M-dwarf, single-transit, & TESS papers
    papers = [
        ("1703.07416", "Dressing+2017 K2 C1-C8 M-dwarf candidates"),
        ("1710.05400", "Petigura+2018 K2 C5-C8 planet candidates"),
        ("1802.05277", "Mayo+2018 K2 C0-C10 planet candidates"),
        ("1810.02350", "LaCourse+2019 K2 single transit candidates"),
        ("1810.04074", "Livingston+2018 K2 C5-C8 validated/candidates"),
        ("1901.07072", "Dattilo+2019 AstroNet-K2 candidates/TCEs"),
        ("1904.01031", "Dressing+2019 K2 M-dwarf characterization"),
        ("1907.10806", "Kruse+2019 K2 C0-C8 EVEREST PCs & EBs"),
        ("2001.07727", "Cloutier & Menou 2020 K2 M-dwarf planets"),
        ("2008.05749", "del Ser+2020 TFAW Survey I"),
        ("2010.02944", "Eisner+2021 Planet Hunters TESS II"),
        ("2108.05900", "Zink+2021 Scaling K2 IV (C1-C18)"),
        ("2202.03456", "Kunimoto+2022 TESS Faint-Star Search"),
        ("2203.02087", "Christiansen+2022 Scaling K2 V"),
        ("2204.07065", "Kristiansen+2022 Visual Survey Group"),
        ("2305.13426", "Incha+2023 VSG K2 single transits"),
    ]
    arx_terms = [EPIC_ID, TIC_ID, GAIA_ID, TWOMASS, "0105-0119", "I01057-0119"] + NEIGHBOR_EPICS[:3]
    for aid, desc in papers:
        try:
            _, raw = fetch_bytes(f"https://arxiv.org/e-print/{aid}", timeout=45, max_bytes=30_000_000)
            hits, n_files = [], 0
            try:
                with tarfile.open(fileobj=io.BytesIO(raw), mode="r:*") as tf:
                    for m in tf.getmembers():
                        if not m.isfile() or m.size > 12_000_000:
                            continue
                        if not m.name.lower().endswith((".tex", ".tbl", ".txt", ".dat", ".csv", ".tsv", ".bbl", ".bib", ".inc", ".tab")):
                            continue
                        n_files += 1
                        txt = tf.extractfile(m).read().decode("utf-8", "replace")
                        for t in arx_terms:
                            if t in txt:
                                idx = txt.find(t)
                                hits.append({"file": m.name, "term": t, "snippet": txt[max(0, idx-100):idx+150].replace("\n", " ")})
            except tarfile.ReadError:
                try:
                    txt = gzip.decompress(raw).decode("utf-8", "replace")
                except Exception:
                    txt = raw.decode("utf-8", "replace")
                n_files = 1
                for t in arx_terms:
                    if t in txt:
                        idx = txt.find(t)
                        hits.append({"file": "single", "term": t, "snippet": txt[max(0, idx-100):idx+150].replace("\n", " ")})
            out["arxiv_fulltext"][aid] = {"desc": desc, "files_scanned": n_files, "hits": hits}
            if hits:
                print(f"  *** ARXIV FULLTEXT HIT {aid} ({desc}): {hits[:2]}")
            else:
                print(f"  0   arXiv:{aid} ({desc}) [{n_files} files]")
        except Exception as e:
            out["arxiv_fulltext"][aid] = {"desc": desc, "error": str(e)[:120]}
            print(f"  ERR arXiv:{aid}: {str(e)[:100]}")
        time.sleep(0.3)

    (OUT_DIR / "03_biblio_and_arxiv.json").write_text(json.dumps(out, indent=2))
    return out


def main():
    step1_gaia_nea_go_cleanup()
    step2_planethunters_c8()
    step3_zooniverse()
    step4_github_repos()
    step5_zenodo_h_exominer()
    step6_biblio_and_arxiv()
    print("\nScript 03 complete.")


if __name__ == "__main__":
    main()
