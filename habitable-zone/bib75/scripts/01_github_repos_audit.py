#!/usr/bin/env python3
"""
Audit public GitHub repositories (eumemic/exoplanets, macrogrants/skydex,
colindm/exofinder, plus GitHub repo/issue search) strictly via GitHub REST API
and raw safe text/catalog metadata files.

Policy:
- NO git CLI calls.
- NO downloads of light curves, flux arrays, pixels, spectra, images, RVs,
  Gaia epoch data, or individual measured transit-time (O-C/TTV) lists.
- Portable relative paths only (writes to ./bib75/data/).
"""

import json
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone

OUT_PATH = os.path.join("bib75", "data", "01_github_repos_audit.json")

TARGET_PATTERNS = [
    "211904757",
    "175264879",
    "660995883467817472",
    "08403514+1847490",
    "084035.18+184748.0",
    "08405+1847",
    "544-046594",
    "m44-ch-46-id-008223",
    "ZTF18aafaztr",
    # Immediate neighbors for completeness
    "211904458", "175264881",
    "211905264", "175264875",
    "211905604", "175264872",
    "211904735", "175241705",
    "211906187", "175264871",
]
TARGET_RE = re.compile("|".join(re.escape(p) for p in TARGET_PATTERNS), re.IGNORECASE)

# Secondary numeric patterns (only flagged if paired with K2/EPIC/TIC/Praesepe/C5/C16/C18 context)
EPOCH_PERIOD_RE = re.compile(
    r"(?:75\.6[567]|37\.8[234]|26\.67[12]|2318\.29|2318\.31|3301\.96|3301\.97|3453\.2[789]|3281\.11|20\.852)",
    re.IGNORECASE,
)

FORBIDDEN_NAME_RE = re.compile(
    r"(?:lightcurve|light_curve|_lc\b|/lc/|flux|pixel|tpf|ffi|spec|rv_|rvs|epoch|transit_time|ttv|o_minus_c|"
    r"\.(?:png|jpg|jpeg|gif|pdf|mp4|webm|fits|fit|npy|npz|h5|hdf5|parquet|pkl|pickle|zip|tar|gz)$)",
    re.IGNORECASE,
)


def fetch_json(url, headers=None):
    hdrs = {
        "Accept": "application/vnd.github+json",
        "User-Agent": "bib75-novelty-audit",
    }
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=30) as r:
            return r.status, json.loads(r.read().decode("utf-8", errors="replace")), dict(r.headers)
    except urllib.error.HTTPError as e:
        body = e.read().decode("utf-8", errors="replace")[:500]
        return e.code, {"error": body}, dict(e.headers)
    except Exception as e:
        return 0, {"error": str(e)}, {}


def fetch_text(url, max_bytes=2_000_000):
    req = urllib.request.Request(url, headers={"User-Agent": "bib75-novelty-audit"})
    try:
        with urllib.request.urlopen(req, timeout=30) as r:
            raw = r.read(max_bytes + 1)
            truncated = len(raw) > max_bytes
            return r.status, raw[:max_bytes].decode("utf-8", errors="replace"), truncated
    except urllib.error.HTTPError as e:
        return e.code, e.read().decode("utf-8", errors="replace")[:300], False
    except Exception as e:
        return 0, str(e), False


def scan_text(text, label):
    hits = []
    for m in TARGET_RE.finditer(text):
        start = max(0, m.start() - 160)
        end = min(len(text), m.end() + 160)
        hits.append({
            "match": m.group(0),
            "pos": m.start(),
            "snippet": text[start:end].replace("\n", " "),
        })
    ep_hits = []
    for m in EPOCH_PERIOD_RE.finditer(text):
        start = max(0, m.start() - 120)
        end = min(len(text), m.end() + 120)
        snip = text[start:end].replace("\n", " ")
        if re.search(r"2119|17526|K2|EPIC|C5|C16|C18|BKJD|Praesepe|75\.66|37\.83|26\.67", snip, re.IGNORECASE):
            ep_hits.append({"match": m.group(0), "snippet": snip})
    return {"label": label, "len": len(text), "id_hits": hits[:50], "ep_hits": ep_hits[:20]}


def audit_repo(repo):
    out = {"repo": repo}
    st, info, _ = fetch_json(f"https://api.github.com/repos/{repo}")
    out["status"] = st
    if st != 200:
        out["info"] = info
        return out
    branch = info.get("default_branch", "main")
    out["meta"] = {
        "description": info.get("description"),
        "default_branch": branch,
        "pushed_at": info.get("pushed_at"),
        "updated_at": info.get("updated_at"),
        "size_kb": info.get("size"),
    }
    # Latest commit
    st_c, commits, _ = fetch_json(f"https://api.github.com/repos/{repo}/commits?per_page=10")
    if st_c == 200 and isinstance(commits, list):
        out["latest_commits"] = [
            {
                "sha": c["sha"][:10],
                "date": c["commit"]["committer"]["date"],
                "msg": c["commit"]["message"].splitlines()[0][:160],
            }
            for c in commits
        ]
        head_sha = commits[0]["sha"]
    else:
        head_sha = branch

    # Recursive tree
    st_t, tree_data, _ = fetch_json(f"https://api.github.com/repos/{repo}/git/trees/{head_sha}?recursive=1")
    tree = tree_data.get("tree", []) if st_t == 200 else []
    out["tree_truncated"] = tree_data.get("truncated", False) if st_t == 200 else None
    out["tree_count"] = len(tree)

    path_hits = []
    safe_candidates = []
    skipped_forbidden = []
    for item in tree:
        if item.get("type") != "blob":
            continue
        p = item["path"]
        sz = item.get("size", 0)
        if TARGET_RE.search(p):
            path_hits.append({"path": p, "size": sz})
        if FORBIDDEN_NAME_RE.search(p):
            skipped_forbidden.append(p)
            continue
        safe_candidates.append({"path": p, "size": sz})

    out["path_hits"] = path_hits
    out["skipped_forbidden_count"] = len(skipped_forbidden)
    out["safe_files_sample"] = [x["path"] for x in safe_candidates[:120]]

    # Select safe catalog/README/index/candidate summary files to inspect
    to_fetch = []
    for item in safe_candidates:
        p = item["path"]
        sz = item["size"]
        low = p.lower()
        if sz > 2_000_000:
            continue
        if repo == "eumemic/exoplanets":
            if (
                low in ("readme.md", "reviewing.md")
                or (
                    (low.startswith("candidates/") or low.startswith("results_public/") or low.startswith("site/"))
                    and low.endswith((".md", ".csv", ".tsv", ".json", ".txt", ".html"))
                    and "transit" not in low
                    and "ephem" not in low
                    and "schedule" not in low
                )
            ):
                to_fetch.append(item)
        elif repo == "macrogrants/skydex":
            if low in ("readme.md", "findings/_timestamps.json") or low.startswith("findings/"):
                # Only fetch index/README/recent or matching files; full list of findings paths already checked!
                if low in ("readme.md", "findings/_timestamps.json") or TARGET_RE.search(p):
                    to_fetch.append(item)
        elif repo == "colindm/exofinder":
            if low.endswith((".md", ".csv", ".tsv", ".json", ".txt")) and (
                low in ("readme.md",)
                or low.startswith(("candidates/", "checked/", "reviews/", "web/"))
            ):
                to_fetch.append(item)

    # Cap per-repo file fetches to stay fast and well under rate limits (raw.githubusercontent has no API rate limit)
    out["files_selected_count"] = len(to_fetch)
    scanned = []
    for item in to_fetch[:80]:
        p = item["path"]
        raw_url = f"https://raw.githubusercontent.com/{repo}/{head_sha}/{urllib.parse.quote(p)}"
        st_f, txt, trunc = fetch_text(raw_url)
        if st_f == 200:
            res = scan_text(txt, p)
            res["truncated"] = trunc
            if res["id_hits"] or res["ep_hits"] or p.lower() in ("readme.md", "findings/_timestamps.json"):
                # Keep full summary for hits or key files; otherwise record clean zero
                scanned.append(res)
            else:
                scanned.append({"label": p, "len": len(txt), "id_hits": [], "ep_hits": []})
        else:
            scanned.append({"label": p, "error_status": st_f})
    out["scanned_files"] = scanned
    out["total_id_hits_in_scanned"] = sum(len(x.get("id_hits", [])) for x in scanned)
    out["total_ep_hits_in_scanned"] = sum(len(x.get("ep_hits", [])) for x in scanned)

    # Check recent issues & PRs (up to 50)
    st_i, issues, _ = fetch_json(f"https://api.github.com/repos/{repo}/issues?state=all&per_page=50")
    issue_hits = []
    if st_i == 200 and isinstance(issues, list):
        for iss in issues:
            blob = f"{iss.get('title','')} {iss.get('body') or ''}"
            if TARGET_RE.search(blob):
                issue_hits.append({
                    "number": iss["number"],
                    "title": iss["title"],
                    "state": iss["state"],
                    "url": iss["html_url"],
                })
        out["issues_checked"] = len(issues)
    else:
        out["issues_checked"] = 0
    out["issue_hits"] = issue_hits
    return out


def github_global_searches():
    queries = [
        ("issues", '"211904757"'),
        ("issues", '"175264879"'),
        ("issues", '"660995883467817472"'),
        ("issues", '"GO16015"'),
        ("issues", '"GO18027"'),
        ("repositories", "211904757"),
        ("repositories", "175264879"),
        ("repositories", "K2 C5 C16 C18 exoplanet"),
        ("repositories", "K2 single transit candidate"),
        ("repositories", "K2 planet candidates catalog"),
    ]
    results = {}
    for kind, q in queries:
        url = f"https://api.github.com/search/{kind}?q={urllib.parse.quote(q)}&per_page=15"
        st, data, _ = fetch_json(url)
        key = f"{kind}:{q}"
        if st == 200:
            items = []
            for it in data.get("items", []):
                if kind == "repositories":
                    items.append({
                        "full_name": it["full_name"],
                        "description": (it.get("description") or "")[:200],
                        "pushed_at": it.get("pushed_at"),
                        "url": it["html_url"],
                    })
                else:
                    items.append({
                        "title": it.get("title"),
                        "url": it.get("html_url"),
                        "state": it.get("state"),
                    })
            results[key] = {"total_count": data.get("total_count", 0), "items": items}
        else:
            results[key] = {"status": st, "error": data}
        time.sleep(1.5)
    return results


def main():
    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
    report = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "repos": {},
        "global_searches": {},
    }
    for repo in ["eumemic/exoplanets", "macrogrants/skydex", "colindm/exofinder"]:
        print(f"Auditing {repo}...")
        report["repos"][repo] = audit_repo(repo)
        r = report["repos"][repo]
        print(
            f"  tree={r.get('tree_count')} path_hits={len(r.get('path_hits',[]))} "
            f"scanned={len(r.get('scanned_files',[]))} id_hits={r.get('total_id_hits_in_scanned')} "
            f"ep_hits={r.get('total_ep_hits_in_scanned')} issue_hits={len(r.get('issue_hits',[]))}"
        )
    print("Running global GitHub searches...")
    report["global_searches"] = github_global_searches()
    for k, v in report["global_searches"].items():
        print(f"  {k}: total={v.get('total_count', v.get('status'))}")
    with open(OUT_PATH, "w") as f:
        json.dump(report, f, indent=2)
    print(f"Wrote {OUT_PATH}")


if __name__ == "__main__":
    main()
