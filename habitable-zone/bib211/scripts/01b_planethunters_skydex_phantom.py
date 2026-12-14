#!/usr/bin/env python3
"""01b_planethunters_skydex_phantom.py
1. Deep audit of Planet Hunters Talk static archive (talk.planethunters.org):
   - C16 K2 Finds (DPH0001l71), C18 K2 Finds (DPH0001l84), C17-C18 overlap (DPH0001ien),
     C5 K2 Finds (DPH00019on), plus any other K2/C5/C16/C18/single-transit/overlap threads on BPH0000007
   - Exact author/timestamp extraction for DPH0001ici mentions of 211904757 & related proposal details
2. Check GitHub delta on macrogrants/skydex from 9a5a2cb7 to HEAD + open/closed PRs on skydex & exofinder
3. Search ALL PHANTOM deposits on Zenodo (and check Santoni 25024946 candidate list & code.zip target list)
"""
import html as htmllib
import json
import re
import ssl
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

OUT_DIR = Path("./bib211/data")
CTX = ssl.create_default_context()
UA = "k2-biblio-audit/1.0 (metadata-only bibliographic check)"

TARGET_TERMS = ["211904757", "175264879", "660995883467817472", "08403514+1847490", "084035.18+184748.0", "2318.29", "26.671"]
# Add neighbor EPICs once we get them too; for now check target + close TICs
CLOSE_TICS = ["175264881", "175264875", "175264883", "175264872", "175264877", "175241705", "175264871"]

def fetch(url, timeout=20, extra_hdrs=None):
    hdrs = {"User-Agent": UA, **(extra_hdrs or {})}
    req = urllib.request.Request(url, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
            return {"ok": True, "status": r.status, "url": r.geturl(), "data": r.read()}
    except urllib.error.HTTPError as e:
        return {"ok": False, "status": e.code, "url": url, "error": str(e)}
    except Exception as e:
        return {"ok": False, "status": None, "url": url, "error": str(e)}

def extract_ph_matches(html_txt, terms):
    hits = []
    for t in terms:
        for m in re.finditer(re.escape(t), html_txt):
            s = max(0, m.start() - 500)
            e = min(len(html_txt), m.end() + 500)
            ctx = htmllib.unescape(re.sub(r'<[^>]+>', ' ', html_txt[s:e]))
            ctx = re.sub(r'\s+', ' ', ctx).strip()
            hits.append({"term": t, "pos": m.start(), "context": ctx})
    return hits

def audit_planethunters_deep():
    out = {"threads": {}, "board_index": [], "dph0001ici_full_posts": []}
    # Parse DPH0001ici cleanly by splitting on comment divs/sections
    ici = (OUT_DIR / "ph_html.txt").read_text(encoding="utf-8", errors="replace")
    # Inspect structure around "Posted " timestamps
    # Split on <div class="comment" or <div class="focus" or "Posted "
    parts = re.split(r'(?=<div[^>]*class="[^"]*(?:comment|focus)[^"]*")', ici)
    for i, p in enumerate(parts):
        if "211904757" in p:
            clean = htmllib.unescape(re.sub(r'<[^>]+>', ' ', re.sub(r'<(script|style).*?</\1>', ' ', p, flags=re.S|re.I)))
            clean = re.sub(r'\s+', ' ', clean).strip()
            # Find all Posted timestamps and authors in this block
            posted = re.findall(r'Posted\s+[A-Za-z]+\s+\d+,\s+\d{4}\s+\d+:\d+\s+[AP]M', clean)
            out["dph0001ici_full_posts"].append({"part_idx": i, "len": len(clean), "posted_dates": posted[:5], "text_around_target": [
                clean[max(0, m.start()-400):min(len(clean), m.end()+600)]
                for m in re.finditer(r'211904757', clean)
            ]})

    # Discover all K2 threads across BPH0000007 (check how pagination works on talk.planethunters.org!)
    r_b = fetch("https://talk.planethunters.org/boards/BPH0000007/")
    extra_dphs = set()
    if r_b["ok"]:
        bh = r_b["data"].decode("utf-8", "replace")
        # Check pagination hrefs
        pag = sorted(set(re.findall(r'href="([^"]*BPH0000007[^"]*)"', bh)))
        out["board_pagination_sample"] = pag[:20]
        # Fetch page 2..8 if pagination uses /page/N or ?page=N or index_N.html
        all_links = re.findall(r'href="(/boards/BPH0000007/discussions/(DPH[0-9a-zA-Z]+)/?)"[^>]*>([^<]+)<', bh)
        for u, did, title in all_links:
            tl = title.lower()
            if any(w in tl for w in ["c5", "c16", "c18", "k2", "overlap", "single", "proposal", "m-dwarf", "praesepe", "campaign 5", "campaign 16", "campaign 18", "interesting", "candidates"]):
                extra_dphs.add((did, htmllib.unescape(title).strip()))
        out["board_index"] = sorted(extra_dphs)

    # Check key discussions (note static archive may be single page or paginated via /page/2 or ?page=2)
    must_check = [
        ("DPH0001l71", "C16 K2 Finds"),
        ("DPH0001l84", "C18 K2 Finds"),
        ("DPH0001ien", "C17 - C18 overlap targets request options"),
        ("DPH00019on", "C5 K2 Finds"),
    ]
    for did, title in sorted(extra_dphs):
        if did not in {x[0] for x in must_check} and did != "DPH0001ici":
            must_check.append((did, title))

    for did, title in must_check[:20]:
        u = f"https://talk.planethunters.org/boards/BPH0000007/discussions/{did}/"
        r = fetch(u, timeout=20)
        if not r["ok"]:
            out["threads"][did] = {"title": title, "status": r["status"], "error": r.get("error")}
            continue
        ht = r["data"].decode("utf-8", "replace")
        # Check if thread has multiple pages
        p_links = sorted(set(re.findall(rf'href="([^"]*{did}[^"]*page[^"]*)"', ht, flags=re.I)))
        hits = extract_ph_matches(ht, TARGET_TERMS + CLOSE_TICS)
        # Also check if any page links exist and fetch them!
        page_hits = list(hits)
        pages_checked = 1
        for pl in p_links[:25]:
            pu = pl if pl.startswith("http") else "https://talk.planethunters.org" + pl
            rp = fetch(pu, timeout=15)
            if rp["ok"]:
                pages_checked += 1
                pht = rp["data"].decode("utf-8", "replace")
                page_hits.extend(extract_ph_matches(pht, TARGET_TERMS + CLOSE_TICS))
        out["threads"][did] = {
            "title": title,
            "url": u,
            "len": len(ht),
            "page_links": p_links[:10],
            "pages_checked": pages_checked,
            "hit_count": len(page_hits),
            "hits": page_hits[:20],
        }
        print(f"  PH {did} ({title[:45]}): len={len(ht):,}, pages={pages_checked}, hits={len(page_hits)}")
        for h in page_hits[:5]:
            print(f"    *** PH HIT ({h['term']}): {h['context'][:250]}")
        time.sleep(0.15)

    # Also check ALL other Planet Hunters boards (e.g., BPH0000001..BPH0000009) titles
    boards_r = fetch("https://talk.planethunters.org/boards/")
    if boards_r["ok"]:
        bt = boards_r["data"].decode("utf-8", "replace")
        out["all_boards"] = re.findall(r'href="(/boards/BPH[0-9a-zA-Z]+/?)"[^>]*>([^<]+)<', bt)
    return out

def audit_skydex_exofinder_delta():
    out = {}
    # 1. Compare macrogrants/skydex from 9a5a2cb710f86f96baee990c3b489d8405b23264 to HEAD
    base_sha = "9a5a2cb710f86f96baee990c3b489d8405b23264"
    r_cmp = fetch(f"https://api.github.com/repos/macrogrants/skydex/compare/{base_sha}...HEAD", extra_hdrs={"Accept": "application/vnd.github+json"})
    if r_cmp["ok"]:
        cd = json.loads(r_cmp["data"].decode("utf-8", "replace"))
        files = cd.get("files", [])
        commits = cd.get("commits", [])
        matches = []
        for f in files:
            fn = f.get("filename", "")
            patch = f.get("patch", "") or ""
            for t in TARGET_TERMS + CLOSE_TICS:
                if t in fn or t in patch:
                    matches.append({"file": fn, "term": t})
        out["skydex_compare_since_9a5a2cb7"] = {
            "status": cd.get("status"),
            "ahead_by": cd.get("ahead_by"),
            "total_commits": len(commits),
            "n_files_changed": len(files),
            "commit_msgs": [c["commit"]["message"].splitlines()[0] for c in commits[:30]],
            "matches": matches,
        }
        print(f"  Skydex delta since 9a5a2cb7: ahead_by={cd.get('ahead_by')}, files={len(files)}, matches={len(matches)}")
    else:
        out["skydex_compare_since_9a5a2cb7"] = {"error": r_cmp.get("error"), "status": r_cmp["status"]}

    # 2. Check open PRs on macrogrants/skydex and colindm/exofinder (metadata titles/bodies only)
    for repo in ["macrogrants/skydex", "colindm/exofinder"]:
        r_pr = fetch(f"https://api.github.com/repos/{repo}/pulls?state=all&per_page=50", extra_hdrs={"Accept": "application/vnd.github+json"})
        if r_pr["ok"]:
            prs = json.loads(r_pr["data"].decode("utf-8", "replace"))
            pr_hits = []
            for pr in prs:
                blob = f"{pr.get('title','')} {pr.get('body','') or ''} {pr.get('head',{}).get('ref','')}"
                for t in TARGET_TERMS + CLOSE_TICS:
                    if t in blob:
                        pr_hits.append({"number": pr.get("number"), "state": pr.get("state"), "title": pr.get("title"), "term": t})
            out[f"{repo}_recent_50_prs"] = {"checked": len(prs), "hits": pr_hits}
            print(f"  GitHub {repo} recent {len(prs)} PRs: hits={len(pr_hits)}")
        else:
            out[f"{repo}_recent_50_prs"] = {"error": r_pr.get("error"), "status": r_pr["status"]}
    return out

def audit_phantom_zenodo():
    out = {"records": [], "hits": []}
    for page in range(1, 5):
        u = f"https://zenodo.org/api/records?q={urllib.parse.quote('PHANTOM Candidate')}&size=50&page={page}&sort=mostrecent"
        r = fetch(u, timeout=20)
        if not r["ok"]:
            break
        d = json.loads(r["data"].decode("utf-8", "replace"))
        hits_list = d.get("hits", {}).get("hits", [])
        if not hits_list:
            break
        for h in hits_list:
            title = h.get("metadata", {}).get("title", "") or ""
            desc = h.get("metadata", {}).get("description", "") or ""
            rec = {
                "id": h.get("id"),
                "doi": h.get("doi"),
                "date": h.get("metadata", {}).get("publication_date"),
                "title": title,
                "files": [f.get("key") for f in h.get("files", [])[:10]],
            }
            out["records"].append(rec)
            blob = f"{title} {desc} {' '.join(rec['files'])}"
            for t in TARGET_TERMS + CLOSE_TICS:
                if t in blob:
                    out["hits"].append({"id": rec["id"], "doi": rec["doi"], "title": title, "term": t})
                    print(f"  *** PHANTOM ZENODO HIT: {rec['doi']} ({title}) matched {t}!")
        if len(hits_list) < 50:
            break
        time.sleep(0.2)
    print(f"  Zenodo PHANTOM Candidate records checked: {len(out['records'])}, hits={len(out['hits'])}")
    return out

def main():
    res = {
        "planethunters_deep": audit_planethunters_deep(),
        "skydex_exofinder_delta": audit_skydex_exofinder_delta(),
        "phantom_zenodo": audit_phantom_zenodo(),
    }
    (OUT_DIR / "01b_planethunters_skydex_phantom.json").write_text(json.dumps(res, indent=2))
    print("\n01b complete.")

if __name__ == "__main__":
    main()
