#!/usr/bin/env python3
"""
Step 6: Rapid deep-check of newly discovered critical leads:
1. Exact GitHub issue hits for EPIC 211423671 (T1) and EPIC 211642289 (T4) (C16-scrubbed).
2. VizieR J/AJ/156/275 (Stauffer+2018, 'The rotational evolution of young, binary M dwarfs')
   for all 4 targets (especially T2 and T3).
3. Exact VizieR ReadMe column definitions via /viz-bin/ReadMe/{cat} for Rebull+2017,
   Douglas+2019, Rampalli+2021, Godoy-Rivera+2021, J/A+A/711/A67, and Stauffer+2018.
4. Full ZTF_Arevalo2026 row for T1 (0.67") and cached Santoni 25024946 EPIC-list receipt.

Strict compliance: single-threaded, no bytecode, C16-blind, zero arxiv.org/MAST/ExoFOP.
"""
import json
import os
import re
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bibk3/data", exist_ok=True)
C16_RE = re.compile(r"\b(?:C16|Campaign\s*16|GO16\d{3}|C5\s*[-–]\s*C16|C16\s*[-–]\s*C18)\b", re.IGNORECASE)


def scrub_c16(s):
    if not s:
        return s
    out = []
    for ln in str(s).splitlines():
        if C16_RE.search(ln) or re.search(r"\b3(?:2[6-9]\d|3[0-4]\d)\.\d+", ln):
            out.append("[C16-REDACTED]")
        else:
            out.append(ln)
    return "\n".join(out)


def fetch_text(url, headers=None, timeout=22):
    low = url.lower()
    if any(b in low for b in ("arxiv.org", "mast.stsci.edu", "exofop.ipac.caltech.edu")):
        return 0, "BLOCKED"
    hdrs = {"User-Agent": "bibk3-priority-audit/1.0 (metadata-only; c16-blind)"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status, r.read(1_500_000).decode("utf-8", errors="replace")
    except Exception as e:
        return 0, str(e)


def inspect_github_hits():
    gh_hdrs = {"Accept": "application/vnd.github+json"}
    out = {}
    for term in ("211423671", "211642289"):
        st, txt = fetch_text(f"https://api.github.com/search/issues?q={term}&per_page=10", headers=gh_hdrs)
        if st == 200:
            d = json.loads(txt)
            items = []
            for it in d.get("items", []):
                body = it.get("body") or ""
                # Find snippet around term
                snips = []
                for m in re.finditer(re.escape(term), body):
                    s = max(0, m.start() - 180)
                    e = min(len(body), m.end() + 220)
                    snips.append(scrub_c16(re.sub(r"\s+", " ", body[s:e])))
                items.append({
                    "html_url": it.get("html_url"),
                    "repo": it.get("repository_url"),
                    "title": scrub_c16(it.get("title") or ""),
                    "state": it.get("state"),
                    "created_at": it.get("created_at"),
                    "user": (it.get("user") or {}).get("login"),
                    "body_snippets": snips[:5],
                    "body_head": scrub_c16(body[:400]),
                })
            out[term] = {"total_count": d.get("total_count"), "items": items}
        else:
            out[term] = {"status": st, "error": txt[:200]}
    return out


def check_stauffer2018():
    coords = [
        ("T1_211423671", 130.237768, 11.995032),
        ("T2_211908826", 129.737044, 18.858083),
        ("T3_211934092", 131.360820, 19.236815),
        ("T4_211642289", 130.020325, 15.128711),
    ]
    out = {}
    for key, ra, dec in coords:
        url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode({
            "-source": "J/AJ/156/275",
            "-c": f"{ra:.6f} {dec:+.6f}",
            "-c.rs": "30",
            "-out.add": "_r",
            "-out.max": "50",
        })
        st, txt = fetch_text(url)
        rows = []
        if st == 200:
            hdr = None
            cur_t = "J/AJ/156/275"
            for ln in txt.splitlines():
                if ln.startswith("#Table:") or ln.startswith("#RESOURCE"):
                    cur_t = ln.strip()
                    hdr = None
                    continue
                if not ln.strip() or ln.startswith("#"):
                    continue
                parts = [p.strip() for p in ln.split("\t")]
                if hdr is None:
                    hdr = parts
                    continue
                if set(ln.replace("\t", "").strip()) <= {"-"}:
                    continue
                if hdr[0] == "_r":
                    try:
                        float(parts[0])
                    except ValueError:
                        continue
                rw = dict(zip(hdr, parts))
                rw["_table"] = cur_t
                rows.append(rw)
        out[key] = {"status": st, "n_rows": len(rows), "rows": rows}
    return out


def fetch_readmes():
    cats = [
        ("Rebull2017", "J/ApJ/839/92"),
        ("Douglas2017", "J/ApJ/842/83"),
        ("Douglas2019", "J/ApJ/879/100"),
        ("Rampalli2021", "J/ApJ/921/167"),
        ("GodoyRivera2021", "J/ApJS/257/46"),
        ("AA_711_A67", "J/A+A/711/A67"),
        ("Stauffer2018", "J/AJ/156/275"),
        ("ExoMinerPP_2025", "J/AJ/170/287"),
    ]
    out = {}
    for label, cat in cats:
        url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode({
            "-source": cat,
            "-out.max": "1",
        })
        st, txt = fetch_text(url, timeout=20)
        if st == 200:
            meta_lines = [
                scrub_c16(ln.strip())
                for ln in txt.splitlines()
                if ln.startswith("#Title:") or ln.startswith("#Author:") or ln.startswith("#Column") or ln.startswith("#Table:")
            ]
            out[label] = {"catalog": cat, "meta": meta_lines[:45]}
        else:
            out[label] = {"catalog": cat, "status": st}
    return out


def inspect_ztf_and_santoni():
    d2 = json.load(open("bibk3/data/02_gaia_vsx_eb_rot_neighbors.json"))
    ztf_t1 = []
    z = d2["vsx_and_var_rot"]["T1_211423671"]["vizier_var_eb_rot"].get("ZTF_Arevalo2026", {})
    if z.get("ok"):
        for tb in z.get("tables", []):
            for rw in tb.get("rows", []):
                try:
                    if float(rw.get("_r", 999)) <= 10.0:
                        ztf_t1.append(rw)
                except Exception:
                    pass

    santoni_cached = {}
    p187 = "bib187/data/04_santoni_zenodo_ph_zooniverse_bib.json"
    if os.path.exists(p187):
        d187 = json.load(open(p187))
        for topk, topv in d187.items():
            if isinstance(topv, dict) and "santoni_deep_records" in topv:
                for rec in topv["santoni_deep_records"]:
                    if rec.get("id") == 25024946:
                        epics = sorted({e for f in rec.get("files_audited", []) for e in f.get("epic_ids_mentioned", [])})
                        santoni_cached = {
                            "source": p187,
                            "record_id": 25024946,
                            "doi": rec.get("doi"),
                            "files_audited": [f.get("file") for f in rec.get("files_audited", [])],
                            "all_epics_mentioned": epics,
                            "any_bibk3_target_present": any(e in epics for e in ("211423671", "211908826", "211934092", "211642289")),
                        }
    return {"t1_ztf_within_10arcsec": ztf_t1, "santoni_25024946_cached_receipt": santoni_cached}


def main():
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "github_hits": inspect_github_hits(),
        "stauffer2018_J_AJ_156_275": check_stauffer2018(),
        "vizier_readmes": fetch_readmes(),
        "ztf_and_santoni": inspect_ztf_and_santoni(),
    }
    out_path = "bibk3/data/06_github_stauffer2018_readme_verify.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path}\n", flush=True)
    print("=== GITHUB HITS ===", flush=True)
    print(json.dumps(out["github_hits"], indent=2), flush=True)
    print("\n=== STAUFFER+2018 (J/AJ/156/275) ===", flush=True)
    print(json.dumps(out["stauffer2018_J_AJ_156_275"], indent=2), flush=True)
    print("\n=== ZTF T1 & SANTONI 25024946 ===", flush=True)
    print(json.dumps(out["ztf_and_santoni"], indent=2), flush=True)
    print("\n=== README HIGHLIGHTS ===", flush=True)
    for k, v in out["vizier_readmes"].items():
        print(f"--- {k} ({v.get('catalog')}) ---", flush=True)
        for ln in v.get("meta", [])[:15]:
            print(" ", ln[:130], flush=True)


if __name__ == "__main__":
    main()
