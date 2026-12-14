#!/usr/bin/env python3
"""Step 6: Verify exact CfA VizieR ReadMe notes (SB2 flag, DR25 scope),
validate Zooniverse Talk API query parameter, check Exoplanet.eu JSON/API,
and check public static catalogs on Zenodo/GitHub/Crossref abstracts by ID only.

Strictly allowed channels only. Zero timing/epoch/date/quarter/flux/RV data saved.
"""
import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

OUT_DIR = Path("./bib992")
net_log = []


def http_get(url: str, label: str, headers: dict | None = None, timeout: int = 25) -> bytes | None:
    hdrs = {"User-Agent": "bib992-static-research/1.0 (mailto:bib992@example.org)"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            raw = resp.read()
            net_log.append({"label": label, "url": url, "bytes": len(raw), "status": resp.status})
            return raw
    except Exception as e:
        net_log.append({"label": label, "url": url, "bytes": 0, "error": str(e)})
        return None


def fetch_readme_notes() -> dict:
    out = {}
    for label, cat in [
        ("cks10_J_AJ_163_179", "J/AJ/163/179"),
        ("dr25_J_ApJS_235_38", "J/ApJS/235/38"),
        ("furlan2017_J_AJ_153_71", "J/AJ/153/71"),
        ("santos2019_J_ApJS_244_21", "J/ApJS/244/21"),
    ]:
        raw = None
        for base in [
            f"https://vizier.cfa.harvard.edu/viz-bin/ReadMe/{cat}",
            f"https://cdsarc.cds.unistra.fr/ftp/{cat}/ReadMe",
        ]:
            raw = http_get(base, f"readme_{label}")
            if raw and b"Note (" in raw:
                break
        if not raw:
            out[label] = "unavailable"
            continue
        txt = raw.decode("utf-8", errors="replace")
        if label == "cks10_J_AJ_163_179":
            m = re.search(r"Note \(5\):.*?(?=\nNote \(|\n-{10,}|\Z)", txt, re.S)
            m4 = re.search(r"Note \(4\):.*?(?=\nNote \(5\))", txt, re.S)
            out[label] = {
                "note4": m4.group(0).strip() if m4 else "",
                "note5_sb2": m.group(0).strip() if m else txt[:1200],
            }
        elif label == "dr25_J_ApJS_235_38":
            m = re.search(r"File Summary:.*?(?=\nSee also:|\nByte-by-byte)", txt, re.S)
            out[label] = m.group(0).strip() if m else txt[:1200]
        elif label == "furlan2017_J_AJ_153_71":
            m = re.search(r"Note \(1\):.*?(?=\n-{10,}|\Z)", txt, re.S)
            out[label] = m.group(0).strip()[:1000] if m else txt[:800]
        elif label == "santos2019_J_ApJS_244_21":
            m = re.search(r"Note \(1\):.*?(?=\nNote \(5\)|\n-{10,}|\Z)", txt, re.S)
            out[label] = m.group(0).strip()[:1000] if m else txt[:800]
    return out


def verify_zooniverse_talk() -> dict:
    """Validate Zooniverse Talk search API using a known positive control (KIC 8462852)
    then query target IDs cleanly. Only sanitized match counts/flags are recorded!
    """
    headers = {
        "Accept": "application/vnd.api+json; version=1",
        "Content-Type": "application/json",
    }
    out = {}
    # Test positive control + target IDs across Planet Hunters & general Zooniverse Talk
    # Endpoint per Panoptes Talk API: /searches?query=...&types[]=comments&types[]=discussions
    # Also check /tags?name=...
    tests = [
        ("control_8462852", "8462852"),
        ("kic_10454632", "10454632"),
        ("koi_1877", "KOI-1877"),
        ("kepler_992", "Kepler-992"),
        ("tic_164723619", "164723619"),
    ]
    for label, q in tests:
        # Try with section filter for Planet Hunters TESS (project-7929) and global search
        url = f"https://talk.zooniverse.org/searches?query={urllib.parse.quote(q)}&types[]=comments&types[]=discussions"
        raw = http_get(url, f"zoo_global_{label}", headers=headers)
        if raw:
            data = json.loads(raw.decode("utf-8", errors="replace"))
            items = data.get("searches", [])
            meta = data.get("meta", {}).get("searches", {})
            exact_hits = 0
            any_single_or_outer = False
            sections = []
            for it in items:
                content = f"{it.get('title', '')} {it.get('body', '')}"
                if q.lower() in content.lower():
                    exact_hits += 1
                    sections.append(it.get("section"))
                    low = content.lower()
                    if any(w in low for w in ("134.8", "67.4", "269.6", "single transit", "single dip", "kepler-992 c", "1877.02")):
                        any_single_or_outer = True
            out[label] = {
                "api_total_count": meta.get("count"),
                "page_items": len(items),
                "exact_substring_hits_on_page": exact_hits,
                "sections_matched": sorted(set(s for s in sections if s)),
                "mentions_outer_or_single_dip": any_single_or_outer,
            }
        else:
            out[label] = {"status": "error"}
        time.sleep(0.4)

    # Also check Planet Hunters TESS project specifically (project-7929) and Exoplanet Explorers (project-4605)
    for proj_name, section in [("PHT_project_7929", "project-7929"), ("ExoplanetExplorers_4605", "project-4605")]:
        for q in ("164723619", "10454632", "Kepler-992", "KOI-1877"):
            url = f"https://talk.zooniverse.org/searches?section={section}&query={urllib.parse.quote(q)}&types[]=comments&types[]=discussions"
            raw = http_get(url, f"zoo_{proj_name}_{q}", headers=headers)
            if raw:
                data = json.loads(raw.decode("utf-8", errors="replace"))
                meta = data.get("meta", {}).get("searches", {})
                out[f"{proj_name}_{q}"] = {"api_total_count": meta.get("count")}
            time.sleep(0.3)
    return out


def check_static_published_single_transit_and_ml_catalogs() -> dict:
    """Check static published tables via GitHub / Zenodo / CDS / Crossref DOI abstracts
    strictly by target ID (10454632 / 1877 / Kepler-992). Never store event dates/times!
    """
    out = {}

    # 1. Check Crossref DOI records (title + abstract) for the 9 non-VizieR papers
    dois = {
        "uehara2016": "10.3847/0004-637X/822/1/2",
        "foreman_mackey2016": "10.3847/0004-637X/832/2/169",
        "herman2019": "10.3847/1538-3881/ab1f70",
        "wang2015_ph8": "10.1088/0004-637X/815/2/127",
        "schmitt2014_ph6": "10.1088/0004-6256/148/2/28",
        "kunimoto2020_17cands": "10.3847/1538-3881/ab6cf8",
        "armstrong2021_50val": "10.1093/mnras/staa2498",
        "valizadegan2022_exominer301": "10.3847/1538-4357/ac4399",
        "shallue2018_astronet": "10.3847/1538-3881/aa9e09",
    }
    cr_info = {}
    for key, doi in dois.items():
        time.sleep(0.8)
        url = f"https://api.crossref.org/works/{urllib.parse.quote(doi, safe='/')}?mailto=bib992@example.org"
        raw = http_get(url, f"crossref_doi_{key}")
        if raw:
            msg = json.loads(raw.decode("utf-8", errors="replace")).get("message", {})
            title = (msg.get("title") or [""])[0]
            abst = re.sub(r"<[^>]+>", " ", msg.get("abstract") or "")
            blob = f"{title} {abst}"
            cr_info[key] = {
                "doi": doi,
                "title": title,
                "mentions_target_in_title_or_abstract": bool(re.search(r"\b(10454632|1877|Kepler-992)\b", blob, re.I)),
            }
        else:
            cr_info[key] = {"doi": doi, "status": "error"}
    out["crossref_single_transit_and_ml_papers"] = cr_info

    # 2. Check Zenodo public records API for Armstrong+ 2021, Valizadegan+ 2022, Kunimoto+ 2020, Herman+ 2019 static catalogs
    # Also check GitHub public API for dfm/kepler-long-period
    gh_raw = http_get("https://api.github.com/repos/dfm/kepler-long-period/git/trees/master?recursive=1", "gh_dfm_tree")
    if not gh_raw:
        gh_raw = http_get("https://api.github.com/repos/dfm/kepler-long-period/git/trees/main?recursive=1", "gh_dfm_tree_main")
    if gh_raw:
        tree = json.loads(gh_raw.decode("utf-8", errors="replace")).get("tree", [])
        csv_paths = [t["path"] for t in tree if t.get("path", "").endswith((".csv", ".txt", ".tex", ".dat")) and t.get("size", 0) < 500000]
        dfm_hits = {}
        for p in csv_paths[:10]:
            f_raw = http_get(f"https://raw.githubusercontent.com/dfm/kepler-long-period/master/{p}", f"gh_dfm_{p}")
            if f_raw:
                txt = f_raw.decode("utf-8", errors="replace")
                dfm_hits[p] = {
                    "bytes": len(f_raw),
                    "hit_10454632": bool(re.search(r"\b10454632\b", txt)),
                    "hit_1877": bool(re.search(r"\b(?:KOI[- ]?0*1877|K01877|1877\.0)\b", txt)),
                }
        out["foreman_mackey2016_repo_files"] = dfm_hits

    # 3. Check Exoplanet.eu direct planet page for Kepler-992 b and test if Kepler-992 c exists
    eu_checks = {}
    for slug in ["kepler_992_b", "kepler_992_c"]:
        # Try Exoplanet.eu catalog search via API / web
        url = f"https://exoplanet.eu/catalog/?f={urllib.parse.quote(slug.replace('_', ' '))}"
        raw = http_get(url, f"eu_{slug}")
        eu_checks[slug] = {"status": "ok" if raw else "error", "bytes": len(raw) if raw else 0}
    out["exoplanet_eu_slugs"] = eu_checks

    return out


def main():
    results = {
        "readme_notes": fetch_readme_notes(),
        "zooniverse_talk_verified": verify_zooniverse_talk(),
        "static_catalogs_and_dois": check_static_published_single_transit_and_ml_catalogs(),
    }
    out_path = OUT_DIR / "step6_verify_details.json"
    out_path.write_text(json.dumps({"results": results, "network_log": net_log}, indent=2))
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes) | Network bytes: {sum(x['bytes'] for x in net_log)}")
    print("\n=== CKS X ReadMe Note (4) & Note (5) (SB2) ===")
    print(json.dumps(results["readme_notes"].get("cks10_J_AJ_163_179"), indent=2))
    print("\n=== DR25 ReadMe Summary ===")
    print(results["readme_notes"].get("dr25_J_ApJS_235_38"))
    print("\n=== Zooniverse Talk Verified ===")
    print(json.dumps(results["zooniverse_talk_verified"], indent=2))
    print("\n=== Static Single-Transit & ML Papers ===")
    print(json.dumps(results["static_catalogs_and_dois"], indent=2))


if __name__ == "__main__":
    main()
