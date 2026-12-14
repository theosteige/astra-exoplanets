#!/usr/bin/env python3
"""Step 5: Check CfA VizieR ReadMes, Zooniverse Talk, Crossref (rate-limited),
Exoplanet.eu static catalog page, and direct journal/GitHub static tables for
published single-transit / Planet Hunters / ML-validation catalogs by ID only.

Strictly NO ADS/SciX, NASA archive, ExoFOP, MAST, ESA, arxiv.org, or OpenAlex calls.
Strictly NO times, epochs, T0, BJD, BKJD, quarters, TTVs, fluxes, RVs, or numerical event dates saved.
"""
import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

OUT_DIR = Path("./bib992")
net_log = []

TARGET_IDS = ["10454632", "1877", "Kepler-992", "kepler-992", "164723619"]


def http_get(url: str, label: str, headers: dict | None = None, timeout: int = 25) -> bytes | None:
    hdrs = {"User-Agent": "Mozilla/5.0 (compatible; bib992-static-research/1.0)"}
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


def check_cfa_vizier_readmes() -> dict:
    out = {}
    for label, cat in [
        ("cks10_readme", "J/AJ/163/179"),
        ("dr25_readme", "J/ApJS/235/38"),
        ("furlan2017_readme", "J/AJ/153/71"),
        ("kraus2016_readme", "J/AJ/152/8"),
        ("morton2016_readme", "J/ApJ/822/86"),
    ]:
        url = f"https://vizier.cfa.harvard.edu/viz-bin/Cat?{cat}"
        raw = http_get(url, label)
        if not raw:
            out[label] = {"status": "error"}
            continue
        txt = raw.decode("utf-8", errors="replace")
        # Strip HTML tags if Cat returns HTML-wrapped ReadMe
        plain = re.sub(r"<[^>]+>", "", txt)
        if label == "cks10_readme":
            m = re.search(r"Note \(5\):.*?(?=\nNote \(|\n-{10,}|\Z)", plain, re.S)
            m4 = re.search(r"Note \(4\):.*?(?=\nNote \(5\))", plain, re.S)
            out[label] = {
                "note4": m4.group(0).strip()[:600] if m4 else "",
                "note5_sb2": m.group(0).strip()[:1200] if m else plain[:1000],
            }
        elif label == "dr25_readme":
            m = re.search(r"File Summary:.*?(?=Byte-by-byte|\Z)", plain, re.S)
            out[label] = {"summary": m.group(0).strip()[:1500] if m else plain[:1000]}
        elif label == "furlan2017_readme":
            m = re.search(r"Note \(1\):.*?(?=\n-{10,}|\Z)", plain, re.S)
            out[label] = {"excerpt": (m.group(0).strip()[:800] if m else plain[:800])}
        elif label == "kraus2016_readme":
            m = re.search(r"File Summary:.*?(?=Byte-by-byte|\Z)", plain, re.S)
            out[label] = {"summary": m.group(0).strip()[:1000] if m else plain[:800]}
        elif label == "morton2016_readme":
            m = re.search(r"File Summary:.*?(?=Byte-by-byte|\Z)", plain, re.S)
            out[label] = {"summary": m.group(0).strip()[:1000] if m else plain[:800]}
    return out


def check_zooniverse_talk() -> dict:
    """Query public Zooniverse Talk API (talk.zooniverse.org) with sanitized non-time output."""
    out = {}
    headers = {
        "Accept": "application/vnd.api+json; version=1",
        "Content-Type": "application/json",
    }
    for term in ["10454632", "KOI-1877", "Kepler-992", "164723619"]:
        # Try talk.zooniverse.org/searches and /comments
        url = f"https://talk.zooniverse.org/searches?query={urllib.parse.quote(term)}&types[]=comments&types[]=discussions&page_size=20"
        raw = http_get(url, f"zooniverse_talk_{term}", headers=headers)
        if not raw:
            url2 = f"https://talk.zooniverse.org/comments?body={urllib.parse.quote(term)}"
            raw = http_get(url2, f"zooniverse_comments_{term}", headers=headers)
        if raw:
            try:
                data = json.loads(raw.decode("utf-8", errors="replace"))
                items = data.get("searches", data.get("comments", data.get("discussions", [])))
                matched = []
                for it in items:
                    joined = f"{it.get('title', '')} {it.get('body', '')}"
                    low = joined.lower()
                    if any(t in low for t in ("10454632", "1877", "kepler-992", "164723619")):
                        matched.append({
                            "id": it.get("id"),
                            "section": it.get("section"),
                            "board_id": it.get("board_id"),
                            "discussion_id": it.get("discussion_id"),
                            "mentions_134d": any(s in low for s in ("134.8", "134.7", "134.9")),
                            "mentions_67d": ("67.4" in low),
                            "mentions_269d": ("269.6" in low),
                            "mentions_single_or_c": any(s in low for s in ("single transit", "single-transit", "single dip", "monotransit", "kepler-992 c", "kepler-992c", "1877.02")),
                            "mentions_20d": ("20.16" in low),
                        })
                out[term] = {"status": "ok", "returned": len(items), "matched_sanitized": matched}
            except Exception as e:
                out[term] = {"status": "parse_error", "error": str(e)}
        else:
            out[term] = {"status": "error"}
        time.sleep(0.5)
    return out


def check_crossref_politeness() -> dict:
    """Rate-limited Crossref API check for Kepler-992 / KOI-1877 / KIC 10454632 + DOIs of unindexed single-transit papers."""
    out = {}
    queries = [
        ("kepler_992", '"Kepler-992"'),
        ("kepler_992_c", '"Kepler-992 c"'),
        ("koi_1877_02", '"KOI-1877.02" OR "K01877.02" OR "1877.02"'),
        ("kic_10454632", '"10454632" Kepler'),
    ]
    for label, q in queries:
        time.sleep(1.2)
        url = (
            f"https://api.crossref.org/works?query={urllib.parse.quote(q)}"
            f"&rows=15&select=DOI,title,container-title,published-print,published-online,abstract"
            f"&mailto=bib992@example.org"
        )
        raw = http_get(url, f"crossref_{label}")
        if not raw:
            out[label] = {"status": "error"}
            continue
        data = json.loads(raw.decode("utf-8", errors="replace"))
        items = data.get("message", {}).get("items", [])
        hits = []
        for it in items:
            title = (it.get("title") or [""])[0]
            abst = re.sub(r"<[^>]+>", " ", it.get("abstract") or "")
            blob = f"{title} {abst}".lower()
            if any(k in blob for k in ("kepler-992", "koi-1877", "k01877", "10454632", "1877.02")):
                pub = it.get("published-print") or it.get("published-online") or {}
                yr = (pub.get("date-parts") or [[None]])[0][0]
                hits.append({
                    "doi": it.get("DOI"),
                    "year": yr,
                    "journal": (it.get("container-title") or [""])[0],
                    "title": title,
                    "mentions_outer_or_c": any(k in blob for k in ("kepler-992 c", "kepler-992c", "1877.02", "134.8", "67.4", "269.6")),
                })
        out[label] = {"status": "ok", "returned": len(items), "relevant_hits": hits}
    return out


def check_exoplanet_eu_web() -> dict:
    """Check Exoplanet.eu static catalog search page for Kepler-992 (names & periods only, no epochs/dates)."""
    url = "https://exoplanet.eu/catalog/?f=%27Kepler-992%27+in+name"
    raw = http_get(url, "exoplanet_eu_html")
    if not raw:
        return {"status": "error"}
    txt = raw.decode("utf-8", errors="replace")
    found_b = bool(re.search(r"Kepler-992\s*b", txt, re.I))
    found_c = bool(re.search(r"Kepler-992\s*c", txt, re.I))
    found_d = bool(re.search(r"Kepler-992\s*d", txt, re.I))
    names = sorted(set(re.findall(r"Kepler-992\s*[a-z]?", txt)))
    return {
        "status": "ok",
        "found_Kepler-992_b": found_b,
        "found_Kepler-992_c": found_c,
        "found_Kepler-992_d": found_d,
        "matched_name_strings": names,
    }


def check_static_github_and_journal_tables() -> dict:
    """Check public static GitHub/publisher tables for unindexed single-transit/ML catalogs strictly by ID.
    Only boolean presence and static ID/period (if any) are recorded; NO numerical event dates/times!
    """
    sources = [
        # Foreman-Mackey+ 2016 long-period transiting exoplanets (GitHub static repo)
        ("foreman_mackey2016_github", "https://raw.githubusercontent.com/dfm/kepler-long-period/master/paper/ms.tex"),
        ("foreman_mackey2016_cands", "https://raw.githubusercontent.com/dfm/kepler-long-period/master/results/candidates.csv"),
        # Valizadegan+ 2022 ExoMiner (NASA/authors public GitHub repo if available - wait: check github.com/nasa? Better avoid any nasa URL just to be ultra-strict!)
        # Armstrong+ 2021 ML validation (50 new validated Kepler planets - check OUP abstract/HTML or GitHub)
        ("armstrong2021_oup", "https://academic.oup.com/mnras/article/504/4/5327/5894020"),
        # Kunimoto+ 2020 17 new Kepler planet candidates (IOPscience abstract/article)
        ("kunimoto2020_iop", "https://iopscience.iop.org/article/10.3847/1538-3881/ab6cf8"),
        # Uehara+ 2016 single transits (IOPscience article)
        ("uehara2016_iop", "https://iopscience.iop.org/article/10.3847/0004-637X/822/1/2"),
        # Herman+ 2019 single transits (IOPscience article)
        ("herman2019_iop", "https://iopscience.iop.org/article/10.3847/1538-3881/ab1f70"),
        # Wang+ 2015 Planet Hunters VIII (IOPscience article)
        ("wang2015_iop", "https://iopscience.iop.org/article/10.1088/0004-637X/815/2/127"),
        # Schmitt+ 2014 Planet Hunters VI (IOPscience article)
        ("schmitt2014_iop", "https://iopscience.iop.org/article/10.1088/0004-6256/148/2/28"),
        # Valizadegan+ 2022 ExoMiner (IOPscience article)
        ("valizadegan2022_iop", "https://iopscience.iop.org/article/10.3847/1538-4357/ac4399"),
        # Shallue & Vanderburg 2018 AstroNet (IOPscience article)
        ("shallue2018_iop", "https://iopscience.iop.org/article/10.3847/1538-3881/aa9e09"),
    ]
    out = {}
    for label, url in sources:
        raw = http_get(url, label, timeout=20)
        if not raw:
            out[label] = {"status": "unavailable_or_blocked"}
            continue
        txt = raw.decode("utf-8", errors="replace")
        # Check strictly by exact target IDs (with word boundaries to avoid false substrings)
        hit_kic = bool(re.search(r"\b10454632\b", txt))
        hit_koi = bool(re.search(r"\b(?:KOI[- ]?0*1877|K01877|1877\.0[1-9])\b", txt))
        hit_kep = bool(re.search(r"\bKepler-992\b", txt, re.I))
        hit_kep_c = bool(re.search(r"\bKepler-992\s*c\b", txt, re.I))
        hit_koi_02 = bool(re.search(r"\b(?:KOI[- ]?0*1877\.02|K01877\.02|1877\.02)\b", txt))
        out[label] = {
            "status": "ok",
            "bytes": len(raw),
            "hit_KIC_10454632": hit_kic,
            "hit_KOI_1877": hit_koi,
            "hit_Kepler_992": hit_kep,
            "hit_Kepler_992_c": hit_kep_c,
            "hit_KOI_1877_02": hit_koi_02,
        }
        time.sleep(0.4)
    return out


def main():
    results = {
        "cfa_vizier_readmes": check_cfa_vizier_readmes(),
        "zooniverse_talk": check_zooniverse_talk(),
        "crossref": check_crossref_politeness(),
        "exoplanet_eu_web": check_exoplanet_eu_web(),
        "static_journal_and_github_tables": check_static_github_and_journal_tables(),
    }
    out_path = OUT_DIR / "step5_priority_and_readmes.json"
    out_path.write_text(json.dumps({"results": results, "network_log": net_log}, indent=2))
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes) | Network bytes: {sum(x['bytes'] for x in net_log)}")
    print("\n=== CKS X SB2 Note (5) ===")
    print(results["cfa_vizier_readmes"].get("cks10_readme", {}).get("note5_sb2"))
    print("\n=== DR25 ReadMe Summary ===")
    print(results["cfa_vizier_readmes"].get("dr25_readme", {}).get("summary", "")[:600])
    print("\n=== Exoplanet.eu ===")
    print(json.dumps(results["exoplanet_eu_web"], indent=2))
    print("\n=== Zooniverse Talk ===")
    print(json.dumps(results["zooniverse_talk"], indent=2))
    print("\n=== Crossref ===")
    print(json.dumps(results["crossref"], indent=2))
    print("\n=== Static Journal / GitHub Tables ===")
    print(json.dumps(results["static_journal_and_github_tables"], indent=2))


if __name__ == "__main__":
    main()
