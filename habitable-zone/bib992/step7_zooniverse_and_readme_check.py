#!/usr/bin/env python3
"""Step 7: Inspect the 1 Zooniverse PHT hit (strictly sanitized, no dates/times/sectors/quarters),
check all Planet Hunters Zooniverse projects, verify exact CfA VizieR ReadMe Note (5) for
CKS X SB2 flag, and check Zenodo/GitHub static catalogs for unindexed single-transit/ML papers.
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


def redact_timing(text: str) -> str:
    """Strip any numerical dates, BJDs, BKJDs, TBs, quarters, sectors, or epochs."""
    # Replace ISO dates, 4-digit+ decimals, Q/S + digits, day numbers
    s = re.sub(r"\b(?:19|20)\d{2}[-/]\d{1,2}[-/]\d{1,2}\b", "[REDACTED_DATE]", text)
    s = re.sub(r"\b(?:BJD|BKJD|HJD|JD|MJD|BTJD|TBJD)\s*[:=]?\s*[0-9.+/-]+\b", "[REDACTED_EPOCH]", s, flags=re.I)
    s = re.sub(r"\b(?:sector|quarter|day|days)\s*\d+(?:\.\d+)?\b", "[REDACTED_TIME]", s, flags=re.I)
    s = re.sub(r"\b[QS]\d{1,2}\b", "[REDACTED_QS]", s)
    s = re.sub(r"\b245\d{4}(?:\.\d+)?\b", "[REDACTED_JD]", s)
    return s


def inspect_zooniverse() -> dict:
    headers = {
        "Accept": "application/vnd.api+json; version=1",
        "Content-Type": "application/json",
    }
    out = {}

    # 1. Inspect the 1 hit in PHT (project-7929) for "Kepler-992"
    url = "https://talk.zooniverse.org/searches?section=project-7929&query=Kepler-992&types[]=comments&types[]=discussions"
    raw = http_get(url, "zoo_pht_kepler992_detail", headers=headers)
    if raw:
        data = json.loads(raw.decode("utf-8", errors="replace"))
        items = data.get("searches", [])
        inspected = []
        for it in items:
            raw_body = str(it.get("body", ""))
            raw_title = str(it.get("title", ""))
            low = f"{raw_title} {raw_body}".lower()
            # Check exact IDs & period claims BEFORE redacting
            inspected.append({
                "id": it.get("id"),
                "searchable_type": it.get("searchable_type"),
                "section": it.get("section"),
                "board_id": it.get("board_id"),
                "discussion_id": it.get("discussion_id"),
                "exact_kepler_992_present": bool(re.search(r"kepler[-\s]?992\b", low)),
                "exact_kepler_992_b": bool(re.search(r"kepler[-\s]?992\s*b\b", low)),
                "exact_kepler_992_c": bool(re.search(r"kepler[-\s]?992\s*c\b", low)),
                "mentions_10454632": ("10454632" in low),
                "mentions_1877": ("1877" in low),
                "mentions_164723619": ("164723619" in low),
                "mentions_134_67_269": any(s in low for s in ("134.8", "67.4", "269.6")),
                "mentions_single_dip": any(s in low for s in ("single transit", "single dip", "monotransit", "outer planet", "second planet")),
                "title_redacted": redact_timing(raw_title)[:200],
                "body_excerpt_redacted": redact_timing(raw_body)[:400],
            })
        out["pht_kepler992_hit"] = inspected

    # 2. Discover Planet Hunters projects on Panoptes
    proj_url = "https://www.zooniverse.org/api/projects?search=Planet+Hunters&page_size=20"
    p_raw = http_get(proj_url, "zoo_projects_ph", headers=headers)
    projects = []
    if p_raw:
        pdata = json.loads(p_raw.decode("utf-8", errors="replace"))
        for pr in pdata.get("projects", []):
            projects.append({"id": pr.get("id"), "slug": pr.get("slug"), "display_name": pr.get("display_name")})
    out["planet_hunters_projects"] = projects

    # 3. Search each discovered Planet Hunters project for target IDs (with positive control on PHT)
    proj_hits = {}
    for pr in projects[:6]:
        sec = f"project-{pr['id']}"
        for q in ("10454632", "KOI-1877", "Kepler-992", "164723619"):
            u = f"https://talk.zooniverse.org/searches?section={sec}&query={urllib.parse.quote(q)}&types[]=comments&types[]=discussions"
            r = http_get(u, f"zoo_{sec}_{q}", headers=headers)
            if r:
                d = json.loads(r.decode("utf-8", errors="replace"))
                cnt = d.get("meta", {}).get("searches", {}).get("count", 0)
                if cnt:
                    # Verify exact match (not fuzzy hyphen split)
                    exact = sum(
                        1 for it in d.get("searches", [])
                        if q.lower() in f"{it.get('title', '')} {it.get('body', '')}".lower()
                    )
                    proj_hits[f"{pr['slug']}|{q}"] = {"api_count": cnt, "exact_matches": exact}
            time.sleep(0.25)
    out["nonzero_project_hits"] = proj_hits
    return out


def fetch_cfa_vizier_notes() -> dict:
    """Use CfA VizieR asu-txt -out.max=0 or ReadMe via viz-bin/asu-txt to get exact column notes."""
    out = {}
    # Also check J/AJ/163/179/table1 with -out.meta=h in votable
    for label, tbl in [
        ("cks10_t1", "J/AJ/163/179/table1"),
        ("furlan2017_t2", "J/AJ/153/71/table2"),
        ("kraus2016_t1", "J/AJ/152/8/table1"),
        ("dr25_t7", "J/ApJS/235/38/table7"),
    ]:
        # Try CfA VizieR documentation endpoint
        url = f"https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source={urllib.parse.quote(tbl, safe='/')}&-meta.foot=all"
        raw = http_get(url, f"vizier_doc_{label}")
        if raw:
            txt = raw.decode("utf-8", errors="replace")
            plain = re.sub(r"<[^>]+>", " ", txt)
            plain = re.sub(r"\s+", " ", plain)
            # Search for Note (5) or SB2 or K16 or B16
            if label == "cks10_t1":
                idx = plain.find("Note (5)")
                out[label] = plain[idx:idx + 800] if idx != -1 else plain[max(0, plain.find("SB2") - 100):plain.find("SB2") + 600]
            elif label == "furlan2017_t2":
                idx = plain.find("K16")
                out[label] = plain[max(0, idx - 100):idx + 600] if idx != -1 else ""
            elif label == "dr25_t7":
                idx = plain.find("table7")
                out[label] = plain[max(0, idx - 100):idx + 600] if idx != -1 else ""
    # Also try direct ftp ReadMe on cdsarc.u-strasbg.fr (standard VizieR mirror) ONLY if needed; first check CfA ftp path /ftp/cats/J/AJ/163/179 -> maybe /viz-bin/nph-Cat?J/AJ/163/179/ReadMe
    rm_raw = http_get("https://vizier.cfa.harvard.edu/viz-bin/nph-Cat?J/AJ/163/179/ReadMe", "cfa_nph_cat_cks10")
    if rm_raw:
        txt = rm_raw.decode("utf-8", errors="replace")
        m = re.search(r"Note \(5\):.*?(?=\nNote \(|\n-{10,}|\Z)", txt, re.S)
        out["cks10_nph_cat_note5"] = m.group(0).strip() if m else txt[:800]
    rm_dr25 = http_get("https://vizier.cfa.harvard.edu/viz-bin/nph-Cat?J/ApJS/235/38/ReadMe", "cfa_nph_cat_dr25")
    if rm_dr25:
        txt = rm_dr25.decode("utf-8", errors="replace")
        m = re.search(r"File Summary:.*?(?=\nSee also:|\nByte-by-byte)", txt, re.S)
        out["dr25_nph_cat_summary"] = m.group(0).strip() if m else txt[:800]
    return out


def check_zenodo_static_catalogs() -> dict:
    """Check Zenodo for static tables of Armstrong+ 2021, Valizadegan+ 2022, Kunimoto+ 2020, Herman+ 2019, Uehara+ 2016."""
    out = {}
    queries = [
        ("valizadegan_exominer", "ExoMiner Valizadegan"),
        ("kunimoto_17_candidates", "Kunimoto Kepler 17"),
        ("armstrong_50_validated", "Armstrong validated Kepler"),
        ("herman_long_period", "Herman long-period Kepler"),
        ("foreman_mackey_long_period", "Foreman-Mackey long-period Kepler"),
    ]
    for label, q in queries:
        url = f"https://zenodo.org/api/records?q={urllib.parse.quote(q)}&size=5"
        raw = http_get(url, f"zenodo_{label}")
        if raw:
            data = json.loads(raw.decode("utf-8", errors="replace"))
            hits = []
            for h in data.get("hits", {}).get("hits", []):
                meta = h.get("metadata", {})
                files = [{"key": f.get("key"), "size": f.get("size"), "link": f.get("links", {}).get("self")} for f in h.get("files", [])]
                hits.append({
                    "id": h.get("id"),
                    "doi": h.get("doi"),
                    "title": meta.get("title"),
                    "files": files[:5],
                })
            out[label] = hits
        time.sleep(0.4)
    return out


def main():
    results = {
        "zooniverse": inspect_zooniverse(),
        "cfa_vizier_notes": fetch_cfa_vizier_notes(),
        "zenodo_records": check_zenodo_static_catalogs(),
    }
    out_path = OUT_DIR / "step7_zooniverse_and_readmes.json"
    out_path.write_text(json.dumps({"results": results, "network_log": net_log}, indent=2))
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes) | Network bytes: {sum(x['bytes'] for x in net_log)}")
    print("\n=== Zooniverse PHT Kepler-992 Hit (Sanitized) ===")
    print(json.dumps(results["zooniverse"].get("pht_kepler992_hit"), indent=2))
    print("\n=== Zooniverse Nonzero Project Hits ===")
    print(json.dumps(results["zooniverse"].get("nonzero_project_hits"), indent=2))
    print("\n=== CKS X SB2 Note (5) ===")
    print(results["cfa_vizier_notes"].get("cks10_nph_cat_note5"))
    print("\n=== DR25 Summary ===")
    print(results["cfa_vizier_notes"].get("dr25_nph_cat_summary"))
    print("\n=== Zenodo Records ===")
    print(json.dumps(results["zenodo_records"], indent=2))


if __name__ == "__main__":
    main()
