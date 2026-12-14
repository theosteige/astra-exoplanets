#!/usr/bin/env python3
"""Step 4: Public priority & flag-definition checks across static allowed channels.

Channels used (strictly allowed):
  1. CfA VizieR ReadMes & numeric KOI range queries (vizier.cfa.harvard.edu)
  2. Zooniverse Talk API (talk-api.zooniverse.org) - sanitized ID/keyword check only
  3. Crossref Works API (api.crossref.org) - journal bibliographic metadata/abstracts
  4. Exoplanet.eu VO TAP (voparis-tap-planeto.obspm.fr) - allowlisted static columns only
  5. Open Exoplanet Catalogue static XML (raw.githubusercontent.com) - sanitized static tags only

Strictly NO ADS/SciX, NASA archive, ExoFOP, MAST, ESA, arxiv.org, or OpenAlex calls.
Strictly NO times, epochs, T0, BJD, BKJD, quarters, TTVs, fluxes, RVs, or numerical event dates saved.
"""
import json
import re
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

OUT_DIR = Path("./bib992")
net_log = []


def http_get(url: str, label: str, headers: dict | None = None, timeout: int = 25) -> bytes | None:
    hdrs = {"User-Agent": "bib992-static-research/1.0 (mailto:research@example.org)"}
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


def check_vizier_readmes_and_numeric_koi() -> dict:
    out = {}
    # 1a. Verify exact SB2 flag note (5) in J/AJ/163/179/ReadMe
    rm163 = http_get("https://vizier.cfa.harvard.edu/ftp/cats/J/AJ/163/179/ReadMe", "readme_J_AJ_163_179")
    if rm163:
        txt = rm163.decode("utf-8", errors="replace")
        m = re.search(r"Note \(5\):.*?(?=\nNote \(|\n-{10,}|\Z)", txt, re.S)
        out["cks10_sb2_note5"] = m.group(0).strip() if m else "Note (5) not parsed"

    # 1b. Verify scope of J/ApJS/235/38/ReadMe (Thompson+ 2018 DR25)
    rm235 = http_get("https://vizier.cfa.harvard.edu/ftp/cats/J/ApJS/235/38/ReadMe", "readme_J_ApJS_235_38")
    if rm235:
        txt = rm235.decode("utf-8", errors="replace")
        # Extract File Summary table descriptions only
        m = re.search(r"File Summary:.*?(?=\nSee also:|\nByte-by-byte)", txt, re.S)
        out["dr25_file_summary"] = m.group(0).strip()[:1800] if m else txt[:1000]

    # 1c. Morton+ 2016 table3 & table6 using numeric KOI range 1877..1878
    for label, tbl, cols in [
        ("morton2016_t3_num", "J/ApJ/822/86/table3", ["KOI", "Kepler", "Per", "Rp", "Teff", "logg", "R*", "M*"]),
        ("morton2016_t6_num", "J/ApJ/822/86/table6", ["KOI", "HZ", "Per", "dsec", "PrEB", "PrEB2", "PrHEB", "PrHEB2", "PrBEB", "PrBEB2", "fp", "FPP", "e_FPP"]),
        ("dr25_t7_num", "J/ApJS/235/38/table7", ["KOI", "f_KOI", "KIC", "Kepler", "Per", "Rp", "E_Rp", "e_Rp", "Tstar", "Rstar", "MES", "Score"]),
        ("furlan2018_t6_num", "J/ApJ/861/149/table6", ["KIC", "KOI", "Teff", "e_Teff", "log(g)", "e_log(g)", "[Fe/H]", "e_[Fe/H]"]),
    ]:
        params = [("-source", tbl), ("-out.max", "20"), ("-out.form", "tab"), ("KOI", "1877..1878")]
        for c in cols:
            params.append(("-out", c))
        url = f"https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?{urllib.parse.urlencode(params)}"
        raw = http_get(url, label)
        rows = []
        if raw:
            lines = [ln for ln in raw.decode("utf-8", errors="replace").splitlines() if ln and not ln.startswith("#")]
            if len(lines) >= 3:
                hdr = [h.strip() for h in lines[0].split("\t")]
                for ln in lines[3:]:
                    parts = [p.strip() for p in ln.split("\t")]
                    parts += [""] * max(0, len(hdr) - len(parts))
                    rows.append(dict(zip(hdr, parts)))
        out[label] = rows
    return out


def check_zooniverse_talk() -> dict:
    """Query Zooniverse Talk API for public mentions of target IDs.
    Redacts any date/time/BJD/BKJD/quarter numbers before saving.
    """
    out = {}
    terms = ["10454632", "KOI-1877", "KOI 1877", "Kepler-992", "164723619"]
    headers = {
        "Accept": "application/vnd.api+json; version=1",
        "Content-Type": "application/json",
    }
    for term in terms:
        url = f"https://talk-api.zooniverse.org/searches?query={urllib.parse.quote(term)}&types[]=comments&types[]=discussions&page_size=20"
        raw = http_get(url, f"zooniverse_search_{term}", headers=headers)
        if not raw:
            # fallback to discussions endpoint
            url2 = f"https://talk-api.zooniverse.org/discussions?title={urllib.parse.quote(term)}"
            raw = http_get(url2, f"zooniverse_disc_{term}", headers=headers)
        if raw:
            try:
                data = json.loads(raw.decode("utf-8", errors="replace"))
                items = data.get("searches", data.get("discussions", data.get("comments", [])))
                sanitized = []
                for it in items:
                    body = str(it.get("body", ""))
                    title = str(it.get("title", ""))
                    # Check if target ID actually appears verbatim
                    joined = f"{title} {body}"
                    if term.lower() in joined.lower() or "10454632" in joined or "1877" in joined or "992" in joined:
                        # Sanitize: do NOT store raw text containing dates/epochs/quarters!
                        # Only record static flags: whether 134.8 / 67.4 / 269.6 / single transit / dip / Kepler-992 c is mentioned
                        low = joined.lower()
                        sanitized.append({
                            "id": it.get("id"),
                            "type": it.get("type") or it.get("searchable_type"),
                            "section": it.get("section"),
                            "board_id": it.get("board_id"),
                            "discussion_id": it.get("discussion_id"),
                            "mentions_134d": ("134.8" in low or "134.7" in low or "135" in low),
                            "mentions_67d": ("67.4" in low),
                            "mentions_269d": ("269.6" in low or "270" in low),
                            "mentions_single_dip": any(w in low for w in ("single transit", "single-transit", "single dip", "one dip", "monotransit", "kepler-992 c", "kepler-992c", "1877.02", "second planet", "outer planet")),
                            "mentions_20d": ("20.16" in low or "20.2" in low),
                        })
                out[term] = {"raw_hit_count": len(items), "matched_sanitized": sanitized}
            except Exception as e:
                out[term] = {"parse_error": str(e)}
        else:
            out[term] = {"status": "unavailable_or_error"}
    return out


def check_crossref() -> dict:
    """Query Crossref Works API for journal publications mentioning Kepler-992 / KOI-1877 / KIC 10454632."""
    out = {}
    queries = [
        ("kepler_992", '"Kepler-992"'),
        ("kepler_992_c", '"Kepler-992 c" OR "Kepler-992c"'),
        ("koi_1877", '"KOI-1877" OR "KOI 1877" OR "K01877"'),
        ("koi_1877_02", '"1877.02"'),
        ("kic_10454632", '"10454632"'),
    ]
    for label, q in queries:
        url = (
            f"https://api.crossref.org/works?query.bibliographic={urllib.parse.quote(q)}"
            f"&rows=20&select=DOI,title,container-title,published-print,published-online,author,abstract"
        )
        raw = http_get(url, f"crossref_{label}")
        if raw:
            data = json.loads(raw.decode("utf-8", errors="replace"))
            items = data.get("message", {}).get("items", [])
            cleaned = []
            for it in items:
                title = (it.get("title") or [""])[0]
                abstract = re.sub(r"<[^>]+>", " ", it.get("abstract") or "")
                # Only keep items that actually match one of our target strings in title/abstract
                blob = f"{title} {abstract}".lower()
                relevant = any(tok in blob for tok in ("kepler-992", "koi-1877", "koi 1877", "k01877", "10454632", "1877.02"))
                if relevant:
                    pub = it.get("published-print") or it.get("published-online") or {}
                    year = (pub.get("date-parts") or [[None]])[0][0]
                    cleaned.append({
                        "doi": it.get("DOI"),
                        "year": year,
                        "journal": (it.get("container-title") or [""])[0],
                        "title": title,
                        "mentions_c_or_02": any(tok in blob for tok in ("kepler-992 c", "kepler-992c", "1877.02", "134.8", "67.4", "269.6")),
                    })
            out[label] = {"total_returned": len(items), "relevant_matches": cleaned}
    return out


def check_exoplanet_eu() -> dict:
    """Query Exoplanet.eu VO TAP with strictly allowlisted static columns (no epochs/T0/times)."""
    adql = (
        "SELECT granule_uid, target_name, star_name, period, radius, mass, "
        "semi_major_axis, detection_type, star_teff, star_radius, star_mass, "
        "star_metallicity, star_age, publication_status "
        "FROM exoplanet.epn_core "
        "WHERE star_name LIKE 'Kepler-992%' OR target_name LIKE 'Kepler-992%' "
        "   OR target_name LIKE 'KOI-1877%' OR star_name LIKE 'KOI-1877%'"
    )
    params = urllib.parse.urlencode({
        "request": "doQuery",
        "lang": "adql",
        "format": "json",
        "query": adql,
    })
    url = f"https://voparis-tap-planeto.obspm.fr/tap/sync?{params}"
    raw = http_get(url, "exoplanet_eu_tap")
    if not raw:
        return {"status": "error"}
    data = json.loads(raw.decode("utf-8", errors="replace"))
    cols = [c["name"] for c in data.get("metadata", [])]
    rows = [dict(zip(cols, r)) for r in data.get("data", [])]
    return {"status": "ok", "row_count": len(rows), "rows": rows}


def check_oec() -> dict:
    """Check Open Exoplanet Catalogue static XML for Kepler-992, extracting only static non-time fields."""
    url = "https://raw.githubusercontent.com/OpenExoplanetCatalogue/open_exoplanet_catalogue/master/systems/Kepler-992.xml"
    raw = http_get(url, "open_exoplanet_catalogue_xml")
    if not raw:
        return {"status": "not_found_or_error"}
    root = ET.fromstring(raw)
    ALLOW_TAGS = {"name", "mass", "radius", "temperature", "metallicity", "spectraltype", "period", "semimajoraxis", "list", "discoverymethod", "discoveryyear", "description"}
    planets = []
    for pl in root.iter("planet"):
        pinfo = {}
        for ch in pl:
            if ch.tag in ALLOW_TAGS:
                pinfo.setdefault(ch.tag, []).append((ch.text or "").strip())
        planets.append(pinfo)
    stars = []
    for st in root.iter("star"):
        sinfo = {}
        for ch in st:
            if ch.tag in ALLOW_TAGS:
                sinfo.setdefault(ch.tag, []).append((ch.text or "").strip())
        stars.append(sinfo)
    return {"status": "ok", "stars": stars, "planets": planets}


def main():
    results = {
        "vizier_readmes_and_numeric_koi": check_vizier_readmes_and_numeric_koi(),
        "zooniverse_talk": check_zooniverse_talk(),
        "crossref": check_crossref(),
        "exoplanet_eu": check_exoplanet_eu(),
        "open_exoplanet_catalogue": check_oec(),
    }
    out_path = OUT_DIR / "priority_channels.json"
    out_path.write_text(json.dumps({"results": results, "network_log": net_log}, indent=2))
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes) | Network bytes: {sum(x['bytes'] for x in net_log)}")
    print("\n--- CKS X SB2 Note (5) ---")
    print(results["vizier_readmes_and_numeric_koi"].get("cks10_sb2_note5"))
    print("\n--- Morton+ 2016 t3/t6 & DR25 t7 & Furlan 2018 t6 ---")
    for k in ("morton2016_t3_num", "morton2016_t6_num", "dr25_t7_num", "furlan2018_t6_num"):
        print(f"  {k}: {results['vizier_readmes_and_numeric_koi'].get(k)}")
    print("\n--- Exoplanet.eu ---")
    print(json.dumps(results["exoplanet_eu"], indent=2))
    print("\n--- Open Exoplanet Catalogue ---")
    print(json.dumps(results["open_exoplanet_catalogue"], indent=2))
    print("\n--- Zooniverse Talk ---")
    print(json.dumps(results["zooniverse_talk"], indent=2))
    print("\n--- Crossref Relevant Matches ---")
    print(json.dumps(results["crossref"], indent=2))


if __name__ == "__main__":
    main()
