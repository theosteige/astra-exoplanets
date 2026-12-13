#!/usr/bin/env python3
"""
13_neighbor_exofop_and_exominer_check.py
1. Check ExoFOP-TESS JSON metadata (NO file downloads!) for all nearby TIC stars
   within ~2 arcmin (TIC 178927571 at 40.3", TIC 952846215 at 37.1", TIC 178927576 /
   EPIC 212608294 at 126.2").
2. Check nasa/ExoMiner GitHub README/metadata for public TESS TCE prediction tables.
3. Check K2 Guest Observer target lists (GO6016, GO17011, GO17068) & Guzik K2 publications
   via OpenAlex to see if EPIC 212609826 appeared in any GO PI paper.

STRICT POLICY: Metadata and catalog tables ONLY. Zero flux, light curve, pixel, or RV downloads.
"""

import json
import urllib.parse
import urllib.request
from pathlib import Path

OUT_DIR = Path(__file__).resolve().parent.parent / "data"
HEADERS = {"User-Agent": "k2-biblio-audit/1.0 (metadata-only bibliographic check)"}


def get(url, timeout=30, extra_hdrs=None):
    req = urllib.request.Request(url, headers={**HEADERS, **(extra_hdrs or {})})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")


def main():
    out = {"neighbors_exofop": {}, "guzik_k2_papers": [], "exominer_repo": {}}

    # 1. ExoFOP-TESS JSON metadata for neighbors
    for tid, desc in [
        ("178927571", "Neighbor 40.3\" NW (G=17.50, T=16.56)"),
        ("952846215", "Neighbor 37.1\" SE (G=19.28, T=18.47)"),
        ("178927576", "Neighbor 126.2\" S (EPIC 212608294, K2 C6 target)"),
    ]:
        try:
            d = json.loads(get(f"https://exofop.ipac.caltech.edu/tess/target.php?id={tid}&json"))
            summary = {
                "desc": desc,
                "star_names": d.get("basic_info", {}).get("star_names"),
                "k2_campaign": d.get("basic_info", {}).get("k2_campaign"),
                "n_tois": len(d.get("tois", [])),
                "n_ctois": len(d.get("ctois", [])),
                "n_planet_params": len(d.get("planet_parameters", [])),
                "n_files": len(d.get("files", [])),
                "n_imaging": len(d.get("imaging", [])),
                "n_spectroscopy": len(d.get("spectroscopy", [])),
                "n_time_series": len(d.get("time_series", [])),
                "files_meta": [{"fname": f.get("fname"), "fdesc": f.get("fdesc")} for f in d.get("files", [])],
            }
            out["neighbors_exofop"][tid] = summary
            print(f"  ExoFOP neighbor TIC {tid} ({desc}): TOIs={summary['n_tois']}, CTOIs={summary['n_ctois']}, planets={summary['n_planet_params']}, files={summary['n_files']}")
        except Exception as e:
            out["neighbors_exofop"][tid] = {"desc": desc, "error": str(e)}
            print(f"  ExoFOP neighbor TIC {tid} err: {e}")

    # 2. Joyce Guzik K2 papers via OpenAlex
    try:
        u = "https://api.openalex.org/works?search=" + urllib.parse.quote("Guzik K2 Campaign") + "&per-page=15"
        d = json.loads(get(u))
        for w in d.get("results", []):
            auths = [a.get("author", {}).get("display_name", "") for a in w.get("authorships", [])]
            if any("guzik" in a.lower() for a in auths):
                out["guzik_k2_papers"].append({
                    "year": w.get("publication_year"),
                    "doi": w.get("doi"),
                    "title": w.get("title"),
                })
        print(f"  Joyce Guzik K2 papers found: {len(out['guzik_k2_papers'])}")
        for p in out["guzik_k2_papers"]:
            print(f"    {p['year']} | {p['doi']} | {p['title']}")
    except Exception as e:
        out["guzik_k2_papers"] = {"error": str(e)}

    # 3. nasa/ExoMiner GitHub root + README check for Zenodo DOI of TESS catalog
    try:
        readme_meta = json.loads(get("https://api.github.com/repos/nasa/ExoMiner/readme", extra_hdrs={"Accept": "application/vnd.github+json"}))
        import base64
        readme_txt = base64.b64decode(readme_meta.get("content", "")).decode("utf-8", errors="replace")
        import re
        zen_links = sorted(set(re.findall(r"https?://[^\s\)\"']*(?:zenodo|10\.5281)[^\s\)\"']*", readme_txt)))
        out["exominer_repo"] = {"zenodo_links": zen_links}
        print(f"  nasa/ExoMiner Zenodo links: {zen_links}")
    except Exception as e:
        out["exominer_repo"] = {"error": str(e)}

    (OUT_DIR / "neighbors_guzik_exominer_audit.json").write_text(json.dumps(out, indent=2))
    print("Saved neighbors_guzik_exominer_audit.json")


if __name__ == "__main__":
    main()
