#!/usr/bin/env python3
"""
08_aliases_mdwarf_rot_github.py
1. Audit ALL legacy aliases & neighbor IDs discovered from VizieR 5" & 60" cones
   across OpenAlex, DataCite, Zenodo, and SIMBAD.
2. Audit K2 M-dwarf rotation, flare, activity, and EB catalogs on VizieR CfA
   (Stelzer+2016, Raetz+2020, Ilin+2019/2021, Reinhold & Hekker 2020, Maxted+2018, etc.)
3. Audit GitHub public K2 candidate/TCE/EB repositories (e.g. jonzink/ScalingK2,
   ekruse, avanderburg, etc.) metadata & catalog CSVs ONLY (no flux/lightcurves).
4. Check Pristine DR1 (J/A+A/692/A115) column definitions for Pvar & Zinn+2022 (J/ApJ/926/191)
   column definitions to document exact meaning of VizieR hits.

STRICT POLICY: Metadata & catalog tables ONLY. Zero flux, light curve, pixel, or RV downloads.
"""

import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

RA = 199.67312
DEC = -10.36740
EPIC_ID = "212609826"
TIC_ID = "178927572"
GAIA_ID = "3623596635563322112"

LEGACY_ALIASES = [
    "0796-0243830",          # USNO-B1.0
    "0796-0249019",          # NOMAD1
    "S6ZU000899",            # GSC2.3
    "131841.5-102202",       # CMC14/CMC15
    "95551996731719522",     # PS1 objID
    "URAT1-399073760",       # URAT1
    "399073760",             # URAT1 bare
    "107218157",             # SKYM2 (SkyMapper DR2)
    "0750-08095729",         # USNO-A2.0
    "J131841.57-102202.59",  # VST-ATLAS
    "692_000373_zg_c08_q2",  # Arevalo+2026 ZTF OID
]

NEIGHBOR_ALIASES = [
    "212608294",             # EPIC neighbor (2' south)
    "178927571",             # TIC neighbor (40.3" NW)
    "952846215",             # TIC neighbor (37.1")
    "3623596631267533952",   # Gaia neighbor (37.0")
    "3623599590500822016",   # Gaia neighbor (40.5")
    "13183953-1021353",      # 2MASS neighbor (40.3")
    "13184236-1024083",      # 2MASS neighbor (EPIC 212608294)
]

OUT_DIR = Path(__file__).resolve().parent.parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "k2-biblio-audit/1.0 (metadata-only bibliographic check)"}


def http_get(url: str, timeout: int = 45) -> str:
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def check_aliases_literature():
    print("[1/4] Checking all legacy aliases & neighbor IDs across OpenAlex & DataCite...")
    out = {"legacy_aliases": {}, "neighbor_aliases": {}}
    for bucket, lst in [("legacy_aliases", LEGACY_ALIASES), ("neighbor_aliases", NEIGHBOR_ALIASES)]:
        for alias in lst:
            entry = {}
            try:
                u = f"https://api.openalex.org/works?search=%22{urllib.parse.quote(alias)}%22&per-page=5"
                d = json.loads(http_get(u, timeout=25))
                cnt = d.get("meta", {}).get("count", 0)
                entry["openalex_count"] = cnt
                if cnt > 0:
                    entry["openalex_top"] = [
                        {"title": w.get("title"), "year": w.get("publication_year"), "doi": w.get("doi")}
                        for w in d.get("results", [])[:3]
                    ]
                    # Filter out numeric collisions for short numbers like 107218157/399073760
                    print(f"  OpenAlex [{alias}]: count={cnt} top={entry['openalex_top'][0]['title'] if entry['openalex_top'] else ''}")
            except Exception as e:
                entry["openalex_err"] = str(e)
            try:
                u2 = f"https://api.datacite.org/dois?query=%22{urllib.parse.quote(alias)}%22&page[size]=5"
                d2 = json.loads(http_get(u2, timeout=25))
                tot = d2.get("meta", {}).get("total", 0)
                entry["datacite_total"] = tot
                if tot > 0:
                    entry["datacite_top"] = [
                        {"doi": it.get("id"), "title": (it.get("attributes", {}).get("titles") or [{}])[0].get("title")}
                        for it in d2.get("data", [])[:3]
                    ]
                    print(f"  DataCite [{alias}]: total={tot}")
            except Exception as e:
                entry["datacite_err"] = str(e)
            out[bucket][alias] = entry
            time.sleep(0.15)
    (OUT_DIR / "legacy_and_neighbor_aliases_audit.json").write_text(json.dumps(out, indent=2))
    print("  Saved legacy_and_neighbor_aliases_audit.json")


def check_mdwarf_rot_flare_eb_vizier():
    print("\n[2/4] Auditing K2 M-dwarf rotation, flare, activity, and EB catalogs on VizieR CfA...")
    viz = "https://vizier.cfa.harvard.edu/viz-bin"
    cats = [
        ("J/A+A/635/A43", "Reinhold & Hekker 2020 K2 C0-C18 stellar rotation"),
        ("J/MNRAS/463/1844", "Stelzer+2016 K2 M-dwarf rotation and flares"),
        ("J/A+A/637/A22", "Raetz+2020 K2 M-dwarf rotation and flares C0-C18"),
        ("J/A+A/622/A133", "Ilin+2019 K2 open cluster flares"),
        ("J/A+A/645/A42", "Ilin+2021 K2 flares"),
        ("J/MNRAS/489/437", "Doyle+2019 K2 M-dwarf flares"),
        ("J/AJ/159/60", "Gunther+2020 TESS M-dwarf flares"),
        ("J/ApJ/912/127", "Popinchalk+2021 M-dwarf rotation"),
        ("J/ApJS/255/17", "Santos+2021 Kepler/K2 rotation"),
        ("J/ApJ/879/49", "Zink+2019 / K2"),
        ("J/ApJS/265/4", "K2 / TESS"),
        ("J/MNRAS/456/2260", "Armstrong+2016 K2 Variable Catalogue II"),
        ("J/A+A/619/A97", "Maxted+2018 / K2 EBs"),
        ("J/MNRAS/479/5491", "K2 EBs / variables"),
        ("J/AJ/163/244", "Christiansen+2022 Scaling K2 V"),
        ("J/AJ/162/259", "Zink+2021 Scaling K2 IV"),
        ("J/ApJS/259/33", "Kunimoto+2022 QLP faint star search"),
    ]
    res = {}
    for cid, desc in cats:
        u = f"{viz}/asu-tsv?-source={urllib.parse.quote(cid)}&-c={RA}%20{DEC}&-c.rs=180&-out.max=20"
        try:
            tsv = http_get(u, timeout=35)
            dlines = [ln for ln in tsv.splitlines() if ln and not ln.startswith("#") and not ln.startswith("---")]
            res[cid] = {"desc": desc, "lines": len(dlines), "preview": dlines[:8]}
            if len(dlines) > 0:
                print(f"  HIT [{cid}] ({desc}): {len(dlines)} lines")
                for dl in dlines[:4]:
                    print(f"    -> {dl[:160]}")
            else:
                print(f"  0   [{cid}] ({desc})")
        except Exception as e:
            res[cid] = {"desc": desc, "error": str(e)}
            print(f"  ERR [{cid}]: {e}")
    (OUT_DIR / "mdwarf_rot_flare_vizier_audit.json").write_text(json.dumps(res, indent=2))


def check_github_k2_catalogs():
    print("\n[3/4] Checking GitHub K2 candidate/TCE repositories (metadata & small catalog CSVs only)...")
    # Check key known K2 candidate repos directly via GitHub API (no auth needed for low-rate requests)
    repos = [
        "jonzink/ScalingK2",
        "jonzink/EDI_Vetter",
        "jonzink/EDI_Vetter_unplugged",
        "ekruse/k2_c0_c8",
        "oxloop/k2sc",
    ]
    out = {"repos": {}, "code_or_repo_search": {}}
    gh_hdrs = {**HEADERS, "Accept": "application/vnd.github+json"}
    for repo in repos:
        try:
            req = urllib.request.Request(f"https://api.github.com/repos/{repo}/contents", headers=gh_hdrs)
            with urllib.request.urlopen(req, timeout=25) as r:
                items = json.loads(r.read().decode())
            out["repos"][repo] = [{"name": i.get("name"), "type": i.get("type"), "size": i.get("size"), "download_url": i.get("download_url")} for i in items if isinstance(i, dict)]
            print(f"  GitHub {repo}: {len(items)} root entries")
        except Exception as e:
            out["repos"][repo] = {"error": str(e)}
            print(f"  GitHub {repo}: {e}")

    # Search GitHub repositories mentioning K2 candidates / TCEs / Scaling K2 / occulta
    for q in ["Scaling K2", "K2 planet candidates", "212609826", "178927572"]:
        try:
            req = urllib.request.Request(
                f"https://api.github.com/search/repositories?q={urllib.parse.quote(q)}&per_page=10",
                headers=gh_hdrs,
            )
            with urllib.request.urlopen(req, timeout=25) as r:
                d = json.loads(r.read().decode())
            out["code_or_repo_search"][q] = {
                "total": d.get("total_count"),
                "items": [{"full_name": it["full_name"], "desc": it.get("description")} for it in d.get("items", [])],
            }
            print(f"  GitHub repo search '{q}': total={d.get('total_count')}")
        except Exception as e:
            out["code_or_repo_search"][q] = {"error": str(e)}
    (OUT_DIR / "github_k2_repos_audit.json").write_text(json.dumps(out, indent=2))


def check_pristine_and_zinn_readme():
    print("\n[4/4] Fetching VizieR ReadMe metadata for J/A+A/692/A115, J/A+A/705/A247, J/ApJ/926/191...")
    out = {}
    for cat in ["J/A+A/692/A115", "J/A+A/705/A247", "J/ApJ/926/191", "J/ApJS/247/28"]:
        u = f"https://vizier.cfa.harvard.edu/viz-bin/ReadMe/{cat}"
        try:
            txt = http_get(u, timeout=30)
            out[cat] = txt[:4000]
            print(f"  ReadMe {cat}: {len(txt)} chars")
        except Exception as e:
            out[cat] = f"ERR: {e}"
    (OUT_DIR / "vizier_hit_readmes.json").write_text(json.dumps(out, indent=2))


if __name__ == "__main__":
    for fn in [
        check_aliases_literature,
        check_mdwarf_rot_flare_eb_vizier,
        check_github_k2_catalogs,
        check_pristine_and_zinn_readme,
    ]:
        try:
            fn()
        except Exception as exc:
            print(f"  [WARN] {fn.__name__} failed: {exc}", file=sys.stderr)
    print("\nDone step 8.")
