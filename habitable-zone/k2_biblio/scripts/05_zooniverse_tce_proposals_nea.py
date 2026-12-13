#!/usr/bin/env python3
"""
05_zooniverse_tce_proposals_nea.py
1. Proper project-scoped Zooniverse Talk search (Exoplanet Explorers, Planet Hunters TESS,
   Eclipsing Binary Patrol, SuperWASP Variable Stars, etc.)
2. NASA Exoplanet Archive fixed PS / PSCompPars / K2PandC / TOI queries + period-harmonic check
3. MAST TESS SPOC TCE catalog index check (Sectors 46, 91, multi-sector TCE summary CSVs ONLY)
4. AAVSO VSX direct web search + ASAS-SN Skypatrol / Variable Star catalog metadata check
5. SIMBAD direct identifier checks (for target + neighbors)

STRICT POLICY: Metadata and catalog tables ONLY. Zero flux/lightcurve/pixel/RV downloads.
"""

import csv
import io
import json
import re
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
NEIGHBOR_IDS = ["212608294", "178927571", "952846215"]
TARGET_P = 17.95124
TARGET_BJD = 2457220.43759
TARGET_BKJD = 2387.43759

OUT_DIR = Path(__file__).resolve().parent.parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "k2-biblio-audit/1.0 (metadata-only bibliographic check)"}


def http_get(url: str, headers: dict | None = None, timeout: int = 60) -> str:
    hdrs = {**HEADERS, **(headers or {})}
    req = urllib.request.Request(url, headers=hdrs)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def audit_zooniverse_projects():
    print("[1/5] Resolving Zooniverse exoplanet/variable projects & searching Talk properly...")
    z_hdrs = {"Accept": "application/vnd.api+json; version=1"}
    slugs = [
        "ianc2/exoplanet-explorers",
        "nora-dot-eisner/planet-hunters-tess",
        "vbkostov/eclipsing-binary-patrol",
        "ajnorton/superwasp-variable-stars",
        "mschwamb/planet-hunters-ngts",
        "hughdickinson/superwasp-black-hole-hunters",
    ]
    projects = {}
    for slug in slugs:
        try:
            u = f"https://www.zooniverse.org/api/projects?slug={urllib.parse.quote(slug)}"
            d = json.loads(http_get(u, headers=z_hdrs, timeout=30))
            if d.get("projects"):
                p = d["projects"][0]
                projects[slug] = {"id": p["id"], "display_name": p.get("display_name")}
                print(f"  Project {slug} -> id={p['id']} ({p.get('display_name')})")
        except Exception as e:
            projects[slug] = {"error": str(e)}

    terms = [EPIC_ID, TIC_ID, GAIA_ID, "13184159-1022026"] + NEIGHBOR_IDS
    talk_results = {"projects": projects, "searches": {}}
    for slug, pinfo in projects.items():
        if "id" not in pinfo:
            continue
        pid = pinfo["id"]
        talk_results["searches"][slug] = {}
        for term in terms:
            # Check comments & discussions in section=project-{pid}
            url = (
                f"https://talk.zooniverse.org/searches?"
                f"section=project-{pid}&query={urllib.parse.quote(term)}"
                f"&types[]=comments&types[]=discussions&page_size=20"
            )
            try:
                raw = http_get(url, headers=z_hdrs, timeout=30)
                d = json.loads(raw)
                hits = d.get("searches", [])
                talk_results["searches"][slug][term] = {
                    "count": len(hits),
                    "hits": hits[:10],
                }
                if hits:
                    print(f"  *** ZOONIVERSE TALK HIT in {slug} for '{term}': {len(hits)} hits! ***")
                    for h in hits[:3]:
                        print(f"      -> {json.dumps(h)[:220]}")
            except Exception as e:
                talk_results["searches"][slug][term] = {"error": str(e)}
            time.sleep(0.15)

    # Also check Zooniverse Talk tags directly for EPIC / TIC
    talk_results["tag_checks"] = {}
    for slug, pinfo in projects.items():
        if "id" not in pinfo:
            continue
        pid = pinfo["id"]
        for term in [EPIC_ID, f"epic-{EPIC_ID}", TIC_ID, f"tic-{TIC_ID}", f"tic{TIC_ID}"]:
            url = f"https://talk.zooniverse.org/tags?section=project-{pid}&name={urllib.parse.quote(term)}"
            try:
                d = json.loads(http_get(url, headers=z_hdrs, timeout=20))
                tags = d.get("tags", [])
                if tags:
                    talk_results["tag_checks"][f"{slug}:{term}"] = tags
                    print(f"  *** ZOONIVERSE TAG HIT {slug} '{term}': {len(tags)} ***")
            except Exception:
                pass

    (OUT_DIR / "zooniverse_scoped_audit.json").write_text(json.dumps(talk_results, indent=2))
    print("  Saved zooniverse_scoped_audit.json")


def audit_nea_fixed():
    print("\n[2/5] Running fixed NASA Exoplanet Archive TAP queries (PS, PSCompPars, K2PandC, TOI)...")
    nea_tap = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
    queries = {
        "ps_cone_300arcsec": (
            f"SELECT pl_name, hostname, tic_id, pl_orbper, pl_tranmid, ra, dec "
            f"FROM ps WHERE ra BETWEEN {RA-0.085} AND {RA+0.085} AND dec BETWEEN {DEC-0.085} AND {DEC+0.085}"
        ),
        "ps_id": (
            f"SELECT pl_name, hostname, tic_id, pl_orbper, pl_tranmid, ra, dec "
            f"FROM ps WHERE tic_id LIKE '%{TIC_ID}%' OR hostname LIKE '%{EPIC_ID}%'"
        ),
        "pscomppars_cone_300arcsec": (
            f"SELECT pl_name, hostname, tic_id, pl_orbper, pl_tranmid, ra, dec "
            f"FROM pscomppars WHERE ra BETWEEN {RA-0.085} AND {RA+0.085} AND dec BETWEEN {DEC-0.085} AND {DEC+0.085}"
        ),
        "k2pandc_cone_600arcsec": (
            f"SELECT pl_name, epic_hostname, epic_candname, k2_campaigns_num, disposition, pl_orbper, pl_tranmid, ra, dec "
            f"FROM k2pandc WHERE ra BETWEEN {RA-0.17} AND {RA+0.17} AND dec BETWEEN {DEC-0.17} AND {DEC+0.17}"
        ),
        "k2pandc_all_c6_c17_near_period": (
            f"SELECT pl_name, epic_hostname, epic_candname, disposition, pl_orbper, pl_tranmid, pl_trandep, ra, dec "
            f"FROM k2pandc WHERE (pl_orbper BETWEEN 17.85 AND 18.05 OR pl_orbper BETWEEN 8.92 AND 9.03 OR pl_orbper BETWEEN 35.75 AND 36.05) "
            f"AND ra BETWEEN {RA-2.0} AND {RA+2.0} AND dec BETWEEN {DEC-2.0} AND {DEC+2.0}"
        ),
        "toi_cone_600arcsec": (
            f"SELECT toi, tid, tfopwg_disp, pl_orbper, pl_tranmid, pl_trandep, ra, dec "
            f"FROM toi WHERE ra BETWEEN {RA-0.17} AND {RA+0.17} AND dec BETWEEN {DEC-0.17} AND {DEC+0.17}"
        ),
    }
    res = {}
    for k, q in queries.items():
        try:
            u = f"{nea_tap}?query={urllib.parse.quote(q)}&format=json"
            rows = json.loads(http_get(u, timeout=45))
            res[k] = rows
            print(f"  NEA {k}: {len(rows)} rows")
            for r in rows[:5]:
                print(f"    -> {r}")
        except Exception as e:
            res[k] = {"error": str(e)}
            print(f"  NEA {k} err: {e}")
    (OUT_DIR / "nea_extended_audit.json").write_text(json.dumps(res, indent=2))


def audit_mast_tess_tces():
    print("\n[3/5] Auditing MAST TESS SPOC TCE catalog CSVs (Sectors 46, 91, and multi-sector)...")
    # List index at https://archive.stsci.edu/missions/tess/catalogs/tce/
    idx_url = "https://archive.stsci.edu/missions/tess/catalogs/tce/"
    out = {"index_files_checked": [], "hits": []}
    try:
        html = http_get(idx_url, timeout=45)
        csv_files = re.findall(r'href="([^"]+\.csv)"', html)
        # Filter for s0046, s0091, or multi-sector ranges spanning 46 or 91
        relevant = []
        for fn in sorted(set(csv_files)):
            m = re.search(r"s(\d{4})-s(\d{4})", fn)
            if m:
                s1, s2 = int(m.group(1)), int(m.group(2))
                if (s1 <= 46 <= s2) or (s1 <= 91 <= s2):
                    relevant.append(fn)
        print(f"  Found {len(relevant)} TESS SPOC TCE catalog CSVs covering Sector 46 or 91: {relevant}")
        for fn in relevant:
            url = urllib.parse.urljoin(idx_url, fn)
            try:
                raw = http_get(url, timeout=60)
                lines = [ln for ln in raw.splitlines() if ln and not ln.startswith("#")]
                reader = csv.DictReader(lines)
                n_rows = 0
                fn_hits = []
                for row in reader:
                    n_rows += 1
                    tic = str(row.get("ticid", row.get("TICID", ""))).strip()
                    if tic in ([TIC_ID] + NEIGHBOR_IDS):
                        fn_hits.append(row)
                out["index_files_checked"].append({"file": fn, "rows_scanned": n_rows, "hits": len(fn_hits)})
                print(f"    {fn}: scanned {n_rows} TCEs, hits={len(fn_hits)}")
                if fn_hits:
                    print(f"      *** TESS SPOC TCE HIT in {fn}: {fn_hits} ***")
                    out["hits"].append({"file": fn, "rows": fn_hits})
            except Exception as e:
                out["index_files_checked"].append({"file": fn, "error": str(e)})
                print(f"    {fn} err: {e}")
    except Exception as e:
        out["error"] = str(e)
        print(f"  MAST TCE index error: {e}")
    (OUT_DIR / "mast_tess_spoc_tce_audit.json").write_text(json.dumps(out, indent=2))


def audit_simbad_by_id():
    print("\n[4/5] Direct SIMBAD identifier queries (target + neighbors)...")
    ep = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
    ids = [
        f"EPIC {EPIC_ID}",
        f"TIC {TIC_ID}",
        f"Gaia DR3 {GAIA_ID}",
        f"Gaia DR2 {GAIA_ID}",
        "2MASS J13184159-1022026",
        "WISE J131841.56-102202.6",
        "AllWISE J131841.56-102202.6",
        "EPIC 212608294",
        "TIC 178927571",
    ]
    in_clause = ",".join(f"'{x}'" for x in ids)
    q = f"""
        SELECT i.id, b.main_id, b.otype_txt, b.ra, b.dec, b.nbref
        FROM ident AS i
        JOIN basic AS b ON i.oidref = b.oid
        WHERE i.id IN ({in_clause})
    """
    payload = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": q}).encode()
    req = urllib.request.Request(ep, data=payload, headers={**HEADERS, "Content-Type": "application/x-www-form-urlencoded"})
    with urllib.request.urlopen(req, timeout=45) as resp:
        data = json.loads(resp.read().decode("utf-8", errors="replace"))
    cols = [c["name"] for c in data.get("metadata", [])]
    rows = [dict(zip(cols, r)) for r in data.get("data", [])]
    (OUT_DIR / "simbad_direct_id_audit.json").write_text(json.dumps(rows, indent=2))
    print(f"  SIMBAD direct ID matches: {len(rows)}")
    for r in rows:
        print(f"    -> {r}")


def audit_vsx_live():
    print("\n[5/5] Querying AAVSO VSX live API (300\" cone + ID search)...")
    res = {}
    for label, url in [
        ("cone_300arcsec", f"https://www.aavso.org/vsx/index.php?view=api.list&ra={RA}&dec={DEC}&radius=0.0833&format=json"),
        ("id_epic", f"https://www.aavso.org/vsx/index.php?view=api.object&ident=EPIC+{EPIC_ID}&format=json"),
        ("id_tic", f"https://www.aavso.org/vsx/index.php?view=api.object&ident=TIC+{TIC_ID}&format=json"),
        ("id_2mass", f"https://www.aavso.org/vsx/index.php?view=api.object&ident=2MASS+J13184159-1022026&format=json"),
    ]:
        try:
            txt = http_get(url, timeout=45)
            res[label] = json.loads(txt) if txt.strip().startswith("{") else txt[:500]
            print(f"  VSX {label}: {str(res[label])[:200]}")
        except Exception as e:
            res[label] = {"error": str(e)}
            print(f"  VSX {label} err: {e}")
    (OUT_DIR / "vsx_live_audit.json").write_text(json.dumps(res, indent=2))


if __name__ == "__main__":
    for fn in [audit_zooniverse_projects, audit_nea_fixed, audit_mast_tess_tces, audit_simbad_by_id, audit_vsx_live]:
        try:
            fn()
        except Exception as exc:
            print(f"  [WARN] {fn.__name__} failed: {exc}", file=sys.stderr)
    print("\nDone step 5.")
