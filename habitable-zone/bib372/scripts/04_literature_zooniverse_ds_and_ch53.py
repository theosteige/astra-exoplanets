#!/usr/bin/env python3
"""
Step 4:
1) Exact C5 channel comparison (211407372 vs 211732823 from static c05.stars), C5 GO proposal titles
   (GO5006, GO5011, GO5020, GO5060), and Channel 53 (Mod 16.1) / C5 bad-cadence search in public
   non-MAST pipelines/docs (K2SC, K2SFF, lightkurve, KeplerGO).
2) Literature & Repository Audit (strictly NO arxiv.org, OpenAlex, ESA TAP, NEA, ExoFOP, MAST;
   blind to C6-C19 & TESS):
   - Crossref API (all target aliases + 211732823 + positive control K2-95 / 211916756)
   - DataCite API
   - Zenodo API (target IDs + Pope+2016 / LaCourse / K2 C5 bad-cadence search + K2-95 control)
   - K2-OjOS published PDF (Castro-Gonzalez+2022; temp PDF under ./bib372/.tmp deleted immediately)
   - Non-TESS Zooniverse Talk ONLY (Exoplanet Explorers 3757, SuperWASP 6767, NGTS 11435;
     NEVER Planet Hunters TESS / Planet Patrol / EB Patrol!)
3) DS / Mirror / Search-Gap Probes (no auth/credentials, respecting all HTTP refusals/limits,
   verified live via known C5 positive control K2-95 / EPIC 211916756):
   - ADS / SciX unauth status probe
   - CDS Strasbourg alternate endpoints (vizier.u-strasbg.fr, cdsarc.cds.unistra.fr, cdsxmatch.u-strasbg.fr)
   - Semantic Scholar unauth API probe
   - Europe PMC REST API
   - Harvard DASCH reachability/metadata probe (no light curves/images!)

Strict compliance:
- Works exclusively under ./bib372; strictly relative paths; single worker; python3 -B
- Fully blind to ALL later K2 campaigns (C6-C19, esp. C18) and ALL TESS data/exposures/predictions/calendars
- ZERO arxiv.org, OpenAlex, ESA TAP, NASA Exoplanet Archive, ExoFOP, MAST
- ZERO light curves, fluxes, images, spectra, cadence measurements, RVs, or target/neighbor event series
"""
import json
import os
import re
import subprocess
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bib372/data", exist_ok=True)
os.makedirs("bib372/.tmp", exist_ok=True)

BLOCKED_HOSTS = (
    "arxiv.org",
    "openalex.org",
    "gea.esac.esa.int",
    "exoplanetarchive.ipac.caltech.edu",
    "exofop.ipac.caltech.edu",
    "mast.stsci.edu",
    "archive.stsci.edu",
)

LATER_OR_TESS_RE = re.compile(
    r"\b(?:C(?:6|7|8|9|1\d)|Campaign\s*(?:6|7|8|9|1\d)|GO(?:6|7|8|9|1\d)\d{3}|TESS|TOI[-\s]*\d+|Sector\s*\d+)\b",
    re.IGNORECASE,
)

TARGET_QUERIES = [
    ("EPIC", "211407372"),
    ("TIC", "366399453"),
    ("Gaia", "649234098348072448"),
    ("2MASS", "08243911+1145137"),
    ("UCAC4", "509-045751"),
    ("APASS", "41713399"),
    ("PH_comp_211732823", "211732823"),
]


def fetch_url(url, headers=None, max_bytes=3_000_000, timeout=12):
    low = url.lower()
    if any(b in low for b in BLOCKED_HOSTS):
        return 0, b"BLOCKED by policy"
    hdrs = {"User-Agent": "bib372-audit/1.0 (static-metadata-only; C5-only; no-TESS)"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status, r.read(max_bytes)
    except urllib.error.HTTPError as e:
        return e.code, e.read(600)
    except Exception as e:
        return 0, str(e).encode("utf-8")


def fetch_json(url, headers=None, timeout=12):
    st, raw = fetch_url(url, headers=headers, timeout=timeout)
    txt = raw.decode("utf-8", errors="replace") if isinstance(raw, bytes) else str(raw)
    if st == 200:
        try:
            return st, json.loads(txt)
        except Exception as e:
            return st, {"parse_error": str(e), "preview": txt[:200]}
    return st, {"error": txt[:260]}


def scrub_later_or_tess(s):
    if not s:
        return s
    out = []
    for ln in str(s).splitlines():
        if LATER_OR_TESS_RE.search(ln):
            out.append("[LATER-CAMPAIGN-OR-TESS-REDACTED]")
        else:
            out.append(ln)
    return "\n".join(out)


def part1_channels_go_and_c5_pipelines():
    out = {"c05_channels": {}, "go_proposals": {}, "pipeline_c5_cadence_checks": {}}

    # 1. Exact comma-separated c05.stars channel lookup (static EPIC, Kp, Channel, flag)
    st, raw = fetch_url("https://raw.githubusercontent.com/rodluger/everest/master/everest/missions/k2/tables/c05.stars", max_bytes=2_000_000)
    if st == 200:
        txt = raw.decode("utf-8", errors="replace")
        wanted = {"211407372", "211732823", "211916756", "212110888"}
        for ln in txt.splitlines():
            parts = [p.strip() for p in ln.split(",")]
            if parts and parts[0] in wanted:
                out["c05_channels"][parts[0]] = {
                    "epic": parts[0],
                    "kp_mag": parts[1] if len(parts) > 1 else None,
                    "channel": int(parts[2]) if len(parts) > 2 and parts[2].isdigit() else (parts[2] if len(parts) > 2 else None),
                    "extra_flag": parts[3] if len(parts) > 3 else None,
                }
        print("  [c05.stars channels]:", out["c05_channels"], flush=True)

    # 2. C5 Approved GO Programs titles for GO5006, GO5011, GO5020, GO5060 (from KeplerScienceWebsite)
    st_go, raw_go = fetch_url("https://raw.githubusercontent.com/KeplerGO/KeplerScienceWebsite/master/content/pages/k2-observing/approved-programs.md", max_bytes=2_500_000)
    if st_go != 200:
        # Try alternate filename
        st_go, raw_go = fetch_url("https://raw.githubusercontent.com/KeplerGO/KeplerScienceWebsite/master/content/pages/k2-observing/k2-approved-programs.md", max_bytes=2_500_000)
    if st_go == 200:
        gotxt = raw_go.decode("utf-8", errors="replace")
        for pid in ("GO5006", "GO5011", "GO5020", "GO5060", "GO5007", "GO5029", "GO5033"):
            m = re.search(rf".{{0,40}}{pid}.{{0,300}}", gotxt, re.I)
            if m:
                out["go_proposals"][pid] = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", m.group(0))).strip()
        print("  [C5 GO proposals]:", out["go_proposals"], flush=True)
    else:
        out["go_proposals"] = {"status": st_go}

    # 3. Check K2SC (OxExoplanet/k2sc) and lightkurve (lightkurve/lightkurve) for any hardcoded C5 bad cadences / Ch53 rolling band
    pipe_urls = [
        ("k2sc_k2data_py", "https://raw.githubusercontent.com/OxExoplanet/k2sc/master/src/k2data.py"),
        ("k2sc_campaign_py", "https://raw.githubusercontent.com/OxExoplanet/k2sc/master/src/campaigns.py"),
        ("lightkurve_utils_py", "https://raw.githubusercontent.com/lightkurve/lightkurve/main/src/lightkurve/utils.py"),
    ]
    for name, url in pipe_urls:
        st_p, raw_p = fetch_url(url, max_bytes=1_000_000)
        if st_p == 200:
            ptxt = raw_p.decode("utf-8", errors="replace")
            snips = []
            for m in re.finditer(r"(?:1104\d\d|2365\.|campaign\s*==\s*5|c05|bad_cadence|quality|rolling|channel\s*53|argabright|thruster|coarse)", ptxt, re.I):
                s = ptxt[max(0, m.start()-100):m.end()+200].replace("\n", " ")
                if not LATER_OR_TESS_RE.search(s):
                    snips.append(re.sub(r"\s+", " ", s).strip())
            out["pipeline_c5_cadence_checks"][name] = {"status": st_p, "n_snips": len(snips), "snips": snips[:12]}
            print(f"  [PIPE {name}] st={st_p} snips={len(snips)}", flush=True)
        else:
            out["pipeline_c5_cadence_checks"][name] = {"status": st_p}
    return out


def part2_crossref_datacite_zenodo():
    out = {"crossref": {}, "datacite": {}, "zenodo": {}}

    # Positive controls first (K2-95 / EPIC 211916756)
    st_cr, d_cr = fetch_json(f"https://api.crossref.org/works?query={urllib.parse.quote('\"K2-95\"')}&rows=5")
    out["crossref"]["positive_control_K2_95"] = {
        "status": st_cr,
        "count": len(d_cr.get("message", {}).get("items", [])) if st_cr == 200 and isinstance(d_cr, dict) else 0,
        "titles": [((it.get("title") or [""])[0])[:100] for it in (d_cr.get("message", {}).get("items", [])[:3] if st_cr == 200 and isinstance(d_cr, dict) else [])],
    }
    st_dc, d_dc = fetch_json(f"https://api.datacite.org/dois?query={urllib.parse.quote('\"K2-95\" OR \"211916756\"')}&page[size]=5")
    out["datacite"]["positive_control_K2_95"] = {
        "status": st_dc,
        "total": d_dc.get("meta", {}).get("total") if st_dc == 200 and isinstance(d_dc, dict) else None,
    }
    st_zn, d_zn = fetch_json(f"https://zenodo.org/api/records?q={urllib.parse.quote('\"K2-95\" OR \"211916756\"')}&size=5")
    out["zenodo"]["positive_control_K2_95"] = {
        "status": st_zn,
        "total": d_zn.get("hits", {}).get("total") if st_zn == 200 and isinstance(d_zn, dict) else None,
    }
    print(f"  [BIB CONTROLS K2-95] Crossref={out['crossref']['positive_control_K2_95']['count']} | DataCite={out['datacite']['positive_control_K2_95']['total']} | Zenodo={out['zenodo']['positive_control_K2_95']['total']}", flush=True)

    # Target & alias queries (exact-phrase quoted to prevent noise; scrub any C6-C19/TESS!)
    for lbl, qterm in TARGET_QUERIES:
        # Crossref
        q_exact = urllib.parse.quote(f'"{qterm}"')
        st, d = fetch_json(f"https://api.crossref.org/works?query={q_exact}&rows=5")
        kept = []
        if st == 200 and isinstance(d, dict):
            for it in d.get("message", {}).get("items", []):
                title = (it.get("title") or [""])[0]
                doi = it.get("DOI", "")
                blob = f"{title} {doi} {it.get('abstract', '')}"
                # Verify the exact token actually appears in title/abstract/metadata (Crossref can fuzzy match!)
                if qterm.lower() in blob.lower():
                    if LATER_OR_TESS_RE.search(title):
                        kept.append({"doi": doi, "title": "[LATER-OR-TESS-REDACTED]"})
                    else:
                        kept.append({"doi": doi, "title": scrub_later_or_tess(title)[:150], "year": (it.get("issued", {}).get("date-parts", [[None]])[0][0])})
        out["crossref"][lbl] = {"query": qterm, "status": st, "exact_hits": len(kept), "items": kept}

        # DataCite
        st2, d2 = fetch_json(f"https://api.datacite.org/dois?query={q_exact}&page[size]=5")
        kept2 = []
        tot2 = None
        if st2 == 200 and isinstance(d2, dict):
            tot2 = d2.get("meta", {}).get("total")
            for it in d2.get("data", []):
                attrs = it.get("attributes", {})
                titles = attrs.get("titles") or []
                t0 = titles[0].get("title", "") if titles else ""
                if LATER_OR_TESS_RE.search(t0):
                    kept2.append({"doi": attrs.get("doi"), "title": "[LATER-OR-TESS-REDACTED]"})
                else:
                    kept2.append({"doi": attrs.get("doi"), "title": scrub_later_or_tess(t0)[:150], "year": attrs.get("publicationYear")})
        out["datacite"][lbl] = {"query": qterm, "status": st2, "total": tot2, "items": kept2}

        # Zenodo
        st3, d3 = fetch_json(f"https://zenodo.org/api/records?q={q_exact}&size=5")
        kept3 = []
        tot3 = None
        if st3 == 200 and isinstance(d3, dict):
            tot3 = d3.get("hits", {}).get("total")
            for it in d3.get("hits", {}).get("hits", []):
                md = it.get("metadata", {})
                t0 = md.get("title", "")
                if LATER_OR_TESS_RE.search(t0):
                    kept3.append({"id": it.get("id"), "title": "[LATER-OR-TESS-REDACTED]"})
                else:
                    kept3.append({"id": it.get("id"), "doi": it.get("doi"), "title": scrub_later_or_tess(t0)[:150]})
        out["zenodo"][lbl] = {"query": qterm, "status": st3, "total": tot3, "items": kept3}
        print(f"  [BIB] {lbl:18s} ({qterm}): CR={st}/{len(kept)} DC={st2}/{tot2} ZN={st3}/{tot3}", flush=True)
        time.sleep(0.1)

    # Also check Zenodo for K2 C5 catalogs / Pope 2016 / bad cadences
    for zlbl, zq in (
        ("pope_2016_k2", '"Pope" "K2" "Campaign 5"'),
        ("lacourse_k2_single", '"LaCourse" "K2"'),
        ("k2_c5_bad_cadence", '"Campaign 5" "cadence" "K2"'),
    ):
        stz, dz = fetch_json(f"https://zenodo.org/api/records?q={urllib.parse.quote(zq)}&size=5")
        totz = dz.get("hits", {}).get("total") if stz == 200 and isinstance(dz, dict) else None
        hitsz = [
            {"id": it.get("id"), "doi": it.get("doi"), "title": scrub_later_or_tess(it.get("metadata", {}).get("title", ""))[:140]}
            for it in (dz.get("hits", {}).get("hits", [])[:5] if stz == 200 and isinstance(dz, dict) else [])
        ]
        out["zenodo"][zlbl] = {"status": stz, "total": totz, "items": hitsz}
        time.sleep(0.15)

    return out


def part3_k2ojos_pdf():
    """Scan K2-OjOS published PDF (Castro-Gonzalez+2022) for target & 211732823; delete temp PDF immediately."""
    pdf_url = "https://digibuo.uniovi.es/dspace/bitstream/handle/10651/63043/MNRAS-published.pdf?sequence=1&isAllowed=y"
    tmp_pdf = "bib372/.tmp/k2ojos_temp.pdf"
    try:
        dl = subprocess.run(["curl", "-sL", "--max-time", "45", "-o", tmp_pdf, pdf_url], capture_output=True, text=True)
        sz = os.path.getsize(tmp_pdf) if os.path.exists(tmp_pdf) else 0
        if dl.returncode != 0 or sz < 50000:
            return {"ok": False, "stage": "download", "rc": dl.returncode, "bytes": sz}
        text = ""
        method = None
        for cmd in (["pdftotext", tmp_pdf, "-"], ["gs", "-q", "-dNOPAUSE", "-dBATCH", "-sDEVICE=txtwrite", "-sOutputFile=-", tmp_pdf]):
            try:
                p = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
                if p.returncode == 0 and len(p.stdout) > 5000:
                    text = p.stdout
                    method = cmd[0]
                    break
            except Exception:
                continue
        if not text:
            swift_code = f'''
import Foundation
import PDFKit
let url = URL(fileURLWithPath: "{os.path.abspath(tmp_pdf)}")
if let doc = PDFDocument(url: url) {{
    for i in 0..<doc.pageCount {{
        if let s = doc.page(at: i)?.string {{ print(s) }}
    }}
}}
'''
            p = subprocess.run(["swift", "-e", swift_code], capture_output=True, text=True, timeout=40)
            if p.returncode == 0 and len(p.stdout) > 5000:
                text = p.stdout
                method = "macos_pdfkit_swift"
        if not text:
            return {"ok": False, "stage": "extract", "bytes": sz}
        epics = sorted(set(re.findall(r"\b2\d{8}\b", text)))
        hits = {}
        for lbl, pat in (("211407372", "211407372"), ("366399453", "366399453"), ("211732823", "211732823"), ("08243911+1145137", "08243911+1145137")):
            ms = [scrub_later_or_tess(text[max(0, m.start()-120):m.end()+160].replace("\n", " ")) for m in re.finditer(re.escape(pat), text)]
            if ms:
                hits[lbl] = ms[:5]
        print(f"  [K2-OjOS PDF] ok=True method={method} unique_epics={len(epics)} hits={list(hits.keys())}", flush=True)
        return {
            "ok": True,
            "source_url": pdf_url,
            "pdf_bytes": sz,
            "extract_method": method,
            "positive_control_unique_epics": len(epics),
            "positive_control_sample": epics[:8],
            "target_hits": hits,
        }
    finally:
        if os.path.exists(tmp_pdf):
            os.remove(tmp_pdf)


def part4_non_tess_zooniverse():
    """Query ONLY non-TESS Zooniverse Talk projects (Exoplanet Explorers K2, SuperWASP, NGTS)."""
    headers = {"Accept": "application/vnd.api+json; version=1", "Content-Type": "application/json"}
    # STRICTLY NO Planet Hunters TESS (7929), NO Planet Patrol (12894), NO Eclipsing Binary Patrol (22939)!
    projects = {
        "Exoplanet_Explorers_K2": "3757",
        "SuperWASP": "6767",
        "NGTS": "11435",
    }
    out = {"positive_control": {}, "projects": {}}
    st_pc, d_pc = fetch_json("https://talk.zooniverse.org/searches?section=project-3757&query=211916756&page_size=5", headers=headers)
    out["positive_control"]["Exoplanet_Explorers_211916756"] = {
        "status": st_pc,
        "count": len(d_pc.get("searches", [])) if st_pc == 200 and isinstance(d_pc, dict) else 0,
    }
    print(f"  [Zooniverse CTRL Exoplanet Explorers 211916756]: st={st_pc} count={out['positive_control']['Exoplanet_Explorers_211916756']['count']}", flush=True)

    queries = ["211407372", "366399453", "649234098348072448", "08243911+1145137", "509-045751", "211732823"]
    for pname, pid in projects.items():
        hits = []
        errs = []
        for q in queries:
            u = f"https://talk.zooniverse.org/searches?section=project-{pid}&query={urllib.parse.quote(q)}&page_size=10"
            st, d = fetch_json(u, headers=headers)
            if st == 200 and isinstance(d, dict):
                for s in d.get("searches", []):
                    title = s.get("title") or ""
                    body = (s.get("body") or "")[:240]
                    if LATER_OR_TESS_RE.search(title + " " + body):
                        continue
                    hits.append({
                        "query": q,
                        "discussion_id": s.get("discussion_id"),
                        "title": scrub_later_or_tess(title),
                        "body": scrub_later_or_tess(body),
                    })
            else:
                errs.append({"query": q, "status": st})
            time.sleep(0.12)
        out["projects"][pname] = {"project_id": pid, "count": len(hits), "hits": hits[:10], "errors": errs[:5]}
        print(f"  [Zooniverse {pname}] hits={len(hits)} errs={len(errs)}", flush=True)
    return out


def part5_ds_and_mirror_gap_probes():
    """
    Probe DS / ADS / CDS Strasbourg / Semantic Scholar / Europe PMC / DASCH without credentials,
    respecting all refusals/limits, verified live via known C5 positive control K2-95 (EPIC 211916756).
    """
    out = {}

    # 1. ADS / SciX unauthenticated API probe (expect 401/403 without token -> respect refusal!)
    st_ads, d_ads = fetch_json("https://api.adsabs.harvard.edu/v1/search/query?q=211916756&fl=bibcode,title&rows=3", timeout=15)
    out["ADS_API_unauth"] = {"status": st_ads, "response_preview": str(d_ads)[:220], "requires_auth": st_ads in (401, 403)}
    print(f"  [DS PROBE ADS API unauth] st={st_ads}", flush=True)

    # 2. CDS Strasbourg alternate endpoints (vizier.u-strasbg.fr, cdsarc.cds.unistra.fr, cdsxmatch.u-strasbg.fr)
    cds_probes = [
        ("CDS_vizier_ustrasbg_K2_95", "https://vizier.u-strasbg.fr/viz-bin/asu-tsv?-source=J/AJ/159/154&-c=129.362735+%2B18.976673&-c.rs=15&-out=_r,EPIC&-out.max=3"),
        ("CDS_cdsarc_Zink2020_ReadMe", "https://cdsarc.cds.unistra.fr/ftp/J/AJ/159/154/ReadMe"),
        ("CDS_xmatch_ping", "http://cdsxmatch.u-strasbg.fr/xmatch/api/v1/sync/tables?action=getVizieRTableNames&catName=J/AJ/159/154"),
    ]
    out["CDS_Strasbourg_probes"] = {}
    for name, url in cds_probes:
        st, raw = fetch_url(url, max_bytes=200_000, timeout=15)
        txt = raw.decode("utf-8", errors="replace") if isinstance(raw, bytes) else str(raw)
        ok_pos = (st == 200) and (("211916756" in txt) or ("Zink" in txt) or ("table1" in txt))
        out["CDS_Strasbourg_probes"][name] = {"url": url, "status": st, "positive_verified": ok_pos, "preview": txt[:160].replace("\n", " ")}
        print(f"  [DS PROBE {name}] st={st} pos={ok_pos}", flush=True)

    # 3. Europe PMC REST API (open, no auth!) — verify live with K2-95 & query target IDs
    epmc = {}
    for lbl, q in (("ctrl_K2_95", '"K2-95" OR "211916756"'), ("EPIC_211407372", '"211407372"'), ("TIC_366399453", '"366399453"'), ("Gaia_649234098348072448", '"649234098348072448"'), ("2MASS_08243911", '"08243911+1145137"'), ("UCAC4_509_045751", '"509-045751"')):
        u = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={urllib.parse.quote(q)}&format=json&pageSize=5"
        st, d = fetch_json(u, timeout=18)
        hc = d.get("hitCount") if st == 200 and isinstance(d, dict) else None
        titles = [scrub_later_or_tess(r.get("title", ""))[:120] for r in (d.get("resultList", {}).get("result", [])[:3] if st == 200 and isinstance(d, dict) else [])]
        epmc[lbl] = {"status": st, "hitCount": hc, "titles": titles}
        time.sleep(0.15)
    out["EuropePMC"] = epmc
    print(f"  [DS PROBE EuropePMC] ctrl_K2_95={epmc['ctrl_K2_95']['hitCount']} | target_211407372={epmc['EPIC_211407372']['hitCount']}", flush=True)

    # 4. Semantic Scholar unauth probe (respect 429 rate limits immediately!)
    s2 = {}
    for lbl, q in (("ctrl_K2_95", "K2-95 exoplanet"), ("EPIC_211407372", "211407372"), ("2MASS_08243911", "08243911+1145137")):
        u = f"https://api.semanticscholar.org/graph/v1/paper/search?query={urllib.parse.quote(q)}&limit=3&fields=title,year"
        st, d = fetch_json(u, timeout=15)
        if st == 429:
            s2[lbl] = {"status": 429, "note": "Rate-limited unauthenticated; respected immediately"}
            break
        tot = d.get("total") if st == 200 and isinstance(d, dict) else None
        papers = [{"title": scrub_later_or_tess(p.get("title", ""))[:120], "year": p.get("year")} for p in (d.get("data", [])[:3] if st == 200 and isinstance(d, dict) else [])]
        s2[lbl] = {"status": st, "total": tot, "papers": papers}
        time.sleep(1.1)
    out["SemanticScholar_unauth"] = s2
    print(f"  [DS PROBE SemanticScholar] { {k: v.get('status') for k, v in s2.items()} }", flush=True)

    # 5. DASCH (Harvard historical glass plates metadata reachability ONLY — no light curves/images!)
    st_da, raw_da = fetch_url("https://dasch.cfa.harvard.edu/", max_bytes=30_000, timeout=12)
    out["DASCH_CfA_homepage_probe"] = {"status": st_da, "note": "Static reachability probe only; no plate light curves/images queried"}
    print(f"  [DS PROBE DASCH CfA] st={st_da}", flush=True)

    return out


def main():
    print("=== Step 4.1: C5 Channels (211407372 vs 211732823), GO Proposals & Pipeline Checks ===", flush=True)
    p1 = part1_channels_go_and_c5_pipelines()

    print("\n=== Step 4.2: Crossref, DataCite & Zenodo Literature/Dataset Audit ===", flush=True)
    p2 = part2_crossref_datacite_zenodo()

    print("\n=== Step 4.3: K2-OjOS Published PDF Scan (temp PDF deleted immediately) ===", flush=True)
    p3 = part3_k2ojos_pdf()

    print("\n=== Step 4.4: Non-TESS Zooniverse Talk Audit (Exoplanet Explorers, SuperWASP, NGTS) ===", flush=True)
    p4 = part4_non_tess_zooniverse()

    print("\n=== Step 4.5: DS / ADS / CDS / EuropePMC / SemanticScholar / DASCH Probes ===", flush=True)
    p5 = part5_ds_and_mirror_gap_probes()

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "C5-only, blind to C6-C19 (esp. C18) and all TESS data; zero arxiv/OpenAlex/ESA TAP/NEA/ExoFOP/MAST; no credentials/barrier crossing",
        "part1_channels_go_pipelines": p1,
        "part2_crossref_datacite_zenodo": p2,
        "part3_k2ojos_pdf": p3,
        "part4_non_tess_zooniverse": p4,
        "part5_ds_and_mirror_probes": p5,
    }
    out_path = "bib372/data/04_literature_zooniverse_ds_and_ch53.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path} ({os.path.getsize(out_path)} bytes)", flush=True)


if __name__ == "__main__":
    main()
