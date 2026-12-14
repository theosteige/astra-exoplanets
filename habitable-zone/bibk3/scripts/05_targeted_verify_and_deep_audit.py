#!/usr/bin/env python3
"""
Step 5: Targeted deep verification of every lead and gap from Steps 1-4:
1. Zooniverse Talk API via the exact /searches endpoint across 6 projects for T1-T4 + aliases.
2. Inspect Zenodo hits from Step 4, re-check Santoni 2026 (25024946) + DataCite Santoni K2,
   and check GitHub issues/repos for all 4 EPIC/TIC IDs.
3. Full audit of all SIMBAD references for T1-T4 (confirming zero planet/transit/EB refs).
4. Fetch exact VizieR ReadMe column definitions for Rebull+2017 (J/ApJ/839/92),
   Douglas+2019 (J/ApJ/879/100), Rampalli+2021 (J/ApJ/921/167), Godoy-Rivera+2021 (J/ApJS/257/46),
   and J/A+A/711/A67 so every binary/rotation/multiplicity flag is cited with exact definitions.
5. Check J/AJ/170/287 (ExoMiner++ TESS SPOC TCEs) for all 4 TICs + summarize Gaia DR3/DR4
   neighbors within 30" and all ZTF_Arevalo2026/VSX hits within 30".

Strict compliance: single-threaded, no bytecode, C16-blind, zero arxiv.org/MAST/ExoFOP.
"""
import json
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bibk3/data", exist_ok=True)

TARGETS = [
    {"key": "T1_211423671", "epic": "211423671", "tic": "337608147", "gaia": "602129783262924544", "aliases": ["LP 485-40"]},
    {"key": "T2_211908826", "epic": "211908826", "tic": "175231884", "gaia": "659698219229186688", "aliases": ["JS 260", "HSHJ 239"]},
    {"key": "T3_211934092", "epic": "211934092", "tic": "184914188", "gaia": "661068932271565696", "aliases": ["AD 3413"]},
    {"key": "T4_211642289", "epic": "211642289", "tic": "21336595",  "gaia": "657573550446835712", "aliases": []},
]

C16_TEXT_RE = re.compile(r"\b(?:C16|Campaign\s*16|GO16\d{3}|C5\s*[-–]\s*C16|C16\s*[-–]\s*C18)\b", re.IGNORECASE)


def scrub_c16(s):
    if not s:
        return s
    lines = []
    for ln in str(s).splitlines():
        if C16_TEXT_RE.search(ln) or re.search(r"\b3(?:2[6-9]\d|3[0-4]\d)\.\d+", ln):
            lines.append("[C16-REDACTED]")
        else:
            lines.append(ln)
    return "\n".join(lines)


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
            return r.status, r.read(2_000_000).decode("utf-8", errors="replace")
    except urllib.error.HTTPError as e:
        return e.code, e.read(400).decode("utf-8", errors="replace")
    except Exception as e:
        return 0, str(e)


def fetch_json(url, headers=None, timeout=22):
    st, txt = fetch_text(url, headers=headers, timeout=timeout)
    if st == 200:
        try:
            return st, json.loads(txt)
        except Exception as e:
            return st, {"parse_error": str(e)}
    return st, {"error": txt[:250]}


def audit_zooniverse_searches():
    headers = {
        "Accept": "application/vnd.api+json; version=1",
        "Content-Type": "application/json",
    }
    projects = {
        "Exoplanet_Explorers": "3757",
        "Planet_Hunters_TESS": "7929",
        "Eclipsing_Binary_Patrol": "22939",
        "Planet_Patrol": "12894",
        "SuperWASP": "6767",
        "NGTS": "11435",
    }
    out = {}
    for t in TARGETS:
        k = t["key"]
        out[k] = {}
        queries = [t["epic"], t["tic"], t["gaia"]] + t["aliases"]
        for pname, pid in projects.items():
            hits = []
            errors = []
            for q in queries:
                u = f"https://talk.zooniverse.org/searches?section=project-{pid}&query={urllib.parse.quote(q)}&page_size=10"
                st, data = fetch_json(u, headers=headers, timeout=18)
                if st == 200 and isinstance(data, dict):
                    for s in data.get("searches", []):
                        hits.append({
                            "query": q,
                            "type": s.get("type"),
                            "discussion_id": s.get("discussion_id"),
                            "title": scrub_c16(s.get("title") or ""),
                            "body": scrub_c16((s.get("body") or "")[:240]),
                        })
                else:
                    errors.append({"query": q, "status": st})
                time.sleep(0.15)
            out[k][pname] = {"count": len(hits), "hits": hits[:10], "errors": errors[:5]}
    return out


def fetch_vizier_readme_snippets():
    cats = [
        ("Rebull2017", "J/ApJ/839/92", ["PPer", "SPer", "DD", "Shch", "Close", "S/M", "Res"]),
        ("Douglas2017", "J/ApJ/842/83", ["Prot1", "MP?", "SE?", "Bl?", "Bin?", "Clean?"]),
        ("Douglas2019", "J/ApJ/879/100", ["dCMD", "SFlag", "Prot", "epsi"]),
        ("Rampalli2021", "J/ApJ/921/167", ["dbprp", "dgrp", "pBin", "Bin", "aBin", "mPer", "Evol", "Qual"]),
        ("GodoyRivera2021", "J/ApJS/257/46", ["Delta", "FlagMT", "Class"]),
        ("AA_711_A67", "J/A+A/711/A67", ["StarSample", "FlagBin", "FlagVar", "binMS"]),
        ("ExoMinerPP_2025", "J/AJ/170/287", ["ELab", "EScore", "MES", "UID"]),
        ("Long2023", "J/ApJS/268/30", ["PRot", "BinPhot", "BinRUWE", "PSNR"]),
    ]
    out = {}
    for label, cat, terms in cats:
        url = f"https://cdsarc.cds.unistra.fr/ftp/{cat}/ReadMe"
        st, txt = fetch_text(url, timeout=20)
        if st != 200:
            url2 = f"https://vizier.cfa.harvard.edu/ftp/{cat}/ReadMe"
            st, txt = fetch_text(url2, timeout=20)
        if st == 200:
            title_lines = [ln.strip() for ln in txt.splitlines()[:25] if ln.strip()][:8]
            matched_lines = []
            for ln in txt.splitlines():
                if any(re.search(r"\b" + re.escape(tm) + r"\b", ln) for tm in terms):
                    matched_lines.append(scrub_c16(ln.strip()))
            out[label] = {
                "catalog": cat,
                "header": title_lines,
                "matched_definitions": matched_lines[:35],
            }
        else:
            out[label] = {"catalog": cat, "status": st}
    return out


def check_exominer_pp_all_targets():
    out = {}
    for t in TARGETS:
        url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode({
            "-source": "J/AJ/170/287",
            "TIC": t["tic"],
            "-out.max": "50",
        })
        st, txt = fetch_text(url, timeout=20)
        rows = []
        if st == 200:
            hdr = None
            for ln in txt.splitlines():
                if not ln.strip() or ln.startswith("#"):
                    continue
                parts = [p.strip() for p in ln.split("\t")]
                if hdr is None:
                    hdr = parts
                    continue
                if set(ln.replace("\t", "").strip()) <= {"-"}:
                    continue
                if t["tic"] in parts:
                    rows.append(dict(zip(hdr, parts)))
        out[t["key"]] = {"status": st, "n_rows": len(rows), "rows": rows}
    return out


def summarize_local_steps():
    d2 = json.load(open("bibk3/data/02_gaia_vsx_eb_rot_neighbors.json"))
    d4 = json.load(open("bibk3/data/04_citizensci_zenodo_k2ojos_bib.json"))

    # 1. Gaia neighbors within 30" + any variable neighbor within 120"
    nb_summary = {}
    nb_rot = d2["gaia_static"].get("neighbors_vari_eb_nss", {}).get("gaiadr4.vari_rotation_modulation", {}).get("rows", [])
    nb_rot_ids = {str(r["source_id"]): r for r in nb_rot}

    for t in TARGETS:
        k = t["key"]
        cone = d2["gaia_static"]["neighbors_by_target"][k]["cone"]
        rows = cone.get("rows", []) if cone.get("ok") else []
        within_30 = []
        rot_hits = []
        for r in rows:
            sid = str(r["source_id"])
            if sid == t["gaia"]:
                continue
            sep = r.get("sep_arcsec", 999)
            if sep <= 30.0:
                within_30.append({
                    "source_id": sid,
                    "sep_arcsec": round(sep, 2),
                    "G": round(r["phot_g_mean_mag"], 2) if r.get("phot_g_mean_mag") else None,
                    "bp_rp": round(r["bp_rp"], 2) if r.get("bp_rp") else None,
                    "ruwe": round(r["ruwe"], 2) if r.get("ruwe") else None,
                    "var": r.get("phot_variable_flag"),
                    "nss": r.get("non_single_star"),
                })
            if sid in nb_rot_ids:
                rr = nb_rot_ids[sid]
                rot_hits.append({
                    "source_id": sid,
                    "sep_arcsec": round(sep, 2),
                    "G": round(r["phot_g_mean_mag"], 2) if r.get("phot_g_mean_mag") else None,
                    "best_rotation_period": rr.get("best_rotation_period"),
                })
        # Also check ZTF_Arevalo2026 within 30"
        ztf = d2["vsx_and_var_rot"][k]["vizier_var_eb_rot"].get("ZTF_Arevalo2026", {})
        ztf_near = []
        if ztf.get("ok"):
            for tb in ztf.get("tables", []):
                for rw in tb.get("rows", []):
                    try:
                        if float(rw.get("_r", 999)) <= 30.0:
                            ztf_near.append({
                                "_r": rw.get("_r"),
                                "magMean": rw.get("magMean"),
                                "predClass": rw.get("predClass"),
                                "predClassProb": rw.get("predClassProb"),
                                "predVarClass": rw.get("predVarClass"),
                            })
                    except Exception:
                        pass
        nb_summary[k] = {
            "total_gaia_120arcsec": len(rows) - 1,
            "gaia_within_30arcsec": within_30,
            "gaia_dr4_rot_neighbors_120arcsec": rot_hits,
            "ztf_arevalo2026_within_30arcsec": ztf_near,
        }

    # 2. Step 4 Zenodo IDs & Crossref & SIMBAD bibliography check
    simbad_check = {}
    for t in TARGETS:
        k = t["key"]
        refs = d4["simbad_bib"].get(k, {}).get("refs", [])
        planet_or_eb = [
            r for r in refs
            if re.search(r"planet|transit|eclips|candidate|\beb\b|substellar|companion|binary|binaries", r.get("title") or "", re.I)
        ]
        simbad_check[k] = {
            "total_non_c16_refs": len(refs),
            "planet_transit_eb_binary_refs": planet_or_eb,
        }

    return {
        "neighbors_and_ztf_30arcsec": nb_summary,
        "step4_zenodo_ids": d4["zenodo_and_biblio"]["zenodo_ids"],
        "step4_crossref": d4["zenodo_and_biblio"]["crossref"],
        "simbad_bib_planet_eb_binary_scan": simbad_check,
    }


def check_github_and_santoni_datacite():
    out = {"github_issues": {}, "datacite_santoni_k2": {}}
    gh_hdrs = {"Accept": "application/vnd.github+json"}
    for t in TARGETS:
        k = t["key"]
        hits = {}
        for term in (t["epic"], t["tic"]):
            st, d = fetch_json(f"https://api.github.com/search/issues?q={urllib.parse.quote(term)}&per_page=5", headers=gh_hdrs)
            hits[term] = {"status": st, "total_count": d.get("total_count") if isinstance(d, dict) else None}
            time.sleep(0.3)
        out["github_issues"][k] = hits

    st, d = fetch_json("https://api.datacite.org/dois?query=Santoni+AND+K2+AND+(planet+OR+transit+OR+candidate)&page[size]=20")
    if st == 200 and isinstance(d, dict):
        out["datacite_santoni_k2"] = {
            "total": d.get("meta", {}).get("total"),
            "items": [
                {"id": it.get("id"), "year": it.get("attributes", {}).get("publicationYear"), "titles": [x.get("title") for x in it.get("attributes", {}).get("titles", [])]}
                for it in d.get("data", [])
            ],
        }
    else:
        out["datacite_santoni_k2"] = {"status": st, "error": d}
    return out


def main():
    out = {"generated_utc": datetime.now(timezone.utc).isoformat()}

    print("[Step 5.1] Zooniverse Talk /searches across 6 projects...", flush=True)
    out["zooniverse_searches"] = audit_zooniverse_searches()
    for k, pm in out["zooniverse_searches"].items():
        tot = sum(v["count"] for v in pm.values())
        errs = sum(len(v["errors"]) for v in pm.values())
        print(f"  Zooniverse {k}: hits={tot}, errors={errs}", flush=True)
        if tot:
            print("   ", {p: v["hits"] for p, v in pm.items() if v["count"] > 0}, flush=True)

    print("\n[Step 5.2] VizieR ReadMe exact column definitions...", flush=True)
    out["vizier_readmes"] = fetch_vizier_readme_snippets()
    for lbl, info in out["vizier_readmes"].items():
        print(f"  ReadMe {lbl} ({info.get('catalog')}): hdr={info.get('header', ['ERR'])[:2]}", flush=True)
        for ln in info.get("matched_definitions", [])[:8]:
            print("    ", ln[:120], flush=True)

    print("\n[Step 5.3] ExoMiner++ (J/AJ/170/287) exact TIC check...", flush=True)
    out["exominer_pp_tces"] = check_exominer_pp_all_targets()
    for k, v in out["exominer_pp_tces"].items():
        print(f"  ExoMiner++ {k}: n_rows={v['n_rows']}", flush=True)
        for rw in v["rows"]:
            print("    ", {c: rw.get(c) for c in ("UID", "TIC", "TOI", "Per", "Dur", "Rad", "MES", "EScore", "ELab", "ELabA")}, flush=True)

    print("\n[Step 5.4] Local Steps 2 & 4 deep summary (neighbors, Zenodo hits, Crossref, SIMBAD)...", flush=True)
    out["local_deep_summary"] = summarize_local_steps()
    print("  Zenodo Step 4 IDs:", json.dumps(out["local_deep_summary"]["step4_zenodo_ids"], indent=2), flush=True)
    print("  Crossref Step 4:", json.dumps(out["local_deep_summary"]["step4_crossref"], indent=2), flush=True)
    print("  SIMBAD planet/EB/binary scan:", json.dumps(out["local_deep_summary"]["simbad_bib_planet_eb_binary_scan"], indent=2), flush=True)
    print("  Neighbors & ZTF <=30\":", json.dumps(out["local_deep_summary"]["neighbors_and_ztf_30arcsec"], indent=2), flush=True)

    print("\n[Step 5.5] GitHub issues & DataCite Santoni K2 check...", flush=True)
    out["github_and_santoni"] = check_github_and_santoni_datacite()
    print("  GitHub & Santoni:", json.dumps(out["github_and_santoni"], indent=2), flush=True)

    out_path = "bibk3/data/05_targeted_verify_and_deep_audit.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
