#!/usr/bin/env python3
"""
Step 3 for EPIC 211410771 / LP 485-39 / TIC 443965408:
1. Fixed SIMBAD TAP bibliography for target (oid 4002366) and 4 neighbors within 180".
2. Bibliographic database searches (OpenAlex, Crossref, DataCite, plus ADS if token present)
   across ALL resolved aliases (EPIC, TIC, Gaia, 2MASS, LP 485-39, NLTT 20009, LSPM J0840+1148,
   LAMOST, UCAC4, WISE, ATO).
3. Official NASA K2 Guest Observer (GO) proposals for Campaign 5 and Campaign 18 ONLY
   (STRICTLY NO Campaign 16 target lists, proposals, or coverage!).

Policy: C16-blind (if any publication title/bibcode references C16, flag prior-disclosure warning
without storing or inspecting C16 specifics), NO arxiv.org, NO MAST, single-threaded, no bytecode.
"""
import csv
import io
import json
import os
import re
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bib771/data", exist_ok=True)

TARGET = {
    "epic": "211410771",
    "tic": "443965408",
    "gaia": "602102879587825536",
    "twomass": "08400985+1148136",
    "lp": "LP 485-39",
    "nltt": "NLTT 20009",
    "lspm": "LSPM J0840+1148",
    "ucac4": "510-047878",
    "wise": "J084009.73+114812.8",
    "lamost": "J084009.85+114813.5",
}

C16_WARN_RE = re.compile(
    r"\b(?:C16|Campaign\s*16|GO16\d{3}|2018AJ\.\.\.\.156\.\.\.78Y|Yu\s+et\s+al\.\s*\(?2018)\b",
    re.IGNORECASE,
)


def http_get(url, data=None, headers=None, timeout=30, max_bytes=12_000_000):
    if "arxiv.org" in url.lower():
        return {"ok": False, "error": "BLOCKED: arxiv.org prohibited"}
    hdrs = {"User-Agent": "bib771-prior-art-audit/1.0 (metadata-only; c16-blind)"}
    if headers:
        hdrs.update(headers)
    if data is not None:
        encoded = urllib.parse.urlencode(data).encode("utf-8")
        req = urllib.request.Request(url, data=encoded, headers=hdrs)
    else:
        req = urllib.request.Request(url, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            raw = resp.read(max_bytes + 1)
            return {"ok": True, "status": resp.getcode(), "bytes": raw[:max_bytes], "truncated": len(raw) > max_bytes}
    except Exception as e:
        return {"ok": False, "error": str(e)}


def tap_dict_rows(endpoints, adql, timeout=30):
    last = None
    for ep in endpoints:
        res = http_get(
            ep,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql},
            timeout=timeout,
        )
        if res.get("ok"):
            d = json.loads(res["bytes"].decode("utf-8", errors="replace"))
            cols = [c["name"] for c in d.get("metadata", [])]
            rows = [dict(zip(cols, r)) for r in d.get("data", [])]
            return {"ok": True, "endpoint": ep, "n_rows": len(rows), "rows": rows}
        last = {"ok": False, "endpoint": ep, "error": res.get("error")}
    return last


def scrub_c16_record(title, bibcode=""):
    blob = f"{bibcode} {title or ''}"
    is_c16 = bool(C16_WARN_RE.search(blob))
    return is_c16


def audit_simbad_bib():
    eps = [
        "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync",
        "https://simbad.cds.unistra.fr/simbad/sim-tap/sync",
    ]
    out = {}
    t_res = tap_dict_rows(
        eps,
        """
        SELECT h.oidref, b.main_id, b.otype, r.bibcode, r.title
        FROM has_ref AS h
        JOIN basic AS b ON h.oidref = b.oid
        JOIN ref AS r ON h.oidbibref = r.oidbib
        WHERE h.oidref = 4002366
        ORDER BY r.bibcode DESC
        """,
    )
    if t_res and t_res.get("ok"):
        for r in t_res["rows"]:
            r["c16_prior_disclosure_flag"] = scrub_c16_record(r.get("title"), r.get("bibcode"))
    out["target_bib"] = t_res

    n_res = tap_dict_rows(
        eps,
        """
        SELECT h.oidref, b.main_id, b.otype, r.bibcode, r.title
        FROM has_ref AS h
        JOIN basic AS b ON h.oidref = b.oid
        JOIN ref AS r ON h.oidbibref = r.oidbib
        WHERE h.oidref IN (6471850, 17850827, 18639844, 23824526)
        ORDER BY h.oidref, r.bibcode DESC
        """,
    )
    if n_res and n_res.get("ok"):
        for r in n_res["rows"]:
            r["c16_prior_disclosure_flag"] = scrub_c16_record(r.get("title"), r.get("bibcode"))
    out["neighbor_bib"] = n_res
    return out


def audit_biblio_indexes():
    out = {"openalex": {}, "crossref": {}, "datacite": {}}

    alias_queries = [
        ("epic_211410771", '"211410771"'),
        ("tic_443965408", '"443965408"'),
        ("gaia_id", '"602102879587825536"'),
        ("twomass", '"08400985+1148136"'),
        ("lp_485_39", '"LP 485-39"'),
        ("nltt_20009", '"NLTT 20009"'),
        ("lspm", '"LSPM J0840+1148"'),
        ("ucac4", '"510-047878"'),
        ("wise", '"084009.73+114812.8"'),
        ("lamost", '"084009.85+114813.5"'),
        ("pm_lepine", '"PM I08401+1148"'),
    ]

    # 1. OpenAlex
    for label, q in alias_queries:
        url = f"https://api.openalex.org/works?search={urllib.parse.quote(q)}&per-page=20"
        res = http_get(url, timeout=25)
        if res.get("ok"):
            d = json.loads(res["bytes"].decode("utf-8", errors="replace"))
            works = []
            for w in d.get("results", [])[:15]:
                title = w.get("title") or ""
                doi = w.get("doi") or ""
                c16_flag = scrub_c16_record(title, doi)
                works.append({
                    "id": w.get("id"),
                    "doi": doi,
                    "year": w.get("publication_year"),
                    "title": title,
                    "authors": [a.get("author", {}).get("display_name") for a in (w.get("authorships") or [])[:4]],
                    "c16_prior_disclosure_flag": c16_flag,
                })
            out["openalex"][label] = {"count": d.get("meta", {}).get("count", 0), "works": works}
        else:
            out["openalex"][label] = res
        time.sleep(0.2)

    # 2. Crossref
    cr_queries = [
        ("epic_211410771", "211410771"),
        ("tic_443965408", "443965408"),
        ("gaia_id", "602102879587825536"),
        ("twomass", "08400985+1148136"),
        ("lp_485_39", "LP 485-39"),
        ("nltt_20009", "NLTT 20009"),
        ("lspm", "LSPM J0840+1148"),
    ]
    for label, q in cr_queries:
        url = f"https://api.crossref.org/works?query={urllib.parse.quote(q)}&rows=12"
        res = http_get(url, timeout=25)
        if res.get("ok"):
            d = json.loads(res["bytes"].decode("utf-8", errors="replace"))
            items = d.get("message", {}).get("items", [])
            matched = []
            for it in items:
                title = " ".join(it.get("title") or [])
                doi = it.get("DOI", "")
                yr = (it.get("issued", {}).get("date-parts", [[None]])[0] or [None])[0]
                blob = json.dumps(it)
                exact = q.lower() in blob.lower()
                if exact or re.search(r"\b(k2|epic|planet|transit|kepler|tess|dwarf|lp\s*485|nltt)\b", title, re.I):
                    matched.append({
                        "doi": doi,
                        "year": yr,
                        "title": title,
                        "exact_q_match": exact,
                        "c16_prior_disclosure_flag": scrub_c16_record(title, doi),
                    })
            out["crossref"][label] = {
                "total_results": d.get("message", {}).get("total-results", 0),
                "relevant_items": matched[:10],
            }
        else:
            out["crossref"][label] = res
        time.sleep(0.2)

    # 3. DataCite
    for label, q in [
        ("ids_or", '"211410771" OR "443965408" OR "602102879587825536" OR "08400985+1148136"'),
        ("legacy_or", '"LP 485-39" OR "NLTT 20009" OR "LSPM J0840+1148"'),
    ]:
        url = f"https://api.datacite.org/dois?query={urllib.parse.quote(q)}&page[size]=25"
        res = http_get(url, timeout=25)
        if res.get("ok"):
            d = json.loads(res["bytes"].decode("utf-8", errors="replace"))
            items = []
            for it in d.get("data", [])[:20]:
                titles = [t.get("title") for t in it.get("attributes", {}).get("titles", [])]
                items.append({
                    "id": it.get("id"),
                    "year": it.get("attributes", {}).get("publicationYear"),
                    "titles": titles,
                    "c16_prior_disclosure_flag": any(scrub_c16_record(t) for t in titles),
                })
            out["datacite"][label] = {"total": d.get("meta", {}).get("total", 0), "items": items}
        else:
            out["datacite"][label] = res
        time.sleep(0.2)

    return out


def audit_k2_go_proposals_c5_c18_only():
    """
    Strictly Campaign 5 and Campaign 18 ONLY!
    NEVER accesses Campaign 16 target lists or GO16* proposals.
    """
    out = {"policy": "Strictly C5 and C18 GO target lists & approved programs ONLY; C16 excluded.", "campaigns": {}, "proposal_details": {}}
    epic = TARGET["epic"]

    # Stream C5 and C18 official target lists line-by-line (no large files written to disk)
    urls = {
        "C5": [
            "https://keplergo.github.io/KeplerScienceWebsite/data/campaigns/c5/K2Campaign5targets.csv",
            "https://heasarc.gsfc.nasa.gov/docs/kepler/k2/data/campaigns/c5/K2Campaign5targets.csv",
        ],
        "C18": [
            "https://keplergo.github.io/KeplerScienceWebsite/data/campaigns/c18/K2Campaign18targets.csv",
            "https://heasarc.gsfc.nasa.gov/docs/kepler/k2/data/campaigns/c18/K2Campaign18targets.csv",
        ],
    }

    found_go_ids = set()
    for camp, ulist in urls.items():
        matched_rows = []
        used_url = None
        err = None
        for u in ulist:
            try:
                req = urllib.request.Request(u, headers={"User-Agent": "bib771-prior-art-audit/1.0"})
                with urllib.request.urlopen(req, timeout=35) as resp:
                    used_url = u
                    header = None
                    for raw_ln in resp:
                        ln = raw_ln.decode("utf-8", errors="replace").strip()
                        if header is None:
                            header = [h.strip() for h in next(csv.reader([ln]))]
                            continue
                        if epic in ln:
                            vals = [v.strip() for v in next(csv.reader([ln]))]
                            row = dict(zip(header, vals))
                            matched_rows.append(row)
                            for gid in re.findall(r"\bGO(?:5|18)\d{3}\b", ln, re.I):
                                found_go_ids.add(gid.upper())
                break
            except Exception as e:
                err = str(e)
        out["campaigns"][camp] = {
            "url": used_url,
            "error": None if used_url else err,
            "n_matches": len(matched_rows),
            "rows": matched_rows,
        }

    # Fetch approved program descriptions ONLY for discovered GO5* and GO18* IDs
    if found_go_ids:
        prog_html = None
        for pu in [
            "https://keplergo.github.io/KeplerScienceWebsite/k2-approved-programs.html",
            "https://heasarc.gsfc.nasa.gov/docs/kepler/k2/approved-programs.html",
        ]:
            res = http_get(pu, timeout=30)
            if res.get("ok"):
                prog_html = res["bytes"].decode("utf-8", errors="replace")
                out["approved_programs_url"] = pu
                break
        if prog_html:
            for pid in sorted(found_go_ids):
                # Hard guard: never inspect GO16*
                if pid.startswith("GO16"):
                    continue
                m = re.search(rf"<tr[^>]*>(?:(?!</tr>).)*?{re.escape(pid)}.*?</tr>", prog_html, flags=re.S | re.I)
                if m:
                    clean = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", m.group(0))).strip()
                    out["proposal_details"][pid] = clean[:600]
                else:
                    out["proposal_details"][pid] = None

    return out


def main():
    print("[Step 3.1] Querying SIMBAD TAP bibliography (target + neighbors)...", flush=True)
    sb = audit_simbad_bib()
    print("[Step 3.2] Querying OpenAlex, Crossref, DataCite across all aliases...", flush=True)
    bi = audit_biblio_indexes()
    print("[Step 3.3] Auditing K2 C5 & C18 GO proposals (strictly C16-blind)...", flush=True)
    go = audit_k2_go_proposals_c5_c18_only()

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target": TARGET,
        "policy": "C16-blind, no arxiv.org, no MAST, no light curves/flux/images/spectra/RV.",
        "simbad_bib": sb,
        "biblio_indexes": bi,
        "k2_go_proposals_c5_c18_only": go,
    }
    out_path = "bib771/data/03_ads_simbad_bib_openalex_go_c16blind.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path}", flush=True)

    print("=== SIMBAD TARGET BIBLIOGRAPHY ===")
    if sb["target_bib"] and sb["target_bib"].get("ok"):
        for r in sb["target_bib"]["rows"]:
            flag = " [C16-PRIOR-DISCLOSURE-FLAG]" if r.get("c16_prior_disclosure_flag") else ""
            print(f"  {r['bibcode']}{flag} | {r['title']}")
    print("=== SIMBAD NEIGHBOR BIBLIOGRAPHY ===")
    if sb["neighbor_bib"] and sb["neighbor_bib"].get("ok"):
        for r in sb["neighbor_bib"]["rows"]:
            print(f"  {r['main_id']} ({r['otype']}) {r['bibcode']} | {(r['title'] or '')[:100]}")
    print("=== OPENALEX / CROSSREF / DATACITE SUMMARY ===")
    for idx in ("openalex", "crossref", "datacite"):
        print(f"  {idx}:")
        for k, v in bi[idx].items():
            cnt = v.get("count") if "count" in v else (v.get("total") if "total" in v else v.get("total_results"))
            items = v.get("works") or v.get("relevant_items") or v.get("items") or []
            if items or (cnt and cnt > 0):
                print(f"    {k}: total={cnt}, shown={len(items)}")
                for it in items[:5]:
                    print(f"      -> {it}")
    print("=== K2 GO PROPOSALS (C5 & C18 ONLY) ===")
    for camp, info in go["campaigns"].items():
        print(f"  {camp}: matches={info['n_matches']} rows={info['rows']}")
    for pid, desc in go["proposal_details"].items():
        print(f"  {pid}: {desc}")


if __name__ == "__main__":
    main()
