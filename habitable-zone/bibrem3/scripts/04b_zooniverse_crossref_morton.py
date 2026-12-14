#!/usr/bin/env python3
"""
Step 4b:
1. VizieR CfA exact Morton+ 2016 FPP (numeric KOI 2193.01, 2193.02, 5616.01, 5228.01)
   + wildcard KIC checks for SIMBAD-confirmed Santos+ 2019, Mathur+ 2023,
     Armstrong+ 2017 SOM, Hamer+ 2024 MMR (strictly allowlisted static columns ONLY).
2. Zooniverse Talk public API (https://talk.zooniverse.org/searches) text metadata ONLY.
3. Crossref focused token searches (without diluting 'KIC' word) + DOI metadata
   for key SIMBAD-linked papers.
4. Wikidata public API static entity check.

Pace <= 1 req/s, zero excluded domains/columns, portable relative paths only.
"""
import json
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request

RAW_DIR = os.path.join("bibrem3", "raw")
VIZIER_CFA = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
HEADERS_GEN = {"User-Agent": "static-audit-bibrem3/1.0 (static metadata only)"}
HEADERS_ZOO = {
    "User-Agent": "static-audit-bibrem3/1.0 (static metadata)",
    "Accept": "application/vnd.api+json; version=1",
}

FORBIDDEN_COL_RE = re.compile(
    r"^(t0|T0|e_t0|e_T0|E_t0|dt0|Epoch|e_Epoch|Ep|EpK|BJD|BJD0|e_BJD0|MJD|Date|"
    r"Q|Nobs|Obs|Img|TTV.*|tn|Transit|Time0|Time1|"
    r"RV|e_RV|n_RV|o_RV.*|RVS.*|RVamp|RVgof|RVchi2|RVTdur|RVtemp.*|RVNper|dr2RV.*|"
    r"EpochPh|EpochRV|XPsamp|XPcont|Tint|Nf|injEpoch|refEpoch.*)$",
    re.IGNORECASE,
)

total_bytes = 0
last_req = 0.0


def fetch_raw(url, headers):
    global total_bytes, last_req
    now = time.time()
    wait = 1.15 - (now - last_req)
    if wait > 0:
        time.sleep(wait)
    req = urllib.request.Request(url, headers=headers)
    last_req = time.time()
    with urllib.request.urlopen(req, timeout=45) as resp:
        raw = resp.read()
        total_bytes += len(raw)
        return raw.decode("utf-8", errors="replace"), len(raw)


def parse_tsv_rows(tsv_text):
    rows = []
    cols = None
    seen_dashes = False
    for line in tsv_text.splitlines():
        if line.startswith("#") or not line.strip():
            if not line.strip():
                cols = None
                seen_dashes = False
            continue
        parts = [p.strip() for p in line.split("\t")]
        if cols is None:
            cols = parts
            for c in cols:
                if FORBIDDEN_COL_RE.match(c):
                    raise RuntimeError(f"POLICY VIOLATION in header: {c}")
            seen_dashes = False
        elif not seen_dashes:
            if all(set(p) <= set("-") and len(p) >= 1 for p in parts if p):
                seen_dashes = True
        else:
            row = {k: v for k, v in zip(cols, parts) if v != ""}
            if row:
                rows.append(row)
    return rows


def run_vizier_final():
    morton_cols = [
        "KOI", "HZ", "Per", "Rp", "SNR", "dsec", "rexcl", "PrEB", "PrEB2",
        "PrHEB", "PrHEB2", "PrBEB", "PrBEB2", "Prboxy", "Prlong", "fp", "pos",
        "sos", "Disp", "FPP", "e_FPP", "Fail", "Kepler",
    ]
    queries = [
        ("morton16_2193.01", "J/ApJ/822/86/table6", {"KOI": "2193.01"}, morton_cols),
        ("morton16_2193.02", "J/ApJ/822/86/table6", {"KOI": "2193.02"}, morton_cols),
        ("morton16_5616.01", "J/ApJ/822/86/table6", {"KOI": "5616.01"}, morton_cols),
        ("morton16_5228.01", "J/ApJ/822/86/table6", {"KOI": "5228.01"}, morton_cols),
        # Check KIC 9114614 in Santos+ 2019 table3/4/5 (exact numeric range!)
        ("santos19_t3_9114614", "J/ApJS/244/21/table3", {"KIC": "9114614..9114614"},
         ["KIC", "Kpmag", "Teff", "logg", "Mass", "Prot", "E_Prot", "Sph", "E_Sph", "Fl1", "DMK", "Fl2", "Fl3", "Fl4", "Fl5"]),
        ("santos19_t5_9114614", "J/ApJS/244/21/table5", {"KIC": "9114614..9114614"},
         ["KIC", "Kpmag", "Teff", "logg", "Mass", "Prot1", "E_Prot1", "Sph1", "Prot2", "E_Prot2", "Sph2", "Fl1", "DMK", "Fl2", "Fl3", "Fl4", "Fl5"]),
        # Mathur+ 2023 exact numeric range
        ("mathur23_9114614", "J/ApJ/952/131/table1", {"KIC": "9114614..9114614"},
         ["KIC", "Teff", "logg", "Mstar", "Rstar", "Age", "RUWE", "flSp", "flKOI", "flBin", "flag"]),
        ("mathur23_8282651", "J/ApJ/952/131/table1", {"KIC": "8282651..8282651"},
         ["KIC", "Teff", "logg", "Mstar", "Rstar", "Age", "RUWE", "flSp", "flKOI", "flBin", "flag"]),
        # Armstrong+ 2017 SOM exact numeric range
        ("armstrong17_9114614", "J/MNRAS/465/2634/table2", {"KIC": "9114614..9114614"}, ["KIC", "theta1", "theta2"]),
        ("armstrong17_8282651", "J/MNRAS/465/2634/table2", {"KIC": "8282651..8282651"}, ["KIC", "theta1", "theta2"]),
        ("armstrong17_6036286", "J/MNRAS/465/2634/table2", {"KIC": "6036286..6036286"}, ["KIC", "theta1", "theta2"]),
        # Hamer+ 2024 MMR table1 & table2
        ("hamer24_t1_8282651", "J/AJ/167/55/table1", {"KIC": "8282651..8282651"},
         ["KIC", "KOI-in", "KOI-out", "Adjacent", "2:1Dist", "3:2Dist", "4:3Dist", "Res"]),
        ("hamer24_t2_8282651", "J/AJ/167/55/table2", {"KIC": "8282651..8282651"},
         ["KIC", "KOI-in", "KOI-out", "Adjacent", "2:1Dist", "3:2Dist", "4:3Dist", "3:1Dist", "Res1O", "Res2O"]),
    ]
    res = {}
    for name, table, filt, cols in queries:
        for c in cols:
            if FORBIDDEN_COL_RE.match(c):
                raise RuntimeError(f"BLOCKED {name}: {c}")
        params = {"-source": table, "-out": ",".join(cols), "-out.max": "25"}
        params.update(filt)
        try:
            txt, nb = fetch_raw(VIZIER_CFA + "?" + urllib.parse.urlencode(params), HEADERS_GEN)
            rows = parse_tsv_rows(txt)
            res[name] = {"table": table, "filter": filt, "allowlisted_cols": cols, "rows": rows}
            print(f"VIZ [{len(rows):2d}] {name:22s} -> {rows}")
        except Exception as e:
            res[name] = {"table": table, "error": str(e)}
            print(f"VIZ [ER] {name:22s} -> {e}")
    return res


def run_zooniverse_talk():
    """Query https://talk.zooniverse.org/searches (JSON API) for KIC/KOI/Kepler names."""
    res = {"endpoint": "https://talk.zooniverse.org/searches", "targets": {}}
    terms = {
        "KIC_9114614": ["9114614", "KOI-5616"],
        "KIC_8282651": ["8282651", "KOI-2193", "Kepler-1136"],
        "KIC_6036286": ["6036286", "KOI-5228"],
    }
    for lbl, qlist in terms.items():
        logs = []
        hits = []
        for q in qlist:
            url = "https://talk.zooniverse.org/searches?" + urllib.parse.urlencode({"query": q, "page_size": "20"})
            try:
                txt, nb = fetch_raw(url, HEADERS_ZOO)
                data = json.loads(txt)
                items = data.get("searches", [])
                kept = 0
                for it in items:
                    body = it.get("body", "") or ""
                    title = it.get("title", "") or ""
                    section = it.get("section", "") or ""
                    blob = f"{title} {body}"
                    if re.search(rf"\b{re.escape(q)}\b", blob, re.I):
                        kept += 1
                        hits.append({
                            "query": q,
                            "id": it.get("id"),
                            "type": it.get("type"),
                            "section": section,
                            "discussion_id": it.get("discussion_id"),
                            "created_at": it.get("created_at"),
                            "title": title[:200],
                            # Redact external links and keep text concise
                            "body_excerpt": re.sub(r"https?://\S+", "[url-omitted]", body)[:400],
                        })
                logs.append({"query": q, "returned": len(items), "kept": kept, "bytes": nb})
            except Exception as e:
                logs.append({"query": q, "error": str(e)})
        res["targets"][lbl] = {"logs": logs, "hits": hits}
        print(f"ZOO {lbl}: {len(hits)} hits | logs={logs}")
    return res


def run_crossref_focused():
    """Query Crossref using exact unique target tokens (not diluted by 'KIC' word)."""
    res = {"endpoint": "https://api.crossref.org/works", "targets": {}}
    terms = {
        "KIC_9114614": ["9114614", "KOI-5616", "268931174"],
        "KIC_8282651": ["8282651", "KOI-2193", "Kepler-1136", "164671623"],
        "KIC_6036286": ["6036286", "KOI-5228", "394173057"],
    }
    for lbl, qlist in terms.items():
        logs = []
        matched = {}
        for q in qlist:
            url = "https://api.crossref.org/works?" + urllib.parse.urlencode({
                "query": q,
                "rows": "10",
                "select": "DOI,title,author,published,container-title,abstract,type",
            })
            try:
                txt, nb = fetch_raw(url, HEADERS_GEN)
                data = json.loads(txt)
                items = data.get("message", {}).get("items", [])
                kept = 0
                for it in items:
                    doi = it.get("DOI", "")
                    title = " ".join(it.get("title", []))
                    abstract = re.sub(r"<[^>]+>", " ", it.get("abstract", "") or "").strip()
                    blob = f"{title} {abstract}"
                    if re.search(rf"\b{re.escape(q)}\b", blob, re.I):
                        kept += 1
                        if doi not in matched:
                            pub = it.get("published", {}).get("date-parts", [[None]])[0]
                            matched[doi] = {
                                "doi": doi,
                                "year": pub[0] if pub else None,
                                "title": title,
                                "journal": (it.get("container-title") or [""])[0],
                                "matched_token": q,
                                "abstract_excerpt": abstract[:500],
                            }
                logs.append({"query": q, "returned": len(items), "exact_in_title_or_abs": kept, "bytes": nb})
            except Exception as e:
                logs.append({"query": q, "error": str(e)})
        res["targets"][lbl] = {"logs": logs, "matched_works": list(matched.values())}
        print(f"CR  {lbl}: {len(matched)} title/abstract exact matches | logs={logs}")
    return res


def run_wikidata():
    res = {"endpoint": "https://www.wikidata.org/w/api.php", "hits": {}}
    for q in ["Kepler-1136", "KOI-2193", "KOI-5616", "KOI-5228"]:
        url = "https://www.wikidata.org/w/api.php?" + urllib.parse.urlencode({
            "action": "wbsearchentities",
            "search": q,
            "language": "en",
            "format": "json",
            "limit": "5",
        })
        try:
            txt, nb = fetch_raw(url, HEADERS_GEN)
            data = json.loads(txt)
            items = [{"id": x.get("id"), "label": x.get("label"), "description": x.get("description")} for x in data.get("search", [])]
            res["hits"][q] = items
            print(f"WD  {q:14s}: {items}")
        except Exception as e:
            res["hits"][q] = {"error": str(e)}
            print(f"WD  {q:14s}: ERR {e}")
    return res


def main():
    out = {
        "vizier_final": run_vizier_final(),
        "zooniverse_talk": run_zooniverse_talk(),
        "crossref_focused": run_crossref_focused(),
        "wikidata": run_wikidata(),
        "total_bytes": total_bytes,
    }
    out_path = os.path.join(RAW_DIR, "final_checks_receipt.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path} ({total_bytes} bytes total)")


if __name__ == "__main__":
    main()
