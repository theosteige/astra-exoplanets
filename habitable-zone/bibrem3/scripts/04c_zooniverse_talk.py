#!/usr/bin/env python3
"""
Step 4c:
1. Zooniverse Talk public API (https://talk.zooniverse.org/searches) scoped to
   Kepler Planet Hunters (`section=project-26`) and general Zooniverse (`section=zooniverse`).
   (Planet Hunters TESS `project-7929` is intentionally excluded per TESS-data exclusion policy.)
2. Check zero-padded KIC strings on Armstrong+ 2017 SOM (`J/MNRAS/465/2634/table2`) and
   Hamer+ 2024 MMR (`J/AJ/167/55/table2`), strictly allowlisted static columns ONLY.
3. Also fetch Crossref DOI metadata for key SIMBAD-linked Kepler papers to verify exact
   titles/abstracts/journals without touching ADS/SciX/OpenAlex/arxiv.org.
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
            seen_dashes = False
        elif not seen_dashes:
            if all(set(p) <= set("-") and len(p) >= 1 for p in parts if p):
                seen_dashes = True
        else:
            row = {k: v for k, v in zip(cols, parts) if v != ""}
            if row:
                rows.append(row)
    return rows


def run_zooniverse():
    res = {
        "endpoint": "https://talk.zooniverse.org/searches",
        "sections_checked": ["project-26", "zooniverse"],
        "excluded_sections": ["project-7929 (Planet Hunters TESS - excluded per TESS data policy)"],
        "targets": {},
    }
    terms = {
        "KIC_9114614": ["9114614", "KOI-5616", "5616"],
        "KIC_8282651": ["8282651", "KOI-2193", "Kepler-1136"],
        "KIC_6036286": ["6036286", "KOI-5228", "5228"],
    }
    for lbl, qlist in terms.items():
        logs = []
        hits = []
        for sec in ["project-26", "zooniverse"]:
            for q in qlist:
                # Only query short 4-digit KOI numbers inside project-26 (Kepler Planet Hunters)
                if sec == "zooniverse" and len(q) <= 4:
                    continue
                params = {
                    "section": sec,
                    "query": q,
                    "page_size": "20",
                }
                url = "https://talk.zooniverse.org/searches?" + urllib.parse.urlencode(params)
                try:
                    txt, nb = fetch_raw(url, HEADERS_ZOO)
                    data = json.loads(txt)
                    items = data.get("searches", [])
                    kept = 0
                    for it in items:
                        body = it.get("body", "") or ""
                        title = it.get("title", "") or ""
                        blob = f"{title} {body}"
                        if re.search(rf"\b{re.escape(q)}\b", blob, re.I):
                            kept += 1
                            hits.append({
                                "section": sec,
                                "query": q,
                                "id": it.get("id"),
                                "type": it.get("type"),
                                "discussion_id": it.get("discussion_id"),
                                "created_at": it.get("created_at"),
                                "title": title[:200],
                                "body_excerpt": re.sub(r"https?://\S+", "[url-omitted]", body)[:400],
                            })
                    logs.append({"section": sec, "query": q, "returned": len(items), "kept": kept, "bytes": nb})
                except Exception as e:
                    logs.append({"section": sec, "query": q, "error": str(e)})
        res["targets"][lbl] = {"logs": logs, "hits": hits}
        print(f"ZOO {lbl}: {len(hits)} hits")
        for lg in logs:
            print("   ", lg)
    return res


def run_vizier_padded():
    queries = [
        ("armstrong17_9114614_pad", "J/MNRAS/465/2634/table2", {"KIC": "009114614"}, ["KIC", "theta1", "theta2"]),
        ("armstrong17_8282651_pad", "J/MNRAS/465/2634/table2", {"KIC": "008282651"}, ["KIC", "theta1", "theta2"]),
        ("armstrong17_6036286_pad", "J/MNRAS/465/2634/table2", {"KIC": "006036286"}, ["KIC", "theta1", "theta2"]),
        ("armstrong17_9114614_w", "J/MNRAS/465/2634/table2", {"KIC": "*9114614*"}, ["KIC", "theta1", "theta2"]),
        ("armstrong17_8282651_w", "J/MNRAS/465/2634/table2", {"KIC": "*8282651*"}, ["KIC", "theta1", "theta2"]),
        ("armstrong17_6036286_w", "J/MNRAS/465/2634/table2", {"KIC": "*6036286*"}, ["KIC", "theta1", "theta2"]),
        ("hamer24_t2_8282651_w", "J/AJ/167/55/table2", {"KIC": "*8282651*"},
         ["KIC", "KOI-in", "KOI-out", "Adjacent", "2:1Dist", "3:2Dist", "4:3Dist", "3:1Dist", "Res1O", "Res2O"]),
    ]
    res = {}
    for name, table, filt, cols in queries:
        params = {"-source": table, "-out": ",".join(cols), "-out.max": "10"}
        params.update(filt)
        try:
            txt, nb = fetch_raw(VIZIER_CFA + "?" + urllib.parse.urlencode(params), HEADERS_GEN)
            rows = parse_tsv_rows(txt)
            res[name] = {"table": table, "filter": filt, "rows": rows}
            print(f"VIZ [{len(rows):2d}] {name:24s} -> {rows}")
        except Exception as e:
            res[name] = {"table": table, "error": str(e)}
            print(f"VIZ [ER] {name:24s} -> {e}")
    return res


def run_crossref_dois():
    dois = [
        "10.1093/mnras/staa2498",   # Armstrong+ 2021 ML validation (K02193.01)
        "10.3847/1538-3881/ad110e", # Hamer+ 2024 MMR multi-planet (KIC 8282651)
        "10.3847/1538-3881/ad58da", # Lu+ 2024 single vs compact multi (all 3)
        "10.1093/mnras/stw2881",    # Armstrong+ 2017 SOM transit shapes (all 3)
        "10.3847/1538-3881/aa9e09", # Shallue & Vanderburg 2018 AstroNet (KIC 8282651)
        "10.1088/0004-6256/147/5/119", # Coughlin+ 2014 ephemeris matching
        "10.1093/mnras/sts463",     # Huang+ 2013 150 new candidates (KIC 8282651)
        "10.1051/0004-6361/201219877", # Ofir & Dreizler 2013 (KOI 2193)
    ]
    res = {}
    for doi in dois:
        url = f"https://api.crossref.org/works/{urllib.parse.quote(doi, safe='')}"
        try:
            txt, nb = fetch_raw(url, HEADERS_GEN)
            msg = json.loads(txt).get("message", {})
            pub = msg.get("published", {}).get("date-parts", [[None]])[0]
            res[doi] = {
                "title": " ".join(msg.get("title", [])),
                "year": pub[0] if pub else None,
                "journal": (msg.get("container-title") or [""])[0],
                "first_author": (msg.get("author") or [{}])[0].get("family", ""),
                "abstract": re.sub(r"<[^>]+>", " ", msg.get("abstract", "") or "").strip()[:600],
            }
            print(f"CR-DOI {doi:30s} -> {res[doi]['first_author']} ({res[doi]['year']}) {res[doi]['title'][:75]}")
        except Exception as e:
            res[doi] = {"error": str(e)}
            print(f"CR-DOI {doi:30s} -> ERR {e}")
    return res


def main():
    out = {
        "zooniverse_talk": run_zooniverse(),
        "vizier_padded": run_vizier_padded(),
        "crossref_key_dois": run_crossref_dois(),
        "total_bytes": total_bytes,
    }
    out_path = os.path.join(RAW_DIR, "zooniverse_and_doi_receipt.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path} ({total_bytes} bytes total)")


if __name__ == "__main__":
    main()
