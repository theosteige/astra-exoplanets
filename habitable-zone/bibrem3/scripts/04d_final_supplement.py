#!/usr/bin/env python3
"""
Step 4d: Capture the remaining 4 VizieR CfA static rows (Armstrong+ 2017 SOM
for all 3 KICs + Hamer+ 2024 MMR for KIC 8282651) and verify Zooniverse Talk
index coverage (section=zooniverse sanity check + legacy planethunters.org status).
"""
import json
import os
import time
import urllib.error
import urllib.parse
import urllib.request

RAW_DIR = os.path.join("bibrem3", "raw")
VIZIER_CFA = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
HEADERS = {"User-Agent": "static-audit-bibrem3/1.0 (static metadata only)"}
HEADERS_ZOO = {
    "User-Agent": "static-audit-bibrem3/1.0 (static metadata)",
    "Accept": "application/vnd.api+json; version=1",
}

total_bytes = 0
last_req = 0.0


def fetch_raw(url, headers, timeout=45):
    global total_bytes, last_req
    now = time.time()
    wait = 1.25 - (now - last_req)
    if wait > 0:
        time.sleep(wait)
    req = urllib.request.Request(url, headers=headers)
    last_req = time.time()
    with urllib.request.urlopen(req, timeout=timeout) as resp:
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


def main():
    out = {"vizier_supplement": {}, "zooniverse_coverage_checks": {}, "total_bytes": 0}
    queries = [
        ("armstrong17_9114614", "J/MNRAS/465/2634/table2", {"KIC": "9114614"}, ["KIC", "theta1", "theta2"]),
        ("armstrong17_8282651", "J/MNRAS/465/2634/table2", {"KIC": "8282651"}, ["KIC", "theta1", "theta2"]),
        ("armstrong17_6036286", "J/MNRAS/465/2634/table2", {"KIC": "6036286"}, ["KIC", "theta1", "theta2"]),
        ("hamer24_t1_8282651", "J/AJ/167/55/table1", {"KIC": "8282651"},
         ["KIC", "KOI-in", "KOI-out", "Adjacent", "2:1Dist", "3:2Dist", "4:3Dist", "Res"]),
        ("hamer24_t2_8282651", "J/AJ/167/55/table2", {"KIC": "8282651"},
         ["KIC", "KOI-in", "KOI-out", "Adjacent", "2:1Dist", "3:2Dist", "4:3Dist", "3:1Dist", "Res1O", "Res2O"]),
    ]
    for name, table, filt, cols in queries:
        params = {"-source": table, "-out": ",".join(cols), "-out.max": "10"}
        params.update(filt)
        try:
            txt, nb = fetch_raw(VIZIER_CFA + "?" + urllib.parse.urlencode(params), HEADERS)
            rows = parse_tsv_rows(txt)
            out["vizier_supplement"][name] = {"table": table, "filter": filt, "rows": rows}
            print(f"[{len(rows)}] {name}: {rows}")
        except Exception as e:
            out["vizier_supplement"][name] = {"table": table, "error": str(e)}
            print(f"[ER] {name}: {e}")

    # Check Zooniverse Talk coverage sanity
    for label, url in [
        ("zooniverse_general_kepler", "https://talk.zooniverse.org/searches?section=zooniverse&query=Kepler&page_size=2"),
        ("zooniverse_project26_kepler", "https://talk.zooniverse.org/searches?section=project-26&query=Kepler&page_size=2"),
        ("zooniverse_comments_p26", "https://talk.zooniverse.org/comments?section=project-26&page_size=2"),
    ]:
        try:
            txt, nb = fetch_raw(url, HEADERS_ZOO, timeout=20)
            d = json.loads(txt)
            k = "searches" if "searches" in d else "comments"
            out["zooniverse_coverage_checks"][label] = {"status": "ok", "count": len(d.get(k, [])), "meta": d.get("meta", {})}
            print(f"ZOO-CHK {label}: count={len(d.get(k, []))} meta={d.get('meta', {})}")
        except Exception as e:
            out["zooniverse_coverage_checks"][label] = {"error": str(e)}
            print(f"ZOO-CHK {label}: ERR {e}")

    out["total_bytes"] = total_bytes
    out_path = os.path.join(RAW_DIR, "final_supplement_receipt.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path} ({total_bytes} bytes)")


if __name__ == "__main__":
    main()
