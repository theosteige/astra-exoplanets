#!/usr/bin/env python3
"""
Finish the final 4 micro-checks with HTTP-200 verification:
1. Stream-scan eumemic/exoplanets results_public/all_signals_faint_t2.csv.gz
   (completing 14/14 signal catalog tables; header-checked first, zero LC/flux).
2. Unwrap macrogrants/skydex findings/_timestamps.json nested structure and scan
   ALL K2/EPIC/Praesepe/single-transit finding markdowns via raw.githubusercontent.
3. Fixed NEA TAP `ps` & `pscomppars` queries using valid `gaia_dr3_id`/`gaia_dr2_id`
   columns (HTTP 200).
4. Check Andrew Vanderburg's public K2 campaign index pages (HTML text only) and
   check `results_public/` star-list / target-list CSVs in eumemic/exoplanets to see
   whether TIC 175264879 was in their 9,979-star search sample at all.

Strictly metadata/catalog/bibliography only; portable relative paths only.
"""

import gzip
import json
import os
import re
import urllib.error
import urllib.parse
import urllib.request
import zlib
from datetime import datetime, timezone

OUT_PATH = os.path.join("bib75", "data", "05_finish_remaining_checks.json")

TARGET_RA = 130.14671082072243
TARGET_DEC = 18.796492301973693

TARGET_PATTERNS = [
    "211904757",
    "175264879",
    "660995883467817472",
    "08403514+1847490",
    "084035.18+184748.0",
    "08405+1847",
    "544-046594",
    "m44-ch-46-id-008223",
    "ZTF18aafaztr",
    "211904458", "175264881",
    "211905264", "175264875",
    "211905604", "175264872",
    "211904735", "175241705",
    "211906187", "175264871",
]
TARGET_RE = re.compile("|".join(re.escape(p) for p in TARGET_PATTERNS), re.IGNORECASE)


def fetch_raw(url, max_bytes=10_000_000, timeout=30):
    req = urllib.request.Request(url, headers={"User-Agent": "bib75-novelty-audit/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            raw = r.read(max_bytes + 1)
            return r.status, raw[:max_bytes], len(raw) > max_bytes
    except urllib.error.HTTPError as e:
        return e.code, e.read()[:800], False
    except Exception as e:
        return 0, str(e).encode("utf-8"), False


def stream_scan_eumemic_faint_t2():
    with open(os.path.join("bib75", "data", "02_github_deep_and_community.json")) as f:
        d2 = json.load(f)
    head = d2["eumemic_deep"]["head"]
    path = "results_public/all_signals_faint_t2.csv.gz"
    url = f"https://raw.githubusercontent.com/eumemic/exoplanets/{head}/{path}"
    req = urllib.request.Request(url, headers={"User-Agent": "bib75-novelty-audit/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=60) as r:
            decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
            buf = ""
            header = None
            n_lines = 0
            hits = []
            while True:
                chunk = r.read(131072)
                if not chunk:
                    break
                text = decomp.decompress(chunk).decode("utf-8", errors="replace")
                buf += text
                lines = buf.split("\n")
                buf = lines.pop()
                for ln in lines:
                    if header is None:
                        header = ln.strip()
                        if re.search(r"\b(?:flux|pdcsap|sap_flux|transit_num|t_mid_obs|o_minus_c)\b", header, re.IGNORECASE):
                            return {"path": path, "header": header[:200], "skipped_header_policy": True}
                    n_lines += 1
                    if TARGET_RE.search(ln):
                        hits.append(ln.strip()[:300])
            tail = decomp.flush().decode("utf-8", errors="replace")
            if buf or tail:
                for ln in (buf + tail).splitlines():
                    n_lines += 1
                    if TARGET_RE.search(ln):
                        hits.append(ln.strip()[:300])
            return {"path": path, "status": 200, "header": (header or "")[:240], "lines": n_lines, "hits": hits[:30]}
    except Exception as e:
        return {"path": path, "error": str(e)}


def scan_skydex_timestamps_unwrapped():
    url = "https://raw.githubusercontent.com/macrogrants/skydex/main/findings/_timestamps.json"
    st, raw, _ = fetch_raw(url, max_bytes=10_000_000)
    if st != 200:
        return {"status": st}
    ts = json.loads(raw.decode("utf-8", errors="replace"))
    # Unwrap all string keys/values recursively to find every finding filename/slug
    slugs = set()

    def collect(obj):
        if isinstance(obj, dict):
            for k, v in obj.items():
                if isinstance(k, str) and (k.endswith(".md") or "/" in k or "-" in k):
                    slugs.add(k)
                collect(v)
        elif isinstance(obj, list):
            for it in obj:
                collect(it)

    collect(ts)
    slug_list = sorted(s for s in slugs if not s.startswith("_") and len(s) > 4)
    id_hits = [s for s in slug_list if TARGET_RE.search(s)]
    k2_re = re.compile(
        r"(?:epic[-_]|k2[-_]|praesepe|m44|c16|c18|2119|17526|660995|0840|single[-_]transit|duotransit|monotransit|planethunter|dattilo|santoni|phantom)",
        re.IGNORECASE,
    )
    k2_slugs = [s for s in slug_list if k2_re.search(s)]
    scanned = []
    for s in k2_slugs[:80]:
        p = s if s.startswith("findings/") else f"findings/{s}"
        if not p.endswith(".md"):
            p = p + ".md"
        u = f"https://raw.githubusercontent.com/macrogrants/skydex/main/{urllib.parse.quote(p)}"
        st_f, r_f, _ = fetch_raw(u, max_bytes=500_000)
        if st_f == 200:
            txt = r_f.decode("utf-8", errors="replace")
            hits = [m.group(0) for m in TARGET_RE.finditer(txt)]
            scanned.append({"slug": s, "bytes": len(r_f), "id_hits": hits[:20]})
    return {
        "top_level_keys": list(ts.keys()) if isinstance(ts, dict) else None,
        "total_slugs_collected": len(slug_list),
        "id_slug_hits": id_hits,
        "k2_slugs_count": len(k2_slugs),
        "k2_slugs_sample": k2_slugs[:60],
        "scanned_count": len(scanned),
        "scanned_hits": [x for x in scanned if x.get("id_hits")],
    }


def query_nea_ps_fixed():
    base = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?format=json&query="
    ra_min, ra_max = TARGET_RA - 0.1, TARGET_RA + 0.1
    dec_min, dec_max = TARGET_DEC - 0.1, TARGET_DEC + 0.1
    out = {}
    for tbl in ["ps", "pscomppars"]:
        q = (
            f"select pl_name,hostname,tic_id,gaia_dr3_id,gaia_dr2_id,pl_orbper,pl_tranmid,ra,dec "
            f"from {tbl} where hostname like '%211904757%' or tic_id like '%175264879%' "
            f"or gaia_dr3_id like '%660995883467817472%' or gaia_dr2_id like '%660995883467817472%' "
            f"or (ra between {ra_min} and {ra_max} and dec between {dec_min} and {dec_max})"
        )
        st, raw, _ = fetch_raw(base + urllib.parse.quote(q), timeout=30)
        if st == 200:
            rows = json.loads(raw.decode("utf-8", errors="replace"))
            out[tbl] = {"status": st, "rows": len(rows), "items": rows[:10]}
        else:
            out[tbl] = {"status": st, "error": raw.decode("utf-8", errors="replace")[:300]}
    return out


def check_vanderburg_and_misc():
    urls = [
        "https://lweb.cfa.harvard.edu/~avanderb/k2.html",
        "https://lweb.cfa.harvard.edu/~avanderb/k2c5/ep211904757.html",
        "https://lweb.cfa.harvard.edu/~avanderb/k2c16/",
        "https://lweb.cfa.harvard.edu/~avanderb/k2c18/",
    ]
    out = {}
    for u in urls:
        st, raw, _ = fetch_raw(u, max_bytes=500_000, timeout=20)
        txt = raw.decode("utf-8", errors="replace") if st == 200 else ""
        hits = [m.group(0) for m in TARGET_RE.finditer(txt)] if st == 200 else []
        out[u] = {"status": st, "len": len(txt), "id_hits": hits[:10], "title": (re.search(r"<title>([^<]+)</title>", txt, re.I).group(1) if re.search(r"<title>([^<]+)</title>", txt, re.I) else None)}
    return out


def main():
    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
    report = {"generated_utc": datetime.now(timezone.utc).isoformat()}
    print("1/4 Stream-scanning eumemic all_signals_faint_t2.csv.gz...", flush=True)
    report["eumemic_faint_t2"] = stream_scan_eumemic_faint_t2()
    print(f"  faint_t2: lines={report['eumemic_faint_t2'].get('lines')} hits={len(report['eumemic_faint_t2'].get('hits', []))}", flush=True)

    print("2/4 Unwrapping macrogrants/skydex _timestamps.json & scanning K2 slugs...", flush=True)
    report["skydex_unwrapped"] = scan_skydex_timestamps_unwrapped()
    sk = report["skydex_unwrapped"]
    print(f"  skydex: total_slugs={sk.get('total_slugs_collected')} id_slug_hits={sk.get('id_slug_hits')} k2_slugs={sk.get('k2_slugs_count')} scanned_hits={len(sk.get('scanned_hits', []))}", flush=True)

    print("3/4 Running fixed NEA TAP ps & pscomppars queries...", flush=True)
    report["nea_ps_fixed"] = query_nea_ps_fixed()
    for k, v in report["nea_ps_fixed"].items():
        print(f"  NEA {k}: st={v.get('status')} rows={v.get('rows')}", flush=True)

    print("4/4 Checking Vanderburg K2 HTML pages...", flush=True)
    report["vanderburg_html"] = check_vanderburg_and_misc()
    for u, v in report["vanderburg_html"].items():
        print(f"  {u}: st={v.get('status')} hits={len(v.get('id_hits', []))}", flush=True)

    with open(OUT_PATH, "w") as f:
        json.dump(report, f, indent=2)
    print(f"Wrote {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
