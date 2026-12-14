#!/usr/bin/env python3
"""
Extract exact full CSV dict rows for any target/neighbor match in
eumemic/exoplanets results_public/all_signals_faint_t2.csv.gz, and verify
whether lweb.cfa.harvard.edu/~avanderb/k2c5/ep211904757.html is purely
standard K2SFF pipeline metadata (no candidate/period mention).
Zero light curves, images, flux, pixels, spectra, RVs, or transit-time lists.
"""

import csv
import json
import os
import re
import urllib.request
import zlib
from datetime import datetime, timezone

OUT_PATH = os.path.join("bib75", "data", "06_eumemic_faint_t2_exact_rows.json")

IDS = [
    "211904757", "175264879", "660995883467817472",
    "211904458", "175264881", "211905264", "175264875",
    "211905604", "175264872", "211904735", "175241705",
    "211906187", "175264871",
]
ID_RE = re.compile("|".join(IDS))


def main():
    with open(os.path.join("bib75", "data", "02_github_deep_and_community.json")) as f:
        head = json.load(f)["eumemic_deep"]["head"]

    url = f"https://raw.githubusercontent.com/eumemic/exoplanets/{head}/results_public/all_signals_faint_t2.csv.gz"
    req = urllib.request.Request(url, headers={"User-Agent": "bib75-novelty-audit/1.0"})
    matched_rows = []
    header = None
    n_lines = 0
    with urllib.request.urlopen(req, timeout=60) as r:
        decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
        buf = ""
        while True:
            chunk = r.read(131072)
            if not chunk:
                break
            buf += decomp.decompress(chunk).decode("utf-8", errors="replace")
            lines = buf.split("\n")
            buf = lines.pop()
            for ln in lines:
                if header is None:
                    header = next(csv.reader([ln]))
                    continue
                n_lines += 1
                if ID_RE.search(ln):
                    vals = next(csv.reader([ln]))
                    matched_rows.append(dict(zip(header, vals)))
        tail = buf + decomp.flush().decode("utf-8", errors="replace")
        for ln in tail.splitlines():
            if not ln.strip():
                continue
            n_lines += 1
            if ID_RE.search(ln):
                vals = next(csv.reader([ln]))
                matched_rows.append(dict(zip(header, vals)))

    # Also check text-only metadata of Vanderburg K2SFF C5 page (no image/LC fetch)
    v_url = "https://lweb.cfa.harvard.edu/~avanderb/k2c5/ep211904757.html"
    v_req = urllib.request.Request(v_url, headers={"User-Agent": "bib75-novelty-audit/1.0"})
    try:
        with urllib.request.urlopen(v_req, timeout=20) as vr:
            v_html = vr.read(100_000).decode("utf-8", errors="replace")
        v_text = re.sub(r"<[^>]+>", " ", v_html)
        v_text = re.sub(r"\s+", " ", v_text).strip()
        v_info = {"status": 200, "text_only": v_text[:1500]}
    except Exception as e:
        v_info = {"error": str(e)}

    # Also check GO16015 and GO18027 official proposal header/abstract text on NASA KeplerScienceWebsite mirror
    go_abstracts = {}
    for code in ["GO16015", "GO18027"]:
        g_url = f"https://keplergo.github.io/KeplerScienceWebsite/data/k2-programs/{code}.txt"
        g_req = urllib.request.Request(g_url, headers={"User-Agent": "bib75-novelty-audit/1.0"})
        try:
            with urllib.request.urlopen(g_req, timeout=20) as gr:
                g_txt = gr.read(50_000).decode("utf-8", errors="replace")
            go_abstracts[code] = {
                "status": 200,
                "url": g_url,
                "header_abstract": g_txt[:2200],
                "has_211904757": "211904757" in g_txt,
            }
        except Exception as e:
            go_abstracts[code] = {"error": str(e)}

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "eumemic_head": head,
        "all_signals_faint_t2_rows_scanned": n_lines,
        "matched_rows": matched_rows,
        "vanderburg_k2c5_page_text": v_info,
        "go_abstracts": go_abstracts,
    }
    with open(OUT_PATH, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Matched {len(matched_rows)} rows out of {n_lines} in all_signals_faint_t2.csv.gz")
    for mr in matched_rows:
        print(" ", {k: mr.get(k) for k in ["tic", "rank", "period", "t0", "duration_h", "bls_depth_ppm", "bls_snr", "snr", "n_events", "n_sectors", "method"]})


if __name__ == "__main__":
    main()
