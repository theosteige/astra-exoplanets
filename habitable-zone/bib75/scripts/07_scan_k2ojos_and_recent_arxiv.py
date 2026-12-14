#!/usr/bin/env python3
"""
Scan full-text arXiv source tarballs of newly verified K2 C5/C16/C18 & single-transit
papers discovered via arXiv API:
- 2109.03346: Castro Gonzalez et al. (2022) K2-OjOS Project (C5, C16, C18) -- exact arXiv ID!
- 2305.18516: Incha et al. (2023) Kepler's Last Planet Discoveries (K2 C19 single transit)
- 2601.19870: 2026 K2 cool Earth-sized planet candidate
- 1809.11116: Becker et al. (2019) HIP 41378 C5+C18
- 2003.12940: Mann et al. / ZEIT X (C5+C18)

Strictly LaTeX/table text only in memory; zero figures/LCs; portable relative paths.
"""

import gzip
import io
import json
import os
import re
import tarfile
import time
import urllib.request
from datetime import datetime, timezone

OUT_PATH = os.path.join("bib75", "data", "07_scan_k2ojos_and_recent_arxiv.json")

TARGET_RE = re.compile(
    r"211904757|175264879|660995883467817472|08403514\+1847490|08405\+1847|m44-ch-46-id-008223|"
    r"211904458|211905264|211905604|211904735|211906187",
    re.IGNORECASE,
)
NUM_RE = re.compile(r"(?:75\.6[567]\d*|37\.8[234]\d*|26\.67[12]\d*|2318\.29|2318\.31|3301\.96|3301\.97|3453\.2[789])")

PAPERS = {
    "2109.03346": "Castro Gonzalez et al. (2022) The K2-OjOS Project (K2 C5, C16, C18)",
    "2305.18516": "Incha et al. (2023) Kepler's Last Planet Discoveries (K2 C19)",
    "2601.19870": "2026 Cool Earth-sized Planet Candidate From K2",
    "1809.11116": "Becker et al. (2019) HIP 41378 K2 C5+C18",
    "2003.12940": "ZEIT X (K2 C5+C18)",
}


def main():
    res = {"generated_utc": datetime.now(timezone.utc).isoformat(), "papers": {}}
    for aid, desc in PAPERS.items():
        url = f"https://arxiv.org/e-print/{aid}"
        req = urllib.request.Request(url, headers={"User-Agent": "bib75-novelty-audit/1.0"})
        try:
            with urllib.request.urlopen(req, timeout=25) as r:
                raw = r.read(25_000_000)
        except Exception as e:
            res["papers"][aid] = {"desc": desc, "error": str(e)}
            continue
        files_scanned = []
        id_hits = []
        num_hits = []

        def scan_blob(name, data_bytes):
            if not re.search(r"\.(?:tex|txt|csv|tsv|dat|tab|bbl|bib|md|sty)$", name, re.IGNORECASE):
                return
            files_scanned.append(name)
            txt = data_bytes.decode("utf-8", errors="replace")
            for m in TARGET_RE.finditer(txt):
                s, e = max(0, m.start() - 140), min(len(txt), m.end() + 140)
                id_hits.append({"file": name, "match": m.group(0), "snippet": txt[s:e].replace("\n", " ")})
            for m in NUM_RE.finditer(txt):
                s, e = max(0, m.start() - 120), min(len(txt), m.end() + 120)
                snip = txt[s:e].replace("\n", " ")
                if re.search(r"2119|17526|C16|C18|BKJD|EPIC", snip, re.IGNORECASE):
                    num_hits.append({"file": name, "match": m.group(0), "snippet": snip})

        try:
            with tarfile.open(fileobj=io.BytesIO(raw), mode="r:*") as tf:
                for member in tf.getmembers():
                    if member.isfile() and member.size < 5_000_000:
                        f = tf.extractfile(member)
                        if f:
                            scan_blob(member.name, f.read())
        except Exception:
            try:
                scan_blob(f"{aid}.tex", gzip.decompress(raw))
            except Exception:
                scan_blob(f"{aid}.tex", raw)

        res["papers"][aid] = {
            "desc": desc,
            "bytes": len(raw),
            "files_scanned": files_scanned,
            "id_hits": id_hits[:20],
            "num_hits": num_hits[:10],
        }
        print(f"  {aid} ({desc[:45]}): files={len(files_scanned)} id_hits={len(id_hits)} num_hits={len(num_hits)}", flush=True)
        time.sleep(0.5)

    with open(OUT_PATH, "w") as f:
        json.dump(res, f, indent=2)
    print(f"Wrote {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
