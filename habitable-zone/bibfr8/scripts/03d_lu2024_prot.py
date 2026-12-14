#!/usr/bin/env python3
"""
Step 3d: Query published static stellar rotation table from Lu et al. (2024, Nature Astronomy,
2024NatAs...8..223L, DOI: 10.1038/s41550-023-02126-2, MOESM2_ESM.csv) for our 8 Gaia DR3 IDs.
Streams the CSV in memory and retains only matched target rows (strictly static columns).
"""

import csv
import io
import json
import requests

URL = "https://static-content.springer.com/esm/art%3A10.1038%2Fs41550-023-02126-2/MediaObjects/41550_2023_2126_MOESM2_ESM.csv"
HEADERS = {"User-Agent": "bibfr8-static-audit/1.0 (personal astronomical scratch metadata audit)"}


def main():
    with open("data/01_cds_resolve.json", "r", encoding="utf-8") as f:
        s1 = json.load(f)
    gids = {t["gaia_resolved"]: t for t in s1["targets"]}

    r = requests.get(URL, headers=HEADERS, timeout=30)
    r.raise_for_status()
    reader = csv.DictReader(io.StringIO(r.text))
    bad_cols = [
        c for c in (reader.fieldnames or [])
        if any(b in c.lower() for b in ("rv", "radvel", "vrad", "time", "epoch", "bjd", "hjd", "mjd", "jd", "date", "sector", "phase"))
    ]
    hits = []
    n_rows = 0
    for row in reader:
        n_rows += 1
        for v in row.values():
            vs = (v or "").strip()
            if vs in gids:
                safe = {ck: cv for ck, cv in row.items() if ck not in bad_cols}
                safe["_matched_tic"] = gids[vs]["tic"]
                safe["_p_prov"] = gids[vs]["p_prov"]
                safe["_redacted_cols"] = bad_cols
                hits.append(safe)
                break

    out = {
        "source_url": URL,
        "doi": "10.1038/s41550-023-02126-2",
        "bibcode": "2024NatAs...8..223L",
        "rows_scanned": n_rows,
        "columns": [c for c in (reader.fieldnames or []) if c not in bad_cols],
        "redacted_cols": bad_cols,
        "hits": hits,
    }
    with open("data/03d_lu2024_prot.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Scanned {n_rows} rows, found {len(hits)} matches.")


if __name__ == "__main__":
    main()
