#!/usr/bin/env python3
"""Step 1b: Fetch SIMBAD full references (with titles/DOIs/raw IDs) and fluxes."""
import json
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

OUT_DIR = Path("./bib1492/raw")
SIMBAD_TAP = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
USER_AGENT = "bib1492-static-audit/1.0 (paced single-worker)"


def tap_query(adql: str, label: str, receipts: list) -> dict:
    params = {"request": "doQuery", "lang": "adql", "format": "json", "query": adql}
    data = urllib.parse.urlencode(params).encode("utf-8")
    req = urllib.request.Request(SIMBAD_TAP, data=data, headers={"User-Agent": USER_AGENT, "Accept": "application/json"})
    t0 = time.time()
    ts = datetime.now(timezone.utc).isoformat()
    with urllib.request.urlopen(req, timeout=45) as resp:
        status = resp.status
        raw = resp.read().decode("utf-8")
    obj = json.loads(raw)
    cols = [m["name"] for m in obj.get("metadata", [])]
    rows = [dict(zip(cols, r)) for r in obj.get("data", [])]
    receipts.append({
        "label": label,
        "endpoint": SIMBAD_TAP,
        "adql": adql,
        "timestamp_utc": ts,
        "http_status": status,
        "elapsed_s": round(time.time() - t0, 3),
        "nrows": len(rows),
    })
    time.sleep(0.6)
    return {"columns": cols, "rows": rows}


def main():
    receipts = []
    oid_list = "8989910,10118715"
    refs = tap_query(
        f'''
        SELECT h.oidref, h.ref_raw_id, h.ref_flag, r.bibcode,
               r.journal, r.title, r.doi
        FROM has_ref h
        JOIN ref r ON h.oidbibref = r.oidbib
        WHERE h.oidref IN ({oid_list})
        ORDER BY bibcode DESC
        ''',
        "simbad_refs_full",
        receipts,
    )
    fluxes = tap_query(
        f"SELECT oidref, filter, flux, flux_err, bibcode FROM flux WHERE oidref IN ({oid_list}) ORDER BY oidref, filter",
        "simbad_fluxes_full",
        receipts,
    )
    out_path = OUT_DIR / "step1b_simbad_refs.json"
    out_path.write_text(json.dumps({"receipts": receipts, "refs": refs, "fluxes": fluxes}, indent=2), encoding="utf-8")
    print(f"Saved {out_path}: {len(refs['rows'])} ref links, {len(fluxes['rows'])} flux rows")
    for r in refs["rows"]:
        tag = "HOST" if r["oidref"] == 8989910 else "PL_b"
        print(f"  [{tag}] {r['bibcode']} raw={r['ref_raw_id']} | {r['title']}")


if __name__ == "__main__":
    main()
