#!/usr/bin/env python3
"""
Step 1b: Fetch SIMBAD CfA bibliographic references & child object metadata
(KOI-5616.01, Kepler-1136b, KOI-2193.02, KOI-5228.01, plus hosts) via simbad.cfa.harvard.edu.
Strictly bibliographic & static identity columns only.
"""
import json
import os
import time
import urllib.parse
import urllib.request

RAW_DIR = os.path.join("bibrem3", "raw")
SIMBAD_TAP = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
HEADERS = {"User-Agent": "static-audit-bibrem3/1.0 (static metadata only)"}

total_bytes = 0
last_req = 0.0


def tap_query(adql: str):
    global total_bytes, last_req
    now = time.time()
    wait = 1.25 - (now - last_req)
    if wait > 0:
        time.sleep(wait)
    params = {"request": "doQuery", "lang": "adql", "format": "json", "query": adql}
    data = urllib.parse.urlencode(params).encode("utf-8")
    req = urllib.request.Request(SIMBAD_TAP, data=data, headers=HEADERS)
    last_req = time.time()
    try:
        with urllib.request.urlopen(req, timeout=45) as resp:
            raw = resp.read()
            total_bytes += len(raw)
            return json.loads(raw.decode("utf-8")), len(raw)
    except urllib.error.HTTPError as e:
        body = e.read().decode("utf-8", errors="replace")[:400]
        raise RuntimeError(f"HTTP {e.code}: {body}")


def rows_to_dicts(payload):
    cols = [c["name"] for c in payload.get("metadata", [])]
    return [dict(zip(cols, r)) for r in payload.get("data", [])]


def main():
    with open(os.path.join(RAW_DIR, "simbad_cfa_receipt.json"), "r", encoding="utf-8") as f:
        simbad = json.load(f)

    # Inspect schema of ref and has_ref first
    schema_ref, _ = tap_query("SELECT table_name, column_name FROM TAP_SCHEMA.columns WHERE table_name IN ('ref', 'has_ref', 'h_link')")
    schema_rows = rows_to_dicts(schema_ref)
    print("SIMBAD schema:", schema_rows)

    out = {
        "endpoint": SIMBAD_TAP,
        "policy": "SIMBAD CfA mirror bibliographic references & static hierarchy only",
        "schema": schema_rows,
        "targets": {},
        "total_bytes": 0,
    }

    for label, tdata in simbad["targets"].items():
        # Collect all OIDs at 0" (host + planet/KOI children)
        oids = []
        oid_names = {}
        for item in tdata.get("nearby_30arcsec", []):
            if item.get("sep_arcsec", 99) < 1.0:
                oids.append(item["oid"])
                oid_names[item["oid"]] = item["main_id"]
        oids = sorted(set(oids))
        oid_list = ", ".join(str(o) for o in oids)

        res = {"oids": oid_names, "child_idents": [], "refs": [], "h_links": [], "errors": []}

        # All idents for all co-located OIDs (host + planets/KOIs)
        try:
            pay, _ = tap_query(f"SELECT oidref, id FROM ident WHERE oidref IN ({oid_list}) ORDER BY oidref, id")
            res["child_idents"] = rows_to_dicts(pay)
        except Exception as e:
            res["errors"].append(f"child_idents: {e}")

        # Hierarchy links
        try:
            pay, _ = tap_query(f"SELECT parent, child, link_bibcode FROM h_link WHERE parent IN ({oid_list}) OR child IN ({oid_list})")
            res["h_links"] = rows_to_dicts(pay)
        except Exception as e:
            res["errors"].append(f"h_links: {e}")

        # Bibliographic references for host + children (year extracted from bibcode[:4])
        try:
            q_ref = f"""
            SELECT has_ref.oidref, has_ref.ref_raw_id, ref.bibcode, ref.journal, ref.title, ref.doi
            FROM has_ref
            JOIN ref ON has_ref.oidbibref = ref.oidbib
            WHERE has_ref.oidref IN ({oid_list})
            ORDER BY bibcode DESC
            """
            pay, _ = tap_query(q_ref)
            rows = rows_to_dicts(pay)
            for row in rows:
                bc = row.get("bibcode") or ""
                row["year"] = int(bc[:4]) if len(bc) >= 4 and bc[:4].isdigit() else None
            res["refs"] = rows
        except Exception as e:
            res["errors"].append(f"refs_v1: {e}")

        out["targets"][label] = res
        print(f"=== {label} ===")
        print("  OIDs:", oid_names)
        print("  child_idents:", [(x["oidref"], x["id"]) for x in res["child_idents"]])
        print("  h_links:", res["h_links"])
        print("  refs count:", len(res["refs"]))
        for r in res["refs"][:15]:
            print(f"    [{oid_names.get(r['oidref'], r['oidref'])}] {r.get('year')} {r.get('bibcode')} | {r.get('title')}")
        if res["errors"]:
            print("  errors:", res["errors"])

    out["total_bytes"] = total_bytes
    out_path = os.path.join(RAW_DIR, "simbad_cfa_refs_receipt.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path} ({total_bytes} bytes)")


if __name__ == "__main__":
    main()
