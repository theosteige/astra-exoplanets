import json
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

USER_AGENT = "bib560-metadata-audit/1.0"
PROV_PATH = "./bib560/provenance_simbad_refs.json"
OUT_PATH = "./bib560/raw/simbad_refs_full.json"

provenance = []
last_t = 0.0

def simbad_tap(adql, note, allowlist):
    global last_t
    wait = 1.15 - (time.time() - last_t)
    if wait > 0:
        time.sleep(wait)
    url = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
    params = {"request": "doQuery", "lang": "adql", "format": "json", "query": adql}
    data = urllib.parse.urlencode(params).encode("utf-8")
    req = urllib.request.Request(url, data=data, headers={"User-Agent": USER_AGENT}, method="POST")
    rec = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "service": "simbad_cfa",
        "url": url,
        "note": note,
        "allowlisted_columns": allowlist,
        "status": None,
        "bytes": 0,
        "error": None,
    }
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            raw = resp.read()
            rec["status"] = resp.status
            rec["bytes"] = len(raw)
        last_t = time.time()
        provenance.append(rec)
        return json.loads(raw.decode("utf-8", errors="replace")), None
    except Exception as e:
        last_t = time.time()
        rec["error"] = str(e)
        provenance.append(rec)
        return None, str(e)

oids = {
    "Kepler-560": 7822122,
    "Kepler-560b": 8998132,
    "Kepler-560B": 11480221,
    "Neighbor_Pe": 30992832,
    "KOI-7098_EB": 7956354,
}
oid_csv = ", ".join(str(v) for v in oids.values())

out = {}

# 1. Detailed otypes with origin
q_ot = f"SELECT oidref, otype, otype_txt, origin FROM otypes WHERE oidref IN ({oid_csv}) ORDER BY oidref, otype"
res, err = simbad_tap(q_ot, "SIMBAD otypes with origin for target & neighbors", ["oidref", "otype", "otype_txt", "origin"])
out["otypes_detailed"] = {"data": res, "error": err}

# 2. All references (bibliography metadata only)
q_ref = (
    f"SELECT h.oidref, h.ref_raw_id, h.obj_freq, r.bibcode, r.doi, r.\"year\", r.journal, r.title, r.nbobject, r.abstract "
    f"FROM has_ref AS h JOIN ref AS r ON h.oidbibref = r.oidbib "
    f"WHERE h.oidref IN ({oid_csv}) "
    f"ORDER BY h.oidref, r.\"year\" DESC, r.bibcode"
)
res2, err2 = simbad_tap(
    q_ref,
    "SIMBAD full bibliography for Kepler-560, Kepler-560b, Kepler-560B, and 2 nearby variable sources",
    ["oidref", "ref_raw_id", "obj_freq", "bibcode", "doi", "year", "journal", "title", "nbobject", "abstract"],
)
out["refs_detailed"] = {"data": res2, "error": err2}

# 3. Also check identifiers of Kepler-560b, Neighbor_Pe, KOI-7098
q_id = "SELECT oidref, id FROM ident WHERE oidref IN (8998132, 30992832, 7956354) ORDER BY oidref, id"
res3, err3 = simbad_tap(q_id, "SIMBAD identifiers for Kepler-560b and nearby variables", ["oidref", "id"])
out["idents_extra"] = {"data": res3, "error": err3}

with open(OUT_PATH, "w") as f:
    json.dump(out, f, indent=2)
with open(PROV_PATH, "w") as f:
    json.dump(provenance, f, indent=2)

print("otypes err:", err)
if res:
    for r in res.get("data", []):
        print("  OTYPE:", r)
print("refs err:", err2)
if res2:
    rows = res2.get("data", [])
    print(f"Total ref rows: {len(rows)}")
    by_oid = {}
    for r in rows:
        by_oid.setdefault(r[0], []).append(r)
    inv = {v: k for k, v in oids.items()}
    for oid, rlist in by_oid.items():
        print(f"\n--- {inv.get(oid, oid)} ({len(rlist)} refs) ---")
        for r in rlist:
            # r: oidref, ref_raw_id, obj_freq, bibcode, doi, year, journal, title, nbobject, abstract
            print(f"  [{r[5]}] {r[3]} (Nobj={r[8]}, id={r[1]}) :: {(r[7] or '')[:105]}")
print("\nExtra idents:")
if res3:
    for r in res3.get("data", []):
        print(" ", r)
