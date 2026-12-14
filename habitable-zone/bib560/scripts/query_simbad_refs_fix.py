import json
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

USER_AGENT = "bib560-metadata-audit/1.0"
url = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"

oids = {
    7822122: "Kepler-560",
    8998132: "Kepler-560b",
    11480221: "Kepler-560B",
    30992832: "Neighbor_Pe",
    7956354: "KOI-7098_EB",
}
oid_csv = ", ".join(str(k) for k in oids)

# Notice in SIMBAD TAP, ref has column "year" (reserved word); try without alias or quoted properly
adql = (
    f'SELECT h.oidref, h.ref_raw_id, h.obj_freq, r.bibcode, r.doi, r."year", r.journal, r.title, r.nbobject, r.abstract '
    f'FROM has_ref AS h JOIN ref AS r ON h.oidbibref = r.oidbib '
    f'WHERE h.oidref IN ({oid_csv})'
)
# Try first without ORDER BY r."year", or inspect error message if 400
def run_q(q):
    params = {"request": "doQuery", "lang": "adql", "format": "json", "query": q}
    data = urllib.parse.urlencode(params).encode("utf-8")
    req = urllib.request.Request(url, data=data, headers={"User-Agent": USER_AGENT}, method="POST")
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            raw = resp.read()
            return resp.status, raw, None
    except urllib.error.HTTPError as e:
        return e.code, e.read(), str(e)

code, raw, err = run_q(adql)
if err:
    print("Attempt 1 failed:", code, raw.decode("utf-8", errors="replace")[:500])
    time.sleep(1.2)
    adql2 = (
        f'SELECT h.oidref, h.ref_raw_id, r.bibcode, r.doi, r.journal, r.title, r.nbobject, r.abstract '
        f'FROM has_ref AS h JOIN ref AS r ON h.oidbibref = r.oidbib '
        f'WHERE h.oidref IN ({oid_csv}) ORDER BY r.bibcode DESC'
    )
    code, raw, err = run_q(adql2)
    if err:
        print("Attempt 2 failed:", code, raw.decode("utf-8", errors="replace")[:500])
        raise SystemExit(1)

j = json.loads(raw.decode("utf-8", errors="replace"))
with open("./bib560/raw/simbad_refs_rows.json", "w") as f:
    json.dump(j, f, indent=2)

prov = {
    "timestamp_utc": datetime.now(timezone.utc).isoformat(),
    "service": "simbad_cfa",
    "url": url,
    "status": code,
    "bytes": len(raw),
    "note": "SIMBAD full bibliography rows for target and nearby sources",
}
with open("./bib560/provenance_simbad_refs_fix.json", "w") as f:
    json.dump([prov], f, indent=2)

cols = [c["name"] for c in j["metadata"]]
rows = j["data"]
print(f"SUCCESS: {len(rows)} rows, {len(raw)} bytes, cols={cols}")
by_oid = {}
for r in rows:
    by_oid.setdefault(r[0], []).append(r)
for oid, rlist in by_oid.items():
    print(f"\n=== {oids.get(oid, oid)} ({len(rlist)} refs) ===")
    # sort by bibcode desc (starts with year!)
    rlist.sort(key=lambda x: str(x[cols.index("bibcode")]), reverse=True)
    for r in rlist:
        bib = r[cols.index("bibcode")]
        doi = r[cols.index("doi")]
        title = r[cols.index("title")] or ""
        nobj = r[cols.index("nbobject")]
        rawid = r[cols.index("ref_raw_id")]
        print(f"  {bib} | N={nobj} | id={rawid} | doi={doi} | {title[:110]}")
