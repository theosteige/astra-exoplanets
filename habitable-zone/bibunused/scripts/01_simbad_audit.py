#!/usr/bin/env python3
"""
Step 1: SIMBAD TAP resolution for all 3 targets + positive controls (K2-55 C3, K2-138 C12):
- Direct cross-ID resolution (EPIC, TIC, Gaia DR3/DR2, 2MASS)
- 180" cone search (neighbors & object types)
- Full SIMBAD alias list (ident) for targets and neighbors <=30"
- Hierarchical links (h_link)
- Two-step bibliography (has_ref -> ref) for targets and neighbors <=30"
  (strictly redacting any C19 / Campaign 19 mentions or timestamps)

Strict compliance:
- Single-threaded, no bytecode (PYTHONDONTWRITEBYTECODE=1 python3 -B)
- Writes strictly under ./bibunused
- Zero ESA TAP, ExoFOP, MAST, arxiv.org, OpenAlex
- Strictly relative paths
"""
import json
import os
import re
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bibunused/data", exist_ok=True)

BLOCKED_HOSTS = (
    "arxiv.org",
    "gea.esac.esa.int",
    "mast.stsci.edu",
    "exofop.ipac.caltech.edu",
    "openalex.org",
)

PROTECTED_RE = re.compile(
    r"\b(?:C19|Campaign\s*19|GO19\d{3})\b",
    re.IGNORECASE,
)

POSITIVE_CONTROLS = [
    {
        "key": "CTRL_C3_K2_55",
        "role": "positive_control_C3_planet",
        "epic": "205924614",
        "label": "K2-55 (C3)",
    },
    {
        "key": "CTRL_C12_K2_138",
        "role": "positive_control_C12_planet",
        "epic": "245950175",
        "label": "K2-138 (C12)",
    },
]


def fetch_json(url, data=None, timeout=30):
    low = url.lower()
    if any(b in low for b in BLOCKED_HOSTS):
        return {"ok": False, "error": f"BLOCKED by policy: {url}"}
    headers = {"User-Agent": "bibunused-audit/1.0 (static-metadata-only)"}
    if data is not None:
        req = urllib.request.Request(url, data=urllib.parse.urlencode(data).encode("utf-8"), headers=headers)
    else:
        req = urllib.request.Request(url, headers=headers)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            raw = resp.read(2_500_000).decode("utf-8", errors="replace")
            return {"ok": True, "status": resp.getcode(), "data": json.loads(raw)}
    except Exception as e:
        return {"ok": False, "error": str(e)}


def simbad_tap(adql):
    endpoints = (
        "https://simbad.harvard.edu/simbad/sim-tap/sync",
        "https://simbad.cds.unistra.fr/simbad/sim-tap/sync",
    )
    last = None
    for ep in endpoints:
        res = fetch_json(
            ep,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql},
            timeout=35,
        )
        if res.get("ok"):
            d = res["data"]
            cols = [c["name"] for c in d.get("metadata", [])]
            rows = [dict(zip(cols, r)) for r in d.get("data", [])]
            return {"ok": True, "endpoint": ep, "n_rows": len(rows), "rows": rows}
        last = {"ok": False, "endpoint": ep, "error": res.get("error")}
    return last or {"ok": False, "error": "SIMBAD TAP failed"}


def fetch_refs_for_oids(oids):
    if not oids:
        return {"ok": True, "n_refs": 0, "n_redacted": 0, "refs": []}
    oid_list = ", ".join(str(x) for x in sorted(oids))
    hr = simbad_tap(f"SELECT oidref, oidbibref FROM has_ref WHERE oidref IN ({oid_list})")
    if not hr.get("ok"):
        return hr
    if not hr["rows"]:
        return {"ok": True, "n_refs": 0, "n_redacted": 0, "refs": []}
    oidbibs = sorted({str(r["oidbibref"]) for r in hr["rows"] if r.get("oidbibref") is not None})
    # Chunk oidbibs if large
    all_refs = []
    for i in range(0, len(oidbibs), 200):
        chunk = oidbibs[i:i+200]
        rr = simbad_tap(
            f"SELECT oidbib, bibcode, title FROM ref WHERE oidbib IN ({','.join(chunk)}) ORDER BY bibcode DESC"
        )
        if not rr.get("ok"):
            return rr
        all_refs.extend(rr["rows"])
    clean = []
    redacted = 0
    for r in all_refs:
        title = r.get("title") or ""
        if PROTECTED_RE.search(title):
            redacted += 1
            continue
        clean.append(r)
    return {"ok": True, "n_refs": len(clean), "n_redacted": redacted, "refs": clean}


def audit_simbad_target(epic, tic, gaia, tm_name, ra, dec):
    out = {}
    tm_clean = tm_name if tm_name.startswith("2MASS ") else f"2MASS {tm_name}"
    id_terms = [f"EPIC {epic}"]
    if tic:
        id_terms.append(f"TIC {tic}")
    if gaia:
        id_terms.extend([f"Gaia DR3 {gaia}", f"Gaia DR2 {gaia}"])
    if tm_name:
        id_terms.append(tm_clean)
    in_clause = ", ".join(f"'{x}'" for x in id_terms)

    out["direct_id_lookup"] = simbad_tap(
        f"""
        SELECT b.oid, b.main_id, b.otype, b.otype_txt, b.ra, b.dec, b.pmra, b.pmdec,
               b.plx_value, b.sp_type, b.nbref, i.id AS matched_id
        FROM ident AS i
        JOIN basic AS b ON i.oidref = b.oid
        WHERE i.id IN ({in_clause})
        """
    )

    if ra is not None and dec is not None:
        out["cone_180arcsec"] = simbad_tap(
            f"""
            SELECT b.oid, b.main_id, b.otype, b.otype_txt, b.ra, b.dec, b.pmra, b.pmdec,
                   b.plx_value, b.sp_type, b.nbref,
                   DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {ra}, {dec})) * 3600.0 AS sep_arcsec
            FROM basic AS b
            WHERE 1 = CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {ra}, {dec}, 0.05))
            ORDER BY sep_arcsec ASC
            """
        )
    else:
        out["cone_180arcsec"] = {"ok": True, "n_rows": 0, "rows": []}

    target_oids = set()
    close_nb_oids = set()
    if out["direct_id_lookup"].get("ok"):
        for r in out["direct_id_lookup"]["rows"]:
            target_oids.add(r["oid"])
    if out["cone_180arcsec"].get("ok"):
        for r in out["cone_180arcsec"]["rows"]:
            sep = r.get("sep_arcsec")
            if sep is not None and sep <= 10.0:
                target_oids.add(r["oid"])
            elif sep is not None and sep <= 30.0:
                close_nb_oids.add(r["oid"])

    out["target_oids"] = sorted(target_oids)
    out["close_neighbor_oids_30arcsec"] = sorted(close_nb_oids)

    if target_oids:
        oid_list = ", ".join(str(x) for x in sorted(target_oids))
        out["target_idents"] = simbad_tap(
            f"SELECT oidref, id FROM ident WHERE oidref IN ({oid_list}) ORDER BY oidref, id"
        )
        out["target_hierarchy"] = simbad_tap(
            f"""
            SELECT h.parent, bp.main_id AS parent_id, bp.otype AS parent_otype,
                   h.child, bc.main_id AS child_id, bc.otype AS child_otype
            FROM h_link AS h
            JOIN basic AS bp ON h.parent = bp.oid
            JOIN basic AS bc ON h.child = bc.oid
            WHERE h.parent IN ({oid_list}) OR h.child IN ({oid_list})
            """
        )
        out["target_bibliography"] = fetch_refs_for_oids(target_oids)
    else:
        out["target_idents"] = {"ok": True, "n_rows": 0, "rows": []}
        out["target_hierarchy"] = {"ok": True, "n_rows": 0, "rows": []}
        out["target_bibliography"] = {"ok": True, "n_refs": 0, "n_redacted": 0, "refs": []}

    if close_nb_oids:
        nb_list = ", ".join(str(x) for x in sorted(close_nb_oids))
        out["close_neighbor_idents"] = simbad_tap(
            f"SELECT oidref, id FROM ident WHERE oidref IN ({nb_list}) ORDER BY oidref, id"
        )
        out["close_neighbor_bibliography"] = fetch_refs_for_oids(close_nb_oids)
    else:
        out["close_neighbor_idents"] = {"ok": True, "n_rows": 0, "rows": []}
        out["close_neighbor_bibliography"] = {"ok": True, "n_refs": 0, "n_redacted": 0, "refs": []}

    return out


def main():
    d0 = json.load(open("bibunused/data/00_targets_and_schemas.json"))
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "SIMBAD TAP static metadata only; C19 scrubbed; no ESA TAP/ExoFOP/MAST/arxiv/OpenAlex",
        "targets": {},
        "positive_controls": {},
    }

    for key, tinfo in d0["targets"].items():
        spec = tinfo["spec"]
        sr = tinfo["sample_static"]
        ra, dec = float(sr["ra"]), float(sr["dec"])
        print(f"=== [{key}] EPIC {spec['epic']} / TIC {spec['tic']} (C{spec['epic_campaign']}) ===", flush=True)
        sim = audit_simbad_target(spec["epic"], spec["tic"], spec["gaia"], sr["tm_name"], ra, dec)
        out["targets"][key] = sim

        dl = sim["direct_id_lookup"]
        if dl.get("ok") and dl["rows"]:
            r0 = dl["rows"][0]
            print(f"  SIMBAD DIRECT: main_id={r0['main_id']} otype={r0['otype']} ({r0['otype_txt']}) sp={r0['sp_type']} nbref={r0['nbref']}", flush=True)
        else:
            print(f"  SIMBAD DIRECT: NOT IN SIMBAD", flush=True)
        cone = sim["cone_180arcsec"]
        print(f"  SIMBAD 180\" cone: {cone.get('n_rows')} objects", flush=True)
        for nb in (cone.get("rows") or [])[:5]:
            print(f"    sep={nb.get('sep_arcsec'):.2f}\" main_id={nb.get('main_id')} otype={nb.get('otype')} ({nb.get('otype_txt')}) nbref={nb.get('nbref')}", flush=True)
        ti = sim["target_idents"]
        if ti.get("ok") and ti["rows"]:
            print(f"  SIMBAD idents ({ti['n_rows']}): {[r['id'] for r in ti['rows']]}", flush=True)
        th = sim["target_hierarchy"]
        if th.get("ok") and th["rows"]:
            print(f"  SIMBAD hierarchy: {th['rows']}", flush=True)
        tb = sim["target_bibliography"]
        if tb.get("ok") and tb.get("n_refs", 0) > 0:
            print(f"  SIMBAD bib: {tb['n_refs']} refs (redacted={tb.get('n_redacted', 0)})", flush=True)
            for b in tb["refs"][:15]:
                print(f"    {b['bibcode']} | {(b['title'] or '')[:100]}", flush=True)
        time.sleep(0.15)

    for pc in POSITIVE_CONTROLS:
        print(f"\n=== [CONTROL {pc['key']}] EPIC {pc['epic']} ({pc['label']}) ===", flush=True)
        sim = audit_simbad_target(pc["epic"], None, None, "", None, None)
        out["positive_controls"][pc["key"]] = {
            "spec": pc,
            "direct_id_lookup": sim["direct_id_lookup"],
            "target_hierarchy": sim["target_hierarchy"],
            "n_refs": sim["target_bibliography"].get("n_refs"),
            "sample_refs": sim["target_bibliography"].get("refs", [])[:3],
        }
        r0 = (sim["direct_id_lookup"].get("rows") or [{}])[0]
        print(f"  CTRL: main_id={r0.get('main_id')} otype={r0.get('otype')} ra={r0.get('ra')} dec={r0.get('dec')} n_refs={sim['target_bibliography'].get('n_refs')} hier={len(sim['target_hierarchy'].get('rows', []))}", flush=True)
        time.sleep(0.15)

    out_path = "bibunused/data/01_simbad_audit.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path} ({os.path.getsize(out_path)} bytes)", flush=True)


if __name__ == "__main__":
    main()
