#!/usr/bin/env python3
"""
Step 1: Ephemeris/alias arithmetic, SIMBAD TAP resolution (aliases + bibliography),
and C16-blind reuse of local downloaded bibliographies (./bib211, ./bib75, ./refs).
Strict constraints: single-threaded, no bytecode, no arxiv.org, no C16 data/coverage/timings,
no flux/light curves/images/spectra/RV/Gaia epochs/ExoFOP attachments.
"""
import json
import math
import os
import re
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bib187/data", exist_ok=True)
os.makedirs("bib187/reports", exist_ok=True)

TARGET = {
    "epic": "211718187",
    "tic": "437043712",
    "gaia": "610656186698542336",
    "twomass": "J08565583+1609374",
    "ra_deg": 134.23266022,
    "dec_deg": 16.16033299,
    "outer_period_d": 43.87804916,
    "outer_epochs_bkjd": [2327.810792, 2371.688841, 3424.762021, 3468.640070],
    "outer_dur_hr": 2.13,
    "outer_depth_ppm": 1450.0,
    "inner_known_period_d": 5.51633,
    "ph_c5_unrelated_bkjd": 2336.28,
}

BJD_OFFSET = 2454833.0
BTJD_OFFSET = 2457000.0


def compute_ephemeris_and_aliases():
    p = TARGET["outer_period_d"]
    eps = TARGET["outer_epochs_bkjd"]
    bjd = [e + BJD_OFFSET for e in eps]
    btjd = [b - BTJD_OFFSET for b in bjd]
    mjd = [b - 2400000.5 for b in bjd]

    # Harmonics & aliases (strictly C5 & C18 only; NO C16 projections)
    aliases = {}
    for k in [1, 2, 3, 4, 5, 6, 8]:
        aliases[f"P/{k}"] = round(p / k, 8)
    for k in [2, 3]:
        aliases[f"{k}P"] = round(p * k, 8)

    # Check P/2 intermediate C5 and C18 epochs
    p_half = p / 2.0
    p_half_c5_mid = [round(eps[0] - p_half, 6), round(eps[0] + p_half, 6), round(eps[1] + p_half, 6)]
    p_half_c18_mid = [round(eps[2] - p_half, 6), round(eps[2] + p_half, 6), round(eps[3] + p_half, 6)]

    # Check separation from inner known 5.51633 d and PH C5 2336.28
    p_in = TARGET["inner_known_period_d"]
    ratio_outer_inner = p / p_in
    ph_bkjd = TARGET["ph_c5_unrelated_bkjd"]
    ph_dt_from_e0 = ph_bkjd - eps[0]
    ph_phase_p = (ph_dt_from_e0 / p) % 1.0
    ph_phase_p2 = (ph_dt_from_e0 / p_half) % 1.0

    # Check delta-t between C5 and C18
    dt_c5 = eps[1] - eps[0]
    dt_c18 = eps[3] - eps[2]
    dt_c5_c18 = eps[2] - eps[0]

    return {
        "outer_period_d": p,
        "epochs_bkjd_c5_c18": eps,
        "epochs_bjd_tdb_c5_c18": [round(x, 6) for x in bjd],
        "epochs_btjd_c5_c18": [round(x, 6) for x in btjd],
        "epochs_mjd_c5_c18": [round(x, 6) for x in mjd],
        "dt_c5_d": round(dt_c5, 6),
        "dt_c18_d": round(dt_c18, 6),
        "dt_c5_to_c18_d": round(dt_c5_c18, 6),
        "cycles_c5_to_c18": round(dt_c5_c18 / p, 8),
        "period_aliases_d": aliases,
        "p_half_c5_intermediate_bkjd": p_half_c5_mid,
        "p_half_c18_intermediate_bkjd": p_half_c18_mid,
        "ratio_outer_to_inner_5p51633": round(ratio_outer_inner, 6),
        "8x_inner_minus_outer_d": round(8.0 * p_in - p, 6),
        "ph_c5_2336p28_vs_e0_dt_d": round(ph_dt_from_e0, 6),
        "ph_c5_2336p28_phase_P": round(ph_phase_p, 6),
        "ph_c5_2336p28_phase_P_half": round(ph_phase_p2, 6),
        "note": "C16 projections intentionally omitted to enforce strict C16 blindness.",
    }


def fetch_json(url, data=None, timeout=30, headers=None):
    req_headers = {"User-Agent": "bib187-novelty-audit/1.0 (metadata-only)"}
    if headers:
        req_headers.update(headers)
    if data is not None:
        encoded = urllib.parse.urlencode(data).encode("utf-8")
        req = urllib.request.Request(url, data=encoded, headers=req_headers)
    else:
        req = urllib.request.Request(url, headers=req_headers)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            status = resp.getcode()
            raw = resp.read().decode("utf-8", errors="replace")
            return {"ok": True, "status": status, "data": json.loads(raw)}
    except Exception as e:
        return {"ok": False, "error": str(e)}


def simbad_tap_query(adql):
    # Try CDS primary and CfA mirror
    endpoints = [
        "https://simbad.cds.unistra.fr/simbad/sim-tap/sync",
        "https://simbad.harvard.edu/simbad/sim-tap/sync",
    ]
    for ep in endpoints:
        res = fetch_json(ep, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql}, timeout=35)
        if res.get("ok"):
            return {"endpoint": ep, "status": res["status"], "result": res["data"]}
    return {"error": "All SIMBAD TAP endpoints failed", "last": res}


def audit_simbad():
    ra = TARGET["ra_deg"]
    dec = TARGET["dec_deg"]
    out = {}

    # 1. Direct ID lookup via ident
    id_terms = [
        "EPIC 211718187",
        "TIC 437043712",
        "Gaia DR3 610656186698542336",
        "Gaia DR2 610656186698542336",
        "2MASS J08565583+1609374",
    ]
    in_clause = ", ".join(f"'{t}'" for t in id_terms)
    q_direct = f"""
    SELECT b.oid, b.main_id, b.otype, b.otype_txt, b.ra, b.dec, b.pmra, b.pmdec, b.plx_value, b.sp_type, b.nbref, i.id AS matched_id
    FROM ident AS i
    JOIN basic AS b ON i.oidref = b.oid
    WHERE i.id IN ({in_clause})
    """
    out["direct_id_lookup"] = simbad_tap_query(q_direct)

    # 2. Cone search within 180 arcsec (0.05 deg)
    q_cone = f"""
    SELECT b.oid, b.main_id, b.otype, b.otype_txt, b.ra, b.dec, b.pmra, b.pmdec, b.plx_value, b.sp_type, b.nbref,
           DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {ra}, {dec})) * 3600.0 AS sep_arcsec
    FROM basic AS b
    WHERE 1 = CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {ra}, {dec}, 0.05))
    ORDER BY sep_arcsec ASC
    """
    out["cone_180arcsec"] = simbad_tap_query(q_cone)

    # Extract target OIDs (anything within 15 arcsec or matched directly)
    target_oids = set()
    neighbor_oids = set()
    if "result" in out["direct_id_lookup"]:
        for row in out["direct_id_lookup"]["result"].get("data", []):
            target_oids.add(row[0])
    if "result" in out["cone_180arcsec"]:
        for row in out["cone_180arcsec"]["result"].get("data", []):
            oid = row[0]
            sep = row[-1]
            if sep is not None and sep <= 15.0:
                target_oids.add(oid)
            else:
                neighbor_oids.add(oid)

    all_oids = sorted(target_oids | neighbor_oids)
    out["target_oids"] = sorted(target_oids)
    out["neighbor_oids"] = sorted(neighbor_oids)

    if target_oids:
        oid_list = ", ".join(str(x) for x in sorted(target_oids))
        # All identifiers for target (including any planets like K2-xxx b!)
        q_idents = f"SELECT oidref, id FROM ident WHERE oidref IN ({oid_list}) ORDER BY oidref, id"
        out["target_idents"] = simbad_tap_query(q_idents)

        # Also check child/parent hierarchies (h_link) for planets or binary components!
        q_hlink = f"""
        SELECT h.parent, bp.main_id AS parent_id, bp.otype AS parent_otype,
               h.child, bc.main_id AS child_id, bc.otype AS child_otype
        FROM h_link AS h
        JOIN basic AS bp ON h.parent = bp.oid
        JOIN basic AS bc ON h.child = bc.oid
        WHERE h.parent IN ({oid_list}) OR h.child IN ({oid_list})
        """
        out["target_hierarchy"] = simbad_tap_query(q_hlink)

        # Gather hierarchy OIDs too for idents & bibliography
        hier_oids = set(target_oids)
        if "result" in out["target_hierarchy"]:
            for row in out["target_hierarchy"]["result"].get("data", []):
                hier_oids.add(row[0])
                hier_oids.add(row[3])
        h_oid_list = ", ".join(str(x) for x in sorted(hier_oids))

        if hier_oids - target_oids:
            q_hidents = f"SELECT oidref, id FROM ident WHERE oidref IN ({h_oid_list}) ORDER BY oidref, id"
            out["hierarchy_all_idents"] = simbad_tap_query(q_hidents)

        # Full SIMBAD bibliography for target + any linked planet/component
        q_bib = f"""
        SELECT hr.oidref, b.main_id, r.bibcode, r.year, r.journal, r.title, r.doi
        FROM has_ref AS hr
        JOIN basic AS b ON hr.oidref = b.oid
        JOIN ref AS r ON hr.oidbibref = r.oidbib
        WHERE hr.oidref IN ({h_oid_list})
        ORDER BY r.year DESC, r.bibcode
        """
        out["target_bibliography"] = simbad_tap_query(q_bib)

    if neighbor_oids:
        n_list = ", ".join(str(x) for x in sorted(neighbor_oids))
        q_nidents = f"SELECT oidref, id FROM ident WHERE oidref IN ({n_list}) ORDER BY oidref, id"
        out["neighbor_idents"] = simbad_tap_query(q_nidents)

    return out


def scan_local_safe_caches():
    """
    Strictly C16-blind scan of already-downloaded bibliographic caches in
    ./bib211, ./bib75, ./refs (text/json/html metadata ONLY; skips any C16 files
    like DPH0001ici / C16 threads, skips flux/lc/spectra/images).
    """
    patterns = [
        "211718187",
        "437043712",
        "610656186698542336",
        "08565583+1609374",
        "08565583",
        "2327.81",
        "2371.69",
        "3424.76",
        "3468.64",
        "43.878",
        "43.88",
        "2336.28",
        "5.51633",
        "5.516",
    ]
    results = {
        "santoni_cached_bib211": {},
        "phantom_cached_bib211": {},
        "ph_c5_cached_bib211": {},
        "refs_trees_and_md_hits": {},
        "refs_zen_hits": {},
    }

    # 1. Inspect Santoni 25024946 & all Santoni records cached in bib211 (redact any C16 strings if present)
    p_crit = "bib211/data/01_critical_leads.json"
    if os.path.exists(p_crit):
        d = json.load(open(p_crit))
        sant = d.get("santoni_25024946", {})
        s_str = json.dumps(sant)
        hits = {pat: s_str.count(pat) for pat in patterns if pat in s_str}
        results["santoni_cached_bib211"] = {
            "source": p_crit,
            "keys": list(sant.keys()) if isinstance(sant, dict) else type(sant).__name__,
            "pattern_hits": hits,
        }

    p_ps = "bib211/data/06d_phantom_all70_and_santoni.json"
    if os.path.exists(p_ps):
        d = json.load(open(p_ps))
        d_str = json.dumps(d)
        hits = {pat: d_str.count(pat) for pat in patterns if pat in d_str}
        results["phantom_cached_bib211"] = {
            "source": p_ps,
            "phantom_total_audited": d.get("phantom_total_audited"),
            "santoni_records_count": len(d.get("santoni_records", [])) if isinstance(d.get("santoni_records"), list) else len(d.get("santoni_records", {})),
            "pattern_hits": hits,
            "santoni_record_titles": [
                {"id": r.get("id"), "doi": r.get("doi"), "title": r.get("title"), "created": r.get("created")}
                for r in (d.get("santoni_records", []) if isinstance(d.get("santoni_records"), list) else [])
                if isinstance(r, dict)
            ],
        }

    # 2. Check bib211/data/ph_DPH00019on_p1.html (C5 K2 Finds - safe, C5 only!)
    p_ph = "bib211/data/ph_DPH00019on_p1.html"
    if os.path.exists(p_ph):
        txt = open(p_ph, errors="replace").read()
        hits = {}
        for pat in ["211718187", "2327.81", "2371.69", "2336.28", "43.88", "43.878", "5.516"]:
            matches = []
            for m in re.finditer(re.escape(pat), txt):
                s = max(0, m.start() - 200)
                e = min(len(txt), m.end() + 250)
                snippet = re.sub(r"\s+", " ", txt[s:e])
                matches.append(snippet)
            if matches:
                hits[pat] = matches[:10]
        results["ph_c5_cached_bib211"] = {"source": p_ph, "size_bytes": len(txt), "hits": hits}

    # 3. Check refs/exo_tree.txt, refs/sky_tree.txt, refs/tess-*.md
    safe_ref_files = [
        "refs/exo_tree.txt",
        "refs/sky_tree.txt",
        "refs/tess-archival-confirmations-2026.md",
        "refs/tess-novel-photometric-candidates-2026.md",
        "refs/tess-prior-candidate-statistical-validations-2026.md",
        "refs/tess-qlp-single-duo-transit-candidates-hendrik.md",
        "refs/tess-statistically-validated-novel-planets-2026.md",
    ]
    id_pats = ["211718187", "437043712", "610656186698542336", "08565583+1609374"]
    for rf in safe_ref_files:
        if os.path.exists(rf):
            txt = open(rf, errors="replace").read()
            found = {p: txt.count(p) for p in id_pats if p in txt}
            results["refs_trees_and_md_hits"][rf] = found

    # 4. Check refs/zen/*.json for target IDs (static Zenodo API JSON caches)
    zen_dir = "refs/zen"
    if os.path.isdir(zen_dir):
        checked = 0
        zen_hits = []
        for fn in sorted(os.listdir(zen_dir)):
            if not fn.endswith(".json"):
                continue
            fp = os.path.join(zen_dir, fn)
            try:
                txt = open(fp, errors="replace").read()
                checked += 1
                for p in id_pats:
                    if p in txt:
                        zen_hits.append({"file": fn, "pattern": p})
            except Exception:
                pass
        results["refs_zen_hits"] = {"files_checked": checked, "hits": zen_hits}

    return results


def main():
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target": TARGET,
        "ephemeris_and_aliases": compute_ephemeris_and_aliases(),
        "simbad": audit_simbad(),
        "local_safe_caches": scan_local_safe_caches(),
    }
    out_path = "bib187/data/01_ident_simbad_and_local_reuse.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path}")

    # Compact console summary
    sb = out["simbad"]
    print("Target OIDs:", sb.get("target_oids"))
    if "target_idents" in sb and "result" in sb["target_idents"]:
        print("Target idents:", [r[1] for r in sb["target_idents"]["result"].get("data", [])])
    if "target_hierarchy" in sb and "result" in sb["target_hierarchy"]:
        print("Target hierarchy:", sb["target_hierarchy"]["result"].get("data", []))
    if "hierarchy_all_idents" in sb and "result" in sb["hierarchy_all_idents"]:
        print("Hierarchy idents:", sb["hierarchy_all_idents"]["result"].get("data", []))
    if "target_bibliography" in sb and "result" in sb["target_bibliography"]:
        bibs = sb["target_bibliography"]["result"].get("data", [])
        print(f"SIMBAD bibliography count: {len(bibs)}")
        for b in bibs[:25]:
            print("  BIB:", b[1], b[2], b[3], "|", (b[5] or "")[:110])
    print("Local caches hits:", json.dumps(out["local_safe_caches"], indent=2)[:2000])


if __name__ == "__main__":
    main()
