#!/usr/bin/env python3
"""
Step 1: C16-blind ephemeris/harmonic arithmetic, SIMBAD TAP resolution
(aliases, hierarchies, neighbors, bibliography with C16 literature scrubbed),
and read-only reuse of local non-C16 bibliographic caches (./bib211, ./bib187, ./bib75, ./single588, ./refs).

Strict compliance:
- Single-threaded, no bytecode (run with PYTHONDONTWRITEBYTECODE=1 python3 -B).
- Strictly C16-blind: zero C16 epochs, C16 catalogs, C16 bibcodes, or C16 threads.
- Zero arxiv.org, MAST, ExoFOP requests; zero light curves/pixels/spectra/RV/epochs.
"""
import json
import os
import re
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bibk3/data", exist_ok=True)
os.makedirs("bibk3/reports", exist_ok=True)

BJD_OFFSET = 2454833.0
BTJD_OFFSET = 2457000.0

# C5 ~ BKJD 2306..2382; C18 ~ BKJD 3418..3470. (C16 window 3255..3355 strictly excluded!)
C5_WIN = (2304.0, 2384.0)
C18_WIN = (3416.0, 3473.0)

TARGETS = [
    {
        "key": "T1_211423671",
        "priority": "primary",
        "epic": "211423671",
        "tic": "337608147",
        "gaia": "602129783262924544",
        "twomass": "J08405682+1159436",
        "ra_approx": 130.23675,
        "dec_approx": 11.99544,
        "period_d": 35.58886,
        "t0_bkjd": 2346.61293,
        "dur_d": 0.05941,
        "notes": "",
    },
    {
        "key": "T2_211908826",
        "priority": "primary",
        "epic": "211908826",
        "tic": "175231884",
        "gaia": "659698219229186688",
        "twomass": "J08385694+1851293",
        "ra_approx": 129.73725,
        "dec_approx": 18.85814,
        "period_d": 49.26837,
        "t0_bkjd": 2331.63178,
        "dur_d": 0.06747,
        "notes": "",
    },
    {
        "key": "T3_211934092",
        "priority": "primary",
        "epic": "211934092",
        "tic": "184914188",
        "gaia": "661068932271565696",
        "twomass": "J08452663+1914127",
        "ra_approx": 131.36096,
        "dec_approx": 19.23686,
        "period_d": 35.50834,
        "t0_bkjd": 2342.49542,
        "dur_d": 0.12956,
        "notes": "suspicious 1.033-1.034 d modulation",
        "mod_period_range_d": [1.033, 1.034],
    },
    {
        "key": "T4_211642289",
        "priority": "optional_lower",
        "epic": "211642289",
        "tic": "21336595",
        "gaia": "657573550446835712",
        "twomass": "J08400489+1507452",
        "ra_approx": 130.02038,
        "dec_approx": 15.12922,
        "period_d": 27.17295,
        "t0_bkjd": 2346.81365,
        "dur_d": None,
        "notes": "P/2 suspect (13.586475 d)",
    },
]

# Strictly scrub any C16-only literature/bibcodes/threads
C16_BIBCODES = {
    "2018AJ....156...78Y",  # Yu+2018 K2 C16
}
C16_TEXT_RE = re.compile(
    r"\b(?:C16|Campaign\s*16|GO16\d{3}|C5\s*[-–]\s*C16|C16\s*[-–]\s*C18)\b",
    re.IGNORECASE,
)


def is_c16_ref(bibcode, title):
    if bibcode and bibcode.strip() in C16_BIBCODES:
        return True
    t = title or ""
    if C16_TEXT_RE.search(t) and not re.search(r"\bC5\b|\bC18\b|Campaign\s*5|Campaign\s*18", t, re.I):
        return True
    return False


def compute_ephemeris(t):
    p = t["period_d"]
    t0 = t["t0_bkjd"]

    def epochs_in_window(win):
        eps = []
        n_min = int((win[0] - t0) // p) - 1
        n_max = int((win[1] - t0) // p) + 2
        for n in range(n_min, n_max + 1):
            e = t0 + n * p
            if win[0] <= e <= win[1]:
                eps.append(round(e, 5))
        return eps

    c5_eps = epochs_in_window(C5_WIN)
    c18_eps = epochs_in_window(C18_WIN)
    all_eps = c5_eps + c18_eps

    aliases = {f"P/{k}": round(p / k, 6) for k in (1, 2, 3, 4, 5, 6)}
    aliases.update({f"{k}P": round(p * k, 6) for k in (2, 3)})

    # P/2 intermediate epochs in C5 and C18 only (NO C16!)
    ph = p / 2.0
    p_half_c5 = []
    for n in range(-10, 11):
        e = t0 + (n + 0.5) * p
        if C5_WIN[0] <= e <= C5_WIN[1]:
            p_half_c5.append(round(e, 5))
    p_half_c18 = []
    n_c18_mid = round((C18_WIN[0] - t0) / p)
    for n in range(n_c18_mid - 3, n_c18_mid + 6):
        e = t0 + (n + 0.5) * p
        if C18_WIN[0] <= e <= C18_WIN[1]:
            p_half_c18.append(round(e, 5))

    res = {
        "period_d": p,
        "t0_bkjd": t0,
        "dur_d": t["dur_d"],
        "dur_hr": round(t["dur_d"] * 24.0, 4) if t["dur_d"] else None,
        "c5_epochs_bkjd": c5_eps,
        "c18_epochs_bkjd": c18_eps,
        "c5_c18_epochs_bjd_tdb": [round(e + BJD_OFFSET, 5) for e in all_eps],
        "c5_c18_epochs_btjd": [round(e + BJD_OFFSET - BTJD_OFFSET, 5) for e in all_eps],
        "c5_c18_epochs_mjd": [round(e + BJD_OFFSET - 2400000.5, 5) for e in all_eps],
        "period_aliases_d": aliases,
        "p_half_c5_intermediate_bkjd": p_half_c5,
        "p_half_c18_intermediate_bkjd": p_half_c18,
        "note": "Strictly C5 & C18 epochs only; C16 projections omitted.",
    }
    if "mod_period_range_d" in t:
        m1, m2 = t["mod_period_range_d"]
        res["modulation_harmonics_d"] = {
            "P_mod": [m1, m2],
            "2x_P_mod": [round(2 * m1, 4), round(2 * m2, 4)],
            "0.5x_P_mod": [round(0.5 * m1, 4), round(0.5 * m2, 4)],
            "P_transit_over_P_mod": [round(p / m2, 4), round(p / m1, 4)],
        }
    return res


def fetch_json(url, data=None, timeout=30):
    low = url.lower()
    if any(b in low for b in ("arxiv.org", "mast.stsci.edu", "exofop.ipac.caltech.edu")):
        return {"ok": False, "error": f"BLOCKED by policy: {url}"}
    headers = {"User-Agent": "bibk3-priority-audit/1.0 (metadata-only; c16-blind)"}
    if data is not None:
        encoded = urllib.parse.urlencode(data).encode("utf-8")
        req = urllib.request.Request(url, data=encoded, headers=headers)
    else:
        req = urllib.request.Request(url, headers=headers)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            raw = resp.read().decode("utf-8", errors="replace")
            return {"ok": True, "status": resp.getcode(), "data": json.loads(raw)}
    except Exception as e:
        return {"ok": False, "error": str(e)}


def simbad_tap_query(adql):
    endpoints = [
        "https://simbad.harvard.edu/simbad/sim-tap/sync",
        "https://simbad.cds.unistra.fr/simbad/sim-tap/sync",
    ]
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


def audit_simbad_target(t):
    ra = t["ra_approx"]
    dec = t["dec_approx"]
    out = {}

    id_terms = [
        f"EPIC {t['epic']}",
        f"TIC {t['tic']}",
        f"Gaia DR3 {t['gaia']}",
        f"Gaia DR2 {t['gaia']}",
        f"2MASS {t['twomass']}",
    ]
    in_clause = ", ".join(f"'{x}'" for x in id_terms)
    q_direct = f"""
    SELECT b.oid, b.main_id, b.otype, b.otype_txt, b.ra, b.dec, b.pmra, b.pmdec,
           b.plx_value, b.sp_type, b.nbref, i.id AS matched_id
    FROM ident AS i
    JOIN basic AS b ON i.oidref = b.oid
    WHERE i.id IN ({in_clause})
    """
    out["direct_id_lookup"] = simbad_tap_query(q_direct)

    # Refine coordinates if SIMBAD found the target
    if out["direct_id_lookup"].get("ok") and out["direct_id_lookup"]["rows"]:
        r0 = out["direct_id_lookup"]["rows"][0]
        if r0.get("ra") is not None and r0.get("dec") is not None:
            ra = float(r0["ra"])
            dec = float(r0["dec"])
            out["simbad_ra_deg"] = ra
            out["simbad_dec_deg"] = dec

    # 180" cone search
    q_cone = f"""
    SELECT b.oid, b.main_id, b.otype, b.otype_txt, b.ra, b.dec, b.pmra, b.pmdec,
           b.plx_value, b.sp_type, b.nbref,
           DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {ra}, {dec})) * 3600.0 AS sep_arcsec
    FROM basic AS b
    WHERE 1 = CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {ra}, {dec}, 0.05))
    ORDER BY sep_arcsec ASC
    """
    out["cone_180arcsec"] = simbad_tap_query(q_cone)

    target_oids = set()
    neighbor_oids = set()
    if out["direct_id_lookup"].get("ok"):
        for r in out["direct_id_lookup"]["rows"]:
            target_oids.add(r["oid"])
    if out["cone_180arcsec"].get("ok"):
        for r in out["cone_180arcsec"]["rows"]:
            sep = r.get("sep_arcsec")
            if sep is not None and sep <= 10.0:
                target_oids.add(r["oid"])
            else:
                neighbor_oids.add(r["oid"])

    out["target_oids"] = sorted(target_oids)
    out["neighbor_oids"] = sorted(neighbor_oids)

    if target_oids:
        oid_list = ", ".join(str(x) for x in sorted(target_oids))
        out["target_idents"] = simbad_tap_query(
            f"SELECT oidref, id FROM ident WHERE oidref IN ({oid_list}) ORDER BY oidref, id"
        )
        out["target_hierarchy"] = simbad_tap_query(
            f"""
            SELECT h.parent, bp.main_id AS parent_id, bp.otype AS parent_otype,
                   h.child, bc.main_id AS child_id, bc.otype AS child_otype
            FROM h_link AS h
            JOIN basic AS bp ON h.parent = bp.oid
            JOIN basic AS bc ON h.child = bc.oid
            WHERE h.parent IN ({oid_list}) OR h.child IN ({oid_list})
            """
        )
        hier_oids = set(target_oids)
        if out["target_hierarchy"].get("ok"):
            for r in out["target_hierarchy"]["rows"]:
                # Never pull in an Open Cluster (OpC) or Association parent's thousands of refs!
                if r.get("parent_otype") not in ("OpC", "Cl*", "GlC", "As*", "G", "GrG", "St*"):
                    hier_oids.add(r["parent"])
                if r.get("child_otype") not in ("OpC", "Cl*", "GlC", "As*", "G", "GrG"):
                    hier_oids.add(r["child"])
        h_list = ", ".join(str(x) for x in sorted(hier_oids))
        if hier_oids - target_oids:
            out["hierarchy_idents"] = simbad_tap_query(
                f"SELECT oidref, id FROM ident WHERE oidref IN ({h_list}) ORDER BY oidref, id"
            )

        bib_res = simbad_tap_query(
            f"""
            SELECT hr.oidref, b.main_id, r.bibcode, r.title
            FROM has_ref AS hr
            JOIN basic AS b ON hr.oidref = b.oid
            JOIN ref AS r ON hr.oidbibref = r.oidbib
            WHERE hr.oidref IN ({h_list})
            ORDER BY r.bibcode DESC
            """
        )
        # Scrub any C16-only references before saving/returning
        if bib_res.get("ok"):
            clean_rows = [r for r in bib_res["rows"] if not is_c16_ref(r.get("bibcode"), r.get("title"))]
            bib_res["n_rows"] = len(clean_rows)
            bib_res["rows"] = clean_rows
        out["target_bibliography"] = bib_res

    if neighbor_oids:
        # Check identifiers and interesting otypes for neighbors within 60"
        near_nb = [
            r["oid"]
            for r in (out["cone_180arcsec"].get("rows", []) if out["cone_180arcsec"].get("ok") else [])
            if r["oid"] in neighbor_oids and (r.get("sep_arcsec") or 999) <= 90.0
        ]
        if near_nb:
            n_list = ", ".join(str(x) for x in sorted(set(near_nb)))
            out["near_neighbor_idents_90arcsec"] = simbad_tap_query(
                f"SELECT oidref, id FROM ident WHERE oidref IN ({n_list}) ORDER BY oidref, id"
            )
    return out


def scan_local_safe_caches():
    """Read-only C16-blind scan of local bibliographic caches for all 4 targets."""
    id_map = {}
    for t in TARGETS:
        id_map[t["key"]] = [
            t["epic"],
            t["tic"],
            t["gaia"],
            t["twomass"].lstrip("J"),
        ]
    all_pats = [(k, p) for k, pats in id_map.items() for p in pats]

    res = {
        "bib211_santoni_phantom": {},
        "bib211_ph_c5_html": {},
        "bib187_safe_data": {},
        "refs_files": {},
        "refs_zen": {},
    }

    # 1. bib211 cached Santoni & PHANTOM
    for fp in ("bib211/data/01_critical_leads.json", "bib211/data/06d_phantom_all70_and_santoni.json"):
        if os.path.exists(fp):
            txt = open(fp, errors="replace").read()
            hits = {f"{k}:{p}": txt.count(p) for k, p in all_pats if p in txt}
            res["bib211_santoni_phantom"][fp] = {"size_bytes": len(txt), "hits": hits}

    # 2. bib211 cached C5 Planet Hunters Talk page 1
    ph_c5 = "bib211/data/ph_DPH00019on_p1.html"
    if os.path.exists(ph_c5):
        txt = open(ph_c5, errors="replace").read()
        hits = {}
        for k, p in all_pats:
            if p in txt:
                snips = []
                for m in re.finditer(re.escape(p), txt):
                    s = max(0, m.start() - 180)
                    e = min(len(txt), m.end() + 220)
                    snips.append(re.sub(r"\s+", " ", txt[s:e]))
                hits[f"{k}:{p}"] = snips[:5]
        res["bib211_ph_c5_html"] = {"source": ph_c5, "size_bytes": len(txt), "hits": hits}

    # 3. bib187 cached C16-blind data (e.g. Santoni deep scan, K2-OjOS, PH C5/C18)
    for fn in (
        "bib187/data/04_santoni_zenodo_ph_zooniverse_bib.json",
        "bib187/data/06_k2ojos_simbad_bib_and_verify.json",
    ):
        if os.path.exists(fn):
            txt = open(fn, errors="replace").read()
            hits = {f"{k}:{p}": txt.count(p) for k, p in all_pats if p in txt}
            res["bib187_safe_data"][fn] = {"size_bytes": len(txt), "hits": hits}

    # 4. refs text/markdown trees
    safe_refs = [
        "refs/exo_tree.txt",
        "refs/sky_tree.txt",
        "refs/tess-archival-confirmations-2026.md",
        "refs/tess-novel-photometric-candidates-2026.md",
        "refs/tess-prior-candidate-statistical-validations-2026.md",
        "refs/tess-qlp-single-duo-transit-candidates-hendrik.md",
        "refs/tess-statistically-validated-novel-planets-2026.md",
    ]
    for rf in safe_refs:
        if os.path.exists(rf):
            txt = open(rf, errors="replace").read()
            hits = {f"{k}:{p}": txt.count(p) for k, p in all_pats if p in txt}
            res["refs_files"][rf] = hits

    # 5. refs/zen/*.json
    zen_dir = "refs/zen"
    if os.path.isdir(zen_dir):
        checked = 0
        hits = []
        for fn in sorted(os.listdir(zen_dir)):
            if not fn.endswith(".json") or "c16" in fn.lower():
                continue
            fp = os.path.join(zen_dir, fn)
            try:
                txt = open(fp, errors="replace").read()
                checked += 1
                for k, p in all_pats:
                    if p in txt:
                        hits.append({"file": fn, "target": k, "pattern": p})
            except Exception:
                pass
        res["refs_zen"] = {"files_checked": checked, "hits": hits}

    return res


def main():
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "C16-blind, metadata-only, no arxiv.org/MAST/ExoFOP, single-threaded",
        "targets": {},
        "local_safe_caches": scan_local_safe_caches(),
    }

    for t in TARGETS:
        print(f"=== [{t['key']}] EPIC {t['epic']} / TIC {t['tic']} ===", flush=True)
        ephem = compute_ephemeris(t)
        simbad = audit_simbad_target(t)
        out["targets"][t["key"]] = {
            "meta": t,
            "ephemeris": ephem,
            "simbad": simbad,
        }
        print(
            f"  C5 epochs: {ephem['c5_epochs_bkjd']} | C18 epochs: {ephem['c18_epochs_bkjd']} | P/2={ephem['period_aliases_d']['P/2']}",
            flush=True,
        )
        dl = simbad.get("direct_id_lookup", {})
        if dl.get("ok") and dl.get("rows"):
            r0 = dl["rows"][0]
            print(
                f"  SIMBAD main_id={r0['main_id']} otype={r0['otype']} ({r0['otype_txt']}) sp={r0['sp_type']} nbref={r0['nbref']} ra={r0['ra']} dec={r0['dec']}",
                flush=True,
            )
        else:
            print(f"  SIMBAD direct lookup: {dl}", flush=True)
        ti = simbad.get("target_idents", {})
        if ti.get("ok"):
            print(f"  SIMBAD idents ({ti['n_rows']}): {[r['id'] for r in ti['rows'][:20]]}", flush=True)
        th = simbad.get("target_hierarchy", {})
        if th.get("ok") and th.get("rows"):
            print(f"  SIMBAD hierarchy ({th['n_rows']}): {th['rows']}", flush=True)
        tb = simbad.get("target_bibliography", {})
        if tb.get("ok"):
            print(f"  SIMBAD bib ({tb['n_rows']} non-C16 refs):", flush=True)
            for b in tb["rows"][:15]:
                print(f"    {b['bibcode']} | {b['main_id']} | {(b['title'] or '')[:100]}", flush=True)
        cone = simbad.get("cone_180arcsec", {})
        if cone.get("ok"):
            nbs = [r for r in cone["rows"] if (r.get("sep_arcsec") or 999) > 10.0 and (r.get("sep_arcsec") or 999) <= 90.0]
            print(
                f"  SIMBAD neighbors 10..90\": {len(nbs)} -> {[(r['main_id'], r['otype'], round(r['sep_arcsec'],1)) for r in nbs[:8]]}",
                flush=True,
            )

    out_path = "bibk3/data/01_ident_ephem_simbad_local.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path}", flush=True)
    print("Local safe cache summary:", json.dumps(out["local_safe_caches"], indent=2)[:1500], flush=True)


if __name__ == "__main__":
    main()
