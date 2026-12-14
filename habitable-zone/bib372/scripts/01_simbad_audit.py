#!/usr/bin/env python3
"""
Step 1: SIMBAD TAP audit (CDS Strasbourg & Harvard CfA mirrors) for:
- Target EPIC 211407372 (direct cross-IDs, 180" cone, full ident aliases, h_link, bibliography)
- Close neighbors <=60" (idents + bibliography)
- Planet Hunters DPH00019on comparison star EPIC 211732823 (static position, separation, otype, aliases)
- Known C5 positive control K2-95 (EPIC 211916756)
- Galactic coordinates (l, b) & tangential kinematics (strictly NO RV!)

Strict compliance:
- Works exclusively under ./bib372; strictly relative paths; single worker; python3 -B
- Blind to ALL later K2 campaigns (esp. C18) and ALL TESS data/exposures/predictions/calendars
- ZERO arxiv.org, OpenAlex, ESA TAP, NASA Exoplanet Archive, ExoFOP, MAST
- ZERO fluxes, images, spectra, cadence measurements, individual or cataloged RVs, event series
"""
import json
import math
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bib372/data", exist_ok=True)

BLOCKED_HOSTS = (
    "arxiv.org",
    "openalex.org",
    "gea.esac.esa.int",
    "exoplanetarchive.ipac.caltech.edu",
    "exofop.ipac.caltech.edu",
    "mast.stsci.edu",
    "archive.stsci.edu",
)

LATER_OR_TESS_RE = re.compile(
    r"\b(?:C18|Campaign\s*18|GO18\d{3}|C16|Campaign\s*16|GO16\d{3}|TESS|TOI[-\s]*\d+|Sector\s*\d+)\b",
    re.IGNORECASE,
)

SIMBAD_ENDPOINTS = (
    ("CDS_Strasbourg", "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"),
    ("CfA_Harvard", "https://simbad.harvard.edu/simbad/sim-tap/sync"),
)


def fetch_json(url, data=None, timeout=30):
    low = url.lower()
    if any(b in low for b in BLOCKED_HOSTS):
        return {"ok": False, "error": f"BLOCKED: {url}"}
    headers = {"User-Agent": "bib372-audit/1.0 (static-metadata-only; C5-only; no-TESS)"}
    if data is not None:
        req = urllib.request.Request(
            url, data=urllib.parse.urlencode(data).encode("utf-8"), headers=headers
        )
    else:
        req = urllib.request.Request(url, headers=headers)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            raw = resp.read(2_500_000).decode("utf-8", errors="replace")
            return {"ok": True, "status": resp.getcode(), "data": json.loads(raw)}
    except urllib.error.HTTPError as e:
        return {"ok": False, "status": e.code, "error": f"HTTP {e.code}: {e.reason}"}
    except Exception as e:
        return {"ok": False, "status": 0, "error": str(e)}


def simbad_tap(adql, preferred_endpoints=None):
    eps = preferred_endpoints or SIMBAD_ENDPOINTS
    last = None
    for name, ep in eps:
        res = fetch_json(
            ep,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql},
            timeout=35,
        )
        if res.get("ok"):
            d = res["data"]
            cols = [c["name"] for c in d.get("metadata", [])]
            rows = [dict(zip(cols, r)) for r in d.get("data", [])]
            return {"ok": True, "mirror": name, "endpoint": ep, "n_rows": len(rows), "rows": rows}
        last = {"ok": False, "mirror": name, "endpoint": ep, "error": res.get("error")}
    return last or {"ok": False, "error": "SIMBAD TAP failed"}


def probe_simbad_mirrors():
    """Verify both SIMBAD mirrors live with known C5 positive control K2-95 (EPIC 211916756)."""
    adql = """
    SELECT b.oid, b.main_id, b.otype, b.otype_txt, b.ra, b.dec, b.nbref, i.id AS matched_id
    FROM ident AS i JOIN basic AS b ON i.oidref = b.oid
    WHERE i.id = 'EPIC 211916756'
    """
    out = {}
    for name, ep in SIMBAD_ENDPOINTS:
        t0 = time.time()
        r = simbad_tap(adql, preferred_endpoints=((name, ep),))
        dt = round(time.time() - t0, 2)
        recovered = bool(r.get("ok") and r.get("n_rows", 0) > 0)
        out[name] = {
            "endpoint": ep,
            "ok": r.get("ok", False),
            "elapsed_s": dt,
            "k2_95_recovered": recovered,
            "row0": (r.get("rows") or [None])[0],
            "error": r.get("error"),
        }
        print(f"  SIMBAD {name}: ok={r.get('ok')} k2_95={recovered} dt={dt}s err={r.get('error')}", flush=True)
    return out


def fetch_refs(oids):
    if not oids:
        return {"ok": True, "n_refs": 0, "n_redacted": 0, "refs": []}
    oid_list = ", ".join(str(x) for x in sorted(oids))
    hr = simbad_tap(f"SELECT oidref, oidbibref FROM has_ref WHERE oidref IN ({oid_list})")
    if not hr.get("ok"):
        return hr
    if not hr["rows"]:
        return {"ok": True, "n_refs": 0, "n_redacted": 0, "refs": []}
    oidbibs = sorted({str(r["oidbibref"]) for r in hr["rows"] if r.get("oidbibref") is not None})
    all_refs = []
    for i in range(0, len(oidbibs), 200):
        chunk = oidbibs[i:i + 200]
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
        if LATER_OR_TESS_RE.search(title):
            redacted += 1
            continue
        clean.append(r)
    return {"ok": True, "n_refs": len(clean), "n_redacted": redacted, "refs": clean}


def icrs_to_galactic(ra_deg, dec_deg, pmra_masyr=None, pmdec_masyr=None):
    """Standard ICRS -> Galactic (IAU 1958 / Hipparcos transformation, static astrometry only)."""
    ra = math.radians(ra_deg)
    dec = math.radians(dec_deg)
    # North Galactic Pole (J2000): alpha_G = 192.85948 deg, delta_G = +27.12825 deg, l_NCP = 122.93192 deg
    aG = math.radians(192.8594812065348)
    dG = math.radians(27.12825118085622)
    lNCP = math.radians(122.9319185680026)

    sin_b = math.sin(dG) * math.sin(dec) + math.cos(dG) * math.cos(dec) * math.cos(ra - aG)
    b = math.asin(max(-1.0, min(1.0, sin_b)))
    y = math.cos(dec) * math.sin(ra - aG)
    x = math.sin(dec) * math.cos(dG) - math.cos(dec) * math.sin(dG) * math.cos(ra - aG)
    l = (lNCP - math.atan2(y, x)) % (2.0 * math.pi)
    res = {"l_deg": round(math.degrees(l), 5), "b_deg": round(math.degrees(b), 5)}
    if pmra_masyr is not None and pmdec_masyr is not None:
        # Position angle phi from equatorial North to Galactic North
        c1 = math.sin(dG) * math.cos(dec) - math.cos(dG) * math.sin(dec) * math.cos(ra - aG)
        c2 = math.cos(dG) * math.sin(ra - aG)
        norm = math.hypot(c1, c2)
        c1 /= norm
        c2 /= norm
        pml = c1 * pmra_masyr + c2 * pmdec_masyr
        pmb = -c2 * pmra_masyr + c1 * pmdec_masyr
        res["pml_cosb_mas_yr"] = round(pml, 3)
        res["pmb_mas_yr"] = round(pmb, 3)
    return res


def angular_sep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    cos_s = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)
    return math.degrees(math.acos(max(-1.0, min(1.0, cos_s)))) * 3600.0


def audit_target(ra, dec):
    out = {}
    id_terms = [
        "EPIC 211407372",
        "TIC 366399453",
        "Gaia DR3 649234098348072448",
        "Gaia DR2 649234098348072448",
        "2MASS J08243911+1145137",
        "UCAC4 509-045751",
    ]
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

    target_oids = set()
    nb_oids_60 = set()
    if out["direct_id_lookup"].get("ok"):
        for r in out["direct_id_lookup"]["rows"]:
            target_oids.add(r["oid"])
    if out["cone_180arcsec"].get("ok"):
        for r in out["cone_180arcsec"]["rows"]:
            sep = r.get("sep_arcsec")
            if sep is not None and sep <= 10.0:
                target_oids.add(r["oid"])
            elif sep is not None and sep <= 60.0:
                nb_oids_60.add(r["oid"])

    out["target_oids"] = sorted(target_oids)
    out["neighbor_oids_60arcsec"] = sorted(nb_oids_60)

    if target_oids:
        ol = ", ".join(str(x) for x in sorted(target_oids))
        out["target_idents"] = simbad_tap(f"SELECT oidref, id FROM ident WHERE oidref IN ({ol}) ORDER BY oidref, id")
        out["target_hierarchy"] = simbad_tap(
            f"""
            SELECT h.parent, bp.main_id AS parent_id, bp.otype AS parent_otype,
                   h.child, bc.main_id AS child_id, bc.otype AS child_otype
            FROM h_link AS h
            JOIN basic AS bp ON h.parent = bp.oid
            JOIN basic AS bc ON h.child = bc.oid
            WHERE h.parent IN ({ol}) OR h.child IN ({ol})
            """
        )
        out["target_bibliography"] = fetch_refs(target_oids)
    else:
        out["target_idents"] = {"ok": True, "n_rows": 0, "rows": []}
        out["target_hierarchy"] = {"ok": True, "n_rows": 0, "rows": []}
        out["target_bibliography"] = {"ok": True, "n_refs": 0, "n_redacted": 0, "refs": []}

    if nb_oids_60:
        nl = ", ".join(str(x) for x in sorted(nb_oids_60))
        out["neighbor_idents_60arcsec"] = simbad_tap(f"SELECT oidref, id FROM ident WHERE oidref IN ({nl}) ORDER BY oidref, id")
        out["neighbor_bibliography_60arcsec"] = fetch_refs(nb_oids_60)
    else:
        out["neighbor_idents_60arcsec"] = {"ok": True, "n_rows": 0, "rows": []}
        out["neighbor_bibliography_60arcsec"] = {"ok": True, "n_refs": 0, "n_redacted": 0, "refs": []}

    return out


def audit_comparison_epic_211732823(ra_target, dec_target):
    """Static metadata lookup ONLY for PH DPH00019on comparison star EPIC 211732823 (no RV/LC/epochs)."""
    r = simbad_tap(
        """
        SELECT b.oid, b.main_id, b.otype, b.otype_txt, b.ra, b.dec, b.pmra, b.pmdec,
               b.plx_value, b.sp_type, b.nbref, i.id AS matched_id
        FROM ident AS i JOIN basic AS b ON i.oidref = b.oid
        WHERE i.id = 'EPIC 211732823'
        """
    )
    out = {"direct_id_lookup": r}
    if r.get("ok") and r["rows"]:
        row0 = r["rows"][0]
        oid = row0["oid"]
        if row0.get("ra") is not None and row0.get("dec") is not None:
            sep_arcsec = angular_sep_arcsec(ra_target, dec_target, float(row0["ra"]), float(row0["dec"]))
            out["sep_from_target_arcsec"] = round(sep_arcsec, 2)
            out["sep_from_target_deg"] = round(sep_arcsec / 3600.0, 4)
        out["idents"] = simbad_tap(f"SELECT oidref, id FROM ident WHERE oidref = {oid} ORDER BY id")
        out["bibliography"] = fetch_refs({oid})
    return out


def main():
    d0 = json.load(open("bib372/data/00_target_and_schemas.json"))
    sr = d0["target"]["static_row"]
    ra16, dec16 = float(sr["ra16"]), float(sr["dec16"])
    pmra, pmdec = float(sr["pmra"]), float(sr["pmdec"])

    print("=== Step 1: SIMBAD TAP Mirror Probe, Target, Neighbors & Comparison Star ===", flush=True)
    mirrors = probe_simbad_mirrors()

    # Positive control K2-95 refs & hierarchy
    ctrl_oid = None
    for m in mirrors.values():
        if m.get("row0"):
            ctrl_oid = m["row0"]["oid"]
            break
    ctrl_refs = fetch_refs({ctrl_oid}) if ctrl_oid else {"ok": False, "n_refs": 0}
    print(f"  Positive control K2-95 (EPIC 211916756): oid={ctrl_oid}, clean_refs={ctrl_refs.get('n_refs')} (redacted={ctrl_refs.get('n_redacted')})", flush=True)

    print("\n--- Target EPIC 211407372 SIMBAD audit ---", flush=True)
    sim = audit_target(ra16, dec16)
    dl = sim["direct_id_lookup"]
    if dl.get("ok") and dl["rows"]:
        r0 = dl["rows"][0]
        print(f"  DIRECT HIT: main_id={r0['main_id']} otype={r0['otype']} ({r0['otype_txt']}) sp={r0['sp_type']} nbref={r0['nbref']}", flush=True)
    else:
        print(f"  DIRECT: NOT IN SIMBAD (rows={dl.get('n_rows')})", flush=True)
    cone = sim["cone_180arcsec"]
    print(f"  180\" cone: {cone.get('n_rows')} object(s)", flush=True)
    for nb in (cone.get("rows") or [])[:10]:
        print(f"    sep={nb.get('sep_arcsec'):.2f}\" main_id={nb.get('main_id')} otype={nb.get('otype')} ({nb.get('otype_txt')}) nbref={nb.get('nbref')}", flush=True)
    print(f"  Target idents ({sim['target_idents'].get('n_rows', 0)}): {[r['id'] for r in sim['target_idents'].get('rows', [])]}", flush=True)
    print(f"  Target hierarchy: {sim['target_hierarchy'].get('rows', [])}", flush=True)
    tb = sim["target_bibliography"]
    print(f"  Target refs: {tb.get('n_refs', 0)} (redacted={tb.get('n_redacted', 0)})", flush=True)
    for b in tb.get("refs", [])[:15]:
        print(f"    {b['bibcode']} | {(b.get('title') or '')[:100]}", flush=True)

    print("\n--- Comparison star EPIC 211732823 (from PH DPH00019on ~2365.2 BKJD) ---", flush=True)
    comp = audit_comparison_epic_211732823(ra16, dec16)
    print(f"  EPIC 211732823 SIMBAD: n_rows={comp['direct_id_lookup'].get('n_rows')} sep_deg={comp.get('sep_from_target_deg')}", flush=True)
    if comp["direct_id_lookup"].get("rows"):
        print(f"    row0={comp['direct_id_lookup']['rows'][0]}", flush=True)

    gal = icrs_to_galactic(ra16, dec16, pmra, pmdec)
    # Distance to Praesepe (M44: 130.10, +19.67) and M67 (132.825, +11.80)
    gal["sep_to_M44_Praesepe_deg"] = round(angular_sep_arcsec(ra16, dec16, 130.10, 19.67) / 3600.0, 3)
    gal["sep_to_M67_deg"] = round(angular_sep_arcsec(ra16, dec16, 132.825, 11.80) / 3600.0, 3)
    print(f"\n--- Galactic & Kinematic Context (no RV) ---\n  {gal}", flush=True)

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "SIMBAD TAP static metadata only; C18/C16/TESS scrubbed; zero RV/LC/epochs/prohibited hosts",
        "simbad_mirrors": mirrors,
        "positive_control_k2_95": {"oid": ctrl_oid, "n_refs_clean": ctrl_refs.get("n_refs"), "n_refs_redacted": ctrl_refs.get("n_redacted")},
        "target_epic_211407372": sim,
        "galactic_kinematics_no_rv": gal,
        "comparison_epic_211732823": comp,
    }
    out_path = "bib372/data/01_simbad_audit.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path} ({os.path.getsize(out_path)} bytes)", flush=True)


if __name__ == "__main__":
    main()
