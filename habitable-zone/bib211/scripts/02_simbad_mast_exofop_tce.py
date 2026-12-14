#!/usr/bin/env python3
"""02_simbad_mast_exofop_tce.py
1. SIMBAD TAP (CfA): 180" cone + direct IDs for target & neighbors + all identifiers & bibcodes
2. MAST CAOM metadata (30" cone) -> K2 GO proposals (C5, C16, C18), HLSP inventory, TESS sectors observed (NO flux/data downloads!)
3. MAST EPIC (VizieR IV/34/epic) & TIC (MAST TIC cone + VizieR IV/39/tic82) within 120" -> identify all nearby EPIC/TIC stars
4. MAST TESS SPOC TCE catalogs (dvr-tcestats.csv) for ALL TESS sectors covering TIC 175264879 (plus multi-sector runs)
5. ExoFOP-TESS full TOI & CTOI CSV scans (exact target + all neighbors + 300" cone) + ExoFOP JSON metadata for bright/close neighbors

STRICT POLICY: Strictly metadata and catalog tables ONLY. Zero flux, light curve, pixel, image, or RV downloads.
"""
import csv
import io
import json
import math
import re
import ssl
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

RA_2017 = 130.14671082072243
DEC_2017 = 18.796492301973693
RA_J2000 = 130.14646388708
DEC_J2000 = 18.79694060201
EPIC_ID = "211904757"
TIC_ID = "175264879"
GAIA_ID = "660995883467817472"

OUT_DIR = Path("./bib211/data")
OUT_DIR.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "k2-biblio-audit/1.0 (metadata-only bibliographic check)"}
CTX = ssl.create_default_context()

def ang_sep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, [ra1, dec1, ra2, dec2])
    c = max(-1.0, min(1.0, math.sin(d1)*math.sin(d2) + math.cos(d1)*math.cos(d2)*math.cos(r1-r2)))
    return math.degrees(math.acos(c)) * 3600.0

def http_get(url, timeout=45):
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
        return r.read().decode("utf-8", errors="replace")

def tap_query(endpoint, adql, timeout=45):
    payload = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql}).encode()
    req = urllib.request.Request(endpoint, data=payload, headers={**HEADERS, "Content-Type": "application/x-www-form-urlencoded"})
    try:
        with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
            d = json.loads(r.read().decode("utf-8", errors="replace"))
    except urllib.error.HTTPError as e:
        body = e.read().decode("utf-8", errors="replace")[:300]
        raise RuntimeError(f"HTTP {e.code} on {endpoint}: {body}") from e
    cols = [c["name"] for c in d.get("metadata", [])]
    return [dict(zip(cols, row)) for row in d.get("data", [])]

def mast_invoke(service, params, timeout=45):
    payload = urllib.parse.urlencode({
        "request": json.dumps({"service": service, "params": params, "format": "json", "pagesize": 1000, "page": 1, "removenullcolumns": True})
    }).encode()
    req = urllib.request.Request("https://mast.stsci.edu/api/v0/invoke", data=payload, headers={**HEADERS, "Content-Type": "application/x-www-form-urlencoded"})
    with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
        return json.loads(r.read().decode("utf-8", errors="replace"))

def audit_simbad():
    print("[1/5] Querying SIMBAD TAP (180\" cone + direct IDs)...")
    ep = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
    objs = tap_query(ep, f"""
        SELECT b.oid, b.main_id, b.otype, b.otype_txt, b.ra, b.dec,
               DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {RA_J2000}, {DEC_J2000})) * 3600.0 AS sep_arcsec,
               b.nbref, b.rvz_radvel, b.sp_type
        FROM basic AS b
        WHERE 1=CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {RA_J2000}, {DEC_J2000}, 180.0/3600.0))
        ORDER BY sep_arcsec ASC
    """)
    idents, bibs = [], []
    if objs:
        oids = ",".join(str(o["oid"]) for o in objs)
        idents = tap_query(ep, f"SELECT oidref, id FROM ident WHERE oidref IN ({oids})")
        try:
            bibs = tap_query(ep, f"SELECT h.oidref, r.bibcode, r.year, r.title FROM has_ref AS h JOIN ref AS r ON h.oidbibref = r.oidbib WHERE h.oidref IN ({oids})")
        except Exception:
            bibs = tap_query(ep, f"SELECT h.oidref, r.bibcode, r.title FROM has_ref AS h JOIN ref AS r ON h.oidbibref = r.oidbib WHERE h.oidref IN ({oids})")
    # Direct ID probes
    direct = {}
    for qid in [f"EPIC {EPIC_ID}", f"TIC {TIC_ID}", "2MASS J08403514+1847490", f"Gaia DR3 {GAIA_ID}", f"Gaia DR2 {GAIA_ID}", "UCAC4 544-046594", "WISEA J084035.18+184748.0", "SDSS J084035.14+184748.9"]:
        try:
            r = tap_query(ep, f"SELECT i.id, b.oid, b.main_id, b.otype_txt, b.nbref FROM ident AS i JOIN basic AS b ON i.oidref=b.oid WHERE i.id = '{qid}'")
            direct[qid] = r
        except Exception as e:
            direct[qid] = {"error": str(e)}
    res = {"objects_180arcsec": objs, "identifiers": idents, "bibcodes": bibs, "direct_ids": direct}
    (OUT_DIR / "02_simbad_audit.json").write_text(json.dumps(res, indent=2))
    print(f"  SIMBAD within 180\": {len(objs)} objs, {len(idents)} idents, {len(bibs)} bibcodes")
    for o in objs[:10]:
        print(f"    {o['main_id']} ({o['otype_txt']}) sep={o['sep_arcsec']:.2f}\" nbref={o['nbref']} sp={o['sp_type']}")
    for qid, val in direct.items():
        if val and not isinstance(val, dict):
            print(f"    DIRECT ID HIT {qid}: {val}")
    return res

def audit_mast_and_epic():
    print("[2/5] Querying MAST CAOM metadata (30\" cone), TIC cone (120\"), and VizieR EPIC (120\")...")
    caom = mast_invoke("Mast.Caom.Cone", {"ra": RA_2017, "dec": DEC_2017, "radius": 30.0/3600.0})
    rows = caom.get("data", [])
    slim = []
    tess_sectors = set()
    k2_props = []
    for r in rows:
        item = {k: r.get(k) for k in ("obs_collection", "provenance_name", "project", "obs_id", "target_name", "instrument_name", "dataproduct_type", "t_min", "t_max", "obs_title", "proposal_id", "proposal_pi", "distance")}
        slim.append(item)
        oid = str(item.get("obs_id") or "")
        coll = str(item.get("obs_collection") or "").upper()
        if "TESS" in coll or "TESS" in str(item.get("provenance_name") or "").upper():
            for m in re.findall(r's(\d{4})', oid.lower()):
                tess_sectors.add(int(m))
        if "K2" in coll or "K2" in str(item.get("provenance_name") or "").upper() or EPIC_ID in str(item.get("target_name") or ""):
            k2_props.append(item)
    (OUT_DIR / "02_mast_caom_30arcsec.json").write_text(json.dumps({"n": len(slim), "tess_sectors": sorted(tess_sectors), "k2_rows": k2_props, "all_rows": slim}, indent=2))
    print(f"  MAST CAOM rows (30\"): {len(slim)}, TESS sectors detected: {sorted(tess_sectors)}")
    for k in k2_props[:25]:
        print(f"    K2: {k['obs_collection']}/{k['provenance_name']} | target={k['target_name']} | prop={k['proposal_id']} | PI={k['proposal_pi']} | title={k['obs_title']}")

    # VizieR IV/34/epic within 120"
    viz_tap = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"
    epics = tap_query(viz_tap, f"""
        SELECT *, DISTANCE(POINT('ICRS', RAJ2000, DEJ2000), POINT('ICRS', {RA_J2000}, {DEC_J2000})) * 3600.0 AS sep_arcsec
        FROM "IV/34/epic"
        WHERE 1=CONTAINS(POINT('ICRS', RAJ2000, DEJ2000), CIRCLE('ICRS', {RA_J2000}, {DEC_J2000}, 120.0/3600.0))
        ORDER BY sep_arcsec ASC
    """)
    (OUT_DIR / "02_vizier_epic_120arcsec.json").write_text(json.dumps(epics, indent=2))
    print(f"  EPIC sources within 120\": {len(epics)}")
    for e in epics[:15]:
        print(f"    EPIC {e.get('ID')} sep={e.get('sep_arcsec',0):.2f}\" Kp={e.get('Kpmag')} 2MASS={e.get('2MASS')} UCAC4={e.get('UCAC4')} SDSS={e.get('SDSS')}")

    # MAST TIC cone 120"
    tic = mast_invoke("Mast.Catalogs.Tic.Cone", {"ra": RA_J2000, "dec": DEC_J2000, "radius": 120.0/3600.0})
    tic_rows = tic.get("data", [])
    (OUT_DIR / "02_mast_tic_120arcsec.json").write_text(json.dumps(tic_rows, indent=2))
    print(f"  MAST TIC sources within 120\": {len(tic_rows)}")
    return sorted(tess_sectors), epics, tic_rows

def audit_tess_spoc_tces(tess_sectors, tic_rows):
    print(f"[3/5] Auditing MAST TESS SPOC TCE catalogs for sectors {tess_sectors}...")
    neighbor_tics = {str(TIC_ID)} | {str(r.get("ID")) for r in tic_rows if r.get("ID")}
    # Fetch MAST TESS bulk TCE directory listing
    idx_url = "https://archive.stsci.edu/tess/bulk_downloads/bulk_downloads_tce.html"
    idx_html = http_get(idx_url, timeout=45)
    # Find all csv links (dvr-tcestats.csv or *_tce.csv)
    csv_urls = sorted(set(re.findall(r'href="([^"]*(?:tcestats|tce)[^"]*\.csv)"', idx_html, flags=re.I)))
    # Resolve relative URLs
    resolved = []
    for u in csv_urls:
        if u.startswith("http"):
            resolved.append(u)
        elif u.startswith("/"):
            resolved.append("https://archive.stsci.edu" + u)
        else:
            resolved.append("https://archive.stsci.edu/tess/bulk_downloads/" + u)

    # Filter to runs overlapping our observed TESS sectors (or if tess_sectors empty, check which sectors cover RA=130.15, Dec=18.80: e.g. S7, S34, S44, S45, S46, S71, S72, S88, S98!)
    # Always include any multi-sector run or single-sector run matching our sectors
    target_sectors = set(tess_sectors)
    if not target_sectors:
        # Approximate TESS sectors covering RA~130, Dec~+19 (ecliptic lon ~127.6, lat +0.45): S7, S34, S44, S45, S46, S71, S72, S88
        target_sectors = {7, 34, 44, 45, 46, 71, 72, 88}

    matched_runs = []
    for u in resolved:
        m = re.search(r's(\d{4})-s(\d{4})', u.lower())
        if m:
            s1, s2 = int(m.group(1)), int(m.group(2))
            if any(s1 <= s <= s2 for s in target_sectors):
                matched_runs.append((u, s1, s2))
        else:
            m1 = re.search(r's(\d{4})', u.lower())
            if m1 and int(m1.group(1)) in target_sectors:
                matched_runs.append((u, int(m1.group(1)), int(m1.group(1))))

    print(f"  Found {len(resolved)} total TCE CSV links; {len(matched_runs)} overlap sectors {sorted(target_sectors)}")
    tce_results = []
    total_tces = 0
    all_hits = []
    for u, s1, s2 in matched_runs:
        try:
            req = urllib.request.Request(u, headers=HEADERS)
            n = 0
            hits = []
            with urllib.request.urlopen(req, timeout=60, context=CTX) as resp:
                for raw_line in resp:
                    ln = raw_line.decode("utf-8", "replace").strip()
                    if not ln or ln.startswith("#"):
                        continue
                    n += 1
                    # Check exact TIC or neighbor TICs (CSV first or second field)
                    parts = ln.split(",")
                    for p in parts[:3]:
                        ps = p.strip().strip('"').lstrip("0")
                        if ps in neighbor_tics:
                            hits.append({"tic": ps, "is_target": ps == TIC_ID, "line": ln[:350]})
                            break
            total_tces += max(0, n - 1)
            tce_results.append({"url": u, "sectors": f"s{s1:04d}-s{s2:04d}", "rows": max(0, n - 1), "hits": hits})
            if hits:
                print(f"    *** TCE HIT in s{s1:04d}-s{s2:04d}: {hits}")
                all_hits.extend(hits)
        except Exception as e:
            tce_results.append({"url": u, "sectors": f"s{s1:04d}-s{s2:04d}", "error": str(e)})
    out = {"observed_tess_sectors": sorted(target_sectors), "n_runs_scanned": len(matched_runs), "total_tces_scanned": total_tces, "hits": all_hits, "runs": tce_results}
    (OUT_DIR / "02_mast_tess_spoc_tce_audit.json").write_text(json.dumps(out, indent=2))
    print(f"  Scanned {total_tces:,} TESS SPOC TCEs across {len(matched_runs)} runs; hits={len(all_hits)}")
    return out

def audit_exofop_toi_ctoi_and_neighbors(tic_rows):
    print("[4/5] Scanning full ExoFOP-TESS TOI & CTOI CSV tables + close/bright neighbor ExoFOP JSON metadata...")
    neighbor_tics = {str(TIC_ID)} | {str(r.get("ID")) for r in tic_rows if r.get("ID")}
    out = {"toi_ctoi": {}, "neighbors_exofop": {}}
    for name, url in [
        ("exofop_toi", "https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv"),
        ("exofop_ctoi", "https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv"),
    ]:
        txt = http_get(url, timeout=90)
        reader = csv.DictReader(io.StringIO(txt))
        total = 0
        hits = []
        for row in reader:
            total += 1
            tid = str(row.get("TIC ID", "")).strip()
            matched = []
            if tid == TIC_ID:
                matched.append("exact_target_TIC")
            elif tid in neighbor_tics:
                matched.append("neighbor_TIC_120arcsec")
            # Angular check within 300"
            ra_v, dec_v = None, None
            for rk in ("RA", "RA (deg)", "ra"):
                if row.get(rk):
                    try:
                        if ":" in row[rk]:
                            h, m, s = [float(x) for x in row[rk].split(":")]
                            ra_v = 15.0*(h + m/60.0 + s/3600.0)
                        else:
                            ra_v = float(row[rk])
                        break
                    except Exception:
                        pass
            for dk in ("Dec", "Dec (deg)", "dec"):
                if row.get(dk):
                    try:
                        if ":" in row[dk]:
                            sgn = -1.0 if row[dk].strip().startswith("-") else 1.0
                            p = [abs(float(x)) for x in row[dk].strip().lstrip("+-").split(":")]
                            dec_v = sgn*(p[0] + p[1]/60.0 + p[2]/3600.0)
                        else:
                            dec_v = float(row[dk])
                        break
                    except Exception:
                        pass
            sep = None
            if ra_v is not None and dec_v is not None:
                sep = ang_sep_arcsec(RA_J2000, DEC_J2000, ra_v, dec_v)
                if sep <= 300.0:
                    matched.append(f"cone_{sep:.1f}arcsec")
            if matched:
                hits.append({"matched": matched, "sep_arcsec": sep, "row": {k: row[k] for k in list(row.keys())[:20]}})
        out["toi_ctoi"][name] = {"total_rows": total, "hits": hits}
        print(f"  {name}: {total:,} rows scanned, hits={len(hits)}")
        for h in hits:
            print("    HIT:", h["matched"], h["row"])

    # Check ExoFOP JSON metadata for top 10 closest / brightest neighbors (Tmag < 17.5 or sep < 65")
    cand_neighbors = []
    for r in tic_rows:
        tid = str(r.get("ID"))
        if tid == TIC_ID:
            continue
        dst = float(r.get("dstArcSec", 999))
        tmag = float(r.get("Tmag") or 99)
        if dst < 65.0 or (dst < 120.0 and tmag < 16.0):
            cand_neighbors.append((dst, tid, tmag))
    cand_neighbors.sort()
    for dst, tid, tmag in cand_neighbors[:12]:
        try:
            d = json.loads(http_get(f"https://exofop.ipac.caltech.edu/tess/target.php?id={tid}&json", timeout=20))
            out["neighbors_exofop"][tid] = {
                "sep_arcsec": round(dst, 2),
                "tmag": tmag,
                "star_names": d.get("basic_info", {}).get("star_names"),
                "k2_campaign": d.get("basic_info", {}).get("k2_campaign"),
                "confirmed_planets": d.get("basic_info", {}).get("confirmed_planets"),
                "n_tois": len(d.get("tois", [])),
                "n_ctois": len(d.get("ctois", [])),
                "n_planet_params": len(d.get("planet_parameters", [])),
                "n_files": len(d.get("files", [])),
                "files_meta": [{"fname": f.get("fname"), "fdesc": f.get("fdesc"), "fuser": f.get("fuser"), "fdate": f.get("fdate")} for f in d.get("files", [])],
            }
            s = out["neighbors_exofop"][tid]
            print(f"  Neighbor TIC {tid} (sep={dst:.1f}\", T={tmag:.2f}): K2={s['k2_campaign']} TOIs={s['n_tois']} CTOIs={s['n_ctois']} planets={s['n_planet_params']} files={s['n_files']}")
        except Exception as e:
            out["neighbors_exofop"][tid] = {"sep_arcsec": round(dst, 2), "tmag": tmag, "error": str(e)}
        time.sleep(0.2)
    (OUT_DIR / "02_exofop_toi_ctoi_neighbors.json").write_text(json.dumps(out, indent=2))
    return out

def main():
    audit_simbad()
    tess_sectors, epics, tic_rows = audit_mast_and_epic()
    audit_tess_spoc_tces(tess_sectors, tic_rows)
    audit_exofop_toi_ctoi_and_neighbors(tic_rows)
    print("\nStep 2 complete.")

if __name__ == "__main__":
    main()
