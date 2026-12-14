#!/usr/bin/env python3
"""01_ident_simbad_mast_exofop_nea.py
Early-screen metadata & prior-art audit for:
  TIC 248342667 / EPIC 220166618 / 2MASS J01054507-0119550 / Gaia DR2/3/4 2533034551400953728

Checks:
1. Astrometric epoch propagation (J2000 vs J2017.5) & preliminary transit geometry sanity check
   (P=14.49579228 d, T0=2459495.93255 BJD_TDB, depth=7020 ppm, dur~0.73 h)
2. SIMBAD TAP (180" cone + direct ID probes -> full alias & bibcode harvest)
3. MAST CAOM metadata (30" cone -> K2 C8 GO proposals, HLSPs, observed TESS sectors; ZERO data downloads)
4. MAST TIC (120" cone) + VizieR IV/34/epic (120" cone) -> neighboring source inventory
5. ExoFOP-TESS raw metadata (cached exofop.json + exofop.html.gz badges + live edit_obsnotes.php
   + full TOI & CTOI CSV scans + neighbor ExoFOP metadata; ZERO attachment downloads)
6. NASA Exoplanet Archive (NEA) TAP across ps, pscomppars, toi, k2pandc, k2candidates, k2targets
   (by ID and 180" cone)
7. MAST TESS SPOC TCE summary CSVs (dvr-tcestats / *_tce.csv) for all overlapping TESS sectors
   (strictly summary CSV catalog rows; zero light curves, DV PDFs, fluxes, or pixels)

STRICT POLICY: Metadata, static catalogs, and bibliography ONLY. Single-threaded, portable relative paths.
"""
import csv
import gzip
import html as htmllib
import io
import json
import math
import re
import ssl
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

OUT_DIR = Path("./bib248/data")
OUT_DIR.mkdir(parents=True, exist_ok=True)
CTX = ssl.create_default_context()
HEADERS = {"User-Agent": "bib248-prior-art-audit/1.0 (metadata-only bibliographic check)"}

TARGET = {
    "tic": "248342667",
    "epic": "220166618",
    "twomass": "01054507-0119550",
    "gaia": "2533034551400953728",
    "ucac4": "444-001349",
    "wise": "010545.21-011955.4",
    "apass": "1143755",
    # Gaia DR4 epoch 2017.5 (from local ./refs/gaia_fields/220166618/sources.csv)
    "ra_2017_5": 16.438698208633884,
    "dec_2017_5": -1.3321446993916828,
    "pmra_mas_yr": 167.34885338161482,
    "pmdec_mas_yr": -42.16637972612161,
    "parallax_mas": 25.020021265852016,
    # Preliminary TESS discovery-only signal
    "P_days": 14.49579228,
    "T0_bjd_tdb": 2459495.93255,
    "depth_ppm": 7020.0,
    "dur_hr": 0.73,
    # TIC v8.2 stellar params (from cached exofop.json)
    "rstar_rsun": 0.201363,
    "mstar_msun": 0.170345,
    "teff_k": 3194.0,
}

# Propagate back to J2000.0 (dt = -17.5 yr)
_cosd = math.cos(math.radians(TARGET["dec_2017_5"]))
RA_J2000 = TARGET["ra_2017_5"] - (TARGET["pmra_mas_yr"] * 17.5 / (3600000.0 * _cosd))
DEC_J2000 = TARGET["dec_2017_5"] - (TARGET["pmdec_mas_yr"] * 17.5 / 3600000.0)
RA_2017 = TARGET["ra_2017_5"]
DEC_2017 = TARGET["dec_2017_5"]


def ang_sep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, [ra1, dec1, ra2, dec2])
    c = max(-1.0, min(1.0, math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)))
    return math.degrees(math.acos(c)) * 3600.0


def http_get(url, timeout=45, max_bytes=30_000_000):
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
        data = r.read(max_bytes + 1)
        if len(data) > max_bytes:
            data = data[:max_bytes]
        return data.decode("utf-8", errors="replace")


def tap_query(endpoint, adql, timeout=45):
    payload = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql}).encode()
    req = urllib.request.Request(endpoint, data=payload, headers={**HEADERS, "Content-Type": "application/x-www-form-urlencoded"})
    try:
        with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
            d = json.loads(r.read().decode("utf-8", errors="replace"))
    except urllib.error.HTTPError as e:
        body = e.read().decode("utf-8", errors="replace")[:300]
        raise RuntimeError(f"HTTP {e.code} on {endpoint}: {body}") from e
    if isinstance(d, list):
        return d
    cols = [c["name"] for c in d.get("metadata", [])]
    return [dict(zip(cols, row)) for row in d.get("data", [])]


def mast_invoke(service, params, timeout=60, retries=3):
    payload = urllib.parse.urlencode({
        "request": json.dumps({"service": service, "params": params, "format": "json", "pagesize": 1000, "page": 1, "removenullcolumns": True})
    }).encode()
    last = None
    for i in range(retries):
        try:
            req = urllib.request.Request("https://mast.stsci.edu/api/v0/invoke", data=payload, headers={**HEADERS, "Content-Type": "application/x-www-form-urlencoded"})
            with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
                return json.loads(r.read().decode("utf-8", errors="replace"))
        except Exception as e:
            last = e
            time.sleep(2.0 * (i + 1))
    raise RuntimeError(f"MAST {service} failed after {retries} retries: {last}")


def compute_geometry_and_ephemeris():
    P = TARGET["P_days"]
    T0 = TARGET["T0_bjd_tdb"]
    depth = TARGET["depth_ppm"] * 1e-6
    dur_hr = TARGET["dur_hr"]
    rstar = TARGET["rstar_rsun"]
    mstar = TARGET["mstar_msun"]

    # Kepler's 3rd law: a_au = (Mstar * (P/365.25)^2)^(1/3)
    a_au = (mstar * (P / 365.25) ** 2) ** (1.0 / 3.0)
    a_over_rstar = (a_au * 215.032) / rstar
    rp_over_rstar = math.sqrt(depth)
    rp_rearth = rp_over_rstar * rstar * 109.076

    # Circular equatorial (b=0) full duration T14 (hours)
    t14_b0_hr = (P * 24.0 / math.pi) * math.asin(min(1.0, (1.0 + rp_over_rstar) / a_over_rstar))
    # Implied circular impact parameter b if dur_hr = T14
    ratio = dur_hr / t14_b0_hr
    b_circ_est = math.sqrt(max(0.0, (1.0 + rp_over_rstar) ** 2 * (1.0 - ratio ** 2)))
    # Stellar density implied if circular & b=0: rho_circ / rho_star ~ (T14_b0 / dur_hr)^3
    rho_ratio_b0 = (t14_b0_hr / dur_hr) ** 3

    # Also check J2000 -> J2017.5 -> J2025 shift
    pm_tot = math.hypot(TARGET["pmra_mas_yr"], TARGET["pmdec_mas_yr"])
    shift_2000_2017_5 = pm_tot * 17.5 / 1000.0
    shift_2000_2025 = pm_tot * 25.0 / 1000.0

    # Harmonics / aliases of P for bibliographic search
    harmonics = {
        "P/3": round(P / 3.0, 6),
        "P/2": round(P / 2.0, 6),
        "P": round(P, 8),
        "2P": round(2.0 * P, 6),
        "3P": round(3.0 * P, 6),
    }

    # Note: Do NOT compute or store individual transit times inside K2 C8 or TESS S42;
    # only record T0 in BTJD and BKJD reference frames for catalog matching!
    t0_btjd = T0 - 2457000.0
    t0_bkjd = T0 - 2454833.0

    return {
        "ra_j2000_est": round(RA_J2000, 7),
        "dec_j2000_est": round(DEC_J2000, 7),
        "ra_2017_5": RA_2017,
        "dec_2017_5": DEC_2017,
        "pm_total_mas_yr": round(pm_tot, 3),
        "pm_shift_2000_to_2017_5_arcsec": round(shift_2000_2017_5, 3),
        "pm_shift_2000_to_2025_arcsec": round(shift_2000_2025, 3),
        "T0_bjd_tdb": T0,
        "T0_btjd": round(t0_btjd, 5),
        "T0_bkjd": round(t0_bkjd, 5),
        "P_days": P,
        "harmonics": harmonics,
        "depth_ppm": TARGET["depth_ppm"],
        "dur_hr": dur_hr,
        "rp_over_rstar_undiluted": round(rp_over_rstar, 4),
        "rp_rearth_undiluted_tic82": round(rp_rearth, 2),
        "a_au_tic82": round(a_au, 5),
        "a_over_rstar_tic82": round(a_over_rstar, 2),
        "t14_b0_circular_hr": round(t14_b0_hr, 3),
        "dur_over_t14_b0": round(ratio, 3),
        "b_circular_implied": round(b_circ_est, 3),
        "rho_ratio_if_b0_circ": round(rho_ratio_b0, 2),
        "geometry_note": (
            "Short duration (0.73 h vs ~1.89 h circular b=0) implies high impact parameter "
            "(b~0.92, grazing/V-shaped), eccentric orbit near periastron, denser/smaller host, "
            "or a grazing/diluted eclipsing binary or systematic/short-period alias."
        ),
    }


def audit_simbad():
    print("[1/6] Querying SIMBAD TAP (180\" cone + direct IDs)...")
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
    direct = {}
    for qid in [
        f"EPIC {TARGET['epic']}", f"TIC {TARGET['tic']}",
        f"2MASS J{TARGET['twomass']}",
        f"Gaia DR3 {TARGET['gaia']}", f"Gaia DR2 {TARGET['gaia']}",
        f"UCAC4 {TARGET['ucac4']}", f"WISE J{TARGET['wise']}",
        f"WISEA J{TARGET['wise']}",
    ]:
        try:
            direct[qid] = tap_query(ep, f"SELECT i.id, b.oid, b.main_id, b.otype_txt, b.nbref FROM ident AS i JOIN basic AS b ON i.oidref=b.oid WHERE i.id = '{qid}'")
        except Exception as e:
            direct[qid] = {"error": str(e)}
    res = {"objects_180arcsec": objs, "identifiers": idents, "bibcodes": bibs, "direct_ids": direct}
    (OUT_DIR / "01_simbad_audit.json").write_text(json.dumps(res, indent=2))
    print(f"  SIMBAD within 180\": {len(objs)} objs, {len(idents)} idents, {len(bibs)} bibcodes")
    for o in objs[:10]:
        print(f"    oid={o['oid']} {o['main_id']} ({o['otype_txt']}) sep={o['sep_arcsec']:.2f}\" nbref={o['nbref']} sp={o['sp_type']}")
    for qid, val in direct.items():
        if val and not isinstance(val, dict):
            print(f"    DIRECT HIT {qid}: {val}")
    return res


def audit_mast_and_epic():
    print("[2/6] Querying MAST CAOM metadata (30\" cone), TIC cone (120\"), and VizieR EPIC (120\")...")
    caom_path = OUT_DIR / "01_mast_caom_30arcsec.json"
    if caom_path.exists():
        c_prev = json.loads(caom_path.read_text())
        slim = c_prev.get("all_rows", [])
        k2_props = c_prev.get("k2_rows", [])
        tess_sectors = set()
        for item in slim:
            oid = str(item.get("obs_id") or "")
            coll = str(item.get("obs_collection") or "").upper()
            prov = str(item.get("provenance_name") or "").upper()
            if "TESS" in coll or "TESS" in prov:
                for m in re.findall(r'(?:^|[_-])s(\d{4})(?:[_-]|$)', oid.lower()):
                    sv = int(m)
                    if 1 <= sv <= 150:
                        tess_sectors.add(sv)
        caom_path.write_text(json.dumps({"n": len(slim), "tess_sectors": sorted(tess_sectors), "k2_rows": k2_props, "all_rows": slim}, indent=2))
        print(f"  Reused cached MAST CAOM ({len(slim)} rows); clean TESS sectors: {sorted(tess_sectors)}")
    else:
        caom = mast_invoke("Mast.Caom.Cone", {"ra": RA_2017, "dec": DEC_2017, "radius": 30.0 / 3600.0})
        rows = caom.get("data", [])
        slim = []
        tess_sectors = set()
        k2_props = []
        for r in rows:
            item = {k: r.get(k) for k in (
                "obs_collection", "provenance_name", "project", "obs_id", "target_name",
                "instrument_name", "dataproduct_type", "t_min", "t_max", "obs_title",
                "proposal_id", "proposal_pi", "distance"
            )}
            slim.append(item)
            oid = str(item.get("obs_id") or "")
            coll = str(item.get("obs_collection") or "").upper()
            prov = str(item.get("provenance_name") or "").upper()
            if "TESS" in coll or "TESS" in prov:
                for m in re.findall(r'(?:^|[_-])s(\d{4})(?:[_-]|$)', oid.lower()):
                    sv = int(m)
                    if 1 <= sv <= 150:
                        tess_sectors.add(sv)
            if "K2" in coll or "K2" in prov or TARGET["epic"] in str(item.get("target_name") or ""):
                k2_props.append(item)
        caom_path.write_text(json.dumps({
            "n": len(slim), "tess_sectors": sorted(tess_sectors), "k2_rows": k2_props, "all_rows": slim
        }, indent=2))
        print(f"  MAST CAOM rows (30\"): {len(slim)}, TESS sectors detected: {sorted(tess_sectors)}")
    for k in k2_props[:25]:
        print(f"    K2: {k['obs_collection']}/{k['provenance_name']} | target={k['target_name']} | prop={k['proposal_id']} | PI={k['proposal_pi']} | title={k['obs_title']}")

    epics = []
    try:
        u_epic = f"https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=IV/34/epic&-c={RA_J2000}%20{DEC_J2000}&-c.rs=120&-out.max=50&-out=_r&-out=**"
        tsv = http_get(u_epic, timeout=30)
        lines = [ln for ln in tsv.splitlines() if ln and not ln.startswith("#")]
        if len(lines) > 3:
            hdr = [h.strip() for h in lines[0].split("\t")]
            for ln in lines[3:]:
                if not ln.strip() or set(ln.strip()) <= set("- \t"):
                    continue
                vals = [v.strip() for v in ln.split("\t")]
                row = dict(zip(hdr, vals))
                if "_r" in row:
                    try:
                        row["sep_arcsec"] = float(row["_r"])
                    except Exception:
                        pass
                epics.append(row)
    except Exception as e:
        print(f"  VizieR EPIC query ERR: {e}")
    (OUT_DIR / "01_vizier_epic_120arcsec.json").write_text(json.dumps(epics, indent=2))
    print(f"  EPIC sources within 120\": {len(epics)}")
    for e in epics[:15]:
        print(f"    EPIC {e.get('ID')} sep={e.get('sep_arcsec', e.get('_r', 0))} Kp={e.get('Kpmag')} 2MASS={e.get('2MASS')} UCAC4={e.get('UCAC4')} SDSS={e.get('SDSS')}")

    tic = mast_invoke("Mast.Catalogs.Tic.Cone", {"ra": RA_J2000, "dec": DEC_J2000, "radius": 120.0 / 3600.0})
    tic_rows = tic.get("data", [])
    (OUT_DIR / "01_mast_tic_120arcsec.json").write_text(json.dumps(tic_rows, indent=2))
    print(f"  MAST TIC sources within 120\": {len(tic_rows)}")
    for t in tic_rows[:10]:
        print(f"    TIC {t.get('ID')} sep={float(t.get('dstArcSec', 0)):.2f}\" Tmag={t.get('Tmag')} GAIA={t.get('GAIA')} contratio={t.get('contratio')}")
    return sorted(tess_sectors), epics, tic_rows


def audit_exofop(tic_rows):
    print("[3/6] Auditing ExoFOP-TESS raw metadata, badges, observing notes, full TOI/CTOI CSVs & neighbors...")
    out = {"target": {}, "toi_ctoi": {}, "neighbors_exofop": {}}

    # Reuse local cached ExoFOP JSON & HTML badges (read-only) to avoid redundant downloads
    local_json = Path("./refs/records/248342667/exofop.json")
    local_html = Path("./refs/records/248342667/exofop.html.gz")
    if local_json.exists():
        j = json.loads(local_json.read_text(encoding="utf-8", errors="replace"))
        out["target"]["source"] = "local_cache_refs_records_248342667_exofop_json"
    else:
        j = json.loads(http_get(f"https://exofop.ipac.caltech.edu/tess/target.php?id={TARGET['tic']}&json", timeout=25))
        out["target"]["source"] = "live_exofop_json"

    out["target"]["summary"] = {
        "star_names": j.get("basic_info", {}).get("star_names"),
        "confirmed_planets": j.get("basic_info", {}).get("confirmed_planets"),
        "k2_campaign": j.get("basic_info", {}).get("k2_campaign"),
        "tic_contamination_ratio": j.get("basic_info", {}).get("tic_contamination_ratio"),
        "tois": j.get("tois", []),
        "ctois": j.get("ctois", []),
        "planet_parameters": j.get("planet_parameters", []),
        "stellar_companions": j.get("stellar_companions", []),
        "imaging": j.get("imaging", []),
        "spectroscopy": j.get("spectroscopy", []),
        "time_series": j.get("time_series", []),
        "files_metadata_only": [
            {k: f.get(k) for k in ("fdate", "ftype", "fname", "fdesc", "fuser", "fgroup", "ftag", "fplname", "ftoi")}
            for f in j.get("files", [])
        ],
    }

    if local_html.exists():
        html_txt = gzip.open(local_html, "rt", errors="replace").read()
        out["target"]["html_badges"] = re.findall(r'([A-Za-z0-9 /&()-]{2,40})\s*<span class="super">([^<]+)</span>', html_txt)
        # Check if any observing notes / comments text appears inside exofop.html
        obs_m = re.findall(r'Observing Notes.*?</tr>', html_txt, flags=re.S | re.I)
        out["target"]["html_obsnotes_snippets"] = [re.sub(r'\s+', ' ', htmllib.unescape(re.sub(r'<[^>]+>', ' ', x))).strip()[:400] for x in obs_m[:5]]

    # Live observing notes endpoint (metadata/community notes only)
    try:
        notes_raw = http_get(f"https://exofop.ipac.caltech.edu/tess/edit_obsnotes.php?id={TARGET['tic']}", timeout=20)
        clean = htmllib.unescape(re.sub(r'<[^>]+>', ' ', re.sub(r'<(script|style).*?</\1>', ' ', notes_raw, flags=re.S | re.I)))
        out["target"]["live_obsnotes"] = re.sub(r'\s+', ' ', clean).strip()[:2000]
    except Exception as e:
        out["target"]["live_obsnotes"] = {"error": str(e)}

    # Check tag descriptions for K2-imported files (metadata only)
    out["target"]["exofop_tags"] = {}
    for tag in sorted({str(f.get("ftag")) for f in j.get("files", []) if f.get("ftag")}):
        try:
            rt = http_get(f"https://exofop.ipac.caltech.edu/tess/view_tag.php?tag={tag}", timeout=15)
            clean = htmllib.unescape(re.sub(r'<[^>]+>', ' ', re.sub(r'<(script|style).*?</\1>', ' ', rt, flags=re.S | re.I)))
            out["target"]["exofop_tags"][tag] = re.sub(r'\s+', ' ', clean).strip()[:800]
        except Exception as e:
            out["target"]["exofop_tags"][tag] = {"error": str(e)}

    # Full ExoFOP TOI & CTOI CSV scans (exact target + neighbors + 300" cone)
    neighbor_tics = {TARGET["tic"]} | {str(r.get("ID")) for r in tic_rows if r.get("ID")}
    for name, url in [
        ("exofop_toi", "https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv"),
        ("exofop_ctoi", "https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv"),
    ]:
        try:
            txt = http_get(url, timeout=90)
            reader = csv.DictReader(io.StringIO(txt))
            total = 0
            hits = []
            for row in reader:
                total += 1
                tid = str(row.get("TIC ID", "")).strip()
                matched = []
                if tid == TARGET["tic"]:
                    matched.append("exact_target_TIC")
                elif tid in neighbor_tics:
                    matched.append("neighbor_TIC_120arcsec")
                ra_v, dec_v = None, None
                for rk in ("RA", "RA (deg)", "ra"):
                    if row.get(rk):
                        try:
                            if ":" in row[rk]:
                                h, m, s = [float(x) for x in row[rk].split(":")]
                                ra_v = 15.0 * (h + m / 60.0 + s / 3600.0)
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
                                dec_v = sgn * (p[0] + p[1] / 60.0 + p[2] / 3600.0)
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
        except Exception as e:
            out["toi_ctoi"][name] = {"error": str(e)}

    # Neighbor ExoFOP JSON metadata (all neighbors within 120" since field is sparse, cap 10)
    cand_neighbors = []
    for r in tic_rows:
        tid = str(r.get("ID"))
        if tid == TARGET["tic"]:
            continue
        dst = float(r.get("dstArcSec", 999))
        tmag = float(r.get("Tmag") or 99)
        if dst < 120.0:
            cand_neighbors.append((dst, tid, tmag))
    cand_neighbors.sort()
    for dst, tid, tmag in cand_neighbors[:10]:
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
            print(f"  Neighbor TIC {tid} (sep={dst:.1f}\", T={tmag:.2f}): K2={s['k2_campaign']} TOIs={s['n_tois']} CTOIs={s['n_ctois']} files={s['n_files']}")
        except Exception as e:
            out["neighbors_exofop"][tid] = {"sep_arcsec": round(dst, 2), "tmag": tmag, "error": str(e)}
        time.sleep(0.2)

    (OUT_DIR / "01_exofop_audit.json").write_text(json.dumps(out, indent=2))
    print(f"  ExoFOP target badges: {out['target'].get('html_badges')}")
    print(f"  ExoFOP live obsnotes: {str(out['target'].get('live_obsnotes'))[:220]}")
    return out


def audit_nea(epics):
    print("[4/6] Querying NASA Exoplanet Archive (NEA) TAP across ps, pscomppars, toi, k2pandc, k2candidates, k2targets...")
    base = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query="
    out = {}
    neighbor_epics = [TARGET["epic"]] + [str(e.get("ID")) for e in epics if str(e.get("ID")) != TARGET["epic"]][:10]
    epic_clauses = " OR ".join(f"epic_hostname LIKE '%{eid}%'" for eid in neighbor_epics)
    epic_int_csv = ",".join(neighbor_epics)

    queries = [
        ("ps_id", f"SELECT pl_name, hostname, tic_id, gaia_id, pl_orbper, pl_rade, ra, dec FROM ps WHERE tic_id = 'TIC {TARGET['tic']}' OR hostname LIKE '%{TARGET['epic']}%' OR gaia_id LIKE '%{TARGET['gaia']}%'"),
        ("ps_cone_300", f"SELECT pl_name, hostname, tic_id, pl_orbper, ra, dec FROM ps WHERE ra BETWEEN {RA_J2000-0.085} AND {RA_J2000+0.085} AND dec BETWEEN {DEC_J2000-0.085} AND {DEC_J2000+0.085}"),
        ("pscomppars_cone_300", f"SELECT pl_name, hostname, tic_id, pl_orbper, ra, dec FROM pscomppars WHERE ra BETWEEN {RA_J2000-0.085} AND {RA_J2000+0.085} AND dec BETWEEN {DEC_J2000-0.085} AND {DEC_J2000+0.085}"),
        ("toi_cone_300", f"SELECT tid, toi, tfopwg_disp, pl_orbper, pl_trandep, ra, dec FROM toi WHERE tid = {TARGET['tic']} OR (ra BETWEEN {RA_J2000-0.085} AND {RA_J2000+0.085} AND dec BETWEEN {DEC_J2000-0.085} AND {DEC_J2000+0.085})"),
        ("k2pandc_id", f"SELECT pl_name, hostname, epic_hostname, disposition, pl_orbper, pl_rade, ra, dec FROM k2pandc WHERE {epic_clauses}"),
        ("k2pandc_cone_300", f"SELECT pl_name, hostname, epic_hostname, disposition, pl_orbper, ra, dec FROM k2pandc WHERE ra BETWEEN {RA_J2000-0.085} AND {RA_J2000+0.085} AND dec BETWEEN {DEC_J2000-0.085} AND {DEC_J2000+0.085}"),
        ("k2candidates_id", f"SELECT epic_name, epic_candname, k2c_disp, k2c_recentflag, pl_orbper, pl_trandep, ra, dec FROM k2candidates WHERE epic_name LIKE '%{TARGET['epic']}%'"),
        ("k2candidates_cone_300", f"SELECT epic_name, epic_candname, k2c_disp, pl_orbper, ra, dec FROM k2candidates WHERE ra BETWEEN {RA_J2000-0.085} AND {RA_J2000+0.085} AND dec BETWEEN {DEC_J2000-0.085} AND {DEC_J2000+0.085}"),
        ("k2targets_id", f"SELECT epic_number, k2_campaign_str, k2_propid, k2_kp, k2_teff, k2_rad, k2_mass, ra, dec FROM k2targets WHERE epic_number IN ({epic_int_csv})"),
    ]
    for label, q in queries:
        try:
            txt = http_get(base + urllib.parse.quote(q) + "&format=json", timeout=40)
            rows = json.loads(txt)
            out[label] = {"count": len(rows), "rows": rows}
            print(f"  NEA {label}: {len(rows)} rows" + (f" -> {rows[:2]}" if rows else ""))
        except Exception as e:
            out[label] = {"error": str(e)}
            print(f"  NEA {label} ERR: {e}")

    (OUT_DIR / "01_nea_audit.json").write_text(json.dumps(out, indent=2))
    return out


def audit_tess_spoc_tces(tess_sectors, tic_rows):
    print(f"[5/6] Auditing MAST TESS SPOC TCE summary CSVs for sectors {tess_sectors} (metadata/catalog only)...")
    neighbor_tics = {TARGET["tic"]} | {str(r.get("ID")) for r in tic_rows if r.get("ID")}
    idx_url = "https://archive.stsci.edu/tess/bulk_downloads/bulk_downloads_tce.html"
    idx_html = http_get(idx_url, timeout=45)
    csv_urls = sorted(set(re.findall(r'href="([^"]*(?:tcestats|tce)[^"]*\.csv)"', idx_html, flags=re.I)))
    resolved = []
    for u in csv_urls:
        if u.startswith("http"):
            resolved.append(u)
        elif u.startswith("/"):
            resolved.append("https://archive.stsci.edu" + u)
        else:
            resolved.append("https://archive.stsci.edu/tess/bulk_downloads/" + u)

    target_sectors = set(tess_sectors) if tess_sectors else {42, 70}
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
            header = ""
            with urllib.request.urlopen(req, timeout=60, context=CTX) as resp:
                for raw_line in resp:
                    ln = raw_line.decode("utf-8", "replace").strip()
                    if not ln or ln.startswith("#"):
                        continue
                    n += 1
                    if n == 1:
                        header = ln
                        continue
                    parts = ln.split(",")
                    for p in parts[:3]:
                        ps = p.strip().strip('"').lstrip("0")
                        if ps in neighbor_tics:
                            hits.append({"tic": ps, "is_target": ps == TARGET["tic"], "line": ln[:400]})
                            break
            total_tces += max(0, n - 1)
            tce_results.append({"url": u, "sectors": f"s{s1:04d}-s{s2:04d}", "rows": max(0, n - 1), "hits": hits})
            if hits:
                print(f"    *** TCE HIT in s{s1:04d}-s{s2:04d}: {hits}")
                all_hits.extend(hits)
        except Exception as e:
            tce_results.append({"url": u, "sectors": f"s{s1:04d}-s{s2:04d}", "error": str(e)})

    out = {
        "observed_tess_sectors": sorted(target_sectors),
        "n_runs_scanned": len(matched_runs),
        "total_tces_scanned": total_tces,
        "hits": all_hits,
        "runs": tce_results,
    }
    (OUT_DIR / "01_mast_tess_spoc_tce_audit.json").write_text(json.dumps(out, indent=2))
    print(f"  Scanned {total_tces:,} TESS SPOC TCEs across {len(matched_runs)} runs; hits={len(all_hits)}")
    return out


def audit_k2_go_proposals(nea_out):
    print("[6/6] Fetching NASA K2 Campaign 8 approved GO proposal metadata for EPIC 220166618...")
    prop_ids = set()
    for row in nea_out.get("k2targets_id", {}).get("rows", []):
        if str(row.get("epic_number")) == TARGET["epic"] and row.get("k2_propid"):
            for p in re.findall(r'GO\d+', str(row["k2_propid"])):
                prop_ids.add(p)
    out = {"prop_ids": sorted(prop_ids), "approved_programs_matches": {}, "abstracts": {}}
    if not prop_ids:
        (OUT_DIR / "01_k2_go_proposals.json").write_text(json.dumps(out, indent=2))
        return out

    for url in [
        "https://heasarc.gsfc.nasa.gov/docs/kepler/k2/approved-programs.html",
        "https://keplerscience.arc.nasa.gov/k2-approved-programs.html",
    ]:
        try:
            txt = http_get(url, timeout=30)
            for pid in sorted(prop_ids):
                m = re.search(pid, txt)
                if m:
                    s = max(0, m.start() - 150)
                    e = min(len(txt), m.end() + 900)
                    clean = re.sub(r'\s+', ' ', htmllib.unescape(re.sub(r'<[^>]+>', ' ', txt[s:e]))).strip()
                    out["approved_programs_matches"][pid] = clean
            if out["approved_programs_matches"]:
                out["source_url"] = url
                break
        except Exception as e:
            out[f"err_{url}"] = str(e)

    for pid in sorted(prop_ids):
        for base in [
            f"https://heasarc.gsfc.nasa.gov/docs/kepler/k2/data/k2-programs/{pid}.txt",
            f"https://keplerscience.arc.nasa.gov/data/k2-programs/{pid}.txt",
        ]:
            try:
                txt = http_get(base, timeout=20, max_bytes=200_000)
                out["abstracts"][pid] = {"url": base, "len": len(txt), "preview": txt[:1200]}
                break
            except Exception:
                pass
    (OUT_DIR / "01_k2_go_proposals.json").write_text(json.dumps(out, indent=2))
    print(f"  K2 C8 GO proposals for EPIC 220166618: {sorted(prop_ids)}")
    for pid, txt in out["approved_programs_matches"].items():
        print(f"    {pid}: {txt[:220]}")
    return out


def main():
    geom = compute_geometry_and_ephemeris()
    (OUT_DIR / "01_geometry_ephemeris.json").write_text(json.dumps({"utc": datetime.now(timezone.utc).isoformat(), "target": TARGET, "geometry": geom}, indent=2))
    print("=== GEOMETRY & EPHEMERIS ===")
    print(json.dumps(geom, indent=2))
    audit_simbad()
    tess_sectors, epics, tic_rows = audit_mast_and_epic()
    audit_exofop(tic_rows)
    nea_out = audit_nea(epics)
    audit_tess_spoc_tces(tess_sectors, tic_rows)
    audit_k2_go_proposals(nea_out)
    print("\nScript 01 complete.")


if __name__ == "__main__":
    main()
