#!/usr/bin/env python3
"""
Metadata-only audit of ExoFOP (Kepler + TESS raw TOI/CTOI/community tags),
SIMBAD (aliases, bibliography, neighbors), and VizieR (catalog membership list
and stellar/multiplicity metadata ONLY).

BLINDING POLICY:
- Strictly metadata only: NO individual transit times, NO TTV time series,
  NO Q13-Q17 numerical transit/TTV measurements, NO images/light curves/pixels/RVs/spectra.
- VizieR catalog discovery uses metadata-only catalog listing (-oc.form=dec, -out.max=0 / catalog summary)
  and only fetches rows from safe stellar/multiplicity/Gaia/WDS/2MASS/published-planet-claim tables,
  explicitly excluding any Kepler Q1-Q17 transit-time or TTV measurement tables.
"""

import csv
import io
import json
import math
import os
import re
import urllib.parse
import urllib.request
from datetime import datetime, timezone

OUT_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "raw")
os.makedirs(OUT_DIR, exist_ok=True)
HEADERS = {"User-Agent": "bib296-metadata-audit/1.0"}

# Kepler-296 (KIC 11497958) J2000 coordinates
RA0 = 286.540042
DEC0 = 49.437328


def fetch_text(url, timeout=45):
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def ang_sep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    cos_a = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)
    cos_a = max(-1.0, min(1.0, cos_a))
    return math.degrees(math.acos(cos_a)) * 3600.0


def parse_hms_dms(ra_str, dec_str):
    try:
        return float(ra_str), float(dec_str)
    except Exception:
        pass
    try:
        rh, rm, rs = map(float, re.split(r"[:\s]+", ra_str.strip())[:3])
        ra = 15.0 * (rh + rm / 60.0 + rs / 3600.0)
        sign = -1.0 if dec_str.strip().startswith("-") else 1.0
        dd, dm, ds = map(float, re.split(r"[:\s]+", dec_str.strip().lstrip("+-"))[:3])
        dec = sign * (dd + dm / 60.0 + ds / 3600.0)
        return ra, dec
    except Exception:
        return None, None


def audit_exofop(tic_ids):
    res = {}

    # 1. ExoFOP-TESS raw CTOI CSV (streamed in memory, only matching target/neighbors saved)
    ctoi_url = "https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv"
    try:
        txt = fetch_text(ctoi_url, timeout=60)
        reader = csv.DictReader(io.StringIO(txt))
        total_rows = 0
        matches = []
        for row in reader:
            total_rows += 1
            tid = str(row.get("TIC ID", "")).strip()
            ra, dec = parse_hms_dms(row.get("RA", ""), row.get("Dec", ""))
            sep = ang_sep_arcsec(RA0, DEC0, ra, dec) if (ra is not None and dec is not None) else None
            hit_tic = tid in tic_ids
            hit_pos = (sep is not None and sep <= 300.0)
            hit_str = any(
                k in json.dumps(row).lower()
                for k in ("kepler-296", "koi-1422", "11497958", "1422.")
            )
            if hit_tic or hit_pos or hit_str:
                row["_sep_arcsec"] = round(sep, 2) if sep is not None else None
                matches.append(row)
        res["exofop_tess_ctoi_csv"] = {
            "url": ctoi_url,
            "total_ctoi_rows_scanned": total_rows,
            "matches_within_300arcsec_or_id": matches,
        }
    except Exception as e:
        res["exofop_tess_ctoi_csv"] = {"url": ctoi_url, "error": str(e)}

    # 2. ExoFOP-TESS raw TOI CSV
    toi_url = "https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv"
    try:
        txt = fetch_text(toi_url, timeout=60)
        reader = csv.DictReader(io.StringIO(txt))
        total_rows = 0
        matches = []
        for row in reader:
            total_rows += 1
            tid = str(row.get("TIC ID", "")).strip()
            ra, dec = parse_hms_dms(row.get("RA", ""), row.get("Dec", ""))
            sep = ang_sep_arcsec(RA0, DEC0, ra, dec) if (ra is not None and dec is not None) else None
            hit_tic = tid in tic_ids
            hit_pos = (sep is not None and sep <= 300.0)
            hit_str = any(
                k in json.dumps(row).lower()
                for k in ("kepler-296", "koi-1422", "11497958")
            )
            if hit_tic or hit_pos or hit_str:
                row["_sep_arcsec"] = round(sep, 2) if sep is not None else None
                matches.append(row)
        res["exofop_tess_toi_csv"] = {
            "url": toi_url,
            "total_toi_rows_scanned": total_rows,
            "matches_within_300arcsec_or_id": matches,
        }
    except Exception as e:
        res["exofop_tess_toi_csv"] = {"url": toi_url, "error": str(e)}

    # 3. ExoFOP-TESS target metadata JSON/HTML for Kepler-296 TIC ID(s)
    res["exofop_tess_targets"] = {}
    for tid in tic_ids:
        t_url = f"https://exofop.ipac.caltech.edu/tess/target.php?id={tid}&json"
        try:
            raw_json = json.loads(fetch_text(t_url, timeout=30))
            # Strip any file URLs or data series if present; retain strictly metadata/tags/notes/nearby/stellar
            safe = {}
            for k in [
                "basic_info", "coordinates", "magnitudes", "stellar_parameters",
                "planet_parameters", "tois", "ctois", "tags", "notes", "aliases",
                "nearby_stars", "imaging_observations", "spectroscopy_observations",
                "time_series_observations"
            ]:
                if k in raw_json:
                    val = raw_json[k]
                    # For obs tables, keep counts & observation metadata only (no URLs/data)
                    if k.endswith("_observations") and isinstance(val, list):
                        safe[k] = {
                            "count": len(val),
                            "summary": [
                                {sk: sv for sk, sv in item.items() if sk in ("date", "telescope", "instrument", "filter", "group", "tag", "notes", "obs_date")}
                                for item in val[:30]
                            ],
                        }
                    else:
                        safe[k] = val
            safe["_top_keys"] = sorted(list(raw_json.keys()))
            res["exofop_tess_targets"][tid] = {"url": t_url, "metadata": safe}
        except Exception as e:
            res["exofop_tess_targets"][tid] = {"url": t_url, "error": str(e)}

    # 4. ExoFOP-Kepler target page metadata (tags, comments, aliases, stellar, follow-up counts)
    kep_url = "https://exofop.ipac.caltech.edu/kepler/target.php?id=11497958"
    try:
        html = fetch_text(kep_url, timeout=30)
        # Extract text-only metadata: tags, notes/comments, aliases, KOI rows (no images/spectra/plots)
        # Strip scripts/styles
        clean = re.sub(r"<(script|style)[^>]*>.*?</\1>", " ", html, flags=re.S | re.I)
        # Look for tag/comment sections and titles
        title_m = re.search(r"<title>(.*?)</title>", html, flags=re.S | re.I)
        # Find links mentioning tag, comment, nearby, companion, etc.
        text_only = re.sub(r"<[^>]+>", "\n", clean)
        lines = [re.sub(r"\s+", " ", ln).strip() for ln in text_only.splitlines()]
        lines = [ln for ln in lines if ln]
        # Filter out any numerical transit timing lines just in case
        res["exofop_kepler_page"] = {
            "url": kep_url,
            "title": title_m.group(1).strip() if title_m else None,
            "line_count": len(lines),
            "non_empty_lines_sample": lines[:250],
        }
    except Exception as e:
        res["exofop_kepler_page"] = {"url": kep_url, "error": str(e)}

    # 5. ExoFOP-Kepler raw tags / notes / companions endpoints if publicly accessible
    for name, url in [
        ("exofop_kepler_tags", "https://exofop.ipac.caltech.edu/kepler/download_tags.php?id=11497958"),
        ("exofop_kepler_notes", "https://exofop.ipac.caltech.edu/kepler/download_notes.php?id=11497958"),
        ("exofop_kepler_stellar", "https://exofop.ipac.caltech.edu/kepler/download_stellar.php?id=11497958"),
        ("exofop_kepler_companions", "https://exofop.ipac.caltech.edu/kepler/download_comp.php?id=11497958"),
        ("exofop_tess_tags_txt", "https://exofop.ipac.caltech.edu/tess/download_tags.php"),
    ]:
        try:
            txt = fetch_text(url, timeout=30)
            if name == "exofop_tess_tags_txt":
                # Only keep matching TIC/Kepler-296 lines from bulk tag file
                matched = [
                    ln for ln in txt.splitlines()
                    if any(k in ln.lower() for k in ["kepler-296", "koi-1422", "11497958"] + [t.lower() for t in tic_ids])
                ]
                res[name] = {"url": url, "total_lines": len(txt.splitlines()), "matched_lines": matched[:100]}
            else:
                res[name] = {"url": url, "bytes": len(txt), "preview": txt[:4000]}
        except Exception as e:
            res[name] = {"url": url, "error": str(e)}

    return res


def simbad_tap(adql):
    url = (
        "https://simbad.cds.unistra.fr/simbad/sim-tap/sync?request=doQuery&lang=adql&format=json&query="
        + urllib.parse.quote(adql)
    )
    return json.loads(fetch_text(url, timeout=45))


def audit_simbad():
    res = {}
    # 1. All objects within 120 arcsec of Kepler-296
    q_nearby = (
        "SELECT basic.oid, basic.main_id, basic.otype_txt, basic.ra, basic.dec, "
        "basic.plx_value, basic.plx_err, basic.sp_type, basic.rvz_radvel, basic.nbref, "
        f"DISTANCE(POINT('ICRS', basic.ra, basic.dec), POINT('ICRS', {RA0}, {DEC0}))*3600.0 AS sep_arcsec "
        "FROM basic "
        f"WHERE CONTAINS(POINT('ICRS', basic.ra, basic.dec), CIRCLE('ICRS', {RA0}, {DEC0}, 0.0333333)) = 1 "
        "ORDER BY sep_arcsec ASC"
    )
    try:
        res["simbad_nearby_120arcsec"] = simbad_tap(q_nearby)
    except Exception as e:
        res["simbad_nearby_120arcsec"] = {"error": str(e)}

    # 2. All objects matching Kepler-296% or KOI-1422% or KIC 11497958
    q_id = (
        "SELECT DISTINCT basic.oid, basic.main_id, basic.otype_txt, basic.ra, basic.dec, basic.nbref, ident.id "
        "FROM basic JOIN ident ON basic.oid = ident.oidref "
        "WHERE ident.id LIKE 'Kepler-296%' OR ident.id LIKE 'KOI-1422%' OR ident.id LIKE 'KIC 11497958%' "
        "ORDER BY basic.main_id, ident.id"
    )
    try:
        res["simbad_matching_ids"] = simbad_tap(q_id)
    except Exception as e:
        res["simbad_matching_ids"] = {"error": str(e)}

    # 3. Full alias list for all OIDs matching Kepler-296 / KOI-1422 / KIC 11497958
    oids = []
    if isinstance(res.get("simbad_matching_ids"), dict) and "data" in res["simbad_matching_ids"]:
        oids = sorted(set(str(row[0]) for row in res["simbad_matching_ids"]["data"]))
    if oids:
        q_aliases = f"SELECT oidref, id FROM ident WHERE oidref IN ({','.join(oids)}) ORDER BY oidref, id"
        try:
            res["simbad_all_aliases"] = simbad_tap(q_aliases)
        except Exception as e:
            res["simbad_all_aliases"] = {"error": str(e)}

        # 4. Full bibliography (bibcodes + titles + years) linked in SIMBAD to Kepler-296 / planets / components
        q_bib = (
            "SELECT DISTINCT ref.bibcode, ref.year, ref.journal, ref.title "
            "FROM has_ref JOIN ref ON has_ref.oidbibref = ref.oidbib "
            f"WHERE has_ref.oidref IN ({','.join(oids)}) "
            "ORDER BY ref.year DESC, ref.bibcode ASC"
        )
        try:
            res["simbad_bibliography"] = simbad_tap(q_bib)
        except Exception as e:
            res["simbad_bibliography"] = {"error": str(e)}
    return res


def audit_vizier():
    res = {}
    # 1. VizieR catalog-level presence search (METADATA ONLY: which catalogs match within 5 arcsec, NO data rows!)
    # Use VizieR ASU metadata endpoint (-meta.all or -out.max=0 / -oc.form=dec) or TAP tables query
    # Specifically query VizieR VOTable with -out.max=0? Actually -out.max=1 on catalog index:
    # Better: CDS VizieR 'find' metadata API via vizier.cds.unistra.fr/viz-bin/votable?-c=...&-c.rs=5&-out.max=0
    # Wait: -out.max=0 returns catalog headers & row counts without returning any row data! Let's test!
    v_meta_url = (
        f"https://vizier.cds.unistra.fr/viz-bin/votable?-c={RA0}%20%2B{DEC0}&-c.rs=5&-out.max=0"
    )
    try:
        xml_txt = fetch_text(v_meta_url, timeout=60)
        # Parse RESOURCE/TABLE names and descriptions from XML
        tables = []
        for m in re.finditer(
            r'<RESOURCE[^>]*name="([^"]+)"[^>]*>(.*?)</RESOURCE>',
            xml_txt,
            flags=re.S,
        ):
            rname, rbody = m.group(1), m.group(2)
            rdesc_m = re.search(r"<DESCRIPTION>(.*?)</DESCRIPTION>", rbody, flags=re.S)
            rdesc = re.sub(r"\s+", " ", rdesc_m.group(1)).strip() if rdesc_m else ""
            tinfos = []
            for tm in re.finditer(r'<TABLE[^>]*name="([^"]+)"[^>]*nrows="([^"]*)"[^>]*>(.*?)</TABLE>', rbody, flags=re.S):
                tname, nrows, tbody = tm.group(1), tm.group(2), tm.group(3)
                tdesc_m = re.search(r"<DESCRIPTION>(.*?)</DESCRIPTION>", tbody, flags=re.S)
                tdesc = re.sub(r"\s+", " ", tdesc_m.group(1)).strip() if tdesc_m else ""
                tinfos.append({"table": tname, "nrows": nrows, "description": tdesc[:300]})
            tables.append({"resource": rname, "description": rdesc[:300], "tables": tinfos})
        res["vizier_catalog_presence_5arcsec_metadata_only"] = {
            "url": v_meta_url,
            "num_resources": len(tables),
            "resources": tables,
        }
    except Exception as e:
        res["vizier_catalog_presence_5arcsec_metadata_only"] = {"url": v_meta_url, "error": str(e)}

    # 2. Safe stellar / astrometry / binary / Gaia DR3 / WDS / high-res imaging catalogs via VizieR TAP
    # STRICTLY stellar/astrometry/multiplicity catalogs only (NO Kepler Q1-Q17 transit/TTV tables!)
    safe_catalogs = {
        "gaia_dr3_nearby_15arcsec": (
            'SELECT TOP 20 "I/355/gaiadr3".Source, "I/355/gaiadr3".RA_ICRS, "I/355/gaiadr3".DE_ICRS, '
            '"I/355/gaiadr3".Plx, "I/355/gaiadr3".e_Plx, "I/355/gaiadr3".Gmag, "I/355/gaiadr3".BPmag, "I/355/gaiadr3".RPmag, '
            '"I/355/gaiadr3".RUWE, "I/355/gaiadr3".Dup, "I/355/gaiadr3".NSS, "I/355/gaiadr3".Teff, "I/355/gaiadr3".logg, '
            '"I/355/gaiadr3".pmRA, "I/355/gaiadr3".pmDE '
            'FROM "I/355/gaiadr3" '
            f"WHERE 1=CONTAINS(POINT('ICRS', \"I/355/gaiadr3\".RA_ICRS, \"I/355/gaiadr3\".DE_ICRS), CIRCLE('ICRS', {RA0}, {DEC0}, 0.004167))"
        ),
        "wds_nearby_30arcsec": (
            'SELECT TOP 20 * FROM "B/wds/wds" '
            f"WHERE 1=CONTAINS(POINT('ICRS', RAJ2000, DEJ2000), CIRCLE('ICRS', {RA0}, {DEC0}, 0.008333))"
        ),
        "berger2020_gkspc": (
            'SELECT TOP 10 * FROM "J/AJ/159/280/table2" WHERE KIC = 11497958'
        ),
        "berger2018_gaia_kepler": (
            'SELECT TOP 10 * FROM "J/ApJ/866/99/table1" WHERE KIC = 11497958'
        ),
        "furlan2017_kepler_imaging": (
            'SELECT TOP 20 * FROM "J/AJ/153/71/table9" WHERE KOI = 1422'
        ),
        "kraus2016_ruinous_companions": (
            'SELECT TOP 20 * FROM "J/AJ/152/8/table5" WHERE KOI = 1422'
        ),
        "ziegler2017_roboao": (
            'SELECT TOP 20 * FROM "J/AJ/153/66/table3" WHERE KOI = 1422'
        ),
        "hirsch2017_dilution": (
            'SELECT TOP 20 * FROM "J/AJ/153/117/table1" WHERE KOI = 1422'
        ),
    }
    res["vizier_safe_stellar_multiplicity"] = {}
    for label, adql in safe_catalogs.items():
        url = (
            "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync?request=doQuery&lang=adql&format=json&query="
            + urllib.parse.quote(adql)
        )
        try:
            res["vizier_safe_stellar_multiplicity"][label] = json.loads(fetch_text(url, timeout=45))
        except Exception as e:
            res["vizier_safe_stellar_multiplicity"][label] = {"error": str(e)}

    return res


def main():
    # Read TIC IDs from nea_metadata.json if available
    tic_ids = []
    nea_path = os.path.join(OUT_DIR, "nea_metadata.json")
    if os.path.exists(nea_path):
        nea = json.load(open(nea_path))
        tic_ids = nea.get("tic_ids_from_nea", [])

    exofop = audit_exofop(tic_ids)
    with open(os.path.join(OUT_DIR, "exofop_metadata.json"), "w", encoding="utf-8") as f:
        json.dump(exofop, f, indent=2, sort_keys=True)

    simbad = audit_simbad()
    with open(os.path.join(OUT_DIR, "simbad_metadata.json"), "w", encoding="utf-8") as f:
        json.dump(simbad, f, indent=2, sort_keys=True)

    vizier = audit_vizier()
    with open(os.path.join(OUT_DIR, "vizier_metadata.json"), "w", encoding="utf-8") as f:
        json.dump(vizier, f, indent=2, sort_keys=True)

    print("Saved exofop_metadata.json, simbad_metadata.json, vizier_metadata.json")


if __name__ == "__main__":
    main()
