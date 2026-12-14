#!/usr/bin/env python3
"""Step 2b: Strictly METADATA-ONLY probe of:
1) ExoFOP raw JSON structure for TIC 435198528 (inspect raw keys for files/tags)
2) NExScI NEID TAP (neidl2 schema + observation counts for LP 462-27 + top public NEID M-dwarf/stellar targets, NO RVs!)
3) CADC SPIRou public download & FITS header inspection on a KNOWN POSITIVE CONTROL (Gl 876 / GJ 15 A) ONLY — ZERO GJ 4333 RVs touched!
4) VizieR catalog metadata search for published SPIRou, SOPHIE, HARPS-N/GAPS, IRD, HPF, EXPRES, MAROON-X, NEID RV tables."""
import io
import json
import re
from datetime import datetime, timezone
from pathlib import Path
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent.parent
REPORTS = ROOT / "reports"
LOGS = ROOT / "logs"

NEID_TAP = "https://neid.ipac.caltech.edu/TAP/sync"
CADC_TAP = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
VIZIER_TAP = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"

RA_LP = 350.40604
DEC_LP = 17.29039


def check_exofop_raw():
    print("=== 1. EXOFOP RAW KEYS FOR TIC 435198528 ===", flush=True)
    r = requests.get("https://exofop.ipac.caltech.edu/tess/target.php?id=435198528&json", timeout=20)
    d = r.json()
    print("Top keys:", list(d.keys()), flush=True)
    print("files raw:", json.dumps(d.get("files", []), indent=2)[:800], flush=True)
    print("tags raw:", json.dumps(d.get("tags", []), indent=2)[:400], flush=True)
    print("notes raw:", json.dumps(d.get("notes", []), indent=2)[:400], flush=True)
    return {k: d.get(k) for k in ["basic_info", "tois", "ctois", "tags", "notes", "files", "spectroscopy", "imaging"]}


def probe_neid_tap():
    print("\n=== 2. NEID TAP (neidl2) METADATA-ONLY PROBE ===", flush=True)
    out = {}
    # Get columns of neidl2
    q_cols = "SELECT column_name, datatype, description FROM tap_schema.columns WHERE table_name = 'neidl2'"
    r = requests.get(NEID_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_cols}, timeout=25)
    if r.status_code == 200:
        cdf = pd.read_csv(io.BytesIO(r.content))
        out["neidl2_columns"] = cdf["column_name"].tolist()
        print(f"neidl2 has {len(cdf)} columns: {cdf['column_name'].tolist()[:40]}", flush=True)
        # Check for LP 462-27 near RA/Dec (metadata only: object, obsdate, exptime, qprog, l2filename)
        ra_col = next((c for c in cdf["column_name"] if c.lower() in ("ra", "qra", "objra", "targra")), None)
        dec_col = next((c for c in cdf["column_name"] if c.lower() in ("dec", "qdec", "objdec", "targdec")), None)
        obj_col = next((c for c in cdf["column_name"] if c.lower() in ("object", "qobject", "target", "starname")), None)
        print(f"Detected cols: ra={ra_col}, dec={dec_col}, obj={obj_col}", flush=True)
        if ra_col and dec_col:
            q_lp = (
                f"SELECT TOP 200 * FROM neidl2 "
                f"WHERE {ra_col} BETWEEN {RA_LP-0.06:.4f} AND {RA_LP+0.06:.4f} "
                f"AND {dec_col} BETWEEN {DEC_LP-0.06:.4f} AND {DEC_LP+0.06:.4f}"
            )
            # Only fetch metadata cols (exclude any rv/ccf columns!)
            meta_cols = [c for c in cdf["column_name"] if not re.search(r"rv|ccf|vel|bis|fwhm", c, re.I)]
            q_lp = (
                f"SELECT {', '.join(meta_cols[:25])} FROM neidl2 "
                f"WHERE {ra_col} BETWEEN {RA_LP-0.06:.4f} AND {RA_LP+0.06:.4f} "
                f"AND {dec_col} BETWEEN {DEC_LP-0.06:.4f} AND {DEC_LP+0.06:.4f}"
            )
            r2 = requests.get(NEID_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_lp}, timeout=25)
            if r2.status_code == 200:
                df_lp = pd.read_csv(io.BytesIO(r2.content))
                out["lp462_27_neid_count"] = int(len(df_lp))
                print(f"NEID neidl2 near LP 462-27: {len(df_lp)} rows", flush=True)
                if len(df_lp):
                    print(df_lp.head(5).to_string(), flush=True)
            else:
                print(f"NEID LP query HTTP {r2.status_code}: {r2.text[:200]}", flush=True)

            # Also count total public neidl2 stellar observations & top observed targets (metadata only!)
            q_tot = f"SELECT COUNT(*) AS n_tot FROM neidl2"
            rt = requests.get(NEID_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_tot}, timeout=25)
            if rt.status_code == 200:
                print("NEID neidl2 total rows:", rt.text.strip().replace("\n", " | "), flush=True)
            if obj_col:
                q_top = f"SELECT TOP 40 {obj_col}, COUNT(*) AS n_obs, MIN({ra_col}) AS ra, MIN({dec_col}) AS dec FROM neidl2 WHERE {obj_col} IS NOT NULL GROUP BY {obj_col} ORDER BY n_obs DESC"
                rtop = requests.get(NEID_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_top}, timeout=30)
                if rtop.status_code == 200:
                    tdf = pd.read_csv(io.BytesIO(rtop.content))
                    out["neid_top_targets"] = tdf.to_dict(orient="records")
                    print("NEID top 25 public targets:\n", tdf.head(25).to_string(index=False), flush=True)
                else:
                    print(f"NEID top HTTP {rtop.status_code}: {rtop.text[:200]}", flush=True)
    else:
        out["err"] = f"http_{r.status_code}: {r.text[:200]}"
        print(out["err"], flush=True)
    return out


def probe_cadc_spirou_positive_control_schema():
    """Inspect ONE public SPIRou v.fits and t.fits header on KNOWN POSITIVE CONTROL Gl 15 A (GX And) — NOT GJ 4333!"""
    print("\n=== 3. CADC SPIRou SCHEMA CHECK ON POSITIVE CONTROL (GL15A) ===", flush=True)
    out = {}
    q = (
        "SELECT TOP 10 o.obsID, o.target_name, p.productID, p.dataRelease, a.uri, a.contentLength "
        "FROM caom2.Observation AS o "
        "JOIN caom2.Plane AS p ON o.obsID = p.obsID "
        "JOIN caom2.Artifact AS a ON p.planeID = a.planeID "
        "WHERE o.collection = 'CFHT' AND o.instrument_name = 'SPIRou' "
        "AND (o.target_name LIKE '%GL15A%' OR o.target_name LIKE '%GJ15A%' OR o.target_name LIKE '%Gl15A%') "
        "AND (a.uri LIKE '%v.fits' OR a.uri LIKE '%t.fits') "
        "AND p.dataRelease <= '2026-12-13'"
    )
    r = requests.get(CADC_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=25)
    if r.status_code != 200:
        print(f"CADC GL15A query HTTP {r.status_code}: {r.text[:200]}", flush=True)
        return {"http": r.status_code}
    df = pd.read_csv(io.BytesIO(r.content))
    print(f"Found {len(df)} GL15A v/t.fits artifacts:\n", df.to_string(index=False), flush=True)
    if len(df) == 0:
        return {"empty": True}

    # Test anonymous Range request on ONE v.fits and ONE t.fits on GL15A via CADC datalink / files endpoint
    from astropy.io import fits
    for suffix in ["v.fits", "t.fits"]:
        sub = df[df["uri"].str.endswith(suffix)]
        if len(sub) == 0:
            continue
        uri = str(sub.iloc[0]["uri"])
        # CADC file URL: https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/raven/files/cadc:CFHT/...
        url = f"https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/raven/files/{uri}"
        try:
            rr = requests.get(url, headers={"Range": "bytes=0-115199"}, timeout=25, allow_redirects=True)
            print(f"  {suffix} Range GET {url} -> HTTP {rr.status_code}, bytes={len(rr.content)}", flush=True)
            if rr.status_code in (200, 206):
                # Parse FITS primary header cards from raw bytes
                buf = rr.content
                # Find END card
                hdr = fits.Header.fromstring(buf[:min(len(buf), 2880 * 25)].decode("ascii", errors="ignore"))
                interesting = {k: str(hdr[k]) for k in hdr.keys()
                               if any(tok in k.upper() for tok in ["RV", "CCF", "BJD", "MJD", "BERV", "DRIFT", "FWHM", "BIS", "SNR", "APERO", "DRS", "VERSION", "OBJ", "MASK", "CONTRAST", "LBL"])}
                out[suffix] = {"http": rr.status_code, "uri": uri, "n_cards": len(hdr), "interesting_keys": interesting}
                print(f"  {suffix} interesting header keys ({len(interesting)}):", json.dumps(interesting, indent=2)[:1200], flush=True)
            else:
                out[suffix] = {"http": rr.status_code, "preview": rr.text[:200]}
        except Exception as e:
            out[suffix] = {"err": str(e)}
            print(f"  {suffix} ERR: {e}", flush=True)
    return out


def probe_cadc_spirou_all_targets_summary():
    """Metadata-only summary of ALL public CFHT SPIRou targets with >= 30 nights (to see scope for broader campaign + positive controls!)."""
    print("\n=== 4. CADC SPIRou ALL PUBLIC TARGETS (>= 30 obs) SUMMARY ===", flush=True)
    q = (
        "SELECT o.target_name, COUNT(DISTINCT o.obsID) AS n_obs, "
        "MIN(p.time_bounds_lower) AS mjd_min, MAX(p.time_bounds_upper) AS mjd_max, "
        "AVG(p.position_bounds_samples_ra) AS ra_approx "
        "FROM caom2.Observation AS o "
        "JOIN caom2.Plane AS p ON o.obsID = p.obsID "
        "WHERE o.collection = 'CFHT' AND o.instrument_name = 'SPIRou' "
        "AND p.productID LIKE '%v' AND p.dataRelease <= '2026-12-13' "
        "GROUP BY o.target_name HAVING COUNT(DISTINCT o.obsID) >= 30 "
        "ORDER BY n_obs DESC"
    )
    # Simpler query without position_bounds_samples_ra (not standard CAOM2 col)
    q = (
        "SELECT o.target_name, COUNT(DISTINCT o.obsID) AS n_obs, "
        "MIN(p.time_bounds_lower) AS mjd_min, MAX(p.time_bounds_upper) AS mjd_max "
        "FROM caom2.Observation AS o "
        "JOIN caom2.Plane AS p ON o.obsID = p.obsID "
        "WHERE o.collection = 'CFHT' AND o.instrument_name = 'SPIRou' "
        "AND p.productID LIKE '%v' AND p.dataRelease <= '2026-12-13' "
        "GROUP BY o.target_name HAVING COUNT(DISTINCT o.obsID) >= 30 "
        "ORDER BY n_obs DESC"
    )
    try:
        r = requests.get(CADC_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=45)
        if r.status_code == 200:
            df = pd.read_csv(io.BytesIO(r.content))
            df["span_d"] = df["mjd_max"] - df["mjd_min"]
            df.to_csv(REPORTS / "cadc_spirou_public_vfits_inventory.csv", index=False)
            print(f"CADC SPIRou public v.fits targets (>=30 obs): {len(df)} targets!", flush=True)
            print(df.head(35).to_string(index=False), flush=True)
            return {"n_targets_ge30": int(len(df)), "top30": df.head(30).to_dict(orient="records")}
        else:
            print(f"CADC summary HTTP {r.status_code}: {r.text[:250]}", flush=True)
            return {"http": r.status_code, "preview": r.text[:200]}
    except Exception as e:
        print(f"CADC summary ERR: {e}", flush=True)
        return {"err": str(e)}


def probe_vizier_published_ir_northern_catalogs():
    """Search VizieR catalog directory (metadata only) for major SPIRou / SOPHIE / HARPS-N / IRD / HPF / EXPRES / NEID / MAROON-X RV catalogs."""
    print("\n=== 5. VIZIER PUBLISHED IR & NORTHERN RV CATALOG METADATA ===", flush=True)
    known_cats = [
        ("Heidari24_SOPHIE_Mdwarf", "J/A+A/681/A55"),
        ("Hobson24_SOPHIE_Mdwarf", "J/A+A/688/A216"),
        ("Fouque23_SPIRou_Prot", "J/MNRAS/520/4428"),
        ("Donati23_SPIRou_SLS", "J/MNRAS/525/455"),
        ("Cristofari23_SPIRou", "J/MNRAS/526/5648"),
        ("OuldElhkim23_SPIRou", "J/A+A/675/A187"),
        ("Cadieux22_SPIRou_TOI1452", "J/AJ/164/96"),
        ("Pinamonti22_HADES_HARPSN", "J/A+A/664/A65"),
        ("Maldonado20_HADES_HARPSN", "J/A+A/644/A68"),
        ("Harakawa22_IRD", "J/PASJ/74/904"),
        ("Lubin24_NEID_HIRES", "J/AJ/168/196"),
        ("GAPS_HARPSN_Bonomo23", "J/A+A/677/A33"),
    ]
    found = {}
    for lbl, cat in known_cats:
        try:
            r = requests.get(
                "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
                params={"-source": cat, "-out.meta": "h", "-out.max": "1"},
                timeout=12,
            )
            tbls = sorted(set(re.findall(r"^#Table\s+([^\s:]+)", r.text, flags=re.M)))
            title = re.search(r"^#Title:\s*(.+)$", r.text, flags=re.M)
            found[lbl] = {"cat": cat, "title": title.group(1).strip()[:100] if title else "", "tables": tbls}
            print(f"  {lbl:26s} ({cat:16s}): {len(tbls)} tables | {found[lbl]['title'][:70]}", flush=True)
        except Exception as e:
            found[lbl] = {"cat": cat, "err": str(e)[:80]}
            print(f"  {lbl:26s} ({cat:16s}): ERR {str(e)[:60]}", flush=True)
    return found


def main():
    exofop = check_exofop_raw()
    neid = probe_neid_tap()
    cadc_schema = probe_cadc_spirou_positive_control_schema()
    cadc_all = probe_cadc_spirou_all_targets_summary()
    viz_cats = probe_vizier_published_ir_northern_catalogs()

    out = {
        "utc": datetime.now(timezone.utc).isoformat(),
        "exofop_raw": exofop,
        "neid_tap": neid,
        "cadc_gl15a_schema": cadc_schema,
        "cadc_spirou_all_summary": cadc_all,
        "vizier_catalogs": viz_cats,
    }
    (REPORTS / "ir_northern_metadata_map.json").write_text(json.dumps(out, indent=2, default=str))
    print("\nSaved reports/ir_northern_metadata_map.json", flush=True)


if __name__ == "__main__":
    main()
