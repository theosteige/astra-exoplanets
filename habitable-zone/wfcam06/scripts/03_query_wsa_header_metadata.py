"""Step 3 (HEADER-ONLY / METADATA-ONLY, ZERO PIXELS, ZERO TARGET MEASUREMENTS):
Query public WSA UKIDSSDR11PLUS SQL metadata tables (Multiframe, MultiframeDetector,
CurrentAstrometry) to:
1. Find EVERY public UKIDSSDR11PLUS frame-detector whose WCS bounding box covers
   EPIC 211904757 (all frameTypes: stack, leavstack, normal, deep_stack, tile).
2. Retrieve all 4-detector WCS parameters for ALL four PRAESEPE:2_3 pawprints
   (0_0, 0_1, 1_0, 1_1) across 2006-11-19, 2006-11-20, and 2009-05-03 to rigorously
   verify the exact 4-detector focal-plane geometry and central gap.
"""

import csv
import io
import json
import math
import os
import re
import sys
import warnings
from datetime import datetime, timezone

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from net_guard import guarded_request, save_json, get_cumulative_network_bytes, check_disk_free

warnings.filterwarnings("ignore", category=FITSFixedWarning)

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW_META = os.path.join(BASE_DIR, "raw_meta")
WSA_SQL_URL = "http://wsa.roe.ac.uk:8080/wsa/WSASQL"

# Gaia DR4 (ep = 2017.5 Jyear TCB = MJD 57936.125)
RA_20175 = 130.14671082
DEC_20175 = 18.79649230
PMRA_MAS_YR = 48.278
PMDEC_MAS_YR = -92.232
MJD_20175 = 57936.125


def propagate_target(mjd: float) -> tuple[float, float, float]:
    dt_yr = (mjd - MJD_20175) / 365.25
    cosd = math.cos(math.radians(DEC_20175))
    ra = RA_20175 + (PMRA_MAS_YR * dt_yr) / (3600000.0 * cosd)
    dec = DEC_20175 + (PMDEC_MAS_YR * dt_yr) / (3600000.0)
    return ra, dec, 2017.5 + dt_yr


def wsa_sql_csv(sql: str, note: str, db: str = "UKIDSSDR11PLUS") -> list[dict]:
    r = guarded_request(
        "POST",
        WSA_SQL_URL,
        mode="HEADER_ONLY_METADATA",
        note=note,
        data={
            "database": db,
            "programmeID": "all",
            "from": "sql",
            "formaction": "freeform",
            "sqlstmt": sql,
            "rows": "5000",
            "timeout": "90",
            "format": "CSV",
            "compress": "NONE",
            "emailAddress": "",
        },
        timeout=90,
    )
    r.raise_for_status()
    txt = r.text
    if "SQL Error" in txt:
        m = re.search(r"SQL Error:.*?</p>", txt, flags=re.S | re.I)
        raise RuntimeError(f"WSA SQL Error: {m.group(0) if m else txt[:500]}")
    links = re.findall(r'href=["\']([^"\']*\.csv[^"\']*)["\']', txt, flags=re.I)
    if not links:
        raise RuntimeError(f"No CSV link in WSA SQL response: {txt[:800]}")
    c_url = links[0]
    if not c_url.startswith("http"):
        c_url = "http://wsa.roe.ac.uk:8080" + (c_url if c_url.startswith("/") else "/wsa/" + c_url)
    r_csv = guarded_request("GET", c_url, mode="HEADER_ONLY_METADATA", note=f"Fetch CSV: {note}", timeout=60)
    r_csv.raise_for_status()
    raw_lines = [ln for ln in r_csv.text.splitlines() if ln.strip()]
    if not raw_lines:
        return []
    first_data_idx = 0
    for i, ln in enumerate(raw_lines):
        if not ln.startswith("#"):
            first_data_idx = i
            break
    if first_data_idx > 0:
        hdr_line = raw_lines[first_data_idx - 1].lstrip("#").strip()
        if "," in hdr_line and len(hdr_line.split(",")) == len(raw_lines[first_data_idx].split(",")):
            csv_text = hdr_line + "\n" + "\n".join(raw_lines[first_data_idx:])
        else:
            csv_text = "\n".join(raw_lines[first_data_idx:])
    else:
        csv_text = "\n".join(raw_lines)
    reader = csv.DictReader(io.StringIO(csv_text))
    return [{k.strip(): (v.strip() if isinstance(v, str) else v) for k, v in row.items() if k is not None} for row in reader]


def wcs_from_wsa_row(r: dict) -> WCS:
    wh = fits.Header()
    wh["NAXIS"] = 2
    wh["NAXIS1"] = int(float(r["axis1Length"]))
    wh["NAXIS2"] = int(float(r["axis2Length"]))
    wh["CTYPE1"] = r["cTypeX"].strip()
    wh["CTYPE2"] = r["cTypeY"].strip()
    wh["CRPIX1"] = float(r["crPixX"])
    wh["CRPIX2"] = float(r["crPixY"])
    wh["CRVAL1"] = float(r["crValX"])
    wh["CRVAL2"] = float(r["crValY"])
    wh["CD1_1"] = float(r["cd11"])
    wh["CD1_2"] = float(r["cd12"])
    wh["CD2_1"] = float(r["cd21"])
    wh["CD2_2"] = float(r["cd22"])
    for k_src, k_dst in (("pv21", "PV2_1"), ("pv22", "PV2_2"), ("pv23", "PV2_3")):
        val = r.get(k_src, "")
        if val not in ("", None) and abs(float(val)) < 1e7:
            wh[k_dst] = float(val)
    wh["RADESYS"] = "ICRS"
    return WCS(wh)


def eval_row(r: dict) -> dict:
    mjd = float(r["mjdObs"])
    ra_ep, dec_ep, jyr = propagate_target(mjd)
    w = wcs_from_wsa_row(r)
    nx = int(float(r["axis1Length"]))
    ny = int(float(r["axis2Length"]))
    x_pix, y_pix = w.all_world2pix(ra_ep, dec_ep, 1)
    x_pix, y_pix = float(x_pix), float(y_pix)
    inside = (1.0 <= x_pix <= nx) and (1.0 <= y_pix <= ny)

    ra0, dec0 = w.all_pix2world(x_pix, y_pix, 1)
    rax, decx = w.all_pix2world(x_pix + 1.0, y_pix, 1)
    ray, decy = w.all_pix2world(x_pix, y_pix + 1.0, 1)
    cosd = math.cos(math.radians(float(dec0)))
    sx = math.hypot((float(rax) - float(ra0)) * cosd, float(decx) - float(dec0)) * 3600.0
    sy = math.hypot((float(ray) - float(ra0)) * cosd, float(decy) - float(dec0)) * 3600.0
    pixscale = 0.5 * (sx + sy)
    margin_pix = min(x_pix - 1.0, nx - x_pix, y_pix - 1.0, ny - y_pix)
    margin_as = margin_pix * pixscale

    seeing_pix = float(r["seeing"]) if r.get("seeing") not in ("", None) else -1.0
    seeing_as = seeing_pix * pixscale if seeing_pix > 0 else -1.0

    def fval(k, default=-999.0):
        try:
            v = float(r.get(k, default))
            return default if abs(v) > 1e8 else v
        except Exception:
            return default

    return {
        "multiframeID": int(r["multiframeID"]),
        "extNum": int(r["extNum"]),
        "camNum": int(r["camNum"]),
        "deviceID": r.get("deviceID", ""),
        "fileName": r["fileName"],
        "frameType": r["frameType"],
        "filt": r["filterName"],
        "utDate": r["utDate"],
        "dateObs": r["dateObs"],
        "mjdObs": round(mjd, 6),
        "epoch_jyr": round(jyr, 5),
        "expTime": fval("expTime"),
        "totalExpTime": fval("totalExpTime"),
        "nuStep": int(float(r.get("nuStep", 1))),
        "njitter": int(float(r.get("njitter", 1))),
        "object": r["object"],
        "project": r["project"],
        "obsNum": int(float(r.get("obsNum", 0))),
        "grpNum": int(float(r.get("grpNum", 0))),
        "amStart": round(fval("amStart"), 4),
        "z7": round(fval("z7"), 1),
        "z8": round(fval("z8"), 1),
        "deprecated": int(float(r.get("deprecated", 0))),
        "detDep": int(float(r.get("detDep", 0))),
        "nx": nx,
        "ny": ny,
        "pixscale_as": round(pixscale, 5),
        "seeing_pix": round(seeing_pix, 4),
        "seeing_arcsec": round(seeing_as, 4),
        "avStellarEll": round(fval("avStellarEll"), 4),
        "skyLevel": round(fval("skyLevel"), 2),
        "skyNoise": round(fval("skyNoise"), 2),
        "avSaturLevel": round(fval("avSaturLevel"), 1),
        "photZPCat": round(fval("photZPCat"), 4),
        "abSatMag": round(fval("abSatMag"), 3),
        "abMagLim": round(fval("abMagLim"), 3),
        "stdCRms_as": round(fval("stdCRms"), 4),
        "numRms": int(float(r.get("numRms", 0))),
        "x_pix_1idx": round(x_pix, 3),
        "y_pix_1idx": round(y_pix, 3),
        "edge_margin_pix": round(margin_pix, 2),
        "edge_margin_arcsec": round(margin_as, 2),
        "inside": inside,
        "wcs": {
            "cTypeX": r["cTypeX"], "cTypeY": r["cTypeY"],
            "crPixX": float(r["crPixX"]), "crPixY": float(r["crPixY"]),
            "crValX": float(r["crValX"]), "crValY": float(r["crValY"]),
            "cd11": float(r["cd11"]), "cd12": float(r["cd12"]),
            "cd21": float(r["cd21"]), "cd22": float(r["cd22"]),
            "pv21": float(r["pv21"]), "pv23": float(r["pv23"]),
            "minRa": float(r["minRa"]), "maxRa": float(r["maxRa"]),
            "minDec": float(r["minDec"]), "maxDec": float(r["maxDec"]),
        },
    }


SELECT_CLAUSE = (
    "SELECT m.multiframeID, m.fileName, m.frameType, m.filterName, m.utDate, m.dateObs, "
    "m.mjdObs, m.expTime, m.nuStep, m.njitter, m.object, m.project, m.obsNum, m.grpNum, "
    "m.amStart, m.z7, m.z8, m.deprecated, "
    "d.extNum, d.camNum, d.deviceID, d.axis1Length, d.axis2Length, d.pixelScale, d.gain, "
    "d.skyLevel, d.skyNoise, d.seeing, d.avStellarEll, d.avSaturLevel, d.photZPCat, "
    "d.totalExpTime, d.abMagLim, d.abSatMag, d.deprecated AS detDep, "
    "a.cTypeX, a.cTypeY, a.crPixX, a.crPixY, a.crValX, a.crValY, "
    "a.cd11, a.cd12, a.cd21, a.cd22, a.pv21, a.pv22, a.pv23, a.stdCRms, a.numRms, "
    "a.centralRa, a.centralDec, a.minRa, a.maxRa, a.minDec, a.maxDec "
    "FROM Multiframe AS m "
    "JOIN MultiframeDetector AS d ON m.multiframeID = d.multiframeID "
    "JOIN CurrentAstrometry AS a ON d.multiframeID = a.multiframeID AND d.extNum = a.extNum "
)


def main():
    print("=== STEP 3: WSA UKIDSSDR11PLUS EXACT HEADER-ONLY WCS & QUALITY AUDIT ===", flush=True)
    check_disk_free()

    # Query A: EVERY UKIDSSDR11PLUS frame-detector near target using indexed raBase (hours!) & decBase (deg)
    # 130.1467 deg = 8.67645 hours; +/-0.045 hours = +/-0.675 deg covers all 4 detectors & pawprints!
    ra_hr = RA_20175 / 15.0
    sql_hits = (
        SELECT_CLAUSE
        + f"WHERE m.raBase BETWEEN {ra_hr - 0.045:.5f} AND {ra_hr + 0.045:.5f} "
        + f"AND m.decBase BETWEEN {DEC_20175 - 0.65:.4f} AND {DEC_20175 + 0.65:.4f} "
        + f"AND a.minRa <= {RA_20175 + 0.01:.6f} AND a.maxRa >= {RA_20175 - 0.01:.6f} "
        + f"AND a.minDec <= {DEC_20175 + 0.01:.6f} AND a.maxDec >= {DEC_20175 - 0.01:.6f} "
        + "AND m.frameType NOT LIKE '%conf%' "
        + "ORDER BY m.mjdObs, m.frameType, d.extNum"
    )
    rows_hits = wsa_sql_csv(sql_hits, note="WSA UKIDSSDR11PLUS all frames covering target coordinates")
    print(f"Query A (target box): {len(rows_hits)} candidate frame-detector rows", flush=True)

    # Save raw CSV receipt
    if rows_hits:
        with open(os.path.join(RAW_META, "wsa_dr11plus_target_candidates.csv"), "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows_hits[0].keys()))
            w.writeheader()
            w.writerows(rows_hits)

    hits = []
    near_misses = []
    for r in rows_hits:
        ev = eval_row(r)
        if ev["inside"]:
            hits.append(ev)
        else:
            near_misses.append(ev)

    print(f"\n=== EXACT WCS TARGET HITS IN UKIDSSDR11PLUS: {len(hits)} (near misses: {len(near_misses)}) ===", flush=True)
    for h in sorted(hits, key=lambda z: (z["frameType"], z["filt"], z["mjdObs"])):
        print(
            f"  HIT | mfID={h['multiframeID']} ext={h['extNum']}(CAM{h['camNum']}) | "
            f"{h['utDate']} | {h['filt']:<2s} | {h['frameType']:<10s} | "
            f"exp={h['expTime']:4.1f}s tot={h['totalExpTime']:5.1f}s nu={h['nuStep']} nj={h['njitter']} | "
            f"pix={h['pixscale_as']:.4f}\" | FWHM={h['seeing_arcsec']:.3f}\" ell={h['avStellarEll']:.3f} | "
            f"ZP={h['photZPCat']:.2f} sat={h['avSaturLevel']:.0f} abSat={h['abSatMag']:.2f} | "
            f"xy=({h['x_pix_1idx']:.1f},{h['y_pix_1idx']:.1f})/{h['nx']} marg={h['edge_margin_arcsec']:.1f}\" | "
            f"{h['object']} ({h['project']}) dep={h['deprecated']}/{h['detDep']}",
            flush=True,
        )

    # Query B: Complete 4-detector geometry proof for ALL Praesepe:2_3:% stacks/leavstacks (indexed on raBase/decBase)
    sql_p23 = (
        SELECT_CLAUSE
        + f"WHERE m.raBase BETWEEN {ra_hr - 0.03:.5f} AND {ra_hr + 0.03:.5f} "
        + f"AND m.decBase BETWEEN {DEC_20175 - 0.30:.4f} AND {DEC_20175 + 0.35:.4f} "
        + "AND m.object LIKE 'Praesepe:2_3:%' "
        + "AND m.frameType IN ('stack', 'leavstack') "
        + "ORDER BY m.object, m.mjdObs, d.extNum"
    )
    rows_p23 = wsa_sql_csv(sql_p23, note="WSA UKIDSSDR11PLUS all 4-detector stacks for Praesepe:2_3:*")
    print(f"\nQuery B (all Praesepe:2_3:* 4-detector stacks/leavstacks): {len(rows_p23)} rows", flush=True)
    if rows_p23:
        with open(os.path.join(RAW_META, "wsa_dr11plus_praesepe_2_3_stacks.csv"), "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows_p23[0].keys()))
            w.writeheader()
            w.writerows(rows_p23)

    p23_summary = {}
    for r in rows_p23:
        ev = eval_row(r)
        key = f"{ev['object']}|{ev['utDate']}|{ev['filt']}|{ev['frameType']}"
        entry = p23_summary.setdefault(key, {
            "object": ev["object"],
            "utDate": ev["utDate"],
            "filt": ev["filt"],
            "frameType": ev["frameType"],
            "multiframeID": ev["multiframeID"],
            "hit_cam": None,
            "best_margin_arcsec": -1e9,
            "best_cam": None,
            "cams": {},
        })
        entry["cams"][f"cam{ev['camNum']}"] = {
            "extNum": ev["extNum"],
            "inside": ev["inside"],
            "x_pix_1idx": ev["x_pix_1idx"],
            "y_pix_1idx": ev["y_pix_1idx"],
            "edge_margin_arcsec": ev["edge_margin_arcsec"],
            "seeing_arcsec": ev["seeing_arcsec"],
            "ra_range": [round(ev["wcs"]["minRa"], 5), round(ev["wcs"]["maxRa"], 5)],
            "dec_range": [round(ev["wcs"]["minDec"], 5), round(ev["wcs"]["maxDec"], 5)],
        }
        if ev["edge_margin_arcsec"] > entry["best_margin_arcsec"]:
            entry["best_margin_arcsec"] = ev["edge_margin_arcsec"]
            entry["best_cam"] = ev["camNum"]
        if ev["inside"]:
            entry["hit_cam"] = ev["camNum"]

    print("\n=== COMPLETE 4-PAWPRINT x 4-DETECTOR PROOF (PRAESEPE:2_3:*) ===", flush=True)
    for k, e in sorted(p23_summary.items()):
        tag = f"HIT CAM{e['hit_cam']}" if e["hit_cam"] else f"GAP (nearest CAM{e['best_cam']}, {e['best_margin_arcsec']:+.1f}\")"
        print(f"  {e['object']:<16s} | {e['utDate']} | {e['filt']:<2s} | {e['frameType']:<9s} | mfID={e['multiframeID']} | {tag}", flush=True)

    out = {
        "mode": "HEADER_ONLY_METADATA",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target_hits_count": len(hits),
        "target_hits": hits,
        "near_misses_count": len(near_misses),
        "praesepe_2_3_4det_proof": p23_summary,
        "cumulative_network_bytes": get_cumulative_network_bytes(),
    }
    out_path = os.path.join(RAW_META, "03_wsa_dr11plus_header_geometry.json")
    sha = save_json(out_path, out)
    print(f"\nSaved {out_path} (sha256={sha}, cum_net={out['cumulative_network_bytes']} B)", flush=True)


if __name__ == "__main__":
    main()
