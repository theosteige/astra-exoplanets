#!/usr/bin/env python3
"""Phase 1b: Query caom2.Observation/Plane/Artifact/DataLink for ALL 1999-2000 CFH12K
observations covering EPIC 211904757 (including 1999-02-11 476857/69/81 and 2000-05-04 531859/62/70,
plus checking nearby exposures on MJD 51220 and 51668-51669). Strictly metadata only.
"""

from __future__ import annotations

import csv
import io
import json
import sys
import urllib.parse
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from net_guard import cadc_request

CADC_TAP = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
CADC_DATALINK = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/datalink"
RA_J2000 = 130.146463
DEC_J2000 = 18.796941


def tap_query(adql: str, purpose: str) -> list[dict]:
    res = cadc_request(
        "POST",
        CADC_TAP,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
        timeout=60,
        purpose=purpose,
    )
    if res["status_code"] != 200:
        raise RuntimeError(f"CADC TAP HTTP {res['status_code']}: {res['text'][:400]}")
    rows = list(csv.DictReader(io.StringIO(res["text"])))
    if rows and any("error while writing" in str(v).lower() for v in rows[0].values()):
        raise RuntimeError(f"CADC TAP CSV write error: {res['text'][:400]}")
    return rows


def parse_datalink(xml_text: str) -> list[dict]:
    root = ET.fromstring(xml_text)
    fields = []
    for f in root.iter():
        if f.tag.endswith("FIELD"):
            fields.append(f.attrib.get("name", ""))
    rows = []
    for tr in root.iter():
        if tr.tag.endswith("TR"):
            vals = [(td.text or "").strip() for td in tr if td.tag.endswith("TD")]
            if len(vals) == len(fields):
                rows.append(dict(zip(fields, vals)))
    return rows


def main() -> None:
    out: dict = {"generated_utc": datetime.now(timezone.utc).isoformat()}

    # 1. Exact caom2 strict CONTAINS query for ALL CFH12K in 1999-2000
    adql_caom = f"""
    SELECT
        o.collection, o.observationID, o.instrument_name, o.proposal_id, o.proposal_pi,
        o.target_name, o.type,
        p.productID, p.calibrationLevel, p.dataProductType,
        p.energy_bandpassName, p.time_bounds_lower, p.time_bounds_upper, p.time_exposure,
        p.position_sampleSize, p.dataRelease,
        COORD1(CENTROID(p.position_bounds)) AS cen_ra,
        COORD2(CENTROID(p.position_bounds)) AS cen_dec
    FROM caom2.Observation AS o
    JOIN caom2.Plane AS p ON o.obsID = p.obsID
    WHERE o.collection = 'CFHT'
      AND o.instrument_name LIKE 'CFH12K%'
      AND p.time_bounds_lower BETWEEN 51179.0 AND 51910.0
      AND CONTAINS(POINT('ICRS', {RA_J2000}, {DEC_J2000}), p.position_bounds) = 1
    ORDER BY p.time_bounds_lower, o.observationID, p.calibrationLevel
    """
    print("1. Querying caom2 strict CONTAINS for all 1999-2000 CFH12K...")
    strict_rows = tap_query(adql_caom, "caom2_cfh12k_strict")
    out["caom2_strict_contains"] = strict_rows
    for r in strict_rows:
        print(
            f"  obs={r['observationID']} prod={r['productID']} cal={r['calibrationLevel']} "
            f"filt={r['energy_bandpassName']} exp={r['time_exposure']}s mjd={r['time_bounds_lower']} "
            f"tgt={r['target_name']} prop={r['proposal_id']} pi={r['proposal_pi']} "
            f"cen=({float(r['cen_ra']):.5f},{float(r['cen_dec']):.5f})"
        )

    # 2. Check ALL CFH12K exposures on MJD 51219-51222 (Feb 1999) and 51667-51670 (May 2000) within 1.0 deg
    adql_nearby = f"""
    SELECT
        o.observationID, o.proposal_id, o.proposal_pi, o.target_name,
        p.productID, p.calibrationLevel, p.energy_bandpassName,
        p.time_bounds_lower, p.time_exposure,
        COORD1(CENTROID(p.position_bounds)) AS cen_ra,
        COORD2(CENTROID(p.position_bounds)) AS cen_dec
    FROM caom2.Observation AS o
    JOIN caom2.Plane AS p ON o.obsID = p.obsID
    WHERE o.collection = 'CFHT'
      AND o.instrument_name LIKE 'CFH12K%'
      AND ((p.time_bounds_lower BETWEEN 51219.0 AND 51222.0) OR (p.time_bounds_lower BETWEEN 51667.0 AND 51670.0))
      AND INTERSECTS(CIRCLE('ICRS', {RA_J2000}, {DEC_J2000}, 0.65), p.position_bounds) = 1
    ORDER BY p.time_bounds_lower, o.observationID, p.calibrationLevel
    """
    print("2. Querying nearby Feb 1999 & May 2000 CFH12K exposures within 0.65 deg...")
    nearby_rows = tap_query(adql_nearby, "caom2_cfh12k_nearby_runs")
    out["caom2_nearby_runs"] = nearby_rows
    print(f"Found {len(nearby_rows)} nearby run rows:")
    for r in nearby_rows:
        dra = (float(r["cen_ra"]) - RA_J2000) * 0.9467
        ddec = float(r["cen_dec"]) - DEC_J2000
        print(
            f"  obs={r['observationID']} prod={r['productID']} cal={r['calibrationLevel']} "
            f"filt={r['energy_bandpassName']} exp={r['time_exposure']}s mjd={r['time_bounds_lower']} "
            f"tgt={r['target_name']} dRA*={dra*60:+.2f}' dDec={ddec*60:+.2f}'"
        )

    # 3. Query Artifacts for all strict_rows (especially 476857/69/81 + 531859/62/70)
    obs_ids = sorted({r["observationID"] for r in strict_rows})
    in_clause = ",".join(f"'{oid}'" for oid in obs_ids)
    adql_arts = f"""
    SELECT
        o.observationID, p.productID, p.calibrationLevel, p.energy_bandpassName,
        p.time_bounds_lower, p.time_exposure,
        a.uri, a.productType, a.releaseType, a.contentType, a.contentLength, a.contentChecksum
    FROM caom2.Observation AS o
    JOIN caom2.Plane AS p ON o.obsID = p.obsID
    JOIN caom2.Artifact AS a ON p.planeID = a.planeID
    WHERE o.collection = 'CFHT'
      AND o.observationID IN ({in_clause})
    ORDER BY o.observationID, p.calibrationLevel, a.uri
    """
    print(f"3. Querying caom2.Artifact for strict obsIDs={obs_ids}...")
    arts = tap_query(adql_arts, "caom2_strict_artifacts")
    out["strict_artifacts"] = arts
    for a in arts:
        if a["productType"] in ("science", "auxiliary", "calibration", "info"):
            sz = float(a["contentLength"]) / 1e6 if a["contentLength"] else 0.0
            print(
                f"  obs={a['observationID']} prod={a['productID']} cal={a['calibrationLevel']} "
                f"type={a['productType']} uri={a['uri']} ({sz:.2f} MB)"
            )

    # 4. DataLink XML for 476857/69/81 (and 531859/62/70)
    dl = {}
    for r in strict_rows:
        did = f"ivo://cadc.nrc.ca/CFHT?{r['observationID']}/{r['productID']}"
        url = CADC_DATALINK + "?" + urllib.parse.urlencode({"ID": did})
        res = cadc_request("GET", url, timeout=45, purpose=f"datalink_{r['productID']}")
        dl[did] = parse_datalink(res["text"]) if res["status_code"] == 200 else {"http": res["status_code"]}
        print(f"  DataLink {did}: {len(dl[did])} rows")
        if isinstance(dl[did], list):
            for row in dl[did]:
                if row.get("semantics") in ("#this", "#cutout") or "soda" in str(row.get("service_def", "")).lower():
                    print(f"    {row.get('semantics')} {row.get('service_def')} {row.get('content_length')} {row.get('access_url')}")
    out["datalink_strict"] = dl

    out_p = Path("cfh2000/data/01b_caom2_detail.json")
    out_p.write_text(json.dumps(out, indent=2) + "\n")
    print(f"Saved {out_p}")


if __name__ == "__main__":
    main()
