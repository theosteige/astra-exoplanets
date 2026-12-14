#!/usr/bin/env python3
"""Phase 1: Metadata-only CADC CAOM-2 / ObsCore / DataLink reconnaissance for 1999-2000
CFHT CFH12K frames around EPIC 211904757 (NO image pixel requests).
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
TARGET_SID = 660995883467817472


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
    ns = {"v": "http://www.ivoa.net/xml/VOTable/v1.3"}
    fields = []
    for f in root.findall(".//v:TABLE/v:FIELD", ns):
        fields.append(f.attrib.get("name", ""))
    if not fields:
        # Try without namespace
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
    prev = json.loads(Path("cfh2000/data/01_metadata_recon.json").read_text()) if Path("cfh2000/data/01_metadata_recon.json").exists() else {}
    out: dict = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target": {
            "epic": 211904757,
            "tic": 175264879,
            "gaia_dr4_source_id": TARGET_SID,
            "ra_j2000": RA_J2000,
            "dec_j2000": DEC_J2000,
        },
        "gaia_field": prev.get("gaia_field", {}),
    }

    # 1. ObsCore query: all 1999-2000 CFHT CFH12K frames intersecting 0.5 deg circle around target
    adql_obs = f"""
    SELECT
        obs_collection, instrument_name, obs_id, obs_publisher_did,
        target_name, calib_level, dataproduct_type,
        s_ra, s_dec, s_fov, s_resolution, s_region,
        t_min, t_max, t_exptime, em_min, em_max,
        access_url, access_format, access_estsize
    FROM ivoa.ObsCore
    WHERE obs_collection = 'CFHT'
      AND instrument_name LIKE 'CFH12K%'
      AND t_min BETWEEN 51179.0 AND 51910.0
      AND INTERSECTS(CIRCLE('ICRS', {RA_J2000}, {DEC_J2000}, 0.50), s_region) = 1
    ORDER BY t_min, obs_id, calib_level
    """
    print("1. Querying CADC ivoa.ObsCore for 1999-2000 CFH12K within 0.50 deg...")
    obscore_rows = tap_query(adql_obs, "cadc_obscore_cfh12k")
    out["obscore_within_0p5deg"] = obscore_rows
    print(f"Found {len(obscore_rows)} ObsCore rows:")
    for r in obscore_rows:
        print(
            f"  obs={r['obs_id']} did={r['obs_publisher_did']} cal={r['calib_level']} "
            f"exp={r['t_exptime']}s mjd={r['t_min']} tgt={r['target_name']} "
            f"ra={r['s_ra']} dec={r['s_dec']} fov={r['s_fov']}"
        )

    # 2. Strict CONTAINS check on ivoa.ObsCore
    adql_contains = f"""
    SELECT obs_id, obs_publisher_did, calib_level, t_min, t_exptime, s_ra, s_dec, s_region
    FROM ivoa.ObsCore
    WHERE obs_collection = 'CFHT'
      AND instrument_name LIKE 'CFH12K%'
      AND t_min BETWEEN 51179.0 AND 51910.0
      AND CONTAINS(POINT('ICRS', {RA_J2000}, {DEC_J2000}), s_region) = 1
    ORDER BY t_min, obs_id, calib_level
    """
    print("2. Querying strict CONTAINS on ivoa.ObsCore...")
    contains_rows = tap_query(adql_contains, "cadc_obscore_cfh12k_contains")
    out["obscore_strict_contains"] = contains_rows
    print(f"Strict CONTAINS count: {len(contains_rows)}")
    for r in contains_rows:
        print(f"  CONTAINS: obs={r['obs_id']} did={r['obs_publisher_did']} cal={r['calib_level']} exp={r['t_exptime']}s")

    # 3. Also query caom2.Observation + Plane + Artifact for all obs_ids found in ObsCore
    obs_ids = sorted({r["obs_id"] for r in obscore_rows})
    if obs_ids:
        in_clause = ",".join(f"'{oid}'" for oid in obs_ids)
        adql_arts = f"""
        SELECT
            o.observationID, o.proposal_id, o.proposal_pi, o.target_name,
            p.productID, p.calibrationLevel, p.energy_bandpassName,
            p.time_bounds_lower, p.time_bounds_upper, p.time_exposure,
            a.uri, a.productType, a.releaseType, a.contentType, a.contentLength, a.contentChecksum
        FROM caom2.Observation AS o
        JOIN caom2.Plane AS p ON o.obsID = p.obsID
        JOIN caom2.Artifact AS a ON p.planeID = a.planeID
        WHERE o.collection = 'CFHT'
          AND o.observationID IN ({in_clause})
        ORDER BY o.observationID, p.calibrationLevel, a.uri
        """
        print(f"3. Querying caom2.Artifact for {len(obs_ids)} obsIDs...")
        arts = tap_query(adql_arts, "cadc_caom2_artifacts")
        out["caom2_artifacts"] = arts
        for a in arts:
            if a["productType"] in ("science", "preview", "auxiliary"):
                sz = float(a["contentLength"]) / 1e6 if a["contentLength"] else 0.0
                print(
                    f"  obs={a['observationID']} prod={a['productID']} cal={a['calibrationLevel']} "
                    f"filt={a['energy_bandpassName']} exp={a['time_exposure']}s "
                    f"type={a['productType']} uri={a['uri']} ({sz:.2f} MB)"
                )

    # 4. Query DataLink metadata (XML only, NO image pixels!) for strict-contains publisher DIDs
    dl_meta = {}
    for r in contains_rows:
        did = r["obs_publisher_did"]
        url = CADC_DATALINK + "?" + urllib.parse.urlencode({"ID": did})
        res = cadc_request("GET", url, timeout=45, purpose=f"datalink_{r['obs_id']}_cal{r['calib_level']}")
        if res["status_code"] == 200:
            dl_meta[did] = parse_datalink(res["text"])
        else:
            dl_meta[did] = {"error_http": res["status_code"]}
    out["datalink_metadata"] = dl_meta

    out_json = Path("cfh2000/data/01_metadata_recon.json")
    out_json.write_text(json.dumps(out, indent=2) + "\n")
    print(f"Saved {out_json}")


if __name__ == "__main__":
    main()
