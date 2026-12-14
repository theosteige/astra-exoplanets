"""
Step 1: Metadata-only query to public NOIRLab Astro Data Archive and CADC NOAO
for NEWFIRM program 2015A-0048 around EPIC 211904757 (2015-03-09).
ZERO pixel downloads.
"""
from __future__ import annotations

import json
from collections import Counter
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import net_guard

OUT_DIR = Path("newfirm211/raw_meta")
OUT_DIR.mkdir(parents=True, exist_ok=True)

TARGET_RA = 130.146463
TARGET_DEC = 18.796941


def query_noirlab_proposal():
    """Query NOIRLab Astro Data Archive for proposal 2015A-0048 near target via spatial box."""
    # First get valid outfields by querying with rect / spatial search or proposal + caldat
    url = "https://astroarchive.noirlab.edu/api/adv_search/find/?limit=5000&format=json"
    # NOIRLab supports ["coordinates", ra, dec, radius_deg] or ["ra_center", lo, hi] -> let's use proposal + caldat 2015-03-08..2015-03-10
    # Wait: let's also check if there are any OTHER dates in 2015A-0048 covering target!
    payload = {
        "outfields": [
            "md5sum",
            "archive_filename",
            "original_filename",
            "proposal",
            "instrument",
            "telescope",
            "proc_type",
            "prod_type",
            "obs_type",
            "ifilter",
            "exposure",
            "caldat",
            "dateobs_min",
            "dateobs_max",
            "ra_min",
            "ra_max",
            "dec_min",
            "dec_max",
            "filesize",
            "seeing",
            "depth",
            "url",
            "release_date",
        ],
        "search": [
            ["proposal", "2015A-0048"],
            ["instrument", "newfirm"],
            ["caldat", "2015-03-01", "2015-03-31"],
        ],
    }
    status, content, sha = net_guard.request_bytes(
        url,
        method="POST",
        json_body=payload,
        note="noirlab_adv_search_2015A-0048_mar2015",
    )
    data = json.loads(content.decode("utf-8"))
    rows = data[1:] if isinstance(data, list) and len(data) > 1 else []
    print(f"NOIRLab Mar-2015 total rows for 2015A-0048: {len(rows)} (sha={sha[:12]})")

    # Filter locally for rows whose bounding box covers target (with generous 0.05 deg margin)
    covering = []
    for r in rows:
        try:
            rmin, rmax = float(r["ra_min"]), float(r["ra_max"])
            dmin, dmax = float(r["dec_min"]), float(r["dec_max"])
        except (TypeError, ValueError):
            continue
        if (rmin - 0.05 <= TARGET_RA <= rmax + 0.05) and (dmin - 0.05 <= TARGET_DEC <= dmax + 0.05):
            covering.append(r)

    print(f"Rows whose bbox covers EPIC 211904757 (+/-0.05 deg): {len(covering)}")
    (OUT_DIR / "01_noirlab_covering.json").write_text(json.dumps(covering, indent=2) + "\n")
    (OUT_DIR / "01_noirlab_meta_header.json").write_text(json.dumps(data[0], indent=2) + "\n")
    return covering


def query_cadc_noao():
    """Cross-check metadata from CADC TAP CAOM2 for collection='NOAO', proposal_id='2015A-0048'."""
    adql = f"""
    SELECT o.observationID, o.instrument_name, o.proposal_id, o.target_name,
           p.planeID, p.productID, p.calibrationLevel, p.dataProductType,
           p.energy_bandpassName, p.time_bounds_lower, p.time_bounds_upper,
           p.time_exposure, p.position_bounds, p.position_sampleSize, p.position_dimension_naxis1,
           p.position_dimension_naxis2
    FROM caom2.Observation AS o
    JOIN caom2.Plane AS p ON o.obsID = p.obsID
    WHERE o.collection = 'NOAO'
      AND o.proposal_id = '2015A-0048'
      AND o.instrument_name = 'newfirm'
      AND INTERSECTS(p.position_bounds, CIRCLE('ICRS', {TARGET_RA}, {TARGET_DEC}, 0.01)) = 1
    ORDER BY p.time_bounds_lower, p.productID
    """
    url = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
    params = {
        "REQUEST": "doQuery",
        "LANG": "ADQL",
        "FORMAT": "csv",
        "QUERY": adql.strip(),
    }
    status, content, sha = net_guard.request_bytes(
        url,
        method="GET",
        params=params,
        note="cadc_noao_2015A-0048_metadata",
    )
    out_path = OUT_DIR / "01_cadc_noao_newfirm.csv"
    out_path.write_bytes(content)
    lines = content.decode("utf-8").splitlines()
    print(f"CADC NOAO returned {max(0, len(lines)-1)} rows (status={status}, sha={sha[:12]})")
    return lines


if __name__ == "__main__":
    covering = query_noirlab_proposal()
    c = Counter((r.get("caldat"), r.get("proc_type"), r.get("prod_type"), r.get("ifilter")) for r in covering)
    print("\nNOIRLab covering breakdown (caldat, proc_type, prod_type, ifilter):")
    for k, v in sorted(c.items()):
        sub = [r for r in covering if (r.get("caldat"), r.get("proc_type"), r.get("prod_type"), r.get("ifilter")) == k]
        tot_mb = sum((r.get("filesize") or 0) for r in sub) / 1e6
        exps = sorted(set(r.get("exposure") for r in sub))
        seeings = [r.get("seeing") for r in sub if r.get("seeing") is not None]
        s_str = f"{min(seeings):.2f}..{max(seeings):.2f}" if seeings else "None"
        print(f"  {k}: n={v}, total={tot_mb:.1f} MB, exp={exps}, seeing={s_str}")
    if covering:
        print("\nSample covering row:")
        print(json.dumps(covering[0], indent=2))
    try:
        query_cadc_noao()
    except Exception as e:
        print(f"CADC query warning: {e}")
