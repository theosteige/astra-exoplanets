#!/usr/bin/env python3
"""
Step 2b: Retrieve 2MASS Atlas J/H/Ks cutouts (using sia_url/sia_bp_id from IRSA SIA XML)
and optional deeper 60s VHS H/Ks tile cutouts via ESO SODA. Static images only.
"""
import hashlib
import json
import time
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path
import requests

BASE_DIR = Path(__file__).resolve().parent.parent
CAT_DIR = BASE_DIR / "raw_data" / "catalogs"
CUT_DIR = BASE_DIR / "raw_data" / "cutouts"
RECEIPTS_PATH = BASE_DIR / "results" / "cutout_download_receipts_part2.json"

RA = 199.67311737220714
DEC = -10.367396820388777

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "EPIC212609826-StaticImagingAudit/1.0"})
receipts = []


def fetch(name, url, out_path: Path, params=None, timeout=90):
    out_path.parent.mkdir(parents=True, exist_ok=True)
    rec = {
        "name": name,
        "url": url,
        "params": params,
        "output_rel": str(out_path.relative_to(BASE_DIR)),
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
    }
    r = SESSION.get(url, params=params, timeout=timeout)
    rec["final_url"] = r.url
    rec["status_code"] = r.status_code
    rec["bytes"] = len(r.content)
    rec["sha256"] = hashlib.sha256(r.content).hexdigest()
    rec["ok"] = (200 <= r.status_code < 300)
    out_path.write_bytes(r.content)
    print(f"[{r.status_code}] {name:30s} -> {len(r.content)/1024/1024:6.2f} MB | {rec['output_rel']}")
    receipts.append(rec)
    time.sleep(0.3)


def main():
    root = ET.fromstring((CAT_DIR / "irsa_2mass_sia.xml").read_text())
    fields = [f.attrib.get("name", "") for f in root.iter() if f.tag.endswith("FIELD")]
    seen = set()
    for tr in root.iter():
        if tr.tag.endswith("TR"):
            vals = [(td.text or "").strip() for td in tr]
            if len(vals) == len(fields):
                row = dict(zip(fields, vals))
                band = row.get("sia_bp_id", "").lower()
                url = row.get("sia_url", "")
                if band in ("j", "h", "k") and band not in seen and url:
                    seen.add(band)
                    sep = "&" if "?" in url else "?"
                    cut_url = f"{url}{sep}center={RA:.6f},{DEC:.6f}deg&size=240arcsec&gzip=0"
                    fetch(f"twomass_{band}", cut_url, CUT_DIR / "twomass" / f"twomass_{band}.fits")

    # Also grab deeper 60s VHS Ks and H coadded tiles via ESO SODA
    eso_soda = "https://dataportal.eso.org/dataPortal/soda/sync"
    for name, dpid in [
        ("vhs_tile_ks_60s", "ADP.2014-10-22T14:11:31.497"),
        ("vhs_tile_h_60s", "ADP.2014-10-22T14:09:19.663"),
    ]:
        fetch(
            name,
            eso_soda,
            CUT_DIR / "eso" / f"{name}.fits",
            params={"ID": f"ivo://eso.org/ID?{dpid}", "CIRCLE": f"{RA:.7f} {DEC:.7f} 0.0380"},
            timeout=120,
        )

    RECEIPTS_PATH.write_text(json.dumps(receipts, indent=2))


if __name__ == "__main__":
    main()
