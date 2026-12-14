#!/usr/bin/env python3
"""Step 2d:
1) Print ALL RV/CCF/drift/error header keys of ONE Gl15A APERO 0.7.295 v.fits (positive control ONLY)
   and determine the exact minimal HTTP Range byte offset to read HDU0+HDU1 headers with zero FITS saved.
2) Complete NEID TAP (neidl2) metadata-only inspection (coordinate cols, LP 462-27 check, top science targets).
3) Fetch CAB CARMENES DR1 SERVAL+RACOON.csv for discovery-only target J23216+172 to audit CRX chromaticity."""
import io
import json
import re
from pathlib import Path
import pandas as pd
import requests
from astropy.io import fits

ROOT = Path(__file__).resolve().parent.parent
REPORTS = ROOT / "reports"
DATA = ROOT / "data"
NEID_TAP = "https://neid.ipac.caltech.edu/TAP/sync"


def check_gl15a_all_hdu1_keys():
    print("=== 1. ALL HDU 0 + HDU 1 RV/CCF/DRIFT KEYS ON GL15A (POSITIVE CONTROL) ===", flush=True)
    url = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/raven/files/cadc:CFHT/2624065v.fits"
    r = requests.get(url, headers={"Range": "bytes=0-172799"}, timeout=30)
    print(f"Range 0-172799 -> HTTP {r.status_code}, bytes={len(r.content)}", flush=True)
    buf = r.content
    # Locate HDU 0 END and HDU 1 END in 2880-byte FITS blocks
    def read_header_at(data, offset):
        pos = offset
        cards_bytes = bytearray()
        while pos + 2880 <= len(data):
            blk = data[pos:pos + 2880]
            cards_bytes.extend(blk)
            pos += 2880
            # Check for END card on 80-byte boundary
            found_end = False
            for j in range(0, 2880, 80):
                if blk[j:j + 8] == b"END     ":
                    found_end = True
                    break
            if found_end:
                return fits.Header.fromstring(cards_bytes.decode("ascii", errors="ignore")), pos
        return None, pos

    h0, off1 = read_header_at(buf, 0)
    h1, off2 = read_header_at(buf, off1)
    print(f"HDU0 ends at byte {off1} ({len(h0)} cards); HDU1 ends at byte {off2} ({len(h1) if h1 else 'INCOMPLETE'} cards)", flush=True)
    if h1 is None:
        # Try larger range
        r = requests.get(url, headers={"Range": "bytes=0-287999"}, timeout=30)
        buf = r.content
        h0, off1 = read_header_at(buf, 0)
        h1, off2 = read_header_at(buf, off1)
        print(f"Retry Range 0-287999: HDU0 ends at {off1}, HDU1 ends at {off2} ({len(h1) if h1 else 'INCOMPLETE'} cards)", flush=True)

    rv_keys = {}
    if h1 is not None:
        for k in h1.keys():
            ku = k.upper()
            if any(t in ku for t in ["RV", "CCF", "BJD", "MJD", "BERV", "DRIFT", "FWHM", "BIS", "SNR", "CONT", "DVRMS", "MASK", "MKT", "ERR", "NOISE", "VERSION", "OBJ", "AIRMASS", "H2O", "EXPTIME", "WFP"]):
                rv_keys[k] = f"{h1[k]}  / {h1.comments[k]}"
        print(f"Found {len(rv_keys)} RV/CCF/telemetry keys in HDU 1:", flush=True)
        for k, v in rv_keys.items():
            print(f"  {k:16s} = {v}", flush=True)
    return {"hdu0_end_byte": off1, "hdu1_end_byte": off2, "hdu1_rv_keys": rv_keys}


def inspect_neid():
    print("\n=== 2. NEID TAP (neidl2) METADATA-ONLY INSPECTION ===", flush=True)
    out = {}
    q_cols = "SELECT column_name, datatype, description FROM tap_schema.columns WHERE table_name = 'neidl2' ORDER BY column_name"
    r = requests.get(NEID_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_cols}, timeout=25)
    cdf = pd.read_csv(io.BytesIO(r.content))
    out["n_cols"] = int(len(cdf))
    coord_cols = cdf[cdf["column_name"].str.contains("ra|dec|obj|targ|prog|prop|obsdate|jd|rv|ccf|snr|type", case=False, na=False)]
    print("Relevant NEID neidl2 columns:", flush=True)
    print(coord_cols[["column_name", "datatype", "description"]].to_string(index=False), flush=True)

    # Check qobject counts for science targets (metadata only!)
    for col in ["qobject", "object"]:
        if col in cdf["column_name"].values:
            q = f"SELECT TOP 40 {col}, COUNT(*) AS n_obs, MIN(obsdate) AS dmin, MAX(obsdate) AS dmax FROM neidl2 WHERE {col} IS NOT NULL GROUP BY {col} ORDER BY n_obs DESC"
            rr = requests.get(NEID_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=30)
            if rr.status_code == 200:
                df = pd.read_csv(io.BytesIO(rr.content))
                out[f"top_{col}"] = df.to_dict(orient="records")
                print(f"\nNEID top 30 by {col}:", flush=True)
                print(df.head(30).to_string(index=False), flush=True)

    # Check LP 462-27 by name and by ra/dec (using numeric ra/dec if present!)
    q_nm = (
        "SELECT qobject, object, obsdate, exptime, qprog FROM neidl2 "
        "WHERE UPPER(qobject) LIKE '%4333%' OR UPPER(qobject) LIKE '%115332%' OR UPPER(qobject) LIKE '%462-27%' "
        "OR UPPER(object) LIKE '%4333%' OR UPPER(object) LIKE '%115332%' OR UPPER(object) LIKE '%462-27%'"
    )
    rnm = requests.get(NEID_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_nm}, timeout=25)
    print(f"\nNEID LP 462-27 name search -> HTTP {rnm.status_code}: {rnm.text[:300]}", flush=True)
    out["lp462_27_name_search"] = rnm.text[:400]

    # Also check by sexagesimal RA prefix 23:21: and Dec +17:17
    q_coo = (
        "SELECT qobject, object, qra, qdec, obsdate, exptime, qprog FROM neidl2 "
        "WHERE qra LIKE '23:21:%' AND qdec LIKE '+17:1%'"
    )
    rcoo = requests.get(NEID_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_coo}, timeout=25)
    print(f"NEID LP 462-27 coord prefix search -> HTTP {rcoo.status_code}: {rcoo.text[:300]}", flush=True)
    out["lp462_27_coord_search"] = rcoo.text[:400]
    return out


def audit_carmenes_cab_crx_lp462_27():
    """Fetch discovery-only CAB CARMENES DR1 SERVAL+RACOON CSV for J23216+172 to check CRX chromaticity."""
    print("\n=== 3. CAB CARMENES DR1 CRX CHROMATICITY AUDIT FOR LP 462-27 (DISCOVERY-ONLY) ===", flush=True)
    url = "https://carmenes.cab.inta-csic.es/gto/jsp/dr1Public.jsp"
    # Direct CSV URL pattern used by rv_neon/scripts/04_carmenes_chromatic_vet.py
    csv_url = "https://carmenes.cab.inta-csic.es/gto/data/dr1/J23216+172/J23216+172.avc.dat"
    out = {}
    for u in [
        "https://carmenes.cab.inta-csic.es/gto/jsp/dr1Public.jsp?id=J23216+172",
        "https://carmenes.cab.inta-csic.es/gto/data/dr1/J23216+172.avc.dat",
    ]:
        try:
            r = requests.get(u, timeout=15)
            out[u] = {"http": r.status_code, "len": len(r.text), "head": r.text[:250]}
            print(f"  GET {u} -> HTTP {r.status_code}, len={len(r.text)}", flush=True)
        except Exception as e:
            out[u] = {"err": str(e)}
    return out


def main():
    v = check_gl15a_all_hdu1_keys()
    n = inspect_neid()
    c = audit_carmenes_cab_crx_lp462_27()
    (REPORTS / "vfits_keys_and_neid_meta.json").write_text(json.dumps({"gl15a_vfits": v, "neid": n, "cab": c}, indent=2, default=str))
    print("\nSaved reports/vfits_keys_and_neid_meta.json", flush=True)


if __name__ == "__main__":
    main()
