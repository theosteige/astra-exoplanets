#!/usr/bin/env python3
"""Step 2c:
1) Inspect ONE full APERO v.fits file on POSITIVE CONTROL Gl15A (NOT GJ 4333!) in memory to map exact HDUs,
   RV/CCF/BJD/BERV/FWHM/BIS/DRIFT keywords, and check if CADC hosts LBL products.
2) Inspect ALL 183 columns of NEID TAP neidl2 and check public NEID coverage (metadata only!) for LP 462-27
   and top public NEID targets (stellar science targets)."""
import io
import json
from pathlib import Path
import pandas as pd
import requests
from astropy.io import fits

ROOT = Path(__file__).resolve().parent.parent
REPORTS = ROOT / "reports"

NEID_TAP = "https://neid.ipac.caltech.edu/TAP/sync"
CADC_TAP = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"


def inspect_gl15a_vfits():
    print("=== 1. FULL HDU & KEYWORD INSPECTION OF ONE GL15A v.fits (POSITIVE CONTROL ONLY) ===", flush=True)
    url = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/raven/files/cadc:CFHT/2624065v.fits"
    r = requests.get(url, timeout=45)
    r.raise_for_status()
    print(f"Downloaded {len(r.content)} bytes into memory (NOT saved to disk).", flush=True)
    info = {"url": url, "bytes": len(r.content), "hdus": []}
    with fits.open(io.BytesIO(r.content)) as hdul:
        for i, hdu in enumerate(hdul):
            hdict = {
                "index": i,
                "name": hdu.name,
                "type": type(hdu).__name__,
                "shape": list(hdu.data.shape) if hdu.data is not None and hasattr(hdu.data, "shape") else None,
                "columns": list(hdu.columns.names) if hasattr(hdu, "columns") and hdu.columns is not None else None,
            }
            hdr = hdu.header
            rv_keys = {}
            for k in hdr.keys():
                ku = k.upper()
                if any(tok in ku for tok in ["RV", "CCF", "BJD", "MJD", "BERV", "DRIFT", "FWHM", "BIS", "SNR", "CONT", "DVRMS", "MASK", "LBL", "DTemp", "DTEMP", "W_", "AIRMASS", "EXPTIME", "EXPMED", "H2O", "O2", "CO2", "CH4", "TELL", "VERSION"]):
                    rv_keys[k] = {"val": str(hdr[k]), "comment": str(hdr.comments[k])}
            hdict["rv_keys"] = rv_keys
            info["hdus"].append(hdict)
            print(f"  HDU {i}: name={hdu.name} type={type(hdu).__name__} shape={hdict['shape']} cols={hdict['columns']} n_rv_keys={len(rv_keys)}", flush=True)
            if i == 1:
                for k, v in list(rv_keys.items())[:50]:
                    print(f"    {k:16s} = {v['val']:28s} / {v['comment']}", flush=True)
            if hasattr(hdu, "columns") and hdu.columns is not None and i >= 1:
                # Print first row of table if small
                try:
                    print(f"    Table rows={len(hdu.data)}, sample cols={hdu.columns.names[:12]}", flush=True)
                except Exception:
                    pass

    # Also check if CADC has any non-CFHT or LBL collections for SPIRou
    q = "SELECT DISTINCT collection, instrument_name FROM caom2.Observation WHERE instrument_name LIKE '%SPIRou%'"
    rc = requests.get(CADC_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=25)
    print("\nCADC SPIRou collections:", rc.text.strip(), flush=True)
    info["cadc_collections"] = rc.text.strip()
    return info


def inspect_neid_full():
    print("\n=== 2. NEID TAP (neidl2) FULL COLUMNS & PUBLIC TARGET COUNTS ===", flush=True)
    out = {}
    q_cols = "SELECT column_name, datatype, description FROM tap_schema.columns WHERE table_name = 'neidl2' ORDER BY column_name"
    r = requests.get(NEID_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_cols}, timeout=25)
    cdf = pd.read_csv(io.BytesIO(r.content))
    out["all_columns"] = cdf.to_dict(orient="records")
    coord_obj_rv_cols = [c for c in cdf["column_name"] if any(t in c.lower() for t in ["ra", "dec", "obj", "targ", "obsdate", "jd", "bjd", "rv", "ccf", "snr", "prop", "prog", "file", "cal", "type", "q"])]
    print(f"Key NEID columns ({len(coord_obj_rv_cols)}): {coord_obj_rv_cols}", flush=True)

    # Check qobject / object / target counts for science targets (metadata only!)
    for col in ["qobject", "object"]:
        if col in cdf["column_name"].values:
            q = f"SELECT TOP 40 {col}, COUNT(*) AS n_obs, MIN(obsdate) AS dmin, MAX(obsdate) AS dmax FROM neidl2 WHERE {col} IS NOT NULL GROUP BY {col} ORDER BY n_obs DESC"
            rr = requests.get(NEID_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=30)
            if rr.status_code == 200:
                df = pd.read_csv(io.BytesIO(rr.content))
                out[f"top_by_{col}"] = df.to_dict(orient="records")
                print(f"\nNEID neidl2 top 30 by {col}:", flush=True)
                print(df.head(30).to_string(index=False), flush=True)
            else:
                print(f"NEID top by {col} HTTP {rr.status_code}: {rr.text[:200]}", flush=True)

    # Check LP 462-27 / GJ 4333 / HIP 115332 in neidl2 by name AND numeric coordinates (if ra/dec deg cols exist)
    q_nm = (
        "SELECT qobject, object, obsdate, exptime, qprog, l2filename FROM neidl2 "
        "WHERE UPPER(qobject) LIKE '%4333%' OR UPPER(qobject) LIKE '%115332%' OR UPPER(qobject) LIKE '%462-27%' OR UPPER(qobject) LIKE '%23216%' "
        "OR UPPER(object) LIKE '%4333%' OR UPPER(object) LIKE '%115332%' OR UPPER(object) LIKE '%462-27%'"
    )
    rnm = requests.get(NEID_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_nm}, timeout=25)
    print(f"\nNEID name search for LP 462-27 / GJ 4333 / HIP 115332 -> HTTP {rnm.status_code}: {rnm.text[:400]}", flush=True)
    out["lp462_27_name_search"] = rnm.text[:500]

    # Check coordinate columns type
    ra_types = cdf[cdf["column_name"].str.contains("ra|dec", case=False, na=False)][["column_name", "datatype", "description"]]
    print("\nNEID coordinate columns:\n", ra_types.to_string(index=False), flush=True)
    return out


def main():
    vinfo = inspect_gl15a_vfits()
    ninfo = inspect_neid_full()
    (REPORTS / "spirou_vfits_and_neid_schema.json").write_text(json.dumps({"gl15a_vfits": vinfo, "neid": ninfo}, indent=2, default=str))
    print("\nSaved reports/spirou_vfits_and_neid_schema.json", flush=True)


if __name__ == "__main__":
    main()
