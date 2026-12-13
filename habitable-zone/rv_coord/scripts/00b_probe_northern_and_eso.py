#!/usr/bin/env python3
"""Step 0b: Fast metadata-only probe of:
1) DACE has_rv filter & target_catname on blank-name ESPRESSO19 rows + HARPN counts
2) IA2 TNG HARPS-N, NEID, KOA, CADC, ESO Phase 3 ESPRESSO/HARPS/NIRPS endpoints."""
import io
from pathlib import Path
import pandas as pd
import requests

PRIOR = Path(__import__('os').environ['PREV'])
DACE_RC = PRIOR / "ref/anonymous"


def main():
    from dace_query.dace import DaceClass
    from dace_query.spectroscopy.spectroscopy import SpectroscopyClass
    dace = SpectroscopyClass(dace_instance=DaceClass(dace_rc_config_path=DACE_RC))

    print("=== 1. DACE ESPRESSO19 sample with has_rv=True ===", flush=True)
    df = dace.query_database(
        limit=200,
        filters={"instrument_name": {"contains": ["ESPRESSO19"]}, "has_rv": {"is": True}},
        output_format="pandas",
    )
    print(f"Returned {len(df)} rows; blank target_name: {(df['target_name'].fillna('').str.strip()=='').sum()}", flush=True)
    b = df[df["target_name"].fillna("").str.strip() == ""]
    if len(b):
        cols = [c for c in ["target_name", "target_catname", "ra_deg", "dec_deg", "obs_start_mjd", "dpr_type", "mag_v", "sp_type", "has_rv", "program_code"] if c in b.columns]
        print("Blank target_name with has_rv=True sample:", flush=True)
        print(b[cols].head(10).to_string(), flush=True)
        # Test if get_timeseries works with target_catname!
        tcat = str(b["target_catname"].iloc[0]).strip()
        print(f"\nTesting dace.get_timeseries(target={tcat!r}, limit=2) [schema test only]...", flush=True)
        try:
            ts = dace.get_timeseries(target=tcat, limit=2, sorted_by_instrument=False, output_format="pandas")
            print(f"  get_timeseries({tcat!r}) -> shape={ts.shape if isinstance(ts, pd.DataFrame) else type(ts)}", flush=True)
        except Exception as e:
            print(f"  get_timeseries({tcat!r}) -> ERR: {e}", flush=True)

    print("\n=== 2. DACE HARPN sample & count (has_rv=True) ===", flush=True)
    hn = dace.query_database(
        limit=50000,
        filters={"instrument_name": {"contains": ["HARPN"]}, "has_rv": {"is": True}},
        output_format="pandas",
    )
    print(f"DACE HARPN (has_rv=True): {len(hn)} rows, unique target_name={hn['target_name'].nunique()}, blank={(hn['target_name'].fillna('').str.strip()=='').sum()}, unique target_catname={hn['target_catname'].nunique() if 'target_catname' in hn.columns else -1}", flush=True)
    if len(hn):
        hn.to_parquet("rv_coord/data/dace_harpn_meta.parquet", index=False)
        print("  Saved rv_coord/data/dace_harpn_meta.parquet", flush=True)

    print("\n=== 3. ESO TAP ESPRESSO Phase 3 counts ===", flush=True)
    q = "SELECT dp_cat, dp_type, COUNT(*) AS n FROM ivoa.ObsCore WHERE instrument_name='ESPRESSO' GROUP BY dp_cat, dp_type"
    r = requests.get("https://archive.eso.org/tap_obs/sync",
                     params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=20)
    print(r.text[:400], flush=True)

    print("\n=== 4. NORTHERN ARCHIVES (IA2 TNG, NEID, KOA, CADC) ===", flush=True)
    for label, url in [
        ("IA2_TNG_TAP", "https://archives.ia2.inaf.it/vo/tap/projects/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT+TOP+5+*+FROM+tap_schema.tables"),
        ("IA2_TNG_HOME", "http://archives.ia2.inaf.it/tng/"),
        ("NEID_HOME", "https://neid.ipac.caltech.edu/"),
        ("KOA_TAP", "https://koa.ipac.caltech.edu/TAP/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT+TOP+5+table_name+FROM+tap_schema.tables"),
        ("CADC_SPIRou", "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT+TOP+5+collection,instrument_name+FROM+caom2.Observation+WHERE+instrument_name+LIKE+%27%25SPIRou%25%27"),
    ]:
        try:
            r = requests.get(url, timeout=12)
            print(f"  {label:14s}: HTTP {r.status_code} | {r.text[:220]!r}", flush=True)
        except Exception as e:
            print(f"  {label:14s}: ERR {type(e).__name__}: {str(e)[:80]}", flush=True)


if __name__ == "__main__":
    main()
