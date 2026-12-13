#!/usr/bin/env python3
"""Step 0: Strictly metadata-only probe of DACE instrument inventory, anonymous
ESPRESSO19 pool schema/completeness, ESO Phase 3 ESPRESSO CCF availability,
and northern public RV archives (IA2 HARPS-N, NEID, CADC, VizieR CfA)."""
import io
from pathlib import Path
import numpy as np
import pandas as pd
import requests

PRIOR = Path(__import__('os').environ['PREV'])
DACE_RC = PRIOR / "ref/anonymous"


def probe_dace():
    from dace_query.dace import DaceClass
    from dace_query.spectroscopy.spectroscopy import SpectroscopyClass
    dace = SpectroscopyClass(dace_instance=DaceClass(dace_rc_config_path=DACE_RC))

    print("=== 1. DACE INSTRUMENT METADATA COUNTS (limit=5000 sample or per-instrument) ===", flush=True)
    for inst in ["ESPRESSO18", "ESPRESSO19", "HARPS03", "HARPS15", "HARPN", "SOPHIE", "CORALIE", "NIRPS", "SPIROU", "HIRES", "CARMENES", "EXPRES", "NEID", "MAROONX"]:
        try:
            df = dace.query_database(limit=5, filters={"instrument_name": {"contains": [inst]}}, output_format="pandas")
            n = len(df)
            if n > 0:
                cols = list(df.columns)
                print(f"  {inst:12s}: PRESENT (sample n={n}, first target={df['target_name'].iloc[0]!r}, pub={df.get('status_public', pd.Series([None])).iloc[0]})", flush=True)
            else:
                print(f"  {inst:12s}: 0 rows", flush=True)
        except Exception as e:
            print(f"  {inst:12s}: ERR {e}", flush=True)

    # Check ESPRESSO19 by year slices to see if 100k limit truncated it & inspect blank target_name schema!
    print("\n=== 2. DACE ESPRESSO18 & ESPRESSO19 YEAR-BY-YEAR METADATA COUNTS ===", flush=True)
    # MJD 58000 = Sep 2017, 61500 = Apr 2027
    for inst in ["ESPRESSO18", "ESPRESSO19"]:
        tot = 0
        tot_blank = 0
        sample_blank = None
        for m0 in range(58000, 61600, 365):
            m1 = m0 + 365
            try:
                df = dace.query_database(
                    limit=50000,
                    filters={
                        "instrument_name": {"contains": [inst]},
                        "obs_start_mjd": {"min": m0, "max": m1},
                    },
                    output_format="pandas",
                )
                n = len(df)
                nb = int((df["target_name"].fillna("").str.strip() == "").sum()) if n else 0
                tot += n
                tot_blank += nb
                if n > 0:
                    print(f"  {inst} MJD [{m0},{m1}): n={n:6d}, blank_name={nb:6d}", flush=True)
                if sample_blank is None and nb > 0:
                    sample_blank = df[df["target_name"].fillna("").str.strip() == ""].head(3)
            except Exception as e:
                print(f"  {inst} MJD [{m0},{m1}): ERR {e}", flush=True)
        print(f"  TOTAL {inst}: {tot} rows, {tot_blank} blank_name", flush=True)
        if sample_blank is not None:
            print(f"  Sample blank-name columns ({len(sample_blank.columns)}): {list(sample_blank.columns)}", flush=True)
            show = [c for c in ["target_name", "obj_id_catname", "ra_deg", "dec_deg", "obs_start_mjd", "instrument_name", "ins_mode", "prog_id", "file_rootname", "status_public", "mag_v", "parallax", "sp_type"] if c in sample_blank.columns]
            print(sample_blank[show].to_string(), flush=True)

    # Also check HARPN counts in DACE!
    print("\n=== 3. DACE HARPN / SOPHIE / NIRPS COUNTS ===", flush=True)
    for inst in ["HARPN", "SOPHIE", "NIRPS", "CORALIE"]:
        try:
            df = dace.query_database(limit=100000, filters={"instrument_name": {"contains": [inst]}}, output_format="pandas")
            n = len(df)
            nb = int((df["target_name"].fillna("").str.strip() == "").sum()) if n else 0
            nu = int(df["target_name"].nunique()) if n else 0
            print(f"  {inst:10s}: n={n:6d}, unique_names={nu:5d}, blank_name={nb:6d}", flush=True)
        except Exception as e:
            print(f"  {inst:10s}: ERR {e}", flush=True)


def probe_northern_archives():
    print("\n=== 4. NORTHERN ARCHIVE API PROBES ===", flush=True)
    # A. IA2 TNG TAP
    for url in [
        "http://archives.ia2.inaf.it/vo/tap/projects",
        "https://archives.ia2.inaf.it/tng/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT+TOP+5+*+FROM+tap_schema.tables",
        "http://archives.ia2.inaf.it/tng/api/v1/observations?limit=2",
        "https://ia2-tap.oats.inaf.it/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT+TOP+5+*+FROM+tap_schema.tables",
    ]:
        try:
            r = requests.get(url, timeout=10)
            print(f"  IA2 {url[:60]:60s}: HTTP {r.status_code} | {r.text[:120]!r}", flush=True)
        except Exception as e:
            print(f"  IA2 {url[:60]:60s}: ERR {type(e).__name__}", flush=True)

    # B. NEID Archive TAP / API
    for url in [
        "https://neid.ipac.caltech.edu/cgi-bin/nph-neid-tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT+TOP+5+*+FROM+tap_schema.tables",
        "https://neid.ipac.caltech.edu/search.php",
        "https://koa.ipac.caltech.edu/TAP/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT+TOP+5+table_name+FROM+tap_schema.tables",
    ]:
        try:
            r = requests.get(url, timeout=10)
            print(f"  IPAC {url[:60]:60s}: HTTP {r.status_code} | {r.text[:140]!r}", flush=True)
        except Exception as e:
            print(f"  IPAC {url[:60]:60s}: ERR {type(e).__name__}", flush=True)

    # C. CADC TAP (CFHT SPIRou)
    try:
        q = "SELECT TOP 5 collection, instrument_name, count(*) AS n FROM caom2.Observation WHERE instrument_name LIKE '%SPIRou%' OR instrument_name LIKE '%ESPaDOnS%' GROUP BY collection, instrument_name"
        r = requests.get("https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync",
                         params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=15)
        print(f"  CADC SPIRou/ESPaDOnS: HTTP {r.status_code} | {r.text[:200]!r}", flush=True)
    except Exception as e:
        print(f"  CADC: ERR {e}", flush=True)

    # D. ESO TAP ESPRESSO Phase 3 ANCILLARY.CCF vs SCIENCE.SPECTRUM counts
    try:
        q = "SELECT dp_cat, dp_type, COUNT(*) AS n FROM ivoa.ObsCore WHERE instrument_name='ESPRESSO' GROUP BY dp_cat, dp_type"
        r = requests.get("https://archive.eso.org/tap_obs/sync",
                         params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=20)
        print(f"  ESO TAP ESPRESSO Phase 3:\n{r.text[:400]}", flush=True)
    except Exception as e:
        print(f"  ESO TAP: ERR {e}", flush=True)


if __name__ == "__main__":
    probe_dace()
    probe_northern_archives()
