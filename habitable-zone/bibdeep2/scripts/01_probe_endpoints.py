#!/usr/bin/env python3
"""Step 1: Probe allowed public endpoints (CfA SIMBAD, CfA VizieR, CDS TAPVizieR, Zenodo, Crossref)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import netutil

PROBES = [
    (
        "simbad_cfa_tap",
        "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync",
        {"request": "doQuery", "lang": "adql", "format": "json", "query": "SELECT TOP 1 main_id FROM basic WHERE main_id = 'Vega'"},
    ),
    (
        "vizier_cfa_asu",
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
        {"-source": "I/355/gaiadr3", "-out": "Source,RA_ICRS,DE_ICRS,Gmag", "-out.max": "1", "Source": "604768508089852672"},
    ),
    (
        "vizier_cds_tap",
        "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync",
        {"request": "doQuery", "lang": "adql", "format": "json", "query": "SELECT TOP 1 table_name FROM TAP_SCHEMA.tables WHERE table_name = 'I/355/gaiadr3'"},
    ),
    (
        "zenodo_api",
        "https://zenodo.org/api/records",
        {"q": '"EPIC 211401870"', "size": "1"},
    ),
    (
        "crossref_api",
        "https://api.crossref.org/works",
        {"query": '"211401870"', "rows": "1", "select": "DOI,title,published"},
    ),
]

results = {}
for name, url, params in PROBES:
    r = netutil.fetch(url, params=params, purpose=f"probe:{name}")
    snippet = (r["text"] or "")[:240].replace("\n", " ")
    results[name] = {
        "ok": r["ok"],
        "status": r["status"],
        "bytes": r["bytes"],
        "error": r["error"],
        "snippet": snippet,
    }

# Verify guard rejects forbidden hosts
guard_ok = True
for bad_url in [
    "https://arxiv.org/abs/0000.00000",
    "https://api.openalex.org/works",
    "https://gea.esac.esa.int/tap-server/tap/sync",
    "https://mast.stsci.edu/api/v0/invoke",
    "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
    "https://exofop.ipac.caltech.edu/tess/",
]:
    try:
        netutil.check_host_allowed(bad_url)
        guard_ok = False
    except PermissionError:
        pass

out = {"probes": results, "forbidden_host_guard_ok": guard_ok}
(netutil.ROOT / "raw" / "01_probes.json").write_text(json.dumps(out, indent=2) + "\n")
print(json.dumps(out, indent=2))
