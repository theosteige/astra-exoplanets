#!/usr/bin/env python3
"""Step 6c: Schema-verified audit of Zink+ 2020 (J/AJ/159/154 — pure K2 Campaign 5 exoplanet candidates)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import netutil
import vizier_cfa


def main():
    targets = json.loads((netutil.ROOT / "targets_static.json").read_text())
    sc = vizier_cfa.inspect_asu_schema("J/AJ/159/154")
    assert sc["blind_hit"] is None, f"Blind hit in J/AJ/159/154: {sc['blind_hit']}"

    out = {"schema": {}, "targets": {}, "positive_control": {}}
    tables_safe = {}
    for tk, tv in sc["tables"].items():
        cols = [c["name"] for c in tv["columns"]]
        # Strictly exclude transit-time columns (T0, t0, Epoch, BJD, HJD, MJD)
        safe = [c for c in cols if not any(b in c.lower() for b in ("t0", "epoch", "bjd", "hjd", "mjd", "time"))]
        out["schema"][tv["name"]] = {"title": tv["title"], "all_cols": cols, "safe_cols": safe}
        tables_safe[tv["name"]] = safe

    for label, t in targets.items():
        ra0, dec0 = float(t["ra"]), float(t["dec"])
        epic = str(t["epic"])
        out["targets"][label] = {}
        for tname, scols in tables_safe.items():
            # Query by 300" cone AND by EPIC if EPIC column exists
            r_cone = vizier_cfa.query_asu(tname, out_cols=scols[:12], ra=ra0, dec=dec0, radius_arcsec=300.0, out_max=20, purpose=f"zink2020_c5_cone:{tname}:{label}")
            out["targets"][label][f"{tname}:300as"] = r_cone["rows"]
            if "EPIC" in scols:
                r_id = vizier_cfa.query_asu(tname, out_cols=scols[:12], filters={"EPIC": epic}, out_max=10, purpose=f"zink2020_c5_epic:{tname}:{label}")
                out["targets"][label][f"{tname}:epic"] = r_id["rows"]

    # Positive control: top 3 rows from each table in Zink+ 2020 (pure C5)
    for tname, scols in tables_safe.items():
        r_pc = vizier_cfa.query_asu(tname, out_cols=scols[:8], out_max=3, purpose=f"pc:zink2020_c5:{tname}")
        out["positive_control"][tname] = {"ok": r_pc["ok"], "n_rows": r_pc["n_rows"], "rows": r_pc["rows"]}

    (netutil.ROOT / "raw" / "06c_zink2020_c5.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
