#!/usr/bin/env python3
"""Step 5b: Corrected Petigura+ 2018 Camp=C5 audit, Hardegree-Ullman+ 2020 full static params, and Rizzuto+ 2017 / Gonzalez 2016 C5 checks."""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import netutil
import vizier_cfa


def main():
    targets = json.loads((netutil.ROOT / "targets_static.json").read_text())
    out = {"targets": {}, "positive_controls": {}}

    for label, t in targets.items():
        ra0, dec0 = float(t["ra"]), float(t["dec"])
        epic_id = str(t["epic"])
        res = {}

        # Petigura+ 2018 table1 with EXPLICIT Camp=C5 (300" cone + K2OI prefix)
        p1 = vizier_cfa.query_asu(
            "J/AJ/155/21/table1",
            out_cols=["Camp", "K2OI", "Kpmag", "Per", "Rp/R*", "T14", "Rp", "EB", "Com"],
            ra=ra0, dec=dec0, radius_arcsec=300.0,
            filters={"Camp": "C5"},
            out_max=20,
            purpose=f"petigura2018_t1_C5_300as:{label}",
        )["rows"]
        assert all(r.get("Camp") == "C5" for r in p1)
        res["petigura2018_t1_C5_300as"] = p1

        # Petigura+ 2018 table2 (HIRES targets, strictly non-spectral/non-RV cols) with Camp=C5
        p2 = vizier_cfa.query_asu(
            "J/AJ/155/21/table2",
            out_cols=["Camp", "EPIC", "Kpmag", "Teff", "M*", "R*", "SB2", "Type"],
            filters={"Camp": "C5", "EPIC": epic_id},
            out_max=10,
            purpose=f"petigura2018_t2_C5_epic:{label}",
        )["rows"]
        assert all(r.get("Camp") == "C5" for r in p2)
        res["petigura2018_t2_C5_epic"] = p2

        # Hardegree-Ullman+ 2020 full static stellar parameters (Camp=5 and Camp=18 ONLY)
        hu_cols = ["Np", "EPIC", "Camp", "Gaia", "LAMOST", "Kpmag", "Dist", "SpT", "Teff", "e_Teff", "logg", "[Fe/H]", "Rstar", "E_Rstar", "e_Rstar", "Mstar", "E_Mstar", "e_Mstar"]
        for camp in ("5", "18"):
            rows = vizier_cfa.query_asu(
                "J/ApJS/247/28/table1",
                out_cols=hu_cols,
                filters={"EPIC": epic_id, "Camp": camp},
                out_max=5,
                purpose=f"hu2020_full_C{camp}:{label}",
            )["rows"]
            assert all(r.get("Camp") == camp for r in rows)
            res[f"hu2020_full_C{camp}"] = rows

        # Rizzuto+ 2017 Praesepe C5 transit candidates
        res["rizzuto2017_C5_100as"] = vizier_cfa.query_asu(
            "J/AJ/154/224/Transit",
            out_cols=["EPIC", "Per", "Dur", "Depth"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=20,
            purpose=f"rizzuto2017_C5_100as:{label}",
        )["rows"]

        # Gonzalez 2016 M67 C5 rotation
        res["gonzalez2016_C5_100as"] = vizier_cfa.query_asu(
            "J/MNRAS/459/1060/table2",
            out_cols=["EPIC", "Prot"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=20,
            purpose=f"gonzalez2016_C5_100as:{label}",
        )["rows"]

        out["targets"][label] = res

    # Positive controls
    pc_pet = vizier_cfa.query_asu(
        "J/AJ/155/21/table1",
        out_cols=["Camp", "K2OI", "Per", "Rp"],
        filters={"Camp": "C5"},
        out_max=5,
        purpose="pc:petigura2018_C5_fixed",
    )
    assert all(r.get("Camp") == "C5" for r in pc_pet["rows"])
    out["positive_controls"]["petigura2018_C5"] = {"ok": pc_pet["ok"], "n_rows": pc_pet["n_rows"], "rows": pc_pet["rows"][:3]}

    (netutil.ROOT / "raw" / "05b_petigura_and_hu2020.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
