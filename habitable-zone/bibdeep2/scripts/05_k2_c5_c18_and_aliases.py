#!/usr/bin/env python3
"""Step 5: Audit K2 C5 & C18 planet/EB/stellar surveys (with explicit server-side campaign filters), SDSS/AllWISE deep blends, 300\" bright-EB alias scan, and static period-alias checks."""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import netutil
import vizier_cfa


def flt(x):
    try:
        return None if (x is None or str(x).strip() == "") else float(x)
    except Exception:
        return None


def main():
    targets = json.loads((netutil.ROOT / "targets_static.json").read_text())
    out = {"extra_schemas": {}, "targets": {}, "static_alias_audit": {}, "positive_controls": {}}

    # 1. Inspect schemas for extra pure-C5 & deep optical/IR catalogs before querying
    extra_cats = [
        "V/154/sdss16",
        "II/328/allwise",
        "J/AJ/154/224",     # Rizzuto+ 2017 Praesepe C5
        "J/AJ/153/64",      # Mann+ 2017 Praesepe C5
        "J/MNRAS/463/1831", # Nardiello+ 2016 M67 C5
        "J/MNRAS/459/1060", # Gonzalez 2016 M67 C5
    ]
    for cat in extra_cats:
        sc = vizier_cfa.inspect_asu_schema(cat)
        out["extra_schemas"][cat] = {
            "ok": sc["ok"],
            "title": sc["title"],
            "blind_hit": sc["blind_hit"],
            "tables": {tv["name"]: [c["name"] for c in tv["columns"][:20]] for tv in sc.get("tables", {}).values()},
        }
        print(f"schema {cat}: ok={sc['ok']} blind={sc['blind_hit']} tables={list(out['extra_schemas'][cat]['tables'].keys())}")

    for label, t in targets.items():
        ra0 = float(t["ra"])
        dec0 = float(t["dec"])
        epic_id = str(t["epic"])
        P_obs = float(t["exploratory_period_d"])
        res = {}

        # Deep static optical (SDSS DR16) & mid-IR (AllWISE) within 15 arcsec
        res["sdss16_15as"] = vizier_cfa.query_asu(
            "V/154/sdss16",
            out_cols=["objID", "RA_ICRS", "DE_ICRS", "class", "umag", "gmag", "rmag", "imag", "zmag", "Q"],
            ra=ra0, dec=dec0, radius_arcsec=15.0, out_max=50,
            purpose=f"sdss16_15as:{label}",
        )["rows"]
        res["allwise_15as"] = vizier_cfa.query_asu(
            "II/328/allwise",
            out_cols=["AllWISE", "RAJ2000", "DEJ2000", "W1mag", "W2mag", "W3mag", "W4mag", "ccf", "ex", "qph"],
            ra=ra0, dec=dec0, radius_arcsec=15.0, out_max=20,
            purpose=f"allwise_15as:{label}",
        )["rows"]

        # K2 C5 / pre-C16 planet & EB surveys (NO transit times T0/t0/Epoch, NO RV, explicit campaign filters!)
        # A) Barros+ 2016 (C1-C6 planet & EB candidates)
        res["barros2016_pc_100as"] = vizier_cfa.query_asu(
            "J/A+A/594/A100/table3",
            out_cols=["Epic", "mag", "Per", "Depth", "T1-4", "Sec", "Gra"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=20,
            purpose=f"barros2016_pc_100as:{label}",
        )["rows"]
        res["barros2016_eb_100as"] = vizier_cfa.query_asu(
            "J/A+A/594/A100/table5",
            out_cols=["Epic", "mag", "Per", "Depth", "T1-4", "Sec", "Gra"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=20,
            purpose=f"barros2016_eb_100as:{label}",
        )["rows"]

        # B) Dressing+ 2017 (K2 low-mass stars pre-C16)
        res["dressing2017_fpp_100as"] = vizier_cfa.query_asu(
            "J/AJ/154/207/table3",
            out_cols=["EPIC", "K2OI", "Old-disp", "New-disp", "Per-K2SFF", "Rp/R*-K2SFF"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=20,
            purpose=f"dressing2017_100as:{label}",
        )["rows"]

        # C) Petigura+ 2018 (K2 C5-C8) — EXPLICIT server-side Camp=5 filter!
        pet_c5 = vizier_cfa.query_asu(
            "J/AJ/155/21/table1",
            out_cols=["Camp", "K2OI", "Kpmag", "Per", "Rp/R*", "T14", "Rp", "EB", "Com"],
            ra=ra0, dec=dec0, radius_arcsec=100.0,
            filters={"Camp": "5"},
            out_max=20,
            purpose=f"petigura2018_C5_100as:{label}",
        )["rows"]
        assert all(r.get("Camp") == "5" for r in pet_c5)
        res["petigura2018_C5_100as"] = pet_c5

        # D) Mayo+ 2018 (K2 C0-C10, pre-C16)
        res["mayo2018_100as"] = vizier_cfa.query_asu(
            "J/AJ/155/136/table3",
            out_cols=["EPIC", "Npl", "Teff", "R*", "M*", "Kpmag"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=20,
            purpose=f"mayo2018_100as:{label}",
        )["rows"]

        # E) Kruse+ 2019 (K2 C0-C8 planet candidates & EBs) — EXPLICIT server-side C=5 filter on table7!
        res["kruse2019_stars_100as"] = vizier_cfa.query_asu(
            "J/ApJS/244/11/stars",
            out_cols=["EPIC", "Np", "EB"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=20,
            purpose=f"kruse2019_stars_100as:{label}",
        )["rows"]
        kruse_c5 = vizier_cfa.query_asu(
            "J/ApJS/244/11/table7",
            out_cols=["EPIC", "C", "Per", "Dur", "Depth", "Rp/R*", "Rp"],
            ra=ra0, dec=dec0, radius_arcsec=300.0,  # 300" wider alias check too!
            filters={"C": "5"},
            out_max=50,
            purpose=f"kruse2019_C5_300as:{label}",
        )["rows"]
        assert all(r.get("C") == "5" for r in kruse_c5)
        res["kruse2019_C5_300as"] = kruse_c5

        # F) Livingston+ 2018 (K2 C5-C8 validated planets)
        res["livingston2018_100as"] = vizier_cfa.query_asu(
            "J/AJ/156/277/table1",
            out_cols=["EPIC", "Pl", "Teff", "M*", "R*", "Dist"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=20,
            purpose=f"livingston2018_100as:{label}",
        )["rows"]

        # G) Hardegree-Ullman+ 2020 (K2 stellar params) — EXPLICIT server-side Camp=5 and Camp=18 filters ONLY!
        hu_c5 = vizier_cfa.query_asu(
            "J/ApJS/247/28/table1",
            out_cols=["Np", "EPIC", "Camp", "Gaia", "Kpmag", "Dist"],
            filters={"EPIC": epic_id, "Camp": "5"},
            out_max=10,
            purpose=f"hu2020_epic_C5:{label}",
        )["rows"]
        hu_c18 = vizier_cfa.query_asu(
            "J/ApJS/247/28/table1",
            out_cols=["Np", "EPIC", "Camp", "Gaia", "Kpmag", "Dist"],
            filters={"EPIC": epic_id, "Camp": "18"},
            out_max=10,
            purpose=f"hu2020_epic_C18:{label}",
        )["rows"]
        assert all(r.get("Camp") == "5" for r in hu_c5)
        assert all(r.get("Camp") == "18" for r in hu_c18)
        res["hardegree_ullman2020_epic_C5"] = hu_c5
        res["hardegree_ullman2020_epic_C18"] = hu_c18

        # H) Nardiello+ 2016 (M67 C5) if clean & has tables
        if out["extra_schemas"]["J/MNRAS/463/1831"]["tables"] and not out["extra_schemas"]["J/MNRAS/463/1831"]["blind_hit"]:
            first_tbl = next(iter(out["extra_schemas"]["J/MNRAS/463/1831"]["tables"].keys()))
            avail = out["extra_schemas"]["J/MNRAS/463/1831"]["tables"][first_tbl]
            safe_cols = [c for c in avail if not any(b in c.lower() for b in ("t0", "epoch", "bjd", "hjd", "mjd", "rv"))]
            res["nardiello2016_m67_C5_100as"] = vizier_cfa.query_asu(
                first_tbl,
                out_cols=safe_cols[:8],
                ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=20,
                purpose=f"nardiello2016_100as:{label}",
            )["rows"]

        # I) Wider 300-arcsec (5 arcmin) VSX + Gaia VEB scan for bright distant EB / scattered-light alias risk
        vsx_300 = vizier_cfa.query_asu(
            "B/vsx/vsx",
            out_cols=["OID", "Name", "Type", "max", "min", "Period"],
            ra=ra0, dec=dec0, radius_arcsec=300.0, out_max=50,
            purpose=f"vsx_300as_alias:{label}",
        )["rows"]
        veb_300 = vizier_cfa.query_asu(
            "I/358/veb",
            out_cols=["Source", "Rank", "Freq", "DepthE1", "DepthE2", "ModelType"],
            ra=ra0, dec=dec0, radius_arcsec=300.0, out_max=50,
            purpose=f"gaia_veb_300as_alias:{label}",
        )["rows"]
        # Check period proximity (P, 2P, P/2, P/3 within 5%)
        alias_hits = []
        for row in vsx_300:
            p = flt(row.get("Period"))
            if p and p > 0:
                for mult_name, ref_p in [("1x", P_obs), ("0.5x", P_obs / 2.0), ("2x", P_obs * 2.0), ("0.333x", P_obs / 3.0)]:
                    if abs(p - ref_p) / ref_p <= 0.05:
                        alias_hits.append({"catalog": "VSX", "mult": mult_name, "row": row})
        for row in veb_300:
            fq = flt(row.get("Freq"))
            if fq and fq > 0:
                p = 1.0 / fq
                for mult_name, ref_p in [("1x", P_obs), ("0.5x", P_obs / 2.0), ("2x", P_obs * 2.0), ("0.333x", P_obs / 3.0)]:
                    if abs(p - ref_p) / ref_p <= 0.05:
                        alias_hits.append({"catalog": "Gaia_VEB", "mult": mult_name, "P_d": round(p, 5), "row": row})
        res["vsx_300as"] = vsx_300
        res["gaia_veb_300as"] = veb_300
        res["period_alias_hits_300as"] = alias_hits

        out["targets"][label] = res

        # Static mathematical alias diagnostics (pure arithmetic, zero LC/transit-time/C16 data)
        p_thruster = 0.2453  # K2 ~5.885 hr thruster roll cadence
        dt_c5_c18_approx = 1110.0  # approx C5 (May 2015) to C18 (Jun 2018) separation in days
        out["static_alias_audit"][label] = {
            "P_d": P_obs,
            "harmonics_d": {
                "P_over_3": round(P_obs / 3.0, 6),
                "P_over_2": round(P_obs / 2.0, 6),
                "2P": round(P_obs * 2.0, 6),
                "3P": round(P_obs * 3.0, 6),
            },
            "k2_thruster_ratio_P_over_0.2453d": round(P_obs / p_thruster, 4),
            "nearest_thruster_integer_offset": round(P_obs / p_thruster - round(P_obs / p_thruster), 4),
            "approx_c5_c18_gap_cycles_N": round(dt_c5_c18_approx / P_obs, 2),
            "approx_c5_c18_adjacent_alias_dP_d": round((P_obs ** 2) / dt_c5_c18_approx, 5),
            "approx_c5_cycles_75d": round(74.8 / P_obs, 2),
            "approx_c18_cycles_51d": round(50.8 / P_obs, 2),
        }

    # Positive controls for Step 5
    # 1. Kruse+ 2019 C=5 positive control (known C5 candidates in Praesepe/C5 field)
    pc_kruse = vizier_cfa.query_asu(
        "J/ApJS/244/11/table7",
        out_cols=["EPIC", "C", "Per", "Rp"],
        filters={"C": "5"},
        out_max=5,
        purpose="pc:kruse2019_C5",
    )
    assert all(r.get("C") == "5" for r in pc_kruse["rows"])
    # 2. Petigura+ 2018 Camp=5 positive control
    pc_pet = vizier_cfa.query_asu(
        "J/AJ/155/21/table1",
        out_cols=["Camp", "K2OI", "Per", "Rp"],
        filters={"Camp": "5"},
        out_max=5,
        purpose="pc:petigura2018_C5",
    )
    assert all(r.get("Camp") == "5" for r in pc_pet["rows"])
    # 3. PS1 positive control (check whether II/349/ps1 works at all on CfA VizieR)
    pc_ps1 = vizier_cfa.query_asu(
        "II/349/ps1",
        out_cols=["objID", "gmag", "rmag"],
        ra=134.1012963, dec=11.6689069, radius_arcsec=60.0,
        out_max=5,
        purpose="pc:ps1_60as_check",
    )
    # 4. SDSS16 positive control
    pc_sdss = vizier_cfa.query_asu(
        "V/154/sdss16",
        out_cols=["objID", "class", "gmag", "rmag"],
        ra=134.1012963, dec=11.6689069, radius_arcsec=15.0,
        out_max=5,
        purpose="pc:sdss16_A",
    )

    out["positive_controls"] = {
        "kruse2019_C5": {"ok": pc_kruse["ok"], "n_rows": pc_kruse["n_rows"], "rows": pc_kruse["rows"][:3]},
        "petigura2018_C5": {"ok": pc_pet["ok"], "n_rows": pc_pet["n_rows"], "rows": pc_pet["rows"][:3]},
        "ps1_60as_diag": {"ok": pc_ps1["ok"], "n_rows": pc_ps1["n_rows"], "rows": pc_ps1["rows"][:2]},
        "sdss16_A_diag": {"ok": pc_sdss["ok"], "n_rows": pc_sdss["n_rows"], "rows": pc_sdss["rows"][:2]},
    }

    (netutil.ROOT / "raw" / "05_k2_c5_c18_and_aliases.json").write_text(json.dumps(out, indent=2) + "\n")

    for label in ("A", "B"):
        print(f"\n=== STEP 5 SUMMARY: TARGET {label} ===")
        for k, v in out["targets"][label].items():
            print(f"  {k}: n={len(v)}", v[:3] if v else "")
        print("  static_alias_audit:", out["static_alias_audit"][label])
    print("\nPositive controls:", json.dumps(out["positive_controls"], indent=2))


if __name__ == "__main__":
    main()
