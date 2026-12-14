#!/usr/bin/env python3
"""Step 4: Audit deep PS1 blends, wide binaries/PMa, variability/EBs, C5/C18 rotation, and open-cluster membership via CfA VizieR."""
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
    gaia_info = json.loads((netutil.ROOT / "raw" / "03_gaia_identity_neighborhood.json").read_text())["targets"]
    out = {"targets": {}, "cluster_benchmarks": {}, "positive_controls": {}}

    # Query Hunt & Reffert 2023 cluster benchmarks for M67 (NGC_2682) and Praesepe (NGC_2632)
    for cname in ["NGC_2682", "NGC_2632"]:
        r = vizier_cfa.query_asu(
            "J/A+A/673/A114/clusters",
            out_cols=["Name", "AllNames", "Type", "N", "RA_ICRS", "DE_ICRS", "r50", "rt", "pmRA", "s_pmRA", "pmDE", "s_pmDE", "Plx", "s_Plx"],
            filters={"Name": cname},
            out_max=5,
            purpose=f"cluster_bench:{cname}",
        )
        out["cluster_benchmarks"][cname] = r["rows"]

    for label, t in targets.items():
        ra0 = float(t["ra"])
        dec0 = float(t["dec"])
        gaia_id = str(t["Gaia"])
        epic_id = str(t["epic"])
        res = {}

        # 1. Pan-STARRS DR1 deep static optical within 15 arcsec
        res["ps1_15as"] = vizier_cfa.query_asu(
            "II/349/ps1",
            out_cols=["objID", "RAJ2000", "DEJ2000", "Qual", "gmag", "rmag", "imag", "zmag", "ymag"],
            ra=ra0, dec=dec0, radius_arcsec=15.0, out_max=50,
            purpose=f"ps1_15as:{label}",
        )["rows"]

        # 2. El-Badry+ 2021 wide binaries & Kervella+ 2022 PMa within 100 arcsec
        res["elbadry2021_100as"] = vizier_cfa.query_asu(
            "J/MNRAS/506/2269/catalog",
            out_cols=["Source1", "Source2", "RA_ICRS", "DE_ICRS", "Plx1", "Plx2", "pmRA1", "pmDE1", "pmRA2", "pmDE2"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=20,
            purpose=f"elbadry_100as:{label}",
        )["rows"]
        res["kervella2022_a3_100as"] = vizier_cfa.query_asu(
            "J/A+A/657/A7/tablea3",
            out_cols=["EDR3-Parent", "EDR3-Source", "Name", "Gmag", "Plx", "pmRA", "pmDE"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=20,
            purpose=f"kervella_a3_100as:{label}",
        )["rows"]

        # 3. Variability & EBs within 100 arcsec (NO Epoch/T0/TimeRef/RV)
        res["vsx_100as"] = vizier_cfa.query_asu(
            "B/vsx/vsx",
            out_cols=["OID", "Name", "Type", "max", "min", "Period", "Sp"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=50,
            purpose=f"vsx_100as:{label}",
        )["rows"]
        res["gaia_vclassre_100as"] = vizier_cfa.query_asu(
            "I/358/vclassre",
            out_cols=["Source", "Classifier", "Class", "ClassSc"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=50,
            purpose=f"gaia_vclassre_100as:{label}",
        )["rows"]
        res["gaia_veb_100as"] = vizier_cfa.query_asu(
            "I/358/veb",
            out_cols=["Source", "Rank", "Freq", "e_Freq", "DepthE1", "DepthE2", "ModelType"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=50,
            purpose=f"gaia_veb_100as:{label}",
        )["rows"]
        res["gaia_vrm_100as"] = vizier_cfa.query_asu(
            "I/358/vrm",
            out_cols=["Source", "Prot", "e_Prot", "AIGmax"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=50,
            purpose=f"gaia_vrm_100as:{label}",
        )["rows"]
        res["gaia_vpltrans_100as"] = vizier_cfa.query_asu(
            "I/358/vpltrans",
            out_cols=["Source", "PerTrans", "DepthTrans", "DurTrans", "Nintransit"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=50,
            purpose=f"gaia_vpltrans_100as:{label}",
        )["rows"]
        res["ztf_table2_100as"] = vizier_cfa.query_asu(
            "J/ApJS/249/18/table2",
            out_cols=["ID", "Type", "Per", "Per-g", "Per-r", "gAmp", "rAmp", "gmag", "rmag"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=50,
            purpose=f"ztf_t2_100as:{label}",
        )["rows"]
        res["ztf_table3_100as"] = vizier_cfa.query_asu(
            "J/ApJS/249/18/table3",
            out_cols=["ID", "Per-g", "Per-r", "gAmp", "rAmp", "gmag", "rmag"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=50,
            purpose=f"ztf_t3_100as:{label}",
        )["rows"]
        res["atlas_100as"] = vizier_cfa.query_asu(
            "J/AJ/156/241/table4",
            out_cols=["ATOID", "fp-LSper", "fp-lngfitper", "fp-origRMS"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=50,
            purpose=f"atlas_100as:{label}",
        )["rows"]
        res["crts_100as"] = vizier_cfa.query_asu(
            "J/ApJS/213/9/table3",
            out_cols=["CRTS", "<Vmag>", "Per", "Vamp", "Cl"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=50,
            purpose=f"crts_100as:{label}",
        )["rows"]

        # 4. K2 Rotation: Reinhold & Hekker 2020 with EXPLICIT server-side Campaign=5 and Campaign=18 filters ONLY!
        rh_c5 = vizier_cfa.query_asu(
            "J/A+A/635/A43/table2",
            out_cols=["EPIC", "Campaign", "Teff", "Prot", "e_Prot", "HPeak", "Rvar", "Kpmag"],
            ra=ra0, dec=dec0, radius_arcsec=100.0,
            filters={"Campaign": "5"},
            out_max=50,
            purpose=f"rh2020_C5_100as:{label}",
        )["rows"]
        rh_c18 = vizier_cfa.query_asu(
            "J/A+A/635/A43/table2",
            out_cols=["EPIC", "Campaign", "Teff", "Prot", "e_Prot", "HPeak", "Rvar", "Kpmag"],
            ra=ra0, dec=dec0, radius_arcsec=100.0,
            filters={"Campaign": "18"},
            out_max=50,
            purpose=f"rh2020_C18_100as:{label}",
        )["rows"]
        # Assert server-side filter worked strictly
        assert all(r.get("Campaign") == "5" for r in rh_c5), f"Unexpected campaign in rh_c5: {rh_c5}"
        assert all(r.get("Campaign") == "18" for r in rh_c18), f"Unexpected campaign in rh_c18: {rh_c18}"
        res["reinhold2020_C5_100as"] = rh_c5
        res["reinhold2020_C18_100as"] = rh_c18

        # Also exact EPIC lookup in Reinhold & Hekker 2020 restricted to Campaign=5 and Campaign=18
        rh_epic_c5 = vizier_cfa.query_asu(
            "J/A+A/635/A43/table2",
            out_cols=["EPIC", "Campaign", "Teff", "Prot", "e_Prot", "HPeak", "Rvar", "Kpmag"],
            filters={"EPIC": epic_id, "Campaign": "5"},
            out_max=10,
            purpose=f"rh2020_epic_C5:{label}",
        )["rows"]
        rh_epic_c18 = vizier_cfa.query_asu(
            "J/A+A/635/A43/table2",
            out_cols=["EPIC", "Campaign", "Teff", "Prot", "e_Prot", "HPeak", "Rvar", "Kpmag"],
            filters={"EPIC": epic_id, "Campaign": "18"},
            out_max=10,
            purpose=f"rh2020_epic_C18:{label}",
        )["rows"]
        assert all(r.get("Campaign") == "5" for r in rh_epic_c5)
        assert all(r.get("Campaign") == "18" for r in rh_epic_c18)
        res["reinhold2020_epic_C5"] = rh_epic_c5
        res["reinhold2020_epic_C18"] = rh_epic_c18

        # Praesepe C5 rotation catalogs (pure pre-C16)
        res["douglas2017_C5_100as"] = vizier_cfa.query_asu(
            "J/ApJ/842/83/table3",
            out_cols=["Name", "EPIC", "Mass", "Prot1", "Q1", "Clean?", "Prot2", "Bin?", "Bl?", "Kpmag"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=20,
            purpose=f"douglas2017_100as:{label}",
        )["rows"]
        res["rebull2017_C5_100as"] = vizier_cfa.query_asu(
            "J/ApJ/839/92/table1",
            out_cols=["EPIC", "OName", "PPer", "SPer", "Close", "C"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=20,
            purpose=f"rebull2017_100as:{label}",
        )["rows"]

        # 5. Open Cluster Membership catalogs (Gaia static)
        res["hunt2023_members_100as"] = vizier_cfa.query_asu(
            "J/A+A/673/A114/members",
            out_cols=["Name", "GaiaDR3", "inrt", "Prob", "Plx", "pmRA", "pmDE"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=50,
            purpose=f"hunt2023_100as:{label}",
        )["rows"]
        res["hunt2024_members_100as"] = vizier_cfa.query_asu(
            "J/A+A/686/A42/members",
            out_cols=["Name", "GaiaDR3", "inrj", "inrt", "Prob", "Plx", "pmRA", "pmDE"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=50,
            purpose=f"hunt2024_100as:{label}",
        )["rows"]
        res["cg2020_members_100as"] = vizier_cfa.query_asu(
            "J/A+A/640/A1/nodup",
            out_cols=["GaiaDR2", "Plx", "pmRA*", "pmDE", "Gmag", "Cluster", "proba"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=50,
            purpose=f"cg2020_100as:{label}",
        )["rows"]
        res["lodieu2019_praesepe_100as"] = vizier_cfa.query_asu(
            "J/A+A/628/A66/praesepe",
            out_cols=["Source", "Plx", "pmRA", "pmDE", "distC"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=20,
            purpose=f"lodieu2019_100as:{label}",
        )["rows"]
        res["gao2018_m67_100as"] = vizier_cfa.query_asu(
            "J/ApJ/869/9/table3",
            out_cols=["GaiaDR2", "PRF"],
            ra=ra0, dec=dec0, radius_arcsec=100.0, out_max=20,
            purpose=f"gao2018_100as:{label}",
        )["rows"]

        # Direct kinematic comparison against M67 and Praesepe benchmarks
        g = gaia_info[label]["gaia_dr3_exact"]
        t_plx, t_pmra, t_pmde = flt(g.get("Plx")), flt(g.get("pmRA")), flt(g.get("pmDE"))
        kin = {}
        for cname, rows in out["cluster_benchmarks"].items():
            if rows:
                c = rows[0]
                cra, cde = flt(c.get("RA_ICRS")), flt(c.get("DE_ICRS"))
                cplx, cpmra, cpmde = flt(c.get("Plx")), flt(c.get("pmRA")), flt(c.get("pmDE"))
                if None not in (cra, cde, cplx, cpmra, cpmde, t_plx, t_pmra, t_pmde):
                    r1, d1, r2, d2 = map(math.radians, (ra0, dec0, cra, cde))
                    ang_deg = math.degrees(math.acos(max(-1.0, min(1.0, math.sin(d1)*math.sin(d2) + math.cos(d1)*math.cos(d2)*math.cos(r1-r2)))))
                    kin[cname] = {
                        "ang_sep_deg": round(ang_deg, 3),
                        "cluster_rt_deg": flt(c.get("rt")),
                        "dPlx_mas": round(t_plx - cplx, 3),
                        "dPM_masyr": round(math.hypot(t_pmra - cpmra, t_pmde - cpmde), 2),
                        "cluster_Plx": cplx,
                        "cluster_pmRA": cpmra,
                        "cluster_pmDE": cpmde,
                    }
        res["kinematic_vs_clusters"] = kin
        out["targets"][label] = res

    # Positive controls for Step 4
    # 1. VSX: Algol (RA=47.0422, Dec=40.9556)
    pc_vsx = vizier_cfa.query_asu("B/vsx/vsx", out_cols=["Name", "Type", "Period"], ra=47.0422, dec=40.9556, radius_arcsec=15.0, out_max=5, purpose="pc:vsx_Algol")
    # 2. Reinhold & Hekker 2020 C5 positive control: cone around Praesepe center (RA=130.1, Dec=19.67, 600") with Campaign=5
    pc_rh_c5 = vizier_cfa.query_asu("J/A+A/635/A43/table2", out_cols=["EPIC", "Campaign", "Prot"], ra=130.1, dec=19.67, radius_arcsec=600.0, filters={"Campaign": "5"}, out_max=5, purpose="pc:rh2020_C5")
    assert all(r.get("Campaign") == "5" for r in pc_rh_c5["rows"]), "Server-side Campaign=5 filter failed!"
    # 3. Hunt & Reffert 2023 positive control: M67 center
    pc_h23 = vizier_cfa.query_asu("J/A+A/673/A114/members", out_cols=["Name", "GaiaDR3", "Prob"], ra=132.846, dec=11.814, radius_arcsec=60.0, out_max=5, purpose="pc:hunt2023_M67")

    out["positive_controls"] = {
        "vsx_Algol": {"ok": pc_vsx["ok"], "n_rows": pc_vsx["n_rows"], "rows": pc_vsx["rows"][:2]},
        "rh2020_C5_praesepe": {"ok": pc_rh_c5["ok"], "n_rows": pc_rh_c5["n_rows"], "rows": pc_rh_c5["rows"][:3]},
        "hunt2023_M67": {"ok": pc_h23["ok"], "n_rows": pc_h23["n_rows"], "rows": pc_h23["rows"][:3]},
    }

    (netutil.ROOT / "raw" / "04_var_rot_clusters_deep.json").write_text(json.dumps(out, indent=2) + "\n")

    for label in ("A", "B"):
        print(f"\n=== STEP 4 SUMMARY: TARGET {label} ===")
        for k, v in out["targets"][label].items():
            if isinstance(v, list):
                print(f"  {k}: n={len(v)}", v[:3] if v else "")
            else:
                print(f"  {k}:", v)
    print("\nPositive controls:", json.dumps(out["positive_controls"], indent=2))


if __name__ == "__main__":
    main()
