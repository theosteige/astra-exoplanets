#!/usr/bin/env python3
"""
Step 5: Quantitative cross-check of all static receipts in bibrem3/raw/
and policy/budget/portability verification.
Outputs bibrem3/audit_summary.json (strictly relative paths, zero forbidden data).
"""
import glob
import json
import math
import os
import re

RAW_DIR = os.path.join("bibrem3", "raw")


def load_json(name):
    p = os.path.join(RAW_DIR, name)
    with open(p, "r", encoding="utf-8") as f:
        return json.load(f)


def main():
    simbad = load_json("simbad_cfa_receipt.json")
    srefs = load_json("simbad_cfa_refs_receipt.json")
    vcore = load_json("vizier_cfa_core_receipt.json")
    vrisk = load_json("vizier_cfa_risk_rot_ao_receipt.json")
    vpatch = load_json("vizier_cfa_patch_receipt.json")
    vmicro = load_json("vizier_cfa_micro_receipt.json")
    vdim = load_json("dimensionless_tables_receipt.json")
    vneg = load_json("verified_negatives_receipt.json")
    cz = load_json("crossref_zooniverse_receipt.json")
    fchk = load_json("final_checks_receipt.json")
    zdoi = load_json("zooniverse_and_doi_receipt.json")
    fsup = load_json("final_supplement_receipt.json")
    vschemas = load_json("vizier_cfa_schemas.json")
    vinv = load_json("vizier_cfa_inventory.json")

    # Total transfer bytes summed from all receipts
    receipts_bytes = {
        "simbad_cfa_receipt.json": simbad.get("total_bytes", 0),
        "simbad_cfa_refs_receipt.json": srefs.get("total_bytes", 0),
        "vizier_cfa_inventory.json": vinv.get("total_bytes", 0),
        "vizier_cfa_schemas.json": vschemas.get("total_bytes", 0),
        "vizier_cfa_core_receipt.json": vcore.get("total_bytes", 0),
        "vizier_cfa_risk_rot_ao_receipt.json": vrisk.get("total_bytes", 0),
        "vizier_cfa_patch_receipt.json": vpatch.get("total_bytes", 0),
        "vizier_cfa_micro_receipt.json": vmicro.get("total_bytes", 0),
        "crossref_zooniverse_receipt.json": cz.get("total_bytes", 0),
        "final_checks_receipt.json": fchk.get("total_bytes", 0),
        "zooniverse_and_doi_receipt.json": zdoi.get("total_bytes", 0),
        "final_supplement_receipt.json": fsup.get("total_bytes", 0),
        "dimensionless_tables_receipt.json": vdim.get("total_bytes", 0),
        "verified_negatives_receipt.json": vneg.get("total_bytes", 0),
    }
    total_transfer_bytes = sum(receipts_bytes.values())

    # Compute exact period separation & neighbor flux dilution metrics
    specs = [
        {
            "label": "KIC_9114614",
            "name": "KIC 9114614 / KOI-5616",
            "tic": 268931174,
            "gaia_dr3": "2085190786673131008",
            "p_exp_d": 117.68022408,
            "known_kois": [
                {"id": "KOI-5616.01", "status": "UNCONFIRMED (FP Mullally+15; CANDIDATE Berger+20)", "p_d": 441.619, "rp_re": 1.90}
            ],
            "prot_values_d": {"McQuillan14_VSX": 23.133, "Reinhold13": 23.118, "Santos19": 22.42},
        },
        {
            "label": "KIC_8282651",
            "name": "KIC 8282651 / KOI-2193 / Kepler-1136",
            "tic": 164671623,
            "gaia_dr3": "2106617691313437568",
            "p_exp_d": 104.53904250,
            "known_kois": [
                {"id": "Kepler-1136 b (KOI-2193.01)", "status": "CONFIRMED (Morton+16 FPP=1e-4)", "p_d": 2.3617243, "rp_re": 1.47},
                {"id": "KOI-2193.02", "status": "CANDIDATE (Rowe+15, Ofir+13, Huang+13)", "p_d": 4.1628874, "rp_re": 1.26},
            ],
            "prot_values_d": {"Santos19": 29.18, "Mazeh15": 30.78, "McQuillan13": 30.821},
        },
        {
            "label": "KIC_6036286",
            "name": "KIC 6036286 / KOI-5228",
            "tic": 394173057,
            "gaia_dr3": "2101470843027211904",
            "p_exp_d": 72.1786,
            "known_kois": [
                {"id": "KOI-5228.01", "status": "CANDIDATE (Mullally+15 PC; Berger+20 CANDIDATE; Swift+15 dPer=5545d)", "p_d": 546.533, "rp_re": 1.24}
            ],
            "prot_values_d": {"McQuillan14": 53.528, "Santos19": 52.96, "VSX_BY": 52.484, "Swift15": 53.6},
        },
    ]

    summary = {
        "audit_scope": "Independent static-only early public priority & risk audit (NO confirmation/validation claims)",
        "transfer_bytes_logged": total_transfer_bytes,
        "transfer_mb_logged": round(total_transfer_bytes / (1024 * 1024), 3),
        "targets": {},
    }

    for sp in specs:
        lbl = sp["label"]
        g_row = vcore["targets"][lbl]["gaia_dr3_target"]["rows"][0]
        g_mag0 = float(g_row["Gmag"])
        plx0 = float(g_row["Plx"])
        pmra0 = float(g_row["pmRA"])
        pmde0 = float(g_row["pmDE"])

        # Neighbor flux dilution analysis
        neighbors = []
        for nr in vcore["targets"][lbl]["gaia_dr3_nearby_20arcsec"]["rows"]:
            if nr["Source"] == sp["gaia_dr3"]:
                continue
            sep = float(nr["_r"])
            gmag = float(nr["Gmag"]) if "Gmag" in nr else None
            dg = round(gmag - g_mag0, 3) if gmag is not None else None
            flux_ratio = round(10 ** (-0.4 * dg), 4) if dg is not None else None
            plx = float(nr["Plx"]) if "Plx" in nr else None
            pmra = float(nr["pmRA"]) if "pmRA" in nr else None
            pmde = float(nr["pmDE"]) if "pmDE" in nr else None
            comoving_plx_ok = (plx is not None and abs(plx - plx0) < 0.5 and pmra is not None and math.hypot(pmra - pmra0, pmde - pmde0) < 5.0)
            neighbors.append({
                "source": nr["Source"],
                "sep_arcsec": sep,
                "gmag": gmag,
                "delta_g": dg,
                "flux_ratio_to_target": flux_ratio,
                "plx_mas": plx,
                "pmra": pmra,
                "pmde": pmde,
                "ruwe": float(nr["RUWE"]) if "RUWE" in nr else None,
                "likely_bound_astrometry": comoving_plx_ok,
                "varflag": nr.get("VarFlag"),
                "nss": nr.get("NSS"),
            })

        # Period separation ratios (static periods only)
        p_exp = sp["p_exp_d"]
        koi_seps = []
        for k in sp["known_kois"]:
            ratio = (k["p_d"] / p_exp) if k["p_d"] >= p_exp else (p_exp / k["p_d"])
            direction = "P_koi / P_exp" if k["p_d"] >= p_exp else "P_exp / P_koi"
            nearest_int = round(ratio)
            frac_off = abs(ratio - nearest_int) / nearest_int if nearest_int > 0 else 1.0
            koi_seps.append({
                **k,
                "ratio_expr": direction,
                "ratio": round(ratio, 4),
                "nearest_int": nearest_int,
                "rel_offset_from_int_pct": round(100.0 * frac_off, 2),
            })

        rot_seps = {}
        for rsrc, prot in sp["prot_values_d"].items():
            ratio = p_exp / prot
            nearest_int = round(ratio)
            frac_off = abs(ratio - nearest_int) / nearest_int
            rot_seps[rsrc] = {
                "prot_d": prot,
                "p_exp_over_prot": round(ratio, 4),
                "nearest_int_harmonic": nearest_int,
                "rel_offset_from_int_pct": round(100.0 * frac_off, 2),
            }

        kepler_yr_ratio = 372.5 / p_exp

        summary["targets"][lbl] = {
            "identity": {
                "name": sp["name"],
                "tic": sp["tic"],
                "gaia_dr3": sp["gaia_dr3"],
                "p_exp_d": p_exp,
                "simbad_main_id": simbad["targets"][lbl]["basic"][0]["main_id"],
                "simbad_otype": simbad["targets"][lbl]["basic"][0]["otype"],
                "simbad_ref_count": len(srefs["targets"][lbl]["refs"]),
            },
            "gaia_dr3_static": {
                "plx_mas": plx0,
                "e_plx_mas": float(g_row["e_Plx"]),
                "dist_pc_invplx": round(1000.0 / plx0, 1),
                "pm_mas_yr": float(g_row["PM"]),
                "ruwe": float(g_row["RUWE"]),
                "ipd_fmp": int(g_row["IPDfmp"]),
                "ipd_fow": int(g_row["IPDfow"]),
                "nss": int(g_row["NSS"]),
                "dup": int(g_row["Dup"]),
                "gmag": g_mag0,
                "bp_rp": float(g_row["BP-RP"]),
                "varflag": g_row["VarFlag"],
            },
            "period_separation_vs_known_clocks": koi_seps,
            "period_vs_stellar_rotation": rot_seps,
            "kepler_yr_over_p_exp": round(kepler_yr_ratio, 4),
            "gaia_neighbors_within_20arcsec": neighbors,
            "neighbors_within_12arcsec_count": sum(1 for n in neighbors if n["sep_arcsec"] <= 12.0),
            "sum_neighbor_flux_ratio_within_12arcsec": round(
                sum(n["flux_ratio_to_target"] or 0.0 for n in neighbors if n["sep_arcsec"] <= 12.0), 4
            ),
        }

    # Check disk usage of bibrem3/
    disk_bytes = 0
    file_count = 0
    abs_path_leaks = []
    for root, _, files in os.walk("bibrem3"):
        for fn in files:
            fp = os.path.join(root, fn)
            file_count += 1
            disk_bytes += os.path.getsize(fp)
            if fn.endswith((".json", ".md", ".tsv", ".py")):
                with open(fp, "r", encoding="utf-8", errors="ignore") as f:
                    txt = f.read()
                if ("/" + "Users/") in txt or ("/" + "home/") in txt:
                    abs_path_leaks.append(fp)

    summary["resource_and_portability_check"] = {
        "bibrem3_files": file_count,
        "bibrem3_disk_bytes": disk_bytes,
        "bibrem3_disk_mb": round(disk_bytes / (1024 * 1024), 3),
        "disk_limit_mb": 18.0,
        "transfer_limit_mb": 200.0,
        "abs_path_leaks": abs_path_leaks,
    }

    out_path = os.path.join("bibrem3", "audit_summary.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
