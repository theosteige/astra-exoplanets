#!/usr/bin/env python3
"""Step 3b: Fix Gaia DR3 RA_ICRS/DE_ICRS coordinates for full 100\" neighborhood analysis + Huber+ 2016 EPIC identity confirmation."""
from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import netutil
import vizier_cfa

GAIA_STATIC_COLS = [
    "Source", "DR3Name", "RA_ICRS", "DE_ICRS",
    "Plx", "e_Plx", "RPlx", "PM", "pmRA", "e_pmRA", "pmDE", "e_pmDE",
    "RUWE", "epsi", "sepsi", "gofAL", "Solved", "NgAL", "Nper",
    "IPDgofha", "IPDfmp", "IPDfow", "Dup",
    "Gmag", "e_Gmag", "BPmag", "e_BPmag", "RPmag", "e_RPmag", "BP-RP",
    "E(BP/RP)", "NBPcont", "NBPblend", "NRPcont", "NRPblend",
    "VarFlag", "NSS", "QSO", "Gal", "PQSO", "PGal", "PSS",
    "Teff", "logg", "[Fe/H]", "Dist", "AG", "E(BP-RP)",
    "2MASS", "d2MASS", "AllWISE", "PS1", "SDSS13", "RAJ2000", "DEJ2000",
]


def flt(val):
    try:
        if val is None or str(val).strip() == "":
            return None
        return float(val)
    except Exception:
        return None


def propagate_ra_dec(ra_deg, dec_deg, pmra_masyr, pmde_masyr, epoch_from, epoch_to):
    dt = epoch_to - epoch_from
    pmra = pmra_masyr or 0.0
    pmde = pmde_masyr or 0.0
    cosd = math.cos(math.radians(dec_deg))
    ra_new = ra_deg + (pmra / 3600000.0) * dt / max(cosd, 1e-6)
    dec_new = dec_deg + (pmde / 3600000.0) * dt
    return ra_new, dec_new


def angsep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    c = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)
    return math.degrees(math.acos(max(-1.0, min(1.0, c)))) * 3600.0


def main():
    targets = json.loads((netutil.ROOT / "targets_static.json").read_text())

    # Check Huber+ 2016 ReadMe first
    rm_huber = vizier_cfa.fetch_readme("J/ApJS/224/2", purpose="readme:J/ApJS/224/2")
    huber_cols_avail = [c["label"] for c in rm_huber.get("tables", {}).get("table5.dat", [])]
    print("Huber+ 2016 blind_hit:", rm_huber.get("blind_hit"), "table5 cols:", huber_cols_avail[:30])

    out = {"huber2016_readme": {"ok": rm_huber["ok"], "blind_hit": rm_huber["blind_hit"], "title": rm_huber.get("title")}, "targets": {}, "positive_controls": {}}

    huber_select = [c for c in ["EPIC", "RAdeg", "DEdeg", "Kpmag", "Teff", "logg", "[Fe/H]", "Rad", "Mass", "rho", "Dist", "E(B-V)", "Flag"] if c in huber_cols_avail]
    if not huber_select:
        huber_select = ["EPIC", "Teff", "Rad", "Mass", "Dist"]

    for label, t in targets.items():
        ra0 = float(t["ra"])
        dec0 = float(t["dec"])
        gaia_id = str(t["Gaia"])
        epic_id = str(t["epic"])

        h_res = vizier_cfa.query_asu(
            "J/ApJS/224/2/table5",
            out_cols=huber_select,
            filters={"EPIC": epic_id},
            out_max=5,
            purpose=f"huber2016_epic:{label}",
        )

        g_cone = vizier_cfa.query_asu(
            "I/355/gaiadr3",
            out_cols=GAIA_STATIC_COLS,
            ra=ra0,
            dec=dec0,
            radius_arcsec=100.0,
            out_max=1000,
            purpose=f"gaia_cone_100as_fixed:{label}",
        )

        # Find target row inside g_cone
        tgt_row = next((r for r in g_cone["rows"] if r.get("Source") == gaia_id), {})
        t_ra16 = flt(tgt_row.get("RA_ICRS")) or ra0
        t_de16 = flt(tgt_row.get("DE_ICRS")) or dec0
        t_pmra = flt(tgt_row.get("pmRA")) or flt(t["pmra"]) or 0.0
        t_pmde = flt(tgt_row.get("pmDE")) or flt(t["pmdec"]) or 0.0
        t_plx = flt(tgt_row.get("Plx"))
        t_gmag = flt(tgt_row.get("Gmag")) or flt(t["G"])
        t_rpmag = flt(tgt_row.get("RPmag"))

        nbrs = []
        for row in g_cone["rows"]:
            src = row.get("Source", "")
            is_self = (src == gaia_id)
            n_ra16 = flt(row.get("RA_ICRS"))
            n_de16 = flt(row.get("DE_ICRS"))
            n_pmra = flt(row.get("pmRA")) or 0.0
            n_pmde = flt(row.get("pmDE")) or 0.0
            n_g = flt(row.get("Gmag"))
            n_rp = flt(row.get("RPmag"))

            seps = {}
            if n_ra16 is not None and n_de16 is not None:
                for ep_name, ep_yr in [("2000", 2000.0), ("2015_C5", 2015.4), ("2016_GDR3", 2016.0), ("2018_C18", 2018.4)]:
                    tr, td = propagate_ra_dec(t_ra16, t_de16, t_pmra, t_pmde, 2016.0, ep_yr)
                    nr, nd = propagate_ra_dec(n_ra16, n_de16, n_pmra, n_pmde, 2016.0, ep_yr)
                    seps[ep_name] = round(angsep_arcsec(tr, td, nr, nd), 3)

            dG = round(n_g - t_gmag, 3) if (n_g is not None and t_gmag is not None) else None
            dRP = round(n_rp - t_rpmag, 3) if (n_rp is not None and t_rpmag is not None) else None
            fr_G = round(10.0 ** (-0.4 * dG), 6) if dG is not None else None
            fr_RP = round(10.0 ** (-0.4 * dRP), 6) if dRP is not None else None
            dmax_G = round(fr_G / (1.0 + fr_G), 6) if fr_G is not None else None
            dmax_RP = round(fr_RP / (1.0 + fr_RP), 6) if fr_RP is not None else None
            dpm = round(math.hypot(n_pmra - t_pmra, n_pmde - t_pmde), 3) if (flt(row.get("pmRA")) is not None and flt(row.get("pmDE")) is not None) else None

            nbrs.append({
                "Source": src,
                "is_self": is_self,
                "vizier_r_as": row.get("_r"),
                "sep_2016_as": seps.get("2016_GDR3"),
                "sep_2015_C5_as": seps.get("2015_C5"),
                "sep_2018_C18_as": seps.get("2018_C18"),
                "sep_2000_as": seps.get("2000"),
                "RA_ICRS": row.get("RA_ICRS"),
                "DE_ICRS": row.get("DE_ICRS"),
                "Gmag": row.get("Gmag"),
                "RPmag": row.get("RPmag"),
                "BP-RP": row.get("BP-RP"),
                "dG": dG,
                "dRP": dRP,
                "flux_ratio_G": fr_G,
                "flux_ratio_RP": fr_RP,
                "max_blend_depth_G": dmax_G,
                "max_blend_depth_RP": dmax_RP,
                "Plx": row.get("Plx"),
                "e_Plx": row.get("e_Plx"),
                "pmRA": row.get("pmRA"),
                "pmDE": row.get("pmDE"),
                "dPM_masyr": dpm,
                "RUWE": row.get("RUWE"),
                "IPDfmp": row.get("IPDfmp"),
                "VarFlag": row.get("VarFlag"),
                "NSS": row.get("NSS"),
                "QSO": row.get("QSO"),
                "Gal": row.get("Gal"),
                "Teff": row.get("Teff"),
            })

        nbrs.sort(key=lambda x: (9999.0 if x["sep_2016_as"] is None else x["sep_2016_as"]))

        csv_path = netutil.ROOT / "tables" / f"gaia_dr3_100as_{label}.csv"
        with csv_path.open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(nbrs[0].keys()))
            w.writeheader()
            w.writerows(nbrs)

        non_self = [x for x in nbrs if not x["is_self"]]
        out["targets"][label] = {
            "huber2016_epic": h_res["rows"],
            "counts": {
                "total_100as_excl_self": len(non_self),
                "within_4as": len([x for x in non_self if x["sep_2016_as"] <= 4.0]),
                "within_10as": len([x for x in non_self if x["sep_2016_as"] <= 10.0]),
                "within_20as": len([x for x in non_self if x["sep_2016_as"] <= 20.0]),
                "within_40as": len([x for x in non_self if x["sep_2016_as"] <= 40.0]),
                "within_60as": len([x for x in non_self if x["sep_2016_as"] <= 60.0]),
            },
            "all_neighbors_100as": non_self,
        }

        print(f"\n=== TARGET {label} (Huber2016: {h_res['rows']}) ===")
        print("Counts:", out["targets"][label]["counts"])
        for x in non_self:
            print(
                f"  sep16={x['sep_2016_as']:6.2f}\" (C5={x['sep_2015_C5_as']:6.2f}\", C18={x['sep_2018_C18_as']:6.2f}\", 2000={x['sep_2000_as']:6.2f}\") "
                f"src={x['Source']} G={x['Gmag']} dG={x['dG']} dRP={x['dRP']} dmaxRP={x['max_blend_depth_RP']} "
                f"Plx={x['Plx']} dPM={x['dPM_masyr']} RUWE={x['RUWE']} Var={x['VarFlag']} NSS={x['NSS']}"
            )

    # Positive control on Huber+ 2016
    pc_h = vizier_cfa.query_asu("J/ApJS/224/2/table5", out_cols=huber_select, filters={"EPIC": "210490365"}, out_max=5, purpose="pc:huber2016_K2-25")
    out["positive_controls"]["huber2016_K2_25"] = {"ok": pc_h["ok"], "n_rows": pc_h["n_rows"], "rows": pc_h["rows"]}

    (netutil.ROOT / "raw" / "03b_gaia_100as_and_epic.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
