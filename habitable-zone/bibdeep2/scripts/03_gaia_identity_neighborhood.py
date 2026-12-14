#!/usr/bin/env python3
"""Step 3: CfA VizieR identity confirmation, 100\" Gaia DR3 static neighborhood, blend/dilution, PM propagation, and multiplicity audit."""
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
    "Source", "DR3Name", "RAdeg", "DEdeg",
    "Plx", "e_Plx", "RPlx", "PM", "pmRA", "e_pmRA", "pmDE", "e_pmDE",
    "RUWE", "epsi", "sepsi", "gofAL", "Solved", "NgAL", "Nper",
    "IPDgofha", "IPDfmp", "IPDfow", "Dup",
    "Gmag", "e_Gmag", "BPmag", "e_BPmag", "RPmag", "e_RPmag", "BP-RP",
    "E(BP/RP)", "NBPcont", "NBPblend", "NRPcont", "NRPblend",
    "VarFlag", "NSS", "QSO", "Gal", "PQSO", "PGal", "PSS",
    "Teff", "logg", "[Fe/H]", "Dist", "AG", "E(BP-RP)",
    "2MASS", "d2MASS", "AllWISE", "PS1", "SDSS13", "RAJ2000", "DEJ2000",
]

PARAMP_STATIC_COLS = [
    "Source", "Pstar", "PWD", "Pbin", "Teff", "logg", "[Fe/H]", "Dist",
    "GMAG", "Rad", "Rad-Flame", "Lum-Flame", "Mass-Flame", "Age-Flame",
    "Teff1-MSC", "Teff2-MSC", "Dist-MSC",
]

EPIC_STATIC_COLS = [
    "ID", "RAdeg", "DEdeg", "UCAC4", "2MASS", "SDSS", "OType", "Kpflag", "Sflag",
    "pmRA", "pmDEC", "plx", "Kpmag", "Jmag", "Hmag", "Ksmag",
    "Teff", "logg", "[Fe/H]", "Rad", "Mass", "rho", "Dist", "Prox", "Kflag",
]

TIC82_STATIC_COLS = [
    "TIC", "RAdeg", "DEdeg", "UCAC4", "2MASS", "WISEA", "GAIA", "S/G",
    "pmRA", "pmDE", "Plx", "Gmag", "Tmag", "BPmag", "RPmag",
    "Teff", "logg", "Rad", "Mass", "LClass", "Lum", "Dist",
    "Ncont", "Rcont", "Disp", "m_TIC", "Flag",
]

TWOMASS_STATIC_COLS = [
    "2MASS", "RAJ2000", "DEJ2000", "Jmag", "e_Jmag", "Hmag", "e_Hmag", "Kmag", "e_Kmag",
    "Qflg", "Rflg", "Bflg", "Cflg", "Xflg",
]

BJ21_COLS = ["Source", "rgeo", "b_rgeo", "B_rgeo", "rpgeo", "b_rpgeo", "B_rpgeo", "Flag"]

WDS_COLS = ["WDS", "Disc", "Comp", "Obs1", "Obs2", "Nobs", "pa1", "pa2", "sep1", "sep2", "mag1", "mag2", "SpType", "Notes"]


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
    out = {"targets": {}, "positive_controls": {}, "simbad_like_check": {}}

    # Extra SIMBAD ident LIKE sanity check (confirm no alternate formatting of IDs)
    SIMBAD_TAP = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
    for label, t in targets.items():
        tm_short = t["tm_name"].replace("2MASS ", "")
        q = (
            "SELECT i.id, b.main_id, b.otype FROM ident AS i JOIN basic AS b ON i.oidref = b.oid "
            f"WHERE i.id LIKE '%{t['epic']}%' OR i.id LIKE '%{t['Gaia']}%' OR i.id LIKE '%{tm_short}%' OR i.id LIKE '%{t['tid']}%'"
        )
        r = netutil.fetch(
            SIMBAD_TAP,
            method="POST",
            data={"request": "doQuery", "lang": "adql", "format": "json", "query": q},
            purpose=f"simbad_ident_like:{label}",
        )
        if r["ok"]:
            js = json.loads(r["text"])
            out["simbad_like_check"][label] = js.get("data", [])
        else:
            out["simbad_like_check"][label] = {"error": r["error"]}

    for label, t in targets.items():
        ra0 = float(t["ra"])
        dec0 = float(t["dec"])
        gaia_id = str(t["Gaia"])
        epic_id = str(t["epic"])
        tic_id = str(t["tid"])

        # 1. Exact identity checks
        g_exact = vizier_cfa.query_asu(
            "I/355/gaiadr3",
            out_cols=GAIA_STATIC_COLS,
            filters={"Source": gaia_id},
            out_max=5,
            purpose=f"gaia_exact:{label}",
        )
        paramp = vizier_cfa.query_asu(
            "I/355/paramp",
            out_cols=PARAMP_STATIC_COLS,
            filters={"Source": gaia_id},
            out_max=5,
            purpose=f"gaia_paramp:{label}",
        )
        epic_res = vizier_cfa.query_asu(
            "IV/34/epic",
            out_cols=EPIC_STATIC_COLS,
            filters={"ID": epic_id},
            out_max=5,
            purpose=f"epic_exact:{label}",
        )
        tic_res = vizier_cfa.query_asu(
            "IV/39/tic82",
            out_cols=TIC82_STATIC_COLS,
            filters={"TIC": tic_id},
            out_max=5,
            purpose=f"tic82_exact:{label}",
        )
        tm_res = vizier_cfa.query_asu(
            "II/246/out",
            out_cols=TWOMASS_STATIC_COLS,
            ra=ra0,
            dec=dec0,
            radius_arcsec=10.0,
            out_max=10,
            purpose=f"2mass_10as:{label}",
        )
        bj_res = vizier_cfa.query_asu(
            "I/352/gedr3dis",
            out_cols=BJ21_COLS,
            filters={"Source": gaia_id},
            out_max=5,
            purpose=f"bj21_exact:{label}",
        )

        # 2. Gaia DR3 100-arcsec static neighborhood
        g_cone = vizier_cfa.query_asu(
            "I/355/gaiadr3",
            out_cols=GAIA_STATIC_COLS,
            ra=ra0,
            dec=dec0,
            radius_arcsec=100.0,
            out_max=1000,
            purpose=f"gaia_cone_100as:{label}",
        )

        # 3. Gaia DR3 wider 300-arcsec co-moving companion scan (lightweight columns only)
        g_wide = vizier_cfa.query_asu(
            "I/355/gaiadr3",
            out_cols=["Source", "RAdeg", "DEdeg", "Plx", "e_Plx", "pmRA", "e_pmRA", "pmDE", "e_pmDE", "Gmag", "BP-RP", "RUWE", "VarFlag", "NSS"],
            ra=ra0,
            dec=dec0,
            radius_arcsec=300.0,
            out_max=2000,
            purpose=f"gaia_wide_300as_comoving:{label}",
        )

        # 4. WDS and Gaia DR3 NSS within 100 arcsec (strictly non-RV, non-T0 columns)
        wds_res = vizier_cfa.query_asu(
            "B/wds/wds",
            out_cols=WDS_COLS,
            ra=ra0,
            dec=dec0,
            radius_arcsec=100.0,
            out_max=50,
            purpose=f"wds_100as:{label}",
        )
        nss_hits = {}
        for tbl, cols in [
            ("I/357/tbooc", ["Source", "NSSmodel", "Per", "e_Per", "ecc", "Signi", "amaj", "incl", "Flags"]),
            ("I/357/acc7", ["Source", "NSSmodel", "dpmRA", "dpmDE", "Signi", "Flags"]),
            ("I/357/acc9", ["Source", "NSSmodel", "dpmRA", "dpmDE", "ddpmRA", "ddpmDE", "Signi", "Flags"]),
            ("I/357/tboeb", ["Source", "NSSmodel", "Per", "ecc", "inc", "Signi", "Flags"]),
        ]:
            res_n = vizier_cfa.query_asu(
                tbl,
                out_cols=cols,
                ra=ra0,
                dec=dec0,
                radius_arcsec=100.0,
                out_max=50,
                purpose=f"nss_100as:{tbl}:{label}",
            )
            nss_hits[tbl] = res_n["rows"]

        # Analyze target primary row from Gaia DR3
        tgt_row = g_exact["rows"][0] if g_exact["rows"] else {}
        t_ra16 = flt(tgt_row.get("RAdeg")) or ra0
        t_de16 = flt(tgt_row.get("DEdeg")) or dec0
        t_pmra = flt(tgt_row.get("pmRA")) or flt(t["pmra"]) or 0.0
        t_pmde = flt(tgt_row.get("pmDE")) or flt(t["pmdec"]) or 0.0
        t_plx = flt(tgt_row.get("Plx"))
        t_eplx = flt(tgt_row.get("e_Plx")) or 0.1
        t_gmag = flt(tgt_row.get("Gmag")) or flt(t["G"])
        t_rpmag = flt(tgt_row.get("RPmag"))
        t_bprp = flt(tgt_row.get("BP-RP"))

        # Derived static photometric HR-diagram quantities
        abs_mg = None
        if t_plx and t_plx > 0 and t_gmag is not None:
            dist_pc = 1000.0 / t_plx
            abs_mg = round(t_gmag - 5.0 * math.log10(dist_pc / 10.0), 3)
        else:
            dist_pc = None

        # Process 100" neighborhood: dilution, PM epochs, NSS/VarFlag, co-moving check
        nbr_processed = []
        for row in g_cone["rows"]:
            src = row.get("Source", "")
            is_self = (src == gaia_id)
            n_ra16 = flt(row.get("RAdeg"))
            n_de16 = flt(row.get("DEdeg"))
            n_pmra = flt(row.get("pmRA")) or 0.0
            n_pmde = flt(row.get("pmDE")) or 0.0
            n_plx = flt(row.get("Plx"))
            n_eplx = flt(row.get("e_Plx"))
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

            dpm = None
            if flt(row.get("pmRA")) is not None and flt(row.get("pmDE")) is not None:
                dpm = round(math.hypot(n_pmra - t_pmra, n_pmde - t_pmde), 3)

            rec = {
                "Source": src,
                "is_self": is_self,
                "sep_2016_as": seps.get("2016_GDR3"),
                "sep_2015_C5_as": seps.get("2015_C5"),
                "sep_2018_C18_as": seps.get("2018_C18"),
                "sep_2000_as": seps.get("2000"),
                "RAdeg": row.get("RAdeg"),
                "DEdeg": row.get("DEdeg"),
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
            }
            nbr_processed.append(rec)

        nbr_processed.sort(key=lambda x: (9999.0 if x["sep_2016_as"] is None else x["sep_2016_as"]))

        # Save full 100" table CSV
        csv_path = netutil.ROOT / "tables" / f"gaia_dr3_100as_{label}.csv"
        if nbr_processed:
            with csv_path.open("w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=list(nbr_processed[0].keys()))
                w.writeheader()
                w.writerows(nbr_processed)

        # Co-moving scan out to 300 arcsec (dPM < 15 mas/yr and |dPlx| < 3 mas or within 3 sigma)
        comoving_300as = []
        for row in g_wide["rows"]:
            if row.get("Source") == gaia_id:
                continue
            npmra = flt(row.get("pmRA"))
            npmde = flt(row.get("pmDE"))
            nplx = flt(row.get("Plx"))
            neplx = flt(row.get("e_Plx")) or 0.5
            if npmra is None or npmde is None:
                continue
            dpm = math.hypot(npmra - t_pmra, npmde - t_pmde)
            plx_ok = True
            if t_plx is not None and nplx is not None:
                sig = math.hypot(t_eplx, neplx)
                plx_ok = (abs(nplx - t_plx) <= max(2.5, 4.0 * sig))
            if dpm <= 20.0 and plx_ok:
                n_ra = flt(row.get("RAdeg"))
                n_de = flt(row.get("DEdeg"))
                sep = round(angsep_arcsec(t_ra16, t_de16, n_ra, n_de), 2) if n_ra and n_de else None
                comoving_300as.append({
                    "Source": row.get("Source"),
                    "sep_as": sep,
                    "proj_sep_AU": round(sep * dist_pc, 0) if (sep and dist_pc) else None,
                    "Gmag": row.get("Gmag"),
                    "BP-RP": row.get("BP-RP"),
                    "Plx": row.get("Plx"),
                    "e_Plx": row.get("e_Plx"),
                    "pmRA": row.get("pmRA"),
                    "pmDE": row.get("pmDE"),
                    "dPM_masyr": round(dpm, 3),
                    "RUWE": row.get("RUWE"),
                    "VarFlag": row.get("VarFlag"),
                    "NSS": row.get("NSS"),
                })

        # Summaries of close/notable neighbors
        non_self = [x for x in nbr_processed if not x["is_self"]]
        within_10 = [x for x in non_self if x["sep_2016_as"] is not None and x["sep_2016_as"] <= 10.0]
        within_20 = [x for x in non_self if x["sep_2016_as"] is not None and x["sep_2016_as"] <= 20.0]
        within_40 = [x for x in non_self if x["sep_2016_as"] is not None and x["sep_2016_as"] <= 40.0]
        var_or_nss_100 = [
            x for x in non_self
            if (x.get("VarFlag") and x["VarFlag"] not in ("NOT_AVAILABLE", ""))
            or (x.get("NSS") and x["NSS"] not in ("0", ""))
        ]
        bright_100 = [x for x in non_self if x["dG"] is not None and x["dG"] <= 1.0]

        out["targets"][label] = {
            "gaia_dr3_exact": tgt_row,
            "derived_static": {
                "dist_plx_pc": round(dist_pc, 2) if dist_pc else None,
                "M_G": abs_mg,
                "BP_RP": t_bprp,
                "PM_tot_masyr": round(math.hypot(t_pmra, t_pmde), 3),
            },
            "gaia_paramp": paramp["rows"],
            "epic_exact": epic_res["rows"],
            "tic82_exact": tic_res["rows"],
            "twomass_10as": tm_res["rows"],
            "bailer_jones_2021": bj_res["rows"],
            "wds_100as": wds_res["rows"],
            "nss_100as": nss_hits,
            "neighborhood_counts": {
                "total_100as_excl_self": len(non_self),
                "within_4as": len([x for x in non_self if x["sep_2016_as"] is not None and x["sep_2016_as"] <= 4.0]),
                "within_10as": len(within_10),
                "within_20as": len(within_20),
                "within_40as": len(within_40),
                "var_or_nss_within_100as": len(var_or_nss_100),
                "bright_dG_le_1_within_100as": len(bright_100),
            },
            "neighbors_within_40as": within_40,
            "neighbors_var_or_nss_100as": var_or_nss_100,
            "neighbors_bright_100as": bright_100,
            "comoving_candidates_300as": comoving_300as,
        }

    # Positive controls on CfA VizieR
    pc_epic = vizier_cfa.query_asu("IV/34/epic", out_cols=["ID", "2MASS", "Kpmag", "Teff"], filters={"ID": "210490365"}, out_max=5, purpose="pc:epic_K2-25")
    pc_wds = vizier_cfa.query_asu("B/wds/wds", out_cols=["WDS", "Disc", "Comp", "sep2", "mag1", "mag2"], ra=113.6494, dec=31.8883, radius_arcsec=30.0, out_max=5, purpose="pc:wds_Castor")
    out["positive_controls"] = {
        "epic_K2_25": {"ok": pc_epic["ok"], "n_rows": pc_epic["n_rows"], "rows": pc_epic["rows"]},
        "wds_Castor": {"ok": pc_wds["ok"], "n_rows": pc_wds["n_rows"], "rows": pc_wds["rows"][:2]},
    }

    (netutil.ROOT / "raw" / "03_gaia_identity_neighborhood.json").write_text(json.dumps(out, indent=2) + "\n")

    # Compact console summary
    for label in ("A", "B"):
        v = out["targets"][label]
        g = v["gaia_dr3_exact"]
        print(f"=== TARGET {label} ===")
        print("SIMBAD LIKE:", out["simbad_like_check"][label])
        print("Gaia DR3:", {k: g.get(k) for k in ["Source", "Plx", "e_Plx", "pmRA", "pmDE", "RUWE", "epsi", "sepsi", "IPDfmp", "IPDfow", "IPDgofha", "Dup", "Gmag", "BP-RP", "E(BP/RP)", "VarFlag", "NSS", "2MASS", "d2MASS"]})
        print("Derived:", v["derived_static"])
        print("BJ21:", v["bailer_jones_2021"])
        print("Paramp:", v["gaia_paramp"])
        print("EPIC:", v["epic_exact"])
        print("TIC82:", v["tic82_exact"])
        print("2MASS:", v["twomass_10as"])
        print("WDS 100as:", v["wds_100as"])
        print("NSS 100as:", {k: len(r) for k, r in v["nss_100as"].items()})
        print("Neighborhood counts:", v["neighborhood_counts"])
        print("Within 40as:", [(x["Source"], x["sep_2016_as"], x["sep_2000_as"], x["Gmag"], x["dG"], x["dRP"], x["max_blend_depth_RP"], x["VarFlag"], x["NSS"]) for x in v["neighbors_within_40as"]])
        print("Var/NSS 100as:", [(x["Source"], x["sep_2016_as"], x["Gmag"], x["dG"], x["VarFlag"], x["NSS"]) for x in v["neighbors_var_or_nss_100as"]])
        print("Co-moving 300as:", v["comoving_candidates_300as"])
    print("Positive controls:", json.dumps(out["positive_controls"], indent=2))


if __name__ == "__main__":
    main()
