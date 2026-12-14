#!/usr/bin/env python3
"""Step 3: Schema-verified, allowlisted CfA VizieR static catalog queries for all 6 targets."""
import json
import os
import re
import urllib.parse
from audit_client import AuditClient, TARGETS

VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"

# Hard forbidden-column regex guard (case-insensitive)
FORBIDDEN_COL_RE = re.compile(
    r"(^|_)(epoch|bjd0?|hjd0?|mjd|t0|time\d*|timeref|tperi|ttv\w*|rv\w*|vrad|velmean|dvel|k1|k2|lc|ts|spec|img|fits|file)$",
    re.IGNORECASE,
)

# (table_name, cone_arcsec, allowlist_columns, category)
QUERY_PLAN = [
    # Tier 1: Astrometry, close neighbors, contamination
    (
        "I/355/gaiadr3",
        30,
        [
            "Source", "RA_ICRS", "DE_ICRS", "Plx", "e_Plx", "PM", "pmRA", "e_pmRA",
            "pmDE", "e_pmDE", "RUWE", "epsi", "sepsi", "IPDfmp", "IPDfow", "Dup",
            "NSS", "VarFlag", "Gmag", "BPmag", "RPmag", "BP-RP", "E(BP/RP)",
            "Teff", "logg", "[Fe/H]", "Dist", "AG",
        ],
        "astrometry_neighbors",
    ),
    (
        "V/133/kic",
        10,
        ["KIC", "RAJ2000", "DEJ2000", "kepmag", "Teff", "logg", "[Fe/H]", "R*", "gmag", "rmag", "Jmag", "Hmag", "Kmag", "sg", "v", "cq", "pq", "aq"],
        "core_catalog",
    ),
    (
        "IV/39/tic82",
        10,
        ["TIC", "KIC", "GAIA", "2MASS", "Tmag", "Gmag", "Teff", "logg", "[M/H]", "Rad", "Mass", "Lum", "LClass", "Dist", "Ncont", "Rcont", "Disp", "m_TIC", "WDFl"],
        "core_catalog",
    ),
    # Tier 2: Stellar properties & multiplicity flags
    (
        "J/AJ/159/280/table1",
        5,
        ["KIC", "gmag", "Ksmag", "plx", "e_plx", "[Fe/H]", "RUWE", "Ncomp", "KsCorr", "State"],
        "stellar_props",
    ),
    (
        "J/AJ/159/280/table2",
        5,
        ["KIC", "Mass", "E_Mass", "e_Mass", "Teff", "E_Teff", "e_Teff", "logg", "E_logg", "e_logg", "[Fe/H]", "Rad", "E_Rad", "e_Rad", "rho", "Lum", "Age", "f_Age", "Dist", "Avmag", "GOF"],
        "stellar_props",
    ),
    (
        "J/ApJ/952/131/table1",
        5,
        ["KIC", "Teff", "logg", "Mstar", "Rstar", "Age", "RUWE", "flSp", "flKOI", "flBin", "flag"],
        "stellar_props",
    ),
    (
        "J/MNRAS/457/2877/table1",
        5,
        ["KIC", "Pdwarf", "Teff", "e_Teff", "[Fe/H]", "R*", "e_R*", "M*", "e_M*", "Dist"],
        "stellar_props",
    ),
    (
        "J/ApJ/892/31/table6",
        5,
        ["2MASS", "Gaia", "Teff", "[Fe/H]", "SpT", "TeffA", "[M/H]A", "Safe"],
        "stellar_props",
    ),
    (
        "J/ApJS/236/42/giants",
        10,
        ["KIC", "Kpmag", "numax", "Delnu"],
        "stellar_props",
    ),
    # Tier 3: Prior transit / EB / KOI / TCE / single-dip / variable catalogs (30" cone to catch neighbors too!)
    (
        "J/AJ/151/68/catalog",
        30,
        ["KIC", "HB", "DV", "Per", "e_Per", "Morph", "Kpmag", "Teff"],
        "eb_transit_var",
    ),
    (
        "J/AJ/151/68/table9",
        30,
        ["KIC", "Depth", "W"],
        "eb_transit_var",
    ),
    (
        "J/ApJS/235/38/kic",
        30,
        ["KIC", "PapVII", "M17", "Ninv", "Nscr", "HZ", "FP", "Nttv"],
        "eb_transit_var",
    ),
    (
        "J/ApJS/235/38/table7",
        30,
        ["KOI", "f_KOI", "KIC", "Kepler", "Per", "Rp", "Tstar", "Rstar", "MES", "Score"],
        "eb_transit_var",
    ),
    (
        "J/ApJS/224/12/tce",
        30,
        ["KIC", "FP", "P", "Period", "Dur", "MES", "KOI", "Disp", "NFlag", "SFlag", "CFlag", "EFlag", "Note"],
        "eb_transit_var",
    ),
    (
        "J/ApJS/217/31/KOIs",
        30,
        ["KOI", "KIC", "TCE", "FP", "V-Shape", "Flag", "Per", "e_Per", "Depth", "Rad"],
        "eb_transit_var",
    ),
    (
        "J/ApJ/807/45/table3",
        30,
        ["KIC", "Per", "Rp", "Fp", "St"],
        "eb_transit_var",
    ),
    (
        "J/ApJ/807/45/table9",
        30,
        ["KIC", "KOI", "Per", "Rp", "Fp", "Ref"],
        "eb_transit_var",
    ),
    (
        "J/ApJS/258/16/tess-ebs",
        30,
        ["TIC", "m_TIC", "Tmag", "Per", "e_Per", "Morph"],
        "eb_transit_var",
    ),
    (
        "J/ApJS/254/39/table2",
        30,
        ["TIC", "TOI", "Name", "Tdisp", "Edisp", "Tmag", "Per", "e_Per", "Tdur", "Tdepth", "Comment"],
        "eb_transit_var",
    ),
    (
        "B/vsx/vsx",
        30,
        ["OID", "Name", "Type", "max", "min", "Period", "Sp"],
        "eb_transit_var",
    ),
    (
        "I/358/vclassre",
        30,
        ["Source", "Classifier", "Class", "ClassSc"],
        "eb_transit_var",
    ),
    (
        "I/358/veb",
        30,
        ["Source", "Rank", "Freq", "e_Freq", "DepthGauss1", "DepthGauss2"],
        "eb_transit_var",
    ),
    (
        "J/ApJS/249/18/table2",
        30,
        ["ID", "Per", "gmag", "rmag", "gAmp", "rAmp", "Type"],
        "eb_transit_var",
    ),
    (
        "II/366/catv2021",
        30,
        ["ASASSN-V", "OName", "Vmag", "Amp", "Per", "Type", "Prob"],
        "eb_transit_var",
    ),
    # Tier 4: Published stellar rotation & flares
    (
        "J/ApJS/211/24/table1",
        5,
        ["KIC", "Teff", "Mass", "Prot", "e_Prot", "n_Prot", "Rper", "LPH", "w"],
        "rotation_activity",
    ),
    (
        "J/ApJS/244/21/table3",
        5,
        ["KIC", "Kpmag", "Teff", "logg", "Mass", "Prot", "E_Prot", "Sph", "E_Sph", "Fl1", "DMK", "Fl2", "Fl3", "Fl4", "Fl5"],
        "rotation_activity",
    ),
    (
        "J/ApJS/244/21/table4",
        5,
        ["KIC", "Kpmag", "Teff", "logg", "Mass", "Fl1", "DMK", "Fl2", "Fl3", "Fl4", "Fl5"],
        "rotation_activity",
    ),
    (
        "J/ApJS/244/21/table5",
        5,
        ["KIC", "Prot1", "E_Prot1", "Prot2", "E_Prot2", "Prot3", "E_Prot3", "Fl1", "Fl2", "Fl3", "Fl4", "Fl5"],
        "rotation_activity",
    ),
    (
        "J/A+A/678/A24/tablec1",
        5,
        ["KIC", "ProtACF", "LPH", "ProtGPS", "hIP", "SNR", "ProtFin", "Method", "ProtMcQ14", "ProtS21"],
        "rotation_activity",
    ),
    (
        "J/A+A/583/A65/table2",
        5,
        ["KIC", "Teff", "Pmin", "Pmax", "alpha", "dOmega", "Age"],
        "rotation_activity",
    ),
    (
        "J/ApJ/849/36/table1",
        5,
        ["KIC", "FNum", "Per", "r_Per", "Amp", "Ha", "FLum", "PCat"],
        "rotation_activity",
    ),
    (
        "J/AJ/162/98/table1",
        5,
        ["KIC", "Teff", "logg", "Dist", "W1-W3", "NFlare", "pval"],
        "rotation_activity",
    ),
    # Tier 5: Multiplicity
    (
        "J/MNRAS/506/2269/catalog",
        15,
        ["Source1", "Source2", "theta", "sepAU", "BinType", "R"],
        "multiplicity",
    ),
    (
        "B/wds/wds",
        30,
        ["WDS", "Disc", "Comp", "Nobs", "pa2", "sep2", "mag1", "mag2", "SpType", "Notes"],
        "multiplicity",
    ),
    (
        "J/AJ/153/71/table2",
        10,
        ["KOI", "KIC", "Nc", "Nobs", "corr", "Kpmag"],
        "multiplicity",
    ),
]


def parse_asu_tsv(raw_bytes):
    text = raw_bytes.decode("utf-8", errors="replace")
    if "QUERY_STATUS=ERROR" in text or "STDB_ERR" in text:
        return None, "VIZIER_SERVER_ERROR"
    lines = [l for l in text.splitlines() if not l.startswith("#") and l.strip()]
    if len(lines) < 3:
        return [], None
    header = [h.strip() for h in lines[0].split("\t")]
    # lines[1] is units, lines[2] is dashed separator
    data_lines = lines[3:]
    rows = []
    for dl in data_lines:
        parts = [p.strip() for p in dl.split("\t")]
        if len(parts) < len(header):
            parts += [""] * (len(header) - len(parts))
        rows.append(dict(zip(header, parts)))
    return rows, None


def verify_allowlists(schemas):
    for tname, radius, cols, cat in QUERY_PLAN:
        assert tname in schemas, f"Table {tname} missing from verified schema file!"
        valid = {f["name"] for f in schemas[tname]["fields"]}
        for c in cols:
            assert c in valid, f"Column {c!r} not in verified schema for {tname}!"
            assert not FORBIDDEN_COL_RE.search(c), f"FORBIDDEN column {c!r} in {tname}!"
    print(f"Verified ALL {len(QUERY_PLAN)} VizieR query allowlists against schemas & forbidden-column guard.")


def main():
    with open("bibfb6/parsed/vizier_schemas.json") as f:
        schemas = json.load(f)
    verify_allowlists(schemas)

    client = AuditClient()
    results = {t["kic"]: {} for t in TARGETS}
    nss_hits = []
    errors = []

    total_q = len(QUERY_PLAN) * len(TARGETS)
    idx = 0
    for tname, radius, cols, category in QUERY_PLAN:
        safe_tbl = tname.replace("/", "_")
        out_param = ",".join(cols)
        for t in TARGETS:
            idx += 1
            kic = t["kic"]
            q = urllib.parse.urlencode(
                {
                    "-source": tname,
                    "-c": f"{t['ra']} {t['dec']:+}",
                    "-c.rs": str(radius),
                    "-out": out_param,
                    "-out.add": "_r",
                    "-out.max": "50",
                }
            )
            url = f"{VIZIER_ASU}?{q}"
            rel = f"bibfb6/raw/vizier/{safe_tbl}__KIC{kic}.tsv"
            payload, rec = client.fetch(url, label=f"vizier_{safe_tbl}_KIC{kic}", save_relpath=rel)
            if payload is None:
                errors.append({"table": tname, "kic": kic, "error": rec.get("error"), "status": rec.get("status")})
                continue
            rows, perr = parse_asu_tsv(payload)
            if perr:
                errors.append({"table": tname, "kic": kic, "error": perr})
                continue
            if rows:
                results[kic][tname] = rows
                print(f"[{idx}/{total_q}] HIT {tname} KIC {kic}: {len(rows)} row(s)")
                if tname == "I/355/gaiadr3":
                    for r in rows:
                        if r.get("NSS") and r.get("NSS") not in ("0", ""):
                            nss_hits.append((kic, r.get("Source"), r.get("_r"), r.get("NSS")))

    # Conditional Gaia DR3 NSS follow-up if ANY target or 30" neighbor has NSS > 0
    nss_results = {}
    if nss_hits:
        print(f"Found {len(nss_hits)} Gaia DR3 NSS>0 source(s): {nss_hits}")
        nss_tables = [
            ("I/357/tbooc", ["Source", "NSSmodel", "Per", "e_Per", "ecc", "Signi", "Flags"]),
            ("I/357/tboeb", ["Source", "NSSmodel", "Per", "ecc", "inc", "Tratio"]),
            ("I/357/tbosb1", ["Source", "NSSmodel", "Per", "e_Per", "ecc", "Signi", "Flags"]),
            ("I/357/tbosb2", ["Source", "NSSmodel", "Per", "e_Per", "ecc", "Signi", "Flags"]),
            ("I/357/acc7", ["Source", "NSSmodel", "Plx", "dpmRA", "dpmDE", "Signi", "Flags"]),
            ("I/357/acc9", ["Source", "NSSmodel", "Plx", "dpmRA", "dpmDE", "Signi", "Flags"]),
        ]
        for nt, ncols in nss_tables:
            valid = {f["name"] for f in schemas[nt]["fields"]}
            ncols = [c for c in ncols if c in valid and not FORBIDDEN_COL_RE.search(c)]
            safe_nt = nt.replace("/", "_")
            for kic, src, sep, nss_val in nss_hits:
                q = urllib.parse.urlencode(
                    {"-source": nt, "Source": src, "-out": ",".join(ncols), "-out.max": "10"}
                )
                payload, rec = client.fetch(
                    f"{VIZIER_ASU}?{q}",
                    label=f"vizier_{safe_nt}_SRC{src}",
                    save_relpath=f"bibfb6/raw/vizier/{safe_nt}__SRC{src}.tsv",
                )
                if payload:
                    rows, perr = parse_asu_tsv(payload)
                    if rows:
                        nss_results.setdefault(f"KIC{kic}_SRC{src}", {})[nt] = rows
                        print(f"  NSS HIT {nt} for KIC {kic} / Source {src}: {rows}")

    # Also check GCNS resolved binary table (J/A+A/649/A6/table3) by Gaia DR3/eDR3 SourceID
    gcns_bin = {}
    for t in TARGETS:
        for col in ("SourceID1", "SourceID2"):
            q = urllib.parse.urlencode(
                {
                    "-source": "J/A+A/649/A6/table3",
                    col: t["gaia_dr3"],
                    "-out": "SourceID1,SourceID2,Sep,magDiff,projSep,binary,bound",
                    "-out.max": "10",
                }
            )
            payload, rec = client.fetch(
                f"{VIZIER_ASU}?{q}",
                label=f"vizier_gcns_bin_{col}_KIC{t['kic']}",
                save_relpath=f"bibfb6/raw/vizier/gcns_bin_{col}__KIC{t['kic']}.tsv",
            )
            if payload:
                rows, perr = parse_asu_tsv(payload)
                if rows:
                    gcns_bin.setdefault(t["kic"], []).extend(rows)
                    print(f"  GCNS BINARY HIT KIC {t['kic']}: {rows}")

    out = {
        "results_by_kic": results,
        "nss_hits": nss_hits,
        "nss_results": nss_results,
        "gcns_binaries": gcns_bin,
        "errors": errors,
    }
    os.makedirs("bibfb6/parsed", exist_ok=True)
    with open("bibfb6/parsed/vizier_summary.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE! Saved bibfb6/parsed/vizier_summary.json (errors={len(errors)}, total_bytes={client.total_bytes})")


if __name__ == "__main__":
    main()
