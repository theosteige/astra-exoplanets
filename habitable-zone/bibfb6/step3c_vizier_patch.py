#!/usr/bin/env python3
"""Step 3c: Patch the 4 STDB_ERR gaps + exact-KIC lookups for Berger2020 table2, McQuillan2014, Santos2019, Gaia vrmod."""
import json
import urllib.parse
from audit_client import AuditClient, TARGETS
from step3b_vizier_complete import VIZIER_ASU, FORBIDDEN_COL_RE, fetch_with_stdb_retry

TARGET_BY_KIC = {t["kic"]: t for t in TARGETS}


def main():
    with open("bibfb6/parsed/vizier_schemas.json") as f:
        schemas = json.load(f)
    with open("bibfb6/parsed/vizier_summary.json") as f:
        summary = json.load(f)

    client = AuditClient()

    # Check I/358/vrmod schema dynamically to pick safe non-epoch fields
    vrmod_cols = []
    if "I/358/vrmod" in schemas:
        for fld in schemas["I/358/vrmod"]["fields"]:
            n = fld["name"]
            if n in ("Source", "Prot", "e_Prot", "MaxAI", "Nseg", "Flags") and not FORBIDDEN_COL_RE.search(n):
                vrmod_cols.append(n)
        if not vrmod_cols:
            vrmod_cols = [
                fld["name"] for fld in schemas["I/358/vrmod"]["fields"]
                if fld["name"] in ("Source", "Period", "Per", "Prot", "Amp", "Nobs")
                and not FORBIDDEN_COL_RE.search(fld["name"])
            ]

    patch_jobs = [
        # 4 STDB_ERR gaps (cone queries)
        ("cone", "I/355/gaiadr3", "9991488", 30, [
            "Source", "RA_ICRS", "DE_ICRS", "Plx", "e_Plx", "PM", "pmRA", "e_pmRA",
            "pmDE", "e_pmDE", "RUWE", "epsi", "sepsi", "IPDfmp", "IPDfow", "Dup",
            "NSS", "VarFlag", "Gmag", "BPmag", "RPmag", "BP-RP", "E(BP/RP)",
            "Teff", "logg", "[Fe/H]", "Dist", "AG",
        ]),
        ("cone", "J/AJ/151/68/catalog", "5442725", 30, ["KIC", "HB", "DV", "Per", "e_Per", "Morph", "Kpmag", "Teff"]),
        ("cone", "II/366/catv2021", "9991488", 30, ["ASASSN-V", "OName", "Vmag", "Amp", "Per", "Type", "Prob"]),
        # Exact KIC lookups for tables where cone missed or STDB_ERR happened
        ("kic", "J/ApJS/244/21/table3", "10426116", None, ["KIC", "Kpmag", "Teff", "logg", "Mass", "Prot", "E_Prot", "Sph", "E_Sph", "Fl1", "DMK", "Fl2", "Fl3", "Fl4", "Fl5"]),
        ("kic", "J/ApJS/244/21/table3", "7298281", None, ["KIC", "Kpmag", "Teff", "logg", "Mass", "Prot", "E_Prot", "Sph", "E_Sph", "Fl1", "DMK", "Fl2", "Fl3", "Fl4", "Fl5"]),
        ("kic", "J/ApJS/211/24/table1", "9991488", None, ["KIC", "Teff", "Mass", "Prot", "e_Prot", "n_Prot", "Rper", "LPH", "w"]),
        ("kic", "J/ApJS/211/24/table1", "7298281", None, ["KIC", "Teff", "Mass", "Prot", "e_Prot", "n_Prot", "Rper", "LPH", "w"]),
        ("kic", "J/ApJS/211/24/table1", "11013072", None, ["KIC", "Teff", "Mass", "Prot", "e_Prot", "n_Prot", "Rper", "LPH", "w"]),
        ("kic", "J/A+A/678/A24/tablec1", "7298281", None, ["KIC", "ProtACF", "LPH", "ProtGPS", "hIP", "SNR", "ProtFin", "Method", "ProtMcQ14", "ProtS21"]),
        ("kic", "J/A+A/678/A24/tablec1", "11013072", None, ["KIC", "ProtACF", "LPH", "ProtGPS", "hIP", "SNR", "ProtFin", "Method", "ProtMcQ14", "ProtS21"]),
        # Berger+2020 table2 by KIC (no coords in table2!)
        ("kic", "J/AJ/159/280/table2", "9991488", None, ["KIC", "Mass", "E_Mass", "e_Mass", "Teff", "E_Teff", "e_Teff", "logg", "E_logg", "e_logg", "[Fe/H]", "Rad", "E_Rad", "e_Rad", "rho", "Lum", "Age", "f_Age", "Dist", "Avmag", "GOF"]),
        ("kic", "J/AJ/159/280/table2", "5442725", None, ["KIC", "Mass", "E_Mass", "e_Mass", "Teff", "E_Teff", "e_Teff", "logg", "E_logg", "e_logg", "[Fe/H]", "Rad", "E_Rad", "e_Rad", "rho", "Lum", "Age", "f_Age", "Dist", "Avmag", "GOF"]),
        ("kic", "J/AJ/159/280/table2", "5002836", None, ["KIC", "Mass", "E_Mass", "e_Mass", "Teff", "E_Teff", "e_Teff", "logg", "E_logg", "e_logg", "[Fe/H]", "Rad", "E_Rad", "e_Rad", "rho", "Lum", "Age", "f_Age", "Dist", "Avmag", "GOF"]),
        ("kic", "J/AJ/159/280/table2", "7298281", None, ["KIC", "Mass", "E_Mass", "e_Mass", "Teff", "E_Teff", "e_Teff", "logg", "E_logg", "e_logg", "[Fe/H]", "Rad", "E_Rad", "e_Rad", "rho", "Lum", "Age", "f_Age", "Dist", "Avmag", "GOF"]),
        ("kic", "J/AJ/159/280/table2", "10426116", None, ["KIC", "Mass", "E_Mass", "e_Mass", "Teff", "E_Teff", "e_Teff", "logg", "E_logg", "e_logg", "[Fe/H]", "Rad", "E_Rad", "e_Rad", "rho", "Lum", "Age", "f_Age", "Dist", "Avmag", "GOF"]),
        ("kic", "J/AJ/159/280/table2", "11013072", None, ["KIC", "Mass", "E_Mass", "e_Mass", "Teff", "E_Teff", "e_Teff", "logg", "E_logg", "e_logg", "[Fe/H]", "Rad", "E_Rad", "e_Rad", "rho", "Lum", "Age", "f_Age", "Dist", "Avmag", "GOF"]),
        # Gaidos+2016 table1 by KIC for the other 4
        ("kic", "J/MNRAS/457/2877/table1", "9991488", None, ["KIC", "Pdwarf", "Teff", "e_Teff", "[Fe/H]", "R*", "e_R*", "M*", "e_M*", "Dist"]),
        ("kic", "J/MNRAS/457/2877/table1", "10426116", None, ["KIC", "Pdwarf", "Teff", "e_Teff", "[Fe/H]", "R*", "e_R*", "M*", "e_M*", "Dist"]),
    ]

    for mode, tname, kic, radius, cols in patch_jobs:
        valid = {f["name"] for f in schemas[tname]["fields"]}
        for c in cols:
            assert c in valid and not FORBIDDEN_COL_RE.search(c), f"Bad col {c} in {tname}"
        t = TARGET_BY_KIC[kic]
        safe_tbl = tname.replace("/", "_")
        params = {"-source": tname, "-out": ",".join(cols), "-out.max": "50"}
        if mode == "cone":
            params["-c"] = f"{t['ra']} {t['dec']:+}"
            params["-c.rs"] = str(radius)
            params["-out.add"] = "_r"
        else:
            params["KIC"] = kic
        rel = f"bibfb6/raw/vizier/{safe_tbl}__KIC{kic}.tsv"
        rows, err = fetch_with_stdb_retry(
            client, f"{VIZIER_ASU}?{urllib.parse.urlencode(params)}", f"vizier_patch_{safe_tbl}_KIC{kic}", rel, max_stdb_attempts=8
        )
        if err:
            print(f"[PATCH ERR] {tname} KIC {kic}: {err}")
        else:
            summary["coverage"][f"{tname}|KIC{kic}"] = f"OK:{len(rows)}(patched)"
            if rows:
                summary["results_by_kic"].setdefault(kic, {})[tname] = rows
                print(f"[PATCH HIT] {tname} KIC {kic}: {len(rows)} row(s)")
                if tname == "I/355/gaiadr3":
                    for r in rows:
                        if r.get("NSS") and r.get("NSS") not in ("0", ""):
                            summary["nss_hits"].append((kic, r.get("Source"), r.get("_r"), r.get("NSS")))
            else:
                print(f"[PATCH OK-0] {tname} KIC {kic}: 0 rows")

    # Also check Gaia DR3 vrmod for KIC 5442725 (VarFlag=VARIABLE, SOLAR_LIKE)
    if vrmod_cols:
        q = urllib.parse.urlencode({
            "-source": "I/358/vrmod",
            "Source": TARGET_BY_KIC["5442725"]["gaia_dr3"],
            "-out": ",".join(vrmod_cols),
            "-out.max": "5",
        })
        rows, err = fetch_with_stdb_retry(
            client, f"{VIZIER_ASU}?{q}", "vizier_patch_vrmod_KIC5442725", "bibfb6/raw/vizier/I_358_vrmod__KIC5442725.tsv", max_stdb_attempts=6
        )
        if rows:
            summary["results_by_kic"]["5442725"]["I/358/vrmod"] = rows
            print(f"[PATCH HIT] I/358/vrmod KIC 5442725: {rows}")

    # Update remaining errors list
    summary["errors"] = [
        {"key": k, "status": v} for k, v in summary["coverage"].items() if v.startswith("ERR:")
    ]
    with open("bibfb6/parsed/vizier_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(f"PATCH DONE! Remaining errors: {len(summary['errors'])}, total_bytes={client.total_bytes}")


if __name__ == "__main__":
    main()
