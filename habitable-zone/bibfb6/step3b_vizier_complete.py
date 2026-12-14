#!/usr/bin/env python3
"""Step 3b: Complete schema-verified, allowlisted CfA VizieR queries, reusing clean files and retrying STDB_ERR (never 429)."""
import json
import os
import re
import time
import urllib.parse
from audit_client import AuditClient, TARGETS

VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"

FORBIDDEN_COL_RE = re.compile(
    r"(^|_)(epoch|bjd0?|hjd0?|mjd|t0|time\d*|timeref|tperi|ttv\w*|rv\w*|vrad|velmean|dvel|k1|k2|lc|ts|spec|img|fits|file)$",
    re.IGNORECASE,
)

# Focused 25 highest-impact static tables
QUERY_PLAN = [
    ("I/355/gaiadr3", 30, [
        "Source", "RA_ICRS", "DE_ICRS", "Plx", "e_Plx", "PM", "pmRA", "e_pmRA",
        "pmDE", "e_pmDE", "RUWE", "epsi", "sepsi", "IPDfmp", "IPDfow", "Dup",
        "NSS", "VarFlag", "Gmag", "BPmag", "RPmag", "BP-RP", "E(BP/RP)",
        "Teff", "logg", "[Fe/H]", "Dist", "AG",
    ]),
    ("V/133/kic", 10, ["KIC", "RAJ2000", "DEJ2000", "kepmag", "Teff", "logg", "[Fe/H]", "R*", "gmag", "rmag", "Jmag", "Hmag", "Kmag", "sg", "v", "cq", "pq", "aq"]),
    ("IV/39/tic82", 10, ["TIC", "KIC", "GAIA", "2MASS", "Tmag", "Gmag", "Teff", "logg", "[M/H]", "Rad", "Mass", "Lum", "LClass", "Dist", "Ncont", "Rcont", "Disp", "m_TIC", "WDFl"]),
    ("J/AJ/159/280/table1", 5, ["KIC", "gmag", "Ksmag", "plx", "e_plx", "[Fe/H]", "RUWE", "Ncomp", "KsCorr", "State"]),
    ("J/AJ/159/280/table2", 5, ["KIC", "Mass", "E_Mass", "e_Mass", "Teff", "E_Teff", "e_Teff", "logg", "E_logg", "e_logg", "[Fe/H]", "Rad", "E_Rad", "e_Rad", "rho", "Lum", "Age", "f_Age", "Dist", "Avmag", "GOF"]),
    ("J/ApJ/952/131/table1", 5, ["KIC", "Teff", "logg", "Mstar", "Rstar", "Age", "RUWE", "flSp", "flKOI", "flBin", "flag"]),
    ("J/MNRAS/457/2877/table1", 5, ["KIC", "Pdwarf", "Teff", "e_Teff", "[Fe/H]", "R*", "e_R*", "M*", "e_M*", "Dist"]),
    # Prior transit / EB / KOI / TCE / single-dip / variable catalogs (30" cone)
    ("J/AJ/151/68/catalog", 30, ["KIC", "HB", "DV", "Per", "e_Per", "Morph", "Kpmag", "Teff"]),
    ("J/AJ/151/68/table9", 30, ["KIC", "Depth", "W"]),
    ("J/ApJS/235/38/kic", 30, ["KIC", "PapVII", "M17", "Ninv", "Nscr", "HZ", "FP", "Nttv"]),
    ("J/ApJS/235/38/table7", 30, ["KOI", "f_KOI", "KIC", "Kepler", "Per", "Rp", "Tstar", "Rstar", "MES", "Score"]),
    ("J/ApJS/224/12/tce", 30, ["KIC", "FP", "P", "Period", "Dur", "MES", "KOI", "Disp", "NFlag", "SFlag", "CFlag", "EFlag", "Note"]),
    ("J/ApJS/217/31/KOIs", 30, ["KOI", "KIC", "TCE", "FP", "V-Shape", "Flag", "Per", "e_Per", "Depth", "Rad"]),
    ("J/ApJS/258/16/tess-ebs", 30, ["TIC", "m_TIC", "Tmag", "Per", "e_Per", "Morph"]),
    ("J/ApJS/254/39/table2", 30, ["TIC", "TOI", "Name", "Tdisp", "Edisp", "Tmag", "Per", "e_Per", "Tdur", "Tdepth", "Comment"]),
    ("B/vsx/vsx", 30, ["OID", "Name", "Type", "max", "min", "Period", "Sp"]),
    ("I/358/vclassre", 30, ["Source", "Classifier", "Class", "ClassSc"]),
    ("I/358/veb", 30, ["Source", "Rank", "Freq", "e_Freq", "DepthGauss1", "DepthGauss2"]),
    ("J/ApJS/249/18/table2", 30, ["ID", "Per", "gmag", "rmag", "gAmp", "rAmp", "Type"]),
    ("II/366/catv2021", 30, ["ASASSN-V", "OName", "Vmag", "Amp", "Per", "Type", "Prob"]),
    # Rotation & flare activity
    ("J/ApJS/211/24/table1", 5, ["KIC", "Teff", "Mass", "Prot", "e_Prot", "n_Prot", "Rper", "LPH", "w"]),
    ("J/ApJS/244/21/table3", 5, ["KIC", "Kpmag", "Teff", "logg", "Mass", "Prot", "E_Prot", "Sph", "E_Sph", "Fl1", "DMK", "Fl2", "Fl3", "Fl4", "Fl5"]),
    ("J/ApJS/244/21/table5", 5, ["KIC", "Prot1", "E_Prot1", "Prot2", "E_Prot2", "Prot3", "E_Prot3", "Fl1", "Fl2", "Fl3", "Fl4", "Fl5"]),
    ("J/A+A/678/A24/tablec1", 5, ["KIC", "ProtACF", "LPH", "ProtGPS", "hIP", "SNR", "ProtFin", "Method", "ProtMcQ14", "ProtS21"]),
    ("J/ApJ/849/36/table1", 5, ["KIC", "FNum", "Per", "r_Per", "Amp", "Ha", "FLum", "PCat"]),
    ("J/AJ/162/98/table1", 5, ["KIC", "Teff", "logg", "Dist", "W1-W3", "NFlare", "pval"]),
    # Multiplicity
    ("J/MNRAS/506/2269/catalog", 15, ["Source1", "Source2", "theta", "sepAU", "BinType", "R"]),
    ("B/wds/wds", 30, ["WDS", "Disc", "Comp", "Nobs", "pa2", "sep2", "mag1", "mag2", "SpType", "Notes"]),
]


def parse_asu_tsv(raw_bytes):
    text = raw_bytes.decode("utf-8", errors="replace")
    if "QUERY_STATUS=ERROR" in text or "STDB_ERR" in text:
        return None, "STDB_ERR"
    lines = [l for l in text.splitlines() if not l.startswith("#") and l.strip()]
    if len(lines) < 3:
        return [], None
    header = [h.strip() for h in lines[0].split("\t")]
    rows = []
    for dl in lines[3:]:
        parts = [p.strip() for p in dl.split("\t")]
        if len(parts) < len(header):
            parts += [""] * (len(header) - len(parts))
        rows.append(dict(zip(header, parts)))
    return rows, None


def fetch_with_stdb_retry(client, url, label, relpath, max_stdb_attempts=5):
    for attempt in range(1, max_stdb_attempts + 1):
        payload, rec = client.fetch(
            url,
            label=f"{label}_a{attempt}" if attempt > 1 else label,
            save_relpath=relpath,
            timeout=25,
        )
        if rec.get("status") == 429 or rec.get("status") == "SKIPPED_PRIOR_429":
            return None, "HTTP_429"
        if payload is None:
            # network error/timeout; wait briefly if attempts remain
            if attempt < max_stdb_attempts:
                time.sleep(1.5)
                continue
            return None, rec.get("error") or "NET_ERR"
        rows, perr = parse_asu_tsv(payload)
        if perr == "STDB_ERR":
            # CfA backend Postgres node glitch (HTTP 200); retry with >=1.5s delay
            if attempt < max_stdb_attempts:
                time.sleep(1.5)
                continue
            return None, "STDB_ERR_EXHAUSTED"
        return rows, None
    return None, "STDB_ERR_EXHAUSTED"


def main():
    with open("bibfb6/parsed/vizier_schemas.json") as f:
        schemas = json.load(f)

    for tname, radius, cols in QUERY_PLAN:
        assert tname in schemas, f"Missing schema: {tname}"
        valid = {f["name"] for f in schemas[tname]["fields"]}
        for c in cols:
            assert c in valid, f"Bad col {c} in {tname}"
            assert not FORBIDDEN_COL_RE.search(c), f"Forbidden col {c} in {tname}"
    print(f"Verified all {len(QUERY_PLAN)} allowlists against schemas & forbidden guard.")

    client = AuditClient()
    results = {t["kic"]: {} for t in TARGETS}
    coverage = {}
    nss_hits = []
    errors = []

    for tname, radius, cols in QUERY_PLAN:
        safe_tbl = tname.replace("/", "_")
        out_param = ",".join(cols)
        for t in TARGETS:
            kic = t["kic"]
            rel = f"bibfb6/raw/vizier/{safe_tbl}__KIC{kic}.tsv"
            rows = None
            err = None
            reused = False
            if os.path.exists(rel):
                with open(rel, "rb") as f:
                    r_cached, e_cached = parse_asu_tsv(f.read())
                if e_cached is None:
                    rows = r_cached
                    reused = True

            if not reused:
                q = urllib.parse.urlencode({
                    "-source": tname,
                    "-c": f"{t['ra']} {t['dec']:+}",
                    "-c.rs": str(radius),
                    "-out": out_param,
                    "-out.add": "_r",
                    "-out.max": "50",
                })
                rows, err = fetch_with_stdb_retry(
                    client, f"{VIZIER_ASU}?{q}", f"vizier_{safe_tbl}_KIC{kic}", rel
                )

            key = f"{tname}|KIC{kic}"
            if err:
                coverage[key] = f"ERR:{err}"
                errors.append({"table": tname, "kic": kic, "error": err})
                print(f"[ERR] {tname} KIC {kic}: {err}")
            else:
                coverage[key] = f"OK:{len(rows)}{'(cached)' if reused else ''}"
                if rows:
                    results[kic][tname] = rows
                    print(f"[HIT{'*' if reused else ''}] {tname} KIC {kic}: {len(rows)} row(s)")
                    if tname == "I/355/gaiadr3":
                        for r in rows:
                            if r.get("NSS") and r.get("NSS") not in ("0", ""):
                                nss_hits.append((kic, r.get("Source"), r.get("_r"), r.get("NSS")))

    # Conditional Gaia DR3 NSS follow-up if ANY source has NSS > 0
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
                q = urllib.parse.urlencode({"-source": nt, "Source": src, "-out": ",".join(ncols), "-out.max": "10"})
                rel = f"bibfb6/raw/vizier/{safe_nt}__SRC{src}.tsv"
                rows, err = fetch_with_stdb_retry(client, f"{VIZIER_ASU}?{q}", f"vizier_{safe_nt}_SRC{src}", rel)
                if rows:
                    nss_results.setdefault(f"KIC{kic}_SRC{src}", {})[nt] = rows
                    print(f"  [NSS HIT] {nt} KIC {kic} / SRC {src}: {rows}")

    out = {
        "results_by_kic": results,
        "coverage": coverage,
        "nss_hits": nss_hits,
        "nss_results": nss_results,
        "errors": errors,
    }
    os.makedirs("bibfb6/parsed", exist_ok=True)
    with open("bibfb6/parsed/vizier_summary.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nCOMPLETE! errors={len(errors)}/{len(QUERY_PLAN)*len(TARGETS)}, total_bytes={client.total_bytes}")


if __name__ == "__main__":
    main()
