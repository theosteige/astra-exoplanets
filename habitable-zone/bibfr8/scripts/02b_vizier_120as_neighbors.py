#!/usr/bin/env python3
"""
Step 2b: 120-arcsec (~6 TESS pixels) neighbor EB/variable/TOI trap scan and
verified rotation/planet/multiplicity catalog check on CfA VizieR.
Strictly static, non-time-resolved metadata only; all timing/epoch/date/sector/RV columns redacted.
"""

import json
import re
import time
import requests

HEADERS = {"User-Agent": "bibfr8-static-audit/1.0 (personal astronomical scratch metadata audit)"}
VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
SESSION = requests.Session()
SESSION.headers.update(HEADERS)

VERIFIED_120AS_CATS = [
    "B/vsx/vsx",
    "J/ApJS/258/16/tess-ebs",
    "I/358/veb",
    "I/358/vrm",
    "I/358/vclassre",
    "J/ApJS/254/39",
    "II/366/catv2021",
    "J/AJ/156/241/table4",
    "J/ApJS/249/18/table2",
    "J/ApJS/268/4",
]

VERIFIED_PRIMARY_CATS = [
    "J/AJ/164/251",
    "J/AJ/160/90",
    "J/ApJS/272/30",
    "J/AJ/166/11",
    "J/ApJS/259/33",
    "J/A+A/650/A188",
    "J/AJ/167/233",
    "J/AJ/165/265",
    "J/ApJS/235/6",
    "J/ApJ/935/104",
    "J/ApJ/821/93",
    "J/AJ/156/217",
    "J/ApJ/905/107",
    "J/MNRAS/506/2269/catalog",
    "B/wds/wds",
    "J/ApJS/247/66",
    "J/MNRAS/498/1726",
]

FORBIDDEN_COL_RE = re.compile(
    r"(^|_)(t0|ep|epoch|bjd|hjd|mjd|jd|time|date|obs\d*|sector|sectors|dur|t14|t23|"
    r"rv|vrad|v_rad|gamma|k1|k2|nobs|ntrans|tstart|tstop|tmin|tmax|tc|"
    r"tprim|tsec|phase|phi|lc|spec|cadence|window|coverage)(_|$|\d)",
    re.IGNORECASE,
)


def is_safe_col(col):
    c = col.strip()
    if not c:
        return False
    cl = c.lower()
    if FORBIDDEN_COL_RE.search(cl):
        return False
    for bad in (
        "bjd", "hjd", "mjd", "epoch", "tzero", "t_0", "vrad", "rv_", "_rv",
        "radial", "obs1", "obs2", "sector", "tmid", "tref", "tper",
        "time", "dur", "nobs", "ntrans", "tstart", "tstop", "tmin", "tmax",
        "date", "cadence", "window", "coverage", "phase",
    ):
        if bad in cl:
            return False
    return True


def parse_asu_multi(text):
    results = []
    lines = text.splitlines()
    cur_table = None
    cur_title = None
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith("#Name:"):
            cur_table = line.split(":", 1)[1].strip()
            i += 1
            continue
        if line.startswith("#Title:"):
            cur_title = line.split(":", 1)[1].strip()
            i += 1
            continue
        if not line or line.startswith("#"):
            i += 1
            continue
        if i + 2 < len(lines) and lines[i + 2].strip() and set(lines[i + 2].replace("\t", "").strip()) <= {"-"}:
            headers = [h.strip() for h in line.split("\t")]
            i += 3
            rows = []
            while i < len(lines) and lines[i].strip() and not lines[i].startswith("#"):
                vals = [v.strip() for v in lines[i].split("\t")]
                raw_row = dict(zip(headers, vals))
                safe_row = {}
                redacted = []
                for k, v in raw_row.items():
                    if is_safe_col(k):
                        if v != "":
                            safe_row[k] = v
                    else:
                        if v != "":
                            redacted.append(k)
                if redacted:
                    safe_row["_redacted_cols"] = redacted
                rows.append(safe_row)
                i += 1
            if rows:
                results.append({"table": cur_table, "title": cur_title, "rows": rows})
        else:
            i += 1
    return results


def query_vizier(cats, c_str, radius, max_rows=30, sleep_s=0.45):
    time.sleep(sleep_s)
    r = SESSION.get(
        VIZIER_ASU,
        params={
            "-source": ",".join(cats),
            "-c": c_str,
            "-c.rs": str(radius),
            "-out.max": str(max_rows),
            "-out.add": "_r",
            "-sort": "_r",
        },
        timeout=40,
    )
    r.raise_for_status()
    return parse_asu_multi(r.text)


def main():
    with open("data/01_cds_resolve.json", "r", encoding="utf-8") as f:
        s1 = json.load(f)

    out = {"targets": [], "errors": []}
    for t in s1["targets"]:
        tic = t["tic"]
        tm = t["twomass"]
        m = re.match(r"^(\d{2})(\d{2})(\d{2})(\d{2})([+-])(\d{2})(\d{2})(\d{2})(\d)$", tm)
        rh, rm, rs, rcs, sign, dd, dm, ds, dds = m.groups()
        c_str = f"{rh} {rm} {rs}.{rcs} {sign}{dd} {dm} {ds}.{dds}"

        rec = {"tic": tic, "gaia_resolved": t["gaia_resolved"], "p_prov": t["p_prov"]}
        try:
            rec["hits_120as"] = query_vizier(VERIFIED_120AS_CATS, c_str, 120, max_rows=25)
        except Exception as e:
            rec["hits_120as"] = []
            out["errors"].append({"step": f"120as_{tic}", "error": str(e)})

        try:
            rec["hits_primary_15as"] = query_vizier(VERIFIED_PRIMARY_CATS, c_str, 15, max_rows=10)
        except Exception as e:
            rec["hits_primary_15as"] = []
            out["errors"].append({"step": f"prim15_{tic}", "error": str(e)})

        out["targets"].append(rec)
        print(f"TIC {tic} (P={t['p_prov']} d): 120as_tables={[x['table']+'('+str(len(x['rows']))+')' for x in rec['hits_120as']]} | "
              f"prim15_tables={[x['table']+'('+str(len(x['rows']))+')' for x in rec['hits_primary_15as']]}")

    with open("data/02b_vizier_120as.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Done. Errors: {len(out['errors'])}")


if __name__ == "__main__":
    main()
