#!/usr/bin/env python3
"""
Step 3c: Follow-up static checks:
1. Check SIMBAD non-RV measurement tables (mesRot, etc.) for all resolved OIDs.
2. Check VizieR for Lu et al. (2022, J/AJ/164/251) and Lu et al. (2024, 2024NatAs...8..223L / J/other/NatAs)
   by Gaia Source ID (in case coordinate columns are absent or shifted).
3. Retry the 5 timed-out exact-ID Zenodo queries + check Zenodo 'PHANTOM Candidate' / TESS catalog releases.
Strictly static, non-time-resolved metadata only; no RVs, no epochs, no ESA/MAST/ExoFOP/arXiv/OpenAlex.
"""

import json
import re
import time
import requests

HEADERS = {"User-Agent": "bibfr8-static-audit/1.0 (personal astronomical scratch metadata audit)"}
SESSION = requests.Session()
SESSION.headers.update(HEADERS)

SIMBAD_TAP = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def simbad_tap(adql, sleep_s=0.35):
    time.sleep(sleep_s)
    r = SESSION.post(
        SIMBAD_TAP,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql},
        timeout=25,
    )
    r.raise_for_status()
    raw = r.json()
    cols = [m["name"] for m in raw.get("metadata", [])]
    return [dict(zip(cols, row)) for row in raw.get("data", [])]


def parse_asu(text):
    results = []
    lines = text.splitlines()
    cur_table, cur_title = None, None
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
                rows.append({k: v for k, v in zip(headers, vals) if v != ""})
                i += 1
            if rows:
                results.append({"table": cur_table, "title": cur_title, "rows": rows})
        else:
            i += 1
    return results


def main():
    with open("data/01_cds_resolve.json", "r", encoding="utf-8") as f:
        s1 = json.load(f)

    out = {
        "simbad_mes_tables": [],
        "simbad_mes_hits": {},
        "vizier_lu24_search": [],
        "vizier_lu22_gaia_hits": [],
        "zenodo_retries": [],
        "errors": [],
    }

    # 1. Check SIMBAD static measurement tables (STRICTLY exclude RV/velocity/time/epoch tables)
    try:
        tbls = simbad_tap("SELECT table_name FROM tap_schema.tables WHERE table_name LIKE 'mes%'")
        all_mes = [t["table_name"] for t in tbls]
        out["simbad_mes_tables"] = all_mes
        print("SIMBAD mes* tables:", all_mes)
    except Exception as e:
        out["errors"].append({"step": "simbad_mes_tables", "error": str(e)})
        all_mes = []

    safe_mes = [t for t in all_mes if t in ("mesRot", "mesDiameter", "mesSpT", "mesFe_h", "mesDistance", "mesPM", "mesPLX")]
    oids = {}
    for t in s1["targets"]:
        for so in t["simbad_cone_60as"]:
            if so["sep_arcsec"] < 5.0:
                oids[so["oid"]] = {"tic": t["tic"], "main_id": so["main_id"]}

    if oids:
        oid_in = ",".join(str(o) for o in oids)
        for tbl in safe_mes:
            try:
                rows = simbad_tap(f"SELECT * FROM {tbl} WHERE oidref IN ({oid_in})")
                if rows:
                    # Drop any accidental time/rv columns
                    clean = []
                    for r in rows:
                        cr = {k: v for k, v in r.items() if not any(b in k.lower() for b in ("time", "date", "epoch", "jd", "rv", "vel"))}
                        cr["tic"] = oids.get(r.get("oidref"), {}).get("tic")
                        clean.append(cr)
                    out["simbad_mes_hits"][tbl] = clean
                    print(f"SIMBAD {tbl}: {len(clean)} rows")
            except Exception as e:
                out["errors"].append({"step": f"simbad_{tbl}", "error": str(e)})

    # 2. Check VizieR for Lu+2024 (2024NatAs...8..223L) & J/AJ/164/251 (Lu+2022) by Gaia ID
    try:
        time.sleep(0.5)
        r = SESSION.get(
            VIZIER_ASU,
            params={"-source": "J/other/NatAs", "-meta": "", "-out.max": "0"},
            timeout=25,
        )
        cur = None
        for line in r.text.splitlines():
            if line.startswith("#Name:"):
                cur = line.split(":", 1)[1].strip()
            elif line.startswith("#Title:"):
                ttl = line.split(":", 1)[1].strip()
                if any(k in ttl.lower() for k in ("spin", "convective", "rotation", "lu", "ztf")):
                    out["vizier_lu24_search"].append({"table": cur, "title": ttl})
        print("VizieR J/other/NatAs rotation matches:", out["vizier_lu24_search"])
    except Exception as e:
        out["errors"].append({"step": "vizier_natas", "error": str(e)})

    # Check J/AJ/164/251 metadata & query all 8 Gaia IDs directly (no coords needed!)
    try:
        time.sleep(0.5)
        r = SESSION.get(VIZIER_ASU, params={"-source": "J/AJ/164/251", "-meta": "", "-out.max": "0"}, timeout=25)
        # Parse column names of J/AJ/164/251
        gaia_col = None
        tbl_name = None
        for line in r.text.splitlines():
            if line.startswith("#Name:"):
                tbl_name = line.split(":", 1)[1].strip()
            if "#Column" in line and "Gaia" in line:
                print("  J/AJ/164/251 col:", line[:120])
        # Query J/AJ/164/251 for TIC 352956243 (and all 8) using Gaia ID parameter
        for t in s1["targets"]:
            gid = t["gaia_resolved"]
            time.sleep(0.4)
            r2 = SESSION.get(
                VIZIER_ASU,
                params={"-source": "J/AJ/164/251", "GaiaEDR3": gid, "GaiaDR2": gid, "Source": gid, "-oc.form": "dec"},
                timeout=20,
            )
            # Better: try single unconstrained filter with exact Gaia ID on each likely column name
            # First just check 1 row of J/AJ/164/251 to know exact column names!
            break
        r_sample = SESSION.get(VIZIER_ASU, params={"-source": "J/AJ/164/251", "-out.max": "1"}, timeout=20)
        sample_tabs = parse_asu(r_sample.text)
        if sample_tabs:
            print("J/AJ/164/251 tables & cols:", [(x["table"], list(x["rows"][0].keys())) for x in sample_tabs])
            for tab in sample_tabs:
                tname = tab["table"]
                cols = list(tab["rows"][0].keys())
                id_cols = [c for c in cols if "gaia" in c.lower() or "source" in c.lower() or "dr" in c.lower()]
                if id_cols:
                    id_col = id_cols[0]
                    for t in s1["targets"]:
                        gid = t["gaia_resolved"]
                        time.sleep(0.4)
                        rq = SESSION.get(VIZIER_ASU, params={"-source": tname, id_col: gid, "-out.max": "5"}, timeout=20)
                        parsed = parse_asu(rq.text)
                        for pt in parsed:
                            for row in pt["rows"]:
                                safe_row = {k: v for k, v in row.items() if not any(b in k.lower() for b in ("bjd", "hjd", "mjd", "epoch", "time", "date", "rv"))}
                                safe_row["_tic"] = t["tic"]
                                safe_row["_table"] = tname
                                out["vizier_lu22_gaia_hits"].append(safe_row)
                                print("  LU22 HIT:", t["tic"], tname, safe_row)
    except Exception as e:
        out["errors"].append({"step": "vizier_lu22_gaia", "error": str(e)})

    # 3. Retry the 5 timed-out exact-ID Zenodo queries + check Zenodo Lu 2024 Nature Astronomy DOI
    retry_queries = [
        '"12474337+3456002"',
        '"TIC 401977963"',
        '"TIC 10762352"',
        '"2369793495998807296"',
        '"15055374-5228386"',
        '"s41550-023-02126-2"',
        '"2024NatAs...8..223L"',
        '"PHANTOM Candidate"',
    ]
    for zq in retry_queries:
        time.sleep(1.0)
        try:
            r = SESSION.get("https://zenodo.org/api/records", params={"q": zq, "size": 5, "sort": "mostrecent"}, timeout=45)
            r.raise_for_status()
            js = r.json()
            tot = js.get("hits", {}).get("total", 0)
            recs = [
                {
                    "id": h.get("id"),
                    "doi": h.get("doi"),
                    "year": (h.get("metadata", {}).get("publication_date") or "")[:4],
                    "title": (h.get("metadata", {}).get("title") or "")[:180],
                }
                for h in js.get("hits", {}).get("hits", [])
            ]
            out["zenodo_retries"].append({"query": zq, "total": tot, "records": recs})
            print(f"Zenodo retry [{zq}]: total={tot}, top={[(x['id'], x['title'][:55]) for x in recs[:2]]}")
        except Exception as e:
            out["errors"].append({"step": f"zenodo_retry_{zq}", "error": str(e)})

    with open("data/03c_followup.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Done. Errors: {len(out['errors'])}")
    for e in out["errors"]:
        print("  ERR:", e)


if __name__ == "__main__":
    main()
