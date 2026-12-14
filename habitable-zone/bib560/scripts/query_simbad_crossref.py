import json
import os
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

RAW_DIR = "./bib560/raw"
PROV_PATH = "./bib560/provenance_simbad_crossref.json"
USER_AGENT = "bib560-metadata-audit/1.0 (mailto:research-metadata-check@example.org)"

provenance = []
last_req_time = {}


def fetch(service, url, params=None, method="GET", headers=None, note="", allowlist=None):
    now = time.time()
    prev = last_req_time.get(service, 0.0)
    wait = 1.15 - (now - prev)
    if wait > 0:
        time.sleep(wait)
    full_url = url
    data = None
    if params:
        encoded = urllib.parse.urlencode(params)
        if method == "GET":
            full_url = f"{url}?{encoded}"
        else:
            data = encoded.encode("utf-8")
    req_headers = {"User-Agent": USER_AGENT}
    if headers:
        req_headers.update(headers)
    req = urllib.request.Request(full_url, data=data, headers=req_headers, method=method)
    ts = datetime.now(timezone.utc).isoformat()
    rec = {
        "timestamp_utc": ts,
        "service": service,
        "url": url,
        "params": params or {},
        "note": note,
        "allowlisted_columns": allowlist,
        "status": None,
        "bytes": 0,
        "error": None,
    }
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            raw = resp.read()
            rec["status"] = resp.status
            rec["bytes"] = len(raw)
            last_req_time[service] = time.time()
            provenance.append(rec)
            return raw.decode("utf-8", errors="replace"), None
    except Exception as e:
        last_req_time[service] = time.time()
        rec["error"] = str(e)
        provenance.append(rec)
        return None, str(e)


def simbad_tap(adql, note="", allowlist=None):
    url = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
    params = {
        "request": "doQuery",
        "lang": "adql",
        "format": "json",
        "query": adql,
    }
    txt, err = fetch("simbad_cfa", url, params=params, method="POST", note=note, allowlist=allowlist)
    if err:
        return None, err
    try:
        return json.loads(txt), None
    except Exception as e:
        return None, f"JSON parse error: {e}; snippet={txt[:200]}"


def main():
    results = {"simbad": {}, "crossref": {}}

    # 1. SIMBAD TAP schema check on basic, ident, otypes, ref
    schema_q = (
        "SELECT table_name, column_name, datatype, description "
        "FROM TAP_SCHEMA.columns "
        "WHERE table_name IN ('basic', 'ident', 'otypes', 'ref', 'has_ref') "
        "ORDER BY table_name, column_name"
    )
    sch, err = simbad_tap(schema_q, note="SIMBAD TAP schema check before data queries")
    results["simbad"]["schema_ok"] = err is None
    if err:
        results["simbad"]["schema_error"] = err
    else:
        with open(os.path.join(RAW_DIR, "simbad_schema.json"), "w") as f:
            json.dump(sch, f, indent=2)

    # 2. Query static basic info for KIC 8845205 (KOI-463 / Kepler-560) and neighbor KIC 8845251
    # Explicit static-only allowlist (NO RV columns, NO epoch/measurement tables)
    basic_cols = [
        "b.oid", "b.main_id", "b.otype", "b.otype_txt",
        "b.ra", "b.dec", "b.plx_value", "b.plx_err",
        "b.pmra", "b.pmdec", "b.sp_type", "b.sp_bibcode", "b.nbref"
    ]
    targets = {
        "KIC_8845205": ["KIC 8845205", "KOI-463", "Kepler-560", "2MASS J20004946+4501053", "Gaia DR3 2082162147537254400", "TIC 239275865"],
        "KIC_8845251": ["KIC 8845251"],
    }
    oids = {}
    for label, ids in targets.items():
        id_list = ", ".join(f"'{i}'" for i in ids)
        q = (
            f"SELECT DISTINCT {', '.join(basic_cols)}, i.id AS matched_id "
            f"FROM ident AS i JOIN basic AS b ON i.oidref = b.oid "
            f"WHERE i.id IN ({id_list})"
        )
        res, err = simbad_tap(q, note=f"SIMBAD static basic lookup for {label}", allowlist=basic_cols)
        results["simbad"][f"basic_{label}"] = {"data": res, "error": err}
        if res and res.get("data"):
            oids[label] = sorted(set(row[0] for row in res["data"]))

    # Also cone search 60 arcsec around KIC 8845205 if we got its coords
    ra0 = dec0 = None
    b_main = results["simbad"].get("basic_KIC_8845205", {}).get("data")
    if b_main and b_main.get("data"):
        ra0, dec0 = b_main["data"][0][4], b_main["data"][0][5]
        q_cone = (
            f"SELECT {', '.join(basic_cols)}, "
            f"DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {ra0}, {dec0}))*3600.0 AS sep_arcsec "
            f"FROM basic AS b "
            f"WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {ra0}, {dec0}, 0.01667)) = 1 "
            f"ORDER BY sep_arcsec ASC"
        )
        res_cone, err_cone = simbad_tap(q_cone, note="SIMBAD 60 arcsec static cone search around KIC 8845205", allowlist=basic_cols + ["sep_arcsec"])
        results["simbad"]["cone_60arcsec"] = {"data": res_cone, "error": err_cone}

    # 3. For all found OIDs, get all identifiers, object types, and bibcodes (refs)
    for label, oid_list in oids.items():
        if not oid_list:
            continue
        oid_str = ", ".join(str(x) for x in oid_list)
        q_id = f"SELECT oidref, id FROM ident WHERE oidref IN ({oid_str}) ORDER BY id"
        r_id, e_id = simbad_tap(q_id, note=f"SIMBAD identifiers for {label}", allowlist=["oidref", "id"])
        results["simbad"][f"idents_{label}"] = {"data": r_id, "error": e_id}

        q_ot = f"SELECT oidref, otype FROM otypes WHERE oidref IN ({oid_str}) ORDER BY otype"
        r_ot, e_ot = simbad_tap(q_ot, note=f"SIMBAD otypes for {label}", allowlist=["oidref", "otype"])
        results["simbad"][f"otypes_{label}"] = {"data": r_ot, "error": e_ot}

        q_ref = (
            f"SELECT h.oidref, r.bibcode, r.doi, r.year, r.journal, r.title, r.first_author "
            f"FROM has_ref AS h JOIN ref AS r ON h.oidbibref = r.oidbib "
            f"WHERE h.oidref IN ({oid_str}) ORDER BY r.year DESC, r.bibcode"
        )
        r_ref, e_ref = simbad_tap(
            q_ref,
            note=f"SIMBAD bibliography references for {label}",
            allowlist=["oidref", "bibcode", "doi", "year", "journal", "title", "first_author"],
        )
        results["simbad"][f"refs_{label}"] = {"data": r_ref, "error": e_ref}

    with open(os.path.join(RAW_DIR, "simbad_results.json"), "w") as f:
        json.dump(results["simbad"], f, indent=2)

    # 4. Crossref queries for target identifiers
    crossref_queries = [
        ("KIC_8845205", '"KIC 8845205"'),
        ("KOI_463", '"KOI-463"'),
        ("KOI_space_463", '"KOI 463"'),
        ("K00463", '"K00463"'),
        ("Kepler_560", '"Kepler-560"'),
        ("TIC_239275865", '"TIC 239275865"'),
        ("KIC_8845251", '"KIC 8845251"'),
        ("Kepler_560_TTV", '"Kepler-560" TTV OR transit OR planet OR binary OR rotation'),
        ("KOI_463_TTV", '"KOI-463" TTV OR binary OR rotation OR companion'),
    ]
    for key, qstr in crossref_queries:
        url = "https://api.crossref.org/works"
        params = {
            "query": qstr,
            "rows": 15,
            "select": "DOI,title,author,published-print,published-online,created,container-title,abstract,type",
        }
        txt, err = fetch("crossref", url, params=params, note=f"Crossref search: {qstr}")
        if err:
            results["crossref"][key] = {"error": err}
        else:
            try:
                j = json.loads(txt)
                items = j.get("message", {}).get("items", [])
                results["crossref"][key] = {"total": j.get("message", {}).get("total-results"), "items": items}
            except Exception as e:
                results["crossref"][key] = {"error": str(e)}

    with open(os.path.join(RAW_DIR, "crossref_results.json"), "w") as f:
        json.dump(results["crossref"], f, indent=2)

    with open(PROV_PATH, "w") as f:
        json.dump(provenance, f, indent=2)

    # Print concise summary
    print("=== SIMBAD SUMMARY ===")
    for k, v in results["simbad"].items():
        if k.startswith("basic_") or k == "cone_60arcsec":
            d = v.get("data", {})
            rows = d.get("data", []) if isinstance(d, dict) else []
            print(f"{k}: {len(rows)} rows, err={v.get('error')}")
            for r in rows[:10]:
                print("  ", r)
        elif k.startswith("refs_"):
            d = v.get("data", {})
            rows = d.get("data", []) if isinstance(d, dict) else []
            print(f"{k}: {len(rows)} refs, err={v.get('error')}")
        elif k.startswith("idents_") or k.startswith("otypes_"):
            d = v.get("data", {})
            rows = d.get("data", []) if isinstance(d, dict) else []
            print(f"{k}: {len(rows)} rows, err={v.get('error')}")
            if rows:
                print("  ", [r[1] for r in rows])

    print("\n=== CROSSREF SUMMARY ===")
    for k, v in results["crossref"].items():
        if "error" in v:
            print(f"{k}: ERROR {v['error']}")
        else:
            print(f"{k}: total={v.get('total')}, fetched={len(v.get('items', []))}")
            for it in v.get("items", [])[:5]:
                t = (it.get("title") or [""])[0]
                doi = it.get("DOI", "")
                yr = (it.get("published-print") or it.get("published-online") or it.get("created") or {}).get("date-parts", [[None]])[0][0]
                print(f"   [{yr}] {doi} :: {t[:100]}")

    total_bytes = sum(p["bytes"] for p in provenance)
    print(f"\nTotal network bytes (SIMBAD+Crossref): {total_bytes}")


if __name__ == "__main__":
    main()
