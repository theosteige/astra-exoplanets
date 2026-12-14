#!/usr/bin/env python3
"""
Step 1: Query SIMBAD CfA mirror (simbad.cfa.harvard.edu) using TAP with strictly
allowlisted static metadata columns only (identifiers, astrometry, magnitudes,
object types, bibliographic references, and nearby static field objects).

Policy guards:
- Only simbad.cfa.harvard.edu
- Pace <= 1 req/s (1.2s sleep between requests)
- Track transfer bytes
- Portable relative paths only
"""
import json
import os
import time
import urllib.parse
import urllib.request

RAW_DIR = os.path.join("bibrem3", "raw")
os.makedirs(RAW_DIR, exist_ok=True)

SIMBAD_TAP = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
HEADERS = {"User-Agent": "static-audit-bibrem3/1.0 (static metadata only)"}

TARGETS = [
    {
        "label": "KIC_9114614",
        "kic": "KIC 9114614",
        "koi": "KOI-5616",
        "alt_name": None,
        "tic": "TIC 268931174",
        "gaia_dr3": "Gaia DR3 2085190786673131008",
        "p_exploratory_d": 117.68022408,
    },
    {
        "label": "KIC_8282651",
        "kic": "KIC 8282651",
        "koi": "KOI-2193",
        "alt_name": "Kepler-1136",
        "tic": "TIC 164671623",
        "gaia_dr3": "Gaia DR3 2106617691313437568",
        "p_exploratory_d": 104.53904250,
    },
    {
        "label": "KIC_6036286",
        "kic": "KIC 6036286",
        "koi": "KOI-5228",
        "alt_name": None,
        "tic": "TIC 394173057",
        "gaia_dr3": "Gaia DR3 2101470843027211904",
        "p_exploratory_d": 72.1786,
    },
]

total_bytes = 0
last_req = 0.0


def tap_query(adql: str):
    global total_bytes, last_req
    now = time.time()
    wait = 1.25 - (now - last_req)
    if wait > 0:
        time.sleep(wait)
    params = {
        "request": "doQuery",
        "lang": "adql",
        "format": "json",
        "query": adql,
    }
    data = urllib.parse.urlencode(params).encode("utf-8")
    req = urllib.request.Request(SIMBAD_TAP, data=data, headers=HEADERS)
    last_req = time.time()
    with urllib.request.urlopen(req, timeout=45) as resp:
        raw = resp.read()
        total_bytes += len(raw)
        return json.loads(raw.decode("utf-8")), len(raw)


def rows_to_dicts(payload):
    cols = [c["name"] for c in payload.get("metadata", [])]
    return [dict(zip(cols, r)) for r in payload.get("data", [])]


def main():
    receipt = {
        "endpoint": SIMBAD_TAP,
        "policy": "SIMBAD CfA mirror, allowlisted static columns only (no measurements/RV/spectra/timing)",
        "targets": {},
        "total_bytes": 0,
    }

    for t in TARGETS:
        label = t["label"]
        t_res = {"input": t, "basic": [], "idents": [], "fluxes": [], "otypes": [], "refs": [], "nearby_30arcsec": [], "errors": []}

        # 1. Resolve via ident -> basic (allowlisted static columns only)
        id_candidates = [t["kic"], t["gaia_dr3"], t["koi"], t["tic"]]
        if t["alt_name"]:
            id_candidates.append(t["alt_name"])
        in_clause = ", ".join(f"'{s}'" for s in id_candidates)

        q_basic = f"""
        SELECT DISTINCT
            b.oid, b.main_id, b.ra, b.dec, b.otype, b.otype_txt,
            b.sp_type, b.plx_value, b.plx_err, b.pmra, b.pmdec, b.nbref
        FROM ident AS i
        JOIN basic AS b ON i.oidref = b.oid
        WHERE i.id IN ({in_clause})
        """
        try:
            pay, nb = tap_query(q_basic)
            t_res["basic"] = rows_to_dicts(pay)
        except Exception as e:
            t_res["errors"].append(f"basic: {e}")

        oids = sorted({r["oid"] for r in t_res["basic"] if r.get("oid") is not None})
        if oids:
            oid_list = ", ".join(str(o) for o in oids)

            # 2. All identifiers
            q_id = f"SELECT oidref, id FROM ident WHERE oidref IN ({oid_list}) ORDER BY id"
            try:
                pay, _ = tap_query(q_id)
                t_res["idents"] = rows_to_dicts(pay)
            except Exception as e:
                t_res["errors"].append(f"idents: {e}")

            # 3. Object types
            q_ot = f"SELECT oidref, otype, otype_txt FROM otypes WHERE oidref IN ({oid_list})"
            try:
                pay, _ = tap_query(q_ot)
                t_res["otypes"] = rows_to_dicts(pay)
            except Exception as e:
                t_res["errors"].append(f"otypes: {e}")

            # 4. Static broadband fluxes
            q_fl = f"SELECT oidref, filter, flux, flux_err, qual FROM flux WHERE oidref IN ({oid_list})"
            try:
                pay, _ = tap_query(q_fl)
                t_res["fluxes"] = rows_to_dicts(pay)
            except Exception as e:
                t_res["errors"].append(f"fluxes: {e}")

            # 5. Bibliographic references (title, bibcode, year, journal, doi only)
            q_ref = f"""
            SELECT hr.oidref, r.bibcode, r.year, r.journal, r.title, r.doi
            FROM has_ref AS hr
            JOIN ref AS r ON hr.oidbibref = r.oidbib
            WHERE hr.oidref IN ({oid_list})
            ORDER BY r.year DESC, r.bibcode
            """
            try:
                pay, _ = tap_query(q_ref)
                t_res["refs"] = rows_to_dicts(pay)
            except Exception as e:
                t_res["errors"].append(f"refs: {e}")

            # 6. Nearby SIMBAD objects within 30 arcsec (static basic columns)
            ra0 = t_res["basic"][0]["ra"]
            dec0 = t_res["basic"][0]["dec"]
            if ra0 is not None and dec0 is not None:
                q_near = f"""
                SELECT
                    b.oid, b.main_id, b.ra, b.dec, b.otype, b.otype_txt,
                    b.sp_type, b.plx_value, b.nbref,
                    DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {ra0}, {dec0})) * 3600.0 AS sep_arcsec
                FROM basic AS b
                WHERE 1=CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {ra0}, {dec0}, {30.0/3600.0}))
                ORDER BY sep_arcsec ASC
                """
                try:
                    pay, _ = tap_query(q_near)
                    t_res["nearby_30arcsec"] = rows_to_dicts(pay)
                except Exception as e:
                    t_res["errors"].append(f"nearby: {e}")

        # Also check any SIMBAD entries matching planet/component name prefixes (e.g. Kepler-1136%, KOI-2193%, KOI-5616%, KOI-5228%)
        like_clauses = [f"i.id LIKE '{t['koi']}%'"]
        if t["alt_name"]:
            like_clauses.append(f"i.id LIKE '{t['alt_name']}%'")
        q_comp = f"""
        SELECT DISTINCT b.oid, b.main_id, b.otype, b.otype_txt, i.id AS matched_id
        FROM ident AS i
        JOIN basic AS b ON i.oidref = b.oid
        WHERE {' OR '.join(like_clauses)}
        ORDER BY i.id
        """
        try:
            pay, _ = tap_query(q_comp)
            t_res["related_name_objects"] = rows_to_dicts(pay)
        except Exception as e:
            t_res["errors"].append(f"related_name_objects: {e}")

        receipt["targets"][label] = t_res

    receipt["total_bytes"] = total_bytes
    out_path = os.path.join(RAW_DIR, "simbad_cfa_receipt.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(receipt, f, indent=2)
    print(f"Wrote {out_path} ({total_bytes} bytes transferred)")
    for label, d in receipt["targets"].items():
        print(f"=== {label} ===")
        print("  basic:", d["basic"])
        print("  idents count:", len(d["idents"]), [x["id"] for x in d["idents"][:12]])
        print("  related_name_objects:", d.get("related_name_objects", []))
        print("  refs count:", len(d["refs"]))
        print("  nearby_30arcsec:", [(x["main_id"], x["otype"], round(x["sep_arcsec"], 2)) for x in d["nearby_30arcsec"]])
        if d["errors"]:
            print("  errors:", d["errors"])


if __name__ == "__main__":
    main()
