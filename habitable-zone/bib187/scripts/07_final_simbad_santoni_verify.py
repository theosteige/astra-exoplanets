#!/usr/bin/env python3
"""
Step 7: Final 5-second verification of:
1. SIMBAD exact bibcode(s) for 2MASS J08565583+1609374 (oid 17421223) & EPIC 211718187.01 (oid 17422336).
2. Live Zenodo query for all Giorgio Santoni deposits (fixed Zenodo query syntax: q=Santoni+Giorgio & q=Santoni&sort=mostrecent).
3. Check newly resolved AllWISE J085655.83+160936.9 and PS1 127391342326902864 on Zenodo, OpenAlex, DataCite.
Single-threaded, no bytecode, no arxiv.org, C16-blind.
"""
import json
import os
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bib187/data", exist_ok=True)


def http_json(url, data=None, timeout=20):
    hdrs = {"User-Agent": "bib187-novelty-audit/1.0"}
    if data is not None:
        req = urllib.request.Request(url, data=urllib.parse.urlencode(data).encode(), headers=hdrs)
    else:
        req = urllib.request.Request(url, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return {"ok": True, "status": r.getcode(), "data": json.loads(r.read().decode("utf-8", errors="replace"))}
    except Exception as e:
        return {"ok": False, "error": str(e)}


def main():
    out = {"generated_utc": datetime.now(timezone.utc).isoformat()}

    # 1. SIMBAD harvard: inspect has_ref directly (without join) and then ref
    ep = "https://simbad.harvard.edu/simbad/sim-tap/sync"
    r_hr = http_json(ep, data={
        "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json",
        "QUERY": "SELECT * FROM has_ref WHERE oidref IN (17421223, 17422336)"
    })
    out["simbad_has_ref"] = r_hr
    if r_hr.get("ok"):
        cols = [c["name"] for c in r_hr["data"].get("metadata", [])]
        rows = [dict(zip(cols, row)) for row in r_hr["data"].get("data", [])]
        out["simbad_has_ref_rows"] = rows
        oidbibs = sorted({str(row["oidbibref"]) for row in rows if row.get("oidbibref") is not None})
        if oidbibs:
            r_ref = http_json(ep, data={
                "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json",
                "QUERY": f"SELECT oidbib, bibcode, title FROM ref WHERE oidbib IN ({','.join(oidbibs)})"
            })
            if r_ref.get("ok"):
                rcols = [c["name"] for c in r_ref["data"].get("metadata", [])]
                out["simbad_ref_rows"] = [dict(zip(rcols, row)) for row in r_ref["data"].get("data", [])]
            else:
                out["simbad_ref_rows"] = r_ref

    # 2. Live Zenodo check for ALL Giorgio Santoni records
    santoni_hits = {}
    for label, q in [
        ("giorgio_santoni_plain", "Giorgio Santoni"),
        ("santoni_exoplanet_recent", "Santoni planet OR transit OR K2 OR TESS"),
    ]:
        u = f"https://zenodo.org/api/records?q={urllib.parse.quote(q)}&sort=mostrecent&size=30"
        res = http_json(u)
        if res.get("ok"):
            hits = res["data"].get("hits", {}).get("hits", [])
            recs = []
            for h in hits:
                meta = h.get("metadata", {})
                creators = [c.get("name", "") for c in meta.get("creators", [])]
                if any("santoni" in c.lower() for c in creators):
                    blob = json.dumps(meta)
                    recs.append({
                        "id": h.get("id"),
                        "doi": h.get("doi"),
                        "pub_date": meta.get("publication_date"),
                        "title": meta.get("title"),
                        "creators": creators[:3],
                        "has_target": any(t in blob for t in ("211718187", "437043712", "610656186698542336")),
                    })
            santoni_hits[label] = {"total_query": res["data"].get("hits", {}).get("total"), "santoni_authored": recs}
        else:
            santoni_hits[label] = res
    out["zenodo_santoni_live"] = santoni_hits

    # 3. Check AllWISE & PS1 aliases across Zenodo, OpenAlex, DataCite
    extra_aliases = ["J085655.83+160936.9", "127391342326902864", "1237667537463607574"]
    alias_checks = {}
    for al in extra_aliases:
        z = http_json(f"https://zenodo.org/api/records?q={urllib.parse.quote(f'\"{al}\"')}&size=5")
        oa = http_json(f"https://api.openalex.org/works?search={urllib.parse.quote(f'\"{al}\"')}&per-page=5")
        dc = http_json(f"https://api.datacite.org/dois?query={urllib.parse.quote(f'\"{al}\"')}&page[size]=5")
        alias_checks[al] = {
            "zenodo_total": z["data"]["hits"]["total"] if z.get("ok") else z.get("error"),
            "openalex_count": oa["data"]["meta"]["count"] if oa.get("ok") else oa.get("error"),
            "datacite_total": dc["data"]["meta"]["total"] if dc.get("ok") else dc.get("error"),
        }
    out["extra_alias_checks"] = alias_checks

    # 4. Also check TIC v8.2 neighbors within 60" from Step 5
    d5 = json.load(open("bib187/data/05_fix_simbad_gaia4_tic82_aliases.json"))
    tic_rows = [r for t in d5.get("tic82_60arcsec", {}).get("tables", []) for r in t.get("rows", [])]
    out["tic82_60arcsec_summary"] = [
        {"_r": r.get("_r"), "TIC": r.get("TIC"), "GAIA": r.get("GAIA"), "Tmag": r.get("Tmag"), "Teff": r.get("Teff"), "Rad": r.get("Rad"), "Rcont": r.get("Rcont")}
        for r in tic_rows[:15]
    ]

    out_path = "bib187/data/07_final_simbad_santoni_verify.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path}")
    print("SIMBAD refs:", json.dumps(out.get("simbad_ref_rows"), indent=2))
    print("Zenodo Santoni live:", json.dumps(out["zenodo_santoni_live"], indent=2))
    print("Extra aliases:", json.dumps(out["extra_alias_checks"], indent=2))
    print("TIC v8.2 within 60\":", json.dumps(out["tic82_60arcsec_summary"], indent=2))


if __name__ == "__main__":
    main()
