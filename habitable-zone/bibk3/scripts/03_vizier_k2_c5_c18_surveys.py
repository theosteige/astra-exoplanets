#!/usr/bin/env python3
"""
Step 3: Strictly C16-blind VizieR audit of static aliases (TIC v8.2, EPIC, AllWISE, UCAC4),
K2 C5/C18/multi-campaign planet/candidate/single-transit/EB/FP/flare/TESS catalogs,
direct exact-EPIC lookups, and 10" keyword cones for all 4 targets.

Strict compliance:
- BANNED: J/AJ/156/78 (Yu+2018 C16), J/AJ/162/259/table2 (Zink+2021 coverage), J/ApJ/926/191 (Zinn+2022).
- Multi-campaign catalogs filtered server-side (Camp=5, Camp=18) and client-side scrubbed for C16.
- Single-threaded, no bytecode, no arxiv.org/MAST/ExoFOP.
"""
import json
import os
import re
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bibk3/data", exist_ok=True)

BANNED_CATALOG_PREFIXES = (
    "J/AJ/156/78",          # Yu+2018 K2 C16
    "J/AJ/162/259/table2",  # Zink+2021 per-campaign target coverage list
    "J/ApJ/926/191",        # Zinn+2022 K2 GAP DR3
)
C16_BKJD_MIN = 3255.0
C16_BKJD_MAX = 3355.0


def load_targets():
    if os.path.exists("bibk3/data/02_gaia_vsx_eb_rot_neighbors.json"):
        d2 = json.load(open("bibk3/data/02_gaia_vsx_eb_rot_neighbors.json"))
        return d2["targets_resolved_coords"]
    return [
        {"key": "T1_211423671", "epic": "211423671", "tic": "337608147", "gaia": "602129783262924544", "ra": 130.23673, "dec": 11.99552},
        {"key": "T2_211908826", "epic": "211908826", "tic": "175231884", "gaia": "659698219229186688", "ra": 129.73722, "dec": 18.85814},
        {"key": "T3_211934092", "epic": "211934092", "tic": "184914188", "gaia": "661068932271565696", "ra": 131.36096, "dec": 19.23686},
        {"key": "T4_211642289", "epic": "211642289", "tic": "21336595",  "gaia": "657573550446835712", "ra": 130.02038, "dec": 15.12922},
    ]


def http_get_text(url, timeout=18):
    low = url.lower()
    if any(b in low for b in ("arxiv.org", "mast.stsci.edu", "exofop.ipac.caltech.edu")):
        return {"ok": False, "error": f"BLOCKED by policy: {url}"}
    req = urllib.request.Request(url, headers={"User-Agent": "bibk3-priority-audit/1.0 (c16-blind)"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return {"ok": True, "status": resp.getcode(), "text": resp.read().decode("utf-8", errors="replace")}
    except Exception as e:
        return {"ok": False, "error": str(e)}


def parse_vizier_tsv(text):
    tables = []
    cur_title = None
    cur_header = None
    cur_rows = []
    skip_units = False
    for line in text.splitlines():
        if line.startswith("#Title:") or line.startswith("#Table:") or line.startswith("#RESOURCE"):
            if cur_header is not None:
                tables.append({"table": cur_title, "rows": cur_rows})
                cur_header = None
                cur_rows = []
            if line.startswith("#Table:") or line.startswith("#RESOURCE"):
                cur_title = line.strip()
            continue
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.split("\t")
        if cur_header is None:
            cur_header = [p.strip() for p in parts]
            skip_units = True
            continue
        if set(line.replace("\t", "").strip()) <= {"-"}:
            skip_units = False
            continue
        if skip_units:
            skip_units = False
            if not any(re.search(r"\d+\.\d+", p) for p in parts[:3]):
                continue
        cur_rows.append(dict(zip(cur_header, [p.strip() for p in parts])))
    if cur_header is not None:
        tables.append({"table": cur_title, "rows": cur_rows})
    return tables


def is_c16_row(row):
    for k, v in row.items():
        kl = k.lower().strip()
        vs = str(v).strip()
        if kl in ("camp", "c", "campaign", "k2c", "cnum", "cam"):
            if vs in ("16", "C16", "c16") or re.search(r"\b16\b", vs):
                return True
        if re.search(r"(^|[^0-9])(c16|camp\s*16|campaign\s*16)([^0-9]|$)", vs, re.I):
            return True
        if any(tk in kl for tk in ("t0", "time", "epoch", "bjd", "bkjd", "tmid", "tc")):
            try:
                val = float(vs)
                if C16_BKJD_MIN <= val <= C16_BKJD_MAX:
                    return True
                if (C16_BKJD_MIN + 2454833.0) <= val <= (C16_BKJD_MAX + 2454833.0):
                    return True
            except Exception:
                pass
    return False


def vizier_query(source, params, scrub_c16=True):
    for b in BANNED_CATALOG_PREFIXES:
        if source.startswith(b):
            return {"ok": False, "error": f"Blocked by C16-blind policy: {source}"}
    q = {"-source": source, "-out.max": "200"}
    q.update(params)
    last_err = None
    for host in ("https://vizier.cfa.harvard.edu", "https://vizier.cds.unistra.fr"):
        url = f"{host}/viz-bin/asu-tsv?" + urllib.parse.urlencode(q)
        res = http_get_text(url, timeout=18)
        if res.get("ok"):
            tables = parse_vizier_tsv(res["text"])
            kept_tables = []
            total_rows = 0
            for t in tables:
                tname = t["table"] or source
                if any(b in tname for b in BANNED_CATALOG_PREFIXES):
                    continue
                if re.search(r"Campaign\s*16|K2\s*C16", tname, re.I) and not re.search(r"C5|C18|Campaign\s*5|Campaign\s*18", tname, re.I):
                    continue
                rows = [r for r in t["rows"] if (not scrub_c16) or (not is_c16_row(r))]
                if rows:
                    total_rows += len(rows)
                    kept_tables.append({"table": tname, "n_rows": len(rows), "rows": rows[:40]})
            return {"ok": True, "source": source, "total_non_c16_rows": total_rows, "tables": kept_tables}
        last_err = res.get("error")
    return {"ok": False, "source": source, "error": last_err}


def audit_target(t):
    ra, dec, epic = t["ra"], t["dec"], t["epic"]
    cone_15 = {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "15", "-out.add": "_r"}
    cone_30 = {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "30", "-out.add": "_r"}
    cone_60 = {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "60", "-out.add": "_r"}
    cone_120 = {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "120", "-out.add": "_r"}

    res = {"aliases_static": {}, "targeted_catalogs": {}, "direct_epic": {}, "keyword_cones_10arcsec": {}}

    # 1. Static aliases & stellar params
    for label, cat, params in (
        ("TIC82_60arcsec", "IV/39/tic82", cone_60),
        ("Huber2016_EPIC", "J/ApJS/224/2/table5", cone_30),
        ("AllWISE_15arcsec", "II/328/allwise", cone_15),
        ("UCAC4_15arcsec", "I/322A/out", cone_15),
    ):
        res["aliases_static"][label] = vizier_query(cat, params, scrub_c16=False)

    # 2. Targeted K2 C5/C18/multi-campaign/single-transit/TESS catalogs (C16-blind)
    catalogs = [
        ("Pope2016_C5_C6", "J/MNRAS/461/3399", cone_120),
        ("Barros2016_C1_C6", "J/A+A/594/A100", cone_120),
        ("Vanderburg2016_K2", "J/ApJS/222/14", cone_120),
        ("Petigura2018_C0_C10", "J/AJ/155/21", cone_120),
        ("Mayo2018_C0_C10", "J/AJ/155/136", cone_120),
        ("Livingston2018_C0_C10", "J/AJ/156/277", cone_120),
        ("Kruse2019_C0_C8", "J/ApJS/244/11", cone_120),
        ("Zink2020_ScalingK2_II_C5", "J/AJ/159/154", cone_120),
        ("Dressing2017_K2Mdwarf", "J/AJ/154/207", cone_120),
        ("Dressing2019_K2Mdwarf", "J/AJ/158/87", cone_120),
        ("Adams2016_K2USP", "J/AJ/152/47", cone_120),
        ("deLeon2021_C18", "J/MNRAS/508/195", cone_120),
        ("CastroGonzalez2022_K2OjOS", "J/MNRAS/509/1075", cone_120),
        ("CastroGonzalez2020_K2", "J/A+A/642/A121", cone_120),
        ("Zink2021_ScalingK2_IV_PCs", "J/AJ/162/259/table1", cone_120),
        ("Christiansen2022_ScalingK2_V", "J/AJ/163/244", cone_120),
        ("HardegreeUllman2020_K2", "J/ApJS/247/28", cone_30),
        ("HardegreeUllman2025_ScalingK2_VIII", "J/AJ/170/183", cone_30),
        ("Dattilo2019_t1_C5", "J/AJ/157/169/table1", {**cone_120, "Camp": "5"}),
        ("Dattilo2019_t1_C18", "J/AJ/157/169/table1", {**cone_120, "Camp": "18"}),
        ("Dattilo2019_t3_C5", "J/AJ/157/169/table3", {**cone_120, "Camp": "5"}),
        ("Dattilo2019_t3_C18", "J/AJ/157/169/table3", {**cone_120, "Camp": "18"}),
        ("Dholakia2020_nonconsec_K2", "J/AJ/159/187", cone_120),
        ("LaCourse2019_K2_single", "J/AJ/157/84", cone_120),
        ("Incha2023_VSG_single", "J/MNRAS/523/3069", cone_120),
        ("Adams2021_K2USP", "J/PSJ/2/152", cone_120),
        ("Ilin2021_K2flares", "J/A+A/645/A42", cone_60),
        ("Doyle2024_TESS_Mdwarf", "J/MNRAS/529/1802", cone_30),
        ("Guerrero2021_TOI", "J/ApJS/254/39", cone_120),
        ("Olmschenk2021_TESS", "J/AJ/161/273", cone_120),
        ("Montalto2020_TESS", "J/MNRAS/498/1726", cone_120),
        ("Mann2017_Praesepe", "J/AJ/153/64", cone_120),
    ]
    for label, cat, params in catalogs:
        r = vizier_query(cat, params, scrub_c16=True)
        res["targeted_catalogs"][label] = r
        if r.get("ok") and r.get("total_non_c16_rows", 0) > 0:
            print(f"    [{t['key']}] CAT HIT {label}: {r['total_non_c16_rows']} rows -> {r['tables'][0]['rows'][:2]}", flush=True)

    # 3. Direct exact-EPIC queries on key candidate catalogs
    for label, cat, params in (
        ("Kruse2019_EPIC", "J/ApJS/244/11", {"EPIC": epic}),
        ("Pope2016_EPIC", "J/MNRAS/461/3399", {"EPIC": epic}),
        ("Barros2016_EPIC", "J/A+A/594/A100", {"EPIC": epic}),
        ("Zink2020_EPIC", "J/AJ/159/154", {"EPIC": epic}),
        ("Zink2021_t1_EPIC", "J/AJ/162/259/table1", {"EPIC": epic}),
        ("deLeon2021_EPIC", "J/MNRAS/508/195", {"EPIC": epic}),
        ("CastroGonzalez2022_EPIC", "J/MNRAS/509/1075", {"EPIC": epic}),
        ("Dattilo2019_t3_C5_EPIC", "J/AJ/157/169/table3", {"EPIC": epic, "Camp": "5"}),
        ("Dattilo2019_t3_C18_EPIC", "J/AJ/157/169/table3", {"EPIC": epic, "Camp": "18"}),
        ("LaCourse2019_EPIC", "J/AJ/157/84", {"EPIC": epic}),
        ("Incha2023_EPIC", "J/MNRAS/523/3069", {"EPIC": epic}),
        ("Dholakia2020_EPIC", "J/AJ/159/187", {"EPIC": epic}),
        ("HardegreeUllman2025_EPIC", "J/AJ/170/183", {"EPIC": epic}),
    ):
        r = vizier_query(cat, params, scrub_c16=True)
        # Guard: if a VizieR table lacks an 'EPIC' column, VizieR ignores the param and returns
        # unrelated rows. Filter strictly to rows actually containing this target's EPIC string!
        if r.get("ok"):
            filt_tables = []
            tot = 0
            for tb in r.get("tables", []):
                mrows = [rw for rw in tb["rows"] if epic in "\t".join(str(v) for v in rw.values())]
                if mrows:
                    tot += len(mrows)
                    filt_tables.append({"table": tb["table"], "n_rows": len(mrows), "rows": mrows})
            r["tables"] = filt_tables
            r["total_non_c16_rows"] = tot
        res["direct_epic"][label] = r
        if r.get("ok") and r.get("total_non_c16_rows", 0) > 0:
            print(f"    [{t['key']}] EPIC HIT {label}: {r['total_non_c16_rows']} rows -> {r['tables'][0]['rows'][:2]}", flush=True)

    # 4. Broad VizieR keyword cones at 10"
    for kw in ("K2", "exoplanet", "transit", "eclipsing", "rotation"):
        q = {
            "-words": kw,
            "-c": f"{ra:.7f} {dec:+.7f}",
            "-c.rs": "10",
            "-out.add": "_r",
            "-out.max": "25",
        }
        url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode(q)
        r = http_get_text(url, timeout=20)
        if r.get("ok"):
            tables = parse_vizier_tsv(r["text"])
            kept = []
            for tb in tables:
                tname = tb["table"] or ""
                if any(b in tname for b in BANNED_CATALOG_PREFIXES):
                    continue
                if re.search(r"Campaign\s*16|K2\s*C16", tname, re.I) and not re.search(r"C5|C18|Campaign\s*5|Campaign\s*18", tname, re.I):
                    continue
                rows = [rw for rw in tb["rows"] if not is_c16_row(rw)]
                if rows:
                    kept.append({"table": tname, "n_rows": len(rows), "rows": rows[:8]})
            res["keyword_cones_10arcsec"][kw] = {"ok": True, "n_tables": len(kept), "tables": kept}
            print(f"    [{t['key']}] KW '{kw}': {len(kept)} tables -> {[x['table'] for x in kept[:10]]}", flush=True)
        else:
            res["keyword_cones_10arcsec"][kw] = {"ok": False, "error": r.get("error")}

    return res


def main():
    targets = load_targets()
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "C16-blind, metadata-only, no arxiv.org/MAST/ExoFOP",
        "targets": {},
    }
    for t in targets:
        print(f"=== [{t['key']}] EPIC {t['epic']} ===", flush=True)
        out["targets"][t["key"]] = audit_target(t)

    out_path = "bibk3/data/03_vizier_k2_c5_c18_surveys.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
