#!/usr/bin/env python3
"""
Step 3: Strictly C16-blind VizieR audit of K2 C5, C18, multi-campaign,
single-transit, EB, rotation, and TESS catalogs for EPIC 211718187 / TIC 437043712.
- ZERO C16-only catalogs (e.g., Yu+2018 J/AJ/156/78 excluded).
- ZERO target-coverage tables (e.g., Zink+2021 table2, Zinn+2022 excluded).
- Multi-campaign catalogs explicitly filtered server-side (Camp=5, Camp=18, or !=16)
  and client-side scrubbed so NO C16 row, timing, or coverage flag is ever stored or printed.
- Single-threaded, no bytecode, no arxiv.org.
"""
import json
import os
import re
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bib187/data", exist_ok=True)

TARGET = {
    "epic": "211718187",
    "tic": "437043712",
    "gaia": "610656186698542336",
    "ra_deg": 134.23266022,
    "dec_deg": 16.16033299,
}

# Catalogs strictly banned from querying (C16-only or per-campaign target coverage lists)
BANNED_CATALOG_PREFIXES = (
    "J/AJ/156/78",      # Yu+2018 K2 C16
    "J/AJ/162/259/table2",  # Zink+2021 per-campaign target coverage list
    "J/ApJ/926/191",    # Zinn+2022 K2 GAP DR3 (_5/_16/_18 suffixes)
)

C16_BKJD_MIN = 3255.0
C16_BKJD_MAX = 3355.0


def http_get_text(url, timeout=18):
    req = urllib.request.Request(url, headers={"User-Agent": "bib187-novelty-audit/1.0 (c16-blind)"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return {"ok": True, "status": resp.getcode(), "text": resp.read().decode("utf-8", errors="replace")}
    except Exception as e:
        return {"ok": False, "error": str(e)}


def parse_vizier_tsv(text):
    """Parse VizieR asu-tsv output into list of dicts per table."""
    tables = []
    cur_title = None
    cur_header = None
    cur_rows = []
    skip_units = False

    for line in text.splitlines():
        if line.startswith("#Title:") or line.startswith("#Table:") or line.startswith("#RESOURCE"):
            if cur_header is not None:
                tables.append({"table": cur_title, "header": cur_header, "rows": cur_rows})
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
            # Heuristic: unit line follows header before dashes
            skip_units = False
            # If it looks like units (no EPIC/numeric coordinate), skip
            if not any(re.search(r"\d+\.\d+", p) for p in parts[:3]):
                continue
        cur_rows.append(dict(zip(cur_header, [p.strip() for p in parts])))

    if cur_header is not None:
        tables.append({"table": cur_title, "header": cur_header, "rows": cur_rows})
    return tables


def is_c16_row(row):
    """Strict C16 row detector: drops any row referencing Campaign 16 or C16 BKJD window."""
    for k, v in row.items():
        kl = k.lower().strip()
        vs = str(v).strip()
        if kl in ("camp", "c", "campaign", "k2c", "cnum", "cam"):
            if vs in ("16", "C16", "c16") or re.search(r"\b16\b", vs):
                return True
        if re.search(r"(^|[^0-9])(c16|camp\s*16|campaign\s*16)([^0-9]|$)", vs, re.I):
            return True
        # Check BKJD time columns for C16 window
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
    for host in ("https://vizier.cfa.harvard.edu", "https://vizier.cds.unistra.fr"):
        url = f"{host}/viz-bin/asu-tsv?" + urllib.parse.urlencode(q)
        res = http_get_text(url, timeout=18)
        if res.get("ok"):
            tables = parse_vizier_tsv(res["text"])
            kept_tables = []
            dropped_c16_count = 0
            total_rows = 0
            for t in tables:
                tname = t["table"] or source
                if any(b in tname for b in BANNED_CATALOG_PREFIXES):
                    continue
                kept_rows = []
                for r in t["rows"]:
                    if scrub_c16 and is_c16_row(r):
                        dropped_c16_count += 1
                        continue
                    kept_rows.append(r)
                total_rows += len(kept_rows)
                if kept_rows:
                    kept_tables.append({"table": tname, "n_rows": len(kept_rows), "rows": kept_rows[:50]})
            return {
                "ok": True,
                "host": host,
                "source": source,
                "total_non_c16_rows": total_rows,
                "tables": kept_tables,
            }
    return {"ok": False, "source": source, "error": res.get("error")}


def main():
    ra = TARGET["ra_deg"]
    dec = TARGET["dec_deg"]
    epic = TARGET["epic"]
    cone_30 = {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "30", "-out.add": "_r"}
    cone_120 = {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "120", "-out.add": "_r"}

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target": TARGET,
        "policy": "C16-blind: C16-only catalogs and target-coverage lists excluded; multi-campaign catalogs filtered to exclude C16.",
        "targeted_catalogs": {},
        "direct_epic_queries": {},
        "keyword_cones_15arcsec": {},
    }

    # 1. Targeted K2 & TESS survey catalogs (cone 120" or 30")
    catalogs = [
        # Positive control (static EPIC stellar parameters)
        ("Huber2016_EPIC_posctrl", "J/ApJS/224/2/table5", cone_30),
        # C5 & C0-C10 planet/EB catalogs (no C16 in these papers)
        ("Pope2016_C5_C6", "J/MNRAS/461/3399", cone_120),
        ("Barros2016_C1_C6", "J/A+A/594/A100", cone_120),
        ("Petigura2018_C0_C10", "J/AJ/155/21", cone_120),
        ("Mayo2018_C0_C10", "J/AJ/155/136", cone_120),
        ("Livingston2018_C0_C10", "J/AJ/156/277", cone_120),
        ("Kruse2019_C0_C8", "J/ApJS/244/11", cone_120),
        ("Zink2020_ScalingK2_II_C5", "J/AJ/159/154", cone_120),
        ("Dressing2017_K2Mdwarf", "J/AJ/154/207", cone_120),
        ("Dressing2019_K2Mdwarf", "J/AJ/158/87", cone_120),
        ("Adams2016_K2USP", "J/AJ/152/47", cone_120),
        ("Rizzuto2017_M44_C5", "J/AJ/154/224", cone_120),
        ("Libralato2016_M44_C5", "J/MNRAS/463/1780", cone_30),
        # C18-only catalog (no C16)
        ("deLeon2021_C18", "J/MNRAS/508/195", cone_120),
        # Multi-campaign planet/single-transit/rotation catalogs (C16 filtered out!)
        ("CastroGonzalez2022_K2OjOS", "J/MNRAS/509/1075", cone_120),
        ("CastroGonzalez2020_K2", "J/A+A/642/A121", cone_120),
        ("Zink2021_ScalingK2_IV_PCs_only", "J/AJ/162/259/table1", cone_120),
        ("Christiansen2022_ScalingK2_V", "J/AJ/163/244", cone_120),
        ("Dattilo2019_table1_C5", "J/AJ/157/169/table1", {**cone_120, "Camp": "5"}),
        ("Dattilo2019_table1_C18", "J/AJ/157/169/table1", {**cone_120, "Camp": "18"}),
        ("Dattilo2019_table3_TCE_C5", "J/AJ/157/169/table3", {**cone_120, "Camp": "5"}),
        ("Dattilo2019_table3_TCE_C18", "J/AJ/157/169/table3", {**cone_120, "Camp": "18"}),
        ("Dholakia2020_nonconsec_K2", "J/AJ/159/187", cone_120),
        ("LaCourse2019_K2_single", "J/AJ/157/84", cone_120),
        ("Incha2023_VSG_single", "J/MNRAS/523/3069", cone_120),
        ("Adams2021_K2USP", "J/PSJ/2/152", cone_120),
        ("ReinholdHekker2020_rot_C5", "J/A+A/635/A43/table2", {**cone_120, "C": "5"}),
        ("ReinholdHekker2020_rot_C18", "J/A+A/635/A43/table2", {**cone_120, "C": "18"}),
        ("HardegreeUllman2020_K2", "J/ApJS/247/28", cone_30),
        ("Ilin2021_K2flares", "J/A+A/645/A42", cone_120),
        ("Muirhead2018_CoolDwarf", "J/AJ/155/180", cone_30),
        ("Guerrero2021_TOI", "J/ApJS/254/39", cone_120),
        ("Olmschenk2021_TESS", "J/AJ/161/273", cone_120),
        ("Montalto2020_TESS", "J/MNRAS/498/1726", cone_120),
    ]

    for label, cat, params in catalogs:
        out["targeted_catalogs"][label] = vizier_query(cat, params, scrub_c16=True)
        r = out["targeted_catalogs"][label]
        if r.get("total_non_c16_rows", 0) > 0 or not r.get("ok"):
            print(f"  [cat] {label}: ok={r.get('ok')} rows={r.get('total_non_c16_rows', 0)} err={r.get('error')}", flush=True)

    # 2. Direct EPIC exact-ID queries on key K2 candidate catalogs (in case coordinates differ slightly or aren't indexed)
    direct_cats = [
        ("CastroGonzalez2022_K2OjOS_EPIC", "J/MNRAS/509/1075", {"EPIC": epic}),
        ("CastroGonzalez2020_EPIC", "J/A+A/642/A121", {"EPIC": epic}),
        ("Zink2021_table1_EPIC", "J/AJ/162/259/table1", {"EPIC": epic}),
        ("Zink2020_table1_EPIC", "J/AJ/159/154", {"EPIC": epic}),
        ("Kruse2019_EPIC", "J/ApJS/244/11", {"EPIC": epic}),
        ("Pope2016_EPIC", "J/MNRAS/461/3399", {"EPIC": epic}),
        ("Barros2016_EPIC", "J/A+A/594/A100", {"EPIC": epic}),
        ("Petigura2018_EPIC", "J/AJ/155/21", {"EPIC": epic}),
        ("Mayo2018_EPIC", "J/AJ/155/136", {"EPIC": epic}),
        ("Livingston2018_EPIC", "J/AJ/156/277", {"EPIC": epic}),
        ("deLeon2021_C18_EPIC", "J/MNRAS/508/195", {"EPIC": epic}),
        ("Dattilo2019_t3_C5_EPIC", "J/AJ/157/169/table3", {"EPIC": epic, "Camp": "5"}),
        ("Dattilo2019_t3_C18_EPIC", "J/AJ/157/169/table3", {"EPIC": epic, "Camp": "18"}),
        ("Incha2023_EPIC", "J/MNRAS/523/3069", {"EPIC": epic}),
        ("LaCourse2019_EPIC", "J/AJ/157/84", {"EPIC": epic}),
        ("Dholakia2020_EPIC", "J/AJ/159/187", {"EPIC": epic}),
        ("Christiansen2022_EPIC", "J/AJ/163/244", {"EPIC": epic}),
    ]
    for label, cat, params in direct_cats:
        out["direct_epic_queries"][label] = vizier_query(cat, params, scrub_c16=True)
        r = out["direct_epic_queries"][label]
        if r.get("total_non_c16_rows", 0) > 0 or not r.get("ok"):
            print(f"  [epic] {label}: ok={r.get('ok')} rows={r.get('total_non_c16_rows', 0)} err={r.get('error')}", flush=True)

    # 3. Broad VizieR keyword cones at 10" (filtering out banned C16 catalogs & C16 rows)
    for kw in ["K2", "exoplanet", "transit", "eclipsing", "TESS"]:
        q = {
            "-words": kw,
            "-c": f"{ra:.7f} {dec:+.7f}",
            "-c.rs": "10",
            "-out.add": "_r",
            "-out.max": "30",
        }
        host = "https://vizier.cfa.harvard.edu"
        url = f"{host}/viz-bin/asu-tsv?" + urllib.parse.urlencode(q)
        res = http_get_text(url, timeout=20)
        if res.get("ok"):
            tables = parse_vizier_tsv(res["text"])
            kept = []
            for t in tables:
                tname = t["table"] or ""
                if any(b in tname for b in BANNED_CATALOG_PREFIXES):
                    continue
                if re.search(r"Campaign\s*16|K2\s*C16", tname, re.I) and not re.search(r"C5|C18|Campaign\s*5|Campaign\s*18", tname, re.I):
                    continue
                rows = [r for r in t["rows"] if not is_c16_row(r)]
                if rows:
                    kept.append({"table": tname, "n_rows": len(rows), "rows": rows[:10]})
            out["keyword_cones_15arcsec"][kw] = {"ok": True, "host": host, "n_tables": len(kept), "tables": kept}
            print(f"  [kw] {kw}: {len(kept)} tables", flush=True)
        else:
            out["keyword_cones_15arcsec"][kw] = {"ok": False, "error": res.get("error")}
            print(f"  [kw] {kw}: ERR {res.get('error')}", flush=True)

    out_path = "bib187/data/03_vizier_k2_surveys_c16blind.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path}")

    # Compact console summary (NO C16 info ever printed!)
    print("=== TARGETED CATALOGS WITH NON-ZERO NON-C16 HITS ===")
    for k, v in out["targeted_catalogs"].items():
        if v.get("ok") and v.get("total_non_c16_rows", 0) > 0:
            print(f"  HIT {k}: {v['total_non_c16_rows']} rows -> {v['tables'][0]['rows'][:3]}")
        elif not v.get("ok"):
            print(f"  ERR {k}: {v.get('error')}")
    print("=== DIRECT EPIC QUERIES WITH NON-ZERO NON-C16 HITS ===")
    for k, v in out["direct_epic_queries"].items():
        if v.get("ok") and v.get("total_non_c16_rows", 0) > 0:
            print(f"  HIT {k}: {v['total_non_c16_rows']} rows -> {v['tables'][0]['rows'][:3]}")
    print("=== KEYWORD CONES (15 arcsec) ===")
    for kw, v in out["keyword_cones_15arcsec"].items():
        if v.get("ok"):
            print(f"  KW '{kw}': {v['n_tables']} tables -> {[t['table'] for t in v['tables'][:15]]}")
        else:
            print(f"  KW '{kw}': ERR {v.get('error')}")


if __name__ == "__main__":
    main()
