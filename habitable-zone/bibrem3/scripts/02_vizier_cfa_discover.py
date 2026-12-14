#!/usr/bin/env python3
"""
Step 2: Targeted VizieR CfA catalog discovery (table presence ONLY via
`-out=_r,_tabname`, zero scientific/timing/quarter/RV/spectral columns fetched).

- Uses ONLY https://vizier.cfa.harvard.edu/viz-bin/asu-tsv
- Also queries VizieR CfA with `-words=Kepler` + `-c=<coord>` + `-out=_r,_tabname`
  so we catch ANY additional Kepler VizieR catalogs we didn't explicitly list!
- Pace <= 1 req/s (1.25s between requests).
"""
import json
import os
import time
import urllib.parse
import urllib.request

RAW_DIR = os.path.join("bibrem3", "raw")
VIZIER_CFA = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
HEADERS = {"User-Agent": "static-audit-bibrem3/1.0 (static metadata only)"}

BATCHES = {
    "batch1_astro_gaia_stellar": [
        "I/355/gaiadr3",
        "I/358/vclassre",
        "IV/39/tic82",
        "J/MNRAS/506/2269",
        "J/A+A/657/A7",
        "V/133/kic",
        "J/ApJS/211/2",
        "J/ApJS/229/30",
        "J/ApJ/866/99",
        "J/AJ/159/280",
        "J/AJ/160/108",
        "B/vsx/vsx",
    ],
    "batch2_koi_validation": [
        "J/ApJS/235/38",
        "J/ApJS/224/12",
        "J/ApJS/217/31",
        "J/ApJS/217/16",
        "J/ApJS/210/19",
        "J/ApJS/204/24",
        "J/ApJ/784/45",
        "J/ApJ/822/86",
        "J/ApJ/926/120",
        "J/AJ/155/94",
    ],
    "batch3_single_alt_eb_artifact": [
        "J/AJ/152/206",
        "J/ApJ/822/2",
        "J/AJ/157/218",
        "J/AJ/157/248",
        "J/ApJ/815/127",
        "J/AJ/159/248",
        "J/AJ/159/124",
        "J/MNRAS/429/2001",
        "J/A+A/555/A58",
        "J/AJ/147/119",
        "J/AJ/151/68",
        "J/MNRAS/469/3802",
    ],
    "batch4_rot_var_imaging_limits": [
        "J/ApJS/211/24",
        "J/ApJS/244/21",
        "J/ApJS/255/17",
        "J/ApJ/801/3",
        "J/A+A/560/A4",
        "J/A+A/635/A43",
        "J/A+A/529/A89",
        "J/AJ/153/71",
        "J/AJ/153/66",
        "J/AJ/155/161",
        "J/AJ/156/83",
        "J/AJ/152/8",
        "J/ApJ/791/35",
        "J/AJ/152/18",
        "J/AJ/153/117",
    ],
}

total_bytes = 0
last_req = 0.0


def fetch_vizier(params: dict) -> tuple[str, int]:
    global total_bytes, last_req
    now = time.time()
    wait = 1.25 - (now - last_req)
    if wait > 0:
        time.sleep(wait)
    qs = urllib.parse.urlencode(params)
    url = f"{VIZIER_CFA}?{qs}"
    req = urllib.request.Request(url, headers=HEADERS)
    last_req = time.time()
    with urllib.request.urlopen(req, timeout=45) as resp:
        raw = resp.read()
        total_bytes += len(raw)
        return raw.decode("utf-8", errors="replace"), len(raw)


def parse_tsv_tables(tsv_text: str) -> list[dict]:
    """Parse VizieR asu-tsv blocks where columns are _r and _tabname (or #Table header)."""
    hits = []
    cur_res = ""
    cur_title = ""
    cur_table_hdr = ""
    cols = None
    seen_dashes = False
    for line in tsv_text.splitlines():
        if line.startswith("#RESOURCE="):
            cur_res = line.split("=", 1)[1].strip()
            cur_title = ""
            cur_table_hdr = ""
            cols = None
            seen_dashes = False
        elif line.startswith("#Title:"):
            cur_title = line.split(":", 1)[1].strip()
        elif line.startswith("#Name:"):
            val = line.split(":", 1)[1].strip()
            if not val.startswith("VizieR("):
                cur_table_hdr = val
        elif line.startswith("#Table"):
            cols = None
            seen_dashes = False
        elif line.startswith("#"):
            continue
        elif not line.strip():
            cols = None
            seen_dashes = False
        else:
            parts = [p.strip() for p in line.split("\t")]
            if cols is None:
                cols = parts
                seen_dashes = False
            elif not seen_dashes:
                if all(set(p) <= set("-") and len(p) >= 2 for p in parts if p):
                    seen_dashes = True
                # else it's the units line, skip
            else:
                row = dict(zip(cols, parts))
                tab = row.get("_tabname") or cur_table_hdr or cur_res
                sep = row.get("_r")
                try:
                    sep = float(sep)
                except (TypeError, ValueError):
                    pass
                hits.append({
                    "table": tab,
                    "title": cur_title,
                    "sep_arcsec": sep,
                })
    return hits


def main():
    with open(os.path.join(RAW_DIR, "simbad_cfa_receipt.json"), "r", encoding="utf-8") as f:
        simbad = json.load(f)

    out = {
        "endpoint": VIZIER_CFA,
        "policy": "VizieR CfA presence check with -out=_r,_tabname ONLY (zero scientific data columns fetched)",
        "batches": BATCHES,
        "targets": {},
        "total_bytes": 0,
    }

    for label, tdata in simbad["targets"].items():
        b = tdata["basic"][0]
        coord = f"{b['ra']:.7f} {b['dec']:+.7f}"
        by_table = {}
        errors = []
        # 1. Curated batches
        for bname, cats in BATCHES.items():
            params = {
                "-source": ",".join(cats),
                "-c": coord,
                "-c.rs": "5",
                "-out": "_r,_tabname",
                "-out.max": "50",
            }
            try:
                txt, nb = fetch_vizier(params)
                for h in parse_tsv_tables(txt):
                    h["source_query"] = bname
                    tkey = h["table"]
                    if tkey not in by_table:
                        by_table[tkey] = h
            except Exception as e:
                errors.append(f"{bname}: {e}")

        # 2. Keyword-scoped discovery: `-words=Kepler` within 3" (returns ONLY _r, _tabname, #Title!)
        for kw in ["Kepler", "KOI"]:
            params = {
                "-words": kw,
                "-c": coord,
                "-c.rs": "3",
                "-out": "_r,_tabname",
                "-out.max": "2",
            }
            try:
                txt, nb = fetch_vizier(params)
                for h in parse_tsv_tables(txt):
                    h["source_query"] = f"words:{kw}"
                    tkey = h["table"]
                    if tkey not in by_table:
                        by_table[tkey] = h
            except Exception as e:
                errors.append(f"words:{kw}: {e}")

        hits_list = sorted(by_table.values(), key=lambda x: x["table"])
        out["targets"][label] = {
            "coord": coord,
            "table_count": len(hits_list),
            "hits": hits_list,
            "errors": errors,
        }
        print(f"=== {label} ({len(hits_list)} tables matched) ===")
        for h in hits_list:
            print(f"  {h['table']:30s} sep={str(h['sep_arcsec']):6s} | {h['title'][:65]}")
        if errors:
            print("  errors:", errors)

    out["total_bytes"] = total_bytes
    out_path = os.path.join(RAW_DIR, "vizier_cfa_inventory.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path} ({total_bytes} bytes)")


if __name__ == "__main__":
    main()
