#!/usr/bin/env python3
"""Step 6b: Final targeted CfA VizieR receipts — Morton+16 table6 FPP (numeric KOI=3412.01),
Ziegler+17 companion tables (table4-7) 0-hit check, Thompson+18 table8 DR25 ephem-match FP 0-hit check,
and print full error bars & units from Berger+20, Mathur+17, Petigura+22, Santos+21.
"""
import json
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

OUT_DIR = Path("./bib1492/raw")
VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
USER_AGENT = "bib1492-static-audit/1.0 (paced single-worker)"


def parse_asu_tsv(text: str) -> dict:
    tables = {}
    cur_table = None
    tbl_idx = 0
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith("#Table ") or line.startswith("#TABLE="):
            cur_table = line.split("=", 1)[1].strip() if "=" in line else line[7:].strip().split()[0]
        elif not line.startswith("#") and line.strip():
            cols = [c.strip() for c in line.split("\t")]
            units = [u.strip() for u in lines[i + 1].split("\t")] if i + 1 < len(lines) and not lines[i + 1].startswith("#") else []
            j = i + 2
            if j < len(lines) and set(lines[j].replace("\t", "").strip()) <= {"-", " "}:
                j += 1
            rows = []
            while j < len(lines) and lines[j].strip() and not lines[j].startswith("#"):
                vals = [v.strip() for v in lines[j].split("\t")]
                if len(vals) < len(cols):
                    vals += [""] * (len(cols) - len(vals))
                rows.append(dict(zip(cols, vals)))
                j += 1
            tkey = cur_table if cur_table and cur_table not in tables else f"{cur_table or 'table'}_{tbl_idx}"
            tbl_idx += 1
            tables[tkey] = {"columns": cols, "units": units, "rows": rows}
            cur_table = None
            i = j
            continue
        i += 1
    return tables


def viz_query(params: dict, label: str, receipts: list) -> dict:
    url = f"{VIZIER_ASU}?{urllib.parse.urlencode(params, doseq=True)}"
    assert urllib.parse.urlparse(url).hostname == "vizier.cfa.harvard.edu"
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    t0 = time.time()
    ts = datetime.now(timezone.utc).isoformat()
    with urllib.request.urlopen(req, timeout=30) as resp:
        status = resp.status
        raw = resp.read().decode("utf-8", errors="replace")
    tables = parse_asu_tsv(raw)
    comments = [ln for ln in raw.splitlines() if ln.startswith("#Column") or ln.startswith("#Table") or ln.startswith("#Title")]
    receipts.append({
        "label": label,
        "url": url,
        "timestamp_utc": ts,
        "http_status": status,
        "elapsed_s": round(time.time() - t0, 3),
        "nrows": sum(len(t["rows"]) for t in tables.values()),
    })
    time.sleep(0.45)
    return {"tables": tables, "comments": comments}


def main():
    receipts = []
    out = {}
    for key, params in [
        ("morton2016_t6_fpp", {"-source": "J/ApJ/822/86/table6", "KOI": "3412.01", "-out.all": "1", "-out.max": "5"}),
        ("morton2016_t3_hz", {"-source": "J/ApJ/822/86/table3", "KOI": "3412.01", "-out.max": "5"}),
        ("ziegler2017_comp_t4_t7", {"-source": "J/AJ/153/66/table4,J/AJ/153/66/table5,J/AJ/153/66/table6,J/AJ/153/66/table7", "KOI": "*3412*", "-out.max": "5"}),
        ("thompson2018_t8_ephem_fp", {"-source": "J/ApJS/235/38/table8", "KIC": "5780930", "-out.max": "5"}),
        ("thompson2018_t7_hz", {"-source": "J/ApJS/235/38/table7", "KIC": "5780930", "-out.max": "5"}),
        ("gaia_dr3_varisum_src", {"-source": "I/358/varisum", "Source": "2102111102390564864", "-out.max": "5"}),
    ]:
        out[key] = viz_query(params, f"viz_{key}", receipts)
        print(f"  {key:26s}: nrows={sum(len(t['rows']) for t in out[key]['tables'].values())}")
        for t, td in out[key]["tables"].items():
            for r in td["rows"]:
                print("   ", t, {ck: cv for ck, cv in r.items() if cv != ""})

    out_path = OUT_DIR / "step6b_final_receipts.json"
    out_path.write_text(json.dumps({"receipts": receipts, "data": out}, indent=2), encoding="utf-8")

    # Also print full error bars & units from step6_meta_verify.json
    s6 = json.load(open(OUT_DIR / "step6_meta_verify.json"))["data"]["viz"]
    print("\n--- Full Berger+20 table2 ---")
    for t, td in s6["berger2020_t2_full"]["tables"].items():
        print("units:", dict(zip(td["columns"], td["units"])))
        print("row:", {k: v for k, v in td["rows"][0].items() if v != ""})
    print("\n--- Full Mathur+17 DR25 ---")
    for t, td in s6["mathur2017_full"]["tables"].items():
        print("units:", dict(zip(td["columns"], td["units"])))
        print("row:", {k: v for k, v in td["rows"][0].items() if v != ""})
    print("\n--- Petigura+22 table1 units ---")
    for t, td in s6["petigura2022_t1_meta"]["tables"].items():
        print("units:", dict(zip(td["columns"], td["units"])))
    print("\n--- Santos+21 flag comments ---")
    for c in s6["santos2021_meta"]["comments"]:
        if any(w in c for w in ["flag", "KCat", "Sph"]):
            print(" ", c)


if __name__ == "__main__":
    main()
