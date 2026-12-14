#!/usr/bin/env python3
"""Step 6: Verify exact VizieR CfA column definitions, full error-bar columns (-out.all=1),
Morton+16 FPP, Thompson+18 DR25 KOI, Armstrong+21, Coughlin+14 table list,
Petigura+22 SB2/CXM/prov polarity, and Zooniverse Talk /searches on project-26 (Kepler PH).

Strictly vizier.cfa.harvard.edu and talk.zooniverse.org only.
"""
import json
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

OUT_DIR = Path("./bib1492/raw")
VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
ALLOWED_HOSTS = {"vizier.cfa.harvard.edu", "talk.zooniverse.org"}
USER_AGENT = "bib1492-static-audit/1.0 (paced single-worker)"

RA0 = 288.59712428133
DEC0 = 41.03644654033
COORD = f"{RA0:.8f}+{DEC0:.8f}"
KIC_ID = "5780930"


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
        elif line.startswith("#Name:"):
            cur_table = line.split(":", 1)[1].strip()
        elif not line.startswith("#") and line.strip():
            cols = [c.strip() for c in line.split("\t")]
            units = []
            if i + 1 < len(lines) and not lines[i + 1].startswith("#"):
                units = [u.strip() for u in lines[i + 1].split("\t")]
            j = i + 2
            if j < len(lines) and set(lines[j].replace("\t", "").strip()) <= {"-", " "}:
                j += 1
            rows = []
            while j < len(lines) and lines[j].strip() and not lines[j].startswith("#"):
                vals = [v.strip() for v in lines[j].split("\t")]
                if len(vals) < len(cols):
                    vals += [""] * (len(cols) - len(vals))
                row = {c: v for c, v in zip(cols, vals) if not any(b in c.lower() for b in ("rv", "radvel", "vrad", "vbroad", "grvs"))}
                rows.append(row)
                j += 1
            safe_cols = [c for c in cols if not any(b in c.lower() for b in ("rv", "radvel", "vrad", "vbroad", "grvs"))]
            tkey = cur_table if cur_table and cur_table not in tables else f"{cur_table or 'table'}_{tbl_idx}"
            tbl_idx += 1
            tables[tkey] = {"columns": safe_cols, "units": units, "rows": rows}
            cur_table = None
            i = j
            continue
        i += 1
    return tables


def viz_query(params: dict, label: str, receipts: list) -> dict:
    qs = urllib.parse.urlencode(params, doseq=True)
    url = f"{VIZIER_ASU}?{qs}"
    assert urllib.parse.urlparse(url).hostname in ALLOWED_HOSTS
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    t0 = time.time()
    ts = datetime.now(timezone.utc).isoformat()
    try:
        with urllib.request.urlopen(req, timeout=45) as resp:
            status = resp.status
            raw = resp.read().decode("utf-8", errors="replace")
    except Exception as e:
        receipts.append({"label": label, "url": url, "timestamp_utc": ts, "error": str(e)})
        time.sleep(0.45)
        return {"error": str(e), "tables": {}, "comments": []}
    tables = parse_asu_tsv(raw)
    comments = [ln for ln in raw.splitlines() if ln.startswith("#Column") or ln.startswith("#Table") or ln.startswith("#Title") or ln.startswith("#Note")]
    receipts.append({
        "label": label,
        "url": url,
        "timestamp_utc": ts,
        "http_status": status,
        "elapsed_s": round(time.time() - t0, 3),
        "ntables": len(tables),
        "nrows": sum(len(t["rows"]) for t in tables.values()),
    })
    time.sleep(0.45)
    return {"tables": tables, "comments": comments}


def main():
    receipts = []
    out = {"viz": {}, "zooniverse_searches": {}}

    queries = [
        # Full columns + #Column metadata for Petigura+22 CKS X (verify SB2, CXM, prov, Samp!)
        ("petigura2022_t1_meta", {"-source": "J/AJ/163/179/table1", "-c": COORD, "-c.rs": "5", "-out.all": "1", "-out.max": "5"}),
        ("petigura2022_t1_sample", {"-source": "J/AJ/163/179/table1", "-out": "KOI,Teff,prov,SB2,CXM", "-out.max": "15"}),
        # Ziegler+17 Table 9 metadata + check companion tables (table4/5/6/7)
        ("ziegler2017_t9_meta", {"-source": "J/AJ/153/66/table9", "-c": COORD, "-c.rs": "5", "-out.all": "1", "-out.max": "5"}),
        ("ziegler2017_tables", {"-source": "J/AJ/153/66", "-out.max": "1"}),
        # Furlan+17 full columns + metadata
        ("furlan2017_t2_meta", {"-source": "J/AJ/153/71/table2", "-c": COORD, "-c.rs": "5", "-out.all": "1", "-out.max": "5"}),
        ("furlan2017_t3_meta", {"-source": "J/AJ/153/71/table3", "KIC": KIC_ID, "-out.all": "1", "-out.max": "5"}),
        # Coughlin+14 table list + verify absence from false-positive tables
        ("coughlin2014_tables", {"-source": "J/AJ/147/119", "-out.max": "1"}),
        ("coughlin2014_t2_check", {"-source": "J/AJ/147/119/table2", "KIC": KIC_ID, "-out.max": "5"}),
        ("coughlin2014_t3_check", {"-source": "J/AJ/147/119/table3", "KIC": KIC_ID, "-out.max": "5"}),
        # Santos+21 full columns + metadata
        ("santos2021_meta", {"-source": "J/ApJS/255/17", "KIC": KIC_ID, "-out.all": "1", "-out.max": "5"}),
        # Berger+20 GKSPC table2 full columns (error bars!)
        ("berger2020_t2_full", {"-source": "J/AJ/159/280/table2", "KIC": KIC_ID, "-out.all": "1", "-out.max": "5"}),
        # Mathur+17 DR25 full columns (error bars & provenance!)
        ("mathur2017_full", {"-source": "J/ApJS/229/30/catalog", "-c": COORD, "-c.rs": "5", "-out.all": "1", "-out.max": "5"}),
        # Morton+16 table list + FPP row for KOI-3412.01
        ("morton2016_tables", {"-source": "J/ApJ/822/86", "-out.max": "1"}),
        ("morton2016_t7_check", {"-source": "J/ApJ/822/86/table7", "KOI": "K03412.01", "-out.all": "1", "-out.max": "5"}),
        ("morton2016_t7_check2", {"-source": "J/ApJ/822/86/table7", "KOI": "3412.01", "-out.all": "1", "-out.max": "5"}),
        # Thompson+18 DR25 KOI table discovery + query
        ("thompson2018_tables", {"-source": "J/ApJS/235/38", "-out.max": "1"}),
        # Armstrong+21 table discovery + query
        ("armstrong2021_tables", {"-source": "J/MNRAS/504/5327", "-out.max": "1"}),
        ("armstrong2021_k03412", {"-source": "J/MNRAS/504/5327", "KOI": "K03412.01", "-out.max": "5"}),
    ]

    for key, qparams in queries:
        res = viz_query(qparams, f"viz_{key}", receipts)
        out["viz"][key] = res
        print(f"  {key:26s}: tables={list(res['tables'].keys())} nrows={sum(len(t['rows']) for t in res['tables'].values())}")

    # Zooniverse Talk /searches strictly on project-26 (2010 Kepler Planet Hunters)
    for qterm in ["5780930", "3412", "Kepler-1492"]:
        url = "https://talk.zooniverse.org/searches?" + urllib.parse.urlencode({
            "section": "project-26",
            "query": qterm,
            "page_size": 10,
        })
        assert urllib.parse.urlparse(url).hostname in ALLOWED_HOSTS
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Accept": "application/vnd.api+json; version=1"})
        ts = datetime.now(timezone.utc).isoformat()
        t0 = time.time()
        try:
            with urllib.request.urlopen(req, timeout=20) as resp:
                status = resp.status
                raw = resp.read().decode("utf-8", errors="replace")
            obj = json.loads(raw)
            searches = obj.get("searches", [])
            out["zooniverse_searches"][f"project-26:{qterm}"] = {"count": len(searches), "meta": obj.get("meta", {}), "hits": searches[:5]}
            receipts.append({"label": f"zooniverse_search_p26_{qterm}", "url": url, "timestamp_utc": ts, "http_status": status, "elapsed_s": round(time.time() - t0, 3), "nrows": len(searches)})
            print(f"  Zooniverse /searches project-26 q={qterm}: {len(searches)} hit(s)")
        except Exception as e:
            out["zooniverse_searches"][f"project-26:{qterm}"] = {"error": str(e)}
            receipts.append({"label": f"zooniverse_search_p26_{qterm}", "url": url, "timestamp_utc": ts, "error": str(e)})
            print(f"  Zooniverse /searches project-26 q={qterm}: ERR {e}")
        time.sleep(0.5)

    out_path = OUT_DIR / "step6_meta_verify.json"
    out_path.write_text(json.dumps({"receipts": receipts, "data": out}, indent=2), encoding="utf-8")
    print(f"\nSaved {out_path} ({out_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
