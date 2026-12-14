#!/usr/bin/env python3
"""
Metadata-only audit of:
1. Stellar rotation & spot-activity catalogs for KIC 11497958 / KOI-1422
   (McQuillan et al. 2013, Reinhold et al. 2013, Walkowicz & Basri 2013,
   Mazeh et al. 2015, Swift et al. 2015, Armstrong et al. 2016) — critical
   astrophysical confounders for TTVs near Prot ~ 35-36 d (cf. P_e = 34.14 d).
2. Strictly PRE-Q13 (Q1-Q12) TTV summary catalog membership for KOI-1422:
   Mazeh et al. (2013, ApJS 208, 16) table1 summary flags ONLY (NO individual
   transit times!).
3. Clean metadata-only summary of Coughlin et al. (2014) ephemeris matching
   for KIC 11497958 (extracted without saving the full 12,232-row table).
4. arXiv metadata for Krommydas & Scardigli (2025, arXiv:2307.06070),
   Schmitt et al. (2017, arXiv:1703.09229), Judkovsky et al. (2024, arXiv:2310.17319),
   Holczer et al. (2015, arXiv:1504.04028), Becker & Adams (2017, arXiv:1702.07714).
"""

import json
import os
import re
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone

OUT_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "raw")
os.makedirs(OUT_DIR, exist_ok=True)
HEADERS = {"User-Agent": "bib296-metadata-audit/1.0"}


def fetch_text(url, timeout=20):
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def parse_vizier_tsv(tsv_text):
    tables = []
    cur_res, cur_header, cur_rows, skip = None, None, [], 0
    for raw_ln in tsv_text.splitlines():
        if raw_ln.startswith("#RESOURCE="):
            if cur_header is not None:
                tables.append({"resource": cur_res, "columns": cur_header, "rows": cur_rows})
                cur_header, cur_rows = None, []
            cur_res = raw_ln.split("=", 1)[1].strip()
            continue
        if raw_ln.startswith("#") or not raw_ln.strip():
            continue
        parts = [p.strip() for p in raw_ln.split("\t")]
        if cur_header is None:
            cur_header = parts
            skip = 2
            continue
        if skip > 0:
            skip -= 1
            continue
        if len(parts) == len(cur_header):
            cur_rows.append(dict(zip(cur_header, parts)))
    if cur_header is not None:
        tables.append({"resource": cur_res, "columns": cur_header, "rows": cur_rows})
    return tables


def vizier_query(source, params):
    url = (
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source="
        + urllib.parse.quote(source)
        + "&"
        + params
    )
    return {"url": url, "tables": parse_vizier_tsv(fetch_text(url))}


def main():
    report = {"generated_utc": datetime.now(timezone.utc).isoformat()}

    # 1. Stellar rotation & activity catalogs + pre-Q13 Mazeh 2013 table1 summary ONLY
    coord = "286.5400278%20%2B49.4372614"
    viz_jobs = {
        "mcquillan2013_rot": ("J/ApJ/775/L11", "KIC=11497958"),
        "reinhold2013_rot": ("J/A+A/560/A4", "KIC=11497958"),
        "walkowicz2013_rot": ("J/MNRAS/436/1883", "KIC=11497958"),
        "mazeh2015_rot": ("J/ApJ/801/3", "KIC=11497958"),
        "armstrong2016_activity": ("J/MNRAS/455/3110", f"-c={coord}&-c.rs=5"),
        "mazeh2013_q1q12_summary_only": ("J/ApJS/208/16/table1", f"-c={coord}&-c.rs=5"),
        "coughlin2014_kic11497958": ("J/AJ/147/119", "KIC=11497958"),
        "berger2018_coord": ("J/ApJ/866/99", f"-c={coord}&-c.rs=5"),
        "berger2020_coord": ("J/AJ/159/280", f"-c={coord}&-c.rs=5"),
        "bovaird2013_coord": ("J/MNRAS/435/1126", f"-c={coord}&-c.rs=10"),
        "bovaird2015_coord": ("J/MNRAS/448/3608", f"-c={coord}&-c.rs=10"),
        "holczer2015_spots_coord": ("J/ApJ/807/170", f"-c={coord}&-c.rs=5"),
    }
    viz = {}
    for k, (src, params) in viz_jobs.items():
        try:
            viz[k] = vizier_query(src, params)
        except Exception as e:
            viz[k] = {"source": src, "error": str(e)[:250]}
    report["vizier_checks"] = viz

    # 2. Additional arXiv metadata
    ids = ["2307.06070", "1703.09229", "2310.17319", "1504.04028", "1702.07714", "1610.05298", "2001.02222"]
    u_ax = "http://export.arxiv.org/api/query?id_list=" + ",".join(ids)
    try:
        root = ET.fromstring(fetch_text(u_ax, timeout=25))
        ns = {"a": "http://www.w3.org/2005/Atom"}
        ax = []
        for e in root.findall("a:entry", ns):
            ax.append({
                "id": (e.findtext("a:id", "", ns) or "").split("/")[-1],
                "published": (e.findtext("a:published", "", ns) or "")[:10],
                "title": re.sub(r"\s+", " ", (e.findtext("a:title", "", ns) or "")).strip(),
                "authors": [a.findtext("a:name", "", ns) for a in e.findall("a:author", ns)][:5],
                "summary": re.sub(r"\s+", " ", (e.findtext("a:summary", "", ns) or "")).strip(),
            })
        report["arxiv_additional"] = ax
    except Exception as e:
        report["arxiv_additional"] = {"error": str(e)}

    out_path = os.path.join(OUT_DIR, "rotation_and_preq13_ttv.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2, sort_keys=True)
    print(f"Wrote {out_path} ({os.path.getsize(out_path)} bytes)")


if __name__ == "__main__":
    main()
