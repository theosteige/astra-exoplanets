#!/usr/bin/env python3
"""
Step 5A: Programmatic Prior-Art & Novelty Audit (zero lightcurves / zero flux!):
  - NASA Exoplanet Archive (pscomppars Dec 2026)
  - Raw ExoFOP-TESS JSON (TOI, CTOI, files, tags, imaging/spec notes)
  - H Company zenodo.24033274 (cached live JSON)
  - arXiv API literature search (all aliases)
Saves complete JSON + summary CSV under ./rv_south/prior_art/.
"""

import json
import time
import urllib.parse
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(".").resolve()
PA_DIR = ROOT / "rv_south" / "prior_art"
PA_DIR.mkdir(parents=True, exist_ok=True)
NEA_PATH = ROOT / "rv_south" / "catalog" / "nea_pscomppars_2026.parquet"
ZENODO_PATH = PA_DIR / "zenodo_24033274.json"

TARGETS = [
    {"name": "GJ3618", "aliases": ["GJ 3618", "LHS 288", "L 143-23", "LTT 3946"], "exofop_query": "LHS 288", "P_cand": 6.3521},
    {"name": "GJ581", "aliases": ["GJ 581", "Gl 581", "Gliese 581", "BD-07 4003"], "exofop_query": "GJ 581", "P_cand": 46.9408},
    {"name": "GJ643", "aliases": ["GJ 643", "Gl 643", "LHS 448", "Wolf 629"], "exofop_query": "GJ 643", "P_cand": 21.4306},
    {"name": "GJ3737", "aliases": ["GJ 3737", "LHS 337", "L 399-68"], "exofop_query": "GJ 3737", "P_cand": 23.6935},
]


def query_exofop(qname: str):
    url = f"https://exofop.ipac.caltech.edu/tess/target.php?id={urllib.parse.quote(qname)}&json"
    try:
        r = requests.get(url, timeout=30)
        if r.status_code != 200:
            return {"status": r.status_code, "error": r.text[:200]}
        d = r.json()
        return {
            "status": 200,
            "tic_id": d.get("basic_info", {}).get("tic_id"),
            "tois": d.get("tois", []),
            "ctois": d.get("ctois", []),
            "n_files": len(d.get("files", [])),
            "file_types": sorted(set(str(f.get("type", "")) for f in d.get("files", []))),
            "n_tags": len(d.get("tags", [])),
            "tags": [t.get("tag") for t in d.get("tags", [])][:20],
            "n_imaging": len(d.get("imaging", [])),
            "n_spec": len(d.get("spectroscopy", [])),
            "notes": d.get("notes", [])[:10],
        }
    except Exception as e:
        return {"status": -1, "error": str(e)}


def query_arxiv(aliases: list):
    q = " OR ".join(f'all:"{a}"' for a in aliases[:3])
    url = f"http://export.arxiv.org/api/query?search_query=({urllib.parse.quote(q)})+AND+(all:planet+OR+all:radial+velocity+OR+all:NIRPS+OR+all:HARPS)&max_results=15&sortBy=submittedDate&sortOrder=descending"
    try:
        r = requests.get(url, timeout=30)
        if r.status_code != 200:
            return [{"error": f"HTTP {r.status_code}"}]
        root = ET.fromstring(r.text)
        ns = {"a": "http://www.w3.org/2005/Atom"}
        papers = []
        for entry in root.findall("a:entry", ns):
            title = " ".join((entry.find("a:title", ns).text or "").split())
            pub = (entry.find("a:published", ns).text or "")[:10]
            aid = (entry.find("a:id", ns).text or "").split("/")[-1]
            papers.append({"id": aid, "date": pub, "title": title})
        return papers
    except Exception as e:
        return [{"error": str(e)}]


def main():
    nea = pd.read_parquet(NEA_PATH)
    zen = json.loads(ZENODO_PATH.read_text()) if ZENODO_PATH.exists() else {}
    zen_desc = str(zen.get("metadata", {}).get("description", ""))

    results = []
    summary_rows = []
    for t in TARGETS:
        print(f"=== Prior-art audit: {t['name']} ({', '.join(t['aliases'])}) ===", flush=True)
        # 1. NEA
        m_nea = nea["hostname"].str.lower().isin([a.lower() for a in t["aliases"]])
        nea_rows = nea[m_nea][["pl_name", "pl_orbper", "pl_bmasse", "discoverymethod", "disc_year"]].to_dict(orient="records")
        # 2. Raw ExoFOP JSON
        ef = query_exofop(t["exofop_query"])
        time.sleep(0.8)
        # 3. Zenodo 24033274
        in_zen = any(a.lower() in zen_desc.lower() for a in t["aliases"])
        # 4. arXiv
        papers = query_arxiv(t["aliases"])
        time.sleep(1.0)

        rec = {
            "target": t["name"],
            "aliases": t["aliases"],
            "P_cand_d": t["P_cand"],
            "audited_utc": datetime.now(timezone.utc).isoformat(),
            "nea_planets": nea_rows,
            "exofop": ef,
            "in_zenodo_24033274": in_zen,
            "arxiv_papers": papers,
        }
        results.append(rec)
        summary_rows.append({
            "target": t["name"],
            "P_cand_d": t["P_cand"],
            "tic_id": ef.get("tic_id"),
            "nea_n_planets": len(nea_rows),
            "exofop_n_tois": len(ef.get("tois", [])) if isinstance(ef.get("tois"), list) else -1,
            "exofop_n_ctois": len(ef.get("ctois", [])) if isinstance(ef.get("ctois"), list) else -1,
            "exofop_n_files": ef.get("n_files", -1),
            "exofop_n_tags": ef.get("n_tags", -1),
            "in_zenodo_24033274": in_zen,
            "n_arxiv_hits": len(papers),
            "latest_arxiv": papers[0]["title"][:80] if papers and "title" in papers[0] else "",
        })
        print(f"  TIC={ef.get('tic_id')} | NEA={len(nea_rows)} | ExoFOP TOI={len(ef.get('tois',[]))} CTOI={len(ef.get('ctois',[]))} files={ef.get('n_files')} tags={ef.get('n_tags')} | Zenodo={in_zen} | arXiv={len(papers)}")
        for p in papers[:4]:
            if "title" in p:
                print(f"    arXiv {p['date']} [{p['id']}]: {p['title']}")

    (PA_DIR / "prior_art_audit.json").write_text(json.dumps(results, indent=2))
    pd.DataFrame(summary_rows).to_csv(PA_DIR / "prior_art_summary.csv", index=False)
    print("\nSaved rv_south/prior_art/prior_art_audit.json and prior_art_summary.csv")


if __name__ == "__main__":
    main()
