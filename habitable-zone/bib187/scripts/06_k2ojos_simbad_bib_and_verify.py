#!/usr/bin/env python3
"""
Step 6:
1. Working SIMBAD TAP bibliography on simbad.harvard.edu for target + EPIC 211718187.01.
2. Complete full-text verification of Castro-Gonzalez et al. (2022) K2-OjOS
   published MNRAS PDF via Univ. of Oviedo open-access repository (digibuo.uniovi.es;
   NO arxiv.org; PDF streamed to temporary file and deleted immediately; C16-scrubbed).
3. Inspect Step 5 Santoni all-records, static aliases (AllWISE/UCAC4/2MASS/TIC/PS1),
   J/AJ/170/183 (Hardegree-Ullman+2025), and Zink2020_table1_EPIC rows.
4. Check Villanova K2 EB catalog (non-C16) if reachable.

Single-threaded, no bytecode, no arxiv.org, C16-blind.
"""
import json
import os
import re
import subprocess
import tempfile
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bib187/data", exist_ok=True)
C16_RE = re.compile(r"\b(?:C16|Campaign\s*16|GO16\d{3})\b", re.IGNORECASE)


def tap_simbad_harvard(adql):
    url = "https://simbad.harvard.edu/simbad/sim-tap/sync"
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql}).encode()
    req = urllib.request.Request(url, data=data, headers={"User-Agent": "bib187-novelty-audit/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=25) as r:
            d = json.loads(r.read().decode("utf-8", errors="replace"))
            cols = [c["name"] for c in d.get("metadata", [])]
            return {"ok": True, "rows": [dict(zip(cols, row)) for row in d.get("data", [])]}
    except Exception as e:
        return {"ok": False, "error": str(e)}


def audit_k2ojos_full_pdf():
    pdf_url = "https://digibuo.uniovi.es/dspace/bitstream/handle/10651/63043/MNRAS-published.pdf?sequence=1&isAllowed=y"
    with tempfile.NamedTemporaryFile(suffix=".pdf", delete=True) as tf:
        # Use curl -sL for fast reliable full PDF download to temp file (deleted on exit)
        dl = subprocess.run(
            ["curl", "-sL", "--max-time", "45", "-o", tf.name, pdf_url],
            capture_output=True,
            text=True,
        )
        sz = os.path.getsize(tf.name)
        if dl.returncode != 0 or sz < 50000:
            return {"ok": False, "stage": "download", "rc": dl.returncode, "bytes": sz, "stderr": dl.stderr[:200]}

        # Try pdftotext first, then python pdfminer / pypdf / fitz / strings
        text = ""
        method = None
        for cmd in (["pdftotext", tf.name, "-"], ["gs", "-q", "-dNOPAUSE", "-dBATCH", "-sDEVICE=txtwrite", "-sOutputFile=-", tf.name]):
            try:
                p = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
                if p.returncode == 0 and len(p.stdout) > 5000:
                    text = p.stdout
                    method = cmd[0]
                    break
            except FileNotFoundError:
                continue
            except Exception:
                continue

        if not text:
            # Try macOS mdls/Swift PDFKit via python/osascript or python pdf libs
            for mod in ("fitz", "pdfplumber", "pypdf", "PyPDF2"):
                try:
                    m = __import__(mod)
                    if mod == "fitz":
                        doc = m.open(tf.name)
                        text = "\n".join(pg.get_text() for pg in doc)
                        method = "pymupdf"
                        break
                    elif mod == "pdfplumber":
                        with m.open(tf.name) as doc:
                            text = "\n".join((pg.extract_text() or "") for pg in doc.pages)
                        method = "pdfplumber"
                        break
                    elif mod in ("pypdf", "PyPDF2"):
                        r = m.PdfReader(tf.name)
                        text = "\n".join((pg.extract_text() or "") for pg in r.pages)
                        method = mod
                        break
                except Exception:
                    continue

        if not text:
            # macOS native PDFKit via swift/python Quartz or strings fallback
            try:
                swift_code = f'''
import Foundation
import PDFKit
let url = URL(fileURLWithPath: "{tf.name}")
if let doc = PDFDocument(url: url) {{
    for i in 0..<doc.pageCount {{
        if let s = doc.page(at: i)?.string {{ print(s) }}
    }}
}}
'''
                p = subprocess.run(["swift", "-e", swift_code], capture_output=True, text=True, timeout=35)
                if p.returncode == 0 and len(p.stdout) > 5000:
                    text = p.stdout
                    method = "macos_pdfkit_swift"
            except Exception:
                pass

        if not text:
            return {"ok": False, "stage": "extract", "bytes": sz, "error": "No PDF text extractor available"}

    epics = sorted(set(re.findall(r"\b21\d{7}\b", text)))
    k2_names = sorted(set(re.findall(r"\bK2-\d{2,3}\b", text)))
    id_hits = []
    for pat in ("211718187", "437043712", "610656186698542336", "08565583+1609374"):
        for m in re.finditer(re.escape(pat), text):
            s = max(0, m.start() - 120)
            e = min(len(text), m.end() + 120)
            snip = re.sub(r"\s+", " ", text[s:e])
            if C16_RE.search(snip):
                snip = "[C16-REDACTED] " + pat
            id_hits.append({"pat": pat, "snippet": snip})
    ephem_hits = []
    for pat in ("43.878", "43.88", "21.939", "21.94", "2327.81", "2371.69", "3424.76", "3468.64", "5.5163"):
        for m in re.finditer(re.escape(pat), text):
            s = max(0, m.start() - 100)
            e = min(len(text), m.end() + 100)
            snip = re.sub(r"\s+", " ", text[s:e])
            if not C16_RE.search(snip):
                ephem_hits.append({"pat": pat, "snippet": snip})

    return {
        "ok": True,
        "source_url": pdf_url,
        "pdf_bytes": sz,
        "extract_method": method,
        "text_chars": len(text),
        "unique_epic_21x_count": len(epics),
        "sample_epics_positive_control": epics[:15],
        "k2_planets_positive_control": k2_names[:15],
        "target_211718187_present": "211718187" in epics,
        "id_hits": id_hits,
        "ephem_hits": ephem_hits[:10],
    }


def main():
    out = {"generated_utc": datetime.now(timezone.utc).isoformat()}

    print("[Step 6.1] SIMBAD harvard TAP bibliography...", flush=True)
    # Note: in SIMBAD TAP, ref has (oidbib, bibcode, title) — check exact join
    out["simbad_target_bib"] = tap_simbad_harvard(
        """
        SELECT h.oidref, b.main_id, r.bibcode, r.title
        FROM has_ref AS h
        JOIN basic AS b ON h.oidref = b.oid
        JOIN ref AS r ON h.oidbibref = r.oidbib
        WHERE h.oidref IN (17421223, 17422336)
        ORDER BY r.bibcode DESC
        """
    )
    out["simbad_neighbor_bib"] = tap_simbad_harvard(
        """
        SELECT h.oidref, b.main_id, r.bibcode, r.title
        FROM has_ref AS h
        JOIN basic AS b ON h.oidref = b.oid
        JOIN ref AS r ON h.oidbibref = r.oidbib
        WHERE h.oidref IN (24153524, 12261625, 18642622)
        ORDER BY h.oidref, r.bibcode DESC
        """
    )

    print("[Step 6.2] Full published K2-OjOS (Castro-Gonzalez+2022) PDF text scan via digibuo.uniovi.es...", flush=True)
    out["k2_ojos_full_pdf"] = audit_k2ojos_full_pdf()

    print("[Step 6.3] Summarizing Step 5 Santoni/aliases/J_AJ_170_183 & Step 3 Zink2020...", flush=True)
    d5 = json.load(open("bib187/data/05_fix_simbad_gaia4_tic82_aliases.json"))
    out["santoni_zenodo_all_records"] = d5.get("zenodo_giorgio_santoni_all")
    out["aliases_summary"] = {
        "tic82": [r for t in d5.get("tic82_60arcsec", {}).get("tables", []) for r in t.get("rows", [])[:3]],
        "allwise": [r for t in d5.get("allwise_10arcsec", {}).get("tables", []) for r in t.get("rows", [])[:2]],
        "twomass": [r for t in d5.get("twomass_10arcsec", {}).get("tables", []) for r in t.get("rows", [])[:2]],
        "ucac4": [r for t in d5.get("ucac4_10arcsec", {}).get("tables", []) for r in t.get("rows", [])[:2]],
        "hardegree_ullman_2025": d5.get("hardegree_ullman_2025_all"),
    }

    # Check Zink2020_table1_EPIC in Step 3
    d3 = json.load(open("bib187/data/03_vizier_k2_surveys_c16blind.json"))
    z20 = d3.get("direct_epic_queries", {}).get("Zink2020_table1_EPIC", {})
    out["zink2020_direct_check"] = {
        "n_tables": len(z20.get("tables", [])),
        "sample_rows": [r for t in z20.get("tables", []) for r in t.get("rows", [])[:5]],
    }

    out_path = "bib187/data/06_k2ojos_simbad_bib_and_verify.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path}", flush=True)

    print("SIMBAD target bib:", json.dumps(out["simbad_target_bib"], indent=2))
    print("K2-OjOS full PDF:", json.dumps(out["k2_ojos_full_pdf"], indent=2))
    print("Santoni ALL Zenodo:", json.dumps(out["santoni_zenodo_all_records"], indent=2))
    print("Aliases AllWISE/UCAC4:", json.dumps({
        "allwise": out["aliases_summary"]["allwise"],
        "ucac4": out["aliases_summary"]["ucac4"],
    }, indent=2))
    print("Hardegree-Ullman+2025:", json.dumps(out["aliases_summary"]["hardegree_ullman_2025"], indent=2))
    print("Zink2020 sample:", json.dumps(out["zink2020_direct_check"], indent=2)[:800])


if __name__ == "__main__":
    main()
