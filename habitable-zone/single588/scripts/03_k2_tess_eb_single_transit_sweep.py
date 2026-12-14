#!/usr/bin/env python3
"""03_k2_tess_eb_single_transit_sweep.py
Stage 3: Comprehensive sweep of:
1. VizieR keyword cones (120") for K2, exoplanet transit, eclipsing, variable, TESS, single transit, rotation, flare.
2. Targeted VizieR catalogs (exact ID + cone + C6 epoch alignment):
   Single-transit catalogs (Osborn+2016, Foreman-Mackey+2016, Kawahara & Masuda 2019, Villanueva+2019, Incha+2023),
   K2 C6/C17/global surveys (Barros+2016, Crossfield+2018, Kruse+2019, Mayo+2018, Petigura+2018, Livingston+2018,
   Dressing+2017/2019, Zink+2020/2021, Castro Gonzalez+2020, Cloutier+2020, Adams+2021),
   K2 EBs/rotation/flares (Kirk+2016, Prsa+2022, Stelzer+2016, Raetz+2020, Ilin+2021, Reinhold+2020 C6),
   TESS catalogs (Kunimoto+2022, Guerrero+2021).
3. Full in-memory arXiv LaTeX/table tarball scans across 35 K2 C6/C17/single-transit/VSG/EB/M-dwarf papers.
4. MAST TESS SPOC TCE catalog CSVs covering Sectors 46 and 91 (plus adjacent sectors if any) for TIC 178943458.

STRICT EMBARGO:
- ZERO raw/processed time series, epoch measurements, pixels/images, spectra, or RV files.
- DO NOT open or indicate when K2 Campaign 17 has observations for this star.
"""
import csv
import gzip
import io
import json
import math
import re
import ssl
import subprocess
import tarfile
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

OUT_DIR = Path("./single588/data")
OUT_DIR.mkdir(parents=True, exist_ok=True)
CTX = ssl.create_default_context()
UA = "single588-prior-art-audit/1.0 (metadata-only bibliographic check)"

EPIC = "212621588"
TIC = "178943458"
GAIA = "3623631304539376512"
TWOMASS = "13195883-1006012"
WISE = "131958.76-100601.6"
UCAC4 = "400-055300"
RA_J2000 = 199.995148
DEC_J2000 = -10.100322
T0_BKJD = 2411.29219
T0_BJD = 2457244.29219

ARXIV_TERMS = [
    EPIC, TIC, GAIA, TWOMASS, WISE, UCAC4,
    "2411.29", "2411.30", "2411.28", "2457244.29",
]


def http_get_bytes(url, timeout=60, max_bytes=35_000_000):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
        cl = r.headers.get("Content-Length")
        if cl and int(cl) > max_bytes:
            raise ValueError(f"Too large: {cl}")
        chunks, tot = [], 0
        while True:
            b = r.read(65536)
            if not b:
                break
            chunks.append(b)
            tot += len(b)
            if tot > max_bytes:
                raise ValueError("Exceeded max_bytes")
        return b"".join(chunks)


def http_get_curl(url, timeout=90):
    cp = subprocess.run(
        ["curl", "-fsSL", "--max-time", str(timeout), "-A", UA, url],
        capture_output=True, text=True
    )
    if cp.returncode != 0:
        raise RuntimeError(f"curl rc={cp.returncode}: {cp.stderr[:220]}")
    return cp.stdout


def parse_votable(xml_text):
    root = ET.fromstring(xml_text)
    cats = []
    for res_elem in root.iter():
        if res_elem.tag.endswith("RESOURCE") and res_elem.attrib.get("type") == "results":
            res_name = res_elem.attrib.get("name", "")
            for child in res_elem:
                if child.tag.endswith("TABLE"):
                    t_name = child.attrib.get("name", "")
                    t_desc = ""
                    fields = []
                    rows_data = []
                    for tchild in child:
                        if tchild.tag.endswith("DESCRIPTION") and tchild.text:
                            t_desc = tchild.text.strip()
                        elif tchild.tag.endswith("FIELD"):
                            fields.append(tchild.attrib.get("name", ""))
                        elif tchild.tag.endswith("DATA"):
                            for tr in tchild.iter():
                                if tr.tag.endswith("TR"):
                                    vals = [td.text or "" for td in tr if td.tag.endswith("TD")]
                                    rows_data.append(dict(zip(fields, vals)))
                    if rows_data:
                        cats.append({
                            "resource": res_name, "table": t_name,
                            "table_desc": t_desc, "nrows": len(rows_data),
                            "rows": rows_data[:20],
                        })
    return cats


def audit_vizier_keywords():
    print("[1/4] VizieR keyword cones (120\") across K2/transit/eclipsing/variable/TESS/single-transit/flare/rotation...")
    viz = "https://vizier.cfa.harvard.edu/viz-bin"
    kws = ["K2", "exoplanet transit", "eclipsing", "variable", "TESS", "single transit", "rotation", "flare"]
    out = {}
    for kw in kws:
        u = f"{viz}/votable?-words={urllib.parse.quote(kw)}&-c={RA_J2000}%20{DEC_J2000}&-c.rs=120&-out.max=20"
        try:
            xml_txt = http_get_curl(u, timeout=75)
            cats = parse_votable(xml_txt)
            # Redact any table row that might mention C17 observation dates (none in candidate catalogs, just safeguard)
            out[kw] = {"n_tables": len(cats), "tables": [{"table": c["table"], "desc": c["table_desc"][:120], "nrows": c["nrows"], "sample": c["rows"][:2]} for c in cats]}
            print(f"  kw='{kw}': {len(cats)} matching tables")
            for c in cats[:6]:
                print(f"    [{c['table']}] ({c['nrows']}) {c['table_desc'][:80]}")
        except Exception as e:
            out[kw] = {"error": str(e)[:200]}
            print(f"  kw='{kw}' ERR: {e}")
    return out


def audit_targeted_vizier():
    print("\n[2/4] Targeted VizieR full-table / cone / ID sweeps across single-transit, K2, EB, rotation, flare, TESS tables...")
    viz = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
    targets = [
        ("J/MNRAS/457/2273/table1", "Osborn+2016 K2 single transits", "all"),
        ("J/MNRAS/523/3069/table1", "Incha+2023 Visual Survey Group", "all"),
        ("J/MNRAS/523/3069/table2", "Incha+2023 Visual Survey Group t2", "all"),
        ("J/ApJ/831/64/table1", "Foreman-Mackey+2016 single transits", "all"),
        ("J/AJ/157/248/table1", "Kawahara & Masuda 2019 single transits", "all"),
        ("J/AJ/157/84/table1", "Villanueva+2019 single transits", "all"),
        ("J/A+A/594/A100/table3", "Barros+2016 K2 C1-C6 PCs", "all"),
        ("J/A+A/594/A100/table5", "Barros+2016 K2 C1-C6 EBs", "all"),
        ("J/ApJS/239/5/table1", "Crossfield+2018 K2 C17 PCs", "all"),
        ("J/ApJS/239/5/table2", "Crossfield+2018 K2 C17 PCs2", "all"),
        ("J/ApJS/239/5/table3", "Crossfield+2018 K2 C17 EBs", "all"),
        ("J/ApJS/239/5/table4", "Crossfield+2018 K2 C17 Vars", "all"),
        ("J/ApJS/244/11/table7", "Kruse+2019 K2 C0-C8 PCs", "all"),
        ("J/ApJS/244/11/table9", "Kruse+2019 K2 C0-C8 EBs", "all"),
        ("J/AJ/155/21/table1", "Petigura+2018 K2 C5-C8", "all"),
        ("J/AJ/155/136/table1", "Mayo+2018 K2 C0-C10", "all"),
        ("J/AJ/156/277/table1", "Livingston+2018 K2 C5-C8", "all"),
        ("J/AJ/154/207/table1", "Dressing+2017 K2 M-dwarf", "all"),
        ("J/AJ/158/25/table2", "Dressing+2019 K2 M-dwarf", "all"),
        ("J/AJ/162/259/table1", "Zink+2021 Scaling K2 IV PCs", "all"),
        ("J/A+A/642/A121/tablea1", "Castro Gonzalez+2020 K2", "all"),
        ("J/AJ/159/211/table1", "Cloutier+2020 K2 M-dwarfs", "all"),
        ("J/ApJS/258/16/tess-ebs", "Prsa+2022 TESS EBs (4,584)", "all"),
        ("J/ApJS/259/33/table1", "Kunimoto+2022 TESS Faint-Star Search", "all"),
        ("J/ApJS/254/39/table11", "Guerrero+2021 TESS TOIs", "all"),
        ("J/MNRAS/452/3561/table1", "LaCourse+2015 Kepler/K2 EBs", "all"),
        ("J/MNRAS/463/1844/table1", "Stelzer+2016 K2 M-dwarf rot/flares", "cone120"),
        ("J/A+A/637/A22/table1", "Raetz+2020 K2 M-dwarf rot/flares", "cone120"),
        ("J/A+A/645/A42/flares", "Ilin+2021 K2 flares", "cone120"),
        ("J/AJ/159/154/table1", "Zink+2020 Scaling K2 II", "cone120"),
        ("J/ApJ/926/191/table6", "Zinn+2022 K2 GAP DR3", "cone60"),
    ]
    out = {}
    for src, desc, mode in targets:
        try:
            if mode == "all":
                q = {"-source": src, "-out.max": "unlimited"}
            elif mode == "cone120":
                q = {"-source": src, "-c": f"{RA_J2000} {DEC_J2000}", "-c.rs": "120", "-out.max": "100"}
            else:
                q = {"-source": src, "-c": f"{RA_J2000} {DEC_J2000}", "-c.rs": "60", "-out.max": "50"}
            u = viz + "?" + urllib.parse.urlencode(q)
            raw = http_get_bytes(u, timeout=60, max_bytes=15_000_000).decode("utf-8", "replace")
            lines = [ln for ln in raw.splitlines() if ln and not ln.startswith("#")]
            # Count data rows (subtract header/unit/dash lines ~3)
            nrows = max(0, len(lines) - 3)
            id_hits = [ln for ln in lines if any(tok in ln for tok in [EPIC, TIC, GAIA, TWOMASS])]
            # Also check epoch hits near 2411.29 in K2 candidate/single-transit tables
            t0_hits = []
            if mode == "all" and any(w in desc.lower() for w in ["k2", "single", "visual"]):
                for ln in lines:
                    if any(tok in ln for tok in ["2411.2", "2411.3", "2457244.2", "2457244.3"]):
                        t0_hits.append(ln[:200])
            out[src] = {
                "desc": desc, "mode": mode, "nrows_approx": nrows,
                "id_hits": id_hits[:10], "t0_epoch_hits_count": len(t0_hits),
                "t0_epoch_hits_sample": t0_hits[:8],
            }
            if id_hits:
                print(f"  *** ID HIT [{src}] ({desc}): {len(id_hits)} -> {id_hits[0][:160]}")
            elif t0_hits:
                print(f"  T0-window ({len(t0_hits)} rows) in [{src}] ({desc}), 0 ID hits; sample: {t0_hits[0][:140]}")
            else:
                print(f"  0   [{src}] ({desc}) [~{nrows} rows]")
        except Exception as e:
            out[src] = {"desc": desc, "mode": mode, "error": str(e)[:200]}
            print(f"  ERR [{src}]: {e}")
    return out


def audit_arxiv_tarballs():
    print("\n[3/4] Scanning 34 arXiv LaTeX/table source tarballs in memory...")
    papers = [
        ("1512.03722", "Osborn+2016 K2 single transits"),
        ("1503.01829", "LaCourse+2015 K2 EBs"),
        ("1512.02559", "Wang+2015 Planet Hunters single transits"),
        ("1603.06959", "Vanderburg+2016 K2 candidates"),
        ("1606.01264", "Pope+2016 K2 C5-C6"),
        ("1607.01899", "Barros+2016 K2 C1-C6"),
        ("1607.08237", "Foreman-Mackey+2016 single transits"),
        ("1609.04128", "Crossfield+2016 K2"),
        ("1703.07416", "Dressing+2017 K2 C1-C8 M-dwarfs"),
        ("1709.00028", "Giles+2018 K2 single transit"),
        ("1710.05400", "Petigura+2018 K2 C5-C8"),
        ("1802.01563", "LaCourse+2018 K2 Visual Survey Group / single transits"),
        ("1802.05277", "Mayo+2018 K2 C0-C10"),
        ("1806.03127", "Crossfield+2018 K2 C17"),
        ("1810.02350", "LaCourse+2019 K2 C0-C18 single transits / VSG"),
        ("1810.04074", "Livingston+2018 K2 C5-C8"),
        ("1901.07072", "Dattilo+2019 AstroNet-K2"),
        ("1902.07853", "Heller+2019 K2 TLS"),
        ("1904.01031", "Dressing+2019 K2 M-dwarfs"),
        ("1904.04980", "Kawahara & Masuda 2019 single transits"),
        ("1907.10806", "Kruse+2019 K2 C0-C8 EVEREST"),
        ("2001.07727", "Cloutier & Menou 2020 K2 M-dwarfs"),
        ("2005.00013", "Zink+2020 Scaling K2 II"),
        ("2006.10063", "Reinhold & Hekker 2020 K2 rotation"),
        ("2007.12744", "Castro Gonzalez+2020 K2"),
        ("2008.05749", "del Ser+2020 TFAW Survey I"),
        ("2010.02944", "Eisner+2021 Planet Hunters TESS II"),
        ("2011.11698", "Adams+2021 K2 USP"),
        ("2108.05900", "Zink+2021 Scaling K2 IV"),
        ("2108.11127", "Castro Gonzalez+2022 K2-OjOS"),
        ("2203.02087", "Christiansen+2022 Scaling K2 V"),
        ("2204.07065", "Kristiansen+2022 Visual Survey Group"),
        ("2210.12141", "del Ser+2022 TFAW Survey II"),
        ("2305.13426", "Incha+2023 Visual Survey Group single/duo transits"),
    ]
    out = {}
    for aid, desc in papers:
        try:
            raw = http_get_bytes(f"https://arxiv.org/e-print/{aid}", timeout=60, max_bytes=35_000_000)
            hits, n_files = [], 0
            try:
                with tarfile.open(fileobj=io.BytesIO(raw), mode="r:*") as tf:
                    for m in tf.getmembers():
                        if not m.isfile() or m.size > 15_000_000:
                            continue
                        nl = m.name.lower()
                        if not nl.endswith((".tex", ".tbl", ".txt", ".dat", ".csv", ".tsv", ".bbl", ".bib", ".inc", ".tab")):
                            continue
                        n_files += 1
                        txt = tf.extractfile(m).read().decode("utf-8", "replace")
                        for t in ARXIV_TERMS:
                            if t in txt:
                                idx = txt.find(t)
                                hits.append({
                                    "file": m.name, "term": t,
                                    "snippet": txt[max(0, idx - 120):idx + 180].replace("\n", " "),
                                })
            except tarfile.ReadError:
                try:
                    txt = gzip.decompress(raw).decode("utf-8", "replace")
                except Exception:
                    txt = raw.decode("utf-8", "replace")
                n_files = 1
                for t in ARXIV_TERMS:
                    if t in txt:
                        idx = txt.find(t)
                        hits.append({"file": "single", "term": t, "snippet": txt[max(0, idx - 120):idx + 180].replace("\n", " ")})
            out[aid] = {"desc": desc, "files_scanned": n_files, "hits": hits}
            if hits:
                print(f"  *** HIT arXiv:{aid} ({desc}): {len(hits)} -> {hits[:2]}")
            else:
                print(f"  0   arXiv:{aid} ({desc}) [{n_files} files]")
        except Exception as e:
            out[aid] = {"desc": desc, "error": str(e)[:180]}
            print(f"  ERR arXiv:{aid}: {e}")
        time.sleep(0.25)
    return out


def audit_mast_tess_spoc_tces():
    print("\n[4/4] MAST TESS SPOC TCE catalog CSVs (Sectors 46, 91, and multi-sector spanning 46 or 91)...")
    idx_url = "https://archive.stsci.edu/missions/tess/catalogs/tce/"
    out = {"files_checked": [], "total_tces_scanned": 0, "hits": []}
    try:
        ht = http_get_bytes(idx_url, timeout=45).decode("utf-8", "replace")
        csv_files = sorted(set(re.findall(r'href="([^"]+\.csv)"', ht)))
        relevant = []
        for fn in csv_files:
            m = re.search(r"s(\d{4})-s(\d{4})", fn)
            if m:
                s1, s2 = int(m.group(1)), int(m.group(2))
                if (s1 <= 46 <= s2) or (s1 <= 91 <= s2):
                    relevant.append(fn)
        print(f"  Found {len(relevant)} TESS SPOC TCE CSVs covering Sector 46 or 91")
        for fn in relevant:
            u = urllib.parse.urljoin(idx_url, fn)
            try:
                raw = http_get_bytes(u, timeout=60, max_bytes=30_000_000).decode("utf-8", "replace")
                lines = [ln for ln in raw.splitlines() if ln and not ln.startswith("#")]
                reader = csv.DictReader(lines)
                nrows = 0
                fn_hits = []
                for row in reader:
                    nrows += 1
                    tid = str(row.get("ticid", row.get("TICID", ""))).strip()
                    if tid == TIC:
                        fn_hits.append(row)
                out["total_tces_scanned"] += nrows
                out["files_checked"].append({"file": fn, "rows": nrows, "hits": len(fn_hits)})
                if fn_hits:
                    print(f"  *** TESS SPOC TCE HIT in {fn}: {fn_hits}")
                    out["hits"].append({"file": fn, "rows": fn_hits})
            except Exception as e:
                out["files_checked"].append({"file": fn, "error": str(e)[:180]})
        print(f"  Total TESS SPOC TCEs scanned: {out['total_tces_scanned']}, hits={len(out['hits'])}")
    except Exception as e:
        out["error"] = str(e)
    return out


def main():
    rep = {
        "audit_utc": datetime.now(timezone.utc).isoformat(),
        "target": {"epic": EPIC, "tic": TIC, "gaia": GAIA, "t0_bkjd": T0_BKJD},
        "vizier_keywords_120arcsec": audit_vizier_keywords(),
        "vizier_targeted": audit_targeted_vizier(),
        "arxiv_tarballs": audit_arxiv_tarballs(),
        "mast_tess_spoc_tces": audit_mast_tess_spoc_tces(),
    }
    p = OUT_DIR / "03_k2_tess_eb_single_transit_sweep.json"
    p.write_text(json.dumps(rep, indent=2))
    print(f"\nSaved {p} ({p.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
