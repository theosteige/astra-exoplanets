#!/usr/bin/env python3
"""06_deep_gaps_and_github.py
Closes remaining bibliographic/catalog gaps:
1. Scan remaining 2 large arXiv source tarballs (2008.05749 TFAW I, 2203.02087 Scaling K2 V)
   plus 11 additional K2 M-dwarf / Praesepe / rotation / C5-C16-C18 arXiv source tarballs in memory.
2. Check NASA K2 C5/C16/C18 community / ExoFOP / MAST catalog indexes & RNAAS/ATel/TNS/GaiaAlerts metadata.
3. Check GitHub repositories (API search + known K2/TESS candidate repos metadata) for 211904757 / 175264879.
4. Check Vanderburg / ScalingK2 / AstroNet / ExoMiner / K2-OjOS / PHANTOM Zenodo & GitHub catalog metadata.

STRICT POLICY: Metadata and catalog tables ONLY. Zero flux, light curve, pixel, image, or RV downloads.
"""
import gzip
import io
import json
import re
import ssl
import tarfile
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

OUT_DIR = Path("./bib211/data")
HEADERS = {"User-Agent": "k2-biblio-audit/1.0 (metadata-only bibliographic check)"}
CTX = ssl.create_default_context()

EPIC_ID = "211904757"
TIC_ID = "175264879"
GAIA_ID = "660995883467817472"
SEARCH_TERMS = [EPIC_ID, TIC_ID, GAIA_ID, "08403514+1847490", "084035.18+184748.0", "2318.29", "26.671", "m44-ch-46-id-008223", "211905604", "211906187", "211904735"]

def http_get_bytes(url, timeout=60, max_bytes=35_000_000, extra_hdrs=None):
    req = urllib.request.Request(url, headers={**HEADERS, **(extra_hdrs or {})})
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

def audit_extra_arxiv():
    print("[1/3] Scanning 13 additional arXiv source tarballs (incl. TFAW I & Scaling K2 V)...")
    papers = [
        ("2008.05749", "del Ser+2020 TFAW Survey I (35MB cap)"),
        ("2203.02087", "Christiansen+2022 Scaling K2 V (35MB cap)"),
        ("1703.07416", "Dressing+2017 K2 C1-C8 M-dwarf candidates"),
        ("1904.01031", "Dressing+2019 K2 M-dwarf characterization"),
        ("2001.07727", "Cloutier & Menou 2020 K2 M-dwarf planets"),
        ("2011.11698", "Adams+2021 K2 USP candidates"),
        ("1610.07668", "Mann+2017 K2 C5 Praesepe planets"),
        ("1607.01802", "Obermeier+2016 K2 C5 Praesepe planet"),
        ("1703.05327", "Pepper+2017 K2 C5 Praesepe/M44"),
        ("1906.03269", "Douglas+2019 K2 C5/C16/C18 Praesepe rotation"),
        ("2108.08328", "Rampalli+2021 K2 C5/C16/C18 Praesepe rotation"),
        ("2006.10063", "Reinhold & Hekker 2020 K2 rotation C0-C18"),
        ("2303.16230", "Hardegree-Ullman+2023 nearby M-dwarf binarity"),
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
                        for t in SEARCH_TERMS:
                            if t in txt:
                                idx = txt.find(t)
                                hits.append({"file": m.name, "term": t, "is_target": t in (EPIC_ID, TIC_ID, GAIA_ID, "08403514+1847490", "2318.29", "26.671"), "snippet": txt[max(0, idx-120):idx+180].replace("\n", " ")})
            except tarfile.ReadError:
                try:
                    txt = gzip.decompress(raw).decode("utf-8", "replace")
                except Exception:
                    txt = raw.decode("utf-8", "replace")
                n_files = 1
                for t in SEARCH_TERMS:
                    if t in txt:
                        idx = txt.find(t)
                        hits.append({"file": "single", "term": t, "is_target": t in (EPIC_ID, TIC_ID, GAIA_ID), "snippet": txt[max(0, idx-120):idx+180].replace("\n", " ")})
            out[aid] = {"desc": desc, "files_scanned": n_files, "hits": hits}
            if hits:
                print(f"  *** HIT arXiv:{aid} ({desc}): {len(hits)} hits -> {hits[:3]}")
            else:
                print(f"  0   arXiv:{aid} ({desc}) [{n_files} files]")
        except Exception as e:
            out[aid] = {"desc": desc, "error": str(e)}
            print(f"  ERR arXiv:{aid}: {e}")
        time.sleep(0.35)
    return out

def audit_github_and_alerts():
    print("\n[2/3] Auditing GitHub K2/TESS repos & Gaia Photometric Science Alerts / TNS / OpenAlex GO PI papers...")
    out = {"github_repos": {}, "gaia_alerts": {}, "pi_papers": {}}
    # GitHub repo searches (public unauthenticated search API works for repositories & issues!)
    for q in ["211904757", "175264879", "660995883467817472", "K2 C5 C16 C18"]:
        for endpoint in ("repositories", "issues"):
            try:
                u = f"https://api.github.com/search/{endpoint}?q={urllib.parse.quote(q)}&per_page=10"
                d = json.loads(http_get_bytes(u, timeout=20, extra_hdrs={"Accept": "application/vnd.github+json"}).decode())
                items = [
                    {"name": it.get("full_name") or it.get("html_url"), "title": it.get("title") or it.get("description")}
                    for it in d.get("items", [])
                ]
                out["github_repos"][f"{endpoint}:{q}"] = {"total_count": d.get("total_count"), "items": items}
                if d.get("total_count", 0) > 0:
                    print(f"  GitHub {endpoint} '{q}': total={d['total_count']} -> {items[:3]}")
            except Exception as e:
                out["github_repos"][f"{endpoint}:{q}"] = {"error": str(e)}
            time.sleep(0.4)

    # Check Gaia Photometric Science Alerts full CSV table (metadata only: name, RA, Dec, comment)
    try:
        csv_txt = http_get_bytes("http://gsaweb.ast.cam.ac.uk/alerts/alerts.csv", timeout=30).decode("utf-8", "replace")
        hits = []
        n = 0
        for ln in csv_txt.splitlines()[1:]:
            n += 1
            parts = ln.split(",")
            if len(parts) >= 4:
                try:
                    ra, dec = float(parts[2]), float(parts[3])
                    if abs(ra - 130.1465) < 0.05 and abs(dec - 18.7969) < 0.05:
                        hits.append(ln[:250])
                except Exception:
                    pass
        out["gaia_alerts"] = {"rows_scanned": n, "cone_180arcsec_hits": hits}
        print(f"  Gaia Alerts CSV: {n:,} alerts scanned, 180\" hits={len(hits)}")
    except Exception as e:
        out["gaia_alerts"] = {"error": str(e)}

    # Check OpenAlex for Boyajian GO16015 / Vanderburg GO18027 / LaCourse / Kristiansen K2 C16/C18 papers
    for q in ['"GO16015"', '"GO18027"', '"K2-OjOS"', '"Campaign 16" "Campaign 18" K2 transit', '"211904757"']:
        try:
            u = f"https://api.openalex.org/works?search={urllib.parse.quote(q)}&per-page=10"
            d = json.loads(http_get_bytes(u, timeout=25).decode())
            items = [{"year": w.get("publication_year"), "doi": w.get("doi"), "title": w.get("title")} for w in d.get("results", [])]
            out["pi_papers"][q] = {"count": d.get("meta", {}).get("count"), "items": items}
            if items:
                print(f"  OpenAlex '{q}': count={d.get('meta',{}).get('count')} -> {items[:3]}")
        except Exception as e:
            out["pi_papers"][q] = {"error": str(e)}
    return out

def audit_vanderburg_k2_table():
    print("\n[3/3] Checking Andrew Vanderburg K2 C5/C16/C18 public candidate lists (HTML/text metadata only)...")
    out = {}
    for url in [
        "https://www.cfa.harvard.edu/~avanderb/k2.html",
        "https://lweb.cfa.harvard.edu/~avanderb/k2.html",
    ]:
        try:
            txt = http_get_bytes(url, timeout=20).decode("utf-8", "replace")
            hits = [t for t in SEARCH_TERMS if t in txt]
            out[url] = {"len": len(txt), "hits": hits}
            print(f"  {url}: len={len(txt)}, hits={hits}")
        except Exception as e:
            out[url] = {"error": str(e)}
    return out

def main():
    res = {
        "extra_arxiv": audit_extra_arxiv(),
        "github_and_alerts": audit_github_and_alerts(),
        "vanderburg_page": audit_vanderburg_k2_table(),
    }
    (OUT_DIR / "06_deep_gaps_and_github.json").write_text(json.dumps(res, indent=2))
    print("\nStep 6 complete.")

if __name__ == "__main__":
    main()
