#!/usr/bin/env python3
"""02b_epic_tce_exofop_neighbors.py
Completes Step 2:
1. Official MAST K2 EPIC 120" cone CSV + NEA k2targets for target & all 120" EPIC neighbors
2. Official NASA K2 Guest Observer proposal titles/PIs for all 11 proposals on EPIC 211904757
3. MAST TESS SPOC TCE CSVs (dvr-tcestats.csv) overlapping Sectors 44, 45, 46, 72 (and multi-sector runs)
4. Full ExoFOP-TESS TOI & CTOI CSV scans + ExoFOP JSON metadata for close/bright neighbors

STRICT POLICY: Metadata and catalog tables ONLY. Zero flux, light curve, pixel, image, or RV downloads.
"""
import csv
import io
import json
import math
import re
import ssl
import subprocess
import time
import urllib.parse
import urllib.request
from pathlib import Path

RA_J2000 = 130.14646388708
DEC_J2000 = 18.79694060201
EPIC_ID = "211904757"
TIC_ID = "175264879"

OUT_DIR = Path("./bib211/data")
HEADERS = {"User-Agent": "k2-biblio-audit/1.0 (metadata-only bibliographic check)"}
CTX = ssl.create_default_context()

def ang_sep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, [ra1, dec1, ra2, dec2])
    c = max(-1.0, min(1.0, math.sin(d1)*math.sin(d2) + math.cos(d1)*math.cos(d2)*math.cos(r1-r2)))
    return math.degrees(math.acos(c)) * 3600.0

def curl_get(url, timeout=60):
    cp = subprocess.run(["curl", "-fsSL", "--max-time", str(timeout), "-A", HEADERS["User-Agent"], url], capture_output=True, text=True)
    if cp.returncode != 0:
        raise RuntimeError(f"curl rc={cp.returncode} on {url}: {cp.stderr[:200]}")
    return cp.stdout

def http_get(url, timeout=45):
    if "archive.stsci.edu" in url:
        return curl_get(url, timeout=timeout)
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
        return r.read().decode("utf-8", errors="replace")

def main():
    # 1. Official MAST K2 EPIC 120" cone CSV
    print("[1/4] Official MAST K2 EPIC 120\" cone + NEA k2targets...")
    epic_url = f"https://archive.stsci.edu/k2/epic/search.php?action=Search&ra={RA_J2000}&dec={DEC_J2000}&radius=2.0&max_records=100&outputformat=CSV"
    epic_csv = curl_get(epic_url, timeout=45)
    (OUT_DIR / "02_mast_epic_cone_120arcsec.csv").write_text(epic_csv)
    lines = [ln for ln in epic_csv.splitlines() if ln.strip()]
    epic_rows = []
    if len(lines) > 2:
        hdr = next(csv.reader([lines[0]]))
        # line 1 is data types row (integer,ra,dec,...)
        for row in csv.reader(lines[2:]):
            if len(row) == len(hdr):
                epic_rows.append(dict(zip(hdr, row)))
    print(f"  MAST EPIC sources within 120\": {len(epic_rows)}")
    sep_col = "Ang Sep (')"
    for e in epic_rows:
        print(f"    EPIC {e.get('EPIC')} | sep={e.get(sep_col)}' | Data={e.get('Data Availability')} | Kp={e.get('KepMag')} | 2MASS={e.get('2MASS')} | UCAC={e.get('UCAC')}")

    nearby_epic_ids = [e.get("EPIC") for e in epic_rows if e.get("EPIC") and e.get("EPIC").isdigit()]
    if nearby_epic_ids:
        id_csv = ",".join(nearby_epic_ids)
        u_nea = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=" + urllib.parse.quote(
            f"SELECT epic_number, k2_campaign_str, k2_type, k2_propid, k2_kepmag, k2_teff, k2_rad, k2_mass, tm_name FROM k2targets WHERE epic_number IN ({id_csv})"
        ) + "&format=json"
        k2t = json.loads(http_get(u_nea, timeout=45))
        (OUT_DIR / "02_nea_k2targets_neighbors.json").write_text(json.dumps(k2t, indent=2))
        print(f"  NEA k2targets rows for target & 120\" EPIC neighbors: {len(k2t)}")
        for r in k2t:
            print(f"    EPIC {r.get('epic_number')} | C={r.get('k2_campaign_str')} | Kp={r.get('k2_kepmag')} | propid={r.get('k2_propid')}")

    # Load TIC cone already saved in 02_mast_tic_120arcsec.json
    tic_rows = json.loads((OUT_DIR / "02_mast_tic_120arcsec.json").read_text())
    neighbor_tics = {TIC_ID} | {str(r.get("ID")) for r in tic_rows if r.get("ID")}

    # 2. MAST TESS SPOC TCE CSVs overlapping Sectors 44, 45, 46, 72
    tess_sectors_sorted = [44, 45, 46, 72]
    print(f"\n[2/4] Auditing MAST TESS SPOC TCE CSVs overlapping sectors {tess_sectors_sorted}...")
    # MAST TESS TCE summary directory listing: https://archive.stsci.edu/missions/tess/catalogs/tce/
    dir_html = curl_get("https://archive.stsci.edu/missions/tess/catalogs/tce/", timeout=45)
    tce_files = sorted(set(re.findall(r'href="([^"]*dvr-tcestats\.csv)"', dir_html, flags=re.I)))
    print(f"  Total dvr-tcestats.csv files on MAST: {len(tce_files)}")
    target_set = set(tess_sectors_sorted)
    matched_files = []
    for fn in tce_files:
        m = re.search(r's(\d{4})-s(\d{4})', fn.lower())
        if m:
            s1, s2 = int(m.group(1)), int(m.group(2))
            if any(s1 <= s <= s2 for s in target_set):
                matched_files.append((fn, s1, s2))
    print(f"  Overlapping TCE runs: {len(matched_files)}")
    tce_runs = []
    total_tces = 0
    all_hits = []
    for fn, s1, s2 in matched_files:
        u = f"https://archive.stsci.edu/missions/tess/catalogs/tce/{fn}"
        try:
            txt = curl_get(u, timeout=60)
            n = 0
            hits = []
            for ln in txt.splitlines():
                if not ln or ln.startswith("#"):
                    continue
                n += 1
                parts = ln.split(",")
                for p in parts[:3]:
                    ps = p.strip().strip('"').lstrip("0")
                    if ps in neighbor_tics:
                        hits.append({"tic": ps, "is_target": ps == TIC_ID, "line": ln[:350]})
                        break
            rows_n = max(0, n - 1)
            total_tces += rows_n
            tce_runs.append({"file": fn, "sectors": f"s{s1:04d}-s{s2:04d}", "rows": rows_n, "hits": hits})
            if hits:
                print(f"    *** TESS TCE HIT in {fn}: {hits}")
                all_hits.extend(hits)
        except Exception as e:
            tce_runs.append({"file": fn, "sectors": f"s{s1:04d}-s{s2:04d}", "error": str(e)})
    (OUT_DIR / "02_mast_tess_spoc_tce_audit.json").write_text(json.dumps({
        "observed_tess_sectors": tess_sectors_sorted,
        "n_runs_scanned": len(matched_files),
        "total_tces_scanned": total_tces,
        "hits": all_hits,
        "runs": tce_runs,
    }, indent=2))
    print(f"  Scanned {total_tces:,} TESS SPOC TCEs across {len(matched_files)} runs; hits={len(all_hits)}")

    # 3. ExoFOP TOI & CTOI CSV scans + neighbor ExoFOP JSON metadata
    print("\n[3/4] Scanning full ExoFOP TOI & CTOI CSVs + close/bright neighbor ExoFOP JSONs...")
    ex_out = {"toi_ctoi": {}, "neighbors_exofop": {}}
    for name, url in [
        ("exofop_toi", "https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv"),
        ("exofop_ctoi", "https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv"),
    ]:
        txt = http_get(url, timeout=90)
        reader = csv.DictReader(io.StringIO(txt))
        total, hits = 0, []
        for row in reader:
            total += 1
            tid = str(row.get("TIC ID", "")).strip()
            matched = []
            if tid == TIC_ID:
                matched.append("exact_target_TIC")
            elif tid in neighbor_tics:
                matched.append("neighbor_TIC_120arcsec")
            ra_v, dec_v = None, None
            for rk in ("RA", "RA (deg)", "ra"):
                if row.get(rk):
                    try:
                        if ":" in row[rk]:
                            h, m, s = [float(x) for x in row[rk].split(":")]
                            ra_v = 15.0*(h + m/60.0 + s/3600.0)
                        else:
                            ra_v = float(row[rk])
                        break
                    except Exception:
                        pass
            for dk in ("Dec", "Dec (deg)", "dec"):
                if row.get(dk):
                    try:
                        if ":" in row[dk]:
                            sgn = -1.0 if row[dk].strip().startswith("-") else 1.0
                            p = [abs(float(x)) for x in row[dk].strip().lstrip("+-").split(":")]
                            dec_v = sgn*(p[0] + p[1]/60.0 + p[2]/3600.0)
                        else:
                            dec_v = float(row[dk])
                        break
                    except Exception:
                        pass
            sep = None
            if ra_v is not None and dec_v is not None:
                sep = ang_sep_arcsec(RA_J2000, DEC_J2000, ra_v, dec_v)
                if sep <= 300.0:
                    matched.append(f"cone_{sep:.1f}arcsec")
            if matched:
                hits.append({"matched": matched, "sep_arcsec": sep, "row": {k: row[k] for k in list(row.keys())[:20]}})
        ex_out["toi_ctoi"][name] = {"total_rows": total, "hits": hits}
        print(f"  {name}: {total:,} rows scanned, hits={len(hits)}")

    cand_neighbors = []
    for r in tic_rows:
        tid = str(r.get("ID"))
        if tid == TIC_ID:
            continue
        dst = float(r.get("dstArcSec", 999))
        tmag = float(r.get("Tmag") or 99)
        if dst < 65.0 or (dst < 120.0 and tmag < 16.0):
            cand_neighbors.append((dst, tid, tmag))
    cand_neighbors.sort()
    for dst, tid, tmag in cand_neighbors[:12]:
        try:
            d = json.loads(http_get(f"https://exofop.ipac.caltech.edu/tess/target.php?id={tid}&json", timeout=20))
            s = {
                "sep_arcsec": round(dst, 2),
                "tmag": tmag,
                "star_names": d.get("basic_info", {}).get("star_names"),
                "k2_campaign": d.get("basic_info", {}).get("k2_campaign"),
                "confirmed_planets": d.get("basic_info", {}).get("confirmed_planets"),
                "n_tois": len(d.get("tois", [])),
                "n_ctois": len(d.get("ctois", [])),
                "n_planet_params": len(d.get("planet_parameters", [])),
                "n_files": len(d.get("files", [])),
                "files_meta": [{"fname": f.get("fname"), "fdesc": f.get("fdesc"), "fuser": f.get("fuser"), "fdate": f.get("fdate")} for f in d.get("files", [])],
            }
            ex_out["neighbors_exofop"][tid] = s
            print(f"  Neighbor TIC {tid} (sep={dst:.1f}\", T={tmag:.2f}): K2={s['k2_campaign']} TOIs={s['n_tois']} CTOIs={s['n_ctois']} planets={s['n_planet_params']} files={s['n_files']}")
        except Exception as e:
            ex_out["neighbors_exofop"][tid] = {"sep_arcsec": round(dst, 2), "tmag": tmag, "error": str(e)}
        time.sleep(0.15)
    (OUT_DIR / "02_exofop_toi_ctoi_neighbors.json").write_text(json.dumps(ex_out, indent=2))

    # 4. Official NASA K2 GO proposal metadata lookup
    print("\n[4/4] Fetching official NASA K2 Guest Observer proposal metadata (C5, C16, C18)...")
    prop_ids = ["GO5006", "GO5007", "GO5011", "GO5020", "GO5097", "GO16005", "GO16015", "GO16052", "GO18027", "GO18063", "GO18068"]
    prop_meta = {}
    for url_try in [
        "https://heasarc.gsfc.nasa.gov/docs/kepler/k2/approved-programs.html",
        "https://archive.stsci.edu/k2/data_search/search.php",
    ]:
        try:
            ht = curl_get(url_try, timeout=30)
            for pid in prop_ids:
                # Match table row containing pid
                m = re.search(rf'<tr[^>]*>(?:(?!</tr>).)*?{pid}.*?</tr>', ht, flags=re.S|re.I)
                if m:
                    clean = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', m.group(0))).strip()
                    prop_meta[pid] = clean[:600]
            if len(prop_meta) >= 5:
                break
        except Exception as e:
            prop_meta[f"err_{url_try}"] = str(e)
    (OUT_DIR / "02_k2_go_proposals_metadata.json").write_text(json.dumps(prop_meta, indent=2))
    for pid in prop_ids:
        print(f"  {pid}: {prop_meta.get(pid, 'NOT FOUND')[:200]}")

if __name__ == "__main__":
    main()
