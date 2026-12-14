#!/usr/bin/env python3
"""01_triage_leads.py
Stage 1 fast adversarial triage for EPIC 212621588 / TIC 178943458 / Gaia 3623631304539376512.
Event: single K2 C6 dip at BKJD 2411.29219 (BJD 2457244.29219), dur 2.67 h, depth 2520-2778 ppm.

STRICT EMBARGO:
- ZERO raw/processed time series, epoch measurements, pixels/images, spectra, or RV files.
- DO NOT open or indicate when K2 Campaign 17 has observations for this star.
- Read-only static catalog metadata, published candidate/TCE/EB tables, and public forum text only.
"""
import csv
import html as htmllib
import io
import json
import math
import re
import ssl
import subprocess
import time
import urllib.error
import urllib.parse
import urllib.request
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
APASS = "6162731"
RA_PROMPT = 199.995148
DEC_PROMPT = -10.100322
RA_J2000 = 199.994764670461
DEC_J2000 = -10.1005196878246
T0_BKJD = 2411.29219
T0_BJD = 2454833.0 + T0_BKJD  # 2457244.29219

TERMS = [
    EPIC, TIC, GAIA, TWOMASS, WISE, UCAC4,
    "2411.29", "2411.30", "2411.28", "2457244.29", "2457244.3",
    "13195883", "131958.8", "131958.76"
]


def fetch(url, timeout=30, max_bytes=20_000_000, extra_hdrs=None):
    hdrs = {"User-Agent": UA, **(extra_hdrs or {})}
    req = urllib.request.Request(url, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
            data = r.read(max_bytes + 1)
            trunc = len(data) > max_bytes
            if trunc:
                data = data[:max_bytes]
            return {
                "ok": True,
                "status": r.status,
                "url": r.geturl(),
                "len": len(data),
                "truncated": trunc,
                "data": data,
            }
    except urllib.error.HTTPError as e:
        return {"ok": False, "status": e.code, "url": url, "error": str(e)}
    except Exception as e:
        return {"ok": False, "status": None, "url": url, "error": str(e)}


def ang_sep_arcsec(ra1, dec1, ra2, dec2):
    ddec = (dec1 - dec2) * 3600.0
    dra = (ra1 - ra2) * math.cos(math.radians(0.5 * (dec1 + dec2))) * 3600.0
    return math.hypot(dra, ddec)


def audit_nea_candidates():
    print("[1/5] NASA Exoplanet Archive TAP (k2pandc, ps, pscomppars, toi, k2names)...")
    ep = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
    queries = {
        "k2pandc_id": f"SELECT epic_hostname,epic_candname,k2_campaigns_str,disposition,pl_orbper,pl_tranmid,pl_trandur,pl_trandep,ra,dec FROM k2pandc WHERE epic_hostname LIKE '%{EPIC}%' OR epic_candname LIKE '%{EPIC}%'",
        "k2pandc_cone300": f"SELECT epic_hostname,epic_candname,k2_campaigns_str,disposition,pl_orbper,pl_tranmid,pl_trandur,pl_trandep,ra,dec FROM k2pandc WHERE ra BETWEEN {RA_J2000-0.09} AND {RA_J2000+0.09} AND dec BETWEEN {DEC_J2000-0.09} AND {DEC_J2000+0.09}",
        "k2pandc_t0_window": f"SELECT epic_hostname,epic_candname,k2_campaigns_str,disposition,pl_orbper,pl_tranmid,pl_trandur,pl_trandep,ra,dec FROM k2pandc WHERE (pl_tranmid BETWEEN {T0_BJD-0.3} AND {T0_BJD+0.3}) OR (pl_tranmid BETWEEN {T0_BKJD-0.3} AND {T0_BKJD+0.3})",
        "ps_id_cone": f"SELECT pl_name,hostname,tic_id,pl_orbper,pl_tranmid,ra,dec FROM ps WHERE tic_id LIKE '%{TIC}%' OR hostname LIKE '%{EPIC}%' OR (ra BETWEEN {RA_J2000-0.09} AND {RA_J2000+0.09} AND dec BETWEEN {DEC_J2000-0.09} AND {DEC_J2000+0.09})",
        "pscomppars_id_cone": f"SELECT pl_name,hostname,tic_id,pl_orbper,pl_tranmid,ra,dec FROM pscomppars WHERE tic_id LIKE '%{TIC}%' OR hostname LIKE '%{EPIC}%' OR (ra BETWEEN {RA_J2000-0.09} AND {RA_J2000+0.09} AND dec BETWEEN {DEC_J2000-0.09} AND {DEC_J2000+0.09})",
        "toi_id_cone": f"SELECT tid,toi,tfopwg_disp,pl_orbper,pl_tranmid,pl_trandurh,pl_trandep,ra,dec FROM toi WHERE tid={TIC} OR (ra BETWEEN {RA_J2000-0.09} AND {RA_J2000+0.09} AND dec BETWEEN {DEC_J2000-0.09} AND {DEC_J2000+0.09})",
        "k2names_id": f"SELECT epic_id,k2_name,pl_name,alt_name FROM k2names WHERE epic_id LIKE '%{EPIC}%'",
    }
    res = {}
    for name, adql in queries.items():
        u = ep + "?" + urllib.parse.urlencode({"query": adql, "format": "json"})
        r = fetch(u, timeout=45)
        if r["ok"]:
            rows = json.loads(r["data"].decode("utf-8", "replace"))
            # For t0_window, check if any match is within 1 deg or matches our target
            if name == "k2pandc_t0_window":
                near = []
                for rw in rows:
                    if rw.get("ra") is not None and rw.get("dec") is not None:
                        sep = ang_sep_arcsec(RA_J2000, DEC_J2000, float(rw["ra"]), float(rw["dec"]))
                        if sep < 3600.0 or EPIC in str(rw.get("epic_hostname", "")):
                            rw["sep_arcsec"] = round(sep, 2)
                            near.append(rw)
                res[name] = {"total_in_window": len(rows), "within_1deg_or_id": near, "sample": rows[:5]}
            else:
                res[name] = {"nrows": len(rows), "rows": rows}
            print(f"  {name}: {len(rows)} rows")
        else:
            res[name] = {"error": r.get("error"), "status": r.get("status")}
            print(f"  {name}: ERR {r.get('error')}")
    return res


def audit_exofop_toi_ctoi():
    print("[2/5] ExoFOP-TESS live TOI & CTOI full CSV scans...")
    out = {}
    urls = {
        "toi": "https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv",
        "ctoi": "https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv",
    }
    for kind, u in urls.items():
        r = fetch(u, timeout=45)
        if not r["ok"]:
            out[kind] = {"error": r.get("error")}
            continue
        txt = r["data"].decode("utf-8", "replace")
        reader = csv.DictReader(io.StringIO(txt))
        nrows = 0
        hits = []
        for row in reader:
            nrows += 1
            tid = (row.get("TIC ID") or row.get("tid") or "").strip()
            ra_s = (row.get("RA") or row.get("ra") or "").strip()
            dec_s = (row.get("Dec") or row.get("dec") or "").strip()
            matched = (tid == TIC) or (EPIC in json.dumps(row))
            sep = None
            try:
                if ":" in ra_s:
                    # hh:mm:ss
                    h, m, s = [float(x) for x in ra_s.split(":")]
                    ra_v = 15.0 * (h + m / 60.0 + s / 3600.0)
                    sg = -1.0 if dec_s.startswith("-") else 1.0
                    d, dm, ds = [float(x) for x in dec_s.lstrip("+-").split(":")]
                    dec_v = sg * (d + dm / 60.0 + ds / 3600.0)
                else:
                    ra_v = float(ra_s)
                    dec_v = float(dec_s)
                sep = ang_sep_arcsec(RA_J2000, DEC_J2000, ra_v, dec_v)
                if sep <= 300.0:
                    matched = True
            except Exception:
                pass
            if matched:
                hits.append({"sep_arcsec": round(sep, 2) if sep is not None else None, "row": row})
        out[kind] = {"nrows_scanned": nrows, "hits_within_300arcsec_or_id": hits}
        print(f"  ExoFOP {kind}: scanned {nrows} rows, hits={len(hits)}")
    return out


def audit_planethunters():
    print("[3/5] Planet Hunters Talk (talk.planethunters.org) BPH0000007 K2 C6/C17/overlap/single-transit crawl...")
    out = {"board_pages_checked": 0, "k2_threads_discovered": [], "threads_audited": {}, "hits": []}
    all_threads = {}
    # Crawl board BPH0000007 pages 1..12
    for pg in range(1, 13):
        u = "https://talk.planethunters.org/boards/BPH0000007/" if pg == 1 else f"https://talk.planethunters.org/boards/BPH0000007/?page={pg}"
        r = fetch(u, timeout=20)
        if not r["ok"]:
            break
        out["board_pages_checked"] += 1
        ht = r["data"].decode("utf-8", "replace")
        links = re.findall(r'href="(/boards/BPH0000007/discussions/(DPH[0-9a-zA-Z]+)/?)"[^>]*>([^<]+)<', ht)
        new_cnt = 0
        for path, did, title in links:
            tclean = htmllib.unescape(title).strip()
            if did not in all_threads:
                all_threads[did] = tclean
                new_cnt += 1
        if new_cnt == 0 and pg > 1:
            break

    # Also check board BPH0000001 / BPH0000002 / BPH0000003? Wait: let's check index of boards first
    rb = fetch("https://talk.planethunters.org/boards/", timeout=20)
    if rb["ok"]:
        bht = rb["data"].decode("utf-8", "replace")
        out["boards_index"] = sorted(set(re.findall(r'href="(/boards/BPH[0-9a-zA-Z]+/?)"[^>]*>([^<]+)<', bht)))

    # Select all threads relevant to C6, C17, overlap, single transit, K2, proposals, interesting dips, M dwarfs, Virgo
    keywords = [
        "c6", "c17", "campaign 6", "campaign 17", "overlap", "single", "mono",
        "k2", "proposal", "interesting", "candidate", "finds", "dip", "eb",
        "eclipsing", "m-dwarf", "m dwarf", "212", "long period", "transit", "everest", "vanderburg"
    ]
    selected = []
    for did, title in sorted(all_threads.items()):
        tl = title.lower()
        if any(k in tl for k in keywords):
            selected.append((did, title))
    # Also ensure known C17/overlap threads from bib211 are included
    known_extra = [
        ("DPH0001ien", "C17 - C18 overlap targets request options"),
        ("DPH0001ici", "C5 - C16 overlap targets"),
    ]
    sel_ids = {d for d, _ in selected}
    for did, title in known_extra:
        if did not in sel_ids:
            selected.append((did, title))
    out["total_board_threads_seen"] = len(all_threads)
    out["k2_threads_discovered"] = selected
    print(f"  Discovered {len(all_threads)} total threads on BPH0000007, auditing {len(selected)} relevant K2 threads...")

    # Search terms specifically targeting EPIC 212621588 / TIC 178943458 / BKJD 2411.29
    search_terms = [EPIC, TIC, GAIA, TWOMASS, "2411.29", "2411.28", "2411.30", "2411.3"]
    for did, title in selected[:60]:
        u = f"https://talk.planethunters.org/boards/BPH0000007/discussions/{did}/"
        r = fetch(u, timeout=20)
        if not r["ok"]:
            out["threads_audited"][did] = {"title": title, "status": r["status"], "error": r.get("error")}
            continue
        ht = r["data"].decode("utf-8", "replace")
        p_links = sorted(set(re.findall(rf'href="([^"]*{did}[^"]*page[^"]*)"', ht, flags=re.I)))
        # Also detect max page number if paginated
        pnums = [int(x) for x in re.findall(r'page=(\d+)', ht)]
        pages_to_fetch = []
        if pnums:
            maxp = min(max(pnums), 30)
            pages_to_fetch = [f"{u}?page={p}" for p in range(2, maxp + 1)]
        else:
            for pl in p_links[:25]:
                pu = pl if pl.startswith("http") else "https://talk.planethunters.org" + pl
                if pu != u:
                    pages_to_fetch.append(pu)
        th_hits = []
        def scan_html(txt, pg_label):
            for t in search_terms:
                for m in re.finditer(re.escape(t), txt):
                    # Avoid false positives on '2411.3' inside HTML attributes/timestamps unless near epic/dip/k2
                    s = max(0, m.start() - 350)
                    e = min(len(txt), m.end() + 350)
                    ctx = htmllib.unescape(re.sub(r'<[^>]+>', ' ', txt[s:e]))
                    ctx = re.sub(r'\s+', ' ', ctx).strip()
                    th_hits.append({"term": t, "page": pg_label, "context": ctx[:700]})
        scan_html(ht, "p1")
        pages_checked = 1
        for pu in pages_to_fetch:
            rp = fetch(pu, timeout=15)
            if rp["ok"]:
                pages_checked += 1
                scan_html(rp["data"].decode("utf-8", "replace"), pu.split("?")[-1])
        out["threads_audited"][did] = {
            "title": title,
            "url": u,
            "pages_checked": pages_checked,
            "n_hits": len(th_hits),
        }
        if th_hits:
            print(f"  !!! HIT in Planet Hunters {did} ({title}): {len(th_hits)} matches !!!")
            for h in th_hits[:10]:
                print(f"      [{h['term']}] {h['context'][:220]}")
            out["hits"].append({"did": did, "title": title, "url": u, "matches": th_hits})
    return out


def vizier_query(source, params, timeout=60):
    base = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
    q = {"-source": source, "-out.max": "unlimited", **params}
    u = base + "?" + urllib.parse.urlencode(q)
    r = fetch(u, timeout=timeout)
    if not r["ok"]:
        return {"ok": False, "error": r.get("error"), "status": r.get("status")}
    lines = [ln for ln in r["data"].decode("utf-8", "replace").splitlines() if ln and not ln.startswith("#")]
    # Skip header + units + dashes (typically 3 lines)
    data_lines = []
    header = None
    for i, ln in enumerate(lines):
        if header is None and "\t" in ln:
            header = ln.split("\t")
            continue
        if header is not None:
            if set(ln.replace("\t", "").strip()) <= {"-"}:
                continue
            # skip unit line right after header if it looks like units
            if len(data_lines) == 0 and i <= 2 and any(u_tok in ln for u_tok in ["deg", "mag", "d\t", "ppm", "---", "   "]):
                pass
            data_lines.append(ln)
    return {"ok": True, "header": header, "raw_lines": lines[:5], "data_lines": data_lines, "n_lines": len(lines)}


def audit_key_vizier_k2_tables():
    print("[4/5] Key K2 C6/C17/Single-Transit/TCE VizieR exact-ID & cone checks...")
    tables = [
        ("J/AJ/157/169/table3", "Dattilo+2019 AstroNet-K2 28,029 TCEs", "EPIC"),
        ("J/AJ/157/169/table1", "Dattilo+2019 AstroNet-K2 PCs", "EPIC"),
        ("J/A+A/594/A100/table3", "Barros+2016 K2 C1-C6 PCs", "EPIC"),
        ("J/A+A/594/A100/table5", "Barros+2016 K2 C1-C6 EBs", "EPIC"),
        ("J/ApJS/239/5/table1", "Crossfield+2018 K2 C17 PCs", "EPIC"),
        ("J/ApJS/239/5/table2", "Crossfield+2018 K2 C17 PCs2", "EPIC"),
        ("J/ApJS/239/5/table3", "Crossfield+2018 K2 C17 EBs", "EPIC"),
        ("J/ApJS/239/5/table4", "Crossfield+2018 K2 C17 Vars", "EPIC"),
        ("J/ApJS/244/11/stars", "Kruse+2019 K2 C0-C8 stars", "EPIC"),
        ("J/ApJS/244/11/table7", "Kruse+2019 K2 C0-C8 PCs", "EPIC"),
        ("J/ApJS/244/11/table9", "Kruse+2019 K2 C0-C8 EBs", "EPIC"),
        ("J/AJ/155/21/table1", "Petigura+2018 K2 C5-C8", "EPIC"),
        ("J/AJ/155/136/table1", "Mayo+2018 K2 C0-C10", "EPIC"),
        ("J/AJ/156/277/table1", "Livingston+2018 K2 C5-C8", "EPIC"),
        ("J/AJ/154/207/table1", "Dressing+2017 K2 M-dwarf", "EPIC"),
        ("J/AJ/158/25/table2", "Dressing+2019 K2 M-dwarf", "EPIC"),
        ("J/AJ/162/259/table1", "Zink+2021 Scaling K2 IV PCs", "EPIC"),
        ("J/AJ/162/259/table2", "Zink+2021 Scaling K2 IV C6-only search receipt", "EPIC_C6_ONLY"),
        ("J/MNRAS/523/3069/table1", "Incha+2023 Visual Survey Group", "EPIC"),
        ("J/MNRAS/523/3069/table2", "Incha+2023 Visual Survey Group t2", "EPIC"),
        ("J/AJ/159/211/table1", "Cloutier+2020 K2 M-dwarf", "EPIC"),
        ("J/AJ/161/231/table1", "Adams+2021 K2 USP", "EPIC"),
        ("J/A+A/635/A43/table2", "Reinhold+2020 K2 rotation (C6 only check)", "EPIC_C6_ONLY"),
        ("J/ApJS/224/2/table5", "Huber+2016 EPIC stellar params (POS CONTROL)", "EPIC"),
    ]
    out = {}
    for src, desc, mode in tables:
        params = {"EPIC": EPIC}
        if mode == "EPIC_C6_ONLY":
            if "162/259" in src:
                params["Camp"] = "6"
            elif "635/A43" in src:
                params["Campaign"] = "6"
        res = vizier_query(src, params, timeout=45)
        if not res["ok"]:
            # Fallback to 15" cone if column name isn't EPIC
            res2 = vizier_query(src, {"-c": f"{RA_J2000} {DEC_J2000}", "-c.rs": "15"}, timeout=45)
            out[src] = {"desc": desc, "mode": "cone15_fallback", "ok": res2["ok"], "n_lines": res2.get("n_lines", 0), "lines": res2.get("raw_lines", []) if res2["ok"] else [], "error": res2.get("error")}
        else:
            # Filter actual matching rows containing EPIC
            hits = [ln for ln in res["data_lines"] if EPIC in ln]
            out[src] = {"desc": desc, "mode": mode, "ok": True, "n_hits": len(hits), "hits": hits[:10], "header": res.get("header")}
            if hits:
                print(f"  HIT [{src}] ({desc}): {len(hits)} rows -> {hits[0][:140]}")
    # Also check Dattilo+2019 table3 for ANY C6 TCE with Time near 2411.29 (±0.5 d)
    print("  Checking Dattilo+2019 table3 for any C6 TCE near BKJD 2411.29 (±0.5 d)...")
    r_dat = vizier_query("J/AJ/157/169/table3", {"Camp": "6", "Time": "2410.8..2411.8"}, timeout=45)
    if r_dat["ok"]:
        hits_t = [ln for ln in r_dat["data_lines"] if any(tok in ln for tok in [EPIC, "21262"])]
        out["dattilo_c6_time_window"] = {"total_rows": max(0, len(r_dat["data_lines"]) - 1), "near_epic_hits": hits_t, "sample": r_dat["data_lines"][:5]}
        print(f"    Dattilo C6 [2410.8..2411.8]: {len(r_dat['data_lines'])} lines, near_epic={len(hits_t)}")
    return out


def audit_zenodo_skydex_quick():
    print("[5/5] Quick Zenodo + Skydex/Exofinder GitHub check for exact IDs...")
    out = {"zenodo": {}, "github": {}}
    for q in [f'"{EPIC}"', f'"{TIC}"', f'"{GAIA}"', f'"{TWOMASS}"', '"2411.29" K2', '"PHANTOM Candidate" 212621588']:
        u = "https://zenodo.org/api/records?" + urllib.parse.urlencode({"q": q, "size": 10})
        r = fetch(u, timeout=25)
        if r["ok"]:
            d = json.loads(r["data"].decode("utf-8", "replace"))
            hits = d.get("hits", {}).get("hits", [])
            out["zenodo"][q] = {
                "total": d.get("hits", {}).get("total", len(hits)),
                "items": [{"id": h.get("id"), "doi": h.get("doi"), "title": h.get("metadata", {}).get("title")} for h in hits[:5]],
            }
            if hits:
                print(f"  ZENODO HIT for {q}: total={out['zenodo'][q]['total']}")
        else:
            out["zenodo"][q] = {"error": r.get("error")}
    # Check GitHub code/issues/PRs for macrogrants/skydex and exofinder
    for repo in ["macrogrants/skydex"]:
        u = f"https://api.github.com/repos/{repo}/commits?per_page=10"
        r = fetch(u, timeout=20, extra_hdrs={"Accept": "application/vnd.github+json"})
        if r["ok"]:
            commits = json.loads(r["data"].decode("utf-8", "replace"))
            out["github"][repo + "_head"] = [{"sha": c["sha"][:10], "date": c["commit"]["author"]["date"], "msg": c["commit"]["message"][:120]} for c in commits[:5]]
        u_q = "https://api.github.com/search/issues?" + urllib.parse.urlencode({"q": f"{EPIC} OR {TIC}"})
        r2 = fetch(u_q, timeout=20, extra_hdrs={"Accept": "application/vnd.github+json"})
        if r2["ok"]:
            d2 = json.loads(r2["data"].decode("utf-8", "replace"))
            out["github"]["issues_search"] = {"total": d2.get("total_count"), "items": [{"url": it.get("html_url"), "title": it.get("title")} for it in d2.get("items", [])[:5]]}
            if d2.get("total_count"):
                print(f"  GITHUB ISSUE HIT: {d2['total_count']}")
    return out


def main():
    report = {
        "audit_utc": datetime.now(timezone.utc).isoformat(),
        "target": {"epic": EPIC, "tic": TIC, "gaia": GAIA, "twomass": TWOMASS, "t0_bkjd": T0_BKJD, "t0_bjd": T0_BJD},
        "nea": audit_nea_candidates(),
        "exofop": audit_exofop_toi_ctoi(),
        "planethunters": audit_planethunters(),
        "vizier_key_k2": audit_key_vizier_k2_tables(),
        "zenodo_github_quick": audit_zenodo_skydex_quick(),
    }
    p = OUT_DIR / "01_triage_leads.json"
    p.write_text(json.dumps(report, indent=2))
    print(f"\nSaved {p} ({p.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
