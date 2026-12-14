#!/usr/bin/env python3
"""01_critical_leads.py
Fast, deterministic audit of critical prior leads:
1. Ephemeris arithmetic vs Planet Hunters single dip BKJD 2318.29
2. Planet Hunters Talk DPH0001ici + linked C5 K2 thread DPH00019on + PH Talk search
3. Santoni Zenodo 25024946 (safe metadata/tabular/code files only, zero flux/LC) + other Santoni/C5-C16-C18 Zenodo records
4. Raw ExoFOP-TESS/K2 metadata, tags, observing notes, file descriptions (ZERO image/photometry downloads)
5. Latest Skydex, Exofinder, H (Zenodo 24033274), Lastovka (Zenodo 23504163), PHANTOM metadata check
"""
import gzip
import html as htmllib
import io
import json
import re
import ssl
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from datetime import datetime, timezone
from pathlib import Path

OUT_DIR = Path("./bib211/data")
OUT_DIR.mkdir(parents=True, exist_ok=True)
CTX = ssl.create_default_context()
UA = "k2-biblio-audit/1.0 (metadata-only bibliographic check)"

TARGET = {
    "epic": "211904757",
    "tic": "175264879",
    "gaia": "660995883467817472",
    "twomass": "08403514+1847490",
    "wise": "084035.18+184748.0",
    "ra": 130.14671082072243,
    "dec": 18.796492301973693,
    "P": 26.6714961,
    "forecasts_bkjd": [3268.67879, 3295.35026, 3322.02176],
    "ph_single_bkjd": 2318.29,
}

NEIGHBOR_TICS = [
    "175264881", "800891205", "175264875", "175264874", "175264883",
    "800891203", "175264872", "175264877", "800866569", "800866568",
    "175241705", "800891206", "800891204", "175261752", "175241699",
    "800891201", "175264871", "175264872"
]
NEIGHBOR_GAIAS = [
    "660995879171405952", "660995707372714624", "660995917827555584",
    "660995947890908544", "660995677309460224", "660995673013643520",
    "660996708101538176", "660995814748490752", "659494672137191936",
    "659494667842676864", "659494740858299264", "660995707373388160",
    "660995707372712448", "660996708101538560", "659494736562154496",
    "660995604293494784", "660996020906770560"
]

def fetch(url, timeout=15, max_bytes=20_000_000, ua=UA):
    req = urllib.request.Request(url, headers={"User-Agent": ua})
    try:
        with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
            data = r.read(max_bytes + 1)
            trunc = len(data) > max_bytes
            if trunc:
                data = data[:max_bytes]
            return {"ok": True, "status": r.status, "url": r.geturl(), "len": len(data), "truncated": trunc, "data": data, "ct": r.headers.get("Content-Type", "")}
    except urllib.error.HTTPError as e:
        return {"ok": False, "status": e.code, "url": url, "error": str(e)}
    except Exception as e:
        return {"ok": False, "status": None, "url": url, "error": str(e)}

def check_ephemeris():
    P = TARGET["P"]
    t0 = TARGET["forecasts_bkjd"][0]
    t_ph = TARGET["ph_single_bkjd"]
    k_float = (t0 - t_ph) / P
    k_near = round(k_float)
    t_near = t0 - k_near * P
    delta = t_ph - t_near
    c5_pred = [{"k": -k, "bkjd": round(t0 - k*P, 5)} for k in range(30, 42) if 2300 <= t0 - k*P <= 2390]
    c18_pred = [{"k": k, "bkjd": round(t0 + k*P, 5)} for k in range(1, 12) if 3400 <= t0 + k*P <= 3480]
    return {
        "P_days": P,
        "harmonics": {"P/3": round(P/3, 6), "P/2": round(P/2, 6), "P": P, "2P": round(2*P, 6), "3P": round(3*P, 6)},
        "forecasts_bkjd": TARGET["forecasts_bkjd"],
        "ph_single_bkjd": t_ph,
        "k_float": round(k_float, 6),
        "k_nearest": k_near,
        "nearest_forecast_bkjd": round(t_near, 5),
        "ph_minus_nearest_days": round(delta, 5),
        "phase_offset_cycles": round(delta / P, 5),
        "c5_forecasts_bkjd": c5_pred,
        "c18_forecasts_bkjd": c18_pred,
    }

def parse_ph_comments(html_text):
    """Extract author, date, and text from Planet Hunters static archive HTML."""
    # Look for comment blocks or "Posted <date>" markers
    clean = re.sub(r'<script.*?</script>', ' ', html_text, flags=re.S|re.I)
    clean = re.sub(r'<style.*?</style>', ' ', clean, flags=re.S|re.I)
    # Split on <li class="comment" or similar
    items = re.findall(r'<li[^>]*>(.*?)</li>', clean, flags=re.S|re.I)
    hits = []
    for idx, it in enumerate(items):
        if any(k in it for k in ["211904757", "2318.29", "175264879"]):
            txt = htmllib.unescape(re.sub(r'<[^>]+>', ' ', it))
            txt = re.sub(r'\s+', ' ', txt).strip()
            hits.append({"item_idx": idx, "len": len(txt), "text": txt[:4000]})
    return hits

def audit_planethunters():
    out = {}
    # 1. Parse already fetched DPH0001ici HTML (or re-fetch if missing)
    ici_path = OUT_DIR / "ph_html.txt"
    if not ici_path.exists():
        r = fetch("https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001ici/", timeout=15)
        if r["ok"]:
            ici_path.write_bytes(r["data"])
    if ici_path.exists():
        txt = ici_path.read_text(encoding="utf-8", errors="replace")
        out["DPH0001ici_hits"] = parse_ph_comments(txt)
        # Extract all discussion IDs linked in DPH0001ici
        linked_dph = sorted(set(re.findall(r'DPH[0-9a-zA-Z]+', txt)))
        out["DPH0001ici_linked_discussions"] = linked_dph
        # Also extract exact surrounding author/date for each occurrence of 211904757 in raw HTML
        occ = []
        for m in re.finditer(r'211904757', txt):
            # Look backwards for author/username and forwards for Posted date
            pre = txt[max(0, m.start()-4000):m.start()]
            post = txt[m.end():min(len(txt), m.end()+4000)]
            authors = re.findall(r'by\s+<[^>]*>([^<]+)<|class="[^"]*author[^"]*"[^>]*>([^<]+)<|Posted\s+([A-Za-z]+\s+\d+,\s+\d{4}[^<]*)', pre)
            post_dates = re.findall(r'Posted\s+([A-Za-z]+\s+\d+,\s+\d{4}[^<]*)', post)
            ctx_clean = htmllib.unescape(re.sub(r'<[^>]+>', ' ', txt[max(0, m.start()-400):min(len(txt), m.end()+400)]))
            ctx_clean = re.sub(r'\s+', ' ', ctx_clean).strip()
            occ.append({
                "pos": m.start(),
                "nearby_pre_authors_dates": authors[-3:],
                "nearby_post_dates": post_dates[:2],
                "context": ctx_clean,
            })
        out["DPH0001ici_exact_occurrences"] = occ

    # 2. Fetch linked C5 K2 thread DPH00019on (and check pagination ?page=2, etc.!)
    for dph_id in ["DPH00019on"]:
        dph_res = []
        for page in range(1, 15):
            url = f"https://talk.planethunters.org/boards/BPH0000007/discussions/{dph_id}/" + (f"?page={page}" if page > 1 else "")
            r = fetch(url, timeout=15)
            if not r["ok"]:
                dph_res.append({"page": page, "status": r["status"], "error": r.get("error")})
                break
            html_p = r["data"].decode("utf-8", "replace")
            if page == 1:
                (OUT_DIR / f"ph_{dph_id}_p1.html").write_text(html_p)
            matches = [m.start() for m in re.finditer(r'211904757|2318\.29|175264879', html_p)]
            snippets = []
            for pos in matches:
                s = htmllib.unescape(re.sub(r'<[^>]+>', ' ', html_p[max(0, pos-500):min(len(html_p), pos+500)]))
                snippets.append(re.sub(r'\s+', ' ', s).strip())
            has_next = f"page={page+1}" in html_p
            dph_res.append({"page": page, "status": r["status"], "len": len(html_p), "matches": len(matches), "snippets": snippets, "has_next": has_next})
            if not has_next:
                break
        out[dph_id] = dph_res

    # 3. Also check if DPH0001ici itself has ?page=2
    r_p2 = fetch("https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001ici/?page=2", timeout=12)
    out["DPH0001ici_page2_check"] = {"ok": r_p2["ok"], "status": r_p2["status"], "len": r_p2.get("len", 0)}

    # 4. Check Planet Hunters Talk board BPH0000007 listing for C16 / C18 / C5 threads!
    b_res = fetch("https://talk.planethunters.org/boards/BPH0000007/", timeout=15)
    if b_res["ok"]:
        b_html = b_res["data"].decode("utf-8", "replace")
        threads = re.findall(r'href="(/boards/BPH0000007/discussions/DPH[0-9a-zA-Z]+/?)"[^>]*>([^<]+)<', b_html)
        k2_threads = [(u, htmllib.unescape(t).strip()) for u, t in threads if any(w in t.lower() for w in ["c5", "c16", "c18", "k2", "campaign", "overlap", "single", "dip", "proposal", "m-dwarf", "praesepe"])]
        out["BPH0000007_k2_threads_page1"] = k2_threads
        # Check pages 2..5 of BPH0000007 for C16/C18 threads
        for p in range(2, 6):
            rp = fetch(f"https://talk.planethunters.org/boards/BPH0000007/?page={p}", timeout=12)
            if not rp["ok"]:
                break
            bh = rp["data"].decode("utf-8", "replace")
            ths = re.findall(r'href="(/boards/BPH0000007/discussions/DPH[0-9a-zA-Z]+/?)"[^>]*>([^<]+)<', bh)
            k2_t = [(u, htmllib.unescape(t).strip()) for u, t in ths if any(w in t.lower() for w in ["c5", "c16", "c18", "k2", "campaign", "overlap", "single", "proposal"])]
            if k2_t:
                out[f"BPH0000007_k2_threads_page{p}"] = k2_t
    return out

def audit_santoni_25024946():
    out = {"record_id": "25024946"}
    r = fetch("https://zenodo.org/api/records/25024946", timeout=20)
    out["status"] = r["status"]
    if not r["ok"]:
        out["error"] = r.get("error")
        return out
    rec = json.loads(r["data"].decode("utf-8", "replace"))
    meta = rec.get("metadata", {})
    out["title"] = meta.get("title")
    out["doi"] = rec.get("doi")
    out["publication_date"] = meta.get("publication_date")
    out["creators"] = [c.get("name") for c in meta.get("creators", [])]
    out["description"] = meta.get("description", "")
    terms = [TARGET["epic"], TARGET["tic"], TARGET["gaia"], TARGET["twomass"], TARGET["wise"], "26.67", "2318.29", "3268.67", "3295.35", "3322.02"] + NEIGHBOR_TICS + NEIGHBOR_GAIAS
    out["files"] = []
    for f in rec.get("files", []):
        fn = f.get("key", "")
        fl = fn.lower()
        sz = f.get("size", 0)
        link = f.get("links", {}).get("self", "")
        fi = {"key": fn, "size": sz, "checksum": f.get("checksum")}
        # Strictly skip lightcurves, transit windows (photometry!), images, PDFs, FITS
        if any(w in fl for w in ["lightcurve", "transit_windows", "flux", ".png", ".jpg", ".fits", ".pdf"]):
            fi["skipped"] = "policy_no_photometry_images_pdf"
            out["files"].append(fi)
            continue
        fr = fetch(link, timeout=25)
        fi["fetch_status"] = fr["status"]
        if fr["ok"]:
            raw = fr["data"]
            if fl.endswith(".zip"):
                fi["members"] = []
                fi["hits"] = []
                with zipfile.ZipFile(io.BytesIO(raw)) as zf:
                    for zi in zf.infolist():
                        ml = zi.filename.lower()
                        fi["members"].append({"name": zi.filename, "size": zi.file_size})
                        if zi.is_dir() or any(w in ml for w in ["lightcurve", "flux", ".png", ".jpg", ".fits", ".pdf"]):
                            continue
                        txt = zf.read(zi).decode("utf-8", "replace")
                        for t in terms:
                            if t in txt:
                                fi["hits"].append({"member": zi.filename, "term": t})
                        # Save small README/summary snippets
                        if zi.file_size < 10000 and ml.endswith((".md", ".txt", ".csv", ".json")):
                            fi["members"][-1]["preview"] = txt[:400]
            else:
                txt = raw.decode("utf-8", "replace")
                fi["lines"] = txt.count("\n") + 1
                fi["content_preview"] = txt[:1500]
                fi["hits"] = [t for t in terms if t in txt]
        out["files"].append(fi)

    # Also search Zenodo for any other Santoni or C5+C16+C18 or exact ID records
    out["related_zenodo_queries"] = {}
    for q in ['"Santoni" K2 OR exoplanet OR EPIC', '"211904757"', '"175264879"', '"660995883467817472"', '"Campaigns 5, 16" OR "C5, C16, C18"']:
        u = "https://zenodo.org/api/records?q=" + urllib.parse.quote(q) + "&size=25"
        zr = fetch(u, timeout=20)
        if zr["ok"]:
            zd = json.loads(zr["data"].decode("utf-8", "replace"))
            out["related_zenodo_queries"][q] = {
                "total": zd.get("hits", {}).get("total"),
                "items": [
                    {"id": h.get("id"), "doi": h.get("doi"), "date": h.get("metadata", {}).get("publication_date"), "title": h.get("metadata", {}).get("title"), "creators": [c.get("name") for c in h.get("metadata", {}).get("creators", [])[:3]]}
                    for h in zd.get("hits", {}).get("hits", [])
                ]
            }
        else:
            out["related_zenodo_queries"][q] = {"error": zr.get("error"), "status": zr["status"]}
    return out

def audit_exofop_and_repos():
    out = {}
    # 1. Local ExoFOP HTML badges
    html = gzip.open("./refs/records/175264879/exofop.html.gz", "rt", errors="replace").read()
    out["local_html_badges"] = re.findall(r'([A-Za-z0-9 /&()-]{2,40})\s*<span class="super">([^<]+)</span>', html)
    # 2. Live ExoFOP-TESS target JSON + observing notes + tag descriptions (NO file content!)
    r_json = fetch("https://exofop.ipac.caltech.edu/tess/target.php?id=175264879&json", timeout=20)
    if r_json["ok"]:
        j = json.loads(r_json["data"].decode("utf-8", "replace"))
        out["live_exofop_json_summary"] = {
            "star_names": j.get("basic_info", {}).get("star_names"),
            "confirmed_planets": j.get("basic_info", {}).get("confirmed_planets"),
            "k2_campaign": j.get("basic_info", {}).get("k2_campaign"),
            "tic_contamination_ratio": j.get("basic_info", {}).get("tic_contamination_ratio"),
            "tois": j.get("tois", []),
            "ctois": j.get("ctois", []),
            "planet_parameters": j.get("planet_parameters", []),
            "stellar_companions": j.get("stellar_companions", []),
            "imaging": j.get("imaging", []),
            "spectroscopy": j.get("spectroscopy", []),
            "time_series": j.get("time_series", []),
            "files_metadata_only": [
                {k: f.get(k) for k in ("fdate", "ftype", "fname", "fdesc", "fuser", "fgroup", "ftag", "fplname", "ftoi")}
                for f in j.get("files", [])
            ],
        }
    else:
        out["live_exofop_json_summary"] = {"error": r_json.get("error"), "status": r_json["status"]}

    r_notes = fetch("https://exofop.ipac.caltech.edu/tess/edit_obsnotes.php?id=175264879", timeout=15)
    if r_notes["ok"]:
        txt = r_notes["data"].decode("utf-8", "replace")
        clean = htmllib.unescape(re.sub(r'<[^>]+>', ' ', re.sub(r'<(script|style).*?</\1>', ' ', txt, flags=re.S|re.I)))
        out["live_exofop_obsnotes"] = re.sub(r'\s+', ' ', clean).strip()[:2000]
    else:
        out["live_exofop_obsnotes"] = {"error": r_notes.get("error"), "status": r_notes["status"]}

    # Check tag pages (metadata descriptions only)
    out["exofop_tags"] = {}
    for tag in ["185648", "143886", "114190", "114191", "113781"]:
        rt = fetch(f"https://exofop.ipac.caltech.edu/tess/view_tag.php?tag={tag}", timeout=12)
        if rt["ok"]:
            txt = rt["data"].decode("utf-8", "replace")
            clean = htmllib.unescape(re.sub(r'<[^>]+>', ' ', re.sub(r'<(script|style).*?</\1>', ' ', txt, flags=re.S|re.I)))
            out["exofop_tags"][tag] = re.sub(r'\s+', ' ', clean).strip()[:800]
        else:
            out["exofop_tags"][tag] = {"status": rt["status"], "error": rt.get("error")}

    # 3. Check latest commits of Skydex and Exofinder on GitHub API + H latest version on Zenodo
    out["repo_freshness"] = {}
    for repo in ["macrogrants/skydex", "colindm/exofinder"]:
        rg = fetch(f"https://api.github.com/repos/{repo}/commits?per_page=3", timeout=15)
        if rg["ok"]:
            commits = json.loads(rg["data"].decode("utf-8", "replace"))
            out["repo_freshness"][repo] = [{"sha": c["sha"], "date": c["commit"]["committer"]["date"], "msg": c["commit"]["message"][:120]} for c in commits]
        else:
            out["repo_freshness"][repo] = {"status": rg["status"], "error": rg.get("error")}
    # Check GitHub code/repo search or commit search for 211904757 / 175264879
    for rec_id, label in [("24033274", "H_zenodo"), ("23504163", "Lastovka_zenodo")]:
        rz = fetch(f"https://zenodo.org/api/records/{rec_id}", timeout=15)
        if rz["ok"]:
            zd = json.loads(rz["data"].decode("utf-8", "replace"))
            out["repo_freshness"][label] = {
                "doi": zd.get("doi"),
                "conceptdoi": zd.get("conceptdoi"),
                "title": zd.get("metadata", {}).get("title"),
                "date": zd.get("metadata", {}).get("publication_date"),
                "latest_link": zd.get("links", {}).get("latest"),
            }
    return out

def main():
    res = {
        "utc": datetime.now(timezone.utc).isoformat(),
        "target": TARGET,
        "ephemeris_check": check_ephemeris(),
        "planethunters": audit_planethunters(),
        "santoni_25024946": audit_santoni_25024946(),
        "exofop_and_repos": audit_exofop_and_repos(),
    }
    (OUT_DIR / "01_critical_leads.json").write_text(json.dumps(res, indent=2))
    print("=== EPHEMERIS ===")
    print(json.dumps(res["ephemeris_check"], indent=2))
    print("\n=== PLANETHUNTERS ===")
    ph = res["planethunters"]
    print("  DPH0001ici occurrences:", len(ph.get("DPH0001ici_exact_occurrences", [])))
    for oc in ph.get("DPH0001ici_exact_occurrences", []):
        print("   ->", oc["pos"], "| pre:", oc["nearby_pre_authors_dates"], "| post:", oc["nearby_post_dates"])
        print("      ctx:", oc["context"][:300])
    print("  DPH00019on pages:", [(p["page"], p.get("matches"), p.get("status")) for p in ph.get("DPH00019on", [])])
    for p in ph.get("DPH00019on", []):
        for s in p.get("snippets", []):
            print("    DPH00019on HIT:", s[:400])
    print("  BPH0000007 K2 threads p1:", ph.get("BPH0000007_k2_threads_page1", [])[:15])
    print("\n=== SANTONI 25024946 ===")
    s = res["santoni_25024946"]
    print("  Title:", s.get("title"), "| Date:", s.get("publication_date"))
    for fi in s.get("files", []):
        print("   file:", fi["key"], "| skipped:", fi.get("skipped"), "| hits:", fi.get("hits"))
    print("  Related Zenodo queries:")
    for q, v in s.get("related_zenodo_queries", {}).items():
        print(f"    {q}: total={v.get('total')} items={[(i['id'], i['date'], (i['title'] or '')[:60]) for i in v.get('items', [])[:5]]}")
    print("\n=== EXOFOP & REPO FRESHNESS ===")
    er = res["exofop_and_repos"]
    print("  Badges:", er.get("local_html_badges"))
    print("  ObsNotes:", str(er.get("live_exofop_obsnotes"))[:300])
    print("  Repo freshness:", json.dumps(er.get("repo_freshness"), indent=2))

if __name__ == "__main__":
    main()
