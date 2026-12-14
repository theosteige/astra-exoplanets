#!/usr/bin/env python3
"""
Close all targeted gaps cleanly with HTTP-200 verified queries:
1. eumemic/exoplanets results_public/*.csv.gz catalog/signal summary scan
   (header-checked first; strictly skips any flux/LC/transit-time-list files).
2. macrogrants/skydex complete findings/_timestamps.json + K2/EPIC/Praesepe/
   single-transit finding .md scan via raw.githubusercontent.com.
3. Planet Hunters Talk C16/C18 (DPH0001l71, DPH0001l84, etc.) + other boards +
   verbatim DPH0001ici receipts from cached ./bib211/data/ph_html.txt.
4. NASA Exoplanet Archive TAP fixed exact queries (k2pandc, ps, toi, k2targets)
   covering both Ephemeris A (~75.665 d / aliases / C5-C16-C18 epochs) and
   Ephemeris B (26.671524 d / harmonics / epoch).
5. VizieR (vizier.cfa.harvard.edu) exact queries (Dattilo+19, Zink+20/21,
   Christiansen+22, Dholakia+20, de Leon+21, Incha+23, LaCourse+19, Castro+20/22,
   Yu+18, Reinhold+20).
6. Live ExoFOP-TESS metadata-only recheck (JSON summary, zero content downloads).

Strictly metadata/catalog/bibliography only. Portable relative paths only.
"""

import gzip
import io
import json
import math
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone

OUT_PATH = os.path.join("bib75", "data", "04_targeted_gaps_and_fixes.json")

TARGET_RA = 130.14671082072243
TARGET_DEC = 18.796492301973693
RA_J2000 = 130.14646388708
DEC_J2000 = 18.79694060201

TARGET_PATTERNS = [
    "211904757",
    "175264879",
    "660995883467817472",
    "08403514+1847490",
    "084035.18+184748.0",
    "08405+1847",
    "544-046594",
    "m44-ch-46-id-008223",
    "ZTF18aafaztr",
    "211904458", "175264881",
    "211905264", "175264875",
    "211905604", "175264872",
    "211904735", "175241705",
    "211906187", "175264871",
]
TARGET_RE = re.compile("|".join(re.escape(p) for p in TARGET_PATTERNS), re.IGNORECASE)
STRICT_TARGET_RE = re.compile(r"211904757|175264879|660995883467817472|08403514\+1847490|08405\+1847", re.IGNORECASE)
EPOCH_NUM_RE = re.compile(r"(?:75\.6[567]|37\.8[234]|26\.67[12]|2318\.29|2318\.31|3301\.96|3301\.97|3453\.2[789])")


def fetch(url, headers=None, max_bytes=25_000_000, timeout=35):
    hdrs = {"User-Agent": "bib75-novelty-audit/1.0"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            raw = r.read(max_bytes + 1)
            return r.status, raw[:max_bytes], len(raw) > max_bytes
    except urllib.error.HTTPError as e:
        return e.code, e.read()[:1000], False
    except Exception as e:
        return 0, str(e).encode("utf-8"), False


def audit_eumemic_csvgz():
    """Scan eumemic/exoplanets results_public/*.csv.gz catalog/signal summaries (header-verified)."""
    with open(os.path.join("bib75", "data", "02_github_deep_and_community.json")) as f:
        d2 = json.load(f)
    eum = d2["eumemic_deep"]
    head = eum["head"]
    gz_files = [p for p in eum.get("non_cand_paths_summary", []) if p.startswith("results_public/") and p.endswith(".csv.gz")]
    # Also include any from skipped_sample
    for p in eum.get("skipped_sample", []):
        p_clean = p.split(" (size=")[0]
        if p_clean.startswith("results_public/") and p_clean.endswith(".csv.gz") and p_clean not in gz_files:
            gz_files.append(p_clean)

    out = {"head": head, "files_found": sorted(gz_files), "scanned": []}
    for p in sorted(gz_files):
        if re.search(r"lightcurve|flux|pixel|transit_time|predicted|ephem|schedule|ttv|rv", p, re.IGNORECASE):
            out["scanned"].append({"path": p, "skipped_policy": True})
            continue
        url = f"https://raw.githubusercontent.com/eumemic/exoplanets/{head}/{urllib.parse.quote(p)}"
        st, raw, trunc = fetch(url, max_bytes=20_000_000, timeout=45)
        if st != 200 or trunc:
            out["scanned"].append({"path": p, "status": st, "truncated": trunc})
            continue
        try:
            with gzip.GzipFile(fileobj=io.BytesIO(raw)) as gz:
                first_line = gz.readline().decode("utf-8", errors="replace").strip()
                # Policy safety check on header: ensure it's a catalog/signal table, not raw time series
                if re.search(r"\b(?:flux|pdcsap|sap_flux|transit_num|t_mid_obs|o_minus_c)\b", first_line, re.IGNORECASE):
                    out["scanned"].append({"path": p, "header": first_line[:200], "skipped_header_policy": True})
                    continue
                n_lines = 1
                hits = []
                for bline in gz:
                    n_lines += 1
                    line = bline.decode("utf-8", errors="replace")
                    if TARGET_RE.search(line):
                        hits.append(line.strip()[:300])
                out["scanned"].append({
                    "path": p,
                    "header": first_line[:240],
                    "lines": n_lines,
                    "hits": hits[:30],
                })
        except Exception as e:
            out["scanned"].append({"path": p, "error": str(e)})
    return out


def audit_skydex_all_k2():
    """Fetch macrogrants/skydex findings/_timestamps.json via raw.githubusercontent and scan K2/EPIC/Praesepe/single slugs."""
    url = "https://raw.githubusercontent.com/macrogrants/skydex/main/findings/_timestamps.json"
    st, raw, _ = fetch(url, max_bytes=5_000_000)
    if st != 200:
        return {"status": st}
    ts = json.loads(raw.decode("utf-8", errors="replace"))
    keys = list(ts.keys())
    id_key_hits = [k for k in keys if TARGET_RE.search(k)]
    k2_re = re.compile(
        r"(?:epic|k2[-_]|praesepe|m44|c16|c18|c5|2119|17526|660995|0840|single[-_]transit|duotransit|monotransit|planethunter|dattilo|santoni|phantom)",
        re.IGNORECASE,
    )
    k2_slugs = [k for k in keys if k2_re.search(k)]
    scanned = []
    for slug in k2_slugs[:80]:
        path = slug if slug.startswith("findings/") else f"findings/{slug}"
        if not path.endswith(".md"):
            path = path + ".md"
        u = f"https://raw.githubusercontent.com/macrogrants/skydex/main/{urllib.parse.quote(path)}"
        st_f, r_f, _ = fetch(u, max_bytes=500_000)
        if st_f == 200:
            txt = r_f.decode("utf-8", errors="replace")
            hits = [m.group(0) for m in TARGET_RE.finditer(txt)]
            scanned.append({"slug": slug, "bytes": len(r_f), "id_hits": hits[:20]})
        else:
            scanned.append({"slug": slug, "status": st_f})
    return {
        "total_findings_in_timestamps": len(keys),
        "id_key_hits": id_key_hits,
        "k2_slugs_count": len(k2_slugs),
        "k2_slugs": k2_slugs,
        "scanned_hits": [x for x in scanned if x.get("id_hits")],
        "scanned_count": len(scanned),
    }


def audit_planethunters_c16_c18_complete():
    """Explicitly check DPH0001l71 (C16), DPH0001l84 (C18), and ALL remaining K2/post-2016 discussions + DPH0001ici verbatim."""
    with open(os.path.join("bib75", "data", "02_github_deep_and_community.json")) as f:
        d2 = json.load(f)
    ph2 = d2["planethunters_deep"]
    already = set(ph2.get("threads_scanned", {}).keys())

    # Fetch BPH0000007 + the 4 other boards to make sure we have every thread ID
    extra_discs = {}
    for b in ["/boards/BPH0000007/", "/boards/BPH0000001/", "/boards/BPH0000006/", "/boards/BPH0000009/", "/boards/BPH000000a/"]:
        st, raw, _ = fetch("https://talk.planethunters.org" + b)
        if st == 200:
            txt = raw.decode("utf-8", errors="replace")
            for m in re.finditer(r'href="(/boards/BPH[0-9a-zA-Z]+/discussions/(DPH[0-9a-zA-Z]+))"[^>]*>([^<]+)<', txt):
                path, did, title = m.group(1), m.group(2), m.group(3).strip()
                extra_discs[did] = {"path": path, "title": title}
        time.sleep(0.2)

    # Explicitly ensure C16, C18, C14, C15, C13, C10, C8, C12, C17, C19 threads are checked!
    must_check = [
        ("DPH0001l71", "/boards/BPH0000007/discussions/DPH0001l71", "C16 K2 Finds"),
        ("DPH0001l84", "/boards/BPH0000007/discussions/DPH0001l84", "C18 K2 Finds"),
        ("DPH0001l6i", "/boards/BPH0000007/discussions/DPH0001l6i", "C15 K2 Finds"),
        ("DPH0001l5s", "/boards/BPH0000007/discussions/DPH0001l5s", "C14 K2 Finds"),
        ("DPH0001l3k", "/boards/BPH0000007/discussions/DPH0001l3k", "C13 K2 finds"),
        ("DPH0001id0", "/boards/BPH0000007/discussions/DPH0001id0", "C10 K2 finds"),
    ]
    for did, path, title in must_check:
        extra_discs[did] = {"path": path, "title": title}

    to_scan = {}
    for did, info in extra_discs.items():
        if did not in already or did in ("DPH0001l71", "DPH0001l84", "DPH0001l6i", "DPH0001l5s"):
            if did >= "DPH0001ici" or re.search(r"K2|C5|C16|C17|C18|C19|single|overlap|GO16|GO18|Praesepe", info["title"], re.IGNORECASE):
                to_scan[did] = info

    scanned = {}
    for did, info in sorted(to_scan.items()):
        url = f"https://talk.planethunters.org{info['path']}/"
        st, raw, trunc = fetch(url, max_bytes=3_000_000)
        if st == 200:
            txt = raw.decode("utf-8", errors="replace")
            title_m = re.search(r"<title>([^<]+)</title>", txt)
            title = title_m.group(1).strip() if title_m else info["title"]
            # Extract only <main>...</main> to avoid sidebar featured-discussion timestamps!
            main_m = re.search(r"<main>(.*?)</main>", txt, re.S)
            main_txt = main_m.group(1) if main_m else txt
            times = re.findall(r'datetime="?([0-9T:\-Z]+)"?', main_txt)
            id_hits = []
            for m in TARGET_RE.finditer(main_txt):
                s, e = max(0, m.start() - 150), min(len(main_txt), m.end() + 150)
                id_hits.append({"match": m.group(0), "snippet": re.sub(r"<[^>]+>", " ", main_txt[s:e]).replace("\n", " ")})
            ep_hits = []
            for m in EPOCH_NUM_RE.finditer(main_txt):
                s, e = max(0, m.start() - 120), min(len(main_txt), m.end() + 120)
                ep_hits.append({"match": m.group(0), "snippet": re.sub(r"<[^>]+>", " ", main_txt[s:e]).replace("\n", " ")})
            scanned[did] = {
                "title": title,
                "url": url,
                "n_comments": len(re.findall(r'class="comment"', main_txt)),
                "date_min": min(times) if times else None,
                "date_max": max(times) if times else None,
                "id_hits": id_hits[:20],
                "ep_hits": ep_hits[:15],
            }
        else:
            scanned[did] = {"title": info["title"], "url": url, "status": st}
        time.sleep(0.2)

    # Also extract verbatim posts mentioning 211904757 from cached ./bib211/data/ph_html.txt
    verbatim_dph0001ici = []
    ph_path = os.path.join("bib211", "data", "ph_html.txt")
    if os.path.exists(ph_path):
        with open(ph_path, encoding="utf-8", errors="replace") as f:
            ph_txt = f.read()
        for m in re.finditer(r'<li id=([0-9a-f]+) class="comment">(.*?)</li>', ph_txt, re.S):
            cid, body = m.group(1), m.group(2)
            if "211904757" in body:
                user_m = re.search(r'/users/([^"]+)"', body)
                time_m = re.search(r'datetime=([0-9T:\-Z]+)', body)
                # Extract lines containing 211904757 +/- 2 lines
                lines = [re.sub(r"<[^>]+>", "", ln).strip() for ln in body.splitlines()]
                lines = [ln for ln in lines if ln]
                matched_ctx = []
                for idx, ln in enumerate(lines):
                    if "211904757" in ln:
                        matched_ctx.append(lines[max(0, idx - 2):min(len(lines), idx + 3)])
                verbatim_dph0001ici.append({
                    "comment_id": cid,
                    "user": user_m.group(1) if user_m else None,
                    "datetime_utc": time_m.group(1) if time_m else None,
                    "matched_context_lines": matched_ctx,
                })
        # Also get date range of DPH0001ici main section
        main_m = re.search(r"<main>(.*?)</main>", ph_txt, re.S)
        main_times = re.findall(r'datetime=([0-9T:\-Z]+)', main_m.group(1)) if main_m else []
    else:
        main_times = []

    return {
        "total_board_discs_collected": len(extra_discs),
        "scanned_threads": scanned,
        "dph0001ici_verbatim": verbatim_dph0001ici,
        "dph0001ici_main_date_range": [min(main_times), max(main_times)] if main_times else None,
    }


def query_nea_fixed():
    """Run verified HTTP-200 NEA TAP queries for k2pandc, ps, toi, and k2targets."""
    base = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?format=json&query="
    out = {}
    # First check columns of k2pandc and toi so we use exact names
    for tbl in ["k2pandc", "toi", "ps"]:
        q = f"select column_name from TAP_SCHEMA.columns where table_name='{tbl}'"
        st, raw, _ = fetch(base + urllib.parse.quote(q))
        if st == 200:
            cols = [r["column_name"] for r in json.loads(raw.decode())]
            out[f"cols_{tbl}"] = [c for c in cols if any(w in c for w in ["epic", "name", "disp", "orbper", "tranmid", "camp", "ra", "dec", "tid", "tic", "gaia", "toi"])]

    # Exact working ADQL queries (box filter is universally supported & fast in NEA TAP!)
    ra_min, ra_max = TARGET_RA - 0.1, TARGET_RA + 0.1
    dec_min, dec_max = TARGET_DEC - 0.1, TARGET_DEC + 0.1
    queries = {
        "k2pandc_id_or_box360arcsec": (
            "select pl_name,hostname,epic_hostname,epic_candname,disposition,pl_orbper,pl_tranmid,k2_campaigns,ra,dec "
            "from k2pandc where epic_hostname like '%211904757%' "
            f"or (ra between {ra_min} and {ra_max} and dec between {dec_min} and {dec_max})"
        ),
        "ps_id_or_box360arcsec": (
            "select pl_name,hostname,tic_id,gaia_id,pl_orbper,pl_tranmid,ra,dec "
            "from ps where hostname like '%211904757%' or tic_id like '%175264879%' "
            "or gaia_id like '%660995883467817472%' "
            f"or (ra between {ra_min} and {ra_max} and dec between {dec_min} and {dec_max})"
        ),
        "toi_id_or_box360arcsec": (
            "select toi,tid,tfopwg_disp,pl_orbper,pl_tranmid,ra,dec "
            "from toi where tid=175264879 "
            f"or (ra between {ra_min} and {ra_max} and dec between {dec_min} and {dec_max})"
        ),
        "k2targets_exact": (
            "select epic_number,k2_campaign_str,ra,dec,k2_kepmag,k2_propid "
            "from k2targets where epic_number=211904757"
        ),
        "k2pandc_period_aliases_75_37_151_26": (
            "select pl_name,epic_hostname,epic_candname,disposition,pl_orbper,pl_tranmid,k2_campaigns,ra,dec "
            "from k2pandc where ("
            "(pl_orbper between 75.1 and 76.2) or "
            "(pl_orbper between 37.5 and 38.2) or "
            "(pl_orbper between 150.5 and 152.1) or "
            "(pl_orbper between 25.0 and 25.45) or "
            "(pl_orbper between 18.75 and 19.1) or "
            "(pl_orbper between 50.1 and 50.8) or "
            "(pl_orbper between 26.5 and 26.85) or "
            "(pl_orbper between 13.25 and 13.45) or "
            "(pl_orbper between 53.1 and 53.6)"
            ")"
        ),
        "k2pandc_epoch_sweep": (
            "select pl_name,epic_hostname,epic_candname,disposition,pl_orbper,pl_tranmid,k2_campaigns,ra,dec "
            "from k2pandc where "
            "(pl_tranmid between 2457150.8 and 2457151.8) or "
            "(pl_tranmid between 2458134.5 and 2458135.5) or "
            "(pl_tranmid between 2458285.8 and 2458286.8) or "
            "(pl_tranmid between 2457141.0 and 2457142.0)"
        ),
    }
    for name, q in queries.items():
        st, raw, _ = fetch(base + urllib.parse.quote(q), timeout=35)
        if st == 200:
            rows = json.loads(raw.decode("utf-8", errors="replace"))
            near = []
            for r in rows:
                ra, dec = r.get("ra"), r.get("dec")
                sep_arcmin = 9999.0
                if ra is not None and dec is not None:
                    sep_arcmin = math.hypot((ra - TARGET_RA) * math.cos(math.radians(TARGET_DEC)), dec - TARGET_DEC) * 60.0
                if "211904757" in str(r) or "175264879" in str(r) or sep_arcmin < 15.0:
                    r["sep_arcmin"] = round(sep_arcmin, 3)
                    near.append(r)
            out[name] = {"status": st, "total_rows": len(rows), "target_or_near15arcmin_hits": near}
        else:
            out[name] = {"status": st, "error": raw.decode("utf-8", errors="replace")[:300]}
        time.sleep(0.3)
    return out


def query_vizier_cfa_fixed():
    """Query VizieR CfA mirror (asu-tsv) for Dattilo+19 exact + K2 C5/C16/C18 & single-transit catalogs."""
    base = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
    queries = {
        "dattilo19_table3_epic": f"{base}?-source=J/AJ/157/169/table3&EPIC=211904757&-out.max=50",
        "dattilo19_table1_epic": f"{base}?-source=J/AJ/157/169/table1&EPIC=211904757&-out.max=50",
        "dattilo19_table3_neighbors": f"{base}?-source=J/AJ/157/169/table3&EPIC=211904458,211905264,211905604,211904735,211906187&-out.max=50",
        "dattilo19_table3_c16_time3301_97": f"{base}?-source=J/AJ/157/169/table3&Camp=16&Time=3301.8..3302.1&-out.max=50",
        "dattilo19_table3_c16_per75_66": f"{base}?-source=J/AJ/157/169/table3&Camp=16&Per=75.0..76.3&-out.max=50",
        "dattilo19_table3_c16_per37_83": f"{base}?-source=J/AJ/157/169/table3&Camp=16&Per=37.5..38.2&-out.max=50",
        "dattilo19_table3_c16_per26_67": f"{base}?-source=J/AJ/157/169/table3&Camp=16&Per=26.5..26.9&-out.max=50",
        "christiansen22_scalingk2v_cone": f"{base}?-source=J/AJ/163/244&-c={RA_J2000}+{DEC_J2000}&-c.rs=180&-out.max=50",
        "dholakia20_nonconsec_cone": f"{base}?-source=J/AJ/159/187&-c={RA_J2000}+{DEC_J2000}&-c.rs=180&-out.max=50",
        "deleon21_c18_cone": f"{base}?-source=J/MNRAS/508/195&-c={RA_J2000}+{DEC_J2000}&-c.rs=180&-out.max=50",
        "zink21_scalingk2iv_t2_epic": f"{base}?-source=J/AJ/162/259/table2&EPIC=211904757&-out.max=50",
        "zink21_scalingk2iv_t1_epic": f"{base}?-source=J/AJ/162/259/table1&EPIC=211904757&-out.max=50",
        "zink20_scalingk2ii_t1_epic": f"{base}?-source=J/AJ/159/154/table1&EPIC=211904757&-out.max=50",
        "incha23_single_cone": f"{base}?-source=J/MNRAS/523/3069&-c={RA_J2000}+{DEC_J2000}&-c.rs=180&-out.max=50",
        "lacourse19_single_epic": f"{base}?-source=J/AJ/157/84/table1&EPIC=211904757&-out.max=50",
        "castro20_cone": f"{base}?-source=J/A+A/642/A121&-c={RA_J2000}+{DEC_J2000}&-c.rs=180&-out.max=50",
        "castro22_k2ojos_cone": f"{base}?-source=J/MNRAS/509/1075&-c={RA_J2000}+{DEC_J2000}&-c.rs=180&-out.max=50",
        "yu18_c16_cone": f"{base}?-source=J/AJ/156/78&-c={RA_J2000}+{DEC_J2000}&-c.rs=180&-out.max=50",
        "reinhold20_epic": f"{base}?-source=J/A+A/635/A43/table2&EPIC=211904757&-out.max=50",
    }
    out = {}
    for name, u in queries.items():
        st, raw, _ = fetch(u, timeout=35)
        txt = raw.decode("utf-8", errors="replace")
        lines = [ln for ln in txt.splitlines() if ln.strip() and not ln.startswith("#")]
        dlines = [ln for ln in lines[3:] if ln.strip() and not set(ln.strip()) <= set("- \t")] if len(lines) > 3 else []
        target_lines = [ln for ln in dlines if STRICT_TARGET_RE.search(ln)]
        out[name] = {
            "status": st,
            "header": lines[0] if lines else "",
            "n_data_rows": len(dlines),
            "target_rows": target_lines[:10],
            "sample_rows": dlines[:8],
        }
        time.sleep(0.25)
    return out


def audit_exofop_live_metadata():
    """Live ExoFOP-TESS JSON metadata check ONLY (zero file/LC/image downloads)."""
    url = "https://exofop.ipac.caltech.edu/tess/target.php?id=175264879&json"
    st, raw, _ = fetch(url, timeout=30)
    if st != 200:
        return {"status": st}
    d = json.loads(raw.decode("utf-8", errors="replace"))
    return {
        "status": st,
        "basic_info": d.get("basic_info"),
        "toi_count": len(d.get("tois", []) or []),
        "ctoi_count": len(d.get("ctois", []) or []),
        "planet_params_count": len(d.get("planet_parameters", []) or []),
        "obs_notes_count": len(d.get("obs_notes", []) or []),
        "files_count": len(d.get("files", []) or []),
        "files_meta": [
            {
                "type": f.get("type"),
                "file_name": f.get("file_name"),
                "date": f.get("date"),
                "user": f.get("user"),
                "description": f.get("description"),
                "tag": f.get("tag"),
            }
            for f in (d.get("files", []) or [])
        ],
    }


def main():
    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
    report = {"generated_utc": datetime.now(timezone.utc).isoformat()}

    print("1/6 Scanning eumemic/exoplanets results_public/*.csv.gz catalog summaries...")
    report["eumemic_csvgz"] = audit_eumemic_csvgz()
    for s in report["eumemic_csvgz"]["scanned"]:
        print(f"  eumemic {s.get('path')}: lines={s.get('lines')} hits={len(s.get('hits', []))} skip={s.get('skipped_policy') or s.get('skipped_header_policy')}")

    print("2/6 Scanning macrogrants/skydex full _timestamps.json & K2/EPIC/single slugs...")
    report["skydex_k2_complete"] = audit_skydex_all_k2()
    sk = report["skydex_k2_complete"]
    print(f"  skydex total={sk.get('total_findings_in_timestamps')} id_key_hits={sk.get('id_key_hits')} k2_slugs={sk.get('k2_slugs_count')} hits={len(sk.get('scanned_hits', []))}")

    print("3/6 Auditing Planet Hunters Talk C16/C18 & remaining post-2016 threads + verbatim DPH0001ici...")
    report["planethunters_complete"] = audit_planethunters_c16_c18_complete()
    ph = report["planethunters_complete"]
    ph_id_hits = {k: len(v.get("id_hits", [])) for k, v in ph["scanned_threads"].items() if v.get("id_hits")}
    print(f"  PH scanned={len(ph['scanned_threads'])} id_hits={ph_id_hits} verbatim_dph0001ici={len(ph['dph0001ici_verbatim'])}")

    print("4/6 Running fixed NEA TAP queries (IDs, box, period aliases & epochs)...")
    report["nea_fixed"] = query_nea_fixed()
    for k, v in report["nea_fixed"].items():
        if not k.startswith("cols_"):
            print(f"  NEA {k}: st={v.get('status')} total={v.get('total_rows')} near_hits={len(v.get('target_or_near15arcmin_hits', []))}")

    print("5/6 Running fixed VizieR CfA queries (Dattilo+19 & K2 C5/C16/C18 catalogs)...")
    report["vizier_fixed"] = query_vizier_cfa_fixed()
    for k, v in report["vizier_fixed"].items():
        print(f"  VizieR {k}: st={v.get('status')} rows={v.get('n_data_rows')} target_rows={len(v.get('target_rows', []))}")

    print("6/6 Rechecking live ExoFOP-TESS metadata...")
    report["exofop_live"] = audit_exofop_live_metadata()
    ef = report["exofop_live"]
    print(f"  ExoFOP st={ef.get('status')} tois={ef.get('toi_count')} ctois={ef.get('ctoi_count')} notes={ef.get('obs_notes_count')} files={ef.get('files_count')}")

    with open(OUT_PATH, "w") as f:
        json.dump(report, f, indent=2)
    print(f"Wrote {OUT_PATH}")


if __name__ == "__main__":
    main()
