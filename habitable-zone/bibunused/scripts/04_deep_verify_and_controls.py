#!/usr/bin/env python3
"""
Step 4: Deep verification of all hits, gaps, neighbors, binary/CPM flags,
Planet Hunters C3 hit (DPH0000nvq) + C7/C12 threads, AAVSO VSX OID 691025,
Armstrong+2016, T2 Gaia DR3 NSS re-check, Skydex/Exofinder/H Company completeness,
and full target dossiers with period-alias checks.

Strict compliance:
- ZERO ESA TAP, ExoFOP, MAST, arxiv.org, OpenAlex
- ZERO light curves, fluxes, images, pixels, RVs, epochs/timestamps, coverage/timing tables, or C19/later-campaign measurements
- Strictly redacts all timestamps/epochs & C19 mentions
- Single-threaded, no bytecode (PYTHONDONTWRITEBYTECODE=1 python3 -B)
- Writes strictly under ./bibunused
"""
import html as htmllib
import json
import math
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bibunused/data", exist_ok=True)

BLOCKED_HOSTS = (
    "arxiv.org",
    "gea.esac.esa.int",
    "mast.stsci.edu",
    "exofop.ipac.caltech.edu",
    "openalex.org",
)
PROTECTED_RE = re.compile(r"\b(?:C19|Campaign\s*19|GO19\d{3})\b", re.IGNORECASE)
EPOCH_NUM_RE = re.compile(
    r"\b(?:24[56]\d{4}\.\d+|5[5-9]\d{3}\.\d+|60\d{3}\.\d+|[123]\d{3}\.\d{3,})\b"
)
FORBIDDEN_COL_RE = re.compile(
    r"(?:^t0$|^e_t0$|^E_t0$|^t_0$|^tc$|epoch|bjd|bkjd|hjd|mjd|btjd|timeref|tperi|sector|nsector|^rv$|^e_rv$|^vrad$|^rvel$|dr2rv|^time$|^date$)",
    re.IGNORECASE,
)


def scrub_text(s):
    if not s:
        return s
    out = []
    for ln in str(s).splitlines():
        if PROTECTED_RE.search(ln):
            out.append("[PROTECTED-C19-REDACTED]")
            continue
        out.append(EPOCH_NUM_RE.sub("[TIMESTAMP-REDACTED]", ln))
    return "\n".join(out)


def fetch_url(url, headers=None, max_bytes=3_000_000, timeout=22):
    low = url.lower()
    if any(b in low for b in BLOCKED_HOSTS):
        return 0, b"BLOCKED"
    hdrs = {"User-Agent": "bibunused-audit/1.0 (static-metadata-only; no-epochs)"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status, r.read(max_bytes)
    except urllib.error.HTTPError as e:
        return e.code, e.read(500)
    except Exception as e:
        return 0, str(e).encode("utf-8")


def fetch_json(url, headers=None, timeout=22):
    st, raw = fetch_url(url, headers=headers, timeout=timeout)
    txt = raw.decode("utf-8", errors="replace") if isinstance(raw, bytes) else str(raw)
    if st == 200:
        try:
            return st, json.loads(txt)
        except Exception as e:
            return st, {"parse_error": str(e)}
    return st, {"error": txt[:240]}


def parse_vizier_tsv(text):
    tables = []
    cur_t, cur_h, cur_r, skip_u = None, None, [], False
    for line in text.splitlines():
        if line.startswith("#Title:") or line.startswith("#Table:") or line.startswith("#RESOURCE"):
            if cur_h is not None:
                tables.append({"table": cur_t, "rows": cur_r})
                cur_h, cur_r = None, []
            if line.startswith("#Table:") or line.startswith("#RESOURCE"):
                cur_t = line.strip()
            continue
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.split("\t")
        if cur_h is None:
            cur_h = [p.strip() for p in parts]
            skip_u = True
            continue
        if set(line.replace("\t", "").strip()) <= {"-"}:
            skip_u = False
            continue
        if skip_u:
            skip_u = False
            if not any(re.search(r"\d+\.\d+", p) for p in parts[:3]):
                continue
        rw = {}
        for k, v in zip(cur_h, [p.strip() for p in parts]):
            if not FORBIDDEN_COL_RE.search(k):
                rw[k] = v
        cur_r.append(rw)
    if cur_h is not None:
        tables.append({"table": cur_t, "rows": cur_r})
    return tables


def vizier_cfa(source, params):
    q = {"-source": source, "-out.max": "50"}
    q.update(params)
    url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode(q)
    st, raw = fetch_url(url, timeout=22)
    if st != 200:
        return {"ok": False, "status": st}
    txt = raw.decode("utf-8", errors="replace")
    if txt.lstrip().startswith("Content-Type:"):
        return {"ok": False, "error": "vizier_non_tsv_response"}
    tables = parse_vizier_tsv(txt)
    rows = [r for tb in tables for r in tb["rows"]]
    return {"ok": True, "n_rows": len(rows), "rows": rows}


def verify_ph_dph0000nvq_and_c7_c12(targets):
    """
    1) Extract exact context around EPIC 205961768 in Planet Hunters Talk DPH0000nvq (C3 K2 Finds).
    2) List ALL threads on BPH0000007 matching C7 or C12 (never C19!) and scan all their pages.
    """
    out = {"dph0000nvq_205961768_context": [], "c7_c12_threads_found": {}, "c7_c12_scanned": {}}

    # 1. Scan DPH0000nvq pages for 205961768 exact comment block
    base = "https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0000nvq/"
    seen_h = set()
    for pg in range(1, 16):
        u = base if pg == 1 else f"{base}?page={pg}"
        st, raw = fetch_url(u, timeout=20)
        if st != 200 or len(raw) < 3000:
            break
        ht = raw.decode("utf-8", errors="replace")
        hv = hash(ht[:3000] + ht[-3000:])
        if hv in seen_h:
            break
        seen_h.add(hv)
        if "205961768" in ht:
            # Find surrounding comment HTML (up to 1500 chars before and 600 after)
            for m in re.finditer(r"205961768", ht):
                s = max(0, m.start() - 2500)
                e = min(len(ht), m.end() + 800)
                block = ht[s:e]
                # Try to find nearest comment author / timestamp header before match
                plain = htmllib.unescape(re.sub(r"<[^>]+>", " ", block))
                plain = re.sub(r"\s+", " ", plain).strip()
                out["dph0000nvq_205961768_context"].append({
                    "page": pg,
                    "url": u,
                    "context_redacted": scrub_text(plain),
                })
        time.sleep(0.1)

    # 2. List ALL threads on BPH0000007 pages 1-20 to find C7 & C12 K2 Finds threads!
    all_threads = {}
    for pg in range(1, 21):
        u = "https://talk.planethunters.org/boards/BPH0000007/" if pg == 1 else f"https://talk.planethunters.org/boards/BPH0000007/?page={pg}"
        st, raw = fetch_url(u, timeout=20)
        if st != 200:
            break
        ht = raw.decode("utf-8", errors="replace")
        links = re.findall(r'href="(/boards/BPH0000007/discussions/(DPH[0-9a-zA-Z]+)/?)"[^>]*>([^<]+)<', ht)
        new_c = 0
        for path, did, title in links:
            if did not in all_threads:
                all_threads[did] = {"path": path.rstrip("/"), "title": htmllib.unescape(title).strip()}
                new_c += 1
        if new_c == 0 and pg > 1:
            break
        time.sleep(0.1)

    out["total_board_threads_20pp"] = len(all_threads)
    c7_c12 = {}
    for did, info in all_threads.items():
        title = info["title"]
        if PROTECTED_RE.search(title) or re.search(r"\bC1[3-9]\b|Campaign\s*1[3-9]|overlap", title, re.I):
            continue
        if re.search(r"\bC7\b|\bC12\b|Campaign\s*7\b|Campaign\s*12\b|C\s*7\b|C\s*12\b", title, re.I):
            c7_c12[did] = info
    out["c7_c12_threads_found"] = c7_c12

    for did, info in sorted(c7_c12.items()):
        base_u = f"https://talk.planethunters.org{info['path']}/"
        pages = []
        seen = set()
        for pg in range(1, 20):
            u = base_u if pg == 1 else f"{base_u}?page={pg}"
            st, raw = fetch_url(u, timeout=20)
            if st != 200 or len(raw) < 3000:
                if pg > 1:
                    st, raw = fetch_url(f"{base_u}{pg}/", timeout=20)
                    if st != 200 or len(raw) < 3000:
                        break
                else:
                    break
            ht = raw.decode("utf-8", errors="replace")
            hv = hash(ht[:3000] + ht[-3000:])
            if hv in seen:
                break
            seen.add(hv)
            pages.append(ht)
            time.sleep(0.08)
        comb = "\n".join(pages)
        e213 = sorted(set(re.findall(r"\b213\d{6}\b", comb)))
        e245 = sorted(set(re.findall(r"\b245\d{6}\b", comb)))
        hits = {}
        for t in targets:
            for p in [t["epic"], t["tic"], t["gaia"], t["twomass"]] + t["distinctive_aliases"]:
                if len(p) >= 6 and re.search(r"(?<![A-Za-z0-9])" + re.escape(p) + r"(?![A-Za-z0-9])", comb, re.I):
                    idx = comb.lower().find(p.lower())
                    sn = htmllib.unescape(re.sub(r"<[^>]+>", " ", comb[max(0, idx-300):idx+300]))
                    hits.setdefault(t["key"], []).append({"match": p, "snippet": scrub_text(re.sub(r"\s+", " ", sn).strip())})
        out["c7_c12_scanned"][did] = {
            "title": info["title"],
            "pages": len(pages),
            "pc_213x": len(e213),
            "pc_245x": len(e245),
            "hits": hits,
        }
        print(f"  PH C7/C12 {did} ({info['title']}): pages={len(pages)} pc_213x={len(e213)} pc_245x={len(e245)} hits={list(hits.keys())}", flush=True)
    return out


def verify_vsx_691025_and_armstrong_and_exact_k2(targets):
    out = {"vsx_691025_detail": {}, "armstrong2016_exact": {}, "k2_exact_epic_nulls": {}, "t2_gaia_nss_recheck": {}, "kervella_cpm_check": {}}

    # 1. AAVSO VSX api.object for EPIC 205961768 (strictly strip Epoch/HJD/BJD!)
    st, d = fetch_json("https://www.aavso.org/vsx/index.php?view=api.object&ident=EPIC+205961768&format=json")
    if st == 200 and isinstance(d, dict):
        obj = d.get("VSXObject", d)
        clean_obj = {}
        for k, v in obj.items():
            if re.search(r"epoch|hjd|bjd|jd|time|date|rise", str(k), re.I):
                clean_obj[k] = "[REDACTED]"
            else:
                clean_obj[k] = scrub_text(v) if isinstance(v, str) else v
        out["vsx_691025_detail"] = {"status": st, "object": clean_obj}
    else:
        out["vsx_691025_detail"] = {"status": st, "raw": str(d)[:300]}

    # 2. Armstrong+2016 (J/MNRAS/456/2260) by exact ID=205961768 (no Campaign format mismatch!)
    out["armstrong2016_exact"]["table2_by_ID"] = vizier_cfa("J/MNRAS/456/2260", {"ID": "205961768", "-out": "ID,Campaign,Class,PEA,PEB,POTHPER,Per1,Per2,Per3,SOMIndex,Anomaly"})
    out["armstrong2016_exact"]["cone_15"] = vizier_cfa("J/MNRAS/456/2260", {"-c": "339.3030622 -15.9872039", "-c.rs": "15", "-out": "_r,ID,Campaign,Class,PEA,PEB,POTHPER,Per1,Per2,Per3"})

    # 3. Exact EPIC checks in K2 catalogs to distinguish explicit Np=0 nulls vs not-in-catalog
    #    (strictly primary campaign only!)
    for t in targets:
        k = t["key"]
        ep = t["epic"]
        camp = str(t["camp"])
        out["k2_exact_epic_nulls"][k] = {
            "HU2020_t1_exact": vizier_cfa("J/ApJS/247/28/table1", {"EPIC": ep, "Camp": camp, "-out": "Np,EPIC,Camp,Teff,Rstar,Mstar,Kpmag"}),
            "HU2025_t5_exact": vizier_cfa("J/AJ/170/183/table5", {"EPIC": ep, "Camp": camp, "-out": "EPIC,Camp,Np,Teff,Rad,Mass,Kpmag"}),
            "Zink2021_t1_exact": vizier_cfa("J/AJ/162/259/table1", {"EPIC": ep, "CAMP": camp, "-out": "EPIC,CAMP,CAND,Score,Per,Rad"}),
            "ReinholdHekker2020_exact": vizier_cfa("J/A+A/635/A43/table2", {"EPIC": ep, "Campaign": camp, "-out": "EPIC,Campaign,Prot,e_Prot,HPeak,Rvar"}),
            "Kruse2019_exact": vizier_cfa("J/ApJS/244/11", {"EPIC": ep, "C": camp, "-out": "EPIC,C,Np,EB,Per,Dur,Depth"}) if int(camp) <= 8 else {"skipped": "C12 outside C0-C8"},
            "Huber2016_exact": vizier_cfa("J/ApJS/224/2/table5", {"EPIC": ep, "-out": "EPIC,Teff,logg,Rad,Mass,Dist,Kpmag"}),
        }
        time.sleep(0.1)

    # 4. Re-check T2 Gaia DR3 NSS (I/357/tbooc & I/357/tboeb) cleanly via CfA VizieR
    t2 = next(x for x in targets if x["key"] == "T2_245940514")
    out["t2_gaia_nss_recheck"]["tbooc_by_source"] = vizier_cfa("I/357/tbooc", {"Source": t2["gaia"], "-out": "Source,NSSmodel,Per,e_Per,ecc,GoF,Signi"})
    out["t2_gaia_nss_recheck"]["tboeb_by_source"] = vizier_cfa("I/357/tboeb", {"Source": t2["gaia"], "-out": "Source,NSSmodel,Per,e_Per,ecc,inc"})
    out["t2_gaia_nss_recheck"]["tbooc_cone60"] = vizier_cfa("I/357/tbooc", {"-c": f"{t2['ra']:.7f} {t2['dec']:+.7f}", "-c.rs": "60", "-out": "_r,Source,NSSmodel,Per,e_Per,ecc"})
    out["t2_gaia_nss_recheck"]["tboeb_cone60"] = vizier_cfa("I/357/tboeb", {"-c": f"{t2['ra']:.7f} {t2['dec']:+.7f}", "-c.rs": "60", "-out": "_r,Source,NSSmodel,Per,e_Per,ecc"})

    # 5. Kervella+2022 (J/A+A/657/A7/tablea3) full companion check by EDR3-Parent AND schema description of column T
    st_m, raw_m = fetch_url("https://vizier.cfa.harvard.edu/viz-bin/votable?-source=J/A%2BA/657/A7/tablea3&-meta.all")
    t_desc = ""
    if st_m == 200:
        xml_m = raw_m.decode("utf-8", errors="replace")
        fm = re.search(r'<FIELD\s+name="T"[^>]*>(.*?)</FIELD>', xml_m, re.S)
        if fm:
            dm = re.search(r'<DESCRIPTION>(.*?)</DESCRIPTION>', fm.group(1), re.S)
            t_desc = re.sub(r"\s+", " ", dm.group(1)).strip() if dm else ""
    out["kervella_cpm_check"]["col_T_desc"] = t_desc
    for t in targets:
        r_par = vizier_cfa("J/A+A/657/A7/tablea3", {"EDR3-Parent": t["gaia"], "-out": "T,EDR3-Parent,EDR3-Source,Name,Gmag,Kmag,Sep,PA,Bnd"})
        r_src = vizier_cfa("J/A+A/657/A7/tablea3", {"EDR3-Source": t["gaia"], "-out": "T,EDR3-Parent,EDR3-Source,Name,Gmag,Kmag,Sep,PA,Bnd"})
        out["kervella_cpm_check"][t["key"]] = {"by_parent": r_par, "by_source": r_src}
        time.sleep(0.08)

    return out


def verify_skydex_exofinder_hcompany(targets):
    gh_hdrs = {"Accept": "application/vnd.github+json"}
    out = {"skydex_deep": {}, "exofinder_deep": {}, "h_company_deep": {}}

    # 1. Skydex: Inspect repo root contents + subdirectories + GitHub search + skydex.org sitemap/API
    st_c, root_c = fetch_json("https://api.github.com/repos/macrogrants/skydex/contents", headers=gh_hdrs)
    out["skydex_deep"]["root_contents"] = [
        {"name": x.get("name"), "type": x.get("type"), "path": x.get("path")}
        for x in (root_c if isinstance(root_c, list) else [])
    ]
    # Check subdirectories that hold findings/catalogs
    scanned_files = []
    hits = {}
    total_findings = 0
    for item in (root_c if isinstance(root_c, list) else []):
        if item.get("type") == "dir" and item.get("name") in ("findings", "discoveries", "catalog", "data", "entries", "exoplanets", "submissions", "registry", "records", "content", "src"):
            st_d, dir_c = fetch_json(item["url"], headers=gh_hdrs)
            if st_d == 200 and isinstance(dir_c, list):
                names = [x.get("path", "") for x in dir_c]
                total_findings += len(names)
                out["skydex_deep"][f"dir_{item['name']}_count"] = len(names)
                out["skydex_deep"][f"dir_{item['name']}_sample"] = names[:15]
                blob = "\n".join(names)
                for t in targets:
                    for p in [t["epic"], t["tic"], t["gaia"], t["twomass"]] + t["distinctive_aliases"]:
                        if len(p) >= 6 and p.lower() in blob.lower():
                            hits.setdefault(t["key"], []).append({"dir": item["name"], "match": p})
                # Also check any index.json / catalog.json / exoplanets.json inside
                for sub in dir_c:
                    sn = sub.get("name", "").lower()
                    if sub.get("type") == "file" and sn.endswith((".json", ".csv", ".md")) and sub.get("size", 0) < 2_500_000:
                        if any(w in sn for w in ("index", "catalog", "exoplanet", "planet", "vultur", "all", "registry", "list")):
                            st_f, raw_f = fetch_url(sub["download_url"], max_bytes=2_500_000, timeout=18)
                            if st_f == 200:
                                txt = raw_f.decode("utf-8", errors="replace")
                                scanned_files.append({"path": sub["path"], "bytes": len(raw_f)})
                                for t in targets:
                                    for p in [t["epic"], t["tic"], t["gaia"], t["twomass"]] + t["distinctive_aliases"]:
                                        if len(p) >= 6 and p.lower() in txt.lower():
                                            hits.setdefault(t["key"], []).append({"file": sub["path"], "match": p})
            time.sleep(0.15)
        elif item.get("type") == "file" and item.get("name", "").lower().endswith((".json", ".csv", ".md")) and item.get("size", 0) < 2_500_000:
            st_f, raw_f = fetch_url(item["download_url"], max_bytes=2_500_000, timeout=18)
            if st_f == 200:
                txt = raw_f.decode("utf-8", errors="replace")
                scanned_files.append({"path": item["path"], "bytes": len(raw_f)})
                for t in targets:
                    for p in [t["epic"], t["tic"], t["gaia"], t["twomass"]] + t["distinctive_aliases"]:
                        if len(p) >= 6 and p.lower() in txt.lower():
                            hits.setdefault(t["key"], []).append({"file": item["path"], "match": p})

    # Also check Skydex PRs via GitHub search issues/PRs scoped to repo:macrogrants/skydex
    skydex_repo_search = {}
    for t in targets:
        q = f"repo:macrogrants/skydex {t['epic']} OR {t['tic']}"
        st_s, ds = fetch_json(f"https://api.github.com/search/issues?q={urllib.parse.quote(q)}&per_page=5", headers=gh_hdrs)
        skydex_repo_search[t["key"]] = {"status": st_s, "total_count": ds.get("total_count") if isinstance(ds, dict) else None}
        time.sleep(2.1)
    # Also check skydex.org/sitemap.xml or skydex.org/exoplanets
    st_sm, raw_sm = fetch_url("https://skydex.org/sitemap.xml", max_bytes=1_500_000)
    sm_hits = {}
    sm_count = 0
    if st_sm == 200:
        sm_txt = raw_sm.decode("utf-8", errors="replace")
        sm_count = len(re.findall(r"<loc>", sm_txt))
        for t in targets:
            for p in [t["epic"], t["tic"], t["gaia"], t["twomass"]] + t["distinctive_aliases"]:
                if len(p) >= 6 and p.lower() in sm_txt.lower():
                    sm_hits.setdefault(t["key"], []).append(p)
    out["skydex_deep"].update({
        "total_dir_entries": total_findings,
        "scanned_files": scanned_files,
        "hits": hits,
        "repo_issue_pr_search": skydex_repo_search,
        "sitemap_status": st_sm,
        "sitemap_urls": sm_count,
        "sitemap_hits": sm_hits,
    })

    # 2. Exofinder: repo-scoped PR/issue search for each target's TIC & EPIC
    exo_repo_search = {}
    for t in targets:
        q = f"repo:colindm/exofinder {t['tic']} OR {t['epic']}"
        st_s, ds = fetch_json(f"https://api.github.com/search/issues?q={urllib.parse.quote(q)}&per_page=5", headers=gh_hdrs)
        exo_repo_search[t["key"]] = {"status": st_s, "total_count": ds.get("total_count") if isinstance(ds, dict) else None}
        time.sleep(2.1)
    out["exofinder_deep"] = {"repo_issue_pr_search": exo_repo_search}

    # 3. H Company: verify TOI-2215, TOI-2289, TOI-6871 via VizieR TOI / SIMBAD + check HF Hcompany datasets
    hco_tois = {}
    for toi in ("2215", "2289", "6871"):
        # Check Guerrero+21 TOI table for TIC
        r = vizier_cfa("J/ApJS/254/39/table2", {"TOI": f"{toi}.01", "-out": "TIC,TOI,Name,Tdisp,Per,Rp"})
        hco_tois[f"TOI-{toi}"] = r.get("rows", [])[:2] if r.get("ok") else r
    st_hf, hf_ds = fetch_json("https://huggingface.co/api/datasets?author=Hcompany&limit=20")
    out["h_company_deep"] = {
        "blog_tois_checked": hco_tois,
        "hf_datasets_status": st_hf,
        "hf_datasets": [x.get("id") for x in (hf_ds if isinstance(hf_ds, list) else [])],
    }
    return out


def compile_dossiers_and_period_alias_check(targets):
    """Extract Gaia DR3 static properties, 60" neighbors, co-moving test, TIC82 Rcont, and 300" neighbor period-alias check."""
    d2 = json.load(open("bibunused/data/02_vizier_vsx_audit.json"))
    dossiers = {}

    for t in targets:
        k = t["key"]
        gid = t["gaia"]
        tic = t["tic"]
        p0 = t["period_d"]
        aliases = t["period_aliases_d"]
        t2 = d2["targets"][k]

        # Gaia DR3 self & neighbors <=60"
        g_rows = (t2["static_and_gaia_dr3"].get("GaiaDR3_static_60", {}).get("tables") or [{}])[0].get("rows", [])
        gaia_self = next((r for r in g_rows if str(r.get("Source", "")).strip() == gid), None)
        t_plx = float(gaia_self.get("Plx") or "nan") if gaia_self else float("nan")
        t_pmra = float(gaia_self.get("pmRA") or "nan") if gaia_self else float("nan")
        t_pmde = float(gaia_self.get("pmDE") or "nan") if gaia_self else float("nan")
        t_g = float(gaia_self.get("Gmag") or "nan") if gaia_self else float("nan")

        nb_30 = []
        comoving_60 = []
        for r in g_rows:
            if str(r.get("Source", "")).strip() == gid:
                continue
            try:
                sep = float(r.get("_r", 999))
            except Exception:
                continue
            ng = float(r.get("Gmag") or "nan") if r.get("Gmag") else float("nan")
            nplx = float(r.get("Plx") or "nan") if r.get("Plx") else float("nan")
            npmra = float(r.get("pmRA") or "nan") if r.get("pmRA") else float("nan")
            npmde = float(r.get("pmDE") or "nan") if r.get("pmDE") else float("nan")
            dg = round(ng - t_g, 2) if not (math.isnan(ng) or math.isnan(t_g)) else None
            dpm = round(math.hypot(npmra - t_pmra, npmde - t_pmde), 2) if not any(math.isnan(x) for x in (npmra, npmde, t_pmra, t_pmde)) else None
            dplx = round(abs(nplx - t_plx), 2) if not (math.isnan(nplx) or math.isnan(t_plx)) else None
            entry = {
                "source_id": r.get("Source"),
                "sep_arcsec": round(sep, 2),
                "Gmag": round(ng, 2) if not math.isnan(ng) else None,
                "dG": dg,
                "Plx": round(nplx, 2) if not math.isnan(nplx) else None,
                "dPlx": dplx,
                "dPM_masyr": dpm,
                "RUWE": r.get("RUWE"),
                "VarFlag": r.get("VarFlag"),
                "NSS": r.get("NSS"),
            }
            if sep <= 30.0:
                nb_30.append(entry)
            if dpm is not None and dpm <= 10.0 and (dplx is None or dplx <= 3.0):
                comoving_60.append(entry)
        nb_30.sort(key=lambda x: x["sep_arcsec"])

        # TIC v8.2 exact row
        tic_rows = (t2["static_and_gaia_dr3"].get("TIC82_exact", {}).get("tables") or [{}])[0].get("rows", [])
        tic_self = next((r for r in tic_rows if str(r.get("TIC", "")).strip() == tic), None)

        # Period-alias check across ALL catalog variable/EB/TESS/VSX objects within 300"!
        period_checks = []
        def check_period_val(src_lbl, name, sep_s, vtype, p_val):
            try:
                pv = float(p_val)
                if pv <= 0 or math.isnan(pv):
                    return
            except Exception:
                return
            best_alias = None
            best_rel = 999.0
            for al_name, al_p in aliases.items():
                rel = abs(pv - al_p) / al_p
                if rel < best_rel:
                    best_rel = rel
                    best_alias = al_name
            period_checks.append({
                "source": src_lbl,
                "name": name,
                "sep_arcsec": sep_s,
                "type": vtype,
                "period_d": round(pv, 6),
                "closest_alias": best_alias,
                "rel_diff_pct": round(best_rel * 100.0, 2),
                "alias_match_within_5pct": best_rel <= 0.05,
            })

        # Check VizieR var/EB/TESS tables
        for lbl, r in t2["var_eb_tess"].items():
            if not (r.get("ok") and r.get("n_rows", 0) > 0):
                continue
            for tb in r.get("tables", []):
                for rw in tb["rows"]:
                    pcol = rw.get("Period") or rw.get("Per") or rw.get("Porb") or rw.get("fp-LSper") or rw.get("PBLS")
                    if pcol:
                        check_period_val(
                            lbl,
                            rw.get("Name") or rw.get("ASASSN-V") or rw.get("CRTS") or rw.get("ATOID") or rw.get("TIC") or rw.get("ID") or "",
                            rw.get("_r", ""),
                            rw.get("Type") or rw.get("Cl") or rw.get("CLASS") or rw.get("VarType") or rw.get("ELab") or "",
                            pcol,
                        )
        # Check Gaia DR3 veb (period = 1/Freq)
        veb = t2["static_and_gaia_dr3"].get("GaiaDR3_veb_180", {})
        if veb.get("ok") and veb.get("n_rows", 0) > 0:
            for tb in veb.get("tables", []):
                for rw in tb["rows"]:
                    try:
                        freq = float(rw.get("Freq", ""))
                        if freq > 0:
                            check_period_val("GaiaDR3_veb_180", f"Gaia DR3 {rw.get('Source')}", rw.get("_r", ""), rw.get("ModelType", "EB"), 1.0 / freq)
                    except Exception:
                        pass
        # Check live VSX
        vsx = t2.get("aavso_vsx_live_300arcsec", {})
        if vsx.get("ok"):
            for obj in vsx.get("objects", []):
                if obj.get("Period"):
                    check_period_val("AAVSO_VSX_live", obj.get("Name", ""), obj.get("Distance", ""), obj.get("VariabilityType", ""), obj.get("Period"))

        dossiers[k] = {
            "epic": t["epic"],
            "tic": tic,
            "gaia": gid,
            "period_d": p0,
            "period_aliases_d": aliases,
            "gaia_self": gaia_self,
            "tic82_self": tic_self,
            "gaia_neighbors_30arcsec": nb_30,
            "gaia_comoving_60arcsec": comoving_60,
            "gaia_total_neighbors_60arcsec": max(0, len(g_rows) - (1 if gaia_self else 0)),
            "period_alias_checks_300arcsec": period_checks,
        }
    return dossiers


def main():
    d0 = json.load(open("bibunused/data/00_targets_and_schemas.json"))
    d1 = json.load(open("bibunused/data/01_simbad_audit.json"))
    targets = []
    for key, tinfo in d0["targets"].items():
        spec = tinfo["spec"]
        sr = tinfo["sample_static"]
        ti = d1["targets"][key].get("target_idents", {})
        als = []
        if ti.get("ok"):
            for r in ti["rows"]:
                a = re.sub(r"\s+", " ", r["id"]).strip()
                if any(a.startswith(p) for p in ("LP ", "NLTT ", "SIPS ", "AP ")):
                    als.append(a)
        targets.append({
            "key": key,
            "epic": spec["epic"],
            "tic": spec["tic"],
            "gaia": spec["gaia"],
            "twomass": sr["tm_name"].replace("2MASS ", "").lstrip("J"),
            "ra": float(sr["ra"]),
            "dec": float(sr["dec"]),
            "camp": spec["epic_campaign"],
            "period_d": spec["period_d"],
            "period_aliases_d": tinfo["period_aliases_d"],
            "distinctive_aliases": sorted(set(als)),
        })

    out = {"generated_utc": datetime.now(timezone.utc).isoformat()}

    print("[4.1] Verifying PH Talk DPH0000nvq hit on T3 & scanning C7/C12 PH threads...", flush=True)
    out["ph_deep"] = verify_ph_dph0000nvq_and_c7_c12(targets)
    print(f"  DPH0000nvq contexts found: {len(out['ph_deep']['dph0000nvq_205961768_context'])}", flush=True)
    for c in out["ph_deep"]["dph0000nvq_205961768_context"]:
        print("   ->", c["context_redacted"][:600], flush=True)
    print(f"  C7/C12 threads found: {out['ph_deep']['c7_c12_threads_found']}", flush=True)

    print("\n[4.2] Verifying VSX 691025, Armstrong+2016, K2 exact nulls, T2 NSS re-check, Kervella+2022...", flush=True)
    out["catalog_deep"] = verify_vsx_691025_and_armstrong_and_exact_k2(targets)
    print("  VSX 691025:", json.dumps(out["catalog_deep"]["vsx_691025_detail"], indent=2), flush=True)
    print("  Armstrong+2016 exact:", json.dumps(out["catalog_deep"]["armstrong2016_exact"], indent=2), flush=True)
    print("  T2 Gaia NSS recheck:", {k: v.get("n_rows") for k, v in out["catalog_deep"]["t2_gaia_nss_recheck"].items()}, flush=True)
    print("  Kervella+2022 T desc:", out["catalog_deep"]["kervella_cpm_check"]["col_T_desc"], flush=True)
    for t in targets:
        k = t["key"]
        kc = out["catalog_deep"]["kervella_cpm_check"][k]
        print(f"  Kervella {k}: by_parent={kc['by_parent'].get('n_rows')} {kc['by_parent'].get('rows',[])[:3]}", flush=True)
        kn = out["catalog_deep"]["k2_exact_epic_nulls"][k]
        print(f"  K2 exact {k}: { {kk: (vv.get('n_rows') if isinstance(vv, dict) else vv) for kk, vv in kn.items()} }", flush=True)

    print("\n[4.3] Deep-verifying Skydex, Exofinder, and H Company...", flush=True)
    out["novel_deep"] = verify_skydex_exofinder_hcompany(targets)
    print("  Skydex deep:", json.dumps(out["novel_deep"]["skydex_deep"], indent=2)[:1500], flush=True)
    print("  Exofinder deep:", json.dumps(out["novel_deep"]["exofinder_deep"], indent=2), flush=True)
    print("  H Company deep:", json.dumps(out["novel_deep"]["h_company_deep"], indent=2), flush=True)

    print("\n[4.4] Compiling target dossiers, Gaia neighbors, co-moving test & period-alias checks...", flush=True)
    out["dossiers"] = compile_dossiers_and_period_alias_check(targets)
    for k, d in out["dossiers"].items():
        gs = d["gaia_self"] or {}
        ts = d["tic82_self"] or {}
        print(f"\n--- {k} (EPIC {d['epic']} / TIC {d['tic']} / P={d['period_d']}) ---", flush=True)
        print(f"  Gaia: G={gs.get('Gmag')} BP-RP={gs.get('BP-RP')} Plx={gs.get('Plx')} RUWE={gs.get('RUWE')} IPDfmp={gs.get('IPDfmp')} VarFlag={gs.get('VarFlag')} NSS={gs.get('NSS')}", flush=True)
        print(f"  TIC82: Tmag={ts.get('Tmag')} Rcont={ts.get('Rcont')} Teff={ts.get('Teff')} Rad={ts.get('Rad')} Mass={ts.get('Mass')} d={ts.get('d')} pc", flush=True)
        print(f"  Neighbors <=30\": {len(d['gaia_neighbors_30arcsec'])} -> {d['gaia_neighbors_30arcsec']}", flush=True)
        print(f"  Co-moving <=60\": {d['gaia_comoving_60arcsec']}", flush=True)
        print(f"  Period alias checks <=300\": {d['period_alias_checks_300arcsec']}", flush=True)

    out_path = "bibunused/data/04_deep_verify_and_controls.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path} ({os.path.getsize(out_path)} bytes)", flush=True)


if __name__ == "__main__":
    main()
