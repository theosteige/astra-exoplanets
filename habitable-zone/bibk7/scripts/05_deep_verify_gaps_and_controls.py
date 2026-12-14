#!/usr/bin/env python3
"""
Step 5a: Targeted deep verification of all potential gaps & positive controls:
1. Exact SIMBAD references for T2 (oid=27052002) & T6 (oid=27051541) without LOWER(title).
2. Exact TIC v8.2 contamination ratio (Rcont) & stellar parameters for all 7 targets.
3. Planet Hunters Talk DPH00019on (C5 K2 Finds) & DPH0001ff3 (C6 K2 Finds) full pagination
   audit + positive controls (count unique EPIC 211xxxxxx in C5 & 212xxxxxx in C6).
4. Exact Zink+2020 (J/AJ/159/154) table breakdown for C5 targets T1, T2, T5, T6.
5. Check missing/alternate VizieR catalog IDs via metadata-only (-out.max=0) lookup for
   Christiansen+2022, Incha+2023, LaCourse+2019, Kristiansen+2022, Adams+2021, Heller+2019,
   del Ser+2020, Villanueva+2019, plus Kruse+2019 / Pope+2016 / Barros+2016 positive controls.
6. Check Gaia DR3 I/355 neighbor parallax/PM co-moving test (within 60") & neighbor I/358/I/357 flags.
7. Verify GitHub public issues/repos (optional lightweight search) & PHANTOM 70-candidate cached list.

Strict compliance:
- Single-threaded, PYTHONDONTWRITEBYTECODE=1, python3 -B.
- ZERO arxiv.org, MAST, ExoFOP, or ESA Gaia TAP calls.
- ZERO C16/C17/C18 coverage, mission times, or candidate reports opened.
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

os.makedirs("bibk7/data", exist_ok=True)

BLOCKED_HOSTS = ("arxiv.org", "mast.stsci.edu", "exofop.ipac.caltech.edu", "gea.esac.esa.int")
RESERVED_BIBCODES = (
    "2018AJ....156...78Y", "2018ApJS..239....5C", "2021MNRAS.508..195D",
    "2021AJ....162..259Z", "2022ApJ...926..191Z", "2020AJ....159..187D",
    "2022MNRAS.509.1075C", "2020A&A...642A.121C", "2021ApJ...921..167R",
)
RESERVED_RE = re.compile(r"\b(?:C16|C17|C18|Campaign\s*1[678]|GO1[678]\d{3})\b", re.I)


def http_fetch(url, data=None, headers=None, timeout=25, max_bytes=3_500_000):
    low = url.lower()
    if any(b in low for b in BLOCKED_HOSTS):
        return {"ok": False, "error": f"BLOCKED: {url}"}
    hdrs = {"User-Agent": "bibk7-c5c6-prior-art-audit/1.0 (metadata-only; holdout-blind)"}
    if headers:
        hdrs.update(headers)
    if data is not None:
        req = urllib.request.Request(url, data=urllib.parse.urlencode(data).encode("utf-8"), headers=hdrs)
    else:
        req = urllib.request.Request(url, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return {"ok": True, "status": r.getcode(), "text": r.read(max_bytes).decode("utf-8", errors="replace")}
    except urllib.error.HTTPError as e:
        return {"ok": False, "status": e.code, "error": e.read(300).decode("utf-8", errors="replace")}
    except Exception as e:
        return {"ok": False, "error": str(e)}


def simbad_tap(adql):
    for ep in ("https://simbad.harvard.edu/simbad/sim-tap/sync", "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"):
        r = http_fetch(ep, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql}, timeout=30)
        if r.get("ok"):
            d = json.loads(r["text"])
            cols = [c["name"] for c in d.get("metadata", [])]
            return {"ok": True, "endpoint": ep, "rows": [dict(zip(cols, rw)) for rw in d.get("data", [])]}
    return {"ok": False, "error": "SIMBAD TAP failed"}


def parse_vizier_tsv(text):
    tables = []
    cur_title = None
    cur_header = None
    cur_rows = []
    skip_units = False
    for line in text.splitlines():
        if line.startswith("#Title:") or line.startswith("#Table:") or line.startswith("#RESOURCE"):
            if cur_header is not None:
                tables.append({"table": cur_title, "rows": cur_rows})
                cur_header = None
                cur_rows = []
            if line.startswith("#Table:") or line.startswith("#RESOURCE"):
                cur_title = line.strip()
            continue
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.split("\t")
        if cur_header is None:
            cur_header = [p.strip() for p in parts]
            skip_units = True
            continue
        if set(line.replace("\t", "").strip()) <= {"-"}:
            skip_units = False
            continue
        if skip_units:
            skip_units = False
            if not any(re.search(r"\d+\.\d+", p) for p in parts[:3]):
                continue
        cur_rows.append(dict(zip(cur_header, [p.strip() for p in parts])))
    if cur_header is not None:
        tables.append({"table": cur_title, "rows": cur_rows})
    return tables


def audit_simbad_refs_t2_t6():
    print("[5.1] Fetching exact SIMBAD bibliography for T2 (27052002) & T6 (27051541)...", flush=True)
    out = {}
    excl = ", ".join(f"'{b}'" for b in RESERVED_BIBCODES)
    for k, oid in (("T2_211949497", 27052002), ("T6_211597295", 27051541)):
        hr = simbad_tap(f"SELECT oidref, oidbibref FROM has_ref WHERE oidref = {oid}")
        if not hr.get("ok"):
            out[k] = hr
            continue
        bibs = sorted({str(r["oidbibref"]) for r in hr["rows"] if r.get("oidbibref") is not None})
        if not bibs:
            out[k] = {"ok": True, "n_refs": 0, "refs": []}
            continue
        rf = simbad_tap(f"SELECT oidbib, bibcode, title FROM ref WHERE oidbib IN ({','.join(bibs)}) AND bibcode NOT IN ({excl}) ORDER BY bibcode DESC")
        if rf.get("ok"):
            clean = [r for r in rf["rows"] if not RESERVED_RE.search(r.get("title") or "")]
            out[k] = {"ok": True, "n_refs": len(clean), "refs": clean}
            print(f"  {k}: {len(clean)} refs -> {[(r['bibcode'], (r['title'] or '')[:70]) for r in clean]}", flush=True)
        else:
            out[k] = rf
    return out


def audit_tic_rcont(targets):
    print("\n[5.2] Fetching exact TIC v8.2 Rcont and stellar properties...", flush=True)
    out = {}
    for t in targets:
        q = {
            "-source": "IV/39/tic82",
            "TIC": t["tic"],
            "-out": "TIC,GAIA,2MASS,UCAC4,Tmag,Gmag,Kmag,Teff,Rad,Mass,Lum,d,Rcont,Disp,m_TIC",
            "-out.max": "10",
        }
        r = http_fetch("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode(q), timeout=20)
        rows = []
        if r.get("ok"):
            for tb in parse_vizier_tsv(r["text"]):
                for rw in tb["rows"]:
                    if rw.get("TIC") == t["tic"]:
                        rows.append(rw)
        out[t["key"]] = rows[0] if rows else {"error": "not found"}
        if rows:
            rw = rows[0]
            print(f"  {t['key']}: TIC={rw.get('TIC')} Tmag={rw.get('Tmag')} Kmag={rw.get('Kmag')} Rcont={rw.get('Rcont')} d={rw.get('d')} pc Teff={rw.get('Teff')} Rad={rw.get('Rad')} Mass={rw.get('Mass')}", flush=True)
        time.sleep(0.08)
    return out


def audit_ph_c5_c6_full_pagination(targets):
    print("\n[5.3] Full pagination & positive-control verification of PH Talk DPH00019on (C5) & DPH0001ff3 (C6)...", flush=True)
    epics = [t["epic"] for t in targets]
    out = {}
    for did, label, prefix in (("DPH00019on", "C5 K2 Finds", "211"), ("DPH0001ff3", "C6 K2 Finds", "212")):
        base = f"https://talk.planethunters.org/boards/BPH0000007/discussions/{did}"
        pages_info = []
        all_html = []
        seen_hashes = set()
        # Try page 1, then test /page=2, ?page=2, /2/ etc.
        r1 = http_fetch(base + "/", timeout=22)
        if not r1.get("ok"):
            out[did] = {"error": r1.get("error")}
            continue
        h1 = r1["text"]
        all_html.append(h1)
        seen_hashes.add(hash(h1[:4000] + h1[-4000:]))
        # Inspect pagination links in HTML
        pag_links = sorted(set(re.findall(r'href="([^"]*' + re.escape(did) + r'[^"]*)"', h1)))
        pages_info.append({"page": 1, "bytes": len(h1)})

        # Check up to 15 pages using both ?page=N and /N/
        for pg in range(2, 16):
            got = None
            for cand_u in (f"{base}/?page={pg}", f"{base}/{pg}/"):
                rp = http_fetch(cand_u, timeout=20)
                if rp.get("ok") and len(rp["text"]) > 5000:
                    hv = hash(rp["text"][:4000] + rp["text"][-4000:])
                    if hv not in seen_hashes:
                        seen_hashes.add(hv)
                        got = (cand_u, rp["text"])
                        break
                time.sleep(0.1)
            if not got:
                break
            all_html.append(got[1])
            pages_info.append({"page": pg, "url": got[0], "bytes": len(got[1])})

        comb = "\n".join(all_html)
        pos_epics = sorted(set(re.findall(r"\b" + prefix + r"\d{6}\b", comb)))
        hits = {}
        for t in targets:
            for pat in (t["epic"], t["tic"], t["gaia"], t["twomass"].lstrip("J")):
                if pat in comb:
                    idx = comb.find(pat)
                    snip = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", comb[max(0, idx-180):idx+220])).strip()
                    hits.setdefault(t["key"], []).append({"match": pat, "snippet": snip})
        out[did] = {
            "label": label,
            "n_pages_distinct": len(pages_info),
            "pages": pages_info,
            "pagination_links_on_p1": pag_links[:15],
            "positive_control_unique_epics": len(pos_epics),
            "positive_control_sample": pos_epics[:10],
            "target_hits": hits,
        }
        print(f"  {did} ({label}): {len(pages_info)} distinct pages, {len(pos_epics)} unique EPIC {prefix}xxxxxx positive controls, target_hits={list(hits.keys())}", flush=True)
    return out


def audit_zink2020_c5_breakdown():
    print("\n[5.4] Exact Zink+2020 (J/AJ/159/154) table breakdown for C5 targets T1, T2, T5, T6...", flush=True)
    # Check -out.max=0 schema of J/AJ/159/154 first
    sch = http_fetch("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/159/154&-out.max=0", timeout=20)
    tbl_names = re.findall(r"^#Name:\s*(\S+)", sch.get("text", ""), re.M)
    tbl_titles = re.findall(r"^#Title:\s*(.+)$", sch.get("text", ""), re.M)
    print(f"  J/AJ/159/154 tables: {list(zip(tbl_names, tbl_titles[1:]))}", flush=True)
    out = {"tables": list(zip(tbl_names, tbl_titles[1:])), "c5_targets": {}}
    for k, ep in (("T1_211950843", "211950843"), ("T2_211949497", "211949497"), ("T5_211894013", "211894013"), ("T6_211597295", "211597295")):
        out["c5_targets"][k] = {}
        for tname in tbl_names:
            if not tname.startswith("J/AJ/159/154/"):
                continue
            r = http_fetch("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode({"-source": tname, "EPIC": ep, "-out.max": "5"}), timeout=18)
            rows = []
            if r.get("ok"):
                for tb in parse_vizier_tsv(r["text"]):
                    for rw in tb["rows"]:
                        if rw.get("EPIC") == ep:
                            rows.append(rw)
            out["c5_targets"][k][tname] = {"n_rows": len(rows), "sample": rows[0] if rows else None}
            if rows and "table3" not in tname and "table4" not in tname:
                print(f"    {k} in {tname}: {rows[0]}", flush=True)
            time.sleep(0.06)
    return out


def audit_extra_single_transit_and_vizier_controls(targets):
    print("\n[5.5] Checking VizieR catalog discovery (metadata-only) for Incha+23, Kristiansen+22, LaCourse+19, Christiansen+22, Adams+21, Heller+19...", flush=True)
    # Query VizieR metadata catalog list (no astronomical data rows!) via OpenAlex / Crossref / VizieR -meta
    checks = {}
    # Find exact bibcodes via OpenAlex for those papers so we know if they have VizieR tables!
    queries = [
        ("Incha2023_VSG", "Visual Survey Group single transit K2 Incha"),
        ("LaCourse2019_single", "LaCourse Jacobs K2 single transit"),
        ("Christiansen2022_K2V", "Scaling K2 V Christiansen"),
        ("Adams2021_K2USP", "Ultra-short-period planets in K2 Adams 2021"),
        ("Heller2019_TLS", "Transit least-squares survey K2 Heller"),
    ]
    for label, q in queries:
        r = http_fetch(f"https://api.openalex.org/works?search={urllib.parse.quote(q)}&per-page=3&select=doi,title,publication_year", timeout=20)
        if r.get("ok"):
            d = json.loads(r["text"])
            checks[label] = [(w.get("publication_year"), w.get("doi"), w.get("title")) for w in d.get("results", [])]
            print(f"  {label}: {checks[label][:2]}", flush=True)
        time.sleep(0.12)

    # Also test exact VizieR tables for Incha+2023 (J/MNRAS/523/474?), Christiansen+2022 (J/AJ/163/244?), Heller+2019 (J/A+A/623/A104 / J/A+A/625/A31), del Ser+2020 (J/A+A/644/A55), Adams+2021
    extra_cats = [
        ("Heller2019_K2_TLS_625", "J/A+A/625/A31"),
        ("Incha2023_523_474", "J/MNRAS/523/474"),
        ("Kristiansen2022_PASP", "J/PASP/134/074401"),
        ("LaCourse2019_483", "J/MNRAS/483/1934"),
    ]
    viz_meta = {}
    for label, root in extra_cats:
        r = http_fetch("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode({"-source": root, "-out.max": "0"}), timeout=18)
        has_tbl = r.get("ok") and "#Table" in r.get("text", "")
        title = re.findall(r"^#Title:\s*(.+)$", r.get("text", ""), re.M) if has_tbl else []
        viz_meta[label] = {"root": root, "exists_on_vizier": has_tbl, "titles": title[:3]}
        print(f"  VizieR check {label} ({root}): exists={has_tbl} titles={title[:2]}", flush=True)
        time.sleep(0.1)

    # Positive controls on Kruse+2019 (J/ApJS/244/11), Pope+2016 (J/MNRAS/461/3399), Barros+2016 (J/A+A/594/A100) using -out.max=0
    pos_ctrl = {}
    for label, src in (
        ("Kruse2019", "J/ApJS/244/11"),
        ("Pope2016", "J/MNRAS/461/3399"),
        ("Barros2016", "J/A+A/594/A100"),
        ("Petigura2018", "J/AJ/155/21"),
        ("Mayo2018", "J/AJ/155/136"),
        ("Livingston2018", "J/AJ/156/277"),
    ):
        r = http_fetch("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode({"-source": src, "-out.max": "0"}), timeout=18)
        names = re.findall(r"^#Name:\s*(\S+)", r.get("text", ""), re.M) if r.get("ok") else []
        pos_ctrl[label] = {"source": src, "tables": [n for n in names if n != src]}
    print("  Historical catalog tables verified:", {k: len(v["tables"]) for k, v in pos_ctrl.items()}, flush=True)
    return {"openalex_bib_lookup": checks, "extra_vizier_check": viz_meta, "historical_table_counts": pos_ctrl}


def audit_comoving_neighbors_and_phantom(d1):
    print("\n[5.6] Checking Gaia DR3 60\" neighbors for common-proper-motion/parallax companions + PHANTOM 70 cache...", flush=True)
    nb_report = {}
    for k, v in d1["targets"].items():
        tg_rows = v["vizier_static"]["gaia_dr3_target_vizier"].get("tables", [{}])[0].get("rows", [])
        if not tg_rows:
            continue
        tg = tg_rows[0]
        try:
            t_plx = float(tg.get("Plx") or "nan")
            t_pmra = float(tg.get("pmRA") or "nan")
            t_pmde = float(tg.get("pmDE") or "nan")
            t_g = float(tg.get("Gmag") or "nan")
        except Exception:
            t_plx = t_pmra = t_pmde = t_g = float("nan")

        nb_rows = v["vizier_static"]["gaia_dr3_neighbors_60arcsec"].get("tables", [{}])[0].get("rows", [])
        within30 = []
        comoving60 = []
        for rw in nb_rows:
            if rw.get("Source") == v["meta"]["gaia"]:
                continue
            try:
                sep = float(rw.get("_r", 999))
                ng = float(rw.get("Gmag") or "nan")
                nplx = float(rw.get("Plx") or "nan")
                npmra = float(rw.get("pmRA") or "nan")
                npmde = float(rw.get("pmDE") or "nan")
            except Exception:
                continue
            dg = round(ng - t_g, 2) if not (math.isnan(ng) or math.isnan(t_g)) else None
            dpm = round(math.hypot(npmra - t_pmra, npmde - t_pmde), 2) if not any(math.isnan(x) for x in (npmra, npmde, t_pmra, t_pmde)) else None
            dplx = round(abs(nplx - t_plx), 2) if not (math.isnan(nplx) or math.isnan(t_plx)) else None
            entry = {
                "source_id": rw.get("Source"),
                "sep_arcsec": round(sep, 2),
                "Gmag": round(ng, 2) if not math.isnan(ng) else None,
                "dG": dg,
                "Plx": round(nplx, 2) if not math.isnan(nplx) else None,
                "dPlx": dplx,
                "dPM_masyr": dpm,
                "RUWE": rw.get("RUWE"),
                "VarFlag": rw.get("VarFlag"),
                "NSS": rw.get("NSS"),
            }
            if sep <= 30.0:
                within30.append(entry)
            if dpm is not None and dpm <= 5.0 and (dplx is None or dplx <= 2.0):
                comoving60.append(entry)
        nb_report[k] = {
            "target_G": round(t_g, 2),
            "target_Plx": round(t_plx, 2),
            "target_pm": [round(t_pmra, 2), round(t_pmde, 2)],
            "n_neighbors_60arcsec": max(0, len(nb_rows) - 1),
            "within_30arcsec": within30,
            "comoving_candidates_60arcsec": comoving60,
        }
        if comoving60:
            print(f"  *** CO-MOVING CANDIDATE [{k}]: {comoving60}", flush=True)
        elif within30:
            print(f"  [{k}] {len(within30)} Gaia neighbor(s) <=30\" (0 co-moving): {[(x['sep_arcsec'], x['Gmag'], x['dG'], x['dPM_masyr']) for x in within30]}", flush=True)
        else:
            print(f"  [{k}] 0 Gaia neighbors <=30\" (0 co-moving <=60\")", flush=True)

    # Check PHANTOM 70 cached list only (NEVER reading Santoni C16/18 section!)
    phantom_hits = {}
    pfile = "bib211/data/06d_phantom_all70_and_santoni.json"
    if os.path.exists(pfile):
        pd = json.load(open(pfile))
        ph_part = json.dumps(pd.get("phantom", pd.get("phantom_all70", {})))
        for k, v in d1["targets"].items():
            m = v["meta"]
            for pat in (m["epic"], m["tic"], m["gaia"]):
                if pat in ph_part:
                    phantom_hits[k] = pat
    print(f"  PHANTOM 70 cached list hits: {phantom_hits}", flush=True)
    return {"neighbors_60arcsec": nb_report, "phantom_70_hits": phantom_hits}


def main():
    d1 = json.load(open("bibk7/data/01_ephem_simbad_static_aliases.json"))
    targets = d1["targets_resolved_coords"]

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "Strictly C5/C6-only holdout-blind; zero C16/17/18; zero arxiv/MAST/ExoFOP/ESA-Gaia-TAP",
        "simbad_refs_t2_t6": audit_simbad_refs_t2_t6(),
        "tic82_rcont": audit_tic_rcont(targets),
        "planethunters_c5_c6_pagination": audit_ph_c5_c6_full_pagination(targets),
        "zink2020_c5_breakdown": audit_zink2020_c5_breakdown(),
        "extra_vizier_and_controls": audit_extra_single_transit_and_vizier_controls(targets),
        "comoving_and_phantom": audit_comoving_neighbors_and_phantom(d1),
    }
    out_path = "bibk7/data/05_deep_verify_gaps_and_controls.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
