#!/usr/bin/env python3
"""
Step 4: Deep verification of every hit, rotation/member/binary flag, Gaia DR3 neighbor,
SIMBAD reference list, VizieR ReadMe flag definitions, repaired Positive Controls
(K2-95b at exact SIMBAD coords + URL-encoded OpenAlex/Crossref/Zenodo),
remaining GitHub issues (S3, S4), and non-VizieR C5 single-dip / C18 catalog coverage check.

Strict compliance:
- Single-threaded, no bytecode (PYTHONDONTWRITEBYTECODE=1 python3 -B)
- Writes strictly inside ./bibres7
- Strictly C16-blind, ZERO arxiv.org/ESA TAP/MAST/ExoFOP, ZERO RV/spectra/epochs
"""
import json
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bibres7/data", exist_ok=True)
BLOCKED_HOSTS = ("arxiv.org", "gea.esac.esa.int", "mast.stsci.edu", "exofop.ipac.caltech.edu")
C16_TEXT_RE = re.compile(r"\b(?:C16|Campaign\s*16|GO16\d{3}|C5\s*[-–]\s*C16|C16\s*[-–]\s*C18)\b", re.IGNORECASE)


def scrub_c16(s):
    if not s:
        return s
    out = []
    for ln in str(s).splitlines():
        if C16_TEXT_RE.search(ln) or re.search(r"\b3(?:2[6-9]\d|3[0-4]\d)\.\d+", ln):
            out.append("[C16-REDACTED]")
        else:
            out.append(ln)
    return "\n".join(out)


def fetch_text(url, headers=None, timeout=22):
    if any(b in url.lower() for b in BLOCKED_HOSTS):
        return 0, "BLOCKED"
    hdrs = {"User-Agent": "bibres7-audit/1.0 (c16-blind; metadata-only)"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status, r.read(2_500_000).decode("utf-8", errors="replace")
    except urllib.error.HTTPError as e:
        return e.code, e.read(500).decode("utf-8", errors="replace")
    except Exception as e:
        return 0, str(e)


def fetch_json(url, headers=None, timeout=22):
    st, txt = fetch_text(url, headers=headers, timeout=timeout)
    if st == 200:
        try:
            return st, json.loads(txt)
        except Exception as e:
            return st, {"parse_error": str(e)}
    return st, {"error": txt[:250]}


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
        cur_r.append(dict(zip(cur_h, [p.strip() for p in parts])))
    if cur_h is not None:
        tables.append({"table": cur_t, "rows": cur_r})
    return tables


def vizier_cfa(source, params):
    q = {"-source": source, "-out.max": "50"}
    q.update(params)
    url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode(q)
    st, txt = fetch_text(url, timeout=22)
    if st != 200:
        return {"ok": False, "status": st}
    tables = parse_vizier_tsv(txt)
    rows = [r for tb in tables for r in tb["rows"]]
    return {"ok": True, "n_rows": len(rows), "sample": rows[:3]}


def verify_positive_controls():
    """Verify K2-95b (EPIC 211916756) at exact SIMBAD coords (129.362735, +18.976673) + biblio APIs."""
    ra, dec = 129.3627346, 18.9766726
    c30 = {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "30", "-out.add": "_r"}
    c60 = {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "60", "-out.add": "_r"}
    out = {"k2_95b_vizier": {}, "biblio_apis": {}}

    checks = [
        ("Pope2016_C5_C6", "J/MNRAS/461/3399", c30),
        ("Kruse2019_C0_C8", "J/ApJS/244/11", c30),
        ("Zink2020_C5", "J/AJ/159/154", c30),
        ("Zink2021_t1_CAMP5", "J/AJ/162/259/table1", {**c30, "CAMP": "5"}),
        ("HU2020_t1_Camp5", "J/ApJS/247/28/table1", {**c30, "Camp": "5", "-out": "_r,Np,EPIC,Camp,Teff,Rstar"}),
        ("HU2020_t3_Camp5", "J/ApJS/247/28/table3", {**c30, "Camp": "5", "-out": "_r,EPIC,Camp,Per"}),
        ("Mann2017_Praesepe_C5", "J/AJ/153/64", c30),
        ("Rizzuto2017_ZEITV_C5", "J/AJ/154/224", c30),
        ("Rebull2017_Praesepe_C5", "J/ApJ/839/92", c30),
        ("Douglas2017_Praesepe_C5", "J/ApJ/842/83", c30),
        ("Rampalli2021_t4_noC16", "J/ApJ/921/167/table4", {**c30, "-out": "_r,EPIC,Prot,Bin,pBin,Qual"}),
        ("Rampalli2021_t3_C5_C18", "J/ApJ/921/167/table3", {**c30, "-out": "_r,EPIC,Prot,C5Prot,C18Prot,Harm,Evol"}),
        ("GaiaDR3_static", "I/355/gaiadr3", {**c30, "-out": "_r,Source,Gmag,RUWE,NSS"}),
    ]
    for lbl, cat, params in checks:
        r = vizier_cfa(cat, params)
        out["k2_95b_vizier"][lbl] = {"ok": r.get("ok"), "n_rows": r.get("n_rows", 0), "row0": (r.get("sample") or [None])[0]}

    # Properly URL-encoded biblio APIs positive control for K2-95 / EPIC 211916756
    q_oa = urllib.parse.quote('"211916756"')
    st_oa, d_oa = fetch_json(f"https://api.openalex.org/works?search={q_oa}&per-page=5")
    q_oa2 = urllib.parse.quote('"K2-95"')
    st_oa2, d_oa2 = fetch_json(f"https://api.openalex.org/works?search={q_oa2}&per-page=5")
    q_cr = urllib.parse.quote('"K2-95"')
    st_cr, d_cr = fetch_json(f"https://api.crossref.org/works?query={q_cr}&rows=5")
    q_zn = urllib.parse.quote('"211916756" OR "K2-95"')
    st_zn, d_zn = fetch_json(f"https://zenodo.org/api/records?q={q_zn}&size=5")
    q_dc = urllib.parse.quote('"K2-95" OR "211916756"')
    st_dc, d_dc = fetch_json(f"https://api.datacite.org/dois?query={q_dc}&page[size]=5")

    out["biblio_apis"] = {
        "openalex_211916756": {"status": st_oa, "count": len(d_oa.get("results", [])) if st_oa == 200 and isinstance(d_oa, dict) else None, "err": d_oa.get("error") if isinstance(d_oa, dict) else None},
        "openalex_K2_95": {"status": st_oa2, "count": len(d_oa2.get("results", [])) if st_oa2 == 200 and isinstance(d_oa2, dict) else None, "titles": [w.get("title") for w in (d_oa2.get("results", [])[:3] if st_oa2 == 200 and isinstance(d_oa2, dict) else [])]},
        "crossref_K2_95": {"status": st_cr, "count": len(d_cr.get("message", {}).get("items", [])) if st_cr == 200 and isinstance(d_cr, dict) else None},
        "zenodo_K2_95_or_211916756": {"status": st_zn, "total": d_zn.get("hits", {}).get("total") if st_zn == 200 and isinstance(d_zn, dict) else None},
        "datacite_K2_95_or_211916756": {"status": st_dc, "total": d_dc.get("meta", {}).get("total") if st_dc == 200 and isinstance(d_dc, dict) else None},
    }
    return out


def retry_github_s3_s4():
    gh_hdrs = {"Accept": "application/vnd.github+json"}
    out = {}
    for key, epic, tic in (("S3_211757404", "211757404", "357266549"), ("S4_211886612", "211886612", "184892738")):
        out[key] = {}
        for term in (epic, tic):
            st, d = fetch_json(f"https://api.github.com/search/issues?q={urllib.parse.quote(term)}&per-page=5", headers=gh_hdrs)
            items = []
            if st == 200 and isinstance(d, dict):
                for it in d.get("items", []):
                    items.append({"repo_url": it.get("html_url"), "title": scrub_c16(it.get("title") or "")})
            out[key][term] = {"status": st, "total_count": d.get("total_count") if isinstance(d, dict) else None, "items": items}
            time.sleep(2.5)
    return out


def fetch_key_readme_defs():
    """Fetch exact VizieR column definitions via -meta.all (zero data rows) for key rotation/binary flags."""
    specs = [
        ("Rebull2017", "J/ApJ/839/92/table2", ["PPer", "SPer", "S/M", "DD", "Shch", "Close", "LC"]),
        ("Douglas2017", "J/ApJ/842/83/table2", ["Prot1", "Q1", "Clean?", "MP?", "SE?", "Bl?", "Bin?", "P"]),
        ("Douglas2019", "J/ApJ/879/100/table2", ["Prot", "dCMD", "SFlag", "epsi"]),
        ("Rampalli2021_t4", "J/ApJ/921/167/table4", ["dPM", "dbprp", "dgrp", "mPer", "aBin", "pBin", "lBin", "WBin", "Bin", "Prot", "Qual", "Evol"]),
        ("Rampalli2021_t3", "J/ApJ/921/167/table3", ["C5Prot", "C5SProt", "C5Q", "C18Prot", "C18Q", "Harm", "Mult", "Evol"]),
        ("GodoyRivera2021", "J/ApJS/257/46/table2", ["Delta", "Pmemb", "Class", "FlagMT"]),
        ("Long2023", "J/ApJS/268/30/table5", ["BinPhot", "BinRUWE", "SB", "PRot", "PSNR"]),
        ("Pancino2026", "J/A+A/711/A67/table2", ["StarSample", "FlagBin", "PerRot"]),
        ("ReinholdHekker2020", "J/A+A/635/A43/table2", ["Prot", "e_Prot", "HPeak", "Rvar", "Campaign"]),
    ]
    out = {}
    for lbl, tbl, cols in specs:
        url = f"https://vizier.cfa.harvard.edu/viz-bin/votable?-source={urllib.parse.quote(tbl)}&-meta.all"
        st, xml = fetch_text(url, timeout=18)
        defs = {}
        if st == 200:
            for fm in re.finditer(r'<FIELD\s+name="([^"]+)"[^>]*>(.*?)</FIELD>', xml, re.S):
                fn = fm.group(1)
                if fn in cols:
                    dm = re.search(r'<DESCRIPTION>(.*?)</DESCRIPTION>', fm.group(2), re.S)
                    desc = re.sub(r"\s+", " ", dm.group(1)).strip() if dm else ""
                    defs[fn] = scrub_c16(desc)
        out[lbl] = {"table": tbl, "status": st, "defs": defs}
    return out


def check_published_nonvizier_c5_c18_tables():
    """
    Check public non-arXiv, non-MAST, non-ExoFOP machine-readable/Zenodo/journal metadata
    for C5 single-transit & C18 catalogs absent from VizieR:
    - LaCourse & Jacobs (2019), AJ 157, 84 (K2 single transits)
    - de Leon et al. (2021), MNRAS 508, 195 (K2 C18 validated planets)
    - Incha et al. (2023), MNRAS 523, 474 (VSG K2 single transits)
    - Dholakia et al. (2020), AJ 159, 93 / non-consecutive K2
    Also check if any Zenodo deposit exists for these papers (C16-filtered).
    """
    out = {}
    queries = {
        "LaCourse2019_AJ157_84": "10.3847/1538-3881/aaf433",
        "deLeon2021_MNRAS508_195": "10.1093/mnras/stab2305",
        "Incha2023_VSG": "Visual Survey Group K2 single transit Incha",
        "Christiansen2022_ScalingK2_V": "Scaling K2 V Christiansen",
    }
    for lbl, q in queries.items():
        if q.startswith("10."):
            st, d = fetch_json(f"https://api.crossref.org/works/{urllib.parse.quote(q)}")
            if st == 200 and isinstance(d, dict):
                m = d.get("message", {})
                out[lbl] = {"doi": m.get("DOI"), "title": (m.get("title") or [""])[0], "url": m.get("URL"), "year": (m.get("published", {}).get("date-parts") or [[None]])[0][0]}
            else:
                out[lbl] = {"status": st}
        else:
            st, d = fetch_json(f"https://api.crossref.org/works?query={urllib.parse.quote(q)}&rows=2")
            if st == 200 and isinstance(d, dict):
                its = d.get("message", {}).get("items", [])
                out[lbl] = [{"doi": it.get("DOI"), "title": (it.get("title") or [""])[0]} for it in its[:2]]
            else:
                out[lbl] = {"status": st}
        time.sleep(0.15)

    # Check if IOP / AAS machine-readable Table 1 of LaCourse & Jacobs 2019 (AJ 157, 84) is on CDS/Zenodo
    st_z, dz = fetch_json("https://zenodo.org/api/records?q=%22LaCourse%22+AND+%22single%22+AND+%22K2%22&size=5")
    out["zenodo_lacourse_check"] = {"status": st_z, "total": dz.get("hits", {}).get("total") if st_z == 200 and isinstance(dz, dict) else None}
    st_z2, dz2 = fetch_json("https://zenodo.org/api/records?q=%22Incha%22+AND+%22K2%22&size=5")
    out["zenodo_incha_check"] = {"status": st_z2, "total": dz2.get("hits", {}).get("total") if st_z2 == 200 and isinstance(dz2, dict) else None}
    st_z3, dz3 = fetch_json("https://zenodo.org/api/records?q=%22de%20Leon%22+AND+%22K2%22+AND+%22Campaign%2018%22&size=5")
    out["zenodo_deleon_check"] = {"status": st_z3, "total": dz3.get("hits", {}).get("total") if st_z3 == 200 and isinstance(dz3, dict) else None}
    return out


def extract_complete_target_dossiers():
    """Extract exact detailed rows for all 7 targets from Steps 1, 2, 3."""
    d1 = json.load(open("bibres7/data/01_ident_ephem_simbad_bibk3.json"))
    d2 = json.load(open("bibres7/data/02_vizier_vsx_gaia_k2_audit.json"))
    d3 = json.load(open("bibres7/data/03_citizensci_zenodo_k2ojos_bib.json"))

    dossiers = {}
    for key, t1 in d1["targets"].items():
        s = t1["sample"]
        t2 = d2["targets"][key]
        gid = s["gaia"]
        epic = s["epic"]
        tic = s["tid"]

        # 1. Exact Gaia DR3 row for target + neighbors <= 30"
        g_rows = []
        g_res = t2["static_and_gaia_dr3"].get("GaiaDR3_static_60", {})
        if g_res.get("ok") and g_res.get("tables"):
            g_rows = g_res["tables"][0]["rows"]
        gaia_self = next((r for r in g_rows if str(r.get("Source", "")).strip() == gid), None)
        gaia_nb_30 = []
        for r in g_rows:
            if str(r.get("Source", "")).strip() == gid:
                continue
            try:
                sep = float(r.get("_r", 999))
            except Exception:
                sep = 999
            if sep <= 30.0:
                gaia_nb_30.append({
                    "source_id": r.get("Source"),
                    "sep_arcsec": round(sep, 2),
                    "Gmag": r.get("Gmag"),
                    "BP_RP": r.get("BP-RP"),
                    "RUWE": r.get("RUWE"),
                    "VarFlag": r.get("VarFlag"),
                    "NSS": r.get("NSS"),
                })
        gaia_nb_30.sort(key=lambda x: x["sep_arcsec"])

        # 2. Exact TIC v8.2 row (contratio / Rcont)
        tic_self = None
        tic_res = t2["static_and_gaia_dr3"].get("TIC82_60", {})
        if tic_res.get("ok") and tic_res.get("tables"):
            tic_self = next((r for r in tic_res["tables"][0]["rows"] if str(r.get("TIC", "")).strip() == tic), None)

        # 3. Exact AllWISE & UCAC4
        allwise = (t2["static_and_gaia_dr3"].get("AllWISE_15", {}).get("tables") or [{}])[0].get("rows", [None])[0]
        ucac4 = (t2["static_and_gaia_dr3"].get("UCAC4_15", {}).get("tables") or [{}])[0].get("rows", [None])[0]

        # 4. Gaia DR3 NSS / Vari hits on target or neighbors
        gaia_vari_nss_hits = {}
        for lbl in ("GaiaDR3_NSS_tbooc_60", "GaiaDR3_NSS_tboeb_60", "GaiaDR3_vclass_60", "GaiaDR3_veb_180", "GaiaDR3_vrm_60", "GaiaDR3_vst_60"):
            r = t2["static_and_gaia_dr3"].get(lbl, {})
            if r.get("ok") and r.get("n_rows", 0) > 0:
                gaia_vari_nss_hits[lbl] = r["tables"][0]["rows"][:5]

        # 5. All K2 survey hits (distinguishing self vs neighbor!)
        k2_self_hits = {}
        k2_nb_hits = {}
        for lbl, r in t2["k2_c5_c18_surveys"].items():
            if r.get("ok") and r.get("n_rows", 0) > 0:
                all_r = [rw for tb in r["tables"] for rw in tb["rows"]]
                self_r = [rw for rw in all_r if (str(rw.get("EPIC", "")).strip() == epic or float(rw.get("_r", 999) or 999) <= 5.0)]
                nb_r = [rw for rw in all_r if rw not in self_r]
                if self_r:
                    k2_self_hits[lbl] = self_r[:5]
                if nb_r:
                    k2_nb_hits[lbl] = [{"_r": x.get("_r"), "EPIC": x.get("EPIC"), "Np": x.get("Np"), "Per": x.get("Per")} for x in nb_r[:5]]

        # 6. All Praesepe / Rotation / Binary hits (distinguishing self vs neighbor!)
        rot_self_hits = {}
        rot_nb_hits = {}
        for lbl, r in t2["praesepe_rot_binary"].items():
            if r.get("ok") and r.get("n_rows", 0) > 0:
                all_r = [rw for tb in r["tables"] for rw in tb["rows"]]
                self_r = [
                    rw for rw in all_r
                    if (
                        str(rw.get("EPIC", "")).strip() == epic
                        or str(rw.get("Gaia", "")).strip() == gid
                        or str(rw.get("GaiaDR3", "")).strip() == gid
                        or str(rw.get("GaiaDR2", "")).strip() == gid
                        or str(rw.get("Source", "")).strip() == gid
                        or float(rw.get("_r", 999) or 999) <= 5.0
                    )
                ]
                nb_r = [rw for rw in all_r if rw not in self_r]
                if self_r:
                    rot_self_hits[lbl] = self_r[:5]
                if nb_r:
                    rot_nb_hits[lbl] = [{"_r": x.get("_r"), "Name": x.get("Name"), "GaiaDR3": x.get("GaiaDR3"), "Prob": x.get("Prob")} for x in nb_r[:5]]

        # 7. All Variable / EB / TESS hits (self <=5" + near neighbors <=60")
        var_self_hits = {}
        var_nb_hits = {}
        for lbl, r in t2["var_eb_tess"].items():
            if r.get("ok") and r.get("n_rows", 0) > 0:
                all_r = [rw for tb in r["tables"] for rw in tb["rows"]]
                self_r = [rw for rw in all_r if float(rw.get("_r", 999) or 999) <= 5.0 or str(rw.get("TIC", "")).strip() == tic]
                nb_r = [rw for rw in all_r if rw not in self_r]
                if self_r:
                    var_self_hits[lbl] = self_r[:5]
                if nb_r:
                    nb_r_sorted = sorted(nb_r, key=lambda x: float(x.get("_r", 999) or 999))
                    var_nb_hits[lbl] = [
                        {k2: x.get(k2) for k2 in ("_r", "Name", "Type", "Period", "Per", "predClass", "predClassProb", "Class") if k2 in x}
                        for x in nb_r_sorted[:3]
                    ]

        # 8. SIMBAD refs planet/transit/EB/binary keyword scan
        simbad_refs = t1["simbad"].get("target_bibliography", {}).get("refs", [])
        simbad_flagged = [
            r for r in simbad_refs
            if re.search(r"planet|transit|eclips|candidate|\beb\b|binary|binaries|rotat|praesepe|beehive|m44|2632", r.get("title") or "", re.I)
        ]

        # 9. Step 3 Zenodo / GitHub hits
        zn = d3["zenodo_biblio_github"]["zenodo_ids"].get(key, {})
        gh = d3["zenodo_biblio_github"]["github_issues"].get(key, {})

        dossiers[key] = {
            "epic": epic,
            "tic": tic,
            "gaia": gid,
            "gaia_self": gaia_self,
            "gaia_neighbors_30arcsec": gaia_nb_30,
            "gaia_total_60arcsec": max(0, len(g_rows) - (1 if gaia_self else 0)),
            "gaia_vari_nss_hits": gaia_vari_nss_hits,
            "tic82_self": tic_self,
            "allwise": allwise,
            "ucac4": ucac4,
            "k2_self_hits": k2_self_hits,
            "k2_nb_hits": k2_nb_hits,
            "rot_bin_self_hits": rot_self_hits,
            "rot_bin_nb_hits": rot_nb_hits,
            "var_eb_tess_self_hits": var_self_hits,
            "var_eb_tess_nb_hits": var_nb_hits,
            "simbad_n_refs": len(simbad_refs),
            "simbad_all_refs": simbad_refs,
            "simbad_flagged_refs": simbad_flagged,
            "zenodo_records": zn.get("records", []),
            "github_issues": gh,
        }
    return dossiers


def main():
    out = {"generated_utc": datetime.now(timezone.utc).isoformat()}

    print("[Step 4.1] Positive controls (K2-95b exact coords + URL-encoded biblio APIs)...", flush=True)
    out["positive_controls_verified"] = verify_positive_controls()
    print("  K2-95b VizieR:", {k: v["n_rows"] for k, v in out["positive_controls_verified"]["k2_95b_vizier"].items()}, flush=True)
    print("  Biblio APIs:", out["positive_controls_verified"]["biblio_apis"], flush=True)

    print("\n[Step 4.2] Retrying GitHub issues for S3 & S4...", flush=True)
    out["github_retry_s3_s4"] = retry_github_s3_s4()
    print("  GitHub retry:", out["github_retry_s3_s4"], flush=True)

    print("\n[Step 4.3] Fetching VizieR column definitions (-meta.all)...", flush=True)
    out["vizier_column_defs"] = fetch_key_readme_defs()
    for k, v in out["vizier_column_defs"].items():
        print(f"  Defs {k} (st={v['status']}): {list(v['defs'].keys())}", flush=True)

    print("\n[Step 4.4] Checking non-VizieR C5 single-dip / C18 publications...", flush=True)
    out["nonvizier_c5_c18_refs"] = check_published_nonvizier_c5_c18_tables()
    print("  Non-VizieR check:", json.dumps(out["nonvizier_c5_c18_refs"], indent=2), flush=True)

    print("\n[Step 4.5] Compiling complete 7-target dossiers...", flush=True)
    out["target_dossiers"] = extract_complete_target_dossiers()
    for k, d in out["target_dossiers"].items():
        print(f"\n--- {k} (EPIC {d['epic']} / TIC {d['tic']}) ---", flush=True)
        gs = d["gaia_self"] or {}
        ts = d["tic82_self"] or {}
        print(f"  Gaia: G={gs.get('Gmag')} BP-RP={gs.get('BP-RP')} plx={gs.get('Plx')} RUWE={gs.get('RUWE')} IPD={gs.get('IPDfmp')} Var={gs.get('VarFlag')} NSS={gs.get('NSS')} | TIC Rcont={ts.get('contratio')}", flush=True)
        print(f"  Gaia nb <=30\": {d['gaia_neighbors_30arcsec']} | vari/nss hits: {d['gaia_vari_nss_hits']}", flush=True)
        print(f"  K2 self hits: { {kk: len(vv) for kk, vv in d['k2_self_hits'].items()} }", flush=True)
        print(f"  Rot/Bin self hits: { {kk: vv[0] for kk, vv in d['rot_bin_self_hits'].items()} }", flush=True)
        print(f"  Rot/Bin nb hits: {d['rot_bin_nb_hits']}", flush=True)
        print(f"  Var/EB/TESS self hits: {d['var_eb_tess_self_hits']}", flush=True)
        print(f"  Zenodo recs: {d['zenodo_records']}", flush=True)
        print(f"  GitHub: {d['github_issues']}", flush=True)

    out_path = "bibres7/data/04_deep_verify_and_controls.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path} ({os.path.getsize(out_path)} bytes)", flush=True)


if __name__ == "__main__":
    main()
