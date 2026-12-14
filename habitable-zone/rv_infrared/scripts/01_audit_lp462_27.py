#!/usr/bin/env python3
"""Step 1: Comprehensive audit of LP 462-27 (GJ 4333 / J23216+172 / HIP 115332):
1) Target aliases (SIMBAD / TIC / Gaia / 2MASS / Karmn / GJ / HIP / LP)
2) Stellar parameters & Kopparapu (2014) HZ placements (conservative & optimistic)
3) Prior CARMENES DR1 + Tal-Or+2019 HIRES + CLS HIRES audit (including exact HIRES exposure overlap audit!)
4) Window function aliases, stellar rotation P_rot & P_rot/3 audit, CARMENES VIS+NIR & CAB CRX check
5) Early prior-report veto check across NEA, ExoFOP (raw JSON + community tags/notes/files, NO flux),
   Zenodo 24033274 + general Zenodo search, arXiv/SciX, Skydex, Exofinder.
"""
import io
import json
import math
import re
import time
import urllib.parse
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = ROOT.parent
RV_NEON = WORKSPACE / "rv_neon"
RV_COORD = WORKSPACE / "rv_coord"
REFS = WORKSPACE / "refs"
REPORTS = ROOT / "reports"
LOGS = ROOT / "logs"
REPORTS.mkdir(parents=True, exist_ok=True)
LOGS.mkdir(parents=True, exist_ok=True)

import sys
sys.path.insert(0, str(RV_COORD / "scripts"))
import rv_engine as rve


def kopparapu_hz_full(mass, rad, teff):
    tc = float(np.clip(teff, 2600.0, 7200.0))
    ts = tc - 5780.0
    lum = (rad ** 2) * ((teff / 5778.0) ** 4)
    def seff(s0, a, b, c, d):
        return s0 + a * ts + b * ts**2 + c * ts**3 + d * ts**4
    # Kopparapu et al. (2014) 1 M_earth limits:
    # Optimistic: Recent Venus -> Early Mars
    # Conservative: Runaway Greenhouse -> Maximum Greenhouse
    s_rv = seff(1.776, 2.136e-4, 2.533e-8, -1.332e-11, -3.097e-15)
    s_rg = seff(1.107, 1.332e-4, 1.580e-8, -8.308e-12, -1.931e-15)
    s_mg = seff(0.356, 6.171e-5, 1.698e-9, -3.198e-12, -5.575e-16)
    s_em = seff(0.320, 5.547e-5, 1.526e-9, -2.874e-12, -5.011e-16)
    def p_from_s(s):
        a_au = math.sqrt(lum / s)
        return 365.25636 * (a_au ** 1.5) / math.sqrt(mass), a_au
    p_rv, a_rv = p_from_s(s_rv)
    p_rg, a_rg = p_from_s(s_rg)
    p_mg, a_mg = p_from_s(s_mg)
    p_em, a_em = p_from_s(s_em)
    return {
        "lum_lsun": lum,
        "opt_in_d": p_rv, "opt_in_au": a_rv,
        "cons_in_d": p_rg, "cons_in_au": a_rg,
        "cons_out_d": p_mg, "cons_out_au": a_mg,
        "opt_out_d": p_em, "opt_out_au": a_em,
    }


def query_simbad_aliases(ident: str):
    """Query SIMBAD script/TAP for all identifiers of LP 462-27."""
    out = {"status": "init", "aliases": [], "main_id": "", "sp_type": "", "fluxes": {}}
    # Try SIMBAD script endpoint (lightweight, reliable)
    script = (
        "format object \"%MAIN_ID|%COO(d;A)|%COO(d;D)|%SP(S)|%FLUXLIST(V;F)|%FLUXLIST(J;F)|%FLUXLIST(H;F)|%FLUXLIST(K;F)\"\n"
        f"query id {ident}\n"
        "format object \"%IDLIST\"\n"
        f"query id {ident}\n"
    )
    try:
        r = requests.post(
            "https://simbad.cds.unistra.fr/simbad/sim-script",
            data={"script": script},
            timeout=20,
        )
        if r.status_code == 200 and "::data::" in r.text:
            data_part = r.text.split("::data::", 1)[1].strip()
            lines = [ln.strip() for ln in data_part.splitlines() if ln.strip()]
            if lines:
                parts = [p.strip() for p in lines[0].split("|")]
                out["main_id"] = parts[0] if len(parts) > 0 else ""
                out["ra_simbad"] = parts[1] if len(parts) > 1 else ""
                out["dec_simbad"] = parts[2] if len(parts) > 2 else ""
                out["sp_type"] = parts[3] if len(parts) > 3 else ""
                out["fluxes"] = {
                    "V": parts[4] if len(parts) > 4 else "",
                    "J": parts[5] if len(parts) > 5 else "",
                    "H": parts[6] if len(parts) > 6 else "",
                    "K": parts[7] if len(parts) > 7 else "",
                }
            aliases = []
            for ln in lines[1:]:
                for tok in re.split(r"\s{2,}", ln):
                    tok = tok.strip()
                    if tok:
                        aliases.append(tok)
            out["aliases"] = sorted(set(aliases))
            out["status"] = "ok"
            return out
        else:
            out["status"] = f"http_{r.status_code}"
    except Exception as e:
        out["status"] = f"err:{type(e).__name__}:{str(e)[:80]}"
    return out


def check_zenodo_24033274_and_search(aliases):
    res = {"record_24033274": {}, "search_hits": []}
    try:
        r = requests.get("https://zenodo.org/api/records/24033274", timeout=20)
        if r.status_code == 200:
            d = r.json()
            meta = d.get("metadata", {})
            files = [f.get("key") for f in d.get("files", [])]
            desc = re.sub(r"<[^>]+>", " ", str(meta.get("description", "")))
            res["record_24033274"] = {
                "status": "ok",
                "title": meta.get("title", ""),
                "publication_date": meta.get("publication_date", ""),
                "creators": [c.get("name") for c in meta.get("creators", [])[:5]],
                "files": files[:20],
                "mentions_target": any(a.lower() in (meta.get("title", "") + " " + desc + " " + " ".join(files)).lower()
                                       for a in ["462-27", "4333", "23216+172", "115332"]),
                "description_snippet": desc[:400],
            }
        else:
            res["record_24033274"] = {"status": f"http_{r.status_code}"}
    except Exception as e:
        res["record_24033274"] = {"status": f"err:{e}"}

    for q in ['"LP 462-27"', '"GJ 4333"', '"J23216+172"', '"HIP 115332"', '"Gl 4333"']:
        try:
            r = requests.get("https://zenodo.org/api/records", params={"q": q, "size": 5}, timeout=15)
            if r.status_code == 200:
                hits = r.json().get("hits", {}).get("hits", [])
                for h in hits:
                    res["search_hits"].append({
                        "query": q,
                        "id": h.get("id"),
                        "title": h.get("metadata", {}).get("title", "")[:140],
                        "date": h.get("metadata", {}).get("publication_date", ""),
                    })
            time.sleep(0.2)
        except Exception:
            pass
    return res


def check_exofop_detailed(tic: int):
    if not tic or tic <= 0:
        return {"status": "no_tic"}
    url = f"https://exofop.ipac.caltech.edu/tess/target.php?id={int(tic)}&json"
    try:
        r = requests.get(url, timeout=20)
        r.raise_for_status()
        d = r.json()
        return {
            "status": "ok",
            "basic_info": d.get("basic_info", {}),
            "coordinates": d.get("coordinates", {}),
            "stellar_parameters_count": len(d.get("stellar_parameters", []) or []),
            "tois": d.get("tois", []) or [],
            "ctois": d.get("ctois", []) or [],
            "tags": d.get("tags", []) or [],
            "notes": d.get("notes", []) or [],
            "files": [{"name": f.get("file_name"), "type": f.get("type"), "tag": f.get("tag"), "desc": f.get("description")}
                      for f in (d.get("files", []) or [])],
            "spectroscopy": d.get("spectroscopy", []) or [],
            "imaging": d.get("imaging", []) or [],
        }
    except Exception as e:
        return {"status": f"err:{e}"}


def check_nea_comprehensive(ra: float, dec: float, aliases):
    tap = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
    out = {}
    for tbl, cols in [
        ("ps", "distinct pl_name, hostname, pl_orbper, pl_bmasse, disc_year, pl_refname"),
        ("pscomppars", "pl_name, hostname, pl_orbper, pl_bmasse, disc_year"),
        ("toi", "toi, tid, tfopwg_disp, pl_orbper, pl_rade"),
    ]:
        try:
            q = f"select {cols} from {tbl} where ra between {ra-0.05:.5f} and {ra+0.05:.5f} and dec between {dec-0.05:.5f} and {dec+0.05:.5f}"
            r = requests.post(tap, data={"query": q, "format": "csv"}, timeout=20)
            if r.status_code == 200:
                df = pd.read_csv(io.BytesIO(r.content))
                out[tbl] = df.to_dict(orient="records")
            else:
                out[tbl] = f"http_{r.status_code}"
        except Exception as e:
            out[tbl] = f"err:{e}"
    return out


def check_arxiv_and_scix(queries):
    hits = []
    seen = set()
    for qstr in queries:
        q = f'all:"{qstr}"'
        url = "http://export.arxiv.org/api/query?" + urllib.parse.urlencode({
            "search_query": q, "start": 0, "max_results": 15,
            "sortBy": "submittedDate", "sortOrder": "descending",
        })
        try:
            r = requests.get(url, timeout=20)
            entries = re.findall(r"<entry>(.*?)</entry>", r.text, flags=re.S)
            for ent in entries:
                aid = re.search(r"<id>(.*?)</id>", ent)
                ttl = re.search(r"<title>(.*?)</title>", ent, flags=re.S)
                pub = re.search(r"<published>(.*?)</published>", ent)
                summ = re.search(r"<summary>(.*?)</summary>", ent, flags=re.S)
                if aid and aid.group(1) not in seen:
                    seen.add(aid.group(1))
                    title_s = re.sub(r"\s+", " ", ttl.group(1)).strip() if ttl else ""
                    summ_s = re.sub(r"\s+", " ", summ.group(1)).strip() if summ else ""
                    hits.append({
                        "query": qstr,
                        "id": aid.group(1).split("/")[-1],
                        "published": pub.group(1)[:10] if pub else "",
                        "title": title_s,
                        "mentions_23d": bool(re.search(r"\b2[345](\.\d+)?\s*(d|day|days)\b", summ_s, re.I)),
                        "mentions_planet_or_rv": bool(re.search(r"planet|radial velocity|spirou|carmenes|hires|neid|maroon|sophie|harps", summ_s, re.I)),
                        "summary_snippet": summ_s[:300],
                    })
            time.sleep(0.4)
        except Exception:
            pass
    return hits


def check_local_trees(aliases, tic):
    def norm(s):
        return re.sub(r"[^a-z0-9]", "", str(s).lower())
    sky = (REFS / "sky_tree.txt").read_text().splitlines() if (REFS / "sky_tree.txt").exists() else []
    exo = (REFS / "exo_tree.txt").read_text().splitlines() if (REFS / "exo_tree.txt").exists() else []
    tokens = sorted(set(norm(a) for a in aliases if len(norm(a)) >= 5))
    if tic and tic > 0:
        tokens.append(str(tic))
    sky_hits = [l for l in sky if any(t in norm(l) for t in tokens)]
    exo_hits = [l for l in exo if (tic and tic > 0 and str(tic) in l) or any(t in norm(l) for t in tokens)]
    return {"skydex_lines": len(sky), "exofinder_lines": len(exo), "skydex_hits": sky_hits[:20], "exofinder_hits": exo_hits[:20]}


def audit_prior_datasets():
    """Audit CARMENES DR1, Tal-Or+19 HIRES, and CLS HIRES for LP 462-27 (read-only!),
    including exact HIRES exposure overlap audit, window aliases, rotation P_rot & P_rot/3."""
    cat = pd.read_parquet(RV_NEON / "data/carmenes_catalog_hz.parquet")
    s = cat[cat["carmenes_id"] == "J23216+172"].iloc[0]
    rv_all = pd.read_parquet(RV_NEON / "data/carmenes_rvs.parquet")
    carm = rv_all[rv_all["object"] == "J23216+172"].copy().sort_values("bjd").reset_index(drop=True)

    # Check if CAB chromatic CSV exists in rv_neon/data/cab_vet
    cab_files = list((RV_NEON / "data/cab_vet").glob("*23216*"))

    # Read Tal-Or+19 and CLS HIRES (already opened in rv_coord/data/holdout_prongC_hires and $PREV cls6)
    talor_path = RV_COORD / "data/holdout_prongC_hires/HIP115332_talor19.csv"
    talor = pd.read_csv(talor_path) if talor_path.exists() else pd.DataFrame()
    import os
    prev_env = os.environ.get("PREV", "")
    prev_dir = Path(prev_env) if prev_env else None
    cls_df = pd.read_parquet(prev_dir / "data/rv/cls6.parquet") if (prev_dir and (prev_dir / "data/rv/cls6.parquet").exists()) else pd.DataFrame(columns=["CPS", "BJD", "Inst"])
    cls_sub = cls_df[cls_df["CPS"].astype(str).str.lower() == "hip115332"].copy().sort_values("BJD").reset_index(drop=True)

    # Exact exposure-by-exposure overlap audit between Tal-Or+19 and CLS!
    overlap_audit = {}
    if len(talor) and len(cls_sub):
        t_t = talor["bjd"].to_numpy()
        t_c = cls_sub["BJD"].to_numpy()
        # Pairwise nearest difference in days
        diffs_tc = np.min(np.abs(t_t[:, None] - t_c[None, :]), axis=1)
        diffs_ct = np.min(np.abs(t_c[:, None] - t_t[None, :]), axis=1)
        n_exact_1min = int(np.sum(diffs_tc < 1.0 / 1440.0))
        n_same_night = int(np.sum(diffs_tc < 0.5))
        n_cls_unique_nights = int(np.sum(diffs_ct >= 0.5))
        n_talor_unique_nights = int(np.sum(diffs_tc >= 0.5))
        overlap_audit = {
            "talor_n_exp": int(len(talor)),
            "talor_n_nights": int(np.floor(t_t).nunique() if hasattr(t_t, "nunique") else len(np.unique(np.floor(t_t)))),
            "talor_bjd_min": float(t_t.min()), "talor_bjd_max": float(t_t.max()),
            "cls_n_exp": int(len(cls_sub)),
            "cls_n_nights": int(len(np.unique(np.floor(t_c)))),
            "cls_bjd_min": float(t_c.min()), "cls_bjd_max": float(t_c.max()),
            "cls_instruments": cls_sub["Inst"].value_counts().to_dict(),
            "talor_matched_in_cls_within_1min": n_exact_1min,
            "talor_matched_in_cls_within_halfday": n_same_night,
            "talor_unique_not_in_cls": n_talor_unique_nights,
            "cls_unique_not_in_talor": n_cls_unique_nights,
            "note": "Tal-Or+2019 and CLS share Keck/HIRES raw spectra up to 2014; CLS adds post-2014 HIRES nights. Never combine overlapping epochs!",
        }

    # CARMENES DR1 window function & rotation harmonics audit
    d = carm.dropna(subset=["bjd", "a_rv", "err_a_rv"]).sort_values("bjd").reset_index(drop=True)
    med = float(np.median(d["a_rv"]))
    mad = 1.4826 * float(np.median(np.abs(d["a_rv"] - med)))
    d = d[np.abs(d["a_rv"] - med) <= max(5.0 * mad, 30.0)].reset_index(drop=True)
    t_carm = d["bjd"].to_numpy()
    t_rel = t_carm - t_carm.mean()
    # Window function power at key aliases
    freqs_wf = np.linspace(1.0 / 1000.0, 0.5, 20000)
    w_pow = np.abs(np.mean(np.exp(-2j * np.pi * freqs_wf[:, None] * t_rel[None, :]), axis=1)) ** 2
    # Top window peaks (P > 2 d)
    top_wf = []
    # Check specific window frequencies: 1 yr (365.25d), synodic month (29.53d), and beats with P_rot (68d, 74.7d) and 23.47d
    for label, p_test in [
        ("1yr_365.25d", 365.25), ("0.5yr_182.6d", 182.625), ("lunar_29.53d", 29.53),
        ("cand_23.47d", 23.4705), ("alt_25.16d", 25.1624),
        ("beat_23.47_vs_25.16", 1.0 / abs(1.0/23.4705 - 1.0/25.1624)),
        ("beat_23.47_1yr_plus", 1.0 / (1.0/23.4705 + 1.0/365.25)),
        ("beat_23.47_1yr_minus", 1.0 / (1.0/23.4705 - 1.0/365.25)),
    ]:
        f = 1.0 / p_test
        pw = float(np.abs(np.mean(np.exp(-2j * np.pi * f * t_rel))) ** 2)
        top_wf.append({"label": label, "period_d": round(p_test, 3), "window_power": round(pw, 4)})

    # Check CARMENES raw rv vs a_rv (NZP-corrected) & activity indices at 23.47d and 68-75d
    act_cols = [c for c in ["crx", "dlw", "halpha", "caii_irt1", "caii_irt2", "caii_irt3", "nad1", "nad2", "ccf_fwhm", "ccf_bis", "ccf_contrast", "berv"] if c in d.columns]
    act_audit = {}
    for col in act_cols:
        sub = d.dropna(subset=[col])
        if len(sub) < 15 or sub[col].std() <= 0:
            continue
        ts = sub["bjd"].to_numpy() - t_carm.mean()
        vs = sub[col].to_numpy()
        X0 = np.column_stack([np.ones_like(ts), ts / 365.25])
        b0, _, _, _ = np.linalg.lstsq(X0, vs, rcond=None)
        rss0 = float(np.sum((vs - X0 @ b0)**2))
        col_res = {"n": int(len(sub))}
        for tag, per in [("23.47d", 23.4705), ("25.16d", 25.1624), ("67.86d", 67.857), ("74.7d", 74.7)]:
            om = 2.0 * np.pi / per
            X1 = np.column_stack([X0, np.cos(om * ts), np.sin(om * ts)])
            b1, _, _, _ = np.linalg.lstsq(X1, vs, rcond=None)
            rss1 = float(np.sum((vs - X1 @ b1)**2))
            df2 = len(sub) - X1.shape[1]
            F = ((rss0 - rss1) / 2.0) / (rss1 / df2)
            col_res[f"p_{tag}"] = round(float(stats.f.sf(F, 2, df2)), 5)
        # Also find strongest period in [10, 150] d
        pgrid = np.linspace(10.0, 150.0, 1401)
        best_p, best_f = 0.0, 0.0
        for pp in pgrid:
            om = 2.0 * np.pi / pp
            X1 = np.column_stack([X0, np.cos(om * ts), np.sin(om * ts)])
            b1, _, _, _ = np.linalg.lstsq(X1, vs, rcond=None)
            rss1 = float(np.sum((vs - X1 @ b1)**2))
            F = ((rss0 - rss1) / 2.0) / (rss1 / (len(sub) - X1.shape[1]))
            if F > best_f:
                best_f, best_p = F, pp
        col_res["peak_period_d"] = round(float(best_p), 2)
        col_res["peak_p"] = round(float(stats.f.sf(best_f, 2, len(sub) - 4)), 6)
        act_audit[col] = col_res

    # Check TIC from nearby.csv
    if prev_dir and (prev_dir / "results/nearby.csv").exists():
        nb = pd.read_csv(prev_dir / "results/nearby.csv", usecols=["tic", "ra16", "dec16", "mass", "rad", "color", "parallax", "ruwe"]).dropna(subset=["ra16", "dec16"])
        dra = (nb["ra16"] - float(s["ra"])) * math.cos(math.radians(float(s["dec"])))
        ddec = nb["dec16"] - float(s["dec"])
        sep = np.hypot(dra, ddec) * 3600.0
        j = int(np.argmin(sep))
        nb_match = nb.iloc[j].to_dict() if sep.iloc[j] < 60.0 else {}
        nb_match["sep_arcsec"] = float(sep.iloc[j])
    else:
        nb_match = {}

    hz = kopparapu_hz_full(float(s["mass"]), float(s["radius"]), float(s["teff"]))

    return {
        "carmenes_catalog_row": {k: (float(v) if isinstance(v, (np.floating, float)) else (int(v) if isinstance(v, (np.integer, int)) else str(v))) for k, v in s.to_dict().items()},
        "nearby_tic_match": nb_match,
        "hz_kopparapu2014": hz,
        "carmenes_n_raw": int(len(carm)),
        "carmenes_n_clean": int(len(d)),
        "carmenes_bjd_min": float(d["bjd"].min()),
        "carmenes_bjd_max": float(d["bjd"].max()),
        "cab_vet_files_in_rv_neon": [p.name for p in cab_files],
        "hires_overlap_audit": overlap_audit,
        "window_function_audit": top_wf,
        "carmenes_activity_audit": act_audit,
    }


def main():
    print("=== STEP 1: FULL AUDIT OF LP 462-27 (GJ 4333 / J23216+172 / HIP 115332) ===", flush=True)
    prior = audit_prior_datasets()
    ra = prior["carmenes_catalog_row"]["ra"]
    dec = prior["carmenes_catalog_row"]["dec"]
    tic = int(prior["nearby_tic_match"].get("tic", -1))

    print(f"Target: {prior['carmenes_catalog_row']['name']} | CARMENES={prior['carmenes_catalog_row']['carmenes_id']} | RA={ra:.5f} Dec={dec:+.5f} | TIC={tic}", flush=True)
    print(f"Stellar params (CARMENES): M={prior['carmenes_catalog_row']['mass']:.3f} Msun, R={prior['carmenes_catalog_row']['radius']:.3f} Rsun, Teff={prior['carmenes_catalog_row']['teff']:.0f} K, Prot_cat={prior['carmenes_catalog_row'].get('p_rot', 'N/A')}", flush=True)
    hz = prior["hz_kopparapu2014"]
    print(f"Kopparapu 2014 HZ: Opt [{hz['opt_in_d']:.1f}, {hz['opt_out_d']:.1f}] d | Cons [{hz['cons_in_d']:.1f}, {hz['cons_out_d']:.1f}] d | Candidate P=23.47 d (inside Opt HZ, inner edge of Cons HZ={hz['cons_in_d']:.1f}d)", flush=True)
    print(f"HIRES overlap audit: {json.dumps(prior['hires_overlap_audit'])}", flush=True)

    print("\n--- Querying SIMBAD aliases ---", flush=True)
    simbad = query_simbad_aliases("LP 462-27")
    print(f"SIMBAD status={simbad['status']} | main_id={simbad['main_id']} | sp={simbad['sp_type']} | fluxes={simbad['fluxes']}", flush=True)
    print(f"Aliases ({len(simbad['aliases'])}): {simbad['aliases']}", flush=True)

    all_aliases = list(set(simbad.get("aliases", []) + [
        "LP 462-27", "GJ 4333", "Gl 4333", "J23216+172", "Karmn J23216+172",
        "HIP 115332", "LHS 3943", "G 68-15", "2MASS J23213752+1717284", f"TIC {tic}"
    ]))

    print("\n--- Checking NEA (ps, pscomppars, toi) ---", flush=True)
    nea = check_nea_comprehensive(ra, dec, all_aliases)
    print(f"NEA: {json.dumps(nea)}", flush=True)

    print("\n--- Checking ExoFOP (raw JSON, tags, notes, files; NO flux) ---", flush=True)
    exofop = check_exofop_detailed(tic)
    print(f"ExoFOP status={exofop.get('status')} | tois={len(exofop.get('tois', []))} ctois={len(exofop.get('ctois', []))} tags={exofop.get('tags')} notes={len(exofop.get('notes', []))} files={exofop.get('files')} spec={len(exofop.get('spectroscopy', []))}", flush=True)

    print("\n--- Checking Zenodo 24033274 + general Zenodo ---", flush=True)
    zen = check_zenodo_24033274_and_search(all_aliases)
    print(f"Zenodo 24033274: {json.dumps(zen['record_24033274'])}", flush=True)
    print(f"Zenodo search hits: {json.dumps(zen['search_hits'])}", flush=True)

    print("\n--- Checking arXiv ---", flush=True)
    arx = check_arxiv_and_scix(["LP 462-27", "GJ 4333", "Gl 4333", "J23216+172", "HIP 115332", "LHS 3943"])
    print(f"arXiv hits: {len(arx)}", flush=True)
    for h in arx:
        print(f"  [{h['published']}] {h['id']} (23d={h['mentions_23d']}): {h['title'][:110]}", flush=True)

    print("\n--- Checking local Skydex & Exofinder trees ---", flush=True)
    trees = check_local_trees(all_aliases, tic)
    print(f"Trees: {json.dumps(trees)}", flush=True)

    print("\n--- CARMENES Activity & Window Alias Summary ---", flush=True)
    for w in prior["window_function_audit"]:
        print(f"  WF {w['label']:24s} P={w['period_d']:7.2f}d  pow={w['window_power']:.4f}", flush=True)
    for col, info in prior["carmenes_activity_audit"].items():
        print(f"  ACT {col:14s} (n={info['n']:2d}) | p(23.47d)={info['p_23.47d']:.4f} p(25.16d)={info['p_25.16d']:.4f} p(67.86d)={info['p_67.86d']:.4f} p(74.7d)={info['p_74.7d']:.4f} | peak={info['peak_period_d']:.1f}d (p={info['peak_p']:.5f})", flush=True)

    report = {
        "utc": datetime.now(timezone.utc).isoformat(),
        "prior_audit": prior,
        "simbad": simbad,
        "nea": nea,
        "exofop": exofop,
        "zenodo": zen,
        "arxiv": arx,
        "local_trees": trees,
    }
    out_path = REPORTS / "lp462_27_audit.json"
    out_path.write_text(json.dumps(report, indent=2, default=str))
    print(f"\nSaved {out_path}", flush=True)


if __name__ == "__main__":
    main()
