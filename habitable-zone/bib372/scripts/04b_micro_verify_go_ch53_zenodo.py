#!/usr/bin/env python3
"""
Step 4b: Micro-verification closing remaining minor gaps:
1) Official C5 GO proposal PIs/titles for GO5006, GO5011, GO5020, GO5060 (and GO5007/5029/5033)
   from KeplerGO/KeplerScienceWebsite.
2) Exact channel-to-(Module, Output) verification for Channel 53 (EPIC 211407372) and
   Channel 44 (EPIC 211732823), plus rolling-band/crosstalk channel documentation check.
3) GALEX AIS (II/312/ais) & additional static/older VizieR M-dwarf / companion catalogs
   (schema-gated first; strictly non-RV, non-TESS, non-later-K2).
4) Clean SDSS DR16 photometry row inspection for EPIC 211407372.
5) Single clean 25s Zenodo retry (positive control K2-95 + EPIC 211407372).

Strict compliance:
- Exclusively under ./bib372; strictly relative paths; single worker; python3 -B
- Fully blind to C6-C19 (esp. C18) and all TESS data; zero prohibited hosts
- Zero fluxes, images, spectra, cadence measurements, RVs, or event series
"""
import json
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bib372/data", exist_ok=True)

BLOCKED_HOSTS = (
    "arxiv.org",
    "openalex.org",
    "gea.esac.esa.int",
    "exoplanetarchive.ipac.caltech.edu",
    "exofop.ipac.caltech.edu",
    "mast.stsci.edu",
    "archive.stsci.edu",
)


def fetch_url(url, headers=None, max_bytes=2_000_000, timeout=20):
    if any(b in url.lower() for b in BLOCKED_HOSTS):
        return 0, b"BLOCKED"
    hdrs = {"User-Agent": "bib372-audit/1.0 (static-metadata-only; C5-only; no-TESS)"}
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
    q = {"-source": source, "-out.max": "25"}
    q.update(params)
    url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode(q)
    st, raw = fetch_url(url, timeout=20)
    if st != 200:
        return {"ok": False, "status": st}
    txt = raw.decode("utf-8", errors="replace")
    if txt.lstrip().startswith("Content-Type:"):
        return {"ok": False, "error": "non_tsv"}
    rows = []
    for tb in parse_vizier_tsv(txt):
        for rw in tb["rows"]:
            clean = {k: v for k, v in rw.items() if not re.search(r"(?:^rv$|e_rv|vrad|rvel|c16|c18|tess|sector)", k, re.I)}
            rows.append(clean)
    return {"ok": True, "n_rows": len(rows), "rows": rows}


def main():
    d0 = json.load(open("bib372/data/00_target_and_schemas.json"))
    sr = d0["target"]["static_row"]
    ra16, dec16 = float(sr["ra16"]), float(sr["dec16"])

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "go_proposals_c5": {},
        "channel_modout_verification": {},
        "galex_and_extra_static_vizier": {},
        "sdss_dr16_clean_row": {},
        "zenodo_retry_25s": {},
    }

    print("=== 1. Official C5 GO Proposal List (KeplerGO/KeplerScienceWebsite) ===", flush=True)
    st_t, raw_t = fetch_url("https://api.github.com/repos/KeplerGO/KeplerScienceWebsite/git/trees/master?recursive=1", headers={"Accept": "application/vnd.github+json"})
    go_files = {}
    prog_md_paths = []
    if st_t == 200:
        td = json.loads(raw_t.decode("utf-8", errors="replace"))
        for x in td.get("tree", []):
            p = x["path"]
            if p.startswith("content/data/campaigns/c5/GO5"):
                for pid in ("GO5006", "GO5011", "GO5020", "GO5060", "GO5007", "GO5029", "GO5033"):
                    if f"/{pid}_" in p and p.endswith(".pdf"):
                        go_files[pid] = os.path.basename(p)
            if "approved" in p.lower() and p.endswith(".md"):
                prog_md_paths.append(p)
    out["go_proposals_c5"]["c5_proposal_pdfs"] = go_files
    out["go_proposals_c5"]["approved_md_paths"] = prog_md_paths
    print(f"  C5 GO PDFs: {go_files}", flush=True)
    print(f"  Approved MD paths: {prog_md_paths}", flush=True)

    # Fetch approved programs page for exact titles of GO5006/5011/5020/5060
    titles = {}
    for mp in prog_md_paths[:2]:
        st_m, raw_m = fetch_url(f"https://raw.githubusercontent.com/KeplerGO/KeplerScienceWebsite/master/{mp}", max_bytes=3_000_000)
        if st_m == 200:
            mt = raw_m.decode("utf-8", errors="replace")
            for pid in ("GO5006", "GO5011", "GO5020", "GO5060", "GO5007", "GO5029", "GO5033"):
                m = re.search(rf".{{0,20}}{pid}.{{0,320}}", mt, re.I)
                if m:
                    titles[pid] = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", m.group(0))).strip()
    out["go_proposals_c5"]["approved_titles"] = titles
    for k, v in titles.items():
        print(f"    {k}: {v[:160]}", flush=True)

    print("\n=== 2. Channel-to-(Mod, Out) & Rolling-Band Verification (KeplerGO/K2fov + lightkurve) ===", flush=True)
    # Fetch official Kepler channel->(mod,out) table from lightkurve or K2fov
    st_lk, raw_lk = fetch_url("https://raw.githubusercontent.com/lightkurve/lightkurve/main/src/lightkurve/utils.py", max_bytes=1_000_000)
    modout_map = {}
    if st_lk == 200:
        lkt = raw_lk.decode("utf-8", errors="replace")
        m_fn = re.search(r"def\s+channel_to_module_output.*?(?=\ndef\s+)", lkt, re.S)
        if m_fn:
            fn_src = m_fn.group(0)
            # Parse tuple list in channel_to_module_output
            pairs = re.findall(r"\(\s*(\d+)\s*,\s*(\d+)\s*\)", fn_src)
            if len(pairs) >= 84:
                modout_map["channel_53"] = {"module": int(pairs[52][0]), "output": int(pairs[52][1])}
                modout_map["channel_44"] = {"module": int(pairs[43][0]), "output": int(pairs[43][1])}
                modout_map["source"] = "lightkurve/lightkurve src/lightkurve/utils.py channel_to_module_output"
    out["channel_modout_verification"] = modout_map
    print(f"  Verified Mod.Out: {modout_map}", flush=True)

    # Check K2-Handbook.md / K2-Handbook-Update.md on KeplerScienceWebsite for rolling band / channel 53
    for hpath in ("content/news/K2-Handbook.md", "content/news/K2-Handbook-Update.md"):
        st_h, raw_h = fetch_url(f"https://raw.githubusercontent.com/KeplerGO/KeplerScienceWebsite/master/{hpath}")
        if st_h == 200:
            ht = raw_h.decode("utf-8", errors="replace")
            out["channel_modout_verification"][os.path.basename(hpath)] = ht[:1500]

    print("\n=== 3. GALEX DR5 AIS (II/312/ais) & Additional Static VizieR M-dwarf / Companion Tables ===", flush=True)
    c30 = {"-c": f"{ra16:.7f} {dec16:+.7f}", "-c.rs": "30", "-out.add": "_r", "-sort": "_r"}
    c60 = {"-c": f"{ra16:.7f} {dec16:+.7f}", "-c.rs": "60", "-out.add": "_r", "-sort": "_r"}
    extra_cats = [
        ("GALEX_DR5_AIS_30", "II/312/ais", {**c30, "-out": "_r,IAUName,FUV,e_FUV,NUV,e_NUV"}),
        ("GALEX_DR5_AIS_600_ctrl", "II/312/ais", {"-c": f"{ra16:.7f} {dec16:+.7f}", "-c.rs": "600", "-out.max": "5", "-out": "_r,IAUName,NUV"}),
        ("Mann2015_Mdwarf_30", "J/ApJ/804/64/table5", {**c30, "-out": "_r,Name,SpT,Teff,Rad,Mass,[Fe/H]"}),
        ("Furlan2017_AO_60", "J/AJ/153/71/table2", {**c60, "-out": "_r,KOI,Sep,PA,Dmag,Filt"}),
        ("Kraus2016_AO_60", "J/AJ/152/8/table2", {**c60, "-out": "_r,KOI,Sep,PA,Dmag"}),
        ("ZTF_Ofek2020_var_60", "J/MNRAS/499/5782", {**c60, "-out": "_r"}),
        ("GaiaDR2_main_15", "I/345/gaia2", {"-c": f"{ra16:.7f} {dec16:+.7f}", "-c.rs": "15", "-out.add": "_r", "-out": "_r,Source,Plx,e_Plx,pmRA,pmDE,Gmag,BP-RP,Dup,epsi,sepsi"}),
        ("PanSTARRS_DR1_15", "II/349/ps1", {"-c": f"{ra16:.7f} {dec16:+.7f}", "-c.rs": "15", "-out.add": "_r", "-out": "_r,objID,Qual,gmag,rmag,imag,zmag,ymag"}),
        ("CatWISE2020_15", "II/365/catwise", {"-c": f"{ra16:.7f} {dec16:+.7f}", "-c.rs": "15", "-out.add": "_r", "-out": "_r,Name,W1mproPM,W2mproPM,pmRA,pmDE"}),
    ]
    for lbl, cat, params in extra_cats:
        r = vizier_cfa(cat, params)
        out["galex_and_extra_static_vizier"][lbl] = r
        print(f"  [EXTRA {lbl:24s}] ok={r.get('ok')} n={r.get('n_rows', 0)} row0={(r.get('rows') or [None])[0]}", flush=True)
        time.sleep(0.08)

    print("\n=== 4. Clean SDSS DR16 Row Inspection from Step 2 ===", flush=True)
    d2 = json.load(open("bib372/data/02_vizier_c5_gaia_var_audit.json"))
    sdss_rows = [rw for tb in d2["static_and_gaia_dr3"].get("SDSS_DR16_15", {}).get("tables", []) for rw in tb["rows"]]
    clean_sdss = [rw for rw in sdss_rows if rw.get("clean") == "1" and rw.get("gmag")]
    out["sdss_dr16_clean_row"] = {"n_total_15arcsec": len(sdss_rows), "clean_rows": clean_sdss[:5]}
    print(f"  SDSS DR16 clean rows ({len(clean_sdss)}/{len(sdss_rows)}): {clean_sdss[:2]}", flush=True)

    print("\n=== 5. Single 25s Zenodo Retry (K2-95 positive control + EPIC 211407372) ===", flush=True)
    for lbl, q in (("ctrl_K2_95", '"K2-95" OR "211916756"'), ("EPIC_211407372", '"211407372"')):
        u = f"https://zenodo.org/api/records?q={urllib.parse.quote(q)}&size=5"
        st, raw = fetch_url(u, timeout=25)
        if st == 200:
            jd = json.loads(raw.decode("utf-8", errors="replace"))
            out["zenodo_retry_25s"][lbl] = {"status": st, "total": jd.get("hits", {}).get("total")}
        else:
            out["zenodo_retry_25s"][lbl] = {"status": st, "error": raw.decode("utf-8", errors="replace")[:160]}
        print(f"  [ZENODO 25s {lbl}]: {out['zenodo_retry_25s'][lbl]}", flush=True)

    out_path = "bib372/data/04b_micro_verify_go_ch53_zenodo.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path} ({os.path.getsize(out_path)} bytes)", flush=True)


if __name__ == "__main__":
    main()
