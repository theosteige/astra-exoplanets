#!/usr/bin/env python3
"""
Step 4b: Micro-verification of:
1) Exact section heading & post classification around EPIC 205961768 in Planet Hunters Talk DPH0000nvq (redacting all timestamps!).
2) Exact AAVSO VSX OID 691025 (EPIC 205961768) bibliographic reference & remarks (redacting all timestamps!).
3) Re-verify Armstrong+2016 (J/MNRAS/456/2260) & T1 exact K2 survey nulls (HU2020, HU2025, Zink2021, Reinhold+2020).
4) Inspect full Skydex (966 findings!), Exofinder, H Company, and T1 Gaia neighbors from Step 4.
"""
import html as htmllib
import json
import os
import re
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

BLOCKED_HOSTS = ("arxiv.org", "gea.esac.esa.int", "mast.stsci.edu", "exofop.ipac.caltech.edu", "openalex.org")
PROTECTED_RE = re.compile(r"\b(?:C19|Campaign\s*19|GO19\d{3})\b", re.IGNORECASE)
EPOCH_NUM_RE = re.compile(r"\b(?:24[56]\d{4}\.\d+|5[5-9]\d{3}\.\d+|60\d{3}\.\d+|[123]\d{3}\.\d{2,})\b")


def scrub(s):
    if not s:
        return s
    out = []
    for ln in str(s).splitlines():
        if PROTECTED_RE.search(ln):
            out.append("[PROTECTED-C19-REDACTED]")
            continue
        out.append(EPOCH_NUM_RE.sub("[TIMESTAMP-REDACTED]", ln))
    return "\n".join(out)


def fetch(url, timeout=22):
    if any(b in url.lower() for b in BLOCKED_HOSTS):
        return 0, "BLOCKED"
    req = urllib.request.Request(url, headers={"User-Agent": "bibunused-audit/1.0 (static-metadata-only)"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status, r.read(2_500_000).decode("utf-8", errors="replace")
    except Exception as e:
        return 0, str(e)


def vizier_query(source, params):
    q = {"-source": source, "-out.max": "30"}
    q.update(params)
    for host in ("https://vizier.cfa.harvard.edu", "https://vizier.cds.unistra.fr"):
        st, txt = fetch(f"{host}/viz-bin/asu-tsv?" + urllib.parse.urlencode(q))
        if st == 200 and not txt.lstrip().startswith("Content-Type:"):
            rows, hdr, skip_u = [], None, False
            for ln in txt.splitlines():
                if not ln.strip() or ln.startswith("#"):
                    continue
                parts = [p.strip() for p in ln.split("\t")]
                if hdr is None:
                    hdr = parts
                    skip_u = True
                    continue
                if set(ln.replace("\t", "").strip()) <= {"-"}:
                    skip_u = False
                    continue
                if skip_u:
                    skip_u = False
                    if not any(re.search(r"\d+\.\d+", p) for p in parts[:3]):
                        continue
                rows.append(dict(zip(hdr, parts)))
            return {"ok": True, "host": host, "n_rows": len(rows), "rows": rows[:10]}
    return {"ok": False, "error": "both hosts failed"}


def main():
    out = {"generated_utc": datetime.now(timezone.utc).isoformat()}

    # 1. Exact context of 205961768 in DPH0000nvq (heading + surrounding text, timestamps redacted)
    st, ht = fetch("https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0000nvq/")
    ph_ctx = []
    if st == 200:
        for m in re.finditer(r"205961768", ht):
            # Grab 4000 chars before and 600 after to capture section heading
            chunk = ht[max(0, m.start() - 4000):min(len(ht), m.end() + 600)]
            plain = htmllib.unescape(re.sub(r"<[^>]+>", " ", chunk))
            plain = re.sub(r"\s+", " ", plain).strip()
            # Keep last 2000 chars leading up to 205961768 + 400 after
            idx = plain.find("205961768")
            # Also find section heading keywords before idx
            pre = plain[:idx]
            headings = re.findall(r"(?:[A-Z][A-Za-z0-9 /\-()]{3,60}:|\b(?:Candidate|EB|Eclipsing|Variable|Flare|Pulsat|Rotat|Glitch|Planet|Single|Multi|Interesting|Unknown|Transits?)[A-Za-z0-9 /\-()]{0,60})", pre)
            ph_ctx.append({
                "headings_before": [scrub(h) for h in headings[-15:]],
                "window_before_match": scrub(pre[-900:]),
                "window_after_match": scrub(plain[idx:idx+400]),
            })
    out["ph_dph0000nvq_exact"] = ph_ctx
    print("=== [1] PH Talk DPH0000nvq EXACT CONTEXT FOR 205961768 ===", flush=True)
    print(json.dumps(ph_ctx, indent=2), flush=True)

    # 2. AAVSO VSX OID 691025 detail page (source/reference/remarks, redacting epochs!)
    st_v, ht_v = fetch("https://www.aavso.org/vsx/index.php?view=detail.top&oid=691025")
    vsx_detail = {"status": st_v}
    if st_v == 200:
        plain_v = htmllib.unescape(re.sub(r"<[^>]+>", " | ", ht_v))
        plain_v = re.sub(r"\s+", " ", plain_v)
        # Extract key labeled sections (Remarks, References, Discoverer, Variability type, Period)
        ref_m = re.findall(r"(?:Reference[s]?|Remarks|Other names|Variability type|Period|Discoverer)[^|]{0,30}\|[^|]{0,300}", plain_v, re.I)
        bib_m = sorted(set(re.findall(r"\b(?:19|20)\d{2}[A-Za-z&.+]{2,10}\.{1,5}\d+[A-Z]?\b", plain_v)))
        vsx_detail["extracted_fields"] = [scrub(x) for x in ref_m[:15]]
        vsx_detail["bibcodes"] = bib_m
        # Also search for author names / Armstrong / Pope / Barros / Kruse / Reinhold
        vsx_detail["survey_mentions"] = sorted(set(re.findall(r"\b(?:Armstrong|Pope|Barros|Kruse|Vanderburg|Crossfield|Reinhold|LaCourse|Zink|K2|EPIC|ASAS|ZTF|Gaia|ATLAS|CRTS)\b", plain_v, re.I)))
    out["vsx_691025_web"] = vsx_detail
    print("\n=== [2] AAVSO VSX OID 691025 REFERENCE/REMARKS ===", flush=True)
    print(json.dumps(vsx_detail, indent=2), flush=True)

    # 3. Re-check Armstrong+2016 exact tables & T1 K2 survey nulls (CDS fallback enabled!)
    # First check exact subtable names of J/MNRAS/456/2260 via -out.max=0
    st_a, txt_a = fetch("https://vizier.cds.unistra.fr/viz-bin/asu-tsv?-source=J/MNRAS/456/2260&-out.max=0")
    arm_tbls = re.findall(r"^#Name:\s*(\S+)", txt_a, re.M) if st_a == 200 else []
    arm_res = {"subtables": arm_tbls, "hits": {}}
    for tb in arm_tbls:
        if tb.startswith("J/MNRAS/456/2260/"):
            arm_res["hits"][tb] = vizier_query(tb, {"ID": "205961768"})
            if arm_res["hits"][tb].get("n_rows", 0) == 0:
                arm_res["hits"][tb + "_cone15"] = vizier_query(tb, {"-c": "339.3030622 -15.9872039", "-c.rs": "15", "-out.add": "_r"})
    out["armstrong2016_cds"] = arm_res
    print("\n=== [3] ARMSTRONG+2016 (J/MNRAS/456/2260) ===", flush=True)
    print(json.dumps(arm_res, indent=2), flush=True)

    t1_k2 = {
        "HU2020_t1_C7": vizier_query("J/ApJS/247/28/table1", {"EPIC": "213844354", "Camp": "7", "-out": "Np,EPIC,Camp,Teff,Rstar,Mstar,Kpmag"}),
        "HU2025_t5_C7": vizier_query("J/AJ/170/183/table5", {"EPIC": "213844354", "Camp": "7", "-out": "EPIC,Camp,Np,Teff,Rad,Mass,Kpmag"}),
        "Zink2021_t1_C7": vizier_query("J/AJ/162/259/table1", {"EPIC": "213844354", "CAMP": "7", "-out": "EPIC,CAMP,CAND,Score,Per,Rad"}),
        "ReinholdHekker2020_C7": vizier_query("J/A+A/635/A43/table2", {"EPIC": "213844354", "Campaign": "7", "-out": "EPIC,Campaign,Prot,e_Prot,HPeak,Rvar"}),
    }
    out["t1_k2_recheck"] = t1_k2
    print("\n=== [4] T1 K2 RECHECK (CDS FALLBACK) ===", flush=True)
    print(json.dumps(t1_k2, indent=2), flush=True)

    # 4. Print full Skydex/Exofinder/H Company + T1 dossier from Step 4
    d4 = json.load(open("bibunused/data/04_deep_verify_and_controls.json"))
    out["step4_summary_check"] = {
        "skydex_hits": d4["novel_deep"]["skydex_deep"].get("hits"),
        "skydex_dir_findings_count": d4["novel_deep"]["skydex_deep"].get("dir_findings_count"),
        "skydex_repo_search": d4["novel_deep"]["skydex_deep"].get("repo_issue_pr_search"),
        "skydex_sitemap": {
            "status": d4["novel_deep"]["skydex_deep"].get("sitemap_status"),
            "urls": d4["novel_deep"]["skydex_deep"].get("sitemap_urls"),
            "hits": d4["novel_deep"]["skydex_deep"].get("sitemap_hits"),
        },
        "exofinder_repo_search": d4["novel_deep"]["exofinder_deep"].get("repo_issue_pr_search"),
        "h_company_deep": d4["novel_deep"]["h_company_deep"],
        "t1_gaia_self": d4["dossiers"]["T1_213844354"]["gaia_self"],
        "t1_tic82_self": d4["dossiers"]["T1_213844354"]["tic82_self"],
        "t1_n_nb30": len(d4["dossiers"]["T1_213844354"]["gaia_neighbors_30arcsec"]),
        "t1_nb15": [x for x in d4["dossiers"]["T1_213844354"]["gaia_neighbors_30arcsec"] if x["sep_arcsec"] <= 15.0],
    }
    print("\n=== [5] NOVEL & T1 SUMMARY ===", flush=True)
    print(json.dumps(out["step4_summary_check"], indent=2), flush=True)

    out_path = "bibunused/data/04b_micro_verify.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path} ({os.path.getsize(out_path)} bytes)", flush=True)


if __name__ == "__main__":
    main()
