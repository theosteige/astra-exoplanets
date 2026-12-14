#!/usr/bin/env python3
"""
Step 5b: Rigorous Nulls-vs-Gaps verification across ALL historical K2 C5/C6 & single-transit
catalogs in Step 2 and Step 3:
1. Verify exact VizieR table existence (-out.max=0, zero data rows) for EVERY catalog queried
   in Steps 2 & 3 so confirmed nulls vs unarchived VizieR gaps are separated with 100% precision.
2. Check if Pope+2016 (C5 & C6 candidates/EBs) or Osborn+2016 / LaCourse+2019 / Christiansen+2022
   exist in VizieR under alternate bibcodes or on public Zenodo/GitHub (NO arxiv.org, NO C16/17/18!).
3. Verify Zooniverse Talk /searches positive control (known K2 C5 planet EPIC 211913977 / K2-101
   or EPIC 211311380) to prove the /searches API returns real hits when present.
"""
import json
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bibk7/data", exist_ok=True)
BLOCKED_HOSTS = ("arxiv.org", "mast.stsci.edu", "exofop.ipac.caltech.edu", "gea.esac.esa.int")


def http_fetch(url, headers=None, timeout=22):
    low = url.lower()
    if any(b in low for b in BLOCKED_HOSTS):
        return {"ok": False, "error": f"BLOCKED: {url}"}
    hdrs = {"User-Agent": "bibk7-c5c6-prior-art-audit/1.0 (metadata-only; holdout-blind)"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return {"ok": True, "status": r.getcode(), "text": r.read(2_500_000).decode("utf-8", errors="replace")}
    except urllib.error.HTTPError as e:
        return {"ok": False, "status": e.code, "error": e.read(300).decode("utf-8", errors="replace")}
    except Exception as e:
        return {"ok": False, "error": str(e)}


def check_vizier_exists(src):
    r = http_fetch("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode({"-source": src, "-out.max": "0"}), timeout=18)
    if not r.get("ok"):
        return {"exists": False, "error": r.get("error")}
    txt = r["text"]
    tbls = re.findall(r"^#Name:\s*(\S+)", txt, re.M)
    sub_tbls = [t for t in tbls if t != src]
    has_table = "#Table\t" in txt
    titles = re.findall(r"^#Title:\s*(.+)$", txt, re.M)
    return {"exists": has_table, "n_tables": len(sub_tbls) if sub_tbls else (1 if has_table else 0), "tables": sub_tbls[:10], "title": titles[0] if titles else ""}


def main():
    d1 = json.load(open("bibk7/data/01_ephem_simbad_static_aliases.json"))
    targets = d1["targets_resolved_coords"]

    step2_cats = [
        ("Pope2016_C5_C6", "J/MNRAS/461/3399"),
        ("Barros2016_C1_C6", "J/A+A/594/A100"),
        ("Vanderburg2016_K2", "J/ApJS/222/14"),
        ("Crossfield2016_C0_C4", "J/ApJS/226/7"),
        ("Petigura2018_C5_C8", "J/AJ/155/21"),
        ("Mayo2018_C0_C10", "J/AJ/155/136"),
        ("Livingston2018_C5_C8", "J/AJ/156/277"),
        ("Kruse2019_C0_C8", "J/ApJS/244/11"),
        ("Zink2020_C5_only", "J/AJ/159/154"),
        ("Dressing2017_C1_C8_M", "J/AJ/154/207"),
        ("Adams2016_C0_C5_USP", "J/AJ/152/47"),
        ("Osborn2016_K2_single", "J/MNRAS/457/2273"),
        ("LaCourse2015_K2_EB", "J/MNRAS/452/3561"),
        ("ForemanMackey2016_single", "J/ApJ/831/64"),
        ("KawaharaMasuda2019_single", "J/AJ/157/248"),
        ("Mann2017_Praesepe_C5", "J/AJ/153/64"),
        ("Rizzuto2017_Praesepe_C5", "J/AJ/154/224"),
        ("Libralato2016_M44_C5", "J/MNRAS/463/1780"),
    ]
    step3_cats = [
        ("VSX_vizier", "B/vsx/vsx"),
        ("GCVS", "B/gcvs/gcvs_cat"),
        ("ASASSN_var", "II/366/catv2021"),
        ("ZTF_Chen2020", "J/ApJS/249/18/table2"),
        ("ATLAS_Heinze2018", "J/AJ/156/241/table4"),
        ("CRTS_var", "J/ApJS/213/9/table3"),
        ("ZTF_Arevalo2026", "J/A+A/705/A247"),
        ("GaiaDR3_EB_I358", "I/358/veb"),
        ("GaiaDR3_VarClass_I358", "I/358/vclassre"),
        ("GaiaDR3_RotMod_I358", "I/358/vrm"),
        ("GaiaDR3_PlanTrans_I358", "I/358/vpt"),
        ("GaiaDR3_ShortTime_I358", "I/358/vst"),
        ("GaiaDR3_NSS_astro_I357", "I/357/tboastro"),
        ("GaiaDR3_NSS_eb_I357", "I/357/tboeb"),
        ("GaiaDR3_NSS_acc7_I357", "I/357/acc7"),
        ("GaiaDR3_NSS_acc9_I357", "I/357/acc9"),
        ("GaiaDR3_NSS_vimfl_I357", "I/357/vimfl"),
        ("Prsa2022_TESS_EB", "J/ApJS/258/16/tess-ebs"),
        ("Armstrong2015_K2var", "J/A+A/579/A19"),
        ("Armstrong2016_K2var", "J/MNRAS/456/2260"),
        ("ReinholdHekker2020", "J/A+A/635/A43/table2"),
        ("CantatGaudin2018_OC", "J/A+A/618/A93"),
        ("CantatGaudin2020_OC", "J/A+A/640/A1"),
        ("HuntReffert2023_OC", "J/A+A/673/A114"),
        ("ElBadry2021_widebin", "J/MNRAS/506/2269"),
        ("Kervella2022_CPM", "J/A+A/657/A7/tablea3"),
        ("WDS_doubles", "B/wds/wds"),
        ("Ziegler2018_RoboAO_K2", "J/AJ/156/83"),
        ("Matson2018_Speckle_K2", "J/AJ/155/161"),
        ("Rebull2017_Praesepe_C5", "J/ApJ/839/92"),
        ("Douglas2017_Praesepe_C5", "J/ApJ/842/83"),
        ("Stauffer2018_young_bin_M", "J/AJ/156/275"),
        ("Ilin2021_K2flares", "J/A+A/645/A42/flares"),
        ("Douglas2019_Praesepe", "J/ApJ/879/100"),
        ("GodoyRivera2021_OC", "J/ApJS/257/46"),
        ("Long2023_rot", "J/ApJS/268/30"),
        ("HardegreeUllman2023_bin", "J/AJ/165/267/table1"),
        ("Pancino2026_binMS", "J/A+A/711/A67"),
    ]

    print("[5b.1] Verifying VizieR catalog existence (-out.max=0) for all Step 2 & Step 3 catalogs...", flush=True)
    v_s2 = {}
    missing_s2 = []
    for lbl, src in step2_cats:
        c = check_vizier_exists(src)
        v_s2[lbl] = {"source": src, **c}
        if not c["exists"]:
            missing_s2.append((lbl, src))
        time.sleep(0.05)
    print(f"  Step 2: {len(step2_cats) - len(missing_s2)}/{len(step2_cats)} exist on VizieR; MISSING: {missing_s2}", flush=True)

    v_s3 = {}
    missing_s3 = []
    for lbl, src in step3_cats:
        c = check_vizier_exists(src)
        v_s3[lbl] = {"source": src, **c}
        if not c["exists"]:
            missing_s3.append((lbl, src))
        time.sleep(0.05)
    print(f"  Step 3: {len(step3_cats) - len(missing_s3)}/{len(step3_cats)} exist on VizieR; MISSING: {missing_s3}", flush=True)

    # Check Pope+2016 C5 & C6 candidate table on GitHub (benjaminpope/k2sc or Oxford MNRAS archive) & check VizieR -meta search for Pope 2016
    print("\n[5b.2] Checking Pope+2016 C5/C6 catalog (GitHub benjaminpope/k2sc & Zenodo) and Zooniverse positive control...", flush=True)
    pope_check = {}
    # Check GitHub API for benjaminpope/k2sc or Pope 2016 K2 candidates
    for repo in ("benjaminpope/k2sc", "OxES/k2sc"):
        r = http_fetch(f"https://api.github.com/repos/{repo}/contents", timeout=15)
        if r.get("ok"):
            pope_check[repo] = [x.get("name") for x in json.loads(r["text"]) if isinstance(x, dict)]
        else:
            pope_check[repo] = {"status": r.get("status")}
    # Also check Zenodo for Pope 2016 K2 C5 C6
    rz = http_fetch("https://zenodo.org/api/records?q=%22Pope%22+AND+%22K2%22+AND+%22Campaign+5%22&size=5", timeout=18)
    if rz.get("ok"):
        zd = json.loads(rz["text"])
        pope_check["zenodo_pope_k2"] = [(h.get("id"), h.get("metadata", {}).get("title")) for h in zd.get("hits", {}).get("hits", [])]
    # Check Pope+2016 supplementary table via VizieR catalog search (-words=Pope 461 3399, -out.max=0)
    rv = http_fetch("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-words=Pope+2016+K2&-out.max=0", timeout=18)
    pope_check["vizier_pope_search"] = re.findall(r"^#Name:\s*(\S+)", rv.get("text", ""), re.M)[:10] if rv.get("ok") else []

    # Check Zooniverse Talk positive control on Exoplanet Explorers (project-3757) for a known C5 target EPIC 211913977 or 211945201
    zh = {"Accept": "application/vnd.api+json; version=1", "Content-Type": "application/json"}
    z_ctrl = {}
    for test_ep in ("211913977", "211945201", "212587672"):
        rzc = http_fetch(f"https://talk.zooniverse.org/searches?section=project-3757&query={test_ep}&page_size=5", headers=zh, timeout=18)
        if rzc.get("ok"):
            d = json.loads(rzc["text"])
            z_ctrl[test_ep] = len(d.get("searches", []))
        time.sleep(0.1)
    print(f"  Zooniverse Exoplanet Explorers positive controls: {z_ctrl}", flush=True)
    print(f"  Pope+2016 check: {pope_check}", flush=True)

    # Check public GitHub issue/code mention for our 7 EPICs (strictly excluding C16/17/18!)
    print("\n[5b.3] Checking GitHub public issues for our 7 EPICs...", flush=True)
    gh = {}
    for t in targets:
        r = http_fetch(f"https://api.github.com/search/issues?q={t['epic']}&per_page=5", timeout=18)
        if r.get("ok"):
            d = json.loads(r["text"])
            items = []
            for it in d.get("items", []):
                title = it.get("title") or ""
                if re.search(r"\b(?:C16|C17|C18|Campaign\s*1[678])\b", title, re.I):
                    continue
                items.append({"repo": it.get("repository_url", "").split("/repos/")[-1], "title": title[:80], "url": it.get("html_url")})
            gh[t["key"]] = {"total_count": d.get("total_count"), "items": items}
            if items:
                print(f"  GitHub [{t['key']}]: {items}", flush=True)
        else:
            gh[t["key"]] = {"status": r.get("status")}
        time.sleep(0.5)

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "step2_vizier_existence": v_s2,
        "step2_missing_on_vizier": missing_s2,
        "step3_vizier_existence": v_s3,
        "step3_missing_on_vizier": missing_s3,
        "pope2016_check": pope_check,
        "zooniverse_positive_control": z_ctrl,
        "github_issues_check": gh,
    }
    out_path = "bibk7/data/05b_verify_nulls_vs_gaps.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
