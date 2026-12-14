#!/usr/bin/env python3
"""
Step 4c: Verify exact Armstrong+2016 (J/MNRAS/456/2260) rows for EPIC 205961768,
check exact Campaign string format in Reinhold+2020 (J/A+A/635/A43/table2) & Dattilo+2019,
and verify H Company blog candidate snippets (TOI-2215, TOI-2289, TOI-6871).
Strict compliance: static metadata only, zero epochs/RVs/C19, strictly relative paths.
"""
import html as htmllib
import json
import re
import urllib.parse
import urllib.request
from datetime import datetime, timezone

BLOCKED_HOSTS = ("arxiv.org", "gea.esac.esa.int", "mast.stsci.edu", "exofop.ipac.caltech.edu", "openalex.org")
EPOCH_NUM_RE = re.compile(r"\b(?:24[56]\d{4}\.\d+|5[5-9]\d{3}\.\d+|60\d{3}\.\d+|[123]\d{3}\.\d{3,})\b")


def fetch(url, timeout=20):
    if any(b in url.lower() for b in BLOCKED_HOSTS):
        return 0, "BLOCKED"
    req = urllib.request.Request(url, headers={"User-Agent": "bibunused-audit/1.0 (static-metadata-only)"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status, r.read(2_000_000).decode("utf-8", errors="replace")
    except Exception as e:
        return 0, str(e)


def parse_tsv(txt):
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
    return rows


def viz(src, params):
    q = {"-source": src, "-out.max": "20"}
    q.update(params)
    for host in ("https://vizier.cfa.harvard.edu", "https://vizier.cds.unistra.fr"):
        st, txt = fetch(f"{host}/viz-bin/asu-tsv?" + urllib.parse.urlencode(q))
        if st == 200 and not txt.lstrip().startswith("Content-Type:"):
            r = parse_tsv(txt)
            return {"ok": True, "host": host, "n_rows": len(r), "rows": r}
    return {"ok": False}


def main():
    out = {"generated_utc": datetime.now(timezone.utc).isoformat()}

    # 1. Armstrong+2016 exact subtable names via votable -meta.all -> find <TABLE name=...>
    st, xml = fetch("https://vizier.cfa.harvard.edu/viz-bin/votable?-source=J/MNRAS/456/2260&-meta.all")
    tbls = re.findall(r'<TABLE[^>]*name="([^"]+)"', xml)
    out["armstrong2016_tables"] = tbls
    arm_hits = {}
    for tb in tbls:
        # Query by ID=205961768 (no epoch cols exist in Armstrong+2016 per Step 0b schema!)
        r = viz(tb, {"ID": "205961768"})
        arm_hits[tb] = r
    out["armstrong2016_205961768"] = arm_hits
    print("Armstrong+2016 tables:", tbls, flush=True)
    print("Armstrong+2016 EPIC 205961768:", json.dumps(arm_hits, indent=2), flush=True)

    # 2. Check Reinhold & Hekker 2020 (J/A+A/635/A43/table2) Campaign format (sample 2 rows with Campaign=C3 / 3)
    #    and query all 3 EPICs strictly filtering out C19 / later campaigns
    rh_check = {}
    for key, ep, camp in (("T1_213844354", "213844354", "7"), ("T2_245940514", "245940514", "12"), ("T3_205961768", "205961768", "3")):
        r_num = viz("J/A+A/635/A43/table2", {"EPIC": ep, "Campaign": camp, "-out": "EPIC,Campaign,Prot,e_Prot,HPeak,Rvar"})
        r_c = viz("J/A+A/635/A43/table2", {"EPIC": ep, "Campaign": f"C{camp}", "-out": "EPIC,Campaign,Prot,e_Prot,HPeak,Rvar"})
        rh_check[key] = {"camp_num": r_num, "camp_C": r_c}
    out["reinhold2020_check"] = rh_check
    print("\nReinhold+2020 check:", json.dumps(rh_check, indent=2), flush=True)

    # 3. Check if Armstrong+2016 has a positive control in C3 (EPIC 205960229 from VSX!)
    arm_pc = {}
    for tb in tbls:
        arm_pc[tb] = viz(tb, {"ID": "205960229"})
    out["armstrong2016_pc_205960229"] = arm_pc
    print("\nArmstrong+2016 PC (205960229):", {k: v.get("n_rows") for k, v in arm_pc.items()}, flush=True)

    # 4. H Company blog snippets around TOI-2215, TOI-2289, TOI-6871 (redact any timestamps!)
    st_h, ht_h = fetch("https://www.hcompany.ai/blog/a-thousand-pairs-of-eyes")
    hco_snips = {}
    if st_h == 200:
        plain = htmllib.unescape(re.sub(r"<[^>]+>", " ", ht_h))
        plain = re.sub(r"\s+", " ", plain)
        for toi in ("TOI-2215", "TOI-2289", "TOI-6871"):
            m = re.search(re.escape(toi), plain, re.I)
            if m:
                s = max(0, m.start() - 120)
                e = min(len(plain), m.end() + 260)
                hco_snips[toi] = EPOCH_NUM_RE.sub("[TIMESTAMP-REDACTED]", plain[s:e])
    out["h_company_blog_snippets"] = hco_snips
    print("\nH Company blog candidate snippets:", json.dumps(hco_snips, indent=2), flush=True)

    out_path = "bibunused/data/04c_armstrong_and_hco_verify.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
