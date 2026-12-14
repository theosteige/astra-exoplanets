#!/usr/bin/env python3
"""
Step 3b: Deep K2 Campaign 5 Artifact, Bad-Cadence (around LC 110421 / BKJD 2365.2214),
Channel 53 (Module 16.1), Official C5 Target/GO-Proposal Metadata, and EPIC 211732823
Comparison Audit from public KeplerGO/KeplerScienceWebsite & rodluger/everest metadata.

Strict compliance:
- Works exclusively under ./bib372; strictly relative paths; single worker; python3 -B
- Fully blind to ALL later K2 campaigns (C6-C19, esp. C18) and ALL TESS data/exposures/predictions/calendars
- ZERO arxiv.org, OpenAlex, ESA TAP, NASA Exoplanet Archive, ExoFOP, MAST
- ZERO light curves, fluxes, images, spectra, cadence measurements, RVs, or target/neighbor event series
- Only static C5 documentation, official C5 target/GO-proposal rows, and static C5 channel map.
"""
import csv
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

LATER_OR_TESS_RE = re.compile(
    r"\b(?:C(?:6|7|8|9|1\d)|Campaign\s*(?:6|7|8|9|1\d)|GO(?:6|7|8|9|1\d)\d{3}|TESS|TOI[-\s]*\d+|Sector\s*\d+)\b",
    re.IGNORECASE,
)


def fetch_text(url, max_bytes=4_500_000, timeout=25):
    low = url.lower()
    if any(b in low for b in BLOCKED_HOSTS):
        return 0, "BLOCKED by policy"
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "bib372-audit/1.0 (static-metadata-only; C5-only; no-TESS)"},
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status, r.read(max_bytes).decode("utf-8", errors="replace")
    except urllib.error.HTTPError as e:
        return e.code, e.read(500).decode("utf-8", errors="replace")
    except Exception as e:
        return 0, str(e)


def scrub_later_or_tess(s):
    if not s:
        return s
    out = []
    for ln in str(s).splitlines():
        if LATER_OR_TESS_RE.search(ln):
            out.append("[LATER-CAMPAIGN-OR-TESS-REDACTED]")
        else:
            out.append(ln)
    return "\n".join(out)


def extract_c5_section(md_text):
    """Extract strictly the Campaign 5 section from a K2 Data Release Notes markdown file."""
    # Find heading for Campaign 5 (e.g., '## K2 Campaign 5' or '### Campaign 5' or 'Campaign 5 Data Release Notes')
    m = re.search(r"^(#{1,4}\s*[^\n]*Campaign\s*5\b[^\n]*)$", md_text, re.M | re.I)
    if not m:
        return ""
    start = m.start()
    level = len(m.group(1).split()[0])
    # Stop at next heading of same or higher level (e.g. Campaign 4 or Campaign 6)
    rest = md_text[m.end():]
    m_end = re.search(rf"^#{{1,{level}}}\s+", rest, re.M)
    sec = md_text[start:m.end() + (m_end.start() if m_end else len(rest))]
    return sec


def angular_sep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    cos_s = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)
    return math.degrees(math.acos(max(-1.0, min(1.0, cos_s)))) * 3600.0


def main():
    d0 = json.load(open("bib372/data/00_target_and_schemas.json"))
    sr = d0["target"]["static_row"]
    ra16, dec16 = float(sr["ra16"]), float(sr["dec16"])

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "Static C5 DRN, EVEREST C5 metadata, C5 target list & channel geometry ONLY; blind to C6-C19 & TESS; zero fluxes/LCs/images/spectra/RVs",
        "c5_drn_docs": {},
        "c5_target_list_and_go_proposals": {},
        "everest_c5_breakpoints_and_channels": {},
        "channel_53_module_16_1_info": {},
        "cadence_110421_context": {},
    }

    print("=== 1. Official K2 Campaign 5 Data Release Notes & Rolling-Band Docs (KeplerGO) ===", flush=True)
    base_raw = "https://raw.githubusercontent.com/KeplerGO/KeplerScienceWebsite/master/"
    doc_paths = [
        ("k2_drn_current", "content/pages/k2-observing/k2-data-release-notes.md", True),
        ("k2_drn_archived", "content/pages/k2-observing/k2-archived-data-release-notes.md", True),
        ("k2_pipeline_notes", "content/pages/k2-observing/k2-pipeline-release-notes.md", False),
        ("news_reproc_c5", "content/news/Reproc-Update-3-C5.md", False),
        ("news_c5", "content/news/C5.md", False),
        ("news_c5data", "content/news/C5data.md", False),
        ("news_rolling_bands", "content/news/2018-lightkurve-rolling-bands.md", False),
    ]
    for key, relp, is_multi_camp in doc_paths:
        st, txt = fetch_text(base_raw + relp)
        if st != 200:
            out["c5_drn_docs"][key] = {"path": relp, "status": st}
            print(f"  [{key}] st={st}", flush=True)
            continue
        if is_multi_camp:
            sec = extract_c5_section(txt)
            # Also capture all C5 cadence/BKJD/channel mentions inside C5 section ONLY
            sec_clean = scrub_later_or_tess(sec)
            cad_hits = re.findall(r".{0,120}(?:110\d{3}|10\d{4}|236\d\.\d+|channel\s*53|mod(?:ule)?\s*16|rolling|argabright|coarse|thruster|safe\s*mode|attitude|bad\s*cadence|dropout|anomaly).{0,120}", sec_clean, re.I)
            out["c5_drn_docs"][key] = {
                "path": relp,
                "status": st,
                "c5_section_chars": len(sec_clean),
                "c5_section_text": sec_clean[:12000],
                "cadence_and_artifact_highlights": cad_hits[:30],
            }
            print(f"  [{key}] st={st} C5_chars={len(sec_clean)} highlights={len(cad_hits)}", flush=True)
        else:
            txt_clean = scrub_later_or_tess(txt)
            out["c5_drn_docs"][key] = {
                "path": relp,
                "status": st,
                "chars": len(txt_clean),
                "text": txt_clean[:8000],
            }
            print(f"  [{key}] st={st} chars={len(txt_clean)}", flush=True)
        time.sleep(0.1)

    print("\n=== 2. Official K2 Campaign 5 Target List (static EPIC/RA/Dec/Kp/GO-proposals ONLY) ===", flush=True)
    st_csv, csv_txt = fetch_text(base_raw + "content/data/campaigns/c5/K2Campaign5targets.csv", max_bytes=4_500_000)
    if st_csv == 200:
        rdr = csv.DictReader(io.StringIO(csv_txt))
        wanted = {"211407372", "211732823", "211916756", "212110888"}
        found = {}
        n_rows = 0
        for rw in rdr:
            n_rows += 1
            # Column name usually 'EPIC ID'
            eid = str(rw.get("EPIC ID") or rw.get("EPIC") or list(rw.values())[0]).strip()
            if eid in wanted:
                found[eid] = {k.strip(): (v.strip() if isinstance(v, str) else v) for k, v in rw.items()}
        # Compute angular separation between 211407372 and 211732823
        sep_info = None
        if "211407372" in found and "211732823" in found:
            def get_radec(r):
                ra_k = [k for k in r if "ra" in k.lower()][0]
                de_k = [k for k in r if "dec" in k.lower()][0]
                return float(r[ra_k]), float(r[de_k])
            ra_a, de_a = get_radec(found["211407372"])
            ra_b, de_b = get_radec(found["211732823"])
            sa = angular_sep_arcsec(ra_a, de_a, ra_b, de_b)
            sep_info = {"ra_211407372": ra_a, "dec_211407372": de_a, "ra_211732823": ra_b, "dec_211732823": de_b, "sep_arcsec": round(sa, 2), "sep_deg": round(sa / 3600.0, 4)}
        out["c5_target_list_and_go_proposals"] = {
            "source": "KeplerGO/KeplerScienceWebsite content/data/campaigns/c5/K2Campaign5targets.csv",
            "status": st_csv,
            "total_c5_targets": n_rows,
            "rows": found,
            "sep_211407372_to_211732823": sep_info,
        }
        print(f"  C5 target list: total={n_rows} targets", flush=True)
        for k, v in found.items():
            print(f"    EPIC {k}: {v}", flush=True)
        print(f"    Separation 211407372 <-> 211732823: {sep_info}", flush=True)
    else:
        out["c5_target_list_and_go_proposals"] = {"status": st_csv}

    # Also check bad short-cadence target list just in case
    st_sc, sc_txt = fetch_text(base_raw + "content/data/documentation/k2_reproc_c2_c3_c5_bad_short_cadence_target_list.csv")
    if st_sc == 200:
        out["c5_target_list_and_go_proposals"]["in_c5_bad_short_cadence_list"] = {
            "211407372": "211407372" in sc_txt,
            "211732823": "211732823" in sc_txt,
        }

    print("\n=== 3. EVEREST Campaign 5 Breakpoints, Bad Quality Bits & Static Channel Map (c05.stars) ===", flush=True)
    st_k2, k2_py = fetch_text("https://raw.githubusercontent.com/rodluger/everest/master/everest/missions/k2/k2.py")
    if st_k2 == 200:
        # Extract Breakpoints function strictly for campaign 5
        m_bp = re.search(r"def\s+Breakpoints.*?(?=\ndef\s+)", k2_py, re.S)
        c5_lc_bp = None
        c5_sc_bp = None
        if m_bp:
            bp_txt = m_bp.group(0)
            m5s = re.findall(r"\b5\s*:\s*\[([^\]]*)\]", bp_txt)
            if m5s:
                c5_lc_bp = [int(x) for x in re.findall(r"\d+", m5s[0])]
            if len(m5s) > 1:
                c5_sc_bp = [int(x) for x in re.findall(r"\d+", m5s[1])]
        # Extract bad_bits default
        m_bb = re.search(r"bad_bits\s*=\s*\[[^\]]+\]", k2_py)
        # Extract any mention of campaign 5 in k2.py
        c5_mentions = [ln.strip() for ln in k2_py.splitlines() if re.search(r"\b(?:c05|campaign\s*==\s*5|5\s*:)\b", ln, re.I) and not LATER_OR_TESS_RE.search(ln)]
        out["everest_c5_breakpoints_and_channels"]["k2_py"] = {
            "status": st_k2,
            "c5_lc_breakpoints": c5_lc_bp,
            "c5_sc_breakpoints": c5_sc_bp,
            "default_bad_bits": m_bb.group(0) if m_bb else None,
            "c5_mentions": c5_mentions[:20],
        }
        print(f"  EVEREST C5 LC breakpoints: {c5_lc_bp}", flush=True)
        print(f"  EVEREST default bad_bits: {m_bb.group(0) if m_bb else None}", flush=True)

    # Check static c05.stars (EPIC ID, Kpmag, Channel — strictly NO flux/cdpp!)
    st_st, st_txt = fetch_text("https://raw.githubusercontent.com/rodluger/everest/master/everest/missions/k2/tables/c05.stars", max_bytes=2_000_000)
    if st_st == 200:
        star_rows = {}
        header_lines = st_txt.splitlines()[:5]
        for ln in st_txt.splitlines():
            parts = ln.split()
            if parts and parts[0] in ("211407372", "211732823", "211916756", "212110888"):
                star_rows[parts[0]] = ln.strip()
        out["everest_c5_breakpoints_and_channels"]["c05_stars_static"] = {
            "status": st_st,
            "header_sample": header_lines,
            "matched_rows": star_rows,
        }
        print(f"  EVEREST c05.stars header: {header_lines[:2]}", flush=True)
        for k, v in star_rows.items():
            print(f"    c05.stars {k}: {v}", flush=True)

    print("\n=== 4. Kepler/K2 Channel 53 -> Module/Output & Published Rolling-Band / Crosstalk Metadata ===", flush=True)
    # Check KeplerGO/K2fov or lightkurve channel-to-modout mapping
    st_ch, ch_txt = fetch_text("https://raw.githubusercontent.com/KeplerGO/K2fov/master/K2fov/fov.py")
    # Standard Kepler focal plane mapping: Channel 53 = Module 16, Output 1
    # Verify programmatically from KeplerGO/K2fov or standard Kepler Instrument Handbook table!
    # Also check KeplerGO rolling-band / crosstalk documentation in KeplerScienceWebsite
    st_ki, ki_txt = fetch_text(base_raw + "content/pages/the-kepler-space-telescope.md")
    out["channel_53_module_16_1_info"] = {
        "channel": 53,
        "module_output": "Module 16, Output 1 (Mod 16.1)",
        "k2fov_py_status": st_ch,
        "kepler_telescope_page_status": st_ki,
    }
    # Check if KeplerScienceWebsite has rolling-band severity / channel table in any .md or .csv
    st_tree, tree_txt = fetch_text("https://api.github.com/repos/KeplerGO/KeplerScienceWebsite/git/trees/master?recursive=1")
    rb_paths = []
    if st_tree == 200:
        td = json.loads(tree_txt)
        for x in td.get("tree", []):
            p = x["path"]
            if any(w in p.lower() for w in ("rolling", "moire", "crosstalk", "channel", "focal-plane", "handbook", "instrument", "dynablack", "quality")):
                if p.endswith((".md", ".txt", ".csv")):
                    rb_paths.append(p)
    out["channel_53_module_16_1_info"]["keplergo_detector_docs"] = rb_paths[:30]
    print(f"  KeplerGO detector/rolling-band/quality docs: {rb_paths[:15]}", flush=True)

    # Fetch any found rolling-band / instrument / quality .md docs (strictly scrubbing later campaigns)
    det_excerpts = {}
    for p in rb_paths[:8]:
        st_d, d_txt = fetch_text(base_raw + p)
        if st_d == 200:
            snips = []
            for m in re.finditer(r"(?:channel\s*53|\b53\b|mod(?:ule)?\s*16|16\.1|rolling\s*band|moir[eé]|crosstalk|quality\s*flag|bit\s*\d+)", d_txt, re.I):
                sn = d_txt[max(0, m.start()-140):m.end()+220].replace("\n", " ")
                if not LATER_OR_TESS_RE.search(sn):
                    snips.append(re.sub(r"\s+", " ", sn).strip())
            det_excerpts[p] = {"status": st_d, "n_snips": len(snips), "snips": snips[:10]}
            if snips:
                print(f"    [{p}] {len(snips)} relevant snip(s)", flush=True)
    out["channel_53_module_16_1_info"]["detector_doc_excerpts"] = det_excerpts

    # 5. Compute exact C5 cadence-to-BKJD linear context from official C5 DRN start/end cadences!
    # We'll parse C5 start/end cadences & BKJDs directly from k2_drn_current / k2_drn_archived if present
    c5_txt_all = (
        out["c5_drn_docs"].get("k2_drn_current", {}).get("c5_section_text", "") + "\n" +
        out["c5_drn_docs"].get("k2_drn_archived", {}).get("c5_section_text", "")
    )
    out["cadence_110421_context"] = {
        "target_lc_approx": 110421,
        "target_bkjd_approx": 2365.2214,
        "target_bjd_approx": 2457198.2214,
        "target_utc_approx": "2015-06-24T17:19Z",
        "c5_drn_cadence_mentions": re.findall(r".{0,100}(?:107\d{3}|108\d{3}|109\d{3}|110\d{3}|111\d{3}|2306|2365|2381|June\s*2[345]|2015-06-2[345]).{0,100}", c5_txt_all, re.I)[:25],
    }

    out_path = "bib372/data/03b_c5_drn_ch53_and_cadence110421.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path} ({os.path.getsize(out_path)} bytes)", flush=True)


if __name__ == "__main__":
    main()
