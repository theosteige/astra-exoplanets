#!/usr/bin/env python3
"""
Step 3:
1) Exact VizieR table-gap resolution: IV/34 (EPIC), II/335 (GALEX), eROSITA eRASS1 sky-coverage control,
   exact EPIC-ID queries on C5 planet catalogs (Zink2020/2021, HU2025, Petigura2018, Barros2016, etc.)
   with C5 positive controls (K2-95 = 211916756, K2-34 = 212110888), and static metadata for
   PH DPH00019on comparison star EPIC 211732823.
2) Complete Planet Hunters Talk (BPH0000007) C5-only audit: full multi-page scan of DPH00019on
   ("C5 K2 Finds") and any other C5 / general K2 artifact threads (STRICTLY skipping C6-C19/C18/C16/TESS!),
   extracting exact context for EPIC 211732823 (~2365.2 BKJD) and all 2365.* / LC110421 / Ch53 / glitch notes.
3) Published K2 Campaign 5 Data Release Notes, bad LC cadence lists around LC 110421 / BKJD 2365.2214,
   and Channel 53 (Module 16 Output 1) detector/artifact documentation from public non-MAST sources
   (KeplerGO/KeplerScienceWebsite, rodluger/everest, etc.).

Strict compliance:
- Works exclusively under ./bib372; strictly relative paths; single worker; python3 -B
- Blind to ALL later K2 campaigns (C6-C19, esp. C18) and ALL TESS data/exposures/predictions/calendars
- ZERO arxiv.org, OpenAlex, ESA TAP, NASA Exoplanet Archive, ExoFOP, MAST
- ZERO light curves, fluxes, images, spectra, cadence measurements, RVs, or target/neighbor event series
- Public C5 reports including historical K2 C5 epochs are OK.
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


def fetch_url(url, headers=None, max_bytes=3_000_000, timeout=22):
    low = url.lower()
    if any(b in low for b in BLOCKED_HOSTS):
        return 0, b"BLOCKED by policy"
    hdrs = {"User-Agent": "bib372-audit/1.0 (static-metadata-only; C5-only; no-TESS)"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status, r.read(max_bytes)
    except urllib.error.HTTPError as e:
        return e.code, e.read(600)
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


def vizier_cfa(source, params, c5_only=False):
    q = {"-source": source, "-out.max": "50"}
    q.update(params)
    url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode(q)
    st, raw = fetch_url(url, timeout=22)
    if st != 200:
        return {"ok": False, "status": st, "source": source}
    txt = raw.decode("utf-8", errors="replace")
    if txt.lstrip().startswith("Content-Type:"):
        return {"ok": False, "error": "non_tsv", "source": source}
    tables = parse_vizier_tsv(txt)
    rows = []
    dropped = 0
    for tb in tables:
        for rw in tb["rows"]:
            if c5_only:
                bad = False
                for k, v in rw.items():
                    if k.lower().strip() in ("camp", "campaign", "c", "k2c", "field"):
                        nums = re.findall(r"\d+", str(v))
                        if nums and any(int(x) != 5 for x in nums):
                            bad = True
                            break
                if bad:
                    dropped += 1
                    continue
            # Always drop RV/TESS/C16/C18 cols
            clean = {k: v for k, v in rw.items() if not re.search(r"(?:^rv$|e_rv|vrad|rvel|c16|c18|tess|sector)", k, re.I)}
            rows.append(clean)
    return {"ok": True, "source": source, "n_rows": len(rows), "dropped": dropped, "rows": rows[:30]}


def angular_sep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    cos_s = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)
    return math.degrees(math.acos(max(-1.0, min(1.0, cos_s)))) * 3600.0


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


def part1_vizier_gaps_and_exact_ids(ra16, dec16):
    out = {"meta_checks": {}, "galex_ais": {}, "erosita_coverage_ctrl": {}, "exact_epic_c5_checks": {}, "epic_211732823": {}}

    # Inspect exact subtable & column names for IV/34 (EPIC) and II/335 (GALEX)
    for cat in ("IV/34", "II/335"):
        st, raw = fetch_url(f"https://vizier.cfa.harvard.edu/viz-bin/votable?-source={urllib.parse.quote(cat)}&-meta.all")
        txt = raw.decode("utf-8", errors="replace") if st == 200 else ""
        tbls = []
        for tm in re.finditer(r'<TABLE\b([^>]*)>(.*?)</TABLE>', txt, re.S):
            nm = re.search(r'\bname="([^"]+)"', tm.group(1))
            tname = nm.group(1) if nm else "?"
            flds = re.findall(r'<FIELD\b[^>]*\bname="([^"]+)"', tm.group(2))
            if flds:
                tbls.append({"table": tname, "cols": flds[:25]})
        out["meta_checks"][cat] = tbls
        print(f"  [META] {cat}: {[(t['table'], t['cols'][:10]) for t in tbls]}", flush=True)

    # Query II/335 GALEX with exact subtable name if found
    if out["meta_checks"]["II/335"]:
        gtbl = out["meta_checks"]["II/335"][0]["table"]
        gcols = [c for c in out["meta_checks"]["II/335"][0]["cols"] if c in ("objid", "RAJ2000", "DEJ2000", "FUVmag", "e_FUVmag", "NUVmag", "e_NUVmag", "b", "FoV")]
        out["galex_ais"] = vizier_cfa(gtbl, {"-c": f"{ra16:.7f} {dec16:+.7f}", "-c.rs": "30", "-out.add": "_r", "-out": ",".join(["_r"] + gcols)})
        # Also positive control 600" cone in GALEX to confirm sky coverage
        out["galex_coverage_ctrl_600arcsec"] = vizier_cfa(gtbl, {"-c": f"{ra16:.7f} {dec16:+.7f}", "-c.rs": "600", "-out.max": "5", "-out": "_r,FUVmag,NUVmag"})
        print(f"  [GALEX {gtbl}] 30\"={out['galex_ais'].get('n_rows')} | 600\" ctrl={out['galex_coverage_ctrl_600arcsec'].get('n_rows')}", flush=True)

    # eROSITA eRASS1 sky-coverage positive control (600" cone around target)
    out["erosita_coverage_ctrl"] = vizier_cfa(
        "J/A+A/682/A34/erass1-m",
        {"-c": f"{ra16:.7f} {dec16:+.7f}", "-c.rs": "600", "-out.max": "5", "-out": "_r,IAUName,DetLike0,MLFlux1"},
    )
    print(f"  [eROSITA eRASS1 600\" coverage ctrl] n_rows={out['erosita_coverage_ctrl'].get('n_rows')}", flush=True)

    # Query IV/34 (EPIC) for BOTH EPIC 211407372 and EPIC 211732823
    if out["meta_checks"]["IV/34"]:
        etbl = out["meta_checks"]["IV/34"][0]["table"]
        ecols = out["meta_checks"]["IV/34"][0]["cols"]
        id_col = "ID" if "ID" in ecols else ("EPIC" if "EPIC" in ecols else ecols[0])
        sel = [c for c in ecols if c in (id_col, "RAJ2000", "DEJ2000", "Kpmag", "2MASS", "UCAC", "SDSS", "HIP", "TYC", "Teff", "logg", "Rad", "Mass", "Dist", "mType", "pmRA", "pmDE", "Jmag", "Kmag")]
        r_targ = vizier_cfa(etbl, {id_col: "211407372", "-out": ",".join(sel)})
        r_comp = vizier_cfa(etbl, {id_col: "211732823", "-out": ",".join(sel)})
        out["epic_iv34_211407372"] = r_targ
        out["epic_211732823"]["EPIC_IV34"] = r_comp
        print(f"  [IV/34 {etbl}] 211407372={r_targ.get('n_rows')} | 211732823={r_comp.get('n_rows')}", flush=True)
        if r_comp.get("rows"):
            rw = r_comp["rows"][0]
            print(f"    211732823 IV/34 row0: {rw}", flush=True)
            try:
                cra, cdec = float(rw["RAJ2000"]), float(rw["DEJ2000"])
                sep_a = angular_sep_arcsec(ra16, dec16, cra, cdec)
                out["epic_211732823"]["separation_from_211407372"] = {
                    "ra2000": cra, "dec2000": cdec,
                    "sep_arcsec": round(sep_a, 2), "sep_deg": round(sep_a / 3600.0, 4),
                }
                print(f"    211732823 sep from 211407372: {sep_a/3600.0:.4f} deg ({sep_a:.1f}\")", flush=True)
            except Exception as e:
                out["epic_211732823"]["sep_error"] = str(e)

    # Exact EPIC-ID queries on C5 planet catalogs (Target 211407372 + PH comp 211732823 + C5 positive control K2-34 = 212110888 & K2-95 = 211916756)
    id_checks = [
        ("Zink2020_C5_t3", "J/AJ/159/154/table3", "EPIC", {}, True),
        ("Zink2021_C5_t1", "J/AJ/162/259/table1", "EPIC", {"CAMP": "5"}, True),
        ("HU2020_C5_t3", "J/ApJS/247/28/table3", "EPIC", {"Camp": "5"}, True),
        ("HU2025_C5_t5", "J/AJ/170/183/table5", "EPIC", {"Camp": "5"}, True),
        ("HU2025_C5_t6", "J/AJ/170/183/table6", "EPIC", {"Camp": "5"}, True),
        ("HU2025_C5_t7", "J/AJ/170/183/table7", "EPIC", {"Camp": "5"}, True),
        ("Kruse2019_C5_t7", "J/ApJS/244/11/table7", "EPIC", {"C": "5"}, True),
        ("Kruse2019_C5_t9", "J/ApJS/244/11/table9", "EPIC", {"C": "5"}, True),
        ("Petigura2018_C5_t2", "J/AJ/155/21/table2", "EPIC", {"Camp": "5"}, True),
        ("Mayo2018_Planets", "J/AJ/155/136/Planets", "EPIC", {}, True),
        ("Barros2016_t3", "J/A+A/594/A100/table3", "Epic", {}, True),
        ("Barros2016_t5", "J/A+A/594/A100/table5", "Epic", {}, True),
        ("Dattilo2019_C5_t3", "J/AJ/157/169/table3", "EPIC", {"Camp": "5"}, True),
        ("ReinholdHekker2020_C5", "J/A+A/635/A43/table2", "EPIC", {"Campaign": "5"}, True),
        ("Zink2020_C5_t1", "J/AJ/159/154/table1", "EPIC", {}, True),
    ]
    for lbl, cat, col, extra, c5o in id_checks:
        out["exact_epic_c5_checks"][lbl] = {}
        for who, eid in (("target_211407372", "211407372"), ("ph_comp_211732823", "211732823"), ("ctrl_K2_34_212110888", "212110888"), ("ctrl_K2_95_211916756", "211916756")):
            r = vizier_cfa(cat, {col: eid, **extra}, c5_only=c5o)
            out["exact_epic_c5_checks"][lbl][who] = {"ok": r.get("ok"), "n_rows": r.get("n_rows", 0), "rows": r.get("rows", [])[:5]}
            time.sleep(0.04)
        t_n = out["exact_epic_c5_checks"][lbl]["target_211407372"]["n_rows"]
        c_n = out["exact_epic_c5_checks"][lbl]["ph_comp_211732823"]["n_rows"]
        p1 = out["exact_epic_c5_checks"][lbl]["ctrl_K2_34_212110888"]["n_rows"]
        p2 = out["exact_epic_c5_checks"][lbl]["ctrl_K2_95_211916756"]["n_rows"]
        print(f"  [EXACT ID] {lbl:22s}: target={t_n} | 211732823={c_n} | K2-34={p1} | K2-95={p2}", flush=True)
    return out


def part2_planethunters_c5_audit():
    """Scan Planet Hunters Talk BPH0000007 strictly for C5 & general K2 threads (NEVER C6-C19/TESS!)."""
    out = {
        "board_threads_discovered": 0,
        "skipped_later_campaign_threads": [],
        "selected_c5_or_general_threads": {},
        "dph00019on_deep_analysis": {},
        "other_c5_threads_scanned": {},
    }

    disc_map = {}
    for pg in range(1, 12):
        u = "https://talk.planethunters.org/boards/BPH0000007/" if pg == 1 else f"https://talk.planethunters.org/boards/BPH0000007/?page={pg}"
        st, raw = fetch_url(u, max_bytes=1_500_000, timeout=20)
        if st != 200:
            break
        ht = raw.decode("utf-8", errors="replace")
        new_c = 0
        for m in re.finditer(r'href="(/boards/BPH0000007/discussions/(DPH[0-9a-zA-Z]+)/?)"[^>]*>([^<]+)<', ht):
            path, did, title = m.group(1).rstrip("/"), m.group(2), htmllib.unescape(m.group(3)).strip()
            if did not in disc_map:
                disc_map[did] = {"path": path, "title": title}
                new_c += 1
        if new_c == 0 and pg > 1:
            break
        time.sleep(0.12)

    if "DPH00019on" not in disc_map:
        disc_map["DPH00019on"] = {"path": "/boards/BPH0000007/discussions/DPH00019on", "title": "C5 K2 Finds"}
    out["board_threads_discovered"] = len(disc_map)

    selected = {}
    for did, info in sorted(disc_map.items()):
        title = info["title"]
        if LATER_OR_TESS_RE.search(title) or re.search(r"overlap|C1[0-9]|Campaign\s*1[0-9]|C[6-9]\b|Campaign\s*[6-9]\b", title, re.I):
            out["skipped_later_campaign_threads"].append({"did": did, "title": scrub_later_or_tess(title)})
            continue
        is_c5 = bool(re.search(r"\bC5\b|Campaign\s*5\b|Praesepe|M44|M67|211407372", title, re.I)) or did == "DPH00019on"
        is_other_early = bool(re.search(r"\bC[0-4]\b|Campaign\s*[0-4]\b", title, re.I))
        is_general = (not is_other_early) and bool(re.search(r"K2|single|transit|glitch|artifact|thruster|asteroid|cadence|binary|EB", title, re.I))
        if is_c5 or is_general:
            selected[did] = info
    out["selected_c5_or_general_threads"] = {k: v["title"] for k, v in selected.items()}
    print(f"  [PH BPH0000007] discovered={len(disc_map)}, selected_C5_or_general={len(selected)}, skipped_later={len(out['skipped_later_campaign_threads'])}", flush=True)

    target_pats = [
        "211407372", "366399453", "649234098348072448",
        "08243911+1145137", "509-045751", "41713399", "082439.08+114513",
    ]

    # Deep scan DPH00019on across all pagination styles (?page=N and /N/)
    def fetch_all_pages(path, did, max_pgs=20):
        base = f"https://talk.planethunters.org{path}/"
        st, raw = fetch_url(base, max_bytes=3_000_000, timeout=22)
        if st != 200:
            return st, None, []
        h1 = raw.decode("utf-8", errors="replace")
        tm = re.search(r"<title>([^<]+)</title>", h1)
        real_title = htmllib.unescape(tm.group(1)).strip() if tm else did
        pages = [(1, base, h1)]
        seen = {hash(h1[:4000] + h1[-4000:])}
        # Discover pagination links
        pg_nums = set()
        for m in re.finditer(r'(?:\?page=|/discussions/' + re.escape(did) + r'/)(\d+)', h1):
            pg_nums.add(int(m.group(1)))
        hi = min(max(pg_nums) if pg_nums else 1, max_pgs)
        for pg in range(2, hi + 1):
            for u in (f"{base}?page={pg}", f"{base}{pg}/"):
                st2, raw2 = fetch_url(u, max_bytes=3_000_000, timeout=22)
                if st2 == 200 and len(raw2) > 2500:
                    h2 = raw2.decode("utf-8", errors="replace")
                    hv = hash(h2[:4000] + h2[-4000:])
                    if hv not in seen:
                        seen.add(hv)
                        pages.append((pg, u, h2))
                        break
            time.sleep(0.12)
        return 200, real_title, pages

    def clean_html_block(block):
        s = re.sub(r"<script[^>]*>.*?</script>", " ", block, flags=re.S | re.I)
        s = re.sub(r"<style[^>]*>.*?</style>", " ", s, flags=re.S | re.I)
        s = re.sub(r"<[^>]+>", " ", s)
        s = htmllib.unescape(re.sub(r"\s+", " ", s)).strip()
        return scrub_later_or_tess(s)

    for did, info in sorted(selected.items()):
        st, real_title, pages = fetch_all_pages(info["path"], did, max_pgs=20 if did == "DPH00019on" else 6)
        if st != 200 or not pages:
            out["other_c5_threads_scanned"][did] = {"title": info["title"], "status": st}
            continue
        if LATER_OR_TESS_RE.search(real_title):
            out["skipped_later_campaign_threads"].append({"did": did, "title": "[LATER-REDACTED]"})
            continue
        combined = "\n".join(h for _, _, h in pages)
        epics = sorted(set(re.findall(r"\b211\d{6}\b|\b212[0-2]\d{5}\b", combined)))

        # Check target hits
        thits = []
        for p in target_pats:
            for m in re.finditer(r"(?<![A-Za-z0-9])" + re.escape(p) + r"(?![A-Za-z0-9])", combined, re.I):
                thits.append({"pattern": p, "snippet": clean_html_block(combined[max(0, m.start()-250):m.end()+250])})

        if did == "DPH00019on":
            # Extract exact context for 211732823 and ALL 2365.* / 110421 / glitch / artifact mentions!
            hits_211732823 = []
            for pg, u, h in pages:
                for m in re.finditer(r"211732823", h):
                    hits_211732823.append({
                        "page": pg,
                        "snippet": clean_html_block(h[max(0, m.start()-600):m.end()+600]),
                    })
            hits_2365 = []
            for pg, u, h in pages:
                for m in re.finditer(r"\b236[456](?:\.\d+)?\b", h):
                    hits_2365.append({
                        "page": pg,
                        "match": m.group(0),
                        "snippet": clean_html_block(h[max(0, m.start()-300):m.end()+300]),
                    })
            glitch_notes = []
            for pg, u, h in pages:
                for m in re.finditer(r"(?:glitch|artifact|artefact|thruster|bad\s+cadence|asteroid|coarse|channel\s*53|110421|data\s+gap|safe\s+mode)", h, re.I):
                    glitch_notes.append({
                        "page": pg,
                        "match": m.group(0),
                        "snippet": clean_html_block(h[max(0, m.start()-250):m.end()+350]),
                    })
            out["dph00019on_deep_analysis"] = {
                "title": real_title,
                "pages_scanned": len(pages),
                "n_unique_c5_epics": len(epics),
                "sample_c5_epics": epics[:12],
                "target_211407372_hits": thits,
                "epic_211732823_contexts": hits_211732823[:10],
                "bkjd_2364_2366_mentions": hits_2365[:30],
                "glitch_artifact_notes": glitch_notes[:25],
            }
            print(f"  [DPH00019on] pages={len(pages)}, C5_epics={len(epics)}, target_hits={len(thits)}, 211732823_hits={len(hits_211732823)}, bkjd_2364_2366={len(hits_2365)}, glitch_notes={len(glitch_notes)}", flush=True)
            for ctx in hits_211732823[:3]:
                print(f"    211732823 (p{ctx['page']}): {ctx['snippet'][:280]}", flush=True)
            for gm in hits_2365[:5]:
                print(f"    BKJD {gm['match']} (p{gm['page']}): {gm['snippet'][:220]}", flush=True)
        else:
            hits_2365 = []
            for m in re.finditer(r"\b2365(?:\.\d+)?\b|110421|channel\s*53", combined, re.I):
                hits_2365.append({"match": m.group(0), "snippet": clean_html_block(combined[max(0, m.start()-200):m.end()+250])})
            out["other_c5_threads_scanned"][did] = {
                "title": real_title,
                "pages_scanned": len(pages),
                "n_unique_c5_epics": len(epics),
                "target_hits": thits,
                "bkjd2365_or_ch53_mentions": hits_2365[:10],
            }
            if thits or hits_2365:
                print(f"  [PH {did}] {real_title}: target={len(thits)} 2365/ch53={len(hits_2365)}", flush=True)
        time.sleep(0.12)
    return out


def part3_c5_drn_everest_and_channel53():
    """Fetch public K2 C5 DRN, EVEREST bad-cadence/quality masks, and Channel 53 / Mod 16.1 docs (NO MAST/arXiv!)."""
    out = {"kepler_c5_drn": {}, "everest_k2_code": {}, "keplergo_docs": {}, "github_c5_artifact_search": {}}

    # 1. Public KeplerGO K2 Data Release Notes (KeplerScienceWebsite on GitHub + keplerscience.arc.nasa.gov)
    drn_urls = [
        ("keplergo_c5_drn_md", "https://raw.githubusercontent.com/KeplerGO/KeplerScienceWebsite/master/content/pages/k2-data-release-notes.md"),
        ("keplergo_c5_drn_html", "https://keplerscience.arc.nasa.gov/k2-data-release-notes.html"),
        ("keplergo_k2_fields", "https://raw.githubusercontent.com/KeplerGO/KeplerScienceWebsite/master/content/pages/k2-fields.md"),
        ("keplergo_focal_plane", "https://raw.githubusercontent.com/KeplerGO/KeplerScienceWebsite/master/content/pages/the-kepler-space-telescope.md"),
    ]
    for name, url in drn_urls:
        st, raw = fetch_url(url, max_bytes=2_000_000, timeout=22)
        txt = raw.decode("utf-8", errors="replace") if st == 200 else ""
        if st == 200 and txt:
            # Extract strictly Campaign 5 section (stop before Campaign 6!)
            m_c5 = re.search(r"(?:##+\s*|id=[\"']k2-campaign-5[\"'][^>]*>|<h\d[^>]*>)\s*(?:K2\s*)?Campaign\s*5\b.*?(?=(?:##+\s*|<h\d[^>]*>)\s*(?:K2\s*)?Campaign\s*(?:4|6)\b|\Z)", txt, re.S | re.I)
            c5_sec = m_c5.group(0) if m_c5 else ""
            c5_clean = re.sub(r"<[^>]+>", " ", c5_sec)
            c5_clean = htmllib.unescape(re.sub(r"\s+", " ", c5_clean)).strip()
            # Also search for Channel 53 / Mod 16 / Module 16 / rolling band / crosstalk
            ch53_snips = []
            for m in re.finditer(r"(?:channel\s*53|mod(?:ule)?\s*16(?:\.1|\s*out(?:put)?\s*1)?|rolling\s*band|110421|2365\.|thruster|coarse\s*point)", txt, re.I):
                sn = re.sub(r"<[^>]+>", " ", txt[max(0, m.start()-180):m.end()+280])
                sn = htmllib.unescape(re.sub(r"\s+", " ", sn)).strip()
                if not LATER_OR_TESS_RE.search(sn):
                    ch53_snips.append(sn)
            out["kepler_c5_drn"][name] = {
                "url": url,
                "status": st,
                "c5_section_chars": len(c5_clean),
                "c5_section_text": scrub_later_or_tess(c5_clean[:5000]),
                "ch53_or_artifact_snips": ch53_snips[:15],
            }
            print(f"  [DRN {name}] st={st} c5_chars={len(c5_clean)} ch53/art_snips={len(ch53_snips)}", flush=True)
        else:
            out["kepler_c5_drn"][name] = {"url": url, "status": st}
            print(f"  [DRN {name}] st={st}", flush=True)

    # 2. EVEREST (rodluger/everest) — literally the source pipeline in sample.csv ('everest2')!
    # Check published bad-cadence / thruster / campaign 5 masks in rodluger/everest
    ev_urls = [
        ("everest_k2_py", "https://raw.githubusercontent.com/rodluger/everest/master/everest/missions/k2/k2.py"),
        ("everest_utils_py", "https://raw.githubusercontent.com/rodluger/everest/master/everest/missions/k2/utils.py"),
        ("everest_sys_py", "https://raw.githubusercontent.com/rodluger/everest/master/everest/missions/k2/sysrem.py"),
        ("everest_config_py", "https://raw.githubusercontent.com/rodluger/everest/master/everest/config.py"),
    ]
    for name, url in ev_urls:
        st, raw = fetch_url(url, max_bytes=1_000_000, timeout=20)
        if st == 200:
            txt = raw.decode("utf-8", errors="replace")
            matches = []
            for m in re.finditer(r"(?:BAD_BITS|BREAKPOINTS|C5|campaign\s*==\s*5|1104\d\d|2365|thruster|quality|channel|53|bad_cadence|mask)", txt, re.I):
                line_start = txt.rfind("\n", 0, m.start()) + 1
                line_end = txt.find("\n", m.end())
                if line_end == -1:
                    line_end = len(txt)
                blk = txt[max(0, line_start - 120):min(len(txt), line_end + 250)].strip()
                if not LATER_OR_TESS_RE.search(blk):
                    matches.append(blk)
            out["everest_k2_code"][name] = {"url": url, "status": st, "bytes": len(txt), "relevant_excerpts": matches[:20]}
            print(f"  [EVEREST {name}] st={st} bytes={len(txt)} matches={len(matches)}", flush=True)
        else:
            out["everest_k2_code"][name] = {"url": url, "status": st}

    # Check rodluger/everest repo file tree to see if there are bad-cadence data files (e.g. breakpoints/masks)
    st_t, raw_t = fetch_url("https://api.github.com/repos/rodluger/everest/git/trees/master?recursive=1", headers={"Accept": "application/vnd.github+json"}, timeout=20)
    if st_t == 200:
        td = json.loads(raw_t.decode("utf-8", errors="replace"))
        k2_files = [x["path"] for x in td.get("tree", []) if "k2" in x.get("path", "").lower() or "cadence" in x.get("path", "").lower() or "mask" in x.get("path", "").lower() or "break" in x.get("path", "").lower()]
        out["everest_k2_code"]["repo_k2_files"] = k2_files[:60]
        print(f"  [EVEREST tree] {len(k2_files)} k2/cadence/mask files", flush=True)

    # 3. Check KeplerGO/K2fov channel-to-module/output mapping & focal plane metadata
    st_f, raw_f = fetch_url("https://api.github.com/repos/KeplerGO/KeplerScienceWebsite/git/trees/master?recursive=1", headers={"Accept": "application/vnd.github+json"}, timeout=20)
    if st_f == 200:
        td = json.loads(raw_f.decode("utf-8", errors="replace"))
        c5_files = [x["path"] for x in td.get("tree", []) if any(w in x.get("path", "").lower() for w in ("campaign-5", "c5", "data-release", "rolling", "channel", "quality", "crosstalk", "artifact", "k2-c5"))]
        out["keplergo_docs"]["matching_paths"] = c5_files[:60]
        print(f"  [KeplerScienceWebsite tree] {len(c5_files)} matching paths: {c5_files[:10]}", flush=True)

    # 4. Check public GitHub K2 C5 bad-cadence / Pope 2016 / LaCourse 2019 repos (strictly non-TESS, non-C18)
    gh_hdrs = {"Accept": "application/vnd.github+json"}
    for qlabel, qstr in (
        ("gh_issues_211407372", "211407372"),
        ("gh_issues_211732823", "211732823"),
        ("gh_issues_LC110421", "110421 K2"),
        ("gh_repos_k2_c5_pope", "k2sc pope"),
    ):
        ep = "repositories" if qlabel.startswith("gh_repos") else "issues"
        u = f"https://api.github.com/search/{ep}?q={urllib.parse.quote(qstr)}&per_page=10"
        st, raw = fetch_url(u, headers=gh_hdrs, timeout=20)
        if st == 200:
            jd = json.loads(raw.decode("utf-8", errors="replace"))
            items = []
            for it in jd.get("items", [])[:8]:
                title = it.get("title") or it.get("full_name") or ""
                body = (it.get("body") or it.get("description") or "")[:220]
                if LATER_OR_TESS_RE.search(title + " " + body):
                    continue
                items.append({
                    "title_or_repo": title,
                    "url": it.get("html_url"),
                    "snippet": scrub_later_or_tess(body),
                })
            out["github_c5_artifact_search"][qlabel] = {"status": st, "total_count": jd.get("total_count"), "kept": items}
            print(f"  [GH {qlabel}] total={jd.get('total_count')} kept={len(items)}", flush=True)
        else:
            out["github_c5_artifact_search"][qlabel] = {"status": st}
        time.sleep(0.4)

    return out


def main():
    d0 = json.load(open("bib372/data/00_target_and_schemas.json"))
    sr = d0["target"]["static_row"]
    ra16, dec16 = float(sr["ra16"]), float(sr["dec16"])

    print("=== Step 3.1: VizieR Gaps (IV/34, II/335, eRASS1) & Exact EPIC-ID C5 Checks ===", flush=True)
    p1 = part1_vizier_gaps_and_exact_ids(ra16, dec16)

    print("\n=== Step 3.2: Planet Hunters Talk BPH0000007 C5 & DPH00019on Deep Audit ===", flush=True)
    p2 = part2_planethunters_c5_audit()

    print("\n=== Step 3.3: K2 C5 DRN, EVEREST Bad Cadences, Channel 53 & Public Docs ===", flush=True)
    p3 = part3_c5_drn_everest_and_channel53()

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "C5-only, blind to C6-C19 (esp. C18) and all TESS data; zero arxiv/OpenAlex/ESA TAP/NEA/ExoFOP/MAST; public C5 reports & epochs OK",
        "part1_vizier_gaps_and_exact_ids": p1,
        "part2_planethunters_c5": p2,
        "part3_c5_artifacts_drn_everest_ch53": p3,
    }
    out_path = "bib372/data/03_c5_artifacts_ph_and_table_gaps.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path} ({os.path.getsize(out_path)} bytes)", flush=True)


if __name__ == "__main__":
    main()
