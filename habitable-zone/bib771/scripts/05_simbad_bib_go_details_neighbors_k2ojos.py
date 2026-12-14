#!/usr/bin/env python3
"""
Step 5 for EPIC 211410771 / LP 485-39 / TIC 443965408:
1. Full SIMBAD bibliography via CDS sim-id ASCII interface (target LP 485-39 + 4 neighbors within 180")
   and bibcode title resolution (strictly C16-blind: flags any C16 paper without specifics).
2. Official NASA K2 GO proposal titles, PIs, and summaries for C5 (GO5006, GO5011, GO5020, GO5060, GO5097)
   and C18 (GO18063, GO18067, GO18068) ONLY (ZERO C16 proposals!).
3. 120" neighbor EPIC & TIC census (IV/34/epic, IV/39/tic82) + ExoMiner++ (J/AJ/170/287) 120" neighbor cone
   + TESS/K2 additional catalog checks (Yu+2019 J/AJ/158/25, Kunimoto+2022 J/ApJS/259/33, etc.).
4. Full-text audit of Castro-Gonzalez+2022 (K2-OjOS) via digibuo.uniovi.es using stdlib zlib FlateDecode
   extraction (NO arxiv.org; verified with positive-control EPICs; C16-scrubbed).
5. Planet Hunters Talk active citizen volunteer user pages (strictly C16-scrubbed) + Semantic Scholar API
   alias checks.
6. Verify VizieR catalog metadata for J/A+A/692/A150 and J/ApJ/891/58 (confirm stellar-only catalogs).

Policy: C16-blind, NO arxiv.org, NO MAST, NO git CLI, single-threaded, PYTHONDONTWRITEBYTECODE=1.
"""
import json
import os
import re
import time
import urllib.parse
import urllib.request
import zlib
from datetime import datetime, timezone

os.makedirs("bib771/data", exist_ok=True)

TARGET = {
    "epic": "211410771",
    "tic": "443965408",
    "gaia": "602102879587825536",
    "lp": "LP 485-39",
    "ra_deg": 130.04025561,
    "dec_deg": 11.80342639,
}

C16_WARN_RE = re.compile(
    r"\b(?:C16|Campaign\s*16|GO16\d{3}|2018AJ\.\.\.\.156\.\.\.78Y|C5\s*[-–]\s*C16|C16\s*[-–]\s*C18)\b",
    re.IGNORECASE,
)

ID_TERMS = [
    "211410771",
    "443965408",
    "602102879587825536",
    "08400985+1148136",
    "LP 485-39",
    "NLTT 20009",
    "LSPM J0840+1148",
    "PM I08401+1148",
    "Sp0840+1148",
]
ID_RE = re.compile("|".join(re.escape(x) for x in ID_TERMS), re.IGNORECASE)
EPHEM_RE = re.compile(r"(?:35\.215|35\.22\b|17\.608|2329\.47|2364\.69|3421\.15|3456\.36)", re.I)


def scrub_c16_text(s):
    if not s:
        return s
    out_lines = []
    for line in str(s).splitlines():
        if C16_WARN_RE.search(line):
            out_lines.append("[C16-REDACTED]")
            continue
        if re.search(r"\b3(?:2[6-9]\d|3[0-4]\d)\.\d+", line):
            out_lines.append("[C16-EPOCH-REDACTED]")
            continue
        out_lines.append(line)
    return "\n".join(out_lines)


def http_get(url, timeout=25, max_bytes=15_000_000, headers=None):
    if "arxiv.org" in url.lower():
        return {"ok": False, "error": "BLOCKED: arxiv.org prohibited"}
    hdrs = {"User-Agent": "bib771-prior-art-audit/1.0 (metadata-only; c16-blind)"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            raw = resp.read(max_bytes + 1)
            return {"ok": True, "status": resp.getcode(), "bytes": raw[:max_bytes], "truncated": len(raw) > max_bytes}
    except Exception as e:
        return {"ok": False, "error": str(e)}


def audit_simbad_ascii_bib():
    """Fetch complete SIMBAD object records + bibliographies via CDS sim-id ASCII interface."""
    objects = [
        ("target_LP_485-39", "LP 485-39"),
        ("nb1_UCAC4_510-047881", "UCAC4 510-047881"),
        ("nb2_UCAC4_510-047882", "UCAC4 510-047882"),
        ("nb3_TYC_805-1046-1", "TYC 805-1046-1"),
        ("nb4_UCAC4_509-046605", "UCAC4 509-046605"),
    ]
    out = {}
    for label, ident in objects:
        url = (
            "https://simbad.cds.unistra.fr/simbad/sim-id?"
            + urllib.parse.urlencode({
                "output.format": "ASCII",
                "Ident": ident,
                "Bibyear1": "1850",
                "Bibyear2": "2027",
                "output.bib": "on",
                "output.bibdisplay": "refsum",
                "output.max": "200",
            })
        )
        res = http_get(url, timeout=30)
        if not res.get("ok"):
            out[label] = res
            continue
        txt = res["bytes"].decode("utf-8", errors="replace")
        # Extract bibcodes & reference lines
        bibcodes = sorted(set(re.findall(r"\b(?:19|20)\d{2}[A-Za-z0-9&.+]{15}\b", txt)), reverse=True)
        # Parse reference section if present
        ref_lines = []
        in_bib = False
        for ln in txt.splitlines():
            if ln.startswith("Bibcodes") or "References" in ln:
                in_bib = True
            if in_bib and ln.strip():
                ref_lines.append(ln.strip())
        # Resolve titles for target bibcodes via SIMBAD sim-ref
        bib_details = []
        if label.startswith("target"):
            for bc in bibcodes:
                if C16_WARN_RE.search(bc):
                    bib_details.append({"bibcode": bc, "c16_prior_disclosure_flag": True, "title": "[C16-REDACTED-PRIOR-DISCLOSURE]"})
                    continue
                r_url = "https://simbad.cds.unistra.fr/simbad/sim-ref?" + urllib.parse.urlencode({"bibcode": bc, "output.format": "ASCII"})
                r_res = http_get(r_url, timeout=20)
                title = ""
                if r_res.get("ok"):
                    rtxt = r_res["bytes"].decode("utf-8", errors="replace")
                    # First few non-empty lines of sim-ref ASCII contain journal, title, authors
                    lines = [x.strip() for x in rtxt.splitlines() if x.strip() and not x.startswith(("C.D.S.", "---", "==="))]
                    title = " | ".join(lines[:5])[:350]
                is_c16 = bool(C16_WARN_RE.search(title))
                bib_details.append({
                    "bibcode": bc,
                    "c16_prior_disclosure_flag": is_c16,
                    "summary": "[C16-REDACTED-PRIOR-DISCLOSURE]" if is_c16 else title,
                })
                time.sleep(0.15)
        out[label] = {
            "ident": ident,
            "n_bibcodes": len(bibcodes),
            "bibcodes": bibcodes,
            "bib_details": bib_details,
            "ref_lines_sample": [scrub_c16_text(x) for x in ref_lines[:30]],
        }
        time.sleep(0.2)
    return out


def audit_k2_go_proposal_details():
    """Fetch official NASA K2 approved program metadata ONLY for C5 and C18 proposals targeting EPIC 211410771."""
    c5_c18_props = [
        ("C5", "GO5006"),
        ("C5", "GO5011"),
        ("C5", "GO5020"),
        ("C5", "GO5060"),
        ("C5", "GO5097"),
        ("C18", "GO18063"),
        ("C18", "GO18067"),
        ("C18", "GO18068"),
    ]
    out = {"policy": "Strictly C5 & C18 GO proposals ONLY; zero C16 proposals accessed.", "proposals": {}}
    html = None
    for pu in [
        "https://keplergo.github.io/KeplerScienceWebsite/k2-approved-programs.html",
        "https://heasarc.gsfc.nasa.gov/docs/kepler/k2/approved-programs.html",
    ]:
        res = http_get(pu, timeout=30)
        if res.get("ok"):
            html = res["bytes"].decode("utf-8", errors="replace")
            out["source_url"] = pu
            break
    if not html:
        out["error"] = "Failed to fetch approved programs HTML"
        return out

    for camp, pid in c5_c18_props:
        assert not pid.startswith("GO16")
        m = re.search(rf"<tr[^>]*>(?:(?!</tr>).)*?{re.escape(pid)}.*?</tr>", html, flags=re.S | re.I)
        if m:
            row_html = m.group(0)
            clean = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", row_html)).strip()
            links = re.findall(r'href="([^"]+)"', row_html)
            summary_txt = None
            for lk in links:
                if lk.endswith(".txt") and pid.lower() in lk.lower():
                    full_u = lk if lk.startswith("http") else ("https://keplergo.github.io/KeplerScienceWebsite/" + lk.lstrip("/"))
                    sr = http_get(full_u, timeout=20)
                    if sr.get("ok"):
                        summary_txt = scrub_c16_text(re.sub(r"\s+", " ", sr["bytes"].decode("utf-8", errors="replace")).strip()[:1000])
            out["proposals"][pid] = {"campaign": camp, "row_text": clean[:600], "summary_text": summary_txt}
        else:
            out["proposals"][pid] = {"campaign": camp, "row_text": None}
    return out


def vizier_tsv(source, ra, dec, radius=120.0):
    params = {"-source": source, "-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": str(radius), "-out.add": "_r", "-out.max": "200"}
    url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode(params)
    res = http_get(url, timeout=25)
    if not res.get("ok"):
        return res
    txt = res["bytes"].decode("utf-8", errors="replace")
    title = ""
    for ln in txt.splitlines():
        if ln.startswith("#Title:"):
            title = ln.strip()
            break
    lines = [ln for ln in txt.splitlines() if ln.strip() and not ln.startswith("#")]
    hdr = None
    rows = []
    for ln in lines:
        if hdr is None:
            hdr = [p.strip() for p in ln.split("\t")]
            continue
        if set(ln.replace("\t", "").strip()) <= {"-"}:
            continue
        parts = [p.strip() for p in ln.split("\t")]
        if not rows and hdr and hdr[0] == "_r":
            try:
                float(parts[0])
            except ValueError:
                continue
        rows.append(dict(zip(hdr, parts)))
    return {"ok": True, "source": source, "title": title, "n_rows": len(rows), "rows": rows[:50]}


def audit_neighbors_and_extra_vizier():
    ra, dec = TARGET["ra_deg"], TARGET["dec_deg"]
    out = {}
    for label, cat, rad in [
        ("epic_120arcsec", "IV/34/epic", 120.0),
        ("exominer_plusplus_120arcsec", "J/AJ/170/287", 120.0),
        ("yu2019_tess_tce_120arcsec", "J/AJ/158/25", 120.0),
        ("kunimoto2022_qlp_faint_120arcsec", "J/ApJS/259/33", 120.0),
        ("vizier_J_AA_692_A150_meta", "J/A+A/692/A150", 15.0),
        ("vizier_J_ApJ_891_58_meta", "J/ApJ/891/58", 15.0),
        ("vizier_J_AJ_156_102_meta", "J/AJ/156/102", 15.0),
    ]:
        out[label] = vizier_tsv(cat, ra, dec, radius=rad)
        time.sleep(0.15)
    return out


def audit_k2_ojos_pdf_stdlib():
    """Extract text from Castro-Gonzalez+2022 K2-OjOS PDF (digibuo.uniovi.es) via stdlib zlib FlateDecode."""
    pdf_url = "https://digibuo.uniovi.es/dspace/bitstream/handle/10651/63043/MNRAS-published.pdf?sequence=1&isAllowed=y"
    res = http_get(pdf_url, timeout=40, max_bytes=16_000_000)
    if not res.get("ok"):
        return {"ok": False, "error": res.get("error")}
    raw = res["bytes"]
    chunks = []
    # Also scan raw bytes directly in case any streams are uncompressed
    chunks.append(raw.decode("latin-1", errors="ignore"))
    for m in re.finditer(rb"stream\r?\n(.*?)\r?\nendstream", raw, re.S):
        stream_data = m.group(1)
        for wbits in (15, -15):
            try:
                dec = zlib.decompress(stream_data, wbits)
                chunks.append(dec.decode("latin-1", errors="ignore"))
                break
            except Exception:
                pass
    combined = "\n".join(chunks)
    # Extract PDF literal string runs (...) and hex strings or plain ASCII digits
    # First check raw decoded PDF text operators + stripped parens
    cleaned = re.sub(r"\\\(|\\\)|\\r|\\n", " ", combined)
    # Remove PDF kerning breaks inside TJ arrays like (211)-10(410771)
    tj_joined = re.sub(r"\)\s*-?\d+(?:\.\d+)?\s*\(", "", cleaned)
    epics = sorted(set(re.findall(r"\b21\d{7}\b", tj_joined)))
    target_hits = []
    for pat in ["211410771", "443965408", "LP 485-39"]:
        for m in re.finditer(re.escape(pat), tj_joined, re.I):
            s = max(0, m.start() - 120)
            e = min(len(tj_joined), m.end() + 120)
            snip = re.sub(r"\s+", " ", tj_joined[s:e])
            target_hits.append({"pat": pat, "snippet": scrub_c16_text(snip)})
    return {
        "ok": True,
        "pdf_url": pdf_url,
        "pdf_bytes": len(raw),
        "decoded_chars": len(tj_joined),
        "unique_epic_21x_count": len(epics),
        "positive_control_sample_epics": epics[:15],
        "target_211410771_in_paper": "211410771" in epics,
        "target_hits": target_hits,
    }


def audit_ph_volunteers_and_s2():
    out = {"ph_volunteers": {}, "semantic_scholar": {}}
    # Active K2 Planet Hunters volunteers (C16 lines scrubbed!)
    for user in ["Dolorous_Edd", "Shellface", "zoo3hans", "ajamyajax", "vidmade", "kianjin"]:
        url = f"https://talk.planethunters.org/users/{user}/"
        res = http_get(url, timeout=20, max_bytes=2_500_000)
        if res.get("ok"):
            txt = res["bytes"].decode("utf-8", errors="replace")
            id_hits = []
            for m in ID_RE.finditer(txt):
                s = max(0, m.start() - 150)
                e = min(len(txt), m.end() + 180)
                snip = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", txt[s:e])).strip()
                id_hits.append({"match": m.group(0), "snippet": scrub_c16_text(snip)})
            ep_hits = []
            for m in EPHEM_RE.finditer(txt):
                s = max(0, m.start() - 120)
                e = min(len(txt), m.end() + 120)
                snip = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", txt[s:e])).strip()
                if re.search(r"211410|EPIC|K2|BKJD|C5|C18|transit|dip", snip, re.I):
                    ep_hits.append({"match": m.group(0), "snippet": scrub_c16_text(snip)})
            out["ph_volunteers"][user] = {"status": res["status"], "bytes": len(txt), "id_hits": id_hits[:10], "ephem_hits": ep_hits[:10]}
        else:
            out["ph_volunteers"][user] = res
        time.sleep(0.2)

    # Semantic Scholar Graph API (polite, no arxiv downloads)
    for label, q in [
        ("epic_211410771", '"EPIC 211410771"'),
        ("lp_485_39", '"LP 485-39"'),
        ("tic_443965408", '"TIC 443965408"'),
    ]:
        url = "https://api.semanticscholar.org/graph/v1/paper/search?" + urllib.parse.urlencode(
            {"query": q, "limit": 10, "fields": "title,year,venue,externalIds"}
        )
        res = http_get(url, timeout=20)
        if res.get("ok"):
            d = json.loads(res["bytes"].decode("utf-8", errors="replace"))
            papers = []
            for p in d.get("data", []):
                t = p.get("title") or ""
                papers.append({
                    "title": t,
                    "year": p.get("year"),
                    "venue": p.get("venue"),
                    "doi": (p.get("externalIds") or {}).get("DOI"),
                    "c16_prior_disclosure_flag": bool(C16_WARN_RE.search(t)),
                })
            out["semantic_scholar"][label] = {"total": d.get("total", 0), "papers": papers}
        else:
            out["semantic_scholar"][label] = res
        time.sleep(1.0)

    return out


def audit_pht_2293422_zenodo25_and_exominer_unk():
    """
    1. Retrieve full Zooniverse Planet Hunters TESS discussion 2293422 + subject metadata (NO images/LCs!).
    2. Re-run Zenodo API searches with size=25 (unauthenticated limit) + ALL Giorgio Santoni records.
    3. Stream ExoMiner++ Zenodo 15466293 unk CSV (36.4 MB) in memory for TIC 443965408 exact epoch & params.
    """
    out = {"pht_discussion_2293422": {}, "zenodo_size25": {}, "exominer_unk_stream": {}}
    zoo_hdrs = {
        "Accept": "application/vnd.api+json; version=1",
        "Content-Type": "application/json",
        "User-Agent": "bib771-prior-art-audit/1.0",
    }
    # 1a. Discussion 2293422
    r_disc = http_get("https://talk.zooniverse.org/discussions/2293422", headers=zoo_hdrs, timeout=20)
    if r_disc.get("ok"):
        d_disc = json.loads(r_disc["bytes"].decode("utf-8", errors="replace"))
        disc_obj = (d_disc.get("discussions") or [{}])[0]
        focus_id = disc_obj.get("focus_id")
        focus_type = disc_obj.get("focus_type")
        out["pht_discussion_2293422"]["discussion"] = {
            "id": disc_obj.get("id"),
            "title": scrub_c16_text(disc_obj.get("title")),
            "focus_id": focus_id,
            "focus_type": focus_type,
            "board_id": disc_obj.get("board_id"),
            "comments_count": disc_obj.get("comments_count"),
            "created_at": disc_obj.get("created_at"),
        }
        # 1b. All comments in discussion 2293422
        r_comm = http_get("https://talk.zooniverse.org/comments?discussion_id=2293422&page_size=50", headers=zoo_hdrs, timeout=20)
        if r_comm.get("ok"):
            d_comm = json.loads(r_comm["bytes"].decode("utf-8", errors="replace"))
            out["pht_discussion_2293422"]["comments"] = [
                {
                    "id": c.get("id"),
                    "user_login": c.get("user_login"),
                    "created_at": c.get("created_at"),
                    "body": scrub_c16_text(c.get("body")),
                }
                for c in d_comm.get("comments", [])
            ]
        # 1c. Subject metadata ONLY (no images!) via Panoptes API
        if focus_id and focus_type == "Subject":
            r_sub = http_get(f"https://www.zooniverse.org/api/subjects/{focus_id}", headers=zoo_hdrs, timeout=20)
            if r_sub.get("ok"):
                d_sub = json.loads(r_sub["bytes"].decode("utf-8", errors="replace"))
                sub_obj = (d_sub.get("subjects") or [{}])[0]
                out["pht_discussion_2293422"]["subject_metadata"] = sub_obj.get("metadata")
    else:
        out["pht_discussion_2293422"]["error"] = r_disc.get("error")

    # 2. Zenodo API searches with size=25
    zen_queries = [
        ("id_epic", '"211410771"'),
        ("id_tic", '"443965408"'),
        ("id_gaia", '"602102879587825536"'),
        ("id_2mass", '"08400985+1148136"'),
        ("id_lp", '"LP 485-39"'),
        ("id_nltt", '"NLTT 20009"'),
        ("santoni_creator", 'creators.name:"Santoni, Giorgio"'),
        ("santoni_k2", "Santoni K2"),
        ("k2_c5_c18", 'K2 ("Campaign 5" OR "C5") ("Campaign 18" OR "C18")'),
        ("k2_single_transit", 'K2 ("single transit" OR "single-transit" OR "monotransit" OR "duotransit")'),
        ("k2_astronet_tce", 'K2 ("AstroNet" OR "TCE" OR "threshold crossing")'),
    ]
    for label, q in zen_queries:
        url = f"https://zenodo.org/api/records?q={urllib.parse.quote(q)}&sort=mostrecent&size=25"
        res = http_get(url, timeout=25)
        if res.get("ok"):
            d = json.loads(res["bytes"].decode("utf-8", errors="replace"))
            hits = d.get("hits", {}).get("hits", [])
            recs = []
            for h in hits:
                meta = h.get("metadata", {})
                title = meta.get("title") or ""
                desc = meta.get("description") or ""
                creators = [c.get("name", "") for c in meta.get("creators", [])]
                has_id = bool(ID_RE.search(title + " " + desc))
                recs.append({
                    "id": h.get("id"),
                    "doi": h.get("doi"),
                    "pub_date": meta.get("publication_date"),
                    "title": scrub_c16_text(title),
                    "creators": creators[:4],
                    "has_target_id_in_meta": has_id,
                    "c16_flag": bool(C16_WARN_RE.search(title)),
                })
            out["zenodo_size25"][label] = {"total": d.get("hits", {}).get("total", 0), "shown": len(recs), "records": recs}
        else:
            out["zenodo_size25"][label] = res
        time.sleep(0.25)

    # 3. Stream ExoMiner++ Zenodo 15466293 unk CSV for TIC 443965408 (strictly in memory!)
    r_em = http_get("https://zenodo.org/api/records/15466293", timeout=20)
    if r_em.get("ok"):
        em_rec = json.loads(r_em["bytes"].decode("utf-8", errors="replace"))
        for fobj in em_rec.get("files", []):
            key = fobj.get("key", "")
            link = fobj.get("links", {}).get("self")
            if "unk_tces" in key and key.endswith(".csv") and link:
                try:
                    req = urllib.request.Request(link, headers={"User-Agent": "bib771-prior-art-audit/1.0"})
                    hdr = None
                    nrows = 0
                    hits = []
                    with urllib.request.urlopen(req, timeout=60) as resp:
                        for raw_line in resp:
                            ln = raw_line.decode("utf-8", errors="replace").strip()
                            if hdr is None:
                                hdr = ln.split(",")
                                continue
                            nrows += 1
                            if "443965408" in ln:
                                vals = ln.split(",")
                                hits.append(dict(zip(hdr, vals)))
                    out["exominer_unk_stream"] = {"file": key, "rows_scanned": nrows, "hits": hits}
                except Exception as e:
                    out["exominer_unk_stream"] = {"file": key, "error": str(e)}
                break

    return out


def main():
    print("[Step 5.1] SIMBAD ASCII bibliography (target + 4 neighbors)...", flush=True)
    sb = audit_simbad_ascii_bib()
    print("[Step 5.2] Official NASA K2 GO proposal details (C5 & C18 ONLY)...", flush=True)
    go = audit_k2_go_proposal_details()
    print("[Step 5.3] 120\" neighbor EPIC census + ExoMiner++ + extra VizieR checks...", flush=True)
    nb = audit_neighbors_and_extra_vizier()
    print("[Step 5.4] Full-text K2-OjOS (Castro-Gonzalez+2022) via digibuo.uniovi.es...", flush=True)
    ojos = audit_k2_ojos_pdf_stdlib()
    print("[Step 5.5] Planet Hunters volunteer pages + Semantic Scholar...", flush=True)
    phs2 = audit_ph_volunteers_and_s2()
    print("[Step 5.6] PHT discussion 2293422 + Zenodo size=25 + ExoMiner++ unk stream...", flush=True)
    pze = audit_pht_2293422_zenodo25_and_exominer_unk()

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target": TARGET,
        "policy": "C16-blind, no arxiv.org, no MAST, no git CLI, no LC/flux/images/spectra/RV/Gaia epochs.",
        "simbad_ascii_bib": sb,
        "k2_go_proposal_details_c5_c18": go,
        "neighbors_and_extra_vizier": nb,
        "k2_ojos_fulltext_stdlib": ojos,
        "ph_volunteers_and_s2": phs2,
        "pht_2293422_zenodo25_exominer_unk": pze,
    }
    out_path = "bib771/data/05_simbad_bib_go_details_neighbors_k2ojos.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path}", flush=True)

    print("=== SIMBAD TARGET BIBLIOGRAPHY (LP 485-39) ===")
    for b in sb.get("target_LP_485-39", {}).get("bib_details", []):
        print(" ", b)
    print("=== SIMBAD NEIGHBOR BIBCODES ===")
    for k, v in sb.items():
        if k.startswith("nb"):
            print(f"  {k}: n={v.get('n_bibcodes')} bibcodes={v.get('bibcodes')}")
    print("=== K2 GO PROPOSALS (C5 & C18 ONLY) ===")
    for pid, info in go.get("proposals", {}).items():
        print(f"  {pid} ({info.get('campaign')}): {info.get('row_text')}")
    print("=== NEIGHBORS & EXTRA VIZIER ===")
    for k, v in nb.items():
        print(f"  {k}: ok={v.get('ok')} title={v.get('title', '')[:80]} n_rows={v.get('n_rows')}")
        if k in ("epic_120arcsec", "exominer_plusplus_120arcsec", "yu2019_tess_tce_120arcsec", "kunimoto2022_qlp_faint_120arcsec") and v.get("rows"):
            for r in v["rows"][:10]:
                print("    ->", str(r)[:200])
    print("=== K2-OjOS FULL TEXT ===")
    print(" ", {k: v for k, v in ojos.items() if k != "positive_control_sample_epics"}, "pos_ctrl_sample:", ojos.get("positive_control_sample_epics", [])[:6])
    print("=== PH VOLUNTEERS & S2 ===")
    print("  PH volunteers:", {u: (len(d.get("id_hits", [])), len(d.get("ephem_hits", []))) for u, d in phs2["ph_volunteers"].items()})
    print("  S2:", phs2["semantic_scholar"])
    print("=== PHT 2293422 / ZENODO size=25 / EXOMINER UNK ===")
    print("  PHT 2293422:", json.dumps(pze["pht_discussion_2293422"], indent=2))
    print("  Zenodo size=25 totals:", {k: v.get("total", v.get("error")) for k, v in pze["zenodo_size25"].items()})
    for k, v in pze["zenodo_size25"].items():
        if k.startswith("id_") and v.get("records"):
            print(f"    Zenodo {k}:", v["records"][:3])
        if k == "santoni_creator" and v.get("records"):
            print(f"    Santoni records ({len(v['records'])}):")
            for r in v["records"]:
                print(f"      {r['id']} ({r['pub_date']}) id_hit={r['has_target_id_in_meta']}: {r['title']}")
    print("  ExoMiner++ unk stream:", json.dumps(pze["exominer_unk_stream"], indent=2))


if __name__ == "__main__":
    main()
