#!/usr/bin/env python3
"""
Step 4: Citizen Science & Bibliographic Prior-Art Audit:
1. Planet Hunters Talk (talk.planethunters.org/boards/BPH0000007/):
   - Lists all board titles across pages 1-12.
   - STRICT HOLDOUT GATE: ONLY opens C5-only, C6-only, and non-reserved pre-C16 K2 threads
     (NEVER opens C16, C17, C18, or overlap threads like DPH0001l71, DPH0001ici, DPH0001l84, DPH0001ien!).
   - Scans ALL pages of C5 and C6 K2 Finds threads for EPIC/TIC/Gaia/2MASS/aliases + C5/C6 epochs.
2. Zooniverse Talk API (/searches & /tags) across 6 projects for all 7 targets + aliases.
3. Global bibliographic & repository indexes (NO arxiv.org!):
   - OpenAlex, Crossref, DataCite, Zenodo API (strictly excluding C16/17/18 titles/records).

Strict compliance:
- Single-threaded, PYTHONDONTWRITEBYTECODE=1, python3 -B.
- ZERO arxiv.org, MAST, ExoFOP, or ESA Gaia TAP requests.
- ZERO C16/17/18 coverage, mission times, or candidate reports opened or retained.
"""
import html as htmllib
import json
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bibk7/data", exist_ok=True)

BLOCKED_HOSTS = (
    "arxiv.org",
    "mast.stsci.edu",
    "exofop.ipac.caltech.edu",
    "gea.esac.esa.int",
)

BANNED_PH_THREADS = {
    "DPH0001l71",  # C16 K2 Finds
    "DPH0001ici",  # C5-C16 overlap
    "DPH0001l84",  # C18 K2 Finds
    "DPH0001ien",  # C17-C18 overlap
}

RESERVED_TITLE_RE = re.compile(
    r"\b(?:C1[0-9]|Campaign\s*1[0-9]|GO1[678]\d{3}|C5\s*[-–/]\s*C1[68]|C6\s*[-–/]\s*C17|C16\s*[-–/]\s*C18|overlap)\b",
    re.IGNORECASE,
)
RESERVED_STRICT_RE = re.compile(
    r"\b(?:C16|C17|C18|Campaign\s*1[678]|GO1[678]\d{3})\b",
    re.IGNORECASE,
)
RESERVED_EPOCH_RE = re.compile(r"\b3(?:2[4-9]\d|3\d\d|4\d\d)\.\d+")

# Epoch patterns strictly inside C5 (2305-2384) and C6 (2384-2468)
TARGET_EPOCH_PATS = {
    "T1_211950843": ["2309.18", "2309.17", "2309.2"],
    "T2_211949497": ["2308.78", "2308.77", "2364.70", "55.93", "55.92"],
    "T3_212456147": ["2387.51", "2387.50", "2450.48", "31.49", "62.98"],
    "T4_212552611": ["2408.75", "2461.72", "52.97"],
    "T5_211894013": ["2318.99", "2307.88", "2307.87", "24.11", "24.75"],
    "T6_211597295": ["2322.00", "2351.45", "29.45"],
    "T7_212694315": ["2389.91", "2426.42", "2426.41", "36.50"],
}


def scrub_reserved(text):
    if not text:
        return text
    out = []
    for ln in str(text).splitlines():
        if RESERVED_STRICT_RE.search(ln) or RESERVED_EPOCH_RE.search(ln):
            out.append("[RESERVED-CAMPAIGN-REDACTED]")
        else:
            out.append(ln)
    return "\n".join(out)


def fetch_url(url, headers=None, timeout=22, max_bytes=3_000_000):
    low = url.lower()
    if any(b in low for b in BLOCKED_HOSTS):
        return 0, "BLOCKED by policy"
    hdrs = {"User-Agent": "bibk7-c5c6-prior-art-audit/1.0 (metadata-only; holdout-blind)"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status, r.read(max_bytes).decode("utf-8", errors="replace")
    except urllib.error.HTTPError as e:
        return e.code, e.read(400).decode("utf-8", errors="replace")
    except Exception as e:
        return 0, str(e)


def fetch_json(url, headers=None, timeout=22):
    st, txt = fetch_url(url, headers=headers, timeout=timeout)
    if st == 200:
        try:
            return st, json.loads(txt)
        except Exception as e:
            return st, {"parse_error": str(e), "preview": txt[:200]}
    return st, {"error": txt[:240]}


def extract_distinctive_aliases(t):
    """Extract distinctive non-generic SIMBAD aliases for text search."""
    aliases = []
    for raw in t.get("simbad_aliases", []):
        s = re.sub(r"\s+", " ", raw).strip()
        # Keep distinctive catalog names (LP, NLTT, LSPM, PM, Cl*, JS, HSHJ, AD, BD, HD, TYC, UCAC4, Wolf, Ross, LHS, GJ, etc.)
        if any(s.startswith(p) for p in ("LP ", "NLTT ", "LSPM ", "PM ", "Cl* ", "JS ", "HSHJ ", "AD ", "BD", "HD ", "TYC ", "UCAC4 ", "Wolf ", "Ross ", "LHS ", "GJ ", "G ", "K2-", "KW ", "JC ")):
            if len(s) >= 6 and s not in aliases:
                aliases.append(s)
        # Also extract short cluster member code like "JS 260" or "KW 123"
        m = re.search(r"Cl\*\s+NGC\s+2632\s+([A-Z]{1,4}\s+\d+)", s)
        if m:
            short = m.group(1).strip()
            if len(short) >= 5 and short not in aliases:
                aliases.append(short)
    return aliases[:8]


def scan_text_for_targets(text, targets, aliases_by_key, include_epochs=False):
    hits = {}
    for t in targets:
        k = t["key"]
        id_pats = [t["epic"], t["tic"], t["gaia"], t["twomass"].lstrip("J")] + aliases_by_key.get(k, [])
        found = []
        for p in id_pats:
            if len(p) < 5:
                continue
            pat = re.compile(r"(?<![A-Za-z0-9])" + re.escape(p) + r"(?![A-Za-z0-9])", re.IGNORECASE)
            for m in pat.finditer(text):
                s = max(0, m.start() - 180)
                e = min(len(text), m.end() + 220)
                snip = re.sub(r"<[^>]+>", " ", text[s:e])
                snip = htmllib.unescape(re.sub(r"\s+", " ", snip)).strip()
                found.append({"match": p, "kind": "id", "snippet": scrub_reserved(snip)})
                if len(found) >= 15:
                    break
        if include_epochs:
            for ep in TARGET_EPOCH_PATS.get(k, []):
                # Only match exact 2-decimal BKJD numbers with word boundaries
                if len(ep) >= 6:
                    pat = re.compile(r"(?<![0-9])" + re.escape(ep) + r"(?![0-9])")
                    for m in pat.finditer(text):
                        s = max(0, m.start() - 140)
                        e = min(len(text), m.end() + 180)
                        snip = re.sub(r"<[^>]+>", " ", text[s:e])
                        snip = htmllib.unescape(re.sub(r"\s+", " ", snip)).strip()
                        found.append({"match": ep, "kind": "epoch_window", "snippet": scrub_reserved(snip)})
                        if len(found) >= 20:
                            break
        if found:
            hits[k] = found[:20]
    return hits


def audit_planethunters_c5_c6(targets, aliases_by_key):
    print("[Step 4.1] Auditing Planet Hunters Talk BPH0000007 (strictly C5, C6 & pre-C16 general threads)...", flush=True)
    all_threads = {}
    for pg in range(1, 13):
        u = "https://talk.planethunters.org/boards/BPH0000007/" if pg == 1 else f"https://talk.planethunters.org/boards/BPH0000007/?page={pg}"
        st, ht = fetch_url(u, timeout=20, max_bytes=1_500_000)
        if st != 200:
            break
        links = re.findall(r'href="(/boards/BPH0000007/discussions/(DPH[0-9a-zA-Z]+)/?)"[^>]*>([^<]+)<', ht)
        new_c = 0
        for path, did, title in links:
            if did not in all_threads:
                all_threads[did] = {"path": path.rstrip("/"), "title": htmllib.unescape(title).strip()}
                new_c += 1
        if new_c == 0 and pg > 1:
            break
        time.sleep(0.15)

    # Ensure C5 K2 Finds is included
    if "DPH00019on" not in all_threads:
        all_threads["DPH00019on"] = {"path": "/boards/BPH0000007/discussions/DPH00019on", "title": "C5 K2 Finds"}

    print(f"  Total BPH0000007 board threads listed: {len(all_threads)}", flush=True)

    selected = {}
    skipped_reserved = []
    skipped_other_camp = []
    epic_re = re.compile("|".join(t["epic"] for t in targets))

    for did, info in sorted(all_threads.items()):
        title = info["title"]
        if did in BANNED_PH_THREADS or RESERVED_TITLE_RE.search(title):
            skipped_reserved.append({"did": did, "title": scrub_reserved(title)})
            continue
        # Strictly select C5, C6, or non-campaign-specific general K2 / single-transit / EB / Praesepe / EPIC threads
        is_c5_c6 = bool(re.search(r"\bC5\b|\bC6\b|Campaign\s*5\b|Campaign\s*6\b|Praesepe|M44", title, re.I))
        is_other_camp = bool(re.search(r"\bC(?:0|1|2|3|4|7|8|9|1\d)\b|Campaign\s*(?:0|1|2|3|4|7|8|9|1\d)\b", title, re.I))
        is_general_k2 = (not is_other_camp) and bool(re.search(r"K2|single|transit|binary|binaries|EB|planet|candidate|find|interesting|EPIC", title, re.I))
        is_epic_title = bool(epic_re.search(title))
        if is_c5_c6 or is_general_k2 or is_epic_title:
            selected[did] = info
        else:
            skipped_other_camp.append({"did": did, "title": title})

    print(f"  Selected C5/C6/general threads to open: {len(selected)} | Skipped reserved (C16/17/18/overlap): {len(skipped_reserved)} | Skipped other-camp: {len(skipped_other_camp)}", flush=True)

    scanned = {}
    for did, info in sorted(selected.items()):
        base_url = f"https://talk.planethunters.org{info['path']}/"
        st, ht = fetch_url(base_url, timeout=22, max_bytes=3_000_000)
        if st != 200:
            scanned[did] = {"title": info["title"], "status": st}
            continue
        tm = re.search(r"<title>([^<]+)</title>", ht)
        real_title = htmllib.unescape(tm.group(1)).strip() if tm else info["title"]
        if RESERVED_TITLE_RE.search(real_title):
            skipped_reserved.append({"did": did, "title": "[RESERVED-TITLE-SKIPPED]"})
            continue

        pages = [ht]
        # Follow pagination (?page=2,3,... or /2/, /3/...) for multi-page threads (especially C5 & C6 K2 Finds!)
        max_pg = 1
        for m in re.finditer(r'(?:\?page=|/discussions/' + re.escape(did) + r'/)(\d+)', ht):
            try:
                max_pg = max(max_pg, int(m.group(1)))
            except Exception:
                pass
        max_pg = min(max_pg, 25)
        for pg in range(2, max_pg + 1):
            u2 = f"{base_url}?page={pg}"
            st2, h2 = fetch_url(u2, timeout=20, max_bytes=3_000_000)
            if st2 != 200 or len(h2) < 2000 or h2 == ht:
                u2b = f"{base_url}{pg}/"
                st2, h2 = fetch_url(u2b, timeout=20, max_bytes=3_000_000)
                if st2 != 200 or len(h2) < 2000 or h2 == ht:
                    break
            pages.append(h2)
            time.sleep(0.12)

        combined = "\n".join(pages)
        thits = scan_text_for_targets(combined, targets, aliases_by_key, include_epochs=True)
        # Separate exact ID hits vs epoch-only window hits
        id_hit_keys = [k for k, v in thits.items() if any(x["kind"] == "id" for x in v)]
        if id_hit_keys:
            print(f"  *** PH TALK ID HIT in {did} ({real_title}, {len(pages)} pp): {id_hit_keys}", flush=True)
        elif thits:
            print(f"  PH Talk epoch-window note in {did} ({real_title}, {len(pages)} pp): {list(thits.keys())}", flush=True)

        scanned[did] = {
            "title": real_title,
            "pages_scanned": len(pages),
            "id_hit_targets": id_hit_keys,
            "hits": thits,
        }
        time.sleep(0.12)

    return {
        "total_board_threads": len(all_threads),
        "n_selected_opened": len(scanned),
        "n_skipped_reserved": len(skipped_reserved),
        "n_skipped_other_camp": len(skipped_other_camp),
        "skipped_reserved_dids": [x["did"] for x in skipped_reserved],
        "threads_scanned": scanned,
    }


def audit_zooniverse(targets, aliases_by_key):
    print("\n[Step 4.2] Auditing Zooniverse Talk API (/searches & /tags) across 6 projects...", flush=True)
    headers = {
        "Accept": "application/vnd.api+json; version=1",
        "Content-Type": "application/json",
    }
    projects = {
        "Exoplanet_Explorers": "3757",
        "Planet_Hunters_TESS": "7929",
        "Eclipsing_Binary_Patrol": "22939",
        "Planet_Patrol": "12894",
        "SuperWASP": "6767",
        "NGTS": "11435",
    }
    out = {}
    for t in targets:
        k = t["key"]
        out[k] = {}
        queries = [t["epic"], t["tic"], t["gaia"]] + aliases_by_key.get(k, [])[:3]
        for pname, pid in projects.items():
            hits = []
            errs = []
            for q in queries:
                u = f"https://talk.zooniverse.org/searches?section=project-{pid}&query={urllib.parse.quote(q)}&page_size=10"
                st, data = fetch_json(u, headers=headers, timeout=18)
                if st == 200 and isinstance(data, dict):
                    for s in data.get("searches", []):
                        title_raw = s.get("title") or ""
                        body_raw = s.get("body") or ""
                        if RESERVED_STRICT_RE.search(title_raw) or RESERVED_STRICT_RE.search(body_raw):
                            hits.append({
                                "query": q,
                                "type": s.get("type"),
                                "discussion_id": s.get("discussion_id"),
                                "note": "REDACTED (mentioned reserved campaign)",
                            })
                        else:
                            hits.append({
                                "query": q,
                                "type": s.get("type"),
                                "discussion_id": s.get("discussion_id"),
                                "title": scrub_reserved(title_raw),
                                "body": scrub_reserved(body_raw[:280]),
                            })
                else:
                    errs.append({"query": q, "status": st})
                time.sleep(0.10)
            # Also check exact EPIC/TIC tags on Exoplanet Explorers & PHT
            if pname in ("Exoplanet_Explorers", "Planet_Hunters_TESS", "Eclipsing_Binary_Patrol"):
                for tag in (t["epic"], f"epic-{t['epic']}", t["tic"], f"tic-{t['tic']}"):
                    ut = f"https://talk.zooniverse.org/tags?section=project-{pid}&name={urllib.parse.quote(tag)}"
                    st_t, dt = fetch_json(ut, headers=headers, timeout=15)
                    if st_t == 200 and isinstance(dt, dict) and dt.get("tags"):
                        hits.append({"query": f"tag:{tag}", "type": "tag", "tags": dt["tags"][:5]})
                    time.sleep(0.08)
            out[k][pname] = {"count": len(hits), "hits": hits[:10], "errors": errs[:5]}
            if hits:
                print(f"  *** ZOONIVERSE HIT [{k}] {pname}: {len(hits)} -> {hits[0]}", flush=True)
    return out


def audit_biblio_and_zenodo(targets, aliases_by_key):
    print("\n[Step 4.3] Auditing OpenAlex, Crossref, DataCite & Zenodo (NO arxiv.org; C16/17/18 scrubbed)...", flush=True)
    out = {"openalex": {}, "crossref": {}, "datacite": {}, "zenodo": {}}

    for t in targets:
        k = t["key"]
        epic, tic, gaia, tm = t["epic"], t["tic"], t["gaia"], t["twomass"].lstrip("J")
        als = aliases_by_key.get(k, [])

        # 1. OpenAlex
        oa_hits = []
        for qterm in [f"EPIC {epic}", f"TIC {tic}", gaia] + als[:2]:
            u = f"https://api.openalex.org/works?search={urllib.parse.quote(qterm)}&per-page=10&select=id,doi,title,publication_year,primary_location"
            st, d = fetch_json(u, timeout=20)
            if st == 200 and isinstance(d, dict):
                for w in d.get("results", []):
                    title = w.get("title") or ""
                    if RESERVED_STRICT_RE.search(title):
                        continue
                    oa_hits.append({
                        "query": qterm,
                        "year": w.get("publication_year"),
                        "doi": w.get("doi"),
                        "title": title,
                    })
            time.sleep(0.12)
        out["openalex"][k] = {"n_hits": len(oa_hits), "hits": oa_hits[:20]}
        if oa_hits:
            print(f"  OpenAlex [{k}]: {len(oa_hits)} -> {[x['title'][:65] for x in oa_hits[:3]]}", flush=True)

        # 2. Crossref
        cr_hits = []
        for qterm in [f'"{epic}"', f'"EPIC {epic}"'] + [f'"{a}"' for a in als[:2]]:
            u = f"https://api.crossref.org/works?query={urllib.parse.quote(qterm)}&rows=5&select=DOI,title,published-print,published-online,container-title"
            st, d = fetch_json(u, timeout=20)
            if st == 200 and isinstance(d, dict):
                for it in d.get("message", {}).get("items", []):
                    title = (it.get("title") or [""])[0]
                    if RESERVED_STRICT_RE.search(title):
                        continue
                    # Keep only if title or query strongly matches (Crossref fuzzy-matches)
                    cr_hits.append({
                        "query": qterm,
                        "doi": it.get("DOI"),
                        "title": title,
                        "journal": (it.get("container-title") or [""])[0],
                    })
            time.sleep(0.12)
        out["crossref"][k] = {"n_hits": len(cr_hits), "hits": cr_hits[:12]}

        # 3. DataCite
        dc_hits = []
        for qterm in [epic, tic, gaia]:
            u = f"https://api.datacite.org/dois?query={urllib.parse.quote(qterm)}&page[size]=5"
            st, d = fetch_json(u, timeout=20)
            if st == 200 and isinstance(d, dict):
                for it in d.get("data", []):
                    attr = it.get("attributes", {})
                    titles = attr.get("titles") or []
                    t0 = titles[0].get("title", "") if titles else ""
                    if RESERVED_STRICT_RE.search(t0):
                        continue
                    dc_hits.append({
                        "query": qterm,
                        "doi": attr.get("doi"),
                        "year": attr.get("publicationYear"),
                        "title": t0,
                    })
            time.sleep(0.12)
        out["datacite"][k] = {"n_hits": len(dc_hits), "hits": dc_hits[:12]}
        if dc_hits:
            print(f"  DataCite [{k}]: {len(dc_hits)} -> {[x['title'][:65] for x in dc_hits[:3]]}", flush=True)

        # 4. Zenodo API (strictly excluding C16/17/18 records & Santoni 25024946!)
        z_terms = [f'"{epic}"', f'"{tic}"', f'"{gaia}"', f'"{tm}"'] + [f'"{a}"' for a in als[:2]]
        zq = " OR ".join(z_terms)
        uz = f"https://zenodo.org/api/records?q={urllib.parse.quote(zq)}&sort=mostrecent&size=15"
        st, d = fetch_json(uz, timeout=22)
        if st == 200 and isinstance(d, dict):
            recs = []
            for h in d.get("hits", {}).get("hits", []):
                rid = str(h.get("id", ""))
                meta = h.get("metadata", {})
                title = meta.get("title", "")
                if rid in ("25024946", "25024945") or RESERVED_STRICT_RE.search(title):
                    continue
                recs.append({
                    "id": rid,
                    "doi": h.get("doi"),
                    "pub_date": meta.get("publication_date"),
                    "title": title,
                    "creators": [c.get("name", "") for c in meta.get("creators", [])[:3]],
                })
            out["zenodo"][k] = {"total_raw": d.get("hits", {}).get("total"), "n_clean": len(recs), "records": recs}
            if recs:
                print(f"  Zenodo [{k}]: {len(recs)} -> {[(r['id'], r['title'][:55]) for r in recs[:3]]}", flush=True)
        else:
            out["zenodo"][k] = {"status": st, "error": d}
        time.sleep(0.25)

    return out


def main():
    d1 = json.load(open("bibk7/data/01_ephem_simbad_static_aliases.json"))
    targets = d1["targets_resolved_coords"]
    aliases_by_key = {t["key"]: extract_distinctive_aliases(t) for t in targets}
    print("Distinctive SIMBAD aliases:", json.dumps(aliases_by_key, indent=2), flush=True)

    ph = audit_planethunters_c5_c6(targets, aliases_by_key)
    zoo = audit_zooniverse(targets, aliases_by_key)
    bib = audit_biblio_and_zenodo(targets, aliases_by_key)

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "Strictly C5/C6-only holdout-blind; zero C16/17/18; zero arxiv/MAST/ExoFOP/ESA-Gaia-TAP",
        "distinctive_aliases": aliases_by_key,
        "planethunters_c5_c6": ph,
        "zooniverse_talk": zoo,
        "bibliographic_indexes": bib,
    }
    out_path = "bibk7/data/04_planethunters_zooniverse_biblio.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
