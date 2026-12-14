#!/usr/bin/env python3
"""Deep audit of:
1. Exact EPIC 210933299 and EPIC 211510580 comments in Zooniverse Exoplanet Explorers.
2. Skydex K2/M-dwarf/transit pages (e.g. k2-m-dwarf-transit-candidates-5) and full sitemap scan.
3. Full streaming scan of exofinder.com/feed.xml (in memory only, no disk bloat, strips any TESS dates).
4. H Company blog & paulbarbaste.com/llms.txt for external discovery catalog links.
5. Zenodo metadata for occulta (24440416) and TFAW K2 (4728131), plus retry timed-out queries.
Strictly protects all held-out dates/epochs (never outputs TESS or C18 epochs).
"""
import json
import re
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

UA = {"User-Agent": "bibjoint-metadata-audit/1.0 (anonymous)"}

NEEDLES = {
    "EPIC_211510580": ["211510580", "6997053", "651099797781625728", "08254434", "517-047087"],
    "EPIC_210933299": ["210933299", "61145203", "63975088358948864", "03465708", "560-007769"],
    "GJ_393": ["248432941", "277888583", "3855208897392952192", "gj 393", "gj393", "gj-393", "gl 393", "gl393", "gl-393", "bd+01 2447", "hip 51317", "hip51317", "10285555", "karmn j10289"],
}


def scan_text(text: str) -> dict[str, list[str]]:
    low = text.lower()
    found = {}
    for target, keys in NEEDLES.items():
        hits = []
        for k in keys:
            if k in low:
                if k.isdigit():
                    if re.search(rf"(?<!\d){re.escape(k)}(?!\d)", low):
                        hits.append(k)
                else:
                    hits.append(k)
        if hits:
            found[target] = hits
    return found


def fetch_text(url: str, max_bytes: int = 2_000_000) -> str:
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=25) as resp:
        return resp.read(max_bytes).decode("utf-8", errors="replace")


def main() -> None:
    out = {"queried_utc": datetime.now(timezone.utc).isoformat()}

    # 1. Exact Zooniverse 210933299 / 211510580 comments
    z = json.load(open("bibjoint/receipts/zooniverse_k2_details.json"))
    print("=== ZOONIVERSE EXACT TARGET COMMENTS ===")
    for c in z["discussions"]["320198_matched"]:
        if any(x in c["body"] for x in ("210933299", "211510580", "248432941")):
            print(f"disc=320198 id={c['id']} [{c['created_at']}] @{c['user_login']}:")
            print(c["body"])
            print("-" * 60)

    # 2. Check Skydex k2-m-dwarf-transit-candidates-5 and other K2/exoplanet slugs
    sitemap = fetch_text("https://skydex.org/sitemap.xml", max_bytes=3_000_000)
    locs = re.findall(r"<loc>([^<]+)</loc>", sitemap)
    interesting_skydex = [
        u for u in locs
        if any(k in u.lower() for k in ("k2", "epic", "transit", "planet", "exoplanet", "m-dwarf", "mdwarf", "gj-", "gl-", "monotransit", "duotransit", "single-transit"))
    ]
    print(f"=== SKYDEX INTERESTING SLUGS ({len(interesting_skydex)} / {len(locs)}) ===")
    for u in interesting_skydex[:40]:
        print(" ", u)
    out["skydex_interesting_slugs"] = interesting_skydex

    # Fetch k2-m-dwarf-transit-candidates-5 specifically (and any K2/EPIC pages, NEVER TESS-only pages)
    skydex_k2_pages = {}
    for u in interesting_skydex:
        ul = u.lower()
        if ("k2" in ul or "epic" in ul) and "tess" not in ul:
            try:
                html = fetch_text(u, max_bytes=1_000_000)
                matches = scan_text(html)
                # Extract title and EPIC numbers mentioned
                title_m = re.search(r"<title>([^<]+)</title>", html)
                epics = sorted(set(re.findall(r"EPIC\s*\d{9}", html, re.I)))
                skydex_k2_pages[u] = {
                    "title": title_m.group(1) if title_m else "",
                    "epics_mentioned": epics[:30],
                    "target_matches": matches,
                }
                print(f"  FETCHED {u}: title={skydex_k2_pages[u]['title']!r} epics={epics[:15]} target_matches={matches}")
            except Exception as e:
                skydex_k2_pages[u] = {"error": str(e)}
    out["skydex_k2_pages"] = skydex_k2_pages

    # 3. Full streaming scan of exofinder.com/feed.xml (never saves XML, never exposes TESS epochs)
    print("=== EXOFINDER FULL FEED STREAM SCAN ===")
    req = urllib.request.Request("https://exofinder.com/feed.xml", headers=UA)
    total_bytes = 0
    item_count = 0
    matched_titles = []
    buf = ""
    with urllib.request.urlopen(req, timeout=40) as resp:
        while True:
            chunk = resp.read(131072)
            if not chunk:
                break
            total_bytes += len(chunk)
            buf += chunk.decode("utf-8", errors="replace")
            # Process complete <entry> or <item> blocks
            while True:
                m = re.search(r"<(entry|item)\b[^>]*>.*?</\1>", buf, re.S)
                if not m:
                    break
                block = m.group(0)
                buf = buf[m.end():]
                item_count += 1
                hits = scan_text(block)
                if hits:
                    tm = re.search(r"<title[^>]*>([^<]+)</title>", block)
                    lm = re.search(r"<link[^>]*href=[\"']([^\"']+)[\"']", block) or re.search(r"<link>([^<]+)</link>", block)
                    # Report ONLY title/link/hits (no dates/epochs)
                    matched_titles.append({
                        "title": tm.group(1) if tm else "",
                        "link": lm.group(1) if lm else "",
                        "hits": hits,
                    })
    out["exofinder_full_feed"] = {
        "total_bytes": total_bytes,
        "item_count": item_count,
        "matched_entries": matched_titles,
    }
    print(f"  exofinder.com/feed.xml: {total_bytes} bytes, {item_count} entries, matches={matched_titles}")

    # 4. Inspect paulbarbaste.com/llms.txt and H Company blog for external dataset links
    llms = fetch_text("https://paulbarbaste.com/llms.txt", max_bytes=200_000)
    hblog = fetch_text("https://www.hcompany.ai/blog/a-thousand-pairs-of-eyes", max_bytes=500_000)
    h_urls = sorted(set(re.findall(r"https?://[^\s\"'<>\\)]+", hblog)))
    h_ext = [u for u in h_urls if any(k in u.lower() for k in ("zenodo", "github", "skydex", "exofinder", "huggingface", "planet", "astro", "paper", "pdf", "catalog", "table", "data"))]
    out["hcompany_ext_links"] = h_ext[:40]
    out["paulbarbaste_llms_excerpt"] = llms[:2000]
    print("=== H COMPANY EXT LINKS ===", h_ext[:20])
    print("=== PAULBARBASTE LLMS.TXT EXCERPT ===")
    print(llms[:1500])

    # 5. Zenodo metadata for occulta (24440416) and TFAW K2 (4728131) and Astronomists/H Company search
    zenodo_meta = {}
    for zid in (24440416, 4728131, 1164791, 810162):
        rec = json.loads(fetch_text(f"https://zenodo.org/api/records/{zid}"))
        md = rec.get("metadata", {})
        zenodo_meta[str(zid)] = {
            "doi": rec.get("doi"),
            "title": md.get("title"),
            "publication_date": md.get("publication_date"),
            "creators": [c.get("name") for c in md.get("creators", [])],
            "description_excerpt": re.sub(r"<[^>]+>", " ", md.get("description") or "")[:600],
            "files": [{"key": f.get("key"), "size": f.get("size")} for f in rec.get("files", [])],
        }
        print(f"=== ZENODO {zid} ===")
        print(" ", zenodo_meta[str(zid)]["title"], "|", zenodo_meta[str(zid)]["publication_date"])
        print("  files:", zenodo_meta[str(zid)]["files"])
    out["zenodo_catalog_records"] = zenodo_meta

    out_path = Path("bibjoint/receipts/deep_sources_audit.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
