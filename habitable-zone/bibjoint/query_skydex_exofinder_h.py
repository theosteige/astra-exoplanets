#!/usr/bin/env python3
"""Check public static discovery indexes on Skydex, Exofinder, H Company, and Paul Barbaste's blog
for any mention of EPIC 211510580, EPIC 210933299, EPIC 248432941 / GJ 393, or their TIC/Gaia/2MASS IDs.
Strictly anonymous public GET; protects all held-out dates/epochs (never outputs TESS/C18 epochs).
"""
import json
import re
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

UA = {"User-Agent": "bibjoint-metadata-audit/1.0 (anonymous)"}

NEEDLES = {
    "EPIC_211510580": ["211510580", "6997053", "651099797781625728", "08254434", "517-047087"],
    "EPIC_210933299": ["210933299", "61145203", "63975088358948864", "03465708", "560-007769"],
    "GJ_393": ["248432941", "277888583", "3855208897392952192", "gj 393", "gj393", "gj-393", "gl 393", "gl393", "gl-393", "bd+01 2447", "hip 51317", "hip51317", "10285555", "karmn j10289"],
}


def fetch_text(url: str, max_bytes: int = 2_000_000) -> tuple[int, str]:
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=20) as resp:
        return resp.status, resp.read(max_bytes).decode("utf-8", errors="replace")


def scan_text(text: str) -> dict[str, list[str]]:
    low = text.lower()
    found = {}
    for target, keys in NEEDLES.items():
        hits = []
        for k in keys:
            if k in low:
                # Word boundary check for purely numeric short IDs
                if k.isdigit():
                    if re.search(rf"(?<!\d){re.escape(k)}(?!\d)", low):
                        hits.append(k)
                else:
                    hits.append(k)
        if hits:
            found[target] = hits
    return found


def main() -> None:
    out = {"queried_utc": datetime.now(timezone.utc).isoformat(), "sources": {}}

    # 1. Skydex sitemap.xml (lists all indexed discovery slugs)
    try:
        st, xml_txt = fetch_text("https://skydex.org/sitemap.xml")
        locs = re.findall(r"<loc>([^<]+)</loc>", xml_txt)
        matches = scan_text(xml_txt)
        epic_urls = [u for u in locs if "epic" in u.lower() or "k2" in u.lower()]
        tic_urls = [u for u in locs if any(n in u for n in ("6997053", "61145203", "277888583", "211510580", "210933299", "248432941", "393"))]
        out["sources"]["skydex_sitemap"] = {
            "url": "https://skydex.org/sitemap.xml",
            "status": st,
            "total_urls": len(locs),
            "epic_or_k2_urls_count": len(epic_urls),
            "epic_or_k2_urls_sample": epic_urls[:25],
            "target_candidate_urls": tic_urls,
            "needle_matches": matches,
        }
        print(f"skydex_sitemap: {len(locs)} URLs, epic/k2={len(epic_urls)}, target_urls={tic_urls}, matches={matches}")
    except Exception as e:
        out["sources"]["skydex_sitemap"] = {"error": str(e)}
        print("skydex_sitemap ERROR:", e)

    # 2. Exofinder feed.xml
    try:
        st, feed_txt = fetch_text("https://exofinder.com/feed.xml")
        matches = scan_text(feed_txt)
        titles = re.findall(r"<title>([^<]+)</title>", feed_txt)
        out["sources"]["exofinder_feed"] = {
            "url": "https://exofinder.com/feed.xml",
            "status": st,
            "bytes": len(feed_txt),
            "entry_count": max(0, len(titles) - 1),
            "sample_titles": titles[:15],
            "needle_matches": matches,
        }
        print(f"exofinder_feed: status={st}, entries={max(0, len(titles)-1)}, matches={matches}")
    except Exception as e:
        out["sources"]["exofinder_feed"] = {"error": str(e)}
        print("exofinder_feed ERROR:", e)

    # 3. H Company blog & Paul Barbaste blog / llms.txt
    pages = [
        ("hcompany_thousand_eyes", "https://www.hcompany.ai/blog/a-thousand-pairs-of-eyes"),
        ("paulbarbaste_planet_by_hand", "https://paulbarbaste.com/blog/a-planet-and-a-galaxy-by-hand/"),
        ("paulbarbaste_llms_txt", "https://paulbarbaste.com/llms.txt"),
        ("paulbarbaste_blog_index", "https://paulbarbaste.com/blog/"),
    ]
    for name, url in pages:
        try:
            st, txt = fetch_text(url)
            matches = scan_text(txt)
            # Also check for zenodo or github links on these pages
            zenodo_links = sorted(set(re.findall(r"https?://(?:www\.)?zenodo\.org/[^\s\"'<>]+", txt)))
            skydex_links = sorted(set(re.findall(r"https?://(?:www\.)?skydex\.org/[^\s\"'<>]+", txt)))
            github_links = sorted(set(re.findall(r"https?://(?:www\.)?github\.com/[^\s\"'<>]+", txt)))
            out["sources"][name] = {
                "url": url,
                "status": st,
                "bytes": len(txt),
                "needle_matches": matches,
                "zenodo_links": zenodo_links[:20],
                "skydex_links": skydex_links[:20],
                "github_links": github_links[:20],
            }
            print(f"{name}: status={st}, matches={matches}, zenodo={len(zenodo_links)}, skydex={len(skydex_links)}, github={len(github_links)}")
        except Exception as e:
            out["sources"][name] = {"url": url, "error": str(e)}
            print(f"{name}: ERROR {e}")

    out_path = Path("bibjoint/receipts/ai_platforms_audit.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
