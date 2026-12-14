#!/usr/bin/env python3
"""Check public static discovery indexes on Skydex, Exofinder, and H Company / The Astronomists
for any mention of EPIC 211510580, EPIC 210933299, EPIC 248432941 / GJ 393, or their TIC/2MASS/Gaia IDs.
Anonymous public GET only; never inspects or retains held-out TESS or C18 epochs.
"""
import json
import re
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

UA = {"User-Agent": "bibjoint-metadata-audit/1.0 (anonymous)"}

URLS = [
    ("skydex_home", "https://skydex.org/"),
    ("skydex_sitemap", "https://skydex.org/sitemap.xml"),
    ("skydex_api_discoveries", "https://skydex.org/api/discoveries"),
    ("skydex_api_objects", "https://skydex.org/api/objects"),
    ("exofinder_home", "https://exofinder.com/"),
    ("exofinder_sitemap", "https://exofinder.com/sitemap.xml"),
    ("exofinder_api", "https://exofinder.com/api/candidates"),
    ("hcompany_home", "https://www.hcompany.ai/"),
    ("paulbarbaste_home", "https://paulbarbaste.com/"),
]

NEEDLES = [
    "211510580", "210933299", "248432941",
    "6997053", "61145203", "277888583",
    "GJ 393", "GJ393", "Gl 393", "Gl393", "BD+01 2447", "HIP 51317",
    "651099797781625728", "63975088358948864", "3855208897392952192",
]


def probe(url: str) -> dict:
    req = urllib.request.Request(url, headers=UA)
    try:
        with urllib.request.urlopen(req, timeout=15) as resp:
            raw = resp.read(500_000)
            ct = resp.headers.get("Content-Type", "")
            text = raw.decode("utf-8", errors="replace")
            matches = [n for n in NEEDLES if n.lower() in text.lower()]
            # Extract links / API hints from HTML
            links = sorted(set(re.findall(r'(?:href|src)=["\']([^"\']+)["\']', text)))[:40]
            return {
                "status": resp.status,
                "final_url": resp.geturl(),
                "content_type": ct,
                "bytes_read": len(raw),
                "target_matches": matches,
                "sample_links": links,
                "head_snippet": re.sub(r"\s+", " ", text[:600]),
            }
    except Exception as e:
        return {"error": str(e)}


def main() -> None:
    out = {"queried_utc": datetime.now(timezone.utc).isoformat(), "probes": {}}
    for name, url in URLS:
        res = probe(url)
        out["probes"][name] = {"url": url, **res}
        status = res.get("status", res.get("error"))
        print(f"{name:24s} -> {status} matches={res.get('target_matches')} bytes={res.get('bytes_read')}")
    out_path = Path("bibjoint/receipts/ai_platforms_probe.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
