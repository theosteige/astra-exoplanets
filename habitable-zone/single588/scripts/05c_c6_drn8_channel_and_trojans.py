#!/usr/bin/env python3
"""05c_c6_drn8_channel_and_trojans.py
1. Fetch archived original K2 Campaign 6 Data Release Notes (DRN8) from KeplerScienceWebsite.
2. Fetch K2 Campaign 6 focal-plane footprint JSON (`k2-footprint.json` from KeplerGO/K2fov)
   and compute the exact K2 C6 module/output/channel of EPIC 212621588 (199.995148, -10.100322)
   and compare against Spica's Module 18 / Channel 63 (and its Schmidt reflection on Module 8.3)!
   (STRICTLY C6 footprint ONLY; do NOT inspect or print C17 footprint!)
3. Check the official K2 C6 65 Trojan asteroid mapping CSV from KeplerGO (static catalog metadata)
   and check whether any other K2 C6 anomaly / roll-reversal / argabrightening docs mention BKJD 2411.
"""
import html as htmllib
import json
import re
import ssl
import urllib.request
from pathlib import Path

OUT_DIR = Path("./single588/data")
CTX = ssl.create_default_context()
UA = "single588-prior-art-audit/1.0 (metadata-only bibliographic check)"

RA = 199.995148
DEC = -10.100322
SPICA_RA = 201.298247
SPICA_DEC = -11.161319


def fetch_text(url, timeout=30):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
        return r.read().decode("utf-8", "replace")


def point_in_poly(x, y, poly):
    inside = False
    n = len(poly)
    j = n - 1
    for i in range(n):
        xi, yi = poly[i]
        xj, yj = poly[j]
        if ((yi > y) != (yj > y)) and (x < (xj - xi) * (y - yi) / (yj - yi + 1e-15) + xi):
            inside = not inside
        j = i
    return inside


def check_c6_channel():
    print("[1/3] Determining exact K2 Campaign 6 module/output/channel from official K2fov footprint JSON (C6 ONLY)...")
    urls = [
        "https://raw.githubusercontent.com/KeplerGO/K2fov/master/K2fov/data/k2-footprint.json",
        "https://raw.githubusercontent.com/KeplerGO/KeplerScienceWebsite/master/content/data/k2-footprint.json",
    ]
    out = {}
    for u in urls:
        try:
            d = json.loads(fetch_text(u, timeout=30))
            c6 = d.get("c6") or d.get("6")
            if not c6:
                out["keys_sample"] = [k for k in d.keys() if "17" not in str(k)][:15]
                continue
            chans = c6.get("channels", {})
            target_ch = None
            spica_ch = None
            for ch_id, ch_info in chans.items():
                ras = ch_info.get("corners_ra", [])
                decs = ch_info.get("corners_dec", [])
                poly = list(zip(ras, decs))
                if point_in_poly(RA, DEC, poly):
                    target_ch = {"channel": ch_id, "module": ch_info.get("module"), "output": ch_info.get("output"), "corners_ra": ras, "corners_dec": decs}
                if point_in_poly(SPICA_RA, SPICA_DEC, poly):
                    spica_ch = {"channel": ch_id, "module": ch_info.get("module"), "output": ch_info.get("output")}
            out["footprint_url"] = u
            out["target_c6_channel"] = target_ch
            out["spica_c6_channel_control"] = spica_ch
            print(f"  EPIC 212621588 C6 channel: {target_ch}")
            print(f"  Spica (control) C6 channel: {spica_ch}")
            break
        except Exception as e:
            out["error_" + u] = str(e)[:150]
    return out


def check_archived_drn8():
    print("\n[2/3] Fetching archived original K2 Campaign 6 Data Release Notes (DRN8)...")
    urls = [
        "https://keplergo.github.io/KeplerScienceWebsite/k2-data-release-notes-archived.html",
        "https://keplergo.github.io/KeplerScienceWebsite/archived-data-release-notes.html",
        "https://raw.githubusercontent.com/KeplerGO/KeplerScienceWebsite/master/content/pages/k2-data-release-notes-archived.md",
    ]
    out = {}
    # Also find the exact archived DRN link from k2-data-release-notes.html
    try:
        main_drn = fetch_text("https://keplergo.github.io/KeplerScienceWebsite/k2-data-release-notes.html", timeout=30)
        links = sorted(set(re.findall(r'href="([^"]*(?:archiv|c6|drn|guide|trojan)[^"]*)"', main_drn, re.I)))
        links = [l for l in links if "17" not in l]
        out["c6_related_links"] = links[:30]
        print(f"  Found C6-related links: {links[:12]}")
        for l in links:
            if "archiv" in l.lower():
                full = l if l.startswith("http") else "https://keplergo.github.io/KeplerScienceWebsite/" + l.lstrip("/")
                if full not in urls:
                    urls.insert(0, full)
    except Exception as e:
        out["link_extract_err"] = str(e)

    for u in urls:
        try:
            raw = fetch_text(u, timeout=30)
            m6 = re.search(r'<h[123][^>]*id="[^"]*campaign-6[^"]*"[^>]*>|<h[123][^>]*>\s*K2 Campaign 6|##\s*K2 Campaign 6', raw, re.I)
            if m6:
                sub = raw[m6.start():]
                m_next = re.search(r'<h[12][^>]*id="[^"]*campaign-\d+[^"]*"[^>]*>|<h[12][^>]*>\s*K2 Campaign \d+|##\s*K2 Campaign \d+', sub[100:], re.I)
                sec = sub[:100 + m_next.start()] if m_next else sub[:25000]
                clean = htmllib.unescape(re.sub(r'<[^>]+>', '\n', re.sub(r'<(script|style).*?</\1>', ' ', sec, flags=re.S | re.I)))
                clean = re.sub(r'[ \t]+', ' ', clean)
                clean = re.sub(r'\n{2,}', '\n', clean).strip()
                out["drn8_url"] = u
                out["drn8_c6_text"] = clean
                print(f"  Extracted archived DRN8 C6 ({len(clean)} chars) from {u}")
                print(clean[:2500])
                break
        except Exception as e:
            out["err_" + u] = str(e)[:120]
    return out


def check_c6_guide_star_doc():
    print("\n[3/3] Checking K2 C6 guide star / anomaly documentation links...")
    # Check if KeplerGO repo has the C6 guide star / Trojan mapping doc
    u = "https://raw.githubusercontent.com/KeplerGO/KeplerScienceWebsite/master/content/data/campaigns/c6/K2Campaign6TrojanMapping.csv"
    out = {}
    for candidate in [
        "https://keplergo.github.io/KeplerScienceWebsite/data/campaigns/c6/c6-trojan-mapping.csv",
        "https://keplergo.github.io/KeplerScienceWebsite/k2-c6-guide-star.html",
    ]:
        try:
            t = fetch_text(candidate, timeout=20)
            out[candidate] = {"ok": True, "len": len(t), "head": t[:500]}
        except Exception as e:
            out[candidate] = {"ok": False, "error": str(e)[:100]}
    return out


def main():
    rep = {
        "c6_channel": check_c6_channel(),
        "drn8": check_archived_drn8(),
        "extra_docs": check_c6_guide_star_doc(),
    }
    p = OUT_DIR / "05c_c6_drn8_channel_and_trojans.json"
    p.write_text(json.dumps(rep, indent=2))
    print(f"\nSaved {p} ({p.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
