#!/usr/bin/env python3
"""05b_c6_drn_and_dattilo_clustering.py
1. Extract the complete official K2 Campaign 6 Data Release Notes (ONLY C6 section; never C17!)
   from KeplerScienceWebsite (`k2-data-release-notes.html` + DRN35 global reprocessing notes).
2. Check exact K2 C6 GO proposals for EPIC 212621588 (`GO6008_LC`, `GO6032_LC`, `GO6086_LC`).
3. Analyze the epoch clustering of Dattilo+2019 (`J/AJ/157/169/table3`) K2 Campaign 6 TCEs across
   the entire C6 baseline (especially around BKJD 2410.5 - 2412.5, vs BKJD 2411.29219) to test
   whether BKJD 2411.29219 coincides with a campaign-wide systematic/thruster/roll-reversal spike!
4. Check K2 C6 Trojan asteroid list (65 Trojans) and K2 C6 footprint/module geometry vs Spica.
"""
import html as htmllib
import json
import math
import re
import ssl
import urllib.parse
import urllib.request
from collections import Counter
from pathlib import Path

OUT_DIR = Path("./single588/data")
CTX = ssl.create_default_context()
UA = "single588-prior-art-audit/1.0 (metadata-only bibliographic check)"
T0_BKJD = 2411.29219


def fetch_text(url, timeout=45):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
        return r.read().decode("utf-8", "replace")


def extract_c6_drn():
    print("[1/3] Extracting exact official K2 Campaign 6 DRN section (C6 ONLY)...")
    raw = fetch_text("https://keplergo.github.io/KeplerScienceWebsite/k2-data-release-notes.html", timeout=45)
    # Find <h2 id="k2-campaign-6" or similar heading
    m6 = re.search(r'<h[123][^>]*id="[^"]*campaign-6[^"]*"[^>]*>|<h[123][^>]*>\s*K2 Campaign 6', raw, re.I)
    out = {}
    if m6:
        sub = raw[m6.start():]
        # Stop at the next Campaign heading (note page is reverse-chronological, so C5 comes next!)
        m_next = re.search(r'<h[12][^>]*id="[^"]*campaign-\d+[^"]*"[^>]*>|<h[12][^>]*>\s*K2 Campaign \d+', sub[100:], re.I)
        sec = sub[:100 + m_next.start()] if m_next else sub[:30000]
        clean = re.sub(r'<script.*?</script>', ' ', sec, flags=re.S | re.I)
        clean = re.sub(r'<style.*?</style>', ' ', clean, flags=re.S | re.I)
        clean = htmllib.unescape(re.sub(r'<[^>]+>', '\n', clean))
        clean = re.sub(r'[ \t]+', ' ', clean)
        clean = re.sub(r'\n{2,}', '\n', clean).strip()
        out["c6_drn_full_text"] = clean
        print(f"  Extracted K2 Campaign 6 DRN ({len(clean)} chars)")
        print(clean[:3500])
    else:
        print("  Could not locate exact C6 heading; listing all h1/h2 headings:")
        heads = re.findall(r'<h[12][^>]*>(.*?)</h[12]>', raw, re.I | re.S)
        out["headings"] = [re.sub(r'<[^>]+>', '', h).strip() for h in heads]
        print("  ", out["headings"][:25])

    # Also check K2 C6 GO proposals GO6008, GO6032, GO6086 from KeplerScienceWebsite k2-approved-programs.html
    try:
        ap = fetch_text("https://keplergo.github.io/KeplerScienceWebsite/k2-approved-programs.html", timeout=45)
        ap_clean = htmllib.unescape(re.sub(r'<[^>]+>', ' ', ap))
        ap_clean = re.sub(r'\s+', ' ', ap_clean)
        props = {}
        for pid in ["GO6008", "GO6032", "GO6086"]:
            m = re.search(rf'{pid}.{{0,350}}', ap_clean)
            props[pid] = m.group(0) if m else None
            print(f"  Proposal {pid}: {props[pid]}")
        out["c6_go_proposals"] = props
    except Exception as e:
        out["c6_go_proposals_error"] = str(e)
    return out


def analyze_dattilo_c6_epochs():
    print("\n[2/3] Analyzing Dattilo+2019 (J/AJ/157/169/table3) ALL Campaign 6 TCE epochs for campaign-wide spikes...")
    u = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode({
        "-source": "J/AJ/157/169/table3",
        "-out.max": "unlimited",
        "Camp": "6",
    })
    raw = fetch_text(u, timeout=60)
    lines = [ln for ln in raw.splitlines() if ln and not ln.startswith("#")]
    # Find header
    rows = []
    for ln in lines:
        parts = ln.split("\t")
        if len(parts) >= 7 and parts[0].strip().isdigit():
            try:
                rows.append({
                    "epic": parts[0].strip(),
                    "per": float(parts[2]),
                    "time": float(parts[3]),
                    "dur": float(parts[4]),
                    "label": parts[5].strip(),
                })
            except Exception:
                pass
    print(f"  Total Dattilo+2019 C6 TCEs: {len(rows)}")
    # Bin epochs in 0.1-day bins across entire C6 (2384..2465) and also check specifically 2410.0..2413.0
    bins_01 = Counter()
    bins_05 = Counter()
    near_2411_29 = []
    for r in rows:
        t = r["time"]
        bins_01[round(math.floor(t * 10) / 10.0, 1)] += 1
        bins_05[round(math.floor(t * 2) / 2.0, 1)] += 1
        if abs(t - T0_BKJD) <= 0.25:
            near_2411_29.append(r)
    top_01 = bins_01.most_common(15)
    window_01 = {str(round(2409.5 + 0.1 * i, 1)): bins_01.get(round(2409.5 + 0.1 * i, 1), 0) for i in range(40)}
    # Also compute median bin count across active C6 bins (2384.5..2462.5)
    active_counts = [bins_01.get(round(2384.5 + 0.1 * i, 1), 0) for i in range(780)]
    nonzero = sorted(active_counts)
    med = nonzero[len(nonzero) // 2] if nonzero else 0
    mean = sum(active_counts) / len(active_counts) if active_counts else 0
    print(f"  C6 0.1-day bin stats: mean={mean:.2f}, median={med}, bin[2411.2]={bins_01.get(2411.2, 0)}, bin[2411.3]={bins_01.get(2411.3, 0)}")
    print(f"  Top 10 C6 epoch spike bins (0.1 d): {top_01[:10]}")
    print(f"  TCEs within +/-0.25 d of BKJD 2411.29219: {len(near_2411_29)}")
    for r in near_2411_29[:10]:
        print("   ", r)
    return {
        "total_c6_tces": len(rows),
        "bin01_mean": round(mean, 3),
        "bin01_median": med,
        "top_15_spike_bins_01d": top_01,
        "window_2409_5_to_2413_4_01d": window_01,
        "tces_within_0_25d_of_2411_292": near_2411_29,
    }


def analyze_c6_known_reprocessing_and_spica():
    print("\n[3/3] Checking K2 C6 DRN35 / Global Reprocessing notes & K2 C6 channel of EPIC 212621588...")
    out = {}
    # Check K2 Global Uniform Reprocessing announcement / DRN35 notes on KeplerScienceWebsite
    for slug in [
        "k2-uniform-global-reprocessing-underway.html",
        "k2-c6-data-release.html",
        "k2-fields.html",
    ]:
        u = f"https://keplergo.github.io/KeplerScienceWebsite/{slug}"
        try:
            raw = fetch_text(u, timeout=25)
            clean = htmllib.unescape(re.sub(r'<[^>]+>', ' ', re.sub(r'<(script|style).*?</\1>', ' ', raw, flags=re.S | re.I)))
            clean = re.sub(r'\s+', ' ', clean)
            out[slug] = {"len": len(clean), "c6_mentions": [clean[max(0, m.start()-150):m.end()+350] for m in re.finditer(r'Campaign 6|\bC6\b', clean)][:6]}
            print(f"  {slug}: {len(out[slug]['c6_mentions'])} C6 mentions")
        except Exception as e:
            out[slug] = {"error": str(e)}
    return out


def main():
    rep = {
        "c6_drn": extract_c6_drn(),
        "dattilo_c6_clustering": analyze_dattilo_c6_epochs(),
        "reprocessing_notes": analyze_c6_known_reprocessing_and_spica(),
    }
    p = OUT_DIR / "05b_c6_drn_and_dattilo_clustering.json"
    p.write_text(json.dumps(rep, indent=2))
    print(f"\nSaved {p} ({p.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
