#!/usr/bin/env python3
"""02c_k2_go_proposals_detail.py
Fetch official NASA K2 Guest Observer proposal titles, PIs, abstracts, and
target-list metadata (if publicly archived as CSV/HTML) for the 11 K2 GO proposals
that targeted EPIC 211904757 in Campaigns 5, 16, and 18.
STRICT POLICY: Public proposal metadata & target lists ONLY.
"""
import json
import re
import subprocess
from pathlib import Path

OUT_DIR = Path("./bib211/data")
PROPS = [
    ("5", ["GO5006", "GO5007", "GO5011", "GO5020", "GO5097"]),
    ("16", ["GO16005", "GO16015", "GO16052"]),
    ("18", ["GO18027", "GO18063", "GO18068"]),
]

def curl_get(url, timeout=25):
    cp = subprocess.run(["curl", "-fsSL", "--max-time", str(timeout), "-A", "k2-biblio-audit/1.0", url], capture_output=True, text=True)
    if cp.returncode != 0:
        return None
    return cp.stdout

def main():
    out = {"proposals": {}, "go_target_list_mentions": {}}
    # Official NASA Kepler/K2 GitHub Pages mirror (heasarc / keplergo)
    # https://heasarc.gsfc.nasa.gov/docs/kepler/k2/approved-programs.html or https://keplergo.github.io/KeplerScienceWebsite/k2-approved-programs.html
    html = None
    for u in [
        "https://keplergo.github.io/KeplerScienceWebsite/k2-approved-programs.html",
        "https://heasarc.gsfc.nasa.gov/docs/kepler/k2/approved-programs.html",
    ]:
        html = curl_get(u, timeout=30)
        if html and "GO16015" in html:
            out["source_url"] = u
            break

    if html:
        for camp, pids in PROPS:
            for pid in pids:
                m = re.search(rf'<tr[^>]*>(?:(?!</tr>).)*?{pid}.*?</tr>', html, flags=re.S|re.I)
                if m:
                    row_html = m.group(0)
                    links = re.findall(r'href="([^"]+)"', row_html)
                    clean = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', row_html)).strip()
                    out["proposals"][pid] = {"campaign": camp, "row_text": clean[:600], "links": links}
                    print(f"  {pid} (C{camp}): {clean[:180]}")
                    # Fetch abstract / summary text if linked (txt/html/md, NOT pdf or binary)
                    for lk in links:
                        if lk.endswith((".txt", ".csv", ".html")) and ("summary" in lk.lower() or "target" in lk.lower() or pid.lower() in lk.lower()):
                            full_u = lk if lk.startswith("http") else ("https://keplergo.github.io/KeplerScienceWebsite/" + lk.lstrip("/"))
                            body = curl_get(full_u, timeout=20)
                            if body:
                                if "211904757" in body:
                                    idx = body.find("211904757")
                                    out["go_target_list_mentions"][f"{pid}:{lk}"] = body[max(0, idx-120):idx+250].replace("\n", " ")
                                    print(f"    -> Target list mention in {lk}: {out['go_target_list_mentions'][f'{pid}:{lk}']}")
                                elif "summary" in lk.lower() or len(body) < 8000:
                                    out["proposals"][pid]["summary_text"] = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', body)).strip()[:1200]
                else:
                    out["proposals"][pid] = {"campaign": camp, "row_text": None}

    (OUT_DIR / "02c_k2_go_proposals_detail.json").write_text(json.dumps(out, indent=2))
    print("Saved 02c_k2_go_proposals_detail.json")

if __name__ == "__main__":
    main()
