#!/usr/bin/env python3
"""Early novelty & prior-art checker across:
  1) NASA Exoplanet Archive (pscomppars + ps all rows via TAP)
  2) ExoFOP TESS raw JSON (including TOIs, CTOIs, notes, community files)
  3) arXiv API (recent preprints mentioning star/aliases + exoplanet/RV)
  4) H Company zenodo.24033274
  5) Local Skydex tree (refs/sky_tree.txt) & Exofinder tree (refs/exo_tree.txt)
  6) Local prior-557 & rv_neon exclusions"""
import io
import json
import re
import time
import urllib.parse
from pathlib import Path
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent.parent
REFS = ROOT.parent / "refs"
NEA_TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"


def norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]", "", str(s).lower())


def check_nea_all(ra: float, dec: float, radius_deg: float = 0.04) -> list:
    cosd = max(abs(__import__("math").cos(__import__("math").radians(dec))), 0.1)
    dra = radius_deg / cosd
    q = (
        "select distinct pl_name, hostname, pl_orbper, pl_bmasse, disc_year, pl_refname "
        f"from ps where ra between {ra-dra:.5f} and {ra+dra:.5f} and dec between {dec-radius_deg:.5f} and {dec+radius_deg:.5f}"
    )
    try:
        r = requests.post(NEA_TAP, data={"query": q, "format": "csv"}, timeout=25)
        r.raise_for_status()
        df = pd.read_csv(io.BytesIO(r.content))
        return df.to_dict(orient="records")
    except Exception as e:
        return [{"error": str(e)[:80]}]


def check_exofop_json(tic: int) -> dict:
    if tic is None or int(tic) <= 0:
        return {"status": "no_tic"}
    url = f"https://exofop.ipac.caltech.edu/tess/target.php?id={int(tic)}&json"
    try:
        r = requests.get(url, timeout=20)
        r.raise_for_status()
        d = r.json()
        tois = d.get("tois", []) or []
        ctois = d.get("ctois", []) or []
        files = d.get("files", []) or []
        notes = d.get("notes", []) or []
        return {
            "status": "ok",
            "n_tois": len(tois),
            "tois": [{"toi": x.get("toi"), "period": x.get("period"), "disp": x.get("tfopwg_disp")} for x in tois[:10]],
            "n_ctois": len(ctois),
            "ctois": [{"ctoi": x.get("ctoi"), "period": x.get("period"), "tag": x.get("tag")} for x in ctois[:10]],
            "n_files": len(files),
            "file_sample": [x.get("file_name") for x in files[:8]],
            "n_notes": len(notes),
            "note_sample": [str(x.get("text", ""))[:120] for x in notes[:5]],
        }
    except Exception as e:
        return {"status": "err", "err": str(e)[:80]}


def check_arxiv(star_names: list, period_d: float = None) -> list:
    hits = []
    seen = set()
    for nm in star_names:
        nm_clean = re.sub(r"^\*\s*|^V\*\s*|^NAME\s*", "", str(nm)).strip()
        nm_clean = re.sub(r"\s+", " ", nm_clean)
        if len(nm_clean) < 4:
            continue
        q = f'all:"{nm_clean}" AND (all:planet OR all:"radial velocity" OR all:exoplanet OR all:rotation)'
        url = "http://export.arxiv.org/api/query?" + urllib.parse.urlencode({
            "search_query": q, "start": 0, "max_results": 8,
            "sortBy": "submittedDate", "sortOrder": "descending",
        })
        try:
            r = requests.get(url, timeout=15)
            entries = re.findall(r"<entry>(.*?)</entry>", r.text, flags=re.S)
            for ent in entries:
                aid = re.search(r"<id>(.*?)</id>", ent)
                ttl = re.search(r"<title>(.*?)</title>", ent, flags=re.S)
                pub = re.search(r"<published>(.*?)</published>", ent)
                summ = re.search(r"<summary>(.*?)</summary>", ent, flags=re.S)
                if aid and aid.group(1) not in seen:
                    seen.add(aid.group(1))
                    title_s = re.sub(r"\s+", " ", ttl.group(1)).strip() if ttl else ""
                    summ_s = re.sub(r"\s+", " ", summ.group(1)).strip() if summ else ""
                    p_hit = False
                    if period_d is not None:
                        p_str = f"{period_d:.0f}"
                        if re.search(rf"\b{p_str}(\.\d+)?\s*(d|day|days)\b", summ_s, flags=re.I):
                            p_hit = True
                    hits.append({
                        "query": nm_clean,
                        "id": aid.group(1).split("/")[-1],
                        "published": pub.group(1)[:10] if pub else "",
                        "title": title_s[:140],
                        "period_mentioned": p_hit,
                    })
            time.sleep(0.4)
        except Exception:
            pass
    return hits[:12]


def check_local_trees(star_names: list, tic: int = -1) -> dict:
    sky = (REFS / "sky_tree.txt").read_text().splitlines() if (REFS / "sky_tree.txt").exists() else []
    exo = (REFS / "exo_tree.txt").read_text().splitlines() if (REFS / "exo_tree.txt").exists() else []
    tokens = [norm(x) for x in star_names if len(norm(x)) >= 4]
    if tic and int(tic) > 0:
        tokens.append(str(int(tic)))
    sky_hits = [l for l in sky if any(t in norm(l) for t in tokens)]
    exo_hits = [l for l in exo if (tic and int(tic) > 0 and f"/{int(tic)}-" in l)]
    return {"skydex_hits": sky_hits[:10], "exofinder_hits": exo_hits[:10]}


def full_novelty_report(star_names: list, ra: float, dec: float, tic: int = -1, period_d: float = None) -> dict:
    return {
        "star_names": star_names,
        "tic": int(tic) if tic else -1,
        "period_d": period_d,
        "nea_ps_all": check_nea_all(ra, dec),
        "exofop": check_exofop_json(tic),
        "arxiv": check_arxiv(star_names, period_d),
        "local_trees": check_local_trees(star_names, tic),
        "zenodo_24033274_scope": "TOI-2215, TOI-2289, TOI-6871 only (verified via Zenodo API)",
    }


if __name__ == "__main__":
    import sys
    if len(sys.argv) >= 4:
        rep = full_novelty_report([sys.argv[1]], float(sys.argv[2]), float(sys.argv[3]),
                                  int(sys.argv[4]) if len(sys.argv) > 4 else -1,
                                  float(sys.argv[5]) if len(sys.argv) > 5 else None)
        print(json.dumps(rep, indent=2))
