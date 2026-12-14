import json
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

USER_AGENT = "bib560-metadata-audit/1.0 (mailto:research-metadata-check@example.org)"
PROV_PATH = "./bib560/provenance_crossref_dois.json"
OUT_PATH = "./bib560/raw/crossref_dois.json"

DOIS = [
    ("2026AJ....172..121T", "10.3847/1538-3881/ae8850"),
    ("2024MNRAS.527.3183M", "10.1093/mnras/stad3196"),
    ("2024AJ....167...20Z", "10.3847/1538-3881/acfa6c"),
    ("2024ApJ...975..109W", "10.3847/1538-4357/ad7959"),
    ("2023MNRAS.520.5283G", "10.1093/mnras/stad343"),
    ("2023ApJ...954L..50E", "10.3847/2041-8213/acf472"),
    ("2021MNRAS.505.1293S", "10.1093/mnras/stab1359"),
    ("2021AJ....162...98B", "10.3847/1538-3881/ac05be"),
    ("2019AJ....157..171K", "10.3847/1538-3881/ab0d91"),
    ("2019RAA....19...41G", "10.1088/1674-4527/19/3/41"),
    ("2018ApJS..234....9O", "10.3847/1538-4365/aa9f2b"),
    ("2017AJ....154..264T", "10.3847/1538-3881/aa984b"),
    ("2017AJ....153..267M", "10.3847/1538-3881/aa7140"),
    ("2017ApJ...835...75J", "10.3847/1538-4357/835/1/75"),
    ("2016ApJ...822...86M", "10.3847/0004-637X/822/2/86"),
    ("2014ApJ...784...28K", "10.1088/0004-637X/784/1/28"),
]

out = {}
prov = []
last_t = 0.0

for bib, doi in DOIS:
    wait = 1.15 - (time.time() - last_t)
    if wait > 0:
        time.sleep(wait)
    url = f"https://api.crossref.org/works/{urllib.parse.quote(doi, safe='')}"
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    rec = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "service": "crossref",
        "bibcode": bib,
        "doi": doi,
        "url": url,
        "status": None,
        "bytes": 0,
        "error": None,
    }
    try:
        with urllib.request.urlopen(req, timeout=25) as resp:
            raw = resp.read()
            rec["status"] = resp.status
            rec["bytes"] = len(raw)
        last_t = time.time()
        j = json.loads(raw.decode("utf-8", errors="replace")).get("message", {})
        authors = [f"{a.get('family', '')}, {a.get('given', '')}".strip(", ") for a in j.get("author", [])[:5]]
        yr = (j.get("published-print") or j.get("published-online") or j.get("issued") or {}).get("date-parts", [[None]])[0][0]
        out[bib] = {
            "doi": doi,
            "year": yr,
            "authors_first5": authors,
            "n_authors": len(j.get("author", [])),
            "title": (j.get("title") or [""])[0],
            "journal": (j.get("container-title") or [""])[0],
            "is_referenced_by_count": j.get("is-referenced-by-count"),
            "abstract": j.get("abstract", ""),
        }
    except Exception as e:
        last_t = time.time()
        rec["error"] = str(e)
        out[bib] = {"doi": doi, "error": str(e)}
    prov.append(rec)

with open(OUT_PATH, "w") as f:
    json.dump(out, f, indent=2)
with open(PROV_PATH, "w") as f:
    json.dump(prov, f, indent=2)

# Pure mathematical resonance & alias check (zero observational data)
Pb = 18.477627
Pt = 30.35781834
Pttv = 426.67
print("=== PURE MATH RESONANCE & ALIAS CHECK ===")
print(f"Pb = {Pb} d, P_trial = {Pt} d, ratio = {Pt/Pb:.6f}")
for p, q in [(5, 3), (8, 5), (3, 2), (2, 1), (7, 4)]:
    f_beat = abs(p / Pt - q / Pb)
    p_super = 1.0 / f_beat if f_beat > 0 else float("inf")
    delta = (Pt / Pb) / (p / q) - 1.0
    print(f"  {p}:{q} MMR (ratio={p/q:.4f}): Delta={delta:+.5f}, P_super={p_super:.2f} d")
print("Trial aliases:", {k: round(Pt * v, 6) for k, v in [("1/3", 1/3), ("1/2", 0.5), ("2/3", 2/3), ("1", 1.0), ("3/2", 1.5), ("2", 2.0), ("3", 3.0)]})

print("\n=== CROSSREF RESOLVED DOIS ===")
for bib, v in out.items():
    if "error" in v:
        print(f"ERR {bib}: {v['error']}")
    else:
        a0 = v["authors_first5"][0] if v["authors_first5"] else "?"
        print(f"OK  {bib} [{v['year']}] {a0} et al. (cit={v['is_referenced_by_count']}): {v['title'][:85]}")
