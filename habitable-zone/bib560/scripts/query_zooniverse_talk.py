import json
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

PROV_PATH = "./bib560/provenance_zooniverse.json"
OUT_PATH = "./bib560/raw/zooniverse_talk.json"
HEADERS = {
    "Accept": "application/vnd.api+json; version=1",
    "User-Agent": "bib560-metadata-audit/1.0",
}

queries = ["239275865", "8845205", "Kepler-560", "KOI-463", "8845251"]
out = {}
prov = []
last_t = 0.0

for q in queries:
    wait = 1.2 - (time.time() - last_t)
    if wait > 0:
        time.sleep(wait)
    url = "https://talk-api.zooniverse.org/searches"
    params = {"query": q, "types[]": "comments", "page_size": 10}
    full_url = f"{url}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(full_url, headers=HEADERS)
    rec = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "service": "zooniverse_talk",
        "url": url,
        "params": params,
        "status": None,
        "bytes": 0,
        "error": None,
    }
    try:
        with urllib.request.urlopen(req, timeout=20) as resp:
            raw = resp.read()
            rec["status"] = resp.status
            rec["bytes"] = len(raw)
        last_t = time.time()
        j = json.loads(raw.decode("utf-8", errors="replace"))
        hits = j.get("searches", [])
        out[q] = {
            "count": j.get("meta", {}).get("searches", {}).get("count", len(hits)),
            "hits": [
                {
                    "section": h.get("section"),
                    "board_title": h.get("board_title"),
                    "discussion_title": h.get("discussion_title"),
                    "created_at": h.get("created_at"),
                    "body": (h.get("body") or "")[:400],
                }
                for h in hits
            ],
        }
    except Exception as e:
        last_t = time.time()
        rec["error"] = str(e)
        out[q] = {"error": str(e)}
    prov.append(rec)

with open(OUT_PATH, "w") as f:
    json.dump(out, f, indent=2)
with open(PROV_PATH, "w") as f:
    json.dump(prov, f, indent=2)

for q, v in out.items():
    if "error" in v:
        print(f"Zooniverse {q}: ERR {v['error']}")
    else:
        print(f"Zooniverse {q}: count={v['count']}, fetched={len(v['hits'])}")
        for h in v["hits"][:5]:
            print(f"  [{h['created_at']}] ({h['section']}) {h['discussion_title']} :: {h['body'][:140].replace(chr(10),' ')}")
