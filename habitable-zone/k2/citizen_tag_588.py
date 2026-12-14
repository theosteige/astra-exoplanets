"""EPIC 212621588 pre-unblinding tag checks only. Never query forums here."""
from pathlib import Path
from urllib.parse import urlencode
import datetime as dt
import json
import hashlib
import time

import requests


OUTPUT = Path("findings/citizen/tag_212621588.json")
FOLDER = Path("tmp/comparable_tags")
FOLDER.mkdir(exist_ok=True, parents=True)
PROJECTS = {
    3757: "ianc2/exoplanet-explorers",
    7929: "nora-dot-eisner/planet-hunters-tess",
    26: "zooniverse/planet-hunters",
    22939: "vbkostov/eclipsing-binary-patrol",
    6767: "ajnorton/superwasp-variable-stars",
    11435: "mschwamb/planet-hunters-ngts",
}
META = Path("../refs/records/178943458/exofop.json")
TERMS = [
    "212621588", "epic212621588", "epic-212621588", "epic_212621588",
    "178943458", "tic178943458", "tic-178943458", "tic_178943458",
    "13195883-1006012", "j13195883-1006012", "2massj13195883-1006012",
    "3623631304539376512", "gaia3623631304539376512",
    "6162731", "apass6162731", "400-055300", "ucac4-400-055300",
    "j131958.76-100601.6", "131958.76-100601.6",
]
SESSION = requests.Session()
SESSION.headers["User-Agent"] = "K2PriorArt/1.0 (tag names only)"
PREFIX = "https://talk.zooniverse.org/tags/popular?"


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def check(project, name):
    section = "project-" + str(project)
    url = PREFIX + urlencode(dict(section=section, name=name))
    path = FOLDER / (sha(url.encode()) + ".json")
    if not path.exists():
        for trial in range(3):
            try:
                time.sleep(0.10 + trial)
                response = SESSION.get(url, allow_redirects=False, timeout=(8, 20))
                if response.status_code != 200 or response.url != url:
                    raise ValueError("expected public exact tag lookup")
                raw = response.content
                obj = json.loads(raw)
                if set(obj) != {"popular", "meta"}:
                    raise ValueError("unexpected response type")
                hits = obj["popular"]
                if len(hits) != obj["meta"]["popular"]["count"]:
                    raise ValueError("unexpected tag pagination")
                if not all(x["section"] == section and x["name"] == name for x in hits):
                    raise ValueError("server did not enforce exact section and name")
                record = dict(url=url, retrieved=dt.datetime.now(dt.timezone.utc).isoformat(),
                              project=project, term=name, sha256=sha(raw), count=len(hits),
                              raw_response=raw.decode("utf8"))
                path.write_text(json.dumps(record))
                break
            except (requests.RequestException, ValueError, KeyError):
                if trial == 2:
                    raise
    receipt = json.loads(path.read_bytes())
    if receipt["url"] != url or receipt["sha256"] != sha(receipt["raw_response"].encode()):
        raise ValueError("bad cached receipt")
    return receipt


def main():
    doc = {"projects": PROJECTS, "terms": TERMS, "epic": 212621588, "tic": 178943458,
           "source": "https://exofop.ipac.caltech.edu/tess/target.php?id=178943458&json"}
    if META.exists():
        raw = META.read_bytes()
        aliases = json.loads(raw)["basic_info"]["star_names"]
        if not all(x in aliases for x in ("212621588", "178943458", "13195883-1006012",
                                          "3623631304539376512", "6162731", "400-055300", "131958.76-100601.6")):
            raise ValueError("alias changed")
        doc.update(metadata_sha256=sha(raw), aliases=aliases)
    doc["controls"] = [check(3757, "k2beauty"), check(3757, "k2bea")]
    if [x["count"] for x in doc["controls"]] != [1, 0]:
        raise ValueError("positive/negative exact-name control failed")
    doc["checks"] = []
    for project in PROJECTS:
        checks = [check(project, term) for term in TERMS]
        print(project, len(checks), "hits", sum(x["count"] for x in checks), flush=True)
        doc["checks"].extend(checks)
    output = json.dumps(doc, indent=2) + "\n"
    path = OUTPUT if not OUTPUT.exists() else FOLDER / "replay.json"
    path.write_text(output)
    print("SHA256", sha(output.encode()))


if __name__ == "__main__":
    main()
