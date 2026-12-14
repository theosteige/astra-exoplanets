"""Recheck public citizen-science discussion metadata for ten earlier K2 leads.

The assigned C17 test field is outside the search roster. This script never
loads images, observations, proposals, HTML subresources or discussion links.
"""
import datetime as dt
import hashlib
import json
from pathlib import Path
import re
import time
from urllib.parse import urlencode

from bs4 import BeautifulSoup
import requests


OUT = Path("findings/citizen")
IDS = json.loads((OUT / "identifiers.json").read_text())
CORE = ("211904757", "212609826")
CONTROL = "212563850"
PROJECTS = {
    3757: "ianc2/exoplanet-explorers",
    7929: "nora-dot-eisner/planet-hunters-tess",
    26: "zooniverse/planet-hunters",
    22939: "vbkostov/eclipsing-binary-patrol",
    6767: "ajnorton/superwasp-variable-stars",
    11435: "mschwamb/planet-hunters-ngts",
}
THREADS = {
    7: ["1ici", "19on", "1l71", "1l84", "1ff3", "1l5s", "08nt", "0nxn"],
    8: ["1if4"],
}
SESSION = requests.Session()
SESSION.headers["User-Agent"] = "K2LiteratureReview/1.0 (public report metadata)"
ARCHIVE = Path("tmp/identifier_search")
ARCHIVE.mkdir(parents=True, exist_ok=True)


def digest(b):
    return hashlib.sha256(b).hexdigest()


def read_metadata(url, json_api):
    key = ARCHIVE / digest(url.encode())
    payload = key.with_suffix(".bin")
    receipt = key.with_suffix(".receipt")
    if not (receipt.exists() and payload.exists()):
        for trial in range(3):
            try:
                time.sleep(0.12 + trial)
                response = SESSION.get(url, timeout=(8, 20), headers={
                    "Accept": "application/vnd.api+json; version=1" if json_api else "text/html"
                })
                response.raise_for_status()
                if json_api:
                    response.json()
                elif b"Planet Hunters" not in response.content:
                    raise RuntimeError("missing board title")
                raw = response.content
                row = dict(url=url, resolved=response.url, sha256=digest(raw),
                           bytes=len(raw), retrieved=dt.datetime.now(dt.timezone.utc).isoformat())
                payload.write_bytes(raw)
                receipt.write_text(json.dumps(row))
                break
            except (requests.RequestException, ValueError, RuntimeError) as exc:
                if trial == 2:
                    return {"url": url, "failure": str(exc)}, None
    row = json.loads(receipt.read_bytes())
    raw = payload.read_bytes()
    if row["sha256"] != digest(raw) or row["url"] != url:
        raise ValueError("metadata checksum changed")
    return row, raw


def terms(epic, extra=False):
    z = IDS[epic]
    return [epic, z["tic"], z["gaia"], z["twomass"]] + (z["aliases"] if extra else [])


def exact(needle, haystack):
    return re.search(r"(?<!\d)" + re.escape(needle) + r"(?!\d)", haystack, re.I) is not None


def old_forum(board, code):
    url = f"https://talk.planethunters.org/boards/BPH000000{board}/discussions/DPH000{code}/"
    entry, raw = read_metadata(url, False)
    if raw is None:
        return entry
    page = BeautifulSoup(raw, "html.parser")
    posts = page.select("li.comment")
    entry.update(title=page.title.get_text(strip=True), comments=len(posts), mentions=[])
    if page.select('a[rel="next"]'):
        raise RuntimeError("paginated discussion needs additional coverage")
    for post in posts:
        body = post.decode()
        for e in IDS:
            matches = [term for term in terms(e, True) if exact(term, body)]
            if matches:
                anchor = post.get("id")
                tag = post.find("time")
                avatar = post.select_one("img.avatar")
                entry["mentions"].append(dict(
                    epic=e, matched=matches, anchor=anchor, url=url + "#" + (anchor or ""),
                    author=avatar.get("alt") if avatar else None, posted=tag.get("datetime") if tag else None,
                ))
    entry["literal_document_counts"] = {
        k: raw.count(k.encode()) for e in IDS for k in terms(e, True) if k.encode() in raw
    }
    return entry


def zoo(project, epic, term, tag=False):
    prefix = f"https://talk.zooniverse.org/"
    if tag:
        url = prefix + "tags/popular?" + urlencode(dict(section=f"project-{project}", name=term))
    else:
        url = prefix + "searches?" + urlencode({
            "section": f"project-{project}", "query": term,
            "types[]": ["comments", "discussions"], "page_size": 100,
        }, doseq=True)
    row, raw = read_metadata(url, True)
    row.update(project=PROJECTS[project], epic=epic, term=term, kind="popular" if tag else "searches")
    if raw is None:
        return row
    payload = json.loads(raw)
    hits = payload[row["kind"]]
    row["count"] = payload["meta"][row["kind"]]["count"]
    if len(hits) != row["count"]:
        raise RuntimeError("additional pages required for " + url)
    row["mentions"] = [
        {k: hit.get(k) for k in ("id", "name", "type", "board_id", "discussion_id", "user_login",
                                 "created_at", "href", "usages", "focus_id") if hit.get(k) is not None}
        for hit in hits
    ]
    return row


def stream():
    for board, codes in THREADS.items():
        for code in codes:
            yield old_forum(board, code)
    for project in PROJECTS:
        for e in IDS:
            if e in CORE:
                queries = terms(e, project in (3757, 7929))
            elif e == CONTROL:
                queries = [e] if project == 3757 else []
            else:
                queries = [e] if project in (3757, 26) else ([IDS[e]["tic"]] if project == 7929 else [])
            for term in queries:
                yield zoo(project, e, term)
    yield zoo(3757, "tag_control", "k2beauty", True)
    yield zoo(3757, "tag_control", "k2bea", True)
    for e in (*CORE, CONTROL):
        tic = IDS[e]["tic"]
        for project, names in ((3757, [e, "epic" + e, "epic-" + e]),
                               (7929, [tic, "tic" + tic, "tic-" + tic])):
            for tag in names:
                yield zoo(project, e, tag, True)


def main():
    records = []
    for row in stream():
        records.append(row)
        if row.get("mentions") or row.get("failure") or not len(records) % 20:
            print(len(records), row.get("title", row.get("term")), row.get("failure", row.get("mentions")), flush=True)
    names = {r["term"]: r.get("count") for r in records if r.get("epic") == "tag_control"}
    if not names.get("k2beauty") or names.get("k2bea") != 0:
        raise RuntimeError("tag controls failed")
    controls = [(r.get("project"), h["id"]) for r in records if r.get("epic") == CONTROL for h in r.get("mentions", [])]
    if ("ianc2/exoplanet-explorers", "631153") not in controls:
        raise RuntimeError("Exoplanet Explorers positive control missing")
    for e in (CONTROL, CORE[0]):
        if not any(h["epic"] == e for r in records if "title" in r for h in r["mentions"]):
            raise RuntimeError("Planet Hunters positive control missing " + e)
    output = json.dumps(records, indent=2, ensure_ascii=False) + "\n"
    path = OUT / "receipts.json"
    if not path.exists():
        path.write_text(output)
    elif path.read_text() != output:
        (ARCHIVE / "fresh_receipts.json").write_text(output)
        print("fresh receipts differ, compare stored and fresh dates, HTTP hashes and matches")
    print("records", len(records), "failures", sum("failure" in r for r in records), digest(output.encode()))


if __name__ == "__main__":
    main()
