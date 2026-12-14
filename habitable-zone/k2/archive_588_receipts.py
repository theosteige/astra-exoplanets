"""Seal the historical retrieval log separately from replayable numerical products."""
import argparse
import csv
import datetime
import hashlib
import json
from pathlib import Path

BASE = Path("findings/isolated/212621588/c17")
CACHE = Path("archive/single588_test")
LEDGER = BASE / "observing_record.json"
SEAL = "2c0f6b9419c0ccde2cc9ccfdfc21b9e6bcdc801fd270f774e7432b68761a5ef5"
REMOTE = "613d41e08ccc471d8783aa81e3273815af1f9569"
OBSERVED = "2026-12-14T01:50:29Z"
AUTHORIZED = "2026-12-14T02:00:32Z"
START = "2026-12-14T02:00:49Z"


def checksum(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def utc(s):
    return datetime.datetime.fromisoformat(s.replace("Z", "+00:00"))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true", help="archive the original acquisition times once")
    opt = parser.parse_args()
    assert checksum(BASE / "seal.json") == SEAL
    assert checksum(BASE / "registration.json") == json.loads((BASE / "seal.json").read_text())["registration_sha256"]
    experiment = json.loads((BASE / "registration.json").read_bytes())
    outcome = json.loads((BASE / "adjudication.json").read_bytes())
    assert outcome["seal"] == SEAL
    for path, digest in outcome["products"].items():
        assert checksum(BASE / path) == digest, path
    expected = {(int(e), kind): url for e, p in experiment["products"].items() for kind, url in p.items()}
    assert len(expected) == 165
    assert not ({212563850, 212563954} & {e for e, k in expected})
    with (BASE / "receipts.csv").open() as fp:
        receipts = list(csv.DictReader(fp))
    assert len(receipts) == len(expected)
    if opt.record:
        assert not LEDGER.exists()
        times = {}
        for p in CACHE.glob("*.json"):
            raw = json.loads(p.read_bytes())
            times[raw["epic"], raw["product"]] = raw["utc"]
        assert set(times) == set(expected)
        ended = Path("tmp/588_end_at.txt").read_text().strip()
    else:
        original = json.loads(LEDGER.read_text())
        ended = original["completed"]
        times = {(i["epic"], i["product"]): i["utc"] for i in original["retrievals"]}
    assert utc(OBSERVED) < utc(AUTHORIZED) < utc(START) < utc(ended)
    entries = []
    for r in receipts:
        e, k = int(r["epic"]), r["product"]
        assert r["seal"] == SEAL and r["url"] == expected.pop((e, k))
        when = times[e, k]
        assert utc(START) <= utc(when) < utc(ended) + datetime.timedelta(seconds=1)
        role = "target" if e == 212621588 else "shared" if e in experiment["shared"] else "additional"
        entries.append(dict(epic=e, role=role, product=k, status=r["status"], utc=when, sha256=r["sha256"]))
    assert not expected
    ledger = dict(registration_commit=REMOTE, remote_verified=OBSERVED, clearance=AUTHORIZED, command_start=START,
                  completed=ended, seal=SEAL, adjudication_sha256=checksum(BASE / "adjudication.json"),
                  receipts_sha256=checksum(BASE / "receipts.csv"), retrievals=sorted(entries, key=lambda v: v["utc"]))
    text = json.dumps(ledger, indent=2) + "\n"
    if opt.record:
        LEDGER.write_text(text)
    assert text == LEDGER.read_text()
    print("Verified", len(entries), "acquisition entries, ledger SHA256", checksum(LEDGER))


if __name__ == "__main__":
    main()
