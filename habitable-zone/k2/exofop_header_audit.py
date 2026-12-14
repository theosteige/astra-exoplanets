"""Recheck K2 files on ExoFOP for EPIC 211904757. No new observations.

Run after exofop_211904757.py, or supply --fetch for just the four pinned
attachments. The raw target JSON is packaged separately in the monorepo.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re
from urllib.request import urlopen

from astropy.io import fits
import pymupdf

RESULTS = Path("findings/secondary/211904757")
BASE = RESULTS / "exofop"
LOCAL = Path("archive/records/211904757")
PACKED = Path("../refs/records/175264879/exofop.json")
NAMES = {"363116", "440864", "753656", "755296"}
ANALYSIS_SHA = {
    "c16/registration.json": "5e53b0ce11289fd4acf4168a6f9d48dfd7df77ba5f7e1fa3c0a984c874b098a8",
    "exofop/attachments.csv": "86607356b2cb61dd9df9b609887ff1549031d77cf7c678260b5724cb90b0b3c9",
    "joint/summary.csv": "57566e732dd2df5438d6de4355f8c18423160384832d100c12faa8456ee5f676",
    "exofop/archive_clock_minutes.csv": "dcb1ddd51779045f92200a94f6ba3c6f6381975f33133d2eb0a716012af4fd63",
}
KEYWORDS = re.compile(
    r"transit|planet|candidate|period|\bdip\b|phase|ephem|\bTCE\b|"
    r"26\.67|44\.41|\bT0\b|eclip|\bBLS\b|sine|signal|detection|\bTOI\b|search|clock",
    re.I,
)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def check(condition, message):
    if not condition:
        raise ValueError(message)


def clean_table(data, campaign):
    lines = data.decode("ascii").splitlines()
    comments = [s for s in lines if s.startswith("#")]
    rows = list(csv.reader(s for s in lines if not s.startswith("#")))
    schema = rows.pop(0)
    check(schema == "t cad fsap fbg fdt_t_rollmed fdt_t_roll_2D bgmask thrustermask fdtmask fmask".split(), "unexpected CSV fields")
    with (RESULTS / "joint/summary.csv").open() as f:
        fit = {r["parameter"]: float(r["p50"]) for r in csv.DictReader(f) if r["model"] == "posterior"}
    with (BASE / "archive_clock_minutes.csv").open() as f:
        bias = next(float(r["p50"]) for r in csv.DictReader(f) if int(r["camp"]) == campaign)
    centers = {n: fit["epoch_bkjd"] + n * fit["period_d"] for n in ([0, 1, 2] if campaign == 5 else [36, 37, 38])}
    in_window = {str(n): {"cadences": [], "fmask_true": []} for n in centers}
    missing = [0, 0]
    n = [0] * 4
    cadences = []
    for row in rows:
        check(len(row) == 10 and all(math.isfinite(float(x)) for x in row[:6]), "non-numeric light curve payload")
        check(all(x in {"True", "False"} for x in row[6:]), "unexpected mask entry")
        cad = int(row[1])
        cadences.append(cad)
        flags = [x == "True" for x in row[6:]]
        for index, flag in enumerate(flags):
            n[index] += flag
        bg, jet, gp, ignore = flags
        missing[0] += (gp != (bg or jet))
        missing[1] += (ignore != (bg or jet))
        t = float(row[0]) - 2454833 - bias / 1440
        for cycle, tc in centers.items():
            if abs(t - tc) <= fit["duration_d"] / 2:
                event = in_window[str(cycle)]
                event["cadences"].append(cad)
                if ignore:
                    event["fmask_true"].append(cad)
    return {
        "campaign": campaign, "rows": len(rows), "columns": schema,
        "first_cadence": cadences[0], "last_cadence": cadences[-1],
        "n_distinct_cadences": len(set(cadences)),
        "comments": len(comments),
        "header_sha256_normalized_aperture": sha(re.sub(r"stationary \d+\.0 pixel", "stationary N pixel", "\n".join(comments)).encode()),
        "header_aperture": next(s.strip() for s in comments if "stationary" in s),
        "header_keyword_hits": [s for s in comments if KEYWORDS.search(s)],
        "mask_true": dict(zip(schema[-4:], n)),
        "fdtmask_not_equal_bg_or_thruster": missing[0],
        "fmask_not_equal_bg_or_thruster": missing[1],
        "csv_minus_archive_median_minutes": bias,
        "midpoint_window_days": fit["duration_d"], "cycle_cadences": in_window,
    }


def examine_fits(data):
    with fits.open(io.BytesIO(data), memmap=False) as h:
        header = h[1].header
        return {
            "creator": h[0].header["CREATOR"], "date": h[0].header["DATE"],
            "hdus": [
                {"name": z.name, "cards": len(z.header),
                 "keyword_hits": [str(c).strip() for c in z.header.cards if KEYWORDS.search(str(c))]}
                for z in h
            ],
            "columns": h[1].columns.names,
            "table": {k: header[k] for k in ("TFIELDS", "NAXIS2", "TTYPE13", "TFORM13", "TUNIT13", "TDIM13")},
            "aperture_shape": list(h[2].shape),
        }


def examine_pdf(data):
    with pymupdf.open(stream=data, filetype="pdf") as pdf:
        return {
            "metadata": pdf.metadata, "embedded_files": pdf.embfile_count(),
            "pages": [
                {"images": len(page.get_images()), "extractable_text_chars": len(page.get_text().strip()),
                 "links": len(page.get_links()), "annotations": len(list(page.annots()))}
                for page in pdf
            ],
        }


def audit(fetch=False):
    for name, digest in ANALYSIS_SHA.items():
        check(sha((RESULTS / name).read_bytes()) == digest, "derived input changed " + name)
    prior = json.loads((RESULTS / "c16/registration.json").read_bytes())["catalogs"]
    record = LOCAL / "fop.raw"
    raw = (record if record.is_file() else PACKED).read_bytes()
    check(sha(raw) == prior["sources"]["fop.raw"]["sha256"], "wrong frozen target metadata")
    target = json.loads(raw)
    files = {row["fid"]: row for row in target["files"]}
    tally = {
        "target_json_sha256": sha(raw), "target_url": prior["sources"]["fop.raw"]["url"],
        "confirmed_planets": target["basic_info"]["confirmed_planets"],
        "records": {k: len(target[k]) for k in ("tois", "ctois", "planet_parameters", "time_series")},
        "file_fields": [{k: r[k] for k in ("fid", "ftag", "fname", "fplname", "ftoi", "fgroup", "fobid")} for r in files.values()],
        "attachments": {},
    }
    with (BASE / "attachments.csv").open() as f:
        rows = list(csv.DictReader(f))
    check(len(rows) == len(NAMES) and {r["fid"] for r in rows} == NAMES, "wrong product set")
    for r in rows:
        fid = r["fid"]
        check(r["name"] == files[fid]["fname"], "file name changed")
        f = LOCAL / r["name"]
        if not f.is_file() and fetch:
            url = "https://exofop.ipac.caltech.edu/tess/get_file.php?id=" + fid
            check(url == r["url"], "URL changed")
            with urlopen(url, timeout=90) as response:
                data = response.read()
        else:
            data = f.read_bytes()
        check(sha(data) == r["sha256"] and len(data) == int(r["size"]), "attachment changed")
        if fid == "363116":
            details = examine_pdf(data)
        elif fid == "755296":
            details = examine_fits(data)
        else:
            details = clean_table(data, 5 if fid == "440864" else 16)
        tally["attachments"][fid] = dict(name=r["name"], sha256=sha(data), **details)
    return json.dumps(tally, indent=2, sort_keys=True) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="if missing, load only the four exact K2 uploads into memory")
    parser.add_argument("--verify", action="store_true", help="require a byte match with the archived audit")
    args = parser.parse_args()
    output = audit(args.fetch)
    if args.verify:
        check(output == (BASE / "content_audit.json").read_text(), "audit changed")
        print("verified", sha(output.encode()))
    else:
        print(output, end="")
