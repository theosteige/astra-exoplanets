"""Decompose each unmodified TRICERATOPS NFPP by star, and compare colors.

Use only the standard library. All probabilities are fractions. For each case
we average over all its runs, including zeros. No renormalization by removing
an inconvenient star, by measured brightness or by any image statistic.
"""
import argparse
import csv
import gzip
import math
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
VALID = ROOT / "validation"
SE = "6756796546689632128"
NORTH = "1826535286"
WIDE = "425561258"
TARGET = "425561347"
LABEL = {SE: "SE", NORTH: "north", WIDE: "wide"}


def rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as src:
        yield from csv.DictReader(src)


def close(a, b, desc):
    if not math.isclose(float(a), float(b), rel_tol=1e-9, abs_tol=5e-14):
        raise ValueError(f"{desc} differs: {a}, {b}")


def decompose():
    totals = defaultdict(lambda: defaultdict(lambda: defaultdict(float)))
    seeds = defaultdict(set)
    for x in rows(VALID / "branches.csv.gz"):
        k = x["config"]
        seeds[k].add(x["trial"])
        if x["scenario"].startswith("N"):
            totals[k][x["ID"]][x["scenario"]] += float(x["prob"])
    grid = list(rows(ROOT / "checks/colours/synthetic.csv"))
    limits = {sid: max(float(g["t_ppm"]) for g in grid if g["j"] == j)
              for sid, j in [(SE, "1"), (NORTH, "2")]}
    out = []
    for case in rows(VALID / "summary.csv"):
        k = case["config"]
        n = int(case["runs"])
        if n != len(seeds[k]):
            raise ValueError("replicate count for " + k)
        stars = {r["ID"]: r for r in rows(VALID / case["stars"])}
        target_mag = float(stars[TARGET]["Tmag"])
        means = {sid: math.fsum(br.values()) / n for sid, br in totals[k].items()}
        near = math.fsum(means.values())
        close(near, case["NFPP"], k)
        close(means.get(WIDE, 0), case["wide"], k + " wide")
        for sid, p in sorted(means.items(), key=lambda pair: (-pair[1], pair[0])):
            mag = float(stars[sid]["Tmag"])
            contrast = 1.e6 * 10**(-.4 * (mag - target_mag))
            rec = dict(config=k, runs=n, ID=sid, star=LABEL.get(sid, "other"),
                       Tmag=mag, intrinsic_ppm=contrast,
                       grid_max_ppm=limits.get(sid, ""),
                       model_over_grid_max=contrast / limits[sid] if sid in limits else "",
                       NFPP=near, contribution=p, share=p / near if near else 0)
            for branch in ("NTP", "NEB", "NEBx2P"):
                rec[branch] = totals[k][sid].get(branch, 0.) / n
            close(rec["NTP"] + rec["NEB"] + rec["NEBx2P"], p, k + " branches")
            out.append(rec)
    return out


def run(dest=None):
    actual = decompose()
    if dest is not None:
        with dest.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=actual[0], lineterminator="\n")
            w.writeheader()
            w.writerows(actual)
    else:
        saved = list(rows(VALID / "nearby.csv"))
        if len(actual) != len(saved):
            raise ValueError("nearby inventory")
        for r, s in zip(actual, saved):
            if r.keys() != s.keys():
                raise ValueError("nearby fields")
            for field, val in r.items():
                if isinstance(val, str):
                    if s[field] != val:
                        raise ValueError("changed " + field)
                else:
                    close(s[field], val, field)
    print("Recomputed", len(actual), "neighbor contributions. Dominant sources when mean NFPP >= 0.1%")
    shown = set()
    for r in actual:
        k = r["config"]
        if r["NFPP"] >= .001 and k not in shown:
            print(k, r["ID"], f'{r["share"]:.2%} of NFPP, assumed flux ratio {r["intrinsic_ppm"]:.0f} ppm')
            shown.add(k)
    return actual


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, help="write a new CSV instead of comparing to the saved one")
    run(p.parse_args().out)
