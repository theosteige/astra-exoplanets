"""Check coverage and error scaling in the ancillary photometry tables."""
import csv
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
DIR = HERE / "checks/coverage"


def rows(key):
    with (DIR / key).open() as fp:
        return list(csv.DictReader(fp))


def close(actual, expected, name):
    if not math.isclose(float(actual), expected, rel_tol=1e-9, abs_tol=1e-7):
        raise ValueError(f"{name} differs: {actual} vs {expected}")


def run():
    clocks = json.loads((HERE / "inputs/clocks.json").read_text())
    stamps = rows("cheops_times.csv")
    for row in stamps:
        for j, clock in enumerate(clocks):
            p = clock["period"]
            dt = (float(row["bjd"]) - clock["epoch"] + .5 * p) % p - .5 * p
            close(row["dt" + str(j)], dt * 24., "CHEOPS time residual")
    closest = min(abs(float(r["dt0"])) for r in stamps)
    if len(stamps) != 203 or closest <= 128:
        raise ValueError("CHEOPS coverage")
    print(f"CHEOPS has {len(stamps)} exposures, closest is {closest:.2f} h from predicted center.")
    case = json.loads((HERE / "validation/fit_core.json").read_text())
    margin = 1.25 * case["duration"] / 24 / case["period"]
    data = rows("ground_shifts.csv")
    all_rows = rows("ground.csv")
    for r in all_rows:
        z = [i for i in data if i["label"] == r["label"] and i["season"] == r["season"]]
        if len(z) != 512 or [float(i["phase"]) for i in z] != [j/512 for j in range(512)]:
            raise ValueError("phase coverage")
        close(r["period"], case["period"], "period")
        close(r["ref"], case["depth"], "signal")
        for key in ("dates", "inside", "snr"):
            close(r[key], float(z[0][key]), key)
        scores = [float(i["snr"]) for i in z if margin < float(i["phase"]) < 1.-margin
                  and int(i["dates"]) >= 1]
        close(r["ncontrol"], len(scores), "comparable phases")
        rms = math.sqrt(math.fsum(v*v for v in scores)/len(scores))
        close(r["z_rms"], rms, "empirical dispersion")
        if r["label"].startswith("gaia"):
            close(r["inside"], 0, "Gaia coverage")
            continue
        se, cluster, dep = [float(z[0][k]) for k in ("se", "cluster", "dep")]
        err = max(se, cluster, rms*se)
        close(r["uncertainty"], err, "adopted error")
        close(r["scaled_z"], dep/err, "empirical score")
    print(f"Recovered {len(all_rows)} survey checks from {len(data):,} phase fits.")


if __name__ == "__main__":
    run()
