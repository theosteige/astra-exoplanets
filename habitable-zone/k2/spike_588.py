"""Retrospective C6-only perturbation. No access to C17 measurements."""
import csv
import json
from pathlib import Path

import numpy as np

from single588_challenge import event, frame, local, F, A, sha


def analyze():
    path = A / "isolated/212621588_c06_tpf.fits.gz"
    assert path.is_file() and path.with_suffix(".gz.json").is_file()
    assert sha(path.read_bytes()) == json.loads((F / "pixel_input.json").read_bytes())["sha256"]
    data = frame()
    b = data.all
    t = b["TIME"].astype(float)
    q = b["QUALITY"].astype(int)
    y = b["FLUX"][:, data.use].astype(float)
    sky = b["FLUX_BKG"][:, data.use].astype(float)
    raw = b["RAW_CNTS"][:, data.use].astype(float)
    pos = np.column_stack([b["POS_CORR1"], b["POS_CORR2"]]).astype(float)
    targets = {
        "mission": y[:, data.mask].sum(axis=1),
        "restore_sky": (y + sky)[:, data.mask].sum(axis=1),
        "sky": sky[:, data.mask].sum(axis=1),
        "raw_counts": raw[:, data.mask].sum(axis=1),
    }
    tc, dur = 2411.28808, 0.12749
    plan = [(0., 1, 4.3), (.075, 1, 4.3), (.20, 1, 4.3), (.20, 2, 4.3), (0., 1, 2.5)]
    results = []
    for name, f in targets.items():
        valid = data.accepted & (q == 0) & np.isfinite(f) & (f > 0)
        for removal in (0., .075, .20):
            use = valid & (abs(t - 2410.85) > removal)
            x = pos[use]
            flux, lev = local(t[use], f[use], x[:, 0], x[:, 1], days=.28, scale=.085, span=20., neighbors=64)
            good = lev < .25
            for omit, degree, bound in plan:
                if omit != removal:
                    continue
                r = event(t[use][good], flux[good], tc, dur, degree, bound)
                if r is None:
                    raise RuntimeError("missing baseline")
                results.append(dict(source=name, removed_halfwidth_d=omit, n_removed=int((valid & ~use).sum()),
                                    degree=degree, baseline_halfwidth_d=bound * dur, **r))
    with (F / "spike_stress.csv").open("w") as output:
        writer = csv.DictWriter(output, fieldnames=list(results[0]))
        writer.writeheader()
        writer.writerows(results)
    rb = np.nanmax(b["RB_LEVEL"].reshape(len(t), -1), axis=1)
    center = np.isfinite(t) & (abs(t - tc) <= dur / 2 + .01022)
    live = data.accepted & (q == 0) & np.isfinite(rb)
    rows = []
    for i in np.flatnonzero(center | (np.abs(t - 2410.85) <= .075)):
        row = {"cadence": int(b["CADENCENO"][i]), "bkjd": t[i], "zone": "transit" if center[i] else "earlier",
               "quality": q[i], "rb_max": rb[i], "rb_percentile": np.mean(rb[live] <= rb[i]),
               "in_model": int(live[i]), "cosmic_samples": np.isfinite(b["COSMIC_RAYS"][i]).sum()}
        row.update({k: v[i] for k, v in targets.items()})
        rows.append(row)
    with (F / "spike_cadences.csv").open("w") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    analyze()
