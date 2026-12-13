"""Fixed-ephemeris sensitivity to sector omission, without any phase refit."""
import itertools
from pathlib import Path
import numpy as np
import pandas as pd

S = (13, 27, 67, 92, 94)
D = Path(__file__).resolve().parent


def results(src, data, days):
    parts = [data[data.s == s].sort_values("phase") for s in S]
    for a in parts:
        np.testing.assert_array_equal(a.phase, np.arange(-2048, 2048) / 4096.)
    num = np.array([a.num for a in parts])
    den = np.array([a.den for a in parts])
    times = parts[0].days.to_numpy()
    idx = 2048
    out = []
    for k in range(1, 6):
        for ix in itertools.combinations(range(5), k):
            i = list(ix)
            info = den[i].sum(axis=0)
            cross = num[i].sum(axis=0)
            ok = (abs(times) > 1.5 * days) & (info > .5 * info[idx])
            if info[idx] <= 0 or not ok.any():
                raise ValueError("control or prediction unavailable")
            shifted = cross[ok] / np.sqrt(info[ok])
            z = cross[idx] / np.sqrt(info[idx])
            high, low = shifted.max(), shifted.min()
            out.append(dict(series=src, count=k, sectors="+".join(str(S[j]) for j in i),
                            depth_ppm=cross[idx] / info[idx], se_ppm=info[idx]**-.5, z=z,
                            controls=int(ok.sum()), control_dip=high, control_brightening=low,
                            deeper=int((shifted >= z).sum()), brighter=int((shifted <= -z).sum())))
    return pd.DataFrame(out)


def describe(rows):
    for n in range(1, 6):
        a = rows[rows["count"] == n]
        lo = a.loc[a.z.idxmin()]
        exceed = sum(a.deeper + a.brighter > 0)
        print(f"{lo.series}   sectors={n}   subsets={len(a)}   local scores {lo.z:.3f} to {a.z.max():.3f}   "
              f"lowest at {lo.sectors}   subsets with equal or stronger controls={exceed}")


def check(src, data, days):
    rows = results(src, data, days)
    saved = pd.read_csv(D / "checks/phase/subsets.csv", dtype={"sectors": str})
    ref = saved[saved.series == src].reset_index(drop=True)
    pd.testing.assert_frame_equal(rows, ref, check_exact=False, rtol=1e-6, atol=1e-6)
    describe(rows)
