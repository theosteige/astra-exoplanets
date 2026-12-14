"""Export cadence weights, residuals and covariance for a frozen FCOR calibration."""
from pathlib import Path
import json

import numpy as np
import pandas as pd
from scipy.optimize import brentq

from cadence_211904757 import (OUT, EVENTS, E, P, D, G, CAD, RANGE, GUARD,
                               QUALITY, digest, check, setup, extract, fit, compressed, shape)

LOCK = "964e781a5a91eb67be6a32dfef2e63be6ce99e50e76f22bdd1d7478acf735f65"
MODES = {
    "primary": (False, 0, False),
    "graded": (True, 0, False),
    "omit_reset_neighbors": (False, 1, False),
    "omit_impulse_neighbors": (False, 0, True),
}
ROSTERS = {"all": [], "drop0": [0], "drop01": [0, 1]}


def freeze():
    p = OUT / "CONTROL_LOCK.json"
    check(p, LOCK)
    choice = json.loads(p.read_bytes())
    assert choice["primary"] == "FCOR" and not choice["weighted"] and choice["guard"] == 0 and not choice["pulse"]
    for path, code in choice["inputs"].items():
        check(Path(path), code)
    noise = pd.read_csv(OUT / "noise_model.csv")
    sigmas = {(r.campaign, r.source, r.group): {"sd": r.sd} for r in noise.itertuples()}
    factors = {}
    for r in noise[noise.group == 0].itertuples():
        factors[(r.campaign, r.source, False)] = r.inflation_equal
        factors[(r.campaign, r.source, True)] = r.inflation_graded
    return sigmas, factors


def average(d):
    if not len(d):
        return np.nan, np.nan
    ivar = 1. / np.square(d.err.to_numpy())
    return np.average(d.depth, weights=ivar), 1. / np.sqrt(ivar.sum())


def parity(d):
    mean, err = average(d)
    even, ee = average(d[d.idx % 2 == 0])
    odd, eo = average(d[d.idx % 2 != 0])
    out = dict(n=len(d), depth=mean, err=err, z=mean/err, even=even, even_err=ee,
               odd=odd, odd_err=eo, diff_z=(even-odd)/np.hypot(ee, eo),
               profile_chi2=np.sum(((d.depth-mean)/d.err)**2), profile_dof=len(d)-1)
    if min(even, odd) <= 0 or not np.isfinite(odd + even):
        return out

    def difference(r):
        # Weaker eclipse at most r times the primary, either parity.
        return min(max(0., odd-r*even)**2/(eo**2+r*r*ee**2),
                   max(0., even-r*odd)**2/(ee**2+r*r*eo**2))

    for chi, name in [(3.84146, "two_sided_95"), (9., "three_sigma")]:
        lower = brentq(lambda r: difference(r)-chi, 0., 1.) if difference(0.) > chi else 0.
        out["weak_strong_lower_" + name] = lower
    for r in [0, .1, .25, .50, .75]:
        out["chi2_ratio_at_most_" + str(round(100*r))] = difference(r)
    return out


def classify(row, controls):
    if row["idx"] > 1 or row["source"] != "FCOR" or row["mode"] != "primary":
        return []
    group = "reset" if row["idx"] == 0 else "impulse"
    ctr = controls[(controls.group == group) & (controls.source == row["source"]) & (~controls.weighted)]
    stats = []
    for choice in ("C5", "all"):
        x = ctr[ctr.campaign == 5] if choice == "C5" else ctr
        if x.empty:
            continue
        z = row["z"]
        ref = x.z_cal
        stats.append(dict(cycle=row["idx"], region=choice, kind=group, n=len(x), z=z, depth=row["depth"],
                          error=row["err"], median=x.depth.median(), mad=1.4826*(x.depth-x.depth.median()).abs().median(),
                          q95_abs=x.depth.abs().quantile(.95), z_as_positive=int((ref >= z).sum()),
                          z_as_negative=int((ref <= -z).sum()), rank_plus=(1+(ref >= z).sum())/(len(x)+1.),
                          rank_two=(1+(ref.abs() >= z).sum())/(len(x)+1.)))
    return stats


def records(w, meta, using, sigma, rem, data):
    a = data[w.campaign]
    betacov = np.array([[meta["b0"],meta["b1"]],[meta["b1"],meta["b2"]]])
    which = np.flatnonzero(using & ~w.wing)
    matrix = np.diag(sigma[which]**2) + w.X[which] @ betacov @ w.X[which].T
    # Reconstruct depth directly from the covariance release.
    q = np.linalg.solve(matrix, w.tprofile[which])
    d = -np.dot(rem[which], q) / np.dot(q, w.tprofile[which])
    assert abs(d-meta["depth"]) < 1.e-6
    fits = []
    covariance = []
    common = dict(source=w.source, campaign=w.campaign, cycle=w.idx, tc_bkjd=w.center)
    for i in np.flatnonzero(using):
        j = np.searchsorted(a["cad"], w.cad[i])
        assert a["cad"][j] == w.cad[i]
        fits.append(dict(**common, cadence=w.cad[i], bkjd=w.bjd[i], dt_d=w.dt[i], xline=w.X[i,1], wing=int(w.wing[i]),
                         quality=a["quality"][j], reset_distance=w.prox[i], impulse_distance=w.pulse[i],
                         shape=w.tprofile[i], raw_ppm=w.flux[i], baseline_ppm=w.flux[i]-rem[i],
                         residual_ppm=rem[i], error_ppm=sigma[i], rel_flux=1. + rem[i] * 1.e-6))
    for i, ii in enumerate(which):
        for j, jj in enumerate(which):
            covariance.append(dict(**common, cadence_i=w.cad[ii], cadence_j=w.cad[jj], cov_ppm2=matrix[i,j]))
    return fits, covariance


def main():
    sigmas, factors = freeze()
    data = setup()
    candidate = extract(data, True)
    controls = pd.read_csv(OUT / "window_controls.csv.gz")
    rows, checks, flux, covariance = [], [], [], []
    for w in candidate:
        for mode, (weighted, cut, impulse) in MODES.items():
            factor = factors[(w.campaign, w.source, weighted)]
            fitted = fit(w, sigmas, weighted=weighted, cut=cut, pulse=impulse, adjustment=factor)
            if fitted is None:
                continue
            r, using, sigma, rem = fitted
            r["mode"] = mode
            rows.append(r)
            checks.extend(classify(r, controls))
            if mode == "primary":
                cad, cov = records(w, r, using, sigma, rem, data)
                flux.extend(cad)
                covariance.extend(cov)
    windows = pd.DataFrame(rows)
    primary = windows[(windows.source == "FCOR") & (windows["mode"] == "primary")]
    assert set(primary.idx) == {0, 1, 2, 36, 37, 38, 42, 43}
    windows.to_csv(OUT / "event_depths.csv", index=False)
    pd.DataFrame(checks).to_csv(OUT / "event_analogs.csv", index=False)
    light = pd.DataFrame(flux)
    covar = pd.DataFrame(covariance)
    compressed(light, OUT / "all_reduction_cadences.csv.gz")
    compressed(covar, OUT / "all_reduction_covariance.csv.gz")
    light[light.source == "FCOR"].to_csv(OUT / "FCOR_cadences.csv", index=False)
    covar[covar.source == "FCOR"].to_csv(OUT / "FCOR_covariance.csv", index=False)
    summaries = []
    for (source, mode), w in windows.groupby(["source", "mode"]):
        for label, excluded in ROSTERS.items():
            d = w[~w.idx.isin(excluded)]
            summaries.append(dict(source=source, mode=mode, roster=label, **parity(d)))
    table = pd.DataFrame(summaries)
    table.to_csv(OUT / "event_stress.csv", index=False)
    print(primary[["idx","support","depth","err","z","shape_chi2","shape_dof"]].round(3).to_string(index=False))
    print(table[(table.source == "FCOR") & (table["mode"] == "primary")].round(3).to_string(index=False))
    print(pd.DataFrame(checks).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
