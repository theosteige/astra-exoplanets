"""A retrospective fit of the older public C5 single at BKJD 2318.29.

Only the existing EPIC 211904757 observations and previously used channel-46
comparison light curves are admissible. This is an after-the-fact diagnostic.
"""
import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import logsumexp
from scipy.stats import qmc
from astropy.io import fits

from cadence_211904757 import (ROOT, EVENTS, setup, local_predictions, shape, CAD, scale,
                               E, P, D, G, check, digest, compressed)
from export_211904757 import freeze

OUT = ROOT / "old_dip"
OUT.mkdir(exist_ok=True)
TALK = 2318.29
PUBLIC = np.array([TALK, .1695020650781522, .13])


def phi(t):
    return (t - E + .5*P) % P - .5*P


def panel(a):
    good = a["ok"] & np.isfinite(a["t"]) & (abs(a["t"] - TALK) < .346)
    idx = np.flatnonzero(good)
    corrections = {k: v[idx] for k,v in a["names"].items()}
    corrections.update(local_predictions(a, TALK, idx))
    return idx, corrections


def analyze(t, y, sigma, order=1):
    k = np.isfinite(y + t)
    t, f = t[k], y[k]
    X = np.polynomial.legendre.legvander((t-TALK)/.346,order)
    Q = np.eye(len(t)) - X @ np.linalg.pinv(X)
    return t, f, Q/(sigma*sigma)


def linear_fit(t, y, W, par):
    h = shape(t-par[0], par[1], par[2])
    err = 1. / np.sqrt(h @ W @ h)
    d = -(h @ W @ y) * err ** 2
    dy = y + d * h
    return dict(depth=d, error=err, z=d/err, chi2=dy @ W @ dy, n=len(t), support=CAD*h.sum()/par[1])


def posterior(a, sigma):
    # Single profile, with no measured orbital period. Uniform center,
    # duration, fractional ingress, nonnegative apparent depth.
    idx, series = panel(a)
    t, y, W = analyze(a["t"][idx], series["FCOR"], sigma)
    rng = np.random.default_rng(231829)
    samples = qmc.Sobol(3, scramble=True, seed=231829).random_base2(17)
    trial = samples * [.115, .180, .44] + [2318.245, .045, .04]
    ln = []
    for block in np.array_split(trial, 32):
        h = shape(t[None,:] - block[:,0,None], block[:,1,None], block[:,2,None])
        q = h @ W
        cov = 1. / np.maximum(1.e-15, np.sum(q*h,axis=1))
        d = -np.sum(q*y,axis=1)*cov
        score = .5*np.maximum(d, 0.)**2/cov + .5*np.log(cov)
        ln.append(np.column_stack([score, d, np.sqrt(cov)]))
    fit = np.vstack(ln)
    weight = np.exp(fit[:,0]-logsumexp(fit[:,0]))
    draw = rng.choice(len(trial), size=8192, p=weight)
    d = fit[draw,1] + fit[draw,2]*rng.standard_normal(len(draw))
    v = np.column_stack([trial[draw], d])
    stats = dict(epoch_bkjd=0, duration_d=1, ingress_frac=2, depth_ppm=3)
    ans = {k: np.percentile(v[:,i],[2.5,16,50,84,97.5]).tolist() for k,i in stats.items()}
    ans["ess"] = float(1. / (weight @ weight))
    ans["adopted"] = np.median(v,axis=0).tolist()
    return ans


def measurements(a, adopted, sigmas, factors):
    idx, sources = panel(a)
    t = a["t"][idx]
    original = dict(cadence=a["cad"][idx], bkjd=t, quality=a["quality"][idx], reset_distance=a["prox"][idx])
    fits_table = []
    for name, values in sources.items():
        sigma = sigmas[(5,name,0)]["sd"] * factors[(5,name,False)]
        for order, param, guard in [(1,adopted,0),(2,adopted,0),(1,adopted,1),(1,PUBLIC,0)]:
            keep = a["prox"][idx] > guard
            result = linear_fit(*analyze(t[keep], values[keep], sigma, order), param)
            fits_table.append(dict(source=name, order=order, reset_guard=guard,
                                   profile="old_box" if param is PUBLIC else "fitted", **result))
        original[name] = values
    pd.DataFrame(original).to_csv(OUT / "cadences.csv",index=False)
    pd.DataFrame(fits_table).to_csv(OUT / "single_depths.csv",index=False)
    return fits_table


def controls(a, adopted):
    # A roll-posture matched test uses reset start times outside every primary,
    # plus the same two consecutive missing rows as in the historical event.
    t, q, cad = a["t"], a["quality"], a["cad"]
    reset = a["reset"]
    anchor = np.flatnonzero(cad == 108125)[0]
    assert reset[anchor] and reset[anchor+1] and not reset[anchor-1]
    delta = t[anchor]-adopted[0]
    ref = t[anchor-3:anchor]
    f = a["names"]["FCOR"]
    sigma = 307.96877027
    rows = []
    for j in np.flatnonzero(reset & ~np.r_[False,reset[:-1]] & np.isfinite(t)):
        if j < 20 or j > len(t)-20:
            continue
        c = t[j] - delta
        if j != anchor and min(abs(a["protected"] - c)) < .8:
            continue
        live = a["ok"] & np.isfinite(f) & (abs(t-c)<.346)
        live[j:j+2] = False
        grid = t[live] - c + TALK
        if min(np.sum(grid < TALK-.12), np.sum(grid > TALK+.12)) < 5:
            continue
        u = linear_fit(*analyze(grid, f[live], sigma), [TALK,*adopted[1:3]])
        if not (u["support"] > .40):
            continue
        context = a["pos"][j-3:j]
        dist = float(np.linalg.norm(context-a["pos"][anchor-3:anchor]))
        rows.append(dict(cadence=cad[j], center=c, actual=(j==anchor), consecutive=bool(reset[j+1]),
                         dist=dist, **u))
    pd.DataFrame(rows).to_csv(OUT / "reset_controls.csv",index=False)


def detector(a, adopted):
    # Reuse the K2 detector controls without allowing a fallback to a download.
    from detector_211904757 import controls as read
    assert Path("archive/combined/211904757/tpf_5.fits.gz.json").is_file()
    lo, arr, ids = read(5)
    times = a["t"]
    assert lo == a["cad"].min() and arr.shape[-1] == len(times)
    rows = []
    for epic, cube in zip(ids, arr):
        for name, f in [("PDC",cube[0]),("SAP",cube[1]),("sky",cube[4])]:
            live = a["ok"] & np.isfinite(f) & (abs(times-TALK)<.346)
            if live.sum() < 15:
                continue
            b = np.nanmedian(f)
            y = (f/b-1.)*1.e6
            dt = np.diff(y)
            sigma = scale(dt[np.isfinite(dt)]) / np.sqrt(2.)
            if not (sigma > 0):
                continue
            v = linear_fit(*analyze(times[live],y[live],sigma),adopted)
            if v["support"] < .30:
                continue
            rows.append(dict(epic=epic, source=name, **v))
    pd.DataFrame(rows).to_csv(OUT / "detector_controls.csv",index=False)


def main():
    sigmas, factors = freeze()
    a = setup()[5]
    sigma = sigmas[(5,"FCOR",0)]["sd"] * factors[(5,"FCOR",False)]
    posterior_fit = posterior(a, sigma)
    print("profile", posterior_fit, flush=True)
    (OUT / "profile.json").write_text(json.dumps(posterior_fit,indent=2)+"\n")
    adopted = posterior_fit["adopted"]
    measurements(a, adopted, sigmas, factors)
    controls(a, adopted)
    detector(a, adopted)


if __name__ == "__main__":
    main()
