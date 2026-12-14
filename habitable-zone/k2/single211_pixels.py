"""Test the C5 public single against actual and synthetic reset windows."""
from copy import copy
import json
from pathlib import Path

import numpy as np
import pandas as pd

from single211_history import OUT, TALK, ROOT, E, P, D, G, shape, setup, check
from injections_211904757 import lin
from prf_211904757 import calibrate, nonlinear, prediction, precision
from difference_211904757 import frame, regression, window


def subset(source, keep):
    result = copy(source)
    for attr in ("t","nos","F","err","x"):
        setattr(result, attr, getattr(source, attr)[keep])
    return result


def measure(a, epoch, par, insert=0., degree=1, radius=5.5, clip=0., harmonics=3):
    reg = regression(a, epoch, [E,P,D,G], radius=radius, nharm=harmonics)
    if insert != 0.:
        pulse = shape(reg.t-epoch, par[1], par[2])[:,None] * reg.model * (insert * 1.e-6)
        reg.res = reg.res - pulse
        reg.apres = reg.apres - pulse[:,a.ap["2.35"]].sum(axis=1)
    z = window(a, reg, epoch, [epoch, 1.e5, par[1], par[2], par[3]], degree, clip)
    z.j = -1
    calibrate(z)
    return z


def describe(z, full=False):
    out = lin([z])
    out["coverage"] = z.coverage
    if full:
        geo, _, _ = nonlinear([z])
        out.update({"grid_" + k:v for k,v in geo.items()})
    return out


def main():
    prf = Path("archive/instrument/kplr14.2_2011265_prf.fits")
    row = pd.read_csv(ROOT/"camera/prf_sources.csv").set_index("camp").loc[5]
    check(prf,row.sha256)
    assert prf.with_suffix(".fits.json").is_file()
    assert Path("archive/combined/211904757/tpf_5.fits.gz.json").is_file()
    data = setup()[5]
    a = frame(5)
    p = json.loads((OUT/"profile.json").read_bytes())["adopted"]
    profile = np.array(p)
    full = []
    pixels = []
    for name, opts in [("base",{}), ("no_line",{"degree":0}), ("no_baseline",{"degree":-1}),
                       ("tight",{"radius":3.5}), ("wide",{"radius":8.}),
                       ("quadratic_time",{"harmonics":2}), ("quintic_time",{"harmonics":5}),
                       ("no_reset_neighbors",{}),("leading_only",{}),("trailing_only",{})]:
        current = a
        if name == "no_reset_neighbors":
            ix = np.searchsorted(data["cad"], a.nos)
            current = subset(a, data["prox"][ix] > 1)
        if name in ("leading_only", "trailing_only"):
            dt = a.t - p[0]
            keep = (abs(dt) > .093) | (dt < 0 if name == "leading_only" else dt > 0)
            current = subset(a, keep)
        try:
            z = measure(current, p[0], profile, **opts)
        except ValueError as err:
            full.append(dict(case=name, failure=str(err)))
            continue
        full.append(dict(case=name, **describe(z, True)))
        pixels.extend(dict(case=name, **r) for r in z.noise)
        if name == "base":
            w = precision(z)
            model = prediction(z,[0.,0.])
            support = (model @ w @ z.delta)/(model @ w @ model)
            dump = pd.DataFrame(dict(col=a.grid[:,0], row=a.grid[:,1], ref=z.ref, loss=z.delta,
                                     err=np.sqrt(np.diag(z.C)), target_model=support*model))
            dump.to_csv(OUT/"deficit.csv",index=False)
    pd.DataFrame(full).to_csv(OUT/"positions.csv",index=False)
    pd.DataFrame(pixels).to_csv(OUT/"pixel_apertures.csv",index=False)
    prior = pd.read_csv(OUT/"reset_controls.csv")
    bank = []
    for r in prior.itertuples():
        # Keep the leading thruster at the identical fractional-cadence
        # phase and omit its following exposure in every comparison.
        if r.actual:
            continue
        keep = (abs(a.t - p[0]) > .40) & (a.nos != r.cadence+1)
        current = subset(a, keep)
        for amp in [0.,p[3],-p[3]]:
            try:
                z = measure(current, r.center, profile, amp)
            except ValueError as err:
                bank.append(dict(cadence=r.cadence, injection=amp, failure=str(err)))
                continue
            bank.append(dict(cadence=r.cadence, consecutive=r.consecutive, dist=r.dist,
                             injection=amp, **describe(z,amp > 0)))
    pd.DataFrame(bank).to_csv(OUT/"pixel_controls.csv",index=False)
    print(pd.DataFrame(full)[["case","estimate","z","east_fit","north_fit","grid_east","grid_north","grid_target_delta"]].round(3).to_string(index=False))
    b = pd.DataFrame(bank)
    print(b.groupby("injection").z.agg(["count","min","median","max"]))
    for label, sub in [("all", b[b.injection>0]), ("consecutive", b[(b.injection>0)&b.consecutive]),
                       ("near", b[b.injection>0].nsmallest(40,"dist"))]:
        record = full[0]
        if len(sub) < 3:
            continue
        xy = sub[["grid_east","grid_north"]].to_numpy()
        print(label,len(sub),np.round(np.median(xy,axis=0),2),
              "r95", round(np.percentile(sub.grid_r,95),2),
              "more_offset", sum(sub.grid_r >= record["grid_r"]),
              "higher_dchi", sum(sub.grid_target_delta >= record["grid_target_delta"]))


if __name__ == "__main__":
    main()
