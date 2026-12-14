"""Three-event exploratory PRF localization and matched temporal controls."""
from pathlib import Path
import json

import numpy as np
import pandas as pd

from single211_pixels import OUT, ROOT, E, P, D, G, measure, describe, frame, setup, check, subset, shape
from difference_211904757 import regression
from injections_211904757 import lin
from prf_211904757 import nonlinear
from old211_joint import ANCHORS, EPOCH

OUTER = OUT / "three"
OUTER.mkdir(exist_ok=True)
RESET = {5:[108125,108126],16:[],18:[163670]}


def targets():
    base = pd.read_csv(OUT / "three_profiles.csv").iloc[0]
    return {c: np.array([base.c5+base.period*j, base.duration, base.ingress, base.depth5])
            for c,j in EPOCH.items()}


def make(c):
    row = pd.read_csv(ROOT/"camera/prf_sources.csv").set_index("camp").loc[c]
    p = Path("archive/instrument") / row.url.split("/")[-1]
    check(p,row.sha256)
    assert p.with_suffix(".fits.json").is_file()
    assert Path(f"archive/combined/211904757/tpf_{c}.fits.gz.json").is_file()
    return frame(c)


def block(a, profile, mode, data):
    center = profile[0]
    opts = {}
    live = np.ones(len(a.t),dtype=bool)
    if mode=="drop263":
        live &= a.nos != 156263
    elif mode=="no_reset_neighbors":
        live &= data["prox"][np.searchsorted(data["cad"],a.nos)] > 1
    elif mode=="short":
        opts.update(radius=3.5)
    elif mode=="wide":
        opts.update(radius=8.)
    elif mode=="constant":
        opts.update(degree=0)
    elif mode=="no_local":
        opts.update(degree=-1)
    elif mode=="clip":
        opts.update(clip=3.5)
    elif mode=="trim_after":
        live &= ~((a.t > 3302.121)&(a.t < 3302.55))
    if not live.all():
        a = subset(a,live)
    return measure(a, center, profile, **opts)


def joined(seq):
    r=lin(seq)
    opt,_,_ = nonlinear(seq)
    return {**r, **{"grid_"+k:v for k,v in opt.items()}}


def direct(data, basis, profiles):
    summary = []
    raw = []
    anchors = []
    for c,a in basis.items():
        profile = profiles[c]
        model = regression(a,profile[0],[E,P,D,G])
        h = shape(model.t-profile[0],profile[1],profile[2])
        inw = abs(model.t-profile[0]) < .17
        for i in np.flatnonzero(inw):
            # Residual at every pixel after restoring an on-target light loss.
            corrected = model.res[i] + profile[3]*1.e-6*model.model[i]*h[i]
            z = corrected / np.sqrt(np.diag(model.cov))
            j = np.argmax(abs(z))
            raw.append(dict(campaign=c, cadence=model.cadence[i], time=model.t[i], profile=h[i],
                            peak_z=z[j], pixel_col=int(a.grid[j,0]), pixel_row=int(a.grid[j,1]),
                            pipeline=bool(a.ap["pipeline"][j]), pixel_residual=corrected[j],
                            residual_mission=corrected[a.ap["pipeline"]].sum(),
                            residual_wide=corrected[a.ap["2.35"]].sum(),
                            estimated_leverage=model.leverage[i]))
    for mode in ("base","drop263","no_reset_neighbors","short","wide","constant","no_local","clip","trim_after"):
        blocks = []
        for c,a in basis.items():
            try:
                z = block(a,profiles[c],mode,data[c])
            except ValueError:
                continue
            summary.append(dict(case=mode,campaign=c,n=1,**describe(z,True)))
            blocks.append(z)
            if mode=="base":
                anchors.extend(dict(campaign=c,**r) for r in z.noise)
        if blocks:
            summary.append(dict(case=mode,campaign=0,n=len(blocks),**joined(blocks)))
    result = pd.DataFrame(summary)
    result.to_csv(OUTER / "localization.csv",index=False)
    pd.DataFrame(raw).to_csv(OUTER / "cadence_residuals.csv",index=False)
    pd.DataFrame(anchors).to_csv(OUTER / "apertures.csv",index=False)
    print(result[(result["case"]=="base") | (result.campaign==0)][["case","campaign","n","estimate","z","grid_east","grid_north","grid_r","grid_target_delta"]].round(2).to_string(index=False),flush=True)
    return result


def offsets(c,a,p):
    rng = np.random.default_rng(211904757+c)
    t = a["t"]
    if c in [5,18]:
        start = np.flatnonzero(a["cad"]==RESET[c][0])[0]
        ix = np.flatnonzero(a["reset"] & ~np.r_[False,a["reset"][:-1]])
    else:
        start = np.nanargmin(abs(t-p[0]))
        ix = np.arange(20,len(t)-20,13)
    centers = t[ix] + (p[0]-t[start])
    ok = np.isfinite(centers) & (abs(centers-p[0])>.60)
    ok &= (centers>np.nanmin(t)+.35)&(centers<np.nanmax(t)-.35)
    ok &= abs((centers-E+.5*P)%P-.5*P) > .6
    # Retain dispersed positions and prevent reuse of the real event in any
    # training fit. The reset mask is copied into the simulated event.
    return [(centers[j],a["cad"][ix[j]])for j in rng.permutation(np.flatnonzero(ok))]


def bank(data, basis, profiles, direct_results):
    rng = np.random.default_rng(6211588)
    rows = []
    events = {}
    for c,a in basis.items():
        p = profiles[c]
        tests = []
        for center, anchor in offsets(c,data[c],p):
            unavailable = abs(a.t-p[0]) < .32
            if c==5:
                unavailable |= a.nos == anchor+1
            clone = subset(a,~unavailable)
            try:
                z = measure(clone, center, p)
                if z.coverage < .33 or len(z.h) < 9:
                    continue
                inj = measure(clone, center, p, insert=p[3])
                nu = lin([z])
                loc = describe(inj, True)
            except (RuntimeError, ValueError, np.linalg.LinAlgError):
                continue
            tests.append((z,inj))
            rows.append(dict(campaign=c,reference_bkjd=center,reference_cadence=anchor,
                             null_depth=nu["estimate"],null_z=nu["z"],**loc))
            if len(tests)>=96:
                break
        print("control count",c,len(tests),flush=True)
        events[c]=tests
    draws = min(len(v)for v in events.values())
    for i in range(draws):
        # Each campaign's randomly ordered list is sampled without replacement.
        pair = [events[c][i] for c in events]
        quiet = lin([b[0] for b in pair])
        injected = joined([b[1] for b in pair])
        rows.append(dict(campaign=0,reference_bkjd=np.nan,reference_cadence=i,
                         null_depth=quiet["estimate"], null_z=quiet["z"], **injected))
    b = pd.DataFrame(rows)
    b.to_csv(OUTER/"injections.csv",index=False)
    report = []
    for c,s in b.groupby("campaign"):
        m = direct_results[(direct_results.campaign==c)&(direct_results["case"]=="base")].iloc[0]
        report.append(dict(campaign=c, n=len(s), measured_depth=m.estimate,
                           measured_z=m.z, null_min=s.null_z.min(), null_max=s.null_z.max(),
                           injected_depth_median=s.estimate.median(), east=m.grid_east,north=m.grid_north,
                           median_east=s.grid_east.median(),median_north=s.grid_north.median(),
                           r=m.grid_r,r95=s.grid_r.quantile(.95), larger=(s.grid_r>=m.grid_r).sum(),
                           dchi=m.grid_target_delta,higher=(s.grid_target_delta>=m.grid_target_delta).sum()))
    r = pd.DataFrame(report)
    r.to_csv(OUTER/"injection_summary.csv",index=False)
    print(r.round(3).to_string(index=False),flush=True)


if __name__=="__main__":
    data = setup()
    basis = {c:make(c)for c in data}
    profiles = targets()
    result = direct(data, basis, profiles)
    bank(data, basis, profiles, result)
