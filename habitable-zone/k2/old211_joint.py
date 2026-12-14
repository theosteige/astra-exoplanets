"""Retrospective three-dimming timing hypothesis at EPIC 211904757.

Event centers were noticed after inspecting the sign-balanced comparison scan.
Their fitted likelihood is descriptive and carries no blind significance.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.special import ndtr
from scipy.stats import chi2

from cadence_211904757 import setup, local_predictions, shape, CAD, E, P
from export_211904757 import freeze
from single211_history import OUT

ANCHORS = {5:2318.31, 16:3301.97, 18:3453.28}
EPOCH = {5:0, 16:13, 18:15}
VARY = {5:0, 16:1, 18:2}
TSEED = ANCHORS[5]
PSEED = (ANCHORS[18]-TSEED)/15.
METHODS = ["FCOR","K2SFF","PDC","ROLL_m","PLD_m","PLD_w","ROLL_w"]


def sources():
    sigma, inflation = freeze()
    data = setup()
    table = {s:{} for s in METHODS}
    for c,a in data.items():
        t0 = ANCHORS[c]
        guard = a["ok"] & (abs(a["t"]-t0) < .36)
        ix = np.flatnonzero(guard)
        merged = {s:f[ix] for s,f in a["names"].items() if s in METHODS}
        merged.update(local_predictions(a,t0,ix))
        for method, y in merged.items():
            j = np.flatnonzero(np.isfinite(y))
            ii = ix[j]
            table[method][c] = pd.DataFrame(dict(
                campaign=c, cycle=EPOCH[c], method=method, cadence=a["cad"][ii], bkjd=a["t"][ii],
                flux_ppm=y[j], quality=a["quality"][ii], reset=a["prox"][ii], impulse=a["flare"][ii],
                error=sigma[c,method,0]["sd"]*inflation[c,method,False]))
    return table


def rows(input_data, mode="all"):
    tables = []
    for c, z in input_data.items():
        a = z.copy()
        if mode=="reset":
            a = a[a.reset > 1]
        if mode=="quiet" and c==16:
            a = a[a.bkjd<3302.121]
        if mode=="drop263":
            a = a[a.cadence!=156263]
        if mode=="qzero":
            a = a[a.quality==0]
        if mode=="short":
            a = a[abs(a.bkjd-ANCHORS[c]) < .25]
        tables.append(a)
    d = pd.concat(tables,ignore_index=True)
    return d


def solve(d, clock="shared", depth="shared", model="robust", fixed=None):
    t = d.bkjd.to_numpy()
    f = d.flux_ppm.to_numpy()
    noise = d.error.to_numpy()
    campaign = d.campaign.to_numpy()
    phases = np.array([EPOCH[c]for c in campaign]) / 15.
    k = np.array([VARY[c]for c in campaign])
    offsets = np.array([ANCHORS[c]for c in campaign])
    centers = np.array(list(ANCHORS.values()))
    x = (t-offsets)/.35
    base = np.zeros((len(t),6))
    for i in range(3):
        base[k==i, 2*i] = 1.
        base[k==i, 2*i+1] = x[k==i]
    b = np.linalg.lstsq(base, f, rcond=None)[0]
    n_time = 2 if clock=="shared" else 3
    n_depth = 1 if depth=="shared" else 3
    p0 = np.r_[np.zeros(n_time),.165,.30,np.full(n_depth,1.55),b*.001]
    lo = np.r_[np.full(n_time,-.11),.04,.025,np.full(n_depth,-.1),np.full(6,-2.e2)]
    hi = np.r_[np.full(n_time,.11),.26,.495,np.full(n_depth,6.),np.full(6,2.e2)]
    if fixed is not None:
        p0[:n_time+2] = fixed
    def prediction(p):
        if clock=="shared":
            tc = (centers[0]+p[0])*(1.-phases)+(centers[2]+p[1])*phases
        else:
            tc = (centers+p[:3])[k]
        h = shape(t-tc,p[n_time],p[n_time+1])
        amp = p[n_time+2] if n_depth==1 else p[n_time+2:n_time+5][k]
        return 1000.*(base@p[-6:]-amp*h)
    def resid(p):
        return (prediction(p)-f)/noise
    opts=dict(loss="cauchy" if model=="robust" else "linear", f_scale=2.,max_nfev=400)
    if fixed is not None:
        ns = n_time+2
        opt = least_squares(lambda v:resid(np.r_[fixed,v]),p0[ns:],bounds=(lo[ns:],hi[ns:]),**opts)
        p = np.r_[fixed,opt.x]
    else:
        opt = least_squares(resid,p0,bounds=(lo,hi),**opts)
        p = opt.x
    null = least_squares(lambda b:(base@b-f)/noise,b,**opts)
    if clock == "shared":
        time = np.array([centers[0]+p[0],(centers[0]+p[0])*2/15+(centers[2]+p[1])*13/15,centers[2]+p[1]])
    else:
        time = centers+p[:3]
    amp = p[n_time+2:n_time+2+n_depth]*1.e3
    if n_depth==1:
        amp = np.repeat(amp,3)
    statistic = 2*(null.cost-opt.cost)*(1.25 if model=="robust" else 1.)
    errors = resid(p)
    vals = dict(c5=time[0],c16=time[1],c18=time[2],period=(time[2]-time[0])/15.,
                c16_residual_min=1440*(time[1]-time[0]-(time[2]-time[0])*13/15.),duration=p[n_time],ingress=p[n_time+1],
                depth5=amp[0],depth16=amp[1],depth18=amp[2],improvement=statistic,chisq=sum(errors**2),n=len(t),
                loss=opt.cost,success=opt.success)
    z = d.copy()
    z["center"] = time[k]
    z["dt"] = z.bkjd-z.center
    z["baseline"] = (base@p[-6:])*1000.
    z["residual"] = z.flux_ppm-z.baseline
    z["fit"] = prediction(p)-z.baseline
    z["standardized"] = errors
    return vals,z,p


def main():
    table = sources()
    results, flux = [], []
    for method, data in table.items():
        for mode,clock,depth,loss in [("all","shared","shared","robust"),
                           ("all","shared","independent","robust"),("all","independent","independent","robust"),
                           ("quiet","shared","shared","robust"),("drop263","shared","shared","robust"),
                           ("reset","shared","shared","robust"),("short","shared","shared","robust"),
                           ("qzero","shared","shared","robust"),("all","shared","shared","gaussian")]:
            d = rows(data,mode)
            vals,series,params = solve(d,clock=clock,depth=depth,model=loss)
            tag = dict(source=method,mode=mode,clock=clock,amplitude=depth,likelihood=loss)
            if (mode,clock,depth,loss)==("all","shared","shared","robust"):
                flux.append(series)
            results.append(dict(**tag,**vals))
    result = pd.DataFrame(results)
    result.to_csv(OUT/"three_profiles.csv",index=False)
    pd.concat(flux).to_csv(OUT/"three_windows.csv",index=False)
    print(result.query("source=='FCOR' or (mode=='all' and clock=='shared' and amplitude=='shared' and likelihood=='robust')")[
        ["source","mode","clock","amplitude","likelihood","c5","c16","c18","period","c16_residual_min","duration","ingress","depth5","depth16","depth18","improvement"]].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
