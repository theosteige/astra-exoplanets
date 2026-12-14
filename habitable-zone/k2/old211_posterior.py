"""Conditional timing sensitivities for the older, previously reported event.

This code treats the 0, 13 and 15 cycle assignments as given. The priors
depend on the exploratory event selections. No validation probability.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import ndtri, ndtr, logsumexp
from scipy.stats import qmc

from cadence_211904757 import shape, compressed
from old211_pixels import OUTER

PRIOR0 = np.array([2318.235,3453.215,.05,.02,-.105])
RANGE = np.array([.15,.15,.19,.47,.21])
MAX_D = 6000.
NAMES = ["epoch_bkjd","period_d","duration_d","ingress_fraction","depth_ppm",
         "tc16_bkjd","tc18_bkjd","middle_offset_min"]
MIX = np.array([.125,.625,.25])
SCENARIOS = [
    ("fcor","FCOR",False,False,False,False),
    ("stress","FCOR",True,False,False,False),
    ("omit263","FCOR",True,True,False,False),
    ("guard","FCOR",True,True,True,False),
    ("free_middle","FCOR",True,False,False,True),
    ("free_without263","FCOR",True,True,False,True),
    ("small_aperture","ROLL_m",True,False,False,False),
    ("small_free","ROLL_m",True,False,False,True),
    ("sff","K2SFF",True,True,False,False),
    ("pdc","PDC",True,False,False,False),
]


def inputs(source, stress, omit, reset):
    d = pd.read_csv(OUTER / ("FCOR_cadences.csv" if source=="FCOR" else "all_reduction_cadences.csv.gz"))
    d = d[d.source==source]
    if omit:
        d = d[d.cadence!=156263]
    if reset:
        d = d[d.reset_distance>1]
    x = []
    for n,d in d.groupby("cycle"):
        t = d.bkjd.to_numpy()
        y = d.raw_ppm.to_numpy()
        err = d.stress_error_ppm if stress else d.error_ppm
        v = np.diag(err.to_numpy()**-2)
        X = np.column_stack([np.ones(len(t)),d.xline])
        W = v-v@X@np.linalg.inv(X.T@v@X)@X.T@v
        x.append((n,t,W,W@y))
    return x


def columns(unit):
    row = unit*RANGE[:unit.shape[1]]+PRIOR0[:unit.shape[1]]
    t0,t15,d,g = row[:,:4].T
    delta = row[:,4] if row.shape[1]>4 else np.zeros(len(t0))
    p = (t15-t0)/15.
    t13 = t0 + 13.*p + delta
    return t0,p,d,g,t13,t15,delta*1440.


def likelihood(windows, unit):
    n = len(unit)
    good = (unit>=0).all(axis=1)&(unit<=1).all(axis=1)
    out = np.full((n,3),-np.inf)
    ids = np.flatnonzero(good)
    for ix in np.array_split(ids,max(1,int(np.ceil(len(ids)/2048)))):
        t0,p,d,g,t13,t15,offset = columns(unit[ix])
        A=np.zeros(len(ix))
        B=np.zeros(len(ix))
        for j,t,W,Wy in windows:
            tc={0:t0,13:t13,15:t15}[int(j)]
            h=shape(t[None,:]-tc[:,None],d[:,None],g[:,None])
            A+=np.sum((h@W)*h,axis=1)
            B-=h@Wy
        sigma=np.maximum(1.e-14,A)**-.5
        mean=B*sigma**2
        norm=ndtr((MAX_D-mean)/sigma)-ndtr(-mean/sigma)
        loglike=.5*B*mean+np.log(sigma)+np.log(np.maximum(norm,1.e-300))
        loglike[norm<1.e-12]=-np.inf
        out[ix]=np.column_stack([loglike,mean,sigma])
    return out


def draw(windows, ndim, seed):
    # One exploratory Sobol scan, then a broad Gaussian-mixture importance
    # proposal over the preselected box, with an exact density correction.
    initial=qmc.Sobol(ndim,scramble=True,seed=seed).random_base2(15)
    loglike=likelihood(windows,initial)[:,0]
    w=np.exp(loglike-logsumexp(loglike))
    m=w@initial
    x=initial-m
    V=x.T@(x*w[:,None])
    V+=np.diag(np.maximum(np.diag(V)*.15,.0015))
    L=np.linalg.cholesky(V)
    sample=qmc.Sobol(ndim+1,scramble=True,seed=seed+1).random_base2(16)
    u=sample[:,1:].copy()
    choice=np.searchsorted(MIX.cumsum(),sample[:,0])
    for i,factor in [(1,1.3),(2,2.7)]:
        k=choice==i
        u[k]=m+ndtri(np.clip(u[k],1.e-12,1.-1.e-12))@L.T*factor
    stats=likelihood(windows,u)
    r2=np.sum(((u-m)@np.linalg.inv(L.T))**2,axis=1)
    lg=-.5*ndim*np.log(2.*np.pi)-np.log(np.diag(L)).sum()
    den=np.full(len(u),MIX[0])
    for i,factor in [(1,1.3),(2,2.7)]:
        den+=MIX[i]*np.exp(lg-ndim*np.log(factor)-.5*r2/factor**2)
    logweight=stats[:,0]-np.log(den)
    prob=np.exp(logweight-logsumexp(logweight))
    ess=1./(prob@prob)
    rng=np.random.default_rng(seed+2)
    ix=rng.choice(len(u),size=8192,p=prob)
    t0,p,d,g,t13,t15,ot=columns(u[ix])
    m,s=stats[ix,1:].T
    low,high=ndtr(-m/s),ndtr((MAX_D-m)/s)
    depths=m+s*ndtri(low+(high-low)*rng.random(len(ix)))
    draws=np.column_stack([t0,p,d,g,depths,t13,t15,ot])
    return draws,ess


def main():
    rows=[]
    for i,(name,method,stress,omit,reset,free) in enumerate(SCENARIOS):
        windows=inputs(method,stress,omit,reset)
        out=[]
        ess=[]
        for j in range(2):
            v,n=draw(windows,5 if free else 4, 211904757 + 100*i + 10*j)
            out.append(v)
            ess.append(n)
        q=np.vstack(out)
        med=np.array([np.median(v,axis=0) for v in out])
        for k,param in enumerate(NAMES):
            vals=np.percentile(q[:,k],[2.5,16,50,84,97.5])
            rows.append(dict(model=name,source=method,parameter=param,ess1=ess[0],ess2=ess[1],
                             median_gap=abs(med[0,k]-med[1,k]),p025=vals[0],p16=vals[1],
                             p50=vals[2],p84=vals[3],p975=vals[4]))
        if name in ("stress","omit263","free_middle"):
            f=pd.DataFrame(q[::4],columns=NAMES)
            f.to_csv(OUTER/(name+"_posterior.csv"),index=False)
        print(name, "ESS", np.round(ess).astype(int),
              "medians", np.round(np.median(q,axis=0),6),flush=True)
    pd.DataFrame(rows).to_csv(OUTER/"timing_models.csv",index=False)


if __name__=="__main__":
    main()
