"""Exploratory 75.665-day cadence export with fixed primary calibration.

This is a companion timing hypothesis for the previously reported single.
No target selection, rotation validation or other trial is reopened.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

from cadence_211904757 import setup, local_predictions, compressed, shape, scale, CAD
from old211_joint import sources, EPOCH
from old211_pixels import targets, OUTER
from single211_history import OUT
from export_211904757 import freeze

B = .35
GUARD = .116


def prepare(t,y,noise,center,duration,ramp):
    k = np.isfinite(t+y) & (abs(t-center) < B)
    dt = t-center
    design = np.column_stack([np.ones(len(t)),dt/B])
    h = shape(dt,duration,ramp)
    wing = k & (abs(dt)>GUARD)
    keep = wing.copy()
    for _ in range(4):
        if min(sum(keep & (dt < 0)),sum(keep & (dt > 0))) < 4:
            return
        q = design[keep]
        beta = np.linalg.lstsq(q,y[keep],rcond=None)[0]
        resid = y - design@beta
        new = wing & (abs(resid)<4.5*noise)
        if np.array_equal(new,keep):
            break
        keep = new
    if min(sum(keep & (dt<0)),sum(keep & (dt>0))) < 4:
        return
    live = keep | (k & ~wing)
    core = live & ~wing
    if sum(h[core]>.2)<2 or h[core].sum()*CAD/duration<.33:
        return
    out = design[keep]
    beta = np.linalg.lstsq(out,y[keep],rcond=None)[0]
    residual = y-design@beta
    cov = noise**2*np.linalg.inv(out.T@out)
    v = noise**2*np.eye(sum(core)) + design[core]@cov@design[core].T
    proj = np.linalg.solve(v,h[core])
    info = h[core]@proj
    depth = -(residual[core]@proj)/info
    err = info**-.5
    stats = dict(depth=depth,err=err,z=depth/err,wing=sum(keep),core=sum(core),
                 support=h[core].sum()*CAD/duration,clipped=int(sum(wing & ~keep)))
    return stats, live, core, h, residual, v


def calibration(data, sigma, profiles):
    results=[]
    for c,a in data.items():
        tc,d,g,_ = profiles[c]
        # Block historical and new events in training for all new controls.
        a["train"] &= abs(a["t"]-tc)>.45
        lo,hi=np.nanmin(a["t"]),np.nanmax(a["t"])
        for center in np.arange(lo+.38,hi-.38,.772):
            if min(abs(a["protected"]-center))<1. or abs(center-tc)<1.:
                continue
            ix = np.flatnonzero(a["ok"] & (abs(a["t"]-center)<B))
            if len(ix)<20:
                continue
            names={s:y[ix] for s,y in a["names"].items() if s!="K2phot"}
            names.update(local_predictions(a,center,ix))
            for method,y in names.items():
                value=prepare(a["t"][ix],y,sigma[c,method],center,d,g)
                if value is not None:
                    results.append(dict(campaign=c,source=method,center=center,**value[0]))
    frame=pd.DataFrame(results)
    compressed(frame,OUTER/"duration_controls.csv.gz")
    rows=[]
    factor={}
    for (c,method),x in frame.groupby(["campaign","source"]):
        z=x.z.to_numpy()
        mad=scale(z)
        q=np.quantile(abs(z),.682689)
        f=max(1.,mad,q)
        factor[c,method]=f
        rows.append(dict(campaign=c,source=method,n=len(z),median=np.median(z),mad=mad,
                         q68=q,q95=np.quantile(abs(z),.95),factor=f,
                         base_sigma=sigma[c,method],stress_sigma=sigma[c,method]*f))
    pd.DataFrame(rows).to_csv(OUTER/"duration_scales.csv",index=False)
    return factor


def main():
    noise,inf=freeze()
    sigma={(c,m):q["sd"]*inf[c,m,False] for (c,m,k),q in noise.items() if k==0}
    table=sources()
    profiles=targets()
    factor=calibration(setup(),sigma,profiles)
    retained=[]
    matrices=[]
    measurements=[]
    flag_rows=[]
    for method, d in table.items():
        for c,v in d.items():
            center,duration,ramp,_=profiles[c]
            f=factor[c,method]
            t=v.bkjd.to_numpy()
            y=v.flux_ppm.to_numpy()
            s=sigma[c,method]
            for mode in ("primary","omit263","reset","strict"):
                mask=np.ones(len(t),bool)
                if mode in ("omit263","strict"):
                    mask &= (v.cadence.to_numpy()!=156263)
                if mode in ("reset","strict"):
                    mask &= (v.reset.to_numpy()>1)
                r=prepare(t,np.where(mask,y,np.nan),s,center,duration,ramp)
                if r is None:
                    continue
                stats,live,core,h,resid,cov=r
                measurements.append(dict(source=method,campaign=c,cycle=EPOCH[c],mode=mode,
                                         factor=f,stress_err=stats["err"]*f,**stats))
                if mode!="primary":
                    continue
                x=(t-center)/B
                # Equivalent full linear fit and protected-only correlated fit.
                design=np.column_stack([np.ones(len(t)),x,-h])[live]
                assert abs(np.linalg.lstsq(design,y[live],rcond=None)[0][2]-stats["depth"])<1.e-5
                assert np.min(np.linalg.eigvalsh(cov))>0
                common=dict(campaign=c,cycle=EPOCH[c],source=method,tc_bkjd=center)
                for i in np.flatnonzero(abs(t-center)<B):
                    row=v.iloc[i]
                    flag_rows.append(dict(**common,cadence=int(row.cadence),bkjd=t[i],
                                          protected=bool(abs(t[i]-center)<=GUARD),retained=bool(live[i]),
                                          flag263=bool(int(row.cadence)==156263)))
                    if not live[i]:
                        continue
                    retained.append(dict(**common,cadence=int(row.cadence),bkjd=t[i],dt_d=t[i]-center,
                                         xline=x[i],wing=int(not core[i]),quality=int(row.quality),
                                         reset_distance=int(row.reset),impulse_distance=int(row.impulse),
                                         suspect_156263=int(int(row.cadence)==156263),shape=h[i],raw_ppm=y[i],
                                         baseline_ppm=y[i]-resid[i],residual_ppm=resid[i],error_ppm=s,
                                         stress_error_ppm=s*f,rel_flux=1.+resid[i]*1.e-6))
                seq=v.cadence.to_numpy()[core]
                for i,u in enumerate(seq):
                    for j,w in enumerate(seq):
                        matrices.append(dict(**common,cadence_i=u,cadence_j=w,cov_ppm2=cov[i,j],
                                             stress_cov_ppm2=cov[i,j]*f*f))
    all_rows=pd.DataFrame(retained)
    all_cov=pd.DataFrame(matrices)
    tab=pd.DataFrame(measurements)
    for table,name in [(all_rows,"cadences"),(all_cov,"covariance")]:
        fc=table[table.source=="FCOR"]
        assert set(fc.cycle)=={0,13,15}
        fc.to_csv(OUTER/("FCOR_"+name+".csv"),index=False)
        compressed(table,OUTER/("all_reduction_"+name+".csv.gz"))
    tab.to_csv(OUTER/"fixed_depths.csv",index=False)
    pd.DataFrame(flag_rows).to_csv(OUTER/"mask.csv",index=False)
    print(tab[(tab.source=="FCOR") | ((tab.source=="ROLL_m") & (tab["mode"]=="primary"))].round(2).to_string(index=False))


if __name__=="__main__":
    main()
