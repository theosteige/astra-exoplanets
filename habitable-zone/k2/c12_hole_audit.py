"""Descriptive sampling-gap diagnostic. Only previously exposed arms are eligible."""
import json
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from c12_mock import EPIC,authorize,SEAL,masked
from c12_predictive import TREF,BASE,forecasts,templates,CAD,mad,win,precision
from block19_catalog import emit,pin,sha

DEST=BASE/'arm_diagnostics'
ANCHOR=np.array([2910.1677197597,2925.8888997807,2973.0524398436])


def profile():
    grid=np.linspace(-.145,.145,5801)
    f=forecasts(stride=8)
    model=sum(w*np.mean(templates(grid,g,TREF)*g.h[:,None],axis=0)
              for g,w in zip(f.common,f.wc))
    depth=sum(w*np.mean(g.h)for g,w in zip(f.common,f.wc))
    return grid,model/depth,np.trapezoid(model/depth,x=grid)


def measure(t,y,sigma,affected,c,prof):
    w=win(t,y,sigma,c,.172,1,2.70)
    if w is None:return
    xx,h0,area=prof
    ix=np.searchsorted(t,w.x+c-.1*CAD)
    assert np.max(abs(t[ix]-w.x-c))<1.e-7
    marked=np.flatnonzero(affected[ix])
    h=np.interp(w.x,xx,h0,left=0.,right=0.)
    core=h>.08
    if h.sum()<.05:return
    result=dict(center=c,n=int(core.sum()),adjacent=int(sum(core[marked])),coverage=h.sum()*CAD/area,
                gap_weight=h[marked].sum()/h.sum(),white=w.sig,red=w.red)
    for tag,extra in [('full',0.),('soft',3.*w.sig**2),('hard',np.inf)]:
        k=w.K if not extra else precision(w.K,marked,extra)
        den=h@k@h;num=-h@k@w.y
        result[tag+'_z']=num/np.sqrt(den)if den>1.e-15 else 0.
        result[tag+'_info']=den
    return result


def find_peaks(trials,score):
    # Cluster threshold exceedances by a 0.15 d exclusion around a stronger peak.
    peaks=[]
    for v in trials.loc[abs(trials[score])>=2.5].sort_values(score,key=lambda a:abs(a),ascending=False).itertuples():
        if all(abs(v.center-u.center)>.15 for u in peaks):peaks.append(v)
    return pd.DataFrame([dict(center=v.center,arm=v.arm,adjacent=v.adjacent,gap_weight=v.gap_weight,
                   coverage=v.coverage,full=v.full_z,soft=v.soft_z,hard=v.hard_z,
                   criterion=score,score=getattr(v,score))for v in peaks])


def audit():
    authorize(SEAL)
    inventory,blocks=masked(EPIC)
    assert inventory['left']==2933.581411864 and inventory['right']==2952.581411864
    prof=profile();scans=[];targets=[]
    for label,(t,y)in zip('LR',blocks):
        miss=np.diff(t)>CAD*1.5
        sigma=max(8.,mad(np.diff(y)[~miss])/np.sqrt(2.))
        gap=np.r_[miss,False]|np.r_[False,miss]
        for center in ANCHOR[(ANCHOR>min(t))&(ANCHOR<max(t))]:
            hit=measure(t,y,sigma,gap,center,prof)
            targets.append(dict(arm=label,**hit))
        for c in np.arange(t.min(),t.max(),CAD/2):
            if min(abs(c-ANCHOR))<.50:continue
            row=measure(t,y,sigma,gap,c,prof)
            if row is not None:scans.append(dict(arm=label,**row))
    arr=pd.DataFrame(scans);target=pd.DataFrame(targets)
    assert len(target)==3 and all(target.adjacent>=1)
    ok=arr[(arr.n>=3)&(arr.coverage>=.55)]
    summary=[];peaks=[]
    for k in ('full_z','soft_z','hard_z'):
        pk=find_peaks(ok,k);peaks.append(pk)
        for label in ('L','R','both'):
            for near in (False,True):
                subset=ok[(ok.adjacent>0)==near];out=pk[(pk.adjacent>0)==near]
                if label!='both':
                    subset=subset[subset.arm==label];out=out[out.arm==label]
                v=subset[k];r=dict(model=k,arm=label,adjacent=near,slots=len(subset),median=v.median(),
                     robust_scale=mad(v),maximum_fade=v.max(),maximum_bright=-v.min())
                for level in (3,4,5):
                    r['peaks_dim_'+str(level)]=int((out.score>=level).sum())
                    r['peaks_bright_'+str(level)]=int((out.score<=-level).sum())
                summary.append(r)
    summary=pd.DataFrame(summary)
    data=[('anchors',target),('phase',arr),('peaks',pd.concat(peaks,ignore_index=True)),('summary',summary)]
    files={}
    for name,v in data:
        p=DEST/(name+('.csv.gz'if name=='phase'else '.csv'));emit(p,v);files[str(p)]=sha(p.read_bytes())
    print(target.round(4).to_string(index=False));print(summary[summary.arm=='both'].round(3).to_string(index=False))
    return files


if __name__=='__main__':audit()
