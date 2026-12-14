"""Secondary, discovery-only consistency tests for both polarities.

These diagnostics use the same visit as the initial search and are not a new
statistical detection. Predicted timing scatter is an optimistic linearization,
used solely to plan a possible future registration.
"""
import sys
import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle
from scipy.spatial import cKDTree
from singlefold_data import authorize,roster,inputs
from singlefold_search import save
from singlefold_kernel import CAD,phase,shape
from precision_stress import fit,aggregate,epochs
from search import mad
from summarize_singlefold import get


def modes(fc,ss):
    c,t,f,s,gap,q=fc[0]
    for model in ('base','zero','buffer','quadratic','narrow','opposite','third'):
        good=np.ones(len(t),bool)
        if model in ('zero','buffer'):good&=q==0
        if model=='buffer' and len(gap):
            good&=cKDTree(gap[:,None]).query(t[:,None],workers=1)[0]>1.15*CAD
        yield 'FCOR',model,t[good],f[good],s
        if model not in ('zero','buffer'):
            yield 'SFF',model,*ss[0][1:]


def rotation(fc):
    c,t,f,s,gaps,q=fc[0]
    good=q==0
    if sum(good)<300:return {}
    y=f[good]-np.median(f[good]);w=5.*mad(y)
    ls=LombScargle(t[good],np.clip(y,-w,w))
    freq,pow=ls.autopower(minimum_frequency=1./min(50.,.5*np.ptp(t)),maximum_frequency=8.,
                          samples_per_peak=12,method='fast')
    i=np.argmax(pow)
    return dict(rotation=1./freq[i],power=pow[i],scatter=mad(y),white=s)


def precision(t,s,ep,p,d,depth,camp):
    # Approximate the local timing information after removing separate
    # linear baselines, with fixed depth, duration and ingress.
    info=np.zeros((2,2))
    step=1.e-5
    for k in epochs(t,ep,p):
        dt=t-(ep+k*p);x=dt[np.abs(dt)<max(.24,3.*d)]
        if len(x)<8:continue
        slope=depth*(shape(x+step,d)-shape(x-step,d))/(2.*step*s)
        B=np.column_stack([np.ones_like(x),x/d])
        r=slope-B@np.linalg.lstsq(B,slope,rcond=None)[0]
        info+=(r@r)*np.outer([1.,k],[1.,k])
    if np.linalg.det(info)<1.e-10:return {}
    cov=np.linalg.inv(info)
    near={16:3303.,17:3405.,18:3490.}[camp]
    j=int(np.rint((near-ep)/p))
    h=np.array([1.,j])
    width=np.sqrt(h@cov@h)
    return dict(optimistic_ep_err_d=np.sqrt(cov[0,0]),optimistic_p_err_d=np.sqrt(cov[1,1]),
                projected_cycle=j,projected_width_hr=24.*width,projected_durations=width/d)


def local(r,v,fc,ss):
    result=[];events=[]
    for src,model,t,f,s in modes(fc,ss):
        ep=v['first']+.5*v.p*(model=='opposite')
        p=v.p/(3. if model=='third'else 1.)
        degree=2 if model=='quadratic'else 1
        extent=4. if degree==2 else 2. if model=='narrow'else 3.
        rows=[]
        key=dict(epic=r.epic,sign=v.sign,p=v.p,first=v['first'],duration=v.d,source=src,model=model)
        for k in (epochs(t,ep,p) if len(t)>12 else ()):
            if model=='third' and k%3==0:continue
            a=fit(t,f,s,ep+k*p,v.d,v.sign,degree,extent)
            if a is not None:rows.append(dict(cycle=k,**a))
        result.append(dict(**key,**aggregate(rows)))
        events.extend(dict(**key,**a)for a in rows)
    return result,events


def summary(r,v,rows,rot,fc):
    stat={(d['source'],d['model']):d for d in rows}
    z={src+'_'+mode:a.get('z',np.nan)for (src,mode),a in stat.items()}
    key=dict(epic=r.epic,tid=r.tid,sign=v.sign,first=v['first'],p=v.p,d=v.d,rank=v.rank_score,
             rp=v.rp,flux=v.flux,guard=v.guard,drop=v['drop'],**z,**rot)
    f=stat['FCOR','base'];s=stat['SFF','base']
    for name in ('n','drop','odd_even','worst','rms','extreme','clipped'):
        for src,one in [('fc',f),('sff',s)]:key[src+'_'+name]=one.get(name,np.nan)
    key.update(precision(fc[0][1],fc[0][3],v['first'],v.p,v.d,v.FCOR_depth,r.test[0]))
    return key


def run():
    leaders=get('leaders')
    if not len(leaders):return
    stats=[];events=[];records=[]
    for e,a in leaders.groupby('epic'):
        r=roster()[int(e)]
        _,fc,ss,_=inputs(int(e),r.train[0])
        rot=rotation(fc)
        for _,v in a.iterrows():
            y,z=local(r,v,fc,ss)
            stats.extend(y);events.extend(z)
            records.append(summary(r,v,y,rot,fc))
    save('sensitivity',records)
    save('variants',stats)
    save('variant_events',events)


if __name__=='__main__':
    authorize(sys.argv[1]);run()
