"""Two target forecasts from frozen K2 summaries. No photometry or visit metadata."""
from pathlib import Path
from functools import lru_cache
import json,sys,math
from types import SimpleNamespace as NS
import numpy as np
import pandas as pd
from scipy.stats import qmc
from scipy.special import ndtri
from deep_catalog import R,F,sha
from anchored_catalog import O,G,FOCAL,emit,pin
from search import CAD
from imaged_power import bkjd
from joint import shape
from acquire import D
ROOT=D/'returnpair';OUT=Path('findings/returnpair')
TRIALS=('211401870_dip1','212005981_dip2')
ANCHOR='0b7d6cd9a751ff46a57975313dd06b29d898d99a033138ccda5c3315aec25e74'
NOTES='52e3d6205178522ad1320e2d5caee306da27057f54bb5ce6b4f3397dd3d3a309'
N=256
WINDOW=tuple(map(bkjd,json.loads(Path('design/fill/model.json').read_bytes())['k2_calendar']['16']))
@lru_cache()
def data():
    assert WINDOW==(3261.5,3341.5)
    assert sha((G/'registration.json').read_bytes())==ANCHOR and sha((O/'sha256.json').read_bytes())==NOTES
    for p,h in json.loads((O/'sha256.json').read_bytes()).items():assert sha(Path(p).read_bytes())==h
    q=pd.read_csv(G/'clocks.csv')
    v=pd.read_csv(O/'fixed.csv')
    w=pd.read_csv(O/'windows.csv.gz')
    y=pd.read_csv(O/'conditioning.csv')
    a=pd.read_csv(R/'sample.csv')
    for e in FOCAL:
        b=a[a.epic.eq(e)]
        assert b.train.item()=='5 18'and b.test.item()==16
    assert v.query('role=="primary" and sign==1').accepted.all()and len(v)==56
    assert pd.read_csv(O/'verdict.csv').review.all()
    return q,v,w,y,a
def centers(q,interval=WINDOW):
    lo,hi=interval
    for j in range(math.ceil((lo-q.epoch)/q.period),math.floor((hi-q.epoch)/q.period)+1):
        yield j,q.epoch+j*q.period
def pair(q,extra=1.):
    # Clocks stay at the pre-existing values. No timing refit or peak movement.
    a,b,w,_,_=data()
    ev=w[(w.key==q.key)&(w.sign==q.sign)].copy()
    tested=b[(b.key==q.key)&(b.sign==q.sign)].iloc[0]
    if not tested.accepted or q.depth<=0 or len(ev)<3 or set(ev.campaign)!={5,18}:return None
    # Approximate fixed-clock timing precision, scaled conservatively.
    sig=np.maximum(.25,q.depth/ev.error.to_numpy())
    width=np.hypot(max(.028*q.duration,.16*CAD),np.sqrt(CAD*q.duration/2.)/sig)
    X=np.column_stack([np.ones(len(ev)),ev.cycle.to_numpy()])
    cov=1.20**2*np.linalg.inv(X.T@(X/width[:,None]**2))
    cov[0,0]+=(3./1440.)**2
    seed=int(sha(q.key.encode())[:8],16)
    u=qmc.Sobol(5,scramble=True,seed=seed).random_base2(7)
    z=ndtri(np.vstack((u,1.-u)))
    assert len(z)==N
    dt=extra*z[:,:2]@np.linalg.cholesky(cov).T
    p=q.period+dt[:,1];e=q.epoch+dt[:,0]
    d=q.duration*np.exp(np.clip(.17*z[:,2],-.42,.42))
    f=np.clip(.135+.052*z[:,3],.035,.33)
    # A modest selection shrinkage and uncertainty, not a physical radius prior.
    depth=q.depth*.90*np.exp(np.clip(.29*z[:,4],-.8,.8))
    return np.column_stack((e,p,d,f,depth))
@lru_cache()
def read_draws():
    a=pd.read_csv(ROOT/'draws.csv.gz')
    return {k:v[['epoch_bkjd','period_d','duration_d','ingress_fraction','depth_ppm']].to_numpy()for k,v in a.groupby('key')}
def make():
    q,v,w,y,stars=data()
    forecasts=[];summary=[];draws=[]
    for r in q[q.epic.isin(FOCAL)].itertuples():
        post=pair(r)
        use=r.key in TRIALS
        star=stars[stars.epic==r.epic].iloc[0]
        use_type='primary'if use else ('veto'if post is not None else 'inactive')
        yy=y[y.key.eq(r.key)]
        sci=(r.sign==1)
        summary.append(dict(key=r.key,epic=r.epic,tid=star.tid,role=use_type,sign=r.sign,period_d=r.period,epoch_bkjd=r.epoch,
            duration_d=r.duration,depth_ppm=r.depth,radius_proxy=star.r*109.076*math.sqrt(max(r.depth,0.)/1.e6),nominal_flux=star.lum/(star.mass**(2./3.)*(r.period/365.256)**(4./3.)),
            prv=star.prv,prg=star.prg,pmg=star.pmg,pem=star.pem,expected_windows=len(list(centers(r))),old_score=r.old,earlier_screen=r.screen,
            period_std=np.std(post[:,1])if post is not None else np.nan,fcor_ppm=yy.fcor.median(),sff_ppm=yy.sff.median()))
        for n,t in centers(r):
            err=np.nan if post is None else np.std(post[:,0]+n*post[:,1])
            forecasts.append(dict(key=r.key,epic=r.epic,role=use_type,sign=r.sign,cycle=n,bkjd=t,bjd_tdb=t+2454833.,
                                  duration_d=r.duration,period_d=r.period,sigma_t_d=err,pad_d=min(t-WINDOW[0],WINDOW[1]-t)))
        if post is not None:
            zz=pd.DataFrame(post,columns='epoch_bkjd period_d duration_d ingress_fraction depth_ppm'.split())
            zz.insert(0,'key',r.key);draws.append(zz)
    forecast=pd.DataFrame(forecasts);summ=pd.DataFrame(summary)
    assert set(summ[summ.role.eq('primary')].key)==set(TRIALS)
    assert forecast.query('role=="primary"').groupby('key').size().to_dict()==dict(zip(TRIALS,[4,5]))
    emit(ROOT/'predictions.csv',forecast);emit(ROOT/'alternatives.csv',summ)
    emit(ROOT/'draws.csv.gz',pd.concat(draws,ignore_index=True))
    print(forecast.query('role=="primary"')[['key','cycle','bkjd','duration_d','sigma_t_d','pad_d']].round(6).to_string(index=False))
    return summ
def expected(q,draws):
    # Static sensitivity model. Random long-cadence phase, no live timestamps.
    ns=8192
    rng=np.random.default_rng(int(q.epic))
    v=draws[rng.integers(0,len(draws),ns)]
    prior=rng.random(ns)*CAD
    times=np.arange(-9,10)*CAD
    common=np.exp(.28*rng.standard_normal(ns))
    for label,noise,keep,missing,shrink in [('nominal',1.,.922,.048,1.),('stress',1.45,.85,.12,.78)]:
        total=np.zeros(ns);count=np.zeros(ns);sensitive=np.zeros(ns);coverage=np.zeros(ns);out=[]
        for j,t in centers(NS(epoch=q.epoch_bkjd,period=q.period_d)):
            offset=prior-np.remainder(t-3261.5,CAD)
            x=offset[:,None]+times[None,:]
            delay=v[:,0]+j*v[:,1]-t
            h=shape(x-delay[:,None],v[:,2,None],v[:,3,None])
            accepted=(rng.random(h.shape)<keep)&(rng.random((ns,1))>missing)
            available=(h*accepted).sum(axis=1)*CAD/(v[:,2]*(1.-v[:,3]))
            usable=(available>=.5)&(((h>.10)&accepted).sum(axis=1)>=2)
            # 12% red-noise and baseline loss plus a nominal local projection.
            z=v[:,4]*shrink*np.sqrt(np.maximum(0.,(h*h*accepted).sum(axis=1)-np.square((h*accepted).sum(axis=1))/max(15.,6.*q.duration_d/CAD)))/(q.fcor_ppm*common*1.12*noise)
            total+=z*z*usable;count+=usable;sensitive+=(usable&(z>=1.10));coverage+=available
        score=np.sqrt(total)
        out.append(dict(epic=q.epic,key=q.key,stress=label,samples=ns,geometric=q.expected_windows,atleast2=np.mean(count>=2),
             two_sensitive=np.mean(sensitive>=2),events_mean=count.mean(),z16=np.quantile(score,.16),z50=np.median(score),z84=np.quantile(score,.84),
             z35_two=np.mean((score>=3.5)&(sensitive>=2)),z5_two=np.mean((score>=5.)&(sensitive>=2))))
        yield out[-1]
def main():
    summ=make()
    a=pd.DataFrame([k for q in summ.query('role=="primary"').itertuples()for k in expected(q,read_draws()[q.key])])
    emit(ROOT/'opportunity.csv',a);print(a.round(3).to_string(index=False))
if __name__=='__main__':main()
