"""Predict the EPIC 211636079 calendar from its spent C5 discovery, before any return experiment."""
import sys
sys.path.insert(0,'design/interlock/imports')
from pathlib import Path
import json,gzip
from types import SimpleNamespace as NS
import numpy as np,pandas as pd
from scipy.special import logsumexp
from clock_stress import (audit,authorize,LOCK,roster,channels,open_one,duration0,build,protection,
                          CAD,projection,centers,trapezoid,bf,mom,quant,emit,DURATION)
from acquire import sha
from nearby_catalog import pin
R=Path('design/repeat079')
S=Path('findings/clock_stress')
T=211636079
EPOCH=2308.92204964
PERIOD=21.795672568111
DUR=.068071132224637
DEPTH=2073.7634800747
CAD5=.02043348
PIVOT=52
MID=EPOCH+PERIOD*PIVOT
SEED=21163607918
SCALE=1.35
def prior():
    assert sha((S/'sha256.json').read_bytes())=='59648d797488ec143422e21d877d095bb5e36d9c2495116f28281bd4d08aedca'
    for p,h in json.loads((S/'sha256.json').read_bytes()).items():assert sha(Path(p).read_bytes())==h
    audit();authorize(LOCK)
    r=roster()[T];assert r.train==(5,)and r.test==(18,) and r.role=='discovery'
    a=channels(open_one(T,5));assert a.clean is not None
    v=dict(period=PERIOD,epoch=EPOCH,sign=1,duration=DUR)
    d0=duration0(r,v);s=build(a.clean,protect=protection(a,r,v))
    t=s.t;span=np.ptp(t);tref=.5*(t[0]+t[-1])
    assert t.min()>2300. and t.max()<2385. and CAD==CAD5
    assert len(a.marked)==0
    # Uniform rectangular grid in reference time at the center of C5
    # and absolute time of cycle 52. Jacobian relative to the original
    # linear shift + drift parameterization is constant across this grid.
    u=np.linspace(.002,.975,41)
    f=(np.arange(-192,193)*CAD/3.)
    o=np.linspace(-.5,.5,25)
    shift,width,frac=np.meshgrid(f,DURATION,o,indexing='ij')
    shape=shift.shape
    shift,width,frac=[x.ravel()for x in (shift,width,frac)]
    dr=(shift/d0-frac)*span/(MID-tref)
    p=PERIOD*(1.+d0*dr/span)
    e=EPOCH+d0*(frac+dr*(EPOCH-tref)/span)
    d=d0*width
    assert max(abs(e+PIVOT*p-MID-shift))<1.e-9
    w=logsumexp(-.5*(np.log(width[:,None]/np.sqrt(1.-u*u))/.18)**2,axis=-1)-np.log(width)
    w-=.5*(frac/.24)**2+.5*(dr/.38)**2
    valid=abs(dr)<=.70
    deg=2;A=np.zeros(len(w));B=A.copy();n=np.zeros(len(w),int)
    for j,tc in centers(t,PERIOD,EPOCH):
        assert j in range(4)
        wing=max(.275,d0*3.95)
        k=abs(t-tc)<wing
        x=t[k]-tc
        assert len(x)>=14 and min(sum(x<-1.33*d0-CAD),sum(x>1.33*d0+CAD))>=3
        Q=projection(x,s.sig,max(0.,s.rho),degree=deg)
        # Evaluate D on the exact correlated reference-offset-period cells.
        for i in range(0,len(w),4096):
            b=slice(i,i+4096)
            h=trapezoid(t[k,None]-e[b]-j*p[b],d[b])
            ai=np.maximum(0.,np.sum((Q@h)*h,axis=0))
            bi=h.T@(Q@(-s.y[k]))
            A[b]+=ai;B[b]+=bi
            n[b]+=((h.sum(axis=0)*CAD/(d[b]*.865)>=.63)&((h>.025).sum(axis=0)>=2)&(ai>1.e-15))
    scale=np.clip((1250./(109.076*r.r))**2,1250.,9000.)
    valid&=n>=3
    w=np.where(valid,w,-np.inf)
    w=w-logsumexp(w)
    # Use a broad timing and depth distribution for transfer. Sum over the
    # unresolved C5 reference coordinate at fixed return midpoint and width.
    def likelihood(inflation):
        ll=w+bf(A/inflation**2,B/inflation**2,scale)
        return np.exp(ll-logsumexp(ll))
    wt=likelihood(SCALE);wt0=likelihood(1.)
    post=A/SCALE**2+scale**-2
    mean=B/SCALE**2/post
    sd=post**-.5
    # Keep the exact D cells for the transfer likelihood. At campaign 18
    # the maximum timing error from collapsing reference coordinates is
    # bounded by half a C5 width divided by approximately 50 cycles.
    late=shape[0]*shape[1]
    time=np.repeat(f,len(DURATION));duration=np.tile(DURATION*d0,len(f))
    P=PERIOD*(1.+time/(MID-tref))
    E=MID+time-PIVOT*P
    assert np.max(abs(p-np.repeat(P,len(o))))<.05*CAD
    def flat(x):return x.reshape(late,len(o))
    index=np.arange(late)
    compressed=pd.DataFrame(dict(index=index,dt=time,period=P,epoch=E,duration=duration,
        prob=flat(wt).sum(axis=1),core=flat(wt0).sum(axis=1)))
    mask=compressed.prob>1.e-10
    kept=compressed[mask].copy()
    assert 1.-kept.prob.sum()<1.e-6
    emit(R/'timing.csv.gz',kept)
    exact=pd.DataFrame(dict(index=np.repeat(index,len(o)),slot=np.tile(np.arange(len(o)),late),post_mean=mean,post_sd=sd,
        epoch=e,period=p,duration=d,weight=wt,nominal=wt0,n=n))
    exact=exact[exact['index'].isin(kept['index'])&exact.weight.gt(0.)]
    emit(R/'conditional.csv.gz',exact)
    summary=[]
    for metric,x in [('period',p),('duration',d),('epoch',e)]+[(str(j),e+j*p)for j in (51,51.5,52,52.5,53)]:
        for name,prob in [('primary',wt),('nominal',wt0)]:
            m,b=mom(x,prob)
            l2,l,h,z,z2=quant(x,prob)
            summary.append(dict(model=name,metric=metric,mean=m,sigma=b,lower95=l2,lower68=l,median=h,
                     upper68=z,upper95=z2,retained=kept.prob.sum(),max_slip_seconds=max(abs(p-np.repeat(P,len(o))))*86400.))
    emit(R/'forecast.csv',pd.DataFrame(summary))
    return exact
def simulate_design(q):
    meta=pd.read_csv(R/'passages.csv');meta=meta[meta.role!='known']
    assert len(meta)==35 and meta.epic.is_unique
    rng=np.random.default_rng(SEED)
    V=q.weight.to_numpy();V=V/V.sum()
    experiments=[]
    # Each of the first two epochs samples a random stratum in the C5 posterior
    # CDF, shifted by half its range for the second draw. Fixed nominal amplitudes
    # stay separate from the detection-noise and transfer stress cases.
    for r in meta.sort_values('epic').itertuples():
        u=rng.random()
        for rep in range(2):
            h=q.iloc[np.searchsorted(np.cumsum(V),(u+.5*rep)%1.)]
            for kind,dep in [('core',DEPTH),('attenuated',DEPTH*.75),('impulse',DEPTH)]:
                for sg in (1,-1):
                    experiments.append(dict(epic=r.epic,rep=rep,kind=kind,sign=sg,depth=dep,index=int(h['index']),slot=int(h.slot),period=h.period,epoch=h.epoch,duration=h.duration))
    emit(R/'experiments.csv',pd.DataFrame(experiments))
if __name__=='__main__':
    assert sys.argv[1:]==['--discovery-only']
    simulate_design(prior())
