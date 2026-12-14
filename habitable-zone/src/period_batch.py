"""Bulk discovery scans and true pre-filter injection tests. Requires the original cache root."""
import os,sys,time,json,io,shutil
import numpy as np, pandas as pd
from pathlib import Path
import period_grid as pg,coherent_plan as cp,whiten as wh,recovery
from coherent_plan import W,D,js,H,freeze,ROOT
PARAMS=dict(fracs=[.43,.61,.85,1.13,1.46],spacing=.35,cap=4.35,ntop=64)
SEED=182997301
CODE=['period_batch.py','period_grid.py','period_grid.cpp','recovery.py']
def source():
    return {k:H(ROOT/'src'/k)for k in CODE}
def sign():
    a=D/'discovery.json'
    cfg=dict(inputs=source(),parameters=PARAMS,seed=SEED,split=pg.BASE,
             policy='All seven known systems, all eligible cached discovery stars. No visit with reserved role. No threshold cuts interpreted as tests. Treat signs identically. D-only injected clocks condition on cadence and on three events in at least two sectors.')
    if not a.exists():freeze(a,js(dict(cfg,utc=cp.current())))
    k=json.loads(a.read_bytes());k.pop('utc')
    assert k==cfg
    return H(a)

def injected(r,data):
    rng=np.random.default_rng(SEED+r.tic)
    for k in range(80):
        p=np.exp(rng.uniform(np.log(r.prv*1.015),np.log(r.pem*.985)))
        t0=1400+p*rng.random()
        dur=r.td/24*(p/r.prg)**(1/3)*np.sqrt(1-rng.uniform(0,.80)**2)
        epochs=recovery.epochs(data,p,t0,dur)
        if len(epochs)>=3 and len({s for t,s in epochs})>=2:
            return (p,t0,dur)
    return None
def schedules(mode):
    a=pg.stars()
    if mode=='control':
        for r in a[a.check].itertuples(index=False):
            name,p,t0,dh=recovery.ACTUAL[r.tic]
            yield r,cp.read(r),None,(p,t0,dh/24,1,0)
    elif mode in ('scan','invert'):
        for r in a[a.wave=='cache'].itertuples(index=False):
            yield r,None,None,None
    elif mode=='inject':
        u=a[a.wave=='cache']
        high=u[u.rank16>=1.].sample(frac=1,random_state=SEED)
        low=u[u.rank16<1.].sample(frac=1,random_state=SEED+1)
        for z in [high,low]:
            i=0
            for r in z.itertuples(index=False):
                data=cp.read(r)
                clock=injected(r,data)
                if not clock:continue
                p,t0,dur=clock;rp=(1.,1.35,1.6,2.25)[i%4]
                for sgn in (1,-1):
                    amp=sgn*1.e6*(rp/(109.076*r.rad))**2
                    yield r,data,(p,t0,dur,amp),(p,t0,dur,sgn,rp)
                i+=1
                if i==16:break
    else:raise ValueError(mode)
def invert(data):
    return [(m,t,2*np.median(x)-x,2*np.median(s)-s,n) for m,t,x,s,n in data]

def match(v,truth,data):
    p,t0,d,sgn,rp=truth
    tc=np.array([t for t,s in recovery.epochs(data,p,t0,d)])
    a=v[v[:,0]==sgn]
    a=a[np.argsort(-a[:,4])]
    other=v[v[:,0]==-sgn]
    info=dict(period=p,t0=t0,hours=d*24,sign=sgn,rad=rp,visits=len(tc),
              best=float(a[0,1]) if len(a)else None,score=float(a[0,4])if len(a)else None,
              mirror=float(other[:,4].max())if len(other)else None,rank=0)
    if len(tc)<3:return info
    for i,y in enumerate(a,1):
        timing=abs(wh.delta(tc,y[1],y[2]))/d
        if abs(y[1]/p-1)<.003 and np.mean(timing<.50)>=.75:
            info.update(rank=i,match=float(y[4]),pfit=float(y[1]),err=float(np.median(timing)))
            break
    return info
def product(mode,tic,sign=1):
    return W/mode/(str(tic)+('_neg' if sign<0 else '')+'.npz')
def check(path,release,r):
    with np.load(path) as z:
        info=json.loads(z['meta'].tobytes())
        assert info['tic']==r.tic and info['config']==release and info['input']==r.hash
        assert z['v'].shape[1]==9 and np.isfinite(z['v']).all()
        return info,z['v']
def main(mode,a=0,b=1001):
    release=sign()
    if mode=='prepare':
        print(release);return
    pg.library()
    t0=time.perf_counter();last=0
    for ix,(r,data,inj,truth) in enumerate(schedules(mode)):
        if ix<a or ix>=b:continue
        out=product(mode,r.tic,truth[3] if truth else 1)
        if out.exists():
            check(out,release,r);continue
        if shutil.disk_usage('.').free<8*2**30:raise RuntimeError('free space')
        t1=time.perf_counter()
        if data is None:data=cp.read(r)
        parts=pg.prepare(r,invert(data)if mode=='invert'else data,inj)
        peaks,n,ntest=pg.coarse(r,parts,**PARAMS)
        info=dict(tic=r.tic,config=release,input=r.hash,phases=n,widths=ntest)
        if truth:info['diagnostic']=match(peaks,truth,data)
        assert peaks.shape[1]==9 and np.isfinite(peaks).all()
        buf=io.BytesIO()
        np.savez_compressed(buf,v=peaks,meta=np.frombuffer(js(info),'u1'))
        freeze(out,buf.getvalue())
        if truth or (ix-a)%5==0 or ix==b-1:
            print(mode,ix,r.tic,n,round(time.perf_counter()-t1,3),round(time.perf_counter()-t0,2),
                  tuple(round(max(peaks[peaks[:,0]==sgn,4],default=0.),2)for sgn in [1,-1]),
                  info.get('diagnostic',{}).get('rank','-'),flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    main(sys.argv[1],*map(int,sys.argv[2:]))

