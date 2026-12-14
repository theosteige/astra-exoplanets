"""Pair independent K2 discovery-visit folds across integer cycle counts."""
from functools import lru_cache
import ctypes as ct
import os
from pathlib import Path
import subprocess
import numpy as np
from rescued_scan import base
from search import CAD,STEP,phase,mad
from joint import shape

FIELDS='rating period epoch duration sign z z5 z18 n n5 n18 drop chi odd peak weakest depth err cycles strong'.split()
WIDTHS=(.46,.68,.92,1.19,1.54)
PER_WIDTH=20


@lru_cache()
def kernel():
    file=Path(__file__).with_name('coherent.cpp')
    lib=Path('tmp/coherent.so').resolve()
    lib.parent.mkdir(exist_ok=True)
    # Always rebuild with the released source, independent of file mtimes.
    subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-Wall','-fPIC','-shared',
                    str(file),'-o',str(lib)],check=True)
    shared=ct.CDLL(str(lib))
    method=shared.fold_pairs
    v,i,x=ct.c_void_p,ct.c_int,ct.c_double
    method.argtypes=[v,i,x,v,i,x,x,x,x,x,i,v,v]
    method.restype=i
    method.filter=shared.broad_profile
    method.filter.argtypes=[v,v,i,x,x,i,x,x,x,v]
    method.filter.restype=i
    return method


def profile(series,camp,d):
    t=series[0]
    n=int(round(np.ptp(t)/STEP))+1
    t,y,sigma,_=series
    buf=np.zeros((n,4),float)
    result=kernel().filter(t.ctypes.data,y.ctypes.data,len(t),sigma,t[0],n,STEP,d,CAD,buf.ctypes.data)
    assert result==1
    depth,w,support,scatter=buf.T
    valid=w>0
    if valid.sum()<100:return
    width=max(.96,mad((depth*w)[valid]))
    w/=width*np.maximum(1.,scatter/1.34)
    z=w*depth
    i,j=0,len(z)
    values=np.zeros((n,2),float)
    ok=(w>0)&(support>.52)&(scatter<4.5)
    values[i:j,0]=np.where(ok,np.clip(z,-8.,8.),0.)
    values[i:j,1]=np.where(ok,w,0.)
    assert np.isfinite(values).all()
    return values,t[0]+.5*STEP*(n-1)


def same(a,b):
    short=min(a['duration'],b['duration'])
    return (abs(a['period']-b['period'])<.18*short and
            abs(phase(a['epoch'],b['period'],b['epoch']))<.56*short and
            abs(phase(a['epoch']+a['cycles']*a['period'],b['period'],b['epoch']))<.56*short)


def search(obs,r,testing=False):
    stars={c:base(*obs[c])for c in (5,18)}
    if any(s is None for s in stars.values()):return [],[]
    hits=[];diagnostic=[]
    for width in WIDTHS:
        d=max(1.50*CAD,width*r.dur_h/24.)
        lo=max(3.0,.87*r.prv,r.prg*(d*24/(1.40*r.dur_h))**3)
        hi=min(73.,1.09*r.pem,r.prg*(d*24/(.28*r.dur_h))**3)
        if testing:
            lo=2.10;hi=45.
        if lo>=hi:continue
        x,y=[profile(stars[c],c,d)for c in (5,18)]
        if x is None or y is None:continue
        u,tu=x;v,tv=y
        out=np.zeros((4*PER_WIDTH,len(FIELDS)),float);counts=np.zeros(3,float)
        status=kernel()(u.ctypes.data,len(u),tu,v.ctypes.data,len(v),tv,STEP,d,lo,hi,
                        PER_WIDTH,out.ctypes.data,counts.ctypes.data)
        if status!=1:raise ValueError('fold failure')
        diagnostic.append(dict(duration=d,lo=lo,hi=hi,tiles=int(counts[0]),pairs=int(counts[1]),
                               evaluated=int(counts[2]),retained=int(sum(out[:,0]>0))))
        for a in out[out[:,0]>0]:
            x=dict(zip(FIELDS,a));x['sign']=int(x['sign'])
            p=x['period']
            x['ratio']=d*24./r.dur_h/(p/r.prg)**(1./3.)
            x['flux']=r.lum/((p/365.256)**(4./3.)*r.mass**(2./3.))
            x['radius']=r.r*109.076*np.sqrt(x['depth']*1.e-6)
            hits.append(x)
    selected=[]
    for sign in (1,-1):
        for two in (False,True):
            top=[]
            for a in sorted(hits,key=lambda h:-h['rating']):
                if a['sign']!=sign or (a['n']==2)!=two:continue
                if any(same(a,b)for b in top):continue
                a['rank']=len(top)+1
                top.append(a)
                if len(top)==20:break
            selected+=top
    return selected,diagnostic


def synthetic():
    from types import SimpleNamespace
    r=SimpleNamespace(prv=12.,prg=17.,pem=50.,dur_h=2.2,r=.3,lum=.007,mass=.25)
    rng=np.random.default_rng(126)
    result=[]
    for p,tc,d,amp in [(15.5821,2321.179,.086,2.),(26.6721,2323.6771,.104,3.),
                       (39.182,2319.854,.137,3.),(17.999,2307.352,.061,3.5)]:
        obs={}
        for c,start,n in [(5,2306.,3600),(18,3466.,2410)]:
            t=start+CAD*np.arange(n)
            t=t[rng.random(n)>.055]
            y=rng.normal(0,600.,len(t))+1250.*np.sin(t*1.81)
            obs[c]=(t,y-600.*amp*shape(phase(t,p,tc),d))
        for sign in (1,-1):
            hits,stats=search({c:(t,sign*y)for c,(t,y)in obs.items()},r)
            ok=[x for x in hits if x['sign']==sign and abs(x['period']-p)<.003*p and
                abs(phase(x['epoch'],p,tc))<.7*d and abs(phase(x['epoch']+x['period']*x['cycles'],p,tc))<.7*d]
            x=ok[0]if ok else {}
            result.append(dict(p=p,sign=sign,ntrial=sum(v['evaluated'] for v in stats),rank=x.get('rank'),
                               score=x.get('rating'),fitted=x.get('period')))
    return result


if __name__=='__main__':
    import time
    kernel()
    start=time.monotonic();tests=synthetic()
    print('Seconds/target',(time.monotonic()-start)/len(tests))
    for r in tests:print(r)
    for a,b in zip(tests[::2],tests[1::2]):
        assert a['rank']==b['rank'] and a['fitted']==b['fitted']
