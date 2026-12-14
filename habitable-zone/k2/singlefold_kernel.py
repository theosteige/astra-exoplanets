"""Dense period/phase fold of one exposure-averaged K2 campaign."""
import ctypes as ct
from functools import lru_cache
from pathlib import Path
import os
import subprocess
from types import SimpleNamespace
import numpy as np
from coherent_kernel import profile,base,phase,shape,CAD,STEP

KEYS='rating period epoch duration sign z n drop chi odd peak weakest depth err cycles strong'.split()
WIDTHS=(.44,.61,.81,1.045,1.35,1.68)
RETAIN=16


@lru_cache()
def kernel():
    lib=Path('tmp/singlefold.so').resolve()
    lib.parent.mkdir(exist_ok=True)
    subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-Wall','-fPIC','-shared',
                    str(Path(__file__).with_name('singlefold.cpp')),'-o',str(lib)],check=True)
    f=ct.CDLL(str(lib)).single_fold
    v,i,x=ct.c_void_p,ct.c_int,ct.c_double
    f.argtypes=[v,i,x,x,x,x,x,i,v,v];f.restype=i
    return f


def same(a,b):
    d=min(a['duration'],b['duration'])
    return (abs(a['period']-b['period'])*max(a['cycles'],b['cycles'])<.92*d and
            abs(phase(a['first'],b['period'],b['first']))<.6*d and
            abs(phase(a['last'],b['period'],b['first']))<.6*d)


def limits(t,r):
    control=r.role=='positive_control'
    a=1.24 if control else max(2.5,.88*r.prv)
    b=min(.497*np.ptp(t),1.07*r.pem)
    return a,b


def search(train,r):
    t,y=train
    seq=base(t,y)
    if not seq:return [],[]
    hits=[];summary=[]
    a,b=limits(t,r)
    seen=set()
    widths=(.28,.36)+WIDTHS if r.role=='positive_control' else WIDTHS
    for width in widths:
        d=max(1.50*CAD,width*r.dur_h/24.)
        if d in seen:continue
        seen.add(d)
        lo=max(a,r.prg*(24*d/(1.48*r.dur_h))**3)
        hi=min(b,r.prg*(24*d/(.28*r.dur_h))**3)
        if hi<=lo:continue
        x=profile(seq,r.train[0],d)
        if x is None:continue
        u,_=x
        buf=np.zeros((2*RETAIN,len(KEYS)),float)
        stats=np.zeros(3,float)
        flag=kernel()(u.ctypes.data,len(u),seq[0][0],STEP,d,lo,hi,RETAIN,buf.ctypes.data,stats.ctypes.data)
        if flag!=1:raise ValueError('invalid kernel')
        summary.append(dict(duration=d,lo=lo,hi=hi,periods=int(stats[0]),phases=int(stats[1]),
                            supported=int(stats[2]),retained=int(sum(buf[:,0]>0))))
        for row in buf[buf[:,0]>0]:
            v=dict(zip(KEYS,row))
            for name in ('sign','n','cycles','strong'):v[name]=int(v[name])
            p=v['period']
            v.update(first=v['epoch'],last=v['epoch']+p*v['cycles'],ratio=24*d/r.dur_h/(p/r.prg)**(1./3.),
                     flux=r.lum/((p/365.256)**(4./3.)*r.mass**(2./3.)),radius=r.r*109.076*np.sqrt(v['depth']*1.e-6))
            hits.append(v)
    out=[]
    for sg in (1,-1):
        top=[]
        for v in sorted(hits,key=lambda u:-u['rating']):
            if v['sign']!=sg or any(same(v,old)for old in top):continue
            v['rank']=len(top)+1
            top.append(v)
            if len(top)>=RETAIN:break
        out.extend(top)
    return out,summary


def mock():
    rng=np.random.default_rng(78351)
    result=[]
    for i,(p,e,d)in enumerate([(5.712,2308.314,.049),(11.827,2313.123,.078),
                              (18.158,2315.119,.102),(32.289,2311.381,.132)]):
        r=SimpleNamespace(train=(5,),prv=.73*p,prg=1.14*p,pem=4*p,dur_h=24*d/.86,
                          r=.31,lum=.009,mass=.288,role='discovery')
        t=2306.+np.arange(3710)*CAD
        t=t[rng.random(len(t))>.052]
        y=rng.normal(0.,560.,len(t))+810.*np.sin(2*np.pi*t/12.71)
        y-=1560.*shape(phase(t,p,e),d)
        for sign in (1,-1):
            h,s=search((t,sign*y),r)
            good=[v for v in h if v['sign']==sign and abs(v['period']/p-1.)<.003 and
                  max(abs(phase(v[q],p,e))for q in ('first','last'))<.58*d]
            assert good,'missed synthetic '+str(p)
            best=good[0]
            result.append(dict(test=i,sign=sign,P=p,fit=best['period'],score=best['rating'],
                               rank=best['rank'],trials=sum(a['phases']for a in s)))
    for x,y in zip(result[::2],result[1::2]):
        for name in ('fit','score','rank','trials'):assert np.isclose(x[name],y[name],rtol=1.e-11,atol=1.e-11)
    return result


if __name__=='__main__':
    import time
    kernel()
    from coherent_kernel import kernel as broad
    broad()
    start=time.monotonic()
    results=mock()
    print('Seconds per mock',(time.monotonic()-start)/len(results))
    for row in results:print(row)
