"""Matched event profiles on a common time grid. Current star always held out."""
import numpy as np
import subprocess,ctypes,os
from pathlib import Path
from functools import lru_cache
from imaged_kernel import CAD,STEP,profile,phase,width,kernel,FIELDS,same
from drift_kernel import series


WIDTHS=(.043,.060,.084,.117,.164,.229,.320)
TIMES={5:(2305.5,2383.5),18:(3417.,3471.)}
MODES=('main','pdc')
NPEERS=24
KEEP=24


def process(obs,control=False,inject=None):
    return {(c,m):series(s,m,control,inject)for c,s in obs.items()for m in MODES}


def calendar(c):
    origin,end=TIMES[c]
    n=int(np.ceil((end-origin)/STEP))+1
    return origin,n


def single(s,c,d):
    origin,n=calendar(c)
    v=np.zeros((n,2),float)
    if s is None:return v
    start,z=profile(s,d,origin)
    assert start>=0 and start+len(z)<=n
    v[start:start+len(z)]=z
    return v


def stat(v):
    valid=v[:,1]>0.
    z=np.clip(v[:,0],-3.,3.)
    assert not np.any(z[~valid])
    return np.column_stack([valid,z,z*z,abs(z)>2.75])


def reference(series_list):
    stats={}
    for name,s in sorted(series_list.items()):
        for (c,m),a in s.items():
            for d in WIDTHS:
                k=(c,m,d)
                v=stat(single(a,c,d))
                if k in stats:stats[k]+=v
                else:stats[k]=v
    return stats


def without(ref,native):
    n,z,z2,tail=(ref-stat(native)).T
    assert np.min(n)>=0.
    h=np.maximum(1.,n)
    mu=z/h
    # A floor protects against an over-quiet comparison field.
    std=np.sqrt(np.maximum(1.,(z2-z*mu)/np.maximum(1.,n-1.)))
    tails=tail/h
    factor=std*np.sqrt(1.+9.*np.maximum(0.,tails-.04)+.30*mu**2)
    return n,mu,factor,tails


def apply(v,statistics):
    n,mu,factor,tails=statistics
    keep=(n>=NPEERS)&(v[:,1]>0.)
    return np.where(keep,(v[:,0]-mu)/factor,0.),np.where(keep,v[:,1]/factor,0.)


def common(a,b):
    # Fully correlated upper bound on the standard deviation of a weighted
    # combination. Cap the relative influence of one reduction at two.
    z,w=a;u,v=b
    live=(w>0.)&(v>0.)
    weight=np.minimum(2.*v,np.maximum(.5*v,w))
    cross=np.abs(z*v-u*w)/np.maximum(np.hypot(w,v),1.e-20)
    rescale=np.maximum(1.,cross/1.5)
    norm=np.where(live,(weight+v)*rescale,1.)
    fused=np.column_stack([(weight*z+v*u)/norm,(weight*w+v*v)/norm])
    fused[~live]=0.
    assert np.isfinite(fused).all()
    return fused,cross


def corrected(c,d,own,ref,tests):
    stats={};raw={}
    for m in MODES:
        a=single(own.get((c,m)),c,d)
        stats[m]=without(ref[c,m,d],a)
        raw[m]=a
    for label,data in tests.items():
        values=raw if data is own else {m:single(data[c,m],c,d)for m in MODES}
        adjusted={m:apply(values[m],stats[m])for m in MODES}
        fusion,conflict=common(*(adjusted[m]for m in MODES))
        yield label,fusion,stats,values,adjusted,conflict


@lru_cache()
def strict():
    # No contraction of period * cycles + epoch. On ARM64 a fused operation
    # can land on the other side of a grid-cell boundary from Python.
    src=Path('coherent.cpp')
    lib=Path('tmp/peer/strict.so').resolve()
    lib.parent.mkdir(parents=True,exist_ok=True)
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3','-ffp-contract=off',
                    '-fno-fast-math','-fPIC','-shared',str(src),'-o',str(lib)],check=True)
    f=ctypes.CDLL(str(lib)).fold_pairs
    f.argtypes=kernel().argtypes
    f.restype=kernel().restype
    return f


def hits(r,d,parts):
    lo=max(4.,.94*r.prv,r.mass*(24.*d/(1.40*1.815*r.r))**3)
    hi=min(105.,1.06*r.pem,r.mass*(24.*d/(.32*1.815*r.r))**3)
    if hi<=lo:return [],{}
    data=[]
    for c in (5,18):
        v=parts[c]
        start,n=calendar(c)
        assert len(v)==n and v.flags.c_contiguous
        data.extend([v.ctypes.data,n,start+.5*STEP*(n-1)])
    out=np.zeros((4*KEEP,len(FIELDS)),float);counts=np.zeros(3,float)
    status=strict()(*data,STEP,d,lo,hi,KEEP,out.ctypes.data,counts.ctypes.data)
    assert status==1
    grid=dict(d=d,lo=lo,hi=hi,tiles=int(counts[0]),pairs=int(counts[1]),tested=int(counts[2]))
    best=[]
    for values in out[out[:,0]>0.]:
        h=dict(zip(FIELDS,values))
        p=h['period'];dr=d/width(r,p)
        for key in ('sign','cycles','n','n5','n18','strong'):h[key]=int(h[key])
        rp=r.r*109.076*np.sqrt(h['depth']*(1.+r.blend)/1.e6)
        review=(.96*r.prv<=p<=1.04*r.pem and .34<=dr<=1.33 and rp<=2.70 and
                h['z']>=(7.25 if h['n']==2 else 6.75)and min(h['z5'],h['z18'])>=2.35 and
                h['drop']>=3. and h['chi']<=2.10 and abs(h['odd'])<=2.90 and h['weakest']>=-1.30)
        h.update(radius=rp,ratio=dr,nominal_hz=bool(r.prv<=p<=r.pem),review=bool(review),
                 flux=r.lum/((p/365.256)**(4./3.)*r.mass**(2./3.)))
        best.append(h)
    return best,grid


def prune(all_hits):
    result=[]
    for sign in (1,-1):
        for pair in (False,True):
            top=[]
            for h in sorted(all_hits,key=lambda entry:-entry['rating']):
                if h['sign']!=sign or (h['n']==2)!=pair:continue
                if any(same(h,z)for z in top):continue
                h['order']=len(top)+1;top.append(h)
                if len(top)==24:break
            result.extend(top)
    return result


def event_indices(c,p,e,cycles=0):
    # Use identical midpoint arithmetic and order of operations as the
    # fold_pairs final evaluator, including values at grid half-points.
    start,n=calendar(c)
    shift=cycles if c==18 else 0
    zero=e+shift*p
    mid=start+.5*STEP*(n-1)
    a=(zero-mid)/STEP+.5*(n-1)
    ds=p/STEP
    k0=int(np.ceil((-.5-a)/ds))
    k1=int(np.floor((n-.5-a)/ds))
    for k in range(k0,k1+1):
        i=int(np.floor(a+ds*k+.5))
        if 0<=i<n:yield k+shift,zero+k*p,i


def nearest(d):
    return min(WIDTHS,key=lambda w:abs(np.log(d/w)))


def fixed(parts,p,e,sign):
    values=[]
    for c,g in parts.items():
        for _,_,i in event_indices(c,p,e):
            if g[i,1]>0.:values.append((c,g[i,0]*sign,g[i,1]))
    if not values:return dict(n=0,depth=np.nan,z=0.,drop=0.,n5=0,n18=0)
    c,z,w=np.array(values).T
    num=z@w;den=w@w
    leave=np.min((num-z*w)/np.sqrt(np.maximum(den-w*w,1.e-25)))if len(z)>1 else 0.
    return dict(n=len(z),depth=num/den,z=num/np.sqrt(den),drop=leave,n5=int(sum(c==5)),n18=int(sum(c==18)))
