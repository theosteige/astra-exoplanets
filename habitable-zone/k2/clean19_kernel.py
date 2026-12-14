"""Search for multi-event clocks in the same censored arms with cadence reliability."""
import ctypes as ct
from functools import lru_cache
from pathlib import Path
import os
import subprocess
import numpy as np
from singlefold_kernel import kernel as fold,KEYS,same
from block19_kernel import STEP,CAD,mad,centers
from clean19_data import flatten,correct

WIDTHS=(.56,.71,.87,1.045,1.25,1.48)
KEEP=28
RETAIN=10


@lru_cache()
def local():
    lib=Path('tmp/clean19.so').resolve()
    lib.parent.mkdir(exist_ok=True)
    subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-Wall','-fPIC','-shared',
                    str(Path(__file__).with_name('clean19.cpp')),'-o',str(lib)],check=True)
    f=ct.CDLL(str(lib)).clean_profile
    v,i,x=ct.c_void_p,ct.c_int,ct.c_double
    f.argtypes=[v,v,v,i,x,x,i,x,x,x,v];f.restype=i
    return f


def profile(arms,start,n,d):
    u=np.zeros((n,2),float);quality=np.zeros((n,3),float)
    for t,y,g,s in arms:
        assert all(a.flags.c_contiguous and a.dtype==np.float64 for a in (t,y,g))
        out=np.zeros((n,6),float)
        assert local()(t.ctypes.data,y.ctypes.data,g.ctypes.data,len(t),s,start,n,STEP,d,CAD,out.ctypes.data)==1
        depth,w,eff,rms,leverage,lost=out.T
        ok=(eff>=.39)&(rms<3.8)&(leverage<=.86)&(lost<=.57)&(w>0.)
        if ok.sum()<70:return
        w/=max(.98,mad((depth*w)[ok]))*np.maximum(1.,rms/1.22)
        assert not (u[ok,1]>0).any()
        u[ok,0]=np.clip(depth[ok]*w[ok],-7.,7.)
        u[ok,1]=w[ok]
        quality[ok]=np.column_stack([eff[ok],leverage[ok],lost[ok]])
    return u,quality


def search(r,arms,other,inv,original=None,policy='strict'):
    control=r.role=='masked_control'
    low=1.24 if control else max(2.50,.91*r.prv)
    upper=1.05*r.pem
    clean=[];model=[]
    for i,b in enumerate(arms):
        flat=original[i]if original is not None else flatten(b)
        a,v=correct(flat,other,i,policy)
        clean.append(a);model.append(dict(side='LR'[i],**v))
    start=clean[0][0][0];end=clean[1][0][-1]
    n=int(round((end-start)/STEP))+1
    y=start+np.arange(n)*STEP
    left=inv['left'];right=inv['right']
    trials=[];stats=[];prior=set()
    for ratio in ((.27,.39)+WIDTHS if control else WIDTHS):
        d=max(1.58*CAD,r.dur_h*ratio/24.)
        if d in prior:continue
        prior.add(d)
        lo=max(low,r.prg*(d*24./r.dur_h/1.35)**3)
        hi=min(upper,.50001*(end-start),r.prg*(d*24./r.dur_h/(.27 if control else .49))**3)
        if lo>=hi:continue
        obs=profile(clean,start,n,d)
        if obs is None:continue
        u,q=obs
        assert not np.any(u[(y>=left)&(y<right),1])
        counters=np.zeros(3,float);buf=np.zeros((2*KEEP,len(KEYS)),float)
        assert fold()(u.ctypes.data,n,start,STEP,d,lo,hi,KEEP,buf.ctypes.data,counters.ctypes.data)==1
        stats.append(dict(duration=d,lo=lo,hi=hi,phase_count=int(counters[1]),supported=int(counters[2])))
        for row in buf[buf[:,0]>0.]:
            v=dict(zip(KEYS,row))
            for field in ('sign','n','cycles','strong'):v[field]=int(v[field])
            p=v['period'];e=v['epoch'];last=e+p*v['cycles'];sg=v['sign']
            ix=np.rint((e+p*np.arange(v['cycles']+1)-start)/STEP).astype(int)
            ix=ix[(ix>=0)&(ix<n)];ix=ix[u[ix,1]>0]
            if len(ix)!=v['n']:continue
            zz=sg*u[ix,0];w=u[ix,1]
            first=y[ix]<left;second=y[ix]>=right
            if not (first.any() and second.any()):continue
            arm=lambda k:(w[k]@zz[k])/np.linalg.norm(w[k])
            zl=arm(first);zr=arm(second)
            measure=min(zl,zr)
            penalty=.48*max(0.,2.35-measure)+.6*max(0.,q[ix,2].max()-.35)
            times=centers(left+d,right-d,p,e)
            v.update(first=e,last=last,mode='many',z_left=zl,z_right=zr,order=v['rating']-penalty,
                     left_n=first.sum(),right_n=second.sum(),min_arm=measure,median_loss=np.median(q[ix,2]),
                     max_loss=q[ix,2].max(),max_share=q[ix,1].max(),min_coverage=q[ix,0].min(),
                     ratio=d*24./r.dur_h/(p/r.prg)**(1./3.),n_forecast=len(times),
                     first_forecast=times[0]if len(times)else np.nan,
                     radius=r.r*109.076*np.sqrt(v['depth']*1.e-6))
            trials.append(v)
    rows=[]
    for sign in (1,-1):
        out=[]
        for v in sorted(trials,key=lambda a:(-a['order'],a['period'],a['epoch'])):
            if v['sign']!=sign or any(same(v,q)for q in out):continue
            v['rank']=len(out)+1
            out.append(v)
            if len(out)==RETAIN:break
        rows.extend(out)
    return rows,stats,model,clean
