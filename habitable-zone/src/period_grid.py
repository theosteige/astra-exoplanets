"""Exhaustive exploratory TESS period grid on one immutable discovery half.

The C++ library scans all integer period strips through the observed span.
No individual trigger is required. The returned maxima are ranking statistics
only. Actual fluxes and other reductions must be checked separately.
"""
import os, sys, ctypes as ct, time, subprocess
from functools import lru_cache
import numpy as np, pandas as pd
import coherent_plan as plan
from coherent_plan import D, W, H, ROOT, freeze, js, csv
import whiten as wh
DT=wh.DT
BASE='5f7c150091224175b61ae00d3c0f3c35a99d628b527bfb62eebc46a185e48d4f'
CODE=ROOT/'src/period_grid.cpp'
@lru_cache(None)
def library():
    so=W/'bin'/('period_grid_'+H(CODE)[:15]+'.so')
    if not so.is_file():
        so.parent.mkdir(exist_ok=True,parents=True)
        tmp=so.with_suffix('.'+str(os.getpid())+'.so')
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-fPIC','-shared','-march=native','-ffast-math',str(CODE),'-o',str(tmp)],check=True)
        tmp.replace(so)
    fn=ct.CDLL(os.fspath(so)).period_grid
    fp=np.ctypeslib.ndpointer(dtype='float32',flags='C_CONTIGUOUS')
    dp=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
    fn.argtypes=[fp]*3+[ct.c_int]*4+[dp];fn.restype=ct.c_int64
    return fn

def fold(y,w,c,a,b,nmin=3):
    assert a>=3 and b>=a and y.shape==w.shape==c.shape and y.ndim==1
    assert np.all(np.isfinite(y+w))and np.all((c!=0)==(w>0))
    v=np.zeros((b-a+1,2,6))
    nc=library()(y,w,c,len(y),a,b,nmin,v)
    if nc<0:raise ValueError((nc,len(y),a,b))
    return v,nc

def unit():
    # Intentionally independent scalar reference, with gaps, strips adjacent to
    # coverage edges, no empty-row shortcut, and both positive and negative data.
    rng=np.random.default_rng(20261214);ntrial=0;cases=0
    for n in [31,113,311,509,808,1733,2240]:
        for keep in [.03,.4,.94]:
            c=(rng.uniform(size=n)<keep).astype('f')
            w=rng.uniform(.05,2.2,size=n).astype('f')*c
            y=rng.normal(size=n).astype('f')*np.sqrt(w)
            a=max(3,n//25);b=min(n//2,a+26)
            z,sz=fold(y,w,c,a,b)
            rev,_=fold(-y,w,c,a,b)
            assert np.allclose(z[:,:,[0,1,2,3,5]],rev[:,::-1,[0,1,2,3,5]]) and np.allclose(z[:,:,4],-rev[:,::-1,4])
            for p in range(a,b+1):
                q=(n-1)//p
                val=np.zeros((2,6))
                for j in range(q):
                    origin=np.floor((np.arange(q+1)*j+q//2)/q).astype(int)+p*np.arange(q+1)
                    t=origin[:,None]+np.arange(p+int(j!=0))
                    ids=t.clip(0,n-1)
                    num=((t<n)*y[ids]).sum(axis=0,dtype=float)
                    den=((t<n)*w[ids]).sum(axis=0,dtype=float)
                    cnt=((t<n)*c[ids]).sum(axis=0)
                    z0=np.where(cnt>=3,num/np.sqrt(np.maximum(den,1e-14)),0.)
                    for h,sg in enumerate([1,-1]):
                        k=np.argmax(z0*sg)
                        if z0[k]*sg>val[h,3]:val[h]=[p+j/q,k,cnt[k],sg*z0[k],num[k],den[k]]
                    ntrial+=len(cnt)
                result=z[p-a]
                # Multiple clocks can sample exactly the same set of events.
                assert np.allclose(val[:,3],result[:,3],rtol=2e-6,atol=2e-6),(n,p,val,result)
                for h,(ph,u,num,zv,x,s)in enumerate(result):
                    if not zv:continue
                    rr=int(round((ph-p)*q));pos=np.arange(q+1,dtype=int)
                    idx=(pos*p+(pos*rr+q//2)//q+int(u));idx=idx[idx<n]
                    assert sum(c[idx])==num and np.isclose(float(y[idx].sum())*(-1)**h/np.sqrt(w[idx].sum()),zv,atol=2e-6)
                cases+=1
    print('reference check',cases,'period strips',ntrial,'trial phases. Signed reversal passes.',flush=True)

@lru_cache(None)
def stars():
    assert H(D/'allocation.json')==BASE
    return plan.verify(False)[0]
def prepare(r,data,transit=None):
    return wh.make_all(r,data,mask=wh.CONTROL_MASK.get(r.tic,()),inject=transit)

def folding_input(A,d,step,cap):
    tick=np.rint(A[:,0]/DT).astype('i8')
    select=tick%step==0
    e=tick[select]//step
    origin=e.min()
    ids=e-origin
    assert len(set(ids))==len(ids)
    each=A[select]
    wi=each[:,2]
    scale=np.median(wi)
    # Limit the weight of any unusually quiet visit. Clip mirror events alike.
    wa=np.minimum(wi/scale,1.65)
    y=np.zeros(ids.max()+1,'f');w=np.zeros_like(y);c=np.zeros_like(y)
    y[ids]=np.clip(each[:,1],-cap,cap)*wa;w[ids]=wa**2;c[ids]=1
    return origin*step*DT,y,w,c,scale

def intervals(r,controls):
    # Search a slightly wider period interval for positive controls with known
    # clocks just beyond the analytic boundary. They are never science tests.
    return (r.hzmin,r.hzmax) if controls else (r.prv*.93,r.pem*1.07)

def coarse(r,parts,fracs=(.43,.61,.85,1.13,1.46),spacing=.35,cap=4.35,ntop=80):
    out=[];num=0;tested=0
    if not parts:return np.empty((0,9)),0,0
    lo,hi=intervals(r,r.check)
    t0=min(b['t'][0]for b in parts);tf=max(b['t'][-1]for b in parts)
    for d in sorted(set(max(5,round((frac*r.td/24/DT-1)*.5)*2+1)for frac in fracs)):
        start=max(lo,r.prg*(d*DT*24/r.td/1.37)**3)
        end=min(hi,r.prg*(d*DT*24/r.td/.32)**3,(tf-t0)*.503)
        if end<start:continue
        A=wh.matched(parts,d)
        if len(A)<100:continue
        step=max(1,round(spacing*d));quant=step*DT
        origin,y,w,c,scale=folding_input(A,d,step,cap)
        a,b=int(np.floor(start/quant)),int(np.floor(end/quant))
        v,nc=fold(y,w,c,a,b)
        num+=nc
        for sgn,sub in zip((1,-1),v.transpose(1,0,2)):
            ok=(sub[:,3]>0)&(sub[:,0]*quant>=start)&(sub[:,0]*quant<=end)
            sub=sub[ok]
            if not len(sub):continue
            k=np.argsort(-sub[:,3],kind='stable')[:ntop]
            z=sub[k]
            for period,phase,n,z0,ys,ws in z:
                per=period*quant
                # Shift the phase origin to near the midpoint for the next fit.
                base=origin+phase*quant
                base+=round(((t0+tf)/2-base)/per)*per
                out.append((sgn,per,base,d,z0,n,quant,sgn*ys/ws/scale,ws))
        tested+=1
    return np.asarray(out).reshape(-1,9),num,tested
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    if sys.argv[1]=='unit':unit()
    elif sys.argv[1]=='bench':
        for r in stars().query("wave=='control'").itertuples(index=False):
            d=plan.read(r)
            start=time.perf_counter()
            raw=prepare(r,d)
            v,n,ntest=coarse(r,raw)
            print(r.tic,len(d),n,round(time.perf_counter()-start,3),[(t, np.round(x[1:6],4).tolist()) for t in [1,-1] for sub in [v[v[:,0]==t]] if len(sub)for x in [sub[sub[:,4].argmax()]]],flush=True)

