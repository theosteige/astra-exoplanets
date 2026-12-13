"""Duration-scaled transit search with a negative control at every trial frequency."""
from pathlib import Path
import numpy as np, pandas as pd,ctypes as ct,os,subprocess,time
from functools import lru_cache
HERE=Path(__file__).resolve().parent
@lru_cache(None)
def kernel():
    lib=HERE/'foldcore.so'; src=HERE/'bls.cpp'
    if not lib.exists() or lib.stat().st_mtime<src.stat().st_mtime:
        tmp=lib.with_suffix(f'.{os.getpid()}.so')
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-ffast-math','-fPIC','-shared',str(src),'-o',str(tmp)],check=True)
        tmp.replace(lib)
    k=ct.CDLL(str(lib)).fold
    ptr=ct.c_void_p;it=ct.c_int;db=ct.c_double
    k.argtypes=[ptr,ptr,ptr,it,ptr,ptr,ptr,it,it,db,db,it,ptr]
    k.restype=it
    return k
def tau(rad,mass):
    # Central transit of a small planet, circular orbit, approximate chord.
    mass=mass if .03<mass<4 else np.clip(rad,.09,1.6)
    return float(np.clip(.0756*rad/mass**(1./3.),.018,.155))
def grid(tau1,baseline,plo,phi,step=.30,res=5.0,widths=(.50,.74,.96,1.26)):
    # df/f approx step * duration / baseline. Integrate using f^(1/3).
    f=np.arange(phi**(-1/3),plo**(-1/3),tau1*step/(3*baseline),dtype='f8')**3
    q=np.minimum(.14,tau1*np.power(f,2/3))
    m=np.clip(np.rint(res/q),24,16000).astype('i4')
    ds=np.maximum(1,np.rint((q*m)[:,None]*np.array(widths)[None,:])).astype('i4')
    return f,m,ds
def search(t,z,w,tau1,plo=.47,phi=40.,step=.30,res=5.,chunk=96,widths=(.50,.74,.96,1.26),keep=55,mode='both'):
    # z positive indicates an upward excursion. Feed negative to the dip finder.
    t=np.asarray(t,'f8');z=np.asarray(z,'f8');w=np.asarray(w,'f8')
    assert np.all(np.isfinite(t+z+w)) and np.all(w>0)
    x=np.ascontiguousarray(t-t.min(),dtype='f8')
    f,m,d=grid(tau1,x.max(),plo,phi,step,res,widths)
    w=np.ascontiguousarray(w,dtype='f4')
    y=np.ascontiguousarray(-z*w,dtype='f4')
    out=np.zeros(((len(f)+chunk-1)//chunk,2,6),dtype='f8')
    ret=kernel()(x.ctypes.data,w.ctypes.data,y.ctypes.data,len(t),f.ctypes.data,m.ctypes.data,d.ctypes.data,len(f),d.shape[1],w.sum(dtype='f8'),y.sum(dtype='f8'),chunk,out.ctypes.data)
    if ret!=0:raise ValueError('grid error '+str(ret))
    tab=[]
    for j in range(2 if mode=='both' else 1):
        o=out[:,j]
        select=np.argsort(-o[:,0])[:keep]
        v=o[select];k=v[:,1].astype(int)
        p=1./f[k]
        epoch=t.min()+((v[:,2]+.5*v[:,3])/m[k] % 1)*p
        dur=v[:,3]/m[k]*p
        r=pd.DataFrame(dict(rank=np.arange(len(v))+1,sign=1-2*j,period=p,t0=epoch,dur=dur,depth=np.abs(v[:,5]),snr=np.sqrt(v[:,0]),wt=v[:,4],ntrial=len(f),step=step))
        tab.append(r)
    return pd.concat(tab,ignore_index=True)
def control():
    g=np.random.default_rng(515)
    for days in [60,2400]:
        t=np.hstack([np.arange(j*31.,j*31.+26.,10/1440) for j in (0,1)])
        t=np.r_[t,t+days]
        t=t[g.random(len(t))>.17]
        w=np.full(len(t),1./(4.e-4)**2)
        f=1.+g.normal(0.,.0004,len(t))
        for p,t0,du,dip in [(3.434744,2.72,.063,.0005),(5.134148,1.81,.065,-.0004)]:
            m=abs((t-t0+p/2)%p-p/2)<du/2;f[m]-=dip
        f-=np.mean(f)
        tm=time.monotonic()
        r=search(t,f,w,.055)
        print('seconds',time.monotonic()-tm,days,len(t))
        print(r[r['rank']<=2].to_string(index=False))
if __name__=='__main__':control()
