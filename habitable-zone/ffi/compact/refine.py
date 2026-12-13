"""Refit discovery candidates with exposure-integrated trapezoids and affine baselines."""
from search import *
from scipy.optimize import minimize
from itertools import product
from types import SimpleNamespace
prof=c.CDLL(str(Path('profile_kernel.so').resolve())).profile
prof.argtypes=[c.c_void_p,c.c_int,c.c_void_p,c.c_void_p,c.c_int,c.c_void_p,c.c_void_p,c.c_int]
prof.restype=None
def unpack(curves):
    return [(s,t,np.diff(cs),dt,sig) for s,t,cs,grid,dt,sig,opt in curves]
def windows(raw,t0,p,d,sign=1,half=3.45):
    # Hours for all local coordinates. Eccentricity and limb darkening
    # unconstrained; these templates estimate timing, not a physical radius.
    ctrl=[];rows=[];labels=[]
    for sec,t,y,dt,sig in raw:
        assert np.all(np.diff(t)>=0) and np.isfinite(t+y).all()
        # Each sector provides its own floor allowing residual red noise.
        for n in range(int(np.ceil((t[0]-t0)/p)),int(np.floor((t[-1]-t0)/p))+1):
            center=t0+p*n
            l,r=np.searchsorted(t,center+np.array([-1.,1.])*d*half/24.)
            x=(t[l:r]-center)*24
            if len(x)<9 or (x<-.6*d).sum()<2 or (x>.6*d).sum()<2 or (abs(x)<.75*d).sum()<.45*d/24/dt:continue
            u=sign*y[l:r]
            xm=x.mean();dx=x-xm;sxx=dx@dx
            resid=u-u.mean()-(u@dx/sxx)*dx
            noise=max(sig,.8*mad(resid[abs(x)>.85*d]))
            # Median-scale noise in the out-of-event series is only a floor.
            ctrl.append((n,dt*24,noise**-2,xm,1/sxx,1/len(x)))
            rows.append(np.column_stack([x,resid]))
            labels.append((sec,n,center,len(x),noise))
    if not ctrl:return
    w=np.ascontiguousarray(ctrl,dtype='d')
    mid=int(round(np.average(w[:,0],weights=w[:,2]/w[:,1])))
    span=max(np.ptp(w[:,0]),1.)
    w[:,0]=(w[:,0]-mid)/span
    idx=np.ascontiguousarray(np.cumsum([len(v) for v in rows]),dtype='i4')
    return SimpleNamespace(t0=t0,p=p,d=d,end=idx,mid=mid,span=span,obs=np.ascontiguousarray(np.vstack(rows),dtype='d'),coef=w,labels=labels)
def eval_grid(w,grid,detail=False):
    trials=np.ascontiguousarray(np.atleast_2d(grid),dtype='d')
    assert trials.shape[1]==4 and np.all(trials[:,2:]>0)
    z=np.zeros((len(trials),len(w.coef) if detail else 1,2))
    prof(w.obs.ctypes.data,len(w.end),w.end.ctypes.data,w.coef.ctypes.data,len(trials),trials.ctypes.data,z.ctypes.data,int(detail))
    return z if detail else z[:,0]
def fit(w):
    d=w.d
    grid=np.array(list(product(np.linspace(-.3,.3,7)*d,np.linspace(-.55,.55,9)*d,np.array([.75,1.,1.25,1.55])*d,[.10,.32])))
    y,r=eval_grid(w,grid).T
    z=y/np.sqrt(np.maximum(r,1.e-15))
    def fn(x):
        a,b=eval_grid(w,x)[0]
        return -a/np.sqrt(max(b,1.e-15))
    bounds=[(-.44*d,.44*d),(-.82*d,.82*d),(.59*d,1.76*d),(.025,.475)]
    best=minimize(fn,grid[np.argmax(z)],method='L-BFGS-B',bounds=bounds,options=dict(ftol=1e-10,maxiter=60))
    return best.x
def visits(w,x):
    a,b=eval_grid(w,x,True)[0].T
    f=pd.DataFrame(w.labels,columns='sec n t npt sigma'.split())
    f['pred']=f.t+(x[0]+x[1]*w.coef[:,0])/24.
    f['delta_chi_linear']=a;f['info']=b
    f=f[b>0].copy()
    f['depth']=f.delta_chi_linear/f['info']
    f['err']=1/np.sqrt(f['info'])
    f['z']=f.depth/f.err
    return f
def pack(f):
    if len(f)==0:return dict(depth=np.nan,err=np.nan,z=np.nan,drop=np.nan,chi=np.nan,dsec=np.nan)
    a,b=f.delta_chi_linear.sum(),f['info'].sum()
    drop=((a-f.delta_chi_linear)/np.sqrt(np.maximum(b-f['info'],1.e-12))).min()
    g=f.groupby('sec').agg(a=('delta_chi_linear','sum'),b=('info','sum'))
    dsec=((a-g.a)/np.sqrt(np.maximum(b-g.b,1.e-12))).min()
    return dict(depth=a/b,err=1/np.sqrt(b),z=a/np.sqrt(b),drop=drop,dsec=dsec,chi=np.sum(((f.depth-a/b)/f.err)**2)/max(1,len(f)-1))
def testmm(g,seed,mode='combo',fixed=None,return_raw=False):
    x=SimpleNamespace(**seed)
    c=inspect_photometry(g,mode)
    w=windows(unpack(c),x.epoch,x.period,x.dur,x.sign)
    if w is None:return {},pd.DataFrame()
    # For aperture/PSF checks, do not re-optimize timing after selecting the combined fit.
    if fixed is None:fitpar=fit(w)
    else:fitpar=np.array([(fixed['epoch']+fixed['period']*(w.mid-fixed['mid'])-(x.epoch+w.mid*x.period))*24,(fixed['period']-x.period)*24*w.span,fixed['dur'],fixed['ing']])
    f=visits(w,fitpar)
    z=pack(f)
    epoch=x.epoch+w.mid*x.period+fitpar[0]/24.
    per=x.period+fitpar[1]/w.span/24.
    # Integer labels in this fit are relative to the supplied seed.
    d=dict(epoch=epoch,period=per,mid=w.mid,dur=fitpar[2],ing=fitpar[3],n=len(f),nsec=f.sec.nunique(),**z)
    if return_raw:return d,f,w,fitpar
    return d,f
def signs(g,seed):
    d,f=testmm(g,seed)
    if not d:return
    for fld,mode in [('ap','ap'),('psf','psf')]:
        z,r=testmm(g,seed,mode,d)
        if not z:continue
        for key in ['z','depth','err','chi','drop','dsec']:d[fld+'_'+key]=z[key]
    for fld,sel in [('odd',f.n%2==1),('even',f.n%2==0)]:
        for k,v in pack(f[sel]).items():
            if k in ('depth','err','z'):d[fld+'_'+k]=v
    d['parity']=(d['odd_depth']-d['even_depth'])/np.hypot(d['odd_err'],d['even_err'])
    return d,f
