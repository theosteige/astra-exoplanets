"""Per-visit Gaussian likelihood with time correlations and exact Keplerian motion."""
from hip_chain import *
import os,ctypes as ct,subprocess,math
from functools import lru_cache
HERE=Path(__file__).resolve().parent
ALT=OUT/'host_comparison'
ALT.mkdir(exist_ok=True)
@lru_cache(None)
def kernel():
    lib=HERE/'visit_kernel_c.so';src=HERE/'visit_kernel.cpp'
    if not lib.exists() or lib.stat().st_mtime<src.stat().st_mtime:
        tmp=lib.with_suffix(f'.{os.getpid()}.so')
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-fPIC','-shared',str(src),'-o',str(tmp)],check=True)
        tmp.replace(lib)
    c=ct.CDLL(str(lib))
    ptr=ct.c_void_p
    c.trace.argtypes=[ct.c_int]+[ptr]*3+[ct.c_double]*8+[ct.c_int,ptr,ptr]
    c.trace.restype=ct.c_int
    c.whiten.argtypes=[ct.c_int]+[ptr]*6+[ct.c_double]*3
    c.whiten.restype=ct.c_double
    return c
def dbl(a):return np.ascontiguousarray(a,dtype='d')
class Visits:
    def __init__(self,tag='hybrid_gp_high',ns=3,eps=0.,record=None):
        self.o=o=Fit(tag) if record is None else record
        self.tag=tag;self.ns=ns
        self.n=len(o.x)
        self.nw=len(o.s)
        self.eps=eps
        assert o.X.shape==(self.n,2)
        self.t=dbl(o.x)
        self.cy=dbl(o.cy)
        self.end=np.array([s.n for s in o.s],dtype='i4').cumsum(dtype='i4')
        self.ex=dbl(np.concatenate([np.full(s.n,getattr(s,'exptime',200./86400. if 'qlp' in s.ap else 1./720.))for s in o.s]))
        self.v=dbl(o.s2);self.x=dbl(o.X[:,1])
        self.dt=dbl(np.concatenate([np.r_[0.,np.diff(s.t)]for s in o.s]))
        assert self.dt.min()>=0.
        self.z=np.empty(self.n*ns,'d');self.ix=np.empty(self.n,'i4')
        self.trace=kernel().trace;self.whiten=kernel().whiten
        self.tp=(self.n,self.t.ctypes.data,self.cy.ctypes.data,self.ex.ctypes.data)
        self.ep=(ns,self.ix.ctypes.data,self.z.ctypes.data)
        self.wp=(self.nw,self.end.ctypes.data,self.dt.ctypes.data)
        self.vp=(self.x.ctypes.data,self.v.ctypes.data)
    def curve(self,epoch,p,k,b,a,e,om,u,v,frac=1.,orbit=None):
        n=self.trace(*self.tp,epoch-self.o.E0,p-self.o.P0,p if orbit is None else orbit,a,k,b,e,om,*self.ep)
        if n<0:raise ValueError(n)
        x=self.o.y.copy()
        if n:
            m=batman._quadratic_ld._quadratic_ld(self.z[:n*self.ns],k,u,v,1)
            dep=(m.reshape(-1,self.ns).mean(1)-1.)*1.e6*frac
            x[self.ix[:n]]-=dep
        return x
    def ll(self,resid,le,amp,rho):
        scales=dbl(np.exp(2.*np.asarray(le)))
        if len(scales)!=self.nw or resid.dtype!=np.float64 or resid.shape!=(self.n,) or not resid.flags['C_CONTIGUOUS']:raise ValueError()
        return self.whiten(*self.wp,resid.ctypes.data,*self.vp,scales.ctypes.data,amp*amp,3.**.5/rho,self.eps)
    def dense(self,resid,le,amp,rho):
        start=0;total=0.
        for j,end in enumerate(self.end):
            t=self.t[start:end];x=self.x[start:end]
            Y=np.column_stack((resid[start:end],np.ones(len(t)),x))
            diag=np.exp(2.*le[j])*self.v[start:end]
            v=3.**.5*abs(t[:,None]-t)/rho
            K=amp**2*(1.+v)*np.exp(-v)+np.diag(diag)
            L=cholesky(K,lower=True)
            A=solve_triangular(L,Y,lower=True)
            B=A.T@A
            H=B[1:,1:]
            total+=np.log(L.diagonal()).sum()+.5*(np.linalg.slogdet(H)[1]+B[0,0]-B[0,1:]@np.linalg.solve(H,B[1:,0]))
            start=end
        return -total
def check():
    results=[]
    from scipy.optimize import brentq
    rng=np.random.default_rng(50188)
    for tag in ['hybrid_gp_high','primary_gp_high','fast_gp','qlp_gp']:
        w=Visits(tag,7)
        o=w.o
        for j in range(24):
            T=4275.91425278+rng.normal(0.,.008)
            p=40.75339437+rng.normal(0.,.00014)
            u,v=.3,.23
            k=rng.uniform(.02,.34);b=rng.uniform(0.,1.+k)
            a=rng.uniform(24.,94.)
            e=0. if j<3 else rng.uniform(.0,.93)
            om=rng.uniform(-np.pi,np.pi)
            ci=b*(1.+e*np.sin(om))/(a*(1.-e**2))
            f=rng.uniform(.01,1.)
            t=w.t-((T-o.E0)+(p-o.P0)*w.cy)
            tau=dbl((t[:,None]+w.ex[:,None]*((np.arange(w.ns)+.5)/w.ns-.5)).ravel())
            res=w.curve(T,p,k,b,a,e,om,u,v,f)
            z=batman._rsky._rsky(tau,0.,p,a,np.arccos(ci),e,om,1,1)
            model=batman._quadratic_ld._quadratic_ld(z,k,u,v,1)
            dbat=max(abs(o.y-res-(model.reshape(-1,w.ns).mean(1)-1.)*f*1.e6))
            # Independent eccentric anomaly solution by a bracketing root finder.
            E0=np.arctan2(np.sqrt(1-e*e)*np.cos(om),e+np.sin(om))
            m=E0-e*np.sin(E0)+2.*np.pi*tau/p
            ii=np.flatnonzero((abs(z-1.)<.6)&(z<5))
            dnew=0.
            if len(ii)>0:
                ii=rng.choice(ii,min(len(ii),25),replace=False)
                E=np.array([brentq(lambda x:x-e*np.sin(x)-ma,ma-1.,ma+1.,xtol=1.e-14)for ma in m[ii]])
                xx=np.cos(E)-e;yy=np.sqrt(1-e*e)*np.sin(E)
                zz=a*np.hypot(xx*np.cos(om)-yy*np.sin(om),(xx*np.sin(om)+yy*np.cos(om))*ci)
                q=batman._quadratic_ld._quadratic_ld(zz,k,u,v,1)
                nn=w.trace(*w.tp,T-o.E0,p-o.P0,p,a,k,b,e,om,*w.ep)
                mod=np.ones(len(tau))
                if nn:mod.reshape(-1,w.ns)[w.ix[:nn]]=batman._quadratic_ld._quadratic_ld(w.z[:nn*w.ns],k,u,v,1).reshape(-1,w.ns)
                dnew=abs(q-mod[ii]).max()*1.e6*f
            le=rng.normal(0.,.06,w.nw);amp=rng.uniform(0.,230.);rho=np.exp(rng.uniform(-4.25,-.05))
            # For comparability keep residuals near the measured scale in noise tests.
            r=o.y+rng.normal(0.,150.,len(o.y))
            w.eps=.01
            dgp=w.ll(r,le,amp,rho)-o.likelihood(r,le,np.log([amp,rho]))
            w.eps=0.
            ddense=w.ll(r,le,amp,rho)-w.dense(r,le,amp,rho) if j<=3 else np.nan
            results.append(dict(tag=tag,trial=j,ld_ppm=dbat,ind_ppm=dnew,gp=dgp,dense=ddense,e=e,k=k,b=b))
    a=pd.DataFrame(results)
    a.to_csv(ALT/'visit_check.csv',index=False)
    z=a[['ld_ppm','ind_ppm','gp','dense']].abs().max()
    print('max absolute errors',z.to_dict())
    assert z.gp<2.e-7 and z.dense<2.e-7 and z.ind_ppm<.01
    w=Visits()
    t=time.monotonic()
    for j in range(2000):
        v=w.curve(4275.9142528,40.753394,.027,.36,49.,.1,1.,.32,.23,1.)
        ll=w.ll(v,np.zeros(4),68.,.09)
    print('ms/likelihood',.5*(time.monotonic()-t),'example',ll)
if __name__=='__main__':check()
