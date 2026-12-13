"""Doppler search and timing crosschecks for the RV-rich TESS cohort.
Partial Fourier regression of the RVs with weighted nuisance projections.
Returns relative ranks. Instrument flags, eccentric planets, activity, trends,
sampling aliases and period uncertainty require separate vetting.
"""
from rv_nights import *
from scipy.special import stdtr
from scipy.linalg import lstsq
from scipy.optimize import minimize_scalar
from astropy.timeseries import LombScargle
import sys,time
DIRECT=ROOT/'peaks';DIRECT.mkdir(exist_ok=True)
VEL=ROOT/'transit';VEL.mkdir(exist_ok=True)
@lru_cache(None)
def systems():
    q=pd.read_csv(R/'known.csv')
    q=q[q.status.isin(['Other','Planet','CP','KP','PC'])&q.pl_orbper.between(.1,1.e6)]
    return {t:v for t,v in q.groupby('tic')}
def previous(tic):
    s=systems().get(tic)
    if s is None:return np.array([])
    ps=list(s.pl_orbper.sort_values())
    return np.array([x for i,x in enumerate(ps)if i==0 or x/ps[i-1]>1.002])
@lru_cache(None)
def nightly():
    v=pd.read_parquet(ROOT/'rv_nights.parquet')
    return {i:d.reset_index(drop=True)for i,d in v[v.retain].groupby('tic')}
def design(tic,d,order=1,prior=1,activity=False,per_inst=False):
    # Arbitrary instrument offsets, global trend and known RV orbits as
    # nuisance frequencies. Use a 2nd harmonic for known signals where possible.
    z=d.t.to_numpy();t=(z-z.mean())/max(1.,np.ptp(z)*.5)
    X=[];names=[]
    for ins,q in d.groupby('ins'):
        h=d.ins.eq(ins).to_numpy()
        X.append(h.astype(float));names.append(ins)
        if per_inst and sum(h)>10:
            X.append(h*t);names.append(ins+'_trend')
        if activity:
            for k in ['shk','fwhm','bis','contrast','berv']:
                u=d[k].to_numpy();m=h&np.isfinite(u)
                if sum(m)<max(10,sum(h)*.38):continue
                sig=mad(u[m])
                if not sig>0:continue
                x=np.where(m,(u-np.median(u[m]))/sig,0.)
                X.append(np.clip(x,-5.,5.));names.append(ins+'_'+k)
    for i in range(1,order+1):X.append(t**i);names.append('t'+str(i))
    if prior:
        for p in previous(tic):
            if p>5.*np.ptp(z):continue
            for j in range(1,prior+1):
                ang=2.*np.pi*j*(z-z[0])/p
                X.extend([np.sin(ang),np.cos(ang)])
                names.extend([f's_{p}_{j}',f'c_{p}_{j}'])
    return np.column_stack(X),names
def basis(X):
    Q,R,p=qr(X,mode='economic',pivoting=True)
    sel=np.flatnonzero(abs(np.diag(R))>1.e-7*np.linalg.norm(X,axis=0).max())
    return Q[:,sel],p[sel]
def projected(Q,y):return y-Q@(Q.T@y)
class Star:
    def __init__(self,tic,d=None,order=1,prior=1,activity=False,per_inst=False,clip=True,wn=False):
        self.tic=tic
        if d is None:d=nightly()[tic]
        self.table=d=d.reset_index(drop=True)
        self.t=d.t.to_numpy(dtype=float)
        self.tref=np.median(self.t)
        self.x=self.t-self.tref
        self.err=d.err.to_numpy()
        X,names=design(tic,d,order,prior,activity,per_inst)
        y=d.v.values-d.groupby('ins').v.transform('median').values
        self.y=y;self.X=X;self.names=names
        _,k=basis(X)
        self.dof=len(y)-len(k)
        if self.dof<7:raise ValueError('degrees')
        X=X[:,k]
        def solve(logj,w):
            v=self.err**2+np.exp(2.*logj)
            w0=w/v;sw=w0**.5
            z=np.linalg.lstsq(X*sw[:,None],y*sw,rcond=1.e-8)[0]
            resid=y-X@z
            p=np.dot(resid*w0,resid)
            return (.5*((w*np.log(v)).sum()*self.dof/len(y)+p)),resid
        wt=np.ones(len(y))
        for i in range(3 if clip else 1):
            j=minimize_scalar(lambda x:solve(x,wt)[0],bounds=(-1.5,11.),method='bounded',options={'xatol':.02}).x
            r=solve(j,wt)[1]
            if i==2 or not clip:break
            rms=max(.4,mad(r),np.median(self.err))
            dev=abs(r)/np.sqrt(rms**2+self.err**2)
            wt=np.minimum(1.,(4.0/np.maximum(dev,1.e-6))**2)
        self.jit=float(np.exp(j))
        self.wt=wt;self.sw=np.sqrt(wt/(self.err**2+self.jit**2))
        if wn:self.sw[:]=1./np.std(r)
        self.Q,self.ix=basis(self.sw[:,None]*self.X)
        self.r=projected(self.Q,y*self.sw)
        self.rss=self.r@self.r
        self.sigma=np.sqrt(self.rss/self.dof)
    def betas(self,p,ep=None,chunk=3000):
        if len(p)>chunk:
            return pd.concat([self.betas(p[j:j+chunk],None if ep is None else ep[j:j+chunk],chunk)for j in range(0,len(p),chunk)],ignore_index=True)
        # v(t) = gamma - K sin(2pi (t - transit)/P) + C cos(...)
        omega=2.*np.pi/np.asarray(p)
        origin=np.zeros(len(p)) if ep is None else self.tref-np.asarray(ep)
        theta=(self.x[:,None]+origin[None,:])*omega[None,:]
        sin=-np.sin(theta)*self.sw[:,None];cos=np.cos(theta)*self.sw[:,None]
        a=self.r@sin;b=self.r@cos
        qt=self.Q.T@sin;qu=self.Q.T@cos
        def dot(x,y):return np.einsum('ij,ij->j',x,y)
        v=dot(sin,sin)-dot(qt,qt);w=dot(cos,cos)-dot(qu,qu);z=dot(sin,cos)-dot(qt,qu)
        det=v*w-z*z
        valid=(v>1e-9)&(w>1.e-9)&(det>1.e-8*v*w)
        det=np.where(valid,det,np.nan)
        u=(w*a-z*b)/det;h=(v*b-z*a)/det
        rss=np.maximum(1.e-10,self.rss-u*a-h*b)
        sd=np.sqrt(rss/(self.dof-2.))
        kz=a/np.maximum(v,1.e-12)
        r1=np.maximum(1.e-10,self.rss-a*kz)
        sd1=np.sqrt(r1/(self.dof-1.))
        return pd.DataFrame(dict(p=p,K=kz,Kerr=sd1/np.sqrt(np.maximum(v,1.e-10)),Kz=a/(np.sqrt(np.maximum(v,1.e-10))*self.sigma),
            rss1=r1,frac1=1.-r1/self.rss,score=np.sign(a)*(.5*self.dof)*np.log(self.rss/r1),freeK=np.hypot(u,h),angle=np.arctan2(h,u)/(2.*np.pi),
            ks=u,ks_err=sd*np.sqrt(w/det),kc=h,kc_err=sd*np.sqrt(v/det),rss=rss,frac=1.-rss/self.rss,
            ll=.5*self.dof*np.log(self.rss/rss)))
    def amplitude(self,p):
        v=self.betas(np.atleast_1d(p))
        return float(v.ll.iloc[0])
    def check(self,tab,epoch=None):
        for j,a in tab.iterrows():
            t0=self.tref if epoch is None else epoch[j]
            s=2.*np.pi*(self.t-t0)/a.p
            M=np.column_stack([self.X[:,self.ix],-np.sin(s),np.cos(s)])
            w=M*self.sw[:,None];v=self.y*self.sw
            u=np.linalg.lstsq(w,v,rcond=1.e-9)[0]
            assert abs(a.ks-u[-2])<1.e-4*(1.+abs(a.ks))
            assert abs(a.kc-u[-1])<1.e-4*(1.+abs(a.kc))
            assert abs(np.linalg.norm(v-w@u)**2-a.rss)<1.e-5*self.rss
def flags(a,tic):
    ps=previous(tic)
    freq=1./a.p.to_numpy()
    aliases=np.r_[1.,1.0027379,2.,2.0054758,1./365.256,1./29.5306,1./27.3216]
    a['alias_gap']=np.min(abs(freq[:,None]-aliases),axis=1)
    if len(ps):
        k=np.r_[1./ps,2./ps,.5/ps,3./ps]
        a['old']=np.min(abs(freq[:,None]-k),axis=1)
        rip=np.abs(k[:,None]+np.r_[aliases,-aliases]).ravel()
        a['side']=np.min(abs(freq[:,None]-rip),axis=1)
    else:a['old']=100.;a['side']=100.
    return a
def peaks(tic,mode='trend',oversample=5,keep=35,star=None):
    a=Star(tic,order=2 if mode=='act'else 1,prior=2 if mode=='act'else 1,activity=(mode=='act')) if star is None else star
    baseline=np.ptp(a.t)
    step=1./(baseline*oversample)
    freq=np.arange(1./min(2000.,.49*baseline),1./.65,step)
    if len(freq)<30:return
    v=a.betas(1./freq)
    p=v.ll.fillna(-100.).to_numpy()
    sel=np.where((p[1:-1]>p[:-2])&(p[1:-1]>p[2:]))[0]+1
    if len(sel)==0:return
    pick=[]
    for j in sel[np.argsort(p[sel])[::-1]]:
        if any(abs(k-j)<oversample for k in pick):continue
        pick.append(j)
        if len(pick)==keep:break
    app=np.linspace(-.8,.8,13)*step+freq[pick,None]
    fine=a.betas(1./app.ravel()).ll.to_numpy().reshape(len(pick),-1)
    f=app[np.arange(len(pick)),np.argmax(np.nan_to_num(fine,nan=-1.),axis=1)]
    b=a.betas(1./f).sort_values('ll',ascending=False).reset_index(drop=True)
    b=flags(b,tic)
    b['tic']=tic;b['mode']=mode;b['span']=baseline;b['ntrial']=len(freq);b['n']=len(a.t);b['dof']=a.dof;b['jitter']=a.jit
    b['minmass']=11.18*b.freeK*(b.p/365.25)**(1./3.)
    b['fap_ind']=np.minimum(1.,np.exp(-b.ll*(1.-2./a.dof))*len(freq))
    a.check(b.head(2))
    return b
def scan(mode='trend'):
    start=time.monotonic();failed=[]
    for i,(tic,d)in enumerate(nightly().items()):
        dest=DIRECT/f'{mode}_{tic}.csv'
        if dest.exists()or len(d)<18:continue
        try:q=peaks(tic,mode)
        except ValueError as x:
            if str(x)!='degrees':raise
            failed.append(tic);continue
        if q is None:continue
        q.to_csv(dest,index=False)
        if i%30==0:print(mode,i,tic,round(time.monotonic()-start,1),round(q.ll.iloc[0],2),round(q.p.iloc[0],4),flush=True)
    print('done',mode,'too few',len(failed),round(time.monotonic()-start,1))
if __name__=='__main__':
    for tag in sys.argv[1:]:
        if tag in ('act','trend'):scan(tag)
