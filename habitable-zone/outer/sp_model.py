"""Conditional orbital screen and control templates for an exactly separated SPIRou census."""
from sp_reduce import *
from co_model import signal,grid,project,whiten,REF
from scipy.linalg import cholesky
from scipy.optimize import minimize_scalar
from scipy.stats import f as fdist
def period_range(s):
    p=s.params;return min(p['inner'],p['alt_lo']),max(p['outer'],p['alt_hi'])
def gridperiods(s):
    low,high=period_range(s);n=int(np.ceil(np.ptp(s.t)*(1./low-1./high)*24))
    return 1./np.linspace(1./high,1./low,1+max(200,n))
def catalog(star):
    name={'GJ4274':'GJ 4274','Gl699':"Barnard's star"}.get(star)
    return sorted([q for q in read(PUBLIC/'models.csv.gz')if q['default_flag']=='1'and q['hostname']==name],key=lambda x:num(x['pl_orbper']))
def predictor(t,row):
    p=num(row['pl_orbper']);w=np.radians(num(row['pl_orblper'],0.));e=num(row['pl_orbeccen'],0.)
    if row['pl_tranmid']:
        # For the published circular non-transiting GJ 4274 models, T_c is the inferior-conjunction epoch.
        return -np.sin(2.*np.pi*(t-num(row['pl_tranmid']))/p)
    tp=num(row['pl_orbtper'])
    if not np.isfinite(tp+w+e):raise ValueError('unusable public phase')
    m=np.remainder(2.*np.pi*(t-tp)/p+np.pi,2.*np.pi)-np.pi;E=m.copy()
    for _ in range(8):E-=(E-e*np.sin(E)-m)/(1-e*np.cos(E))
    den=1.-e*np.cos(E);cx=(np.cos(E)-e)/den;sx=np.sqrt(1.-e**2)*np.sin(E)/den
    return (cx+e)*np.cos(w)-sx*np.sin(w)
def indicator(s,key):
    v=s.act[:,PROXIES.index(key)];ok=np.isfinite(v)
    if sum(ok)<.75*len(v):return None
    m=np.median(v[ok]);v=np.where(ok,v,m);sd=scatter(v)
    if sd<1.e-14:sd=np.std(v)
    if sd<1.e-14:return None
    return np.clip((v-m)/sd,-5.,5.)
def baseline(s,mode='primary',skip='',rot=None):
    t=s.t;a=(t-t.mean())/np.ptp(t);cols=[np.ones(len(t)),a]
    if mode=='intercept':cols=cols[:1]
    if mode=='quadratic':cols.append(a*a)
    keys=['BERV','TLPEH2O']
    if mode in ('simple','intercept','indicator'):keys=[]
    if mode in ('rich','rich_red'):keys+=['CCFMFWHM','CCFMBISV','CCFMCONT','AIRMASS','RV_DRIFT']
    for key in keys:
        v=indicator(s,key)
        if v is None:continue
        cols.append(v)
        if mode in ('rich','rich_red')and key=='BERV':cols.append(v*v)
    if mode=='annual':
        for p in (YR,YR/2.):cols.extend(signal(t,p).T)
    if mode=='rotation':
        p=rot or s.params['rot_stress']
        for v in (p,p/2.):cols.extend(signal(t,v).T)
    for x in catalog(s.star):
        if x['pl_name']==skip:continue
        cols.extend(signal(t,num(x['pl_orbper'])).T)
    return np.column_stack(cols)
def build(s,mode='primary',skip='',rot=None,y=None):
    X=baseline(s,mode,skip,rot)
    if y is None:y=s.y
    e=s.err
    if mode in ('red','rich_red','short','long'):
        p=rot or s.params['rot_stress']
        d=abs(s.t[:,None]-s.t[None,:]);tau=min(150.,max(7.,1.6*p))
        kernel=.5*np.exp(-d/12.)+.5*np.exp(-d/tau)*np.cos(2*np.pi*d/p)
        if mode=='short':kernel=np.exp(-d/5.)
        if mode=='long':kernel=np.exp(-d/45.)
    else:kernel=None
    def fit(logs):
        jit=np.exp(logs)
        if kernel is None:L=np.sqrt(e**2+jit**2)
        else:L=cholesky(np.diag(e**2+.40*jit**2)+.60*jit**2*kernel,lower=True,check_finite=False)
        z=whiten(L,y);A=whiten(L,X)
        u,w,v=np.linalg.svd(A,full_matrices=False);ok=w>w.max()*1e-10;Q=u[:,ok]
        r=z-Q@(Q.T@z);rss=r@r;df=len(s.t)-sum(ok)
        score=rss+2.*np.log(L if L.ndim==1 else np.diag(L)).sum()+2.*np.log(w[ok]).sum()
        return SimpleNamespace(L=L,Q=Q,r=r,rss=rss,dof=df,t=s.t,y=y,s=s,scale=np.sqrt(rss/df),jitter=jit,score=score)
    q=minimize_scalar(lambda x:fit(x).score,bounds=(np.log(.1),np.log(2000.)),method='bounded')
    return fit(q.x)
def peak(a,p):
    z=grid(a,[p]);amp=z.amp[0];u=z.u[0];v=z.v[0];w=z.z[0]
    cov=np.array([[1./u**2+(v/u/w)**2,-v/u/w**2],[-v/u/w**2,1./w**2]])
    axis=np.array([z.bc[0],z.bs[0]])/amp;var=max(np.finfo(float).eps*a.rss,a.rss-z.gain[0])/(a.dof-2)
    error=np.sqrt(var*(axis@cov@axis));F=.5*z.gain[0]/var
    return dict(P=float(p),K=amp,err=error,phase=z.phase[0],nominal=amp/error,frac=z.fraction[0],msini=amp/K(1.,p,a.s.params['mass']),p_fixed=fdist.sf(F,2,a.dof-2))
def direction(t,p,phi):
    return signal(t,p)@np.array([np.cos(phi),np.sin(phi)])
def signed(a,x):
    proj=project(a,x);den=np.dot(proj,proj)
    if den<=1.e-22:raise ValueError('indeterminate projection')
    amp=proj@a.r/den
    var=max(np.finfo(float).eps*a.rss,np.sum((a.r-amp*proj)**2))/(a.dof-1)
    e=np.sqrt(var/den);return amp,e,amp/e
def sign(a,p,phi):
    h=direction(a.t,p,phi);v,e,z=signed(a,h);v0,e0,z0=signed(a,-h)
    if not np.allclose([v,e,z],[-v0,e0,-z0],atol=1.e-8):raise ValueError('sign reversal')
    return dict(projected=v,sigma=e,Z=z,reversed_Z=z0)
