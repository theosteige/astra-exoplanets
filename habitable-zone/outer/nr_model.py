"""Noise models, eccentric templates and signed testing on ESO D data only."""
from nr_reduce import *
from co_model import signal,grid,project,whiten,REF
from sp_model import peak,direction,sign,signed
from sp_scan import split_periods,nulldraw
from scipy.optimize import minimize
from scipy.linalg import cholesky
from functools import lru_cache
ROT={'GJ3379':1.8,'GJ9066':1.96}
YREL=365.2568983
@lru_cache(None)
def prior(name):
    if name=='TOI-210 b':
        r=read(N/'toi210.csv')[0];return dict(P=num(r['pl_orbper']),K=K(6.75,num(r['pl_orbper']),.31),w=np.pi/2,e=0.,Tc=num(r['pl_tranmid']),Tp=np.nan)
    x=next(v for v in read(N/'models.csv')if v['pl_name']==name)
    return dict(P=num(x['pl_orbper']),K=num(x['pl_rvamp']),w=np.radians(num(x['pl_orblper'])),e=num(x['pl_orbeccen']),Tc=num(x['pl_tranmid']),Tp=num(x['pl_orbtper']))
def eccentric(t,P,e,w,Tp=np.nan,Tc=np.nan,**unused):
    if not np.isfinite(Tp):
        f=np.pi/2-w;E=2.*np.arctan2(np.sqrt(1.-e)*np.sin(f/2.),np.sqrt(1.+e)*np.cos(f/2.))
        Tp=Tc-P*(E-e*np.sin(E))/(2.*np.pi)
    M=np.remainder((t-Tp)*2.*np.pi/P+np.pi,2.*np.pi)-np.pi
    E=M.copy()
    for _ in range(10):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    if np.max(abs(E-e*np.sin(E)-M))>1.e-8:raise ValueError('anomaly')
    return np.c_[(np.cos(E)-e)/(1-e*np.cos(E))+e,np.sqrt(1-e**2)*np.sin(E)/(1-e*np.cos(E))]
def template(t,x):
    return eccentric(t,**x)@np.array([np.cos(x['w']),-np.sin(x['w'])])
def diff(t,x,key,eps):
    return (template(t,dict(x,**{key:x[key]+eps}))-template(t,dict(x,**{key:x[key]-eps})))/(2.*eps)
def proxy(s,key,m):
    v=s.act[:,PROX.index(key)];ok=m&np.isfinite(v)
    if sum(ok)<max(5,.7*sum(m)):return None
    med=np.median(v[ok]);d=scatter(v[ok])
    if not d>1.e-10:d=np.std(v[ok])
    if not d>1.e-10:return None
    return np.where(ok,np.clip((v-med)/d,-5.,5.),0.)
def known(s,mode='primary',skip=''):
    t=s.t;out=[]
    if s.star=='GJ9066'and skip!='GJ 9066 c':
        z=prior('GJ 9066 c')
        if mode=='gaia':
            z=dict(z,P=764.05,e=.359,Tp=z['Tp']+round((np.mean(t)-z['Tp'])/z['P'])*z['P'])
        if mode=='polynomial':
            q=(t-t.mean())/np.ptp(t);out.extend([q**2,q**3,q**4])
        elif mode=='circular':out.extend(signal(t,z['P']).T)
        else:
            out.extend(eccentric(t,**z).T)
            if mode=='flex':out.extend([diff(t,z,'Tp',.1),diff(t,z,'e',.001)])
    if s.star=='TOI-756':
        if skip!='TOI-756 b':out.extend(signal(t,prior('TOI-756 b')['P']).T)
        if skip!='TOI-756 c':
            z=prior('TOI-756 c');out.extend(eccentric(t,**z).T)
            if mode!='simple':
                out.extend([diff(t,z,'Tc',.02),diff(t,z,'P',.002),diff(t,z,'e',.0005)])
        if mode!='simple':out.extend(signal(t,1389.24).T)
    if s.star=='TOI-210':
        if skip!='TOI-210 b':out.extend(signal(t,prior('TOI-210 b')['P']).T)
        if mode!='simple':
            for p in (2.15,3.76):out.extend(signal(t,p).T)
    return out
def baseline(s,mode='primary',skip='',rotation=None):
    t=s.t;x=(t-t.mean())/np.ptp(t);cols=[np.ones(len(t)),x]
    labels=sorted(set(s.inst));masks=[s.inst==k for k in labels]
    cols.extend([m.astype(float)for m in masks[1:]])
    if mode=='indicator':return np.column_stack(cols)
    cols.extend(known(s,mode,skip))
    if mode=='seasons':
        v=np.unique(s.night);br=v[1+np.argmax(np.diff(v))]
        cols.extend([m*(s.night>=br)for m in masks])
    if mode in ('rich','trends'):cols.extend(m*x for m in masks[1:])
    if mode=='year':
        for p in [YREL,YREL/2.]:cols.extend(signal(t,p).T)
    if mode in ('berv','rich','activity'):
        for k in (['berv']if mode=='berv'else ['width','contrast','bis']if mode=='activity'else ['berv','width','contrast','bis','airmass','drift']):
            for m in masks:
                q=proxy(s,k,m)
                if q is not None:cols.append(q)
    p=rotation or ROT.get(s.star)
    if p and mode not in ('simple','norot','stochastic'):
        for h in ([1.,2.]if mode=='harmonic'else[1.]):
            basis=signal(t,p/h);cols.extend(basis.T)
            if mode in ('chromatic','harmonic'):
                for m in masks[1:]:cols.extend((basis*m[:,None]).T)
    return np.column_stack(cols)
def build(s,mode='primary',skip='',rotation=None,y=None):
    t=s.t;X=baseline(s,mode,skip,rotation)
    if y is None:y=s.y
    e=s.err;labels,k=np.unique(s.inst,return_inverse=True)
    if mode in ('red','stochastic','slow'):
        sep=abs(t[:,None]-t[None,:]);p=rotation or ROT.get(s.star)
        kernel=np.exp(-sep/(25. if mode=='slow'else 5.))
        if p and mode!='slow':kernel=.5*kernel+.5*np.cos(2.*np.pi*sep/p)*np.exp(-sep/12.)
    else:kernel=None
    def solve(ln):
        jit=np.exp(ln);j=jit[k]
        if kernel is None:L=np.sqrt(e**2+j**2)
        else:
            cov=np.diag(e**2+.35*j**2)+.65*kernel*j[None,:]*j[:,None]
            L=cholesky(cov,lower=True,check_finite=False)
        V=whiten(L,X);r=whiten(L,y)
        u,v,_=np.linalg.svd(V,full_matrices=False);ok=v>v.max()*1.e-9
        Q=u[:,ok];r=r-Q@(Q.T@r);rss=r@r;df=len(t)-sum(ok)
        if df<4:raise ValueError('unsupported nuisance model')
        value=rss+2.*sum(np.log(L if L.ndim==1 else np.diag(L)))+2.*sum(np.log(v[ok]))
        return SimpleNamespace(s=s,t=t,y=y,r=r,rss=rss,scale=np.sqrt(rss/df),dof=df,Q=Q,L=L,score=value,reml=dict(zip(labels,jit)),jitter=float(np.median(j)))
    h0=np.log(np.clip([scatter(y[k==j])for j in range(len(labels))],1.,500.))
    best=minimize(lambda p:solve(p).score,h0,method='L-BFGS-B',bounds=[(-2.,7.)]*len(h0),options={'maxiter':100,'ftol':2.e-11})
    return solve(best.x)
def periods(s):
    a=s.params['inner'];b=s.params['outer']
    n=max(200,int(np.ceil(24.*np.ptp(s.t)*(1./a-1./b))))
    return 1./np.linspace(1./b,1./a,n+1)
