"""Historical RV models, common trial basis, independent signed predictions."""
from co_data import *
from scipy.linalg import solve_triangular,cholesky
from scipy.optimize import minimize_scalar,least_squares
from scipy.stats import f as fstat
CLOCKS={'c00':[],'c01':[],'c02':[4.215,38.021,123.01],'c03':[44.505],'c04':[6.267823,123.1]}
WIDTH={'c02':[.0018,.12,1.25],'c03':[1.18]}
ROT={'c00':15.6544,'c01':21.4,'c02':29.,'c03':32.,'c04':18.3}
PROBES={'c00':[15.6544,29.4661,937.,1018.],'c01':[21.4,57.,360.8],'c02':[29.,92.,120.,123.15,180.,390.],'c03':[44.505,32.],'c04':[6.267823,123.1,2088.7]}
NORM='main'
def scientific(rows):
    for i in range(4):yield series(rows,'c%02d'%i)
    yield series(rows,'c02',join=True)
def signal(t,p):
    q=2*np.pi*(t-REF)/p;return np.column_stack([np.cos(q),np.sin(q)])
def activity(s,name):
    # Scale by epoch, cap each robust z at 5, set absent proxies to the era median.
    v=s.act[:,PROXY.index(name)];out=np.zeros(len(v));use=False
    for area in np.unique(s.era):
        m=(s.era==area)&np.isfinite(v)
        if sum(m)<16 or sum(m)<.70*sum(s.era==area):continue
        base=np.median(v[m]);sd=medscatter(v[m])
        if sd<=1.e-14:sd=np.std(v[m])
        if sd<=1.e-14:continue
        out[m]=np.clip((v[m]-base)/sd,-5.,5.);use=True
    return out if use else None
def features(s,mode='main'):
    t=s.t;time=(t-np.mean(t))/np.ptp(t);cols={str(g):(s.era==g)*1. for g in sorted(set(s.era))}
    if mode!='flat':cols['trend']=time
    if mode not in ('simple','flat','diagnostics'):
        names=['dLW','CRX','Halpha','RHKp','SVal']
        if mode=='rich':names+=['NaD1','NaD2','FWHMDRS','BIS','Contrast','BERV']
        for n in names:
            v=activity(s,n)
            if v is not None:cols[n]=v
    if mode=='curve':cols['quad']=time*time
    probe=[]
    if mode in ('annual','strong'):probe+=[365.2568983,365.2568983/2]
    if mode in ('rotation','strong'):probe+=[ROT[s.id],.5*ROT[s.id]]
    if mode in ('published','strong'):
        if s.id=='c00':probe+=[937.,29.4661]
        if s.id=='c01':probe+=[360.8] if mode!='strong' else []
        if s.id=='c02':probe+=[390.]
    for p in probe:cols['c'+str(p)],cols['s'+str(p)]=signal(t,p).T
    return np.column_stack(list(cols.values()))
def known(t,p,exc=-1,harm=False):
    cols=[]
    for i,per in enumerate(p):
        if exc==i:continue
        cols.append(signal(t,per))
        if harm:cols.append(signal(t,per/2))
    return np.column_stack(cols)if cols else np.empty((len(t),0))
def design(s,periods,mode='main',exc=-1):
    return np.c_[features(s,mode),known(s.t,periods,exc,mode=='harmonic')]
def minimize_clocks(s):
    p=list(CLOCKS[s.id])
    if s.id not in WIDTH:return p
    base=features(s);w=1./s.err
    for iteration in range(3):
        for i,(p0,wid) in enumerate(zip(CLOCKS[s.id],WIDTH[s.id])):
            H=np.c_[base,known(s.t,p,exc=i)]
            a=build(s,H);trial=np.linspace(p0-wid,p0+wid,81)
            vals=grid(a,trial).gain;j=int(np.argmax(vals))
            low,high=trial[max(j-1,0)],trial[min(j+1,len(trial)-1)]
            q=minimize_scalar(lambda v:-grid(a,[v]).gain[0],bounds=(low,high),method='bounded',options={'xatol':1.e-10})
            p[i]=float(q.x)
    return p
def giant(t,params):
    p,tp,e,w,k=params;anom=np.remainder(2.*np.pi*(t-(2458388.6+tp))/p+np.pi,2.*np.pi)-np.pi
    E=anom.copy()
    for _ in range(12):E-=(E-e*np.sin(E)-anom)/(1.-e*np.cos(E))
    den=1.-e*np.cos(E);cv=(np.cos(E)-e)/den;sv=np.sqrt(1.-e**2)*np.sin(E)/den
    return k*((cv+e)*np.cos(w)-sv*np.sin(w))
def men(s):
    assert s.id=='c04'
    base=design(s,CLOCKS[s.id],'main')
    def residual(q):
        x=base/s.err[:,None];y=(s.y-giant(s.t,q))/s.err
        return y-x@np.linalg.lstsq(x,y,rcond=None)[0]
    configs=[]
    for flip in (0.,np.pi):
        w=np.radians(-30.1)+flip
        sol=least_squares(residual,[2088.8,0.,.642,w,192.4],bounds=([2070.,-80.,.45,w-1.,100.],[2110.,80.,.78,w+1.,260.]),x_scale=[1.,10.,.01,.05,3.],max_nfev=140)
        configs.append(sol)
    use=min(configs,key=lambda x:x.cost)
    q=use.x;g=giant(s.t,q)
    d=np.array([1.e-3,1.e-3,1.e-6,1.e-6,1.e-3])
    basis=np.column_stack([(giant(s.t,q+step)-giant(s.t,q-step))/(2*size)for step,size in zip(np.diag(d),d)])
    return q,g,basis
def whiten(L,X):
    if L.ndim==1:return X/L if X.ndim==1 else X/L[:,None]
    return solve_triangular(L,X,lower=True,check_finite=False)
def build(s,X,y=None,red=False):
    if y is None:y=s.y
    if red:
        dt=abs(s.t[:,None]-s.t[None,:]);r=ROT[s.id]
        V=np.diag(s.err**2)+.60*np.exp(-dt/36.)+.45*np.cos(2.*np.pi*dt/r)*np.exp(-dt/55.)
        L=cholesky(V,lower=True,check_finite=False)
    else:L=s.err
    A=whiten(L,X);v=whiten(L,y)
    U,st,_=np.linalg.svd(A,full_matrices=False);Q=U[:,st>st.max()*1.e-10]
    z=v-Q@(Q.T@v);dof=len(v)-Q.shape[1]
    if dof<8:raise ValueError('low nuisance rank')
    return SimpleNamespace(L=L,Q=Q,r=z,rss=z@z,dof=dof,t=s.t,y=y,s=s,scale=float(np.sqrt(z@z/dof)))
def fit(s,p,mode='main',exc=-1,y=None):
    return build(s,design(s,p,mode,exc),y,mode in ('red','strong'))
def project(a,V):
    U=whiten(a.L,V)
    return U-a.Q@(a.Q.T@U)
def grid(a,periods):
    # Simultaneous weighted quadratures, Gram-Schmidt orthogonalization.
    p=np.atleast_1d(periods).astype(float)
    angle=2*np.pi*(a.t[:,None]-REF)/p
    x=project(a,np.cos(angle));y=project(a,np.sin(angle))
    u=np.sqrt(np.sum(x*x,axis=0));c=x/u;v=np.sum(c*y,axis=0)
    y-=v*c;z=np.sqrt(np.sum(y*y,axis=0));d=y/z
    if min(u.min(),z.min())<1.e-8:raise ValueError('singular sinusoid')
    A=a.r@c;B=a.r@d;gain=A**2+B**2;bs=B/z;bc=(A-v*bs)/u
    return SimpleNamespace(p=p,gain=gain,c=c,d=d,bc=bc,bs=bs,amp=np.hypot(bc,bs),phase=np.arctan2(bs,bc),fraction=gain/a.rss,u=u,v=v,z=z)
def signed(a,h):
    v=project(a,h);m=v@v;beta=v@a.r/m
    e=np.sqrt(max(0.,a.rss-beta*beta*m)/((a.dof-1)*m))
    return float(beta),float(e),float(beta/e)
def point(a,p):
    z=grid(a,[p]);amp=z.amp[0];u=z.u[0];v=z.v[0];w=z.z[0]
    cov=np.array([[1./u**2+(v/u/w)**2,-v/u/w**2],[-v/u/w**2,1./w**2]])
    direction=np.array([z.bc[0],z.bs[0]])/amp
    var=(a.rss-z.gain[0])/(a.dof-2)
    err=np.sqrt(var*(direction@cov@direction))
    F=(z.gain[0]/2)/var
    return dict(P=float(p),A=amp,error=err,phase=z.phase[0],mass=amp/K(1.,p,a.s.star['mass']),raw_z=amp/err,frac=z.fraction[0],p_fixed=fstat.sf(F,2,a.dof-2))
def fixed(s,p):
    a=fit(s,p);f1=min(s.star['inner'],s.star['inner_alt']);f2=max(s.star['outer'],s.star['outer_alt'])
    f=np.linspace(1./f2,1./f1,1+max(240,int(np.ceil(np.ptp(a.t)*(1./f1-1./f2)*18.))))
    return a,1./f
