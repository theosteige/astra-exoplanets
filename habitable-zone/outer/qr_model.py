"""Fit only the sealed public discovery set. No reserve velocity or error is read."""
from qr_fetch import *
from scipy.linalg import solve_triangular,cholesky
from scipy.optimize import minimize_scalar
from types import SimpleNamespace
ALLOC='7be676a76f419069d3dc43b803230157fe9a8520be429e34e5171e495f72376a'
ROT={'q00':116.,'q01':140.,'q05':103.1}
def load(r,rows):
    k=r['id'];d=Q/'discovery'/(k+'.csv');m=json.loads(d.with_suffix('.json').read_bytes())
    if m['allocation']!=ALLOC or dig(d)!=m['extracted']or m['fields']!=r['fields'].split(',')+DATA[k]:raise ValueError('data integrity')
    z={x['recno']:x for x in read(d)}
    if len(rows)!=len(z)or set(z)!={x['recno']for x in rows}:raise ValueError('discovery only')
    rows=sorted(rows,key=lambda x:num(x['time_jd']));q=[z[x['recno']]for x in rows]
    if any(x['raw_time']!=b['BJD'] or b.get('Inst',x['instrument'])!=x['instrument'] for x,b in zip(rows,q)):raise ValueError('identity')
    v=np.array([[num(x[f])for f in DATA[k]]for x in q])
    t=np.array([num(x['time_jd'])for x in rows]);n=np.array([int(x['group'])for x in rows])
    ok=np.isfinite(t+v[:,0]+v[:,1])&(v[:,1]>0)
    t=t[ok];v=v[ok];n=n[ok]
    if len(set(n))<25:raise ValueError('insufficient discovery')
    h=r['host'];meta=inputs()[h];ctrl=[x for x in known()if x['hostname']==h]
    assert len(ctrl)==1
    return SimpleNamespace(v=k,host=h,r=meta,t=t,n=n,t0=t[0],err=v[:,1],act=v[:,2:],y=v[:,0]-np.median(v[:,0]),n_invalid=sum(~ok),ctrl=ctrl)
def subset_data(a,mask):
    u=vars(a).copy()
    for k in ('t','n','y','err','act'):u[k]=u[k][mask]
    return SimpleNamespace(**u)
def columns(t,p):
    return [np.cos(2.*np.pi*t/p),np.sin(2.*np.pi*t/p)]
def signed(t,ctrl):
    per=num(ctrl['pl_orbper'])
    if ctrl['pl_orbtper']:
        # Zero-phase convention in the static archive solution, as reported.
        return np.cos(2.*np.pi*(t-num(ctrl['pl_orbtper']))/per+np.radians(num(ctrl['pl_orblper'])))
    return -np.sin(2.*np.pi*(t-num(ctrl['pl_tranmid']))/per)
def nuisance(a,variant='main',rotation=None):
    dt=a.t-a.t0;t=(dt-dt.mean())/np.ptp(dt)
    cols=[np.ones(len(t))];names=['offset']
    if variant!='flat':cols.append(t);names.append('linear')
    if variant=='quadratic':cols.append(t*t);names.append('quadratic')
    for r in a.ctrl:
        if variant in ('signed','invert'):
            cols.append(signed(a.t,r)*(-1. if variant=='invert'else 1.));names.append('published')
        elif variant!='omit':
            cols.extend(columns(dt,num(r['pl_orbper'])));names.extend(['c','s'])
    if variant=='alternate':
        p={'q01':2.02,'q05':37.9}[a.v]
        cols.extend(columns(dt,p));names.extend(['alt_c','alt_s'])
    if variant=='activity':
        for j,v in enumerate(a.act.T):
            keep=np.isfinite(v)
            if keep.mean()<.9 or np.std(v[keep])<=0:continue
            x=np.where(keep,v,np.nanmedian(v))
            cols.append((x-x.mean())/x.std());names.append(DATA[a.v][j+2])
    if rotation is not None:
        for k in [1,2]:
            cols.extend(columns(dt,rotation/k));names.extend(['rot_c'+str(k),'rot_s'+str(k)])
    return np.array(cols).T,names
def residual(a,variant='main',rotation=None,fixjit=None):
    X,names=nuisance(a,variant,rotation)
    n=a.n;t=a.t-a.t0
    groups=(n[:,None]==n).astype(float)
    if variant=='white':groups=np.eye(len(n))
    if variant=='red':groups=.45*groups+.55*np.exp(-abs(t[:,None]-t)/7.)
    def base(jit):
        L=np.tril(cholesky(np.diag(a.err**2+.15**2)+groups*jit**2,lower=True,check_finite=False))
        Y=solve_triangular(L,np.c_[X,a.y],lower=True,check_finite=False)
        Y,z=Y[:,:-1],Y[:,-1]
        Q,R=np.linalg.qr(Y,mode='reduced');res=z-Q@(Q.T@z)
        score=res@res+2.*np.log(np.diag(L)).sum()+2.*np.log(abs(np.diag(R))).sum()
        return score,L,z,Q,R,res
    if fixjit is None:
        opt=minimize_scalar(lambda j:base(np.exp(j))[0],bounds=(np.log(.03),np.log(200.)),method='bounded')
        jit=np.exp(opt.x)
    else:jit=fixjit
    score,L,z,Q,R,res=base(jit)
    beta=solve_triangular(R,Q.T@z,check_finite=False)
    V=np.linalg.inv(R);sig=np.sqrt(np.diag(V@V.T))
    if not np.allclose(L@res,a.y-X@beta,atol=1.e-8):raise ValueError("factorization mismatch")
    return SimpleNamespace(score=score,L=L,Q=Q,z=z,res=res,beta=beta,sig=sig,names=names,jit=jit,cov=V@V.T,
                    wn=L@res,w=Q,span=np.ptp(t),n=len(a.t),rank=X.shape[1],t=t)
def basis(fit,freq):
    x=fit.t[:,None]*(2*np.pi*freq)
    # Two orthonormal GLS columns per frequency, with all nuisance columns projected out.
    F=solve_triangular(fit.L,np.column_stack((np.cos(x),np.sin(x))),lower=True,check_finite=False)
    F-=fit.Q@(fit.Q.T@F)
    c,s=np.hsplit(F,2)
    nc=np.linalg.norm(c,axis=0);c/=np.maximum(nc,1.e-10)
    dot=np.sum(c*s,axis=0);s-=c*dot
    ns=np.linalg.norm(s,axis=0);s/=np.maximum(ns,1.e-10)
    return c,s,nc,ns,dot
def scan(fit,freq):
    c,s,nc,ns,dot=basis(fit,freq)
    x=fit.res@c;y=fit.res@s
    b=y/np.maximum(ns,1.e-10);a=(x-b*dot)/np.maximum(nc,1.e-10)
    return x*x+y*y,a,b
def fixed(fit,p):
    dc,a,b=scan(fit,np.array([1./p]));return dict(gain=dc[0],a=a[0],b=b[0],k=np.hypot(a[0],b[0]))
