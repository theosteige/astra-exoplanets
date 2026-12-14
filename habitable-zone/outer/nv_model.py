"""Discovery velocities only. Physical controls and GLS with night-correlated jitter."""
from nv_fetch import *
from scipy.linalg import cholesky,solve_triangular
from scipy.optimize import minimize_scalar
from types import SimpleNamespace
ALLOC='cd67648eb21dc0be4436cbfcbfa8331a377a0f2d44f556987e1f5182637586ae'
def signwave(t,r,ecc=False):
    phase=2*np.pi*(t-num(r['pl_tranmid']))/num(r['pl_orbper'])
    e=num(r['pl_orbeccen'])if ecc else 0.
    if not e>0.:return -np.sin(phase)
    # Inferior conjunction at true longitude pi/2, negligible impact-parameter correction.
    w=np.radians(num(r['pl_orblper']));f=np.pi/2-w
    E0=np.arctan2(np.sqrt(1-e*e)*np.sin(f),e+np.cos(f))
    M=E0-e*np.sin(E0)+phase
    E=M.copy()
    for j in range(8):E-=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
    f=np.arctan2(np.sqrt(1-e*e)*np.sin(E),np.cos(E)-e)
    return np.cos(w+f)+e*np.cos(w)
def mask_transit(t,planets):
    keep=np.ones(len(t),bool)
    for c in planets:
        p=num(c['pl_orbper']);u=t-num(c['pl_tranmid']);dn=np.rint(u/p)
        width=num(c['pl_trandur'])/24.
        if not np.isfinite(width):width=.0756*num(c['st_rad'])*(p/num(c['st_mass']))**(1./3.)
        keep&=abs(u-p*dn)>.6*width
    return keep
def load(r,rows):
    v=r['id'];dest=D/'discovery'/(v+'.csv');receipt=json.loads(dest.with_suffix('.json').read_bytes())
    if receipt['allocation']!=ALLOC or receipt['extracted']!=dig(dest):raise ValueError('changed measurement file')
    values={z['recno']:z for z in read(dest)}
    if set(values)!={x['recno']for x in rows} or len(values)!=len(rows):raise ValueError('unallocated records')
    rows=sorted(rows,key=lambda x:float(x['time_jd']));q=[values[x['recno']]for x in rows]
    for a,b in zip(rows,q):
        if a['raw_time']!=b.get(r['stamp'])or b.get('Inst',a['instrument'])!=a['instrument']:raise ValueError('identity')
    t=np.array([num(x['time_jd'])for x in rows]);n=np.array([int(x['group'])for x in rows])
    m=np.array([[num(x[h])for h in DATA[v]]for x in q]);y=m[:,0];err=m[:,1]
    ok=np.isfinite(t+y+err)&(err>0.)
    t=t[ok];n=n[ok];err=err[ok];y=y[ok];m=m[ok]
    if len(t)<12:raise ValueError('too few rows')
    y=y-np.median(y)
    controls=sorted([q for q in read(D/'static.csv')if q['hostname']==r['host']],key=lambda x:num(x['pl_orbper']))
    if v=='v00':act=m[:,2:]
    elif v=='v02':act=m[:,[2,4]]
    else:act=np.empty((len(t),0))
    good=mask_transit(t,controls)
    return SimpleNamespace(v=v,host=r['host'],r=r,t=t,n=n,y=y,err=err,act=act,ok=good,ctrl=controls,n_invalid=int((~ok).sum()),t0=t[0])
def subset_data(a,mask):
    u=vars(a).copy()
    for k in ('t','n','y','err','act','ok'):u[k]=u[k][mask]
    return SimpleNamespace(**u)
def nuisance(a,variant='main',rotation=None):
    t=a.t-a.t0
    cols=[np.ones(len(t))];names=['offset']
    if variant!='flat':cols.append((t-np.mean(t))/np.ptp(t));names.append('drift')
    for r in a.ctrl:
        cols.append(signwave(a.t,r,variant=='ecc'));names.append(r['pl_name'])
        if variant=='free':
            cols.append(np.cos(2*np.pi*(a.t-num(r['pl_tranmid']))/num(r['pl_orbper'])));names.append(r['pl_name']+' quadrature')
    if variant=='activity':
        for j,col in enumerate(a.act.T):
            mid=np.nanmedian(col);s=np.nanstd(col)
            if not s>0 or np.isfinite(col).mean()<.9:continue
            cols.append((np.where(np.isfinite(col),col,mid)-mid)/s);names.append('activity'+str(j))
    if rotation is not None:
        for j in [1.,2.]:
            cols.extend([np.sin(2*np.pi*t*j/rotation),np.cos(2*np.pi*t*j/rotation)])
            names.extend(['rot-s'+str(j),'rot-c'+str(j)])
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
    return SimpleNamespace(score=score,L=L,Q=Q,z=z,res=res,beta=beta,sig=sig,names=names,jit=jit,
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
def pilot():
    for r,x,_ in registered(ALLOC):
        a=load(r,x);fit=residual(a)
        print(r['host'],len(a.t),'med err, raw rms, jitter',*[round(v,3)for v in (np.median(a.err),np.std(a.y),fit.jit)],'masked',int((~a.ok).sum()),'act',a.act.shape)
        print('known',[(n,round(float(b),2),round(float(s),2))for n,b,s in zip(fit.names[2:],fit.beta[2:],fit.sig[2:])])
if __name__=='__main__':pilot()
