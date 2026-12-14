"""Two-instrument circular search with common amplitude and phase, independent nuisance models."""
from nd_reduce import *
from scipy.linalg import cholesky,solve_triangular
from scipy.optimize import minimize_scalar
STAR={v['hostname']:v for v in read(ND/'stars.csv')}
EPOCH=2459000.
ORI={s:ROT[s][0]for s in ROT}
def strength(star,p):return K(1.,p,num(STAR[star]['st_mass']))
def template(t,p):
    h=(t-EPOCH)*(2.*np.pi/p);return np.column_stack([np.sin(h),np.cos(h)])
def nuisance(s,mode):
    t=s.t;y=s.star;x=(t-t.mean())/np.ptp(t)
    cols=[np.ones(len(t)),x]
    if mode in ('quadratic','full'):cols.append(x*x)
    clocks=KNOWN[y][:]
    if mode=='control':clocks.remove(PSTAR[y][0])
    if y==LA and (len(t)<55 or mode=='quadratic'):clocks=[v for v in clocks if v!=2946.]
    if mode=='rotation':clocks+={BA:[145.,72.5],LA:[48.,24.],NE:[57.22]}[y]
    else:clocks+=ROT[y]
    if mode=='harmonics' and len(t)>40:clocks+=OTHER[y]
    if mode=='period':
        if y==BA:clocks=[2.34009,3.1533,4.124,6.739,142.,71.]
        if y==LA:clocks=[12.946,56.15,28.075]+([3190.]if len(t)>55 else[])
    if mode=='full'and len(t)>80:clocks+=OTHER[y]+([145.,48.]if y==BA else[48.,55.])
    if mode in ('seasonal','full'):clocks.append(365.25)
    if mode=='seasonal'and len(t)>80:
        groups=np.floor((t-2457300.)/365.25).astype(int)
        for g in np.unique(groups):
            mask=groups==g
            if mask.sum()>=10:cols.append(mask*1.)
    for p in clocks:cols.extend(template(t,p).T)
    if mode in ('activity','seasonal','full'):
        use=['dlw','halpha','ccf_bis','driftval','diff']
        if mode=='seasonal':use=['berv','airmass','extsnr','drift']
        for k in use:
            v=s.act.get(k)
            if v is None or np.isfinite(v).sum()<.8*len(t)or np.nanstd(v)<1.e-10:continue
            cols.append(np.nan_to_num((v-np.nanmean(v))/np.nanstd(v)))
    return np.column_stack(cols)
def ortho(z):
    u,w,_=np.linalg.svd(z,full_matrices=False);return u[:,w>w[0]*1.e-9]
def arm(s,mode='base'):
    U=nuisance(s,mode);q=ortho(U);r=s.y-q@(q.T@s.y)
    floor=.7 if s.inst=='N'else .8
    j=math.sqrt(max(floor**2,mad(r)**2-np.median(s.e**2)))
    std=np.hypot(s.e,j);W=np.diag(1./std)
    if mode in ('red','red2'):
        dt=s.t[:,None]-s.t[None,:];P=ORI[s.star]
        cov=np.diag(s.e**2+.32*j*j)+j*j*(.48*np.exp(-.5*(dt/(3.*P))**2-1.8*np.sin(np.pi*dt/P)**2)+.20*np.exp(-abs(dt)/8.))
        if mode=='red2':
            cov=np.diag(s.e**2+.33*j*j)+j*j*(.44*np.exp(-.5*(dt/(1.5*P))**2-1.2*np.sin(np.pi*dt/P)**2)+.23*np.exp(-abs(dt)/27.))
        W=solve_triangular(cholesky(cov,lower=True),np.eye(len(s.t)),lower=True)
    q=ortho(W@U);y=W@s.y;z=y-q@(q.T@y)
    return Bag(s=s,t=s.t,n=len(s.t),j=j,W=W,q=q,z=z)
def project(x,v):
    y=x.W@v;return y-x.q@(x.q.T@y)
def problem(sets,star,mode='base',pipe='primary'):
    parts=sets[star,pipe];return [arm(x,mode)for x in parts]
def grid(star,ls):
    times=np.concatenate([a.t for a in ls]);span=np.ptp(times)
    l=1./num(STAR[star]['pout']);u=1./num(STAR[star]['pin'])
    f=np.linspace(l,u,1+math.ceil(12.*(u-l)*span));v=[]
    for a in ls:
        ph=(a.t[:,None]-EPOCH)*(2.*np.pi*f)
        v.append(project(a,np.stack([np.sin(ph),np.cos(ph)],axis=2).reshape(a.n,-1)))
    x=np.vstack(v);c=x[:,::2];d=x[:,1::2];c=c/np.linalg.norm(c,axis=0)
    d=d-c*np.sum(c*d,axis=0);d=d/np.linalg.norm(d,axis=0)
    y=np.hstack([a.z for a in ls]);z=np.hypot(y@c,y@d)
    if not np.all(np.isfinite(z)):raise ValueError('singular grid')
    return Bag(ls=ls,t=times,span=span,f=f,p=1./f,c=c,d=d,y=y,z=z)
def fit(ls,p):
    star=ls[0].s.star
    A=np.vstack([project(a,template(a.t,p))for a in ls]);y=np.hstack([a.z for a in ls])
    cov=np.linalg.pinv(A.T@A,rcond=1.e-12);b=cov@(A.T@y)
    K=np.linalg.norm(b);e=np.sqrt(b@cov@b)/max(K,1.e-15)
    return dict(P=float(p),Q=np.linalg.norm(A@b),K=K,eK=e,M=K/strength(star,p),eM=e/strength(star,p),
                phase=np.arctan2(b[1],b[0])/(2.*np.pi),sin=b[0],cos=b[1],c11=cov[0,0],c12=cov[0,1],c22=cov[1,1])
def unit(q):
    v=np.array([q['sin'],q['cos']]);return v/np.linalg.norm(v)
def directed(ls,wave):
    v=np.hstack([project(a,wave(a.t))for a in ls]);z=np.hstack([a.z for a in ls]);n=np.linalg.norm(v)
    if n<1.e-9:return dict(amp=0.,error=np.inf,z=0.,flip=0.)
    q=v@z/n;return dict(amp=q/n,error=1./n,z=q,flip=-q)
def project_phase(ls,q):
    return directed(ls,lambda t:template(t,q['P'])@unit(q))
def peaks(g):
    out=[]
    for i in np.argsort(-g.z):
        f=g.f[i]
        if any(abs(f-v['fgrid'])*g.span<1. for v in out):continue
        lo=g.f[max(i-1,0)];hi=g.f[min(len(g.f)-1,i+1)]
        u=minimize_scalar(lambda f:-fit(g.ls,1./f)['Q'],method='bounded',bounds=(lo,hi),options={'xatol':1.e-12})
        if u.success and -u.fun>g.z[i]:f=u.x
        out.append(dict(rank=len(out)+1,fgrid=g.f[i],gridQ=g.z[i],**fit(g.ls,1./f)))
        if len(out)>=12:break
    return out
def slice_set(x,mask):
    return Bag(star=x.star,inst=x.inst,t=x.t[mask],y=x.y[mask],e=x.e[mask],act={k:y[mask]for k,y in x.act.items()})
def known_wave(s,t):
    if s==NE:return -np.sin((t-2459070.90)*(2.*np.pi/15.04))
    # Fixed NEA stellar velocity convention; also report opposite phases.
    p,e,w,tp={BA:(3.1542,.030,3.80,2460243.38),LA:(12.9394,.063,-30.,2456307.8)}[s]
    w=np.radians(w);M=2*np.pi*(t-tp)/p;E=M.copy()
    for _ in range(8):E-=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
    f=2*np.arctan2(np.sqrt(1.+e)*np.sin(E/2.),np.sqrt(1.-e)*np.cos(E/2.))
    return np.cos(f+w)+e*np.cos(w)
def controls(sets):
    checks=[]
    for star in ACTIVE:
        limbs=problem(sets,star,'control')
        if not limbs:continue
        p,k0=PSTAR[star]
        for inst in ['combined','N','V']:
            ls=[v for v in limbs if inst=='combined'or v.s.inst==inst]
            if not ls:continue
            s=fit(ls,p);sig=directed(ls,lambda t:known_wave(star,t));exp=k0/sig['error']
            # The GJ 3929 c and GJ 411 b controls must recover. Barnard b is a power-limited diagnostic.
            good=s['Q']>=3.5 and sig['z']>=2. and .3*k0<sig['amp']<2.5*k0 and (inst!='combined'or len(ls)==2)
            checks.append(dict(star=star,inst=inst,at=p,Q=s['Q'],K=s['K'],expected=exp,**sig,passes=int(good)))
        if len(limbs)==2:
            ls=[v for v in limbs if v.s.inst=='N'];vset=[v for v in limbs if v.s.inst=='V']
            vfit=fit(vset,p);s=fit(ls,p);sig=project_phase(ls,vfit)
            checks.append(dict(star=star,inst='V to N',at=p,Q=s['Q'],K=s['K'],expected=k0/sig['error'],**sig,passes=int(sig['z']>0.)))
    return checks
