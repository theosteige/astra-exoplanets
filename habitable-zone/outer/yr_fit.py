"""Conditional GLS on the signed discovery calendars. Published signals treated as nuisance."""
from yr_reduce import *
from scipy.linalg import cholesky,solve_triangular
from scipy.optimize import minimize_scalar
EPOCH=2459000.
STAR={v['hostname']:v for v in read(YR/'priority.csv')}
ORI={S:2.704,G:77.8,A:21.1}
BODY={S:2938.,G:14.628,A:86.58}
ROT={S:[2.6869,2.7,2.704,2.705],G:[73.9,74.,76.79,77.8,82.,85.],A:[10.6,20.,21.1,21.3,22.,23.,28.8,30.,31.]}
BODIES={S:[2938.,2.68687],G:[14.5951,14.628],A:[86.54,86.58,86.592,86.78]}
PRIOR={S:[],G:[59.9824],A:[59.8578]}
def strength(star,p):return .08946*(365.25/p)**(1./3.)*num(STAR[star]['st_mass'])**(-2./3.)
def template(t,p):
    h=(t-EPOCH)*(2.*np.pi/p);return np.column_stack([np.sin(h),np.cos(h)])
def nuisance(s,mode):
    t=s.t;y=s.star;x=(t-t.mean())/np.ptp(t)
    cols=[np.ones(len(t)),x]
    if mode in ('quadratic','full'):cols.append(x*x)
    if y==C:return np.array(cols).T
    clocks=[]
    if y==S:
        p=2.6869 if mode=='rotation'else 2.704
        clocks=[p,p/2.,p/3.]
        if mode=='harmonics':clocks.extend([p/4.,p/5.,2938.])
        if mode=='full':clocks.extend([2.6869,2.6869/2.,2.6869/3.])
        if mode=='seasonal':
            groups=np.floor((t-2458500.)/365.25).astype(int)
            for g in np.unique(groups):
                mask=groups==g
                if mask.sum()>=10:
                    cols.append(mask*1.)
                    cols.extend(template(t,p).T*mask)
    else:
        if mode!='control':clocks.append(BODY[y] if mode!='period'else (14.5951 if y==G else 86.54))
        if mode in ('harmonics','full'):clocks.extend([BODY[y]/2.,ORI[y]/2.])
        if y==G:clocks+=[73.9 if mode=='rotation'else 77.8]
        if y==A:clocks+=[21.3,28.8]if mode=='rotation'else[21.1,30.]
        if mode=='full':clocks.extend([73.9,84.]if y==G else[10.6,28.8])
    if mode in ('seasonal','full'):clocks.append(365.25)
    for p in clocks:cols.extend(template(t,p).T)
    if mode in ('activity','seasonal','full'):
        allowed=['dlw','halpha','ccf_bis','CCFMFWHM','CCFMBISV','RV_DRIFT']
        if mode=='seasonal':allowed=['BERV','berv','AIRMASS','TLPEH2O','drift']
        for k in allowed:
            v=s.act.get(k)
            if v is None or np.isfinite(v).sum()<.8*len(t)or np.nanstd(v)<1.e-10:continue
            cols.append(np.nan_to_num((v-np.nanmean(v))/np.nanstd(v)))
    return np.column_stack(cols)
def ortho(z):
    u,w,_=np.linalg.svd(z,full_matrices=False);return u[:,w>w[0]*1.e-9]
def arm(s,mode='base'):
    U=nuisance(s,mode);q=ortho(U);r=s.y-q@(q.T@s.y)
    floor=2. if s.inst=='SP'else .8
    j=math.sqrt(max(floor**2,mad(r)**2-np.median(s.e**2)))
    std=np.hypot(s.e,j);W=np.diag(1./std)
    if mode=='red':
        dt=s.t[:,None]-s.t[None,:];P=ORI[s.star]
        cov=np.diag(s.e**2+.32*j*j)+j*j*(.48*np.exp(-.5*(dt/(3.*P))**2-1.8*np.sin(np.pi*dt/P)**2)+.20*np.exp(-abs(dt)/8.))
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
    return dict(P=float(p),Q=np.linalg.norm(A@b),K=K,eK=e,M=K/strength(star,p)if star!=C else 0.,eM=e/strength(star,p)if star!=C else 0.,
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
def ctrl_wave(t):
    p=2.64388312;e=.13827;omega=np.radians(351.)
    f0=np.pi/2.-omega
    E0=2*np.arctan2(np.sqrt(1.-e)*np.sin(f0/2.),np.sqrt(1.+e)*np.cos(f0/2.))
    M=2*np.pi*(t-2454510.80162)/p+E0-e*np.sin(E0);E=M.copy()
    for _ in range(10):E-=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
    f=2*np.arctan2(np.sqrt(1.+e)*np.sin(E/2.),np.sqrt(1.-e)*np.cos(E/2.))
    return np.cos(f+omega)+e*np.cos(omega)
def controls(sets):
    checks=[]
    for star in [C,G,A]:
        ls=problem(sets,star,'control')
        if not ls:continue
        p=2.64388312 if star==C else BODY[star]
        s=fit(ls,p)
        if star==C:w=ctrl_wave;label='known conjunction'
        elif star==A:w=lambda t:-np.sin((t-2458589.9)*(2*np.pi/86.592));label='published period and conjunction'
        else:
            v=next(a for a in ls if a.s.inst=='HN');f=v.t<=np.median(v.t)
            left,right=[arm(slice_set(v.s,use),'control')for use in [f,~f]]
            d=unit(fit([left],p));w=lambda t:template(t,p)@d;ls=[right];label='trained on earlier HN half'
        sig=directed(ls,w)
        checks.append(dict(star=star,at=p,Q=s['Q'],K=s['K'],source=label,**sig,passes=int((sig['z']>=3. and 6.<=sig['amp']<=34.)if star==C else s['Q']>=3.5 and sig['z']>0.)))
    return checks
