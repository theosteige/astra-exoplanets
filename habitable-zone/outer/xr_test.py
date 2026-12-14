"""Shared nulls across the two discovery models, alternative clocks and timing precision."""
from xr_model import *
TRACKS=['base','proxy']
NREP=4095
TAGS=('white','day','week','lunar','rotation','season','halfyear')
def nulls(group,n):
    a=group['base'].a;t=a.t;h=a.host
    if any(not np.array_equal(g.a.t,t)for g in group.values()):raise ValueError('coupled tracks')
    rng=np.random.default_rng(217991+int(h));answer=[]
    for tag,w in zip(TAGS,[0.,1.,7.,29.530588,ROT[h],91.,Y/2.]):
        # Site nights for daily sign flips, common bins on the absolute time axis for longer blocks.
        stamp=[night(q,k)for q,k in zip(t,a.unit)]if w==1. else np.floor((t-EPOCH)/max(w,1.))
        keys,idx=np.unique(stamp,return_inverse=True);nb=len(keys)
        if w and nb<12:raise ValueError('coarse signs')
        for i in range(0,n,128):
            count=min(128,n-i);d=rng.choice([-1.,1.],size=(nb,count))[idx]if w else rng.standard_normal((len(t),count))
            p=[]
            for k in TRACKS:
                g=group[k];b=g.a
                r=d*b.r[:,None]if w else d
                z=r-b.q@(b.q.T@r);p.append(np.max(score(g,z),axis=0))
            answer.extend(dict(host=h,model=tag,blocks=nb,rep=i+j,base=p[0][j],proxy=p[1][j],maximum=max(p[0][j],p[1][j]))for j in range(count))
    return answer
def fap(null,q):
    v={'p_'+k:(1.+np.count_nonzero(t>=q))/(1.+len(t))for k,t in null.items()}
    return dict(**v,adjusted=min(1.,8.*max(v.values())))
def priors(h):
    p={'year':[Y,Y/2.,365.25,29.530588,27.32166]}
    if h=='164':
        p.update(known=[1198.5,1207.,1201.1,1155.,75.817,75.765,75.74,12.458,12.4584,41.763],rotation=[41.6,41.63,42.,42.3,42.31,42.2])
    else:
        p.update(known=[17.0431,17.0495,17.0503,17.054,17.038,95.233,95.4,95.5],rotation=[43.65,42.9,43.,44.8,14.7,13.9],cycle=[3500.,4970.,3000.],internal=[num(x['p'])for x in read(DATE/'prior_names.csv.gz')])
    return p
def aliases(a,p):
    T=np.ptp(a.t);f=1./p;out=[]
    for kind,periods in priors(a.host).items():
        for old in periods:
            for factor in ([1.,2.,3.,4.,.5]if kind in ('known','rotation','internal')else [1.,2.,.5]):
                j=factor/old
                for y in range(-2,3):
                    for d in (0.,-1.,1.,-1.0027379093,1.0027379093):
                        if kind=='year'and(d or y or factor!=1.):continue
                        g=abs(j+y/Y+d);gap=T*abs(g-f)
                        if g<=0. or gap>1.25:continue
                        freq=abs(j-f);window=max(abs(np.mean(np.exp(2j*np.pi*(a.t-EPOCH)*df)))for df in(freq,j+f))
                        direct=not(d or y);internal=kind=='internal'
                        hard=gap<=.85 and(direct or window>=.30)and not internal
                        out.append(dict(source=kind,period=old,factor=factor,year=y,day=d,alias=1./g,gap_cycles=gap,window=window,veto=int(hard),internal=int(internal)))
    return sorted(out,key=lambda u:u['gap_cycles'])
def peaks(g):
    a=g.a;f=g.f;q=score(g);out=[];T=np.ptp(a.t)
    for k in np.argsort(q)[::-1]:
        if (k>0 and q[k-1]>q[k])or(k+1<len(f)and q[k+1]>q[k])or any(abs(x['frequency']-f[k])*T<.85 for x in out):continue
        xy=(f[max(0,k-1)],f[min(len(f)-1,k+1)])
        fit=minimize_scalar(lambda v:-coef(a,1./v)['Q'],bounds=xy,method='bounded',options={'xatol':1.e-14})
        r=coef(a,1./fit.x);at=coef(a,1./f[k]);hist=aliases(a,r['P'])
        if abs(q[k]-at['Q'])>1.e-6:raise ValueError('grid mismatch')
        veto=' '.join(sorted(set(v['source']for v in hist if v['veto'])))
        out.append(dict(host=a.host,track=a.mode,rank=len(out)+1,frequency=f[k],ngrid=len(f),grid=q[k],**r,veto=veto,internal=int(any(v['internal']for v in hist)),n_aliases=len(hist)))
        if len(out)>=14:break
    return out
def coverage(a,pk,calendar):
    p=pk['P'];u=unit(pk);X=wave(a.t,p);e=pk['K']
    deriv=2.*np.pi*(a.t-EPOCH)*(u[1]*X[:,0]-u[0]*X[:,1])*e
    G=a.A@np.column_stack([X,deriv])
    if np.linalg.matrix_rank(G)!=3:raise ValueError('imprecise phase')
    C=np.linalg.inv(G.T@G)*pk['noise']**2
    h=a.host
    def times(tag):return np.array([q['bjd']for q in calendar if q['host']==h and q['role']==tag])
    t=times('R')
    H=np.c_[np.full(len(t),-u[1]/(2.*np.pi*e)),np.full(len(t),u[0]/(2.*np.pi*e)),-(t-EPOCH)]
    sigma=np.sqrt(np.maximum(np.sum((H@C)*H,axis=1),0.))
    def z(tag,model,red=False):
        t0=times(tag);v=wave(t0,p)@u;lab=np.repeat('N',len(t0));M=design(t0,lab,h,model)
        if len(t0)-np.linalg.matrix_rank(M)<=8:return np.nan
        L=np.linalg.cholesky(covariance(t0,lab,'red'if red else'white'))
        x=solve_triangular(L,M,lower=True);y=solve_triangular(L,v,lower=True)
        return e*np.linalg.norm(y-x@np.linalg.lstsq(x,y,rcond=1.e-9)[0])
    return dict(sigma_p=p*p*np.sqrt(C[2,2]),sigma_phase=max(sigma),median_phase=np.median(sigma),R=z('R','transfer'),R_refit=z('R','base'),R_red=z('R','base',True),R_hard=z('R','hard'),R_prior=z('R_prior','transfer'),R_clean=z('R_clean','transfer'),R_bins=len(set(np.floor((t%p)/p*8))))

def contender_grid(a,pk):
    T=np.ptp(a.t);f=1./pk['P']
    v=[('half',2.*f),('twice',.5*f)]
    v.extend(('window %+.9f %d'%(d,y),abs(f+d+y/Y))for d in (0.,-1.,1.,-1.0027379093,1.0027379093) for y in range(-2,3)if d or y)
    for kind,values in priors(a.host).items():
        if kind=='known':continue
        v.extend(('%s %.9f'%(kind,x),1./x)for x in values)
    v.extend(('harmonic %d'%i,i/1198.5)for i in range(2,7)if a.host=='164')
    v.extend(('month %+.8f %d'%(d,y),abs(f+d+y/Y))for d in (1./29.530588,-1./29.530588)for y in range(-1,2))
    return [(n,b)for n,b in v if b>.0001 and abs(b-f)*T>=.80]
def rivals(a,pk):
    T=np.ptp(a.t);out=[]
    w=a.A@(wave(a.t,pk['P'])@unit(pk))
    for name,f in contender_grid(a,pk):
        fits=[]
        for v in f+np.linspace(-.4,.4,7)/T:
            if v<=0.:continue
            X=a.A@wave(a.t,1./v)
            if np.min(np.linalg.svd(X,compute_uv=False))<.025:continue
            fits.append(coef(a,1./v))
        if not fits:continue
        best=max(fits,key=lambda z:z['Q'])
        q=np.linalg.qr(a.A@wave(a.t,best['P']),mode='reduced')[0]
        rho=np.linalg.norm(q.T@w)/np.linalg.norm(w)
        x=w-q@(q.T@w);y=a.r-q@(q.T@a.r)
        value=x@y/(x@x);err=np.linalg.norm(y-value*x)/np.sqrt((a.nu-3)*(x@x))
        out.append(dict(source=name,period=best['P'],Qother=best['Q'],gain=pk['Q']**2-best['Q']**2,rho=rho,conditional=value/err))
    return out
