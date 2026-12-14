"""Joint discovery accounting with separate stars, paired, sign-symmetric nulls and period aliases."""
from ro_model import *
NREP=4095
SEEDS={'HD':176986,'GJ':328130}
TAGS=[('white',0.),('night',1.),('week',7.),('lunar',29.53),('rotation',36.05),('season',91.)]
TRACKS=('base','proxy')
def nulls(grids,n=NREP):
    a=grids['base'].a;t=a.t;h=a.host;rng=np.random.default_rng(SEEDS[h]);out=[]
    if any(not np.array_equal(g.a.t,t)for g in grids.values()):raise ValueError('pairing')
    for tag,w in TAGS:
        if tag=='rotation':w=ROT[h]
        ix=np.unique(np.floor((t-EPOCH)/max(w,1.)),return_inverse=True)[1]
        # With fewer than 11 blocks no corrected 1% sign test can have support.
        # Compare exact sign orbits separately. Use a continuous centered block multiplier
        # with the Bartlett covariance from a random-origin partition for these two cells.
        continuous=(w>0. and int(max(ix)+1)<11)
        if continuous:
            corr=np.maximum(0.,1.-np.abs(t[:,None]-t[None,:])/w)
            root=np.linalg.cholesky(corr+np.eye(len(t))*1.e-10)
        for offset in range(0,n,128):
            count=min(n-offset,128)
            draws=rng.standard_normal((len(t),count))if not w else rng.choice([-1.,1.],size=(int(np.max(ix))+1,count))[ix]
            if continuous:draws=root@rng.standard_normal((len(t),count))
            x=[]
            for name in TRACKS:
                g=grids[name];b=g.a
                z=draws*b.r[:,None]if w else draws
                q=z-b.q@(b.q.T@z)
                x.append(np.max(score(g,q),axis=0))
            for i in range(count):out.append(dict(host=h,model=tag,trial=offset+i,base=x[0][i],proxy=x[1][i],maximum=max(x[0][i],x[1][i])))
    return out
def discrete(grids):
    a=grids['base'].a;t=a.t;h=a.host;out=[]
    for tag,w in [('rotation',ROT[h]),('season',91.)]:
        ix=np.unique(np.floor((t-EPOCH)/w),return_inverse=True)[1]
        size=int(max(ix)+1)
        if size>=11:continue
        if h!='GJ'or size>{'rotation':10,'season':6}[tag]:raise ValueError('calendar grain')
        # The squared grid statistic is invariant to simultaneous sign reversal.
        mask=1.-2.*((np.arange(2**(size-1))[None,:]>>np.arange(size)[:,None])&1)
        paired=[]
        for key in TRACKS:
            g=grids[key];b=g.a;draw=b.r[:,None]*mask[ix]
            paired.append(np.max(score(g,draw-b.q@(b.q.T@draw)),axis=0))
        for j,row in enumerate(np.maximum(*paired)):
            out.append(dict(host=h,model=tag,blocks=size,trial=j,maximum=row))
    return out
def fap(null,q,exact):
    x={}
    for k,w in TAGS:
        ref=np.array([r['maximum']for r in null if r['model']==k])
        x['p_'+k]=(1.+np.sum(ref>=q))/(1.+len(ref))
    # The two tracks are in the same simulated maximum. Also count two stars and four candidate ranks.
    sub={}
    for k in ('season','rotation'):
        values=[v['maximum']for v in exact if v['model']==k]
        sub['exact_'+k]=np.mean(np.array(values)>=q-1.e-7)if values else np.nan
    return dict(**x,p_adjusted=min(1.,8.*max(x.values())),**sub)
def priors(h):
    if h=='GJ':
        groups={'known':[241.8,3771.,4100.],'rotation':[35.,37.5,40.],'cycle':[2020.]}
    else:
        groups={'known':[6.49164,6.4898,16.8124,16.8191,61.376],'rotation':[35.75461851,35.9,36.05],'cycle':[2432.],
                'past':[num(r['p'])for r in read(RO/'old_periods.csv')]}
    groups['calendar']=[Y,29.530588853,27.32166]
    return groups
def aliases(a,p):
    f=1./p;T=np.ptp(a.t);out=[]
    for group,periods in priors(a.host).items():
        for p0 in periods:
            for m in ((1.,2.,3.)if group=='known'else(1.,2.)if group in ('rotation','calendar')else(1.,)):
                for y in range(-2,3):
                    for d in ((0.,1.,-1.,1.0027379093,-1.0027379093)if p0<5. else(0.,)):
                        alias=d+y/Y;v=abs(m/p0+alias)
                        if v<1.e-8:continue
                        gap=abs(f-v);width=max(.75/T,{'rotation':.025,'calendar':.003}.get(group,.0015)*v)
                        if gap>3.*width:continue
                        w=abs(np.mean(np.exp(2j*np.pi*alias*(a.t-EPOCH))))
                        mask=gap<=width and (not (y or d)or w>=.25)
                        if group=='past':mask=mask and not(y or d)
                        if group=='calendar':mask=mask and not(y or d)
                        out.append(dict(origin=group,period=p0,factor=m,year=y,daily=d,trial=1./v,gap_cycles=gap*T,relative=gap/width,window=w,veto=int(mask)))
    return sorted(out,key=lambda r:r['relative'])
def peaks(g):
    s=score(g);f=g.f;step=f[1]-f[0];a=g.a;out=[]
    for i in np.argsort(s)[::-1]:
        if (i and s[i-1]>s[i])or(i+1<len(s)and s[i+1]>s[i])or any(abs(f[i]-x['frequency'])*np.ptp(a.t)<.85 for x in out):continue
        opt=minimize_scalar(lambda u:-coef(a,1./u)['Q'],bounds=(max(f[0],f[i]-step),min(f[-1],f[i]+step)),method='bounded',options={'xatol':1.e-14})
        pick=coef(a,1./opt.x);hist=aliases(a,pick['P'])
        z=coef(a,1./f[i])['Q']
        if abs(z-s[i])>1.e-6:raise ValueError('scan disagreement')
        out.append(dict(host=a.host,track=a.mode,rank=len(out)+1,frequency=f[i],grid=z,ngrid=len(f),**pick,near=len(hist),veto=' '.join(sorted(set(x['origin']for x in hist if x['veto'])))))
        if len(out)>=12:break
    return out
def coverage(a,pk):
    p=pk['P'];h=a.host;u=unit(pk);z=wave(a.t,p)
    deriv=2.*np.pi*(a.t-EPOCH)*(u[1]*z[:,0]-u[0]*z[:,1])*pk['K']
    x=a.A@np.column_stack([z,deriv])
    cov=np.linalg.pinv(x.T@x,rcond=1.e-12)*pk['noise']**2
    rows=[r for r in mk()if r['host']==h and r['role']=='R']
    t=np.array([r['time']for r in rows]);amp=pk['K']
    H=np.c_[np.full(len(t),-u[1]/(2*np.pi*amp)),np.full(len(t),u[0]/(2*np.pi*amp)),-(t-EPOCH)]
    unc=np.sqrt(np.maximum(0.,np.sum((H@cov)*H,axis=1)))
    def estimate(times,mode):
        X=matrix(h,times,np.repeat('R',len(times)),mode)
        w=wave(times,p)@u
        return np.linalg.norm(w-X@np.linalg.lstsq(X,w,rcond=1.e-10)[0])*amp/1.8
    stress=estimate(t,'normal'if h=='HD'else'future')
    disjoint=np.array([r['time']for r in rows if r['independent_prior']]);allfree=np.array([r['time']for r in rows if r['disjoint_all']])
    return dict(perr=p*p*np.sqrt(max(cov[2,2],0.)),phase_max=max(unc),phase_median=np.median(unc),bins=len(set(np.floor((t%p)/p*8))),R=estimate(t,'transfer'),refit=stress,untouched=estimate(disjoint,'transfer'),strict=estimate(allfree,'transfer'))
def contenders(a,pk):
    p=pk['P'];f=1./p;T=np.ptp(a.t)
    aliases0=[('shift %.7f %+d'%(d,y),abs(f+d+y/Y))for d in (0.,-1.,1.,-1.0027379093,1.0027379093)for y in range(-2,3)if d or y]
    aliases0.extend([('half',2.*f),('twice',.5*f)])
    for group,source in priors(a.host).items():
        for p0 in source:
            if group=='known':continue
            aliases0.append((group+' %.8f'%p0,1./p0))
    out=[]
    for name,v in aliases0:
        if v<.0003 or abs(f-v)<.85/T:continue
        fits=[]
        for u in v+np.linspace(-.41,.41,8)/T:
            if u<=0. or np.min(np.linalg.svd(a.A@wave(a.t,1./u),compute_uv=False))<.01:continue
            fits.append(coef(a,1./u))
        if not fits:continue
        best=max(fits,key=lambda x:x['Q'])
        l=wave(a.t,best['P']);X=a.A@l;w=a.A@(wave(a.t,p)@unit(pk))
        q=np.linalg.qr(X,mode='reduced')[0];rho=np.linalg.norm(q.T@w)/np.linalg.norm(w)
        z=w-q@(q.T@w);b=a.r-q@(q.T@a.r)
        beta=z@b/(z@z);err=np.linalg.norm(b-z*beta)/np.sqrt((a.nu-3)*(z@z))
        out.append(dict(other=name,period=best['P'],gain=pk['Q']**2-best['Q']**2,Qother=best['Q'],rho=rho,conditional=beta/err))
    return out
