"""Independent local profile challenge on a fixed, already selected clock."""
from types import SimpleNamespace as NS
import numpy as np
from scipy.special import log_ndtr,logsumexp
from search import CAD,mad,phase
from deep_kernel import baseline,scale

def match(t,u):
    # Signed offset of the *nearest* time u to t. No interpolation through gaps.
    if not len(u):return np.zeros(len(t),int),np.full(len(t),100.)
    j=np.minimum(np.searchsorted(u,t),len(u)-1)
    j-=(j>0)&(np.abs(u[j-1]-t)<np.abs(u[j]-t))
    return j,u[j]-t

def highpass(a):
    t=a.t;f=a.f-baseline(t,a.f,.48);s=a.s-baseline(t,a.s,.48)
    return np.column_stack([v/max(mad(v),scale(t,v),12.)for v in (f,s,f-s)])

def field(target,peers):
    t=target.t;B=[];resets=[];single=[];delta=[]
    for raw,flag in peers:
        j,dt=match(t,raw.t)
        good=np.abs(dt)<.30*CAD
        if np.mean(good)<.25:continue
        s=highpass(raw)[j]
        s[~good]=np.nan
        u=match(t,raw.reset)[1]
        B.append(s);resets.append(abs(u)<.65*CAD);delta.append(np.median(abs(dt[good])))
        if flag:single.append(s)
    assert len(B)>=20
    f,s,h=np.moveaxis(np.asarray(B),2,0)
    n=np.isfinite(f).sum(axis=0)
    row=lambda v:np.nan_to_num(np.nanmedian(v,axis=0))
    eq=.70*f+.30*s
    core=row(np.abs(eq))
    if single:
        q=row(np.asarray(single)[:,:,0])
    else:q=np.zeros(len(t))
    average=np.nan_to_num(np.nanmean(np.clip(eq,-3.5,3.5),axis=0))
    metric=np.mean(resets,axis=0)
    nearest=match(t,target.reset)[1]
    # Time from and to the bracketing reset proxy. These include quality gaps.
    rr=np.r_[-1.e5,target.reset,1.e5]
    j=np.searchsorted(rr,t)
    before=t-rr[j-1];after=rr[j]-t
    regular=(before+after<.48)&(before+after>.14)
    phi=np.where(regular,before/(before+after),0.)
    harmonic=[]
    for k in (1,2):
        for fun in (np.sin,np.cos):harmonic.append((fun(2.*np.pi*k*phi)-fun(0.))*regular)
    X=np.column_stack([row(f),row(s),row(h),row(abs(h)),average,metric,n/len(B),core,q,
                  np.exp(-before/.036),np.exp(-after/.036),regular,*harmonic])
    return NS(B=len(B),t=t,X=X,n=n,reset=metric,gap=abs(nearest),center=average,spread=core,same=q,delta=max(delta),
              nlo=(eq < -2.5).sum(axis=0),nhi=(eq>2.5).sum(axis=0),present=len(single))

def fitfield(y,x,t,ok):
    # Field and roll proxy coefficients from time-block cross-fitting.
    ix=np.floor((t-t[0])/2.30).astype(int)%4
    pred=np.zeros(len(t));scale0=max(mad(y[ok]),scale(t[ok],y[ok]),8.)
    for k in range(4):
        train=(ix!=k)&ok
        if train.sum()<250:continue
        ref=x[train];mu=np.mean(ref,axis=0)
        std=np.maximum(.045,np.std(ref,axis=0))
        X=np.clip((x-mu)/std,-5.,5.)
        a=X[train];d=y[train]/scale0
        w=1./(1.+(d/3.)**4)
        for z in range(5):
            p=a.T*w
            beta=np.linalg.solve(p@a+.025*w.sum()*np.eye(a.shape[1]),p@d)
            r=d-a@beta
            w=1./(1.+(r/max(1.2,2.8*mad(r)))**4)
        j=ix==k
        pred[j]=np.clip(X[j]@beta,-2.5,2.5)*scale0
    return pred

def detrend(raw,ensemble,clocks):
    t=raw.t
    keep=np.ones(len(t),bool)
    for q in clocks:keep &= abs(phase(t,q.period,q.epoch)) > 1.05*q.duration+CAD
    assert keep.sum()>=300
    def hp(y):
        return y-np.interp(t,t[keep],baseline(t[keep],y[keep],.93))
    f,s=hp(raw.f),hp(raw.s)
    y=.75*f+.25*s
    b=fitfield(y,ensemble.X,t,keep)
    arr=np.column_stack((y-b,y,f,s))
    sig=[];rho=[]
    for v in arr.T:
        u=v[keep];u=u-np.median(u)
        samp=t[keep]
        noise=max(mad(u),scale(samp,u),10.)
        u=np.clip(u/noise,-3.,3.)
        j=np.diff(samp)<1.4*CAD
        r=(u[1:][j]@u[:-1][j])/max(1.e-6,np.sum(u[:-1][j]**2))
        sig.append(noise);rho.append(np.clip(r,0.,.58))
    return NS(t=t,flux=arr,sig=np.asarray(sig),rho=np.asarray(rho),mask=keep,ens=ensemble,c=raw.c,pred=b)

def trapezoid(x,d):
    def area(v):
        r=.135
        u=np.clip(v/d+.5,0.,1.)
        return (np.minimum(u,r)**2-np.maximum(u-(1.-r),0.)**2)/(2.*r)+np.maximum(u-r,0.)
    return (area(x+.5*CAD)-area(x-.5*CAD))*d/CAD

def templates(x,d):
    # All competing profiles integrate to 0.865 d (outside of data gaps).
    a=.865*d
    transit=trapezoid(x,d)
    impulse=(np.abs(x)<.5*CAD)*a/CAD
    out=[transit,impulse]
    for s in (1.,-1.):
        for tau in (.28*d,.65*d):
            for onset in (-.5*d,-.22*d,0.):
                v=x*s-onset
                out.append(a/CAD*(np.exp(-np.maximum(0.,v-.5*CAD)/tau)-np.exp(-np.maximum(0.,v+.5*CAD)/tau)))
    return np.column_stack(out)

def projection(x,sig,rho,degree=2):
    # Stationary AR(1) precision using actual sampling offsets, clipped to
    # positive autocorrelation. Kernel restarts approximately across large gaps.
    u=np.power(rho,np.diff(x)/CAD)
    off=-u/(1.-u*u)
    a=1./(1.-u*u)
    Q=np.diag(np.r_[1.,a]+np.r_[a-1.,0.])+np.diag(off,-1)+np.diag(off,1)
    base=np.column_stack([(x/.20)**k for k in range(degree+1)])
    A=Q@base
    return (Q-A@np.linalg.solve(base.T@A,A.T))/sig**2

def kernel(t,tc,d):
    i=np.flatnonzero(abs(t-tc)<=max(.258,3.36*d))
    x=t[i]-tc
    if min(sum(x<-.66*d-CAD*.5),sum(x>.66*d+CAD*.5))<3 or len(x)<14:return None
    H=templates(x,d)
    cover=H[:,0].sum()*CAD/(d*.865)
    if np.sum(H[:,0]>.025)<2 or cover<.63:return None
    return i,x,H,cover

def centers(t,p,e):
    for j in range(int(np.ceil((t[0]-e)/p)),int(np.floor((t[-1]-e)/p))+1):
        yield j,e+p*j

def empirical_cases(cases,q,shift=0.):
    # Shift controls avoid the originally protected phases. No time optimization.
    rows=[]
    for c,s in cases.items():
        for j,tc in centers(s.t,q.period,q.epoch+shift):
            g=kernel(s.t,tc,q.duration)
            if g is None:continue
            i,x,H,cover=g
            if shift and np.any(~s.mask[i]):continue
            core=H[:,0]>.025
            m=np.argmin(abs(x))
            z=s.ens
            a=NS(c=c,j=j,tc=tc,t=s.t[i],x=x,H=H,y=s.flux[i],sig=s.sig,rho=s.rho,cover=cover,
                 near=m,core=core,weight=H[m,0]**2/(H[:,0]@H[:,0]),
                 reset=np.max(z.reset[i[core]]),gap=np.min(z.gap[i[core]]),field=np.max(abs(z.center[i[core]])),
                 spread=np.max(z.spread[i[core]]),same=np.max(abs(z.same[i[core]])),present=z.present,
                 low=np.max(z.nlo[i[core]]/np.maximum(1,z.n[i[core]])),high=np.max(z.nhi[i[core]]/np.maximum(1,z.n[i[core]])),
                 correction=s.pred[i],num=z.n[i],nfield=z.B,local=z.center[i],gap_t=z.gap[i],reset_t=z.reset[i],
                 low_t=z.nlo[i],high_t=z.nhi[i],same_t=z.same[i])
            a.K=projection(x,a.sig[0],a.rho[0])
            a.robust=(a.gap>.55*CAD and a.reset<.25 and a.field<.55 and a.spread<1.7 and a.same<3.5)
            rows.append(a)
    return rows

def parts(a,shape,y,K):
    q=K@shape
    return np.array([shape@q,y@q])

def bf(A,B,sigma):
    # Integral against positive half-normal amplitude with stated scale.
    post=A+1./sigma**2
    z=B/np.sqrt(post)
    return np.log(2.)-.5*np.log1p(A*sigma**2)+.5*z*z+log_ndtr(z)

def gather(rows,sign,kind='none',depth=0.,details=False,sigma=3000.):
    """Evaluate one sign. Synthetic pulses use control epochs only."""
    assert abs(sign)==1 and kind in ('none','transit','impulse')
    model=[];stats=[];bursts=[];exposure=[];side=[]
    def zval(q):
        x=np.asarray(q)
        if not len(x):return 0.
        a,b=x.sum(axis=0)
        return b/np.sqrt(a)if a>1.e-15 else 0.
    for a in rows:
        # Positive values always denote the sign under test.
        H=a.H;K=a.K;h=H[:,0];y=-sign*a.y[:,0]
        if kind!='none':y=y+depth*(.75+.25*.89)*H[:,0 if kind=='transit'else 1]
        q=K@H;A=(H*q).sum(axis=0);B=y@q
        model.append((np.maximum(A,0.),B))
        core=np.flatnonzero(a.core);i=a.near
        def cut(k):
            v=K[:,k]
            info=A[0]-q[k,0]**2/v[k]
            return np.array([max(info,0.),B[0]-q[k,0]*(v@y)/v[k]])
        wing=cut(i)
        # Independent pulse in any core sample with a separate amplitude
        # for each event. The average uses a uniform discrete time prior.
        ff=H[:,0].sum()
        pulses=bf(np.diag(K)[core]*ff**2,(K@y)[core]*ff,sigma)
        bursts.append(logsumexp(pulses)-np.log(len(pulses)))
        worst=core[np.argmax((K@y)[core]/np.sqrt(np.diag(K)[core]))]
        u=cut(worst)
        if details:
            alt=[parts(a,h,-sign*a.y[:,j],projection(a.x,a.sig[j],a.rho[j]))for j in (1,2,3)]
            alt.append(parts(a,h,y,projection(a.x,a.sig[0],a.rho[0],1)))
            alt.append(parts(a,h,np.clip(y,-3.5*a.sig[0],3.5*a.sig[0]),K))
            side.append(alt)
            for j,t in enumerate(a.t):
                exposure.append(dict(campaign=a.c,cycle=a.j,tc=a.tc,time=t,dx=a.x[j],fraction=h[j],closest=j==a.near,
                     worst=j==worst,core=a.core[j],corrected=a.y[j,0],initial=a.y[j,1],fcor=a.y[j,2],sff=a.y[j,3],
                     field_correction=a.correction[j],field_med=a.local[j],reset_distance=a.gap_t[j],peer_reset=a.reset_t[j],
                     valid=a.num[j],field_low=a.low_t[j],field_high=a.high_t[j],same_channel=a.same_t[j]))
        stats.append(dict(campaign=a.c,cycle=a.j,epoch=a.tc,core=len(core),cover=a.cover,max_weight=a.weight,near_x=a.x[i],
                     information=A[0],response=B[0],depth=B[0]/A[0],error=A[0]**-.5,z=B[0]/np.sqrt(A[0]),
                     wing_A=wing[0],wing_B=wing[1],wing_z=zval([wing]),delete_A=u[0],delete_B=u[1],
                     delete_z=zval([u]),inferred_spike_x=a.x[worst],nfield=a.nfield,reset=a.reset,gap=a.gap,
                     field=a.field,same=a.same,present=a.present,spread=a.spread,low=a.low,high=a.high,
                     robust=a.robust,log_signal=bf(A[0],B[0],sigma),log_free_pulse=bursts[-1]))
    empty=dict(n=0,z=0.,wing=0.,steady=0.,ln_dt=np.nan,ln_flare=np.nan,ln_free=np.nan,accepted=False)
    if not rows:return empty,[],[]
    q=np.asarray(model);A,B=q.sum(axis=0)
    l=bf(A,B,sigma)
    dep=B[0]/A[0]
    z=B[0]/np.sqrt(A[0])
    nom=q[:,:,0]
    X=np.asarray([[a['wing_A'],a['wing_B']]for a in stats])
    Y=np.asarray([[a['delete_A'],a['delete_B']]for a in stats])
    w=np.asarray([a['robust']for a in stats])
    j=np.asarray([a.j for a in rows]);c=np.asarray([a.c for a in rows]);odd=j%2==1
    drop=np.argsort(-np.array([s['z']for s in stats]))[1:]
    o=nom[odd].sum(axis=0);e=nom[~odd].sum(axis=0)
    delta=(o[1]/o[0]-e[1]/e[0])/np.sqrt(1./o[0]+1./e[0])if o[0]*e[0]>0 else np.nan
    raw=dict(n=len(rows),z=z,depth=dep,error=A[0]**-.5,wing=zval(X),wing_fraction=X[:,0].sum()/A[0],
        wing_depth=X[:,1].sum()/X[:,0].sum() if X[:,0].sum()>0 else np.nan,
        delete=zval(Y),n_steady=w.sum(),steady=zval(nom[w]),drop=zval(nom[drop]),odd=delta,
        min_campaign=min(zval(nom[c==k])for k in np.unique(c)),campaigns=len(np.unique(c)),
        chi2=np.sum((nom[:,1]-dep*nom[:,0])**2/nom[:,0])/max(1,len(rows)-1),ln_signal=l[0],
        ln_dt=l[0]-l[1],ln_flare=l[0]-max(l[2:]),flare_id=np.argmax(l[2:])+2,
        ln_flare_average=l[0]-logsumexp(l[2:])+np.log(len(l)-2),ln_free=l[0]-sum(bursts),
        ln_spontaneous=l[0]-np.logaddexp(np.log(.8),np.log(.2)+np.array(bursts)).sum())
    # No independent test is triggered by this exploratory filter.
    raw['accepted']=bool(raw['n']>=3 and raw['z']>=4.5 and raw['wing']>=1.8 and raw['drop']>=3. and raw['steady']>=2.8
         and raw['min_campaign']>=1.5 and raw['ln_dt']>=2. and raw['ln_flare']>=-2. and raw['ln_free']>=-1.
         and (not np.isfinite(delta)or abs(delta)<3.3))
    if details:
        raw.update({k:zval(np.asarray(side)[:,j,:])for j,k in enumerate(['no_field','fcor','sff','linear','clipped'])})
    return raw,stats,exposure
