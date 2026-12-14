"""K2 211407372, broad C5-only single-transit orbit and recovery forecasts."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from fill_pixels_access import authorize
from fill_single_shape import source,CAD,LD,BREF,sha
from fill_return_catalog import PLAN,OUT,emit,read
from rank_k2 import bounds
from relay_power import interval

GM=1.3271244e20
RS=6.957e8
RE=6.3781e6
K=(GM*86400**2/(4*np.pi**2))**(1./3.)/RS
MIN_P,MAX_P=25.,720.
DSTEP=CAD/4.
GRID=np.arange(3416.,3472.,DSTEP)
CENTRE=.5*(GRID[0]+GRID[-1])
TGRID=np.arange(2306.45,2340.45,DSTEP)
DGRID=np.array([.064,.080,.096,.112,.128,.150,.175])
HOST='2446b952229ae91574680ce54d09874bbd1bbd81568edac5afd1b043cb8c6ffa'


def prior_bank(key):
    # Previous C5 crossings. Use every valid core cadence, even if only
    # one or two survived flags. Never read a predicted C18 cadence here.
    q=source()
    use=(q['SAP_QUALITY']==0)&np.isfinite(q['TIME'])&np.isfinite(q[key])
    t=q['TIME'][use];y=q[key][use]
    y=(y/np.median(y)-1.)*1.e6
    assert t[0]<2308. and t[-1]<2382. and np.all(np.diff(t)>0.)
    i=np.searchsorted(t,TGRID)-1
    j=np.clip(i[:,None]+np.arange(-30,32),0,len(t)-1)
    v=(i[:,None]+np.arange(-30,32)>=0)
    dt=t[j]-TGRID[:,None];r=y[j]
    side=v&(abs(dt)<.58)&(abs(dt)>.125)
    x=np.stack([np.ones_like(dt),dt/.58,(dt/.58)**2],axis=2)
    valid=side.copy()
    for iteration in range(4):
        rw=x*valid[:,:,None]
        gram=rw.transpose(0,2,1)@rw
        inv=np.linalg.pinv(gram,hermitian=True,rcond=1.e-9)
        b=(inv@(rw.transpose(0,2,1)@r[:,:,None]))[:,:,0]
        resid=r-(x*b[:,None,:]).sum(axis=2)
        u=np.where(valid,abs(resid),np.nan)
        noise=np.maximum(290.,np.nanmedian(u,axis=1)*1.4826)
        if iteration<3:valid=side&(abs(resid)<4.25*noise[:,None])
    coverage=(np.sum(valid,axis=1)>=14)&(np.sum(valid&(dt<0),axis=1)>=3)&(np.sum(valid&(dt>0),axis=1)>=3)
    bank=[]
    for d in DGRID:
        h=np.zeros_like(dt)
        for delta in (np.arange(11)-5)/11.:
            h+=np.clip((.5*d-abs(dt+delta*CAD))/(.125*d),0.,1.)/11.
        h*=v
        hx=(h[:,:,None]*x).sum(axis=1)
        norm=(h*h).sum(axis=1)
        inside=np.sum(h>.05,axis=1)
        ok=coverage&(norm>.02)&np.isfinite(noise)
        pro=np.einsum('ij,ijk,ik->i',hx,inv,hx)
        uncertainty=1.30*noise*np.sqrt(norm+pro)/np.maximum(.01,norm)
        amp=-(h*resid).sum(axis=1)/np.maximum(.01,norm)
        bank.append(np.column_stack([np.where(ok,amp,0.),np.where(ok,uncertainty,np.inf),inside]))
    return np.array(bank)


def penalties(bank,t0,p,depth,d):
    a=np.argmin(abs(d[:,None]-DGRID),axis=1)
    penalty=np.zeros(len(t0))
    for n in (1,2):
        i=np.rint((t0-n*p-TGRID[0])/DSTEP).astype(int)
        k=np.flatnonzero((i>=0)&(i<len(TGRID)))
        m,s,w=bank[a[k],i[k]].T
        dtrue=depth[k]
        # Additional reduction transfer budget. Relative loss capped
        # at zero so one chance dip cannot dominate this prior.
        S=np.hypot(s,.18*dtrue)
        ell=-.5*((m-dtrue)/S)**2+.5*(m/s)**2
        ell-=np.log(np.hypot(1.,.18*dtrue/s))
        ell=np.minimum(ell,0.)
        penalty[k]+=np.logaddexp(np.log(.003),np.log(.997)+ell)
    return penalty


def quant(x,w):
    i=np.argsort(x)
    return np.interp([.16,.5,.84],np.cumsum(w[i]),x[i])


def subset(q,w,n,rng):
    ix=np.searchsorted(np.cumsum(w),(np.arange(n)+rng.random(n))/n)
    return q.iloc[ix].reset_index(drop=True)


def predict(q,w):
    # Conditional on a transit, score only the orbit epoch nearest the
    # midpoint. We allow at most one event per orbital hypothesis.
    a,p=q.epoch_bkjd.to_numpy(),q.period_d.to_numpy()
    n=np.rint((CENTRE-a)/p)
    t=a+n*p
    (lo,hi),=interval(18)
    inside=(t>lo)&(t<hi)
    double=inside&((t+p<hi)|(t-p>lo))
    which=np.rint((t-GRID[0])/DSTEP).astype(int)
    m=(which>=0)&(which<len(GRID))
    h=np.bincount(which[m],weights=w[m],minlength=len(GRID))
    # Regularize finite Monte Carlo noise only. Do not learn the grid
    # position of gaps from the target or its comparison-star data.
    h=.95*gaussian_filter1d(h,.35/DSTEP,mode='reflect')+.05*np.mean(h)
    assert abs(h.sum()-w[m].sum())<2.e-12
    return h,np.dot(w,inside),np.dot(w,double)


def model(case,chain,bc,ecc,bank,n=384000):
    host=read(PLAN/'host_forecast.csv')
    m=host[(host['case']=='bracket')&(host.bc==bc)].iloc[0]
    rng=np.random.default_rng(211407372)
    q=read(OUT/chain)
    q=q.iloc[rng.integers(0,len(q),n)].reset_index(drop=True)
    def norm(name):
        return rng.normal(m[name],.5*(m[name+'_84']-m[name+'_16']),n)
    M=norm('mass');R=norm('radius');L=norm('luminosity')
    T=5772*(L/R**2)**.25
    u=rng.random(n)
    if ecc=='circular':e=np.zeros(n)
    elif ecc=='broad':
        e=rng.beta(.867,3.03,n)
        while (e>.8).any():e[e>.8]=rng.beta(.867,3.03,np.sum(e>.8))
    else:e=.1*np.sqrt(-2.*np.log(1.-(1.-np.exp(-.5*4.5**2))*u))
    omega=2*np.pi*rng.random(n)
    g=(1.+e*np.sin(omega))/np.sqrt(1.-e*e)
    d,k,b,t,depth=[q[x].to_numpy()for x in ('duration_d','rp_rstar','impact','epoch_bkjd','in_aperture_ppm')]
    p=(np.pi*d*K*M**(1./3.)*g/(R*np.sqrt((1.+k)**2-b*b)))**3
    keep=(p>=MIN_P)&(p<=MAX_P)
    logmiss=penalties(bank,t,p,depth,d)
    w0=p**(-5./3.)*R/M**(1./3.)*(1.+k)*g/np.sqrt(1-e*e)
    rad=k*R*RS/RE
    S=L/(M*(p/365.25)**2)**(2./3.)
    rv,rg,mg,em=bounds(T)
    joint=(S<rv)&(S>em)
    cons=(S<rg)&(S>mg)
    q=q.assign(period_d=p,log_penalty=logmiss,radius_re=rad,insolation=S,ecc=e,omega_rad=omega,mass=M,
                radius=R,luminosity=L,optimistic=joint,conservative=cons)
    q=q.loc[keep].reset_index(drop=True)
    w0=w0[keep];w0/=w0.sum()
    w=w0*np.exp(logmiss[keep])
    surv=w.sum();w/=surv
    h,op,dbl=predict(q,w)
    optimistic=q.optimistic.to_numpy();size=q.radius_re.to_numpy()<=2.5
    summary=dict(model=case,chain=chain,bc=bc,ecc=ecc,draws=n,kept=len(q),kish=1./np.sum(w*w),
           surviving_evidence=surv,optimistic=w@optimistic,conservative=w@q.conservative.to_numpy(),
           small=w@size,small_hz=w@(size&optimistic),rocky=w@(q.radius_re.to_numpy()<=1.6),
           geometric_window=op,double_window=dbl,forecast_mass=h.sum(),prior_under_58=w0@(q.period_d.values<58.6),
           post_under_58=w@(q.period_d.values<58.6),grazing=w@(q.impact.values>1.-q.rp_rstar.values))
    for name in ('epoch_bkjd','period_d','duration_d','radius_re','impact','ingress_fraction','insolation','in_aperture_ppm'):
        for j,v in zip((16,50,84),quant(q[name].values,w)):summary[name+'_'+str(j)]=v
    grid=np.linspace(np.log(MIN_P),np.log(MAX_P),1601)
    def density(a):
        b=np.histogram(np.log(q.period_d.values),grid,weights=a)[0]
        return gaussian_filter1d(b,6.,mode='reflect')
    prior=pd.DataFrame(dict(model=case,period_d=np.exp(.5*(grid[:-1]+grid[1:])),raw=density(w0),weighted=density(w),
                   small=density(w*size),inside=density(w*optimistic),joint=density(w*size*optimistic)))
    return summary,h,prior,subset(q,w,12000,rng)


def shape(draws):
    x=np.linspace(-.14,.14,1121)
    dt=(x[:,None]+CAD*((np.arange(25)+.5)/25.-.5)).ravel()
    y=[]
    for r in draws.iloc[::12].itertuples():
        k,b,d=r.rp_rstar,r.impact,r.duration_d
        z=np.sqrt(b*b+(dt*(2.*np.sqrt((1.+k)**2-b*b)/d))**2)
        light=LD._quadratic_ld(z,k,r.u1,r.u2,1)
        y.append((1.-light.reshape(-1,25).mean(axis=1))*1.e6/r.dilution)
    f=np.mean(y,axis=0)
    return pd.DataFrame(dict(dt=x,shape=f/f.max(),mean_ppm=f,std_ppm=np.std(y,axis=0)))


def run(digest):
    authorize(digest)
    assert sha((PLAN/'host_forecast.csv').read_bytes())==HOST and sha(Path('findings/fill_pixels/verdict.json').read_bytes())==BREF
    fc=prior_bank('fcor');sf=prior_bank('sff')
    clocks=dict(epoch_bkjd=GRID)
    results=[];priors=[]
    scenarios=[('core','rep_mix','J','mild',fc),('kmag','rep_mix','K','mild',fc),('circular','rep_mix','J','circular',fc),
        ('broad','rep_mix','J','broad',fc),('fcor','rep_fcor','J','mild',fc),('sff','rep_sff','J','mild',sf),
        ('SAP','rep_SAP','J','mild',fc),('SAP3','shape_SAP3','J','mild',fc),('second','shape_mix','J','mild',fc)]
    for case,chain,bc,ecc,bank in scenarios:
        r,h,p,d=model(case,chain+'.csv.gz',bc,ecc,bank)
        print(case,*[round(r[k],4)for k in ('kish','period_d_50','radius_re_50','small_hz','geometric_window','post_under_58','grazing')],flush=True)
        results.append(r);clocks[case]=h;priors.append(p)
        if case=='core':
            emit(PLAN/'template.csv',shape(d))
            emit(OUT/'orbit.csv.gz',d)
    emit(PLAN/'clock.csv',pd.DataFrame(clocks))
    emit(PLAN/'prior.csv.gz',pd.concat(priors,ignore_index=True))
    emit(OUT/'forecasts.csv',pd.DataFrame(results))
    a=[]
    for P in [41.0005,48.0,52.0,57.0,57.5,58.0,58.6,63.8252,81.41845]:
        t0=2365.21663;d=.09879
        l=int(np.rint((t0-P-TGRID[0])/DSTEP))
        for key,bank in [('fc',fc),('sff',sf)]:
            v=penalties(bank,*[np.array([x]) for x in (t0,P,2300.,d)])[0]
            a.append(dict(P=P,key=key,logpenalty=v,tc=t0-P,amp=bank[2,l,0]if l>=0 else 0.,
                   sigma=bank[2,l,1]if l>=0 else np.inf,covered=bank[2,l,2]if l>=0 else 0))
    emit(OUT/'missing.csv',pd.DataFrame(a))


if __name__=='__main__':run(sys.argv[1])
