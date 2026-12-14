"""Conditional, two-sign discovery ephemerides. The 1,000-day horizon is hypothetical."""
import sys,json,shutil
from collections import defaultdict
from pathlib import Path
from types import SimpleNamespace as NS
import numpy as np,pandas as pd
from scipy.special import logsumexp,ndtr,ndtri
import transfer_pool as pool
from transfer_pool import R,F,sha,pin,blob,stamp,emit,DIPS
from deep_kernel import build,phase,CAD
from interlock_shape import duration0,DURATION
from anchored_model import projection,trapezoid,bf,centers
HORIZON=1000.
DRAWS=8192
QUAD=768
SHIFT=CAD/3.
KEY=R/'timing.json'
def static_check():
    pool.verify({'spectators','neighbor_aliases'})
    pool.census();pool.clocks()
    base=pd.read_csv(R/'visits.csv');q=pd.read_csv(R/'clocks.csv')
    assert len(base)==61 and len(q)==9
    assert set(q.epic)==set(base[base.primary.eq('science')].epic)
    assert ((q.sign==1)&q.pair).sum()==((q.sign==-1)&q.pair).sum()==3
    assert q.model.eq('double_odd').sum()==1 and q.pass_primary.sum()==8
    assert not set(base.epic)&pool.UNUSED
def dry():
    static_check()
    h={}
    for path in ['transfer_clock.py','transfer_pool.py','design/spectators/registration.json','findings/neighbor_aliases/sha256.json','findings/spectators/sha256.json',
                 'interlock_shape.py','anchored_model.py','deep_kernel.py','repeat079_select.py','spectators_catalog.py','spectators_status.py']:
        p=Path(path);h[path]=sha(p.read_bytes())
    for p in R.glob('*'):
        if p.is_file() and p!=KEY:h[str(p)]=sha(p.read_bytes())
    assert (R/'TIMING.md').is_file()and not KEY.exists()
    pin(KEY,blob(dict(utc=stamp(),scope='Stored discovery C5 and C6 only. No other observations. No return windows. No mock comparisons yet.',inputs=h)))
    print('Timing SHA',sha(KEY.read_bytes()))
def authorize(k):
    assert __debug__ and sha(KEY.read_bytes())==k
    for p,h in json.loads(KEY.read_bytes())['inputs'].items():assert sha(Path(p).read_bytes())==h,p
    pool.arm('timing')
    denied=0
    for e in set(pd.read_csv(R/'visits.csv').epic)|pool.UNUSED:
        for c in range(1,20):
            if e in pool.ACTIVE and c==pool.ACTIVE[e].code:continue
            try:pool.earlier(e,c)
            except RuntimeError as ex:
                assert str(ex)=='Unallocated discovery visit';denied+=1
            else:raise AssertionError('Unsafe chronology')
    assert denied==67*19-4
    print('Refused',denied,'unallocated branches')
def quant(x,w):
    i=np.argsort(x);c=np.cumsum(w[i]);c/=c[-1]
    a=x[i[np.searchsorted(c,[.025,.16,.5,.84,.975])]]
    m=w@x
    return dict(mean=m,sd=np.sqrt(w@((x-m)**2)),lo95=a[0],lo68=a[1],median=a[2],hi68=a[3],hi95=a[4])
def timing(obj,r,a):
    t=a.clean.t;span=np.ptp(t)
    assert 55.<span<95.
    ref=.5*(t[0]+t[-1])
    p0=obj.period;e0=obj.epoch;d0=duration0(r,dict(period=p0))
    cut=abs(phase(t,p0,e0))>1.61*d0+CAD
    st=build(a.clean,protect=cut)
    maxshift=int(np.ceil((.50+.70*HORIZON/span)*d0/SHIFT))+1
    frac=np.linspace(-.50,.50,21)
    grid=np.arange(-maxshift,maxshift+1)*SHIFT
    shift,ratio,u=np.meshgrid(grid,DURATION,frac,indexing='ij')
    size=shift.shape
    shift,ratio,u=(x.ravel()for x in (shift,ratio,u))
    drift=(shift/d0-u)*span/HORIZON
    P=p0*(1.+drift*d0/span)
    E=e0+d0*(u+drift*(e0-ref)/span)
    D=d0*ratio
    assert np.max(abs(E+((ref+HORIZON-e0)/p0)*P-(ref+HORIZON)-shift))<1.e-8
    ok=abs(drift)<=.70
    k0=np.linspace(.002,.975,41)
    w=logsumexp(-.5*(np.log(ratio[:,None]/np.sqrt(1.-k0*k0))/.18)**2,axis=1)-np.log(ratio)
    w-=.5*(u/.24)**2+.5*(drift/.38)**2
    A=np.zeros(len(w));B=np.zeros(len(w));n=np.zeros(len(w),int)
    ncenters=0;tested=0
    for j,tc in centers(t,p0,e0):
        ncenters+=1
        wing=max(.275,d0*3.95)
        use=abs(t-tc)<wing
        x=t[use]-tc
        if len(x)<14 or min(sum(x<-1.33*d0-CAD),sum(x>1.33*d0+CAD))<3:continue
        tested+=1
        Q=projection(x,st.sig,max(0.,st.rho))
        bias=Q@(-obj.sign*st.y[use])
        band=a.marked[abs(a.marked-tc)<wing]
        for k in range(0,len(w),2048):
            ix=slice(k,k+2048)
            pred=E[ix]+j*P[ix]
            h=trapezoid(t[use,None]-pred,D[ix])
            local=np.maximum(0.,((Q@h)*h).sum(axis=0))
            A[ix]+=local
            B[ix]+=h.T@bias
            valid=((h>.025).sum(axis=0)>=2)&(h.sum(axis=0)*CAD>=.63*.865*D[ix])&(local>1.e-15)
            if len(band):valid&=np.min(abs(band[:,None]-pred),axis=0)>.5*(D[ix]+CAD)
            n[ix]+=valid
    z0=dict(clock=obj.clock,epic=obj.epic,sign=obj.sign,paired=obj.pair,discovery=obj.campaign,midpoint=ref,
        ncenters=ncenters,tested=tested,grid_cells=len(w),supported=int((ok&(n>=3)).sum()),sigma=st.sig,rho=st.rho)
    if not z0['supported']:return z0,None
    ok&=n>=3
    w=np.where(ok,w,-np.inf);w-=logsumexp(w)
    scale=np.clip((1250./(109.076*r.r))**2,1250.,9000.)
    fields=[]
    for factor in [1.35,1.0]:
        w1=w+bf(A/factor**2,B/factor**2,scale)
        wt=np.exp(w1-logsumexp(w1))
        prec=A/factor**2+scale**-2;mean=B/(factor**2*prec);sig=prec**-.5
        fields.append(NS(factor=factor,wt=wt,mean=mean,sig=sig,ln=logsumexp(w1)))
        assert np.isclose(wt.sum(),1.) and wt[n<3].sum()==0.
    return z0,NS(p=P,e=E,d=D,shift=shift,n=n,wt=fields,ref=ref,sigma=st.sig,p0=p0,e0=e0)
def sample(k,z,w,n,seed):
    rng=np.random.default_rng(seed)
    # Equal posterior strata preserve tails, including duration modes.
    c=np.cumsum(w.wt);c/=c[-1]
    ids=np.searchsorted(c,(np.arange(n)+rng.random(n))/n)
    mean=w.mean[ids];sigma=w.sig[ids]
    depth=mean-sigma*ndtri(rng.uniform(1.e-9,1.-1.e-9,n)*ndtr(mean/sigma))
    assert np.all(depth>=0.)and np.isfinite(depth).all()
    return pd.DataFrame(dict(clock=k,factor=w.factor,row=np.arange(n),source=ids,epoch=z.e[ids],period=z.p[ids],duration=z.d[ids],
        dt_mille=z.shift[ids],post_mean=mean,post_sigma=sigma,depth=depth,n=z.n[ids],midpoint=z.ref,weight=1./n))
def simulation(k,z,w,seed):
    rng=np.random.default_rng(seed)
    q=sample(k,z,w,DRAWS,seed+1)
    p=q.period.to_numpy();e=q.epoch.to_numpy();d=q.duration.to_numpy();dep=q.depth.to_numpy()
    median=quant(z.shift,w.wt)['median']
    width=quant(z.shift,w.wt)['sd']
    for span in (45.,50.,55.):
        for mode in ('central','random_phase'):
            mid=z.ref+HORIZON+(rng.uniform(-.5,.5,DRAWS)*p if mode=='random_phase'else 0.)
            j0=np.ceil((mid-.5*span+.5*d+.28-e)/p)
            j1=np.floor((mid+.5*span-.5*d-.28-e)/p)
            n=np.maximum(0.,j1-j0+1).astype(int)
            assert n.max()<=10
            dims=int(n.max())
            energy=np.zeros((DRAWS,dims))
            for j in range(dims):
                dt=(np.arange(-7.,8.)+rng.uniform(-.5,.5,DRAWS)[:,None])*CAD
                h=trapezoid(dt,d[:,None])
                energy[:,j]=(h*h).sum(axis=1)
            rand=rng.random((DRAWS,dims))
            for duty in (1.,.8,.6):
                use=(rand<duty)&(np.arange(dims)[None,:]<n[:,None])
                m=use.sum(axis=1)
                escore=dep*np.sqrt((energy*use).sum(axis=1))/z.sigma
                ztrial=np.sqrt(25.+2.*np.log(1.+4.*width/d))
                yield dict(clock=k,factor=w.factor,span=span,mode=mode,duty=duty,delta=median,spread=width,
                   n=DRAWS,events=np.mean(m),n2=np.mean(m>=2),n3=np.mean(m>=3),n4=np.mean(m>=4),snr=np.median(escore),
                   p46=np.mean(ndtr(escore-4.60)*(m>=2)),p55=np.mean(ndtr(escore-5.50)*(m>=2)),
                   ptiming=np.mean(ndtr(escore-ztrial)*(m>=2)),p50=np.mean(ndtr(escore-5.)*(m>=2)))
def compute(lock):
    authorize(lock)
    assert shutil.disk_usage('.').free>10*2**30+5*2**20
    stats=[];power=[];draw=[];summary=[]
    for n,v in enumerate(pd.read_csv(R/'clocks.csv').itertuples(index=False)):
        r,a=pool.earlier(v.epic,v.campaign)
        stat,z=timing(v,r,a);stats.append(stat)
        print(v.clock,stat['tested'],stat['supported'],flush=True)
        if z is None:continue
        for j,w in enumerate(z.wt):
            for var,x in [('period',z.p),('epoch',z.e),('duration',z.d),('horizon_offset',z.shift)]:
                summary.append(dict(clock=v.clock,quantity=var,factor=w.factor,ln_fixed=w.ln,**quant(x,w.wt)))
            seed=230611+n*11+j*3
            q=sample(v.clock,z,w,QUAD,seed);draw.append(q)
            summary.append(dict(clock=v.clock,quantity='depth',factor=w.factor,ln_fixed=w.ln,**quant(q.depth.to_numpy(),q.weight.to_numpy())))
            power.extend(simulation(v.clock,z,w,seed+1))
    assert len(stats)==9
    for name,df in [('clock_audit.csv',pd.DataFrame(stats)),('moments.csv',pd.DataFrame(summary)),
                    ('hypothetical.csv',pd.DataFrame(power)),('draws.csv.gz',pd.concat(draw,ignore_index=True))]:
        emit(R/name,df)
    print('Earlier discovery timing only. No return schedule or comparison access.')
if __name__=='__main__':
    if sys.argv[1:]==['--freeze']:dry()
    elif len(sys.argv)==3 and sys.argv[1]=='--spent':compute(sys.argv[2])
    elif len(sys.argv)==3 and sys.argv[1]=='--check':authorize(sys.argv[2])
    else:raise RuntimeError('Use --check SHA, --freeze or --spent SHA')
