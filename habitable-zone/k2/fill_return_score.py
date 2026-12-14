"""Signed one-return score. No file access beyond frozen forecast curves."""
import numpy as np
from types import SimpleNamespace as NS
from functools import lru_cache
from scipy.special import logsumexp
from scipy.stats import t as student
from fill_return_catalog import PLAN,read
from fill_orbit import GRID,DSTEP,CAD

DEPTH=2330.
AMPLITUDE=np.array([.55,.70,.85,1.,1.15,1.30,1.45])
PRIOR=np.array([.03,.09,.22,.32,.22,.09,.03])
BANDS=('fc','sf','pdc')
SEED=21140737218


@lru_cache()
def curve():
    f=read(PLAN/'template.csv')
    t=f.dt.values
    h=np.maximum(0.,f['shape'].values)
    assert abs(h.max()-1.)<1.e-8
    return t,h,np.trapezoid(h,t)


@lru_cache()
def clock(key='core'):
    p=read(PLAN/'clock.csv')
    assert np.max(abs(p.epoch_bkjd.values-GRID))<1.e-8
    w=p[key].values
    assert np.all(w>0)and 0.<w.sum()<=1.
    return w


def template(dt):
    t,h,_=curve()
    return np.interp(dt,t,h,left=0.,right=0.)


def inject(a,epoch,power=DEPTH):
    d={**vars(a)}
    factor=1.-power*1.e-6*template(a.t-epoch)
    for key in (*BANDS,'sap'):d[key]=d[key]*factor
    return NS(**d)


def mad(x):
    return 1.4826*np.median(abs(x-np.median(x)))


def scatter(r,w):
    v=np.where(w,abs(r),np.inf)
    j=np.maximum(0,w.sum(axis=1)-1)
    v.sort(axis=1)
    i=np.arange(len(w))
    return .7413*(v[i,j//2]+v[i,(j+1)//2])


def solve(w,x,y):
    # Guarded line in each local window. Used in single588_test.project.
    m=w.sum(axis=1);u=(w*x).sum(axis=1);v=(w*x*x).sum(axis=1)
    p=(w*y).sum(axis=1);q=(w*x*y).sum(axis=1)
    den=np.maximum(1.e-10,m*v-u*u)
    return ((v*p-u*q)/den)[:,None],((m*q-u*p)/den)[:,None]


def profile(a,key,grid):
    keep=a.keep&np.isfinite(getattr(a,key))&(getattr(a,key)>0.)
    t=a.t[keep];r=getattr(a,key)[keep]
    if len(t)<1000:return
    assert np.min(np.diff(t))>.95*CAD
    f=1.e6*(r/np.median(r)-1.)
    sigma=max(10.,mad(np.diff(f)[np.diff(t)<1.5*CAD])/np.sqrt(2.))
    width=.56
    idx=np.arange(int(np.ceil(2*width/CAD))+3)
    batches=[]
    for j in range(0,len(grid),900):
        u=grid[j:j+900]
        ids=np.searchsorted(t,u-width)[:,None]+idx
        ok=ids<len(t)
        ids=np.minimum(ids,len(t)-1)
        x=t[ids]-u[:,None];y=f[ids]
        ok&=abs(x)<width
        core=ok&(abs(x)<.108)
        h=template(x)*ok
        wing=ok&~core
        use=wing.copy()
        for _ in range(2):
            off,slope=solve(use,x,y)
            resid=y-off-slope*x
            noise=np.maximum(sigma,scatter(resid,use))
            use=wing&(abs(resid)<4.5*noise[:,None])
        w=use|core
        off,slope=solve(w,x,h)
        v=(h-off-slope*x)*w
        off,slope=solve(w,x,y)
        r=(off+slope*x-y)*w
        norm=np.maximum((v*v).sum(axis=1),1.e-12)
        amp=(v*r).sum(axis=1)/norm
        err=noise/np.sqrt(norm)
        support=h.sum(axis=1)*CAD/curve()[2]
        centers=(h>.19).sum(axis=1)
        valid=(support>=.58)&(centers>=3)&((use&(x<0.)).sum(axis=1)>=8)&((use&(x>0.)).sum(axis=1)>=8)
        valid&=np.isfinite(err)&(centers<=8)
        mis=np.sqrt((((r-v*amp[:,None])*core)**2).sum(axis=1)/np.maximum(1,core.sum(axis=1)-1))/noise
        share=np.max(abs(v*r),axis=1)/np.maximum(.01,abs(amp)*norm)
        batches.append(np.array([amp,err,valid,support,mis,share,noise,centers]))
    dep,sd,valid,support,mis,share,noise,centers=np.column_stack(batches)
    valid=valid.astype(bool)
    if valid.sum()<.18*len(grid):return
    s=max(1.,mad(dep[valid]/sd[valid]))
    sd*=s
    z=np.where(valid,dep/sd,0.)
    return NS(d=dep,sd=sd,z=z,ok=valid,support=support,mis=mis,share=share,noise=noise,centers=centers,scale=s,
              sigma=sigma)


def raw(a,tc,degree=5,width=3.):
    # Fit the uncorrected SAP simultaneously with the prospective
    # template. Trend and pitch terms are calibrated on the sidebands.
    use=a.keep&np.isfinite(a.xy).all(axis=1)&np.isfinite(a.sap)&(a.sap>0)&(abs(a.t-tc)<width)
    if use.sum()<80:return
    dt=a.t[use]-tc
    side=abs(dt)>.125
    if min(np.sum(side&(dt<0)),np.sum(side&(dt>0)))<20:return
    h=template(dt)
    if (h>.19).sum()<3 or h.sum()*CAD/curve()[2]<.58:return
    r=(a.sap[use]/np.median(a.sap[use][side])-1.)*1.e6
    p=a.xy[use]-np.median(a.xy[use][side],axis=0)
    u=p@np.linalg.svd(p[side],full_matrices=False)[2].T
    if np.any(np.std(u[side],axis=0)<1.e-9):return
    x,y=(u/np.std(u[side],axis=0)).T
    design=np.column_stack([np.polynomial.legendre.legvander(dt/width,4),*[x**j for j in range(1,degree+1)],y,y*x,x*dt/width])
    valid=side.copy()
    for _ in range(5):
        b=np.linalg.lstsq(design[valid],r[valid],rcond=1.e-10)[0]
        resid=r-design@b
        adj=valid[:-1]&valid[1:]&(np.diff(dt)<1.5*CAD)
        if adj.sum()<15:return
        noise=max(10.,mad(resid[valid]),mad(np.diff(resid)[adj])/np.sqrt(2.))
        valid=side&(abs(resid)<4.25*noise)
    X=design[valid]
    if np.linalg.matrix_rank(X)<X.shape[1]:return
    v=design[~side]
    inv=np.linalg.pinv(X.T@X,hermitian=True,rcond=1.e-11)
    W=np.linalg.inv(np.eye(len(v))+v@inv@v.T)
    fh=h[~side]
    ycore=v@(inv@(X.T@r[valid]))-r[~side]
    norm=fh@W@fh
    if norm<.01:return
    dep=fh@W@ycore/norm
    sd=noise*1.15/np.sqrt(norm)
    lev=(fh@fh)/norm-1.
    mis=np.sqrt(np.mean(((ycore-dep*fh)/noise)**2))
    return dict(raw_d=float(dep),raw_sd=float(sd),raw_z=float(dep/sd),raw_lev=float(lev),raw_mis=float(mis),
               raw_n=int(valid.sum()),core_n=int(np.sum(fh>.19)))


def project(a,grid=GRID):
    return {key:profile(a,key,grid)for key in BANDS}


def signed(a,scores,sign,key='core'):
    # One FCOR likelihood only. The other reductions are vetoes.
    p=clock(key);fc=scores['fc'];sf=scores['sf'];pdc=scores['pdc']
    if any(r is None for r in scores.values()):
        return dict(status='coverage',sign=sign,reason='less_than_1000_or_18pct'),None
    ok=fc.ok
    z=sign*fc.z
    model=np.where(ok[:,None],(sign*fc.d[:,None]-DEPTH*AMPLITUDE)/fc.sd[:,None],0.)
    ll=12.5*(np.log1p(z[:,None]**2/24.)-np.log1p(model**2/24.))
    score=logsumexp(ll+np.log(PRIOR),axis=1)
    weighted=np.where(ok,score,0.)+np.log(p)
    evidence=float(np.logaddexp(np.log1p(-p.sum()),logsumexp(weighted)))
    family=np.minimum(1.,len(GRID)*student.sf(z,24))
    covered=np.sum(p[ok])
    good=ok&(fc.mis<=2.1)&(fc.share<=.53)&(sign*fc.d>=.50*DEPTH)&(sign*fc.d<=1.60*DEPTH)
    good&=np.where(sf.ok,(sign*sf.z>=2.40)&(sign*sf.d>.20*DEPTH)&(sign*sf.d<2.*DEPTH)&(sf.share<.68),
                    pdc.ok&(sign*pdc.z>=3.))
    good&=(~pdc.ok)|(sign*pdc.z>=.50)
    trial=good&(z>=3.)&(weighted>=-8.)
    # Select clean peaks in descending local posterior mass, both signs.
    # A predeclared cap makes runtime independent of alternative aliases.
    cand=weighted.copy()
    cand[~trial]=-np.inf
    peaks=[]
    jbest=None
    detector={}
    for _ in range(24):
        j=int(np.argmax(cand))
        if not np.isfinite(cand[j]):break
        cand[abs(GRID-GRID[j])<.16]=-np.inf
        u=raw(a,GRID[j])
        raw_ok=(u is not None and sign*u['raw_z']>=3. and .25*DEPTH<sign*u['raw_d']<1.95*DEPTH
                and u['raw_lev']<1.25 and u['raw_mis']<2.6)
        peaks.append(dict(j=j,epoch=GRID[j],weight=weighted[j],detector=raw_ok,**(u or {})))
        if raw_ok and jbest is None:jbest=j;detector=u
    def best(mask):
        if not mask.any():return int(np.argmax(z))
        return int(np.argmax(np.where(mask,weighted,-np.inf)))
    i=best(ok)
    j=jbest if jbest is not None else best(trial if trial.any()else good if good.any()else ok)
    veto=jbest is None
    statistic=float(min(evidence,weighted[j]+1.5))if not veto else -1000.
    active=(covered>=.22)
    passed=active and not veto and family[j]<.001 and evidence>=3. and weighted[j]>=2.3
    summary=dict(status='ok' if active else 'coverage',sign=sign,reason='scored',covered=covered,
       evidence=evidence,stat=statistic,peak=GRID[i],peak_weight=weighted[i],peak_z=z[i],zmax=z.max(),
       epoch=GRID[j],j=j,weighted=weighted[j],family=family[j],veto=veto,n_checked=len(peaks),pass_local=bool(passed),**detector)
    for tag,q in scores.items():
        for attr in ('z','d','sd','support','mis','share','centers','ok'):
            v=getattr(q,attr)[j]
            summary[tag+'_'+attr]=float(v)if np.isfinite(v)else None
        summary[tag+'_sigma']=q.sigma
        summary[tag+'_inflation']=q.scale
    return summary,NS(peaks=peaks,weighted=weighted,raw=score,valid=good,eligible=trial,family=family,covered=ok)


def both(a):
    s=project(a)
    return {sign:signed(a,s,sign)for sign in (1,-1)},s
