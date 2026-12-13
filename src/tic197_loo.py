"""Leave-one-visit-out checks conditional on the selected period family.

The discovery-only three-visit forecast was the prospective archival test.
Here we also check each individual visit against the other four. No sum of
overlapping forecast scores is interpretable as a likelihood. Offsets use a
posterior mean *shape*, re-centered for each draw. Error bars do not include
the effect of choosing the candidate, periods or repeatable systematics.
"""
from tic197_fit import *
from hip_auxlikelihood import grid,projector,qnorm,fixed,basis
from scipy.special import logsumexp,softmax,ndtr
from scipy.stats import norm
DLOO=OUT/'leave_one';DLOO.mkdir(exist_ok=True)
def visits(s):
    return Visits('tic197',ns=11,record=SimpleNamespace(P0=PR,E0=T0,s=[s],x=s.x,cy=np.full(s.n,s.cy),s2=s.s2,y=s.y,X=basis(s.t)))
def predictions(s,tag,n):
    d=readfit(tag)
    rng=np.random.default_rng(868510+s.sec)
    i=np.searchsorted(np.cumsum(softmax(d.logwt.values)),(np.arange(n)+rng.random(n))/n)
    a=d.iloc[i].reset_index(drop=True)
    mid=a.epoch.values+s.cy*a.period.values
    w=visits(s)
    loss=np.column_stack([w.curve(b.epoch,b.period,b.k,b.b,b.a,b.e,b.om,b.u,b.v)-s.y for b in a.itertuples()])
    fine=np.arange(-840.,841.)/5760.
    c=SimpleNamespace(n=len(fine),x=fine,t=T0+PR*s.cy+fine,cy=s.cy,y=np.zeros(len(fine)),s2=np.ones(len(fine)),sec=s.sec,ap=s.ap,exptime=s.exptime)
    w=visits(c)
    shape=np.mean([w.curve(T0+(PR-b.period)*s.cy,b.period,b.k,b.b,b.a,b.e,b.om,b.u,b.v) for b in a.itertuples()],axis=0)
    assert np.max(shape[[0,-1]])<2.
    return mid,loss,fine,shape
def wq(x,w,levels=(.16,.5,.84)):
    return np.interp(levels,(np.cumsum(w)-.5*w)/sum(w),x)
def estimate(s,tag,n=1024,order=1,noise='learn'):
    tmid,loss,fine,shape=predictions(s,tag,n)
    q0,q1,q2=np.quantile(tmid,[.16,.5,.84])
    offset=np.arange(-120.,120.01,.75)
    G=np.interp(s.t[:,None]-q1-offset[None,:]/1440.,fine,shape,left=0.,right=0.)/shape.max()
    w=np.sqrt(s.s2)*(max(.85,s.adj) if noise=='learn' else 1.)
    X=basis(s.t,order)
    ys=np.column_stack([s.y,loss,G])
    z=[];u=[];a=[];v=[];m=[];h=[]
    for amp,rho in grid():
        c,f=projector(s.t,X,w,amp,rho)
        B=f(ys)
        y=B[:,0];L=B[:,1:n+1];J=B[:,n+1:]
        ell=c-.5*y@y
        z.append(ell)
        u.append(ell-y@L-.5*np.sum(L*L,axis=0))
        den=np.sum(J*J,axis=0)
        sig=den**-.5;mu=-(y@J)/den
        # Flat signed depth, integral over (-inf,inf). Only used for intervals.
        a.append(ell+.5*(mu/sig)**2+np.log(sig))
        m.append(mu);h.append(sig)
        # Also test timing at the typical held-out predicted amplitude.
        v.append(ell+(mu-.5*shape.max())*den*shape.max())
    z,u,a,m,h,v=map(np.array,(z,u,a,m,h,v))
    lfix=logsumexp(u)-log(n)-logsumexp(z)
    weights=softmax(logsumexp(a,axis=0));weights_fix=softmax(logsumexp(v,axis=0))
    lo,med,hi=wq(offset,weights)
    mlo,mfix,mhi=wq(offset,weights_fix)
    dl,dm,dh=qnorm(m.ravel(),h.ravel(),a.ravel())
    r,y=fixed(s.t,s.y,X,w,loss.mean(1)/loss.mean(1).max(),ref=loss.mean(1).max(),out=True)
    # Symmetric comparison of an independent timing estimate with the
    # ephemeris draws from the training fit. Includes extrapolation uncertainty.
    centered=(tmid-q1)*1440.
    prob=weights@(offset[:,None]>centered[None,:]).mean(axis=1)
    zoc=norm.ppf(np.clip(prob,1.e-12,1.-1.e-12))
    f=DLOO/f'{s.ap}_{s.sec}_{tag}_{order}_{noise}'
    pd.DataFrame(dict(offset=offset,btjd=q1+offset/1440.,w_free=weights,w_fix=weights_fix)).to_csv(str(f)+'_centers.csv',index=False)
    pd.DataFrame(dict(t=s.t,original=s.y,flux=y,err=w,mean_loss=loss.mean(1),offset_min=(s.t-q1)*1440.)).to_csv(str(f)+'_light.csv',index=False)
    return dict(sector=s.sec,cycle=s.cy,ap=s.ap,tag=tag,degree=order,noise=noise,n=s.n,adj=s.adj,
           pred=q1,pred_minus=(q1-q0)*1440.,pred_plus=(q2-q1)*1440.,gain=lfix,pred_ppm=loss.mean(1).max(),
           gain_mean=r['delta'],depth=r['depth'],dm=r['lo'],dp=r['hi'],z=r['sc'],red=r['red_rms'],
           btjd=q1+med/1440.,minutes=med,minus=med-lo,plus=hi-med,z_oc=zoc,
           d_free=dm,d_minus=dm-dl,d_plus=dh-dm,oc_fix=mfix,oc_fix_m=mfix-mlo,oc_fix_p=mhi-mfix)
def run(aps=('main','opt','sum','sap'),n=1024):
    rows=[]
    for ap in aps:
        for sec in SECS:
            tag='main-no'+str(sec)+'-emp'
            s=seg(sec,ap)
            for order,noise in ([(1,'learn'),(2,'learn'),(1,'native')]if ap=='main'else [(1,'learn')]):
                r=estimate(s,tag,n,order,noise)
                rows.append(r)
                print('loo',ap,sec,order,noise,*[round(r[k],2) for k in ['gain','depth','dm','dp','minutes','minus','plus','z_oc']],flush=True)
    d=pd.DataFrame(rows)
    d.to_csv(DLOO/'summary.csv',index=False)
if __name__=='__main__':run()

