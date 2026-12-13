"""Post-hoc checks for the contradiction from 2016 NGTS photometry.

Learn a distribution over covariance parameters using other nights of this
same star or other stars on the same night. Withhold both target nights from
training. Evaluate their recorded flux with no transit and with the original
TESS-only templates. Optionally propagate extra timing scatter, still using
only TESS to fit timing models. All log gains are conditional on the target,
the ephemeris family, and reduced photometry. No raw-frame attenuation test.
"""
from tic197_ngtscontrol import *
import tic197_timing as timing
from scipy.special import logsumexp,softmax,ndtr
from scipy.stats import t as student
from scipy.optimize import minimize
from itertools import product
import time
DN=D/'noise';DN.mkdir(exist_ok=True)
def params():
    return list(product([.72,.86,1.,1.16,1.36],[.02,.14,.32,.70,1.55,3.4,7.5],np.array([12.,36.,108.,324.])/1440.))
@lru_cache(None)
def train_dates():
    out={}
    for night,a in raw().groupby('night'):
        if night in SEEN.values() or len(a)<480:continue
        b=binseries(a).assign(night=night)
        if len(b)>=40 and b.btjd.max()-b.btjd.min()>.10:out[str(night)]=b
    return out
@lru_cache(None)
def train_field(n):
    d=pd.read_parquet(R/'ngts_comparison.parquet')
    controls=pd.read_csv(D/'ngts_compared.csv')
    keys=set(controls.query('type=="control" and cycle==@n and mode=="raw"').id)
    ok=(d.FLAG==0)&np.isfinite(d.SYSFLUX+d.FLUX_ERR)&(d.SYSFLUX>0)&(d.FLUX_ERR>0)
    ok=ok&(np.floor(d.HJD)==SEEN[n])&d.SOURCE_ID.isin(keys)
    d=d[ok].sort_values('HJD').rename(columns={'HJD':'hjd','SYSFLUX':'f','FLUX_ERR':'e'})
    out={}
    for star,a in d.groupby('SOURCE_ID'):
        b=binseries(a).assign(night=SEEN[n])
        if len(b)>=40:out[star]=b
    assert NG not in out
    return out
def grid_projections(b,M=None,order=1):
    X=basis(b.btjd.values,order)
    t=b.btjd.values
    er=b.unc.values
    y=b.y.values
    scale=np.median(er)
    center=b.cycle.iloc[0] if 'cycle'in b else 0
    if M is None:flux=y.reshape(-1,1)
    else:flux=np.column_stack([y,M])
    rows=[]
    for a,s,r in params():
        c,apply=projector(t,X,er*a,s*scale,r)
        B=apply(flux);z=B[:,0];q=B[:,1:]
        rows.append((c-.5*z@z,-z@q,np.sum(q*q,axis=0)))
    return tuple(np.stack(vals)for vals in zip(*rows))
def mix(ll,pseudo=.085):
    w=np.ones(ll.shape[1])/ll.shape[1]
    for k in range(300):
        z=softmax(ll+np.log(w),axis=1)
        new=z.sum(axis=0)+pseudo;new/=new.sum()
        if np.max(abs(new-w))<1.e-9:break
        w=new
    return w
def calibrate(groups,tag,order=1):
    path=DN/f'cal_{tag}_{order}.npz'
    if path.exists():
        with np.load(path)as h:return h['prior']
    pn=params();res=[];events=[]
    for key,b in groups.items():
        if tag=='other':
            assert int(key) not in SEEN.values()
            n=-18
            x=variableb(b,n)
        else:
            n=int(tag)
            x=b.btjd.values-table().loc[n].center_btjd
        if x is not None:
            g=profile(n,x)[:,None]
            y,u,v=grid_projections(b,g,order)
            events.append((key,len(res),u[:,0],v[:,0],max(g[:,0]),np.median(b.unc)))
        else:y=grid_projections(b,order=order)[0]
        res.append(y)
    ll=np.stack(res)
    prior=mix(ll)
    # Leave-one-night or leave-one-star-out check on the injected expectation.
    records=[]
    for key,i,u,v,depth,white in events:
        w=mix(np.delete(ll,i,axis=0))
        a=ll[i]+np.log(w);z=logsumexp(a);post=softmax(a)
        mean=u/v;err=1./np.sqrt(v)
        low,med,hi=qnorm(mean,err,a+.5*u*u/v+np.log(err))
        def l(k):return logsumexp(a+u*k-.5*k*k*v)-z
        records.append(dict(id=key,n=n,depth=med*depth,err=(hi-low)*depth*.5,white=white,z=2.*med/(hi-low),gain=l(1.),inv=l(-1.),inject=-l(-1.),peak=depth))
    r=pd.DataFrame(records)
    r.to_csv(DN/f'control_{tag}_{order}.csv',index=False)
    print('controls',tag,order,len(ll),len(r),round(r.depth.median()),round(robust(r.depth)),round(r.err.median()),round(robust(r.z),3),sum(r.inject<0),flush=True)
    np.savez_compressed(path,prior=prior,logl=ll,grid=pn)
    return prior
def gen_draws(family,n=2048):
    if family=='locked':return draws()
    a=timing.read('main',family)
    g=np.random.default_rng(7671402)
    index=np.searchsorted(np.cumsum(softmax(a.logwt.values)),(np.arange(n)+g.random(n))/n)
    s=a.iloc[index].copy().reset_index(drop=True)
    s['dt18']=g.standard_normal(n)*s.sig_min/1440.
    s['dt17']=g.standard_normal(n)*s.sig_min/1440.
    return s
def templates(b,n,family,s):
    if family=='locked':return models(b)
    a=Visits('wt',ns=11,record=record(b))
    return np.column_stack([a.curve(r.epoch+getattr(r,'dt'+str(-n)),r.period,r.k,r.b,r.a,r.e,r.om,r.u,r.v)-a.o.y for r in s.itertuples()])
def evaluate(families,order=1):
    ps={'other':calibrate(train_dates(),'other',order)}
    for n in SEEN:ps[str(n)]=calibrate(train_field(n),str(n),order)
    p=pd.DataFrame(params(),columns=['white','relative','scale'])
    for name,w in ps.items():p[name]=w
    p.to_csv(DN/f'priors_{order}.csv',index=False)
    rows=[];out=[]
    for family in families:
        d=gen_draws(family);joint={}
        for n in SEEN:
            b=ref(n);m=templates(b,n,family,d)
            mean=m.mean(axis=1)
            z,u,v=grid_projections(b,np.column_stack([mean,m]),order)
            priors={'other':ps['other'],'field':ps[str(n)],'flat':np.ones(len(z))/len(z)}
            for tag,prior in priors.items():
                a=z+np.log(prior);a-=logsumexp(a)
                mu=u[:,0]/v[:,0];err=1./np.sqrt(v[:,0])
                lo,med,hi=np.multiply(qnorm(mu,err,a+.5*mu**2*v[:,0]+np.log(err)),mean.max())
                out.append(dict(family=family,n=n,prior=tag,mean_depth=mean.max()*.72,depth=med,dm=med-lo,dp=hi-med,red=softmax(a)@p.relative*np.median(b.unc),white=softmax(a)@p.white))
                for scale in [.35,.5,.72,.85,1.]:
                    gains=logsumexp(a[:,None]+u[:,1:]*scale-.5*v[:,1:]*scale*scale,axis=0)
                    avg=logsumexp(gains)-np.log(len(gains))
                    joint[(tag,scale)]=joint.get((tag,scale),0.)+gains
                    rows.append(dict(family=family,n=str(n),prior=tag,frac=scale,gain=avg,ess=1./np.sum(softmax(gains)**2)))
            print('eval',family,n,order,flush=True)
        for (tag,scale),gains in joint.items():
            rows.append(dict(family=family,n='joint',prior=tag,frac=scale,gain=logsumexp(gains)-np.log(len(gains)),ess=1./np.sum(softmax(gains)**2)))
    stem='_'.join(families)+'_'+str(order)
    tab=pd.DataFrame(rows);depth=pd.DataFrame(out)
    tab.to_csv(DN/f'test_{stem}.csv',index=False)
    depth.to_csv(DN/f'depth_{stem}.csv',index=False)
    print(tab.query('n=="joint" and frac==.72').round(3).to_string(index=False))
    print(depth.query('family=="locked"').round(2).to_string(index=False))
if __name__=='__main__':
    for arg in sys.argv[1:]:
        i,*families=arg.split(':');evaluate(families,order=int(i))

