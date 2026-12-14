"""Prior discovery injections only. Restriction is enforced at the input boundary."""
from pathlib import Path
from functools import lru_cache
from types import SimpleNamespace as NS
import sys,shutil,json,time
import transfer_pool as pool
from transfer_pool import R,F,emit,sha,pin,stamp,blob
from transfer_clock import HORIZON,DRAWS,QUAD,SHIFT,KEY
from repeat079_model import process,filter_bank,trapezoid,CAD,inject,mat,total,score,integrate,fixed
from scipy.special import logsumexp,log_ndtr
from scipy.stats import chi2
import numpy as np,pandas as pd
from search import phase
TIMING='016527f10d0e52eac0edf11997646cf1eb324ba4c5567968756bdc642c14eb5c'
P=R/'comparison.json';SEED=412963
TRIALS=dict(chosen=6,mirrored=12,signed=79*2,retained=240*2,phases=146092722*2)
@lru_cache()
def prior():
    a=pd.read_csv(R/'draws.csv.gz')
    a=a[a.factor.eq(1.35)]
    assert len(a)==9*QUAD and set(a.clock)==set(pd.read_csv(R/'clocks.csv').clock)
    return a
@lru_cache()
def model(k):
    a=prior();q=a[a.clock.eq(k)].sort_values('row').reset_index(drop=True)
    assert len(q)==QUAD and np.all(q.row==q.index)and q.weight.min()>0
    w=q.weight.to_numpy(copy=True);w/=w.sum()
    p=q.period.to_numpy();e=q.epoch.to_numpy()-q.midpoint.to_numpy()-HORIZON
    # Use integer cycles relative to the nominal middle reference, preserving
    # individual posterior ephemerides even at the extremes of this visit.
    pivot=int(np.rint(np.median(-e/p)));e+=pivot*p
    d=q.duration.to_numpy()
    m=q.post_mean.to_numpy();s=q.post_sigma.to_numpy()
    idx=np.arange(len(w))
    group,ix=np.unique(q[['dt_mille','duration']].to_numpy(),axis=0,return_inverse=True)
    logw=np.log(w)-.5*(m/s)**2-log_ndtr(m/s)
    j=np.arange(-5,6);tc=e+j[:,None]*p
    j=j[(np.abs(tc)<25.50).any(axis=1)]
    assert len(j)>0 and j.min()>-5 and j.max()<5 and np.isfinite(logw).all()
    return NS(p=p,e=e,d=d,m=m,s=s,ix=idx,wt=w,logw=logw,pivot=pivot,group=group,g=ix.ravel(),j=j,draw=q)
def make_plan():
    anchors=pd.read_csv(R/'clocks.csv')
    members=pd.read_csv(R/'visits.csv')
    obs=members[members.primary=='analog'].sort_values('epic')
    assert len(obs)==54 and anchors.pair.sum()==6
    rng=np.random.default_rng(SEED)
    plans=[]
    # Population draws are sampled once per star and clock. Every trial
    # condition uses the same coordinates in positive and negative light.
    for v in obs.itertuples():
        for u in anchors.itertuples():
            top=members[members.epic==u.epic].iloc[0]
            matched=abs(top.band_G-v.band_G)<=.5
            pred=model(u.clock);i=int(rng.integers(QUAD))
            row=pred.draw.iloc[i];p,e,d=pred.p[i],pred.e[i],pred.d[i]
            base=dict(epic=v.epic,campaign=v.code,clock=u.clock,target=u.epic,science_sign=u.sign,paired=u.pair,
                gain=v.band_G-top.band_G,matched=matched,source=i,period=p,epoch=e,duration=d)
            depths=[('empty',0.)]
            if u.pair:
                depths.extend([('central',float(pred.draw.depth.median())),('posterior',row.depth)])
                if matched:depths.extend([('weaker',.75*float(pred.draw.depth.median())),('impulse',float(pred.draw.depth.median()))])
            for kind,depth in depths:
                for sg in (+1,-1):
                    plans.append(dict(**base,kind=kind,depth=depth,sign=sg))
    plan=pd.DataFrame(plans)
    assert plan.groupby(['clock','kind','sign']).size().groupby(level=[0,1]).nunique().max()==1
    assert len(plan.query('kind=="empty"'))==972
    emit(R/'experiments.csv.gz',plan)
    print(plan.groupby('kind').size().to_dict())
def marginal(g,sg,pred,need=2):
    n=g.valid.sum(axis=0)
    A=g.A.sum(axis=0);B=sg*g.B.sum(axis=0)
    zz=1.+A*pred.s**2
    z=(pred.m/pred.s+B*pred.s)/np.sqrt(zz)
    ln=pred.logw+log_ndtr(z)+.5*(z*z-np.log(zz))
    if need:ln=np.where(n>=need,ln,-np.inf)
    norm=logsumexp(ln)
    if not np.isfinite(norm):return NS(k=0,ln=-np.inf,coverage=float(pred.wt@(n>=2)),mass=0.)
    # Pick a posterior mode after integrating the uncertain discovery offset
    # at each common horizon shift and width, never a second pass at the data.
    mass=np.bincount(pred.g,np.exp(ln-norm),minlength=len(pred.group))
    best=np.argmax(mass)
    k=int(np.argmax(np.where(pred.g==best,ln,-np.inf)))
    return NS(k=k,ln=norm,coverage=float(pred.wt@(n>=2)),mass=mass[best])
def evaluate(inputs,pred,sg):
    st=inputs['full'];rep=pred.j
    profile=mat(st,rep,pred);other=mat(st,rep,pred,True)
    fit=marginal(profile,sg,pred);alt=marginal(other,sg,pred,0)
    k=fit.k
    A=profile.A[:,k];B=profile.B[:,k]*sg
    v=profile.valid[:,k];n=int(sum(v))
    z=B/np.sqrt(np.maximum(1.e-25,A));az=B.sum()/np.sqrt(max(1.e-25,A.sum()))
    dep=B.sum()/max(1.e-25,A.sum())
    strong=sum(v&(z>1.5));bad=sum((A>1.e-15)&(z<=-1.5))
    c2=float(np.sum((z[v]-dep*np.sqrt(A[v]))**2))
    tc=pred.e[k]+pred.p[k]*rep
    more={name:total(filter_bank(inputs[name],tc,np.full_like(tc,pred.d[k])),sg)for name in ('fc','ss')}
    threshold=chi2.ppf(.99,max(n-1,1))
    support=fit.coverage>=.45
    gate=bool(support and np.isfinite(fit.ln)and fit.ln>=5. and fit.ln>alt.ln and n>=2 and strong>=2 and bad==0
        and az>=4.60 and more['fc']>=3.50 and more['ss']>=2. and c2<=threshold)
    extra={'pass_'+name:bool(gate and fit.ln>=np.log(100.*k0))for name,k0 in TRIALS.items()}
    return dict(ln=fit.ln,ln_impulse=alt.ln,coverage=fit.coverage,support=support,k=k,mass=fit.mass,z=az,depth_est=dep,
        nvalid=n,strong=strong,bad=bad,chi2=c2,limit=threshold,pivot=pred.pivot,period_est=pred.p[k],
        epoch_est=pred.e[k],duration_est=pred.d[k],gate=gate,**more,**extra)
def crop(data,span=50.,recenter=True):
    t=data.t;ref=.5*(t[0]+t[-1]);ok=abs(t-ref)<=span/2.
    if ok.sum()<450:return None
    return NS(**{**vars(data),**{k:getattr(data,k)[ok]for k in ('t','f','s','flag')},
        't':t[ok]-ref if recenter else t[ok],'reset':data.reset-ref if recenter else data.reset})
def run_star(v,plan):
    e,c=v.epic,v.code
    if v.primary not in ('positive','analog'):raise RuntimeError('No targets in calibration')
    r,a=pool.earlier(e,c)
    out=[];quality=dict(epic=e,campaign=c,prior=v.prior,role=v.primary,n=0,usable=False)
    if v.primary=='positive':
        ref=pd.read_csv(pool.O/'spectators/controls.csv')
        assert e in set(ref.epic)and c==5
        t=ref[ref.epic.eq(e)&ref.sign.eq(1)]
        for name,ev in [('full',a.clean),('trim',crop(a.clean,recenter=False))]:
            if ev is None:
                for u in t.itertuples():
                    for sg in (+1,-1):out.append(dict(planet=u.planet,kind=name,sign=sg,success=False))
                continue
            streams=process(ev)
            for u in t.itertuples():
                for item in fixed(streams,u.period,u.epoch,u.duration):out.append(dict(planet=u.planet,kind=name,**item))
        quality.update(n=len(a.clean.t),usable=True)
    else:
        data=crop(a.clean)if a.clean is not None else None
        if data is not None:
            streams=process(data)
            quality.update(n=len(data.t),usable=True,sigma=streams['full'].sig,rho=streams['full'].rho)
        for exp in plan[plan.epic==e].itertuples(index=False):
            b=dict(**exp._asdict())
            if data is None:out.append(dict(**b,gate=False,recovered=False));continue
            test=streams if exp.kind=='empty'else process(inject(data,exp))
            result=evaluate(test,model(exp.clock),exp.sign)
            drift=abs(result['epoch_est']-exp.epoch)
            result['epoch_error']=np.nan if exp.kind=='empty'else drift
            result['recovered']=bool(result['gate']and (exp.kind in ('empty','impulse')or drift<=.5*exp.duration))
            out.append(dict(**b,**result))
    return quality,pd.DataFrame(out)
def main(lock):
    release(lock)
    pool.arm('comparison')
    refs=pd.read_csv(R/'visits.csv')
    plan=pd.read_csv(R/'experiments.csv.gz')
    n=0
    for e in set(refs.epic)|pool.UNUSED:
        for c in range(1,20):
            if e in pool.ACTIVE and pool.ACTIVE[e].code==c:continue
            try:pool.earlier(e,c)
            except RuntimeError as err:
                assert str(err)=='Unallocated discovery visit';n+=1
            else:raise AssertionError('Invalid guard')
    assert n==67*19-57
    print('Blocked visits',n,flush=True)
    t0=time.monotonic()
    group=refs[refs.primary.ne('science')].sort_values(['primary','epic'],ascending=[False,True])
    for ix,v in enumerate(group.itertuples(),1):
        assert shutil.disk_usage('.').free>10*2**30+5*2**20
        file=F/'visits'/f'{v.epic}.csv.gz';rec=file.with_suffix('.json')
        if rec.exists():
            meta=json.loads(rec.read_bytes());assert sha(file.read_bytes())==meta['sha256']and meta['registration']==lock
            continue
        start=stamp();quality,obs=run_star(v,plan)
        emit(file,obs)
        pin(rec,blob(dict(**quality,registration=lock,sha256=sha(file.read_bytes()),start=start,end=stamp(),rows=len(obs))))
        print(ix,v.epic,len(obs),quality['n'],round(time.monotonic()-t0,2),flush=True)
    print('Finished discovery-only mocks',flush=True)
def release(lock):
    if not __debug__ or sha(P.read_bytes())!=lock:raise RuntimeError('Calibration hash mismatch')
    doc=json.loads(P.read_bytes())
    for p,h in doc['inputs'].items():assert sha(Path(p).read_bytes())==h,p
    assert sha(KEY.read_bytes())==TIMING
def dry():
    out=[];rng=np.random.default_rng(20261214)
    for k in prior().clock.unique():
        pred=model(k)
        cases=[]
        t=np.arange(-25.,25.,CAD)
        t=t[rng.random(len(t))>.018]
        f=rng.normal(0,250.,len(t));g=f+rng.normal(0,70.,len(t))
        b=NS(t=t,f=f,s=g,c=5,e='synthetic',flag=np.zeros(len(t),int),reset=np.empty(0))
        j=int(np.argmin(abs(pred.draw.dt_mille.to_numpy()-np.median(pred.draw.dt_mille))))
        for kind in ['empty','central','impulse']:
            z=[]
            for sg in [1,-1]:
                u=NS(**vars(b));u.f=b.f*sg;u.s=b.s*sg
                q=NS(kind=kind,period=pred.p[j],epoch=pred.e[j],duration=pred.d[j],depth=1200.,sign=sg)
                if kind!='empty':u=inject(u,q)
                s=process(u)
                result=evaluate(s,pred,sg)
                g1=mat(s['full'],pred.j,pred)
                test=integrate(g1,sg,pred,require=2)
                assert abs(test.ln-result['ln'])<1.e-8 or test.ln==result['ln']
                z.append(result)
                out.append(dict(clock=k,sign=sg,kind=kind,**result))
            for key in ['ln','ln_impulse','z','nvalid','gate','fc','ss','coverage']:
                assert np.isclose(z[0][key],z[1][key],rtol=1.e-8,atol=1.e-7),(key,z[0][key],z[1][key])
    q=pd.DataFrame(out)
    assert len(q)==54 and q[q.kind.eq('empty')].gate.sum()==0
    assert q[q.kind.eq('central')].gate.sum()>=12
    emit(R/'synthetic.csv',q)
    print(q.groupby(['kind','sign']).gate.agg(['sum','size']))
def freeze():
    assert (R/'COMPARISON.md').exists()and not P.exists()
    assert sha(KEY.read_bytes())==TIMING
    for p,h in json.loads(KEY.read_bytes())['inputs'].items():assert sha(Path(p).read_bytes())==h,p
    pool.verify(set(pool.SIGNED));pool.census();pool.clocks()
    make_plan();dry()
    inputs={p for p in R.iterdir()if p.is_file()}
    from precision_freeze import dependencies
    inputs.update(dependencies([Path(k)for k in ['transfer_mock.py','transfer_clock.py','transfer_pool.py']]))
    for name in pool.SIGNED:
        inputs.add(pool.O/name/'sha256.json')
        if name in pool.REG:inputs.add(pool.D/name/'registration.json')
    items={str(p):sha(p.read_bytes())for p in sorted(inputs)}
    pin(P,blob(dict(utc=stamp(),timing=TIMING,inputs=items,scope='Only previous discovery C5 and C6 comparison systems. No target, return, other campaign or external data.',trial_counts=TRIALS)))
    print('Comparison lock',sha(P.read_bytes()),len(inputs))
if __name__=='__main__':
    if sys.argv[1:]==['--freeze']:freeze()
    elif sys.argv[1:]==['--dry']:dry()
    elif len(sys.argv)==3 and sys.argv[1]=='--released-discovery':main(sys.argv[2])
    elif len(sys.argv)==3 and sys.argv[1]=='--check':release(sys.argv[2]);pool.verify(set(pool.SIGNED));print('Hashes verified')
    else:raise RuntimeError('Expected --dry, --freeze, --check SHA or --released-discovery SHA')
