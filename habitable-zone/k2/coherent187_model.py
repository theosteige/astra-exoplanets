"""Two mutually exclusive orbital clocks on the same conditional event posterior."""
import csv
import math
import numpy as np
import pandas as pd
from scipy.special import logsumexp, log_ndtr, ndtr
from scipy.stats import qmc
from joint import win, diagnostics, shape
from coherent187 import CASE,E,MASK,CAD,clock,centers,emit,supported,authorize,SEAL,scale,sha

FIELDS=['epoch_bkjd','period_d','duration_d','ingress_fraction','depth_ppm']
COMMON=(0,2,50,52)
EXTRA=(1,51)
PREDICT=(43,44,45,46)
CUTS=(.025,.16,.5,.84,.975)
DRAWFILE=CASE/'joint_draws.csv.gz'
NPOST=2048


def event(t,y,sig,j,model='line',resets=()):
    # The reference grid is the same fixed preselection ephemeris throughout.
    e,p,d=clock()
    u=e+.5*j*p
    if len(t)==0 or u<t[0]-.08 or u>t[-1]+.08:return
    if np.sum(abs(t-u)<.32)<13:return
    l=win(t,y,sig,u,d,degree=2 if model=='quadratic'else 1,bound=3.65)
    if not l:return
    l.j=j;l.frac=j/52
    if model=='step':
        # Free one offset per known discontinuity within 1.3 durations.
        points=np.asarray(resets,dtype=float)-u
        for a in points[abs(points)<1.30*d]:
            v=(l.x>a).astype(float)
            h=l.K@v
            if v@h>1.e-13:l.K-=np.outer(h,h)/(v@h)
        l.ky=l.K@l.y
    return l


def windows(label,mask='common',model='line'):
    data=pd.read_csv(CASE/'target_windows.csv')
    noise=pd.read_csv(CASE/'noise.csv')
    ans={}
    for c in (5,18):
        subset=data[data.campaign==c].copy()
        use=supported(subset,label,mask)
        t=subset.time.to_numpy()[use];y=subset[label].to_numpy()[use]
        q=noise[(noise.source==label)&(noise['mask']==mask)&(noise.campaign==c)]
        assert len(q)==1
        resets=subset.time[(subset.q&(32768|524288|1048576))!=0].to_numpy()
        for j,u in centers(c):
            l=event(t,y,float(q.noise.iloc[0]),j,model,resets)
            if l:l.camp=c;ans[j]=l
    return ans


def evaluate(events,params,sg=1):
    # Integrate a nonnegative, common depth under a half-normal 2500 ppm prior.
    d=clock()[2]
    a,b,logd,g=params.T
    dur=d*np.exp(logd)
    den=np.full(len(params),1./2500.**2);num=np.zeros(len(params))
    for l in events:
        dx=d*((1.-l.frac)*a+l.frac*b)
        x=shape(l.x[None,:]-dx[:,None],dur[:,None],g[:,None])
        den+=np.einsum('ij,ij->i',x,x@l.K)
        num-=sg*(x@l.ky)
    z=num/np.sqrt(den)
    return .5*z**2+log_ndtr(z)-.5*np.log(den)+np.log(2./2500.),num/den,den**-.5


def posterior(frames,seed=E,nq=14,npost=NPOST):
    # Uniform endpoint shifts in duration units, log duration, and fractional
    # ingress. Posterior is conditional on the four shared dips alone.
    e,p,d=clock()
    assert all(j in frames for j in COMMON)
    v=qmc.Sobol(d=4,seed=seed,scramble=True).random_base2(nq)
    low=np.array([-.62,-.62,np.log(.56),.035]);high=np.array([.62,.62,np.log(1.68),.35])
    params=low+v*(high-low)
    items=[frames[j]for j in COMMON]
    rows=[]
    for seg in np.array_split(params,max(1,2**(nq-11))):
        rows.append(np.column_stack(evaluate(items,seg)))
    logweight,dep,sd=np.vstack(rows).T
    w=np.exp(logweight-logsumexp(logweight))
    ess=1./(w@w)
    rng=np.random.default_rng(seed)
    ii=np.searchsorted(np.cumsum(w),(np.arange(npost)+rng.random())/npost)
    a,b,logd,g=params[ii].T
    depth=dep[ii]+sd[ii]*rng.standard_normal(npost)
    bad=depth<0
    while bad.any():
        depth[bad]=dep[ii][bad]+sd[ii][bad]*rng.standard_normal(bad.sum())
        bad=depth<0
    samples=np.column_stack([e+d*a,p+d*(b-a)/26.,d*np.exp(logd),g,depth])
    return samples,ess


def at(samples,j):
    return samples[:,0]+.5*j*samples[:,1]


def likelihood(l,samples,exposure=1.):
    # Log ratio of the transit prediction to a flat local continuum after
    # integrating the same local nuisance terms in both hypotheses.
    y=at(samples,l.j)
    x=shape(l.x[None,:]+l.c-y[:,None],samples[:,2,None],samples[:,3,None])
    red=x@l.K
    information=np.maximum(0.,np.einsum('ij,ij->i',x,red))
    b=-x@l.ky
    g=samples[:,4]*exposure
    return g*b-.5*g*g*information,g*g*information


def condition(frames,samples,keys,include=None,blackout=.1,reverse=False):
    # A blackout makes the local likelihood identical under both models.
    # Shared-window predictions are averaged jointly, not one at a time.
    ln=np.zeros(len(samples))
    for j in keys:
        if j not in frames or (include is not None and j not in include):continue
        ell,info=likelihood(frames[j],samples,-1. if reverse else 1.)
        if blackout>0:ell=np.logaddexp(np.log(blackout),np.log1p(-blackout)+ell)
        ln+=ell
    return float(logsumexp(ln)-np.log(len(samples)))


def event_stats(frames,samples,indices):
    e,p,d,g,h=np.median(samples,axis=0)
    res=[]
    for j in indices:
        r=dict(half_index=j,extra=bool(j%2),tc=e+.5*j*p,usable=False)
        if j in frames:
            item=frames[j]
            q=diagnostics(item,e,p/2,d,g)
            if q:
                r.update(**q)
                ln,w=likelihood(item,samples)
                r.update(expected=float(np.sqrt(w.mean())),ln_predictive=condition(frames,samples,[j],blackout=0.),
                         ln_robust=condition(frames,samples,[j]),ln_reverse=condition(frames,samples,[j],reverse=True))
                r['usable']=bool(q['n']>=2 and q['support']>=.40 and r['expected']>=1.50)
        res.append(r)
    return res


def forecasts(samples):
    rows=[]
    for j in (*COMMON,*EXTRA,*PREDICT):
        mids=at(samples,j)
        frame=dict(half_index=j,campaign=5 if j<=2 else 18 if j>=50 else 16,
                   class_= ('short_only'if j%2 else 'shared'),nominal_bkjd=clock()[0]+j*clock()[1]*.5,
                   timing_sigma_min=np.std(mids)*1440.)
        frame.update(dict(zip(('lo95','lo68','median','hi68','hi95'),np.quantile(mids,CUTS))))
        rows.append(frame)
    return rows


def run():
    primary=windows('FCOR')
    post,ess=posterior(primary,nq=16)
    if ess<150:raise RuntimeError('Sparse posterior support')
    summary=[];table=[];odds=[];checks=[]
    for src in ('FCOR','SFF','PDC','raw_wide','raw_tight'):
        for model,mask in [('line','common'),('step','common'),('quadratic','common'),('line','buffer')]:
            frames=windows(src,mask,model)
            key=dict(source=src,model=model,mask=mask)
            rec=event_stats(frames,post,(*COMMON,*EXTRA))
            rec.sort(key=lambda x:x['half_index'])
            table.extend([dict(**key,**q)for q in rec])
            include=[r['half_index']for r in rec if r['usable']and r['extra']]
            # C5's flaring epoch is uninformative even if a numerical fit succeeds.
            include=[j for j in include if j!=1]
            for b in (0.,.1,.20):
                odds.append(dict(**key,usable=' '.join(map(str,include)),blackout=b,
                   ln_short_over_long=condition(frames,post,EXTRA,include,blackout=b),
                   ln_reverse=condition(frames,post,EXTRA,include,blackout=b,reverse=True)))
            if (src=='FCOR' or model=='line'and mask=='common')and all(j in frames for j in COMMON):
                if frames.keys()==primary.keys()and key==dict(source='FCOR',model='line',mask='common'):
                    draws,eff=post,ess
                else:
                    draws,eff=posterior(frames,nq=13)
                for s,vec in zip(FIELDS,draws.T):
                    row=dict(**key,ess=eff,parameter=s)
                    row.update(zip(('lo95','lo68','median','hi68','hi95'),np.quantile(vec,CUTS)))
                    summary.append(row)
    emit('joint_draws',pd.DataFrame(post,columns=FIELDS),True)
    emit('parameters',summary);emit('event_model',table);emit('extra_odds',odds)
    # Regenerate forecast timestamps and all test predictions from the serialized draws.
    saved=read()
    emit('forecast',forecasts(saved))
    print(pd.DataFrame(summary).head().to_string(index=False))
    print(pd.DataFrame(forecasts(saved)).tail(4).to_string(index=False))
    print(pd.DataFrame(odds).query('blackout==.1 and model=="line" and mask=="common"').to_string(index=False))


def read():
    q=pd.read_csv(DRAWFILE)
    assert list(q.columns)==FIELDS and q.shape==(NPOST,5)
    y=q.to_numpy()
    assert np.all((y[:,1]>43.86)&(y[:,1]<43.90)&(y[:,4]>0.))
    return y


if __name__=='__main__':
    authorize(SEAL)
    run()
