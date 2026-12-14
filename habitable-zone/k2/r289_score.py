"""Prospective C16 scoring function and family decision, identical in both signs."""
import math
import numpy as np
from scipy.signal import correlate
from scipy.special import logsumexp
from scipy.spatial import cKDTree
from r289_predict import CLOCKS,SPAN,get
from heldout import pattern
from joint import win,shape,CAD
from search import prep,mad

PRODUCTS=('FCOR','K2SFF','PDC')
SIGNS={'dip':1,'rise':-1}
BASES=('reseed','coherent')
STRESS=('line','quadratic','step','buffer')
LOG_MISS=np.log(.07)
LOG_VISIT=np.log(.93)


def posterior():
    return {k:get(k)for k in CLOCKS}


def logmean(x):
    return float(logsumexp(x)-np.log(len(x)))


def phase_scores(t,y,sig,post):
    # A full grid of equally spaced phases including shift zero exactly once.
    # No removal of points adjacent to the prediction when computing ranks.
    e,p,d,g,h=np.median(post,axis=0)
    n=max(200,int(math.ceil(.5*p/(CAD/8.))))
    step=p/(2.*n)
    z=(t-t[0])/step;i=np.floor(z).astype(int);b=z-i
    m=i[-1]+2
    def pack(v):
        return np.bincount(i,(1-b)*v,minlength=m)+np.bincount(i+1,b*v,minlength=m)
    a=pack(-(y-y.mean())/sig);w=pack(np.ones(len(t)))
    grid=t[0]+(np.arange(m+2*n)-n)*step
    h0=pattern(grid,post[::8])
    info=correlate(h0*h0,w,mode='valid',method='fft')-correlate(h0,w,mode='valid',method='fft')**2/w.sum()
    amp=correlate(h0,a,mode='valid',method='fft')
    raw=(amp/np.sqrt(info.clip(1.e-20)))[:-1];info=info[:-1]
    assert len(raw)==2*n
    # Exchangeability among phases is assumed within a fixed coverage class.
    # Use a phase-independent class boundary for every point being ranked.
    sel=info>=.40*np.max(info)
    nphase=int(sel.sum())
    available=bool(sel[n]and nphase>=400 and info[n]>1.e-10)
    if not available:
        return {s:dict(available=False,rank=1.,family=1.,z=0.,ratio=None,nphase=nphase)for s in SIGNS}
    med=np.median(raw[sel]);scale=max(1.,mad(raw[sel]))
    result={}
    for name,sg in SIGNS.items():
        z=sg*(raw[n]-med)/scale
        rank=np.sum(sg*raw[sel]>=sg*raw[n]-1.e-10)/nphase
        depth=h*sg*raw[n]*sig/np.sqrt(info[n])
        result[name]=dict(available=True,z=float(z),raw=float(sg*raw[n]),nphase=nphase,
                  median=float(sg*med),scale=float(scale),rank=float(rank),family=float(min(1.,4.*rank)),
                  two_sided_family=float(min(1.,8.*rank)),predicted=float(np.sqrt(info[n])/sig),
                  depth=float(depth),ratio=float(depth/h),timing_grid_d=float(step))
    return result


def one_event(t,y,sig,reset,u,d,variant):
    if np.sum(abs(t-u)<max(.16,3.65*d))<13 or np.sum(abs(t-u)<.82*d)<2:return
    w=win(t,y,sig,u,d,2 if variant=='quadratic'else 1,3.65)
    if w is None:return
    if variant=='step':
        for a in reset[abs(reset-u)<1.3*d]-u:
            b=(w.x>a).astype(float)
            h=w.K@b
            if b@h>1.e-12:w.K-=np.outer(h,h)/(b@h)
        w.ky=w.K@w.y
    return w


def likelihood(w,u,post,j):
    e,p,d,g,depth=post.T
    delta=e+j*p-u
    h=shape(w.x[None,:]-delta[:,None],d[:,None],g[:,None])
    avg=h.mean(axis=0)
    info=avg@w.K@avg
    if info<=1.e-16:return
    sd=info**-.5;est=-avg@w.ky/info
    support=float(avg.sum()*CAD/np.mean(d*(1.-g)))
    signal=h*depth[:,None]
    q=np.maximum(0.,np.einsum('ij,ij->i',signal,signal@w.K))
    b=-signal@w.ky
    expected=np.sqrt(np.mean(q))
    core=avg>.10
    a=w.K@avg;diag=w.K.diagonal()
    retain=core&(diag>1.e-15)
    wi=info-a[retain]**2/diag[retain]
    ui=est*info+a[retain]*w.ky[retain]/diag[retain]
    use=wi>1.e-15
    zdrop=ui[use]/np.sqrt(wi[use])
    record=dict(support=support,err=float(sd),depth=float(est),z=float(est/sd),ncore=int(core.sum()),
                expected=float(expected),sensitive=bool(expected>=1.10),coverage=bool(support>=.5 and core.sum()>=2),
                white=float(w.sig),red=float(w.red),clip=int(w.reject),
                drop_dip=float(zdrop.min())if len(zdrop)else None,
                drop_rise=float(-zdrop.max())if len(zdrop)else None)
    ratios=np.array([np.logaddexp(LOG_MISS,LOG_VISIT+sg*b-.5*q)for sg in SIGNS.values()])
    for label,v in zip(SIGNS,ratios):record['ln_'+label]=logmean(v)
    return record,ratios


def local(t,y,reset,full,half,variant):
    # Integrate both clocks at common baseline locations and apply identical
    # coverage masks. A tied-depth half model exposes the missing-event cost.
    if variant=='buffer'and len(reset):
        use=cKDTree(reset[:,None]).query(t[:,None])[0]>1.15*CAD
        t,y=t[use],y[use]
    sig=max(12.,mad(np.diff(y)[np.diff(t)<.031])/np.sqrt(2.))
    e,p,d,g,h=np.median(full,axis=0)
    lower,upper=SPAN
    assert len(full)==len(half)
    joint={k:np.zeros((2,len(full)))for k in ('full','half','tied','half_extra')}
    rows=[]
    for j in range(math.ceil(2*(lower-e)/p),math.floor(2*(upper-e)/p)+1):
        u=float(np.median(full[:,0]+.5*j*full[:,1]))
        w=one_event(t,y,sig,reset,u,d,variant)
        event=dict(half_cycle=j,anchor=u,extra=bool(j%2),used=False)
        rows.append(event)
        if not w:continue
        a=likelihood(w,u,full,.5*j)
        b=likelihood(w,u,half,j)
        if a is None or b is None:continue
        event.update(full=a[0],half=b[0])
        if not a[0]['coverage']or not b[0]['coverage']:continue
        event['used']=True
        joint['half']+=b[1];joint['tied']+=a[1]
        if j%2:joint['half_extra']+=b[1]
        else:joint['full']+=a[1]
    result=dict(events=rows,noise=float(sig),n=len(t))
    for label,sg in SIGNS.items():
        k=0 if sg==1 else 1
        z={model:logmean(value[k])for model,value in joint.items()}
        z['tied_extra']=z['tied']-z['full']
        for branch in ('full','half'):
            ok=[r[branch]for r in rows if r['used']and(branch=='half'or not r['extra'])]
            used=[r for r in ok if r['sensitive']]
            sub=[r[branch]for r in rows if r['used']and r['extra']and r[branch]['sensitive']]
            vals=np.array([sg*r['z']for r in ok]);wts=np.array([r['err']**-2 for r in ok])
            vals2=np.array([sg*r['z']for r in used])
            drop=[r['drop_'+label]for r in ok if r['drop_'+label]is not None]
            dep=np.array([r['depth']for r in ok])
            chi=float(wts@(dep-np.average(dep,weights=wts))**2/(len(ok)-1))if len(ok)>1 else None
            z[branch+'_stats']=dict(covered=len(ok),sensitive=len(used),positive=int((vals2>=1.).sum()),
                    weak_positive=int((vals>.25).sum()),weakest=float(min(vals))if len(vals)else None,
                    drop_positive=int(sum(v>0. for v in drop)),extra_sensitive=len(sub),
                    extra_z_max=float(max(sg*r['z']for r in sub))if sub else None,chi=chi)
        result[label]=z
    return result


def analyze(t,y,reset,post):
    assert len(t)>500 and np.all(np.diff(t)>0)and np.isfinite(y).all()
    assert SPAN[0]<t.min()<t.max()<SPAN[1]
    x,f,sig,rot=prep(t,y)
    q={k:phase_scores(x,f,sig,v)for k,v in post.items()}
    events={base:{var:local(t,y,reset,post[base+'_full'],post[base+'_half'],var)
                  for var in STRESS}for base in BASES}
    return dict(phase=q,local=events,rotation=rot)


def decide(scores,clock,label):
    base,branch=clock.split('_')
    reverse='rise'if label=='dip'else'dip'
    phase={m:q['phase'][clock][label]for m,q in scores.items()}
    a=phase['FCOR']
    q=scores['FCOR']['local'][base]
    b=q['line'][label];events=b[branch+'_stats']
    ell=b[branch]
    rivals={k:scores['FCOR']['local'][k.split('_')[0]]['line'][label][k.split('_')[1]]for k in CLOCKS if k!=clock}
    gap=ell-max(rivals.values())
    # All thresholds are fixed for both signs. A coverage failure never helps.
    covered=bool(a['available']and events['covered']>=2)
    phase_ok=bool(covered and a['z']>=3.5 and a['family']<=.01 and .30<a['ratio']<2.0)
    consistent=bool(covered and events['positive']>=2 and events['drop_positive']>=2 and
                    events['weakest']>-1.5 and events['chi']<=5.)
    log_ok=bool(ell>=math.log(10.) and ell-q['line'][reverse][branch]>=math.log(10.))
    robust=bool(q['quadratic'][label][branch]>0 and q['step'][label][branch]>0 and
             (q['buffer'][label][branch+'_stats']['covered']<2 or q['buffer'][label][branch]>0))
    corroborate=[]
    for m in ('K2SFF','PDC'):
        z=phase[m];h=scores[m]['local'][base]['line'][label]
        corroborate.append(bool(z['available']and z['z']>=2.0 and z['rank']<=.05 and
            .10<z['ratio']<2.5 and h[branch+'_stats']['weak_positive']>=2 and h[branch]>0.))
    agree=bool(any(corroborate)and all(phase[m]['available']and phase[m]['z']>0. for m in ('K2SFF','PDC')))
    signal=bool(phase_ok and consistent and log_ok and robust and agree)
    informative=events['extra_sensitive']>0
    if branch=='full':distinct=informative and b['tied_extra']<=-math.log(3.)
    else:distinct=informative and b['half_extra']>=math.log(3.)and events['extra_z_max']>=1.50
    unique=bool(signal and gap>=math.log(3.) and distinct)
    return dict(covered=covered,phase_ok=phase_ok,consistent=consistent,log_ok=log_ok,
           robust=robust,agree=agree,signal=signal,unique=unique,log_gap=float(gap),
           rivals=rivals,extra_informative=bool(informative),extra_ok=bool(distinct))


def classify(groups,post):
    assert set(groups)==set(PRODUCTS)and set(post)==set(CLOCKS)
    scores={m:analyze(*groups[m],post)for m in PRODUCTS}
    criteria={label:{clock:decide(scores,clock,label)for clock in CLOCKS}for label in SIGNS}
    signals={label:[k for k,v in tests.items()if v['signal']]for label,tests in criteria.items()}
    unique={label:[k for k,v in tests.items()if v['unique']]for label,tests in criteria.items()}
    if signals['rise']:result='signed_control_alert'
    elif len(unique['dip'])==1:result='recovered_'+unique['dip'][0]
    elif signals['dip']:result='unresolved_period'
    elif not any(v['covered']for v in criteria['dip'].values()):result='insufficient_coverage'
    else:result='miss'
    return dict(verdict=result,signals=signals,distinguished=unique,criteria=criteria,scores=scores)
