"""A fixed, sign-mirrored recurrence test. Only two primary absolute ephemerides."""
from types import SimpleNamespace as NS
import math
import numpy as np
from scipy.signal import correlate
from scipy.special import logsumexp
from scipy.spatial import cKDTree
from heldout import pattern
from joint import win,shape
from search import CAD,prep,mad
from returnpair_predict import read_draws,WINDOW,TRIALS,N,data,centers
LABELS=('FCOR','K2SFF');SIGNS={'dip':1,'rise':-1}
MODES=('line','quadratic','reset','buffer','broad')
FAMILY=2*len(TRIALS)
MISS=np.log(.07);SEEN=np.log(.93)
def meanlog(x):return float(logsumexp(x)-np.log(len(x)))
def phase(t,y,post):
    # Compare the same mean posterior template at all phases. Shift zero is
    # included once. Both tails are accounted for in the family threshold.
    x,r,sig,rot=prep(t,y)
    e,p,d,g,h=np.median(post,axis=0)
    n=max(512,int(np.ceil(.5*p/(CAD/8.))))
    step=p/(2*n)
    u=(x-x[0])/step;j=u.astype(int);a=u-j
    m=j[-1]+2
    def deposit(v):return np.bincount(j,weights=(1.-a)*v,minlength=m)+np.bincount(j+1,weights=a*v,minlength=m)
    w=deposit(np.ones(len(x)));v=deposit(-(r-r.mean())/sig)
    # Opposite Sobol draws, distinct for epoch and period uncertainty.
    half=len(post)//2;sub=post if len(post)<=64 else np.vstack((post[:32],post[half:half+32]))
    z=pattern(x[0]+(np.arange(m+2*n)-n)*step,sub)
    corr=lambda a,b:correlate(a,b,mode='valid',method='fft')[:-1]
    I=corr(z*z,w)-corr(z,w)**2/w.sum()
    A=corr(z,v)
    T=A/np.sqrt(np.maximum(I,1.e-16))
    assert len(I)==2*n
    good=(I>=.40*I.max())&(I>1.e-5)
    nt=int(good.sum());info=float(max(0.,I[n]))
    valid=bool(good[n]and nt>=400)
    mu=float(np.median(T[good]))if nt else 0.
    scale=max(1.,mad(T[good]))if nt else 1.
    out={}
    for name,sign in SIGNS.items():
        higher=int((sign*T[good]>=sign*T[n]-1.e-10).sum())if valid else nt
        rank=higher/max(1,nt)if valid else 1.
        ratio=float(sign*A[n]*sig/info)if valid else None
        out[name]=dict(available=valid,rank=rank,adjusted=min(1.,rank*FAMILY),nphase=nt,as_high=higher,
              ratio=ratio,depth=float(h*ratio)if valid else None,raw=float(sign*T[n]),z=float(sign*(T[n]-mu)/scale),
              median=float(sign*mu),scale=float(scale),step=float(step),sigma=float(sig),expected=np.sqrt(info)/sig)
    return out

def single(t,y,s,reset,center,d,mode):
    width=max(3.8,.207/d)
    w=win(t,y,s,center,d,2 if mode=='quadratic'else 1,width)
    if w is None:return
    if mode=='reset':
        for ref in reset[np.abs(reset-center)<.7*d+.7*CAD]-center:
            step=(w.x>ref).astype(float);b=w.K@step;A=step@b
            if A>1.e-13:w.K-=np.outer(b,b)/A
        w.ky=w.K@w.y
    return w

def one(w,post,j):
    e,p,d,r,h=post.T
    delta=e+j*p-w.c
    H=shape(w.x[None,:]-delta[:,None],d[:,None],r[:,None])
    avg=np.mean(H,axis=0)
    core=avg>.10
    frac=float(avg.sum()*CAD/np.mean(d*(1.-r)))
    a=w.K@avg;I=avg@a;b=-avg@w.ky
    if I<=1.e-15:return None
    v=H*h[:,None]
    info=np.maximum(0.,np.sum((v@w.K)*v,axis=1))
    k=-v@w.ky
    pred=np.array([np.logaddexp(MISS,SEEN+sg*k-.5*info)for sg in SIGNS.values()])
    # Eliminate a single arbitrary observation from the primary epoch.
    i=np.flatnonzero(core&(np.diag(w.K)>1.e-15))
    A=a[i]**2/np.diag(w.K)[i]
    B=-a[i]*w.ky[i]/np.diag(w.K)[i]
    enough=frac>=.52 and core.sum()>=2
    expected=np.sqrt(np.mean(info))
    row=dict(covered=bool(enough),sensitive=bool(enough and expected>=1.1),support=frac,core=int(core.sum()),
             information=float(I),response=float(b),z=float(b/np.sqrt(I)),error=float(1./np.sqrt(I)),depth=float(b/I),
             predicted=float(expected),white=float(w.sig),red=float(w.red),removed=int(w.reject),
             ln_dip=meanlog(pred[0]),ln_rise=meanlog(pred[1]))
    return row,pred,A,B

def local(raw,post,mode='line',span=WINDOW,aliases=True):
    t,y,reset=raw
    if mode=='buffer'and len(reset):
        use=cKDTree(reset[:,None]).query(t[:,None])[0]>1.05*CAD
        t,y=t[use],y[use]
    sig=max(10.,mad(np.diff(y)[np.diff(t)<1.5*CAD])/np.sqrt(2.))
    e,p,d,f,h=np.median(post,axis=0)
    if mode=='broad':
        post=post.copy()
        post[:,0]=e+1.7*(post[:,0]-e);post[:,1]=p+1.7*(post[:,1]-p)
    L={k:np.zeros((2,len(post)))for k in ('main','extra','even','odd')}
    rows=[];cutsA=[];cutsB=[]
    nstep=2 if aliases else 1
    for count in range(int(np.ceil((span[0]-e)*nstep/p)),int(np.floor((span[1]-e)*nstep/p))+1):
        j=count/nstep
        center=e+j*p
        extra=bool(count%nstep)
        row=dict(center=float(center),cycle=j,extra=extra,covered=False,sensitive=False)
        rows.append(row)
        if len(t)<100:continue
        w=single(t,y,sig,reset,center,d,mode)
        if w is None:continue
        terms=one(w,post,j)
        if terms is None:continue
        r,b,A,B=terms
        row.update(r)
        if not row['covered']:continue
        if extra:L['extra']+=b
        else:
            L['main']+=b
            L['even'if int(j)%2==0 else 'odd']+=b
            cutsA.extend(A);cutsB.extend(B)
    L['half']=L['main']+L['extra']
    ok=[u for u in rows if u['covered']and not u['extra']]
    alert=[u for u in rows if u['sensitive']and u['extra']]
    I=np.array([u['information']for u in ok]);B=np.array([u['response']for u in ok])
    vals=np.array([u['z']for u in ok])
    sense=np.array([u['sensitive']for u in ok],bool)
    parity=np.array([int(u['cycle'])%2 for u in ok])
    Z=lambda S,V:S/np.sqrt(np.maximum(V,1.e-15))
    A=I.sum();b=B.sum()
    both=bool(set(parity[sense])=={0,1})
    variance=float(np.sum((B-I*b/A)**2/I)/(len(ok)-1))if len(ok)>=2 else None
    after=Z(b-np.asarray(cutsB),A-np.asarray(cutsA))
    results={}
    for idx,(label,sign)in enumerate(SIGNS.items()):
        trial={k:meanlog(x[idx])for k,x in L.items()}
        z=sign*vals
        trial.update(covered=len(ok),sensitive=int(sense.sum()),supportive=int((z[sense]>=1.).sum()),
                    weakest=float(z[sense].min())if sense.any()else None,z=float(sign*Z(b,A)),depth=float(sign*b/A)if A else None,
                    chi=variance,drop_event=float(min(sign*Z(b-B,A-I)))if len(ok)>=2 else 0.,
                    drop_point=float(min(sign*after))if len(after)else 0.,parity=both,
                    half_sensitive=len(alert),half_max=float(max(sign*u['z']for u in alert))if alert else None)
        results[label]=trial
    return dict(events=rows,**results)

def assess(groups,post,competing=None,span=WINDOW):
    if set(groups)!=set(LABELS):raise ValueError('Need both reductions')
    products={}
    for name,(t,y,reset)in groups.items():
        assert len(t)>500 and np.all(np.diff(t)>0.)and np.isfinite(y+t).all()
        products[name]=dict(phase=phase(t,y,post),n=len(t),first=float(t[0]),last=float(t[-1]))
        for m in (MODES if name=='FCOR'else ('line',)):
            products[name][m]=local((t,y,reset),post,m,span)
    challenge={}
    for key,(v,active)in (competing or {}).items():
        q=local(groups['FCOR'],v,'line',span,False)
        challenge[key]=dict(registered_rival=bool(active),dip=q['dip'],rise=q['rise'],events=q['events'])
    return dict(products=products,alternatives=challenge)

def rivals(q):
    # Only the two primary periods can ever advance. An auxiliary clock is
    # scored as a veto, or as an amplitude-free warning on its original phase.
    clocks=data()[0]
    v=read_draws();ans={}
    for r in clocks[clocks.epic.eq(q.epic)&clocks.key.ne(q.key)].itertuples():
        if r.key in v:ans[r.key]=(v[r.key],True)
        else:
            # The fitted depth is absent or failed for some inactive clocks.
            # All get timing-only local scores and a nominal amplitude for
            # the table. Their assumed-amplitude likelihood cannot promote.
            p=np.array([[r.epoch,r.period,r.duration,.135,q.depth]])
            ans[r.key]=(p,False)
    assert len(ans)==11
    return ans

def verdict(a):
    primary=a['products']['FCOR'];support=a['products']['K2SFF']
    out={}
    for label in SIGNS:
        r='rise'if label=='dip'else'dip'
        phase0=primary['phase'][label];sec=support['phase'][label]
        line=primary['line'][label];opp=primary['line'][r]
        confirm=support['line'][label]
        raw=line['main']
        active=[v[label]['main']for v in a['alternatives'].values()if v['registered_rival']and v[label]['covered']>=2]
        other=[v[label]['z']for v in a['alternatives'].values()if v[label]['covered']>=2]
        gap=raw-max(active+[0.])
        altpeak=max(other+[0.])
        enough=(phase0['available']and line['covered']>=2 and line['sensitive']>=2)
        identifiable=(enough and line['parity']and line['half_sensitive']>=1)
        phaseok=(enough and phase0['adjusted']<=.01 and phase0['z']>=3.5 and .30<=phase0['ratio']<=2.)
        recurrence=(enough and line['supportive']>=2 and line['weakest']>=-1.5 and line['chi']<=5. and
                    line['drop_event']>=1.35 and line['drop_point']>=2.)
        evidence=(line['z']>=3. and raw>=math.log(10.)and raw-opp['main']>=math.log(10.))
        stress=(all(primary[k][label]['covered']>=2 and primary[k][label]['main']>0. for k in ('quadratic','reset','broad'))
               and (primary['buffer'][label]['covered']<2 or primary['buffer'][label]['main']>0.))
        agrees=(sec['available']and sec['z']>=1.5 and sec['rank']<=.12 and .15<=sec['ratio']<=2.8 and
               confirm['covered']>=2 and confirm['main']>0. and confirm['z']>1.5)
        periodok=(identifiable and raw-max(line['even'],line['odd'],line['half'])>=math.log(1.5)
                   and gap>=math.log(3.)and line['z']>altpeak)
        coherent=bool(phaseok and recurrence and evidence and stress and agrees)
        out[label]=dict(covered=bool(enough),identifiable=bool(identifiable),phase_pass=bool(phaseok),
             repeated=bool(recurrence),evidence=bool(evidence),stress=bool(stress),corroborated=bool(agrees),
             rivals=bool(periodok),other_peak=altpeak,log_margin=gap,consistent=coherent,recovered=bool(coherent and periodok))
    flag='negative_control_alert'if out['rise']['recovered']else (
        'absolute_recovery'if out['dip']['recovered']else 'unresolved_clock'if out['dip']['consistent']else (
            'insufficient'if not out['dip']['covered']else 'miss'))
    return dict(out,outcome=flag)

def compact(result):
    tag=verdict(result)
    for side,sg in SIGNS.items():
        z=result['products']['FCOR']
        u=result['products']['K2SFF']
        w=z['line'][side]
        yield dict(sign=sg,outcome=tag['outcome'],**tag[side],phase_z=z['phase'][side]['z'],family_rank=z['phase'][side]['adjusted'],
            phase_rank=z['phase'][side]['rank'],phase_ratio=z['phase'][side]['ratio'],phase_trials=z['phase'][side]['nphase'],
            sff_z=u['phase'][side]['z'],sff_rank=u['phase'][side]['rank'],sff_log=u['line'][side]['main'],n=w['covered'],
            n_good=w['sensitive'],n_strong=w['supportive'],drop_event=w['drop_event'],drop_point=w['drop_point'],local_z=w['z'],
            local_depth=w['depth'],log_main=w['main'],log_even=w['even'],log_odd=w['odd'],log_half=w['half'],half_tests=w['half_sensitive'],
            log_quadratic=z['quadratic'][side]['main'],log_reset=z['reset'][side]['main'],log_broad=z['broad'][side]['main'],
            log_buffer=z['buffer'][side]['main'])
