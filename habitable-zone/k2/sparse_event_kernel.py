"""Independent event detection on one previously approved K2 discovery campaign."""
import math
from types import SimpleNamespace
import numpy as np
from scipy.signal import find_peaks
from singlefold_kernel import CAD,STEP,base,shape
from coherent_kernel import kernel,mad
from precision_stress import fit
from reset_guard import event

WIDTHS=(.52,.68,.86,1.06,1.29,1.54,1.82)
THRESHOLD=3.27


def profile(seq,campaign,d):
    # Keep the full profile height for selecting a single event's local
    # duration. Capping at eight is useful for folds but saturates the
    # timing/duration surfaces of stronger individual events.
    t,y,sigma,_=seq
    n=int(round(np.ptp(t)/STEP))+1
    buf=np.zeros((n,4),float)
    status=kernel().filter(t.ctypes.data,y.ctypes.data,len(t),sigma,t[0],n,STEP,d,CAD,buf.ctypes.data)
    assert status==1
    depth,w,support,scatter=buf.T
    valid=w>0
    if valid.sum()<100:return
    width=max(.96,mad((depth*w)[valid]))
    w/=width*np.maximum(1.,scatter/1.34)
    ok=valid&(support>.52)&(scatter<4.5)
    values=np.column_stack((np.where(ok,w*depth,0.),np.where(ok,w,0.)))
    return values,t[0]


def grid(series,r):
    seq=base(*series);out={};raw={}
    if seq is None:return {},{}
    ref=seq[0][0]
    for width in WIDTHS:
        d=max(2.40*CAD,width*r.dur_h/24.)
        if d in out:continue
        result=profile(seq,r.train[0],d)
        if result is None:continue
        values,_=result
        out[d]=(ref,values)
        for sg in (1,-1):
            j=find_peaks(sg*values[:,0],height=THRESHOLD,distance=max(2,int(.80*d/STEP)))[0]
            raw[sg,d]=[dict(sign=sg,d=d,tc=ref+i*STEP,z=sg*values[i,0],
                            err=1./values[i,1])for i in j]
    return out,raw


def peaks(raw):
    for sg in (1,-1):
        order=sorted([v for k,g in raw.items()if k[0]==sg for v in g],
                     key=lambda q:(-q['z'],q['tc'],q['d']))
        kept=[]
        for v in order:
            if any(abs(u['tc']-v['tc'])<.75*max(u['d'],v['d'])for u in kept):continue
            v['index']=len(kept)+1;kept.append(v)
            if len(kept)>=24:break
        yield from kept


def diagnostic(v,r,fc,ss):
    c,t,f,s,gaps,flags=fc[0]
    u,y,q=ss[0][1:]
    p=v['tc'];d=v['d'];sg=v['sign']
    a=fit(t,f,s,p,d,sg,1,3.5)
    if not a or a['z']<2.50:return
    b=fit(u,y,q,p,d,sg,1,3.5)
    if not b or b['z']<1.95:return
    ast=fit(t,f,s,p,d,sg,2,4.25)
    bst=fit(u,y,q,p,d,sg,2,4.25)
    if not ast or not bst:return
    flag=flags==0
    alt=fit(t[flag],f[flag],s,p,d,sg,1,3.5)if flag.sum()>100 else None
    guard=event(t,f,s,gaps,flags,p,d,sg)
    if not guard:return
    ns=int(np.count_nonzero(shape(t[np.abs(t-p)<d]-p,d)>.12))
    nt=int(np.count_nonzero(shape(u[np.abs(u-p)<d]-p,d)>.12))
    depth=np.median([a['depth'],ast['depth'],b['depth'],bst['depth']])
    rp=r.r*109.076*np.sqrt(max(0.,depth)*1.e-6)
    core=min(ns,nt)
    floor=min(a['z'],b['z'],ast['z'],bst['z'])
    weakest=min(a['z'],b['z'],guard['z1'])
    alt_z=alt['z']if alt else 0.
    chi=max(a['chi'],b['chi'])
    single=max(a['max_contribution'],b['max_contribution'])
    oppose=max(a['near_flare'],b['near_flare'])
    jitter=abs(a['depth']-b['depth'])/np.hypot(a['error'],b['error'])
    score=.30*floor+.27*weakest+.18*min(alt_z,10.)+.25*min(a['z'],b['z'])
    score-=.70*max(0.,np.sqrt(chi)-1.4)+.28*max(0.,oppose-4.)+.40*max(0.,jitter-1.)
    dual=(core>=3 and .22<rp<=2.95 and weakest>=2.35 and floor>=1.9 and
          single<=.75 and chi<=6. and alt_z>=1.65 and guard['coverage']>=.44)
    lone=(dual and core>=4 and rp<=2.77 and weakest>=4.20 and floor>=4.00 and
          alt_z>=3.7 and min(a['z'],b['z'])>=4.80 and single<=.58 and chi<=4. and
          guard['coverage']>=.60 and guard['ratio1']>.20)
    return dict(epic=r.epic,campaign=c,index=v['index'],sign=sg,tc=p,d=d,profile=v['z'],n=core,
                FCOR=a['z'],SFF=b['z'],FCOR_quad=ast['z'],SFF_quad=bst['z'],zero=alt_z,
                buffer=guard['z1'],ratio=guard['ratio1'],flag=guard['flag'],near=guard['nearest'],
                nbreak=guard['jumps'],support=guard['coverage'],FCOR_ppm=a['depth'],SFF_ppm=b['depth'],
                FCOR_err=a['error'],SFF_err=b['error'],depth=depth,radius=rp,largest=single,chi=chi,
                oppose=oppose,delta=jitter,score=score,dual=bool(dual),lone=bool(lone))


def evaluate(train,r,fc,ss):
    filt,raw=grid(train,r)
    rows=[];starts=[]
    for v in peaks(raw):
        starts.append(v)
        q=diagnostic(v,r,fc,ss)
        if q is not None:rows.append(q)
    return filt,starts,rows


def duration_reference(p,r):
    return (1.815/24.)*r.r*(np.asarray(p)/r.mass)**(1./3.)


def geometry(p,d,r,depth):
    x=d/duration_reference(p,r)/(1.+np.sqrt(depth/1.e6))
    # Marginalize an approximate circular chord over b = 0..0.95 with
    # an explicit log-width allowing modest eccentricity and density errors.
    w=np.sqrt(1.-np.linspace(.025,.925,19)**2)
    density=np.mean(np.exp(-.5*(np.log(x[...,None]/w)/.16)**2),axis=-1)
    return x,density


def veto(seq,e,d,p,dep,sg,pair=None):
    # Reject aliases predicting another well-observed event at substantially
    # incompatible depth. Also exclude well-supported extra events from
    # the isolated screen. Those are multiple-event clocks.
    ref,values=seq
    periods=np.asarray(p)
    ok=np.ones_like(periods,dtype=bool)
    gap=np.ones_like(periods,dtype=bool)
    jlo=int(math.ceil((ref-e)/np.min(periods)))
    jhi=int(math.floor((ref+(len(values)-1)*STEP-e)/np.min(periods)))
    for j in range(jlo,jhi+1):
        if j==0 or (pair is not None and j==pair):continue
        i=np.rint((e+j*periods-ref)/STEP).astype(int)
        k=(i>=0)&(i<len(values))
        if not np.any(k):continue
        z,w=values[np.clip(i,0,len(values)-1)].T
        mu=w*dep
        good=k&(mu>=3.25)
        gap&=~good
        ok&=~(good&((sg*z<mu-2.20)|(sg*z>3.25)))
    return ok,gap


def isolated(v,r,filt):
    if not v['lone']:return
    e,d,dep,sg=[v[k]for k in ('tc','d','depth','sign')]
    # Uniform in log period in the nominal optimistic zone. Weight by
    # geometric transit probability and the density of a single epoch.
    p=np.geomspace(r.prv,r.pem,8192)
    ratio,geo=geometry(p,d,r,dep)
    prior=(p/r.prv)**(-5./3.)*geo*((ratio>=.34)&(ratio<=1.27))
    ok,gap=veto(filt[d],e,d,p,dep,sg)
    valid=ok*prior
    if not np.any(valid):return
    mass=valid.sum()/prior.sum()
    empty=valid[gap].sum()/valid.sum()
    q=np.interp([.1,.5,.9],np.cumsum(valid)/valid.sum(),p)
    return dict(**v,p10=q[0],p50=q[1],p90=q[2],likelihood_fraction=mass,
                fraction_no_strong_extra=empty,rank=v['score']+.34*np.log(max(1.e-6,mass)))


def pairs(rows,r,filt):
    for a in rows:
        if not a['dual']:continue
        for b in rows:
            if not b['dual']or a['sign']!=b['sign']or b['tc']<=a['tc']:continue
            delta=b['tc']-a['tc']
            if delta<r.prv:continue
            d=np.sqrt(a['d']*b['d'])
            scatter=max(a['d']/b['d'],b['d']/a['d'])
            if scatter>1.70:continue
            src=['FCOR','SFF']
            dist=max(abs(a[k+'_ppm']-b[k+'_ppm'])/np.hypot(a[k+'_err'],b[k+'_err'])for k in src)
            z={k:(a[k+'_ppm']/a[k+'_err']**2+b[k+'_ppm']/b[k+'_err']**2)/
               np.hypot(1./a[k+'_err'],1./b[k+'_err'])for k in src}
            if dist>2.25 or min(z.values())<4.9:continue
            dep=.5*(a['depth']+b['depth'])
            for j in range(1,1+int(np.floor(delta/r.prv))):
                p=delta/j
                if not r.prv<=p<=r.pem:continue
                ratio,geo=geometry(np.array([p]),d,r,dep)
                if not .34<=ratio[0]<=1.27:continue
                seq=filt[min(filt,key=lambda k:abs(k-d))]
                ok,gap=veto(seq,a['tc'],d,np.array([p]),dep,a['sign'],pair=j)
                if not ok[0]:continue
                rank=(a['score']+b['score'])/np.sqrt(2.)-.44*max(0.,dist-1.)
                rank+=.32*np.log(max(.001,geo[0]/.45))-.40*np.log(scatter)
                yield dict(epic=r.epic,sign=a['sign'],a=a['tc'],b=b['tc'],epoch_index=a['index'],
                           second_index=b['index'],cycles=j,p=p,d=d,depth=dep,
                           radius=r.r*109.076*np.sqrt(dep*1.e-6),ratio=ratio[0],contrast=dist,
                           FCOR=z['FCOR'],SFF=z['SFF'],weaker=min(a['score'],b['score']),
                           no_strong_extra=bool(gap[0]),rank=rank)
