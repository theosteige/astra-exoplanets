"""C6 development and C17 scoring by signed, complete timing marginalization.

The profile search is defined on a fixed time grid and a bank of widths. All
draws enter every mean. The same photons in different reductions are never
multiplied together. The alias ratio is an empirical predictive diagnostic.
"""
import numpy as np
from types import SimpleNamespace as NS
from scipy.special import logsumexp
from coherent_kernel import kernel,mad,CAD
from precision_stress import fit
from recurrence_prior import read,CYCLES,N

WIDTH=np.array([.046,.055,.065,.076,.088,.100,.114,.124])
P=.5*(2450.4838814-2387.507896)
OFFSET=P*np.arange(-2048,2048)/4096.
STEP=P/8192.
DF=16.
CORRECTIONS=(1.,-1.)
MODELS=('short','long')


def templates():
    result={}
    for k in MODELS:
        arr=read(k)
        epoch,period,d,h,depth=arr.T
        times=np.outer(np.array(CYCLES[k]),period)+epoch[None,:]
        which=np.argmin(abs(WIDTH[:,None]-d[None,:]),axis=0)
        area=depth*d*(1.-h)/(.87*WIDTH[which])
        result[k]=NS(times=times,duration=d,depth=depth,amp=area,which=which,ingress=h)
    return result


def bank(data,models,anchor,span):
    t,y=data
    assert len(t)>400 and len(y)==len(t)
    assert np.all(np.isfinite(t+y)) and np.all(np.diff(t)>.90*CAD)
    t=np.ascontiguousarray(t,dtype=np.float64);y=np.ascontiguousarray(y,dtype=np.float64)
    s=max(10.,mad(np.diff(y)[np.diff(t)<1.5*CAD])/np.sqrt(2.))
    low=min(np.min(m.times)for m in models.values())+anchor-span-.05
    high=max(np.max(m.times)for m in models.values())+anchor+span+.05
    n=int(np.ceil((high-low)/STEP))+1
    arrays=[np.zeros((len(WIDTH),n))for _ in range(3)]
    scalings=[]
    for k,d in enumerate(WIDTH):
        buf=np.zeros((n,4))
        rc=kernel().filter(t.ctypes.data,y.ctypes.data,len(t),s,low,n,STEP,d,CAD,buf.ctypes.data)
        assert rc==1
        dep,inv,support,scatter=buf.T
        ok=(inv>0.)&(support>=.56)&(scatter<4.)
        inv=inv/np.maximum(1.,scatter/1.18)
        # Estimate the broadening over the campaign, never on a forecast
        # window in isolation. The no-coverage state has zero log weight.
        sc=max(1.,mad((dep*inv)[ok]))if ok.sum()>100 else 1.
        scalings.append(sc)
        inv=np.where(ok,inv/sc,0.)
        arrays[0][k]=dep*inv
        arrays[1][k]=inv
        arrays[2][k]=support
    return NS(z=arrays[0],inv=arrays[1],support=arrays[2],s=s,scale=scalings,
              low=low,n=n,t=t,y=y,anchor=anchor)


def sample(bank,m,delta):
    tick=np.rint((m.times+bank.anchor-bank.low)/STEP).astype(int)
    step=np.rint(delta/STEP).astype(int)
    ids=tick[:,None,:]+step[None,:,None]
    assert ids.min()>=0 and ids.max()<bank.n
    z=bank.z[m.which,ids];inv=bank.inv[m.which,ids]
    return z,inv


def evidence(z,inv,m,sg):
    mu=m.amp*inv
    return .5*(DF+1.)*(np.log1p(z*z/DF)-np.log1p((sg*z-mu)**2/DF))


def logmean(x,axis=-1):
    return logsumexp(x,axis=axis)-np.log(x.shape[axis])


def eval_rows(prof,models,offsets):
    # Chunked for memory. The draws include every timing tail and the same
    # realization of the period and depth for both short-period events.
    rows=[]
    for j in range(0,len(offsets),48):
        delta=offsets[j:j+48];values={}
        for name,m in models.items():
            z,inv=sample(prof,m,delta)
            for sg in CORRECTIONS:
                ell=evidence(z,inv,m,sg)
                total=logmean(ell.sum(axis=0))
                values[name,sg]=total
                if name=='short':values['exclusive',sg]=logmean(ell[0])
        for sg in CORRECTIONS:
            s=values['short',sg];l=values['long',sg]
            marginal=np.logaddexp(s,l)-np.log(2.)
            for i in range(len(delta)):
                rows.append((sg,delta[i],s[i],l[i],marginal[i],s[i]-l[i],values['exclusive',sg][i]))
    return np.array(rows)


def describe(prof,models,sg):
    diagnostics=[]
    for name,m in models.items():
        z,inv=sample(prof,m,np.zeros(1))
        ell=evidence(z,inv,m,sg)[:,0,:];z=z[:,0,:];inv=inv[:,0,:]
        prob=np.exp(ell.sum(axis=0)-logsumexp(ell.sum(axis=0)))
        # A single fixed common maximizer is used ONLY to diagnose shape.
        # Model evaluation and rank tests above are fully marginalized.
        k=int(np.argmax(prob))
        group=[]
        for i,cycle in enumerate(CYCLES[name]):
            tc=m.times[i,k]+prof.anchor;d=m.duration[k]
            good=inv[i]>0
            w=fit(prof.t,prof.y,prof.s,tc,d,sg,1,3.6)
            q=fit(prof.t,prof.y,prof.s,tc,d,sg,2,4.2)
            event=dict(cycle=cycle,coverage=np.mean(good),
                       sensitive=np.mean(m.amp*inv[i]>=1.60),expected=np.median(m.amp*inv[i]),
                       weighted_z=prob@(sg*z[i]),concentration=np.max(prob),local_tc=tc,
                       local_duration=d,local_z=sg*z[i,k],local_reference=m.amp[k])
            compatible=False
            if w and q:
                ratio=w['depth']/m.depth[k]
                event.update(linear=w['z'],quadratic=q['z'],peak_share=w['max_contribution'],
                             chi=w['chi'],ratio=ratio,near_flare=w['near_flare'])
                compatible=(min(w['z'],q['z'])>=1.6 and w['max_contribution']<=.72 and
                    w['chi']<4. and .36<=ratio<=1.90 and w['near_flare']<6.)
            event['compatible']=bool(compatible)
            group.append(event)
        diagnostics.append(dict(name=name,sign=sg,events=group))
    return diagnostics


def adjudicate(prof,models):
    rows=eval_rows(prof,models,OFFSET)
    results={}
    for s in CORRECTIONS:
        a=rows[rows[:,0]==s]
        assert len(a)==4096
        x=a[len(a)//2];assert x[1]==0.
        info=dict(short=x[2],long=x[3],mixture=x[4],short_minus_long=x[5],exclusive=x[6])
        for key,i in [('mixture_rank',4),('short_rank',2),('long_rank',3)]:
            info[key]=np.mean(a[:,i]>=x[i]-1.e-11)
        info['diagnostics']=describe(prof,models,s)
        results['dip'if s==1 else'rise']=info
    return dict(noise=prof.s,inflations=prof.scale,**results)


def thresholds(primary,secondary):
    dip=primary['dip'];rise=primary['rise'];cross=secondary['dip']
    a,b=dip['diagnostics'][0]['events'];aux=cross['diagnostics'][0]['events']
    quality=True
    for v in (a,b):
        quality&=v['coverage']>=.55 and v['sensitive']>=.45
    quality&=all(v['coverage']>=.46 for v in aux)
    gates=dict(coverage=bool(quality),phase=bool(dip['mixture_rank']<=.010 and dip['short_rank']<=.010),
            predictive=bool(dip['mixture']>=3. and dip['short']>=3.5),
            alias_discriminated=bool(dip['short_minus_long']>=np.log(10.) and dip['exclusive']>=1.5),
            polarity=bool(dip['mixture']-rise['mixture']>=3.),
            events=bool(all(v['weighted_z']>=2.10 and v['compatible']for v in (a,b))),
            corroboration=bool(cross['short']>=1. and cross['short_minus_long']>0.
                      and all(v['weighted_z']>=1.25 for v in aux)))
    decision='insufficient'if not quality else 'recover'if all(gates.values())else'miss'
    return dict(outcome=decision,gates=gates)
