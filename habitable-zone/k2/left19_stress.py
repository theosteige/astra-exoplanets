"""Discovery-only sensitivity diagnostics. Never read C19 or other instruments."""
import sys,json,math
from types import SimpleNamespace as NS
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy.ndimage import median_filter
from astropy.timeseries import LombScargle
from left19_counts import permitted,raw,FOLD,OUT,RUN,sha
from left19_data import inputs,restricted,phase,CAD,scale
from block19_catalog import pin,emit
from joint import shape,win
from drift_kernel import observables,series
from serendip_search import stats,epochs

MODES=('main','single','wide','tight')
FILENAME='challenge_seal.json'

def samples():
    x=permitted()
    rates=pd.read_csv(OUT/'rates.csv')
    y=pd.read_csv(FOLD/'tested.csv')
    a=y[y.epic.isin(x.epic)&y.screen].copy().reset_index(drop=True)
    assert len(a)==26 and a.sign.value_counts().to_dict()=={-1:19,1:7}
    a['trial']=np.arange(len(a))
    a['best']=False
    a.loc[a.sort_values('score',ascending=False).drop_duplicates(['epic','sign']).index,'best']=True
    return x.merge(rates[['epic','channel']],on='epic'),a

def ld(e):
    data,m=raw(e)
    a,_=inputs(e,12,False)
    z,_=restricted(a,NS(epic=e,r=RADIUS[e]))
    assert z is not None and a.e==e and a.c==12
    o=observables(e,12,data,[])
    u=series(o,'main',False)
    fc=NS(t=z.fc[0],y=z.fc[1],sig=z.inventory['sf'])
    t,y=a.fc
    v=(y-median_filter(y,43,mode='nearest'))/a.inventory['sf']
    return NS(e=e,d=data,o=o,u=u,fc=fc,raw=a,z=z,exc=t[abs(v)>=4.5],amp=v[abs(v)>=4.5])

def estimate(s,tc,d,sign,deg=1,bound=4.):
    if s is None or tc<s.t[0]or tc>s.t[-1]:return
    a=win(s.t,s.y,s.sig,tc,d,deg,bound)
    if a is None:return
    h=shape(a.x,d);cover=h.sum()*CAD/d
    if cover<.50:return
    w=h@a.K@h
    if w<=1.e-17:return
    dep=-sign*(h@a.ky)/w
    return dict(info=w,depth=dep,z=dep*np.sqrt(w),tc=tc,cover=cover,share=(h*h).max()/(h@h),red=a.red)

def slots(s,x,e=None):
    z=x.epoch if e is None else e
    if not np.isfinite(x.period):return [(0,z)]
    if s is None:return []
    return [(i,z+i*x.period)for i in epochs(s.t,z,x.period)]

def fixed(s,x,sign,deg=1,bound=4.,epoch=None):
    a=[]
    for i,tc in slots(s,x,epoch):
        q=estimate(s,tc,x.duration,sign,deg,bound)
        if q:a.append(dict(cycle=i,**q))
    return a

def mark(record,s,x):
    tc=record['tc'];d=x.duration
    dt=s.exc-tc;half=(d+CAD)/2.
    core=abs(dt)<=half
    ext=(dt>=-np.where(abs(s.amp)>=12.,.65,.24)-half)&(dt<=.10+half)
    anti=s.amp*x.sign>0.
    record['trim']=bool((ext&(~core|anti)).any())
    record['clip']=bool(ext.any())
    record['tail']=bool(((abs(s.amp)>=5.5)&(dt>=-.85-half)&(dt<=.18+half)&(~core|anti)).any())
    record['reset']=bool(np.min(abs(s.z.breaks-tc),initial=100.)<=half)
    record['pre']=float(np.max(abs(s.amp[(dt>=-.85-half)&(dt< -half)]),initial=0.))
    record['post']=float(np.max(abs(s.amp[(dt<=.18+half)&(dt>half)]),initial=0.))
    if s.o is not None:
        j=np.argmin(abs(s.o.t-tc));record.update(u=s.o.u[j],v=s.o.v[j],dt=s.o.t[j]-tc)
    return record

def rec(x):
    return dict(epic=x.epic,sign=x.sign,trial=x.trial,period=x.period,epoch=x.epoch,duration=x.duration,best=x.best)

def timerows(lc,x):
    # Full visit, no phase-wise tuning. Keep strict and bilateral stresses separate.
    q=rec(x)
    def pack(tag,ser,deg=1,bound=4.):
        return [mark(r,lc,x)for r in fixed(ser,x,x.sign,deg,bound)]
    ev=[];diag=[]
    def log(tag,ser,deg=1,bound=4.):
        z=pack(tag,ser,deg,bound)
        ev.extend(dict(**q,mode=tag,**r)for r in z)
        j=np.argsort([-v['z']for v in z])
        sets={'all':z,'drop2':[z[i]for i in j[2:]],'odd':[v for v in z if v['cycle']%2],'even':[v for v in z if not v['cycle']%2]}
        sets.update({a:[v for v in z if not v[a]]for a in ('trim','clip','tail','reset')})
        for key,r in sets.items():
            diag.append(dict(**q,mode=tag,case=key,**stats(r)))
        return z
    z=lc.z
    log('FCOR',lc.fc)
    log('FCOR_flat',lc.fc,0,3.5)
    log('FCOR_quad',lc.fc,2,4.5)
    for tag,seq in [('SFF',z.ss),('PDC',z.pdc),('SAP_raw',z.sap)]:
        log(tag,NS(t=seq[0],y=seq[1],sig=scale(*seq)),2 if tag=='SAP_raw'else 1,4.5)
    log('blinded',lc.u)
    window=NS(role='catalog',period=x.period,epoch=x.epoch,duration=x.duration)
    o=observables(lc.e,12,lc.d,[window])
    for mode in MODES:
        y=series(o,mode,True)
        log(mode,y)
    return ev,diag

def compare(samples,x):
    z=samples[x.epic]
    for j,tc in slots(z.fc,x):
        for tag in ('fc','u'):
            peers=[];host=None
            for e,s in samples.items():
                h=estimate(getattr(s,tag),tc,x.duration,x.sign)
                if h:
                    if e==x.epic:host=h
                    else:peers.append([e,h['z']])
            y=np.array([a[1]for a in peers])
            if len(y)<2:continue
            yield dict(**rec(x),mode=tag,cycle=j,tc=tc,host_z=host['z']if host else np.nan,
                n=len(y),same=sum(v>=2.5 for v in y),opposite=sum(v<=-2.5 for v in y),
                median=np.median(y),mean=y.mean(),dispersion=np.std(y),p90=np.quantile(y,.90),
                peer_most=peers[np.argmax(y)][0],strongest=max(y),weakest=min(y),
                target_rank=1+sum(y>=host['z'])if host else None)

def rotation(lc,x):
    for label,s in [('fcor',lc.fc),('corrected_sap',lc.u)]:
        if s is None:continue
        t,y=s.t,s.y
        dt=phase(t,x.period,x.epoch)if np.isfinite(x.period)else t-x.epoch
        k=(abs(dt)>.92*x.duration+CAD)&(abs(y-np.median(y))<max(7*s.sig,3.*np.quantile(abs(y),.90)))
        if k.sum()<150:continue
        ls=LombScargle(t[k],y[k])
        freq,pow0=ls.autopower(minimum_frequency=.020,maximum_frequency=4.5,samples_per_peak=9)
        peak=1./freq[pow0.argmax()]
        for m in (.5,1.,2.,3.):
            if not np.isfinite(x.period):continue
            yield dict(**rec(x),mode=label,power_max=pow0.max(),strongest_period=peak,frequency_multiple=m,
                reference_period=x.period/m,reference_power=ls.power(m/x.period),frequency_distance=abs(m/x.period-1./peak),
                amplitude_90=np.diff(np.quantile(y[k],[.05,.95]))[0],masked=len(t)-int(k.sum()))

def shifted(lc,x):
    if not np.isfinite(x.period):return
    y=(np.arange(199)+.5)/199.-.5
    for mode,s in [('fc',lc.fc),('u',lc.u)]:
        if s is None:continue
        for dt in y*x.period:
            if 0.<abs(dt)<1.5*x.duration+CAD:continue
            v=stats(fixed(s,x,x.sign,epoch=x.epoch+dt))
            yield dict(**rec(x),mode=mode,dt=dt,**v)

def injection(lc,x):
    if not np.isfinite(x.period):return
    for f in (.19,.57):
        p=x.period;d=x.duration;ep=x.epoch+p*f
        u=x._replace(epoch=ep)
        o=observables(lc.e,12,lc.d,[NS(role='catalog',period=p,epoch=ep,duration=d)])
        base=stats(fixed(series(o,'main',True),u,1))
        for sign in (1,-1):
            sim=series(o,'main',True,(p,ep,d,sign*x.depth))
            scored=stats(fixed(sim,u,sign))
            yield dict(**rec(x),shift=f,inserted=sign,dep0=x.depth,prior=sign*base['depth'],
               transfer=(scored['depth']-sign*base['depth'])/x.depth,**scored)

def main():
    global RADIUS
    g,v=samples()
    RADIUS=dict(zip(g.epic,g.r))
    sample={e:ld(e)for e in g.epic}
    out=defaultdict(list)
    print('Loaded C12 only',len(sample),flush=True)
    for x in v.itertuples():
        z=sample[x.epic]
        a,b=timerows(z,x)
        out['event'].extend(a);out['variant'].extend(b)
        out['peer'].extend(compare(sample,x))
        if x.best:
            out['rotation'].extend(rotation(z,x))
            out['shift'].extend(shifted(z,x))
            out['injected'].extend(injection(z,x))
        print('Discovery challenge',x.epic,x.sign,x.track,len(a),flush=True)
    for k,a in out.items():emit(OUT/(k+'.csv.gz'),pd.DataFrame(a))

def receipt():
    files=['left19_counts.py','left19_stress.py','drift_kernel.py','drift_kernel.cpp','imaged_kernel.py','joint.py',
            str(OUT/'rates.csv'),str(OUT/'photometric_scale.csv'),str(FOLD/'sha256.json')]
    return (json.dumps({p:sha(open(p,'rb').read())for p in sorted(files)},indent=2)+'\n').encode()
if __name__=='__main__':
    if '--seal'in sys.argv:
        pin(OUT/FILENAME,receipt());print(sha(receipt()))
    else:
        assert sys.argv[1]==sha(receipt()) and (OUT/FILENAME).read_bytes()==receipt()
        main()
