"""Post-screen detector challenges restricted to the discovery exposures."""
from pathlib import Path
import gzip,sys
from types import SimpleNamespace as NS
import numpy as np
import pandas as pd
from astropy.io import fits
from serendip_data import authorize,source,access,inputs,signal,clocks,FOLD,ARCH,CONTROL,CAD,phase
from serendip_search import stats,shape,fit,epochs
from serendip_summary import save
from drift_kernel import observables,series

EPIC=211706555

def measure(e,raw,t,y,sig,period,epoch,duration,sg,mode):
    rows=[];results=[]
    x=raw['TIME'];q=raw['SAP_QUALITY']
    for k in epochs(t,epoch,period):
        tc=epoch+k*period
        h=shape(x-tc,duration);a=shape(t-tc,duration)
        live=(h>.10)&np.isfinite(x)
        term=(a>.10)&np.isfinite(t)
        v=fit(t,y,sig,tc,duration,sg,1,4.)
        row=dict(epic=e,sign=sg,epoch=epoch,period=period,duration=duration,mode=mode,k=k,tc=tc,n=sum(term),
             measurements=sum(live),aperture_warning=sum(live&(q&131072!=0)),
             full_warning=sum(live&(q&262144!=0)),
             closest_reset=np.min(abs(x[np.isfinite(x)&(q&1048576!=0)]-tc),initial=np.nan_to_num(np.inf)),
             timing_support=a[term].sum()*CAD/duration)
        if v:
            row.update(z=v['z'],depth=v['depth'],error=v['error'])
            rows.append(dict(depth=v['depth'],info=v['error']**-2,cycle=k))
        results.append(row)
    return dict(epic=e,sign=sg,epoch=epoch,period=period,duration=duration,mode=mode,**stats(rows)),results


def check(e,c,v):
    raw,_=access(e,c,'PDC')
    a,_=inputs(e,c)
    _,fc,data=signal(a)
    sg=v.sign;d=v.duration;epoch=v.epoch;p=v.period
    windows=[NS(role='catalog',epoch=epoch,period=p,duration=d)]
    if e in CONTROL:
        windows.extend(NS(role='catalog',epoch=w.epoch_bkjd,period=w.pl_orbper,duration=w.duration_d)
              for w in clocks().itertuples()if int(w.epic)==e and w.mask)
    out=observables(e,c,raw,windows)
    def row(mode,t,f,sig):
        return measure(e,raw,t,f,sig,p,epoch,d,sg,mode)
    for name in ('SFF','FCOR','PDC','SAP'):
        yield row('original_'+name,*data[name][0][1:])
    ok=a.flags==0
    yield row('FCOR_zero',a.fc[0][ok],a.fc[1][ok],a.inventory['sf'])
    for mode in ('pdc','main','tight','wide'):
        z=series(out,flavor=mode,control=True)
        if z is not None:yield row('quality0_'+mode,z.t,z.y,z.sig)


def retrieve(digest):
    authorize(digest)
    x=pd.read_csv(FOLD/'tested.csv');q=pd.read_csv(FOLD/'known.csv')
    screen=x[(x.tier!='known')&x.screen]
    candidates=screen[(screen.sign==1)&(screen.epic==EPIC)]
    assert len(candidates)==1
    v=next(candidates.itertuples())
    rows=[];ev=[];comparison=[]
    for a in screen.itertuples():
        for b,other in check(a.epic,a.campaign,a):
            rows.append(b);ev+=other
    for a in q[q.sign==1].itertuples():
        task=NS(sign=1,period=a.p,epoch=a.epoch,duration=a.duration)
        for b,other in check(a.epic,a.campaign,task):
            rows.append(dict(planet=a.planet,**b));ev+=other
    raw,_=access(EPIC,16,'PDC')
    t=raw['TIME']
    samples=[]
    for j in epochs(t[np.isfinite(t)],v.epoch,v.period):
        tc=v.epoch+j*v.period
        ids=np.where(np.abs(t-tc)<.25)[0]
        for i in ids:
            samples.append(dict(epic=EPIC,cycle=j,tc=tc,bkjd=t[i],dt=t[i]-tc,weight=shape(t[i]-tc,v.duration),
                                **{k:raw[k][i]for k in raw if k!='TIME'}))
    for e,c in source():
        if c!=16:continue
        raw,_=access(e,c,'PDC')
        channel=fits.getheader(__import__('io').BytesIO(gzip.decompress((ARCH/f'{e}_16_PDC.gz').read_bytes())))['CHANNEL']
        a,_=inputs(e,c)
        _,_,data=signal(a)
        for name in ('SFF','FCOR','PDC','SAP'):
            avg,other=measure(e,raw,*data[name][0][1:],v.period,v.epoch,v.duration,1,name)
            for y in other:comparison.append(dict(channel=channel,**y))
    for name,d in [('challenge',rows),('challenge_events',ev),('timing',samples),('peers',comparison)]:save(name,pd.DataFrame(d))
    z=pd.DataFrame(rows)
    print(z[(z.epic==EPIC)&(z.sign==1)][['mode','n','depth','err','z','drop','chi']].round(3).to_string(index=False))
    print(z[z.planet.notna()].pivot(index='planet',columns='mode',values='z').round(1).to_string())
    y=pd.DataFrame(comparison)
    print('Channels',dict(y.groupby('epic').channel.first()))
    print(y[(y.epic!=EPIC)&y['mode'].eq('FCOR')].groupby('k').z.agg(['median','min','max','count']).round(2))

if __name__=='__main__':retrieve(sys.argv[1])
