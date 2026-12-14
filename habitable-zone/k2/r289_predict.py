"""Four prospective clocks for EPIC 211642289 based strictly on K2 C5 and C18."""
from pathlib import Path
import copy,gzip,json,math,sys
import numpy as np
import pandas as pd
from acquire import sha,stamp,sample
from nearby_catalog import pin
from reseed_contrast import authorize,inputs,old,PRIOR,FOLD,DEST
from reseed_rotation import candidates,windows
from fold_stability import angles

EPIC=211642289
TIC=21336595
GAIA='657573550446835712'
DISCOVERY='7bb71bada8c474d610b102b9fd4b71e743960d5f1511bc9aecce18a947b28234'
RELEASE='0837f91e3a45d61798a9390f51d7be14d04b08b50f1340dd63a6ce9ea535be1b'
HOST='005f1ffee5b180b895b72667570e9a32d6f40907afb80dd6515da000a5c59b80'
ROOT=FOLD/str(EPIC)
TEST=ROOT/'c16'
PLAN=TEST/'registration.json'
LOCK=TEST/'seal.json'
CLOCKS=('reseed_full','reseed_half','coherent_full','coherent_half')
WEIGHTS={'FCOR':1024,'PDC':512,'K2SFF':512}
FIELDS=['epoch_bkjd','period_d','duration_d','ingress_fraction','depth_ppm']
SPAN=(3250.,3350.)
N=sum(WEIGHTS.values())


def store(name,rows):
    data=pd.DataFrame(rows).to_csv(index=False,float_format='%.15g',lineterminator='\n').encode()
    if name.endswith('.gz'):data=gzip.compress(data,compresslevel=6,mtime=0)
    pin(ROOT/name,data)


def pack(q):
    return (json.dumps(q,indent=2,allow_nan=False,sort_keys=True)+'\n').encode()


def verify(online=False):
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    rows=authorize(DISCOVERY,online=online);old.authorize(PRIOR,local=not online)
    assert sha((FOLD/'release.json').read_bytes())==RELEASE
    for p,want in json.loads((FOLD/'release.json').read_bytes()).items():
        assert sha(Path(p).read_bytes())==want,p
    assert sha((ROOT/'host_forecast.csv').read_bytes())==HOST
    assert sample()[EPIC].train==(5,18)and sample()[EPIC].test==(16,)
    s=pd.read_csv(DEST/'sample.csv',dtype=str)
    q=s[s.epic==str(EPIC)]
    assert len(q)==1
    v=q.iloc[0]
    assert v.tid==str(TIC)and v.source_id==GAIA and v.train=='5 18'and v.test=='16'
    assert v.c16_role=='reserved' and v.external_use=='forbidden' and float(v.minimum_arcsec)>=315.
    assert EPIC not in set(pd.read_csv(DEST/'c16.csv').epic.astype(int))
    return rows


def get(clock):
    if clock not in CLOCKS:raise ValueError('Unregistered clock')
    x=pd.read_csv(ROOT/(clock+'.csv.gz'))
    assert len(x)==N and list(x.columns)==['mode',*FIELDS]
    assert x.groupby('mode').size().to_dict()==WEIGHTS
    y=x[FIELDS].to_numpy()
    assert np.isfinite(y).all() and (y[:,4]>0).all()
    assert np.all((y[:,0]>2345)&(y[:,0]<2348))
    assert np.all((y[:,1]>26)&(y[:,1]<28))if clock.endswith('full')else np.all((y[:,1]>13)&(y[:,1]<14))
    return y


def quant(x):
    return dict(zip(('q025','q16','median','q84','q975'),np.quantile(x,[.025,.16,.50,.84,.975])))


def host_table(clock,x):
    h=pd.read_csv(ROOT/'host_forecast.csv')
    # In each row insolation was derived with the same host-model draws
    # at a fixed period. Rescale exactly to this clock's own median period.
    h=h[(abs(h.period-27.1729536)<1.e-5)]
    assert len(h)==10
    values=[]
    p=np.median(x[:,1])
    for v in h.itertuples():
        w=(v.period/p)**(4./3.)
        lum=v.luminosity
        s=v.insolation*w
        assert abs(s-lum/(v.mass*(p/365.25)**2)**(2./3.))<.003
        radii=v.radius*109.076*np.sqrt(x[:,4]/1.e6)
        values.append(dict(clock=clock,period_d=p,scenario=v.case,color=v.bc,stellar_mass=v.mass,
            stellar_radius=v.radius,luminosity=lum,teff=v.teff,insolation=s,s_lo=v.insolation_16*w,
            s_hi=v.insolation_84*w,optimistic_lo=v.P_rv,optimistic_hi=v.P_em,
            conservative_lo=v.P_rg,conservative_hi=v.P_mg,optimistic=v.P_rv<=p<=v.P_em,
            conservative=v.P_rg<=p<=v.P_mg,area_radius=np.median(radii),
            area_radius16=np.quantile(radii,.16),area_radius84=np.quantile(radii,.84)))
    return values


def predict():
    verify()
    log=[];streams=inputs(EPIC,log)
    assert len(log)==6
    plans=candidates(EPIC);records=[];forecasts=[];checks=[];physical=[]
    for v in [m for m in plans if m['sign']==1]:
        source=v['source']
        for m in (1,2):
            clock=source+('_half'if m==2 else'_full')
            test=dict(v,p=v['p']/m)
            outputs=[]
            for mode,n in WEIGHTS.items():
                obs={c:(t,y,sig,None)for c,(t,y,sig)in streams[mode].items()}
                raw=windows(v,obs)
                selected=[]
                for w in raw:
                    if (m*w.j)%1!=0:continue
                    item=copy.copy(w);item.j=m*w.j
                    selected.append(item)
                assert {w.c for w in selected}=={5,18}
                post,ess=angles(test,selected,16,n)
                assert ess>=75
                checks.append(dict(clock=clock,mode=mode,score_samples=65536,ess=ess,draws=n,
                     c5=sum(w.c==5 for w in selected),c18=sum(w.c==18 for w in selected)))
                a=pd.DataFrame(post,columns=FIELDS)
                a.insert(0,'mode',mode);outputs.append(a)
                for key,y in zip(FIELDS,post.T):
                    records.append(dict(clock=clock,mode=mode,parameter=key,**quant(y)))
            store(clock+'.csv.gz',pd.concat(outputs,ignore_index=True))
            x=get(clock)
            for key,y in zip(FIELDS,x.T):
                records.append(dict(clock=clock,mode='mixture',parameter=key,**quant(y)))
            physical.extend(host_table(clock,x))
            a,p,d,g,h=np.median(x,axis=0)
            for j in range(math.ceil((SPAN[0]-a-1.)/p),math.floor((SPAN[1]-a+1.)/p)+1):
                centers=x[:,0]+j*x[:,1]
                if centers.max()<SPAN[0]or centers.min()>SPAN[1]:continue
                forecasts.append(dict(clock=clock,cycle=j,additional=m==2 and j%2==1,
                                      nominal=3261<=np.median(centers)<=3338,**quant(centers)))
            print(clock,np.median(x,axis=0),flush=True)
    store('inputs.csv',log)
    store('parameters.csv',records)
    store('convergence.csv',checks)
    store('forecasts.csv',forecasts)
    store('physical.csv',physical)


if __name__=='__main__':predict()
