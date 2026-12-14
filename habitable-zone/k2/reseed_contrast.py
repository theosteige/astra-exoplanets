"""Post-selection stress test using only previously spent C5 and C18 reductions."""
from pathlib import Path
import math,sys,json
import numpy as np
import pandas as pd
import coherent_data as old
from reseed_data import authorize,data,FOLD,DEST,sha
from acquire import retrieve,sample,paths
from search import series,mad
from joint import win,shape,CAD
from reseed_search import persist

PRIOR='00b9884c0bf4d488ccb1fcb1f78c91e6f0a55f142da01df6133db67493e829b3'
ONLY=(211616041,211616135,211642289,211757404,211828146,211886612,212173098)


def inputs(epic,receipts):
    assert epic in ONLY
    s=sample()[epic]
    assert s.train==(5,18)and s.test==(16,)
    master=pd.read_csv('design/inputs.csv')
    pdc=pd.read_csv(DEST/'products.csv')
    by={}
    for c,x in data(epic).items():
        assert c in (5,18)
        t,f=x['TIME'].astype(float),x['PDCSAP_FLUX'].astype(float)
        keep=np.isfinite(t+f)&(f>0)&((x['SAP_QUALITY']&1130799)==0)
        if epic==211616041:
            assert epic not in old.roster()
            assert all(p.exists()for p in paths(epic,c,'train'))
            b,q=retrieve(epic,c)
            assert sha(b)==q['sha256']==master.loc[(master.epic==epic)&(master.code==c),'sha256'].item()
            sources={'K2SFF':series(b)}
            digests={'K2SFF':q['sha256']}
        else:
            sources,_,_=old.original(epic,c)
            r=old.expected()[epic,c]
            digests={'K2SFF':r['SFF'],'FCOR':r['FCOR']}
        sources['PDC']=(t[keep],(f[keep]/np.median(f[keep])-1.)*1.e6)
        digests['PDC']=pdc.loc[(pdc.epic==epic)&(pdc.campaign==c),'sha256'].item()
        for mode,(u,y)in sources.items():
            assert np.all(np.diff(u)>0)and np.isfinite(y).all()
            sig=max(12.,mad(np.diff(y)[np.diff(u)<.031])/np.sqrt(2.))
            by.setdefault(mode,{})[c]=(u,y,sig)
            receipts.append(dict(epic=epic,campaign=c,mode=mode,sha256=digests[mode],n=len(u),sigma=sig))
    return by


def score(p,D,e,sg,visits,degree,bound,key,detail):
    records=[]
    for c,(t,y,sig)in visits.items():
        for cycle in range(math.ceil((t[0]-e)/p),math.floor((t[-1]-e)/p)+1):
            center=e+p*cycle
            k=dict(**key,campaign=c,cycle=cycle,center=center)
            m=win(t,y,sig,center,D,degree,bound)
            if not m:
                detail.append(dict(**k,coverage=False));continue
            h=shape(m.x,D)
            core=h>.08
            k.update(points=core.sum(),area=h.sum()*CAD/(.87*D),noise=m.sig,red=m.red,reject=m.reject)
            if core.sum()<2 or k['area']<.5:
                detail.append(dict(**k,coverage=False));continue
            a=m.K@h;diag=m.K.diagonal()
            w=h@a;u=-sg*h@m.ky
            # Residual precision after deleting one datum, including refitting
            # the polynomial. Clipping and noise hyperparameters stay fixed.
            ui=u+sg*a*m.ky/diag;wi=w-a*a/diag
            ok=core&(wi>1.e-15)
            assert ok.any() and w>1.e-15
            worst=np.flatnonzero(ok)[np.argmin(ui[ok]/np.sqrt(wi[ok]))]
            k.update(coverage=True,w=w,u=u,depth=u/w,se=w**-.5,z=u/np.sqrt(w),
                     deletion_bkjd=center+m.x[worst],deletion_z=ui[worst]/np.sqrt(wi[worst]),
                     deletion_w=wi[worst],deletion_u=ui[worst],
                     core_frac_max=(h[core]**2).max()/(h@h))
            records.append(k);detail.append(k)
    n=len(records)
    if not n:return dict(n=0)
    df=pd.DataFrame(records)
    z=lambda x:x.u.sum()/np.sqrt(x.w.sum()) if len(x)else np.nan
    u,w=df.u.sum(),df.w.sum()
    drop=((u-df.u)/(w-df.w)**.5).min() if n>1 else np.nan
    a,b=[df[df.cycle%2==i]for i in (0,1)]
    odd=(a.u.sum()/a.w.sum()-b.u.sum()/b.w.sum())/(1/a.w.sum()+1/b.w.sum())**.5 if len(a)and len(b)else np.nan
    return dict(n=n,n5=(df.campaign==5).sum(),n18=(df.campaign==18).sum(),
        z=z(df),z5=z(df[df.campaign==5]),z18=z(df[df.campaign==18]),
        depth=u/w,se=w**-.5,chi=((df.depth-u/w)**2*df.w).sum(),odd=odd,
        drop=drop,faintest=df.z.min(),core=df.deletion_u.sum()/df.deletion_w.sum()**.5,
        strongest_fraction=(df.u/u).max()if u>0 else np.nan)


def main(seal):
    stars=authorize(seal);old.authorize(PRIOR)
    scan=json.loads((FOLD/'scan.json').read_bytes())
    assert scan['lock']==seal and sha((FOLD/'leaders.csv').read_bytes())==scan['files']['leaders.csv']
    leaders=pd.read_csv(FOLD/'leaders.csv')
    oldtab=pd.read_csv('findings/coherent/leaders.csv')
    results=[];detail=[];receipts=[]
    for e in ONLY:
        assert not stars[e].control
        tab=leaders[leaders.epic==e]
        assert set(tab.sign)=={-1,1}
        cases=[(v.events,v.period,v.duration,v.first,v.sign)for v in tab.itertuples()]
        if e==211642289:
            prior=oldtab[(oldtab.epic==e)&(oldtab.sign==1)].iloc[0]
            assert abs(prior.p-27.17295363)<1.e-8
            cases.append(('earlier',prior.p,prior.d,prior['first'],1))
            cases.extend([(k+'half',p/2,d,t,s)for k,p,d,t,s in cases if s==1 and k in ('many','earlier')])
        for mode,visits in inputs(e,receipts).items():
            for k,p,d,t,s in cases:
                for order,bound in [(1,4.),(2,3.6)]:
                    key=dict(epic=e,group=k,period=p,duration=d,epoch=t,sign=s,mode=mode,degree=order)
                    observed=score(p,d,t,s,visits,order,bound,key,detail)
                    results.append(dict(**key,**observed))
    assert len(receipts)==40
    persist('contrast_receipts.csv',receipts)
    persist('contrast.csv',results)
    persist('contrast_events.csv.gz',detail)
    print(len(results),'fits',len(detail),'event windows',flush=True)


if __name__=='__main__':main(sys.argv[1])
