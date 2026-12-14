"""Geometry-only estimate of joint K2/TESS yield in the Singlefold allocation."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import qmc
from scipy.special import ndtri
from imaged_power import bkjd,times,count
from block19_catalog import read,emit,sha,pin

HERE=Path('tmp/relay')
LIMITS={5:('20150427','20150710'),6:('20150714','20150930'),17:('20180302','20180508'),18:('20180513','20180702')}
SOURCE='https://keplergo.github.io/KeplerScienceWebsite/data-products.html'


def interval(c):
    start,end=map(bkjd,LIMITS[int(c)])
    return [(start+1.,end-1.)]


def power(r,files):
    sectors,ts=times(r,files)
    assert r.test=={5:18,6:17}[r.train] and len(ts)>0
    a=qmc.Sobol(7,scramble=True,seed=int(r.epic)).random_base2(14)
    lower=max(4.,1.02*r.prv)
    upper=min(100.,.98*r.pem)
    p=lower*(upper/lower)**a[:,0]
    phase=p*a[:,1]
    d=1.815*r.r*(p/r.mass)**(1./3.)*np.sqrt(1.-(.94*a[:,2])**2)/24.
    d_earth=(109.076*r.r)**-2*1.e6/(1.+r.blend)
    # Per-epoch planning noise only. Include one shared stellar scatter
    # component across missions plus independent K2 campaigns.
    k=np.hypot(95.,180.*10**(.26*(r.mag-12.)))
    t=np.hypot(65.,220.*10**(.255*(r.tm-10.)))
    shared=np.exp(.22*ndtri(a[:,6]))
    z1=d_earth*np.sqrt(d*24.*.70/.49)/(k*shared*np.exp(.30*ndtri(a[:,3])))
    z2=d_earth*np.sqrt(d*24.*.70/.49)/(k*shared*np.exp(.35*ndtri(a[:,4])))
    z3=d_earth*np.sqrt(d*24.*.78)/(t*shared*np.exp(.30*ndtri(a[:,5])))
    n1=count(interval(r.train),phase,p,d)
    n2=count(interval(r.test),phase,p,d)
    n3=np.array([count(vis,phase,p,d)for vis in ts])
    result=[]
    for j in range(1,len(ts)+1):
        obs=n3[:j].sum(axis=0)
        withheld=n3[j:].sum(axis=0)
        discovery_1=z1*np.sqrt(n1)
        discovery_3=z3*np.sqrt(obs)
        discovery=np.hypot(discovery_1,discovery_3)
        reserve_k=z2*np.sqrt(n2)
        reserve_t=z3*np.sqrt(withheld)
        reserve=np.hypot(reserve_k,reserve_t)
        q=dict(epic=r.epic,tid=r.tid,train=r.train,test=r.test,prv=r.prv,pmin=lower,pmax=upper,tm=r.tm,r=r.r,n=j,
           discovery=' '.join(map(str,sectors[:j])),reserve=' '.join(map(str,sectors[j:])),
           n_sector=len(ts),both_geom=np.mean((n1>0)&(obs>0)&(n2>0)),k_repeat=np.mean(n2>=2),t_repeat=np.mean(obs>=2),
           median_z1=np.median(discovery_1),median_z2=np.median(reserve_k),median_z3=np.median(discovery_3),
           med_period=np.median(p))
        for label,rad in [('one',1.),('rocky',1.6),('two',2.),('small',2.5)]:
            accept=(np.minimum(discovery_1,discovery_3)*rad**2>=3.)&(discovery*rad**2>=8.)
            test=(reserve*rad**2>=4.)
            kt=(reserve_k*rad**2>=4.)
            q['any_'+label]=np.mean(accept&test)
            q['k2_'+label]=np.mean(accept&kt)
            q['multi_'+label]=np.mean(accept&kt&(n2>=2.))
            q['both_'+label]=np.mean(accept&kt&(reserve_t*rad**2>=3.))
            q['strict_'+label]=np.mean((discovery*rad**2>=10.)&(np.minimum(discovery_1,discovery_3)*rad**2>=4.)&(reserve_k*rad**2>=5.))
        q['ranking']=.55*q['k2_rocky']+.20*q['k2_two']+.15*q['k2_small']+.10*q['both_rocky']
        result.append(q)
    return result


def run():
    q=read(HERE/'disposition.csv')
    f=read(HERE/'tess.csv')
    x=q[q.eligible].copy()
    if not len(x):return
    cases=pd.DataFrame([z for r in x.itertuples()for z in power(r,f)])
    cases.to_csv(HERE/'power.csv',float_format='%.14g',index=False)
    # When two or more TESS sectors exist, leave at least one entirely
    # unused alongside the separate K2 return.
    s=cases[(cases.n<cases.n_sector)|(cases.n_sector==1)].sort_values(['ranking','n'],ascending=[False,True]).drop_duplicates('epic')
    s.to_csv(HERE/'chosen.csv',index=False,float_format='%.14g')
    print('Estimated conditional yield',len(s),int(s.n.sum()),int((s.n_sector-s.n).sum()))
    print(s[['epic','tid','r','tm','prv','test','discovery','reserve','k2_rocky','k2_small','strict_rocky','multi_rocky']].round(3).to_string(index=False))


if __name__=='__main__':run()
