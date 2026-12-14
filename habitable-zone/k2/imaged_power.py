"""Observation geometry and nominal joint discovery and prediction sensitivity."""
from pathlib import Path
from datetime import datetime
import json,sys
import numpy as np
import pandas as pd
from scipy.stats import qmc
from scipy.special import ndtri
from block19_catalog import read,emit,sha,pin
from imaged_inventory import DEST,D

# Approximate first and last calendar dates in NASA K2 Data Products.
DATES={1:('20140530','20140821'),3:('20141114','20150203'),4:('20150207','20150423'),
       5:('20150427','20150710'),8:('20160103','20160323'),12:('20161215','20170304'),
       14:('20170601','20170819'),18:('20180513','20180702')}
PLAN='https://keplergo.github.io/KeplerScienceWebsite/data-products.html'
DAY0=datetime(2009,1,1,12)


def bkjd(date,fmt='%Y%m%d'):
    return (datetime.strptime(date,fmt)-DAY0).total_seconds()/86400.


def eligible():
    v=read(DEST/'candidates.csv.gz')
    q=v[v.clear&v.roster.isin(['primary','external'])&(v.n_short>=2)&v.catalog_alert.isna()&
            ~v.identity_risk&~v.tic_issue&~v.dgaia&~v.d2mass&(v.pm_sep<2.)&(v.dsize<.20)&
            (v.blend<=.20)&v['flags'].isna()&(v.inner_small|(v.ao&v.archived_planets.notna()))].copy()
    # Exclude all hosts previously tested beyond the initial discovery window.
    spent=q.released_files.str.split('|').apply(lambda u:'test'in u)
    assert q[spent].epic.tolist()==['211718187']
    q=q[~spent].copy()
    assert len(q)==26 and q.epic.is_unique and q.tid.is_unique
    assert set(q.train.astype(str).astype(int))<=set(DATES)
    assert set(q[q.roster=='primary'].epic)=={'211305568','211510580'}
    assert (q.loc[q.roster=='primary','test']=='18').all()
    return q.sort_values('epic').reset_index(drop=True)


def times(r,files):
    g=files[files.epic==r.epic].sort_values('sector')
    assert len(g)==r.n_short and g.sector.is_unique
    sectors=g.sector.to_numpy()
    baselines=[]
    for row in g.itertuples():
        t=bkjd(row.file[4:17],'%Y%j%H%M%S')
        baselines.append([(t+.8,t+12.5),(t+14.,t+25.5)])
    # Adjacent visits must not count the same possible observation twice.
    for prev,curr in zip(baselines[:-1],baselines[1:]):
        if prev[-1][-1]>=curr[0][0]:prev[-1]=(prev[-1][0],curr[0][0]-.01)
    return sectors,baselines


def count(intervals,phase,p,d):
    n=np.zeros(len(p))
    for a,b in intervals:
        n+=np.maximum(0.,np.floor((b-.5*d-phase)/p)-np.ceil((a+.5*d-phase)/p)+1.)
    return n


def k2span(c):
    a,b=map(bkjd,DATES[c])
    if c==12:return [(a+1.,2953.),(2958.5,b-1.)]
    return [(a+1.,b-1.)]


def opportunity(r,files,scope='full'):
    sectors,ts=times(r,files)
    z=qmc.Sobol(6,scramble=True,seed=int(r.epic)).random_base2(14)
    lower=max(4.,r.prv*1.025)
    upper=min(100.,r.pem*.975,r.prv*2. if scope=='inner'else np.inf)
    p=lower*(upper/lower)**z[:,0]
    phase=p*z[:,1]
    d=1.815*r.r*(p/r.mass)**(1./3.)*np.sqrt(1.-(.94*z[:,2])**2)/24.
    attenuation=1./(1.+r.blend)
    earth=(109.076*r.r)**-2*1.e6*attenuation
    # Per-hour RMS is a planning model. Values can be much higher in practice.
    rms_k=np.hypot(95.,180.*10**(.26*(r.mag-12.)))*np.exp(.30*ndtri(z[:,3]))
    rms_t=np.hypot(65.,220.*10**(.255*(r.tm-10.)))*np.exp(.30*ndtri(z[:,4]))
    shared=np.exp(.22*ndtri(z[:,5]))
    zk2=earth*np.sqrt(d*24.*.70/.49)/rms_k/shared
    zte=earth*np.sqrt(d*24.*.78)/rms_t/shared
    nk=count(k2span(int(r.train)),phase,p,d)
    nr=count(k2span(18),phase,p,d)if r.test=='18'else np.zeros(len(p))
    nt=np.array([count(visit,phase,p,d)for visit in ts])
    out=[]
    for k in range(1,len(nt)):
        discovery=nt[:k].sum(axis=0)
        test=nt[k:].sum(axis=0)
        z_k=zk2*np.sqrt(nk);z_t=zte*np.sqrt(discovery)
        joint=np.hypot(z_k,z_t);future=np.hypot(zk2*np.sqrt(nr),zte*np.sqrt(test))
        needed=np.sqrt(np.maximum.reduce([8./np.maximum(joint,.0001),3./np.maximum(z_k,.0001),
                                          3./np.maximum(z_t,.0001),4./np.maximum(future,.0001)]))
        record=dict(epic=r.epic,scope=scope,n=k,main=' '.join(map(str,sectors[:k])),reserve=' '.join(map(str,sectors[k:])),
             k2_hold=r.test=='18',min_days=lower,max_days=upper,train_geometry=np.mean((nk>=1)&(discovery>=1)),
             hold_geometry=np.mean((nr+test)>=1),both_geometry=np.mean((nr+test>=1)&(nk>=1)&(discovery>=1)),
             h_tess_geometry=np.mean(test>=1),h_k2_geometry=np.mean(nr>=1),
             median_K=np.median(z_k),median_T=np.median(z_t),median_hold=np.median(future))
        for rad,lab in [(1.,'one'),(1.6,'rocky'),(2.,'two'),(2.5,'small')]:
            record['joint_'+lab]=np.mean(needed<=rad)
            record['hold_'+lab]=np.mean(future*rad**2>=4.)
            record['disc_'+lab]=np.mean((joint*rad**2>=8.)&(np.minimum(z_k,z_t)*rad**2>=3.))
        record['utility']=.55*record['joint_rocky']+.3*record['joint_two']+.15*record['joint_small']
        out.append(record)
    return out


def make():
    q=eligible();f=read(DEST/'receipts.csv.gz')
    rows=[v for r in q.itertuples()for scope in ('full','inner')for v in opportunity(r,f,scope)]
    g=pd.DataFrame(rows)
    v=g[g.scope=='full'].copy()
    v['mean_utility']=.5*v.utility.to_numpy()+.5*g[g.scope=='inner'].utility.to_numpy()
    v['rank']=v.mean_utility*(1.+.20*v.epic.map(q.set_index('epic').ao)+
               .18*v.epic.map(q.set_index('epic').clocks.ge(2)))
    a=v.sort_values(['rank','n'],ascending=[False,True]).drop_duplicates('epic')
    a=a.merge(q[['epic','tid','prv','prg','r','tm','clocks','imaged','archived_planets','train','test','nearest','ra','dec','pmra','pmdec','Gaia']],on='epic')
    return q,g,a


if __name__=='__main__':
    q,g,a=make()
    print(a[['epic','main','reserve','test','tm','joint_rocky','joint_two','joint_small','rank']].round(4).to_string(index=False))
    if '--save'in sys.argv:
        emit(DEST/'power.csv',g);emit(DEST/'best.csv',a)
