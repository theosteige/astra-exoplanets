"""Evaluate a pre-existing K2-only discovery signal with independent local reductions."""
import json
from functools import lru_cache
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from coherent_stress import SEAL,authorize
from coherent_data import original,expected,roster,scale
from acquire import D,sha
from search import CAD,phase,mad,prep
from joint import shape
from nearby_catalog import pin
from precision_stress import fit,aggregate,epochs
import pdc
E=211410771
ROOT=Path('findings/coherent')
CASE=ROOT/str(E)
SURVEY='71c952e7b36588bc6a6bdd06270ba6cd3dc0a4ad509fb9f5594b78ac904b28d2'


def verify(local=True):
    authorize(SEAL,local=local)
    doc=ROOT/'sha256.json'
    assert sha(doc.read_bytes())==SURVEY
    for p,h in json.loads(doc.read_bytes()).items():assert sha(Path(p).read_bytes())==h
    assert roster()[E].train==(5,18)and roster()[E].test==(16,)
    assert roster()[E].source=='everest' and roster()[E].role=='search'


def save(key,rows):
    b=pd.DataFrame(rows).to_csv(index=False,float_format='%.14g',lineterminator='\n').encode()
    pin(CASE/(key+'.csv'),b)


@lru_cache()
def clock():
    q=pd.read_csv(ROOT/'leaders.csv')
    row=q[(q.epic==E)&(q.sign==1)]
    assert len(row)==1 and row.iloc[0].cycles==32
    a=row.iloc[0]
    return a['first'],a.p,a.d


@lru_cache()
def data(c):
    if c not in (5,18):raise ValueError('Discovery measurements only')
    r=pd.read_csv(D/'pdc_inputs.csv')
    z=r[(r.epic==E)&(r.code==c)]
    assert len(z)==1 and int(z.iloc[0].channel)==33
    x,meta=pdc.load(E,c)
    assert meta['sha256']==z.iloc[0].sha256 and meta['channel']==33
    t=x['TIME'].astype(float)
    valid=np.isfinite(t)
    t=t[valid]
    q=x['SAP_QUALITY'][valid].astype(int)
    assert len(t)>2000 and np.all(np.diff(t)>0.)
    raw,flags,resets=original(E,c)
    out=dict(time=t,campaign=c,q=q,row=np.where(valid)[0])
    for a,b in [('PDC','PDCSAP_FLUX'),('SAP','SAP_FLUX')]:
        f=x[b][valid].astype(float);ok=(q==0)&(f>0)&np.isfinite(f)
        out[a]=np.where((f>0)&np.isfinite(f),(f/np.median(f[ok])-1.)*1.e6,np.nan)
    for a,b in [('x','POS_CORR1'),('y','POS_CORR2'),('cx','MOM_CENTR1'),('cy','MOM_CENTR2')]:
        out[a]=x[b][valid].astype(float)
    for a,b in [('FCOR','FCOR'),('SFF','K2SFF')]:
        u,v=raw[b]
        delta,i=cKDTree(u[:,None]).query(t[:,None])
        k=delta<.0001
        assert k.sum()>1700 and k.sum()==len(np.unique(i[k]))
        out[a]=np.where(k,v[i],np.nan)
        if a=='FCOR':out['fq']=np.where(k,flags[i],2**30)
    gap=np.r_[t[(q&(32768|524288|1048576))!=0],resets,.5*(t[1:]+t[:-1])[np.diff(t)>1.50*CAD]]
    out['reset_h']=cKDTree(gap[:,None]).query(t[:,None])[0]*24.
    out['keep']=(out['fq']==0)&(q==0)
    return pd.DataFrame(out),dict(epic=E,campaign=c,channel=33,PDC=meta['sha256'],FCOR=expected()[E,c]['FCOR'],SFF=expected()[E,c]['SFF'])


def windows(x):
    e,p,d=clock();t=x.time.to_numpy()
    return [(j,e+j*p)for j in epochs(t,e,p)]


def diagnostic(x,records,out,sources):
    e,p,d=clock()
    t=x.time.to_numpy()
    for src in sources:
        a=x[src].to_numpy()
        for model in ('common','quadratic','buffer','step'):
            k=x.keep.to_numpy()&np.isfinite(a)
            if model=='buffer':k&=x.reset_h.to_numpy()>1.15*CAD*24.
            y=a[k];u=t[k];sig=scale(u,y)
            for j,tc in windows(x):
                if model=='step':
                    q=step(x,u,y,sig,tc,d)
                else:
                    q=fit(u,y,sig,tc,d,1,2 if model=='quadratic'else 1,
                          4.0 if model=='quadratic'else 3.0)
                if q: records.append(dict(campaign=int(x.campaign.iloc[0]),source=src,model=model,cycle=j,**q))
    for j,tc in windows(x):
        l=x[abs(x.time-tc)<.48].copy()
        l['cycle']=j;l['tc']=tc;l['dt_hr']=24*(l.time-tc)
        out.extend(l.to_dict('records'))


def step(x,u,y,sig,tc,d):
    use=abs(u-tc)<3.75*d
    a=u[use]-tc;y=y[use]
    q=x.q.to_numpy();t=x.time.to_numpy()
    jumps=t[(q&(32768|524288|1048576))!=0]-tc
    X=[np.ones(len(a)),a/d]
    for gap in jumps[abs(jumps)<1.20*d]:
        X.append((a>gap).astype(float))
    X=np.array(X).T
    basis=np.linalg.svd(X,full_matrices=False)
    B=basis[0][:,basis[1]>1.e-9]
    h=shape(a,d)
    fit_basis=np.column_stack((B,-h))
    cov=np.linalg.pinv(fit_basis.T@fit_basis,rcond=1.e-8)
    sol=cov@fit_basis.T@y
    resid=y-fit_basis@sol
    sc=max(sig,mad(resid[abs(a)>.7*d]))
    error=np.sqrt(cov[-1,-1])*sc
    num=h-B@(B.T@h)
    if num@num<.1 or (h>.2).sum()<2:return
    return dict(tc=tc,n=len(y),depth=sol[-1],error=error,z=sol[-1]/error,sigma=sc,
                max_contribution=np.max(abs(num*resid))/(max(error,abs(sol[-1]))*sum(num**2)),
                chi=sum(resid**2)/(sc**2*(len(y)-len(sol))),support=h.sum()*CAD/d,
                near_flare=np.max(resid/sc))


def summaries(events):
    table=pd.DataFrame(events);stats=[]
    for (s,m),q in table.groupby(['source','model']):
        v=aggregate(q.to_dict('records'))
        stats.append(dict(source=s,model=m,**v))
    return pd.DataFrame(stats)


def run():
    catalog=[];rows=[];out=[]
    for c in (5,18):
        x,meta=data(c)
        catalog.append(meta)
        diagnostic(x,rows,out,['FCOR','SFF','PDC'])
    q=summaries(rows)
    save('inputs',catalog);save('measurements',out);save('depths',rows);save('summary',q)
    print(q[['source','model','n','depth','err','z','drop','weakest']].round(2).to_string(index=False))
    print(pd.DataFrame(rows).query('model=="common" and source=="PDC"')[['campaign','tc','depth','error','z']].round(3).to_string(index=False))


if __name__=='__main__':
    verify()
    run()
