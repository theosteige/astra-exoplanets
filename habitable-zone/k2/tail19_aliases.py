"""Check ranked clocks against shorter periods in the already exposed discovery visits."""
import sys,math,gzip
from pathlib import Path
from types import SimpleNamespace as NS
import pandas as pd
import numpy as np
from c5_sensitivity import event_windows,stat2
from singlefold_kernel import search
from tail19_quality import regular,allow,inputs,pin,FOLD,OUT

SEAL='8ed0ad4b6eb218e8bf8b06c53c77256fb158dc5783d421325ab397a748f4c5b8'
ROOT=FOLD/'aliases'


def save(k,rows):
    b=pd.DataFrame(rows).to_csv(index=False,lineterminator='\n',float_format='%.11g').encode()
    pin(ROOT/(k+'.csv.gz'),gzip.compress(b,mtime=0,compresslevel=6))


def all_fits(a,b,v,j=0):
    for name,x in [('FCOR',[a[0][:4]]),('SFF',b)]:
        w=event_windows(x,v,preserve=False,exclude=j)
        m,d=stat2(w,v)
        yield name,m,d


def check():
    cases=allow(SEAL)
    matches=[];rows=[];details=[]
    for k,folder in [('base',FOLD),('matched',OUT)]:
        all=pd.read_csv(folder/'leaders.csv')
        for row in all.itertuples():
            e=row.epic
            r,_=cases[e]
            train,a,b,_=inputs(e,r.train[0])
            if k=='matched':(train,a,b),_=regular(r,a,b)
            tag=dict(method=k,epic=e,sign=row.sign,long_period=row.p,first=row.first,duration=row.d)
            if row.sign<0 and row.rank_score<6.0:continue
            aux=NS(**vars(r));aux.role='positive_control'
            hits,_=search(train,aux)
            for h in hits:
                if h['rank']>4:continue
                x=dict(**tag,short_sign=h['sign'],short=h['period'],short_first=h['first'],
                       width=h['duration'],z=h['z'],drop=h['drop'],n=h['n'],rating=h['rating'],
                       rank=h['rank'],period_ratio=row.p/h['period'])
                if h['rank']==1:
                    for src,fit,d in all_fits(a,b,h):
                        for item in ['z','drop','depth','n','chi','sign_ok']:x[src+'_'+item]=(fit or{}).get(item)
                        details.extend(dict(**tag,source=src,short_sign=h['sign'],short=h['period'],**v)for v in d)
                matches.append(x)
            for j in range(2,21):
                if row.p/j<1.24:continue
                v=dict(period=row.p/j,first=row.first,last=row.first+row.p*row.cycles,
                       duration=row.d,sign=row.sign)
                result=dict(**tag,divisor=j,short=row.p/j)
                for src,m,d in all_fits(a,b,v,j):
                    for item in ['z','drop','depth','n','chi','sign_ok']:result[src+'_'+item]=(m or{}).get(item)
                rows.append(result)
            print(k,e,row.sign,round(row.p,5),flush=True)
    save('folds',matches);save('events',details);save('intervening',rows)


if __name__=='__main__':check()
