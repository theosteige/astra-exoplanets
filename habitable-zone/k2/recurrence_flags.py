"""Restore only EVEREST's outlier-only flags in a development comparison."""
from pathlib import Path
import numpy as np
import pandas as pd
from recurrence_prior import EPIC,DEST,SPARSE,discovery,read,save,shape,CYCLES,inputs
from recurrence_score import OFFSET,WIDTH,P,DF,CORRECTIONS,MODELS,N,templates,bank,sample,evidence,eval_rows,describe,adjudicate,thresholds
from recurrence_dev import calibrate,sign_test,mock
from precision_stress import fit

OUTLIER=1<<24


def compare():
    star,row,streams=discovery()
    z=pd.read_csv(DEST.parent/'known.csv')
    flags=[];scores=[]
    for e in [211331236,211579112,211916756,EPIC]:
        c=6 if e==EPIC else 5
        _,fc,_,_=inputs(e,c)
        _,t,f,s,_,q=fc[0]
        good=(q==0)|(q==OUTLIER)
        assert not np.any(good&(q&4194304!=0))
        for bit in sorted(set(q)):
            flags.append(dict(epic=e,campaign=c,flag=bit,count=sum(q==bit),
                              retained=bit in (0,OUTLIER)))
        for name,u in z[z.epic==e].groupby('name'):
            for policy,keep in [('zero',q==0),('outlier_allowed',good)]:
                fits=[fit(t[keep],f[keep],s,v.tc,v.d,1,1,3.6)for v in u.itertuples()]
                a=[j for j in fits if j]
                r=dict(epic=e,name=name,policy=policy,n=len(a))
                if a:
                    y=pd.DataFrame(a);w=y.error**-2
                    dep=np.sum(y.depth*w)/sum(w)
                    r.update(depth=dep,z=dep*np.sqrt(sum(w)),positive=sum(y.z>0))
                scores.append(r)
        if e==EPIC:
            for phase in [row.a,(row.a+row.b)/2.,row.b]:
                k=abs(t-phase)<.34
                print(e,phase,'outlier-only',sum(k&(q==OUTLIER)),flush=True)
            streams['FCOR']=(t[good],f[good],s)
    save('flags.csv',flags)
    save('outlier_controls.csv',scores)
    print(pd.DataFrame(scores).to_string(index=False))
    return streams


def run():
    streams=compare();models=templates()
    align=2424.-np.mean([np.median(t)for t in models['short'].times])
    reference={}
    for key,(t,f,s)in streams.items():
        q=bank((t,f),models,align,.5*P)
        reference[key]=eval_rows(q,models,OFFSET)
    x=pd.read_csv(DEST/'injections.csv')
    tests=[];exact=[]
    for i,r in enumerate(x.itertuples()):
        profiles=dict(mock(r.anchor,r.alias,streams,models,int(r.draw),r.sign,r.scale))
        runs={k:calibrate(v,models,reference[k])for k,v in profiles.items()}
        test=sign_test(runs['FCOR'],runs['SFF'],r.sign)
        z=runs['FCOR']['dip'if r.sign==1 else'rise']
        rev=sign_test(runs['FCOR'],runs['SFF'],-r.sign)['outcome']
        tests.append(dict(index=i,alias=r.alias,sign=r.sign,scale=r.scale,short=z['short'],
                         long=z['long'],mixture=z['mixture'],rank=z['mixture_rank'],
                         outcome=test['outcome'],reverse=rev,**test['gates']))
        if i%24==0:print('control',i,flush=True)
        if r.ordinal==0 and r.scale==1.:
            full={k:adjudicate(v,models)for k,v in profiles.items()}
            result=sign_test(full['FCOR'],full['SFF'],r.sign)
            z=full['FCOR']['dip'if r.sign==1 else'rise']
            assert abs(z['short']-tests[-1]['short'])<1.e-9
            exact.append(dict(index=i,alias=r.alias,sign=r.sign,scale=r.scale,
                             rank=z['mixture_rank'],outcome=result['outcome'],**result['gates']))
    save('outlier_recovery.csv',tests);save('exact_examples.csv',exact)
    print(pd.DataFrame(tests).groupby(['alias','scale','sign','outcome']).size(),flush=True)


if __name__=='__main__':run()
