"""Signed rehearsal. All real exposures are from spent C5 and C18 visits."""
import numpy as np
import pandas as pd
import sys
from r289_predict import EPIC,verify,CLOCKS,inputs,store,pack
from r289_score import PRODUCTS,posterior,phase_scores,classify
from reseed_data import data,CONTROLS
from search import prep,phase
from joint import CAD,shape


def known():
    h=pd.read_csv('design/history.csv')
    known=h[h.epic.isin(CONTROLS)&(h.default_flag==1)]
    assert len(known)==3
    rows=[]
    for v in known.itertuples():
        for c,d in data(v.epic).items():
            assert c in (5,18)
            t,f=d['TIME'].astype(float),d['PDCSAP_FLUX'].astype(float)
            k=np.isfinite(t+f)&(f>0)&(d['SAP_QUALITY']==0)
            x,y,sig,_=prep(t[k],(f[k]/np.median(f[k])-1.)*1.e6)
            template=np.array([[v.pl_tranmid-2454833.,v.pl_orbper,v.pl_trandur/24.,.13,1000.]])
            for name,q in phase_scores(x,y,sig,template).items():
                rows.append(dict(epic=v.epic,planet=v.pl_name,campaign=c,period=v.pl_orbper,sign=name,**q))
    return rows


def original():
    streams=inputs(EPIC,[])
    raw=data(EPIC)[5]
    u,q=raw['TIME'],raw['SAP_QUALITY']
    resets=u[np.isfinite(u)&((q&(32768|524288|1048576))!=0)]
    groups={}
    k=3299.5-np.nanmedian(u)
    for m in PRODUCTS:
        t,y,sig=streams[m][5]
        gaps=.5*(t[1:]+t[:-1])[np.diff(t)>.03065]
        groups[m]=(t+k,y,np.r_[resets,gaps]+k)
    return groups


def generate(post,clock,sg,kind):
    rng=np.random.default_rng(211642289)
    if kind=='C5':base=original()
    else:
        t=np.arange(3261.,3338.,CAD)
        y=rng.normal(0.,220.,len(t))
        base={m:(t,y,np.zeros(0))for m in PRODUCTS}
    results={}
    for mode,(t,y,r)in base.items():
        delta=np.zeros_like(t);valid=np.ones(len(t),bool)
        if clock:
            e,p,d,g,h=np.median(post[clock],axis=0)
            delta=sg*h*shape(phase(t,p,e),d,g)
            if kind=='hide_extra':
                assert clock.endswith('full')
                valid=abs(phase(t,p,e+p/2.))>.30
            if kind=='no_coverage':
                for pars in post.values():
                    a,b=np.median(pars[:,:2],axis=0)
                    valid&=abs(phase(t,b,a))>.35
            if kind=='one_event':
                j=int(np.round((3299.5-e)/p))
                delta[abs(t-e-j*p)>.2]=0.
        results[mode]=(t[valid],(y-delta)[valid],r)
    return results


def run():
    verify()
    post=posterior();records=[]
    cases=[('ideal',k,s)for k in CLOCKS for s in (1,-1)]
    cases.extend([('ideal',None,0),('no_coverage','coherent_full',1),('hide_extra','coherent_full',1),
                  ('one_event','coherent_full',1),('C5',None,0)])
    cases.extend([('C5',k,s)for k in CLOCKS for s in (1,-1)])
    for kind,clock,sg in cases:
        result=classify(generate(post,clock,sg,kind),post)
        # Verify finite, strict JSON serialization before coupling to a reader.
        pack(result)
        print(kind,clock,sg,result['verdict'],flush=True)
        for name,tests in result['criteria'].items():
            for k,h in tests.items():
                q=result['scores']['FCOR']['phase'][k][name]
                b,m=k.split('_')
                x=result['scores']['FCOR']['local'][b]['line'][name]
                records.append(dict(kind=kind,injected=clock,orientation=sg,verdict=result['verdict'],
                    direction=name,branch=k,z=q['z'],rank=q['rank'],family=q['family'],ratio=q['ratio'],
                    log_ratio=x[m],tied_extra=x['tied_extra'],**{i:v for i,v in h.items()if i!='rivals'}))
    store('known.csv',known())
    store('signed_controls.csv',records)


if __name__=='__main__':run()
