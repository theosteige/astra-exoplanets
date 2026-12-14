"""Three candidate forecasts. Fit against existing C5+C18 discovery products only."""
import json
import gzip
from pathlib import Path
import numpy as np
import pandas as pd
from fold_aperture import verify,OUT,ROOT,PLAN,emit,sha,pin,read,protected,scale,CAD
from fold_stability import contexts,angles,assess
from coherent_data import roster
from joint import shape
from search import phase

FAMILY={211423671:(26,27),211908826:(19,20),211934092:(26,27,28)}
FOLDER=OUT/'family'
FIELDS=['epoch_bkjd','period_d','duration_d','ingress_fraction','depth_ppm']
PRODUCTS=('FCOR','SFF','PDC')
NDRAW=2048


def store(name,rows,zip=False):
    b=pd.DataFrame(rows).to_csv(index=False,float_format='%.15g',lineterminator='\n').encode()
    if zip:pin(FOLDER/(name+'.csv.gz'),gzip.compress(b,compresslevel=6,mtime=0))
    else:pin(FOLDER/(name+'.csv'),b)


def load(e):
    if e not in FAMILY:raise ValueError('No family assignment')
    q=pd.read_csv(FOLDER/(str(e)+'_draws.csv.gz'))
    assert list(q.columns)==FIELDS and len(q)==NDRAW
    v=q.to_numpy()
    assert np.isfinite(v).all()and (v[:,4]>0).all()
    return v


def studies():
    specs,receipts=verify()
    screen=pd.read_csv(OUT/'screen.csv')
    chosen=screen[screen.epic.isin(FAMILY)&(screen.sign==1)]
    assert len(chosen)==len(FAMILY)==3 and chosen.priority.all()
    assert {v.epic:tuple(map(int,v.cycles.split()))for v in chosen.itertuples()}==FAMILY
    mask=pd.read_csv(ROOT/'known_models.csv')
    selected=specs.reset_index()
    return selected,receipts,screen,mask


def reference(e):
    row=pd.read_csv(OUT/'screen.csv')
    record=row[(row.epic==e)&(row.sign==1)]
    assert len(record)==1 and e in FAMILY
    v=record.iloc[0]
    return v.tc,v.p,v.d


def get_stars(e):
    assert e in FAMILY
    specs,receipts,screen,mask=studies()
    candidates=specs[specs.epic==e].to_dict('records')
    test=next(a for a in candidates if a['sign']==1)
    return test,candidates,receipts,mask


def quant(v):
    return dict(zip(('lo95','lo68','median','hi68','hi95'),np.quantile(v,[.025,.16,.5,.84,.975])))


def forecast():
    specs,receipts,screen,mask=studies()
    parameters=[];times=[];events=[];checks=[]
    for e,cycles in FAMILY.items():
        candidates=specs[specs.epic==e].to_dict('records')
        test=next(a for a in candidates if a['sign']==1)
        grid=contexts(test,candidates,receipts,mask)
        assert all(w.c in (5,18)for w in grid['FCOR'])
        y,eff=angles(test,grid['FCOR'],16,NDRAW)
        if eff<200:raise ValueError('Insufficient support')
        store(str(e)+'_draws',pd.DataFrame(y,columns=FIELDS),True)
        x=load(e)
        r=roster()[e]
        epoch,period,duration,ingress,depth=np.median(x,axis=0)
        for src,frames in grid.items():
            check,rows=assess(frames,x)
            events.extend(dict(epic=e,source=src,**w)for w in rows)
            checks.append(dict(epic=e,source=src,**check))
            if sum(w.j%1==0 for w in frames)<3:continue
            if src=='FCOR':post,c=x,eff
            else:post,c=angles(test,frames,14,NDRAW)
            for key,col in zip(FIELDS,post.T):
                parameters.append(dict(epic=e,source=src,parameter=key,ess=c,**quant(col)))
            for j in cycles:
                tc=post[:,0]+post[:,1]*j
                times.append(dict(epic=e,source=src,cycle=j,sigma_min=1440.*np.std(tc),**quant(tc)))
        a0=x[:,0]+min(cycles)*x[:,1]
        a1=x[:,0]+max(cycles)*x[:,1]
        assert min(a0)>3260 and max(a1)<3342.
        assert max(a0-x[:,1])<3260. and min(a1+x[:,1])>3342.
    store('parameter_summary',parameters)
    store('times',times)
    store('discovery_events',events)
    store('discovery_scores',checks)
    print(pd.DataFrame(parameters).query("source=='FCOR' and parameter in ['period_d','duration_d','depth_ppm']").round(6).to_string(index=False))
    print(pd.DataFrame(times).query("source=='FCOR'").round(7).to_string(index=False))


if __name__=='__main__':forecast()
