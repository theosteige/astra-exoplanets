"""Diagnostics of the failed comparison gate. No target data or score changes."""
import sys
import numpy as np
import pandas as pd
from fill_return_verify import (authorize,controls,load,rescale,both,RESERVE,LEDGER,LOG,
                       REG,sha,read,emit,save,json,interval95,GRID)
from fill_flare import alternative
from fill_return_score import raw,CAD,template,DEPTH

DEST=RESERVE/'audit'
EVENT='211718834'


def context():
    g=read(RESERVE/'matched'/'raw_challenge.csv.gz')
    m,=g[(g.kind==0)&g.accepted_shape].itertuples()
    assert m.epic==EVENT and m.sign==-1
    t=m.epoch
    a=load(EVENT)
    k,z=both(a)
    c,factor=rescale(a,z['fc'])
    p,q=both(c)
    j=m.j
    assert abs(GRID[int(j)]-t)<1.e-7 and abs(p[-1][0]['stat']-m.metric)<.001
    rows=[]
    for label,target,banks in [('original',a,z),('matched',c,q)]:
        for key in ('fc','sf','pdc'):
            u=banks[key]
            i=int(j)
            rows.append(dict(scale=label,method=key,epoch=t,depth=u.d[i],error=u.sd[i],z=u.z[i],
                covered=u.ok[i],share=u.share[i],mismatch=u.mis[i],count=u.centers[i]))
        for degree in (3,5):
            u=raw(target,t,degree=degree)
            if u:
                rows.append(dict(scale=label,method='raw'+str(degree),epoch=t,depth=u['raw_d'],error=u['raw_sd'],
                 z=u['raw_z'],covered=True,share=u['raw_lev'],mismatch=u['raw_mis'],count=u['core_n']))
    frame=pd.DataFrame(rows)
    emit(DEST/'blocking_scores.csv',frame)
    table=dict(t=a.t,dt=a.t-t,quality=a.flag,everest=a.evq,clean=a.keep,shape=template(a.t-t),
           dx=a.xy[:,0],dy=a.xy[:,1],mom1=a.cent[:,0],mom2=a.cent[:,1])
    for key in ('fc','sf','pdc','sap'):
        f=getattr(a,key)
        mask=np.isfinite(f)&a.keep&(abs(a.t-t)>.125)&(abs(a.t-t)<.56)
        line=np.polyfit(a.t[mask]-t,f[mask],1)
        flux=(f/np.polyval(line,a.t-t)-1.)*1.e6
        table[key]=flux
    w=pd.DataFrame(table)
    emit(DEST/'blocking_event.csv',w[w.dt.abs()<.6])
    print(frame[['scale','method','depth','error','z','share','mismatch']].round(2).to_string(index=False))
    print(w[w.dt.abs()<.135][['dt','quality','everest','shape','fc','sf','pdc','sap','dx']].round(3).to_string(index=False))
    result=[]
    for trial,path in [('pilot',LOG),('unscaled',RESERVE/'unscaled'),('matched',RESERVE/'matched')]:
        f=read(path/'raw_challenge.csv.gz')
        valid=f[(f.kind==0)&(f.status=='ok')]
        for sg in (1,-1):
            b=valid[valid.sign==sg]
            h=f[(f.sign==sg)&(f.kind==sg)]
            a0=h[h.status=='ok']
            limit=f[(f.sign==sg)&(f.kind==sg)&(f.accepted_shape)&(f.near==True)].metric.max()
            result.append(dict(mode=trial,sign=sg,n=len(h),nscore=len(a0),ncover=int(a0.at_truth.sum()),
                 null_local=int(b.pass_local.sum()),null_shape=int(b.accepted_shape.sum()),null_max=b.metric.max(),
                 inj_local=int(h.pass_local.sum()),inj_shape=int(h.accepted_shape.sum()),
                 inj_shape_near=int((h.accepted_shape&(h.near==True)).sum()),inj_max_near=limit,
                 final=int(h.recovered.sum())))
    f=pd.DataFrame(result)
    print(f.round(2).to_string(index=False))
    emit(DEST/'sign_counts.csv',f)
    discrepancy=[]
    for label,s in [('first',LOG),('unscaled',RESERVE/'unscaled'),('matched',RESERVE/'matched')]:
        rows=read(s/'signed_tails.csv.gz')
        for (sg,n),q in rows.groupby(['sign','centers']):
            discrepancy.append(dict(group=label,sign=sg,centers=n,n_trial=int(q.valid.sum()),
              effective_mass=q.mass.sum(),**{k:int(q[k].sum())for k in q if k.startswith('ge')}))
    emit(DEST/'trial_tails.csv',pd.DataFrame(discrepancy))


if __name__=='__main__':
    authorize(sys.argv[1])
    verdict=json.loads((RESERVE/'quality.json').read_bytes())
    assert not verdict['passed']
    context()
