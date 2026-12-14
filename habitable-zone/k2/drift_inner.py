"""K2-345: expand every inner ephemeris mask, in both time training and scoring."""
import sys
import numpy as np
import pandas as pd
from drift_search import authorize,measurements,pieces,tables,fixed,MODES
from drift_inventory import emit,OUT,read
from drift_kernel import CAD,observables
from drift_access import visit


def assess(digest):
    authorize(digest)
    x,_,_,masks=tables()
    r,=x[x.epic=='212088059'].itertuples()
    blocks=list(masks[masks.epic==r.epic].itertuples())
    assert len(blocks)==3 and all(s.role=='catalog'for s in blocks)
    raw={c:visit(r.epic,c)for c in (5,18)}
    d=read(OUT/'diagnostics.csv.gz')
    q=d[(d.epic==r.epic)&(d.robust|(d.order==1))]
    records=[]
    for half in (0.,3.,5.,8.):
        expanded=[w._replace(duration=max(w.duration,(half/24.-.5*CAD)/.88))for w in blocks]
        obs=[(c,observables(r.epic,c,a,expanded))for c,a in raw.items()]
        for mode in MODES:
            ref=pieces(obs,mode)
            for a in q.itertuples():
                for c,s in ref:
                    est=fixed([(c,s)],a.period,a.epoch,a.duration,a.sign)
                    records.append(dict(epic=r.epic,sign=a.sign,p=a.period,t=a.epoch,d=a.duration,mode=mode,camp=c,
                                original_robust=a.robust,min_half_h=half,**est))
    u=pd.DataFrame(records)
    emit(OUT/'inner_stress.csv',u)
    best=q[q.robust].sort_values('main_z',ascending=False).head(1)
    if len(best):
        a=u[u.p.eq(best.period.iloc[0])]
        print(a.pivot(index=['mode','min_half_h'],columns='camp',values='z').round(3).to_string(),flush=True)


if __name__=='__main__':assess(sys.argv[1])
