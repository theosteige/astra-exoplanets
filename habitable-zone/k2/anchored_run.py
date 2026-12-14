"""Clock-locked re-evaluation. One K2 campaign pair per exact receipt, offline."""
from collections import defaultdict
import json,sys,time
import pandas as pd
import numpy as np
from anchored_catalog import G,O,ALL,CONTROL,FOCAL,read,verify,permitted,emit
from anchored_model import field,empirical_cases,gather,detrend
from search import CAD

def run(lock):
    start=time.monotonic();verify(lock)
    clocks=pd.read_csv(G/'clocks.csv')
    peers=pd.read_csv(G/'comparisons.csv').query('chosen')
    observations={(e,c):read(e,c)for e,c in sorted(permitted())}
    result=defaultdict(list)
    for e in sorted(ALL):
        book=clocks[clocks.epic==e]
        group={c:s for (ep,c),s in observations.items() if ep==e}
        ref={}
        for c,raw in group.items():
            query=peers[(peers.target==e)&(peers.campaign==c)]
            cases=[(observations[row.epic,c],row.same_channel)for row in query.itertuples()]
            u=field(raw,cases);ref[c]=u
            result['peers'].append(dict(epic=e,campaign=c,n=len(raw.t),peers=u.B,same_channel=u.present,
               max_median_dt=u.delta,median_n=np.median(u.n),low_support=int((u.n<10).sum()),
               high_reset=int((u.reset>.25).sum()),synchronous=int((abs(u.center)>.55).sum())))
        for q in book.itertuples():
            mask=[q] if e not in CONTROL else list(book.itertuples())
            cases={c:detrend(v,ref[c],mask)for c,v in group.items()}
            for c,s in cases.items():
                result['conditioning'].append(dict(key=q.key,epic=e,campaign=c,rows=len(s.t),protected=int((~s.mask).sum()),
                        sigma=s.sig[0],rho=s.rho[0],initial=s.sig[1],fcor=s.sig[2],sff=s.sig[3],rms=np.std(s.pred),
                        field_max=np.max(abs(s.pred/s.sig[0]))))
            trial=empirical_cases(cases,q)
            for sg in (1,-1):
                base=dict(key=q.key,role=q.role,epic=e,expected=q.sign,sign=sg,rank=q.rank,previous=q.old,passed=q.screen)
                z,events,points=gather(trial,sg,details=True)
                result['fixed'].append({**base,**z})
                result['windows'].extend({**base,**r}for r in events)
                if sg==q.sign:result['cadences'].extend({**base,**r}for r in points)
            if q.role=='primary':
                # Complementary signed phase controls are placed only on already
                # examined dates, avoiding originally protected neighborhoods.
                for k in range(64):
                    offset=q.period*((k+.5)/64.-.5)
                    sub=empirical_cases(cases,q,offset)
                    for sg in (1,-1):
                        for kind in ('none','transit','impulse'):
                            z,_,_=gather(sub,sg,kind=kind,depth=q.depth)
                            result['shifts'].append(dict(epic=e,key=q.key,sign=sg,index=k,offset=offset,
                                     kind=kind,applied_ppm=q.depth if kind!='none'else 0.,**z))
            print(q.key,len(trial),round(time.monotonic()-start,2),flush=True)
    assert len(result['shifts'])==768 and len(result['fixed'])==56
    for k,v in result.items():emit(O/(k+('.csv.gz'if k in ('cadences','windows','shifts')else'.csv')),pd.DataFrame(v))
    print('Seconds',round(time.monotonic()-start,2))
if __name__=='__main__':run(sys.argv[1])
