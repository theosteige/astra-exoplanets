"""Retrospective control-only test of the dominance of K2-117 b."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from block19_catalog import emit
from triplet_data import authorize,allowed,clocks,inputs,signal,CAD,phase,FOLD
from triplet_fast import search,near

def main(digest):
    authorize(digest)
    e=211331236;c=5
    r,_=allowed(e,c)
    a,records=inputs(e,c,False)
    assert a.e==e and a.c==c and all(q['status']=='spent'for q in records)
    (t,y),_,_=signal(a)
    q=clocks();q=q[q.epic.astype(int)==e].set_index('pl_name')
    assert len(q)==2
    old=pd.read_csv(FOLD/'dense.csv.gz');old=old[old.epic==e]
    rows=[]
    for withheld in ('K2-117 b','K2-117 c'):
        a=q.loc[withheld];target='K2-117 c'if withheld.endswith('b')else'K2-117 b'
        b=q.loc[target]
        k=abs(phase(t,a.pl_orbper,a.epoch_bkjd))>.81*a.duration_d+CAD
        h,_=search((t[k],y[k]),r)
        for v in h:
            hit=near(b.epoch_bkjd,b.pl_orbper,b.duration_d,v['first'],v['period'])and abs(phase(v['last'],b.pl_orbper,b.epoch_bkjd))<.68*b.duration_d
            rows.append(dict(epic=e,campaign=c,mask=withheld,target=target,discard=int((~k).sum()),clock=hit,**v))
    d=pd.DataFrame(rows)
    emit(FOLD/'control_mask.csv',d)
    print('Original periods of first 16 dimming seeds',old[old.sign==1].period.round(5).tolist())
    print('Matches after masking',d[d.clock][['mask','target','sign','period','z','rank','discard']].round(5).to_string(index=False))
    # Record only registered first-ranked discovery diagnostics, no refits.
    table=pd.read_csv(FOLD/'tested.csv')
    activity=pd.read_csv(FOLD/'activity.csv.gz')
    sample=table[table.tier.isin(['mid_M','late_M'])].sort_values('score',ascending=False).drop_duplicates(['epic','sign'])
    summary=activity.merge(sample[['epic','epoch','period','sign']],on=['epic','epoch','period','sign'],validate='many_to_one')
    assert len(summary)==4*16
    emit(FOLD/'summit.csv',summary)
    print(summary[summary.source.isin(['FCOR','offset'])].pivot(index=['epic','sign','source'],columns='case',values='z').round(3).to_string())

if __name__=='__main__':main(sys.argv[1])
