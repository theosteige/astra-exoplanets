"""Describe selected periods and ambiguities. No photometry or new cuts."""
import numpy as np
import pandas as pd
from deep_catalog import F,R
from deep_report import checkfile
from block19_catalog import emit
def main():
    checkfile('raw_sha256.json')
    a=pd.read_csv(F/'tests.csv.gz')
    v=pd.read_csv(R/'sample.csv')
    a=a[a.epic.isin(v.epic)]
    e=pd.read_csv(F/'events.csv.gz')
    g=e[e.stream.eq('protected')&e.epic.isin(v.epic)]
    leaders=a[a.screen].sort_values('combined',ascending=False).drop_duplicates(['epic','sign'])
    rows=[]
    for q in leaders.itertuples():
        b=a[a.epic.eq(q.epic)&a.sign.eq(q.sign)&a['rank'].ne(q.rank)].copy()
        other=leaders[leaders.sign.ne(q.sign)&leaders.epic.ne(q.epic)]
        same=leaders[leaders.sign.eq(q.sign)&leaders.epic.ne(q.epic)]
        own=g[g.epic.eq(q.epic)&g.sign.eq(q.sign)]
        z=own[own['rank']==q.rank]
        dates=z.tc.to_numpy()
        cases=[]
        for r in b.itertuples():
            times=own[own['rank'].eq(r.rank)].tc.to_numpy()
            if not len(times):continue
            nearest=np.abs(dates[:,None]-times[None,:])
            common=(nearest.min(axis=1)<.5*(r.duration+q.duration)).sum()
            cases.append((r.combined,common,r.rank,r.period,r.screen))
        pair=max([k for k in cases if k[1]>=2],default=(np.nan,0,0,np.nan,False))
        rival=max([k for k in cases if k[1]<2],default=(np.nan,0,0,np.nan,False))
        rows.append(dict(epic=q.epic,sign=q.sign,rank=q.rank,period=q.period,epoch=q.epoch,score=q.combined,
          opposite_as_high=int((other.combined>=q.combined).sum()),same_as_high=int((same.combined>=q.combined).sum()),
          n_other=len(v)-1,paired_rival=pair[0],paired_common=pair[1],paired_rank=pair[2],paired_period=pair[3],paired_pass=pair[4],
          other_rival=rival[0],other_rank=rival[2],other_period=rival[3],other_pass=rival[4],n=len(z),rise_min=z.z.min(),
          z_gt_2=int((z.z>=2.).sum()),z_gt_3=int((z.z>=3.).sum()),max_information_fraction=z['info'].max()/z['info'].sum(),
          max_point_leverage=z.share.max(),max_red=z.red.max(),min_gap=z.gap.min(),minimum_coverage=z.cover.min()))
    frame=pd.DataFrame(rows)
    emit(F/'context'/'margin.csv',frame)
    print(frame[frame.sign==1][['epic','period','score','opposite_as_high','paired_rival','paired_period','paired_pass','other_rival','n','rise_min','z_gt_2','z_gt_3','max_point_leverage']].head(10).round(3).to_string(index=False))
if __name__=='__main__':main()
