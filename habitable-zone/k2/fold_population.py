"""Descriptive population controls. No access to individual light curves."""
from fold_control import *
from scipy.spatial.distance import cdist


def neighboring_periods():
    # The period band was noticed by eye. Show other occupants and all
    # candidate/peer event coincidences. Do not test a post-hoc p-value.
    leaders=pd.read_csv(ROOT/'leaders.csv')
    samples=pd.read_csv(ROOT/'events.csv.gz')
    band=leaders[leaders.p.between(34.95,35.65)]
    target=211410771
    reference=band[(band.epic==target)&(band.sign==1)].iloc[0]
    def overlap(v):
        q=samples[(samples.epic==v.epic)&(abs(samples.p-v.p)<1.e-5)&(samples.sign==v.sign)&(samples.source=='FCOR')]
        assert len(q)>0
        return q
    t=overlap(reference)
    rows=[]
    for _,v in band.iterrows():
        use=overlap(v)
        gap=cdist(t.tc.to_numpy()[:,None],use.tc.to_numpy()[:,None]).min(axis=1)
        rows.append(dict(epic=int(v.epic),sign=int(v.sign),period=v.p,epoch=v['first'],cycles=int(v.cycles),
                         fitted_events=len(use),min_dist_day=min(gap),within_3h=int((gap<3/24.).sum()),
                         within_30m=int((gap<.50/24.).sum())))
    result=pd.DataFrame(rows).sort_values('period')
    export('period_group',result)
    print(result.round(5).to_string(index=False))


def runs():
    z=pd.read_csv(DEST/'stacks.csv.gz')
    rows=[]
    for e,g in z[(z.source=='FCOR')&(z.kind=='main')].groupby('target'):
        target=g[(g.epic==e)&(g['shift']==0)].iloc[0]
        scan=g[(g.epic!=e)&(g['shift']!=0)]
        assert target.n==4 and len(scan)==12*299
        for polarity in (1,-1):
            full=scan.n==4
            strong=scan.z*polarity>=target.z
            weakest=scan.minimum if polarity==1 else -scan.maximum
            rec=dict(target=e,sign=polarity,target_z=target.z,target_min=target.minimum,
                     trials=len(scan),complete=int(full.sum()),above_total=int(strong.sum()),
                     complete_above=int((strong&full).sum()),
                     above_total_min1=int((full&strong&(weakest>=1.)).sum()),
                     above_target_min=int((full&(weakest>=target.minimum)).sum()),
                     highest_total=float(np.max(scan.z*polarity)),
                     strongest_minimum=float(weakest[full].max()))
            rows.append(rec)
    export('shift_comparison',rows)
    print(pd.DataFrame(rows).round(3).to_string(index=False))


if __name__=='__main__':
    authorize(SEAL)
    context()
    neighboring_periods()
    runs()
