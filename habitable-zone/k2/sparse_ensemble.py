"""Search for common-mode residuals at specific frozen discovery event times."""
from pathlib import Path
import sys
import warnings
import numpy as np
import pandas as pd
from sparse_event_search import load,save,OUT
from sparse_event_kernel import STEP,profile,base
from singlefold_data import inputs

WEAK=(211894013,211597295,212694315)
DUR=np.array([.057,.075,.095,.125,.155,.195,.228])


def clocks():
    allrows=[]
    def add(e,c,s,t,d,label):
        allrows.append(dict(epic=int(e),campaign=int(c),sign=int(s),tc=t,d=d,group=label,
                        profile_d=DUR[np.argmin(abs(DUR-d))]))
    diag=pd.read_csv(OUT/'diagnostics.csv.gz')
    for kind in ('single','double'):
        X=pd.read_csv(OUT/(kind+'.csv.gz')).sort_values('rank',ascending=False)
        use=pd.concat([X[X.sign==1],X[X.sign==-1].drop_duplicates('epic').head(3)])
        for q in use.to_dict('records'):
            if kind=='single':
                add(q['epic'],q['campaign'],q['sign'],q['tc'],q['d'],kind)
            else:
                for k in ('epoch_index','second_index'):
                    row=diag[(diag.epic==q['epic'])&(diag.sign==q['sign'])&(diag['index']==q[k])]
                    assert len(row)==1
                    r=row.iloc[0]
                    add(r.epic,r.campaign,r.sign,r.tc,r.d,kind)
    q=pd.read_csv('findings/singlefold/events.csv.gz')
    for r in q[q.epic.isin(WEAK)&(q.sign==1)&(q.source=='FCOR')].itertuples():
        add(r.epic,r.campaign,r.sign,r.tc,r.d,'shortlist')
    q=pd.read_csv(OUT/'known.csv')
    for name,x in q[q.dip_diagnostic].groupby('name'):
        r=x.iloc[len(x)//2]
        add(r.epic,5,1,r.tc,r.d,'control')
    return pd.DataFrame(allrows).drop_duplicates(['epic','sign','tc'])


def stats(vals,ref,tc,sg,ids):
    z=sg*vals[:,ids]
    good=np.isfinite(z)
    count=good.sum(axis=1)
    # Winsorization bounds each comparison's leverage. Compute an empirical
    # excursion percentile on the simultaneous comparison series itself.
    total=np.nansum(np.clip(z,-3.5,3.5),axis=1)/np.sqrt(np.maximum(1,count))
    inside=count>max(5.,.55*len(ids))
    hit=int(np.rint((tc-ref)/STEP))
    assert 0<=hit<len(z)
    if not inside[hit]:return dict(supported=False,n=count[hit])
    bg=inside&(abs(np.arange(len(z))-hit)*STEP>.30)
    centre=np.median(total[bg]);s=1.4826*np.median(abs(total[bg]-centre))
    rank=(1+np.sum(total[bg]>=total[hit]))/(1+bg.sum())
    return dict(supported=True,n=count[hit],mean_z=np.nanmean(z[hit]),median_z=np.nanmedian(z[hit]),
                z=(total[hit]-centre)/s,rank=rank,nabove=int(sum(z[hit]>2.5)),nbelow=int(sum(z[hit]<-2.5)))


def run(digest):
    stars=load(digest)
    centers=clocks();rows=[]
    for c,a in centers.groupby('campaign'):
        sample=[e for e,r in stars.items()if r.train==(c,)]
        xy=np.array([[float(stars[e].ra),float(stars[e].dec)]for e in sample])
        ref,stop={5:(2306.,2382.),6:(2384.,2464.)}[c]
        x=np.arange(ref,stop,STEP)
        panels={d:np.full((len(x),len(sample)),np.nan,dtype=np.float32)for d in sorted(set(a.profile_d))}
        for j,e in enumerate(sample):
            train,_,_,_=inputs(e,c)
            seq=base(*train)
            if seq is None:continue
            for d,panel in panels.items():
                out=profile(seq,c,d)
                if out is None:continue
                y,origin=out
                i=np.rint((x-origin)/STEP).astype(int)
                k=(i>=0)&(i<len(y))
                panel[k,j]=np.where(y[i[k],1]>0.,y[i[k],0],np.nan)
        for h in a.to_dict('records'):
            j=sample.index(h['epic'])
            dist=np.hypot((xy[:,0]-xy[j,0])*np.cos(np.radians(xy[j,1])),xy[:,1]-xy[j,1])
            order=np.argsort(dist)[1:]
            assert j not in order
            for label,ids in [('field',order),('nearest24',order[:24])]:
                spec=stats(panels[h['profile_d']],ref,h['tc'],h['sign'],ids)
                rows.append(dict(**h,comparisons=label,radius_deg=dist[ids[-1]],**spec))
        del panels
    save('ensemble',rows)
    print(pd.DataFrame(rows).query('sign==1').pivot_table(index=['epic','tc'],columns='comparisons',values='z').round(3))


if __name__=='__main__':run(sys.argv[1])
