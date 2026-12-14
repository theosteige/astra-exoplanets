"""Summarize signed searches and check that both use identical discovery observations."""
from pathlib import Path
import sys,json
import numpy as np
import pandas as pd
from acquire import sha
from tail19_data import ARCH,FOLD,assigned,authorize,pin,DEST
from tail19_quality import PARENT,OUT,ROOT


def table(path,name):
    p=path/(name+'.csv')
    if not p.exists():p=p.with_suffix('.csv.gz')
    try:return pd.read_csv(p)
    except pd.errors.EmptyDataError:return pd.DataFrame()


def group_counts(x,labels):
    if not len(x):return []
    return x.groupby(labels,dropna=False).size().reset_index(name='count').to_dict(orient='records')


def verify():
    authorize(PARENT)
    work=assigned()
    total=0
    for e,(r,v)in work.items():
        c=r.train[0]
        if r.role=='positive_control':continue
        j=ARCH/f'{e}_{c}.json'
        m=json.loads(j.read_bytes())
        assert m['epic']==e and m['campaign']==c and m['seal']==PARENT
        assert m['archive']==sha(j.with_suffix('.npz').read_bytes())
        assert m['url_fcor']==v.FCOR and m['url_sff']==v.SFF
        total+=m['fcor_bytes']+m['sff_bytes']
    assert len(list(ARCH.glob('*.npz')))==len(list(ARCH.glob('*.json')))==145
    print('API bytes retained before compression and extraction',total)
    return work


def main():
    work=verify()
    z=table(FOLD,'inventory')
    assert len(z)==z.epic.nunique()==149 and set(z.epic)==set(work)
    x=z[z.role=='discovery']
    assert x.n_shared.min()>0
    print('Campaign sizes',x.campaign.value_counts().to_dict(),'min paired',x.n_shared.min(),
         'median fraction',(x.n_shared/x.n_fcor).median())
    for p in (FOLD,OUT):
        print('PASS',p)
        c=table(p,'controls')
        print('controls',c.dip_rank.notna().sum(),c.rise_rank.notna().sum(),'of',len(c))
        for key in ['leaders','single','double']:
            k=table(p,key)
            print(key,group_counts(k,['sign']))
            if not len(k):continue
            cols=[a for a in ['epic','sign','first','p','tc','a','b','radius','rp','rank','rank_score','ratio','FCOR','SFF']if a in k]
            print(k[cols].head(12).round(6).to_string(index=False))
    q=table(OUT,'quality');assert set(q.epic)==set(work) and len(q)==149
    print('Quality cut',q.retained.min(),'median loss to mask after matching',1.-q.fraction_matched.median())
    a=table(OUT,'injections')
    assert len(a)==290 and a.groupby('epic').size().eq(2).all()
    a['clock']=a.period_match|a.double_match
    a['three_snr']=(a.est_snr>=8)&(a.sampled>=3)
    for s in [a,a[a.sampled>0],a[a.three_snr]]:
        print('sim',s.groupby('sign').agg(n=('sign','size'),recovered=('recovered','sum'),
              clock=('clock','sum'),single=('single_match','sum'),opposite=('opposite','sum')).to_string())
    print(a.groupby(['sign','radius']).agg(n=('sign','size'),recovered=('recovered','sum'),
          clock=('clock','sum'),single=('single_match','sum'),opposite=('opposite','sum')).to_string())
    b=table(FOLD,'fold_injections');print('fold injections',b.groupby('sign').fold_rank.agg(['count','size']).to_string())
    s=table(FOLD,'sparse_injections');print('sparse',s.groupby(['kind','sign']).agg(
        n=('kind','size'),feasible=('feasible','sum'),got=('matched','sum'),reverse=('reverse','sum')).to_string())


if __name__=='__main__':main()
