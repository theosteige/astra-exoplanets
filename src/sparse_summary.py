"""Summarize the local-slope search, retaining inverted controls.
Match periods and ephemerides against catalogs and public threshold crossings.
This is an exploratory prioritization for human vetting, not a classification.
"""
from pathlib import Path
import pandas as pd,numpy as np
R=Path('results')
S=R/'sparse'
def join():
    stars=pd.read_csv(R/'transit_hosts.csv')
    parts=[pd.read_csv(x) for x in sorted(S.glob('*.csv'))]
    a=pd.concat(parts,ignore_index=True)
    print(len(parts),'stars checked,',len(a),'pairs after truncating lists')
    a=a.loc[a.sign.abs()==1].copy()
    a=a.merge(stars['tic hostname tmag rad psnknown psntr secmax'.split()],on='tic',validate='m:1')
    a=a.sort_values('rank',ascending=False)
    best=a.drop_duplicates(['tic','sign','mintr'])[['tic','sign','mintr','rank','period','peak']].copy()
    best['sign']*=-1
    b=a.merge(best,on=['tic','sign','mintr'],suffixes=('','_opp'),how='left',validate='m:1')
    b['diff']=b['rank']-b.rank_opp.fillna(0.)
    b['isfirst']=~b.duplicated(['tic','sign','mintr'])
    # Allow for adjacency of peaks from different durations and pairs.
    independent=b.groupby(['tic','sign','mintr','duration'],sort=False).cumcount()==0
    b['best_duration']=independent
    b['clean']=(b.chi<3.0)&(b.clear>=2)&(b.weak>np.where(b.n<=5,0,-1.5))&(b.nsec3>=np.minimum(3,b.mintr))
    return b
def match(a,discovery=True):
    known=pd.read_csv(R/'known.csv')
    known['source']=known.pl_name+' '+known.status
    e=pd.read_csv(R/'external.csv')
    ev=pd.read_parquet('data/index/events.parquet',columns=['tic','period','tcet_period','time0bt','tcet_time0bt','table'])
    ev['pl_orbper']=ev.period.fillna(ev.tcet_period)
    ev['source']='TCE '+ev['table'].astype(str)
    ev['t0']=ev.time0bt.fillna(ev.tcet_time0bt)
    ev=pd.concat([ev,ev.assign(pl_orbper=ev.tcet_period,t0=ev.tcet_time0bt)],ignore_index=True)
    cat=pd.concat([v[['tic','pl_orbper','source','t0']] for v in [known,e,ev]],ignore_index=True)
    cat=cat.loc[(cat.pl_orbper>0)&cat.tic.isin(a.tic.unique())].drop_duplicates()
    m=a[['tic','epoch','period','duration','tend']].reset_index(names='idx').merge(cat,on='tic')
    ratio=m.period/m.pl_orbper
    m['scale']=np.maximum(ratio,1./ratio)
    m['diffp']=np.abs(1.-m.scale/np.rint(m.scale))
    m['delta']=abs((m.epoch-m.t0)-np.rint((m.epoch-m.t0)/m.pl_orbper)*m.pl_orbper)*24.
    m['delta2']=abs((m.tend-m.t0)-np.rint((m.tend-m.t0)/m.pl_orbper)*m.pl_orbper)*24.
    m['hits']=(m.delta<m.duration).astype(int)+(m.delta2<m.duration).astype(int)
    m['tce']=m.source.str.startswith('TCE')
    m['near']=(m.diffp<0.0007)&((m.hits>0)|(m.scale<2.02))
    for key,keep in [('similar',m.near),('both',(m.hits==2)&(m.pl_orbper>=1.0)),('one',(m.hits>0)&(m.pl_orbper>=2.0))]:
        w=m.loc[keep].sort_values(['tce','scale','diffp','delta']).drop_duplicates('idx').set_index('idx')
        a[key]=a.index.map(w.source)
        a[key+'_p']=a.index.map(w.pl_orbper)
    return a
def view(a,limit=18):
    print(a[['tic','hostname','sign','mintr','period','duration','z','drop','chi','rank','n','n3','nsec3','clear','weak','ppm','dr','rank_opp','similar','both']].head(limit).round(3).to_string(index=False))
def main():
    a=match(join())
    a.to_parquet(R/'sparse_all.parquet',index=False)
    b=a.loc[a.isfirst]
    b.to_csv(R/'sparse_first.csv',index=False,float_format='%.10g')
    alt=a[a['clean']].drop_duplicates(['tic','sign','mintr'])
    alt.to_csv(R/'sparse_clean.csv',index=False,float_format='%.10g')
    for q in [b,alt]:
        for n in [3,2]:
            sub=q[q.mintr==n]
            for sign in [1,-1]:
                j=sub[sub.sign==sign]
                print(n,sign,len(j),'at least 7,8,9,10',[(j['rank']>=cut).sum().item() for cut in [7,8,9,10]])
    print('strongest clean drops, across 3 sectors')
    view(alt[(alt.sign==1)&(alt.mintr==3)])
if __name__=='__main__':main()
