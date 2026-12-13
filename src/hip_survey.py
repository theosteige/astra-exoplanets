"""Survey-context diagnostics, counting unique stars not aliases or folds."""
from pathlib import Path
import pandas as pd
import numpy as np
R=Path('results')
OUT=R/'hip8152'
HIP=164767175
def tabulate(tag,prefix):
    dem=pd.read_parquet(R/'metrics575.parquet')
    ref=dem[(dem.tic==HIP)&(dem.sign>0)&(dem['rank']==1)].iloc[0]
    z=pd.read_parquet(R/(tag+'.parquet'))
    assert z.tic.nunique()*130==len(z) and np.all(z.groupby(['tic','sign']).size()==65)
    z['significance_ratio']=z.z/z.opp
    z['q3']=(z.nsec2>=3)&(z.n3>=3)
    z['consistent']=(z.q3)&(z.chi<=3.)&(z.bp<=.5)&(z.smin>0)
    z['strong']=(z.z>=ref.z-1e-6)&(z.nosec>=ref.nosec-1e-6)
    labels={'all':z}
    if len(z)>len(dem):
        labels['first575']=z[z.tic.isin(dem.tic)]
        labels['added']=z[~z.tic.isin(dem.tic)]
    tables=[]
    for sm,zz in labels.items():
        for kind,d in [('dimming',1),('brightening',-1)]:
            sl=zz[zz.sign==d]
            ns=sl.tic.nunique()
            ntrials=sl.drop_duplicates('tic').ntrial.sum()
            for cond,y in [('no_filter',sl),('three',sl[sl.q3]),('consistent',sl[sl.consistent])]:
                for pr,z1 in [(0,y),(20,y[y.period>20])]:
                    for mx in [np.inf,10.,9.,8.,7.]:
                        sub=z1[z1.opp<mx]
                        sel=sub[sub.strong]
                        tables.append(dict(sample=sm,sign=kind,stars=ns,frequencies=ntrials,cut=cond,min_period=pr,opp_max=mx,eligible=sub.tic.nunique(),raw=sub[sub.z>=ref.z-1e-6].tic.nunique(),drop=sub[sub.nosec>=ref.nosec-1e-6].tic.nunique(),joint=sel.tic.nunique(),max_joint_score=sel.z.max(),max_score=sub.z.max()))
    df=pd.DataFrame(tables)
    df.to_csv(OUT/(prefix+'_census.csv'),index=False)
    hits=z[z.consistent&z.strong].sort_values('z',ascending=False)
    hits.to_csv(OUT/(prefix+'_comps.csv'),index=False)
    print(df[(df.min_period==0)&df.opp_max.isin([8.,np.inf])&(df['sample']=='all')].round(2).to_string(index=False))
    print(hits[hits.opp<8].drop_duplicates(['tic','sign'])[['tic','sign','period','z','nosec','opp','smin','chi','nevt']].head(15).round(4).to_string(index=False))
    return df
if __name__=='__main__':
    import sys
    tabulate('metrics575','sample575')
    if 'all' in sys.argv:tabulate('main_metrics','survey')

