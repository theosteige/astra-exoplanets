"""Two new disjoint samples. Select without consulting the actual light curves.
Few-sector nearby sources test whether unrelated TCEs or earlier releases
obscure other planets. Include short baselines as repeat coverage controls.
"""
from pathlib import Path
import pandas as pd,numpy as np
R=Path('results')
def select():
    merged=R/'search_cohorts.csv'
    saved=R/'search_cohorts_5336.csv'
    if not saved.exists():
        assert len(pd.read_csv(merged))==5336
        saved.write_bytes(merged.read_bytes())
    old=pd.read_csv(saved)
    x=pd.read_parquet('data/index/local.parquet')
    h=pd.read_csv(R/'host_inventory.csv')
    y=h[~h.tic.isin(old.tic)&(h.ntr>=1)&(h.tmag<14.6)&(h.n>=2)&(h.n<14)&(h.rad.between(.08,1.9))&(h.rmin<=8.5)&((h.psntr>0)|h.pc)].copy()
    y=y.sort_values('priority',ascending=False).drop_duplicates('tic')
    u=x[~x.tic.isin(old.tic)&~x.tic.isin(y.tic)&(x.n.between(3,9))&~(x.known|x.external|x.eumemic|x.tschudi)&(x.ruwe<1.28)&(x.ipd_frac_multi_peak<=2)&(x.mk.between(3.25,9.5))&(x.color>.78)&(x.sep<1.3)&(x.wd_prob<.08)&(x.k_msig_2mass<.08)&(x.gcns_prob>.8)&(x.tmag<14.6)].copy()
    u=u[~u.source_id.isin(x[x.tic.isin(old.tic)].source_id)]
    u=u[abs(u.phot_g_mean_mag-u.tmag-.45*u.color)<.7].sort_values('sep').drop_duplicates('source_id').copy()
    for col in ['rad','mass']:
        u.loc[u.mk<4.5,col]=np.interp(u.loc[u.mk<4.5,'mk'],[3.25,4.,4.5],[1.02,.815,.676]if col=='mass'else[1.02,.787,.71])
    u['tscore']=-1.85*np.log(u.rad)-.255*(u.tmag-10.)+.62*np.log(u.n)+.56*(u.secmax>=80)+.52*(u.secmax>=96)-.10*u.ntce
    u=u[u.rad.between(.08,1.3)].sort_values('tscore',ascending=False)
    v=u[(u.ntce.between(1,6))&(u.secmax>=75)].head(535)
    w=u[u.ntce==0].head(1590)
    rows=[]
    for code,group in [('short_hosts',y),('prior_tce',v),('other_near',w)]:
        print(code,len(group),group.n.sum(),group.secmax.median(),group.rad.median(),group.tmag.median())
        group.to_csv(R/(code+'.csv'),index=False)
        rows.append(group.assign(batch=code))
    ext=pd.concat(rows,ignore_index=True)
    ext.to_csv(R/'extra_group.csv',index=False)
    z=pd.concat([old,ext[old.columns]],ignore_index=True);assert z.tic.is_unique
    z.to_csv(merged,index=False)
    print('total',len(z))
if __name__=='__main__':select()

