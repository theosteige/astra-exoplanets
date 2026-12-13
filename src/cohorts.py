"""Disjoint additional TESS cohorts. Freeze identifiers before blind processing."""
from rv_targets import *
def sizes():
    t=pd.read_parquet('data/index/local.parquet')
    z=t[(t.n>=2)&(t.ntce==0)&(t.late96>0)&~(t.known|t.external|t.eumemic|t.tschudi)&(t.ruwe<1.25)&(t.ipd_frac_multi_peak<=2)&(t.mk.between(3.25,9.5))&(t.color>.78)&(t.sep<1.3)&(t.wd_prob<.08)&(t.k_msig_2mass<.08)&(t.gcns_prob>.8)&(t.tmag<14.8)].copy()
    swept=pd.read_parquet(R/'metrics2091.parquet',columns=['tic']).tic.unique()
    rv=pd.read_csv(R/'rv_targets.csv').tic
    z=z[~z.tic.isin(swept)&~z.tic.isin(rv)].copy()
    z=z.sort_values('sep').drop_duplicates('source_id')
    # Search-grid estimates only for brighter K dwarfs. Exclude implausible colors.
    z=z[abs(z.phot_g_mean_mag-z.tmag-.45*z.color)<.70].copy()
    for col in ['rad','mass']:
        z.loc[z.mk<4.5,col]=np.interp(z.loc[z.mk<4.5,'mk'],[3.25,4.,4.5],[1.02,.815,.676]if col=='mass'else[1.02,.787,.71])
    z['score']=.65*np.log(z.n)-1.20*np.log(z.rad)-.17*(z.tmag-10.)+.52*(z.late104>0)+.4*(z.late96>=2)
    z=z.sort_values('score',ascending=False)
    z.to_csv(R/'new_near.csv',index=False)
    h=pd.read_csv(R/'transit_hosts.csv')
    h=h[~h.tic.isin(swept)&~h.tic.isin(rv)&~h.tic.isin(z.tic)]
    h.to_csv(R/'more_hosts.csv',index=False)
    for group,name in [(z,'new_near'),(h,'more_hosts')]:
        print(name,len(group),'sectors',sum(group.n),'n=2',sum(group.n==2),'recent',sum(group.secmax>104),'missing',group[['tic','rad','mass']].isna().sum().sum())
    assert not set(h.tic)&set(z.tic)
    q=pd.concat([pd.read_csv(R/'transit_hosts.csv').iloc[:730].assign(batch='hosts'),pd.read_csv(R/'recent.csv').assign(batch='recent'),pd.read_csv(R/'rv_targets.csv').assign(batch='rv_targets'),z.assign(batch='new_near'),h.assign(batch='more_hosts')],ignore_index=True)
    assert not q.tic.duplicated().any()
    q[['tic','batch','n','tmag','rad','mass','secmin','secmax']].to_csv(R/'search_cohorts.csv',index=False)
if __name__=='__main__':sizes()
