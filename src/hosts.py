"""Census of transiting hosts with public SPOC 2-min observations."""
from sector import *
R=Path('results')
def known():
    ps=pd.read_csv('ref/nasa_ps.dat',usecols='pl_name hostname tic_id hd_name gaia_dr3_id tran_flag pl_orbper pl_tranmid pl_trandur pl_rade st_rad st_mass st_teff st_logg sy_tmag sy_pnum ra dec pl_trandep'.split(),low_memory=False)
    ps['tic']=pd.to_numeric(ps.tic_id.str.extract(r'(\d+)',expand=False),errors='coerce')
    ps=ps.dropna(subset=['tic']).copy()
    ps['tic']=ps.tic.astype('int64')
    ps['depth']=ps.pl_trandep*1e4
    ps.loc[ps.tran_flag!=1,'pl_tranmid']=np.nan
    ps['status']=np.where(ps.tran_flag==1,'Planet','Other')
    z=pd.read_csv('ref/nasa_toi.dat')
    z=z.rename(columns=dict(tid='tic',tfopwg_disp='status',toidisplay='pl_name',pl_trandurh='pl_trandur',pl_trandep='depth',st_tmag='sy_tmag'))
    z['hostname']='TOI-'+z.toipfx.astype(str)
    y=pd.read_csv('ref/exo_ctoi.dat',low_memory=False)
    y=y.rename(columns={'TIC ID':'tic','Period (days)':'pl_orbper','Transit Epoch (BJD)':'pl_tranmid','Duration (hrs)':'pl_trandur','Depth ppm':'depth','Planet Radius (R_Earth)':'pl_rade','Stellar Radius (R_Sun)':'st_rad','Stellar Eff Temp (K)':'st_teff','TESS Mag':'sy_tmag'})
    y['status']='CTOI';y['pl_name']='CTOI-'+y.CTOI.astype(str)
    cols='tic pl_name status pl_orbper pl_tranmid pl_trandur depth pl_rade'.split()
    cat=pd.concat([v[cols] for v in (ps,z,y)],ignore_index=True)
    cat['t0']=cat.pl_tranmid.where(cat.pl_tranmid<2.e6,cat.pl_tranmid-2457000.)
    cat.to_csv(R/'known.csv',index=False)
    ps.to_csv(R/'ps_compact.csv',index=False)
    candidate=z[z.status.isin(['CP','KP','PC'])].copy()
    candidate['tran_flag']=1
    def summarize(v,p):
        ret=v.groupby('tic').agg(nknown=('tic','size'),ntr=('tran_flag','sum'),rmin=('pl_rade','min'),rmax=('pl_rade','max'))
        return ret.add_prefix(p)
    count=summarize(ps,'ps').join(summarize(candidate,'toi'),how='outer').fillna(0)
    keep=ps.columns.intersection(candidate.columns)
    t=pd.concat([ps,candidate[keep]],ignore_index=True)
    t=t.groupby('tic',sort=False).first()
    high=t[['hostname','sy_tmag','st_rad','st_mass','st_teff','st_logg','ra','dec']].join(count).reset_index()
    high=high.rename(columns={'st_rad':'rad','st_mass':'mass','st_teff':'teff','st_logg':'logg','sy_tmag':'tmag'})
    high['ntr']=high[['psntr','tointr']].max(axis=1).astype(int)
    high['rmin']=high[['psrmin','toirmin']].replace(0,np.nan).min(axis=1)
    high['rmax']=high[['psrmax','toirmax']].replace(0,np.nan).max(axis=1)
    high['pc']=high.tic.isin(z[z.status=='PC'].tic)
    return high
def run():
    t=known();m=obs()
    assert not m.duplicated(['tic','sector']).any()
    print('2 min',len(m),m.tic.nunique(),'stars',m.sector.nunique(),'sectors')
    s=m.groupby('tic',sort=False).sector.agg(['size','min','max']).reset_index().rename(columns={'size':'n','min':'secmin','max':'secmax'})
    s.to_parquet(D/'summary.parquet',index=False)
    v=t.merge(s,on='tic',how='inner')
    # More sectors and smaller stars preferred. Avoid bias toward the few most studied stars.
    good=(v.n>=3)&v.tmag.between(5,15.4)&v.rad.between(.08,1.65)&(v.ntr>=1)&(v.rmin<7)
    print('good',good.sum(),'sectors',v[good].n.sum())
    print(v[good].groupby(['pc',v.psntr>0,v.ntr>=2]).n.agg(['size','sum']))
    v['years']=v.secmax-v.secmin
    v['priority']=np.log1p(v.n.clip(upper=14))-.19*(v.tmag-10)-1.15*np.log(v.rad.clip(lower=.20))+.38*(v.ntr>=2)+.2*(v.psntr>=1)+.65*(v.secmax>=100)+.15*(v.secmax>=94)-.55*(v.n>22)-.55*(v.ntr>=4)
    # Sort preferentially by power to see a rocky companion and by recent coverage.
    v=v.sort_values('priority',ascending=False)
    v.to_csv(R/'host_inventory.csv',index=False)
    q=v.loc[good.reindex(v.index)].copy()
    q.to_csv(R/'transit_hosts.csv',index=False)
    print(q[['tic','hostname','n','tmag','rad','rmin','secmax','ntr']].head(12).round(3).to_string(index=False))
if __name__=='__main__':run()
