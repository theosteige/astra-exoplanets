"""Coordinates, RV coverage and colour / magnitude preselection for independent samples."""
from positions import *
from rvcatalog import RV
R=Path('results')
GC=Path('../data/derived/gcns.parquet')
def shift(ra,dec,pmra,pmdec,yr):
    # linear tangential motion. For clustering and target selection only.
    dec1=dec+pmdec*yr/3.6e6
    return (ra+pmra*yr/3.6e6/np.cos(np.radians(dec)))%360.,dec1
def gcns():
    d=pd.read_parquet(GC)
    d['mg']=d.phot_g_mean_mag+5*np.log10(d.parallax/100)
    d['mk']=d.k_m_2mass+5*np.log10(d.parallax/100)
    d['color']=d.phot_bp_mean_mag-d.phot_rp_mean_mag
    # Mann et al. 2015 M_Ks-R relation and Mann et al. 2019 Mk-M fit for ranking only.
    k=d.mk
    d['rad']=1.9515-.3520*k+.01680*k*k
    d['mass']=10**np.polynomial.polynomial.polyval(k-7.5,[-.642,-.208,-.000843,.00787,.000142,-.000213])
    return d
def nearest(ra,dec,r0,d0):
    tree=cKDTree(unit(ra,dec))
    dist,ii=tree.query(unit(r0,d0),k=1)
    return dist*206264.806,ii
def hcatalog():
    h=pd.read_parquet(RV/'harps.parquet')
    h=h.dropna(subset=['main_id_simbad','drs_bjd','drs_ccf_rvc','ra_simbad','dec_simbad'])
    v=h.groupby('main_id_simbad',sort=False).agg(ra=('ra_simbad','first'),dec=('dec_simbad','first'),pmra=('pmra_simbad','first'),pmdec=('pmdec_simbad','first'),plx=('plx_simbad','first'),nrv=('drs_bjd','size'),first=('drs_bjd','min'),last=('drs_bjd','max'),vmag=('Vmag_simbad','first'),sptype=('sp_type_simbad','first'),err=('drs_dvrms','median'),rv=('drs_ccf_rvc','median'),vstd=('drs_ccf_rvc','std')).reset_index().rename(columns={'main_id_simbad':'name'})
    v['survey']='harps'
    v['span']=v['last']-v['first']
    v['ra17'],v['de17']=shift(v.ra,v.dec,v.pmra.fillna(0),v.pmdec.fillna(0),17.5)
    c=pd.read_parquet(RV/'cls2.parquet').dropna(subset=['_RA','_DE'])
    c=c.rename(columns={'_RA':'ra','_DE':'dec','SimbadName':'name','NRV':'nrv','Vmag':'vmag','Mass':'mass_cls','Rad':'rad_cls'})
    c['survey']='cls'
    c['ra17']=c.ra;c['de17']=c.dec;c['plx']=c.plx*1000
    x=pd.concat([v,c],ignore_index=True)
    x.to_parquet(RV/'stars.parquet',index=False)
    return x
def cover(x,v,ra='ra',dec='dec'):
    out=[]
    for name in ['harps','cls']:
        s=v[v.survey==name].reset_index(drop=True)
        sep,i=nearest(s.ra17,s.de17,x[ra],x[dec])
        sep0,j=nearest(s.ra,s.dec,x[ra],x[dec])
        idx=np.where(sep0<sep,j,i)
        a=s.iloc[idx].reset_index(drop=True)
        a['sep']=np.minimum(sep,sep0)
        out.append(a[['name','nrv','sep','plx','mass_cls','rad_cls','vmag','vstd','CPS','span']].add_prefix(name+'_'))
    return pd.concat([x.reset_index(drop=True)]+out,axis=1)
def run():
    v=hcatalog()
    a=pd.read_parquet(D/'coordinates.parquet')
    a=a[a.sector<=109]
    b=pd.read_parquet(D/'summary.parquet')
    z=b.merge(a.sort_values('sector').drop_duplicates('tic',keep='last'),on='tic').dropna(subset=['ra','dec']).reset_index(drop=True)
    for yy in [76,90,96,99,104]:
        z['late'+str(yy)]=z.tic.map(a[a.sector>yy].groupby('tic').size()).fillna(0).astype('int16')
    z=z.merge(pd.read_parquet(D/'events.parquet').groupby('tic').size().rename('ntce'),on='tic',how='left')
    z.ntce=z.ntce.fillna(0).astype(int)
    for nm in ['known','external','transit_hosts']:
        z[nm]=z.tic.isin(pd.read_csv(R/(nm+'.csv')).tic)
    z['eumemic']=z.tic.isin(pd.concat([pd.read_csv(f).TIC for f in Path('ref').glob('eumemic*.csv')]))
    z['tschudi']=z.tic.isin(pd.read_csv('ref/inversion_readout_real_new_2026-11.csv').tic_id)
    z.to_parquet(D/'targets.parquet',index=False)
    m=gcns()
    ra,dec=shift(m.ra,m.dec,m.pmra.fillna(0),m.pmdec.fillna(0),6.7)
    sep,i=nearest(ra,dec,z.ra,z.dec)
    xy=m.iloc[i].reset_index(drop=True)
    refra,refdec=shift(xy.ra,xy.dec,xy.pmra.fillna(0),xy.pmdec.fillna(0),2.55+z.sector*.0753)
    sep2=np.hypot((refra-z.ra)*np.cos(np.radians(z.dec)),refdec-z.dec)*3600
    sep3=np.hypot((xy.ra-z.ra)*np.cos(np.radians(z.dec)),xy.dec-z.dec)*3600
    z['sep']=np.minimum(sep2,sep3)
    near=z.sep<2.5
    x=pd.concat([z[near],xy[near].rename(columns={'ra':'ra16','dec':'dec16'})],axis=1).reset_index(drop=True)
    x=cover(x,v,'ra16','dec16')
    x.to_parquet(D/'local.parquet',index=False)
    print('targets',len(z),'local',len(x),'unique',x.source_id.nunique())
    print(x.sep.quantile([.5,.75,.95,.99]))
    print('local TESS + RV',((x.harps_sep<3)|(x.cls_sep<8)).sum())
    # Small, likely main-sequence stars. K band preferred over extinction-sensitive colors.
    q=x[x.mk.between(4.5,9.75)&x.rad.between(.10,.745)&x.mass.between(.078,.825)&x.color.between(1.35,4.55)&(x.ruwe<1.35)&(x.wd_prob<.10)&(x.ipd_frac_multi_peak<4)&(x.k_msig_2mass<.09)&(x.sep<1.25)&(x.gcns_prob>.8)&(abs(x.phot_g_mean_mag-x.tmag-.45*x.color)<.68)&x.tmag.between(6,15.3)&(x.n>=3)].drop_duplicates('source_id').copy()
    q=q[~(q.known|q.external|q.eumemic|q.tschudi)].copy()
    # Prioritize recent coverage adding substantially to past sensitivity.
    q['frac']=q.late96/q.n
    q['score']=1.25*q.frac+.6*(q.late104>0)+.52*(q.late96>=2)+.35*(q.late90>=2)+.4*np.log(q.n.clip(upper=10))-.18*(q.tmag-10)-1.25*np.log(q.rad.clip(lower=.2))-.48*(q.ntce>0)+.42*((q.harps_sep<2)&(q.harps_nrv>=12))
    q=q.sort_values('score',ascending=False)
    print(len(q),'sectors',q.n.sum(),'recent',sum(q.late96>0),'after 104',sum(q.late104>0))
    print(q.groupby([q.ntce>0,q.late96>0]).n.agg(['size','sum']))
    q.to_csv(R/'nearby.csv',index=False)
    print(q[['tic','name_2mass','tmag','rad','mass','n','late96','score']].head(6).round(3).to_string(index=False))
if __name__=='__main__':run()
