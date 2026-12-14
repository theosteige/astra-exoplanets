"""A direct Gaia catalog test. All primaries outside the reserved star split.

Proximity of the comparison star is taken from published coordinates. This
test uses different CCDs but shares Gaia selection and the scan geometry.
"""
from epic211_sky_detect import *
from scipy.spatial import cKDTree
def catalog():
    fg,fi=load()
    columns='source_id ra dec phot_g_mean_mag pmra pmdec parallax bp_rp ruwe ipd_frac_odd_win nu_eff_used_in_astrometry pseudocolour'.split()
    a=pq.ParquetFile(fg).read(columns=columns,use_threads=False).to_pandas().set_index('source_id')
    sids=np.unique(pq.ParquetFile(fi).read(columns=['source_id'],use_threads=False).column(0).to_numpy())
    p=np.deg2rad(a[['ra','dec']].to_numpy())
    h=np.column_stack([np.cos(p[:,0])*np.cos(p[:,1]),np.sin(p[:,0])*np.cos(p[:,1]),np.sin(p[:,1])])
    b=a.index.isin(sids)&a.phot_g_mean_mag.between(13.1,15.99)&a.pmra.notna()&a.parallax.notna()
    b&=~a.index.isin(frame().index)
    dist,ind=cKDTree(h).query(h[b],3)
    g=a[b].copy()
    g['Rho']=np.rad2deg(dist[:,1])*3.6e6
    g['sec']=a.index.to_numpy()[ind[:,1]]
    g['third']=np.rad2deg(dist[:,2])*3.6e6
    sec=a.loc[g.sec]
    g['contrast']=sec.phot_g_mean_mag.to_numpy()-g.phot_g_mean_mag
    g['ratio_ref']=10.**(-.4*g.contrast)
    g['PA']=np.rad2deg(np.arctan2((sec.ra.to_numpy()-g.ra)*np.cos(np.deg2rad(g.dec)),sec.dec.to_numpy()-g.dec))%360.
    g['nu_eff_used_in_astrometry']=g.nu_eff_used_in_astrometry.fillna(g.pseudocolour).fillna(1.5).clip(1.24,1.6)
    g['shared']=g.index.isin(stars('sea').index)
    g['mu']=np.hypot(g.pmra-sec.pmra.to_numpy(),g.pmdec-sec.pmdec.to_numpy())
    print('parents',len(g),flush=True)
    print(pd.crosstab(pd.cut(g.Rho,[0,350,500,750,1000,1250,1500,1900,2200]),pd.cut(g.contrast,[-6,.5,1,2,3,4,5,6,7,9])),flush=True)
    g=g[g.Rho.between(350,1900)&g.contrast.between(.1,10.)].copy()
    g.index.name='source_id'
    g.to_csv(BASE/'pairs.csv')
    dest=STORAGE/'pairs.npy'
    if not dest.exists():
        z=np.concatenate(list(extract(g.index.to_numpy(),fi)))
        z=z[np.lexsort((z['tid'],z['sid']))]
        np.save(dest,z,allow_pickle=False)
    return g,np.load(dest,allow_pickle=False)
def run():
    g,raw=catalog()
    d,x,y=clean(raw,g)
    results=[]
    for sid,h in g.iterrows():
        j=d['sid']==sid
        n=int(j.sum())
        t=dict(sid=sid,n=n,shared=h.shared,r=h.Rho,pa=h.PA,dm=h.contrast,reference=h.ratio_ref,mu=h.mu)
        if n<12:
            results.append(dict(**t,status='low'))
            continue
        tab=map_one(d[j],g,x[j],y[j])
        delta=np.sqrt((tab.r-h.Rho)**2+2.*tab.r*h.Rho*(1.-np.cos(np.deg2rad(tab.pa-h.PA))))
        ref=tab.loc[delta.idxmin()]
        for s in (1,-1):
            k=tab.loc[(s*tab.loc[delta<175.,'score']).idxmax()]
            results.append(dict(**t,status='ok',sign=s,zref=s*ref.score,e=s*ref.early,l=s*ref.late,z=s*k.score,
                raw_ratio=ref.ratio,scale=ref.ratio/h.ratio_ref,err=k.r-h.Rho,
                recovered=bool((judge(tab,s)&(delta<175.)).any()),recovered15=bool((judge(tab,s,15.)&(delta<175.)).any())))
    o=pd.DataFrame(results);o.to_csv(BASE/'pairs_result.csv',index=False)
    print('low',sum(o.status.eq('low')))
    for s in (1,-1):
        q=o[o.sign.eq(s)]
        print(s,q.groupby(pd.cut(q.dm,[0.,2.,3.,4.,5.,6.,7.,8.,10.]),observed=True).agg({'sid':'size','shared':'sum',
            'recovered':'sum','recovered15':'sum','scale':'median','zref':'median'}),flush=True)
        if s==1:
            print(q[(q.dm>=5.)|(q.recovered==False)][['sid','n','r','dm','mu','zref','e','l','scale','recovered']].round(3).head(20).to_string(index=False))
if __name__=='__main__':run()
