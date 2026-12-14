"""SEAPipe comparisons in the same Gaia tile. These share the same CCD data.

This comparison checks the AL sign, PA convention, throughput and fitting
biases qualitatively. It can never independently establish sensitivity. The
selection differs from the science target and is conditioned on Gaia DR4
detections. Keep failure rows including those with no eligible AF windows.
"""
from epic211_windows import *
from epic211_binary import *
from astrometric_field import tap
from pathlib import Path
def catalog():
    d=frame()
    fg,fi=load()
    if not (ACQ/'seapipe.csv').exists():
        cols=','.join('source_id parent_source_id parent_env_flag ra dec ref_epoch matched matched_to_parent distance_to_parent_source parallax parallax_error pmra pmdec phot_g_mean_mag astrometric_duplicate_source_id'.split())
        tap('seapipe',f'SELECT TOP 20000 {cols} FROM gaiadr4.gaia_source_environment WHERE parent_source_id BETWEEN {d.index.min()} AND {d.index.max()}',ACQ)
    tbl=pd.read_csv(ACQ/'seapipe.csv')
    assert 0<len(tbl)<20000
    assert sha(ACQ/'seapipe.csv')==json.loads((ACQ/'seapipe.csv.meta').read_bytes())['sha256']
    cols='source_id ra dec pmra pmdec parallax phot_g_mean_mag ruwe ipd_frac_multi_peak ipd_gof_harmonic_amplitude nu_eff_used_in_astrometry pseudocolour bp_rp'.split()
    g=pq.ParquetFile(fg).read(columns=cols,use_threads=False).to_pandas().set_index('source_id')
    ids=np.unique(pq.ParquetFile(fi).read(columns=['source_id'],use_threads=False).column(0).to_numpy())
    pair=set(tbl.parent_source_id)&set(ids)
    assert not (pair&set(d.index))
    g=g[g.index.isin(pair)&g.phot_g_mean_mag.between(13.15,15.99)].copy()
    g['missing_nu']=g.nu_eff_used_in_astrometry.isna()
    g['nu_eff_used_in_astrometry']=g.nu_eff_used_in_astrometry.fillna(g.pseudocolour).fillna(1.5).clip(1.24,1.6)
    p=tbl[tbl.matched_to_parent==1].set_index('parent_source_id')
    s=tbl[tbl.matched_to_parent==0].set_index('parent_source_id')
    for k in g.index:
        a=p[p.index==k];b=s[s.index==k]
        g.loc[k,'nref']=len(a)
        g.loc[k,'nsec']=len(b)
        if len(b)!=1:continue
        prim=a.iloc[0] if len(a) else g.loc[k]
        sec=b.iloc[0]
        E=(sec.ra-prim.ra)*3.6e6*np.cos(np.deg2rad(prim.dec))
        N=(sec.dec-prim.dec)*3.6e6
        g.loc[k,'Rho']=np.hypot(E,N)
        g.loc[k,'PA']=np.rad2deg(np.arctan2(E,N))%360.
        g.loc[k,'contrast']=sec.phot_g_mean_mag-prim.phot_g_mean_mag
        g.loc[k,'ratio_ref']=10**(-.4*(sec.phot_g_mean_mag-prim.phot_g_mean_mag))
    p=ACQ/'sea.npy'
    if not p.exists():np.save(p,np.concatenate(list(chunks(fi,g.index.to_numpy()))))
    return g,np.load(p)
def run():
    g,d=catalog()
    arr=np.load(modelpath('full',True))
    rho,pa=pa_grid(5)
    rows=[]
    for sid in g.index:
        u=d[d['sid']==sid]
        if not len(u)or sum(u['full']&(dates(u)>START))<4:
            rows.append(dict(sid=sid,n=0,status='insufficient'))
            continue
        a,_,_=inspect(u,g,arr,'full',rho,pa)
        a['status']='measured'
        rows.append(a)
    o=g.join(pd.DataFrame(rows).set_index('sid'))
    o['pa_diff']=(o.pa-o.PA+180)%360-180
    o['offset']=np.sqrt((o.r-o.Rho)**2+2*o.r*o.Rho*(1.-np.cos(np.deg2rad(o.pa_diff))))
    o['flux_scale']=o.ratio/o.ratio_ref
    o.to_csv(OUT/'seapipe_diagnostic.csv')
    print('Check',len(o),len(o[o.n>0]),sum(o.Rho<600))
    print(o[o.Rho<600].sort_values('Rho')[['n','Rho','PA','contrast','r','pa','maxz','pa_diff','offset','flux_scale']].round(2).to_string())
if __name__=='__main__':run()
