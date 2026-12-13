"""Inventory without time-series access. HZ radius / temperature cuts are nominal."""
from common import *
import tess_stars2px
def catalogue():
    priors=[]
    co=[]
    def compact(t,name):
        t=t.copy();t['source']=name
        if 'mass' not in t:t['mass']=np.nan
        if 'rp' not in t:t['rp']=np.nan
        if 'tmag' not in t:t['tmag']=np.nan
        if 'name' not in t:t['name']=name
        if 'ra' not in t:t['ra']=np.nan;t['dec']=np.nan
        for col in ('p','e','width','rad','mass','teff','tmag','ra','dec','rp','tic'):
            t[col]=pd.to_numeric(t[col],errors='coerce')
        t=t[t.tic.notna()].copy();t['tic']=t.tic.astype('i8')
        t.loc[t.e>2.4e6,'e']-=2457000.
        priors.append(t['tic source p e width name'.split()])
        q=t[(t.p>.12)&(t.p<180.)&t.e.notna()&(t.rp.isna()|(t.rp<9))].copy()
        co.append(q['tic name source tmag rad mass teff ra dec rp'.split()])
    p=pd.read_csv(R/'ps_compact.csv')
    compact(p[p.tran_flag==1].rename(columns={'pl_name':'name','pl_orbper':'p','pl_tranmid':'e','pl_trandur':'width','st_rad':'rad','st_teff':'teff','st_mass':'mass','sy_tmag':'tmag','pl_rade':'rp'}),'planet')
    p=pd.read_csv(C/'nasa_toi.dat')
    mass=pd.read_csv(C/'exo_toi.dat',low_memory=False).set_index('TOI')['Stellar Mass (M_Sun)']
    p['mass']=p.toi.map(mass)
    for label,types in [('toi',['CP','KP','PC']),('apc',['APC'])]:
        compact(p[p.tfopwg_disp.isin(types)].rename(columns={'tid':'tic','toidisplay':'name','pl_orbper':'p','pl_tranmid':'e','pl_trandurh':'width','st_rad':'rad','st_teff':'teff','st_tmag':'tmag','pl_rade':'rp'}),label)
    p=pd.read_csv(C/'exo_ctoi.dat',low_memory=False)
    compact(p[~p['User Disposition'].isin(['FP','FA'])].rename(columns={'TIC ID':'tic','CTOI':'name','TESS Mag':'tmag','Stellar Radius (R_Sun)':'rad','Stellar Eff Temp (K)':'teff','Planet Radius (R_Earth)':'rp','RA':'ra','Dec':'dec','Transit Epoch (BJD)':'e','Period (days)':'p','Duration (hrs)':'width'}),'ctoi')
    p=pd.read_csv(C/'eumemic_candidates_allsky.csv',low_memory=False)
    compact(p[~p.tier.str.contains('likely',na=False)].rename(columns={'TIC':'tic','Tmag':'tmag','Rstar':'rad','Rp_Re':'rp','Teff':'teff','T0_BJD':'e','P_d':'p','T14_h':'width'}),'eumemic')
    for path,label in [('raven_vet_table.csv.dat','raven_vet'),('raven_nsfp09_table.csv.dat','raven')]:
        p=pd.read_csv(C/path,low_memory=False)
        p['rp']=109.08*p.gaia_rstar*np.sqrt(p.bls_depth.clip(lower=0)*1.e-6)
        p['tmag']=p.gaia_g_mag-.8
        if label=='raven':p=p[(p.bls_mes>=6)&(p.prob_NSFP_mean>.96)]
        compact(p.rename(columns={'ticid':'tic','gaia_rstar':'rad','gaia_teff':'teff','bls_t0':'e','bls_per':'p','bls_tdur':'width'}),label)
    h=pd.concat(co,ignore_index=True)
    x=pd.concat(priors,ignore_index=True)
    x.loc[~x.width.between(.25,16.),'width']=np.nan
    x.to_csv('catalog.csv',index=False)
    h=h.groupby('tic',sort=False).first().reset_index()
    return h
def run():
    t=catalogue()
    co=pd.read_parquet(D/'index/coordinates.parquet')
    co=co[(co.sector<=112)&co.tic.isin(t.tic)]
    d=co.sort_values('sector').groupby('tic').last()
    for f in ['ra','dec','tmag']:t[f]=t[f].fillna(t.tic.map(d[f]))
    t=t[(t.teff.between(2600,4900))&(t.rad.between(.085,.86))&(t.tmag.between(5.,15.65))&t.ra.notna()&t.dec.notna()].copy()
    t['mass_source']=np.where(t.mass.between(.07,1.1),'catalog','radius proxy')
    t['mass']=t.mass.where(t.mass.between(.07,1.1),t.rad.clip(.09,.9))
    bad=~(t.mass/t.rad).between(.63,1.45)
    t.loc[bad,'mass_source']='radius proxy';t.loc[bad,'mass']=t.loc[bad,'rad']
    t['p_in'],t['p_gh'],t['p_max'],t['p_out']=hz(t.rad,t.mass,t.teff)
    t=t[t.p_in<152.]
    t['tau']=tau(t.rad,t.mass)
    q=pd.read_csv(R/'search_cohorts.csv').set_index('tic')
    t['previous']=t.tic.map(q.batch).fillna('')
    t['searched']=t.tic.apply(lambda z:(D/'prep'/f'{z}.npz').exists())
    t['priority']=np.log10(1/t.rad**2)-.19*(t.tmag-10)-.12*np.log10(t.p_in)+.15*(t.source.isin(['planet','toi']))
    t.sort_values('priority',ascending=False,inplace=True)
    print(t.groupby(['source','searched']).size(),flush=True)
    keys=set(t.tic)
    all2={}
    for i in range(1,110):
        w=pd.read_parquet(D/'index'/f's{i:04d}.parquet',columns=['tic','file'])
        for tic,file in w[w.tic.isin(keys)].itertuples(index=False,name=None):all2.setdefault(tic,{})[i]=file
    v=tess_stars2px.tess_stars2px_function_entry(t.tic.to_numpy(),t.ra.to_numpy(),t.dec.to_numpy())
    ff=pd.DataFrame({'tic':v[0],'sector':v[3],'camera':v[4],'ccd':v[5],'x':v[6],'y':v[7]})
    ff=ff[ff.sector.between(1,110)].drop_duplicates(['tic','sector'])
    geo=ff.set_index(['tic','sector']).to_dict(orient='index')
    seen={i:set(k.sector) for i,k in ff.groupby('tic')}
    rows=[]
    prior=pd.read_csv(R/'submitted_targets.csv')
    trans=[]
    for p in t.itertuples():
        files=all2.get(p.tic,{})
        full=sorted(set(files)|seen.get(p.tic,set()))
        extra=[int(k)for k in full if k not in files]
        trans.append(dict(tic=p.tic,n=len(full),two=len(files),extra=len(extra),recent=sum(k>96 for k in full),fop_seen=p.tic in set(prior.tic)))
        for s in full:
            old=(D/'sparse'/str(p.tic)/f'qlp-s{s:04d}.fits').exists()
            rows.append(dict(tic=p.tic,sector=s,file=files.get(s,''),was_used=(p.searched and s in files) or old,**geo.get((p.tic,s),{})))
    t=t.merge(pd.DataFrame(trans),on='tic')
    t['priority']+=.42*np.log10(t.n.clip(1,15))+.045*t.recent.clip(0,4)
    t=t.sort_values('priority',ascending=False)
    t.to_csv('stars.csv',index=False);pd.DataFrame(rows).to_csv('sectors.csv',index=False)
    print(t.groupby(['source','searched'])[['n','two','extra','recent']].sum())
    print(t[(t.n>=3)&(t.extra>=1)].groupby(['source','searched']).size())
    print(t[(t.n>=3)&(t.extra>=1)].head(35)[['tic','source','name','rad','tmag','teff','n','two','searched','p_in']].round(3).to_string(index=False))
if __name__=='__main__':run()
