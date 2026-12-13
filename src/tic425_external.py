"""Sectors completely outside the 4-sector fit, public time series and astrometry."""
from tic425_lock import *
from multi_gaia import rv
import gaia,multi_ground as mg
from scipy.stats import chi2
import json
X=Path('data/focused')/str(T)
def fields():
    a=pd.read_csv(HOME/'field.csv')
    u=a[(a.mag<a.mag[0]+8.6)&(a.r<100.)].sort_values('r')
    ids=','.join(u.source_id.astype(str))
    col='vari_eclipsing_binary vari_planetary_transit gaia_exoplanet_candidates vari_rotation_modulation vari_summary vari_classifier_result nss_multiplicity rvs_two_body_orbit rv_combined_orbital_solutions nss_two_body_orbit_supp all_source_flags ap_rvs ap_xp spurious_signal crowded_field_source_environment_match'
    def query(k):
        key=f'source_id in ({ids})'
        if k=='crowded_field_source_environment_match':key=f'cf_source_id in ({ids}) OR sea_source_id in ({ids})'
        q=gaia.query('SELECT TOP 2000 * FROM gaiadr4.'+k+' WHERE '+key,'tic425_'+k)
        print(k,len(q),sum(q.source_id==a.source_id[0]) if 'source_id'in q else '-',flush=True)
    print(len(u),parallel(query,col.split(),2),flush=True)
def angular():
    a=rv(T)
    z=a.bjd_tdb.to_numpy()-2457000.;y=a.rv.to_numpy();s=a.rv_error.to_numpy()
    rows=[]
    for m in [body(0),body(1),body(2)]:
        for f in [1.,2.]:
            for jitter in (0.,.25,.8):
                phase=(z-m.epoch)*2.*np.pi/(m.period*f)
                u=np.ones(len(z));v=-np.sin(phase);w=np.cos(phase)
                wt=1./(s*s+jitter*jitter)
                def fit(G):
                    G=np.column_stack(G)
                    C=np.linalg.inv((G.T*wt)@G)
                    beta=(C@G.T)@(y*wt)
                    c2=wt@((y-G@beta)**2)
                    return beta,np.diag(C)**.5,c2
                _,_,c0=fit([u]);b,d,c1=fit([u,v]);p,e,c2=fit([u,v,w])
                rows.append(dict(label=m.label,n=len(a),period=m.period*f,mult=f,jitter=jitter,K=b[1],sK=d[1],free=np.hypot(*p[1:]),level=b[0],null=c0,nullp=chi2.sf(c0,len(y)-1),gain=.5*(c0-c1),either=.5*(c0-c2),p=chi2.sf(c0-c2,2)))
    df=pd.DataFrame(rows);df.to_csv(HOME/'rv.csv',index=False)
    print(df.query('jitter==0').round(5).to_string(index=False),flush=True)
def ground():
    q=forecast()
    m=q.median().to_dict()
    rec=next(pd.DataFrame([dict(**m,mult=1.)]).itertuples())
    def column(t,mult,n):
        assert t==T and mult==1
        return q.sample(n,random_state=117623).reset_index(drop=True)
    mg.predict=column
    h=pd.read_csv(X/'cheops.csv.gz')
    # DACE obj_date_bjd_vect stores BJD - 2400000, not MJD.
    tt=h.obj_date_bjd_vect.to_numpy()-57000.
    bjd=h.obj_date_mjd_vect.to_numpy()-56999.5
    assert np.max(abs(tt-bjd))<.007
    ct=pd.DataFrame(dict(bjd=tt))
    for j in range(3):
        b=body(j)
        ct['dt'+str(j)]=delta(tt,b.period,b.epoch)*24.
    ct.to_csv(HOME/'cheops_times.csv',index=False)
    print('CHEOPS',len(ct),ct.min().round(3).to_dict(),ct.max().round(3).to_dict(),flush=True)
    tables=[];check=[]
    inner=body(2)
    for name,h in mg.sources(T):
        h=h[abs(delta(h.t,inner.period,inner.epoch))>inner.days*.97].copy()
        for seas in [True,False] if not name.startswith('gaia')else [True]:
            rows,z=mg.phases(T,rec,h,name,seas,512)
            if z:
                check+=rows;tables.append(z)
                print(name,seas, np.round([z.get(k,np.nan)for k in ['n','inside','dates','pcover','dep','uncertainty','scaled_z','expected','ln_marg_scaled']],3),flush=True)
    pd.DataFrame(tables).to_csv(HOME/'ground.csv',index=False)
    pd.DataFrame(check).to_csv(HOME/'ground_shifts.csv',index=False)
if __name__=='__main__':
    for opt in sys.argv[1:]:dict(ground=ground,rv=angular,fields=fields)[opt]()
