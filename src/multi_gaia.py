"""Quality, independent epoch velocities, variability and line-of-sight stars."""
from multi_external import *
import gaia
from scipy.stats import chi2
from scipy.special import ndtr
def g(t):
    return pd.read_csv(OUTFIELD(t))
def extra():
    z=[]
    for t in NAMES:
        a=g(t);u=a[(a.mag<a.mag.iat[0]+8.)&(a.r<96.)].head(50)
        z.extend(u.id.to_list())
    ids=','.join(str(v)for v in set(z))
    col='vari_eclipsing_binary vari_planetary_transit vari_rotation_modulation vari_summary vari_classifier_result nss_multiplicity rvs_two_body_orbit rv_combined_orbital_solutions nss_two_body_orbit_supp all_source_flags ap_rvs ap_xp spurious_signal crowded_field_source_environment_match'
    def query(k):
        key=f'source_id in ({ids})'
        if k=='crowded_field_source_environment_match':key=f'cf_source_id in ({ids}) OR sea_source_id in ({ids})'
        q=gaia.query('SELECT TOP 2000 * FROM gaiadr4.'+k+' WHERE '+key,'multi_'+k)
        print(k,len(q),sum(q.source_id.isin([g(t).id.iat[0]for t in NAMES])) if 'source_id'in q else '-',flush=True)
    print(parallel(query,col.split(),2))
def gaia2():
    gid=str(g(B).id.iat[1]);sp.LOC=X/str(B)/'sky';v=sp.get('stars/gaia/dr4/'+gid,'neighmatch')
    print(gid,str(v)[:280])
    if len(v['matches']):
        for row in v['matches'][:1]:
            base0='stars/'+str(row['star_id'])+'/gaia'
            meta=sp.get(base0,'neighbor_gaia')
            assert str(meta['source_id'])==gid
            d=sp.get(base0+'/photometry','neighbor_epoch')
            assert str(d['source_id'])==gid
def sk(t,tag):
    f=next((X/str(t)/'sky').glob('*_'+tag+'.json'))
    return json.loads(f.read_text())
def rv(t):
    a=sk(t,'gaia')
    assert str(a['source_id'])==str(g(t).id.iat[0])
    v=pd.DataFrame(a['rv_epochs']['columns'])
    v=v[v.valid&np.isfinite(v.bjd_tdb+v.rv+v.rv_error)&(v.rv_error>0.)].sort_values('bjd_tdb')
    v.to_csv(EXT/f'rv_gaia_{t}.csv',index=False)
    print(t,len(v),round(v.rv.mean(),3),round(v.rv.std(),3),round(v.rv_error.median(),3),flush=True)
    return v
def velocities():
    out=[]
    for t in [B,A,J,G]:
        v=rv(t);y=v.rv.values;x=v.bjd_tdb.values-2457000.;err=v.rv_error.values
        if len(x)<5:continue
        a=check().query('tic==@t')
        for r in a.itertuples():
            for mult in [1.,2.]:
                for fl in [0.,.35,1.0]:
                    p=r.period*mult
                    w=(err**2+fl**2)**-1
                    phase=2.*np.pi*(x-r.epoch)/p
                    z=-np.sin(phase)
                    X0=np.ones((len(y),1))
                    X1=np.c_[X0,z];X2=np.c_[X1,np.cos(phase)]
                    def solve(X):
                        c=np.linalg.inv((X.T*w)@X);b=c@(X.T@(w*y))
                        return b,np.sqrt(np.diag(c)),w@((y-X@b)**2)
                    b0,d0,c0=solve(X0);b1,d1,c1=solve(X1);b2,d2,c2=solve(X2)
                    out.append(dict(tic=t,alias=r.mult,mult=mult,P=p,floor=fl,n=len(x),mean=b0[0],rms=np.std(y),med=np.median(err),
                      null_chi=c0,null_p=chi2.sf(c0,len(x)-1),K=b1[1],sK=d1[1],Z=b1[1]/d1[1],freeK=b2[1],sfK=d2[1],cos=b2[2],
                      scos=d2[2],score=.5*(c0-c2),phase_coverage=np.ptp(z),p2=chi2.sf(c0-c2,2)))
    z=pd.DataFrame(out);z.to_csv(EXT/'rv_gaia.csv',index=False)
    print(z.query('floor==.35 and mult==1.')[['tic','P','n','mean','rms','med','null_chi','K','sK','cos','scos','score','phase_coverage']].round(3).to_string(index=False))
if __name__=='__main__':
    for a in sys.argv[1:]:safe(globals()[a])

