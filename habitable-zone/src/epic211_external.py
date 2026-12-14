"""Apply the frozen Gaia field detector to an independent ground-selected sample."""
from epic211_recovery import *
from epic211_windows import chunks
from scipy.interpolate import PchipInterpolator
EXT=OUT/'external'
MASTER=TOP/'cal211'
ROOT=Path('cal211')
def read():
    verify()
    assert sha(MASTER/'SHA256SUMS.txt')=='79e6d45083e8b7178a973e08b4f26e17ec94ce360ef283224379872e27b8e2c9'
    for l in (MASTER/'SHA256SUMS.txt').read_text().splitlines():
        h,p=l.split(maxsplit=1)
        f=MASTER/p
        if not f.exists():f=ROOT/p
        assert sha(f)==h,p
    q=pd.read_csv(MASTER/'positive_controls_master.csv').set_index('source_id')
    z=pd.read_csv(EXT/'static.csv').set_index('source_id')
    assert set(q.index)==set(z.index) and int(GID)not in set(z.index)
    m=params().query("case=='train'")
    assert not set(z.index)&set(m.index)
    # For catalog placeholders use the median mapping from training colors only.
    b=m[abs(m.nu_eff_used_in_astrometry-1.43)>1.e-5].copy()
    v=b.groupby(np.round(b.bp_rp*10)).agg(x=('bp_rp','median'),nu=('nu_eff_used_in_astrometry','median'),n=('bp_rp','size'))
    v=v[v.n>=5]
    est=np.interp(z.bp_rp,v.x,v.nu)
    bad=z.nu_eff_used_in_astrometry.isna()|(abs(z.nu_eff_used_in_astrometry-1.43)<1.e-5)
    z['inferred']=bad
    z.loc[bad,'nu_eff_used_in_astrometry']=est[bad]
    return q,z
def analyze():
    q,gs=read()
    take=q[q.control_status.eq('PASS_GCLASS2')]
    assert len(take)==26
    rho,pa=pa_grid()
    rows=[]
    for sid,h in take.iterrows():
        path=MASTER/h.parquet_file
        if not path.exists():path=ROOT/h.parquet_file
        u=np.concatenate(list(chunks(path,np.array([sid]))))
        for kind in ['full','wide','simple']:
            arr=np.load(modelpath(kind,True))
            dat=setup(u,gs,arr,kind)
            s=primary(dat)
            d=s['d']
            a=scoremap(s,rho,pa,split(d))
            A,B=a.sum(axis=0)
            z=norm(A,B);f,l=norm(*a[0]),norm(*a[1])
            assert np.isfinite(z).all()
            r=h.sep_ref_arcsec*1000.
            gap=abs((pa-h.pa_ref_deg+90.)%180.-90.)
            sub=(abs(rho-r)<=np.maximum(.3*r,30.))&(gap<=30.)
            for sign in (1,-1):
                good=(sign*f>=5.)&(sign*l>=5.)
                def top(mask):
                    if not any(mask):return 0.,np.nan,np.nan,np.nan
                    j=np.argmax(np.where(mask,sign*z,-np.inf))
                    return sign*z[j],rho[j],pa[j],A[j]/B[j]
                score,rp,pp,ratio=top(good)
                aligned,rtrue,ptrue,_=top(good&sub)
                rows.append(dict(id=h.control_id,source_id=sid,kind=kind,sign=sign,mag=h.phot_g_mean_mag,
                    color=h.bp_rp,nu=gs.loc[sid,'nu_eff_used_in_astrometry'],inferred=gs.loc[sid,'inferred'],
                    separation=r,pa_ref=h.pa_ref_deg,delta=h.delta_g_est,orbital_period=h.P_est_yr,
                    n=len(d),transits=len(np.unique(d['tid'])),n0=len(u),gap=h.max_gap_mod180_deg,
                    score=score,r=rp,pa=pp,ratio=ratio,aligned=aligned,r_aligned=rtrue,pa_aligned=ptrue,
                    best=np.max(sign*z),med_chi=np.median(s['chi'])))
    t=pd.DataFrame(rows)
    t.to_csv(EXT/'real_controls.csv',index=False,float_format='%.10g')
    for (kind,sign),p in t.groupby(['kind','sign']):
        print(kind,sign,len(p),[(key,int((p[key]>=30).sum()),int((p[key]>=45).sum()))for key in ['score','aligned']])
    print(t[(t['kind']=='full')&(t.sign>0)][['id','separation','pa_ref','delta','score','r','pa','aligned']].round(2).to_string(index=False))
if __name__=='__main__':analyze()
