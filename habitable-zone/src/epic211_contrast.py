"""Empirical G-band recovery contours translated onto the package flux relation.

These are static, point-in-time approximations. Neither the motion of the
secondary nor joint astrometric completeness is encoded in these tables.
Always keep the directional trials and the unconditioned FPP alongside.
"""
from epic211_fpp import *
from scipy.interpolate import PchipInterpolator
from triceratops.funcs import flux_relation
import time
IMG=TOP/'reports/epic211904757/gaia_images'
DET=IMG/'detector'
OUTC=OUT/'gaia'
MLR=TOP/'astrom211/data/mamajek_mlr.txt'
MSTAR=.323295
def gmag():
    pairs={}
    for row in MLR.read_text().splitlines():
        u=row.split()
        if len(u)<31 or u[0][:1]not in ('M','K'):continue
        try:m,mg=float(u[30]),float(u[13])
        except ValueError:continue
        if .075<m<.71:pairs.setdefault(m,mg)
    m=np.array(sorted(pairs))
    return PchipInterpolator(np.log10(m),[pairs[k]for k in m])
def mags(mass,m1=MSTAR):
    g=gmag()
    dm=g(np.log10(mass))-g(np.log10(m1))
    dt=-2.5*np.log10(flux_relation(np.asarray(mass))/flux_relation(np.array([m1]))[0])
    return dm,dt
def envelope(k,rate):
    f=pd.read_csv(DET/('recovery_target_'+k+'.csv'))
    f=f.loc[f['sign'].eq(1)]
    assert len(f),(k,f)
    tab=f.pivot(index='r',columns='delta_g',values=rate)
    # Stop at the first miss and take the weakest sensitivity at or beyond r.
    dm=tab.columns.to_numpy()
    v=np.min(np.where(tab.values<.9,np.arange(len(dm))[None,:],len(dm)),axis=1)-1
    y=np.where(v>=0,dm[np.maximum(v,0)],0.)
    return np.minimum.accumulate(pd.Series(y,index=tab.index).iloc[::-1]).iloc[::-1]
def curves():
    OUTC.mkdir(parents=True,exist_ok=True)
    for l in (IMG/'detector.sha256').read_text().splitlines():
        h,n=l.split(maxsplit=1);assert sha(IMG/n)==h
    m=np.linspace(MSTAR,.10,1001)
    dg,dt=mags(m)
    assert (np.diff(dg)>0).all() and (np.diff(dt)>0).all()
    pd.DataFrame(dict(mass=m,delta_G=dg,package_delta_vis=dt)).to_csv(OUTC/'passband.csv',index=False)
    tests=['full_base','full_tilt','full_color','full_center','simple_base','wide_base']
    steps=pd.DataFrame({f'{name}_{q}':envelope(name,q)for name in tests for q in ('fraction','strict')})
    steps.to_csv(OUTC/'empirical_contours.csv')
    sets={'primary':steps.full_base_fraction.dropna(),'high':steps.full_base_strict.dropna(),
       'envelope':steps.dropna().filter(regex='_fraction$').min(axis=1),
       'weak':steps.dropna().filter(regex='_strict$').min(axis=1)}
    for name,ds in sets.items():
        # G is not an available TRICERATOPS filter. Map a companion contrast
        # at fixed mass to the package's Vis/TESS contrast. Do not assume
        # the G and Vis passbands give equal contrast. Keep unresolved inner
        # angles. For fainter background sources return to 2.2 arcsec.
        out=[(.03,0.)]
        for r,dm in ds.items():
            x=float(np.interp(dm,dg,dt))
            if x<=out[-1][1]+1.e-7:continue
            out.append((r/1000.+1e-6,x))
            if dm>=dg[-1]:break
        out.append((2.2,out[-1][1]+.00001))
        np.savetxt(OUTC/(name+'.csv'),np.array(out),delimiter=',',fmt='%.9f',header='separation_arcsec,delta_package_Vis')
        print(name,np.array(out).T.round(4).tolist(),flush=True)
def run(kind,nn=15,start=2001,size=200000):
    x,info=prior();star,ap=source(None)
    star.calc_depths(tdepth=DEPTH_NOMINAL,all_ap_pixels=ap,dilution_corrected=True)
    assert abs(star.stars.mass.iloc[0]-MSTAR)<1.e-7
    rows=[]
    name=kind.split('-')[0];p=OUTC/f'{name}.csv'
    assert p.exists() and name in ('primary','high','envelope','weak')
    flat='flat'in kind;noise=1.5 if 'noise'in kind else 1.
    path=OUTC/f'run_{kind}_{start}_{size}.csv'
    if path.exists():rows=pd.read_csv(path).to_dict('records')
    assert [r['seed']for r in rows]==list(range(start,start+len(rows)))
    for i,r in enumerate(rows):assert r['curve']==sha(p)
    begin=time.time()
    for seed in range(start+len(rows),start+nn):
        t=copy.deepcopy(star)
        np.random.seed(seed)
        t.calc_probs(time=x.time_from_mid_d.values,flux_0=x.flux.values,
                flux_err_0=info['sigma_white_ppm']*1.e-6*noise,P_orb=info['period_d'],
                contrast_curve_file=str(p),filt='Vis',N=size,parallel=False,
                drop_scenario=[],verbose=0,flatpriors=flat,exptime=EXPTIME_K2_LC_D,nsamples=20)
        assert not getattr(t,'FPP_degenerate',False)
        y=t.probs.copy();y['lnZ']=t.lnZ
        z={str(int(r.ID))+':'+str(r.scenario):float(r.lnZ)for r in y.itertuples(index=False)}
        assert len(z)==len(y) and len(y)>=15 and np.isfinite(z[f'{TIC_ID}:TP'])
        rows.append(dict(kind=kind,curve=sha(p),seed=seed,N=size,FPP=t.FPP,NFPP=t.NFPP,**z))
        pd.DataFrame(rows).to_csv(path,index=False)
        print(kind,seed,round(time.time()-begin,1),round(t.FPP,6),flush=True)
    z=[{k:float(v)for k,v in r.items()if ':' in k}for r in rows]
    pvals=pool_all_scenarios(z)
    summary={k:float(v)for k,v in pvals.items()if k not in ('pooled_lnZ','pooled_probs')}
    if len(rows)>1:summary.update(jackknife_fpp(z))
    summary.update(kind=kind,batches=len(rows),per_batch=size,curve=sha(p),runs=sha(path))
    path.with_suffix('.json').write_bytes(code(summary))
    print('POOLED',kind,summary['FPP'],summary.get('jackknife_se_FPP'),summary['P_STP'],summary['NFPP'],flush=True)
if __name__=='__main__':
    if sys.argv[1]=='curves':curves()
    else:run(sys.argv[1],*map(int,sys.argv[2:]))
