"""Unmodified TRICERATOPS at actual TESS apertures, including all bright neighbors.

The calibrated motion photometry is already referenced to target counts.
Secondarily compare required depths from measured template and PSF models.
No stellar scenarios are removed by this script.
"""
from tic425_stress import *
T=425561347;V=Path('data/validation')/str(T);SRC=Path('data/focused')/str(T)
D=Path('results/tic425561347/ap_tr');D.mkdir(exist_ok=True)
def actual(tag,field,host='tic',curve='soar'):
    info=json.loads((V/f'fit_{tag}.json').read_text())
    if host!='tic':
        m,r,teff={'small':(.69,.680,4700.),'big':(.85,.782,4930.),'cool':(.73,.754,4720.),'gaia':(.78,.750,4856.)}[host]
        info.update(dict(M=m,R=r,teff=teff))
    k=target(info,field,V,SRC)
    if 'pixels'in info:
        ap=[]
        for s,x,y in zip(info['sectors'],k.col0s,k.row0s):
            ap.append(np.asarray(info['pixels'][str(s)])+np.array([x,y]))
        k.calc_depths(tdepth=info['depth']*1.e-6,all_ap_pixels=ap,dilution_corrected=True)
    if curve not in ('soar','loose','none'):raise ValueError
    return k,info,pd.read_csv(V/f'fold_{tag}.csv')
def solve(spec):
    tag,field,host,curve,scale,n,N,r,seed=spec.split(':')
    scale=float(scale);ns=int(n);N=int(N);r=int(r);seed=int(seed)
    label=spec.replace(':','_')
    k,info,a=actual(tag,field,host,curve)
    k.stars.to_csv(D/(label+'_sources.csv'),index=False)
    f=k.stars[k.stars.tdepth>0]
    print(label,'sigma',round(info['use']*scale,2),'B depth',float(k.stars.loc[k.stars.ID=='425561258','tdepth'].iloc[0]),
        'others',len(f)-1,flush=True)
    if r==0:print(f[['ID','Tmag','sep (arcsec)','mass','rad','fluxratio','tdepth']].round(6).to_string(index=False))
    for i in range(r):
        trial=seed+i;p=D/f'{label}_{trial}.csv'
        if p.exists():continue
        start=time.monotonic();np.random.seed(trial)
        inputcurve=[str(V/(curve+'.csv'))] if curve!='none'else None
        k.calc_probs(time=a.t.to_numpy(dtype=float),flux_0=a.flux.to_numpy(dtype=float),flux_err_0=info['use']*scale*1.e-6,
            P_orb=info['period'],contrast_curve_file=inputcurve,filt=['TESS'] if inputcurve else 'TESS',N=N,parallel=True,
            nsamples=ns,exptime=info['exptime'],verbose=0,dilution_corrected=True)
        q=k.probs.copy();q['lnZ']=k.lnZ;q['trial']=trial;q['FPP']=k.FPP;q['NFPP']=k.NFPP;q['N']=N;q['seconds']=time.monotonic()-start
        assert abs(q.prob.sum()-1)<1.e-8 and not getattr(k,'FPP_degenerate',True)
        q.to_csv(p.with_suffix('.tmp'),index=False);p.with_suffix('.tmp').replace(p)
        pb=q.loc[q.ID.astype(str)=='425561258','prob'].sum()
        print(label,trial,round(k.FPP,7),round(k.NFPP,7),round(pb,7),round(time.monotonic()-start,2),flush=True)
if __name__=='__main__':
    for spec in sys.argv[1:]:solve(spec)
