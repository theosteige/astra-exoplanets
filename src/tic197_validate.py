"""TRICERATOPS 1.1.0. Run using the .validation environment.
Same cached spatial construction as HIP 8152. No contrast curve is assumed.
Use only the 3 target apertures for the geometry. FFI-augmented folds check
precision with approximate TESS dilution. All data on the A flux scale.
"""
from hip_validate import tr,Table,SkyCoord,fits,WCS,Path,pd,np,time,json,sys
import warnings
V=Path('data/validation/wt813')
SRC=Path('data/sparse/197591675')
O=Path('results/tic197591675/validation');O.mkdir(exist_ok=True)
A=197591675;B=197591673
DEFAULT={A:(.58804,.60015,3986.,14.900792),B:(.48545,.48743,3484.,14.824308)}
def target(info,stellar='emp'):
    field=V/f'{A}_gaia_background.csv'
    assert len(pd.read_csv(field))>50
    t=tr.target.__new__(tr.target)
    t.ID=A;t.mission='TESS';t.sectors=np.array(info['sectors'])
    t.search_radius=10;t.N_pix=22
    t.trilegal_fname=str(field);t.trilegal_url=None;t.background_population_source='gaia'
    df=Table.read(V/'tic.ecsv')
    cols='ID Tmag Vmag GAIAmag gaiabp gaiarp Jmag Hmag Kmag ebv ra dec mass rad Teff logg plx disposition duplicate_id'.split()
    stars=df[cols].to_pandas();stars.ID=stars.ID.astype(str)
    assert stars.ID.iloc[:2].tolist()==list(map(str,[A,B]))
    c=SkyCoord(stars.ra.to_numpy(),stars.dec.to_numpy(),unit='deg')
    stars['sep (arcsec)']=c[0].separation(c).arcsec
    stars['PA (E of N)']=c[0].position_angle(c).deg
    t.stars=stars[stars['sep (arcsec)']<202.5].reset_index(drop=True)
    assert len(t.stars)>1 and np.isfinite(t.stars.Tmag).all()
    t.estimate_stellar_params(verbose=0)
    if stellar!='tic':
        for sid,(m,r,te,plx) in DEFAULT.items():
            for k,v in zip(['mass','rad','Teff','plx','logg'],[m,r,te,plx,4.438+np.log10(m/r**2)]):
                t.update_star(sid,k,v)
    t.col0s=[];t.row0s=[];t.pix_coords=[];t.TESS_images=[];aps=[]
    for s in t.sectors:
        raw=SRC/f'tp_{s}.npz'
        with np.load(raw)as z:
            mask=(z['mask']&2)>0
            t.TESS_images.append(np.nanmedian(z['FLUX'][:250],axis=0))
        H=fits.Header.fromstring(raw.with_suffix('.wcs').read_text(),sep='\n')
        w=WCS(H,naxis=2)
        corner=np.array([H['CRVAL1P']+1.-H['CRPIX1P'],H['CRVAL2P']+1.-H['CRPIX2P']])
        t.col0s.append(corner[0]);t.row0s.append(corner[1])
        xy=w.all_world2pix(t.stars[['ra','dec']].to_numpy(),0)
        # TIC reference positions include years of proper motion. Propagate
        # known TIC motions to each epoch relative to the target coordinate.
        v=df.to_pandas();v=v.set_index(v.ID.astype(str)).loc[t.stars.ID.astype(str).values]
        assert str(t.stars.ID.iloc[0])==str(A)
        assert np.all(v.ID.astype(str).values==t.stars.ID.values)
        year=2018.65 if s==1 else 2026.54
        mu=v[['pmRA','pmDEC']].fillna(0.).to_numpy()
        shift=(mu-mu[0])*(year-2000.)/3.6e6
        xy+=shift@np.linalg.inv(w.pixel_scale_matrix).T
        xy+=np.array([H['CRPIX1']-1,H['CRPIX2']-1])-xy[0]
        t.pix_coords.append(xy+corner)
        aps.append(np.argwhere(mask)[:,::-1]+corner)
    t.calc_depths(tdepth=info['depth']*1.e-6,all_ap_pixels=aps,dilution_corrected=True)
    return t
def run(tag,star,scale,N,reps,seed,ns=9):
    info=json.loads((V/f'fit_{tag}.json').read_text());a=pd.read_csv(V/f'fold_{tag}.csv')
    k=target(info,star)
    prefix=f'{tag}_{star}_{scale:g}_{N}_{ns}'
    k.stars.to_csv(O/(prefix+'_stars.csv'),index=False)
    print(k.stars[k.stars.tdepth>0.][['ID','Tmag','sep (arcsec)','mass','rad','fluxratio','tdepth']].head(10).round(8).to_string(index=False),flush=True)
    print('possible',sum(k.stars.tdepth>0),'sigma',info['use']*scale,'phase bins',len(a),'width min',info['exptime']*1440,flush=True)
    for i in range(reps):
        trial=seed+i;p=O/f'{prefix}_{trial}.csv'
        if p.exists():continue
        timer=time.monotonic()
        np.random.seed(trial)
        k.calc_probs(time=a.t.to_numpy(dtype=float),flux_0=a.flux.to_numpy(dtype=float),flux_err_0=info['use']*scale*1.e-6,
            P_orb=info['period'],contrast_curve_file=None,filt='TESS',
            N=N,parallel=True,nsamples=ns,exptime=info['exptime'],verbose=0,dilution_corrected=True)
        q=k.probs.copy();q['lnZ']=k.lnZ;q['trial']=trial;q['FPP']=k.FPP;q['NFPP']=k.NFPP;q['N']=N;q['seconds']=time.monotonic()-timer
        assert abs(q.prob.sum()-1)<1.e-8 and not getattr(k,'FPP_degenerate',True)
        q.to_csv(p.with_suffix('.tmp'),index=False);p.with_suffix('.tmp').replace(p)
        print(prefix,trial,'FPP',k.FPP,'NFPP',k.NFPP,'time',round(time.monotonic()-timer,2),flush=True)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        tag,star,scale,N,reps,seed,ns=arg.split(':')
        run(tag,star,float(scale),int(N),int(reps),int(seed),int(ns))
