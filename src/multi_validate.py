"""Rehydrate public TIC apertures and apply unmodified TRICERATOPS 1.1.0.
The explicit DR4 neighbor cases are sensitivity analyses, not calibrated priors.
"""
from hip_validate import tr,Table,SkyCoord,fits,WCS,Path,pd,np,time,json,sys
import warnings

B=28116365;A=80682484;G=63698669;J=356158613
CURVES={'none':([],[]),'soar':(['soar'],['TESS']),'keck':(['keck'],['K']),'both':(['keck','soar'],['K','TESS']),
        'gem':(['g832','g562','keck'],['TESS','Vis','K'])}
def target(info,stellar,V,SRC):
    tic=info['tic']
    field=V/f'{tic}_gaia_background.csv'
    assert len(pd.read_csv(field))>50
    t=tr.target.__new__(tr.target)
    t.ID=tic;t.mission='TESS';t.sectors=np.array(info['sectors'])
    t.search_radius=10;t.N_pix=22
    t.trilegal_fname=str(field);t.trilegal_url=None;t.background_population_source='gaia'
    df=Table.read(V/'tic.ecsv')
    cols='ID Tmag Vmag GAIAmag gaiabp gaiarp Jmag Hmag Kmag ebv ra dec mass rad Teff logg plx disposition duplicate_id'.split()
    stars=df[cols].to_pandas();stars.ID=stars.ID.astype(str)

    assert stars.ID.iat[0]==str(tic)
    if stellar!='all':
        stars=stars[~stars.disposition.isin(['DUPLICATE','ARTIFACT'])].reset_index(drop=True)
    if stellar.startswith('gaia'):
        assert tic==B
        light,mass,rad,teff,plx={'gaiaF':(17.96,1.15,1.20,6400.,.75),'gaiaK':(17.38,.76,.74,4580.,1.7),
                         'gaiaM':(16.84,.36,.37,3480.,6.2),'gaiaR':(16.35,.27,.28,3100.,7.47)}[stellar]
        sid='2355423016463235072'
        new=dict(ID=sid,Tmag=light,GAIAmag=17.96042,ra=14.35190872-4.242*17.5/(3.6e6*.930),
            dec=-21.5510145+4.258*17.5/3.6e6,mass=mass,rad=rad,Teff=teff,plx=plx,logg=4.438+np.log10(mass/rad**2))
        stars=pd.concat([stars.iloc[:1],pd.DataFrame([new]),stars.iloc[1:]],ignore_index=True)
    c=SkyCoord(stars.ra.to_numpy(),stars.dec.to_numpy(),unit='deg')
    stars['sep (arcsec)']=c[0].separation(c).arcsec
    stars['PA (E of N)']=c[0].position_angle(c).deg
    t.stars=stars[stars['sep (arcsec)']<202.5].reset_index(drop=True)
    assert len(t.stars)>1 and np.isfinite(t.stars.Tmag).all()
    t.estimate_stellar_params(verbose=0)

    m,r=info['M'],info['R']
    for k,v in zip(['mass','rad','Teff','logg'],[m,r,info['teff'],4.438+np.log10(m/r**2)]):t.update_star(tic,k,v)
    m0=df.to_pandas();m0=m0.set_index(m0.ID.astype(str))[['pmRA','pmDEC']].fillna(0.)
    if stellar.startswith('gaia'):m0.loc[sid]=[4.242,-4.258]
    mu=m0.loc[t.stars.ID].to_numpy()
    t.col0s=[];t.row0s=[];t.pix_coords=[];t.TESS_images=[];aps=[]
    for s in t.sectors:
        raw=SRC/f'tp_{s}.npz'
        with np.load(raw)as z:
            year=2000.+(2457000.+np.nanmedian(z['TIME'])-2451545.)/365.25
            mask=(z['mask']&2)>0
            t.TESS_images.append(np.nanmedian(z['FLUX'][:250],axis=0))
        H=fits.Header.fromstring(raw.with_suffix('.wcs').read_text(),sep='\n')
        w=WCS(H,naxis=2)
        corner=np.array([H['CRVAL1P']+1.-H['CRPIX1P'],H['CRVAL2P']+1.-H['CRPIX2P']])
        t.col0s.append(corner[0]);t.row0s.append(corner[1])
        xy=w.all_world2pix(t.stars[['ra','dec']].to_numpy(),0)
        # TIC reference positions include years of proper motion. Propagate
        # known TIC motions to each epoch relative to the target coordinate.
        shift=(mu-mu[0])*(year-2000.)/3.6e6
        xy+=shift@np.linalg.inv(w.pixel_scale_matrix).T
        xy+=np.array([H['CRPIX1']-1,H['CRPIX2']-1])-xy[0]
        t.pix_coords.append(xy+corner)
        aps.append(np.argwhere(mask)[:,::-1]+corner)
    t.calc_depths(tdepth=info['depth']*1.e-6,all_ap_pixels=aps,dilution_corrected=True)
    return t

def run(tic,tag,star,curve,mult,scale,N,reps,seed,ns=7):
    V=Path('data/validation')/str(tic)
    SRC=Path('data/focused')/str(tic)
    O=Path('results/bright/validation')/str(tic);O.mkdir(exist_ok=True,parents=True)
    names,f=CURVES[curve];paths=[str(V/f'{s}.csv')for s in names]
    info=json.loads((V/f'fit_{tag}.json').read_text());a=pd.read_csv(V/f'fold_{tag}.csv')
    k=target(info,star,V,SRC)
    prefix=f'{tic}_{curve}_{mult:g}_{tag}_{star}_{scale:g}_{N}_{ns}'
    k.stars.to_csv(O/(prefix+'_stars.csv'),index=False)
    print(k.stars[k.stars.tdepth>0.][['ID','Tmag','sep (arcsec)','mass','rad','fluxratio','tdepth']].head(10).round(8).to_string(index=False),flush=True)
    print('possible',sum(k.stars.tdepth>0),'sigma',info['use']*scale,'phase bins',len(a),'width min',info['exptime']*1440,flush=True)
    for i in range(reps):
        trial=seed+i;p=O/f'{prefix}_{trial}.csv'
        if p.exists():continue
        timer=time.monotonic()
        np.random.seed(trial)
        k.calc_probs(time=a.t.to_numpy(dtype=float),flux_0=a.flux.to_numpy(dtype=float),flux_err_0=info['use']*scale*1.e-6,
            P_orb=info['period']*mult,contrast_curve_file=paths if paths else None,filt=f or 'TESS',
            N=N,parallel=True,nsamples=ns,exptime=info['exptime'],verbose=0,dilution_corrected=True)
        q=k.probs.copy();q['lnZ']=k.lnZ;q['trial']=trial;q['FPP']=k.FPP;q['NFPP']=k.NFPP;q['N']=N;q['seconds']=time.monotonic()-timer
        assert abs(q.prob.sum()-1)<1.e-8 and not getattr(k,'FPP_degenerate',True)
        q.to_csv(p.with_suffix('.tmp'),index=False);p.with_suffix('.tmp').replace(p)
        print(prefix,trial,'FPP',k.FPP,'NFPP',k.NFPP,'time',round(time.monotonic()-timer,2),flush=True)

if __name__=='__main__':
    import traceback
    for arg in sys.argv[1:]:
        try:
            tic,tag,star,curve,mult,scale,N,reps,seed,ns=arg.split(':')
            run(int(tic),tag,star,curve,float(mult),float(scale),int(N),int(reps),int(seed),int(ns))
        except Exception:traceback.print_exc()
