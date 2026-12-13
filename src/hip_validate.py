"""Monte Carlo validation via TRICERATOPS 1.1.0. Run with .validation/bin/python.
Rehydrate the spatial inputs from actual cached SPOC apertures and TIC / Gaia catalogues.
Only network I/O is replaced. The package's calc_depths and calc_probs are unmodified.
"""
import numpy as np,pandas as pd
from astropy.table import Table
from astropy.io import fits
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
from triceratops import triceratops as tr
from pathlib import Path
import time,json,os,sys
V=Path('data/validation')
OUT=Path('results/hip8152/validation')
HIP=164767175
PLX=9.787149
CURVES={'gem':(['g832'],['TESS']),'multi':(['g832','g562','pbr'],['TESS','Vis','K']),'br':(['pbr'],['K']),'wiyn':(['w832'],['TESS']),'gembr':(['g832','pbr'],['TESS','K']),'none':([],[])}
STARS={'h26':(.838,.958,5613.),'a23':(.91,.95,5530.),'tic':(0.,0.,0.)}
def rehydrate(sec,depth,star='h26',background='164767175_gaia_background.csv'):
    field=V/background
    assert field.exists() and len(pd.read_csv(field))>50
    t=tr.target.__new__(tr.target)
    t.ID=HIP;t.mission='TESS';t.sectors=np.asarray(sec)
    t.search_radius=10;t.N_pix=22
    t.trilegal_fname=str(field);t.trilegal_url=None;t.background_population_source='gaia'
    df=Table.read(V/'tic.ecsv')
    cols='ID Tmag Vmag GAIAmag gaiabp gaiarp Jmag Hmag Kmag ebv ra dec mass rad Teff logg plx disposition duplicate_id'.split()
    stars=df[cols].to_pandas()
    stars.ID=stars.ID.astype(str)
    assert stars.ID.iloc[0]==str(HIP)
    c=SkyCoord(stars.ra.to_numpy(),stars.dec.to_numpy(),unit='deg')
    stars['sep (arcsec)']=c[0].separation(c).arcsec
    stars['PA (E of N)']=c[0].position_angle(c).deg
    t.stars=stars[stars['sep (arcsec)']<202.5].reset_index(drop=True)
    assert len(t.stars)>1 and np.isfinite(t.stars.Tmag).all()
    t.estimate_stellar_params(verbose=0)
    if star!='tic':
        for k,v in zip(['mass','rad','Teff'],STARS[star]):t.update_star(HIP,k,v)
        t.update_star(HIP,'plx',PLX)
        t.update_star(HIP,'logg',4.438+np.log10(STARS[star][0]/STARS[star][1]**2))
    t.col0s=[];t.row0s=[];t.pix_coords=[];t.TESS_images=[];aps=[]
    for j in sec:
        with fits.open(Path('data/tpf')/str(HIP)/f'{j:03d}.fits') as z:
            mask=(z[2].data&2)>0
            H=z[1].header
            corner=np.array([H['1CRV4P'],H['2CRV4P']])
            t.col0s.append(corner[0]);t.row0s.append(corner[1])
            t.TESS_images.append(np.nanmean(z[1].data['FLUX'][:400],axis=0))
            w=WCS(z[2].header,naxis=2)
            xy=w.all_world2pix(t.stars[['ra','dec']].to_numpy(),0)
            # SPOC WCS tangent point is the proper-motion-corrected target.
            xy[0]=[z[2].header['CRPIX1']-1,z[2].header['CRPIX2']-1]
            t.pix_coords.append(xy+corner)
            aps.append(np.argwhere(mask)[:,::-1]+corner)
    t.calc_depths(tdepth=depth,all_ap_pixels=aps,dilution_corrected=True)
    return t
def run(tag,curve,N,reps,seed=1213040,star='h26',scale=1.,ns=9,background='164767175_gaia_background.csv'):
    OUT.mkdir(exist_ok=True,parents=True)
    info=json.loads((V/f'fit_{tag}.json').read_text());a=pd.read_csv(V/f'fold_{tag}.csv')
    k=rehydrate(info['sectors'],info['depth']/1e6,star,background)
    prefix=f'{tag}_{star}_{curve}_{scale:g}_{N}_{ns}'+('_alt' if background!='164767175_gaia_background.csv' else '')
    k.stars.to_csv(OUT/(prefix+'_stars.csv'),index=False)
    print(k.stars[['ID','Tmag','sep (arcsec)','mass','rad','fluxratio','tdepth']].head(5).round(8).to_string(index=False),flush=True)
    print('capable',sum(k.stars.tdepth>0),'sigma',info['use']*scale,'phase points',len(a),'width',info['exptime']*1440,flush=True)
    names,f=CURVES[curve];paths=[str(V/f'{s}.csv') for s in names]
    for i in range(reps):
        trial=seed+i
        p=OUT/f'{prefix}_{trial}.csv'
        if p.exists():continue
        tic=time.monotonic()
        np.random.seed(trial)
        k.calc_probs(time=a.t.to_numpy(dtype=float),flux_0=a.flux.to_numpy(dtype=float),flux_err_0=info['use']*scale*1.e-6,
            P_orb=info['period'],contrast_curve_file=paths if paths else None,filt=f if f else 'TESS',
            N=N,parallel=True,nsamples=ns,exptime=info['exptime'],verbose=0,dilution_corrected=True)
        q=k.probs.copy();q['lnZ']=k.lnZ;q['trial']=trial;q['FPP']=k.FPP;q['NFPP']=k.NFPP;q['N']=N;q['sec_run']=time.monotonic()-tic
        assert abs(q.prob.sum()-1)<1.e-8 and not getattr(k,'FPP_degenerate',True)
        q.to_csv(p.with_suffix('.tmp'),index=False);p.with_suffix('.tmp').replace(p)
        print(prefix,trial,'FPP',k.FPP,'NFPP',k.NFPP,'runtime',round(time.monotonic()-tic,2),flush=True)
if __name__=='__main__':
    a=sys.argv[1:]
    run(a[0],a[1],int(a[2]),int(a[3]),int(a[4]),a[5],float(a[6]),int(a[7]),*a[8:])
