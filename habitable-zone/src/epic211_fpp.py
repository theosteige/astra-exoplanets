"""Repeat the K2 assessment with measured UKIRT constraints, preserving all scenarios."""
from pathlib import Path
import json,sys,hashlib,copy
import numpy as np, pandas as pd
from astropy.table import Table
from unittest.mock import patch
TOP=Path(__file__).resolve().parents[1]
F=TOP/'fpp211'
sys.path.insert(0,str(F))
from triceratops_harness import (build_k2_target, tr, pool_all_scenarios, jackknife_fpp,
                                  DEPTH_NOMINAL, EXPTIME_K2_LC_D, TIC_ID)
from k2_inputs import prepare_folded_transit_lc
OUT=TOP/'reports/epic211904757/validation'
UK=TOP/'image211/outputs/EPIC211904757_UKIRT_K_triceratops_conservative.csv'
GEOM=OUT/'apertures.json'
def code(q):
    return (json.dumps(q,indent=2,allow_nan=False)+'\n').encode()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def prior():
    manifest=json.loads((F/'manifest_sha256.json').read_bytes())
    for f,h in manifest['fpp211_portable_products'].items():assert sha(F/f)==h['sha256']
    assert sha(UK)==json.loads((TOP/'image211/products.json').read_bytes())['outputs/'+UK.name]['sha256']
    info=json.loads((F/'suite_a_mc_summary.json').read_bytes())['lc_meta']
    return pd.read_csv(F/'baseline_folded_lc_fcor.csv'),info
def source(root):
    # Supply archived TIC responses instead of repeating the identical MAST calls.
    # All probability calculations, priors, apertures, limb darkening and flux
    # ratios are those of the installed package. No scenario is dropped.
    stars=pd.read_csv(F/'tic_60arcsec.csv',dtype={'ID':str,'disposition':str,'duplicate_id':str})
    assert int(stars.ID.iloc[0])==TIC_ID
    cat=Table.from_pandas(stars)
    with patch.object(tr.Catalogs,'query_region',return_value=cat),patch.object(tr.Catalogs,'query_object',return_value=cat):
        if root:
            a,b,m=build_k2_target(root,F,F/'211904757_TRILEGAL.csv')
            h=dict(pix_coords=np.asarray(a.pix_coords).tolist(),apertures=[q.tolist()for q in b],meta=m)
            if GEOM.exists():assert json.loads(GEOM.read_bytes())==h
            else:GEOM.write_bytes(code(h))
            return a,b
        a=tr.target(ID=211904757,sectors=np.array([],dtype=int),search_radius=15,
                    mission='K2',trilegal_fname=str(F/'211904757_TRILEGAL.csv'),
                    ra=130.14671082072243,dec=18.796492301973693,estimate_missing_params=True)
        g=json.loads(GEOM.read_bytes())
        a.sectors=np.array([5,16,18]);a.pix_coords=[np.array(x)for x in g['pix_coords']]
        return a,[np.array(b)for b in g['apertures']]
def compute(root=None,quick=False):
    OUT.mkdir(exist_ok=True,parents=True)
    x,info=prior()
    if root:
        lc=prepare_folded_transit_lc(root,kind='FCOR',campaigns=(5,16,18),poly_deg=1,
            half_window_d=.20,oot_inner_d=.055,clip_pos_sigma=3.5,label='FCOR_C5+16+18_d1_clip')
        np.testing.assert_allclose(lc.time_from_mid_d,x.time_from_mid_d,atol=1.e-14,rtol=0.)
        np.testing.assert_allclose(lc.flux,x.flux,atol=1.e-14,rtol=0.)
        assert abs(lc.sigma_white*1.e6-info['sigma_white_ppm'])<1.e-8
    a,b=source(root)
    a.calc_depths(tdepth=DEPTH_NOMINAL,all_ap_pixels=b,dilution_corrected=True)
    ref=pd.read_csv(F/'pilot_stars_60arcsec.csv')
    np.testing.assert_allclose(a.stars.fluxratio,ref.fluxratio,atol=1e-12,rtol=1e-9)
    print('Flux ratios',list(a.stars.fluxratio),flush=True)
    master=pd.read_csv(F/'suite_a_mc_runs.csv')
    rows=[];summary={}
    for variant,filt,path,flat,sd in [('reference','TESS',None,False,1.),('ukirt','K',UK,False,1.),('ukirt_flat','K',UK,True,1.),('ukirt_noise','K',UK,False,1.5)]:
        nn=15 if variant in ('ukirt','reference')else 6
        logrows=[]
        for seed in range(2001,2001+(1 if quick else nn)):
            t=copy.deepcopy(a)
            np.random.seed(seed)
            t.calc_probs(time=x.time_from_mid_d.values,flux_0=x.flux.values,
                flux_err_0=info['sigma_white_ppm']*1.e-6*sd,P_orb=info['period_d'],
                contrast_curve_file=str(path)if path else None,filt=filt,N=200000,parallel=False,
                drop_scenario=[],verbose=0,flatpriors=flat,exptime=EXPTIME_K2_LC_D,nsamples=20)
            assert not getattr(t,'FPP_degenerate',False)
            probs=t.probs.copy();probs['lnZ']=t.lnZ
            z={str(int(r.ID))+':'+str(r.scenario):float(r.lnZ)for r in probs.itertuples(index=False)}
            assert len(z)==len(probs)
            assert len(z)>=15 and any(k.endswith(':DTP')and np.isfinite(v)for k,v in z.items())
            logrows.append(z)
            rows.append(dict(variant=variant,seed=seed,FPP=t.FPP,NFPP=t.NFPP,**z))
            print(variant,seed,t.FPP,t.NFPP,flush=True)
            if variant=='reference':
                tgt=float(master[master.seed==seed].FPP.iloc[0])
                np.testing.assert_allclose(t.FPP,tgt,atol=1e-5,rtol=1e-4)
        p=pool_all_scenarios(logrows)
        z={k:float(v)for k,v in p.items() if k not in ('pooled_lnZ','pooled_probs')}
        if not quick:z.update(jackknife_fpp(logrows))
        z.update(batches=len(logrows),per_batch=200000,curve=sha(path) if path else None)
        print(variant,'summary',z['FPP'],z['NFPP'],z['P_STP'],flush=True)
        summary[variant]=z
        if not quick:
            (OUT/'imaging_fpp.json').write_bytes(code(summary))
            pd.DataFrame(rows).to_csv(OUT/'imaging_runs.csv',index=False)
if __name__=='__main__':
    compute(Path.cwd() if '--original'in sys.argv else None,'--quick'in sys.argv)
