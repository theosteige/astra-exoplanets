"""Use UKIRT K and 47 Gaia transit positions on the same faint-host trajectories.

This is a retrospective sensitivity analysis. No new light curves, astrometric
measurements or spectral channels are added. Replace, never multiply, previous
K-band and astrometric constraints. See validation/focal/README.md.
"""
from pathlib import Path
from functools import lru_cache
import argparse, hashlib, json, sys
import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator
from scipy.special import logsumexp
import epic211_late_orbits as late
import epic211_late_odds as odds
import epic211_occurrence as occ
from epic211_sb_physics import astrometric_inputs

ROOT = Path(__file__).resolve().parents[1]
KDIR = ROOT/'wfcam211/results'
D = odds.D.parent/'focal'
TREF = late.mo.TREF
KDATE = 2016.05737
M = odds.MASS
def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()

def inputs():
    # The disk-heavy AF and SM matched-filter banks are unnecessary for this
    # calculation. Save the masks as bits in the original Sobol order.
    out = {}
    hashes = {}
    for p in sorted(late.LOCAL.glob('*_14_*.parquet')):
        if not (odds.D/('orbit_'+p.stem+'.csv')).exists():
            continue
        law, n, seed = p.stem.split('_')
        t = pd.read_parquet(p)
        ref = late.newpop(int(n),int(seed),law)
        assert ref.equals(t[ref.columns]),p
        f = (t.afmax<12)&(t.afresp>=30)&(t.afhalf>=5)&(t.afz>=12)&(t.afsplit>=2)
        mat = np.column_stack([f,t.sm,t.margi>=.35,t.margk>=.15,t.rc>15000.,t.dc>=36])
        out[p.stem] = np.packbits(mat.T,axis=1)
        hashes[p.stem] = dict(original_parquet=sha(p),old_summary=sha(odds.D/('orbit_'+p.stem+'.csv')),
                              mask=hashlib.sha256(out[p.stem].tobytes()).hexdigest())
    assert len(out)==20
    np.savez_compressed(D/'mask.npz', **out)
    (D/'source_hashes.json').write_text(json.dumps(hashes,indent=2,sort_keys=True)+'\n')

@lru_cache(None)
def uk():
    tab = pd.read_csv(KDIR/'orbital_sim_completeness_table.csv')
    keys = ['sep_arcsec','pa_deg','delta_K']
    tab = tab.sort_values(keys)
    axes = [np.unique(tab[c]) for c in keys]
    sizes = tuple(map(len,axes))
    assert not tab.duplicated(keys).any() and len(tab)==np.prod(sizes) and sizes==(11,12,8)
    assert np.array_equal(axes[1],np.arange(0,360,30))
    axes[1]=np.arange(0.,361.,30.)
    bank = []
    for c in ['comp_pa_cons','comp_pa_all8','tput_cons','c_uninj','sig_tot_pa']:
        v = tab[c].to_numpy().reshape(sizes)
        bank.append(np.concatenate([v,v[:,0:1]],axis=1))
    cube = np.stack(bank,axis=-1)
    response = RegularGridInterpolator(tuple(axes),cube,bounds_error=True)
    pts = tab[keys].to_numpy()
    np.testing.assert_allclose(response(pts)[:,0],tab.comp_pa_cons,atol=1.e-12)
    np.testing.assert_allclose(response([[1.,0.,2.]]),response([[1.,360.,2.]]))
    return response

def control_check():
    # Audit all eight stars including the suspected faint infrared neighbor.
    df = pd.read_csv(KDIR/'oos22_controls_grid_v11.csv')
    df = df[df['set']=='AUDIT']
    assert df.star_id.nunique()==8 and len(df)==8*132
    pts = df[['sep_arcsec','pa_deg']].to_numpy()
    # Use the supplied control photon errors and systematic noise. The
    # fainter stars have different photon noise from the science stamp.
    z = df.c_hat.to_numpy()/np.hypot(df.sig_c_phot,df.sig_sys)
    assert np.isfinite(z).all()
    df = df.assign(z=z)
    rows = []
    for rho,x in df.groupby('sep_arcsec'):
        u = x.z.to_numpy()
        rows.append(dict(rho=rho,n=len(u),n_stars=x.star_id.nunique(),median=np.median(u),
                    mad=1.4826*np.median(abs(u-np.median(u))),rms=np.mean(u**2)**.5,
                    q95=np.quantile(abs(u),.95),q99=np.quantile(abs(u),.99),maximum=max(abs(u)),
                    n_abs3=(abs(u)>3).sum(),n_abs5=(abs(u)>5).sum(),
                    stars_abs3=x.loc[abs(u)>3,'star_id'].nunique()))
    return pd.DataFrame(rows)

def k_response(rho,pa,dk,old):
    """Return alternatives. No response inferred beyond the measured cube."""
    good = (rho>=.25)&(rho<=2.)&(dk>=1.5)&(dk<=5.)
    # Beyond 2 arcsec only the previous outer curve is used.
    outer = np.where((rho>2.)&old,.1,1.)
    cons = outer.copy()
    all8 = outer.copy()
    student = outer.copy()
    weak = outer.copy()
    points = np.column_stack([rho[good],pa[good] % 360.,dk[good]])
    comp,comp8,tput,c0,sigma = uk()(points).T
    assert all((v.min(initial=0.)>=-1e-12 and v.max(initial=0.)<=1.+1e-12) for v in (comp,comp8)) and np.all(sigma>0)
    comp,comp8=np.clip(comp,0.,1.),np.clip(comp8,0.,1.)
    cons[good] = 1.-comp
    all8[good] = 1.-comp8
    def lr(scale,nu):
        obs = c0/(sigma*scale)
        signal = tput*10.**(-.4*dk[good])/(sigma*scale)
        return ((nu+obs*obs)/(nu+(obs-signal)**2))**((nu+1.)/2.)
    student[good] = lr(1.,4.)
    weak[good] = lr(1.5,3.)
    return cons,all8,student,weak

@lru_cache(None)
def designs():
    sp,cp,_,models = astrometric_inputs()
    tr = pd.read_csv(ROOT/'astrom211/results/target_transits.csv')
    return np.r_[tr.t_yr,KDATE-TREF],sp,cp,models

def evaluate(t,masks):
    train,sp,cp,models = designs()
    af,sm,cf,old,far,ast = masks
    x,y = late.mo.xy(t,train)
    pa = np.degrees(np.arctan2(x[:,-1],y[:,-1])) % 360.
    rho = np.hypot(x[:,-1],y[:,-1])/1000.
    cons,all8,forced,weak = k_response(rho,pa,t.dk.to_numpy(),old)
    proj = x[:,:-1]*sp+y[:,:-1]*cp
    q = t.q.to_numpy()
    flux = 10**(-.4*t.dg.to_numpy())
    ratio = flux/(1.+flux) - q/(1.+q)
    def ast_likelihood(name,frac):
        sig,Q,r = models[name]
        u = (ratio if frac else -q/(1.+q))[:,None]*proj/sig
        u -= (u@Q)@Q.T
        power = np.sum(u*u,axis=1)
        cross = 2*(u@r)
        return power-cross, power-abs(cross), power, cross
    signed, best, power, cross = ast_likelihood('p90',True)
    assert np.array_equal(best>=36.,ast)
    nom = ast_likelihood('cal',True)[0]
    primary = ast_likelihood('p90',False)[0]
    # East and north are relative B minus A, so the photocenter coefficient
    # is negative. This is the signed likelihood, not a fit to the best node.
    damp = np.exp(-.5*signed)
    assert np.all(np.isfinite(damp))
    loose = np.exp(-.5*best/(1.5**2))
    blind = np.where((rho>.04)&(rho<1.),1.,damp)
    outside = (~far).astype(float)
    visible = (~(af|sm|cf|far)).astype(float)
    floor = np.where(af|sm|cf,.1021,1.)*outside
    oldk = np.where(old,.10,1.)
    allowed = (~ast).astype(float)
    prev = visible*allowed*oldk
    # Each column is an alternative weight on the same population. The
    # conservative 'guard' does not multiply the Gaia image and AL factors.
    def guard(g,al):
        return np.where(g<1.,np.minimum(g,al),al)
    allopt = dict(previous=prev,noK=visible*allowed,noastro=visible*oldk,
        k_completeness=visible*allowed*cons,k_all8=visible*allowed*all8,
        k_forced=visible*allowed*forced,al_signed=visible*damp*oldk,
        al_no_K=visible*damp,al_nominal=visible*np.exp(-.5*nom)*forced,
        al_primary=visible*np.exp(-.5*primary)*forced,
        coupled=guard(visible,damp)*forced,weak=guard(visible,loose)*weak,
        coupled_completeness=guard(visible,damp)*cons,
        ast_gap=guard(visible,blind)*forced,
        no_gaia_images=(~(cf|far)).astype(float)*damp*forced,
        no_other_images=outside*damp*forced,all8_loose=guard(visible,loose)*all8,
        wide_floor=guard(floor,loose)*np.maximum(.10,weak),
        no_joint=np.minimum(visible,np.minimum(damp,forced)))
    return allopt, rho, pa, signed, best, power, cross

def per_seed(key, masks, hashes):
    law,n,seed = key.split('_')
    t = late.newpop(int(n),int(seed),law)
    assert hashes[key]['mask']==hashlib.sha256(masks.tobytes()).hexdigest()
    src = odds.D/('orbit_'+key+'.csv')
    assert sha(src)==hashes[key]['old_summary']
    old = pd.read_csv(src)
    masks = np.unpackbits(masks,axis=1).astype(bool)
    assert masks.shape==(6,len(t)) and np.array_equal(t.i,np.arange(len(t)))
    scores,rho,pa,signed,best,power,cross = evaluate(t,masks)
    a = pd.read_csv(late.colors.LR)
    sed = np.where(t.q<=.23,1.,np.interp(t.q,a.q,a.lr_weakest_supportable))
    weights = late.joint.prior(t)*sed
    group = np.searchsorted(M,t.m2.to_numpy(),side='right')-1
    counts = np.bincount(group,minlength=len(M)-1)
    assert (counts==old.n).all() and counts.min()>400
    def avg(z):
        return np.bincount(group,weights=z,minlength=len(M)-1)/counts
    rates = {k:avg(weights*x) for k,x in scores.items()}
    for k,col in [('previous','strict'),('noK','noK'),('noastro','noastro')]:
        np.testing.assert_allclose(rates[k],old[col],rtol=1.e-9,atol=1.e-14)
    # The photographic prior, not just the unweighted orbit count, determines
    # which trajectories matter. Tabulate the large-radius hazard separately.
    details = []
    for k in ['previous','k_completeness','al_signed','coupled','weak','ast_gap']:
        for pipe in ['primary','flat']:
            row = odds.reference()['reference',pipe]
            phot = odds.spectra(law,row['case']+'_'+row['shape'])[0].mean(axis=0)
            size = phot.sum(axis=1)
            prob = weights*scores[k]*size[group]/counts[group]
            np.testing.assert_allclose(prob.sum(),rates[k]@size,rtol=1.e-9)
            tail = phot[:,odds.BUCKET[:-1]>=6].sum(axis=1)
            big = weights*scores[k]*tail[group]/counts[group]
            info = dict(law=law,seed=int(seed),metric=k,pipeline=pipe)
            for var,values,edges in [
                ('separation_arcsec',rho,[0,.04,.1,.25,.4,.6,1,1.5,2,3,5,10,15,1e4]),
                ('dk',t.dk,[-1,1.5,2.5,3.,3.5,4.,4.5,5.,5.5,6.,7.,50.]),
                ('mass',t.m2,[.059,.065,.070,.075,.080,.085,.090,.095,.101]),
                ('power',power,[0,1,4,9,16,25,36,64,1e22])]:
                bins = np.searchsorted(edges,values,side='right')-1
                assert min(bins)>=0 and max(bins)<len(edges)-1
                for j,(lo,hi) in enumerate(zip(edges,edges[1:])):
                    yes = bins==j
                    details.append(dict(**info,axis=var,lo=lo,hi=hi,N=int(yes.sum()),
                        relative_odds=prob[yes].sum(),large6=big[yes].sum(),
                        weight2=np.sum(prob[yes]**2)))
    return rates,details

def summarize(name,dist):
    out = []
    for (trial,pipe),row in odds.reference().items():
        if trial!='reference':
            continue
        obs = row['case']+'_'+row['shape']
        signal,_,den = odds.spectra(name,obs)
        base,shape = row['shape'].split('_',1)
        target = odds.grids('target')[obs]
        f = odds.grids(name)[row['case']+'_flat_'+shape]
        normalization = logsumexp(target[:,0])-np.log(len(target))
        equal = np.exp(f[:,0]-normalization)*(19.5/occ.NORM if base=='radius' else 1.)
        assert signal.shape==equal.shape==(12,40,9)
        profiles = dict(original=signal)
        for model,density in occ.alternatives().items():
            if model in ('central','high','wide_bd','hybrid_max','unit_to_12','unit_to_16','unit_to_20'):
                profiles[model] = equal*density
        for metric in dist[0]:
            rates = np.stack([t[metric] for t in dist])
            for model,prior in profiles.items():
                x = np.einsum('sqm,tq->stm',prior,rates)
                draw = x.sum(axis=-1)
                z = draw.mean()
                if metric=='previous' and model=='original':
                    np.testing.assert_allclose(z,odds.report(name,obs)[0]['ultracool'],rtol=1.e-9)
                if model=='unit_to_20' and base=='flat':
                    np.testing.assert_allclose(z,(signal.mean(axis=0)*rates.mean(axis=0)[:,None]).sum(),rtol=1.e-10)
                # Photon sampling and orbit draws are crossed, not independent
                # at every entry in the 12 by N grid.
                orbit_err = draw.mean(axis=0).std(ddof=1)/np.sqrt(len(rates)) if len(rates)>1 else np.nan
                phot_err = (draw.mean(axis=1)-den*z).std(ddof=1)/np.sqrt(len(draw))
                res = odds.update(row,z)
                out.append(dict(law=name,pipeline=pipe,metric=metric,population=model,
                    orbit_sets=len(rates),odds=z,phot_mc=phot_err,orbit_mc=orbit_err,
                    ge6=x[:,:,odds.BUCKET[:-1]>=6].sum(axis=-1).mean(),
                    ge12=x[:,:,odds.BUCKET[:-1]>=12].sum(axis=-1).mean(),
                    available=occ.threshold(row),FPP_zero=odds.update(row,0.)['FPP'],
                    **{k:res[k]for k in ['TP','STP','FPP','NFPP']}))
    return out

def build():
    hashes = json.loads((D/'source_hashes.json').read_bytes())
    rates,details,rows = {},[],[]
    with np.load(D/'mask.npz') as z:
        assert set(hashes)==set(z.files)
        for name in sorted(z.files):
            law = name.split('_')[0]
            result,tab = per_seed(name,z[name],hashes)
            rates.setdefault(law,[]).append(result)
            details.extend(tab)
    for law,arr in rates.items():
        rows.extend(summarize(law,arr))
    a = pd.DataFrame(rows)
    b = pd.DataFrame(details)
    assert not a.duplicated(['law','pipeline','metric','population']).any()
    for table,f in [(a,'results.csv.gz'),(b,'leverage.csv.gz'),(control_check(),'controls.csv')]:
        opts = dict(method='gzip',mtime=0) if f.endswith('.gz') else None
        data = table.to_csv(index=False,float_format='%.12g')
        if opts:
            import gzip
            payload = gzip.compress(data.encode(),mtime=0)
        else:
            payload = data.encode()
        if (D/f).is_file():
            assert (D/f).read_bytes()==payload, f
        else:
            (D/f).write_bytes(payload)
    sub = a.query("law=='a5' and population=='original'")
    print((100*sub.pivot(index='metric',columns='pipeline',values='FPP')).round(4).to_string())
    print('hashed',len(rows),'scenarios',sha(D/'results.csv.gz'))

if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bank',action='store_true',help='build compressed masks from the prior 20 Parquet files')
    opt = parser.parse_args()
    if not __debug__:raise RuntimeError('Use Python without -O')
    D.mkdir(exist_ok=True,parents=True)
    if opt.bank:inputs()
    build()
