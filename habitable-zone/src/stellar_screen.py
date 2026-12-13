"""Conditional single-star HZ and radius checks for unconfirmed K2 signals.

Mann et al. 2015, revised calibration, M_Ks-only radius relation (arXiv 1501.01635).
Mann et al. 2019, fifth-order M_Ks relation (arXiv 1811.06938).
Kopparapu et al. 2014, one-Earth-mass flux boundaries (arXiv 1404.5292).
"""
import json,csv,hashlib,sys
from pathlib import Path
import numpy as np
from select_stars import hz_bound
BASE_DIR=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def radii(mk):return 1.9515-.3520*mk+.01680*mk*mk
def masses(mk):return 10.**np.polynomial.polynomial.polyval(mk-7.5,[-.642,-.208,-.000843,.00787,.000142,-.000213])
def quant(a):return np.quantile(a,[.025,.16,.5,.84,.975]).tolist()
def conditional_radii(rstar,dep,dilution):
    # Undiluted, dark disk, homogeneous surface brightness. No grazing correction.
    return rstar*109.076*np.sqrt(dep*1.e-6/(1.-dilution))
def compute(period,depth,teff,rs,ms,dilution):
    rv,rg,mg,em=hz_bound(teff)
    a=(period/365.256)**(2./3.)*ms**(1./3.)
    lum=rs**2*(teff/5772.)**4;flux=lum/a**2
    rp=conditional_radii(rs,depth,dilution)
    span=(period/np.pi)*np.arcsin((rs+rp/109.076)*.00465047/a)*24.
    valid=(teff>=2600)&(teff<=7200)
    optimistic=valid&(flux<=rv)&(flux>=em)
    conservative=valid&(flux<=rg)&(flux>=mg)
    report=dict(p_days=period,teff_K=teff,rstar=rs,mstar=ms,lum=lum,a_au=a,flux=flux,rp_re=rp,central_duration_h=span,
                recent_venus=rv,runaway_greenhouse=rg,max_greenhouse=mg,early_mars=em)
    return dict(quantiles={k:quant(a)for k,a in report.items()},
        sensitivity_fractions={k:float(v.mean())for k,v in
        dict(temperature_in_range=valid,optimistic=optimistic,conservative=conservative,
            rp_le_1p6=rp<=1.6,rp_le_2p5=rp<=2.5,optimistic_and_rp_le_2p5=optimistic&(rp<=2.5)).items()})
def run(epic,gaia_id,reg,folder,n=60000):
    root=BASE_DIR/'provenance/fields'/('epic'+str(epic))
    star=next(a for a in csv.DictReader((root/'sources.csv').open())if int(a['source_id'])==gaia_id)
    tic,=list(csv.DictReader((root/'tic.csv').open()))
    hu=next(a for a in csv.DictReader((BASE_DIR/'k2/design/sample.csv').open())if int(a['epic'])==epic)
    assert str(tic['ID'])==hu['tid'] and str(gaia_id)==tic['GAIA']
    phot,=[s.split('\t')for s in (root/'2mass.tsv').read_text().splitlines()if str(tic['TWOMASS'])in s and not s.startswith('#')]
    ks,kerr=map(float,phot[7:9]);assert abs(ks-float(tic['Kmag']))<.015
    draws=reg/'draws.csv';p=json.loads((reg/'registration.json').read_bytes())
    assert sha(draws)==p['input_sha256'][draws.relative_to(BASE_DIR/'k2').as_posix()]
    rng=np.random.default_rng(epic);cloud=np.loadtxt(draws,delimiter=',')
    _,period,d,ing,depth=cloud[rng.integers(0,len(cloud),n)].T
    plx=float(star['parallax']);ple=float(star['parallax_error'])
    pbias=abs(float(star['tentative_parallax_bias']or 0.))
    par=rng.normal(plx,ple,n)+rng.uniform(-pbias,pbias,n)
    k=rng.normal(ks,kerr,n)+5*np.log10(par/100.)
    assert 4.6<k.min() and k.max()<9.8
    rs=radii(k)*(1.+rng.normal(0.,.0289,n))
    ms=masses(k)*(1.+rng.normal(0.,.020,n))
    cases={}
    for label,temp,err,rr,mm,dilute in [
        ('mann_tic',float(tic['Teff']),float(tic['e_Teff']),rs,ms,0.),
        ('mann_dr4',float(star['teff']),150.,rs,ms,0.),
        ('warm_calibration',float(hu['Teff']),float(hu['e_Teff']),
            rng.normal(float(hu['Rstar']),float(hu['e_Rstar']),n),rng.normal(float(hu['Mstar']),float(hu['e_Mstar']),n),0.),
        ('inflated_example',float(star['teff']),150.,rs*1.10,ms,.10)]:
        cases[label]=compute(period,depth,rng.normal(temp,err,n),rr,mm,dilute)
    result=dict(epic=epic,gaia_dr4=str(gaia_id),draws=n,seed=epic,source_sha256=sha(draws),M_Ks=quant(k),duration_h=quant(d*24),
        limits=['Conditional diagnostic only. No probability of a planet is estimated.',
        'Dark, fully superimposed disk on an equally bright stellar surface. No limb-darkening or grazing correction.',
        'Circular-orbit fluxes. No extinction correction to Ks. The parallax bias magnitude sets a symmetric sensitivity range.',
        'Assumed scatter is 2.89% in stellar radius and 2% in mass in the Mann calibration.',
        'DR4 temperature scatter of 150 K is an assumption. Catalogue temperatures need independent validation for active stars.',
        'The inflated example assumes a 10% larger radius and 10% contaminating light. These are illustrative perturbations.'],
        levels=[.025,.16,.50,.84,.975],models=cases)
    folder.mkdir(exist_ok=True,parents=True)
    (folder/'stellar_sensitivity.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for k,v in cases.items():
        print(k,[round(v['quantiles'][s][2],4)for s in ['rstar','mstar','a_au','flux','rp_re','central_duration_h']],v['sensitivity_fractions'])
if __name__=='__main__':
    e=int(sys.argv[1]);fid=int(sys.argv[2])
    run(e,fid,BASE_DIR/'k2/findings/secondary'/str(e)/sys.argv[3],BASE_DIR/'reports'/('epic'+str(e)))
