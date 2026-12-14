"""Inject orbiting companions with Gaia's actual scan direction and sampling.

Independent variable grid, *not* posterior samples. The same orbit is
propagated to each AF window and the earlier CFHT exposure. A companion
cannot be rejected by an undersampled assumed phase, or by taking two
independent copies of the same Gaia photons. Only the Gaia shape and
astrometric passes are performed here. Priors enter downstream.
"""
import sys,os
from pathlib import Path
from epic211_recovery import *
from epic211_windows import ACQ
sys.path.insert(0,str(TOP/'astrom211'))
from run_exclusion import load_mamajek_mlr,solve_kepler_batch,ProjectedLikelihoodEngine
from scipy.stats import qmc
from scipy.special import ndtr
from scipy.interpolate import PchipInterpolator
import pyarrow.parquet as pq
MOTION_SHA='adbd071559449e50e7ba49c50c936b85dc5fa585418337b4e4991ecddd0d330d'
M1=.323295;PLX=12.59034067
TREF=2017.50
MOTION=OUT/'orbits'
WORKING=ACQ/'motion'
NEXP=17
SEED=4761251
def shafile(p):
    with p.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def prepare():
    verify()
    assert shafile(OUT/'motion.md')==MOTION_SHA
    WORKING.mkdir(exist_ok=True,parents=True)
    MOTION.mkdir(exist_ok=True,parents=True)
    d,g,arr=targetset('target','full')
    dat=setup(d,g,arr,'full')
    ccd=dat[0]
    tr=pd.read_csv(TOP/'astrom211/results/target_transits.csv')
    assert len(tr)==47 and len(ccd)==404
    idx=tr.set_index('transit_id').index.get_indexer(ccd['tid'])
    assert set(idx)==set(range(47))
    assert np.max(abs(np.sin(np.deg2rad(ccd['psi'].astype(float)))-tr.sin_psi.to_numpy()[idx]))<.001
    assert np.max(abs(np.cos(np.deg2rad(ccd['psi'].astype(float)))-tr.cos_psi.to_numpy()[idx]))<.001
    return tr,dat,idx
def calib():
    _,g=load_mamajek_mlr(TOP/'astrom211/data/mamajek_mlr.txt')
    return g
def population(nexp=NEXP,seed=SEED):
    r=qmc.Sobol(d=7,scramble=True,seed=seed).random_base2(nexp)
    a=.15*(4500./.15)**r[:,0]
    m2=.10+(M1-.10)*r[:,1]
    q=m2/M1
    e=.9*r[:,2]
    inc=2*r[:,3]-1.
    w,om,l0=2*np.pi*r[:,4:].T
    mg=calib()
    dg=mg(np.log10(m2))-mg(np.log10(M1))
    # Photometry conserving alternative at fixed mass ratio. Use the same
    # luminosity zero point for the single and blended system.
    low=np.full(len(a),.16); high=np.full(len(a),M1)
    for k in range(25):
        m=(low+high)*.5
        r1=10**(-.4*(mg(np.log10(m))-mg(np.log10(M1))))
        r2=10**(-.4*(mg(np.log10(q*m))-mg(np.log10(M1))))
        low=np.where(r1+r2>1.,low,m);high=np.where(r1+r2>1.,m,high)
    dm=mg(np.log10(q*m))-mg(np.log10(m))
    # Relative difference scales with contrast so that twins stay twins.
    assert np.all((dg>0)&(dm>0)&(dm<7.))
    return pd.DataFrame(dict(i=np.arange(len(a)),a=a,m2=m2,q=q,e=e,cosi=inc,w=w,om=om,l0=l0,
        p=np.sqrt(a**3/(M1+m2)),dg=dg,blend_m1=m,blend_dg=dm,blend_p=np.sqrt(a**3/(m*(1+q)))))
def xy(pop,years,blend=False):
    # East and north of secondary relative to primary, in mas.
    def col(k):return pop[k].to_numpy()[:,None]
    P=col('blend_p' if blend else 'p')
    e=col('e'); u=col('l0')+(2*np.pi/P)*years[None,:]
    E=solve_kepler_batch(u,e)
    x=col('a')*PLX*(np.cos(E)-e)
    y=col('a')*PLX*np.sqrt(1.-e*e)*np.sin(E)
    X=x*np.cos(col('w'))-y*np.sin(col('w'))
    Y=(x*np.sin(col('w'))+y*np.cos(col('w')))*col('cosi')
    east=X*np.sin(col('om'))+Y*np.cos(col('om'))
    north=X*np.cos(col('om'))-Y*np.sin(col('om'))
    return east,north
def astrom(data,en,tr,east,north,dm):
    z=east*en.sin_psi+en.cos_psi*north
    l=10**(-.4*dm)
    q=data.q.to_numpy()
    f=q/(1.+q)-l/(1.+l)
    # Retain unresolved-photocenter blindness out to wide radii. Near
    # cancellation this is conservative vs use of primary-only reflex.
    dw=z*f[:,None]*en.inv_e[None,:]
    dw-= (dw@en.Q0)@en.Q0.T
    amp=np.sum(dw*dw,axis=1);cov=dw@en.rw
    # Permit either choice of node even though projected signs are fixed.
    return amp-2*abs(cov),amp
def catalog(nexp=NEXP,seed=SEED):
    tr,dat,idx=prepare()
    g=population(nexp,seed)
    en=ProjectedLikelihoodEngine(tr,tr.err_cal_mas.to_numpy())
    hi=ProjectedLikelihoodEngine(tr,tr.err_p90_mas.to_numpy())
    assert abs(en.chi2_null-40.17)<.05
    yrs=np.r_[tr.t_yr.to_numpy(),2007.86-TREF,2016.059-TREF]
    out=[]
    for lo in range(0,len(g),2048):
        h=g.iloc[lo:lo+2048].copy()
        for blend,prefix in [(False,''),(True,'b_')]:
            a,b=xy(h,yrs,blend)
            rho=np.hypot(a,b)
            h[prefix+'r2007']=rho[:,-2];h[prefix+'r2016']=rho[:,-1]
            h[prefix+'rmin']=np.min(rho[:,:-2],axis=1);h[prefix+'rmax']=np.max(rho[:,:-2],axis=1)
            h[prefix+'rmed']=np.median(rho[:,:-2],axis=1)
            dm=h['blend_dg'if blend else 'dg'].to_numpy()
            for m,tag,engine in [(dm,'nominal',en),(.85*dm,'bright',hi),(1.15*dm,'faint',hi),(dm,'p90',hi)]:
                y,ncp=astrom(h,engine,tr,a[:,:-2],b[:,:-2],m)
                h[prefix+'dchi_'+tag]=y
                if tag=='nominal':h[prefix+'power']=ncp
        out.append(h)
    g=pd.concat(out,ignore_index=True)
    c=[k for k in g if 'dchi_'in k]
    g['best_astro']=g[c].min(axis=1)
    # Retain all combinations for assessment. Limit expensive image generation
    # to cases where astrometry alone cannot rule out both nodes in all tests.
    g['need_af']=(g.best_astro<36.)&(g[['rmin','b_rmin']].min(axis=1)<740.)
    g.to_parquet(WORKING/f'sample_{nexp}_{seed}.parquet',index=False,compression='zstd')
    print('Orbits',len(g),'AF needed',g.need_af.sum(),'astro power',en.chi2_null,flush=True)
    print(g.groupby(pd.cut(g.a,[.15,1,2,3,5,10,15,25,40,65,100,175,300,4500]),observed=True).agg(n=('a','size'),af=('need_af','sum'),dchi50=('best_astro','median')).round(2).to_string())
    return g
def measure(cfg,nexp=NEXP,seed=SEED,mod=1,slot=0):
    assert cfg in ('base','weak','blend','negative')
    tr,dat,idx=prepare()
    p=WORKING/f'sample_{nexp}_{seed}.parquet'
    g=pd.read_parquet(p)
    j=population(nexp,seed)
    assert g[j.columns].equals(j)
    mask=g.need_af&(g.i%mod==slot)
    if cfg=='negative':mask&=(g.i%16==0)
    g=g[mask].reset_index(drop=True)
    blend=cfg=='blend'
    if cfg=='weak':
        d,gs,arr=targetset('target','full')
        dat=setup(d,gs,arr,cc=1.25)
    s=primary(dat)
    yr=tr.t_yr.to_numpy()
    sign=-1 if cfg=='negative' else 1
    extra='center'if blend else 'color' if cfg=='weak' else 'base'
    trk=WORKING/f'paths_{cfg}_{nexp}_{seed}_{mod}_{slot}'
    trk.mkdir(exist_ok=True)
    start=time.time()
    for k in range(0,len(g),256):
        sub=g.iloc[k:k+256]
        outf=trk/f'{k:06}.parquet'
        if outf.exists():
            old=pd.read_parquet(outf)
            assert np.array_equal(old.i.to_numpy(),sub.i.to_numpy());continue
        a,b=xy(sub,yr,blend)
        rho=np.hypot(a,b)[:,idx]
        angle=np.degrees(np.arctan2(a,b))[:,idx]
        # For a true orbit use the exact direction for likelihood evaluation,
        # and test a 2.5 degree displacement for the recovery diagnostic.
        dm=sub['blend_dg' if blend else 'dg'].to_numpy()
        if cfg=='weak':dm=dm*1.15
        rows=[]
        for j,i in enumerate(sub.i):
            r,ang=rho[j],angle[j]
            val,ze,zl,_=direction(s,r,ang)
            ratio=sign*10**(-.4*dm[j])
            rng=np.random.default_rng(SEED+int(i))if cfg=='weak'else None
            ss=inject(dat,s,r,ang,ratio,extra,rng)
            z,z0,z1,measured=direction(ss,r,ang-2.5)
            rows.append([i,val,ze,zl,sign*z,sign*z0,sign*z1,measured])
        d=pd.DataFrame(rows,columns='i data first last inject early late fit'.split())
        assert np.isfinite(d).all().all()
        tmp=outf.with_suffix('.tmp');d.to_parquet(tmp,compression='zstd',index=False);tmp.replace(outf)
        if k%2048==0:print(cfg,k+len(sub),len(g),round(time.time()-start,1),flush=True)
    out=pd.concat([pd.read_parquet(f)for f in sorted(trk.glob('*.parquet'))],ignore_index=True)
    assert np.array_equal(out.i.to_numpy(),g.i.to_numpy())
    out.to_parquet(trk.with_suffix('.parquet'),index=False,compression='zstd')
    print(cfg,'complete',len(out),(out['inject']>30).mean(),out['data'].max(),time.time()-start,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='catalog':catalog(*map(int,sys.argv[2:]))
    else:measure(sys.argv[1],*map(int,sys.argv[2:]))

