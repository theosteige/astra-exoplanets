"""Joint sky integrals for background transits on EPIC 211904757.

Retrospective likelihood sensitivity. It uses the eight existing K2 pixel
sets solely for displacement after profiling a common depth. CFHT and UKIRT
each enter once. Only the three background-host scenarios are changed here.
No new measurements or public data access.
"""
from functools import lru_cache
from pathlib import Path
import hashlib
import sys
import numpy as np
import pandas as pd
from scipy.stats import qmc
from scipy.special import ndtri
from scipy.interpolate import RegularGridInterpolator
import epic211_track_bank as bk
import epic211_focal as fl

ROOT=bk.ROOT
D=bk.D.parent/'field_motion'
CF=D/'cfht_sign.npz'
PM=np.array([.0482784432323149,-.09223222284471991])
T0=2017.5
EARLY=2007.857773
LATE=2016.05737
DELTA_T=np.arange(240)*.05
# The top contrast bin is open ended. Never grant imagery credit there.
K_EDGES=np.arange(1.6,5.01,.2).round(3)
SEEDS=[372980+1601*i for i in range(6)]
def verify():
    assert bk.sha(CF)=='33a3f417044b4e18b978ff9da3f9cfa15b817b8dffe2fedb64bd8b0bdde37880'
    yr,_,_,base=bk.kernels()
    z=pd.read_csv(bk.LOC/'outputs/k2_geom_likelihood_fixed_bg_2017p5_grid.csv.gz')
    p=z[['east_arcsec','north_arcsec']].to_numpy()
    h=p[:,None,:]-PM[None,None,:]*(yr[None,:,None]-T0)
    ok=np.max(abs(h),axis=(1,2))<=3.
    val=bk.measure(h[ok,:,0],h[ok,:,1])
    raw=base[0]-val[0]
    err=abs(raw-z.dchi2_raw_vs_target.to_numpy()[ok])
    peak=np.maximum(val.max(axis=1),base)
    comp=bk.loglr(val,peak,base).T
    ref=z[['logL_geom_student_t_vs_target','logL_geom_free_camp_t_vs_target']].to_numpy()[ok]
    print('Comparison to independent fixed-ICRS grid',ok.sum(),np.quantile(err,[.5,.99,1]),np.max(abs(comp-ref),axis=0),flush=True)
    assert ok.sum()==3306 and max(err)<.013 and np.max(abs(comp-ref))<.00181
    return peak

@lru_cache(None)
def ir():
    with np.load(CF) as f:
        r=f['sep'];p=f['pa'];s=f['target'];scale=f['scale']
        gain=f['transfer'].min(axis=(0,2))
    assert len(p)==72 and np.all(np.diff(p)==5.) and np.all(gain>0)
    q=s[:,:,:2]/scale[:,None,None]
    q[:,:,1]*=gain[:,None]
    q=np.concatenate([q,q[:,:1]],axis=1)
    return RegularGridInterpolator((r,np.r_[p,360.]),q,bounds_error=False,fill_value=0.)

def cf_stats(x,y):
    a=np.column_stack((np.hypot(x,y),np.degrees(np.arctan2(x,y))%360.))
    return ir()(a).T

def cf_lr(z,gain,di,width=1.,nu=4):
    # Fraction of combined i-band light, conservative vs the flux ratio.
    signal=gain/(1.+10.**(.4*di))
    return ((nu*width**2+z*z)/(nu*width**2+(z-signal)**2))**((nu+1.)/2.)

def wfcam(x,y):
    r=np.hypot(x,y)
    pa=np.degrees(np.arctan2(x,y))%360.
    # Do not extrapolate the measured grid to brighter objects in the main test.
    return np.array([fl.k_response(r,pa,np.full_like(pa,k),np.zeros_like(pa,dtype=bool))[2] for k in K_EDGES])

def location(amount,peak,kpaths):
    yrs,_,_,base=bk.kernels()
    h=amount*kpaths
    ok=np.max(abs(h),axis=(1,2))<=3.
    s=bk.measure(h[ok,:,0],h[ok,:,1])
    res=np.ones((3,len(ok)))
    res[:2,ok]=np.exp(bk.loglr(s,peak,base))
    res[2,ok]=np.exp(bk.loglr(s,peak,base,width=1.50)[0])
    return res,~ok

@lru_cache(None)
def population():
    g=pd.read_parquet(ROOT/'long211/data/gaia_dr4_field_30arcmin.parquet',
                      columns=['source_id','ra','dec','parallax','pmra','pmdec','phot_g_mean_mag'])
    target=g.loc[g.source_id.astype(str)=='660995883467817472'].iloc[0]
    np.testing.assert_allclose([target.pmra,target.pmdec],1000.*PM,atol=1.e-6)
    f=g[g.phot_g_mean_mag.between(15.,21.)].dropna(subset=['pmra','pmdec','parallax']).sort_values('source_id')
    assert len(f)==1160
    return target,f[['pmra','pmdec','parallax']].to_numpy(dtype=float)/1000.
@lru_cache(None)
def parallax():
    from astropy.coordinates import get_body_barycentric
    from astropy.time import Time
    t=Time(np.r_[bk.kernels()[0],EARLY,LATE],format='jyear',scale='tcb')
    xyz=get_body_barycentric("earth",t).xyz.to_value("au").T
    g=population()[0]
    a,d=np.deg2rad([g.ra,g.dec])
    east=np.array([-np.sin(a),np.cos(a),0.])
    north=np.array([-np.cos(a)*np.sin(d),-np.sin(a)*np.sin(d),np.cos(d)])
    return -xyz@np.column_stack((east,north))

def trajectories(seed,nexp,outer,kind):
    rng=qmc.Sobol(5,scramble=True,seed=seed).random_base2(nexp)
    r=outer*np.sqrt(rng[:,0])
    pos=r[:,None]*np.stack((np.sin(2*np.pi*rng[:,1]),np.cos(2*np.pi*rng[:,1])),axis=1)
    host,cat=population()
    bg=cat[(rng[:,2]*len(cat)).astype(int)]
    mu=bg[:,:2]-PM
    pi=np.maximum(0.,bg[:,2])-host.parallax/1000.
    if kind=='fixed':mu=-np.broadcast_to(PM,mu.shape);pi*=0
    elif kind=='normal':mu=.012*ndtri(rng[:,3:])-PM;pi*=0
    elif kind=='comoving':mu=0.*mu;pi*=0
    elif kind=='empirical':pass
    elif kind=='nopi':pi*=0.
    else:raise KeyError(kind)
    # Include the differential annual parallax for Earth-based observations.
    # The K2 phase is unknown here. Set its reference to zero and compare
    # with an Earth-phase alternative to bound the scale of the effect.
    yrs=np.r_[bk.kernels()[0],EARLY,LATE]
    p=pos[:,None,:]+mu[:,None,:]*(yrs[None,:,None]-T0)
    delta=parallax()[None,:,:]*pi[:,None,None]
    p[:,-2:]+=delta[:,-2:]
    return p[:,:8],p[:,8],p[:,9],delta[:,:8]

def compact(rng,peak,p,cp,kp,cor,tests):
    # Profiled K2 scores are smooth in h=flux_A/total. The dense 240-bin
    # evaluation below is direct, with no interpolation across contrast.
    z,gain=cf_stats(*cp.T)
    ks=np.vstack((wfcam(*kp.T),np.ones(len(z))))
    assert np.isfinite(ks).all() and (ks>0.).all()
    nom,off=location(1.,peak,p)
    ref=nom[0]
    out=[];measures=[]
    for j,d in enumerate(DELTA_T):
        w=d+.05 if j<239 else 100.
        factor=1./(1.+10.**(-.4*d))
        a,mask=location(factor,peak,p)
        u=a[0]
        if j==0:print('unscored paths',int(off.sum()),'of',len(off),flush=True)
        # Allow the package's Vis=T surrogate to overstate i flux by 0.5
        # mag. A pessimistic experiment permits a further half magnitude.
        c=cf_lr(z,gain,w+.5)
        dc=u*c
        unit=np.ones(len(z))
        req=[dc]
        if tests:
            req.extend([ref*c,u,a[1]*c,a[2]*c,u*cf_lr(z,gain,w+1.),
                        u*cf_lr(z,gain,w+.5,1.5,3),.9*dc+.1*u,
                        u*cf_lr(z,gain,w),c,location(factor,peak,p+cor)[0][0]*c])
        v=np.stack(req)
        # Full solid angle, including pi. Same-coordinate multiplication
        # inside the integral preserves geometry and color correlations.
        val=(v@ks.T)/len(z)
        out.append(val)
        measures.append([mask.mean(),c.mean(),u.mean(),ref.mean(),dc.mean(),np.max(c)])
    return np.array(out),np.array(measures)

MODE='main fixed_primary no_optical free_depth broad_position redder heavy_tail miss10 zero_offset no_k2 earth_phase'.split()
def integrate(peak,seed,nexp=14,outer=2.2,kind='empirical',tests=False):
    import time
    t=time.monotonic()
    p,cp,kp,cor=trajectories(seed,nexp,outer,kind)
    v,diag=compact(seed,peak,p,cp,kp,cor,tests)
    ns=v.shape[1]
    area=np.pi*outer**2*v
    assert (area>0.).all() and np.isfinite(area).all()
    a=diag[:,4]*np.pi*outer**2
    np.testing.assert_allclose(area[:,0,-1],a,rtol=1e-11)
    np.testing.assert_allclose(diag[:,1].max()>=1.-1.e-12,True)
    if tests:np.testing.assert_allclose(area[:,2,-1],diag[:,2]*np.pi*outer**2,rtol=1.e-10)
    print(seed,kind,outer,nexp,'effective arcsec2',a[[0,60,100,120,140,180]].round(4),
          'folded cap',diag[:,0].max(),round(time.monotonic()-t,1),'seconds',flush=True)
    return area,diag

def store(file,**data):
    if file.exists():
        with np.load(file) as f:
            assert set(data)==set(f.files)
            for k,v in data.items():np.testing.assert_allclose(f[k],v,atol=2.e-9,rtol=2.e-8)
    else:np.savez_compressed(file,**data)

def execute():
    assert __debug__
    peak=verify()
    for i,seed in enumerate(SEEDS):
        a,d=integrate(peak,seed,nexp=14,tests=True)
        store(D/f'sky_{i}.npz',area=a,diag=d,seed=seed,nexp=14,dt=DELTA_T,dk=K_EDGES)
    for kind,outer in [('fixed',2.2),('normal',2.2),('nopi',2.2),('comoving',2.2),('empirical',2.6),('empirical',3.0)]:
        a,d=integrate(peak,SEEDS[0],nexp=14,outer=outer,kind=kind)
        store(D/f'sky_{kind}_{int(10*outer)}.npz',area=a,diag=d,seed=SEEDS[0],nexp=14,dt=DELTA_T,dk=K_EDGES)
if __name__=='__main__':execute()
