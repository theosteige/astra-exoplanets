"""Integrate background positions using empirical K2 PRF errors and actual imaging.

Compute a likelihood area in arcsec^2, not a radius or an all-or-nothing
catalog completeness. All coordinate offsets are in the tangent plane.
"""
from epic211_joint import *
from functools import lru_cache
from scipy.stats import qmc
from scipy.special import ndtri
CENTER=TOP/'k2/findings/secondary/211904757/camera'
BINS=(np.arange(240)+.5)/20
OUT=V/'field'
@lru_cache(None)
def location(mode):
    u=pd.read_csv(CENTER/'prf_injections.csv')
    i=u[(u.model.astype(str)==mode)&(u.camp==0)&(u.inject==1)]
    f=pd.read_csv(CENTER/'prf_injection_summary.csv')
    a=f[(f['mode'].astype(str)==mode)&(f.camp==0)].iloc[0]
    assert len(i)==a.n==355
    off=i[['east','north']].to_numpy(dtype=float)
    tip=np.array([a.east,a.north])
    np.testing.assert_allclose(np.median(off,axis=0),[a.median_E,a.median_N],atol=1.e-8)
    return tip,off
@lru_cache(None)
def velocity():
    h=pd.read_csv(CENTER/'gaia.csv').set_index('source_id').loc[660995883467817472]
    return h[['pmra','pmdec']].to_numpy(float)*.001
def gaussian_test():
    # Identity for a normalized Gaussian distribution at the origin.
    C=np.array([[.28,.02],[.02,.22]])
    from scipy.stats import multivariate_normal
    A=1./multivariate_normal.pdf(np.zeros(2),np.zeros(2),C)
    np.testing.assert_allclose(A,2.*np.pi*np.sqrt(np.linalg.det(C)),rtol=1.e-13)
    return A
def offsets(mode='full',bw=.18,year=2016.85,pm=.012,comoving=False,trial=16,seed=241192):
    o,x=location(mode)
    f=np.mean(np.exp(-.5*(((o-x)/bw)**2).sum(axis=1)))/(2*np.pi*bw*bw)
    rng=qmc.Sobol(5,scramble=True,seed=seed).random_base2(trial)
    sim=x[(len(x)*rng[:,0]).astype(int)]+bw*ndtri(rng[:,1:3])
    if comoving:motion=np.zeros_like(sim)
    else:motion=(year-2007.86)*(velocity()[None,:]-pm*ndtri(rng[:,3:5]))
    # If the target moves north between CFHT and K2, a fixed source
    # would have been farther north relative to it in the earlier image.
    return o-sim,motion,1./f
def area(curve,mode='full',bw=.18,delay=.5,fail=.1,trial=16,pm=.012,comoving=False,
         year=2016.85,seed=241192,blend=True):
    r,h,A=offsets(mode,bw,year,pm,comoving,trial,seed)
    out=[]
    for b in BINS:
        # Use the fainter edge for the empirical i test and the brighter
        # edge for the loss in angular response if the catalog blends light.
        k=1./(1.+10**(-.4*(b-.025)))if blend else 1.
        full=A/k**2
        if b>9. or curve is None:out.append(full);continue
        p=r/k+h
        rho=np.hypot(p[:,0],p[:,1])
        effic=(limit(1000.*rho,curve)>=b+.025+delay)
        out.append(full*(1.-(1.-fail)*np.mean(effic)))
    return np.array(out)
def compute(trial=16):
    OUT.mkdir(exist_ok=True,parents=True)
    main,old=bound_cfht()
    options={'main':{},'low_pm':dict(pm=.003),'higher_pm':dict(pm=.04),
        'thin':dict(bw=.10),'thick':dict(bw=.30),'weak_color':dict(delay=1.),'faint_i':dict(delay=1.5),
        'early':dict(year=2015.4),'late':dict(year=2018.2),'offset':dict(blend=False),
        'raw':dict(curve=None),'second':dict(seed=45217),'old':dict(curve=old),
        'comoving':dict(comoving=True),'restricted':dict(mode='2.35'),'miss25':dict(fail=.25)}
    cols={}
    for k,z in options.items():
        col=area(**{**dict(curve=main,trial=trial),**z})
        assert np.isfinite(col).all() and (col>0).all()
        cols[k]=col
    vals=pd.DataFrame(dict(delta_T=BINS,**cols))
    vals.to_csv(OUT/'effective_area.csv',index=False,float_format='%.10g')
    f=lambda x:1./(1+10**(-.4*(x-.025)))
    r0=vals.raw.to_numpy()*f(BINS)**2
    assert np.ptp(r0)<1.e-9 and np.all(vals.main<=vals.raw+1.e-10)
    print('area checks',gaussian_test(),'constant',r0[0],'replicate absolute delta',abs(vals.main-vals.second).max(),flush=True)
    print(vals.iloc[0:180:20][['delta_T','main','thin','thick','raw','old','restricted','faint_i']].round(4).to_string(index=False))
if __name__=='__main__':compute(*map(int,sys.argv[1:]))
