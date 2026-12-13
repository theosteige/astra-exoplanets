"""Use the displacement of TOI-1449 between two Gemini North epochs.

A simple foreground/background blend cross-check, independent of the validator
implementation. Injection positions spatially uniform in a 1.0 arcsec radius
disc at the later Gemini epoch. Companion magnitudes are TESS equivalents
unless offset explicitly. No completeness correction of the Gaia counts, no
population prior for eclipsing systems, no conversion of count to FPP. Quoted
contrasts are hard-cut approximations. Positive slack weakens the constraint.
"""
from pathlib import Path
from astropy.table import Table
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from scipy.special import softmax
import numpy as np,pandas as pd
import math,json
T=356158613
U=Path('results/bright')
OUT=U/'imaging';OUT.mkdir(exist_ok=True)
V=Path('data/validation')/str(T)
FO=Path('data/focused')/str(T)/'fop'
K='2020-05-28'
G1='2020-06-08'
G2='2022-09-13'
DATES=[K,G1,G2]
def curves():
    k=np.loadtxt(next(FO.glob('*_plot.tbl')),delimiter=',',skiprows=9)
    ans=[k[:,:2]]
    for y in ['20200608','20220913']:
        a=next(FO.glob(f'*{y}-832*.dat'))
        z=np.loadtxt([l for l in a.read_text().splitlines()if not l.startswith('#')and len(l.split())==2])
        # At duplicate radii choose the shallower of the nominal curves.
        ans.append(np.array([[x,z[z[:,0]==x,1].min()]for x in np.unique(z[:,0])]))
    return ans
def local():
    h=pd.read_csv('data/gaia/dr4_356158613_125.csv.gz')
    target=h[h.source_id==2074007615247380096].iloc[0]
    x=Table.read(V/'tic.ecsv').to_pandas()
    assert str(x.ID.iloc[0])==str(T)
    x=x[(x.ID.astype(str)!=str(T))&x.Tmag.between(10.,19.)].drop_duplicates('ID').copy()
    # A realistic independent local velocity distribution. The proper
    # motion and parallax are applied to both members of each projection.
    x['dT']=x.Tmag-10.745;x['dk']=x.Kmag-8.710
    return target,x
def displacement(target):
    # East/north plane tangent to the star. Positive parallax displacement
    # is the negative geocenter position projected on that tangent plane.
    a,d=np.deg2rad([target.ra,target.dec])
    B=np.array([[-np.sin(a),np.cos(a),0.],[-np.cos(a)*np.sin(d),-np.sin(a)*np.sin(d),np.cos(d)]])
    dt=Time([s+'T09:00:00'for s in DATES],scale='utc')
    yr=(dt.tdb.jd-dt.tdb.jd[-1])/365.25
    pos=get_body_barycentric('earth',dt.tdb).xyz.to_value('au')
    fac=-B@(pos-pos[:,[-1]])
    origin=np.c_[target.pmra,target.pmdec].reshape(2,1)*yr+target.parallax*fac
    return yr,fac,origin
def linear(c,x):
    return np.interp(x,c[:,0],c[:,1],left=0.,right=0.)
def inv(c,dm):
    # Supremal unconstrained radius in the common inner annulus, allowing
    # for non-monotonic sensitivity. This bound assumes only the curve.
    xx=np.arange(0.,.951,.0001);w=linear(c,xx)
    return xx[w<=dm].max(initial=0.)
def critical(cc,sep):
    # A stationary field source at offset u in the later image must be
    # separated from the target in one of the two images by at least
    # enough that these two radial limits sum to >= the relative motion.
    mags=np.arange(3.,8.,.002);xx=np.linspace(0.,.95,9501)
    radii=[]
    for c in cc[1:]:
        y=linear(c,xx);o=np.argsort(y)
        radii.append(np.maximum.accumulate(xx[o])[np.maximum(0,np.searchsorted(y[o],mags,'right')-1)])
    return mags[np.searchsorted(np.sum(radii,axis=0),sep)]
def simulate(n=1048576,seed=412501):
    c=curves();tar,z=local();dt,pf,org=displacement(tar)
    rng=np.random.default_rng(seed)
    j=rng.integers(len(z),size=n);b=z.iloc[j]
    pm=np.array([b.pmRA.fillna(0.),b.pmDEC.fillna(0.)])
    plx=b.plx.fillna(0.).clip(lower=0.).to_numpy()
    rngs=rng.random(n)**.5;ang=rng.uniform(0.,2*np.pi,n)
    pos=rngs*np.array([np.cos(ang),np.sin(ang)])
    dis=[];limits=[]
    for i,date in enumerate(DATES):
        loc=pos+(.001*((pm*dt[i]+pf[:,i,None]*plx)-org[:,i,None]))
        r=np.linalg.norm(loc,axis=0)
        dis.append(r);limits.append(linear(c[i],r))
    mean_pm=np.median(np.hypot(pm[0],pm[1]))
    delta=np.linalg.norm(org[:,1])*.001
    a=critical(c,delta)
    print('displacement',org[:,1],delta,'critical',a,'field median motion',mean_pm,flush=True)
    meta=dict(dates=DATES,dt_year=dt.tolist(),parallax_factor=pf.tolist(),xy_mas=org.tolist(),gemini_shift=delta,critical=a,n=n,seed=seed,area=math.pi,field_pm=mean_pm)
    (OUT/'geometry.json').write_text(json.dumps(meta,indent=2))
    variants=dict(late=limits[2],two=np.maximum(limits[1],limits[2]))
    # A ΔK of ΔT+2 is deliberately unfavorable to the Keck detection.
    # K-based counts below use observed K when available instead.
    variants['joint']=np.maximum(variants['two'],limits[0]-2.)
    spacing=np.arange(2.,7.61,.05)
    post=[];rows=[];geom=[]
    dT=b.dT.to_numpy();dK=b.dk.to_numpy()
    g=pd.read_csv(V/f'{T}_gaia_background.csv')
    # Compare counts from two local fields. Both are observed star lists.
    for variant,dlim in variants.items():
        order=np.sort(dlim)
        for shift in [0.,.35,.75,1.0]:
            surv=np.searchsorted(order,spacing+shift,'right')/n
            for d,s in zip(spacing,surv):geom.append(dict(variant=variant,slack=shift,dT=d,remaining=s,area=math.pi*s))
            for dep in [1200.,1552.,1900.]:
                for eclipse in [1.,.5,.2]:
                    fmin=dep*1e-6/eclipse
                    # If unresolved, the light fraction is relative to measured
                    # target + contaminant flux, thus ΔT = −2.5 log10(f).
                    dm=-2.5*np.log10(fmin)
                    keep=(dT>0)&(dT<=dm)
                    visible=keep&(dlim<=dT+shift)
                    real=visible.copy()
                    if variant=='joint':
                        real=keep&(variants['two']<=dT+shift)&(~np.isfinite(dK)|(limits[0]<=dK+shift))
                    norm=math.pi*len(z)/(math.pi*(.067*3600.)**2)
                    dl=g.TESS.to_numpy()-10.745
                    sel=(dl<=dm)&(dl>0)
                    keep2=np.searchsorted(order,dl[sel]+shift,'right')/n
                    if variant=='joint':
                        dk=g.Ks.to_numpy()-8.71
                        # Integrate over the actual joint colors by sampling
                        # uniformly selected rows and sky positions.
                        ix=rng.choice(np.flatnonzero(sel),n)
                        keep2=((variants['two']<=dl[ix]+shift)&(limits[0]<=dk[ix]+shift))
                    norm2=math.pi*sel.sum()/(.1*3600.**2)
                    rows.append(dict(variant=variant,slack=shift,depth=dep,emax=eclipse,dTmax=dm,n_tic=np.sum(keep),base_tic=norm*np.mean(keep),
                            remain_tic=norm*np.mean(visible),remain_tic_k=norm*np.mean(real),n_gaia=sel.sum(),base_gaia=norm2,
                            remain_gaia=norm2*keep2.mean(),p_geometry=visible.sum()/keep.sum()))
            for f in sorted((U/'eclipses').glob(f'{T}_1x_pdc_blend_*.parquet')):
                a=pd.read_parquet(f)
                wt=softmax(a.logwt.to_numpy());dm=-2.5*np.log10(a.light.to_numpy())
                fraction=np.searchsorted(order,dm+shift,'right')/n
                ii=json.loads(f.with_suffix('.json').read_bytes())
                post.append(dict(variant=variant,slack=shift,branch=ii['branch'],logZ=ii['logZ'],mean_fraction=wt@fraction,log_area_ratio=np.log(max(wt@fraction,1.e-20)),
                            npos=n,seed=seed))
    pd.DataFrame(geom).to_csv(OUT/'areas.csv',index=False)
    pd.DataFrame(rows).to_csv(OUT/'field.csv',index=False)
    pd.DataFrame(post).to_csv(OUT/'blend_weight.csv',index=False)
    print(pd.DataFrame(rows).query('depth==1552 and emax==1 and slack in [0,.35,.75]')[['variant','slack','base_tic','remain_tic_k','base_gaia','remain_gaia']].to_string(index=False))
    print(pd.DataFrame(post).query('variant=="two" and slack==.35').round(5).to_string(index=False))
if __name__=='__main__':simulate()
