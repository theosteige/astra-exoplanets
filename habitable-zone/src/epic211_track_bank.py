"""Decompose the locked K2 difference-image localization into eight sky kernels.

The joint depth is profiled, as in loc211. Each of eight contributions to
the numerator and denominator must be evaluated at its own orbital position.
No search or fitting of new data. Rerun --build in a workspace containing
the five MAST files listed in loc211/INPUT_SHA256.txt.
"""
from functools import lru_cache
from pathlib import Path
import argparse,hashlib,json,sys
import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates, spline_filter
from astropy.time import Time

ROOT=Path(__file__).resolve().parents[1]
LOC=ROOT/'loc211'
D=ROOT/'reports/epic211904757/validation/track'
P=D/'per_event.npz'
LOCK='bde62b861f5418a00fcd76bcbcd7857f1a985226c1d40c58dedc6bc2a9ab7209'
REF='a8862144671432f3285ed6e7cac2972510d2c285c8bd4164022d8dd1747eb41d'
def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()

def model():
    p=LOC/'PIPELINE_LOCK.json'
    assert sha(p)==LOCK
    a=json.loads(p.read_bytes())
    assert a['primary_method']=='M5_JOINT_ST_HYBRID'
    return a

def scores(v):
    # Leading dimension is event, final dimension is (B,A). Constrain dimming.
    def calc(a):
        b,den=np.sum(a,axis=0).T
        assert np.all(den>0)
        return np.maximum(0.,b)**2/den
    whole=calc(v)
    separate=calc(v[:3])+calc(v[3:6])+calc(v[6:])
    return np.array([whole,separate])

def loglr(s,best,base,width=1.):
    info=model()['calibration']['M5_JOINT_ST_HYBRID']
    k=info['student_t_kappa']*width**2
    nu=info['student_t_nu']
    d=np.maximum(best[:,None]-s,0.)
    return -(.5*nu+1.)*(np.log1p(d/(nu*k))-np.log1p((best-base)[:,None]/(nu*k)))

def reference():
    p=LOC/'outputs/k2_geom_likelihood_comoving_grid.csv.gz'
    assert sha(p)==REF
    tab=pd.read_csv(p)
    assert len(tab)==61**2
    return tab

def extract(workspace):
    source=workspace.resolve()/'loc211'
    for name in ['PIPELINE_LOCK.json','INPUT_SHA256.txt','src/loc_engine.py','src/k2_data.py']:
        assert sha(source/name)==sha(LOC/name),name
    sys.path.insert(0,str(source/'src'))
    from k2_data import ALL_EVENTS,load_all_campaigns
    from loc_engine import spatial_template,build_campaign_calibration,extract_event
    for line in (LOC/'INPUT_SHA256.txt').read_text().splitlines():
        h,file=line.split()
        assert sha(source/file)==h,file
    cfg=model()
    hp={k:v for k,v in cfg['hyperparameters'].items() if k!='expected_sign'}
    method=cfg['primary_method']
    images=load_all_campaigns(allow_unblind=True,lock_file=LOC/'PIPELINE_LOCK.json')
    cal={c:build_campaign_calibration(im)for c,im in images.items()}
    ev=[extract_event(images[c],cal[c],tc,cycle=j,**hp) for c,j,tc in ALL_EVENTS]
    assert [j for c,j,tc in ALL_EVENTS]==[0,1,2,36,37,38,42,43]
    assert all(x is not None for x in ev)
    years=Time([tc+2454833. for c,j,tc in ALL_EVENTS],format='jd',scale='tdb').tcb.jyear
    def exact(pos):
        out=[]
        for event in ev:
            u=spatial_template(event,pos,method)@event.U_s
            b=u@event.d_eff[method]
            a=np.einsum('ij,ij->i',u,u@event.P_eff[method])
            out.append(np.column_stack([b,a]))
        return np.stack(out)
    xy=reference()[['east_arcsec','north_arcsec']].to_numpy()
    # Extend splines by two cells at the edges without using extrapolated
    # likelihoods. The ±3 arcsec reference remains the usable rectangle.
    ax=np.arange(-32,33)/10.
    pos=np.stack(np.meshgrid(ax,ax),axis=-1).reshape(-1,2)
    q=exact(pos).reshape(8,len(ax),len(ax),2)
    np.testing.assert_allclose(xy,pos.reshape(65,65,2)[2:-2,2:-2].reshape(-1,2))
    pts=np.random.default_rng(1904757).uniform(-3.,3.,(500,2))
    test=exact(pts)
    # Rounding insignificant sub-ulp changes is unnecessary within a platform.
    out=dict(q=q,pts=pts,measured=test,years=years)
    if P.exists():
        with np.load(P)as f:
            for k,v in out.items():np.testing.assert_allclose(v,f[k],rtol=5e-10,atol=1e-8)
    else:
        D.mkdir(exist_ok=True,parents=True)
        np.savez_compressed(P,**out)

@lru_cache(None)
def kernels():
    with np.load(P)as f:
        q=f['q']
        t=f['years']
    assert q.shape==(8,65,65,2)
    s=scores(q[:,2:-2,2:-2].reshape(8,-1,2))
    best=s.max(axis=1)
    base=s[:,len(s[0])//2]
    assert np.all(best>=base)
    coeff=np.array([[spline_filter(e[:,:,i],order=3) for i in range(2)]for e in q])
    return t,coeff,best,base

def measure(E,N):
    """Positions in arcsec, (ntrial,nevent). Return uncalibrated summed scores."""
    t,coeff,_,_=kernels()
    assert E.shape==N.shape and E.shape[1]==len(t)
    assert np.isfinite(E).all() and np.isfinite(N).all()
    assert np.max(np.abs(E),initial=0.)<=3. and np.max(np.abs(N),initial=0.)<=3.
    v=np.empty((len(t),len(E),2))
    for j,c in enumerate(coeff):
        arg=np.stack([32+10.*N[:,j],32+10.*E[:,j]])
        for k in (0,1):
            v[j,:,k]=map_coordinates(c[k],arg,order=3,prefilter=False,mode='mirror')
    return scores(v)

def check():
    t,_,best,base=kernels()
    ref=reference()
    def repeat(p):return np.tile(p,(8,1)).T
    s=measure(repeat(ref.east_arcsec),repeat(ref.north_arcsec))
    u=loglr(s,best,base)
    np.testing.assert_allclose(base[0]-s[0],ref.dchi2_raw_vs_target,atol=5.1e-7)
    np.testing.assert_allclose(u[0],ref.logL_geom_student_t_vs_target,atol=5.1e-7)
    np.testing.assert_allclose(u[1],ref.logL_geom_free_camp_t_vs_target,atol=5.1e-7)
    with np.load(P)as f:
        pts=f['pts']
        truth=loglr(scores(f['measured']),best,base)
    s2=measure(repeat(pts[:,0]),repeat(pts[:,1]))
    error=np.abs(loglr(s2,best,base)-truth)
    print('Reference grid',len(ref),'nodes and 500 off-grid checks. |log LR error| at median, 99%, maximum',np.quantile(error,[.5,.99,1.]))
    print('Kernel SHA-256',sha(P))
    assert np.max(error)<.005
    return error
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--build',action='store_true')
    if not __debug__:raise RuntimeError('Assertions required')
    ap.add_argument('--workspace',type=Path,default=ROOT)
    args=ap.parse_args()
    if args.build:extract(args.workspace)
    check()

