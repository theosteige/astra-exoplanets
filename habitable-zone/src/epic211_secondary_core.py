"""Supplemental geometric bound for same-period eclipses on EPIC 211904757.

This calculation reuses the seen K2 windows and binary trials. It makes
no claim of independent data and never alters the earlier filter or FPP.
"""
from pathlib import Path
import numpy as np, pandas as pd, json
from unittest.mock import patch
from numba import njit
import epic211_secondaries as s
D=s.B/'monotonic'
E=s.E
common=s.common
@njit
def floor(k,b,ci,vmax,f,dist):
    # For z<=1 the hidden fraction of an annulus on star 2 decreases
    # monotonically with radius. Every radial non-increasing brightness
    # distribution blocks at least the area-weighted mean. Use 0 beyond 1.
    ans=np.zeros_like(dist)
    for i in range(len(k)):
        bi,ki,v,mu=b[i],k[i],vmax[i],ci[i]
        if bi>=1.:continue
        last=0.
        for m in range(96):
            z=1.-(1.-bi)*m/96.
            block=common(z,ki)
            incr=block-last;last=block
            if incr<=0.:continue
            tau=(np.sqrt(max(0.,(1.+mu*mu)*z*z-bi*bi))-mu*bi)/((1.+mu*mu)*v)
            for j in range(dist.shape[1]):
                dt=min(E,2.*tau,tau+.5*E-dist[i,j])
                ans[i,j]+=f[i]*incr*max(dt/E-2./270.,0.)
    return ans
def counters(bound,quota):
    # Throughput scales the eclipsed star's simulated Kepler fraction.
    for key in ('double','six','raw'):
        for factor in (1.,.8,.5,.3):
            for idx,h in enumerate(s.U*24.):
                yield key,factor,h,(factor*bound[:,:,idx]>quota[key].to_numpy()).sum(axis=1)
def rings():
    # A concentrated disk is a mixture of uniform subdisks. Cross-check
    # analytic area against independent annular quadrature on real ranges.
    rng=np.random.default_rng(516397)
    err=0.;slack=1.;jump=0.
    for _ in range(1500):
        z=rng.uniform(.001,1.);k=rng.uniform(.025,1.25)
        u=(np.arange(4096)+.5)/4096
        r=k*np.sqrt(u)
        annulus=np.arccos(np.clip((r*r+z*z-1.)/(2*z*r),-1.,1.))/np.pi
        jump=max(jump,float(np.max(np.diff(annulus))))
        f=common(z,k)
        err=max(err,abs(f-np.mean(annulus)))
        for p in (0.,.1,.5,1.,3.,15.,100.):
            w=(1.-u)**p
            slack=min(slack,float(w@annulus/w.sum()-f))
    assert err<.0002 and jump<1.e-10 and slack>-.0002
    return dict(random_scenes=1500,rings=4096,max_area_error=err,max_monotonic_violation=jump,min_slack=slack)
def main():
    assert __debug__
    D.mkdir(exist_ok=True)
    # Repeat both input constructions in a temporary directory and require
    # numerical identity, including the diagnostic central cadence.
    import tempfile, shutil
    trials=[]
    with tempfile.TemporaryDirectory()as p:
        tmp=Path(p)
        shutil.copyfile(s.B/'SECONDARY.md',tmp/'SECONDARY.md')
        with patch.object(s,'B',tmp):
            tx,b=s.stamps();tw,bw=s.enlarged()
        for file in tmp.glob('*.csv'):
            assert file.read_bytes()==(s.B/file.name).read_bytes(),file.name
    assert np.min(b.crowding)>.99
    z=s.sc.samples()
    checks=dict(rings=rings(),n=len(z),geometry={},prior_plan=s.PLAN)
    for name,t,q in [('mission',tx,b),('wide',tw,bw)]:
        with patch.object(s,'lower_bound',floor):
            a,checks['geometry'][name]=s.limits(z,t)
        assert np.all(np.diff(a,axis=2)<=1.e-9)
        assert np.all(a[z.b2.to_numpy()>=1]==0.)
        trials.append((name,q,a))
    print(checks,flush=True)
    with patch.object(s,'counters',counters):
        table=s.summarize(z,trials)
    assert len(table)==17*2*3*4*3*9
    assert table.survival.between(0.,1.+1.e-11).all()
    assert not table.isna().any(axis=None)
    for key,cols,sgn in [('factor',['hours','min_campaigns'],-1),('hours',['factor','min_campaigns'],1),('min_campaigns',['factor','hours'],1)]:
        group=['case','spectra','terms','aperture','rule']+cols
        dif=table.sort_values(key).groupby(group).survival.diff().dropna()
        assert (sgn*dif>=-1.e-9).all()
    dest=D/'survival.csv.gz'
    table.to_csv(dest,index=False,compression={'method':'gzip','mtime':0})
    checks['sha256']=s.digest(dest)
    (D/'checks.json').write_text(json.dumps(checks,indent=2)+'\n')
    print(table.query("aperture=='mission' and rule=='double' and factor==.5 and hours==1. and spectra=='cons_adv_dyn' and terms=='both' and min_campaigns==2")[['case','survival','ratio','missed10']].to_string(index=False))
if __name__=='__main__':main()
