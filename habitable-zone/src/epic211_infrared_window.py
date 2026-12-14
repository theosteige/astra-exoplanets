"""Feasibility test. Static studies already used these data.
Read only times, compare fixed K2 predictions and both duration margins.
This script deliberately does not read infrared fluxes, images or positions.
"""
from pathlib import Path
import sys,hashlib,json
import pandas as pd
import numpy as np
from astropy.time import Time
from astropy.coordinates import get_body_barycentric,SkyCoord
from astropy.constants import c
from astropy import units as u
from epic211_archive import RA,DEC,profile,TOP,K2,R,sha,put,emit,now
DIR=R/'infrared'
clock={'candidate':K2/'joint/posterior.csv','comparison':K2/'old_dip/three/stress_posterior.csv'}
archive={'wise':TOP/'wise211/data/target_l1b_all_epochs.parquet','spherex':TOP/'spxl2/data/target_cutouts.npz'}
DUR={'wise':8.8,'spherex':112.}
LOCK=DIR/'forecast.json'
files=[Path(__file__).resolve(),DIR/'PLAN.md',TOP/'src/epic211_archive.py',*clock.values(),*archive.values()]
def state():
    pos={}
    for name,p in clock.items():
        a=pd.read_csv(p,float_precision='round_trip').iloc[:,:5].to_numpy()
        assert a.shape==(4096,5)
        assert np.isfinite(a).all()and (a[:,2:]>0).all()
        pos[name]=dict(medians=np.median(a,axis=0).tolist(),sd=np.std(a,axis=0).tolist())
    return dict(catalog_direction=[RA,DEC],exposure_seconds=DUR,posterior=pos,
        inputs={str(p.relative_to(TOP)):sha(p)for p in files})
def register():
    s=state()
    assert not LOCK.exists()
    put(LOCK,emit(dict(utc=now(),**s)))
    put(LOCK.with_suffix('.sha256'),(sha(LOCK)+'  forecast.json\n').encode())
    print(sha(LOCK),flush=True)
def verify():
    h=sha(LOCK)
    assert h==LOCK.with_suffix('.sha256').read_text().split()[0]
    x=json.loads(LOCK.read_bytes());x.pop('utc')
    assert x==state()
    return h
def calendar(tag):
    if tag=='wise':
        m=pd.read_parquet(archive[tag],columns=['mjd']).mjd.to_numpy(float)
    else:
        with np.load(archive[tag],allow_pickle=False)as z:m=z['mjd_avg'].astype(float)
    assert m.ndim==1 and np.isfinite(m).all() and m.min()>54500 and m.max()<61500
    t=Time(m,format='mjd',scale='utc')
    r=get_body_barycentric('earth',t,ephemeris='builtin').xyz
    v=SkyCoord(RA,DEC,unit='deg').icrs.cartesian.xyz.value
    delay=(v@r/c).to_value(u.day)
    assert abs(delay).max()<.006
    return m,t.tdb.jd-2454833.+delay
def measure(t,ex,posterior):
    epoch,period,dur,ing,depth=posterior.T
    k=np.rint((t-np.median(epoch))/np.median(period)).astype(int)
    offset=t[:,None]-epoch-k[:,None]*period
    assert (np.abs(offset)<.51*period).all()
    prob=profile(offset/dur,ex/dur,ing)
    assert np.isfinite(prob).all()and (prob>=0).all()and (prob<=1.).all()
    # A conservative ephemeris and time-stamp window for feasibility only.
    any_contact=np.abs(offset)<=.5*(dur+ex)
    relaxed=np.abs(offset)<=.5*(dur+ex)+2./1440.
    wide=np.abs(offset)<=dur+.5*ex+1./24.
    return pd.DataFrame(dict(index=np.arange(len(t)),bkjd=t,cycle=k,
        minutes=np.median(offset,axis=1)*1440,prob=any_contact.mean(1),plus2=relaxed.mean(1),
        broad=wide.mean(1),shape=prob.mean(1),nominal_loss_ppm=(prob*depth).mean(1))),prob
def evaluate():
    digest=verify()
    frames=[];rows=[]
    for tag in archive:
        m,t=calendar(tag);ex=DUR[tag]/86400.
        for name,p in clock.items():
            model=pd.read_csv(p,float_precision='round_trip').iloc[:,:5].to_numpy()
            a,z=measure(t,ex,model)
            a['archive']=tag;a['model']=name;a['mjd_utc']=m
            # Same-time colors share the transit. Report distinct time windows.
            s=a[a.plus2>=.01].sort_values('bkjd')
            d=dict(archive=tag,model=name,n=len(t),nearest_min=float(a.minutes.abs().min()),
                n_overlap=int((a.prob>=.01).sum()),n_padded=len(s),
                n_distinct=int(1+(np.diff(s.bkjd)>120./86400.).sum())if len(s)else 0,
                cycles=sorted(map(int,s.cycle.unique())),n_broad=int((a.broad>=.01).sum()),
                peak=float(a.prob.max()),peak_loss_ppm=float(a.nominal_loss_ppm.max()),
                p_any=float((z.max(axis=0)>1.e-8).mean()),effective=float(np.linalg.norm(a['shape'])))
            rows.append(d);frames.append(a)
            print(tag,name,len(t),round(d['nearest_min'],2),len(s),d['n_broad'],round(d['peak'],4))
    for name,p in clock.items():
        model=pd.read_csv(p,float_precision='round_trip').iloc[:,:5].to_numpy()
        a=np.median(model,axis=0)
        probe=np.array([a[0]-2*a[2],a[0],a[0]+2*a[2]])
        tab,z=measure(probe,8.8/86400.,model)
        assert min(tab.prob.loc[[1]])>.95 and max(tab.prob.loc[[0,2]])<.01
        b=tab['shape'].to_numpy()
        for sign in [-1.,1.]:
            flux=1.-sign*.001*b
            coef=(b@(1.-flux))/(b@b)
            assert abs(coef-sign*.001)<1.e-12
    put(DIR/'windows.csv',pd.concat(frames).to_csv(index=False,float_format='%.13g').encode())
    put(DIR/'coverage.json',emit(dict(lock=digest,windows_sha256=sha(DIR/'windows.csv'),results=rows)))
if __name__=='__main__':
    assert __debug__
    {'lock':register,'verify':verify,'evaluate':evaluate}[sys.argv[1]]()
