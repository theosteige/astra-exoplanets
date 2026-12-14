"""Same extraction on registered 7×7 stamps and center crops of old controls."""
from types import SimpleNamespace
import numpy as np
from astropy import constants,units
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from imaged_kernel import prepare,template,profile,combine,width,phase,STEP,WIDTHS,CAD
from search import mad
from fill_access import roster,science,k2,known_tglc,control_pixels


def bk_time(t,corr,ra,de):
    # Restore spacecraft times, then approximate target-direction TDB time
    # using a geocentric light path as in the earlier discovery products.
    tm=t-corr
    ref=np.arange(np.nanmin(tm)-1.,np.nanmax(tm)+1.,.09)
    pos=get_body_barycentric('earth',Time(ref+2457000.,format='jd',scale='tdb')).xyz
    a,b=np.radians([ra,de])
    u=np.array([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)])
    return tm+np.interp(tm,ref,u@(pos/constants.c).to_value(units.day))+2167.


def ppm(y):
    scale=np.median(y)
    if not np.isfinite(scale)or scale<=0.:return np.full(y.shape,np.nan)
    return (y/scale-1.)*1.e6


def tglc(a,sector):
    t=a['t'].astype(float)+2167.
    y=a['a'].astype(float);z=a['p'].astype(float)
    dt=(30. if sector<27 else 10.)/1440.
    good=np.isfinite(t)&np.isfinite(y)&np.isfinite(z)&(a['f']==0)
    t=t[good];y=y[good];z=z[good]
    assert np.all(np.diff(t)>0.)
    return dict(time=t,cad=dt,main=ppm(y),alternate=ppm(z),raw=len(a),clean=len(t),removed=0,
                sector=sector,method='TGLC')


def aperture(x,y,r):
    z=(np.arange(15)+.5)/15.-.5
    return np.mean((x[:,None,None]+z[None,:,None])**2+(y[:,None,None]+z[None,None,:])**2<r**2,axis=(1,2))


def pixels(a,m):
    dt=m['cadence_days']
    group=3 if m['sector']==91 else 1
    assert abs(dt*group-10./1440.)<.00002
    raw=a['TIME']
    good=(a['QUALITY']==0)&np.isfinite(raw)&np.isfinite(a['TIMECORR'])
    good&=np.isfinite(a['FLUX']).all(axis=(1,2))
    t=bk_time(raw[good],a['TIMECORR'][good],m['ra'],m['dec'])
    image=a['FLUX'][good].astype(float).reshape(len(t),-1)
    # Estimate the constant sky on a median image, then fit a separate
    # affine residual sky at each exposure with fixed outer-pixel support.
    yy,xx=np.indices((7,7))
    x=xx.ravel()-m['col_stamp'];y=yy.ravel()-m['row_stamp']
    radius=np.hypot(x,y)
    outer=radius>=2.70
    baseline=np.median(image,axis=0)
    sky=np.median(baseline[outer])
    limit=max(1.e-8,3.5*mad(baseline[outer]))
    outer&=abs(baseline-sky)<limit
    if sum(outer)<9:outer=radius>=2.70
    design=np.column_stack([np.ones_like(x),x,y])
    field=design[outer]
    diff=image[:,outer]-baseline[outer]
    z=np.median(diff,axis=1)[:,None]
    clip=np.maximum(.1,4.5*1.4826*np.median(abs(diff-z),axis=1)[:,None])
    plane=(z+np.clip(diff-z,-clip,clip))@np.linalg.pinv(field).T
    corrected=image-sky-plane@design.T
    light=np.column_stack([corrected@aperture(x,y,r)for r in (1.27,1.86)])
    # Reject exceptional background excursions on outer pixels only.
    scatter=1.4826*np.median(abs(diff-plane@field.T),axis=1)
    valid=(scatter<np.median(scatter)+7.*max(mad(scatter),1.e-5))
    valid&=abs(plane[:,0]-np.median(plane[:,0]))<8.*max(1.e-5,mad(plane[:,0]))
    assert np.all(np.diff(t)>0.)
    clock=np.rint((raw[good]-raw[good][0])/dt).astype(int)
    assert np.all(np.diff(clock)>0)
    label=clock[valid]//group
    total=np.bincount(label);ok=total>=(2 if group==3 else 1)
    def aggregate(vector):return np.bincount(label,weights=vector[valid])[ok]/total[ok]
    bt=aggregate(t);y0=aggregate(light[:,0]);y1=aggregate(light[:,1])
    return dict(time=bt,cad=dt*group,main=ppm(y0),alternate=ppm(y1),raw=len(raw),clean=len(t),
             removed=int(sum(~valid)),sector=m['sector'],method='TESSCut',sky=float(sky),
             rate=float(np.median(y0)),rate_alt=float(np.median(y1)),cx=m['col_stamp'],cy=m['row_stamp'])


def observations(r):
    old,reset=k2(r.epic)
    v=roster()[1]
    products=[]
    for z in v[v.epic==r.epic].itertuples():
        raw,info=science(z.tid,z.sector)
        products.append(tglc(raw,z.sector)if z.method=='TGLC'else pixels(raw,info))
    return old,reset,products


def clean(u,inj=None,sec=0):
    t,y,dt=u
    if inj is not None:
        p,e,d,a=inj
        y=y-(1.+y*1.e-6)*a*template(t,p,e,d,dt)
    if not np.isfinite(y).any():return
    s=prepare(t,y,dt)
    if s is not None:s.sec=sec
    return s


def groups(products,method='main',inj=None):
    a=[clean((v['time'],v[method],v['cad']),inj,v['sector'])for v in products]
    return [s for s in a if s is not None]


def block(r,parts):
    if not parts:return
    if len(parts)==1:return parts[0]
    # Filter each visit with its own period-independent cadence and local
    # noise, then align the profiles on one grid for integer-cycle folding.
    t=np.concatenate([q.t for q in parts]);assert np.all(np.diff(t)>0.)
    block=SimpleNamespace(t=t,cad=min(q.cad for q in parts),cache={})
    for scale in WIDTHS:
        d=max(1.5*CAD,scale*width(r,r.prg))
        h,mid=combine(parts,d)
        assert abs(mid-(t[0]+.5*STEP*(len(h)-1)))<1.e-8
        block.cache[d]=np.ascontiguousarray(h)
    return block
