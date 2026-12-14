"""Response extraction adapted from ext_measure for arbitrary 13 or 15 pixel scenes.

No ephemeris is an input. The control loader accepts only seven previously
spent TESSCut stamps. The reserve loader lives in frontier_release.
"""
import io,json,sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import least_squares
from astropy.io import fits
from astropy.wcs import WCS
from frontier_scenes import HERE,C,write,controls,xp,hashf
from ext_tess_pixels import propagate,response

def dev(z,axis=None):
    return 1.4826022185*np.nanmedian(abs(z-np.nanmedian(z,axis=axis,keepdims=True)),axis=axis)
def stars(r,x,wcs,table):
    ra,de=propagate(table,r['midpoint'])
    a,b=wcs.world_to_pixel_values(ra,de)
    color=table.bp_rp.fillna(1.7).clip(-.1,4.8).to_numpy()
    mt=table.phot_g_mean_mag.fillna(25.).to_numpy()+.0324473-.633923*color+.0891337*color**2-.00522555*color**3
    mt[0]=x['mag']
    order=np.argsort(mt)
    sel=[0]
    for i in order:
        if i==0 or mt[i]>mt[0]+4.8 or len(sel)>=18:continue
        if np.hypot(a[i]-a[0],b[i]-b[0])>6.6:continue
        if min(np.hypot(a[i]-a[sel],b[i]-b[sel]))<.62:continue
        sel.append(i)
    src=table.source_id.to_numpy()[sel]
    return src,a[sel],b[sel],mt[sel]
def extract_scene(r,x,receipt,v,wcs,table,manifest):
    sec=r['sector']
    psf,_=response(r,manifest)
    src,X,Y,mag=stars(r,x,wcs,table)
    BOX=v["FLUX"].shape[1]
    assert BOX in [13,15] and abs(X[0]-(BOX-1)/2)<1.51 and abs(Y[0]-(BOX-1)/2)<1.51
    yy,xx=np.indices((BOX,BOX),dtype=float)
    R=np.hypot(xx-X[0],yy-Y[0])
    sub=R<5.48
    dx=xx[sub]-X[0];dy=yy[sub]-Y[0]
    exp=receipt['cadence_days'];t=v['epoch']
    pixel=v['FLUX'][:,sub].astype('d')
    usable=(v['QUALITY']==0)&np.isfinite(t)&np.isfinite(pixel).all(axis=1)
    if usable.sum()<300:raise ValueError('Coverage')
    pref=np.median(pixel[usable],axis=0)
    pairs=usable[1:]&usable[:-1]&(np.diff(t)<1.8*exp)
    dv=np.diff(pixel,axis=0)[pairs]
    w=dev(dv,axis=0)/np.sqrt(2.)
    w=np.maximum(w,.76*np.nanmedian(w[w>0.]))
    def model(u,v):
        return np.asarray([psf(xx[sub]-a-u,yy[sub]-b-v)for a,b in zip(X,Y)]).T
    def weighted(A):
        return np.linalg.pinv(A/w[:,None],rcond=2.e-6)/w[None,:]
    sky=np.column_stack((np.ones_like(dx),dx,dy,dx*dx,dy*dy,dx*dy))
    def objective(theta):
        A=np.column_stack([model(*theta),sky])
        h=weighted(A)@pref
        return np.r_[(A@h-pref)/w,theta/.12]
    fit=least_squares(objective,[0.,0.],bounds=(-.54,.54),loss='soft_l1',f_scale=1.5)
    a,b=fit.x;P=model(a,b)
    A=np.column_stack((P,sky));G=weighted(A)
    ref=G@pref;N=len(src);z=ref[:N]
    # Shape derivatives form one shared scene motion. The weights are
    # independent of transit epochs, local depths and target light-curve fits.
    amp=np.clip(z,0.,np.inf)
    h=.012
    du=(model(a+h,b)-model(a-h,b))@amp/(2*h)
    dv=(model(a,b+h)-model(a,b-h))@amp/(2*h)
    scale=max(1.,np.hypot(du,dv).max())
    B=np.column_stack((A,du/scale,dv/scale))
    G2=weighted(B)
    coeff=pixel@G2.T;simple=pixel@G[0]
    # Integer-pixel aperture, robust constant background outside 3.5 pixels.
    dist=np.hypot(dx-a,dy-b);ap=dist<=1.55
    bg=(dist>3.55)&(dist<5.36)
    if N>1:bg&=np.min(np.hypot((xx[sub]-a)[:,None]-X[1:],(yy[sub]-b)[:,None]-Y[1:]),axis=1)>1.48
    if bg.sum()<9:bg=dist>=3.70
    y=pixel[:,ap].sum(axis=1)-ap.sum()*np.median(pixel[:,bg],axis=1)
    background=coeff[:,N];gx=coeff[:,N+1];gy=coeff[:,N+2]
    # Sky and motion diagnostics only. Whole-frame quality is the sole
    # spacecraft screen, with no cut on the direction of stellar changes.
    baselines=np.array([np.median(z[usable])for z in [coeff[:,0],simple,y]])
    expected=10.**((20.44-mag[0])*.4)
    if not np.isfinite(baselines).all() or min(baselines[:2])<=0.:raise ValueError('invalid response')
    factor=ap@P[:,0]
    if factor<.05 or np.max(np.abs(G2[0]@P-np.eye(len(src))[0]))>1.e-4:raise ValueError('invalid projection')
    dates=t[usable]
    assert np.all(np.diff(dates)>0.)
    extract=dict(t=dates,prf=coeff[usable,0]/baselines[0],static=simple[usable]/baselines[1],
          small=1.+(y[usable]-baselines[2])/(baselines[0]*factor),raw_ap=y[usable],sky=background[usable],
          slope_x=gx[usable],slope_y=gy[usable],motion_x=coeff[usable,-2]/scale,motion_y=coeff[usable,-1]/scale,
          index=np.flatnonzero(usable),cadence=v['CADENCENO'][usable],exp=np.full_like(dates,exp))
    for i in range(1,min(N,4)):extract['neighbor_'+str(src[i])]=coeff[usable,i]
    noise={n:round(float(dev(np.diff(extract[n])[np.diff(dates)<1.4*exp])*.707107*1.e6),2)for n in ['prf','static','small']}
    audit=dict(tic=x['tic'],label=x['label'],sector=sec,usable=int(usable.sum()),source=src.tolist(),
        offset_pix=[a,b],estimated_mag=mag.tolist(),x=X.tolist(),y=Y.tolist(),rates=z.tolist(),medians=baselines.tolist(),
        response=float(factor),predicted_rate=expected,scatter_ppm=noise,psf_weight_norm=float(np.linalg.norm(G2[0])),
        max_model_source_error=float(abs(G2[0]@P-np.eye(len(src))[0]).max()),
        orientation_pix_per_arcsec=(np.linalg.inv(wcs.pixel_scale_matrix)/3600).tolist(),sha256=receipt['sha256'])
    return extract,audit
def control(r):
    assert r in controls()
    x=next(q for q in xp.fields() if q['tic']==r['tic'] and q['role']=='control')
    meta=next(q for q in json.loads((xp.HERE/'control_receipts.json').read_bytes())
              if q['tic']==r['tic'] and q['sector']==r['sector'])
    path=xp.local(r)
    assert hashf(path)==meta['sha256']
    manifest=json.loads((xp.HERE/'prf.json').read_bytes())[f"{x['tic']}/{r['sector']}"]
    rec,v,wcs=xp.read(r,meta)
    d,s=extract_scene(r,x,rec,v,wcs,xp.field(x),manifest)
    check=xp.local(r).with_suffix('.npz')
    with np.load(check)as f:
        for k in ['t','small','prf','static']:
            np.testing.assert_allclose(d[k],f[k],rtol=1.e-7,atol=1.e-11)
    return d,s
def get_controls():
    g={}
    for r in controls():
        d,s=control(r)
        g.setdefault(r['tic'],{})[r['sector']]=d
    return [(q,g[q['tic']])for q in xp.fields()if q['role']=='control']

if __name__=='__main__' and sys.argv[1:]==['control']:
    for r in controls():
        d,s=control(r)
        print(r['label'],r['sector'],len(d['t']),s['scatter_ppm'],flush=True)
