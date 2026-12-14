"""A deterministic image-level unit test on artificial stars and a Gaussian PSF."""
import sys
import numpy as np
from types import SimpleNamespace as Box
from fill_pixels_model import shape,template,phase,masks,CAD,roster
from fill_pixels_run import controls,candidate,assess,pd,PLAN,TARGET,CTRL,save,T0,DEPTH,DUR
from coherent_data import offline
from astropy.wcs import WCS


def camera(epic):
    rng=np.random.default_rng(3763)
    cad=np.arange(110420-650,110420+542)
    t=T0-.012566+(cad-110420)*CAD
    f=(cad-110417)%12
    keep=f!=0
    dx=.6-(f-1.)*.085+rng.normal(0.,.012,len(t))
    pos=np.column_stack([dx,.77*dx+rng.normal(0.,.01,len(t))])
    x,y=np.meshgrid(np.arange(7),np.arange(7))
    grid=np.column_stack([x.ravel(),y.ravel()]);ref=np.array([3.2,2.9])
    radius=np.linalg.norm(grid-ref,axis=1)
    a=np.arange(-325,326)*.02
    psf=np.exp(-.5*(a[:,None]**2+a[None,:]**2)/.745**2)
    psf/=psf.sum()*.0004
    w=WCS(naxis=2);w.wcs.crval=[126.1627,11.7536];w.wcs.crpix=ref+1
    w.wcs.ctype=['RA---TAN','DEC--TAN'];w.wcs.cdelt=[-4./3600.,4./3600.]
    cam=Box(epic=epic,grid=grid,radius=radius,ref=ref,prf=psf,pos=pos,mask=radius<2.65,
        sky=np.diag([-4.,4.]),epoch=2015.4,wcs=w,t=t,cad=cad)
    star=shape(cam,ref+pos)*32000.
    amp=np.zeros(len(t))
    if epic==TARGET:amp=DEPTH*template(t,300.,T0,DUR,CAD)
    else:
        for k in roster()[1].itertuples():amp+=.0018*template(t,k.period,k.epoch,k.duration,CAD)
    err=np.sqrt(star/1600.+.7**2)
    cam.f=(star*(1.-amp[:,None])+rng.normal(size=star.shape)*err)[keep]
    cam.err=err[keep]
    cam.reset=cad[~keep]
    for attr in ('cad','t','pos'):setattr(cam,attr,getattr(cam,attr)[keep])
    return cam


def run():
    sys.addaudithook(offline)
    raw={k:[]for k in ('known','known_stack','models','apertures','neighbors','image','timing','cov',
                            'deletions','null','injected','displaced')}
    controls(camera(CTRL),raw)
    candidate(camera(TARGET),raw)
    result=assess({k:pd.DataFrame(v)for k,v in raw.items()})
    print(result,flush=True)
    assert result['candidate_score']>5. and result['radius_pix']<.6
    save(PLAN/'synthetic.json',dict(simulation=True,**result))


if __name__=='__main__':run()
