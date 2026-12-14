"""Pointing-conditioned C5 difference vectors and relative detector PRF fits."""
import io,numpy as np,pandas as pd
from types import SimpleNamespace as Box
from scipy.ndimage import map_coordinates
from scipy.spatial import Delaunay
from scipy.optimize import least_squares,minimize
from astropy.io import fits
from imaged_kernel import template,phase
from search import CAD,mad
from fill_pixels_access import obtain,CTRL,TARGET,roster,T0,DUR,DEPTH

CORE=2.35


def instrument(cam):
    b=obtain(cam.epic,'calibration')
    with fits.open(io.BytesIO(b),memmap=False)as hd:
        grid=np.array([[h.header['CRVAL1P'],h.header['CRVAL2P']]for h in hd[1:6]])
        tri=Delaunay(grid);k=tri.find_simplex([cam.det]).item()
        assert k>=0
        p=tri.transform[k,:2]@(cam.det-tri.transform[k,2]);weights=np.r_[p,1.-p.sum()]
        q=tri.simplices[k]
        arr=sum(w*np.asarray(hd[i+1].data,float)for i,w in zip(q,weights))
        arr=np.nan_to_num(arr)
        arr/=np.sum(arr)*.02**2
        cam.prf=arr
        return dict(epic=cam.epic,det_x=cam.det[0],det_y=cam.det[1],channel=roster()[0][cam.epic].channel,
                    corners=' '.join(map(str,q+1)),weights=' '.join(f'{w:.8g}'for w in weights),
                    stars=int(sum(cam.mask)),usable=len(cam.t),pixels=len(cam.grid),ref_x=cam.ref[0],ref_y=cam.ref[1])


def shape(cam,xy):
    grid=cam.grid-np.array(xy)[...,None,:]
    point=grid*50.+.5*(cam.prf.shape[0]-1.)
    return map_coordinates(cam.prf,np.moveaxis(point[...,::-1],-1,0),order=1,mode='constant',prefilter=False)


def masks(cam):
    known=roster()[1]
    t=cam.t
    if cam.epic==CTRL:
        return {r.source:abs(phase(t,r.period,r.epoch))<.88*r.duration+.5*CAD for r in known.itertuples()}
    return {'single':abs(t-T0)<.135}


def window(cam,center,duration,labels,role='single',span=3.,degree=5,omit=None):
    cut=np.flatnonzero(abs(cam.t-center)<span)
    t=cam.t[cut];c=cam.cad[cut]
    dt=(t-center)/span
    pos=cam.pos[cut];f=cam.f[cut];noise=cam.err[cut]
    h=template(t,300.,center,duration,CAD)
    valid=abs(t-center)>.13
    for label,mask in labels.items():
        valid&=~mask[cut]
        if label!=role:h[mask[cut]]=0.
    if omit is not None:h[c==omit]=0.
    support=(h>.03)
    area=float(h.sum()*CAD/duration)
    if sum(support)<2 or (not omit and area<.48):return
    if sum(valid)<64 or min(sum(valid&(dt<0)),sum(valid&(dt>0)))<15:return
    offset=pos-np.median(pos[valid],axis=0)
    rot=np.linalg.svd(offset[valid],full_matrices=False)[2]
    z=offset@rot.T
    u,v=(z/np.maximum(np.std(z[valid],axis=0),.001)).T
    x=np.column_stack([np.polynomial.legendre.legvander(dt,4),*[u**i for i in range(1,degree+1)],v,v*u,u*dt])
    valid&=(abs(u)<4.5)&(abs(v)<6.)
    if sum(valid)<50:return
    kernel=(1.-dt*dt)**2*valid
    weights=kernel.copy()
    ap=cam.radius<CORE
    for _ in range(5):
        lhs=x.T*weights
        inv=np.linalg.inv(lhs@x+np.eye(x.shape[1])*1.e-7)
        L=inv@lhs
        model=x@(L@f)
        r=model-f
        s=r[:,ap].sum(axis=1)
        scatter=max(1.e-6,mad(s[valid]))
        per=np.maximum(np.nanmedian(noise[valid],axis=0)*.4,
             np.maximum(1.e-6,1.4826*np.median(np.abs(r[valid]-np.median(r[valid],axis=0)),axis=0)))
        rms=np.sqrt(np.mean(np.minimum((r/per)**2,49.),axis=1))
        weights=kernel/(1.+(s/(3.7*scatter))**4)/(1.+(rms/2.9)**4)
    hat=np.sum(x*L.T,axis=1)
    errors=r/np.maximum(.45,1.-hat)[:,None]
    w=weights/weights.sum()
    covariance=errors.T@(w[:,None]*errors)+np.diag(.12*np.median(noise[valid]**2,axis=0)+1.e-7)
    q=h/(h@h)
    diff=q@r
    a=q*h
    reference=a@model
    lever=(q@x)@L
    cov=covariance*((q@q)+(lever@lever))
    return Box(cam=cam,tc=center,duration=duration,delta=diff,cov=cov,ref=reference,
       position=pos[support],mult=a[support],times=t[support],core=c[support],h=h[support],
       support=area,model=model[support],raw=f[support],lever=lever@lever,
       clean=int(sum(valid)),span=span,degree=degree)


def calibrate(z):
    # Compare the missing light to the out-of-event image at these very positions.
    cam=z.cam
    C=cam.ref
    tar=z.ref
    key=cam.radius<3.
    norm=tar[key].sum()
    if norm<=0.:raise ValueError('No target signal')
    def image(point):
        v=z.mult@shape(cam,z.position+point)
        return v/max(v[key].sum(),1.e-12)
    def residual(x):
        return ((image(x)-tar/norm)/np.sqrt(np.maximum(.003,tar/norm)))[key]
    h=least_squares(residual,C,bounds=(C-1.,C+1.),max_nfev=100)
    z.base=h.x
    z.norm=norm
    z.prf0=image(h.x)*norm
    z.mismatch=np.linalg.norm((tar-z.prf0)[key])/np.linalg.norm(tar[key])
    z.logpos=z.position+z.base
    z.shape_scale=norm/(z.mult@shape(cam,z.logpos))[key].sum()
    return z


def predict(z,offset):
    return (z.mult@shape(z.cam,z.logpos+np.asarray(offset)))*z.shape_scale


def precision(z,shrink):
    cov=z.cov*(1.-shrink)+shrink*np.diag(np.diag(z.cov))
    w=np.linalg.inv(cov)
    unit=w.sum(axis=1)
    return w-np.outer(unit,unit)/np.maximum(unit.sum(),1.e-12)


def gain(W,d,f):
    iv=f@W@f
    if iv<=1.e-20:return 0.,0.,1.e9
    return float(f@W@d/np.sqrt(iv)),float(f@W@d/iv*1.e6),float(1.e6/np.sqrt(iv))


def measure(z,vector=None,shrink=.08,seed=(0.,0.),wide=False):
    d=z.delta if vector is None else vector
    w=precision(z,shrink)
    score,ppm,error=gain(w,d,z.prf0)
    empirical=gain(w,d,z.ref)
    def neg(p):return -gain(w,d,predict(z,p))[0]
    initial=np.array(seed)
    if wide:
        v=np.arange(-2.,2.1,.4)
        choices=np.array(np.meshgrid(v,v)).reshape(2,-1).T
        choices=np.vstack([initial,choices])
        best=np.argmin([neg(q)for q in choices]);initial=choices[best]
    fit=minimize(neg,initial,method='Nelder-Mead',
          options={'xatol':.0005,'fatol':1.e-5,'maxiter':110,
             'initial_simplex':initial+np.array([[0.,0.],[.08,0.],[0.,.08]])})
    if not np.isfinite(fit.fun)or -fit.fun<score:loc=np.zeros(2)
    else:loc=fit.x
    s,dpt,err=gain(w,d,predict(z,loc))
    xy=z.cam.sky@loc
    return dict(score=score,ppm=ppm,error=error,emp_score=empirical[0],emp_ppm=empirical[1],emp_error=empirical[2],
        prof_score=s,prof_ppm=dpt,prof_error=err,off_x=loc[0],off_y=loc[1],offset_pix=np.linalg.norm(loc),
        east=xy[0],north=xy[1],radius=np.linalg.norm(xy),loss=max(s,0.)**2-max(score,0.)**2,
        mismatch=z.mismatch,ref_dx=z.base[0]-z.cam.ref[0],ref_dy=z.base[1]-z.cam.ref[1],converged=fit.success)


def apertures(z,sign=1):
    for key,mask in [('core',z.cam.radius<1.55),('primary',z.cam.radius<CORE),('broad',z.cam.radius<3.35),
                     ('pipeline',z.cam.mask)]:
        if not any(mask)or z.ref[mask].sum()<=0.:continue
        num=sign*z.delta[mask].sum()
        sigma=np.sqrt(mask@z.cov@mask)
        scale=1.e6/z.ref[mask].sum()
        yield dict(aperture=key,pixels=int(sum(mask)),score=num/sigma,depth_ppm=num*scale,err_ppm=sigma*scale)


def stack(items,shrink=.08):
    n=sum(gain(precision(z,shrink),z.delta,z.prf0)[1]/gain(precision(z,shrink),z.delta,z.prf0)[2]**2 for z in items)
    w=sum(1./gain(precision(z,shrink),z.delta,z.prf0)[2]**2 for z in items)
    return dict(n=len(items),ppm=n/w,error=1./np.sqrt(w),score=n/np.sqrt(w))
