"""Conditional dark-body shapes from the five-cadence C5 event only."""
import math,sys,json,importlib.util as iu
from pathlib import Path
import numpy as np
import pandas as pd
import emcee
from scipy.linalg import cho_solve,cho_factor
from fill_roll import source
from fill_ensemble import offline,CAD,mad,emit
from fill_pixels_access import T0,DUR,authorize,PLAN,read
from imaged_access import save,sha

LIB=next(Path(iu.find_spec('batman').origin).parent.glob('_quadratic_ld.*.so'))
SPEC=iu.spec_from_file_location('_quadratic_ld',str(LIB))
LD=iu.module_from_spec(SPEC);SPEC.loader.exec_module(LD)
ROOT=Path('findings/fill_return')
BREF='f527ef373e758ff64f543013bb53495f107e574f4a5acc37c11e1d60f49f9048'


def basis(key):
    a=source()
    t=a['TIME'];dt=t-T0;cad=a['CADENCENO']
    flag=a['SAP_QUALITY']
    w=3. if key in ('SAP','SAP3')else .62
    use=(abs(dt)<w)&(flag==0)
    if key=='mix':
        f=a['fcor']/np.nanmedian(a['fcor'])
        s=a['sff']/np.nanmedian(a['sff'])
        flux=np.where(np.isfinite(s),.75*f+.25*s,f)
    elif key in ('fcor','sff'):flux=a[key]
    elif key in ('SAP','SAP3'):flux=a['SAP_FLUX']
    else:raise ValueError(key)
    use&=np.isfinite(flux)
    if w>1.:use&=np.isfinite(a['POS_CORR1'])&np.isfinite(a['POS_CORR2'])
    dt=dt[use];cad=cad[use];flux=flux[use]
    flux=(flux/np.median(flux)-1.)*1.e6
    off=abs(dt)>.145
    x=np.polynomial.legendre.legvander(dt/w,4 if w>1. else 2)
    if w>1.:
        u=np.column_stack([a['POS_CORR1'][use],a['POS_CORR2'][use]])
        u-=np.median(u[off],axis=0)
        u=u@np.linalg.svd(u[off],full_matrices=False)[2].T
        u,v=(u/np.std(u[off],axis=0)).T
        x=np.column_stack([x,*[u**i for i in range(1,6 if key=='SAP'else 4)],v,v*u,u*dt/w])
    valid=off.copy()
    for _ in range(5):
        b=np.linalg.lstsq(x[valid],flux[valid],rcond=1.e-11)[0]
        y=flux-x@b
        a=valid[:-1]&valid[1:]&(np.diff(dt)<1.5*CAD)
        scatter=max(100.,mad(np.diff(y)[a])/np.sqrt(2.),mad(y[valid]))
        valid=off&(abs(y)<4.25*scatter)
    sel=valid|~off
    x=x[sel];flux=flux[sel];dt=dt[sel];cad=cad[sel]
    # One uncorrelated noise term plus short residual correlations. Chosen
    # conservatively, not a claim of a measured covariance.
    c=scatter**2*(np.eye(len(dt))+.30*np.exp(-abs(dt[:,None]-dt[None,:])/.05))
    W=cho_solve(cho_factor(c,lower=True),np.eye(len(dt)))
    wx=W@x
    M=W-wx@np.linalg.solve(x.T@wx,wx.T)
    resid=flux-x@np.linalg.solve(x.T@wx,wx.T@flux)
    inner=abs(dt)<.145
    table=pd.DataFrame(dict(method=key,cadence=cad,t=dt+T0,residual=resid,local_ppm=flux,
                     error=scatter,integration=CAD,near=inner))
    return dt[inner],(M@flux)[inner],M[np.ix_(inner,inner)],table


def chain(key,seed,walkers=40,steps=2400,burn=800):
    t,ky,K,samples=basis(key)
    dt=(t[:,None]+CAD*((np.arange(17)+.5)/17.-.5)).ravel()
    def prob(q):
        off,ld,lk,frac,g,j,dr=q
        if abs(off)>.03 or not -.48<ld<.62 or not -.9<lk<1.02 or not 0.<frac<1. or max(abs(g),abs(j),abs(dr))>=4.:return -np.inf
        k=.045*math.exp(lk);b=(1.+k)*frac
        d=DUR*math.exp(ld)
        u=.49+.095*g;v=.21+.09*j;dil=1.008+.012*dr
        if dil<1. or u<0. or u+v>=1. or u+2*v<0.:return -np.inf
        rho=np.sqrt(b*b+((dt-off)*(2.*math.sqrt((1.+k)**2-b*b)/d))**2)
        light=LD._quadratic_ld(rho,k,u,v,1)
        h=(1.-light.reshape(-1,17).mean(axis=1))*1.e6/dil
        return -h@(ky+.5*(K@h))-.5*(g*g+j*j+dr*dr)
    rng=np.random.default_rng(seed)
    x=np.zeros((walkers,7))
    for i in range(walkers):
        while True:
            x[i]=rng.normal(size=7)*[.004,.078,.08,.19,.6,.6,.6]+[-.004,.04,0.,.47,0.,0.,.2]
            if np.isfinite(prob(x[i])):break
    s=emcee.EnsembleSampler(walkers,7,prob)
    s.random_state=np.random.RandomState(seed+13).get_state()
    s.run_mcmc(x,steps,progress=False)
    follows=s.get_chain(discard=burn,thin=8)
    a,b=np.array_split(follows,2)
    u=follows.reshape(-1,7)
    split=np.max(abs(a.mean(axis=(0,1))-b.mean(axis=(0,1)))/u.std(axis=0))
    off,ld,lk,frac,g,j,dr=u.T
    k=.045*np.exp(lk);b=(1.+k)*frac;dur=DUR*np.exp(ld)
    flat=dur*np.sqrt(np.maximum(0.,(1.-k)**2-b**2)/((1.+k)**2-b**2))
    d=dict(epoch_bkjd=T0+off,duration_d=dur,rp_rstar=k,impact=b,ingress_fraction=.5*(1.-flat/dur),
        u1=.49+.095*g,u2=.21+.09*j,dilution=1.008+.012*dr)
    d['depth_ppm']=np.array([1.-LD._quadratic_ld(np.array([float(x)]),r,uu,v,1)[0]for x,r,uu,v in zip(b,k,d['u1'],d['u2'])])*1.e6
    d['in_aperture_ppm']=d['depth_ppm']/d['dilution']
    h=pd.DataFrame(d)
    info=dict(method=key,scatter=samples.error.iloc[0],walkers=walkers,steps=steps,burn=burn,
             acceptance=s.acceptance_fraction.mean(),drift=split,npayload=len(h),grazing=np.mean(b>1.-k))
    for c in ['epoch_bkjd','duration_d','rp_rstar','impact','ingress_fraction','in_aperture_ppm']:
        info.update({f'{c}_{n}':v for n,v in zip((16,50,84),np.quantile(h[c],[.16,.5,.84]))})
    return h,samples,info


def run(digest):
    authorize(digest)
    assert sha(Path('findings/fill_pixels/verdict.json').read_bytes())==BREF
    info=[];support=[]
    for i,key in enumerate(('mix','fcor','sff','SAP','SAP3')):
        h,s,z=chain(key,211407372+100*i)
        emit(ROOT/f'shape_{key}.csv.gz',h)
        info.append(z);support.append(s)
        print(key,'scatter,drift,epoch,duration,rp,impact,ppm',*[round(z[n],6)for n in ('scatter','drift','epoch_bkjd_50',
             'duration_d_50','rp_rstar_50','impact_50','in_aperture_ppm_50')],flush=True)
    emit(ROOT/'shape_summary.csv',pd.DataFrame(info))
    emit(ROOT/'shape_inputs.csv',pd.concat(support,ignore_index=True))


if __name__=='__main__':run(sys.argv[1])
