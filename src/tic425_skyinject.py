"""SkyMapper image-level attenuation tests and conditional scene deblending.

Apply noise-preserving synthetic losses. For bright B and C use a local
Moffat profile, normalized to the actual 5 arcsec aperture flux. Refit
centroids and repeat the same aperture measurement on the altered pixels.
For the inner field fit simultaneous profiles at the Gaia positions with
a shared linearized centroid/shape correction for the bright source.
This is an after-inspection diagnostic of the sensitivity of these frames.
It makes no assumption that a possible variable has no wavelength dependence.
"""
from tic425_skyphot import *
from scipy.ndimage import map_coordinates
from copy import copy
def profiles(a,j,which,x,y,origin):
    b=a.solved[origin]
    dx,dy=x-a.xy[j,0],y-a.xy[j,1]
    if which=='empirical':
        u,v=a.xy[origin]
        return map_coordinates(a.data, [v+dy,u+dx],order=3,mode='constant',cval=b.bg,prefilter=True)-b.bg
    return profile(dx,dy,b.alpha,b.b,b.c,b.beta)
def gfade(a,j,depth,which):
    # Keep the true background, comparison stars and observed noise.
    m=copy(a);m.data=a.data.copy();m.xy=a.xy.copy()
    x0,y0=a.xy[j]
    b=a.solved[j]
    y,x=np.mgrid[:m.data.shape[0],:m.data.shape[1]]
    r=np.hypot(x-x0,y-y0)
    p=profiles(a,j,'analytic',x,y,j if which=='local' else 0)
    w=np.clip(5./a.sc+.5-r,0.,1.)
    f=ap(a,j,5.)[0]
    z=depth*f*p/(w*p).sum()
    mask=r*a.sc<12.
    m.data[mask]-=z[mask]
    alt=estimate(m,j)
    if alt is None:return np.nan,np.nan
    m.xy[j]+=[alt.ux,alt.uy]
    return 1.-ap(m,j,5.)[0]/f, np.hypot(alt.ux,alt.uy)*a.sc
def onsky(a):
    ctrl=pd.read_csv(P/'wide_control.csv')
    reqs=req().set_index('j').tdepth
    for j in [135,141]:
        if j not in a.solved:continue
        tab=ctrl[(ctrl.key==j)&(ctrl.rad==5.)&(ctrl.label=='isolated')&(ctrl.band==a.band)]
        if not len(tab):continue
        r=tab.iloc[0]
        for which in ['local','primary']:
            for depth in [.01,.03,.05,reqs[j]]:
                loss,shift=gfade(a,j,depth,which)
                yield dict(file=a.file,j=j,band=a.band,mode=which,nref=r.nref,nbase=r.nbase,
                     original=r.depth,frame_sd=r.frame_sd,required=reqs[j],injected=depth,
                     measured=loss,shift_arcsec=shift,apparent=1.-(1.-r.depth)*(1.-loss))
def deblend(a,mode):
    # The fit for source 5 alone ran up against the position bound.
    # Reset to propagated positions using the high S/N target astrometry.
    coords=a.wcsxy-a.wcsxy[0]+a.xy[0]
    q=copy(a);q.xy=coords
    rad=np.linalg.norm(coords-coords[0],axis=1)*a.sc
    use=np.where((rad<19)&(a.mag<=18.9))[0]
    yy,xx=np.mgrid[:a.data.shape[0],:a.data.shape[1]]
    dx=xx-a.xy[0,0];dy=yy-a.xy[0,1]
    keep=(np.hypot(dx,dy)*a.sc<16.)&np.isfinite(a.data)&(a.data<a.sat)
    x=xx[keep];y=yy[keep]
    u=dx[keep];v=dy[keep];val=a.data[keep]
    p=a.solved[0];b=a.solved[B]
    # Shape from a bright reference. Test various choices and a basis
    # expansion for the target's own wings. All amplitudes are signed.
    ref=B if mode!='target'else 0
    def star(j):
        sh=profiles(q,j,mode,x,y,ref)
        pars=a.solved[ref]
        norm=np.pi*pars.alpha**2/(pars.beta-1.)
        if mode=='empirical':norm*=pars.amp
        return sh/norm
    base=[star(j) for j in use]
    w0=a.solved[ref]
    orig=np.array([w0.alpha,w0.b,w0.c,w0.beta,0.,0.])
    def basis(s):
        return profile(u-s[4],v-s[5],*s[:4])*(s[3]-1.)/(np.pi*s[0]**2)
    ds=[(basis(orig+e)-basis(orig-e))/2.e-3 for e in (np.eye(6)*1.e-3)]
    X=np.array(base+ds+[np.ones(len(u)),u,v]).T
    A=np.maximum(val-p.bg,0.)
    noise=np.sqrt((2. if mode=='empirical'else 1.)*(p.sd**2+A)+(.02*A)**2)
    Y=X/noise[:,None]
    cov=np.linalg.inv(Y.T@Y)
    W=(cov@Y.T)/noise
    beta=W@val
    resid=(val-X@beta)/noise
    refs=beta[0]
    ret=[]
    for j in [1,2,4,5,16]:
        if j not in use:continue
        idx=list(use).index(j)
        # Inject *the flux required to remove 1260 ppm of target light*
        # using an independently normalized local profile from A or B.
        depth=.00126
        for R in [0,B]:
            s=a.solved[R]
            pr=profiles(q,j,'analytic',x,y,R)*(s.beta-1.)/(np.pi*s.alpha**2)
            delta=W@(pr*refs*depth)
            ret.append(dict(file=a.file,j=j,band=a.band,state=a.when,epoch=a.epoch,mode=mode,from_star=R,
                    seeing=p.fw*a.sc,offset=np.linalg.norm([p.ux,p.uy])*a.sc,ratio=beta[idx]/refs,
                    err=np.sqrt(cov[idx,idx])/refs,loss=delta[idx]/refs,
                    removed=depth,flux=beta[idx],primary=refs,fit_rms=np.std(resid)))
    return ret
def go():
    rows=[];inner=[]
    for r in frames().query('band in ("r","i","z") and validA and validB').itertuples():
        a=load(r.file)
        if not(0 in a.solved and B in a.solved):continue
        if a.when=='event':rows+=list(onsky(a))
        for mode in ['analytic','empirical','target']:
            inner+=deblend(a,mode)
    z=pd.DataFrame(rows);z.to_csv(P/'wide_inject.csv',index=False)
    print(z.query('mode=="local" and abs(injected-required)<1e-6')[['band','j','original','frame_sd','required','measured','shift_arcsec']].round(5).to_string(index=False),flush=True)
    t=pd.DataFrame(inner);t.to_csv(P/'inner_inject.csv',index=False)
    comp=[]
    for (j,band,mode),a in t[t.from_star==0].groupby(['j','band','mode']):
        on=a[a.state=='event']
        off=a[a.state=='base']
        if not len(on)or len(off)<2:continue
        x=on.iloc[0];y=off.ratio
        comp.append(dict(j=j,band=band,mode=mode,ratio=x.ratio,err=x.err,n=len(y),base=y.median(),sd=y.std(),
                     delta=y.median()-x.ratio,rms=x.fit_rms,shift_loss=x.loss))
    c=pd.DataFrame(comp);c.to_csv(P/'inner_control.csv',index=False)
    print(c.query('j==5 or (j==4 and mode=="target")').round(6).to_string(index=False))
if __name__=='__main__':go()
