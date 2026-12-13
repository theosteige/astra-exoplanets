"""Differential images and independent source checks at telemetered TESS pixels.
Fit a local baseline plus the transit template and spacecraft motion to each pixel.
All reported formal offset errors are diagnostics rather than astrophysical validation.
"""
from hip_check_controls import *
from pixels import TP
from scipy.ndimage import shift as pixelshift
from astropy.wcs import WCS
def pixel_data(sec):
    with fits.open(TP/str(HIP)/f'{sec:03d}.fits') as h:
        a=h[1].data
        cube=np.asarray(a['FLUX'],dtype=float)
        names=['TIME','CADENCENO','QUALITY','POS_CORR1','POS_CORR2']
        aux={k:np.asarray(a[k]).copy() for k in names}
        mask=(h[2].data & 2)>0
        hdr=h[2].header
    assert np.array_equal(native(sec)['CADENCENO'],aux['CADENCENO'])
    assert np.nanmax(abs(native(sec)['TIME']-aux['TIME']))<2.e-7
    return cube,aux,mask,hdr
def fitpatch(A,pref,mask,wh,minimum_err=1e-5):
    # Linearized fit: a scaled and shifted empirical stellar image plus flat sky.
    cent=np.array([wh['CRPIX1']-1.,wh['CRPIX2']-1.])
    trf=WCS(wh,naxis=2).pixel_scale_matrix*3600.
    y,x=np.indices(pref.shape,dtype=float)
    use=(np.hypot(x-cent[0],y-cent[1])<=3.85)&np.isfinite(pref)
    profile=np.nan_to_num(pref-np.nanmedian(pref[~use]),nan=0.)
    profile/=profile[mask].sum()
    def deriv(v):
        return (pixelshift(profile,v,order=3)-pixelshift(profile,-np.asarray(v),order=3))/.08
    mat=np.stack([profile,deriv([0,.04]),deriv([.04,0]),np.ones_like(x)],axis=-1)[use,:]
    obs=A[:,use]
    # obs contains the measured difference, then rows of residual contributions.
    w=1./(np.nansum(obs[1:]**2,axis=0)+minimum_err**2)
    z=(np.linalg.pinv((mat.T*w)@mat)@(mat.T*w))@obs.T
    q=z[:,0];nois=z[:,1:]
    if abs(q[0])<1.e-6:return {},None,None
    high=mat@q
    chi=np.dot(w,(obs[0]-high)**2)/max(1,len(w)-4)
    offset=trf@(q[1:3]/q[0])
    de=nois[1:3]-nois[0,:][None,:]*(q[1:3]/q[0])[:,None]
    r=trf@de/q[0]
    cov=(r@r.T)*max(1.,chi)
    snr=q[0]/np.linalg.norm(nois[0])
    res=dict(flux=q[0],flux_z=snr,de=offset[0],dn=offset[1],sep=np.linalg.norm(offset),se_e=np.sqrt(cov[0,0]),se_n=np.sqrt(cov[1,1]),cov_en=cov[0,1],chi=chi,offset_sigma=np.sqrt(offset@np.linalg.pinv(cov)@offset))
    return res,cov,offset
def image(sec,s,px,point='motion',k=.026,b=.22,d=.248,dp=-.00045,dt=-.002,shape=None,storefile=None):
    cube,a,mask,wh=px
    idx=np.searchsorted(a['CADENCENO'],s.cad)
    assert np.array_equal(a['CADENCENO'][idx],s.cad)
    t=s.t;tc=s.ref+dp*s.cycle+dt
    g=-transit(t-tc,EPH[s.label][1]+dp,k,b,d)/(k*k*1e6) if shape is None else shape
    X=s.X.copy();pos=np.column_stack([a['POS_CORR1'][idx],a['POS_CORR2'][idx]]).astype(float)
    for j in range(2):
        ok=np.isfinite(pos[:,j])
        if ok.any():pos[:,j]=np.interp(t,t[ok],pos[ok,j])
        else:pos[:,j]=0.
    if point in ('motion','motion+bkg','quadratic'):
        X=np.column_stack([X,pos-np.median(pos,axis=0)])
    if point=='motion+bkg':
        bg=native(sec)['SAP_BKG'][idx]
        X=np.column_stack([X,(bg-np.nanmedian(bg))/np.nanstd(bg)])
    if point=='quadratic':X=np.column_stack([X,s.x*s.x])
    # Use each target-pixel file independently (sky-projected orientation changes).
    F=cube[idx].reshape(len(s.t),-1)
    finite=np.isfinite(F).all(axis=1)&np.isfinite(X).all(axis=1)
    X=X[finite];F=F[finite];g=g[finite];t=t[finite]
    A=np.column_stack([X,-g])
    p=np.linalg.pinv(A)
    coef=p@F
    r=F-A@coef
    pref=np.median(F[g<.04],axis=0).reshape(mask.shape)
    loss=coef[-1].reshape(mask.shape)
    # Error propagation retaining simultaneous pixel correlations, including pointing.
    scores=p[-1,:,None]*r
    unb=(len(t)/(len(t)-A.shape[1]))**.5
    # Block sums over 20-min segments guard against sub-hour temporal correlation.
    blocks=np.floor((t-t.min())*72).astype(int)
    sb=np.zeros((blocks.max()+1,scores.shape[1]))
    np.add.at(sb,blocks,scores)
    noise=np.nanstd(r,axis=0)*np.linalg.norm(p[-1])
    comb=np.maximum(noise,np.sqrt((sb**2).sum(axis=0)))
    z,cv,off=fitpatch(np.vstack([coef[-1][None,:],unb*sb]).reshape(-1,*mask.shape),pref,mask,wh)
    zw,cw,ow=fitpatch(np.vstack([coef[-1][None,:],unb*scores]).reshape(-1,*mask.shape),pref,mask,wh)
    def aperture(m):
        coeff=m.ravel().astype(float)*1.e6/pref[m].sum()
        return coef[-1]@coeff,max(np.linalg.norm(scores@coeff),np.linalg.norm(sb@coeff))*unb
    y,x=np.indices(pref.shape,dtype=float)
    rr=np.hypot(x-(wh['CRPIX1']-1),y-(wh['CRPIX2']-1))
    measurements={}
    for label,m in [('pipeline',mask),('small',rr<=1.5),('mid',rr<=2.2),('wide',rr<=3.0),('core',pref>=.5*np.nanmax(pref)),('outer',mask&(pref<.5*np.nanmax(pref)))]:
        aa,ss=aperture(m)
        measurements[label]=aa;measurements[label+'_err']=ss
    other=rr>=3.5
    outer_depth=np.nanmedian(loss[other])
    common=dict(sec=sec,point=point,cycle=s.cycle,label=s.label,samples=len(t),outpix=outer_depth,ap_flux=pref[mask].sum(),sky_err=np.nanmedian(comb.reshape(mask.shape)[other]))
    z.update(common);z.update(measurements)
    if 'se_e' in zw:
        z.update(de_w=zw['de'],dn_w=zw['dn'],se_e_w=zw['se_e'],se_n_w=zw['se_n'])
    if storefile:
        np.savez_compressed(storefile,pref=pref,loss=loss,noise=comb.reshape(mask.shape),mask=mask,xstar=wh['CRPIX1']-1,ystar=wh['CRPIX2']-1,center=t-tc,model=g,ap_resid=r[:,mask.ravel()].sum(axis=1),rad=rr)
    return z
def combine(q):
    C=[];O=[]
    for s in q.itertuples():
        e=np.array([[s.se_e**2,s.cov_en],[s.cov_en,s.se_n**2]])
        C.append(np.linalg.inv(e));O.append(C[-1]@np.array([s.de,s.dn]))
    cv=np.linalg.inv(np.sum(C,axis=0));mu=cv@np.sum(O,axis=0)
    return mu,np.sqrt(np.diag(cv)),np.linalg.norm(mu),np.sqrt(mu@np.linalg.inv(cv)@mu)
def run():
    out=[]
    segs=getseg(extra=True)
    for s in segs:
        sec=s.sec;px=pixel_data(sec)
        # Template from quality-zero fit; 97 not used in shape below.
        ref=loadref()
        for method in ['linear','motion','motion+bkg','quadratic']:
            result=image(sec,s,px,point=method,k=ref.k,b=ref.b,d=ref.durh/24.,dp=ref.period-EPH['long'][1],dt=ref.epoch-EPH['long'][0],storefile=OUT/f'px_{sec}_{method}.npz')
            out.append(result)
        # Recovered known planets control offsets in the same detector coordinates.
        for k in ['b','c']:
            e,p,d,rad,b=EPH[k]
            for sc in getseg(k,sectors=[sec]):
                if np.sum(abs(sc.x)<d*.5)<36:continue
                out.append(image(sec,sc,px,point='motion',k=rad,b=b,d=d,dp=0.,dt=0.))
    q=pd.DataFrame(out)
    q.to_csv(OUT/'pix.csv',index=False)
    cols='sec point samples pipeline pipeline_err small mid wide outer core flux_z de dn se_e se_n chi offset_sigma'.split()
    print(q[(q.label=='long')][cols].round(2).to_string(index=False))
    for method in ['linear','motion','motion+bkg','quadratic']:
        w=q[(q.label=='long')&(q.point==method)]
        print(method,[np.round(a,2) for a in combine(w)])
if __name__=='__main__':run()
