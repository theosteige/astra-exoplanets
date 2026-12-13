"""Relative Doppler shifts from the same 26 public VLT ESPRESSO exposures.
Simple first-order template fitting on small log-lambda segments. Not the SERVAL code.
Calibration and wavelength-split diagnostics, not extra velocity epochs.
"""
from hip_eso import ESODIR
from hip_rv import *
from astropy.io import fits
from scipy.ndimage import binary_dilation
from scipy.interpolate import CubicSpline
from scipy.linalg import pinvh
import time,warnings
DV=OUT/'spectra'
DV.mkdir(exist_ok=True)
C=299792458.
# Windows in approximate vacuum Angstrom, deliberately wider than the line cores.
LINES=[(3920.,3990.),(4091.,4116.),(4327.,4355.),(4850.,4876.),(5572.,5585.),(5881.,5908.),(6290.,6310.),(6550.,6579.)]
ATM=[(5850.,6000.),(6250.,6350.),(6460.,6610.),(6800.,7050.),(7100.,7460.),(7540.,7730.)]
@lru_cache(None)
def metadata():
    specs=sorted(ESODIR.glob('ESPRESSO_*_ccf.fits'))
    rows=[]
    for f in specs:
        h=fits.getheader(f)
        i=int(f.name.split('_')[1])
        rows.append(dict(idx=i,t=h['ESO QC BJD']-2457000.,date=h['DATE-OBS'],unit=h['TELESCOP'][-2:],
            drs=h.get('ESO PRO REC1 PIPE ID'),berv=h['ESO QC BERV'],v0=h['ESO RV START'],dv=h['ESO RV STEP'],
            vr=h['ESO QC CCF RV']*1000.,err=h['ESO QC CCF RV ERROR']*1000.,bis=h['ESO QC CCF BIS SPAN']*1000.,
            width=h['ESO QC CCF FWHM']*1000.,contrast=h['ESO QC CCF CONTRAST'],mask=h['ESO QC CCF MASK']))
    z=pd.DataFrame(rows).sort_values('t').reset_index(drop=True)
    tab=data().query("inst=='ESPRESSO'").sort_values('t')
    tab2=data(True).query("inst=='ESPRESSO'").sort_values('t')
    assert len(z)==26 and max(abs(tab.t.values-z.t.values))<.001
    z['dvtime']=(z.t-tab.t.values)*86400
    z['dace']=tab.rv.values;z['dace_err']=tab.err.values;z['dace_t']=tab.t.values
    z['tell']=tab2.rv.values;z['tell_err']=tab2.err.values
    z['ccf']=z.vr-np.median(z.vr);z['ccf_err']=z.err
    return z
def fwidth(x,axis=None):
    return 1.4826022185*np.nanmedian(abs(x-np.nanmedian(x,axis=axis,keepdims=True)),axis=axis)
def arrays():
    y=[];e=[];w=None
    for i in metadata().idx:
        with fits.open(ESODIR/f'ESPRESSO_{i:02d}_s1d.fits') as a:
            h=a[0].header;d=a[1].data[0]
            assert h['SPECSYS']=='BARYCENT' and a[1].header['TUNIT1']=='angstrom'
            if w is None:w=d['WAVE'].astype('f8')
            else:assert np.array_equal(d['WAVE'],w)
            f=d['FLUX'].astype('f8');err=d['ERR'].astype('f8')
            ok=(d['QUAL']==0)&(err>0)&np.isfinite(err+f)
            # Keep weak line cores, but remove grossly negative pixels and invalid bins.
            ok&=(f>-3.*err)
            y.append(np.where(ok,f,0.));e.append(np.where(ok,err,np.inf))
    v=np.diff(np.log(w))*C
    assert np.ptp(v)<.0001
    return w,np.array(y),np.array(e),np.median(v)
def design(wave,f,err,pixvel,shift=None,threshold=3.5,linear=False):
    # Estimate a high-S/N template with time weights set by continuum errors.
    n,p=f.shape
    ok=np.isfinite(err)&(err>0)
    if np.mean(ok)<.7:return
    center=np.nanmedian(np.where(ok,f,np.nan),axis=1)
    if np.any(~np.isfinite(center)|(center<=0)):return
    x=np.linspace(-1.,1.,p)
    f=f/center[:,None];err=err/center[:,None]
    if shift is not None:
        # Known fractional-pixel shifts independent of the template derivative.
        # Interpolate each normalized spectrum at inverse-shifted coordinates.
        a=np.arange(p)
        f=np.array([CubicSpline(a,g)(a-u/pixvel) for g,u in zip(f,shift)])
    wr=ok/np.median(err,axis=1)[:,None]**2
    if np.min(wr.sum(axis=1))<=0:return
    good=(ok.sum(0)>=.9*n)
    den=wr.sum(0)
    ref=(wr*f).sum(0)/np.maximum(den,1.)
    # A common variance spectrum avoids flux weighting artifacts in line cores.
    vrel=np.median(err,axis=1)
    referr=np.median(err/vrel[:,None],axis=0)
    base=1./(vrel[:,None]*referr[None,:])**2
    base[:,~good]=0.;base[~ok]=0.
    # Align low order throughput terms to the common shape.
    T=np.column_stack([ref,ref*x,ref*x*x])
    wgt=base[:,:,None]*T
    try:cn=np.linalg.solve(np.einsum('njk,jm->nkm',wgt,T),np.einsum('njk,nj->nk',wgt,f)[...,None])[:,:,0]
    except np.linalg.LinAlgError:return
    gain=cn@np.vstack([np.ones_like(x),x,x*x])
    if gain.min()<.4 or gain.max()>2.:return
    f=f/gain;err=err/gain
    ref=(wr*f).sum(0)/np.maximum(den,1.)
    dev=(f-ref[None,:])*np.sqrt(base)
    # Photometry-independent mask inferred from time variability in these spectra.
    unstable=(np.mean(np.minimum(dev*dev,100.),axis=0)>threshold)
    if np.isfinite(threshold):unstable|=np.max(abs(dev),axis=0)>6.
    bad=binary_dilation(unstable|~good,iterations=2)
    bad[:5]=True;bad[-5:]=True
    mask=~bad
    if mask.sum()<.25*p:return
    # Positive velocity displaces features to longer wavelengths. Parameter in km/s.
    der=(np.roll(ref,2)-8*np.roll(ref,1)+8*np.roll(ref,-1)-np.roll(ref,-2))/12.
    deriv=-der*(1000./pixvel)
    T=np.column_stack([ref,ref*x,ref*x*x,deriv])
    W=base.copy();W[:,bad]=0.
    # Suppress single-pixel contamination that survived the common mask.
    W[abs(dev)>5.]=0.
    if linear:W*=referr[None,:]**2
    W=np.nan_to_num(W,nan=0.,posinf=0.)
    wgt=W[:,:,None]*T
    try:cov=np.linalg.inv(np.einsum('njk,jm->nkm',wgt,T))
    except np.linalg.LinAlgError:return
    param=np.einsum('nkm,nm->nk',cov,np.einsum('njk,nj->nk',wgt,f))
    V=param[:,-1]*1.e3/param[:,0]
    sig=np.sqrt(np.maximum(0,cov[:,-1,-1]))*1.e3/param[:,0]
    mod=param@T.T
    q=np.sum(W*(f-mod)**2,axis=1)/np.maximum(1,(W>0).sum(1)-len(T.T))
    if not np.all(np.isfinite(V+sig)) or np.min(sig)<=0 or np.median(sig)>500.:return
    return V,sig,q,mask.sum(),float(np.mean(dev[:,mask]**2))
def blocks(shift=None,threshold=3.5,linear=False,N=1024,span=(3800.,7850.),cache=None):
    if cache and (DV/(cache+'.npz')).exists():
        with np.load(DV/(cache+'.npz')) as a:return {k:a[k] for k in a.files}
    wave,y,err,dv=arrays()
    t=time.monotonic();ans=[]
    for start in range(0,len(wave)-N+1,N):
        sec=slice(start,start+N)
        mid=np.median(wave[sec])
        if mid<span[0] or mid>span[1]:continue
        with warnings.catch_warnings():
            warnings.filterwarnings('ignore',category=RuntimeWarning)
            z=design(wave[sec],y[:,sec],err[:,sec],dv,shift,threshold,linear)
        if z is not None:ans.append((mid,*z))
    z={k:np.stack(vals) for k,vals in zip(['wave','v','err','red','npix','dev'],zip(*ans))}
    if cache:np.savez_compressed(DV/(cache+'.npz'),**z)
    print(cache,'blocks',len(ans),'use',int(z['npix'].sum()),'sec',round(time.monotonic()-t,2),flush=True)
    return z
def solveblocks(y,err,robust=True):
    # Joint solution for a velocity per epoch and arbitrary zero per segment.
    # Eliminate segment offsets analytically. Fix unweighted mean velocity to zero.
    wt=err**-2
    W=wt.copy();M=len(y[0])
    for i in range(5 if robust else 1):
        ww=W.sum(1)
        H=(W.T/ww)@W
        A=np.diag(W.sum(0))-H
        b=(W*y).sum(0)-W.T@((W*y).sum(1)/ww)
        cov=pinvh(A,rtol=1e-10)
        v=cov@b
        z0=np.sum(W*(y-v),axis=1)/ww
        resid=y-v-z0[:,None]
        r=resid/err
        factor=np.maximum(1.,np.median(abs(r),axis=1)*1.4826)
        W=wt/(factor[:,None]**2+(r/4.)**2)
    e=np.sqrt(np.maximum(np.diag(cov),0))
    anc=np.sum(np.linalg.norm(resid,axis=1)>500.)
    return v,e,resid
def inrange(w,a):
    return np.logical_or.reduce([(w>=x)&(w<y) for x,y in a])
def colors(z):
    w=z['wave'];avoid=inrange(w,LINES)
    return {'primary':inrange(w,[(4000,5700)])&~avoid,'blue':inrange(w,[(4000,4900)])&~avoid,
        'green':inrange(w,[(4900,5700)])&~avoid,'red':inrange(w,[(5700,6800)])&~(avoid|inrange(w,ATM)),
        'optical':inrange(w,[(4000,6800)])&~avoid,'all':np.isfinite(w),'farred':inrange(w,[(6800,7850)])&~inrange(w,ATM),
        'violet':inrange(w,[(3800,4000)])&~avoid}
def aggregate(z,robust=True):
    ans={}
    for name,mask in colors(z).items():
        if mask.sum()<2:continue
        v,e,res=solveblocks(z['v'][mask],z['err'][mask],robust)
        ans[name]=v;ans[name+'_err']=e
    return ans
def rviews(tab,names,tag):
    rows=[]
    for n in names:
        y=tab[n].values;err=tab[n+'_err'].values
        v=data();ix=v.inst=='ESPRESSO'
        v.loc[ix,'y']=y-np.median(y);v.loc[ix,'err']=err
        if n not in ('dace','tell'):v.loc[ix,'t']=tab.t.values
        for subset,s in [('V',v[ix].copy()),('KV',v)]:
            for pl in ('bcL','bcsL'):
                for extra in ['none','drs','unit','berv']:
                    add={}
                    if extra=='berv':add['berv']=np.zeros(len(s));add['berv'][s.inst=='ESPRESSO']=tab.berv
                    if extra in ('unit','drs'):
                        labs=tab[extra].value_counts().index
                        for label in labs[1:]:
                            add[label]=np.zeros(len(s));add[label][s.inst=='ESPRESSO']=(tab[extra].values==label)*1.
                    r=statsrow(s,pl,add=add)
                    d=y-tab.dace.values;corr=np.corrcoef(y,tab.dace.values)[0,1]
                    rows.append(dict(source=tag,method=n,subset=subset,model=pl,extra=extra,dace_diff=np.std(d,ddof=1),dace_r=corr,sig_med=np.median(err),**r))
    a=pd.DataFrame(rows)
    a.to_csv(DV/('models_'+tag+'.csv'),index=False)
    print(a[(a.model=='bcL')&(a.subset=='V')&(a.extra=='none')][['method','sig_med','dace_diff','dace_r','L','se_L','b','c','rms']].round(3).to_string(index=False),flush=True)
    return a
def extract():
    m=metadata().copy()
    m.to_csv(DV/'eso_metadata.csv',index=False)
    name='s1d_v1'
    z=blocks(cache=name)
    ans=aggregate(z)
    for k,v in ans.items():m[k]=v
    m.to_csv(DV/'spec_vel.csv',index=False)
    names=['dace','tell','ccf']+[k for k in ans if not k.endswith('_err')]
    rviews(m,names,name)
    return z
def check():
    rng=np.random.default_rng(620261213)
    d=rng.normal(0.,4.,len(metadata()))
    d-=d.mean()
    base=aggregate(blocks(cache='s1d_v1'))
    alt=aggregate(blocks(shift=d,cache='s1d_v1_inj'))
    out=pd.DataFrame(dict(truth=d,t=metadata().t))
    for k,x in base.items():
        if k.endswith('_err'):continue
        out[k]=alt[k]-x
        print(k,'slope',round(np.dot(out[k],d)/np.dot(d,d),4),'rms_err',round(np.std(out[k]-d),4),flush=True)
    out.to_csv(DV/'spec_inject.csv',index=False)
def vary():
    m=metadata().copy();names=[]
    for label,kwargs in [('fine',{'N':512}),('wide',{'N':2048}),('strict',{'threshold':2.25}),('loose',{'threshold':8.}),('flat',{'linear':True}),('plain',{})]:
        data0=blocks(cache='s1d_v1' if label=='plain' else 's1d_'+label,**kwargs)
        z=aggregate(data0,robust=label!='plain')
        for key in ['primary','optical','red','blue','green']:
            m[label+'_'+key]=z[key];m[label+'_'+key+'_err']=z[key+'_err'];names.append(label+'_'+key)
    m.to_csv(DV/'spec_variants.csv',index=False)
    rviews(m,names,'tests')
if __name__=='__main__':
    for arg in sys.argv[1:]:globals()[arg]()

