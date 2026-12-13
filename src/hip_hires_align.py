"""Register public HIRES echelle orders to a high S/N template of the target.
No absolute HIRES radial velocities are measured in this procedure. Shifts
include potentially very large wavelength-solution errors and instrumental drift.
"""
import numpy as np,pandas as pd
from pathlib import Path
from astropy.io import fits
from scipy.optimize import least_squares
from scipy.ndimage import gaussian_filter1d,uniform_filter1d,median_filter,binary_dilation
from scipy.interpolate import CubicSpline
from scipy.signal import correlate
from functools import lru_cache
from hip_specvel import ESODIR,arrays,metadata,C,DV,fwidth
from hip_koa import KODIR,meta
from dataclasses import dataclass
HD=DV/'hires'
HD.mkdir(exist_ok=True)
def locator(r,ccd=1,what='Flux'):
    return KODIR/(r.koaid[:-5]+f'_{ccd}_{what}.fits.gz')
def orders(r,ccd=1):
    p=locator(r,ccd);u=locator(r,ccd,'Err')
    if not p.exists():return
    with fits.open(p) as h:
        hd=h[0].header
        y=h[0].data.astype('f8')
        if not isinstance(y,np.ndarray) or y.ndim!=2:return
    if u.exists():
        e=fits.getdata(u).astype('f8')
        assert e.shape==y.shape
    else:
        e=np.full_like(y,np.inf)
    for j,f in enumerate(y):
        try:w=np.fromstring(' '.join(hd[f'WV_{a}_{j+1:02d}'] for a in [0,4]),sep=' ')
        except KeyError:continue
        if len(w)!=8:continue
        x=np.arange(0.,len(f))
        q=np.polynomial.polynomial.polyval(x,w)
        if not np.isfinite(q).all() or q[len(x)//2]<3300. or q[len(x)//2]>8500.: continue
        yield j,x,q,f,e[j],hd
@lru_cache(None)
def esoref():
    fn=HD/'hip_ref.npz'
    if not fn.exists():
        w,F,U,v=arrays()
        with fits.open(ESODIR/'ESPRESSO_16_s1d.fits') as a:air=a[1].data[0]['WAVE_AIR'].astype('f8')
        z=np.array([f/np.median(f[f>0]) for f in F])
        y=np.median(z,axis=0)
        val=np.isfinite(y)&(y>0.)
        y=np.interp(w,w[val],y[val])
        # Remove extremely broad variations in the echelle extraction.
        c=gaussian_filter1d(y,220.)
        y=y/np.maximum(c,.001*np.median(c))
        f=gaussian_filter1d(y,4.4)
        np.savez_compressed(fn,w=w,air=air,y=y,f=f,v=v)
    with np.load(fn) as h:return [h[k] for k in ['w','air','y','f','v']]
def air2ref(w):
    vac,air,_,_,_=esoref()
    return np.interp(w*(1.+41450./C),air,vac)
@lru_cache(None)
def smoothref():
    w,air,y,f,v=esoref()
    return CubicSpline(w,f,extrapolate=False)
def normcorr(x,y):
    # Correlation of x against a longer equal-spaced vector y in 'valid' mode.
    xx=x-x.mean()
    cc=correlate(y,xx,mode='valid',method='fft')
    def cnt(r):
        a=np.cumsum(np.r_[0.,r]);return a[len(x):]-a[:-len(x)]
    var=cnt(y**2)-cnt(y)**2/len(x)
    return cc/np.sqrt(np.maximum(var*(xx@xx),1.e-20))
def initial(x,q,f,span=6.,n=351,step=190):
    ref=smoothref()
    out=[]
    for i in range(n//2+8,len(x)-n//2-4,step):
        sl=slice(i-n//2,i+n//2+1)
        d=np.median(np.diff(q[sl]));base=np.median(f[sl])
        if not .010<d<.05 or not 0.<base<1e7:continue
        z=np.clip(f[sl]/base,-.1,4.)
        if not np.isfinite(z).all() or (z>=4.).sum()>10:continue
        coarse=q[i]+d*(np.arange(n)-n//2)
        # Linearize the initial dispersed wavelength for matching.
        u=np.interp(coarse,q[sl],z)
        u-=gaussian_filter1d(u,12.)
        w=int(span/d)
        j=np.arange(-n//2+1-w,n//2+w+1)
        r=ref(q[i]+d*j)
        if not np.isfinite(r).all():continue
        r-=gaussian_filter1d(r,12.)
        c=normcorr(u,r)
        k=c.argmax()
        xshift=0.
        if 0<k<len(c)-1:
            xshift=.5*(c[k-1]-c[k+1])/(c[k-1]+c[k+1]-2.*c[k])
        out.append([i,q[i],d*(k-w+xshift),c[k],d])
    return np.array(out)
def test(c=1,n=4):
    a=meta().iloc[:n]
    for i,r in a.iterrows():
        for j,x,q,f,e,h in orders(r,c):
            if c==1 and not 3860<np.median(q)<4040:continue
            if c==3 and not 6460<np.median(q)<6710:continue
            z=initial(x,q,f)
            if not len(z):continue
            print(i,j,round(np.median(q),3),'corr',np.round(np.quantile(z[:,3],[.1,.5,.9]),2),'shift A',np.round(z[:,2][::3],3))
if __name__=='__main__':test()

@lru_cache(None)
def wavebase(c):
    r=meta().iloc[0]
    g={int(np.rint(356730./np.median(q))):q for j,x,q,f,e,h in orders(r,c)}
    keys=list(range(91,75,-1) if c==1 else range(54,46-1,-1))
    assert all(n in g for n in keys)
    return {n:g[n] for n in keys}
def features(x):
    return np.polynomial.legendre.legvander((x-2028.)/2028.,4)
def estimate(x,q,f):
    z=initial(x,q,f,span=5.,n=281,step=135)
    if len(z)<7:return
    m=(z[:,3]>.70)&np.isfinite(z).all(1)
    if m.sum()<6:return
    dl=z[:,2]/z[:,1]*C/1000.
    # Reject telluric/cosmic/poorly reproduced patches.
    v=np.median(dl[m])
    m&=abs(dl-v)<max(2.3,min(3.*fwidth(dl[m]),4.))
    if m.sum()<6:return
    B=features(z[:,0])
    for delta in [1.5,.8,.6,.5]:
        wt=z[m,3]**6
        X=B[m]
        # Coefficients in km/s. Penalize high-order curvature.
        H=(X.T*wt)@X+np.diag([.00001,.008,.08,.50,1.5])
        u=np.linalg.solve(H,(X.T*wt)@dl[m])
        keep=(abs(B@u-dl)<delta)&(z[:,3]>.62)
        if keep.sum()<6:break
        m=keep
    if np.ptp(z[m,0])<1050:return
    if not np.isfinite(u).all():return
    return dict(shift=u[0],rms=np.sqrt(np.mean((B[m]@u-dl[m])**2)),corr=np.median(z[m,3]),ngood=int(m.sum()),
                xmin=z[m,0].min(),xmax=z[m,0].max(),**{f'c{j}':s for j,s in enumerate(u)})
def waveform(info,x,c,ordno):
    q=wavebase(c)[ordno]
    assert len(x)==len(q)
    u=np.array([info[f'c{j}'] for j in range(5)])
    return q*(1.+features(x)@u*1000./C)
def calibration(idx,r,c):
    base=wavebase(c)
    n0=sorted(base,reverse=True)
    dataset=list(orders(r,c))
    if not dataset:return []
    # Infer relative order numbers from good wavelength solutions, even when
    # some sensor rows lack a usable polynomial solution.
    ordno=int(np.median([np.rint(356730./q[len(q)//2])+j for j,x,q,f,e,h in dataset]))
    rows=[]
    for j,x,q,y,err,h in dataset:
        n=ordno-j
        if n not in base or len(base[n])!=len(y):continue
        m=estimate(x,base[n],y)
        if m is None:continue
        ww=waveform(m,x,c,n)
        m.update(obs=idx,ccd=c,koaid=r.koaid,j=j,order=n,start=ww[0],stop=ww[-1],
                 startcore=np.interp(m['xmin'],x,ww),endcore=np.interp(m['xmax'],x,ww),
                 original_med_kms=np.median((ww-q)/ww)*C/1.e3,
                 original_max_kms=np.max(abs(ww-q)/ww)*C/1.e3,
                 original_helio=h.get('HELIOVEL',np.nan),decode=h.get('DECKNAME',''))
        rows.append(m)
    return rows
def run_cal(c=1,partial=False):
    r=meta()
    f=HD/f'aligned_{c}{"_partial" if partial else ""}.csv'
    arr=[]
    ndata=0
    for idx,row in r.iterrows():
        if not locator(row,c).exists():continue
        ndata+=1
        rows=calibration(idx,row,c)
        arr.extend(rows)
    tab=pd.DataFrame(arr)
    tab.to_csv(f,index=False,float_format='%.10g')
    print('ccd',c,'available',ndata,'processed',tab.obs.nunique(),'orders',len(tab),'out',f,flush=True)
    print(tab.groupby('order').agg(N=('obs','size'),scatter=('rms','median'),cc=('corr','median'),mincc=('corr','min'),med=('original_med_kms','median'),unstable=('original_max_kms','max')).round(3).to_string())
    return tab

