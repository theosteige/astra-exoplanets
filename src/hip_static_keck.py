"""Iodine-free Keck/HIRES spectra independent of the ESPRESSO stack."""
import numpy as np,pandas as pd
from hip_hires_align import orders,estimate,HD,initial,smoothref,features,air2ref,esoref
from hip_koa import product,products,SP
from hip_spec_static import catalog,OUTPUT,ST,hp,C
from scipy.ndimage import gaussian_filter1d,maximum_filter1d,median_filter
import sys
def records():
    z=pd.read_csv(SP/'hires_extracts.csv')
    return z[z.iodin=='F']
def fetch():
    for j,r in records().iterrows():
        print(j,r.koaid,r.binning,r.deckname,flush=True)
        print('n products',len(products(r)),flush=True)
        for c in [2,3]:
            for tag in ['Flux','Err']:
                f=product(r,c,tag)
                if not f:continue
                print(f.name,f.stat().st_size,flush=True)
            d=list(orders(r,c))
            if d:print(len(d),len(d[0][1]),d[0][2][0],d[-1][2][-1],flush=True)
if __name__=='__main__' and 'fetch' in sys.argv:fetch()


from hip_raw import read,KODIR,io,save,sha,fits,guard
from scipy.signal import find_peaks
import json
def raw(j):
    r=records().loc[j]
    if not (KODIR/r.koaid).is_file():guard()
    url,payload,buf=read(r)
    assert buf[:6]==b'SIMPLE'
    if not (KODIR/r.koaid).is_file():
        save(KODIR/r.koaid,payload)
        save((KODIR/r.koaid).with_suffix('.fits.meta.json'),json.dumps(
            dict(url=url,name=r.koaid,date=r.utdatetime,sha256=sha(payload),bytes=len(payload)),indent=1).encode())
    with fits.open(io.BytesIO(buf)) as h:
        assert h[0].header['TARGNAME'].upper().strip()=='HIP8152'
        assert h[0].header['BINNING'].replace(' ','')=='3,1'
        data=h[2].data.astype('f8')
        return data,h[0].header
def peak(z,x):
    m=np.nanmedian(z[x-55:x+55,:685],axis=0)
    m[:6]=0.;m[681:]=0.
    inds,g=find_peaks(m,prominence=100,distance=16)
    return inds,g['prominences']
def info():
    for idx in records().index:
        z,h=raw(idx)
        print(idx,z.shape,'gain',h.get('CCDGN02'),'noise',h.get('CCDRN02'),flush=True)
        for x in [400,1300,2050,2700,3600]:
            p,ss=peak(z,x)
            print(x,len(p),p.tolist(),np.round(np.percentile(ss,[0,50,100])),flush=True)
if __name__=='__main__' and 'raw' in sys.argv:info()


from hip_raw_extract import trace
from hip_hires_align import fwidth
import warnings
MID=[51,100,147,192,236,279,320,360,399,437,473,509,543,576,609,641,671]
def trace_order(z,h,mid):
    # Extract a narrow band for the two HIRES exposures without iodine.
    x=np.arange(4056)
    y=(x-2048.)/1.e3
    g=mid-(12.25-mid/204.)*y-.44*y*y
    xp=np.rint(g).astype(int)[:,None]+np.arange(-12,13)
    a=z[x[:,None],np.clip(xp,0,z.shape[1]-1)]
    a[(xp<5)|(xp>682)]=np.nan
    zero=np.nanmedian(z[:4056,693:710])
    cen,scatter=trace(a,xp[:,12],xp,g,zero)
    dist=abs(xp-cen[:,None])
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        local=np.nanmedian(np.where(dist>=6.5,a,np.nan),axis=1)
    b=median_filter(np.nan_to_num(local,nan=zero),size=29)
    aper=np.clip(4.4-dist,0.,1.)
    counts=(a-b[:,None])*h['CCDGN02']
    ok=np.isfinite(a)&(a<65000.)
    flux=np.sum(np.where(ok,aper*counts,0.),axis=1)
    var=np.sum(aper**2*np.where(ok,np.maximum(counts,0.)+h['CCDRN02']**2,0.),axis=1)
    keep=(np.sum(aper*ok,axis=1)>7.8)&(flux>0.)
    # Isolated upward cosmic rays only. Retain deep line cores.
    md=median_filter(flux,5)
    bad=~keep|(flux>1.3*md+6.*np.sqrt(var))
    f=np.interp(x,x[~bad],flux[~bad])
    return x,f,bad,np.sqrt(var),scatter
def rough(n,x):
    k=x-2028.
    return 356725./n*(1.+(1.316*k-.0000276*k*k)/C)
def check():
    z,h=raw(3)
    for i in [1,6,10,14]:
        x,f,bad,err,ss=trace_order(z,h,MID[i])
        print('row',i,'trace',round(ss,4),'sn',round(np.nanmedian(f/np.maximum(err,1.))),'bad',bad.sum())
        for n in range(54+i,59+i):
            b=initial(x,rough(n,x),f,span=6.,n=311,step=200)
            print(n,round(np.median(b[:,3]),3),np.round(b[::5,2],3))
if __name__=='__main__' and 'check' in sys.argv:check()


from scipy.interpolate import CubicSpline
def extract(idx,sigma=0.):
    z,h=raw(idx)
    _,w,dv=catalog()
    alpha=air2ref(w)
    total=np.zeros_like(w);norm=np.zeros_like(w);rows=[]
    for order,mid in enumerate(MID,56):
        if order>=73:continue
        x,f,bad,err,res=trace_order(z,h,mid)
        q=rough(order,x)
        s=estimate(x,q,f)
        if s is None:
            print('unusable',idx,order)
            continue
        u=np.array([s['c'+str(k)] for k in range(5)])
        wave=q*(1.+features(x)@u/C)
        assert np.all(np.diff(wave)>0.)
        c=np.interp(alpha,wave,x,left=-1.,right=-1.)
        ok=(c>max(138.,s['xmin']-70.))&(c<min(3920.,s['xmax']+70.))
        ok&=np.interp(c,x,maximum_filter1d(bad.astype(float),size=17))==0.
        ctr=gaussian_filter1d(f,270.)
        ff=f/np.maximum(ctr,2.)
        ff=gaussian_filter1d(ff,sigma/1.315) if sigma>0. else ff
        val=CubicSpline(x,ff)(c)
        ok&=(val>.02)&(val<1.7)
        # Normalize each order, with an identical Gaussian continuum as
        # used for the library and coadded VLT data, before splicing.
        zi=np.arange(int((wave[-1]-wave[0])/np.mean(wave)*C/dv)+1)
        a=np.log(wave[0])+zi*dv/C
        v=hp(CubicSpline(wave,ff)(np.exp(a)))
        y=CubicSpline(a,v)(np.log(alpha[ok]))
        wt=np.interp(c[ok],x,ctr)**2/np.maximum(1.,np.interp(c[ok],x,err)**2)
        used=bool(s['rms']<.45 and s['corr']>.82 and res<.10)
        if used:
            total[ok]+=y*wt
            norm[ok]+=wt
        s.update(order=order,res=res,bad=bad.sum(),n=ok.sum(),used=used,sn=np.median(f/np.maximum(err,1.)))
        rows.append(s)
    mask=norm>0.
    y=total/np.maximum(norm,1.e-8)
    print(idx,h['DATE-OBS'],int(mask.sum()),len(rows),flush=True)
    df=pd.DataFrame(rows)
    print(df[['rms','corr','res','sn']].median().round(4).to_dict())
    df.to_csv(OUTPUT/('keck_'+str(idx)+'_status.csv'),index=False)
    np.savez(ST/('keck_'+str(idx)+'.npz'),y=y,mask=mask,wt=norm)
if __name__=='__main__' and 'extract' in sys.argv:
    for idx in records().index:extract(idx,0. if idx==0 else 1.35)

