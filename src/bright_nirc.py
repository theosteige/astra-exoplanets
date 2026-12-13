"""Detector-level checks for TOI-4297 with public NIRC2 exposures.

Service et al. 2016 post-realignment distortion maps and PA convention.
Dither-median sky, no site-specific flat. A contrast diagnostic only.
No speckle subtraction during registration beyond bad-pixel rejection.
"""
from bright_koa_raw import DIR,read,fits,pd,np
from bright_keck import O,coord
from scipy.ndimage import map_coordinates as interp,gaussian_filter,median_filter,maximum_filter
from scipy.optimize import least_squares
from pathlib import Path
from functools import lru_cache
import sys,warnings
S=.009971
N=251
YY,XX=np.mgrid[-N:N+1,-N:N+1].astype(float)
RR=np.hypot(XX,YY)
@lru_cache(None)
def distortion():
    return [np.ascontiguousarray(fits.getdata(DIR/f'nirc2_distort_{k}_post20150413_v1.fits'),dtype='f8')for k in 'XY']
def distortion_corrected(xc,yc,h):
    pa=np.radians(h['ROTPOSN']-h['INSTANGL']-.262)
    # Output horizontal offsets west, vertical offsets north.
    x0=XX*np.cos(pa)+YY*np.sin(pa)
    y0=-XX*np.sin(pa)+YY*np.cos(pa)
    dx,dy=distortion()
    X=xc+interp(dx,[[yc],[xc]],order=1)[0]+x0
    Y=yc+interp(dy,[[yc],[xc]],order=1)[0]+y0
    x=xc+x0;y=yc+y0
    for j in range(2):
        u=[y,x]
        x=X-interp(dx,u,order=1,mode='nearest')
        y=Y-interp(dy,u,order=1,mode='nearest')
    return y,x
def raw(r):
    a,h=fits.getdata(DIR/(r.koaid+'.gz'),header=True)
    assert a.shape==(1024,1024) and h['CAMNAME']=='narrow' and h['ROTMODE']=='position angle'
    a=a.astype('f8')
    z=gaussian_filter(np.clip(a,-200.,12000.),2.0)
    y,x=np.unravel_index(z.argmax(),a.shape)
    return a,h,x,y
def center(a,x,y):
    v,u=np.mgrid[-7:8,-7:8].astype(float)
    z=a[y-7:y+8,x-7:x+8]
    high=np.percentile(z,97)
    def resid(w):
        xo,yo,peak,rx,ry,bg=w
        return ((z-bg-peak*np.exp(-.5*((u-xo)**2/rx**2+(v-yo)**2/ry**2)))/high).ravel()
    r=least_squares(resid,[0.,0.,high,2.,2.,high*.06],bounds=([-4,-4,high*.45,.6,.6,-high],[4,4,high*5.,6.,6.,high]),loss='soft_l1',f_scale=.04)
    xo,yo,pk,rx,ry,bg=r.x
    return x+xo,y+yo,pk,rx,ry,bg
def process(name,q):
    allframes=[raw(r)for r in q.itertuples()]
    records=[]
    stacks=[]
    for j,(a,h,x,y)in enumerate(allframes):
        other=[b for b,_,i,l in allframes if np.hypot(i-x,l-y)>175.]
        if len(other)<2:continue
        # Match frame backgrounds away from stars and reject fixed defects.
        sky=np.median(other,axis=0)
        z=a-sky;z-=np.median(z)
        scale=1.4826*np.median(abs(z))
        xc,yc,peak,rx,ry,bg=center(z,x,y)
        if not (peak>max(15.*scale,350.) and .65<rx<5. and .65<ry<5.):
            print('no usable guide star core',h['KOAID'],x,y,[peak,scale,rx,ry],flush=True)
            continue
        med=median_filter(z,size=3)
        bad=(abs(z-med)>np.maximum(10.*scale,.8*abs(med)))|~np.isfinite(z)
        z[bad]=med[bad]
        yy,xx=distortion_corrected(xc,yc,h)
        im=interp(z,[yy,xx],order=3,cval=np.nan)
        flux=im[RR<14].sum()-np.nanmedian(im[(RR>17)&(RR<24)])*sum((RR<14).ravel())
        assert flux>0
        im/=flux
        stacks.append(im)
        records.append(dict(frame=h['KOAID'],name=name,band=h['FILTER'][0],koatime=h['UT'],position=h['ROTPOSN']-h['INSTANGL']-.262,
             skyframes=len(other),x=xc,y=yc,peak=peak,fwhm=2.355*np.sqrt(rx*ry),flux=flux,bg=bg,noise=scale,bad=bad.sum(),peakratio=peak/flux))
    g=np.stack(stacks)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        med=np.nanmedian(g,axis=0)
        rms=1.4826*np.nanmedian(abs(g-med),axis=0)
        floor=np.median([r['noise']/r['flux'] for r in records])
        mask=abs(g-med)<3.8*np.maximum(floor*.82,rms)
        clean=np.nanmean(np.where(mask,g,np.nan),axis=0)
    np.savez_compressed(O/(name+'_AO.npz'),ims=g.astype('f4'),med=med.astype('f4'),avg=clean.astype('f4'))
    d=pd.DataFrame(records);d.to_csv(O/(name+'_KOA.csv'),index=False)
    print(name,len(d),d[['x','y','peak','fwhm','flux','noise','peakratio']].median().round(5).to_list(),flush=True)
def run():
    q=read()
    for (date,b),g in q.groupby([q.date_obs.str[:10],q['filter'].str[0]]):
        name=date.replace('-','')+'_'+b
        if not (O/(name+'_AO.npz')).exists():process(name,g)
if __name__=='__main__':run()
