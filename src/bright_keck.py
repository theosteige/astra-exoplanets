"""Assess a specific Gaia DR4 neighbour in the public 2021 Keck composite.

Uses a projected empirical core, compared to all random angles at that
separation. This is forced photometry, independent of blind contrast limits.
The DR4 astrometry is low precision. The Gaia epoch and position angle
scan are sensitivity diagnostics only.
"""
import numpy as np,pandas as pd,json
from pathlib import Path
from scipy.ndimage import map_coordinates,gaussian_filter
from scipy.optimize import least_squares
from astropy.io import fits
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from astropy import units as u
B=28116365
N=2355423016463235072
D=Path('data/focused')/str(B)/'fop';O=Path('results/bright/keck');O.mkdir(parents=True,exist_ok=True)
def coord(a,t):
    t=Time(t);s=t.jyear-a.ref_epoch
    # Tangent-plane apparent location relative to catalog, including parallax
    ra,de=np.radians([a.ra,a.dec])
    x,y,z=get_body_barycentric('earth',t).xyz.to_value(u.au)
    e=a.pmra*s+a.parallax*(x*np.sin(ra)-y*np.cos(ra))
    n=a.pmdec*s+a.parallax*((x*np.cos(ra)+y*np.sin(ra))*np.sin(de)-z*np.cos(de))
    return np.array([e,n])*.001
def main():
    f=next(D.glob('*K.fits'));a,h=fits.getdata(f,header=True);a=a.astype('f8')
    g=pd.read_csv('data/gaia/dr4_28116365_125.csv.gz')
    p=g[g.source_id==2355423016462279552].iloc[0]
    q=g[g.source_id==N].iloc[0]
    assert h['ROTMODE']=='position angle'
    pa=h['ROTPOSN']-h['INSTANGL']
    scale=.009942;date='2021-08-28T11:00:00'
    d0=np.array([(q.ra-p.ra)*np.cos(np.radians(p.dec)),q.dec-p.dec])*3600.
    dp=d0+coord(q,date)-coord(p,date)
    def pix(d,angle=pa):
        e,n=d;c,s=np.cos(np.radians(angle)),np.sin(np.radians(angle))
        return np.array([-e*c+n*s,e*s+n*c])/scale
    y0,x0=np.array(np.unravel_index(a[770:820,770:820].argmax(),(50,50)))+770
    y,x=np.mgrid[-5:6,-5:6].astype('f8')
    u=a[y0-5:y0+6,x0-5:x0+6]
    def resid(z):
        x1,y1,amp,sigma,base=z
        return (u-base-amp*np.exp(-.5*((x-x1)**2+(y-y1)**2)/sigma**2)).ravel()
    fc=least_squares(resid,[0.,0.,u.max(),2.0,0.])
    xc,yc=np.array([x0,y0])+fc.x[:2]
    print('center, core FWHM, PA',xc,yc,fc.x[3]*2.355*scale,pa)
    print('east,north',d0,dp,'pixel',pix(dp))
    a=a[445:1145,445:1145];xc-=445;yc-=445
    y,x=np.indices(a.shape);rad=np.hypot(x-xc,y-yc)
    # Radial profile via annular medians, remove except central core.
    ii=np.round(rad).astype(int)
    prof=np.array([np.median(a[ii==k]) if k else np.max(u) for k in range(280)])
    assert np.all(np.isfinite(prof))
    aa=a-np.interp(rad,np.arange(280),prof)
    def interp(im,x,y):
        return map_coordinates(im,[yc+y,xc+x],order=3)
    def make(sz=8):
        yy,xx=np.mgrid[-sz:sz+1,-sz:sz+1].reshape(2,-1)
        core=interp(a,xx,yy)
        V=np.array([np.ones_like(xx),xx,yy,xx*yy,xx*xx,yy*yy]).T
        k=core-V@np.linalg.lstsq(V,core,rcond=None)[0]
        k/=k@core
        def flux(dx,dy,im=aa):
            dx,dy=np.asarray(dx).reshape(-1,1),np.asarray(dy).reshape(-1,1)
            return interp(im,dx+xx,dy+yy)@k
        return flux
    results=[]
    for name,xy in [('moving',pix(dp)),('static',pix(d0)),('corefeature',[9.,22.])]:
        r=np.hypot(*xy)
        for sz in (8,6,11):
            fn=make(sz)
            phi=2*np.pi*np.arange(int(r))/int(r)
            off=fn(r*np.cos(phi),r*np.sin(phi))
            med=np.median(off);err=1.4826*np.median(abs(off-med))
            q0=fn(*xy)[0]-med
            gx,gy=np.mgrid[-5:5:.5,-5:5:.5].reshape(2,-1)
            ok=(gx**2+gy**2<=25.)
            raw=fn(xy[0]+gx[ok],xy[1]+gy[ok])-med
            best=raw.argmax()
            q5=max(q0,0.)+5*err
            r0=dict(name=name,dx=xy[0],dy=xy[1],sep=r*scale,sz=sz,core=fn(0.,0.,a)[0],amplitude=q0,sigma=err,empstd=off.std(),snr=q0/err,
                 rank=(off>=q0+med).mean(),delta_mag5=-2.5*np.log10(q5),delta_mag3=-2.5*np.log10(max(q0,0.)+3*err),
                 max5=raw.max()/err,max_x=xy[0]+gx[ok][best],max_y=xy[1]+gy[ok][best],
                 curve=np.interp(r*scale,*np.loadtxt(next(D.glob('*K_plot.tbl')),skiprows=9,delimiter=',').T[:2]))
            results.append(r0)
            if sz==8:pd.DataFrame(dict(theta=phi,flux=off)).to_csv(O/f'{name}.csv',index=False)
    z=pd.DataFrame(results);assert np.isfinite(z.snr).all();z.to_csv(O/'forced.csv',index=False)
    print(z[['name','sep','sz','amplitude','sigma','snr','rank','delta_mag5','max5','curve']].round(6).to_string(index=False))
    out=dict(center_xy=[xc+445,yc+445],east_north_ref=d0.tolist(),east_north_Keck=dp.tolist(),scale=scale,pa=pa,date=date,src=str(f))
    (O/'coords.json').write_text(json.dumps(out,indent=1))
if __name__=='__main__':main()
