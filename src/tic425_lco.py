"""Flux limits from LCO zs images at Gaia positions.

A static deblending experiment. These images are NOT in-transit observations.
"""
from tic425_near import RA,DEC,LOC,sep
from httpdata import *
import gaia,numpy as np,pandas as pd
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates,spline_filter
from scipy.optimize import least_squares
from functools import lru_cache
from types import SimpleNamespace as NS
from pathlib import Path
DATA=LOC.parent/'fop'; OUT=Path('results/tic425561347/lco');OUT.mkdir(parents=True,exist_ok=True)
SCALE=.389
R=19
J,I=np.mgrid[-R:R+1,-R:R+1].astype(float)
RAD=np.hypot(I,J)
@lru_cache(None)
def sky():
    q=f"SELECT TOP 30000 source_id,ra,dec,ref_epoch,pmra,pmdec,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ruwe FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{RA},{DEC},.176)) AND phot_g_mean_mag<21.5"
    d=gaia.query(q,'lco_field_425561347')
    assert len(d)<30000
    d['r']=sep(d.ra,d.dec)
    d=d.sort_values('r').reset_index(drop=True)
    print('sky',len(d),sum(d.phot_g_mean_mag<14),d.source_id[:3].tolist(),flush=True)
    return d
def wave(x,y,xx,yy):
    return np.hypot(xx-x,yy-y)
def load(site,listing=False):
    fs=list(DATA.glob('*LCO*'+site+'*fits*'))
    f,=[f for f in fs if f.suffix in ['.fits','.fz']]
    hd=fits.open(f,memmap=False)
    a=next(h for h in hd if getattr(h,'shape',None))
    h=a.header;w=WCS(h).celestial
    x,y=w.world_to_pixel_values(RA,DEC)
    row=dict(file=f.name,obs=h['DATE-OBS'],filter=h['FILTER'],ra=h['CRVAL1'],dec=h['CRVAL2'],x=float(x),y=float(y),usable=50<x<4046 and 50<y<4046,seeing=h['L1FWHM'],read=h['RDNOISE'],exp=h['EXPTIME'],sat=h['SATURATE'])
    if listing:hd.close();return row
    assert row['usable'] and h['FILTER']=='zs'
    # Floating-point FITS values follow BANZAI product convention. No absolute flux calibration used.
    z=sky().copy()
    dt=Time(h['DATE-OBS']).jyear-z.ref_epoch
    z['x'],z['y']=w.world_to_pixel_values(z.ra+dt*z.pmra.fillna(0.)/(3.6e6*np.cos(np.deg2rad(z.dec))),z.dec+dt*z.pmdec.fillna(0.)/3.6e6)
    tree=cKDTree(z[['x','y']])
    z['m']=z.phot_rp_mean_mag.fillna(z.phot_g_mean_mag-.8)
    z.loc[z.r.between(.05,5.),'m']=z.loc[z.r.between(.05,5.),'phot_g_mean_mag']-.8
    z['edge']=np.minimum.reduce([z.x,z.y,4095.-z.x,4095.-z.y])
    z['mix']=0.
    for r in z[(z.edge>49)&(z.m<15.)].itertuples():
        ix=tree.query_ball_point([r.x,r.y],8./SCALE)
        if len(ix)>1:z.loc[r.Index,'mix']=sum(10**(-.4*(z.m[ix]-r.m)))-1.
    data=a.data.astype(float);hd.close()
    return NS(d=z,img=data,tree=tree,h=h,row=row)
def patch(im,n):
    d=im.d.iloc[n];x,y=round(d.x),round(d.y)
    return im.img[y-R:y+R+1,x-R:x+R+1].copy(),d.x-x,d.y-y
def moment(p,x=0.,y=0.,b=None):
    if b is None:b=np.nanmedian(p[RAD>16])
    for j in range(4):
        q=np.exp(-((I-x)**2+(J-y)**2)/32.)*(p-b)
        x+=np.clip(1.35*((I-x)*q).sum()/q.sum(),-2.,2.)
        y+=np.clip(1.35*((J-y)*q).sum()/q.sum(),-2.,2.)
    f=(p-b)[np.hypot(I-x,J-y)<10].sum()
    return x,y,b,f
def inventory():
    a=pd.DataFrame([load(site,True) for site in ['SAAO','MCD','SSO','CTIO']])
    a.to_csv(OUT/'images.csv',index=False)
    for site in ['SAAO','SSO','CTIO']:
        im=load(site);d=im.d
        rows=[]
        for n in d[(d.edge>50)&(d.m<13.5)].nsmallest(100,'m').index:
            p,x,y=patch(im,n)
            xx,yy,sky,F=moment(p,x,y)
            rows.append(dict(index=n,r=d.r[n],m=d.m[n],mix=d.mix[n],x=x,y=y,dx=xx-x,dy=yy-y,flux=F,sky=sky,peak=p.max(),ratio=(p.max()-sky)/F))
        z=pd.DataFrame(rows);z.to_csv(OUT/(site+'_stars.csv'),index=False)
        print(site,'candidates',len(z),'sep',len(z[z.mix<.004]))
        print(z.head(5)[['index','m','r','mix','dx','dy','peak','flux','ratio']].round(4).to_string(index=False))
if __name__=='__main__'and'inventory'in sys.argv:inventory()
