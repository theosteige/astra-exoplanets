"""Color- and position-stressed contaminant-only flux ceilings in the C5 target apertures."""
import sys
import numpy as np
import pandas as pd
from fill_pixels_access import authorize,load,PLAN,TARGET,T0,DUR,emit,read,Path
from fill_pixels_model import window,masks,calibrate,predict,instrument,apertures
DEST=Path('findings/fill_return')
def audit(digest):
    authorize(digest)
    cam=load(TARGET);instrument(cam)
    current=calibrate(window(cam,T0,DUR,masks(cam)))
    catalog=read(PLAN/'neighbors.csv')
    star=catalog[catalog.radius.eq(0.)].iloc[0]
    summary=[];budget=[]
    radii={'core':1.55,'primary':2.35,'broad':3.35}
    for r in catalog[catalog.radius>0.].itertuples():
        pm=np.nan_to_num([r.pmra,r.pmdec])
        sky=np.array([r.ra,r.dec])+(cam.epoch-2017.5)*pm/3.6e6/[np.cos(np.deg2rad(r.dec)),1.]
        xy=np.array(cam.wcs.world_to_pixel_values(*sky))-cam.ref
        dmag=r.phot_g_mean_mag-star.phot_g_mean_mag
        ratio=10**(-.4*dmag)
        offsets=np.array(np.meshgrid(np.linspace(-.35,.35,5),np.linspace(-.35,.35,5))).reshape(2,-1).T
        images=np.array([np.maximum(0.,predict(current,xy+v))for v in offsets])
        for q in apertures(current):
            key=q['aperture']
            use=cam.mask if key=='pipeline'else cam.radius<radii[key]
            fraction=images[:,use].sum(axis=1)/np.maximum(1.,current.prf0[use].sum())
            central=fraction[12]
            j=np.argmax(fraction)
            m=ratio*fraction[j]
            need=q['depth_ppm']*1.e-6
            max_nominal=1.e6*m/(1.+m)
            max_1=1.e6*m*10**.4/(1.+m*10**.4)
            max_2=1.e6*m*10**.8/(1.+m*10**.8)
            deficit_mag=2.5*np.log10(need/(max(m,1.e-15)*(1.-need)))
            budget.append(dict(source_id=str(r.source_id),sep=r.radius,dmag_g=dmag,g_ratio=ratio,
                dx=xy[0],dy=xy[1],aperture=key,depth=q['depth_ppm'],err=q['err_ppm'],
                geometric_nominal=central,maximum=fraction[j],move_x=offsets[j][0],move_y=offsets[j][1],
                ppm_g=max_nominal,ppm_plus1mag=max_1,ppm_plus2mag=max_2,
                required_gain_mag=deficit_mag,below_1mag_2sigma=max_1<q['depth_ppm']-2.*q['err_ppm']))
    df=pd.DataFrame(budget)
    emit(DEST/'gaia_budget.csv',df)
    print(df[df.sep<30][['source_id','sep','aperture','depth','err','ppm_g','ppm_plus1mag','ppm_plus2mag','required_gain_mag']].round(3).to_string(index=False))
if __name__=='__main__':audit(sys.argv[1])
