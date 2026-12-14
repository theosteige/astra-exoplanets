"""Batch positional and stellar metadata for the static C5+C18 audit. No epoch photometry."""
from pathlib import Path
import sys,time
from reseed_catalog import DEST,read
import host_cones as cones


def targets():
    x=read(DEST/'candidates.csv.gz')
    x=x[x.static_pass].copy()
    assert len(x)==159 and x.epic.is_unique
    x['ra']=x.ra16;x['dec']=x.dec16
    return x.reset_index(drop=True)


def collect(online=False):
    x=targets();frames=[]
    url,table,cols=cones.CATALOGS['g4']
    cols+=',tentative_parallax_bias,ipd_gof_harmonic_amplitude,astrometric_excess_noise,unreliable_astrometry,unreliable_g_photometry,logg,ag'
    cones.CATALOGS['rs']=(url,table,cols)
    cones.OUT=DEST/'gaia'
    if online:cones.OUT.mkdir(parents=True,exist_ok=True)
    for i in range(0,len(x),cones.STEP):
        a=x.iloc[i:i+cones.STEP]
        for attempt in range(3):
            try:
                y=cones.get('rs',a,i,online)
                break
            except Exception as err:
                if attempt==2 or not online:raise
                print('Retry',i,type(err).__name__,str(err)[:70],flush=True)
                time.sleep(3.*(attempt+1))
        frames.append(y)
        if online:
            print('Catalog',i,len(y),y.epic.nunique(),flush=True)
            time.sleep(.5)
    y=cones.pd.concat(frames,ignore_index=True)
    assert not y.duplicated(['epic','source_id']).any()
    return x,y


if __name__=='__main__':collect('--retrieve'in sys.argv)
