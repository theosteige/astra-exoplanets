"""Vectorized tess-point projection, with TIC motion over the J2000 to 2022.5 interval."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import tess_stars2px as tile
from block19_catalog import DEST,read,emit,pin,sha
from nearby_catalog import sph


def projected(x,dt):
    # Use instrument matrices and polynomials from the package. Equivalent
    # vectorization is used in the companion FFI allocation's cohort code.
    z=x[['ra','dec']].copy()
    z['ra']+=dt*x.pmra.fillna(0.)/(3.6e6*np.cos(np.deg2rad(x.dec)))
    z['dec']+=dt*x.pmdec.fillna(0.)/3.6e6
    cart=sph(z,'ra','dec')
    pointing=tile.TESS_Spacecraft_Pointing_Data()
    out=[]
    for sec,f in zip(pointing.sectors,pointing.fpgObjs):
        if sec>110:break
        for c in range(4):
            a,b,cosine=f.rmat4[c]@cart.T
            ix=np.flatnonzero((cosine>.95)&(np.maximum(abs(a),abs(b))<.222*cosine))
            if not len(ix):continue
            slope=np.array([a[ix],b[ix]])/cosine[ix]
            k=f.optcon[c]
            mm=f.make_az_asym(c,-slope*k[0]*np.polynomial.polynomial.polyval(np.sum(slope**2,axis=0),k[1:]))
            quadrant=np.where(mm[1]>=0,np.where(mm[0]>=0,0,1),np.where(mm[0]>=0,3,2))
            for j in np.unique(quadrant):
                selected=quadrant==j
                px=f.xyrotate(f.ccdang[c][j],mm[:,selected]-f.ccdxy0[c][j,:,None])/f.pixsz[c][j,:,None]-.5
                col,row=px[0]+45.,px[1]+1.
                ids=ix[selected]
                ok=(col>=57.)&(row>=13.)&(col<=2081.)&(row<=2037.)
                if not np.any(ok):continue
                out.append(pd.DataFrame(dict(epic=x.epic.to_numpy()[ids[ok]],sector=int(sec),camera=int(c+1),
                                     ccd=int(j+1),col=col[ok],row=row[ok])))
    f=pd.concat(out,ignore_index=True)
    assert not f.duplicated(['epic','sector']).any()
    return f


def run():
    x=read(DEST/'potential.csv.gz')
    fast=projected(x,6.5);corrected=projected(x,22.5)
    old=read(DEST/'footprint.csv.gz')
    key=['epic','sector','camera','ccd']
    z=old.merge(fast,on=key,how='outer',indicator=True)
    q=z[z._merge=='both']
    diff=np.hypot(q.col_x-q.col_y,q.row_x-q.row_y)
    changes=corrected.merge(old,on=key,how='outer',indicator=True)
    cal=dict(package_sha256=sha(Path(tile.__file__).read_bytes()),reference_utc_epoch_yr=2000.,
             initial_pm_years=6.5,final_pm_years=22.5,nominal_epoch_yr=2022.5,
             initial_full=len(old),initial_fast=len(fast),eligible_pairs=len(corrected),
             compared=len(q),max_error_pixel=float(diff.max()),median_error_pixel=float(diff.median()),
             altered=int((changes._merge!='both').sum()),
             note='The initial engine label assumed TIC epoch 2016, so its nominal 2022.5 projection is actually 2006.5. Use only the +22.5 yr projection for ranking. Sector-level eclipses are never examined in this calculation.')
    print(cal,flush=True)
    assert len(q)>=.999*len(old)and diff.max()<.05
    emit(DEST/'corrected.csv.gz',corrected)
    pin(DEST/'correction.json',(json.dumps(cal,indent=2)+'\n').encode())


if __name__=='__main__':run()
