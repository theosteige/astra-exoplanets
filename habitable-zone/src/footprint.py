"""Predict geometric TESS visits without requesting any photometry. Times are approximate."""
import numpy as np,pandas as pd,os,time,sys
import tess_stars2px as tp
from pathlib import Path
from select_stars import OUT
def project(t,first=1,last=111):
    sc=tp.TESS_Spacecraft_Pointing_Data()
    x=t.tic.to_numpy('int64');a=t.ra16.to_numpy();b=t.dec16.to_numpy()
    cora=t.pmra.fillna(0).to_numpy()/3.6e6/np.cos(np.deg2rad(b))
    code=t.pmdec.fillna(0).to_numpy()/3.6e6
    rows=[];st=time.monotonic()
    for k,sector in enumerate(sc.sectors):
        if not first<=sector<=last:continue
        view=sc.fpgObjs[k];tm=sc.midtimes[k];years=(tm-2457389.0)/365.25
        ra=(a+cora*years)%360;dec=b+code*years
        vec=np.vstack(view.sphereToCart(ra,dec))
        # Limit full focal-plane transforms to an 18.5 degree circle per camera.
        for j in range(4):
            xyz=np.asarray(view.rmat4[j])@vec
            ii=np.where(xyz[2]>np.cos(np.deg2rad(18.5)))[0]
            lon=(np.rad2deg(np.arctan2(xyz[1,ii],xyz[0,ii])))%360.
            lat=np.rad2deg(np.arcsin(xyz[2,ii].clip(-1,1)))
            for i,lo,la in zip(ii,lon,lat):
                if not view.star_in_fov(lo,la):continue
                ccd,ccdpx,_=view.mm_to_pix(j,view.optics_fp(j,lo,la))
                col,row=ccdpx[0]+45.,ccdpx[1]+1.
                edge=min(col-44.,2093.-col,row,2049.-row)
                if edge>0:rows.append((x[i],sector,j+1,ccd+1,col,row,tm-2457000.,edge))
        if sector%20==0 or sector==last:
            print('sector',sector,'rows',len(rows),'elapsed',round(time.monotonic()-st,1),'s',flush=True)
    return pd.DataFrame(rows,columns='tic sector camera ccd col row midpoint edge'.split())
def run():
    t=pd.read_csv(OUT/'stars.csv',dtype={'reserve':str})
    v=pd.read_csv(OUT/'visits.csv.gz')
    tmp=OUT/'projected.parquet'
    if tmp.is_file():p=pd.read_parquet(tmp)
    else:
        p=project(t)
        p.to_parquet(tmp,index=False)
    repeats=p[p.duplicated(['tic','sector'],keep=False)]
    print('overlapping camera reports',len(repeats),repeats.head(4).to_dict('records'),flush=True)
    repeats.to_csv(OUT/'camera_overlaps.csv',index=False)
    # A second detector at the same crossing is never an independent epoch.
    p=p.sort_values('edge',ascending=False).drop_duplicates(['tic','sector'])
    p['overlap']=p.set_index(['tic','sector']).index.isin(repeats.set_index(['tic','sector']).index)
    m=p.merge(v[['tic','sector','reserved']],on=['tic','sector'],how='outer',indicator=True)
    m['mode']=np.select([m['_merge']=='left_only',m.reserved==True],['ffi','reserved'],default='discovery')
    print('coverage',m.groupby(['_merge','mode'],observed=True).size().to_dict())
    assert sum(m['_merge']=='both')>.95*len(v)
    m.drop(columns=['_merge','reserved']).sort_values(['tic','sector']).to_csv(OUT/'footprint.csv.gz',index=False,float_format='%.6f',compression={'method':'gzip','mtime':0})
    h=m[(m['mode']=='ffi')&(m.edge>4)].merge(t[['tic','group','n']],on='tic')
    print('additional visits, unique stars',h.groupby('group').tic.agg(['size','nunique']).to_dict(),flush=True)
if __name__=='__main__':run()
