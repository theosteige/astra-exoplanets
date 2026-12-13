"""Independent archival imaging and Gaia flags for the nearest neighbors."""
from pathlib import Path
import pandas as pd,numpy as np,sys,time,json
import hip_esa_epochs as esa
import tic197_archive as archive
from astropy.table import Table
from astropy.io import fits
T=425561347
BASE=Path('data/focused')/str(T)
A=BASE/'scene';A.mkdir(exist_ok=True)
HOME=Path('results/tic425561347')
P=HOME/'scene';P.mkdir(exist_ok=True)
def get_esa():
    flags=pd.read_csv('data/gaia/tic425_all_source_flags.csv.gz')
    f=pd.read_csv(HOME/'field.csv').sort_values('r').merge(flags,on='source_id',how='left')
    for j,k in [(1,'EPOCH_PHOTOMETRY'),(2,'EPOCH_PHOTOMETRY'),(0,'EPOCH_IMAGE'),(1,'EPOCH_IMAGE')]:
        row=f.iloc[j]
        assert row['has_'+k.lower()]==True
        esa.P=A/str(row.source_id);esa.P.mkdir(exist_ok=True)
        esa.GID=int(row.source_id)
        print(esa.GID,k,flush=True)
        if esa.delivery(k,'fits') is False:break
        if not (esa.P/(k+'_fits.zip')).exists():break
        time.sleep(3.)
def sky():
    archive.ARC=A
    archive.RA=286.073115744
    archive.DEC=-32.354282196
    for fn in (archive.skymapper,archive.legacy):
        try:fn()
        except Exception as e:print('fail',str(e)[:120],flush=True)
def counts():
    from tic425_phot import body,delta
    mm=[body(i)for i in range(3)]
    rec=[]
    for t in [425561347,110707531,72748794]:
        c=BASE.parent/str(t)/'sky'
        for p in list(c.glob('*/epoch.json'))+list(c.glob('*_epoch.json')):
            a=json.loads(p.read_bytes());z=pd.DataFrame(a['columns'])
            if t==425561347:ep=[(x.period,x.epoch,x.days) for x in mm]
            elif t==110707531:ep=[(18.295557,1494.312824,.17)]
            else:ep=[(47.824409,1399.2192,.18)]
            for band in ['g','bp','rp']:
                sub=z.dropna(subset=[band+'_mag','bjd_tdb_'+band])
                if len(sub)==0:continue
                tt=sub['bjd_tdb_'+band].to_numpy()-2457000.
                assert np.max(abs(tt))<10000
                y=sub[band+'_mag'].to_numpy()
                for j,(per,tc,d) in enumerate(ep):
                    u=np.abs(delta(tt,per,tc));idx=u.argmin()
                    rec.append(dict(tic=t,star=a['source_id'],j=j,band=band,n=len(y),epoch=tc,days=d,period=per,inside=sum(u<d/2),
                                 closest_hours=u[idx]*24.,time=tt[idx],mag=y[idx],median=np.median(y),p84=np.quantile(y,.84),max=y.max()))
    z=pd.DataFrame(rec);z.to_csv(P/'gaia.csv',index=False)
    print(z.query('j==0 and band=="g"').round(4).to_string(index=False))
if __name__=='__main__':
    for k in sys.argv[1:]:globals()[k]()
