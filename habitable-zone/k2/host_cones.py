"""Bulk catalog-only Gaia DR4 and AllWISE positions inside 66 arcsec."""
from pathlib import Path
import gzip,json,io,sys,math,time
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from host_fields import roster,OUT,pin,RADIUS
from acquire import session,sha,stamp
from latek_candidates import sph

CATALOGS={
 'g4':('https://gea.esac.esa.int/tap-server/tap/sync','gaiadr4.gaia_source','source_id,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,phot_g_mean_mag,phot_rp_mean_mag,bp_rp,ruwe,ipd_frac_multi_peak,teff'),
 'w2':('https://irsa.ipac.caltech.edu/TAP/sync','allwise_p3as_psd','designation,ra,dec,w1mpro,w2mpro,w1sigmpro,w2sigmpro,cc_flags,ph_qual,ext_flg')
}
STEP=16


def query(tag,x):
    url,table,columns=CATALOGS[tag]
    inside="1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%.7f,%.7f,%.10f))"
    expr=' OR '.join(inside%(v.ra,v.dec,RADIUS/3600.)for v in x.itertuples())
    return url,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=f'SELECT TOP 25000 {columns} FROM {table} WHERE '+expr)


def get(tag,z,i,online):
    url,p=query(tag,z)
    dst=OUT/f'{tag}_{i:04}.csv.gz'
    meta=dst.with_suffix('.json')
    if dst.exists()and meta.exists():
        b=gzip.decompress(dst.read_bytes())
        q=json.loads(meta.read_bytes())
        assert q['params']==p and q['sha256']==sha(b)
    elif online:
        with session().get(url,params=p,timeout=(10,65))as resp:
            if not resp.ok:raise RuntimeError(str((resp.status_code,resp.content[:300])))
            b=resp.content
    else:raise ValueError('Catalog not staged '+str(dst))
    expected=CATALOGS[tag][2]
    if b.decode('utf-8-sig').splitlines()[0].lower()!=expected:
        raise ValueError('Unexpected data '+repr(b[:340]))
    f=pd.read_csv(io.BytesIO(b),dtype={'source_id':str,'designation':str,'ph_qual':str,'cc_flags':str})
    f.columns=[v.lower()for v in f]
    if len(f)>=25000:raise ValueError('Possible truncation')
    if 'source_id'in f:assert f.source_id.is_unique
    host=sph(z,'ra','dec');stars=sph(f,'ra','dec')
    neighbors=cKDTree(host).query_ball_point(stars,np.deg2rad((RADIUS+.02)/3600.))
    assert all(len(v)>0 for v in neighbors)
    f['epic']=[[z.iloc[k].epic for k in v]for v in neighbors]
    f=f.explode('epic')
    if online and not meta.exists():
        record=dict(utc=stamp(),url=url,params=p,sha256=sha(b),bytes=len(b),
                    requested=len(z),received=len(neighbors),with_match=f.epic.nunique())
        pin(dst,gzip.compress(b,compresslevel=6,mtime=0))
        pin(meta,(json.dumps(record,indent=2)+'\n').encode())
    return f


def survey(tag,online):
    x=roster()
    for i in range(0,len(x),STEP):
        for attempt in range(4):
            try:
                y=get(tag,x.iloc[i:i+STEP],i,online)
                break
            except Exception as error:
                if not online or attempt==3:raise
                print('retry',tag,i,type(error).__name__,flush=True)
                time.sleep(3*(attempt+1))
        print(tag,i,len(y),y.epic.nunique(),flush=True)
        if online:time.sleep(.3)


if __name__=='__main__':survey(sys.argv[1],'--retrieve'in sys.argv)
