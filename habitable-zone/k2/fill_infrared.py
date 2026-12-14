"""Check a flagged AllWISE blend against source catalogs only."""
import sys,json,io,gzip
from pathlib import Path
import numpy as np
import pandas as pd
from fill_plan import PLAN,read,pin,save,sha
from acquire import stamp,session
HERE=PLAN/'infrared'
RADIUS=10./3600.


def query(tag,url,params,online):
    p=HERE/(tag+'.json')
    f=HERE/(tag+'.csv.gz')
    if p.exists():
        r=json.loads(p.read_bytes())
        assert r['url']==url and r['params']==params
        if not r['ok']:return
        b=gzip.decompress(f.read_bytes())
        assert r['sha256']==sha(b)
    else:
        if not online:raise RuntimeError(tag+' not staged')
        r=dict(utc=stamp(),url=url,params=params,ok=False)
        try:
            with session().get(url,params=params,timeout=(8,40))as response:
                b=response.content
                r.update(status=response.status_code,sha256=sha(b),size=len(b))
                if response.ok and not b.lstrip().startswith(b'<')and len(b)>5 and len(b)<150000:
                    x=pd.read_csv(io.BytesIO(b),dtype=str)
                    assert len(x)<2500 and len(x.columns)>=2
                    r.update(ok=True,rows=len(x))
                    pin(f,gzip.compress(b,mtime=0))
                else:r['detail']=b.decode('utf-8',errors='replace')[:700]
        except Exception as ex:r['error']=type(ex).__name__
        save(p,r)
        if not r['ok']:
            print(tag,'error',r.get('detail','')[-250:],flush=True)
            return
    return pd.read_csv(io.BytesIO(b),dtype=str)


def run(online):
    y=read(PLAN/'sample.csv')
    r,=y[y.epic=='212663784'].itertuples()
    ir=pd.read_csv(PLAN/'gaia/w2_0007.csv.gz')
    other=ir.loc[ir.designation=='J135625.09-090735.5'].iloc[0]
    items=[]
    fields='[objID,raMean,decMean,nDetections,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,zMeanPSFMag,yMeanPSFMag]'
    source='https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv'
    options=dict(ra=r.ra16,dec=r.dec16,radius=RADIUS,columns=fields)
    catalogue=[('ps1',source,options,'raMean','decMean')]
    for name,table,cols in [('allwise','allwise_p3as_psd','designation,ra,dec,nb,na,w1rchi2,w2rchi2,w1snr,w2snr,w1mpro,w2mpro,cc_flags,ph_qual,ext_flg'),
          ('wise2010','allsky_4band_p3as_psd','designation,ra,dec,nb,na,w1mpro,w2mpro,cc_flags,ph_qual,ext_flg'),
          ('catwise','catwise_2020','source_name,ra,dec,w1mpro,w2mpro,pmra,pmdec'),
          ('unwise','unwise_2019','ra,dec,flux_w1,flux_w2')]:
        sql="SELECT TOP 2500 %s FROM %s WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%.8f,%.8f,%.10f))"%(cols,table,r.ra16,r.dec16,RADIUS)
        catalogue.append((name,'https://irsa.ipac.caltech.edu/TAP/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql),'ra','dec'))
    for key,url,params,a,b in catalogue:
        f=query(key,url,params,online)
        if f is None:continue
        sep=lambda u,v:3600*np.hypot((f[a].astype(float)-u)*np.cos(np.deg2rad(v)),f[b].astype(float)-v)
        f['sep_target_2016']=sep(r.ra16,r.dec16)
        f['sep_secondary_wise']=sep(other.ra,other.dec)
        print(key,f.to_string(index=False)[:520],flush=True)
        items.append(dict(catalog=key,count=len(f),nearsecond=int((f.sep_secondary_wise<1.).sum()),
           min_secondary=float(f.sep_secondary_wise.min())if len(f)else None))
    save(HERE/'summary.json',items)
    # Retain the original invalid-column response. Query only positions.
    sql="SELECT TOP 2500 ra,dec FROM unwise_2019 WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%.8f,%.8f,%.10f))"%(r.ra16,r.dec16,RADIUS)
    c=query('unwise_position','https://irsa.ipac.caltech.edu/TAP/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql),online)
    if c is not None:
        s=3600*np.hypot((c.ra.astype(float)-other.ra)*np.cos(np.deg2rad(other.dec)),c.dec.astype(float)-other.dec)
        save(HERE/'position.json',dict(rows=len(c),within1=int((s<1.).sum()),nearest=float(s.min())if len(s)else None))
        print('unwise_position',len(c),s.min())


if __name__=='__main__':run('--online'in sys.argv)
