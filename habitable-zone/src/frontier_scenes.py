"""Prepare static field geometry and flight-response calibrations, with no late exposure data."""
from frontier_predict import HERE,C,fd,late,f
from frontier_phase import TOP,hashf,utc
import ext_tess_pixels as xp
from get_lc import session,save,digest
from urllib.parse import urlencode
import json,math,io,gzip,time,sys
import numpy as np,pandas as pd
from astropy.coordinates import SkyCoord
FIELDS=HERE/'fields'
def write(p,o):
    save(p,(json.dumps(o,indent=1,allow_nan=False)+'\n').encode())
def catalog(r):
    base=FIELDS/f'{r.tic}.csv.gz'
    meta=FIELDS/f'{r.tic}.json'
    if meta.exists():
        m=json.loads(meta.read_bytes())
        assert hashf(base)==m['sha256']and m['source_id']==str(r.source_id)
        return m
    cols='source_id,ra,dec,pmra,pmdec,parallax,parallax_error,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ruwe,astrometric_excess_noise'
    sql=f"SELECT TOP 8000 {cols} FROM gaia.dr3lite WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra:.11f},{r.dec:.11f},0.055))"
    url="https://dc.g-vo.org/tap/sync?"+urlencode(dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=sql))
    a=session().get(url,timeout=(16,65))
    a.raise_for_status()
    if b'<INFO' in a.content:raise ValueError(a.content[:450])
    b=pd.read_csv(io.BytesIO(a.content),dtype={'source_id':'str'})
    assert 0<len(b)<8000 and b.source_id.nunique()==len(b)
    b['ref_epoch']=2016.
    b['bp_rp']=b.phot_bp_mean_mag-b.phot_rp_mean_mag
    b['sep']=SkyCoord(b.ra,b.dec,unit='deg').separation(SkyCoord(r.ra,r.dec,unit='deg')).arcsec
    b=b.sort_values(['sep','source_id'])
    assert b.source_id.iloc[0]==str(r.source_id) and b.sep.iloc[0]<.2,(r.tic,b.iloc[0][['source_id','sep']])
    buf=gzip.compress(b.to_csv(index=False).encode(),mtime=0)
    save(base,buf)
    m=dict(source_id=str(r.source_id),utc=utc(),url=url,raw=digest(a.content),sha256=digest(buf),rows=len(b),tic=r.tic,mag=r.tmag)
    write(meta,m)
    return m
def roster():
    z,_,_=fd.verify()
    p=pd.read_csv(C/'forecast.csv.gz')
    a=z.drop(columns='tic').merge(p[['order','source_id','tic']].drop_duplicates(),validate='one_to_one')
    assert len(a)==a.tic.nunique()==a.source_id.nunique()and a.order.min()>0
    return a
def geometry():
    l=late()
    jobs=[]
    for r in roster().itertuples(index=False):
        for v in l[l.order==r.order].itertuples(index=False):
            assert v.source_id==r.source_id
            dt=(v.mid+2457000.-2457389.)/365.25
            ra=(r.ra+dt*r.pmra/3.6e6/math.cos(math.radians(r.dec)))%360.
            de=r.dec+dt*r.pmdec/3.6e6
            url=f'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra:.8f}&dec={de:.8f}&x=13&y=13&units=px&sector={v.sec}'
            jobs.append(dict(tic=r.tic,source_id=str(r.source_id),order=r.order,ra=ra,dec=de,sector=v.sec,
               camera=v.cam,ccd=v.ccd,col=v.col,row=v.row,midpoint=v.mid,role='reserve',url=url))
    return jobs
def controls():
    return [r for r in xp.jobs()if r['role']=='control']
def prepare(part):
    FIELDS.mkdir(exist_ok=True,parents=True)
    if part=='fields':
        for i,r in enumerate(roster().itertuples(index=False)):
            try:
                print(r.tic,catalog(r)['rows'],flush=True)
            except Exception as e:
                print('failed',r.tic,str(e)[:170],flush=True)
                if i<1:raise
            time.sleep(.90)
    if part=='models':
        jobs=geometry()
        out={}
        print('visits',len(jobs),flush=True)
        for i,j in enumerate(jobs):
            _,g=xp.response(j)
            out[f"{j['tic']}/{j['sector']}"]=g
            if i%15==0:print(i,len(out),flush=True)
            time.sleep(.35)
        write(HERE/'instrument.json',out)
        write(HERE/'access.json',jobs)
if __name__=='__main__':prepare(sys.argv[1])
