"""Metadata and static source references for a northern precision RV search."""
from pathlib import Path
import csv,io,gzip,os,json,hashlib,re,math,datetime,time
from collections import defaultdict,Counter
import numpy as np
import requests
D=Path('north')
H=Path(os.environ['HIST'])if 'HIST'in os.environ else None
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(b):return hashlib.sha256(b).hexdigest()
def dig(p):return sha(p.read_bytes())
def read(p):
    b=Path(p).read_bytes()
    if str(p).endswith('.gz'):b=gzip.decompress(b)
    return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
def write(p,rows):
    f=io.StringIO(newline='');w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    b=f.getvalue().encode();p.write_bytes(gzip.compress(b,mtime=0)if p.suffix=='.gz'else b)
def jwrite(p,d):p.write_text(json.dumps(d,indent=2,sort_keys=True)+'\n')
def num(x,default=np.nan):
    try:return float(x)
    except (TypeError,ValueError):return default
def get(url,params=None,timeout=25):
    info=dict(url=requests.Request('GET',url,params=params).prepare().url,utc=now())
    try:r=requests.get(url,params=params,timeout=(6,timeout),headers={'User-Agent':'CoolHostArchiveStudy/1.0'})
    except Exception as exc:return dict(info,error=type(exc).__name__),b''
    info.update(status=r.status_code,sha256=sha(r.content),nbytes=len(r.content))
    return info,r.content
def nasa():
    col='pl_name,hostname,tic_id,hd_name,hip_name,gaia_dr3_id,ra,dec,sy_pmra,sy_pmdec,sy_dist,sy_tmag,sy_vmag,sy_gaiamag,sy_jmag,st_mass,st_rad,st_teff,st_rotp,pl_orbper,pl_tranmid,pl_rade,pl_bmasse,pl_bmasseerr1,pl_bmassprov,pl_rvamp,pl_rvamperr1,rv_flag,tran_flag,ttv_flag,sy_pnum,pl_refname'
    base='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
    for key,cond in [('hosts','default_flag=1 AND tran_flag=1 AND dec>-40 AND st_teff<5100'),('rv_refs','rv_flag=1 AND dec>-40 AND st_teff<5100 AND tran_flag=1 AND pl_rvamp is not null')]:
        d,b=get(base,dict(query='SELECT '+col+' FROM ps WHERE '+cond,format='csv'),60)
        print(key,d.get('status'),len(b),b[:80],flush=True)
        if d.get('status')==200 and b.startswith(b'pl_name,hostname'): (D/(key+'.csv.gz')).write_bytes(gzip.compress(b,mtime=0))
        jwrite(D/(key+'.json'),d)
def schema():
    items=[]
    for url in ['https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync','https://tapvizier.u-strasbg.fr/TAPVizieR/tap/sync','https://tapvizier.cfa.harvard.edu/TAPVizieR/tap/sync','https://dc.zah.uni-heidelberg.de/tap/sync']:
        q="select TOP 5 table_name,description from TAP_SCHEMA.tables where description like '%HARPS-N%'"
        d,b=get(url,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),12)
        print(url,d.get('status',d.get('error')),b[:95],flush=True)
        items.append(d)
    jwrite(D/'schemas.json',items)
if __name__=='__main__':nasa();schema()
