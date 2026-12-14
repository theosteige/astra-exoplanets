"""Catalog-only Gaia DR3 and VSX flags, no times or periods. Pre-existing archive epochs remain sealed."""
from pathlib import Path
import numpy as np,pandas as pd
import shutil,time,sys,json,io,gzip
from acquire import session,sha,stamp
from nearby_catalog import pin
P=Path('tmp/compacts')
ONLINE='--fetch'in sys.argv
FIELDS={
    'gaia':('I/355/gaiadr3','Source RA_ICRS DE_ICRS Plx e_Plx pmRA pmDE Gmag BP-RP RUWE IPDfmp NSS VarFlag'),
    'vsx':('B/vsx/vsx','Name RAJ2000 DEJ2000 Type max min')
}
def get(tag,rows,k):
    path=P/'fields'/f'{tag}_{k:03}.csv.gz'
    info=path.with_suffix('.json')
    table,cols=FIELDS[tag]
    a,b=cols.split()[1:3]
    url='https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync'
    inside="1=CONTAINS(POINT('ICRS',\"%s\",\"%s\"),CIRCLE('ICRS',%.8f,%.8f,%.11f))"
    zones=' OR '.join(inside%(a,b,r.ra16,r.dec16,430/3600)for r in rows.itertuples())
    parts=', '.join('"'+v+'"'for v in cols.split())
    params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=f'SELECT TOP 14000 {parts} FROM "{table}" WHERE '+zones)
    if info.exists():
        data=gzip.decompress(path.read_bytes());meta=json.loads(info.read_bytes())
        assert meta['params']==params and meta['sha256']==sha(data)
    elif ONLINE:
        assert shutil.disk_usage('.').free>12.25*2**30+5e6
        r=session().get(url,params=params,timeout=(10,70))
        data=r.content
        if not r.ok or b'VOTABLE'in data[:160]:
            raise ValueError(str((r.status_code,data[:390])))
    else:raise ValueError('Need catalog package')
    d=pd.read_csv(io.BytesIO(data),dtype=str,keep_default_na=False)
    print(tag,k,len(d),list(d.columns),flush=True)
    assert list(d.columns)==cols.split()
    assert len(d)<14000
    if tag=='gaia':assert len(d.Source.unique())==len(d)
    if not info.exists():
        path.parent.mkdir(exist_ok=True)
        pin(path,gzip.compress(data,mtime=0))
        pin(info,(json.dumps(dict(url=url,params=params,utc=stamp(),sha256=sha(data),size=len(data),rows=len(d)),indent=2)+'\n').encode())
    return d
def build(n=5,limit=30):
    x=pd.read_csv(P/'guarded.csv',dtype={'epic':str,'Gaia':str,'tid':str})
    g=x[x.group_clear&x.primary].copy().reset_index(drop=True)
    assert len(g)==30
    for tag in FIELDS:
        frames=[]
        for i in range(0,limit,n):
            frames.append(get(tag,g.iloc[i:i+n],i))
            if ONLINE:time.sleep(1.4)
        print(tag,sum(map(len,frames)),flush=True)
if __name__=='__main__':build(limit=5 if '--pilot'in sys.argv else 30)
