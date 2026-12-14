"""Cross-match every retrieved Gaia DR4 source ID to ESP-UCD static metadata."""
import csv,gzip,io,json,sys,time
import numpy as np
import pandas as pd
from acquire import session,sha,stamp
from host_cones import OUT,pin,roster,STEP

URL='https://gea.esac.esa.int/tap-server/tap/sync'
PER=54


def batches():
    ids=[]
    for i in range(0,len(roster()),STEP):
        p=OUT/f'g4_{i:04}.csv.gz'
        b=gzip.decompress(p.read_bytes())
        assert sha(b)==json.loads(p.with_suffix('.json').read_bytes())['sha256']
        ids.extend(int(v['source_id'])for v in csv.DictReader(io.StringIO(b.decode('utf8'))))
    ids=np.unique(np.array(ids,dtype='int64'))
    assert len(ids)==80040
    groups=np.split(ids,np.where(np.diff(ids)>2**39)[0]+1)
    for i in range(0,len(groups),PER):
        part=groups[i:i+PER]
        ranges=' OR '.join(f'source_id BETWEEN {q[0]} AND {q[-1]}'for q in part)
        sql='SELECT TOP 25000 source_id,teff_espucd,flags_espucd FROM gaiadr4.ap_xp WHERE teff_espucd IS NOT NULL AND ('+ranges+')'
        yield i,np.concatenate(part),sql


def run(online=False):
    rows=[]
    for i,ids,sql in batches():
        p=OUT/f'ucd_{i:04}.csv.gz';meta=p.with_suffix('.json')
        if p.exists()and meta.exists():
            d=json.loads(meta.read_bytes());raw=gzip.decompress(p.read_bytes())
            assert d['query']==sql and sha(raw)==d['sha256']
        else:
            if not online:raise FileNotFoundError(str(p))
            for trial in range(3):
                try:
                    with session().get(URL,params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql),
                                      timeout=(10,55))as r:
                        if not r.ok:raise ValueError(str((r.status_code,r.content[:230])))
                        raw=r.content
                    break
                except Exception as exc:
                    if trial==2:raise
                    print('retry',i,type(exc).__name__,flush=True)
                    time.sleep(2.)
            if not raw.startswith(b'source_id,teff_espucd,flags_espucd'):raise ValueError(raw[:185])
            meta0=dict(utc=stamp(),url=URL,query=sql,n=len(ids),sha256=sha(raw))
            pin(p,gzip.compress(raw,mtime=0));pin(meta,(json.dumps(meta0,indent=2)+'\n').encode())
            time.sleep(.4)
        v=pd.read_csv(io.BytesIO(raw),dtype={'source_id':str})
        assert len(v)<25000
        q=v[v.source_id.isin(set(map(str,ids)))]
        rows+=q.to_dict('records')
        print('ESP-UCD',i,len(ids),len(v),len(q),flush=True)
    pin(OUT/'espucd.csv',pd.DataFrame(rows,columns=['source_id','teff_espucd','flags_espucd']).to_csv(index=False).encode())


if __name__=='__main__':run('--retrieve'in sys.argv)
