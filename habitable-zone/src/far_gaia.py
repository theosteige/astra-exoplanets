"""Local Gaia DR3 crossmatches and TESS crowding near short cadence targets.

Only static fields are requested. A DR2 identifier can change between releases.
Retain ambiguous and missing cases explicitly. There are no numerical RV queries.
"""
import time,datetime as dt,requests,hashlib,json,sys,io,gzip
import numpy as np
import pandas as pd
from astropy.table import Table
from far_catalog import WORK,ROOT,dig
import stellar_screen as st
URL='https://dc.g-vo.org/tap/sync'
SCOPE="g.source_id,g.ra,g.dec,g.pmra,g.pmdec,g.parallax,g.parallax_error,g.phot_g_mean_mag,g.phot_bp_mean_mag,g.phot_rp_mean_mag,g.ruwe,g.astrometric_excess_noise,g.astrometric_params_solved,g.visibility_periods_used,g.phot_bp_rp_excess_factor"
QUERY=f"SELECT t.tic,{SCOPE} FROM TAP_UPLOAD.wd AS t JOIN gaia.dr3lite AS g ON 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',t.ra16,t.dec16,0.01388889))"
def utc():return dt.datetime.now(dt.timezone.utc).isoformat()
def h(b):return hashlib.sha256(b).hexdigest()
def choose(n):
    x=pd.read_parquet(WORK/f'power{n}.parquet')
    # High-power or underconstrained legacy stellar radius, with a control
    # tail to measure the cost of ranking by old stellar parameters.
    use=(x.z1>=.69)|(x.basis!='mk')|(x.tmag<12.4)|(x.rad<.205)|(x.tic%20==7)
    return x[use].reset_index(drop=True)
def fetch(n,net=True):
    x=choose(n)
    a=WORK/f'gaia{n}';a.mkdir(exist_ok=True)
    log=[];frames=[]
    print(n,len(x),flush=True)
    with requests.Session()as s:
        for i in range(0,len(x),110):
            z=x.iloc[i:i+110][['tic','ra16','dec16']]
            buf=io.BytesIO();Table.from_pandas(z).write(buf,format="votable")
            f=a/f'g{i:05d}.csv.gz';receipt=a/f'g{i:05d}.json'
            if not receipt.is_file():
                if not net:raise FileNotFoundError(receipt)
                for attempt in range(3):
                    try:
                        resp=s.post(URL,data=dict(REQUEST="doQuery",LANG="ADQL",MAXREC=100000,UPLOAD="wd,param:wd",FORMAT="csv",QUERY=QUERY),files={'wd':('wd.xml',buf.getvalue(),'application/x-votable+xml')},timeout=120)
                        if resp.status_code==429:raise RuntimeError('rate limit')
                        resp.raise_for_status()
                        b=resp.content
                        if not b.startswith(b'tic,source_id,ra,dec') or not b.endswith(b'\n')or b.count(b'\n')>=100001:raise ValueError(b[:130])
                        df=pd.read_csv(io.BytesIO(b),dtype={'source_id':str})
                        assert set(df.tic)<=set(z.tic)
                        f.write_bytes(gzip.compress(b,compresslevel=4,mtime=0))
                        receipt.write_text(json.dumps(dict(utc=utc(),url=URL,adql=QUERY,targets=z.tic.tolist(),n=len(df),missing=sorted(set(z.tic)-set(df.tic)),upload_sha=h(buf.getvalue()),sha256=h(b),bytes=len(b)),indent=1)+'\n')
                        time.sleep(1.15);break
                    except (requests.RequestException,ValueError)as exc:
                        print(i,attempt,str(exc)[:160],flush=True)
                        if attempt==2:raise
                        time.sleep(5*2**attempt)
            meta=json.loads(receipt.read_bytes())
            assert meta['adql']==QUERY and meta['targets']==z.tic.tolist()
            b=gzip.decompress(f.read_bytes())
            assert h(b)==meta['sha256']
            df=pd.read_csv(io.BytesIO(b),dtype={'source_id':str})
            assert len(df)==meta['n'] and not df.duplicated(['tic','source_id']).any()
            frames.append(df);log.append(meta)
            print(i,len(df),len(meta['missing']),flush=True)
    g=pd.concat(frames,ignore_index=True)
    g.to_parquet(WORK/f'neighbors{n}.parquet')
    (WORK/f'gaia{n}.json').write_text(json.dumps(log,indent=1)+'\n')
    return x,g
if __name__=='__main__':fetch(int(sys.argv[1]),'offline' not in sys.argv)

