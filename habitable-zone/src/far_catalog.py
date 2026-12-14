"""TIC metadata only. Assemble TESS short-cadence stars outside the earlier GCNS match.
Keep TIC Gaia DR2 IDs as text even when null. Do not query archive time series.
"""
from pathlib import Path
import requests,json,gzip,hashlib,datetime as dt,sys,time,shutil
import numpy as np
import pandas as pd
from select_stars import IDX
WORK=Path('far_work')
ROOT=Path(__file__).resolve().parents[1]/'far'
URL='https://mast.stsci.edu/api/v0/invoke'
COLS='ID TWOMASS GAIA KIC GAIAmag Kmag e_Kmag Jmag Hmag gaiabp gaiarp Tmag Teff e_Teff logg rad mass lum d plx e_plx contratio disposition duplicate_id lumclass wdflag gaiaqflag TeffFlag TESSflag ra dec pmRA pmDEC gallat eclat'.split()
def dig(f):
    with f.open('rb') as a:return hashlib.file_digest(a,'sha256').hexdigest()
def sample(n):
    x=pd.read_parquet(IDX/'targets.parquet',columns='tic ra dec n tmag secmax secmin known transit_hosts external'.split())
    g=pd.read_parquet(IDX/'local.parquet',columns=['tic'])
    good=(x.n>=3) if n==3 else (x.n==n)
    return x[~x.tic.isin(g.tic)&x.tmag.between(10.,16.3)&good].sort_values('tic').copy()
def fetch(s,ids,p,ntrial=4):
    args=dict(service='Mast.Catalogs.Filtered.Tic',params=dict(columns=','.join(COLS),filters=[dict(paramName='ID',values=list(map(str,ids)))]),format='json',pagesize=2000,page=1)
    req=json.dumps(args,separators=(',',':'))
    for it in range(ntrial):
        try:
            if shutil.disk_usage('.').free < 11*2**30:raise ValueError('storage')
            t=time.time()
            resp=s.post(URL,data={'request':req},timeout=70)
            if resp.status_code==429:raise RuntimeError('rate limit')
            resp.raise_for_status()
            z=resp.json()
            if z['status']!='COMPLETE':raise ValueError((z['status'],str(z.get('msg'))[:140]))
            assert z['paging']['pagesFiltered']<=1
            got={a['ID']for a in z['data']}
            assert got<=set(ids) and len(got)==len(z['data']) and len(ids)-len(got)<10
            obj=dict(utc=dt.datetime.now(dt.timezone.utc).isoformat(),url=URL,request_sha256=hashlib.sha256(req.encode()).hexdigest(),
                 requested=list(map(int,ids)),response_bytes=len(resp.content),response_sha256=hashlib.sha256(resp.content).hexdigest(),
                 rows=[{k:a.get(k)for k in COLS}for a in sorted(z['data'],key=lambda a:a['ID'])])
            body=json.dumps(obj,separators=(',',':')).encode()
            tmp=p.with_suffix('.part')
            tmp.write_bytes(gzip.compress(body,compresslevel=4,mtime=0));tmp.replace(p)
            time.sleep(max(.06,1.15-(time.time()-t)))
            return obj
        except (requests.RequestException,ValueError) as e:
            print('retry',p,it,str(e)[:200],flush=True)
            if it==ntrial-1 or str(e)=='storage':raise
            time.sleep(3*2**it)
def run(n=3,net=True):
    x=sample(n);rows=[];audit=[]
    print('non-local',len(x),flush=True)
    s=requests.Session()
    dr=WORK/('tic'+str(n));dr.mkdir(parents=True,exist_ok=True)
    for i in range(0,len(x),650):
        dst=dr/(f'{i:06d}.json.gz');ids=x.tic.values[i:i+650]
        if dst.exists():obj=json.loads(gzip.decompress(dst.read_bytes()))
        else:
            if not net:raise KeyError(dst)
            obj=fetch(s,ids,dst)
        assert np.array_equal(ids,obj['requested'])
        rows.extend(obj['rows'])
        audit.append({k:v for k,v in obj.items()if k not in ('requested','rows')}|dict(start=i,count=len(ids),returned=len(obj['rows']),sha256=dig(dst)))
        if i%6500==0:print(i,len(rows),flush=True)
    t=pd.DataFrame(rows)
    assert not t.ID.duplicated().any()
    x=x.rename(columns={'ra':'ra_mit','dec':'dec_mit','tmag':'mag_mit'}).merge(t.rename(columns={'ID':'tic'}),on='tic',how='left',validate='one_to_one')
    x.to_parquet(WORK/f'tic{n}.parquet',index=False)
    meta=dict(index={f:dig(IDX/f)for f in ['local.parquet','targets.parquet']},visits=audit,rows=len(x),bytes=sum(a['response_bytes']for a in audit))
    (WORK/f'tic{n}.json').write_text(json.dumps(meta,indent=1)+'\n')
    print(len(x),len(t),meta['bytes'],x.rad.between(.07,.58).sum(),x.Teff.between(2100,3900).sum(),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),'offline' not in sys.argv)
