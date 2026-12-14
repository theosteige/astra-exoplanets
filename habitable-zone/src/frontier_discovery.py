"""Strictly discovery-only TGLC downloader and sign-symmetric transit screen.
Run under env.sh. Never use optical centroids or unrelated signals as independent visits.
"""
from frontier_phase import S,W,verify,utc,hashf
from pathlib import Path
from types import SimpleNamespace
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
import requests,sys,threading,shutil,time,os,hashlib,io,json,warnings
import numpy as np,pandas as pd
from hybrid_ffi import parse
import mixed_search as ms
D=W/'cache'
R=W/'scan'
th=threading.local()
gate=threading.Lock()
last=0.
def hb(b):return hashlib.sha256(b).hexdigest()
def good(g,o):
    assert o.source_id==g and o.role in ('spent','explore') and 1<=o.sec<=55
    assert 1<=o.cam<=4 and 1<=o.ccd<=4
def key(g,o):
    good(g,o)
    s,c,h=o.sec,o.cam,o.ccd
    stem=str(g)[:14].zfill(16)
    groups='/'.join(stem[k:k+4]for k in range(0,16,4))
    return f'tglc/s{s:04d}/cam{c}-ccd{h}/{groups}/hlsp_tglc_tess_ffi_gaiaid-{g}-s{s:04d}-cam{c}-ccd{h}_tess_v1_llc.fits'
def path(g):return D/str(g)[-5:-3]/f'{g}.npz'
def get(url):
    global last
    if not hasattr(th,'sess'):th.sess=requests.Session()
    with gate:
        gap=last-time.monotonic()+.105
        if gap>0:time.sleep(gap)
        last=time.monotonic()
    with th.sess.get(url,timeout=(8,25),allow_redirects=False)as r:
        if r.status_code==429:
            with gate:last=max(last,time.monotonic()+max(30,int(r.headers.get('Retry-After','60'))))
        if r.status_code!=200:raise ValueError('status-'+str(r.status_code))
        if not(2880<=len(r.content)<4e6 and r.content[:6]==b'SIMPLE'):raise ValueError('format')
        return r.content
def acquire(g,o,spents):
    k=key(g,o);err=[];info={'sector':o.sec,'key':k}
    for src in ['https://stpubdata.s3.amazonaws.com/mast/hlsp/','https://archive.stsci.edu/hlsps/']:
        try:
            buf=get(src+k)
        except (requests.RequestException,ValueError)as e:
            err.append(str(e)[:80] if isinstance(e,ValueError)else type(e).__name__);continue
        info.update(server=src,size=len(buf),sha=hb(buf),utc=utc(),retries=err)
        if o.role=='spent':
            assert spents[str(g)][str(o.sec)]['sha256']==info['sha'],(g,o.sec,'changed control')
        try:
            ph=fits.getheader(io.BytesIO(buf),0)
            assert int(ph['GAIADR3'])==g and int(ph['SECTOR'])==o.sec
            tic=int(ph.get('TICID')or 0)
            r=SimpleNamespace(tic=tic,source_id=g)
            v=SimpleNamespace(sector=o.sec,camera=o.cam,ccd=o.ccd)
            b,m=parse(r,v,'tglc',buf);m['kind']='tglc'
            info.update(meta=m)
            return b,info
        except (ValueError,TypeError,KeyError,OSError)as e:
            info.update(error=type(e).__name__+' '+str(e)[:100]);return None,info
    info['error']=','.join(err);return None,info
def pack(g,vis,spents):
    p=path(g);p.parent.mkdir(exist_ok=True,parents=True)
    if p.with_suffix('.json').exists():
        meta=json.loads(p.with_suffix('.json').read_bytes())
        assert meta['npz']==hashf(p)
        return (len(meta['good']),len(vis),0,meta['tic'])
    if shutil.disk_usage(W).free<12.25*2**30:raise RuntimeError('disk reserve')
    rows={};rec=[];sz=0;tic=set()
    for v in vis:
        b,l=acquire(g,v,spents)
        rec.append(l);sz+=l.get('size',0)
        if b is not None:
            rows[str(v.sec)]=b
            t=int(l['meta']['TICID']or 0)
            if t>0:tic.add(t)
    f=io.BytesIO();np.savez_compressed(f,**rows);raw=f.getvalue()
    a=dict(source_id=g,tic=sorted(tic),npz=hb(raw),good=list(map(int,rows)),visits=rec,split=hashf(S/'split.json'),end=utc())
    for file,buf in [(p,raw),(p.with_suffix('.json'),(json.dumps(a,allow_nan=True,default=str)+'\n').encode())]:
        tmp=file.with_suffix('.part')
        tmp.write_bytes(buf);tmp.replace(file)
    return (len(rows),len(vis),sz,a['tic'])
def load(g,vis):
    p=path(g);m=json.loads(p.with_suffix('.json').read_bytes())
    assert m['source_id']==g and hashf(p)==m['npz']and m['split']==hashf(S/'split.json')
    ids={o.sec:o for o in vis}
    assert set(ids)=={v['sector']for v in m['visits']}
    data=[]
    with np.load(p,allow_pickle=False)as a:
        assert set(map(int,a.files))==set(m['good'])
        for l in m['visits']:
            s=l['sector']
            assert key(g,ids[s])==l['key']
            if 'meta'in l:
                h=l['meta']
                assert int(h['GAIADR3'])==g and int(h['SECTOR'])==s
                data.append((h,*a[str(s)].T))
    return data,m
def row(r,vis):
    p=R/f'{r.order}.csv.gz'
    if p.exists():return 0
    data,m=load(r.source_id,vis)
    tic=m['tic'][0]if len(m['tic'])==1 else 0
    if r.tic:assert tic==r.tic
    a=ms.discover(r._replace(tic=tic),data,nmax=12,nsmax=58,mask=ms.CONTROL_MASK.get(tic,[])if r.tier=='check'else())
    if len(a)==0:a=pd.DataFrame(columns=['tic','sign','kind','rank']+ms.KE+['rp','dr','flux'])
    a.insert(0,'order',r.order);a.insert(0,'source_id',r.source_id)
    tmp=p.with_suffix('.part')
    a.to_csv(tmp,compression={'method':'gzip','mtime':0},index=False)
    tmp.replace(p)
    return len(a)
def bulk(stage,lo,hi,nw,step=1):
    table,vis,spent=verify()
    z=table[table.order.between(lo,hi)].sort_values('order')
    z=z[(z.order-lo)%step==0]
    start=time.monotonic();R.mkdir(exist_ok=True)
    print(stage,lo,hi,nw,'stars',len(z),'visits',z.n.sum(),'begin',utc(),flush=True)
    def process(r):
        g=r.source_id
        if stage=='fetch':return pack(g,vis[g],spent)
        if stage=='search':
            if not path(g).with_suffix('.json').is_file():return (0,0,0,[])
            return row(r,vis[g]),1,0,[]
        if stage=='audit':
            data,m=load(g,vis[g])
            return len(data),len(vis[g]),sum(v.get('size',0)for v in m['visits']),m['tic']
        raise ValueError(stage)
    if stage=='search':ms.kernel()
    assert 1<=nw<=6
    n=ok=total=mb=multiple=0
    with ThreadPoolExecutor(nw)as ex:
        for k,t,b,tic in ex.map(process,z.itertuples(index=False)):
            n+=1;ok+=k;total+=t;mb+=b/1e6;multiple+=len(tic)>1
            if n<=3 or n%100==0 or n==len(z):
                print(n,ok,total,round(mb,1),'ambiguous',multiple,round(time.monotonic()-start,2),utc(),flush=True)
            if stage=='fetch'and n==20 and ok<.4*total:raise RuntimeError('low inventory')
if __name__=='__main__':
    bulk(sys.argv[1],*map(int,sys.argv[2:]))

