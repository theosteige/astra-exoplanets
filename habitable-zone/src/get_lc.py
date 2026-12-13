"""Never download reserved sectors while building the training cache."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
import hashlib,requests,sys,os,io,json,time,threading,shutil,re,traceback,zipfile
import numpy as np,pandas as pd
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
from astropy.io import fits
from select_stars import OUT,BASE,sha
HERE=Path('cache')
L=threading.local()
def session():
    if not hasattr(L,'s'):
        s=requests.Session()
        s.headers['User-Agent']='TemperateTransitResearch/1.0 (academic archive analysis, cache)'
        s.mount('https://',HTTPAdapter(max_retries=Retry(total=2,backoff_factor=.9,status_forcelist=[429,500,502,503,504])))
        L.s=s
    return L.s
def sources(tic,sec,filename):
    tid=f'{int(tic):016d}'
    part='/'.join(tid[x:x+4] for x in range(0,16,4))
    key=f'tid/s{sec:04d}/{part}/{filename}'
    return ['https://stpubdata.s3.amazonaws.com/tess/public/'+key,'https://archive.stsci.edu/missions/tess/'+key,'https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/'+filename]
def save(p,b):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    tmp=p.with_suffix('.tmp'+str(os.getpid())+'-'+str(threading.get_ident()))
    tmp.write_bytes(b); tmp.replace(p)
def digest(b):return hashlib.sha256(b).hexdigest()
def read(tic,sec,filename,extra=(),expected=None):
    for url in sources(tic,sec,filename):
        try:
            r=session().get(url,timeout=(12,60))
            r.raise_for_status()
            if len(r.content)%2880 or not r.content.startswith(b'SIMPLE'):raise IOError('not FITS')
            etag=r.headers.get('ETag','').strip('"')
            if re.fullmatch('[a-f0-9]{32}',etag) and hashlib.md5(r.content).hexdigest()!=etag:raise IOError('bad etag')
            buf=r.content
            break
        except Exception as err:reason=str(err)
    else:raise IOError(reason)
    hsh=digest(buf)
    if expected and hsh!=expected:raise ValueError('FITS hash changed')
    with fits.open(io.BytesIO(buf),memmap=False) as h:
        hd,ht=h[0].header,h[1].header
        if int(hd['TICID'])!=tic or int(hd['SECTOR'])!=sec or ht['BJDREFI']!=2457000 or ht['TIMESYS']!='TDB' or ht.get('BJDREFF',0)!=0:raise ValueError('time or target')
        for o in h:
            if 'CHECKSUM' not in o.header:continue
            r=o.fileinfo()
            val=int(np.frombuffer(buf[r['hdrLoc']:r['datLoc']+r['datSpan']],dtype='>u4').sum(dtype='u8'))
            while val>>32:val=(val>>32)+(val&0xffffffff)
            if val!=0xffffffff:raise IOError('checksum')
        m={k:hd.get(k)for k in ['TICID','SECTOR','TESSMAG','TEFF','RADIUS','LOGG','RA_OBJ','DEC_OBJ','CAMERA','CCD','DATA_REL']}
        m.update({k:ht.get(k) for k in ['TSTART','TSTOP','TIMEDEL','CDPP1_0','CROWDSAP','FLFRCSAP']})
        m.update(url=url,filename=filename,bytes=len(buf),sha256=hsh,time=time.time())
        a=h[1].data
        fields=['TIME','QUALITY','PDCSAP_FLUX','SAP_FLUX','CADENCENO']+list(extra)
        data={k:np.array(a[k],dtype=a[k].dtype.newbyteorder('=')) for k in fields}
    return data,m
def reduce(a):
    # Keep time (to <0.005s), both kinds of flux, and counts for 8-min groups.
    t,f,s,c=a['TIME'],a['PDCSAP_FLUX'],a['SAP_FLUX'],a['CADENCENO']
    m=(a['QUALITY']==0)&np.isfinite(t)&np.isfinite(f)&np.isfinite(s)&(f>0)&(s>0)
    if m.sum()<160:return np.empty((0,4),'d')
    g=(c[m].astype('int64')-int(c[0]))//4
    count=np.bincount(g)
    k=count>=2
    def mean(x):return np.bincount(g,weights=x[m])[k]/count[k]
    return np.column_stack((mean(t),mean(f),mean(s),count[k]))
def path(tic):return HERE/f'{tic}.npz'
def pack(tic,obs):
    p=path(tic)
    if p.exists():
        with np.load(p) as z:
            hdr=json.loads(z['metadata'].tobytes())
            if [int(k['SECTOR']) for k in hdr]!=[v[0] for v in obs]:raise RuntimeError('split discrepancy')
        return 0,0
    if shutil.disk_usage('.').free<13*2**30:raise RuntimeError('disk space')
    rows=[];headers=[];size=0
    for sec,file,reserved in obs:
        if reserved:raise RuntimeError('Holdout!')
        a,m=read(tic,sec,file);b=reduce(a)
        # dates within [0, 10000] BTJD; 10 ms resolution stored relative to first point.
        m['nbin']=len(b);m['origin']=int(np.floor(b[0,0])) if len(b) else 0
        if len(b):
            b[:,0]=np.rint((b[:,0]-m['origin'])*8640000)
            if np.any(b[:,0]>=2**32):raise RuntimeError('time range')
            rows.append(b)
        headers.append(m);size+=m['bytes']
    x=np.vstack(rows) if rows else np.empty((0,4),'d')
    out=io.BytesIO()
    np.savez_compressed(out,t=x[:,0].astype('u4'),f=x[:,1].astype('f4'),s=x[:,2].astype('f4'),n=x[:,3].astype('u1'),metadata=np.frombuffer(json.dumps(headers).encode(),dtype='u1'))
    save(p,out.getvalue())
    return len(obs),size
def unpack(tic):
    with np.load(path(tic)) as z:
        h=json.loads(z['metadata'].tobytes())
        t=z['t'].astype('d')/8640000
        f=z['f'].astype('d');s=z['s'].astype('d');n=z['n'].astype('d')
    i=0
    for m in h:
        j=i+m['nbin']
        yield m,t[i:j]+m['origin'],f[i:j],s[i:j],n[i:j]
        i=j
    assert i==len(f)
def init():
    for p,hs in json.loads((OUT/'sample.lock.json').read_text())['hashes'].items():
        if p.startswith('survey/') and sha(p)!=hs:raise ValueError('design changed')
    x=pd.read_csv(OUT/'stars.csv',dtype={'reserve':str}).fillna({'reserve':''})
    v=pd.read_csv(OUT/'visits.csv.gz')
    d={}
    for r in v.itertuples():
        if not r.reserved:d.setdefault(r.tic,[]).append((r.sector,r.file,r.reserved))
    for r in x.itertuples():
        train=set(map(int,r.sectors.split()))-set(map(int,r.reserve.split()))
        assert train==set(a[0]for a in d[r.tic])
    return x,d
def main(lo,hi,nworkers,mode='normal'):
    x,d=init()
    if mode=='efficient':
        x=x.assign(priority=x.score-.4*np.log(x.n)+.25*(x.rad<=.31)+.26*(x.n<=7)-.35*x.auto+.14*(x.secmax>=98)).sort_values('priority',ascending=False)
    if mode=='allnew':x=x[x.secmax>=97]
    if mode=='pair':x=x[x.group=='pair']
    use=[int(t) for t in x.iloc[lo:hi].tic if not path(t).exists()]
    print(time.strftime('%FT%TZ',time.gmtime()),'targets',len(use),'sectors',sum(len(d[t])for t in use),'workers',nworkers,flush=True)
    t0=time.monotonic()
    count=0;total=0;failed=[]
    with ThreadPoolExecutor(nworkers) as pool:
        for j in range(0,len(use),max(80,nworkers*8)):
            jobs={pool.submit(pack,t,d[t]):t for t in use[j:j+max(80,nworkers*8)]}
            for i,f in enumerate(as_completed(jobs),1):
                try:
                    k,sz=f.result();count+=k;total+=sz
                except Exception as e:
                    print('error',jobs[f],str(e)[:155],flush=True);failed.append(jobs[f]);traceback.print_exc(limit=2)
                    if isinstance(e,RuntimeError) or len(failed)>max(15,.05*(j+i)):
                        for f in jobs:f.cancel()
                        raise
                if (i+j)%20==0 or (i+j)<6:
                    dt=time.monotonic()-t0
                    print(j+i,'stars',count,'curves',len(failed),'failed',round(dt,1),'sec',round(total/1.e6/dt,2),'MB/s',round(shutil.disk_usage('.').free/2**30,2),'GiB free',flush=True)
    print('done',count,'curves',total,'bytes','failed',failed)
if __name__=='__main__':main(*map(int,sys.argv[1:4]),*sys.argv[4:])
