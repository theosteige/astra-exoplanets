"""Bounded requests only for discovery sectors. Save immutable mask, raw digests and data."""
from common import *
import io, time, threading, requests, shutil
from concurrent.futures import ThreadPoolExecutor
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
from astropy.io import fits
ARCH=Path('observations')
local=threading.local()
def session():
 if not hasattr(local,'s'):
  s=requests.Session()
  s.headers['User-Agent']='OuterCompanionStudy/1.0 (astronomy research via public MAST)'
  s.mount('https://',HTTPAdapter(max_retries=Retry(total=2,backoff_factor=1.3,status_forcelist=[429,500,502,503,504])))
  local.s=s
 return local.s
def check_hdu(h,b):
 d=h.fileinfo(); end=d['datLoc']+d['datSpan']
 if end>len(b) or end%2880:raise IOError('incomplete HDU')
 sm=int(np.frombuffer(b[d['hdrLoc']:end],dtype='>u4').sum(dtype='u8'))
 while sm>>32:sm=(sm&0xffffffff)+(sm>>32)
 return sm==0xffffffff
def links(tic,s,filename,method):
 tid=f'{tic:016d}';base=f's{s:04d}/'+'/'.join(tid[i:i+4]for i in (0,4,8,12))+'/'
 if method=='2min':
  return ['https://stpubdata.s3.amazonaws.com/tess/public/tid/'+base+filename,'https://archive.stsci.edu/missions/tess/tid/'+base+filename]
 if method=='spoc_ffi':
  target=f's{s:04d}/target/'+'/'.join(tid[i:i+4]for i in (0,4,8,12))+'/'
  link=f'https://archive.stsci.edu/hlsps/tess-spoc/{target}hlsp_tess-spoc_tess_phot_{tid}-s{s:04d}_tess_v1_lc.fits'
  if filename!=link:raise ValueError('unexpected FFI product')
  return [link]
 if method=='qlp':
  return [f'https://archive.stsci.edu/hlsps/qlp/{base}hlsp_qlp_tess_ffi_s{s:04d}-{tid}_tess_v01_llc.fits']
 raise ValueError(method)
def get_one(x,outdir=ARCH):
 tic=int(x.tic);s=int(x.sector)
 assert (outdir!=ARCH or (x.discovery and x.role=='discovery'))
 base=outdir/str(tic)/f'{s:03d}'
 base.parent.mkdir(exist_ok=True,parents=True)
 if base.with_suffix('.npz').exists():return 'cached'
 if base.with_suffix('.absent').exists():return 'absent'
 if shutil.disk_usage('.').free<12*(2**30):raise RuntimeError('Low local space')
 old=D/'lc'/str(tic)/f'{s:03d}.npz'
 try:
  if outdir==ARCH and x.method=='2min' and old.exists() and old.with_suffix('.json').exists():
   meta=json.loads(old.with_suffix('.json').read_bytes());buf=old.read_bytes()
   assert sha(buf)==meta['extracted_sha256'] and int(meta['TICID'])==tic and int(meta['SECTOR'])==s
   with np.load(io.BytesIO(buf)) as a: data={k:a[k]for k in ['TIME','PDCSAP_FLUX','SAP_FLUX','QUALITY']}
   url=meta['archive_url'];digest=meta['archive_sha256'];head=meta;field='PDCSAP_FLUX';nbytes=meta['nbyte']
  else:
   for url in links(tic,s,x.file,x.method):
    r=session().get(url,timeout=(10,60))
    if r.status_code==200 and r.content[:6]==b'SIMPLE':break
   else:
    if r.status_code==404 and x.method=='qlp':
     base.with_suffix('.absent').write_text(json.dumps(dict(url=url,utc=now(),code=r.status_code)))
     return 'absent'
    raise ValueError((r.status_code,r.text[:30]))
   b=r.content;digest=sha(b);nbytes=len(b)
   with fits.open(io.BytesIO(b),memmap=False)as h:
    assert int(h[0].header['TICID'])==tic and int(h[0].header['SECTOR'])==s
    assert int(h[1].header['BJDREFI'])==2457000 and h[1].header['TIMESYS'].upper()=='TDB'
    assert all(check_hdu(a,b) for a in h if 'CHECKSUM'in a.header)
    head=h[1].header;raw=h[1].data
    field=next(k for k in ['PDCSAP_FLUX','DET_FLUX','KSPSAP_FLUX'] if k in raw.names)
    data={k:np.asarray(raw[k]) for k in ['TIME',field,'SAP_FLUX','QUALITY']}
  t,f,raw,q=[data[i]for i in ['TIME',field,'SAP_FLUX','QUALITY']]
  good=(q==0)&np.isfinite(t+f)&(f>0.)
  mem=io.BytesIO();np.savez(mem,t=t[good].astype('<f8'),f=f[good].astype('<f4'),raw=raw[good].astype('<f4'))
  st=dict(tic=tic,sector=s,method=x.method,flux=field,utc=now(),url=url,sha256=digest,bytes=nbytes,extracted_sha=sha(mem.getvalue()),n=len(t),quality_zero=int(good.sum()),cadence=head['TIMEDEL'],crowd=head.get('CROWDSAP'))
  base.with_suffix('.json').write_text(json.dumps(st,indent=1))
  base.with_suffix('.part').write_bytes(mem.getvalue());base.with_suffix('.part').replace(base.with_suffix('.npz'))
  return 'ok'
 except Exception as err:
  print('FAILED',tic,s,x.method,type(err),str(err)[:115],flush=True);return 'failed'
def loadplan():
 p=json.loads(Path('split.sha256.json').read_bytes())
 for k in ['target_list.csv','split.csv','catalog.csv']:assert sha(Path(k).read_bytes())==p[k]
 return pd.read_csv('target_list.csv'),pd.read_csv('split.csv')
def run(lo=0,hi=100,workers=3):
 from collections import Counter
 stars,g=loadplan()
 q=stars[(stars.primary=='new')&(stars.discover_n>=2)].copy()
 q['order']=q.priority+.12*(q.source.isin(['toi','planet']))+.09*(q.test_n>0)+.05*(q.two>0)
 q=q.sort_values('order',ascending=False);q.to_csv('new_stars.csv',index=False)
 g=g[g.discovery].copy()
 rows=q.iloc[lo:hi][['tic']].merge(g,on='tic',how='left')
 print('discovery',len(rows),'sectors',rows.tic.nunique(),'hosts',now(),flush=True)
 cnt=Counter();start=time.monotonic()
 with ThreadPoolExecutor(workers) as ex:
  for i,u in enumerate(ex.map(get_one,rows.itertuples(index=False)),start=1):
   cnt[u]+=1
   if i%40==0 or i in [4,10,20]:print(i,cnt,round(time.monotonic()-start,2),now(),flush=True)
   if i>=20 and cnt['failed']>i*.3:raise RuntimeError('archive failure threshold')
 print('completed',dict(cnt),now(),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
