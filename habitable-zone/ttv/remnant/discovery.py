"""Acquire only the independently signed discovery files. Keep supplied FITS hashes."""
from pathlib import Path
import io,csv,json,hashlib,datetime,time,threading,os,re,shutil,argparse,gzip
from concurrent.futures import ThreadPoolExecutor
import requests
import numpy as np
from astropy.io import fits
from freeze import verify,digest,load,sha
BASE=Path(__file__).resolve().parent
H=verify(BASE)
ORIGINAL=json.loads(gzip.decompress((BASE/'ledger.json.gz').read_bytes()))
LOC=threading.local()
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def atomic(p,b):
 assert not p.exists();tmp=p.with_suffix(p.suffix+'.part');tmp.write_bytes(b);tmp.replace(p)
def allocation():
 assert __debug__ and verify(BASE)==H
 with (BASE/'roster.csv').open()as fi:r={int(v['KIC']):v for v in csv.DictReader(fi)}
 f={k:[]for k in r}
 with gzip.open(BASE/'roles.csv.gz','rt')as fi:
  for item in csv.DictReader(fi):
   if item['role']!='train':continue
   k=int(item['KIC']);q=int(item['quarter'])
   assert q in map(int,r[k]['train'].split())and q not in map(int,r[k]['test'].split())
   f[k].append(item)
 return r,f
def session():
 if not hasattr(LOC,'s'):
  LOC.s=requests.Session();LOC.s.headers.update({'User-Agent':'Archival-Kepler-Reproduction/1.0'})
 return LOC.s
def source(row,expected_sha=None):
 # A whitelist of literal keys under the signed discovery role.
 assert row['role']=='train'
 assert expected_sha and expected_sha==row['seen_sha']
 k=int(row['KIC']);q=int(row['quarter']);n=int(row['expected'])
 assert n%2880==0 and 2880<n<1_500_000
 key=row['key']
 assert re.fullmatch(r'kepler/public/lightcurves/\d{4}/\d{9}/kplr\d{9}-\d{13}_llc.fits',key)
 assert key.startswith('kepler/public/lightcurves/'+f'{k:09d}'[:4]+f'/{k:09d}/kplr{k:09d}-')
 urls=['https://stpubdata.s3.amazonaws.com/'+key,'https://archive.stsci.edu/missions/kepler/'+key.split('/public/',1)[1]]
 tries=[]
 for j in range(4):
  url=urls[j%2];t0=utc()
  try:
   with session().get(url,stream=True,timeout=(8.,47.),allow_redirects=False)as response:
    if response.status_code!=200:raise ValueError('status '+str(response.status_code))
    response.raise_for_status()
    mem=io.BytesIO();hs=hashlib.sha256()
    for part in response.iter_content(65536):
     if mem.tell()+len(part)>n:raise ValueError('archive length excess')
     mem.write(part);hs.update(part)
    raw=mem.getvalue();hs=hs.hexdigest()
    if len(raw)!=n or raw[:6]!=b'SIMPLE':raise ValueError('archive identity')
    if expected_sha and hs!=expected_sha:raise ValueError('archive digest changed')
    etag=response.headers.get('ETag','').strip('"')
    if not re.fullmatch('[0-9a-f]{32}',row['etag']) or hashlib.md5(raw).hexdigest()!=row['etag']:raise ValueError('inventory ETag')
    if re.fullmatch('[0-9a-f]{32}',etag)and etag!=row['etag']:raise ValueError('response ETag')
   with fits.open(io.BytesIO(raw),memmap=False,lazy_load_hdus=False)as hd:
    ph,lh=hd[0].header,hd[1].header
    if ph['DATA_REL']!=25 or ph['QUARTER']!=q or ph['KEPLERID']!=k or ph['OBSMODE'].lower().strip()!='long cadence':raise ValueError('header identity')
    if lh['BJDREFI']!=2454833 or lh['TIMESYS']!='TDB' or lh.get('BJDREFF',0)!=0:raise ValueError('timescale')
    checks=0
    for hdu in hd:
     if 'CHECKSUM'in hdu.header:
      x=hdu.fileinfo();b=int(np.frombuffer(raw[x['hdrLoc']:x['datLoc']+x['datSpan']],dtype='>u4').sum(dtype=np.uint64))
      while b>>32:b=(b>>32)+(b&0xffffffff)
      if b!=0xffffffff:raise ValueError('FITS checksum')
      checks+=1
    if checks<2:raise ValueError('FITS checksums absent')
    dat=hd[1].data;t=dat['TIME'].astype('<f8');s=dat['SAP_FLUX'].astype('<f4');p=dat['PDCSAP_FLUX'].astype('<f4')
    ok=(dat['SAP_QUALITY']==0)&np.isfinite(t)&np.isfinite(p)&np.isfinite(s)
    if not np.all(np.diff(t[ok])>0.)or np.any((t[ok]<0.)|(t[ok]>1700.)):raise ValueError('time range/order')
    entry=dict(kic=k,q=q,url=url,requested=t0,received=utc(),attempts=tries,bytes=n,sha256=hs,etag=row['etag'],checksums=checks,rows=len(t),selected=int(ok.sum()))
    entry.update({u:ph.get(u)for u in ['SEASON','CHANNEL','MODULE','OUTPUT','DATA_REL','PROCVER','RA_OBJ','DEC_OBJ']})
    entry.update({u:lh.get(u)for u in ['TSTART','TSTOP','CROWDSAP','FLFRCSAP','TIMEDEL']})
    return entry,(t[ok],s[ok],p[ok])
  except Exception as ex:
   tries.append([j,url,type(ex).__name__,str(ex)[:120]])
   if j<3:time.sleep(.5*2**j)
 raise IOError(tries)
def loaded(k,disk=None):
 disk=BASE/'derived'if disk is None else disk
 r=load(disk/f'{k}.json');assert r['allocation']==H and r['KIC']==k
 p=disk/f'{k}.npz';assert digest(p)==r['product']
 with np.load(p,allow_pickle=False)as a: t,s,p=a['t'],a['s'],a['p']
 if t.dtype==np.dtype('<u4'):t=t.astype('d')/1.e6
 assert sha(t.tobytes()+s.tobytes()+p.tobytes())==r['array_sha256']
 n=0
 for z in r['sources']:
  j=n+z['selected']
  yield z,t[n:j],s[n:j].astype(float),p[n:j].astype(float)
  n=j
 assert n==len(t)==len(s)==len(p)
def acquire(k,row,files,disk,release,reference=None):
 if shutil.disk_usage(disk).free<12.25*2**30:raise OSError("disk working margin")
 authorization=load(BASE/'release.json')
 assert utc()>authorization['confirmed_utc']>load(BASE/'allocation.json')['utc']
 assert authorization['sha256']==H and authorization['role']=='train'and release==authorization['remote']
 training=set(map(int,row['train'].split()));hidden=set(map(int,row['test'].split()))
 assert training.isdisjoint(hidden)and {int(v['quarter'])for v in files}==training
 j=disk/f'{k}.json';dest=disk/f'{k}.npz'
 if j.exists():
  z=load(j);assert z['allocation']==H and digest(dest)==z['product'];return
 if shutil.disk_usage(disk).free<=12.25*2**30:raise OSError('insufficient storage')
 if dest.exists():raise FileExistsError('an unreceipted product exists')
 old=ORIGINAL[str(k)]
 assert old['survey']==row['survey'] and set(old['train'])-set(old['missing'])==training
 assert hidden<=set(old['test'])
 meta={m['QUARTER']:m for m in old['records']};assert set(meta)==training
 entries=[];units=[];access=[];start=utc()
 local=BASE.parent.parent/(old['survey']+'_cache')/f'{k}.npz'
 if k==9458266:
  assert old.get('restricted') and 11 not in training and 6 not in hidden and not old.get('npz')
 mode='local'if k!=9458266 and reference is None and local.is_file()and (BASE.parent.name=='ttv')else 'public'
 if not int(row['science'])and reference is None:
  prior=BASE.parent/'resonance/portable/derived'/f'{k}.npz'
  if prior.is_file():
   assert digest(prior)==load(BASE/'control_origin.json')['products'][str(k)]
   local=prior;mode='local'
 if mode=='local':
  if old.get('npz'):assert digest(local)==old['npz']
  with np.load(local,allow_pickle=False)as a:tq,p,s=a['t'],a['p'],a['s']
 else:
  for v in files:
   q=int(v['quarter']);assert q in training and q not in hidden
   assert v['seen_sha']==meta[q]['sha256']
   z,data=source(v,v['seen_sha'])
   assert z['selected']==meta[q]['valid']
   units.append(data);access.append(z)
  t,s,p=(np.concatenate(arr)for arr in zip(*units));tq=np.rint(t*1.e6).astype('<u4')
 t=tq.astype('<f8')/1.e6
 assert np.all(np.diff(t)>0)and len(t)==sum(m['valid']for m in meta.values())
 assert p.dtype==s.dtype==np.dtype('<f4')and tq.dtype==np.dtype('<u4')
 if old['survey']=='kepler':
  m=dict(kic=k,train=old['train'],missing=old['missing'],records=old['records'])
  aux=dict(m=np.frombuffer(json.dumps(m).encode(),dtype='u1'))
 else:
  assert [sha(u.tobytes())for u in [t,p,s]]==old['extracted']
  aux={}
 mem=io.BytesIO();np.savez_compressed(mem,t=tq,p=p,s=s,**aux)
 if old.get('npz'):assert sha(mem.getvalue())==old['npz']and mem.tell()==old['bytes']
 check=sha(t.tobytes()+s.tobytes()+p.tobytes())
 if reference:
  master=load(reference/f'{k}.json');assert master['allocation']==H and master['array_sha256']==check
 for z in old['records']:
  entry=dict(q=z['QUARTER'],selected=z['valid'],**z)
  entries.append(entry)
 record=dict(KIC=k,allocation=H,release=release,mode=mode,starts=start,ends=utc(),retrieved=access,prior=old['sha256'],product=sha(mem.getvalue()),array_sha256=check,sources=entries)
 atomic(dest,mem.getvalue());atomic(j,(json.dumps(record,indent=1)+'\n').encode())
 print('OK',row['index'],k,len(entries),len(t),mem.tell(),mode,flush=True)
def main(args):
 r,f=allocation();keys=[k for k,z in r.items()if args.start<=int(z['index'])<=args.end]
 assert len(keys)>0 and 1<=args.workers<=2
 assert args.release and re.fullmatch('[0-9a-f]{40}',args.release)
 record=load(BASE/'release.json')
 assert record['sha256']==H and record['remote']==args.release and record['role']=='train'
 assert load(BASE/'allocation.json')['utc']<record['confirmed_utc']<utc()
 disk=args.dest if args.dest else BASE/'derived';disk.mkdir(parents=True,exist_ok=True)
 print('Start',utc(),len(keys),H,args.release,flush=True)
 def worker(k):
  try:acquire(k,r[k],f[k],disk,args.release,args.reference)
  except Exception as e:
   print('FAIL',k,type(e).__name__,str(e)[:150],flush=True);return False
  return True
 with ThreadPoolExecutor(args.workers)as pool:ok=list(pool.map(worker,keys))
 print('Done',utc(),sum(ok),len(keys),flush=True)
 if not all(ok):raise RuntimeError('incomplete acquisition')
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('--release',required=True);p.add_argument('--start',type=int,default=1);p.add_argument('--end',type=int,default=1000);p.add_argument('--workers',type=int,default=2)
 p.add_argument('--dest',type=Path);p.add_argument('--reference',type=Path)
 main(p.parse_args())
