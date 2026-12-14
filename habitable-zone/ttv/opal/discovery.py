"""Acquire only the independently signed discovery files. Keep supplied FITS hashes."""
from pathlib import Path
import zipfile,io,csv,json,hashlib,datetime,time,threading,os,re,shutil,argparse,gzip
from concurrent.futures import ThreadPoolExecutor
import requests
import numpy as np
from astropy.io import fits
from freeze import verify,digest,load,sha
BASE=Path(__file__).resolve().parent
H=verify(BASE)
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
 assert row['role']=='train' and row in allocation()[1][int(row['KIC'])]
 k=int(row['KIC']);q=int(row['quarter']);n=int(row['expected'])
 assert n%2880==0 and 2880<n<1_500_000
 key=row['key']
 assert re.fullmatch(r'kepler/public/lightcurves/\d{4}/\d{9}/kplr\d{9}-\d{13}_llc.fits',key)
 assert key.startswith('kepler/public/lightcurves/'+f'{k:09d}'[:4]+f'/{k:09d}/kplr{k:09d}-')
 url='https://stpubdata.s3.amazonaws.com/'+key
 size=int(row['full_bytes']);tag='"'+row['etag']+'"'
 with zipfile.ZipFile(BASE/'ranges.zip')as ar:receipt=json.loads(ar.read(f'{k}_{q:02d}.json'))
 assert receipt['row']['key']==key and receipt['row']['role']=='new_geometry' and receipt['row']['etag']==row['etag']
 assert receipt['headers'][2]['start']==n<size and size==int(receipt['row']['bytes'])
 req={'Range':f'bytes=0-{n-1}','If-Match':tag,'Accept-Encoding':'identity'}
 tries=[]
 for j in range(4):
  t0=utc()
  try:
   with session().get(url,headers=req,stream=True,timeout=(8.,47.),allow_redirects=False)as response:
    if response.status_code!=206:raise ValueError('status '+str(response.status_code))
    response.raise_for_status()
    h=response.headers
    if (h.get('Content-Range')!=f'bytes 0-{n-1}/{size}' or h.get('Content-Length')!=str(n) or h.get('ETag')!=tag or h.get('Content-Encoding','identity')!='identity' or h.get('Transfer-Encoding')):raise ValueError('range metadata mismatch')
    mem=io.BytesIO();hs=hashlib.sha256()
    for part in response.iter_content(65536):
     if mem.tell()+len(part)>n:raise ValueError('archive length excess')
     mem.write(part);hs.update(part)
    raw=mem.getvalue();hs=hs.hexdigest()
    if len(raw)!=n or raw[:6]!=b'SIMPLE':raise ValueError('archive identity')
    if expected_sha and hs!=expected_sha:raise ValueError('archive digest changed')
    for block in receipt['blocks']:
     if block['hdu']<2 and sha(raw[block['start']:block['end']+1])!=block['sha256']:raise ValueError('header changed')
   with fits.open(io.BytesIO(raw),memmap=False,lazy_load_hdus=False)as hd:
    if len(hd)!=2 or hd[1].fileinfo()['datLoc']+hd[1].fileinfo()['datSpan']!=n:raise ValueError('HDU boundary')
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
    entry=dict(kic=k,q=q,url=url,range=req['Range'],etag=tag,full_bytes=size,requested=t0,received=utc(),attempts=tries,bytes=n,sha256=hs,checksums=checks,rows=len(t),selected=int(ok.sum()))
    entry.update({u:ph.get(u)for u in ['SEASON','CHANNEL','MODULE','OUTPUT','DATA_REL','PROCVER','RA_OBJ','DEC_OBJ']})
    entry.update({u:lh.get(u)for u in ['TSTART','TSTOP','CROWDSAP','FLFRCSAP','TIMEDEL']})
    return entry,(t[ok],s[ok],p[ok])
  except Exception as ex:
   tries.append([j,url,type(ex).__name__,str(ex)[:120]])
   if j<3:time.sleep(.5*2**j)
 raise IOError(tries)
def loaded(k,disk=None,cal_last=False):
 disk=BASE/'derived'if disk is None else disk
 r=load(disk/f'{k}.json');assert r['KIC']==k
 control=disk==(BASE/'cal_data')
 if control:
  with (BASE/'controls.csv').open()as f:ctrl={int(v['KIC']):v for v in csv.DictReader(f)}[k]
  assert digest(disk/f'{k}.json')==ctrl['record'] and r['product']==ctrl['raw']
  assert r['allocation']==ctrl['retro'] and r['release']=='previously opened calibration '+ctrl['allocation']
 else:
  assert not cal_last and r['allocation']==H
 p=disk/f'{k}.npz';assert digest(p)==r['product']
 with np.load(p,allow_pickle=False)as a: t,s,p=a['t'],a['s'],a['p']
 assert sha(t.tobytes()+s.tobytes()+p.tobytes())==r['array_sha256']
 n=0
 for z in r['sources']:
  j=n+z['selected']
  if not control or (str(z['q'])==ctrl['last'])==cal_last:yield z,t[n:j],s[n:j].astype(float),p[n:j].astype(float)
  n=j
 assert n==len(t)==len(s)==len(p)
def acquire(k,row,files,disk,release,reference=None):
 authorization=load(BASE/'release.json')
 assert utc()>authorization['confirmed_utc']>load(BASE/'allocation.json')['utc']
 assert authorization['sha256']==H and authorization['role']=='train'and release==authorization['remote']
 training=set(map(int,row['train'].split()));hidden=set(map(int,row['test'].split()))
 assert training.isdisjoint(hidden)and {int(v['quarter'])for v in files}==training
 j=disk/f'{k}.json';dest=disk/f'{k}.npz'
 if j.exists():
  z=load(j);assert z['allocation']==H and digest(dest)==z['product'];return
 if shutil.disk_usage(disk).free<=12.01*2**30:raise OSError('insufficient storage')
 if dest.exists():raise FileExistsError('an unreceipted product exists')
 units=[];entries=[];original={}
 if reference is not None:
  receipt=load(reference/f'{k}.json');assert receipt['allocation']==H
  original={x['q']:x['sha256']for x in receipt['sources']};assert set(original)==training
 for v in files:
  q=int(v['quarter']);assert q in training and q not in hidden
  z,data=source(v,original.get(q));entries.append(z);units.append(data)
 t,s,p=(np.concatenate(arr)for arr in zip(*units))
 assert np.all(np.diff(t)>0)
 rawh=sha(t.tobytes()+s.tobytes()+p.tobytes())
 if reference is not None:assert rawh==receipt['array_sha256']
 mem=io.BytesIO();np.savez_compressed(mem,t=t,s=s,p=p)
 record=dict(KIC=k,allocation=H,release=release,product=sha(mem.getvalue()),array_sha256=rawh,sources=entries)
 atomic(dest,mem.getvalue());atomic(j,(json.dumps(record,indent=1)+'\n').encode())
 print('OK',row['index'],k,len(entries),len(t),mem.tell(),flush=True)
def main(args):
 r,f=allocation();keys=[k for k,z in r.items()if args.start<=int(z['index'])<=args.end]
 assert len(keys)>0 and 1<=args.workers<=2
 assert args.release and re.fullmatch('[0-9a-f]{40}',args.release)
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
 p.add_argument('--release',required=True);p.add_argument('--start',type=int,default=1);p.add_argument('--end',type=int,default=40);p.add_argument('--workers',type=int,default=2)
 p.add_argument('--dest',type=Path);p.add_argument('--reference',type=Path)
 main(p.parse_args())
