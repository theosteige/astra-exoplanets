"""TGLC-only discovery. The role table governs every reduction of each sector."""
from freeze import *
import io,shutil,argparse,threading,requests
from functools import lru_cache
import numpy as np
from astropy.io import fits
from collections import defaultdict
def atomic(p,b):
 assert not p.exists()
 q=p.with_name(p.name+'.part');q.write_bytes(b);q.replace(p)
def record(p,j):atomic(p,(json.dumps(j,indent=1,allow_nan=False)+'\n').encode())
@lru_cache(maxsize=1)
def permitted():
 h=verify();a=read(D/'release.json')
 assert a['sha256']==h and re.fullmatch('[a-f0-9]{40}',a['remote']) and read(D/'allocation.json')['utc']<a['utc']<=stamp()
 stars,visits=check()
 active=defaultdict(list)
 for v in visits:
  if v['role']=='discovery':active[v['source_id']].append(v)
 return a,stars,active
def urls(st,v):
 a,all_stars,allowed=permitted();g=st['source_id'];s=int(v['sec']);c=int(v['cam']);h=int(v['ccd'])
 assert st==all_stars[int(st['rank'])-1]and v in allowed[g]and 1<=s<=55 and v['archive']=='TGLC'and v['role']=='discovery'
 u=g[:14].zfill(16);sub='/'.join(u[n:n+4]for n in range(0,16,4))
 tail=f'/tglc/s{s:04d}/cam{c}-ccd{h}/{sub}/hlsp_tglc_tess_ffi_gaiaid-{g}-s{s:04d}-cam{c}-ccd{h}_tess_v1_llc.fits'
 return tuple(url+tail for url in ('https://stpubdata.s3.amazonaws.com/mast/hlsp','https://archive.stsci.edu/hlsps'))
def parse(content,st,v):
 assert content.startswith(b'SIMPLE')and len(content)%2880==0
 with fits.open(io.BytesIO(content),memmap=False)as f:
  p=f[0].header;b=f[1].header;x=f[1].data
  assert int(p['GAIADR3'])==int(st['source_id']) and int(p['TICID'])==int(st['tic'])
  assert int(p['SECTOR'])==int(v['sec'])and int(p['CAMERA'])==int(v['cam'])and int(p['CCD'])==int(v['ccd'])
  assert b['BJDREFI']==2457000 and b['TIMESYS']=='TDB'
  sep=np.hypot((float(p['RA_OBJ'])-float(st['ra']))*np.cos(np.radians(float(st['dec']))),float(p['DEC_OBJ'])-float(st['dec']))*3600.
  assert sep<1.
  arr=np.rec.fromarrays([x['time'].astype('<f8'),x['cal_aper_flux'].astype('<f4'),x['cal_psf_flux'].astype('<f4'),(x['TESS_flags']!=0).astype('u1')+2*(x['TGLC_flags']!=0).astype('u1')],names='t,a,p,f')
  hdr={k:p.get(k)for k in ('TICID','GAIADR3','TESSMAG','CAMERA','CCD','RA_OBJ','DEC_OBJ','SECTOR')}
  hdr.update({k:b.get(k)for k in ('XPTIME','NEAREDGE','CPSF_ERR','CAPE_ERR','TSTART','TSTOP')})
  return arr,hdr
tls=threading.local()
def pull(st,v,history):
 if not hasattr(tls,'s'):tls.s=requests.Session();tls.s.headers.update({'User-Agent':'Temperate-Sector-Study/1.0 public archive'})
 for url in urls(st,v):
  assert shutil.disk_usage(D).free>12.*2**30
  item=dict(utc=stamp(),url=url);history.append(item)
  assert item['utc']>permitted()[0]['utc']
  try:
   with tls.s.get(url,timeout=(10,36),stream=True)as q:
    item['status']=q.status_code;q.raise_for_status()
    raw=io.BytesIO()
    for part in q.iter_content(65536):
     raw.write(part);assert raw.tell()<4*2**20
    b=raw.getvalue();item.update(bytes=len(b),sha256=sha(b),received=stamp())
  except requests.RequestException as e:
   item.update(issue=repr(e)[:320]);continue
  try:
   arr,hdr=parse(b,st,v)
   item.update(header=hdr,n=len(arr),array_sha256=sha(arr.tobytes()))
   return arr
  except Exception as e:
   item.update(rejected=repr(e)[:210]);return None
def validate(st,base):
 a,stars,allowed=permitted();g=st['source_id'];meta=base/f'{g}.json';p=meta.with_suffix('.npz');j=read(meta)
 assert j['release']==a and j['star']==st and j['npz']==digest(p)
 assert len(j['attempts'])==len(allowed[g])and j['begin']>a['utc']
 with np.load(p,allow_pickle=False)as u:
  assert set(u.files)==set(j['accepted'])
  for v,h in zip(allowed[g],j['attempts']):
   assert v==h['role']and 1<=len(h['requests'])<=2
   assert all(e['url']in urls(st,v)and e['utc']>a['utc']for e in h['requests'])
   r=h['requests'][-1];s=v['sec']
   assert ('array_sha256'in r)==(s in u)
   if s in u:assert sha(u[s].tobytes())==r['array_sha256']and len(u[s])==r['n']
 return j
def one(st,base):
 a,stars,allowed=permitted();g=st['source_id'];meta=base/f'{g}.json';p=meta.with_suffix('.npz')
 if meta.exists():return validate(st,base)
 assert not p.exists()
 log=[];data={};j=dict(star=st,release=a,begin=stamp(),attempts=log)
 for v in allowed[g]:
  e=dict(role=v,requests=[]);log.append(e);x=pull(st,v,e['requests'])
  if x is not None:data[v['sec']]=x
  elif 'rejected'in e['requests'][-1]:
   print('Rejected identity',st['rank'],v['sec'],flush=True)
 out=io.BytesIO();np.savez_compressed(out,**data);b=out.getvalue()
 j.update(accepted=list(data),npz=sha(b),finish=stamp())
 atomic(p,b);record(meta,j)
 return validate(st,base)
def main():
 q=argparse.ArgumentParser();q.add_argument('--remote',required=True);q.add_argument('--dest',type=Path,default=D/'discovery')
 q.add_argument('--start',type=int,default=1);q.add_argument('--end',type=int,default=200);q.add_argument('--workers',type=int,default=2)
 opts=q.parse_args();auth,stars,allowed=permitted()
 assert auth['remote']==opts.remote and __debug__ and 1<=opts.workers<=2 and 1<=opts.start<=opts.end<=len(stars)
 opts.dest.mkdir(exist_ok=True,parents=True);n=0;t0=time.monotonic()
 with concurrent.futures.ThreadPoolExecutor(opts.workers)as ex:
  for j in ex.map(lambda st:one(st,opts.dest),stars[opts.start-1:opts.end]):
   n+=len(j['accepted']);i=int(j['star']['rank'])
   if i<6 or i%10==0 or i==opts.end:print('Through',i,'products',n,'elapsed',round(time.monotonic()-t0,2),flush=True)
if __name__=='__main__':main()
