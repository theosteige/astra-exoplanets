"""Sealed verification, never a search. Default mode checks the release offline."""
from discovery import BASE,H,load,digest,sha,utc,atomic,session
from verify_score import score
from freeze import verify as allocation_verify
from pathlib import Path
import re,io,csv,gzip,json,shutil,time,argparse
import numpy as np
from astropy.io import fits
def save(p,v):atomic(p,(json.dumps(v,indent=1,allow_nan=False)+'\n').encode())
def identity(k):
 folder=BASE/'forecast'/str(k)
 h=digest(folder/'lock.json')
 assert __debug__ and (folder/'lock.sha256').read_text().strip()==h+'  lock.json'
 q=load(folder/'lock.json')
 assert q['KIC']==k and q['allocation']==H and allocation_verify(BASE)==H
 for n,h0 in q['inputs'].items():assert digest(BASE/n)==h0,n
 for n,h0 in q['sealed'].items():assert digest(folder/n)==h0,n
 a=load(folder/'prediction.json');assert a['KIC']==k and a['allocation']==H
 with gzip.open(BASE/'roles.csv.gz','rt')as f:rows=[v for v in csv.DictReader(f)if int(v['KIC'])==k]
 expected=[v for v in rows if v['role']=='test'];train=[v for v in rows if v['role']=='train']
 assert expected==a['test']and len(expected)==len(q['test'])
 assert {int(v['quarter'])for v in expected}==set(q['test'])
 assert {v['quarter']for v in train}==set(a['training_sources'])
 assert {v['quarter']for v in train}.isdisjoint({v['quarter']for v in expected})
 with gzip.open(BASE/'receipts.jsonl.gz','rt')as f:
  receipt=next(r for r in map(json.loads,f)if r['KIC']==k)
 assert a['training_digest']==receipt['array_sha256']
 assert a['training_sources']=={str(v['q']):v['sha256']for v in receipt['sources']}
 return h,a
def parse(raw,v):
 assert v['role']=='test'
 k=int(v['KIC']);q=int(v['quarter'])
 if len(raw)!=int(v['expected'])or len(raw)%2880 or not raw.startswith(b'SIMPLE'):raise ValueError('wrong file')
 with fits.open(io.BytesIO(raw),memmap=False,lazy_load_hdus=False)as hd:
  ph=hd[0].header;lh=hd[1].header
  if ph['QUARTER']!=q or ph['KEPLERID']!=k or ph['DATA_REL']!=25 or ph['OBSMODE'].strip().lower()!='long cadence':raise ValueError('wrong identity')
  if lh['BJDREFI']!=2454833 or lh['TIMESYS']!='TDB' or lh.get('BJDREFF',0.)!=0.:raise ValueError('timescale')
  checks=0
  for hdu in hd:
   if 'CHECKSUM' in hdu.header:
    x=hdu.fileinfo();total=int(np.frombuffer(raw[x['hdrLoc']:x['datLoc']+x['datSpan']],dtype='>u4').sum(dtype=np.uint64))
    while total>>32:total=(total>>32)+(total&0xffffffff)
    if total!=0xffffffff:raise ValueError('checksum')
    checks+=1
  if checks<2:raise ValueError('insufficient checksums')
  d=hd[1].data;t=d['TIME'].astype('<f8');s=d['SAP_FLUX'].astype('<f4');p=d['PDCSAP_FLUX'].astype('<f4')
  good=(d['SAP_QUALITY']==0)&np.isfinite(t)&np.isfinite(s)&np.isfinite(p)
  assert np.all(np.diff(t[good])>0.)
  z=dict(kic=k,q=q,rows=len(t),valid=int(sum(good)),checksums=checks,CROWDSAP=lh.get('CROWDSAP'),SEASON=ph.get('SEASON'),CHANNEL=ph.get('CHANNEL'))
  return z,t[good],s[good],p[good]
def paths(folder,v):
 b=folder/('q%02d'%int(v['quarter']))
 return b.with_suffix('.npz'),b.with_suffix('.json')
def retrieve(v,folder,lock,remote):
 assert v['role']=='test' and re.fullmatch(r'kepler/public/lightcurves/\d{4}/\d{9}/kplr\d{9}-\d{13}_llc.fits',v['key'])
 p,m=paths(folder,v);assert not(p.exists()or m.exists())
 key=v['key'];urls=['https://stpubdata.s3.amazonaws.com/'+key,'https://archive.stsci.edu/missions/kepler/'+key.split('/public/',1)[1]]
 tries=[]
 for i in range(4):
  requested=utc();url=urls[i%2]
  try:
   with session().get(url,stream=True,timeout=(8.,42.))as request:
    request.raise_for_status();mem=io.BytesIO()
    for block in request.iter_content(65536):
     if mem.tell()+len(block)>int(v['expected']):raise ValueError('response too long')
     mem.write(block)
   raw=mem.getvalue();received=utc()
   z,t,s,f=parse(raw,v)
   break
  except Exception as err:
   tries.append(dict(requested=requested,url=url,reason=type(err).__name__))
   if i<3:time.sleep(1.+i)
 else:
  save(m,dict(unavailable=True,q=int(v['quarter']),requested=requested,release=remote,lock=lock,errors=tries))
  return
 mem=io.BytesIO();np.savez_compressed(mem,t=t,s=s,p=f)
 z.update(requested=requested,received=received,url=url,expected_bytes=int(v['expected']),sha256=sha(raw),release=remote,lock=lock,errors=tries,arrays=sha(t.tobytes()+s.tobytes()+f.tobytes()),product=sha(mem.getvalue()))
 atomic(p,mem.getvalue());save(m,z)
def measure(k,folder):
 h,a=identity(k);start=load(folder/'started.json')
 assert start['lock']==h and start['KIC']==k
 data=[];hashes={};missing=[]
 for v in a['test']:
  p,m=paths(folder,v);w=load(m)
  assert w['lock']==h and w['release']==start['release'] and w['q']==int(v['quarter'])
  if w.get('unavailable'):
   missing.append(w['q']);continue
  assert w['kic']==k and w['product']==digest(p)and w['expected_bytes']==int(v['expected'])
  with np.load(p,allow_pickle=False)as bundle:t,s,f=bundle['t'],bundle['s'],bundle['p']
  assert sha(t.tobytes()+s.tobytes()+f.tobytes())==w['arrays']
  data.append((w,t,s.astype(float),f.astype(float)))
  hashes[str(w['q'])]=w['sha256']
 result=score(a['prediction'],data)
 return dict(KIC=k,lock=h,release=start['release'],sources=hashes,missing=missing,result=result)
def run(k,mode='check',release=None,folder=None):
 h,a=identity(k)
 if mode=='check':
  print('Sealed',k,h,[v['quarter']for v in a['test']]);return
 d=folder or BASE/'tests'/str(k)
 if mode=='release':
  if not re.fullmatch('[a-f0-9]{40}',release or ''):raise ValueError('independent timestamp release required')
  if shutil.disk_usage(BASE).free<13.35*2**30:raise OSError('storage budget')
  d.mkdir(parents=True,exist_ok=False);save(d/'started.json',dict(utc=utc(),KIC=k,lock=h,release=release))
  for v in a['test']:retrieve(v,d,h,release)
  z=measure(k,d);save(d/'result.json',z)
 elif mode=='replay':
  z=measure(k,d);old=load(d/'result.json')
  assert z['sources']==old['sources']and z['result']['status']==old['result']['status']
  if 'z'in z['result']['primary']:assert abs(z['result']['primary']['z']-old['result']['primary']['z'])<1e-7
 else:raise ValueError('unknown mode')
 sc=z['result'];print(k,sc['status'],sc.get('tests'))
 for label in ['primary','sap','point','broad']:
  print(label,{j:round(v,5)if isinstance(v,float)else v for j,v in sc[label].items()if j in 'n quarters z depth error p_phase p_bright oddeven secondary_z'.split()})
 return z
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('KIC',type=int);p.add_argument('mode',choices=['check','release','replay'],nargs='?',default='check')
 p.add_argument('--remote');a=p.parse_args()
 run(a.KIC,a.mode,a.remote)
