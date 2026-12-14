"""Sealed verification, never a search. Default mode checks the release offline."""
from discovery import BASE,H,load,digest,sha,utc,atomic,session
from test_score import score
import hashlib
from freeze import verify as allocation_verify
from pathlib import Path
import re,io,csv,gzip,json,shutil,time,argparse
import numpy as np
from astropy.io import fits
def save(p,v):atomic(p,(json.dumps(v,indent=1,allow_nan=False)+'\n').encode())
from test_lock import verify_test,WHITELIST
def parse(raw,v):
 assert v['role']=='test'
 k=int(v['KIC']);q=int(v['quarter'])
 if hashlib.md5(raw).hexdigest()!=v['etag']:raise ValueError('ETag')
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
  if checks!=3:raise ValueError('insufficient checksums')
  d=hd[1].data;t=d['TIME'].astype('<f8');s=d['SAP_FLUX'].astype('<f4');p=d['PDCSAP_FLUX'].astype('<f4')
  good=(d['SAP_QUALITY']==0)&np.isfinite(t)&np.isfinite(s)&np.isfinite(p)
  assert np.all(np.diff(t[good])>0.)
  z=dict(kic=k,q=q,etag=v['etag'],rows=len(t),valid=int(sum(good)),checksums=checks,CROWDSAP=lh.get('CROWDSAP'),SEASON=ph.get('SEASON'),CHANNEL=ph.get('CHANNEL'))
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
   with session().get(url,stream=True,timeout=(8.,42.),allow_redirects=False)as request:
    if request.status_code!=200:raise ValueError('unexpected response')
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
def measure(root=BASE):
 h,a=verify_test(BASE);start=load(root/'tests/started.json')
 u=load(root/'unlock.json');assert start['lock']==h==u['sha256']
 assert start['release']==u['remote'] and start['remote_utc']==u['confirmed_utc']>load(BASE/'forecast/lock.json')['utc']
 outcomes={}
 for k,(choices,qs)in WHITELIST.items():
  folder=root/f'tests/{k}'
  data=[];hashes={};missing=[]
  for v in a[str(k)][0]['test']:
   p,m=paths(folder,v);w=load(m)
   assert w['lock']==h and w['release']==start['release']and w['q']==int(v['quarter'])
   assert w['requested']>=start['utc']and w['requested']>start['remote_utc']
   if w.get('unavailable'):
    missing.append(w['q']);continue
   assert w['checksums']==3 and w['etag']==v['etag']
   assert w['kic']==k and w['product']==digest(p)and w['expected_bytes']==int(v['expected'])
   assert w['url'].endswith(v['key'].split('/public/')[-1])
   with np.load(p,allow_pickle=False)as bundle:t,s,f=bundle['t'],bundle['s'],bundle['p']
   assert sha(t.tobytes()+s.tobytes()+f.tobytes())==w['arrays']
   data.append((w,t,s.astype(float),f.astype(float)))
   hashes[str(w['q'])]=w['sha256']
  tests={}
  for obj in a[str(k)]:
   sc=score(obj,data);tests[str(obj['choice'])]=sc
   r=sc['primary'];brief=lambda x:round(float(x),5)if x is not None else None
   print(k,obj['choice'],sc['status'],'events',r['n'],'quarters',r['quarters'],'z',brief(r.get('z')),'sap',brief(sc['sap'].get('z')),'phase',brief(r.get('p_phase')),'bright',brief(r.get('p_bright')),'fail',[d for d,u in sc.get('tests',{}).items()if not u],flush=True)
   density=sc['predictive']
   if density['count']:print('predictive',obj['choice'],*[brief(density[z][q])for z in ('dimming','brightening')for q in ('PDC','SAP')],flush=True)
  assert choices==[1,-1,0]and len(tests)==3
  successful=lambda t:bool(t.get('tests'))and all(t['tests'].values())
  referral=successful(tests['1'])and not successful(tests['-1'])and successful(tests['0'])
  assert tests['1']['predictive']==tests['-1']['predictive']
  outcomes[str(k)]=dict(KIC=k,choices=choices,source_hashes=hashes,missing=missing,tests=tests,controls=[j for j in choices if j<=0],referral=referral)
  print('Disposition',k,'refer for independent follow-up'if referral else 'no referral',flush=True)
 return dict(lock=h,release=start['release'],outcomes=outcomes)
def run(mode='check',out=BASE):
 h,a=verify_test(BASE)
 if mode=='check':
  print('Validated detached forecasts',h,len(a));return
 if mode=='release':
  assert out==BASE
  d=BASE/'tests';j=load(BASE/'unlock.json')
  assert not d.exists()and j['sha256']==h and re.fullmatch('[a-f0-9]{40}',j['remote'])
  assert utc()>j['confirmed_utc']>load(BASE/'forecast/lock.json')['utc']
  assert shutil.disk_usage(BASE).free>12.25*2**30
  d.mkdir(exist_ok=False)
  save(d/'started.json',dict(utc=utc(),release=j['remote'],lock=h,remote_utc=j['confirmed_utc']))
  for k in WHITELIST:
   sub=d/str(k);sub.mkdir(exist_ok=False)
   for v in a[str(k)][0]['test']:
    assert shutil.disk_usage(BASE).free>12.25*2**30
    retrieve(v,sub,h,j['remote'])
  result=measure();save(d/'results.json',result)
 elif mode=='replay':
  cur=measure(out);prev=load(out/'tests/results.json')
  def compare(x,y):
   if isinstance(x,dict):
    assert set(x)==set(y)
    for w in x:compare(x[w],y[w])
   elif isinstance(x,list):
    assert len(x)==len(y)
    for p,q in zip(x,y):compare(p,q)
   elif isinstance(x,float):assert abs(x-y)<=1.e-8*max(1.,abs(x))
   else:assert x==y
  compare(cur,prev);print('All recorded tests replayed')
 else:raise ValueError(mode)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('mode',choices=['check','release','replay'],nargs='?',default='check')
 a=p.parse_args();run(a.mode)
