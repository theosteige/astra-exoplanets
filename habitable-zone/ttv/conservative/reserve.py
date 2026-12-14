"""Sealed verification, never a search. Default mode checks the release offline."""
from discovery import BASE,H,load,digest,sha,utc,atomic,session
import hashlib
from freeze import verify as allocation_verify
from pathlib import Path
import re,io,csv,gzip,json,shutil,time,argparse
import numpy as np
from astropy.io import fits
def save(p,v):atomic(p,(json.dumps(v,indent=1,allow_nan=False)+'\n').encode())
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
from test_lock import verify_test,confirmed
from replication import score,freeze_scores,PHASES
def urls(v):
 key=v['key'];assert re.fullmatch(r'kepler/public/lightcurves/\d{4}/\d{9}/kplr\d{9}-\d{13}_llc.fits',key)
 return {'archive':'https://archive.stsci.edu/missions/kepler/'+key.split('/public/',1)[1],
         's3':'https://stpubdata.s3.amazonaws.com/'+key}
def gate(root):
 h,p,old=verify_test(root);a=load(root/'forecast/lock.json')
 u=load(root/'unlock.json')
 assert h==u['sha256']and u['role']=='signed_replication'
 assert u['confirmed_utc']>a['utc'] and re.fullmatch('[0-9a-f]{40}',u['remote'])
 assert u['new_science']==len(p['science_files'])>0 and u['spent_controls']==12
 return u,p,old
def space():
 assert __debug__ and shutil.disk_usage(BASE).free>10.5*2**30
def science(v,folder,u,transport,WHITELIST):
 import requests
 assert v['role']=='test' and int(v['quarter'])in WHITELIST[int(v['KIC'])]
 p,m=paths(folder,v);assert not(m.exists()or p.exists())
 space();url=urls(v)[transport]
 time.sleep(1.15);requested=utc()
 try:
  with session().get(url,stream=True,timeout=(8.,50.),allow_redirects=False,headers={'Accept-Encoding':'identity'})as req:
   if req.status_code!=200:
    req.close()
    if req.status_code==429 or req.status_code>=500:time.sleep(65.)
    raise ValueError('unexpected response '+str(req.status_code))
   mem=io.BytesIO()
   for chunk in req.iter_content(65536):
    if mem.tell()+len(chunk)>int(v['expected']):raise ValueError('overlong product')
    mem.write(chunk)
  received=utc();raw=mem.getvalue();z,t,s,f=parse(raw,v)
 except Exception as ex:
  with (folder.parent/'failed.jsonl').open('a')as out:
   print(json.dumps(dict(requested=requested,stopped=utc(),key=v['key'],url=url,error=type(ex).__name__,why=str(ex)[:130])),file=out)
  if isinstance(ex,requests.exceptions.RequestException):time.sleep(45.)
  raise
 mem=io.BytesIO();np.savez_compressed(mem,t=t,s=s,p=f)
 z.update(requested=requested,received=received,url=url,expected_bytes=int(v['expected']),sha256=sha(raw),release=u['remote'],lock=u['sha256'],arrays=sha(t.tobytes()+s.tobytes()+f.tobytes()),product=sha(mem.getvalue()))
 atomic(p,mem.getvalue());save(m,z)
def old_inputs(old):
 for ks in sorted(old['control'],key=int):
  k=int(ks)
  for m in old['control'][ks]['receipt']:
   q=m['QUARTER'];assert q in old['control'][ks]['H']and m['KEPLERID']==k
   yield k,q,m
def control_paths(out,k,q):
 p=out/f'controls/{k}/{q}.npz';return p,p.with_suffix('.json')
def copy_old(root,old,u):
 out=root/'tests';stage=out/'spent_before.json'
 # No directory traversal or inference from other files. Record every digest before np.load.
 if not stage.exists():
  records=[]
  for k,q,m in old_inputs(old):
   space()
   p=root.parent.parent/f'kepler_reserved/{k}/{q}.npz'
   a=utc();digest0=digest(p);b=utc()
   records.append(dict(KIC=k,q=q,start=a,end=b,sha256=digest0,fits=m['sha256'],bytes=p.stat().st_size))
  save(stage,dict(utc=utc(),lock=u['sha256'],hashes=records))
 ledger=load(stage);assert ledger['lock']==u['sha256'] and len(ledger['hashes'])==12
 for (k,q,m),h in zip(old_inputs(old),ledger['hashes']):
  p,s=control_paths(out,k,q)
  assert (h['KIC'],h['q'],h['fits'])==(k,q,m['sha256'])and h['end']<=ledger['utc']
  if s.exists():assert digest(p)==h['sha256'];continue
  assert not p.exists();space();p.parent.mkdir(exist_ok=True,parents=True)
  a=utc();b=(root.parent.parent/f'kepler_reserved/{k}/{q}.npz').read_bytes()
  assert sha(b)==h['sha256']and len(b)==h['bytes']
  with np.load(io.BytesIO(b),allow_pickle=False)as z:
   assert json.loads(z['m'].tobytes())==m
  atomic(p,b);save(s,dict(lock=u['sha256'],started=a,end=utc(),receipt=m,bytes=len(b),sha256=h['sha256']))
def acquire(root,transport):
 u,p,old=gate(root);space();out=root/'tests';out.mkdir(exist_ok=True)
 if not(out/'started.json').exists():
  assert utc()>u['confirmed_utc'];save(out/'started.json',dict(release=u['remote'],lock=u['sha256'],utc=utc()))
 started=load(out/'started.json')
 assert started['utc']>u['confirmed_utc']and started['lock']==u['sha256']and started['release']==u['remote']
 copy_old(root,old,u)
 for i,v in enumerate(p['science_files']):
  k=int(v['KIC']);folder=out/f'science/{k}';folder.mkdir(exist_ok=True,parents=True)
  f,m=paths(folder,v)
  if m.exists():assert digest(f)==load(m)['product'];continue
  science(v,folder,u,transport,confirmed(root)[0])
  print(i+1,k,v['quarter'],digest(f)[:10],utc(),flush=True)
def read_series(root):
 u,p,old=gate(root);out=root/'tests';start=load(out/'started.json')
 assert start['lock']==u['sha256']and start['release']==u['remote']and start['utc']>u['confirmed_utc']
 data={};hashes=set()
 seen=set()
 before=load(out/'spent_before.json')
 assert before['lock']==u['sha256'] and len(before['hashes'])==12
 for (k,q,m),h in zip(old_inputs(old),before['hashes']):
  f,g=control_paths(out,k,q);info=load(g)
  assert (k,q)not in seen and (h['KIC'],h['q'],h['fits'])==(k,q,m['sha256'])
  assert start['utc']<=h['start']<=h['end']<=before['utc']<=info['started']<=info['end']
  assert info['lock']==u['sha256']and info['receipt']==m
  b=f.read_bytes();assert sha(b)==info['sha256']==h['sha256']and len(b)==h['bytes']==info['bytes']
  with np.load(io.BytesIO(b),allow_pickle=False)as a:
   assert json.loads(a['m'].tobytes())==m
   t,s,y=(a[n].astype(float)for n in 'tsp')
   assert len(t)==len(s)==len(y)==m['valid']and np.all(np.isfinite(t+s+y))and np.all(np.diff(t)>0)
  data.setdefault(k,[]).append((dict(m,q=q),t,s,y));seen.add((k,q));hashes.add(m['sha256'])
 assert len(seen)==12
 WHITELIST,KNOWN=confirmed(root)
 for v in p['science_files']:
  k=int(v['KIC']);q=int(v['quarter']);assert q in WHITELIST[k]and (k,q)not in seen
  f,m=paths(out/f'science/{k}',v);w=load(m)
  assert w['lock']==u['sha256']and w['release']==u['remote']and w['q']==q and w['kic']==k
  assert w['received']>=w['requested']>=start['utc']and w['checksums']==3 and w['etag']==v['etag']
  assert w['expected_bytes']==int(v['expected']) and w['url']in urls(v).values()and digest(f)==w['product']
  with np.load(f,allow_pickle=False)as bundle:t,s,y=bundle['t'],bundle['s'],bundle['p']
  assert sha(t.tobytes()+s.tobytes()+y.tobytes())==w['arrays']and len(t)==w['valid']
  seen.add((k,q));hashes.add(w['sha256']);data.setdefault(k,[]).append((w,t,s.astype(float),y.astype(float)))
 assert len(seen)==len(hashes)==12+len(p['science_files']) and set(data)==set(WHITELIST)|set(KNOWN)
 return data
def evaluate(root=BASE):
 data=read_series(root)
 r,null=score(root,data)
 assert len(r['results'])==len(load(root/'forecast/predictions.json')['clocks']) and r['draws']==PHASES==131071
 r['lock']=load(root/'unlock.json')['sha256']
 return r,null
def main():
 a=argparse.ArgumentParser();a.add_argument('mode',choices=['check','fetch','score','repeat']);a.add_argument('--transport',choices=['archive','s3'],default='archive');w=a.parse_args()
 h,p,old=verify_test(BASE)
 print('Verified',h,len(p['science_files']),sum(len(z['receipt'])for z in old['control'].values()),flush=True)
 if w.mode=='check':return
 if w.mode=='fetch':acquire(BASE,w.transport);return
 result,null=evaluate(BASE)
 if w.mode=='score':freeze_scores(BASE/'results',result,null)
 else:
  assert json.loads(json.dumps(result,allow_nan=False))==load(BASE/'results/scores.json')
  with np.load(BASE/'results/phase.npz',allow_pickle=False)as a:
   assert set(null)==set(a.files)and all(np.array_equal(a[k],v)for k,v in null.items())
 print('Calibration',result['controls_passed'],result['controls_supported'],result['calibrated'],'retained',result['retained'])
 for v in result['results']:
  y=v['same']
  print(v['key'],v['events'],round(y['z'],3),round(y['sap'],3),round(y['log_predictive_vs_zero'],2),[round(x['upper'],4)for x in y['phase'].values()],y['passed'],v['opposite']['passed'])
if __name__=='__main__':main()
