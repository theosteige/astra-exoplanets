"""Sealed verification, never a search. Default mode checks the release offline."""
from discovery import BASE,H,load,digest,sha,utc,atomic,session
from test_score import score
from freeze import verify as allocation_verify
from pathlib import Path
import re,io,csv,gzip,json,shutil,time,argparse,zipfile,hashlib
import numpy as np
from astropy.io import fits
def save(p,v):atomic(p,(json.dumps(v,indent=1,allow_nan=False)+'\n').encode())
from test_lock import verify_test,WHITELIST
def source(row,permit,expected_sha=None):
 # Only literal keys under the narrow 19-prefix test authorization.
 assert __debug__ and row['role']=='test' and row in permit
 signed=load(BASE/'forecast/lock.json')
 h=digest(BASE/'forecast/lock.json')
 assert digest(BASE/'forecast/family.json')==signed['inputs']['forecast/family.json']
 assert permit==load(BASE/'forecast/family.json')[str(row['KIC'])][0]['test']
 assert row['key']in signed['files']
 u=load(BASE/'unlock.json');start=load(BASE/'tests/started.json')
 assert h==u['sha256']==start['lock'] and u['remote']==start['release']
 assert utc()>=start['utc']>u['confirmed_utc']>signed['utc']
 assert (not(BASE/'tests/results.json').exists())or (expected_sha and re.fullmatch('[0-9a-f]{64}',expected_sha))
 if shutil.disk_usage(BASE).free<=12.*2**30:raise OSError('insufficient storage')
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
    entry=dict(status=206,kic=k,q=q,expected_bytes=n,url=url,range=req['Range'],etag=tag,full_bytes=size,requested=t0,received=utc(),attempts=tries,bytes=n,sha256=hs,checksums=checks,rows=len(t),selected=int(ok.sum()))
    entry.update({u:ph.get(u)for u in ['SEASON','CHANNEL','MODULE','OUTPUT','DATA_REL','PROCVER','RA_OBJ','DEC_OBJ']})
    entry.update({u:lh.get(u)for u in ['TSTART','TSTOP','CROWDSAP','FLFRCSAP','TIMEDEL']})
    return entry,(t[ok],s[ok],p[ok])
  except Exception as ex:
   tries.append([j,url,type(ex).__name__,str(ex)[:120]])
   if j<3:time.sleep(.5*2**j)
 raise IOError(tries)
def paths(folder,v):
 b=folder/('q%02d'%int(v['quarter']))
 return b.with_suffix('.npz'),b.with_suffix('.json')
def retrieve(v,folder,lock,remote,permit):
 assert v['role']=='test' and v in permit and not (folder.parent/'results.json').exists()
 p,m=paths(folder,v);assert not(p.exists()or m.exists())
 requested=utc()
 try:
  z,(t,s,f)=source(v,permit)
 except IOError as e:
  save(m,dict(unavailable=True,q=int(v['quarter']),requested=requested,release=remote,lock=lock,errors=e.args[0]))
  return
 mem=io.BytesIO();np.savez_compressed(mem,t=t,s=s,p=f)
 z.update(release=remote,lock=lock,arrays=sha(t.tobytes()+s.tobytes()+f.tobytes()),product=sha(mem.getvalue()))
 atomic(p,mem.getvalue());save(m,z)
def measure(root=BASE):
 h,a=verify_test(BASE);start=load(root/'tests/started.json')
 release=load(root/'unlock.json')
 assert start['lock']==h==release['sha256']
 assert release['remote']==start['release'] and start['remote_utc']==release['confirmed_utc']
 assert start['utc']>start['remote_utc']>load(BASE/'forecast/lock.json')['utc']
 assert re.fullmatch('[0-9a-f]{40}',start['release'])
 assert {p.name for p in (root/'tests').iterdir() if p.is_dir()}==set(map(str,WHITELIST))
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
   assert w['kic']==k and w['product']==digest(p)and w['expected_bytes']==int(v['expected'])
   assert w['url']=='https://stpubdata.s3.amazonaws.com/'+v['key']
   assert w['status']==206 and w['checksums']==2 and w['bytes']==int(v['expected'])<int(v['full_bytes'])==w['full_bytes']
   assert w['range']=='bytes=0-'+str(w['bytes']-1) and w['etag']=='"'+v['etag']+'"'
   assert w['received']>=w['requested'] and w['DATA_REL']==25
   with np.load(p,allow_pickle=False)as bundle:t,s,f=bundle['t'],bundle['s'],bundle['p']
   assert len(t)==len(s)==len(f)==w['selected']
   assert sha(t.tobytes()+s.tobytes()+f.tobytes())==w['arrays']
   data.append((w,t,s.astype(float),f.astype(float)))
   hashes[str(w['q'])]=w['sha256']
  tests={}
  for obj in a[str(k)]:
   sc=score(obj,data);tests[str(obj['choice'])]=sc
   r=sc['primary'];brief=lambda x:round(float(x),5)if x is not None else None
   print(k,obj['choice'],sc['status'],'events',r['n'],'quarters',r['quarters'],'z',brief(r.get('z')),'sap',brief(sc['sap'].get('z')),'phase',brief(r.get('p_phase')),'bright',brief(r.get('p_bright')),'fail',[d for d,u in sc.get('tests',{}).items()if not u],flush=True)
  outcomes[str(k)]=dict(KIC=k,choices=choices,source_hashes=hashes,missing=missing,tests=tests,controls=[j for j in choices if j==0],brightenings=[j for j in choices if j<0])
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
  assert shutil.disk_usage(BASE).free>12.01*2**30
  d.mkdir(exist_ok=False)
  save(d/'started.json',dict(utc=utc(),release=j['remote'],lock=h,remote_utc=j['confirmed_utc']))
  for k in WHITELIST:
   sub=d/str(k);sub.mkdir(exist_ok=False)
   permit=a[str(k)][0]['test']
   for v in permit:retrieve(v,sub,h,j['remote'],permit)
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
