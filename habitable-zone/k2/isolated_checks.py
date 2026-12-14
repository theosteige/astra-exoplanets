"""Re-evaluate the signed shortlist at fixed times in all existing K2 reductions."""
import io,json,gzip,concurrent.futures as cf
from functools import lru_cache
from pathlib import Path
from astropy.io import fits
import numpy as np
from isolated_plan import BASE,PLAN,sha,LOCK,SPLIT,pin,sample,roster
from acquire import session,write,stamp,A,product,retrieve
from nearby_fetch import request
from check_products import address
from search import series,CAD,mad
from optics_plan import csv_bytes
from joint import diagnostics,win
from nearby_motion import local
import pdc,everest_fetch,continuation_fetch
PIN='4188709f12f2b870ef90dd0c0e1f5b7aa468c46ef6a8d5adb704a41737be6294'
@lru_cache()
def assignments():
 b=PLAN.read_bytes();doc=json.loads(b)
 if sha(b)!=PIN or doc['split']!=LOCK or doc['latek']!=SPLIT:raise ValueError('different shortlist')
 for f,h in doc['files'].items():assert sha(Path(f).read_bytes())==h
 seq={}
 for v in doc['cases']:
  e,c=v['epic'],v['campaign'];s=sample().get(e,roster().get(e))
  if c not in s.train or c in s.test or c==17 or e in (212563850,212563954,247458708):raise ValueError('not discovery')
  seq.setdefault((e,c),[]).append(v)
 return seq

def source(e,c,kind):
 if (e,c)not in assignments():raise ValueError('not an assigned training product')
 if kind=='PDC'and e in pdc.pdc_sample():return pdc.load(e,c)
 if kind=='K2SFF'and e in sample():
  b,q=retrieve(e,c)
  return series(b),q
 if kind=='FCOR':
  for module in (everest_fetch,continuation_fetch):
   if e in module.roster():
    path,q=module.source(e,c)
    if q.get('status','available')!='available':return None,q
    with np.load(path,allow_pickle=False)as s:return dict(TIME=s['t'],FCOR=s['f'],QUALITY=s['q']),q
 u=address(e,c,'mast')if kind=='PDC'else address(e,c,'ever')if kind=='FCOR'else'https://archive.stsci.edu/hlsps/'+product(e,c)
 path=A/'isolated'/f'{e}_{c}_{kind}.gz';meta=path.with_suffix('.json')
 if meta.exists():
  m=json.loads(meta.read_bytes());b=gzip.decompress(path.read_bytes())
  if m['url']!=u or m['lock']!=PIN or m['sha256']!=sha(b):raise ValueError('mismatched input')
 else:
  if kind=='PDC':
   with session().get(u,timeout=(10,45))as q:
    if q.status_code==404:b=None
    else:q.raise_for_status();b=q.content
  else:b=request(u,kind=='FCOR',c)
  b=b or b''
  if len(b)>1500000:raise ValueError('oversize')
  m=dict(url=u,size=len(b),sha256=sha(b),lock=PIN,utc=stamp(),status='available'if b else'not found')
  write(path,gzip.compress(b,mtime=0,compresslevel=2));write(meta,(json.dumps(m)+'\n').encode())
 if not b:return None,m
 if kind=='K2SFF':return series(b),m
 with fits.open(io.BytesIO(b),memmap=False)as h:
  a,d=h[0].header,h[1].header
  if a['KEPLERID']!=e or a['CAMPAIGN']!=c or d['TIMESYS']!='TDB'or d['BJDREFI']!=2454833:raise ValueError('identity')
  keys=['TIME','FCOR','QUALITY']if kind=='FCOR'else pdc.COLUMNS
  return {k:h[1].data[k].copy()for k in keys},m
def channels(pair):
 e,c=pair;result={};records=[]
 for tag in ('K2SFF','FCOR','PDC'):
  a,q=source(e,c,tag)
  records.append(dict(epic=e,campaign=c,product=tag,url=q['url'],sha256=q.get('sha256',''),status=q.get('status','available')))
  if a is None:continue
  if tag=='K2SFF':result[tag]=a;continue
  t=np.asarray(a['TIME'],dtype=float)
  f=np.asarray(a['FCOR'if tag=='FCOR'else'PDCSAP_FLUX'],dtype=float)
  flags=np.asarray(a['QUALITY'if tag=='FCOR'else'SAP_QUALITY'],dtype=int)
  sel=np.isfinite(t+f)&(f>0)&((flags&1130799)==0)
  if sel.sum()>200:result[tag]=(t[sel],(f[sel]/np.median(f[sel])-1.)*1.e6)
  if tag=='PDC':
   f,x,y=[np.asarray(a[k],dtype=float)for k in ('SAP_FLUX','POS_CORR1','POS_CORR2')]
   u=np.isfinite(t+f+x+y)&(f>0)&((flags&1130799)==0)
   if u.sum()<450:continue
   z,lev=local(t[u],f[u],x[u],y[u],days=.28,scale=.085,span=20.,neighbors=64)
   for label,k in [('SAP',lev<.25),('strict',(flags[u]==0)&(lev<.25))]:result[label]=(t[u][k],z[k])
 return result,records
def test(pair):
 data,ledger=channels(pair);rows=[]
 for v in assignments()[pair]:
  tc,d,s=v['time'],v['duration'],v['sign']
  for tag,(t,f)in data.items():
   consecutive=np.diff(t)<1.48*CAD
   if not consecutive.any():continue
   noise=max(8.,mad(np.diff(f)[consecutive])/np.sqrt(2.))
   for degree,bound in ((1,4.),(2,2.85),(2,4.)):
    if not np.any(abs(t-tc)<max(.16,d*bound)):continue
    a=win(t,f,noise,tc,d,degree,bound)
    if not a:continue
    a.camp=pair[1];a.j=0
    r=diagnostics(a,tc,1.,d,.13,s)
    if r is None:continue
    core=abs(t-tc)<.5*d
    flank=(abs(t-tc)>.6*d)&(abs(t-tc)<2.*d)
    dip=-s*(np.median(f[core])-np.median(f[flank]))if core.any()and flank.any()else 0.
    rows.append(dict(epic=v['epic'],sign=s,product=tag,degree=degree,bound=bound,duration=d,flux_step=dip,**r))
 return rows,ledger
def prefetch(pair):
 for tag in ('K2SFF','PDC','FCOR'):source(*pair,tag)
def run():
 seq=list(assignments());rows=[];ledger=[]
 with cf.ThreadPoolExecutor(max_workers=2)as work:
  stream=work.map(prefetch,seq)
  for i,(pair,_)in enumerate(zip(seq,stream)):
   a,b=test(pair);rows+=a;ledger+=b
   print(i+1,*pair,len(a),flush=True)
   if i%8==0:Path('tmp/isolated_checks.csv').write_bytes(csv_bytes(rows))
 pin(BASE/'checks.csv',csv_bytes(rows));pin(BASE/'receipts.csv',csv_bytes(ledger))
if __name__=='__main__':run()
