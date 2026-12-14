"""Authorized C17 test of the EPIC 212563850 single-event prediction.

No test access without the exact external seal digest. This program does not
compute aliases or combine recurrence epochs. File reads require an allowlist.
"""
import io,sys,json,gzip,concurrent.futures
from astropy.io import fits
from scipy.stats import beta
from optics_trials import injected
from optics_test import *
from optics_challenge import event
from optics_register import authorized,urls,pack
from acquire import A,session,sha,stamp,write
from nearby_fetch import request
from search import series
from optics_plan import csv_bytes

STORE=A/'optics_test'
class Insufficient(Exception):pass

def download(e,kind,digest):
 product=authorized(digest)['products'].get(str(e),{})
 if kind not in product or product[kind]!=urls(e)[kind]:raise ValueError('not a registered product')
 u=product[kind]
 dest=STORE/f'{e}_c17_{kind}.gz';meta=dest.with_suffix('.json')
 if meta.is_file():
  v=json.loads(meta.read_bytes())
  if v['epic']!=e or v['url']!=u or v['seal']!=digest or v['product']!=kind:raise ValueError('different experiment')
  b=gzip.decompress(dest.read_bytes())
  if sha(b)!=v['sha256']or len(b)!=v['bytes']:raise ValueError('archive data changed')
 else:
  if kind=='mission':
   with session().get(u,stream=True,timeout=(12,65))as r:
    if r.status_code==404:b=None
    else:
     r.raise_for_status();b=r.raw.read(1000001)
     if len(b)>1000000 or not b.startswith(b'SIMPLE'):raise ValueError('mission LC header')
  else:b=request(u,kind=='FCOR',17)
  status='HTTP_404'if b is None else 'ok'
  if b is None:b=b''
  v=dict(epic=e,product=kind,url=u,bytes=len(b),sha256=sha(b),seal=digest,status=status,utc=stamp())
  write(dest,gzip.compress(b,mtime=0,compresslevel=2));write(meta,pack(v))
 return b,v

def decoded(e,digest):
 data={};metadata={}
 for kind in ('mission','K2SFF','FCOR'):
  b,v=download(e,kind,digest)
  if v['status']!='ok':raise Insufficient('unavailable '+kind)
  if kind=='K2SFF':
   a=series(b)
   if a is None:raise Insufficient('incomplete K2SFF')
   data['K2SFF']=a
   continue
  with fits.open(io.BytesIO(b),memmap=False)as h:
   a,d=h[0].header,h[1].header
   if int(a['KEPLERID'])!=e or int(a['CAMPAIGN'])!=17 or d['TIMESYS']!='TDB'or int(d['BJDREFI'])!=2454833:raise ValueError('identity, campaign or time mismatch')
   z=h[1].data;t=z['TIME'].astype(float)
   mission=kind=='mission'
   q=z['SAP_QUALITY'if mission else'QUALITY'].astype(int)
   f=z['PDCSAP_FLUX'if mission else'FCOR'].astype(float)
   k=np.isfinite(t+f)&(f>0)&((q&1130799)==0)
   if k.sum()<600:raise Insufficient('few samples in '+kind)
   data['PDC'if mission else'FCOR']=(t[k],(f[k]/np.median(f[k])-1.)*1.e6)
   if mission:
    metadata={'channel':int(a['CHANNEL']),'crowding':str(d.get('CROWDSAP',''))}
    f,x,y=[z[key].astype(float)for key in ('SAP_FLUX','POS_CORR1','POS_CORR2')]
    k=np.isfinite(t+f+x+y)&(f>0)&((q&1130799)==0)
    if k.sum()<600:raise Insufficient('few SAP exposures with pointing')
    y0,lev=local(t[k],f[k],x[k],y[k],days=.28,scale=.085,span=20.,neighbors=64)
    m=(q[k]==0)&(lev<.25)
    data['SAP']=(t[k][m],y0[m])
 for tag,(t,y)in data.items():
  if len(t)<600:raise Insufficient('few usable exposures in '+tag)
  if t[0]<3340 or t[-1]>3420 or np.min(np.diff(t))<=.95*EXPOSURE:raise ValueError(f'inconsistent epochs {tag} {e}')
  metadata['n_'+tag]=len(t)
 return data,metadata

def evaluate(e,digest):
 data,metadata=decoded(e,digest)
 try:scores,result=scan(data,GRID)
 except ValueError as exc:
  if str(exc)in ('less than 10% trial coverage','no common trial'):raise Insufficient(str(exc))
  raise
 if result[1]['coverage']<.30:raise Insufficient('under 30% weighted common coverage')
 return data,scores,result,metadata
def grid_frame(scores):
 out=dict(epoch_bkjd=GRID,prior=clock(),common=np.all([scores[tag].ok for tag in RED[:3]],axis=0))
 for tag,u in scores.items():
  for k in ['z','support','sd','d','mis','share','ok']:
   out[tag+'_'+k]=getattr(u,k)
 return pd.DataFrame(out)
def context(scores,j):
 both=np.all([scores[tag].ok for tag in RED[:3]],axis=0)
 median=np.median([scores[tag].z for tag in RED[:3]],axis=0)
 k=(abs(GRID-GRID[j])<.04)&both
 if not k.any():return dict(covered=False,coincident=0.,offset_d=0.)
 m=np.argmax(np.where(k,abs(median),-1.))
 return dict(covered=True,coincident=float(median[m]),offset_d=float(GRID[m]-GRID[j]))
def inner_check(data):
 # Report the public .01 clock at fixed phase as a diagnostic only.
 rows=[]
 for i in range(60,75):
  tc=INNER[0]+i*INNER[1]
  if tc<GRID[0]or tc>GRID[-1]:continue
  for tag,(t,f)in data.items():
   o=event(t,f,tc,INNER[2])
   if o:rows.append(dict(source=tag,cycle=i,center=tc,z=o['z'],depth=o['depth'],se=o['err'],support=o['support']))
 return rows

def adjudicate(digest):
 experiment=authorized(digest)
 roster=list(map(int,experiment['analogs']))
 products=[(e,k)for e in [E]+roster for k in urls(e)]
 def receipt(pair):
  _,r=download(*pair,digest)
  return {k:v for k,v in r.items()if k!='utc'}
 with concurrent.futures.ThreadPoolExecutor(max_workers=2)as pool:
  receipts=list(pool.map(receipt,products))
 saved={}
 def save(name,b):
  pin(REG/name,b);saved[name]=sha(b)
 save('receipts.csv',csv_bytes(receipts))
 try:data,scores,target,metadata=evaluate(E,digest)
 except Insufficient as exc:
  v=dict(epic=E,seal=digest,verdict='insufficient',reason=str(exc),products=saved)
  pin(REG/'adjudication.json',pack(v));print(v['verdict'],str(exc));return
 save('target_grid.csv.gz',gzip.compress(grid_frame(scores).to_csv(index=False,lineterminator='\n').encode(),mtime=0))
 inner=inner_check(data)
 if inner:save('inner_check.csv',csv_bytes(inner))
 j=target[1]['selected']['j'];target_weight=target[1]['selected']['log_weighted']
 calibration={k:dict(noise=v.sigma,scale=v.scale)for k,v in scores.items()}
 rng=np.random.default_rng(SEED+1);times=rng.uniform(3346.55,3413.61,len(roster))
 null=[];trials=[];failed=[];summaries={}
 for i,e in enumerate(roster):
  try:a,u,result,m=evaluate(e,digest)
  except Insufficient as exc:
   failed.append(dict(epic=e,reason=str(exc)));continue
  context_data=context(u,j)
  compared=dict(epic=e,**m,**context_data)
  summaries[str(e)]=result
  for sign in (1,-1):
   r=brief(result[sign])
   null.append(dict(**compared,**r))
   trials.append(dict(epic=e,**injected(a,GRID,times[i],sign)))
  print(f'Comparison fields processed {i+1}/{len(roster)}',flush=True)
 if null:save('null.csv',csv_bytes(null))
 if trials:save('injections.csv',csv_bytes(trials))
 if failed:save('unusable.csv',csv_bytes(failed))
 if summaries:save('null_detail.json.gz',gzip.compress(pack(summaries),mtime=0))
 other=[v for v in null if v['sign']==1 and v['covered']]
 coincident=[v for v in other if abs(v['coincident'])>=3.]
 same=[v for v in coincident if v['channel']==metadata['channel']]
 rival=[v for v in null if v['pass_gate']and v['weighted']>=target_weight]
 nvalid=len(summaries)
 size=len({v['epic']for v in rival})
 ci=float(beta.ppf(.95,size+1,nvalid-size))if nvalid>size else 1.
 stats={}
 for s in (1,-1):
  q=[v for v in trials if v['sign']==s]
  stats[str(s)]=dict(n=len(q),visible=sum(v['visible']for v in q),recovered=sum(v['recovered']for v in q),null_pass=sum(v['pass_gate']for v in null if v['sign']==s))
 gates=dict(dimming=target[1]['passes'],no_inverted_pass=not target[-1]['passes'],analog_coverage=nvalid>=24,
   local_coverage=len(other)>=12,no_comparable_analogs=not rival,no_detector_cluster=len(coincident)<3 and len(same)<2)
 verdict='recovered'if all(gates.values())else'miss'
 if not gates['analog_coverage']or not gates['local_coverage']:verdict='insufficient'
 doc=dict(epic=E,seal=digest,campaign=17,prior_probability=experiment['probability'],window=metadata,calibration=calibration,
   target=target,verdict=verdict,gates=gates,analog_tests=stats,usable_analogs=nvalid,covered_at_selected=len(other),
   coincident=len(coincident),coincident_same_channel=len(same),comparable_analog_stars=size,comparison_upper95=ci,products=saved)
 pin(REG/'adjudication.json',pack(doc))
 print('Verdict',verdict,'gates',gates,flush=True)
 for s in (1,-1):print(brief(target[s]),flush=True)
 print('SHA256',sha((REG/'adjudication.json').read_bytes()),flush=True)
if __name__=='__main__':adjudicate(sys.argv[1])
