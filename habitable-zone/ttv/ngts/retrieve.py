"""Exact-source physical support and input receipts. No candidates are scored here."""
import argparse,concurrent.futures,io,os,shutil,time
import pandas as pd,numpy as np,requests
from astropy.time import Time
from freeze import *
from reduce_series import bin_series
H='f07663b4ed6c584ee172965c5306b8c08e2f384839c4ee34f740f782d366a598'
RELEASE='b9db8d0892b95093da0d18450985fd7e8a84e630'
URL='https://archive.eso.org/tap_cat/sync'
SOURCE='safcat.NGTS_LC_V2'
def save(p,buf):
 assert not p.exists()
 tmp=p.with_name(p.name+'.part');tmp.write_bytes(buf);tmp.replace(p)
def record(path,obj):save(path,(json.dumps(obj,indent=1,allow_nan=False)+'\n').encode())
def table_rows():return {v['key']:v for v in table(D/'roster.csv')}
def query(key,limits=None):
 assert re.fullmatch(r'NGTSJ[0-9]{6}\.[0-9][+-][0-9]{6}',key)
 q=f"SELECT SOURCE_ID,HJD,SYSFLUX,FLUX_ERR,FLAG FROM {SOURCE} WHERE SOURCE_ID='{key}'"
 if limits:
  lo,hi=limits;assert 2457000.<lo<hi<2458500.;q+=f' AND HJD>={lo:.6f} AND HJD<{hi:.6f}'
 return q
def chunk(star,requests_log,limits=None):
 assert __debug__ and RELEASE and verify()==H and table_rows().get(star['key'])==star
 assert shutil.disk_usage(D).free>12.0*(2**30)
 key=star['key'];q=query(key,limits);params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=310000,QUERY=q)
 a=dict(requested=stamp(),limits=limits,q=q);requests_log.append(a)
 with requests.get(URL,params=params,stream=True,timeout=(14,100),headers={'User-Agent':'NGTS-DR2-replay/1.0','Accept-Encoding':'gzip, deflate'})as r:
  a.update(url=r.url,http=r.status_code,ctype=r.headers.get('Content-Type'),transfer=r.headers.get('Content-Encoding','identity'),content_bytes=r.headers.get('Content-Length'))
  r.raise_for_status()
  assert r.url.startswith(URL+'?')
  # Keep this source in memory only. Enforce an explicit safety cap.
  b=io.BytesIO()
  for block in r.iter_content(2**17):
   b.write(block)
   if b.tell()>32*2**20:raise ValueError('unexpected body length')
  payload=b.getvalue()
  a.update(received=stamp(),bytes=len(payload),sha256=sha(payload))
 if not payload.startswith(b'SOURCE_ID,HJD,SYSFLUX,FLUX_ERR,FLAG'):
  raise ValueError('unexpected response '+str(payload[:310]))
 raw=pd.read_csv(io.BytesIO(payload),dtype={'SOURCE_ID':'category','HJD':'float64','SYSFLUX':'float64','FLUX_ERR':'float64','FLAG':'float64'},float_precision='round_trip')
 assert raw.SOURCE_ID.eq(key).all()
 a['rows']=len(raw)
 d={k:raw[n].to_numpy(dtype='<f8')for k,n in zip('hfeq',['HJD','SYSFLUX','FLUX_ERR','FLAG'])}
 if len(raw):
  assert np.isfinite(d['h']).all()
  a.update(earliest=float(d['h'].min()),latest=float(d['h'].max()))
  assert 2457200.<a['earliest']<=a['latest']<2458300.
  if limits:assert limits[0]<=a['earliest']and a['latest']<limits[1]
 return d
def canonical(x):
 # Sorting resolves arbitrary order of TAP result rows and equal timestamps.
 pivot=np.lexsort([x[k]for k in ['q','e','f','h']])
 x={n:v[pivot].astype('<f8',copy=False)for n,v in x.items()}
 for v in x.values():v[np.isnan(v)]=np.nan
 return x,sha(b''.join(x[n].tobytes()for n in sorted(x)))
def pull(star,log,mode):
 def acquire(limits=None):
  for i in range(2):
   try:return chunk(star,log,limits)
   except (requests.RequestException,ValueError)as e:
    if log:log[-1]['failure']=str(e)[:440]
    if i:raise
    time.sleep(1.2)
 assert mode in ('single','split')
 total=int(star['NPTS_TOTAL'])
 if mode=='single':
  data=acquire()
  if len(data['h'])==total:return data
  raise ValueError('single record mismatch '+str((len(data['h']),total)))
 start,end=Time([star['start_day'],star['end_day']],scale='utc').jd
 cuts=np.linspace(start-2.,end+3.,9)
 rows=[acquire((float(a),float(b)))for a,b in zip(cuts,cuts[1:])]
 data={k:np.concatenate([r[k]for r in rows])for k in rows[0]}
 if len(data['h'])!=total:raise ValueError('split record mismatch '+str((len(data['h']),total)))
 return data
def verify_unit(star,disk,full=True):
 key=star['key'];p=disk/f'{key}.json';j=load(p);z=disk/f'{key}.npz'
 assert j['key']==key and j['star']==star and j['allocation']==H and j['release']==RELEASE
 assert j['rows']==int(star['NPTS_TOTAL']) and len(j['input_sha256'])==64
 assert digest(z)==j['product']
 for a in j['requests']:
  assert a['q']==query(key,a['limits']) and a['requested']>'2026-12-14T04:24:53' and a['requested']>load(D/'allocation.json')['utc']
  if 'failure'not in a:
   assert a['http']==200 and len(a['sha256'])==64
 assert sum(a['rows']for a in j['requests']if 'failure'not in a)==j['rows']
 if full:
  with np.load(z,allow_pickle=False)as f:arr={n:f[n]for n in f.files}
  assert set(arr)==set('tfsn') and len(arr['t'])==j['reduced']['n']
  assert np.all(np.diff(arr['t'])>0)
  assert j['array_sha256']==sha(b''.join(arr[n].tobytes()for n in sorted(arr)))
 return j
def one(star,disk,mode):
 t0=time.monotonic();key=star['key'];p=disk/f'{key}.json'
 if p.exists():verify_unit(star,disk);return True
 assert not p.with_suffix('.npz').exists()
 log=[];rec=dict(allocation=H,release=RELEASE,key=key,star=star,begin=stamp(),mode=mode,requests=log)
 try:
  x,h=canonical(pull(star,log,mode))
  rec.update(rows=len(x['h']),input_sha256=h)
  data,summary=bin_series(star,x)
  buf=io.BytesIO();np.savez_compressed(buf,**data);payload=buf.getvalue()
  rec.update(reduced=summary,product=sha(payload),array_sha256=sha(b''.join(data[n].tobytes()for n in sorted(data))),finish=stamp())
  save(p.with_suffix('.npz'),payload);record(p,rec);verify_unit(star,disk)
  print('OK',star['index'],key,rec['rows'],summary['valid'],summary['n'],summary['days'],len(payload),round(time.monotonic()-t0,2),flush=True)
  return True
 except Exception as e:
  rec.update(finish=stamp(),failure=repr(e)[:380])
  q=disk/'issues';q.mkdir(exist_ok=True)
  record(q/f'{key}_{time.time_ns()}.json',rec)
  print('FAIL',star['index'],key,rec['failure'][:190],flush=True)
  return False
def main():
 v=argparse.ArgumentParser()
 v.add_argument('--release',required=True);v.add_argument('--start',type=int,required=True);v.add_argument('--end',type=int,required=True)
 v.add_argument('--workers',type=int,default=1);v.add_argument('--dest',type=Path,default=D/'reduced');v.add_argument('--mode',choices=['single','split'],default='single')
 a=v.parse_args()
 assert __debug__ and a.release==RELEASE and verify()==H and 1<=a.workers<=2 and 1<=a.start<=a.end<=187
 stars=table(D/'roster.csv')[a.start-1:a.end];a.dest.mkdir(parents=True,exist_ok=True)
 with concurrent.futures.ThreadPoolExecutor(a.workers)as pool:
  status=list(pool.map(lambda s:one(s,a.dest,a.mode),stars))
 print('Completed',sum(status),'of',len(stars),flush=True)
 if not all(status):raise SystemExit(1)
if __name__=='__main__':main()
