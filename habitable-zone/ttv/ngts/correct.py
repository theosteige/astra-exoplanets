"""Exact authorized alternate-label retrieval. Do not score until every gate passes."""
from retrieve import *
import verify_correction as reg
INITIAL=RELEASE
def current():
 a=load(D/'authorization.json')
 assert __debug__ and re.fullmatch('[0-9a-f]{40}',a['remote']) and a['remote']!=INITIAL
 assert a['utc']>load(D/'correction.json')['utc'] and a['utc']<=stamp()
 assert a['sha256']==reg.audit()
 return a
def records():
 return {u['key']:u for u in load(D/'mirror/verified.json')}
def quality(st,row,raw):
 assert row['key']==st['key'] and st['index']==str(row['index']) and st['role']==row['role']
 g=next(x for x in table(D/'association/checks.csv')if x['SOURCE_ID']==st['key'])
 assert g['TWOMASS_ID']==st['name_2mass'] and g['NPTS_TOTAL']==st['NPTS_TOTAL']and g['NPTS']==st['NPTS']
 for k in ('RA_NGTS','DEC_NGTS'):assert abs(float(g[k])-float(st[k]))<1.e-7
 near=next(x for x in load(D/'association/neighbors.json')if x['key']==st['key'])
 target=[z for z in near['data']if z['ID']==st['tic']]
 assert len(target)==1 and target[0]['sep']<10.
 q=raw['q'];f=raw['f'];e=raw['e']
 assert len(q)==row['expected_count']==int(st['NPTS_TOTAL']) and np.all(np.isfinite(q))and np.all(q==q.astype(int))
 q=q.astype(int)
 pop=[[int(a),int(n)]for a,n in zip(*np.unique(q,return_counts=True))]
 assert pop==row['flags'],('flag population mismatch',pop,row['flags'])
 sums=[int(np.sum((q&(1<<j))>0))for j in range(5)]
 assert sums==row['bit_counts']==[int(g['FLAG_CNT_'+str(j)])for j in range(5)]
 n=int(np.sum(((q&15)==0)&np.isfinite(f)))
 assert n==int(g['NPTS']),('NPTS',n,int(g['NPTS']))
 valid=(q==0)&np.isfinite(f)&(f!=0)&np.isfinite(e)&(e>0)
 assert int(valid.sum())>1000
 med=float(np.median(f[valid]));ref=float(g['FLUX_MEAN'])
 assert med>0. and np.isfinite(med)and ref>0. and abs(med/ref-1.)<.015,('flux gate',med,ref)
 return dict(raw_pop=pop,bit_counts=sums,npts=n,accepted=int(valid.sum()),target_sep=target[0]['sep'],median=med,reference=ref,ratio=med/ref)
def request(st,row,rec):
 lookup=row['lookup'];q=query(lookup)
 assert row==records()[st['key']] and st==table_rows()[st['key']] and lookup not in table_rows()
 assert rec['release']==AUTH and rec['allocation']==AUTH['sha256']
 assert shutil.disk_usage(D).free>12.0*2**30
 params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=310000,QUERY=q)
 a=dict(requested=stamp(),q=q,limits=None,lookup=lookup);rec['requests'].append(a)
 assert a['requested']>AUTH['utc']
 with requests.get(URL,params=params,stream=True,timeout=(14,100),headers={'User-Agent':'NGTS-DR2-association/1.0','Accept-Encoding':'gzip, deflate'})as r:
  a.update(url=r.url,http=r.status_code,ctype=r.headers.get('Content-Type'),transfer=r.headers.get('Content-Encoding','identity'))
  r.raise_for_status();assert r.url.startswith(URL+'?')
  b=io.BytesIO()
  for block in r.iter_content(2**17):
   b.write(block)
   if b.tell()>32*2**20:raise ValueError('unexpected body length')
  payload=b.getvalue();a.update(received=stamp(),bytes=len(payload),sha256=sha(payload))
 assert payload.startswith(b'SOURCE_ID,HJD,SYSFLUX,FLUX_ERR,FLAG')
 y=pd.read_csv(io.BytesIO(payload),dtype={'SOURCE_ID':'category','HJD':'float64','SYSFLUX':'float64','FLUX_ERR':'float64','FLAG':'float64'},float_precision='round_trip')
 assert y.SOURCE_ID.eq(lookup).all() and len(y)==row['expected_count']
 a.update(rows=len(y))
 data={k:y[n].to_numpy(dtype='<f8')for k,n in zip('hfeq',['HJD','SYSFLUX','FLUX_ERR','FLAG'])}
 assert np.all(np.isfinite(data['h']))and 2457200.<data['h'].min()<=data['h'].max()<2458300.
 a.update(earliest=float(data['h'].min()),latest=float(data['h'].max()))
 return canonical(data)
def check_product(st,base,auth):
 key=st['key'];row=records()[key];p=base/f'{key}.json';j=load(p);z=p.with_suffix('.npz')
 assert j['star']==st and j['lookup']==row and j['release']==auth and j['allocation']==auth['sha256'] and j['key']==key
 assert j['rows']==row['expected_count'] and len(j['input_sha256'])==64 and digest(z)==j['product']
 assert j['gate']['raw_pop']==row['flags'] and j['gate']['bit_counts']==row['bit_counts']and j['gate']['npts']==int(st['NPTS'])
 assert j['gate']['target_sep']<10. and abs(j['gate']['ratio']-1.)<.015 and j['reduced']['valid']==j['gate']['accepted']
 for r in j['requests']:
  assert r['q']==query(row['lookup']) and r['requested']>auth['utc'] and r['lookup']==row['lookup']
 assert j['requests'][-1]['http']==200 and len(j['requests'][-1]['sha256'])==64
 with np.load(z,allow_pickle=False)as f:arr={n:f[n]for n in f.files}
 assert set(arr)==set('tfsn')and len(arr['t'])==j['reduced']['n']and np.all(np.diff(arr['t'])>0)
 assert j['array_sha256']==sha(b''.join(arr[n].tobytes()for n in sorted(arr)))
 return j
def one(st,base):
 key=st['key'];row=records()[key];p=base/f'{key}.json';fail=base/'issues'/p.name
 if fail.exists():
  print('REJECTED',st['index'],key,flush=True);return False
 if p.exists():check_product(st,base,AUTH);return True
 assert not p.with_suffix('.npz').exists()
 j=dict(begin=stamp(),key=key,star=st,lookup=row,requests=[],release=AUTH,allocation=AUTH['sha256'])
 try:
  if dict(row['flags']).get(0,0)<=1000:raise ValueError('metadata quality gate: fewer than 1001 usable points, no query')
  for attempt in range(2):
   try:x,h=request(st,row,j);break
   except requests.RequestException as e:
    if j['requests']:j['requests'][-1]['connection_error']=str(e)[:240]
    if attempt:raise
    time.sleep(1.2)
  j.update(rows=len(x['h']),input_sha256=h)
  j['gate']=quality(st,row,x)
  data,summary=bin_series(st,x);assert summary['valid']==j['gate']['accepted']
  buf=io.BytesIO();np.savez_compressed(buf,**data);payload=buf.getvalue()
  j.update(reduced=summary,product=sha(payload),array_sha256=sha(b''.join(data[n].tobytes()for n in sorted(data))),finish=stamp())
  save(p.with_suffix('.npz'),payload);record(p,j);check_product(st,base,AUTH)
  print('OK',st['index'],key,row['lookup'],round(j['gate']['ratio'],5),summary['n'],flush=True);return True
 except Exception as e:
  j.update(finish=stamp(),failure=repr(e)[:350]);record(fail,j)
  print('FAIL',st['index'],key,j['failure'],flush=True);return False
def main():
 global AUTH
 a=argparse.ArgumentParser();a.add_argument('--release',required=True);a.add_argument('--controls-only',action='store_true')
 a.add_argument('--workers',type=int,default=1);a.add_argument('--dest',type=Path,default=D/'corrected')
 p=a.parse_args();AUTH=current()
 assert p.release==AUTH['remote'] and __debug__ and 1<=p.workers<=2
 (p.dest/'issues').mkdir(parents=True,exist_ok=True)
 opts=records();all_stars=[s for s in table_rows().values()if s['key']in opts and(not p.controls_only or s['role']=='control')]
 with concurrent.futures.ThreadPoolExecutor(p.workers)as pool:
  outcome=list(pool.map(lambda s:one(s,p.dest),all_stars))
 print('Accepted',sum(outcome),'of',len(outcome),flush=True)
if __name__=='__main__':main()
