"""Cross-match published Yang & Liu flares with authorized discovery quarters only.
Use a server-side KIC plus time predicate. No requests for any unassigned dates."""
from design import *
from freeze import verify
import datetime,requests
TARGETS=[8869922,9396972,9475080,1293177,11597669,5175854,12644136]
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def flare(k):
 assert k in TARGETS
 folder=D/'yang_liu';folder.mkdir(exist_ok=True)
 with gzip.open(D/'receipts.jsonl.gz','rt')as f:q=next(t for t in map(json.loads,f)if t['KIC']==k)
 assert q['allocation']==verify(D)
 a=next(w for w in rows(D/'roster.csv')if w['KIC']==str(k))
 periods={r['q']:(float(r['TSTART']),float(r['TSTOP']))for r in q['sources']}
 assert set(periods)==set(map(int,a['train'].split())) and set(periods).isdisjoint(map(int,a['test'].split()))
 predicate=' OR '.join(f'("Begin">={t0} AND "End"<={t1})'for t0,t1 in periods.values())
 url='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
 name=folder/f'{k}.csv';receipt=folder/f'{k}.meta.json'
 if name.exists():
  assert digest(name)==read(receipt)['sha256']and read(receipt)['statement']==predicate
  b=name.read_bytes()
 else:
  t=utc();sources=[];rg=[]
  for q,(a0,a1)in periods.items():
   where={'-source':'J/ApJS/241/29/table2','-out':'KIC,Q,Begin,End,logE','-out.max':3000,'KIC':str(k),'Begin':f'{a0}..{a1}','End':f'{a0}..{a1}'}
   destination=folder/f'{k}_{q}.tsv'
   if destination.exists():
    raw=destination.read_bytes();remote=next(v.split('request=',1)[1].strip().split()[0]for v in raw.decode().splitlines()if v.startswith('#INFO\trequest='))
   else:
    for service in ['vizier.cfa.harvard.edu','vizier.u-strasbg.fr','vizier.cds.unistra.fr','cdsarc.cds.unistra.fr','vizier.cfa.harvard.edu']:
     try:
      r=requests.get('https://'+service+'/viz-bin/asu-tsv',params=where,timeout=(7.,33.));r.raise_for_status()
      if b'#ERROR'in r.content or b'#INFO\tError='in r.content or r.content.lstrip().startswith((b'<',b'Content-Type:'))or b'J/ApJS/241/29'not in r.content:raise ValueError('invalid catalog')
      raw=r.content;remote=r.url
      break
     except Exception as err:print(k,q,service,type(err).__name__,flush=True)
    else:raise IOError('No responsive archive')
   txt=[line for line in raw.decode('utf-8-sig').splitlines()if line.strip()and not line.startswith('#')]
   hits=[]
   if txt:
    assert txt[0].split('\t')==['KIC','Q','Begin','End','logE'],txt[0]
    hits=[{j:v.strip()for j,v in row.items()}for row in csv.DictReader([txt[0],*txt[3:]],delimiter='\t')]
   for z in hits:
    assert int(z['KIC'])==k and a0<=float(z['Begin'])<=float(z['End'])<=a1
    assert int(z['Q'].strip().upper().removeprefix('Q'))==q
   rg.extend(hits);sources.append(dict(url=remote,q=q,count=len(hits),sha256=hashlib.sha256(raw).hexdigest()))
   if not destination.exists():destination.write_bytes(raw)
  buf=io.StringIO();writer=csv.DictWriter(buf,fieldnames=['KIC','Q','Begin','End','logE']);writer.writeheader();writer.writerows(rg)
  b=buf.getvalue().encode()
 data=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
 assert b'Begin'in b[:120]and b'End'in b[:120]and len(data)<3000
 for z in data:
  qnum=int(z['Q'].strip().upper().removeprefix('Q'));lo,hi=periods[qnum]
  assert int(z['KIC'])==k and lo<=float(z['Begin'])<=float(z['End'])<=hi
 if not name.exists():
  name.write_bytes(b);receipt.write_text(json.dumps(dict(requests=sources,statement=predicate,requested=t,received=utc(),sha256=digest(name),discovery_windows=periods),indent=1)+'\n')
 trial=read(D/f'scan/{k}.json')['dip'][0]
 centers=[(trial['E']+n*trial['P'],q)for q,(a0,a1)in periods.items()for n in range(math.ceil((a0-trial['E'])/trial['P']),1+math.floor((a1-trial['E'])/trial['P']))]
 offsets=[]
 for t0,q in centers:
  gaps=[max(float(z['Begin'])-t0,t0-float(z['End']),0.)for z in data if int(z['Q'].strip().upper().removeprefix('Q'))==q]
  offsets.append(dict(BKJD=t0,q=q,min_separation_days=min(gaps,default=None)))
 out=dict(KIC=k,period=trial['P'],width_d=trial['d'],n_flares=len(data),n_q=dict(Counter(z['Q']for z in data)),events=offsets)
 dest=folder/f'{k}.comparison.json'
 if dest.exists():assert read(dest)==out
 else:dest.write_text(json.dumps(out,indent=1)+'\n')
 print(k,len(data),out['n_q'],min((z['min_separation_days']for z in offsets if z['min_separation_days']is not None),default=None),flush=True)
if __name__=='__main__':
 for k in TARGETS[:4]:
  try:flare(k)
  except OSError:print(k,"INCOMPLETE",flush=True)
