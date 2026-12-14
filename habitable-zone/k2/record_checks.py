"""Audit trail for visual and numerical triage on discovery products only."""
from pathlib import Path
import sys,json,csv,io,hashlib,math
from acquire import sample,sha,stamp,write,A
OUT=Path('findings/multi_checks')
def csv_bytes(rows):
 f=io.StringIO();w=csv.DictWriter(f,list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
 return f.getvalue().encode()
def tojson(v):return (json.dumps(v,indent=2,allow_nan=False)+'\n').encode()
def freeze():
 if (OUT/'trials.json').exists():raise RuntimeError('selection already frozen')
 trials=[];sources=[]
 for f in sorted(Path('tmp/comparison').glob('*.csv')):
  rows=list(csv.DictReader(f.open()));epic=int(f.stem)
  records=[q for q in rows if q['series']=='K2SFF']
  matches=[]
  for p in Path('tmp/vet').glob(f.stem+'_*.json'):
   trial=json.loads(p.read_text())['trial']
   if all(abs(float(q['center'])-trial['first']-float(q['cycle'])*trial['period'])<1.e-5 for q in records):matches.append(trial)
  if len(matches)!=1:raise ValueError(epic)
  modes=['mast']+(['ever']if any(v['series'].startswith('ever_')for v in rows)else[])
  pin=json.loads(f.with_suffix('.json').read_text())
  for meta in pin:
   sources.append(dict(epic=epic,url=meta['url'],sha256=meta['sha256'],size=meta['size'],accessed=meta['time']))
  trials.append(dict(epic=epic,test=list(sample()[epic].test),modes=modes,trial=matches[0]))
 write(OUT/'trials.json',tojson(trials));write(OUT/'sources.csv',csv_bytes(sources))
def record(retrieve=False):
 trials=json.loads((OUT/'trials.json').read_text());items=[]
 if retrieve:from compare import compare
 for a in trials:
  e=a['epic'];r=sample()[e]
  assert a['test']==list(r.test)
  if retrieve:
   raw,provenance=compare(e,a['trial'],a['modes'])
   expected={v['url']:v['sha256']for v in csv.DictReader((OUT/'sources.csv').open())if int(v['epic'])==e}
   assert expected=={q['url']:q['sha256']for q in provenance}
   raw=list(csv.DictReader(io.StringIO(csv_bytes(raw).decode())))
  else:raw=list(csv.DictReader(Path(f'tmp/comparison/{e}.csv').open()))
  for q in raw:
   assert int(q['campaign'])in r.train
   for k in ['depth_ppm','err_ppm','z','chi','center']:
    if q[k]:q[k]='%.5f'%float(q[k])
   items.append(q)
 data=csv_bytes(items)
 if retrieve:
  ref=list(csv.DictReader((OUT/'events.csv').open()))
  assert len(ref)==len(items)
  for a,b in zip(ref,items):
   for k,x in a.items():
    if x==b[k]:continue
    if k not in ['depth_ppm','err_ppm','z','chi']or not math.isclose(float(x),float(b[k]),rel_tol=1.e-5,abs_tol=.00003):raise ValueError((k,x,b[k]))
 else:write(OUT/'events.csv',data)
 print('Verified'if retrieve else 'Recorded',len(trials),'discovery clocks',len(items),'measurements',sha(data))
def catalog():
 rows=[]
 for f in sorted((A/'records').glob('*/*.json')):
  if f.name=='summary.json' or '.service.'in f.name:continue
  q=json.loads(f.read_text())
  if 'sha256' not in q:continue
  b=f.with_suffix('').read_bytes()
  assert sha(b)==q['sha256']
  rows.append(dict(epic=f.parent.name,product=f.name[:-5],url=q['url'],sha256=q['sha256'],bytes=q['size'],utc=q['time']))
 write(OUT/'catalogs.csv',csv_bytes(rows))
 print('Recorded',len(rows),'metadata sources')
if __name__=='__main__':
 if sys.argv[1]=='create':freeze();record();catalog()
 elif sys.argv[1]=='verify':record(True)
 else:raise ValueError(sys.argv[1])
