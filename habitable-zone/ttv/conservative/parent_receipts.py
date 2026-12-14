"""Import only existing training receipts, no numeric array or test access, preserving exact assigned quarters."""
from identity import *
import zipfile
A=D.parent.parent/'astra-exoplanets'/'habitable-zone'
def audit():
 base=D.parent.parent
 current={r['KIC']:r for r in read(D/'object_scope.csv')};assert len(current)==22
 blocked=set();records={};sources={};previous={};eligible={}
 def add(p):
  b=p.read_bytes();sources[str(p.relative_to(A))]=digest(b)
  return b
 def nums(s):return list(map(int,s.split()))
 seen={};side={}
 for tag in ('kepler','temper'):
  root=A/tag
  paths=sorted(root.rglob('prospective.json'))
  for p in paths:
   keys=[str(v['KIC'])for v in json.loads(add(p))['targets']]
   blocked.update(keys);seen[str(p.relative_to(A))]=keys
  excluded=sorted(p.name for p in (base/(tag+'_reserved')).iterdir()if p.is_dir()and p.name.isdigit())
  blocked.update(excluded);side[tag]=excluded
  for r in csv.DictReader(io.StringIO(gzip.decompress(add(root/'roster.csv.gz')).decode())):
   k=r['KIC']
   if k not in current:continue
   assert k not in previous and int(r['control']=='True')==int(current[k]['control'])
   previous[k]=dict(train=nums(r['train']),test=nums(r['test']),survey=tag)
 assert not blocked.intersection(k for k,v in current.items()if v['control']=='0'),blocked.intersection(current)
 assert previous.keys()==current.keys()
 print('prior tested',len(blocked),'role count',Counter(v['survey']for v in previous.values()))
 p=A/'kepler'/'training_receipts.jsonl.gz'
 for line in gzip.decompress(add(p)).splitlines():
  r=json.loads(line);k=str(r['m']['kic'])
  if k in previous:
   assert previous[k]['survey']=='kepler'
   records[k]=dict(records=r['m']['records'],missing=r['m']['missing'],train=r['m']['train'],npz=r['h'],bytes=r['n'],sha256=digest(line),src=str(p.relative_to(A)))
 for p in sorted((A/'temper'/'discovery').glob('rows_*.zip')):
  with zipfile.ZipFile(p)as z:
   candidates=[k for k in current if f'temper_results/{k}.json.gz'in z.namelist()]
   if not candidates:continue
   receipt=json.loads(add(p.with_suffix('.json')));assert receipt['sha256']==digest(add(p))
   for k in candidates:
    assert k not in records and previous[k]['survey']=='temper'
    raw=z.read(f'temper_results/{k}.json.gz');m=json.loads(gzip.decompress(raw))
    assert str(m['KIC'])==k and m['lock']==receipt['allocation_sha256']
    records[k]=dict(records=m['records'],missing=m['missing'],train=m['train'],extracted=m['extracted'],lock=m['lock'],sha256=digest(raw),src=str(p.relative_to(A)))
 inv={(r['KIC'],int(r['q'])):r for r in read(D/'inventory.csv')}
 assert records.keys()==current.keys(),current.keys()-records.keys()
 for k,r in records.items():
  prior=previous[k];q=prior['train'];h=prior['test'];visited=[]
  assert r['train']==q and not set(q)&set(h)
  for row in r['records']:
   j=row['QUARTER'];nr=inv[k,j];visited.append(j)
   assert str(row['KEPLERID'])==k and j not in h and j in q and len(row['sha256'])==64
   assert int(nr['bytes'])==row['bytes'] and row['url'].endswith(nr['key'].split('/public/')[1])
  assert sorted(visited+r['missing'])==sorted(q)
  r.update(survey=prior['survey'],test=h)
  eligible[k]=dict(KIC=k,train=' '.join(map(str,q)),test=' '.join(map(str,h)),used=' '.join(map(str,sorted(visited))),missing=' '.join(map(str,r['missing'])),available=' '.join(map(str,[j for j in h if(k,j)in inv])),bytes=sum(v['bytes']for v in r['records']),survey=prior['survey'],cache=int((base/(prior['survey']+'_cache')/(k+'.npz')).is_file()))
 save(D/'receipt_history.json',dict(sources=sources,prospective=seen,exclude_dirs=side,blocked=sorted(blocked),notes='Exclusions are names only. The separate archived discovery ledger contains original training file hashes and technical metadata. No reserved material included.'))
 (D/'receipt.json.gz').write_bytes(gzip.compress(json.dumps(records,sort_keys=False,separators=(',',':')).encode(),mtime=0))
 write(D/'receipt.csv',[eligible[k]for k in sorted(eligible,key=int)])
 print('receipts',len(records),'quarters',sum(len(t['records'])for t in records.values()),'missing',sum(len(t['missing'])for t in records.values()),'held in inventory',sum(len(r['available'].split())for r in eligible.values()),'cache',sum(r['cache']for r in eligible.values()))
if __name__=='__main__':audit()
