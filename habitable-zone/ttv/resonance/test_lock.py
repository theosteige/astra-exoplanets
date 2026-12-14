"""Offline independent verification of the discovery replay and frozen prospective experiment."""
from family import *
from freeze import SEAL
import gzip
WHITELIST={10388451: ([1], [3, 6, 9, 12]), 5697395: ([2, -10], [5, 8, 11, 14]), 8229458: ([3], [4, 10, 13, 15]), 12066569: ([4, 9, 11], [4, 7, 10, 13]), 9775938: ([5, -8], [9, 12, 15]), 2581554: ([-6], [4, 7, 9]), 11046025: ([-7], [6, 16]), 11337141: ([-12], [2, 6, 11]), 11669125: ([0], [4, 10, 13, 15]), 4263293: ([0], [2, 5, 12, 15]), 5609593: ([0], [4, 7, 10, 13]), 6442340: ([0], [5, 7, 10, 16]), 9205938: ([0], [3, 10, 14]), 11177676: ([0], [7, 10, 13])}
def history(root):
 assert verify(root)==LOCK
 u=load(root/'release.json');assert u['remote']==REMOTE and u['sha256']==LOCK
 assert u['confirmed_utc']>load(root/'allocation.json')['utc']and u['role']=='train'
 with gzip.open(root/'recovery.jsonl.gz','rt')as f:ledger={z['KIC']:z for z in map(json.loads,f)}
 assert len(ledger)==86
 old=json.loads(gzip.decompress((root/'receipt.json.gz').read_bytes()))
 rv={int(a['KIC']):a for a in read(root/'roster.csv')}
 assert set(rv)==set(ledger)
 train={(int(r['KIC']),int(r['quarter'])):r for r in read(root/'roles.csv.gz')if r['role']=='train'}
 n=0;keys=set();latest=u['confirmed_utc'];nbytes=0
 for k,m in ledger.items():
  assert m==load(root/f'derived/{k}.json')and m['allocation']==LOCK and m['release']==REMOTE
  s=load(root/f'scan/{k}.json')
  assert s['KIC']==k and s['arrays']==m['array_sha256']and s['allocation']==LOCK and s['injection_sign']is None
  assert m['prior']==old[str(k)]['sha256']and m['starts']>u['confirmed_utc']and m['ends']>=m['starts']
  latest=max(latest,m['ends'])
  assert len(m['sources'])==len(old[str(k)]['records'])
  for z,p in zip(m['sources'],old[str(k)]['records']):
   j=z['q'];r=train[k,j]
   assert z['sha256']==r['seen_sha']and z['sha256']not in keys
   assert z['KEPLERID']==k and z['QUARTER']==j and z['valid']==z['selected']and all(p[key]==z[key]for key in p)
   assert z['bytes']==int(r['expected'])and z['utc']<u['confirmed_utc']
   keys.add(z['sha256']);n+=z['valid'];nbytes+=z['bytes']
  assert {w['q']for w in m['sources']}==set(map(int,rv[k]['train'].split()))
  if m['mode']=='public':
   assert len(m['retrieved'])==len(m['sources'])
   for v,z in zip(m['retrieved'],m['sources']):
    assert v['sha256']==z['sha256']and v['kic']==k and v['q']==z['q']and m['starts']<=v['requested']<=v['received']<=m['ends']
  else:assert m['mode']=='local'and not m['retrieved']
  if rv[k]['survey']=='kepler':assert m['product']==old[str(k)]['npz']
  if rv[k]['control']:assert s['rank_linear_dip']==1 and s['rank_linear_bright']is None
 assert len(keys)==len(train)==1056 and n==3508184 and nbytes==450601920
 for z in load(root/'injection_plan.json')['plans']:
  k=z['KIC']
  for sign,name in [(1,'positive'),(-1,'negative')]:
   s=load(root/f'{name}/{k}.json');assert s['truth']==z and s['injection_sign']==sign and s['arrays']==ledger[int(k)]['array_sha256']
 diag=load(root/'calibration.json')
 assert len(diag)==5 and all(all(t['tests'].values())for t in diag[:2])and all(t['status']=='not recovered'for t in diag[2:])
 assert abs(diag[0]['z']-diag[1]['z'])<1.e-7
 assert len(load(root/'sensitivity.json'))==18
 stress=read(root/'evidence_stress.csv')
 assert len(stress)==164 and Counter(r['sign']for r in stress if r['gate']=='True')=={'1':20,'-1':19}
 assert len(read(root/'evidence.csv.gz'))==3217
 a=load(root/'omit_only.json')
 assert a['original']==digest(root/'scan.py')and a['revised']==digest(root/'zero_safe.py')and a['first_failure']==6423922
 assert a['error']==digest(root/'failed_first.log')and a['amendment']==digest(root/'coverage_omission.py')
 review=load(root/'prior_review.json');assert len(review)==10
 for k,r in review.items():
  p=load(root/f'prior/{k}/screen.json')
  assert all(p['status'].values())and p['html_ok']and p['zenodo']['n']==0 and len(p['status'])==7
  assert r['files']==len(p['files'])and r['nasa']==p['nasa']and not p['nasa']['toi']
  for name in p['status']:
   meta=load(root/f'prior/{k}/{name}.meta.json');assert len(meta['sha256'])==64 and meta['received']>meta['requested']
   latest=max(latest,meta['received'])
 assert set(WHITELIST)<=set(rv)
 return latest
def verify_test(root=D):
 assert __debug__
 time=history(root)
 f=root/'forecast';q=load(f/'lock.json');h=digest(f/'lock.json')
 assert (f/'lock.sha256').read_text()==h+'  lock.json\n'
 assert q['allocation']==LOCK and q['discovery_commit']==REMOTE and q['utc']>time
 assert set(SEAL)<=set(q['inputs'])and {'test_lock.py','reserve.py','family.py','verify_score.py','test_score.py','forecast/family.json','PROTOCOL.md','recovery.jsonl.gz','calibration.json','sensitivity.json'}<=set(q['inputs'])
 for n,d in q['inputs'].items():
  assert not n.startswith(('/','tests/','../')) and '..'not in Path(n).parts
  assert digest(root/n)==d,n
 a=load(f/'family.json')
 assert a==calculate(root)
 assert set(a)==set(map(str,WHITELIST))
 for k,(labels,qs)in WHITELIST.items():
  group=a[str(k)]
  assert [z['choice']for z in group]==labels
  assert all(sorted(int(v['quarter'])for v in z['test'])==qs and set(z['use'])<=set(qs) and len(z['use'])>=2 and z['minimum']==dict(n=2,q=2)for z in group)
  assert all(v['role']=='test'and v['KIC']==str(k)and not v['seen_sha']for v in group[0]['test'])
  assert all(z['sign']==(-1 if z['choice']<0 else 1)for z in group)
 assert len(a)==14 and sum(map(len,a.values()))==18
 assert q['files']==[w['key']for g in a.values()for w in g[0]['test']]
 assert len(set(q['files']))==len(q['files'])==49
 assert sum(int(w['expected'])for g in a.values()for w in g[0]['test'])==23336640
 return h,a
if __name__=='__main__':
 h,a=verify_test();print('Verified',h,'inputs',len(load(D/'forecast/lock.json')['inputs']),'stars',len(a),'forecasts',sum(map(len,a.values())),'test LC files',49)
