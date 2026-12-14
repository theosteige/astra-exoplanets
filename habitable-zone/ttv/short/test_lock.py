"""Only offline validation. No network or test measurement access."""
from freeze import D,load,save,digest,verify,read
import json,gzip,datetime
LOCK='5c378040db6611126d4d86060bb1621a9d7cdc1093aea2d12aeb7d50f412a899'
REMOTE='64082affb63ecc54f3b4843a04451e922bab46c2'
WHITELIST={9396972:([1,3],[7,8]),9475080:([1],[7]),1293177:([1],[7]),5868793:([0],[7,8])}
def audit(root=D):
 assert __debug__ and verify(root)==LOCK
 release=load(root/'release.json')
 assert release['remote']==REMOTE and release['sha256']==LOCK and release['role']=='train'
 recfile=root/'receipts.jsonl.gz'
 assert digest(recfile)=='f870f1d175a15d4d54246dd2132f8c3500ce0d6c7b061cd3b5ec8da037d98345'
 with gzip.open(recfile,'rt')as f:receipts={t['KIC']:t for t in map(json.loads,f)}
 roles=read(root/'roles.csv.gz')
 train={(int(t['KIC']),int(t['quarter'])):t for t in roles if t['role']=='train'}
 test={(int(t['KIC']),int(t['quarter'])):t for t in roles if t['role']=='test'}
 seen={}
 for k,a in receipts.items():
  assert a['allocation']==LOCK and a['release']==REMOTE
  for q in a['sources']:
   key=k,q['q'];assert key in train and key not in test and key not in seen
   assert int(train[key]['expected'])==q['bytes'] and q['requested']>=release['confirmed_utc']
   seen[key]=q['sha256']
 assert len(receipts)==113 and len(seen)==290 and set(train)==set(seen)
 return receipts,train,test
def verify_test(root=D):
 rec,train,test=audit(root)
 f=root/'forecast';q=load(f/'lock.json');h=digest(f/'lock.json')
 assert (f/'lock.sha256').read_text()==h+'  lock.json\n'
 assert q['allocation']==LOCK and q['discovery_commit']==REMOTE
 for n,d in q['inputs'].items():assert digest(root/n)==d,n
 a=load(f/'family.json');assert {int(k)for k in a}==set(WHITELIST)
 nfiles=0
 for k,(choices,qs)in WHITELIST.items():
  cases=a[str(k)]
  assert [u['choice']for u in cases]==choices
  assert sorted(qq for kk,qq in test if kk==k)==qs
  for t in cases:
   assert t['KIC']==k and t['allocation']==LOCK and t['array_sha256']==rec[k]['array_sha256']
   assert t['discovery_sources']=={str(x['q']):x['sha256']for x in rec[k]['sources']}
   assert set(t['discovery_sources']).isdisjoint(set(map(str,qs)))
   assert t['test']==[test[k,qq]for qq in qs]
   assert len(t['prediction']['sample'])==(1 if k==5868793 else 513)
   assert t['requires_both_parities']==(k==9396972 and t['choice']==1)
  nfiles+=len(qs)
 assert nfiles==6
 return h,a
if __name__=='__main__':
 h,a=verify_test()
 print('Verified',h,'files',len(load(D/'forecast/lock.json')['inputs']),'stars',len(a),'forecasts',sum(map(len,a.values())),'quarter files',6)
