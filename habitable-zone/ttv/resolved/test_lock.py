"""Only offline validation. No network or test measurement access."""
from freeze import D,load,save,digest,verify,read
import json,gzip,datetime
LOCK='781d9d17dec9ffefe34a5a47bae29c7dc10f58bb18fff5cc6dc228c7d98aaae0'
REMOTE='1d950cabb84b026683893bbe4eb69ff0e7e5bf5e'
WHITELIST={9718066:([1,2,0,-1],[2,4,6,8,11,13,16]),10328699:([1],[3,5,8,10,12,16]),9015810:([1],[6,8,14])}
def audit(root=D):
 assert __debug__ and verify(root)==LOCK
 release=load(root/'release.json')
 assert release['remote']==REMOTE and release['sha256']==LOCK and release['role']=='train'
 recfile=root/'receipts.jsonl.gz'
 assert digest(recfile)=='38e2ef2af6a5187b1384eca2a03ae19a6377815d1c7b0889e7567e2171356f51'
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
 assert len(receipts)==40 and len(seen)==354 and len(test)==205 and set(train)==set(seen)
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
   assert len(t['prediction']['sample'])==(1 if t['choice']<=0 else 513)
   assert t['requires_both_parities']==(k==9718066 and t['choice']==2)
   assert t['skip']==({0:'Kepler-378 b',-1:'Kepler-378 c'}.get(t['choice'],False))
  nfiles+=len(qs)
 assert nfiles==16
 return h,a
if __name__=='__main__':
 h,a=verify_test()
 print('Verified',h,'files',len(load(D/'forecast/lock.json')['inputs']),'stars',len(a),'forecasts',sum(map(len,a.values())),'quarter files',16)
