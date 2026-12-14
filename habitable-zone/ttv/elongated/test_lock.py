"""Reconstruct and verify the full prospective family. Standard library only, offline."""
from family import *
import re
from stellar_audit import assess
def audit(root=D):
 assert __debug__ and verify(root)==LOCK
 release=load(root/'release.json')
 assert release['remote']==REMOTE and release['sha256']==LOCK and release['role']=='train'
 assert release['confirmed_utc']>load(root/'allocation.json')['utc']
 recfile=root/'receipts.jsonl.gz'
 assert digest(recfile)=='6e5f3f75424c1b05a6933fb2da5f27f06e1359e22e29aefc419634e93a688e78'
 with gzip.open(recfile,'rt')as f:receipts={t['KIC']:t for t in map(json.loads,f)}
 roles=read(root/'roles.csv.gz')
 train={(int(t['KIC']),int(t['quarter'])):t for t in roles if t['role']=='train'}
 test={(int(t['KIC']),int(t['quarter'])):t for t in roles if t['role']=='test'}
 control={int(v['kepid']):v['kepoi_name']for v in read(root/'controls.csv')}
 seen={};samples=0;total=0
 for k,a in receipts.items():
  assert a['allocation']==LOCK and a['release']==REMOTE
  assert a==load(root/f'derived/{k}.json')
  sc=load(root/(f'cal_scan/{control[k]}.json'if k in control else f'scan/{k}.json'))
  assert sc['arrays']==a['array_sha256']and sc['allocation']==LOCK
  for q in a['sources']:
   key=k,q['q'];assert key in train and key not in test and key not in seen
   v=train[key]
   assert int(v['expected'])==q['bytes']and q['etag']==v['etag']and re.fullmatch('[0-9a-f]{32}',q['etag'])
   assert q['url']=='https://stpubdata.s3.amazonaws.com/'+v['key']and q['kic']==k
   assert q['checksums']==3 and q['DATA_REL']==25 and q['received']>=q['requested']>release['confirmed_utc']
   seen[key]=q['sha256'];samples+=q['selected'];total+=q['bytes']
 assert len(receipts)==104 and len(seen)==517 and len(test)==381 and set(train)==set(seen)
 assert len(set(seen.values()))==517 and samples==1736599 and total==222624000 and set(train).isdisjoint(test)
 return receipts,train,test
def signs(root=D):
 assert len(read(root/'evidence.csv.gz'))==4046 and len(load(root/'shortlist.json'))==323
 ch=read(root/'challenge.csv')
 assert len(ch)==323 and sum(v['gate']=='True'for v in ch)==21
 c=load(root/'calibration_test.json')
 good,both,rev,neg,one=c['synthetic']
 assert all(good['tests'].values()) and all(both['tests'].values())
 assert max(abs(good['z']-both['z']),abs(good['z']+rev['z']),abs(good['z']+neg['z']))<1e-8
 assert all(t['status']=='not recovered'for t in (rev,neg,one))
 assert set(c['controls'])=={str(k)for k,(choices,q)in WHITELIST.items()if choices==[0]}
 for t in c['controls'].values():assert t['status']=='positive control, recovered for follow-up' and all(t['tests'].values())
 checks=load(root/'positive.json')
 assert len(checks['controls'])==6 and len(checks['injections'])==18
 for c in checks['injections']:
  v=load(root/f"injected/{c['KIC']}.json")
  assert v['plan']==digest(root/'injection_plan.json') and v['photometry']==load(root/f"derived/{c['KIC']}.json")['array_sha256']
 u=load(root/'inner.json');assert len(u['models'])==8 and set(u['q'])=={x['q']for x in load(root/'derived/3967326.json')['sources']}
 assert assess()==load(root/'stellar_audit.json')
def verify_test(root=D):
 rec,train,test=audit(root)
 f=root/'forecast';q=load(f/'lock.json');h=digest(f/'lock.json')
 assert (f/'lock.sha256').read_text()==h+'  lock.json\n'
 assert q['allocation']==LOCK and q['discovery_commit']==REMOTE
 assert q['utc']>max(v['received']for x in rec.values()for v in x['sources'])
 assert set(SEAL)<=set(q['inputs'])and {'test_lock.py','reserve.py','family.py','test_score.py','verify_score.py','forecast/family.json','PROTOCOL.md'}<=set(q['inputs'])
 for n,d in q['inputs'].items():
  assert not Path(n).is_absolute()and '..'not in Path(n).parts
  assert digest(root/n)==d,n
 signs(root)
 a=load(f/'family.json');assert a==family(root)and {int(k)for k in a}==set(WHITELIST)
 nfiles=0
 for k,(choices,qs)in WHITELIST.items():
  forecasts=a[str(k)]
  assert [u['choice']for u in forecasts]==choices
  for t in forecasts:
   assert t['KIC']==k and t['allocation']==LOCK
   assert t['test']==[test[k,qq]for qq in qs]
   assert all((k,qq)not in train for qq in qs)
   assert len(t['prediction']['sample'])==(1 if t['choice']==0 else 513)
   if t['choice']==0:assert t['skip'].startswith('Kepler-')
   else:assert not t['skip']and t['eligible']==((k,t['choice'])!=(3967326,1004))
  nfiles+=len(qs)
 assert nfiles==44 and q['files']==[v['key']for g in a.values()for v in g[0]['test']]
 assert len(set(q['files']))==44
 assert Counter(t['label']for g in a.values()for t in g)=={'prospective dimming':6,'prospective brightening':9,'known positive':6,'interleaved shorter-period check':1}
 return h,a
if __name__=='__main__':
 h,a=verify_test()
 print('Verified',h,'inputs',len(load(D/'forecast/lock.json')['inputs']),'stars',len(a),'forecasts',sum(map(len,a.values())),'quarter files',44)
