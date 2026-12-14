"""Verify the exact prospective tests offline, including prefix and signed clock scope."""
from family import *
from freeze import verify,read,SEAL
from opportunity import possible
def audit(root=D):
 assert __debug__ and verify(root)==LOCK
 release=load(root/'release.json')
 assert release['remote']==REMOTE and release['sha256']==LOCK and release['role']=='train'
 assert release['confirmed_utc']>load(root/'allocation.json')['utc']
 recfile=root/'receipts.jsonl.gz'
 assert digest(recfile)=='5039cb65fa122497416a0254bd19cb61acbff37a21499e77a80538ae044df82f'
 with gzip.open(recfile,'rt')as f:receipts={t['KIC']:t for t in map(json.loads,f)}
 roles=read(root/'roles.csv.gz')
 train={(int(t['KIC']),int(t['quarter'])):t for t in roles if t['role']=='train'}
 test={(int(t['KIC']),int(t['quarter'])):t for t in roles if t['role']=='test'}
 seen={};samples=0
 for k,a in receipts.items():
  assert a['allocation']==LOCK and a['release']==REMOTE
  assert a==load(root/f'derived/{k}.json')
  assert load(root/f'scan/{k}.json')['arrays']==a['array_sha256']
  for q in a['sources']:
   key=k,q['q'];assert key in train and key not in test and key not in seen
   v=train[key]
   assert int(v['expected'])==q['bytes']<int(v['full_bytes'])==q['full_bytes']
   assert q['range']=='bytes=0-'+str(q['bytes']-1)and q['etag']=='"'+v['etag']+'"'
   assert q['url']=='https://stpubdata.s3.amazonaws.com/'+v['key']and q['kic']==k
   assert q['checksums']==2 and q['DATA_REL']==25 and q['received']>=q['requested']>release['confirmed_utc']
   seen[key]=q['sha256'];samples+=q['selected']
 assert len(receipts)==10 and len(seen)==113 and len(test)==36 and set(train)==set(seen)
 assert len(set(seen.values()))==113 and samples==367736 and set(train).isdisjoint(test)
 return receipts,train,test
def signs(root=D):
 assert rows(root/'shortlist.csv')==[{k:str(v)for k,v in r.items()}for r in screen(root)]
 assert rows(root/'opportunity.csv')==[{k:str(v)for k,v in r.items()}for r in possible(root)]
 assert len(read(root/'evidence.csv.gz'))==364
 c=load(root/'calibration_test.json')
 good,both,rev,neg,one=c['synthetic']
 assert all(good['tests'].values()) and all(both['tests'].values())
 assert max(abs(good['z']-both['z']),abs(good['z']+rev['z']),abs(good['z']+neg['z']))<1e-8
 assert all(t['status']=='not recovered'for t in (rev,neg,one))
 assert set(c['controls'])=={'7286173','8036287'}
 for t in c['controls'].values():assert t['status']=='positive control: recovered for follow-up' and all(t['tests'].values())
def verify_test(root=D):
 rec,train,test=audit(root)
 f=root/'forecast';q=load(f/'lock.json');h=digest(f/'lock.json')
 assert (f/'lock.sha256').read_text()==h+'  lock.json\n'
 assert q['allocation']==LOCK and q['discovery_commit']==REMOTE
 assert q['utc']>max(v['received']for x in rec.values()for v in x['sources'])
 assert set(SEAL)<=set(q['inputs'])
 for n,d in q['inputs'].items():
  assert not Path(n).is_absolute()and '..'not in Path(n).parts
  assert digest(root/n)==d,n
 signs(root)
 a=load(f/'family.json');assert a==family(root)and {int(k)for k in a}==set(WHITELIST)
 cases={t['label']for g in a.values()for t in g}
 assert len(cases)==4
 nfiles=0
 for k,(choices,qs)in WHITELIST.items():
  forecasts=a[str(k)]
  assert [u['choice']for u in forecasts]==choices
  for t in forecasts:
   assert t['KIC']==k and t['allocation']==LOCK
   assert t['test']==[test[k,qq]for qq in qs]
   assert all((k,qq)not in train for qq in qs)
   assert len(t['prediction']['sample'])==(1 if t['choice']==0 else 513)
   if t['choice']==0:assert t['skip'] in ('Kepler-986 b','Kepler-1537 b')
   else:assert not t['skip']and t['eligible']==((k,t['choice'])!=(8036287,7))
  nfiles+=len(qs)
 assert nfiles==19 and q['files']==[v['key']for g in a.values()for v in g[0]['test']]
 assert Counter(t['label']for g in a.values()for t in g)=={'prospective dimming':5,'prospective brightening':9,'known positive':2,'one opportunity, descriptive only':1}
 checks=load(root/'positive.json')
 assert len(checks['controls'])==6 and len(checks['injections'])==10
 return h,a
if __name__=='__main__':
 h,a=verify_test()
 print('Verified',h,'inputs',len(load(D/'forecast/lock.json')['inputs']),'stars',len(a),'forecasts',sum(map(len,a.values())),'quarter prefixes',19)
