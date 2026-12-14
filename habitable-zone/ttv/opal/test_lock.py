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
 assert digest(recfile)=='442a7261f97fdb56db59c23722b72925b6670a277da0a68999a6a8765cfe2044'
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
 assert len(receipts)==5 and len(seen)==11 and len(test)==4 and set(train)==set(seen)
 assert len(set(seen.values()))==11 and samples==39504 and set(train).isdisjoint(test)
 return receipts,train,test
def signs(root=D):
 assert rows(root/'shortlist.csv')==[{k:str(v)for k,v in r.items()}for r in screen(root)]
 assert rows(root/'opportunity.csv')==[{k:str(v)for k,v in r.items()}for r in possible(root)]
 assert len(read(root/'evidence.csv.gz'))==373
 c=load(root/'calibration_test.json')
 good,both,rev,neg,one=c['synthetic']
 assert all(good['tests'].values()) and all(both['tests'].values())
 assert max(abs(good['z']-both['z']),abs(good['z']+rev['z']),abs(good['z']+neg['z']))<1e-8
 assert all(t['status']=='not recovered'for t in (rev,neg,one))
 assert set(c['controls'])==set(keyed(root/'controls.csv'))
 assert [k for k,v in c['controls'].items()if all(v['tests'].values())]==['5601258']
 from crosscheck import tally
 assert len(tally(root))==120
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
 assert cases=={'dimming','brightening'}
 nfiles=0
 for k,(choices,qs)in WHITELIST.items():
  forecasts=a[str(k)]
  assert [u['choice']for u in forecasts]==choices
  for t in forecasts:
   assert t['KIC']==k and t['allocation']==LOCK
   assert t['test']==[test[k,qq]for qq in qs]
   assert all((k,qq)not in train for qq in qs)
   assert len(t['prediction']['sample'])==513 and not t['skip']and t['eligible']
   assert t['minimum']['q']==1 and t['minimum']['n']>=3 and len(qs)==1
   assert t['sign']==(1 if t['choice']>0 else -1)
  nfiles+=len(qs)
 assert nfiles==3 and q['files']==[v['key']for g in a.values()for v in g[0]['test']]
 assert Counter(t['label']for g in a.values()for t in g)=={'dimming':6,'brightening':5}
 assert set(test)-{(k,q)for k,(_,qs)in WHITELIST.items()for q in qs}=={(10273058,3)}
 return h,a
if __name__=='__main__':
 h,a=verify_test()
 print('Verified',h,'inputs',len(load(D/'forecast/lock.json')['inputs']),'stars',len(a),'forecasts',sum(map(len,a.values())),'quarter prefixes',3)
