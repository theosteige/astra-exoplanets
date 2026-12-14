"""Offline independent verification of the discovery replay and frozen prospective experiment."""
from family import *
from freeze import SEAL
import gzip
def whitelist(root=D):
 a=load(root/'allow.json')
 return {int(k):(v['choices'],v['quarters'])for k,v in a.items()}
WHITELIST=whitelist()if (D/'allow.json').is_file()else {}
def history(root):
 assert verify(root)==LOCK
 u=load(root/'release.json');assert u['remote']==REMOTE and u['sha256']==LOCK
 assert u['confirmed_utc']>load(root/'allocation.json')['utc']and u['role']=='train'
 with gzip.open(root/'recovery.jsonl.gz','rt')as f:ledger={z['KIC']:z for z in map(json.loads,f)}
 assert len(ledger)==45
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
 assert len(keys)==len(train)==572 and n==1936584 and nbytes==245151360
 for z in load(root/'injection_plan.json')['plans']:
  k=z['KIC']
  for sign,name in [(1,'positive'),(-1,'negative')]:
   s=load(root/f'{name}/{k}.json');assert s['truth']==z and s['injection_sign']==sign and s['arrays']==ledger[int(k)]['array_sha256']
 assert sum(v['science']=='1'for v in rv.values())==39
 assert len(read(root/'control_rows.csv'))==6 and len(read(root/'injection_rows.csv'))==24
 assert all(int(r['KIC'])in rv and int(rv[int(r['KIC'])]['science'])for r in read(root/'evidence.csv.gz'))
 return latest
def forecast_audit(root):
 latest=history(root)
 allow=whitelist(root)
 assert WHITELIST==allow and digest(root/'allow.json')=='4c6901be885adecaff60d7095c4ee6eed5a0348b22c576abe7e70a746a64e8c3'
 assert len(allow)==18 and sum(len(q)for _,q in allow.values())==64
 assert Counter((a>0)-(a<0)for labs,_ in allow.values()for a in labs)==Counter({-1:10,0:6,1:8})
 assert sum(len(q)for lab,q in allow.values()if lab==[0])==24
 assert len(read(root/'reference.csv'))>=34
 known=[t for t in read(root/'reference.csv')if t['source']=='KOI'and t['status']=='CONFIRMED']
 assert len(known)==34 and all(float(t['z'])>=5. and abs(float(t['z'])+float(t['mirror']))<1e-7 for t in known)
 assert len(read(root/'calendar_screen.csv.gz'))==2528 and len(read(root/'spacecraft.csv'))==329
 assert len(read(root/'discontinuities.csv'))==26 and len(read(root/'activity_guard.csv'))==24
 assert len(load(root/'support.json'))==24
 diag=load(root/'calibration.json')
 assert len(diag)==5 and all(all(t['tests'].values())for t in diag[:2])and all(t['status']=='not recovered'for t in diag[2:])
 assert abs(diag[0]['z']-diag[1]['z'])<1.e-7
 assert len(load(root/'sensitivity.json'))==sum(len(o[0])for o in allow.values())
 stress=read(root/'evidence_stress.csv')
 selected=[r for r in stress if r['gate']=='True'and float(r['score'])>=6.30]
 assert len(selected)==18 and len(stress)==190 and sum(r['gate']=='True'for r in stress)==54
 assert len(selected)+6==sum(len(o[0])for o in allow.values())
 assert all(int(r['predicted_n'])>=3 and int(r['predicted_q'])>=2 for r in selected)
 review=load(root/'prior_review.json')
 assert set(r['KIC']for r in selected)<=set(review)
 assert len(review)==18 and sum(len(v['files'])for v in review.values())==192
 assert sum(len(v['tags'])+len(v['grid_tags'])for v in review.values())==630
 assert all(not r['missing']and not r['nasaextra']and all(t['masked']for t in r['periods'])for r in review.values())
 for k,r in review.items():
  p=load(root/f'prior/{k}/screen.json')
  assert r['files']==p['files']and len(p['status'])==7
  for name in p['status']:
   if p['status'][name]:
    receipt=load(root/f'prior/{k}/{name}.meta.json');assert len(receipt['sha256'])==64
    assert r['digests'][name]==receipt['sha256'] and receipt['received']>=receipt['requested']
    latest=max(latest,receipt['received'])
   else:assert name in r['missing']
 return latest
def verify_test(root=D):
 assert __debug__
 time=forecast_audit(root)
 f=root/'forecast';q=load(f/'lock.json');h=digest(f/'lock.json')
 assert (f/'lock.sha256').read_text()==h+'  lock.json\n'
 assert q['allocation']==LOCK and q['discovery_commit']==REMOTE and q['utc']>time
 assert set(SEAL)<=set(q['inputs'])and {'test_lock.py','reserve.py','family.py','verify_score.py','test_score.py','forecast/family.json','allow.json','PROTOCOL.md','recovery.jsonl.gz','calibration.json','sensitivity.json'}<=set(q['inputs'])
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
 n=sum(map(len,a.values()))-6
 assert n>0 and all(z['n_science_trials']==n and len(z['visits'])>=3 for g in a.values()for z in g if z['choice']!=0)
 assert q['files']==[w['key']for g in a.values()for w in g[0]['test']]
 assert len(set(q['files']))==len(q['files'])==sum(len(qs)for _,qs in WHITELIST.values())
 assert sum(int(w['expected'])for g in a.values()for w in g[0]['test'])==q['bytes']==30360960
 return h,a
if __name__=='__main__':
 h,a=verify_test();print('Verified',h,'inputs',len(load(D/'forecast/lock.json')['inputs']),'stars',len(a),'forecasts',sum(map(len,a.values())),'test LC files',len(load(D/'forecast/lock.json')['files']))
