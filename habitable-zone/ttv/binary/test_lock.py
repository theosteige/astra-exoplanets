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
 assert len(ledger)==10
 old=json.loads(gzip.decompress((root/'ledger.json.gz').read_bytes()))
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
  if rv[k]['control']:assert s['rank_linear_dip']==1 and s['rank_linear_bright']is None
 assert len(keys)==len(train)==126 and n==426956 and nbytes==54014400
 assert sum(t['science']=='1'for t in rv.values())==6
 for z in load(root/'injection_plan.json')['plans']:
  k=z['KIC']
  for sign,pref in [(1,'positive'),(-1,'negative')]:
   name=pref+str(round(z['Rp']*10));s=load(root/f'{name}/{k}.json')
   assert s['truth']==z and s['injection_sign']==sign and s['arrays']==ledger[int(k)]['array_sha256']
 assert len(read(root/'control_rows.csv'))==4 and len(read(root/'injection_rows.csv'))==36
 assert all(int(r['KIC'])in rv and int(rv[int(r['KIC'])]['science'])for r in read(root/'evidence.csv.gz'))
 return latest
def forecast_audit(root):
 latest=history(root)
 assert whitelist(root)==WHITELIST=={8845205:([1,-1,0],[6,9,12,15])}
 kois=[x for x in read(root/'reference.csv')if x['status']=='CONFIRMED']
 assert len(kois)==10 and all(float(x['z'])>=5. and abs(float(x['z'])+float(x['mirror']))<1e-7 for x in kois)
 assert len(read(root/'discovery_geometry.csv'))==78 and all(t['matching']=='True'for t in read(root/'discovery_geometry.csv'))
 known=load(root/'prior_review.json')
 assert len(known)==6 and sum(w['files']for w in known.values())==457
 for section in ('tags','grid_tags'):assert sum(len(w[section])for w in known.values())==654
 for k,w in load(root/'prior_sources.json').items():
  assert digest(root/f'prior/{k}/screen.json')==w['screen']
  for n,entry in w['receipts'].items():
   assert entry==load(root/f'prior/{k}/{n}.meta.json')
 diag=load(root/'calibration.json')
 assert len(diag)==6 and all(all(t['tests'].values())for t in diag[:2])and all(t['status']=='not recovered'for t in diag[2:5])
 assert abs(diag[0]['z']-diag[1]['z'])<1.e-7 and diag[5]['z']>12.
 assert diag[0]['lpd']['dimming']['PDC']>0. and diag[0]['lpd']['brightening']['PDC']<0.
 assert diag[1]['lpd']['brightening']['PDC']>0. and diag[1]['lpd']['dimming']['PDC']<0.
 assert diag[5]['lpd']['dimming']['PDC']>0.
 assert len(read(root/'forecast_power.csv.gz'))==4608
 test=load(root/'forecast_power.json')
 assert sum(x['primary']for x in test['summary'] if x['sign']==1 and x['depth']==270.)==25
 assert len([x for x in read(root/'evidence_stress.csv')if x['gate']=='True'])==1
 sources=load(root/'noise560.json')
 assert sources['inflation']==1.25 and set(map(int,sources['quarter_sd']))=={1,2,3,4,5,7,8,10,11,13,14,16,17}
 assert len(read(root/'eccentric560.csv'))==373 and len(read(root/'eccentric560_rejected.csv'))==407
 return latest
def verify_test(root=D):
 assert __debug__
 time=forecast_audit(root)
 f=root/'forecast';q=load(f/'lock.json');h=digest(f/'lock.json')
 assert (f/'lock.sha256').read_text()==h+'  lock.json\n'
 assert q['allocation']==LOCK and q['discovery_commit']==REMOTE and q['utc']>time
 assert set(SEAL)<=set(q['inputs'])and {'test_lock.py','reserve.py','family.py','verify_score.py','test_score.py','forecast/family.json','allow.json','PROTOCOL.md','recovery.jsonl.gz','calibration.json','forecast_power.json','predictive.py','clock/8845205_offset_dip_8.json','clock/8845205_control.json'}<=set(q['inputs'])
 for n,d in q['inputs'].items():
  assert not n.startswith(('/','tests/','../')) and '..'not in Path(n).parts
  assert digest(root/n)==d,n
 a=load(f/'family.json')
 assert a==calculate(root)and set(a)=={'8845205'}
 g=a['8845205']
 assert [x['choice']for x in g]==[1,-1,0] and [x['sign']for x in g]==[1,-1,1]
 assert [len(x['visits'])for x in g]==[12,12,20]
 assert g[0]['visits']==g[1]['visits']
 assert dict(g[0]['prediction'],sign=-1)==g[1]['prediction']
 assert all(x['test']==g[0]['test']and x['n_science_trials']==18 and x['use']==[6,9,12,15]and x['minimum']==dict(n=3,q=2)for x in g)
 assert all(len(x['prediction']['depth_conditional'])==len(x['prediction']['sample'])==385 for x in g)
 assert all(z['role']=='test'and z['KIC']=='8845205'and not z['seen_sha']for z in g[0]['test'])
 assert [int(z['quarter'])for z in g[0]['test']]==[6,9,12,15]
 assert q['files']==[z['key']for z in g[0]['test']]and len(set(q['files']))==4
 assert sum(int(z['expected'])for z in g[0]['test'])==q['bytes']==1918080
 return h,a
if __name__=='__main__':
 h,a=verify_test();print('Verified',h,'inputs',len(load(D/'forecast/lock.json')['inputs']),'stars',len(a),'forecasts',sum(map(len,a.values())),'test LC files',len(load(D/'forecast/lock.json')['files']))
