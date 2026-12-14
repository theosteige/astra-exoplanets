"""Standalone whole-quarter role, D audit and signed forecast verifier. Standard library only."""
from freeze import *
from control_scope import validate as prior_controls
import math,struct
LOCK='48749e102b3a08f85a6483d3c923ac30b3feb949419f0da67b668f5731dbd841'
REMOTE='2895e9e758f76485c471efc5a0f63334875d876c'
WHITELIST={4140528:[2,5,8,15],5002836:[4,7,10,15],5180528:[3,6,9,12],5442725:[2,7,14,16],5514976:[2,7,14],5603484:[3,6,12],7298281:[3,5,8,14],8685007:[3,10,13,16],9991488:[4,7,10,13],10426116:[2,4,9,14],11013072:[2,5,11,16]}
KNOWN={6444896:[9,13,15],6497146:[4,6,9,15],8120608:[2,7,9,12],10027247:[4,6,9,13]}
def history(root):
 assert verify(root)==LOCK
 u=load(root/'release.json');assert u['remote']==REMOTE and u['sha256']==LOCK
 assert u['confirmed_utc']>load(root/'allocation.json')['utc']and u['role']=='train'
 with gzip.open(root/'recovery.jsonl.gz','rt')as f:ledger={z['KIC']:z for z in map(json.loads,f)}
 assert len(ledger)==34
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
 assert len(keys)==len(train)==413 and n==1395735 and nbytes==177220800
 assert sum(t['science']=='1'for t in rv.values())==29
 assert sum(t['variability']=='1'for t in rv.values())==1
 return latest,rv,keys
def selected(root):
 files=set(SEAL)|set("""allocation.json allocation.sha256 release.json recovery.jsonl.gz PROTOCOL.md
 acquisition.log adaptive.json adaptive.log adaptive.py adaptive_draws.f64 anchors.json control_scope.py controls_search.log
 diagnostic.json.gz evidence.csv.gz evidence_controls.json evidence_detail.json.gz evidence_reasons.csv.gz evidence_stress.csv
 frequency_audit.json.gz frequency_audit.py local_clocks.json nulls.csv numerical.log phase_uncertainty.py
 projections.log failed_initial_seed.log recovery.csv registration.py rehearsal.log rehearsal.py replication.py reserve.py
 scenario.json scenario.py shift_forecasts.npz snapshot.py spent.json split_rehearsal.log split_rehearsal.py verify_inputs.py
 forecast/draws.f64 forecast/predictions.json forecast/rehearsal.json.gz forecast/rehearsal_summary.json forecast/separated.json.gz
 forecast/separated_summary.json test_lock.py forecast_seal.py""".split())
 for row in read(root/'roster.csv'):
  for stem in ('derived','scan'):files.add(stem+'/'+row['KIC']+'.json')
 for t in load(root/'injection_plan.json')['plans']:
  for stem in ('negative','positive'):files.add(stem+'/'+str(t['KIC'])+'.json')
 for k in (11013072,4731525,5340107,5603484,7298281,7773724):files.add(f'swap/{k}.json')
 return sorted(files)
def audit(root):
 last,rv,keys=history(root);ctrl=prior_controls(root)
 assert set(WHITELIST).isdisjoint(KNOWN)and len(WHITELIST)==11 and len(KNOWN)==4
 for k,v in KNOWN.items():
  expected=ctrl['control'][str(k)];assert expected['H']==v
  assert all(r['sha256']not in keys and r['utc']<load(root/'allocation.json')['utc']for r in expected['receipt'])
 for k,v in WHITELIST.items():
  assert rv[k]['science']=='1'and sorted(map(int,rv[k]['test'].split()))==v
  assert not(set(v)&set(map(int,rv[k]['train'].split())))
 obs=read(root/'roles.csv.gz');files=[v for v in obs if v['role']=='test'and int(v['KIC'])in WHITELIST]
 assert len([v for v in obs if v['role']=='test'])==111 and len(files)==len({v['key']for v in files})==42
 assert {(int(v['KIC']),int(v['quarter']))for v in files}=={(k,j)for k,w in WHITELIST.items()for j in w}
 assert all(not v['seen_sha']and re.fullmatch('[a-f0-9]{32}',v['etag'])for v in files)
 assert sum(int(v['expected'])for v in files)==19788480
 a=load(root/'forecast/predictions.json');clocks=a['clocks']
 assert a['allocation']==LOCK and a['science_files']==files and len(clocks)==18
 assert a['shape']==[18,2,2048,6]
 b=(root/'forecast/draws.f64').read_bytes();assert len(b)==18*2*2048*6*8 and sha(b)==a['sha256']
 original=(root/'adaptive_draws.f64').read_bytes();assert len(original)==14*2048*6*8
 assert b''.join(b[i*196608:i*196608+98304]for i in range(14))==original
 ev=read(root/'evidence.csv.gz');assert len(ev)==1920 and sum(v['KIC']!=ACTIVE for v in ev)==1856
 stress=read(root/'evidence_stress.csv');assert len(stress)==160
 winners={t['key']:t for t in stress if t['gate']=='True'}
 diag=json.loads(gzip.decompress((root/'diagnostic.json.gz').read_bytes()))
 assert len(diag['results'])==160 and set(winners)=={v['key']for v in diag['results']if v['review']}
 assert len(winners)==14 and sum(int(v['sign'])for v in winners.values())==0
 assert [x['key']for x in clocks[:14]]==sorted(winners)and {v['KIC']for v in clocks[:14]}==set(WHITELIST)
 assert [x['KIC']for x in clocks[14:]]==sorted(KNOWN)
 cal={int(r['q']):(float(r['start']),float(r['end']))for r in read(root/'calendar.csv')}
 for i,v in enumerate(clocks):
  k=v['KIC'];u=v['clock'];r=load(root/f'scan/{k}.json');assert v['id']==i
  if i<14:
   y=winners[v['key']];assert v['kind']=='science'and not v['known'] and k==int(y['KIC'])
   z=r[y['group']][int(y['idx'])];scope=WHITELIST[k]
  else:
   assert v['kind']=='retrospective' and v['known']['kepler_name']==CTRL[str(k)]and v['key']==f'{k}_linear_dip_control'
   z=r['linear_dip'][0];scope=KNOWN[k]
  assert u==dict(z,span=r['span'])and u['sign']in (1,-1)
  assert list(map(int,v['prior'].split()))==scope and u['j']==0 and u['k']in (0,1)
  assert v['local']['history'][-1]['ess']>5000 and len(v['local']['history'])==3
  p,e,d=(u[n]for n in ('P','E','d'))
  f=(1./u['inner'])if u['k']else 0.
  for j,row in enumerate(struct.iter_unpack('<6d',b[i*196608:(i+1)*196608])):
   assert all(map(math.isfinite,row)) and row[-1]>0
   assert abs(row[0]-p)<=1.201*d*p/u['span'] and abs(row[1]-e)<=.551*d
   assert abs(row[2]-u['A'])<=.451*d and abs(row[3]-u['B'])<=.451*d
   assert abs(row[4]-f)*u['span']<.451
  nslot=0
  for q in scope:
   left,right=cal[q]
   for n in range(math.floor((left-e)/p)-2,math.ceil((right-e)/p)+3):
    t=e+n*p+u['A']*math.sin(2.*math.pi*n*p*f)+u['B']*math.cos(2.*math.pi*n*p*f)
    if not left<=t<=right:continue
    w=v['estimate']['slots'][nslot];nslot+=1
    assert n==w['n']and w['q']==q and abs(t-w['center'])<1.e-8
    assert w['eligible']==(min(t-left,right-t)>1.2*d)
    assert len(w['delta_h'])==5 and w['delta_h']==sorted(w['delta_h'])
  assert len(v['estimate']['slots'])==nslot
 return last,a,ctrl
def verify_test(root=D):
 assert __debug__
 p=root/'forecast';o=load(p/'lock.json');h=digest(p/'lock.json')
 assert (p/'lock.sha256').read_text()==h+'  lock.json\n'
 assert o['allocation']==LOCK and o['remote_discovery']==REMOTE and o['bytes']==19788480
 assert sorted(o['inputs'])==selected(root)
 for n,x in o['inputs'].items():
  assert not n.startswith(('/','tests/','../'))and '..'not in Path(n).parts and(root/n).resolve().is_relative_to(root.resolve())
  assert digest(root/n)==x,n
 last,a,b=audit(root)
 assert last<o['utc']and o['files']==[v['key']for v in a['science_files']]
 assert o['control']=={k:t['H']for k,t in b['control'].items()}
 return h,a,b
if __name__=='__main__':
 h,a,b=verify_test();print('Verified',h,'inputs',len(selected(D)),'new',len(a['science_files']),'clocks',len(a['clocks']),'spent controls',sum(len(v['H'])for v in b['control'].values()))
