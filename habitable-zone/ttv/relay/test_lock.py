"""Independent, offline verification of whole-quarter discovery and the registered replication audit."""
from freeze import *
import math,struct
LOCK='bb399e8305b0f2be97e9e94c4175da53ec307d15f88fdbb631fab977bbf4b49d'
REMOTE='42cdc8cb2f25c9346594c107a6becaa888ac5583'
WHITELIST={5080636:[6,12,15],10454632:[3,9,12,14],5780930:[2,9,11,16],7778621:[6,8,13,15],9872283:[3,5,10,12],10676014:[3,5,12,14]}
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
 assert len(keys)==len(train)==120 and n==399003 and nbytes==51431040
 assert sum(t['science']=='1'for t in rv.values())==6
 for z in load(root/'injection_plan.json')['plans']:
  k=z['KIC']
  for sign,pref in [(1,'positive'),(-1,'negative')]:
   name=pref+str(round(z['Rp']*10));s=load(root/f'{name}/{k}.json')
   assert s['truth']==z and s['injection_sign']==sign and s['arrays']==ledger[int(k)]['array_sha256']
 assert len(read(root/'control_rows.csv'))==4 and len(read(root/'injection_rows.csv'))==36
 assert all(int(r['KIC'])in rv and int(rv[int(r['KIC'])]['science'])for r in read(root/'evidence.csv.gz'))
 return latest
def access(root):
 f=read(root/'roles.csv.gz');a={k:[v for v in f if int(v['KIC'])==k and v['role']=='test']for k in WHITELIST}
 assert {k:[int(v['quarter'])for v in t]for k,t in a.items()}==WHITELIST
 assert sum(map(len,a.values()))==sum(v['role']=='test'for v in f)==23
 assert sum(int(v['expected'])for s in a.values()for v in s)==10843200
 assert all(not v['seen_sha']and len(v['etag'])==32 and re.fullmatch(r'kepler/public/lightcurves/\d{4}/\d{9}/kplr\d{9}-\d{13}_llc.fits',v['key'])for s in a.values()for v in s)
 return a
def forecast_audit(root):
 latest=history(root)
 a=access(root)
 index=load(root/'trial_index.json')
 assert len(index)==192
 assert sum(d['discovery_pass']for d in index)==1 and next(d['key']for d in index if d['discovery_pass'])=='9872283_linear_bright_1'
 assert len(read(root/'evidence_stress.csv'))==6 and len(read(root/'evidence.csv.gz'))==192
 r=next(t for t in read(root/'evidence_stress.csv')if t['key']=='10454632_linear_dip_2')
 assert r['gate']=='False'and 5.86<float(r['z'])<5.87 and 6.72<float(r['nominal'])<6.73
 stats=load(root/'prior_review.json');assert len(stats)==6 and sum(v['files']for v in stats.values())==94
 assert all(sum(len(v[j])for v in stats.values())==153 for j in ['tags','grid_tags'])
 anchors={int(v['KIC']):v for v in read(root/'reference.csv')if v['status']=='CONFIRMED'}
 assert set(anchors)==set(WHITELIST)and all(float(x['z'])>5 for x in anchors.values())
 masks=read(root/'masks.csv');checks={k:load(root/f'scan/{k}.json')for k in WHITELIST}
 cal={int(v['q']):(float(v['start']),float(v['end']))for v in read(root/'calendar.csv')}
 seq=[];expected=read(root/'trial_epochs.csv')
 for m,(k,g,j)in enumerate((k,g,i)for k in WHITELIST for g in ['linear_dip','linear_bright']for i in range(16)):
  r=index[m];u=r['clock'];assert r['key']==f'{k}_{g}_{j}'and r['KIC']==k and r['id']==m
  assert u==checks[k][g][j] and u['sign']==(1 if g=='linear_dip'else -1)and not u['k']
  known=next(t for t in masks if t['label']==anchors[k]['label']and int(t['kepid'])==k)
  assert r['known']==dict(label=known['label'],P=float(known['period']),E=float(known['epoch']),d=float(known['hours'])/24.,sign=1)
  bands=[(float(t['period']),float(t['epoch']),float(t['halfwidth_days']))for t in masks if t['mode']=='hard'and int(t['kepid'])==k]
  p,e,d=u['P'],u['E'],u['d'];count=0
  for q in WHITELIST[k]:
   left,right=cal[q]
   for n in range(math.floor((left-e)/p)-2,math.ceil((right-e)/p)+3):
    t=e+p*n
    if not left<=t<=right:continue
    h=r['slots'][count];count+=1;w=expected[len(seq)]
    dist=min(abs((t-ep+.5*pb)%pb-.5*pb)-width for pb,ep,width in bands)
    assert h['n']==n and h['q']==q and abs(h['epoch']-t)<1.e-9 and float(w['BKJD'])==h['epoch']
    assert h['eligible']==(min(t-left,right-t)>1.1*d and dist>.35*d)
    assert w['key']==r['key']and int(w['eligible'])==int(h['eligible'])and int(w['id'])==m
    assert h['spread_h']==sorted(h['spread_h'])and len(h['spread_h'])==5
    seq.append(w)
  assert count==len(r['slots'])
 assert expected==seq and len(expected)==436 and sum(int(w['eligible'])for w in expected)==373
 raw=(root/'trial_draws.f64').read_bytes();assert len(raw)==192*512*3*8
 assert all(math.isfinite(x+y+z) and z>=0. for x,y,z in struct.iter_unpack('<ddd',raw))
 for label in ('artificial','rotated'):
  items=json.loads(gzip.decompress((root/f'replica_{label}.json.gz').read_bytes()))
  assert len(items)==3 and all(len(v['result']['science'])==192 for v in items)
  for v in items:
   if label=='artificial':
    assert sum(g['pass_control']for g in v['result']['controls'].values())==6
    for t in v['result']['science']:
     if t['key']in ('10454632_linear_dip_2','9872283_linear_bright_1'):
      assert t['excess']==bool(v['intervention'])
      if t['excess']:assert t['signed_z']*v['intervention']>4.
 assert len(read(root/'replica_power.csv'))==32 and len(read(root/'planning.csv'))==192
 return latest,a
def verify_test(root=D):
 assert __debug__
 f=root/'forecast';info=load(f/'lock.json');h=digest(f/'lock.json')
 assert (f/'lock.sha256').read_text()==h+'  lock.json\n'
 assert info['allocation']==LOCK and info['remote_discovery']==REMOTE and info['bytes']==10843200
 assert set(SEAL)<=set(info['inputs'])
 assert set('test_lock.py reserve.py replication_design.py replication.py replica_sim.py replica_power.py trial_index.json trial_draws.f64 trial_epochs.csv replica_power.csv replica_artificial.json.gz replica_rotated.json.gz family_power.py planning.csv diagnostic.json sparse.json PROTOCOL.md forecast_seal.py'.split())<=set(info['inputs'])
 for n,x in info['inputs'].items():
  assert not n.startswith(('/','tests/','../'))and '..'not in Path(n).parts and (root/n).resolve().is_relative_to(root.resolve())
  assert digest(root/n)==x,n
 latest,a=forecast_audit(root)
 assert latest<info['utc'] and info['files']==[v['key']for items in a.values()for v in items]
 return h,a
if __name__=='__main__':
 h,a=verify_test();print('Verified',h,'inputs',len(load(D/'forecast/lock.json')['inputs']),'stars',len(a),'clocks',len(load(D/'trial_index.json')),'files',sum(map(len,a.values())))
