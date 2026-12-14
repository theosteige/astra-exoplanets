"""Standalone whole-quarter role, D audit and signed forecast verifier. Standard library only."""
from freeze import *
from control_scope import validate as prior_controls
import math,struct
import family
def locks(root):
 h=verify(root)
 u=load(root/'release.json');assert re.fullmatch(r'[0-9a-f]{40}',u['remote']) and h==u['sha256']and u['role']=='train'
 return h,u['remote']
def confirmed(root):
 known={int(k):v['H']for k,v in prior_controls(root)['control'].items()}
 diag=json.loads(gzip.decompress((root/'diagnostic.json.gz').read_bytes()))
 eligible={v['key']for v in diag['results']if v['review']}
 fields={int(v.split('_')[0])for v in eligible}
 masks={int(v['KIC']):sorted(ids(v['test']))for v in read(root/'roster.csv')if int(v['KIC'])in fields and v['science']=='1'}
 assert set(masks)==fields and fields.isdisjoint(known)
 return masks,known
def history(root):
 LOCK,REMOTE=locks(root)
 u=load(root/'release.json');assert u['remote']==REMOTE and u['sha256']==LOCK
 assert u['confirmed_utc']>load(root/'allocation.json')['utc']and u['role']=='train'
 with gzip.open(root/'recovery.jsonl.gz','rt')as f:ledger={z['KIC']:z for z in map(json.loads,f)}
 assert len(ledger)==len(read(root/'roster.csv'))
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
  if old[str(k)]['partial']:
   assert m['mode']=='public'and not set(old[str(k)]['prohibited_D'])&{z['q']for z in m['sources']}
 total=load(root/'summary.json')
 assert len(keys)==len(train)==total['train']['count']and nbytes==total['train']['bytes']
 assert sum(t['science']=='1'for t in rv.values())==total['science']==len(rv)-3
 assert n==sum(z['valid']for u in old.values()for z in u['records'])
 for t in read(root/'roles.csv.gz'):
  if t['role']=='test':assert not t['seen_sha']and (int(t['KIC']),int(t['quarter']))not in train
 return latest,rv,keys
def selected(root):
 files=set(members(root))|set("""allocation.json allocation.sha256 release.json recovery.jsonl.gz
 adaptive.json adaptive_draws.f64 anchors.json diagnostic.json.gz evidence.csv.gz evidence_controls.json
 evidence_detail.json.gz evidence_reasons.csv.gz evidence_stress.csv frequency_audit.json.gz
 local_clocks.json nulls.csv recovery.csv shift_forecasts.npz
 forecast/draws.f64 forecast/predictions.json forecast/rehearsal.json.gz forecast/rehearsal_summary.json
 forecast/separated.json.gz forecast/separated_summary.json forecast/register.md""".split())
 for row in read(root/'roster.csv'):
  for stem in ('derived','scan'):files.add(stem+'/'+row['KIC']+'.json')
 plan=load(root/'injection_plan.json')
 for t in plan['plans']:
  for stem in ('negative','positive'):files.add(stem+'/'+str(t['KIC'])+'.json')
 for k in plan['swaps']:files.add(f'swap/{k}.json')
 for x in root.glob('run_*.log'):files.add(x.name)
 return sorted(files)
def audit(root):
 LOCK,REMOTE=locks(root)
 WHITELIST,KNOWN=confirmed(root)
 last,rv,keys=history(root);ctrl=prior_controls(root)
 assert set(WHITELIST).isdisjoint(KNOWN)and len(WHITELIST)>0 and len(KNOWN)==3
 for k,v in KNOWN.items():
  expected=ctrl['control'][str(k)];assert expected['H']==v
  assert all(r['sha256']not in keys and r['utc']<load(root/'allocation.json')['utc']for r in expected['receipt'])
 for k,v in WHITELIST.items():
  assert rv[k]['science']=='1'and sorted(map(int,rv[k]['test'].split()))==v
  assert not(set(v)&set(map(int,rv[k]['train'].split())))
 obs=read(root/'roles.csv.gz');files=[v for v in obs if v['role']=='test'and int(v['KIC'])in WHITELIST]
 assert len([v for v in obs if v['role']=='test'])==load(root/'summary.json')['test']['count'] and len(files)==len({v['key']for v in files})==sum(len(q) for q in WHITELIST.values())
 assert {(int(v['KIC']),int(v['quarter']))for v in files}=={(k,j)for k,w in WHITELIST.items()for j in w}
 assert all(not v['seen_sha']and re.fullmatch('[a-f0-9]{32}',v['etag'])for v in files)
 a=load(root/'forecast/predictions.json');clocks=a['clocks'];count=len(clocks);forecast=count-len(KNOWN)
 assert a['allocation']==LOCK and a['science_files']==files and a['family']==family.spec(root,count)
 assert a['shape']==[count,2,2048,6]
 b=(root/'forecast/draws.f64').read_bytes();assert len(b)==count*2*2048*6*8 and sha(b)==a['sha256']
 original=(root/'adaptive_draws.f64').read_bytes();assert len(original)==forecast*2048*6*8
 assert b''.join(b[i*196608:i*196608+98304]for i in range(forecast))==original
 ev=read(root/'evidence.csv.gz')
 slots={(int(v['KIC']),v['group'],int(v['idx']))for v in ev}
 want=set()
 for k,r in rv.items():
  if r['control']:continue
  s=load(root/f'scan/{k}.json')
  for group in ['linear_dip','linear_bright','smooth_dip','smooth_bright']:
   assert len(s[group])<=16 and all(v['sign']==(1 if group.endswith('dip')else -1)for v in s[group])
   want.update((k,group,i)for i in range(len(s[group])))
 assert slots==want and len(ev)==len(slots)
 reasons=read(root/'evidence_reasons.csv.gz');assert len(reasons)==len(slots)
 accepted={f"{v['KIC']}_{v['group']}_{v['idx']}"for v in reasons if not v['reasons']}
 stress=read(root/'evidence_stress.csv');assert {v['key']for v in stress}==accepted and len(stress)==len(accepted)
 eligible={t['key']:t for t in stress if t['gate']=='True'}
 diag=json.loads(gzip.decompress((root/'diagnostic.json.gz').read_bytes()))
 assert len(diag['results'])==len(stress) and {v['key']for v in diag['results']}==accepted
 main={v['key']for v in diag['results']if v['review']};assert main<=set(eligible)
 winners={i:eligible[i]for i in main}
 assert len(winners)==forecast
 assert [x['key']for x in clocks[:forecast]]==sorted(winners)and {v['KIC']for v in clocks[:forecast]}==set(WHITELIST)
 assert [x['KIC']for x in clocks[forecast:]]==sorted(KNOWN)
 cal={int(r['q']):(float(r['start']),float(r['end']))for r in read(root/'calendar.csv')}
 for i,v in enumerate(clocks):
  k=v['KIC'];u=v['clock'];r=load(root/f'scan/{k}.json');assert v['id']==i
  if i<forecast:
   y=winners[v['key']];assert v['kind']=='science'and not v['known'] and k==int(y['KIC'])
   z=r[y['group']][int(y['idx'])];scope=WHITELIST[k]
  else:
   assert v['kind']=='retrospective' and v['known']['kepler_name']==CTRL[str(k)]and v['key']==f'{k}_linear_dip_control'
   z=r['linear_dip'][0];scope=KNOWN[k]
   assert v['identified']==(r.get('rank_linear_dip')==1 and abs(z['P']/float(v['known']['koi_period'])-1)<.001)
   assert v['known']in read(root/'control_planets.csv')
  assert u==dict(z,span=r['span'])and u['sign']in (1,-1)
  assert list(map(int,v['prior'].split()))==scope and u['j']==0 and u['k']in (0,1)
  assert v['local']['history'][-1]['ess']>0 and len(v['local']['history'])==3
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
 assert (o['allocation'],o['remote_discovery'])==locks(root)
 assert sorted(o['inputs'])==selected(root)
 for n,x in o['inputs'].items():
  assert not n.startswith(('/','tests/','../'))and '..'not in Path(n).parts and(root/n).resolve().is_relative_to(root.resolve())
  assert digest(root/n)==x,n
 last,a,b=audit(root)
 assert o['bytes']==sum(int(v['expected'])for v in a['science_files'])
 assert last<o['utc']and o['files']==[v['key']for v in a['science_files']]
 assert o['control']=={k:t['H']for k,t in b['control'].items()}
 return h,a,b
if __name__=='__main__':
 h,a,b=verify_test();print('Verified',h,'inputs',len(selected(D)),'new',len(a['science_files']),'clocks',len(a['clocks']),'spent controls',sum(len(v['H'])for v in b['control'].values()))
