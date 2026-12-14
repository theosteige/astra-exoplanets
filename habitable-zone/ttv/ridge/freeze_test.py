"""Verify one 69-visit prospective batch using the Python standard library."""
from freeze import *
T=D/'trial';SPLIT='892276aa79c8c0aebcf0418153789a8cf316862b630877993f3c146e3c0d47a9'
PARENT='e34eae535720efb00f794d37eabb585165846d4a'
CASES={2:('150188071',[0],21,17),75:('310000288',[0],25,6),127:('229674997',[8],26,18),143:('236772408',[2],28,16),195:('272704061',[5,4],22,12)}
def decoded(p):return json.loads(gzip.decompress(p.read_bytes()))
def compact(path,obj):
 b=gzip.compress(json.dumps(obj,allow_nan=False,separators=(',',':')).encode(),mtime=0)
 if path.exists():assert path.read_bytes()==b
 else:path.write_bytes(b)
def check_ledger():
 stars=table(D/'roster.csv');ledger=[]
 for u in stars:
  g=u['source_id'];p=D/'discovery'/(g+'.json');q=p.with_suffix('.npz')
  d=read(p);assert d['star']==u and digest(q)==d['npz']
  f=D/'searches'/(g+'.json.gz');y=decoded(f)
  assert y['receipt']==digest(p)and y['measurement']==digest(q)
  ledger.append(dict(rank=u['rank'],key=g,receipt=digest(p),npz=d['npz'],search=digest(f),camera=digest(D/'local'/(g+'.json.gz')),received=len(d['accepted']),attempted=len(d['attempts'])))
 compact(T/'ledger.json.gz',ledger)
def files():
 base=set(entries())|set('allocation.json allocation.sha256 release.json additional.json build.sh matched.cpp profile_kernel.cpp dense.cpp phase_grid.cpp normalize.py search.py calibrate.py run.py inspect_ranks.py samecadence.py robust.py conditional.py joint_clock.py injections.py cal.py control_dense.json observed.csv ranking.csv.gz robust.json.gz posterior.json.gz conditional.json.gz climates.py climates.json blends.py blends.json static_aliases.py public.py priormeta.py additional_refs.py metadata/TESS_calendar.html metadata/TESS_calendar.html.meta.json literature/alias_hits.json literature/toi_batch.csv literature/toi_batch.csv.meta.json trial/filter.c trial/RULE.md trial/retrospective.json trial/ledger.json.gz prospective.py retrospective.py freeze_test.py take_test.py'.split())
 for i in [*CASES,26]:
  st=table(D/'roster.csv')[i-1];g=st['source_id'];tid=st['tic']
  base.update(['discovery/'+g+'.json','discovery/'+g+'.npz','searches/'+g+'.json.gz','local/'+g+'.json.gz'])
  for f in (D/'literature'/tid).iterdir():
   if f.is_file() and f.name!='errors.log':base.add(str(f.relative_to(D)))
 return sorted(base)
def scope():
 assert __debug__ and verify()==SPLIT and read(D/'release.json')['remote']==PARENT
 ledger=decoded(T/'ledger.json.gz')
 assert len(ledger)==200 and sum(u['attempted']for u in ledger)==1891 and sum(u['received']for u in ledger)==1887
 controls=read(T/'retrospective.json')
 assert len(controls)==4 and sum(a['known']['pass_gate']for a in controls)==3 and all(v['exact_inverse']and not v['bright']['pass_gate']for v in controls)
 assert not table(D/'literature/toi_batch.csv')and (D/'literature/toi_batch.csv').read_text().startswith('tid,toi,')
 assert not any(read(D/'literature/alias_hits.json')['hits'].values())
 stars=table(D/'roster.csv');records=table(D/'roles.csv.gz')
 post=decoded(D/'posterior.json.gz');sites=[]
 for rank,(tid,indexes,reverse,num)in CASES.items():
  st=stars[rank-1];g=st['source_id'];target=D/'literature'/tid
  assert st['tic']==tid and st['source_id']==ledger[rank-1]['key']
  assert digest(D/'discovery'/(g+'.npz'))==ledger[rank-1]['npz']and digest(D/'discovery'/(g+'.json'))==ledger[rank-1]['receipt']
  lookup=read(target/'screen.json');source=read(target/'supplement.json')
  assert lookup['tic']==tid and lookup['ten_grids'] and not lookup['local']and not lookup['confirmed'] and not lookup['files'] and not lookup['raw_tags']and not lookup['html_tags']and lookup['nasa']['confirmed']==[]
  assert all(v==0 for v in lookup['fields'].values()) and source['datacite']['n']==source['zenodo']['n']==0
  assert all(source[k]==[]for k in ('vari_eclipsing_binary','vari_planetary_transit','gaia_exoplanet_candidates'))
  identity=read(target/'target.json');assert str(identity['basic_info']['tic_id'])==tid
  for meta in target.glob('*.meta.json'):assert digest(meta.with_name(meta.name[:-10]))==read(meta)['sha256']
  lines=[];results=decoded(D/'searches'/(g+'.json.gz'))
  for k in indexes+[reverse]:
   modes=[x for x in post if x['rank']==rank and x['index']==k];assert len(modes)==1
   z=modes[0];fit=next(x for x in results['fits']if x['index']==k)
   assert z['source_id']==g and z['sign']==(1 if k in indexes else -1)and z['tic']==tid
   center=[z[key]for key in ('period','epoch','dur','ing')]
   assert [fit[key]for key in ('period','epoch','dur','ing')]==center
   draws=z['draws'];assert len(draws)==1024
   clocks=[center]+[draws[int((j+.5)*1024/63)][:4]for j in range(63)]
   assert len(clocks)==64
   lines.append(dict(index=k,sign=z['sign'],models=clocks,nominal_events=z['events']))
  visits=[]
  for u in records:
   if u['rank']!=str(rank)or u['role']!='reserve':continue
   assert u['source_id']==g and u['tic']==tid and u['archive']=='sealed'and u['listed2']=='False'
   u=dict(u);u['url']=f"https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={float(st['ra']):.8f}&dec={float(st['dec']):.8f}&x=9&y=9&units=px&sector={int(u['sec'])}"
   visits.append(u)
  assert len(visits)==num and len({u['sec']for u in visits})==num
  sites.append(dict(rank=rank,star=st,families=lines,visits=visits))
 assert sum(len(v['visits'])for v in sites)==69
 return sites
def seal_test():
 assert not any(p.exists() for p in (T/'lock.json',T/'lock.sha256',T/'release.json',D/'reserve'))
 check_ledger();stars=scope();h={p:digest(D/p)for p in files()}
 q=dict(utc=stamp(),allocation=SPLIT,remote_discovery_split=PARENT,roles='Only listed TESSCut visits after receipt and remote verification',rules='trial/RULE.md',signed=h,stars=stars)
 p=T/'lock.json';write(p,q);(T/'lock.sha256').write_text(digest(p)+'  lock.json\n')
def verify_test():
 p=T/'lock.json';q=read(p);h=digest(p)
 assert __debug__ and (T/'lock.sha256').read_text()==h+'  lock.json\n'and q['allocation']==SPLIT and q['remote_discovery_split']==PARENT
 assert q['stars']==scope()and set(q['signed'])==set(files())
 for k,v in q['signed'].items():assert digest(D/k)==v,k
 return h
if __name__=='__main__':
 if sys.argv[1:]==['--create']:seal_test()
 print('verified',verify_test(),len(files()),'files, 69 visits, 6 periods')
