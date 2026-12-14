"""Offline verification of all signed header walks, decisions and discovery/test roles."""
from pathlib import Path
import datetime,json,gzip,csv,zipfile,sys
from collections import Counter
import detector
import freeze_headers as h
from freeze_headers import D,load,save,digest,sha
from sampling import plans
def read(p):
 with (gzip.open(p,'rt')if p.suffix=='.gz'else p.open())as f:return list(csv.DictReader(f))
EXTRA="""mask_lock.json mask_lock.sha256 mask_release.json ranges.zip detector.py detector.json orientations.csv detector.csv
context.py addenda.py provenance.py latest.json trappist.json seasons.py projected.csv bright.csv peer_roles.py earlier.json
peer_roles.csv metadata_extra.zip extra_sources.json gaia_lookup.json model.json screen.csv near.json kois.csv tce.csv ps.csv
select_visits.py risk.csv dates.csv calendar.csv design.py masks.csv roster.csv controls.csv roles.csv.gz discovery.py
filtering.py scan.py detect.py pairs.c injections.py sampling.py injection_plan.json requirements.txt PLAN.md freeze.py""".split()
SEAL=h.SEAL+EXTRA
def collect():
 original=load(D/'sources.json')
 extra={}
 with zipfile.ZipFile(D/'metadata_extra.zip','x',compression=zipfile.ZIP_DEFLATED,compresslevel=7)as z:
  for p in sorted((D/'static').glob('*.meta.json')):
   k='static/'+p.name.removesuffix('.meta.json')
   if k in original:continue
   m=load(p);b=(D/k).read_bytes()
   assert sha(b)==m['sha256']and len(b)==m['bytes']
   z.writestr(k,b);extra[k]=m
 save(D/'extra_sources.json',extra)
def validate(root):
 assert h.verify(root)=='ddaf96e762018bfb4e7a7e12ed82ee551e152c7d86599b620652bf8ec2d3fe19'
 z,stars,m,files=detector.validate(root)
 assert m['pairs']==28 and m['header_blocks']==5526 and m['objects']==614 and not m['fails']
 assert load(root/'detector.json')==dict(summary=m,receipts=files)
 for name,items in [('orientations.csv',z),('detector.csv',stars)]:
  assert read(root/name)==[{k:str(v)for k,v in r.items()}for r in items]
 meta=load(root/'extra_sources.json')
 with zipfile.ZipFile(root/'metadata_extra.zip')as arc:
  assert set(arc.namelist())==set(meta)
  for k,v in meta.items():assert sha(arc.read(k))==v['sha256']
 assert load(root/'latest.json')['guarded']==14718 and load(root/'latest.json')['minimum']>400.
 assert len(load(root/'earlier.json'))==28
 ga=load(root/'gaia_lookup.json')
 assert all(v['requested']==v['success']for v in ga.values())
 assert [x['KIC']for x in ga['gaia_exoplanet_candidates']['rows']]==['10583761']
 assert not ga['vari_planetary_transit']['rows']
 assert all(not x['primary']for x in ga['vari_eclipsing_binary']['rows'])
 role=read(root/'roles.csv.gz');roster=h.keyed(root/'roster.csv')
 assert len(roster)==10 and len(role)==149 and Counter(v['role']for v in role)=={'train':113,'test':36}
 assert sum(int(r['tess_flag'])for r in roster.values())==7
 assert all(s['KIC']not in roster for s in ga['vari_eclipsing_binary']['rows'])
 keys=lambda name,col:{(r['KIC'],r[col]):r for r in read(root/name)}
 peer=keys('peer_roles.csv','quarter');geom=keys('orientations.csv','q');project=keys('projected.csv','q');risk=keys('risk.csv','q')
 assert set(peer)==set(geom)==set(project)==set(risk) and len(geom)==307
 headers={(r['KIC'],r['q']):r for r in read(root/'headers.csv')if r['role']=='new_geometry'}
 assert set(geom)==set(headers)
 assert {r['peer']for r in peer.values()}.isdisjoint(roster)
 assert {r['KIC']for r in role}==set(roster) and len({r['key']for r in role})==len(role)
 all_allowed={(k,q)for k,q in geom if k in roster and not risk[k,q]['issue']}
 assert all_allowed=={(r['KIC'],r['quarter'])for r in role}
 screen=h.keyed(root/'screen.csv')
 for k,t in roster.items():
  assert float(t['pmin'])<float(t['pmax'])and t['grade']=='A'
  assert float(screen[k]['crowd6'])<=.1 and float(screen[k]['dG6'])>5.
  for mode in ['train','test']:
   qs=[r['quarter']for r in role if r['KIC']==k and r['role']==mode]
   assert qs==t[mode].split()and len(qs)>=(2 if mode=='train'else 1)
 with zipfile.ZipFile(root/'ranges.zip')as arc:
  for r in role:
   k=r['KIC'];q=r['quarter'];key=k,q;v=headers[key];x=geom[key];s=project[key];p=peer[key]
   assert p['assignment']==r['role']==risk[key]['earlier']and not int(p['promoted'])
   assert not risk[key]['issue']and x['peer']==p['peer']
   assert x['geometry_ok']==x['same_channel']=='1'and float(x['dx_gap'])>10 and float(x['d_edge'])>=8.
   assert x['cross_padded']==x['col_padded']==x['col']=='0'
   assert s['peer_col']==s['bright_aligned']==s['bright_core']=='0'
   assert abs(float(s['center_dx']))<.86 and abs(float(s['center_dy']))<.86 and int(s['corner_index'])==(int(s['season'])+1)%4
   assert r['full_bytes']==v['bytes']and r['key']==v['key']and r['etag']==v['etag']and r['inventory']==v['source']
   b=json.loads(arc.read(f'{k}_{int(q):02d}.json'))
   assert b['row']==v and int(r['expected'])==b['headers'][2]['start']==b['headers'][1]['padded_data_stop']
 assert not set(r['key']for r in role)&set(v['key']for v in read(root/'headers.csv')if v['role']=='prior_geometry')
 assert len(read(root/'controls.csv'))==6 and len(read(root/'masks.csv'))==11
 assert {r['kepid']for r in read(root/'masks.csv')}<set(roster)
 p=load(root/'injection_plan.json');assert p['signs']==[1,-1]and p['sampling']==digest(root/'sampling.py')
 for n,v in p['detector'].items():assert digest(root/n)==v
 assert set(str(v['KIC'])for v in p['plans'])==set(roster)and len(p['plans'])==10
 if root==D:assert p['plans']==plans()
def verify(root=D):
 assert __debug__
 q=load(root/'allocation.json');assert set(q['sealed'])==set(SEAL)
 for n,v in q['sealed'].items():assert digest(root/n)==v,n
 v=digest(root/'allocation.json');assert (root/'allocation.sha256').read_text()==v+'  allocation.json\n'
 validate(root);return v
def seal():
 assert __debug__ and not any((D/n).exists()for n in ['release.json','allocation.json','allocation.sha256','derived','test','tests'])
 if not (D/'metadata_extra.zip').exists():collect()
 validate(D)
 for n in SEAL:assert (b'/'+b'Users/')not in (D/n).read_bytes(),n
 save(D/'allocation.json',dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),scope='Only 113 assigned Kepler primary plus light curve HDU prefixes on the ten new directions once verified remotely. No other object bodies, APERTURE arrays, pixel data or 36 verification assignments.',sealed={n:digest(D/n)for n in SEAL}))
 with (D/'allocation.sha256').open('x')as f:print(digest(D/'allocation.json')+'  allocation.json',file=f)
if __name__=='__main__':
 if sys.argv[1:]==['seal']:seal()
 print('Verified',verify(),len(SEAL),load(D/'allocation.json')['utc'])
