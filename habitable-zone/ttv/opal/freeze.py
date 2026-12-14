"""Offline checks of detector disjointness, calendar exclusion, assignment and controls."""
from freeze_headers import *
import detector,design,sampling
import freeze_headers as h
EXTRA="""mask_lock.json mask_lock.sha256 mask_release.json ranges.zip detector.py detector.json geometry.csv
seasons.py seasons.csv bright.csv tess_geometry.json control_clocks.csv controls.csv masks.csv calendar.csv tce.csv
design.py roster.csv roles.csv.gz discovery.py filtering.py scan.py detect.py pairs.c injections.py sampling.py
injection_plan.json evidence.py calibration.py requirements.txt PLAN.md freeze.py""".split()
SEAL=h.SEAL+EXTRA+[f'cal_data/{k}.{ext}'for k in design.REUSE for ext in ['json','npz']]
def read(p):
 with (gzip.open(p,'rt')if p.suffix=='.gz'else p.open())as f:return list(csv.DictReader(f))
def validate(root):
 assert h.verify(root)=='3af130fc6b7b7de310e72a64ad3a5b78ee5826a656b24e9f0aa63c7fa6060f60'
 assert load(root/'mask_release.json')['commit']=='15652ec9fbac3b21061f09c330d7d59023d1227b'
 z=detector.check(root)['summary'];assert z['objects']==29 and z['blocks']==261 and z['payload_read']==0
 assert z['excluded_data_bytes']==12274560 and z['cross']==4 and z['minimum']>10.
 for k,v in load(root/'prior_calendar.json')['known'].items():assert not v
 roll={(r['KIC'],r['q']):r for r in rows(root/'seasons.csv')};assert len(roll)==21
 b=rows(root/'bright.csv')
 assert len(b)==24 and min(abs(float(z['col_offset']))for z in b)>12. and not any(int(z['aligned'])for z in b)
 for v in rows(root/'geometry.csv'):
  k,q=v['KIC'],v['q'];r=roll[k,q]
  assert r['season']==v['season']and int(r['choice'])==(int(v['season'])+1)%4
  assert max(abs(float(r['deltaX'])),abs(float(r['deltaY'])))<4.
  if k=='9581740':assert r['reject']=='crosstalk'and int(v['cross'])
  elif k=='5615394':
   assert v['peer']=='5529047'and int(v['same'])and not int(v['cross'])
   assert float(v['edge'])>=8. and float(r['peer_error'])<2.5 and abs(float(r['peer_dx']))>10.
   assert (r['reject']=='column')==(float(v['col_gap'])<=10.)==(q in ('6','8'))
  else:assert not r['reject']and not v['peer']
 out=design.develop(root)
 for n,w in zip(('roster.csv','roles.csv.gz'),out):assert read(root/n)==[{k:str(x)for k,x in z.items()}for z in w]
 a,v=out;assert len(a)==5 and Counter(r['role']for r in v)=={'train':11,'test':4}
 assert len(set(r['key']for r in v))==15 and sum(r['expected']for r in v if r['role']=='train')==4867200
 assert [(r['KIC'],r['quarter'])for r in v if r['role']=='test']==[('12784248','9'),('10273058','3'),('5855479','8'),('8611599','9')]
 assert not set(r['key']for r in v)&set(r['key']for r in rows(root/'headers.csv')if r['role']=='prior_geometry')
 assert {x['KIC']for x in a}.isdisjoint(x['KIC']for x in rows(root/'controls.csv'))
 controls=keyed(root/'controls.csv');assert list(controls)==design.REUSE
 for k,w in controls.items():
  src=root/f'cal_data/{k}.json';record=load(src)
  assert digest(src)==w['record'] and digest(src.with_suffix('.npz'))==w['raw']==record['product']
  assert record['allocation']==w['retro']=='5c378040db6611126d4d86060bb1621a9d7cdc1093aea2d12aeb7d50f412a899'
  assert record['release']=='previously opened calibration '+w['allocation']
  assert w['first']+' '+w['last']==w['quarter_subset']==' '.join(str(z['q'])for z in record['sources'])
  assert set(w['quarter_subset'].split())<set(w['full_train'].split())
  assert len(w['first'].split())==3 and w['last']not in w['first'].split()
 assert {q['kepid']for q in rows(root/'masks.csv')}==set(controls)
 assert not rows(root/'tce.csv')
 x=load(root/'tess_geometry.json');assert not x['approved_observations']
 assert [int(z['sec'])for z in x['projection']]==[14,40,41,54,55,74,75,80,82]
 assert load(root/'injection_plan.json')==sampling.manifest(root)
def verify(root=D):
 assert __debug__
 q=load(root/'allocation.json');assert set(q['sealed'])==set(SEAL)
 for n,v in q['sealed'].items():assert digest(root/n)==v,n
 v=digest(root/'allocation.json');assert (root/'allocation.sha256').read_text()==v+'  allocation.json\n'
 validate(root);return v
def seal():
 assert __debug__ and not any((D/n).exists()for n in ['release.json','allocation.json','allocation.sha256','derived','test','tests','scan'])
 validate(D)
 for n in SEAL:assert (b'/'+b'Users/')not in (D/n).read_bytes(),n
 save(D/'allocation.json',dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),scope='Only 11 assigned Kepler primary plus light curve HDU prefixes on five new directions once verified remotely. No other bodies, APERTURE arrays, pixels, four verification files or TESS.',sealed={n:digest(D/n)for n in SEAL}))
 with (D/'allocation.sha256').open('x')as f:print(digest(D/'allocation.json')+'  allocation.json',file=f)
if __name__=='__main__':
 if sys.argv[1:]==['seal']:seal()
 print('Verified',verify(),len(SEAL),load(D/'allocation.json')['utc'])
