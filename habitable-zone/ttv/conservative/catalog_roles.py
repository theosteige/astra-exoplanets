"""Metadata over prospective science directions and three previously tested calibration hosts.
No exposure arrays or H forecasts are consumed. The input lists are a CEILING on availability,
only the later explicit quarter role file may authorize actual acquisition.
"""
from identity import *
from pathlib import Path
import re
CTRL={'4138008':'Kepler-442 b','10604335':'Kepler-283 c','9002278':'Kepler-62 e'}
REFS={'prospective.json':'ac1a9bc738eb320f10b616c32ecf0a533596612c5409027bd0af7d924d0c311d','blind/receipts.json':'d78cc507d1ff2b5b7f01a97255941318016caf57c9079d4be2eae90521177350'}
root=D.parent.parent/'astra-exoplanets/habitable-zone/kepler'
def signatures():
 files={}
 for k,h in REFS.items():
  raw=(root/'first'/k).read_bytes();assert digest(raw)==h
  files[k]=json.loads(raw)
 groups={}
 for r in files['prospective.json']['targets']:
  k=str(r['KIC'])
  if k not in CTRL:continue
  assert k not in groups
  groups[k]=dict(name=CTRL[k],D=r['train'],H=r['test'],receipt=[])
 for q in files['blind/receipts.json']:
  k=str(q['KEPLERID'])
  if k in groups:groups[k]['receipt'].append(q)
 assert groups.keys()==CTRL.keys()
 for k,v in groups.items():
  assert len(v['D'])==13 and len(v['H'])==4 and sorted(m['QUARTER']for m in v['receipt'])==v['H']
  assert not set(v['D'])&set(v['H'])and all(m['DATA_REL']==25 and m['checksums']==3 and m['valid']>0 and re.fullmatch('[0-9a-f]{64}',m['sha256'])for m in v['receipt'])
 save(D/'spent.json',dict(sha256=REFS,scope='Publicly named positive benchmarks in earlier D/H split only. No H amplitudes, measurements or new observations.',control=groups))
 return groups
def static():
 groups=signatures()
 choices=[]
 for r in read(root/'roster.csv.gz'):
  k=r['KIC']
  if k not in CTRL:continue
  assert r['control']=='True' and list(map(int,r['train'].split()))==groups[k]['D']and list(map(int,r['test'].split()))==groups[k]['H']
  choices.append(dict(r,reference=CTRL[k]))
 assert len(choices)==3
 write(D/'control_catalog.csv',choices)
 keys='kepid kepoi_name kepler_name koi_disposition koi_period koi_time0bk koi_duration koi_depth koi_prad koi_insol koi_model_snr koi_srad'.split()
 planets=[{key:r[key]for key in keys}for r in read(K/'koi.csv.gz')if r['kepid']in CTRL]
 assert len(planets)==8 and all(r['koi_disposition']=='CONFIRMED'for r in planets)
 assert {v['kepler_name']for v in planets}>=set(CTRL.values())
 write(D/'control_planets.csv',planets)
 c=[q for q in read(D/'eligible.csv')if q['ranked']=='1']
 assert len(c)==13
 inner=D.parent/'innerguard'
 two=D.parent/'innerguard2'
 a={q['KIC']:q for q in read(inner/'pairs.csv')}
 v={q['KIC']:q for q in read(inner/'screen.csv')}
 z={q['KIC']:q for q in read(D/'pairs.csv')}
 w1=['10118339','4735754','7917325','6104110']
 w2=['8086878','7501618']
 assert not set(z)&set(a)
 ceiling=[]
 for group,t in [('isolated',[z[q['KIC']]for q in c]),('wave1',[a[k]for k in w1]),('wave2',[a[k]for k in w2]),('spent',choices)]:
  for r in t:
   k=r['KIC']
   if group.startswith('wave'):assert v[k]['ranked']=='1'and not v[k]['preflight']
   ceiling.append(dict(KIC=k,control=int(k in CTRL),survey=r.get('survey','kepler'),origin=group,st_quarters=r['st_quarters']))
 assert len(ceiling)==len(set(r['KIC']for r in ceiling))==22
 write(D/'object_scope.csv',ceiling)
 print('Object-name ceiling',Counter(q['origin']for q in ceiling),'incl',len(choices),'spent controls')
if __name__=='__main__':static()
