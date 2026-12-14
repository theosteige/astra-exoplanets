"""Freeze or verify the observational split. Standard library only, never downloads."""
from pathlib import Path
from collections import Counter
import sys,csv,json,gzip,io,itertools,hashlib,datetime,re,zipfile
import xml.etree.ElementTree as ET
D=Path(__file__).resolve().parent
sha=lambda b:hashlib.sha256(b).hexdigest()
digest=lambda p:sha(Path(p).read_bytes())
load=lambda p:json.loads(Path(p).read_text())
def save(p,v):
 with p.open('x')as f:print(json.dumps(v,indent=1,allow_nan=False),file=f)
def read(p):
 with (gzip.open(p,'rt')if p.name.endswith('.gz')else p.open())as f:return list(csv.DictReader(f))
SEAL='''PLAN.md requirements.txt census_meta.py static_proposal.csv propose.py metadata.csv metadata_fetch.py static.py expand.py stars.csv
align.py cones.json bridge.py targets.csv crosswalk.json guards.py guards.json guards.csv colors.py model.json near.json screen.csv focused.py pool.csv
flags.py gaia_lookup.json objects.py inventory.csv extract_prior.py identities.csv kois.csv tce.csv ps.csv prior.py local.json
design.py masks.csv calendar.csv controls.csv roster.csv roles.csv.gz attainable.py window.csv discovery.py filtering.py pairs.c detect.py scan.py sampling.py injection_plan.json injections.py
sources.json catalogs.zip freeze.py'''.split()
def collect():
 files={};refs={};s=D.parent.parent
 for k in ['input.tsv.gz','output.tsv.gz','tempered.tsv.gz','ks.csv.gz','ps.csv.gz','koi.csv.gz','tce.csv.gz']:
  p=s/'refs/kepler'/k;meta=load(str(p)+'.meta')
  assert sha(gzip.decompress(p.read_bytes()))==meta['sha256']
  refs['refs/kepler/'+k]=dict(sha256=digest(p),public=meta)
 for n in ['ttv/census.py','ttv/ridge/periphery.py','ttv/ridge/inherited.json','ttv/ridge/guard_extra.json','ttv/frontier/census3.py','ttv/frontier/inventory.py','ttv/frontier/color_catalog.py','ttv/frontier/gkr_red.tsv','ttv/short/calendar.csv','ttv/short/metadata.csv','ttv/short/roster.csv']:
  refs[n]=dict(sha256=digest(s/n))
 assert digest(D/'calendar.csv')==refs['ttv/short/calendar.csv']['sha256']
 with zipfile.ZipFile(D/'catalogs.zip','x',compression=zipfile.ZIP_DEFLATED,compresslevel=7)as z:
  for folder in ['objects','field']:
   for p in sorted((D/folder).glob('*.meta.json')):
    key=str(p.relative_to(D)).removesuffix('.meta.json');meta=load(p);b=(D/key).read_bytes()
    assert sha(b)==meta['sha256']and '.fits?'not in meta['url']
    z.writestr(key,b);files[key]=meta
 save(D/'sources.json',dict(external=refs,catalogs=files))
def validate(root):
 m=load(root/'sources.json')['catalogs'];assert len(m)==128
 cloud={}
 with zipfile.ZipFile(root/'catalogs.zip')as z:
  assert set(z.namelist())==set(m)
  for k,r in m.items():
   b=z.read(k);assert sha(b)==r['sha256']
   if k.startswith('objects/'):
    assert 'list-type=2' in r['url']and 'prefix='in r['url']
    f=ET.fromstring(b);assert f.findtext('{*}IsTruncated')=='false'
    for y in f.findall('{*}Contents'):cloud[y.findtext('{*}Key')]=(int(y.findtext('{*}Size')),r['sha256'])
 def rows(n):return read(root/n)
 def obj(n):return load(root/n)
 assert len(rows('metadata.csv'))==100 and len(rows('pool.csv'))==45
 g={r['KIC']:r for r in rows('guards.csv')};assert len(g)==100
 assert [k for k,v in g.items()if int(v['conflict'])]==['6278762']
 assert len(obj('guards.json')['inputs'])==100
 assert len(obj('crosswalk.json'))==100
 for k,t in obj('crosswalk.json').items():
  assert t['motion']in ['DR3','DR4']and (t['good']or(t['ID3']==t['ID4']and t['propagated_mas']<.5 and abs(t['dG'])<.03))
 ga=obj('gaia_lookup.json')
 for v in ga.values():assert set(v['requested'])==set(v['success'])
 veto={x['KIC']for x in ga['vari_eclipsing_binary']['rows']}|{'4047631'}
 assert veto=={'12268917','4367854','8330511','8844940','4047631'}
 a={r['KIC']:r for r in rows('roster.csv')};assert len(a)==40 and set(a)=={r['KIC']for r in rows('pool.csv')}-veto
 assert Counter(x['grade']for x in a.values())=={'A':28,'B':3,'C':9}
 assert len({v['dr4']for v in a.values()})==40 and sum(int(r['tess_flag'])for r in a.values())==18
 assert {int(r['index'])for r in a.values()}==set(range(1,41))
 inv={(r['KIC'],int(r['quarter'])):r for r in rows('inventory.csv')}
 assert len(inv)==629
 for (k,q),r in inv.items():
  mid=k.zfill(9);assert 1<=q<=17
  for key,size,tag,kind,ext in [('key','bytes','inventory','lightcurves','_llc.fits'),('pixel_key','pixel_bytes','pixel_inventory','target_pixel_files','_lpd-targ.fits.gz')]:
   assert r[key].startswith('kepler/public/'+kind+'/'+mid[:4]+'/'+mid+'/kplr'+mid+'-')
   assert r[key].endswith(ext)and cloud[r[key]]==(int(r[size]),r[tag])
  assert r['key'].split('/')[-1].split('_')[0]==r['pixel_key'].split('/')[-1].split('_')[0]
 roles=rows('roles.csv.gz');assert len(roles)==559 and len({(t['KIC'],t['quarter'])for t in roles})==559
 for t in roles:
  k=t['KIC'];q=int(t['quarter']);r=inv[k,q]
  assert k in a and t['role']in ('train','test')and t['key']==r['key']and t['expected']==r['bytes']and t['inventory']==r['inventory']
 for k,v in a.items():
  assert all(float(g[k][group])>minsep for group,minsep in [('kepler',120.),('timing',180.),('other',400.),('peer',120.)])
  assert v['TIC'].isdigit()and v['GaiaDR3'].isdigit()and v['dr4'].isdigit()
  assert v['tm_designation'].startswith('2MASS ') and v['dr4']==obj('crosswalk.json')[k]['ID4']
  tr,te=[{int(t['quarter'])for t in roles if t['KIC']==k and t['role']==role}for role in ['train','test']]
  assert tr==set(map(int,v['train'].split()))and te==set(map(int,v['test'].split()))and tr.isdisjoint(te)
  declared={q for j,q in inv if j==k};assert tr|te==declared==set(map(int,v['ti'].split(',')))
  assert {min(declared),max(declared)}<=tr and len(tr)>=2 and te
  assert 3.<=float(v['pmin'])<float(v['pmax'])<=490.
 for tag,num,b in [('train',354,150249600),('test',205,92678400)]:
  y=[t for t in roles if t['role']==tag]
  assert len(y)==num and sum(int(v['expected'])for v in y)==b
 masks=rows('masks.csv');assert len(masks)==21 and Counter(r['source']for r in masks)=={'KOI':17,'TCE':3,'PS':1}
 assert all(r['kepid']in a and float(r['halfwidth_days'])>0 for r in masks)
 controls=rows('controls.csv');assert len(controls)==7
 for r in controls:
  assert r['koi_disposition']=='CONFIRMED'
  assert sum(x['label']==r['kepler_name']and x['kepid']==r['kepid']for x in masks)==1
 y=obj('injection_plan.json');assert y['sampling']==digest(root/'sampling.py')and y['signs']==[1,-1]
 for n,h in y['detector'].items():assert digest(root/n)==h
 assert len(y['plans'])==len({r['KIC']for r in y['plans']})==18
 for x in y['plans']:
  r=a[str(x['KIC'])];assert int(r['nknown'])==0 and float(r['pmin'])<=x['P']<=float(r['pmax'])
 assert Counter(x['Rp']for x in y['plans'])=={1.:6,1.6:6,2.4:6}
def verify(root=D):
 assert __debug__
 q=load(root/'allocation.json');assert set(q['sealed'])==set(SEAL)
 for n,h in q['sealed'].items():assert digest(root/n)==h,n
 h=digest(root/'allocation.json');assert (root/'allocation.sha256').read_text()==h+'  allocation.json\n'
 validate(root);return h
def seal():
 assert not any((D/n).exists()for n in ['allocation.json','allocation.sha256','release.json','derived','tests'])
 if not (D/'catalogs.zip').exists():collect()
 validate(D)
 for n in SEAL:
  assert (D/n).is_file()and (b'/'+b'Users/')not in (D/n).read_bytes(),n
 save(D/'allocation.json',dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),scope='40 Kepler prime targets, 354 train-role long cadence files only after exact independent remote verification. 205 test assignments, all pixels and all other archives withheld.',sealed={n:digest(D/n)for n in SEAL}))
 with (D/'allocation.sha256').open('x')as f:print(digest(D/'allocation.json')+'  allocation.json',file=f)
if __name__=='__main__':
 if sys.argv[1:]==['seal']:seal()
 print('Verified',verify(),len(SEAL),load(D/'allocation.json')['utc'])
