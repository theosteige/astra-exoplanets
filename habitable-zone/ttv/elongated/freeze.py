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
SEAL="""PLAN.md requirements.txt longbaseline.py early.py calendar_power.py calendar.csv control_pool.py design.csv potential_controls.csv
identity.py survey_metadata.py cross.py cross.csv preliminary.py pairs.csv objects.py inventory.csv pixels.py pixel_inventory.csv adjust.py full_quarters.csv
alignment.py ids.py identity.csv cones.json shield.py shield.csv shield.json scene.py metadata.csv model.json near.json vet.csv catalogs.py gaia_lookup.json
supplement.py supplement.json margins.py margins.json margin_input.csv static/margin.csv static/prior_motion.csv static/prior_motion.csv.meta.json export_prior.py archive_meta.json identities.csv kois.csv ps.csv tce.csv prior.py local.json review.py prior_rows.json review.json
design.py masks.csv controls.csv roster.csv roles.csv.gz discovery.py filtering.py pairs.c detect.py scan.py evidence.py verify_inputs.py
sampling.py injections.py injection_plan.json positive.py clock.py promote.py
metadata_fetch.py prior_live.py prior_review.py inspect_prior.py sources.json catalogs.zip freeze.py""".split()
def collect():
 files={};refs={};s=D.parent.parent
 for n in ['ttv/census.py','ttv/opal/calendar.csv','ttv/opal/inventory.py','ttv/opal/metadata.csv','ttv/ridge/inherited.json','ttv/ridge/guard_extra.json','ttv/elongated/targetable.csv.gz']:
  refs[n]=dict(sha256=digest(s/n))
 assert digest(D/'calendar.csv')==refs['ttv/opal/calendar.csv']['sha256']
 with zipfile.ZipFile(D/'catalogs.zip','x',compression=zipfile.ZIP_DEFLATED,compresslevel=7)as z:
  for folder in ['objects','static']:
   for p in sorted((D/folder).glob('*.meta.json')):
    key=str(p.relative_to(D)).removesuffix('.meta.json')
    if key in ['static/vz0.tsv','static/margin.csv','static/prior_motion.csv']:continue
    meta=load(p);b=(D/key).read_bytes()
    assert sha(b)==meta['sha256']and '.fits'not in meta['url'] and len(b)==meta['bytes']
    z.writestr(key,b);files[key]=meta
 save(D/'sources.json',dict(external=refs,catalogs=files))
def validate(root):
 def rows(n):return read(root/n)
 def obj(n):return load(root/n)
 def keyed(n):return {v['KIC']:v for v in rows(n)}
 m=obj('sources.json')['catalogs'];assert len(m)==409
 cloud={}
 with zipfile.ZipFile(root/'catalogs.zip')as z:
  assert set(z.namelist())==set(m)
  for k,r in m.items():
   b=z.read(k);assert sha(b)==r['sha256']and len(b)==r['bytes']
   if k.startswith('objects/'):
    assert r['url']=='https://stpubdata.s3.amazonaws.com/'and r['params']['list-type']=='2'
    f=ET.fromstring(b);assert f.findtext('{*}IsTruncated')=='false' and f.findtext('{*}Prefix')==r['params']['prefix']
    for y in f.findall('{*}Contents'):cloud[y.findtext('{*}Key')]=(int(y.findtext('{*}Size')),y.findtext('{*}ETag').strip('"'),r['sha256'])
   else:assert k.startswith('static/')and r['url'].startswith(('https://gea.esac.esa.int/tap-server/tap/sync','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'))
 assert len(rows('design.csv'))==511 and len(rows('cross.csv'))==523
 data=keyed('metadata.csv');ids=keyed('identity.csv');assert len(data)==len(ids)==181
 assert len({v['TIC']for v in data.values()})==181 and len({v['source_id']for v in data.values()})==181
 assert all(v['source_id']==v['GaiaDR3']and v['tm_ok']=='1'and float(v['kp_sep'])<.7 for v in data.values())
 g=keyed('shield.csv');assert len(g)==181 and sum(int(x['conflict'])for x in g.values())==15
 assert len(obj('shield.json')['inputs'])==119 and obj('shield.json')['thresholds']==dict(kepler=125.,timing=180.,tess=315.,other=400.,adjacent=125.)
 assert obj('supplement.json')['targets']==digest(root/'metadata.csv')and obj('supplement.json')['arcsec']>400.
 y=keyed('vet.csv');pool={k for k,v in y.items()if not v['flags']}
 assert len(pool)==108 and sum(int(y[k]['science'])for k in pool)==101
 assert len(keyed('full_quarters.csv'))==172 and sum(bool(v['miss'])for v in y.values())==9
 ga=obj('gaia_lookup.json')
 for j,v in ga.items():
  assert len(v['requested'])==(108 if j in ('gaia_source','vari_rotation_modulation')else 376) and v['requested']==v['success']
 assert not ga['vari_planetary_transit']['rows']
 assert len(ga['vari_eclipsing_binary']['rows'])==2 and all(not v['primary']for v in ga['vari_eclipsing_binary']['rows'])
 assert obj('review.json')['reject']==['8819825']
 margins=obj('margins.json');assert margins['meta']['sha256']==digest(root/'static/margin.csv')
 assert obj('static/prior_motion.csv.meta.json')['sha256']==digest(root/'static/prior_motion.csv')
 assert len(margins['result'])==17 and all(v['has_motion'] and v['offset']<.25 for v in margins['result'])
 assert [v['KIC']for v in margins['result']if v['min_sep']<=125.]==['8819825']
 veto={v['KIC']for j in ('vari_eclipsing_binary','gaia_exoplanet_candidates')for v in ga[j]['rows']}
 assert veto=={'7676383','9083594','3656121'}
 assert not any(v['rv_assumed_sb2'].lower()in['1','true']or float(v['rv_renormalised_gof']or 0)>4. for v in ga['gaia_source']['rows'])
 prior=obj('local.json');assert set(prior['terms'])==set(data)==set(prior['hits'])
 assert set(k for k,v in prior['hits'].items()if v)==set(obj('prior_rows.json'))
 for src in ('identities.csv','pairs.csv'):assert set(keyed(src))==set(data)
 inv={(v['KIC'],int(v['q'])):v for v in rows('inventory.csv')}
 tp={(v['KIC'],int(v['q'])):v for v in rows('pixel_inventory.csv')}
 assert len(inv)==1631 and set(inv)==set(tp)
 for i,v in inv.items():
  k,q=i;mid=k.zfill(9);assert 1<=q<=17
  for r,kind,ext in [(v,'lightcurves','_llc.fits'),(tp[i],'target_pixel_files','_lpd-targ.fits.gz')]:
   assert r['key'].startswith(f'kepler/public/{kind}/{mid[:4]}/{mid}/kplr{mid}-')and r['key'].endswith(ext)
   assert cloud[r['key']]==(int(r['bytes']),r['etag'],r['source'])
  assert v['key'].split('/')[-1].split('_')[0]==tp[i]['key'].split('/')[-1].split('_')[0]
 assert set(keyed('margin_input.csv'))==pool-veto
 veto.update(obj('review.json')['reject'])
 a=keyed('roster.csv');assert set(a)==pool-veto and len(a)==104
 assert {int(v['index'])for v in a.values()}==set(range(1,len(a)+1))
 assert sum(int(v['science'])for v in a.values())==98 and sum(int(v['tess_flag'])for v in a.values())==43
 schedule=keyed('full_quarters.csv')
 roles=rows('roles.csv.gz');assert len(roles)==898==len({(r['KIC'],r['quarter'])for r in roles})
 for r in roles:
  k=r['KIC'];q=int(r['quarter']);im=inv[k,q]
  assert r['role']in ['train','test']and k in a and q in map(int,a[k][r['role']].split())
  assert r['key']==im['key']and r['expected']==im['bytes']and r['etag']==im['etag']and r['inventory']==im['source']
  assert re.fullmatch('[0-9a-f]{32}',r['etag'])
 for k,v in a.items():
  assert v['dr4']==data[k]['source_id']and v['TIC']==data[k]['TIC']and v['tm_designation']==data[k]['tm']
  assert not int(g[k]['conflict'])and not y[k]['flags']and float(v['pmin'])<float(v['pmax'])<=540.
  assert all(float(g[k][t])>l for t,l in [('kepler',125.),('adjacent',125.),('timing',180.),('other',400.),('peer',125.)])
  tr,te,un=[set(map(int,v[j].split()))for j in ('train','test','unused')]
  assert min(len(tr),len(te))>=2 and tr.isdisjoint(te) and un.isdisjoint(tr|te)
  assert tr|te|un=={q for j,q in inv if j==k}==set(map(int,y[k]['qset'].split()))
  assert tr|te=={int(r['quarter'])for r in roles if r['KIC']==k}
  if int(v['science']):
   assert not un and not v['control']and len(tr|te)<12 and len({j%4 for j in tr})>1 and len({j%4 for j in te})>1
   assert v['train']==schedule[k]['tr']and v['test']==schedule[k]['te']
  else:assert v['control'].startswith('Kepler-')and un
 for tag,num,b in [('train',517,222624000),('test',381,169891200)]:
  v=[r for r in roles if r['role']==tag];assert len(v)==num and sum(int(t['expected'])for t in v)==b
 masks=rows('masks.csv');assert Counter(r['source']for r in masks)=={'KOI':15,'TCE':1}
 assert all(r['kepid']in a and float(r['halfwidth_days'])>0 for r in masks)
 controls=rows('controls.csv');assert len(controls)==6
 for r in controls:
  assert r['koi_disposition']=='CONFIRMED'and a[r['kepid']]['control']==r['kepler_name']
  assert sum(x['label']==r['kepler_name']and x['kepid']==r['kepid']for x in masks)==1
 y=obj('injection_plan.json');assert y['sampling']==digest(root/'sampling.py')and y['signs']==[1,-1]
 for n,h in y['detector'].items():assert digest(root/n)==h
 assert len(y['plans'])==len({r['KIC']for r in y['plans']})==18
 for x in y['plans']:
  r=a[str(x['KIC'])];assert int(r['nknown'])==0 and float(r['pmin'])<=x['P']<=float(r['pmax'])
  assert min(x['training'],x['verification'])>=2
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
 save(D/'allocation.json',dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),scope='Kepler seasonal pilot. Only 517 signed discovery-role long cadence files for 98 science and six known controls after independent remote verification. All 381 listed tests, all unassigned exposures, pixels and all other archives remain closed.',sealed={n:digest(D/n)for n in SEAL}))
 with (D/'allocation.sha256').open('x')as f:print(digest(D/'allocation.json')+'  allocation.json',file=f)
if __name__=='__main__':
 if sys.argv[1:]==['seal']:seal()
 print('Verified',verify(),len(SEAL),load(D/'allocation.json')['utc'])
