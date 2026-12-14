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
SEAL="""PLAN.md requirements.txt sample.py meta.py companion_catalog.py fanchor.py scalar.py power.py scenery.py power.csv calendar.csv
potential.csv survey_metadata.py cross.py cross.csv pairs.csv identity.py
objects.py inventory.csv pixels.py pixel_inventory.csv alignment.py gavo.py match.py identity.csv cones3.json shield.py shield.csv shield.json
model.json neighbors.json triage.csv margins.py margins.json mast_tic.py tic.csv dr4_status.py dr4_status.json companions.py wds.py wds.csv
export_prior.py archive_meta.json identities.csv kois.csv ps.csv tce.csv prior.py local.json review.py prior_rows.json parent_receipts.py
history.json receipt.json.gz receipt.csv archive_check.py arch_match.csv activity.py activity.json design.py masks.csv controls.csv roster.csv roles.csv.gz summary.json
known_prf.csv prf_columns.csv viztbl8.tsv furlan_companions.tsv
discovery.py filtering.py train.c engine.py scan.py evidence.py checkpoint.py injection_summary.py verify_inputs.py sampling.py injection_plan.json benchmark.py benchmark.log
metadata_fetch.py prior_live.py inspect_prior.py prior_review.py prior_review.json community.json prior_sources.py prior_sources.json
guard_recent.py guard_recent.json gaia_static.py gaia_index.py aggregate866.py orbit866.py
gaia866/schema.json gaia866/identifiers.json gaia866/period_table_schema.json gaia866/period_identifier.json
gaia866/index_Gaia_gdr4_Performance_verification_GaiaExoplanetCandidates_data_.json
gaia866/index_Gaia_gdr4_Variability_VariPlanetaryTransit_data_.json
gaia866/index_Gaia_gdr4_Variability_VariPlanetaryTransit_data_region=3221_.json
gaia866/index_Gaia_gdr4_Variability_VariPlanetaryTransit_data_region=3221_sector_001_.json
sources.json catalogs.zip freeze.py""".split()
def collect():
 files={};refs={};s=D.parent.parent
 for n in ['ttv/opal/calendar.csv','ttv/ridge/inherited.json','ttv/ridge/guard_extra.json','ttv/elongated/calendar.csv','ttv/elongated/metadata.csv','ttv/resonance/metadata.csv','ttv/interior/allocation.json','ttv/interior/static_all.csv.gz','ttv/interior/roster.csv','ttv/interior/design.csv','ttv/interior/metadata.csv','ttv/metadata/kane2.tsv','ttv/metadata/holczer2.tsv']:
  refs[n]=dict(sha256=digest(s/n))
 assert digest(D/'calendar.csv')==refs['ttv/opal/calendar.csv']['sha256']
 catalog=load(s/'ttv/interior/allocation.json')
 assert all(catalog['sealed'][n]==refs['ttv/interior/'+n]['sha256']for n in ['static_all.csv.gz','roster.csv','design.csv','metadata.csv'])
 assert read(D/'potential.csv')==[v for v in read(s/'ttv/interior/static_all.csv.gz')if int(v['imaging_comp'])>0]
 assert {x['KIC']for x in read(D/'potential.csv')}.isdisjoint({x['KIC']for x in read(s/'ttv/interior/metadata.csv')})
 with zipfile.ZipFile(D/'catalogs.zip','x',compression=zipfile.ZIP_DEFLATED,compresslevel=7)as z:
  for folder in ['objects','static','.']:
   for p in sorted((D/folder).glob('*.meta.json')):
    key=str(p.relative_to(D)).removesuffix('.meta.json')
    if folder=='.'and key not in ('known_prf.csv','prf_columns.csv','viztbl8.tsv','furlan_companions.tsv'):continue
    if key.startswith('static/furlan')and key!='static/furlan3.tsv':continue
    meta=load(p);b=(D/key).read_bytes()
    if 'bytes'not in meta:meta.update(bytes=meta['n'])
    assert sha(b)==meta['sha256']and '.fits'not in meta['url'] and len(b)==meta['bytes']
    z.writestr(key,b);files[key]=meta
 save(D/'sources.json',dict(external=refs,catalogs=files))
def validate(root):
 def rows(n):return read(root/n)
 def obj(n):return load(root/n)
 def keyed(n):return {v['KIC']:v for v in rows(n)}
 m=obj('sources.json')['catalogs'];assert len(m)==123
 cloud={}
 with zipfile.ZipFile(root/'catalogs.zip')as z:
  assert set(z.namelist())==set(m)
  for k,r in m.items():
   b=z.read(k);assert sha(b)==r['sha256']and len(b)==r['bytes']
   if r['url']=='https://mast.stsci.edu/api/v0/invoke':
    j=json.loads(r['params']['request']);assert j['service']=='Mast.Catalogs.Filtered.Tic'and j['params']['filters'][0]['paramName']=='ID'
    assert json.loads(b)['status']=='COMPLETE'
   if k.startswith('objects/'):
    assert r['url']=='https://stpubdata.s3.amazonaws.com/'and r['params']['list-type']=='2'
    f=ET.fromstring(b);assert f.findtext('{*}IsTruncated')=='false' and f.findtext('{*}Prefix')==r['params']['prefix']
    for y in f.findall('{*}Contents'):cloud[y.findtext('{*}Key')]=(int(y.findtext('{*}Size')),y.findtext('{*}ETag').strip('"'),r['sha256'])
   elif k in ['known_prf.csv','prf_columns.csv']:
    assert r['url']=='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'and b==(root/k).read_bytes()
    if k=='known_prf.csv':
     assert r['params']['query'].startswith("select kepid,kepoi_name,koi_period,koi_model_snr,koi_dicco_mra_err,koi_dicco_mdec_err,koi_dicco_msky_err from q1_q17_dr25_koi where kepoi_name in (")
   elif k in ['viztbl8.tsv','furlan_companions.tsv']:
    assert r['url']=='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'and b==(root/k).read_bytes()
   else:assert k.startswith('static/')and r['url'].startswith(('https://dc.g-vo.org/tap/sync','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv','https://kona.ubishops.ca/architecture/','https://mast.stsci.edu/api/v0/invoke'))

 assert len(rows('potential.csv'))==len(rows('cross.csv'))==35
 data=keyed('identity.csv');g=keyed('shield.csv');assert len(data)==len(g)==35
 assert all(v['source_id']==v['GaiaDR3']and v['tm_ok']=='1'and float(v['kp_sep'])<.7 and int(v['agrees'])for v in data.values())
 assert len(obj('shield.json')['inputs'])==128
 assert {'PROJECT/k2/tmp/serendip/guards64.csv','PROJECT/outer/xm/priority.csv','PROJECT/ttv/interior/metadata.csv'}<=set(obj('shield.json')['inputs'])
 assert len(obj('margins.json'))==17 and all(z['has_motion']and z['min_sep']>125. for z in obj('margins.json'))
 prior=obj('local.json');assert set(prior['terms'])==set(data)==set(prior['hits'])
 assert set(k for k,v in prior['hits'].items()if v)==set(obj('prior_rows.json'))
 inv={(v['KIC'],int(v['q'])):v for v in rows('inventory.csv')}
 tp={(v['KIC'],int(v['q'])):v for v in rows('pixel_inventory.csv')}
 assert len(inv)==559 and set(inv)==set(tp)
 for i,v in inv.items():
  k,q=i;mid=k.zfill(9);assert 1<=q<=17
  for r,kind,ext in [(v,'lightcurves','_llc.fits'),(tp[i],'target_pixel_files','_lpd-targ.fits.gz')]:
   assert r['key'].startswith(f'kepler/public/{kind}/{mid[:4]}/{mid}/kplr{mid}-')and r['key'].endswith(ext)
   assert cloud[r['key']]==(int(r['bytes']),r['etag'],r['source'])
  assert v['key'].split('/')[-1].split('_')[0]==tp[i]['key'].split('/')[-1].split('_')[0]

 a=keyed('roster.csv');assert len(a)==11 and sum(int(v['science'])for v in a.values())==7
 assert set(a)<=set(data);assert {int(v['index'])for v in a.values()}==set(range(1,12))
 assert len(set(v['TIC']for v in a.values()))==len(set(v['GaiaDR3']for v in a.values()))==11
 assert sum(int(t['near'])for t in a.values()if t['science']=='1')==3
 assert not any(int(g[k]['conflict'])for k in a)
 assert sum(int(r['imaged'])for r in a.values()if r['science']=='1')==7
 assert all(int(r['imaging_comp'])>=1 for r in a.values()if r['science']=='1')
 assert set(r['KIC']for r in rows('arch_match.csv'))==set(a)
 assert all(r['KIC']not in a or r['min_sep']>126. for r in obj('margins.json'))
 science={k for k,r in a.items()if int(r['science'])}
 assert science==set(v['KIC']for v in rows('power.csv')[:7])=={'7907423','9710326','7871954','8890150','2438264','11194032','7439316'}
 assert all(t['FlagCMD']=='Dwarf'for t in rows('cross.csv')if t['KIC']in science)
 assert science==set(obj('prior_review.json'))==set(obj('community.json'))==set(obj('prior_sources.json'))
 for k,w in obj('prior_sources.json').items():
  assert len(w['receipts'])==7 and not w['new_periods']and all(len(y['sha256'])==64 for y in w['receipts'].values())
  assert all(obj('community.json')[k][y]['sha256']==w['receipts'][y]['sha256']for y in ['target.html','target.json'])
 assert sum(v['files']for v in obj('prior_review.json').values())==145
 for item in obj('guard_recent.json').values():
  assert item['identity.csv']['sha256']==digest(root/'identity.csv')
  assert all(u['sep_arcsec']>400 for u in item['identity.csv']['matches'])
 gid=obj('gaia866/identifiers.json');per=obj('gaia866/period_identifier.json')
 assert gid['exact'][0]['source_id']==int(a['7439316']['GaiaDR3'])and gid['exact'][0]['known_system']=='Kepler-866'
 assert len(gid['exact'])==1 and gid['exact'][0]['gaia_candidate_id']=='Gaia-TROI-00311'
 assert not per['exact']and per['requested_fields']==['source_id','transit_period']
 assert [u['range']for u in per['requested']]==['bytes=6309-6316','bytes=741-6308','bytes=80-152','bytes=226-298']
 assert all(u['status']==206 for u in per['requested']+gid['requested'])
 assert per['source'].startswith('Gaia/gdr4/Variability/VariPlanetaryTransit/data/region=3221/')
 assert all(float(a[k]['sep_image'])>=1 and float(a[k]['ruwe'])<1.35 for k in science)
 assert all(not keyed('triage.csv')[k]['flags']for k in science)
 assert all(int(keyed('triage.csv')[k]['n_PRF'])>=1 for k in science)
 assert 'WDS_PA_reversal'in a['7907423']['warnings']
 assert [u['PA']for u in obj('neighbors.json')['7907423']['Furlan']]==[21.1,217.9]
 assert any(int(float(u['pa2']))==201 for u in obj('neighbors.json')['7907423']['extra_WDS'])
 assert all(u['kepid']in data for u in rows('known_prf.csv'))and len(rows('known_prf.csv'))==56
 anchors=keyed('potential.csv')
 for u in rows('known_prf.csv'):
  assert any(abs(float(u['koi_period'])/float(p)-1.)<.001 for p in anchors[u['kepid']]['anchors'].split())
 assert all(float(t['calendar'])>=.015 for t in a.values()if t['science']=='1')
 assert not any(int(g[k]['conflict'])or float(g[k]['next_kepler'])<=126. for k in a)
 history=obj('history.json');blocked=set(history['blocked'])
 assert len(blocked)==262 and set(a).isdisjoint(blocked)
 assert blocked=={k for xs in list(history['exclude_dirs'].values())+list(history['prospective'].values())for k in xs}
 ledger=json.loads(gzip.decompress((root/'receipt.json.gz').read_bytes()))
 assert set(ledger)==set(data)and sum(len(y['records'])for y in ledger.values())==425
 roles=rows('roles.csv.gz');assert len(roles)==187==len({(r['KIC'],r['quarter'])for r in roles})
 rolekey={(r['KIC'],int(r['quarter'])):r for r in roles}
 old={v['KIC']:v for v in rows('potential.csv')}
 for k,r in a.items():
  m=ledger[k];qset=lambda key:set(map(int,r[key].split()))
  assert k not in blocked and m['survey']==r['survey']==old[k]['survey']
  assert m['train']==list(map(int,old[k]['train'].split()))and m['test']==list(map(int,old[k]['test'].split()))
  assert not set(m['train'])&set(m['test'])
  assert qset('train')==set(m['train'])-set(m['missing'])=={x['QUARTER']for x in m['records']}
  assert qset('test')=={j for j in m['test']if (k,j)in inv}
  assert qset('missing')==set(m['missing'])and len(qset('test'))>=2
  assert m['src']in history['sources']and all(str(z['KEPLERID'])==k for z in m['records'])
  assert float(r['pmin'])<float(r['pmax'])
  for q in qset('train')|qset('test'):
   v=rolekey[k,q];f=inv[k,q]
   assert v['key']==f['key']and v['expected']==f['bytes']and v['etag']==f['etag']and v['tpf_key']==tp[k,q]['key']
   if q in qset('train'):
    original=next(t for t in m['records']if t['QUARTER']==q)
    assert original['bytes']==int(f['bytes'])and v['role']=='train'and v['seen_sha']==original['sha256']and len(v['seen_sha'])==64
   else:assert v['role']=='test'and v['seen_sha']==''
 for tag,num,b in [('train',143,60874560),('test',44,20954880)]:
  v=[r for r in roles if r['role']==tag];assert len(v)==num and sum(int(t['expected'])for t in v)==b
 masks=rows('masks.csv');assert len(masks)==20 and all(z['kepid']in a and float(z['halfwidth_days'])>0 for z in masks)
 controls=rows('controls.csv');assert len(controls)==4
 for r in controls:
  assert r['koi_disposition']=='CONFIRMED'and a[r['kepid']]['control']==r['kepler_name']
  assert sum(x['label']==r['kepler_name']and x['kepid']==r['kepid']for x in masks)==1
 y=obj('injection_plan.json');assert y['signs']==[1,-1]
 assert len(y['plans'])==21 and {r['KIC']for r in y['plans']}==science
 assert len(set((x['KIC'],x['Rp'])for x in y['plans']))==21
 assert sum(bool(r['k'])for r in y['plans'])==9
 for x in y['plans']:
  r=a[str(x['KIC'])];assert int(r['science'])==1 and float(r['pmin'])<=x['P']<=float(r['pmax'])
  assert x['training']>=(6 if x['k']else 4)and x['verification']>=3
 assert Counter(x['Rp']for x in y['plans'])=={1.30:7,1.6:7,2.3:7}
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
 save(D/'allocation.json',dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),scope='Original Kepler discovery files only. Replay 143 previous DR25 training hashes on seven science and four recovery controls after independent remote verification. All 44 listed tests and all pixels, other visits and instruments remain sealed.',sealed={n:digest(D/n)for n in SEAL}))
 with (D/'allocation.sha256').open('x')as f:print(digest(D/'allocation.json')+'  allocation.json',file=f)
if __name__=='__main__':
 if sys.argv[1:]==['seal']:seal()
 print('Verified',verify(),len(SEAL),load(D/'allocation.json')['utc'])
