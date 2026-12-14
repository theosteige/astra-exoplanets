"""Build and verify the signed role ledger. No observation access or nonstandard dependencies."""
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
SEAL="""PLAN.md activity.json activity.py additional.json additional.py aggregate.py aliases.json
aliases.py alignment.py all_kois.csv all_ps.csv arch_match.csv benchmark.log benchmark.py
calendar.csv calendar_screen.py catalogs.zip checkpoint.py collect.py community.json cones3.json
contrast.py control_origin.json controls.csv cross.csv cross.py design.py discovery.py
eb_matches.json edge.json edge.py efficiency.py engine.py evidence.py exclusion.json
exclusion.py external.py feasibility.py field.csv field_guard.csv filtering.py freeze.py
gaia_catalogs.json gaia_index.py gaia_period.py gaia_static.py gavo.py history.json identities.csv
identity.csv identity.py injection_plan.json injection_summary.py inspect_prior.py inventory.csv known_prf.csv
kois.csv leakage.csv ledger.json.gz local.json margins.json margins.py masks.csv
mast_tic.py match.py menu.csv menu.py metadata_fetch.py near_archive.json neighbor_shield.csv
neighbors.py nss.py objects.py other_clock.csv pairs.csv parent_receipts.py pilot.py
pixel_inventory.csv pixels.py placement.csv placement.py potential.csv power.csv preliminary_aliases.json
prior.py prior_live.py prior_review.json prior_review.py prior_rows.json prior_sources.json prior_sources.py
proj.csv proposal.csv provenance_aliases.py ps.csv public_periods.json receipt.csv receipt.json.gz
reference.py requirements.txt roles.csv.gz roster.csv sampling.py scalar.py scan.py
scene.py schedule.py shield.csv shield.json shield.py smoke.log smoke.py
source_matches.py sources.json stellar.py stellar_checks.csv summary.csv summary.json survey_metadata.py
tce.csv tic.csv train.c usp.py verify_inputs.py warning.csv""".split()
def collect():
 files={};refs={};s=D.parent.parent
 for n in ['ttv/short/metadata.csv','ttv/binary/field_guard.csv','ttv/binary/allocation.json','ttv/binary/pairs.csv','ttv/wide/menu.csv','ttv/wide/history.json','ttv/wide/identity.csv','ttv/wide/allocation.json','ttv/eclipse/current.csv','ttv/opal/calendar.csv','ttv/ridge/inherited.json','ttv/ridge/guard_extra.json','ttv/interior/allocation.json','ttv/interior/all_host_metadata.csv.gz','ttv/interior/metadata.csv','ttv/interior/static/furlan2.tsv','ttv/companion/identity.csv','ttv/companion/allocation.json','ttv/companion/history.json','ttv/companion/viztbl8.tsv','ttv/metadata/kane2.tsv','ttv/metadata/holczer2.tsv','ttv/resonance/portable/resonance_manifest.json']:
  refs[n]=dict(sha256=digest(s/n))
 for n in ['ps','koi','tce']:
  k='refs/kepler/'+n+'.csv.gz';p=s/k;b=gzip.decompress(p.read_bytes());meta=load(str(p)+'.meta')
  assert sha(b)==meta['sha256']
  refs[k]=dict(sha256=digest(p),uncompressed_sha256=sha(b))
 assert digest(D/'calendar.csv')==refs['ttv/opal/calendar.csv']['sha256']
 for stem,names in [('wide',['menu.csv','identity.csv','history.json']),('interior',['all_host_metadata.csv.gz','metadata.csv']),('companion',['history.json','identity.csv','viztbl8.tsv'])]:
  p='ttv/'+stem+'/';catalog=load(s/(p+'allocation.json'))
  assert all(catalog['sealed'][n]==refs[p+n]['sha256']for n in names)
 for stem,v in load(D/'exclusion.json')['prior'].items():
  folder='ttv/'+stem+'/'
  assert digest(s/folder/'allocation.json')==v['sha256']
  seal=load(s/folder/'allocation.json')['sealed']
  for name,h in v['seal'].items():
   assert seal[name]==h==digest(s/folder/name)
  refs[folder+'allocation.json']=dict(sha256=v['sha256'])
 with zipfile.ZipFile(D/'catalogs.zip','x',compression=zipfile.ZIP_DEFLATED,compresslevel=7)as z:
  for folder in ['objects','static']:
   for p in sorted((D/folder).glob('*.meta.json')):
    key=str(p.relative_to(D)).removesuffix('.meta.json')
    meta=load(p);b=(D/key).read_bytes()
    if 'bytes'not in meta:meta.update(bytes=meta['n'])
    assert sha(b)==meta['sha256']and '.fits'not in meta['url'] and len(b)==meta['bytes']
    z.writestr(key,b);files[key]=meta
 save(D/'sources.json',dict(external=refs,catalogs=files))
 save(D/'gaia_catalogs.json',{p.name:load(p)for p in sorted((D/'gaia').glob('*.json'))})
def validate(root):
 def rows(n):return read(root/n)
 def obj(n):return load(root/n)
 def keyed(n):return {v['KIC']:v for v in rows(n)}
 m=obj('sources.json')['catalogs'];assert len(m)==34
 cloud={};unc=[]
 with zipfile.ZipFile(root/'catalogs.zip')as z:
  assert set(z.namelist())==set(m)
  for k,r in m.items():
   b=z.read(k);assert sha(b)==r['sha256']and len(b)==r['bytes']
   if r['url']=='https://mast.stsci.edu/api/v0/invoke':
    j=json.loads(r['params']['request']);assert j['service']=='Mast.Catalogs.Filtered.Tic'and j['params']['filters'][0]['paramName']=='ID'
    assert json.loads(b)['status']=='COMPLETE'
   elif k.startswith('objects/'):
    assert r['url']=='https://stpubdata.s3.amazonaws.com/'and r['params']['list-type']=='2'
    f=ET.fromstring(b);assert f.findtext('{*}IsTruncated')=='false' and f.findtext('{*}Prefix')==r['params']['prefix']
    for y in f.findall('{*}Contents'):cloud[y.findtext('{*}Key')]=(int(y.findtext('{*}Size')),y.findtext('{*}ETag').strip('"'),r['sha256'])
   elif k.startswith('static/known_anchor_'):
    assert r['url']=='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'and r['params']['query'].startswith("select kepid,kepoi_name,koi_model_snr,koi_dicco_mra_err,koi_dicco_mdec_err,koi_dicco_msky_err from q1_q17_dr25_koi where kepoi_name in (")
    unc.extend(csv.DictReader(io.StringIO(b.decode())))
   else:assert k.startswith('static/')and r['url'].startswith(('https://dc.g-vo.org/tap/sync','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv','https://kona.ubishops.ca/architecture/','https://archive.stsci.edu/missions/kepler/ffi_footprints/','https://exoplanetarchive.ipac.caltech.edu/TAP/sync'))
 assert len(unc)==14 and len({r['kepid']for r in unc})==10
 assert sorted(unc,key=lambda v:v['kepoi_name'])==sorted(rows('known_prf.csv'),key=lambda v:v['kepoi_name'])
 data=keyed('identity.csv');g=keyed('shield.csv')
 assert set(data)==set(g)==set(keyed('proposal.csv'))==set(keyed('pairs.csv'))==set(keyed('cross.csv'))==set(keyed('menu.csv'))=={r['kepid']for r in unc}
 assert len(data)==10 and len(keyed('identities.csv'))==6
 assert all(v['source_id']==v['GaiaDR3']and v['tm_ok']=='1'and float(v['kp_sep'])<.2 and int(v['agrees'])for v in data.values())
 sh=obj('shield.json');assert len(sh['inputs'])==140
 assert {'PROJECT/k2/tmp/deep/directions.csv','PROJECT/ttv/binary/field_guard.csv','PROJECT/ttv/binary/pairs.csv','PROJECT/outer/sporeshwo/stars.csv','PROJECT/k2/tmp/left/directions.csv','PROJECT/k2/tmp/knear/directions.csv','PROJECT/ttv/companion/identity.csv','PROJECT/ttv/wide/identity.csv','PROJECT/outer/neid4/stars.csv','PROJECT/outer/yields/stars.csv'}<=set(sh['inputs'])
 assert sh['thresholds']==dict(kepler=125.,timing=180.,tess=315.,other=400.,adjacent=125.)
 ex=obj('exclusion.json')
 assert set(ex['absent_from_prior_roles'])==set(data)
 assert len(ex['prior'])==5 and len(ex['specific_metadata_rows'])==8
 for z,v in ex['prior'].items():
  assert obj('sources.json')['external']['ttv/'+z+'/allocation.json']['sha256']==v['sha256']
  assert not set(v['KICs']) & set(data)
 assert {v['KIC']for v in ex['specific_metadata_rows']}=={k for k,v in keyed('proposal.csv').items()if v['check_prior']=='resonance'}
 assert ex['prior']['resonance']['metadata']==sh['inputs']['PROJECT/ttv/resonance/metadata.csv']['sha256']
 assert len(obj('margins.json'))==100
 edge=obj('edge.json')
 assert edge['peer']=='10454492' and edge['guarded']>125. and edge['kepler']-edge['bound']>125.
 assert abs(edge['guarded']-min(edge['separation'].values())+edge['bound'])<1.e-8
 assert edge['sha']==obj('sources.json')['external']['ttv/short/metadata.csv']['sha256']
 guard=rows('shield.csv')+rows('neighbor_shield.csv')
 assert len(guard)==len(rows('field_guard.csv'))==247
 assert len({v['gaia']for v in guard})==247
 assert {v['gaia']for v in guard}=={v['GaiaDR3']for v in rows('field_guard.csv')}
 for k in keyed('identities.csv'):
  sg=[v for v in guard if v['host']==k]
  assert len(sg)>=2 and min(float(v['adjacent'])for v in sg)>126.
  assert min(float(v['kepler'])for v in sg)>125. and min(float(v['timing'])for v in sg)>180.
  assert min(float(v['peer'])for v in sg)>125.
  assert all(v['has_motion']and v['min_sep']>126. for v in obj('margins.json')if v['KIC']==k)
  assert all(float(v['margin'])>12. for v in rows('placement.csv')if v['KIC']==k)
  assert all(not int(v['bleed_risk'])for v in rows('proj.csv')if v['KIC']==k)
  for v in sg:
   z=sh['overlaps'][k]if v['science']=='1'else sh['others'][v['gaia']]
   bad=[u for u in z if u['guard']!='tess']
   assert not bad and float(v['other'])>400.
 assert {v['host']for v in guard if v['conflict']=='1'}=={'4827723','9475552','2715135'}
 assert float(keyed('warning.csv')['4139816']['margin'])<12.
 prior=obj('local.json');assert set(prior['terms'])==set(keyed('identities.csv'))==set(prior['hits'])
 assert {k for k,v in prior['hits'].items()if v}==set(obj('prior_rows.json'))=={'5080636','5780930'}
 assert {k for k,v in obj('additional.json')['hits'].items()if v}=={'5080636'}
 inv={(v['KIC'],int(v['q'])):v for v in rows('inventory.csv')}
 tp={(v['KIC'],int(v['q'])):v for v in rows('pixel_inventory.csv')}
 assert len(inv)==163 and set(inv)==set(tp)
 for i,v in inv.items():
  k,q=i;mid=k.zfill(9);assert 1<=q<=17
  for r,kind,ext in [(v,'lightcurves','_llc.fits'),(tp[i],'target_pixel_files','_lpd-targ.fits.gz')]:
   assert r['key'].startswith(f'kepler/public/{kind}/{mid[:4]}/{mid}/kplr{mid}-')and r['key'].endswith(ext)
   assert cloud[r['key']]==(int(r['bytes']),r['etag'],r['source'])
  assert v['key'].split('/')[-1].split('_')[0]==tp[i]['key'].split('/')[-1].split('_')[0]
 a=keyed('roster.csv');science={k for k,q in a.items()if q['science']=='1'}
 assert len(a)==10 and len(science)==6 and science==set(keyed('summary.csv'))==set(keyed('identities.csv'))
 assert science<=set(data);assert {int(v['index'])for v in a.values()}==set(range(1,11))
 assert len(set(v['TIC']for v in a.values()))==len(set(v['GaiaDR3']for v in a.values()))==10
 assert sum(int(a[k]['near'])for k in science)==0
 assert not set(a)-science & set(data)
 assert set(obj('prior_review.json'))==set(obj('prior_sources.json'))==set(obj('aliases.json'))==science
 assert all(not z['unaccounted']for z in obj('prior_sources.json').values())
 assert sum(len(z['uploads'])for z in obj('prior_sources.json').values())==94
 assert sum(len(z['tags'])for z in obj('prior_review.json').values())==153
 assert sum(len(z['grid_tags'])for z in obj('prior_review.json').values())==153
 gx=obj('gaia_catalogs.json');ids={a[k]['dr4']:k for k in science};buckets=Counter()
 for j,r in gx.items():
  if 'requested_fields'not in r:continue
  assert r['targets']==ids and not r['exact']
  assert set(r['requested_fields'])<=set('source_id known_system gaia_candidate_id gaia_confirmed_id origin solution_type transit_period frequency period'.split())
  assert all(q['status']==206 for q in r['requested'])
  buckets[r['requested_fields'][1]]+=r['nrows']
 assert buckets=={'known_system':9595,'transit_period':20,'frequency':9701,'period':44403}
 for key in ['planet_regions.json','eb_regions.json']:
  assert set(gx[key])==set(ids)and all(len(reg)==1 for reg in gx[key].values())
 near=obj('near_archive.json')
 assert near['lock']==digest(root/'identities.csv')and near['other_positions']==161
 assert set(near['total_covered'].values())=={161}and not any(near['unchecked'].values())
 assert len(near['identified'])==len(rows('other_clock.csv'))==5
 for v in near['references']:
  job=gx[v['reference']]
  assert [(t['status'],t['field'],t['range'],t['sha256'])for t in v['requests']]==[(t['status'],t['field'],t['range'],t['sha256'])for t in job['requested']]
 assert set(obj('public_periods.json'))==science
 assert all(float(v['separation'])>110. for v in rows('other_clock.csv'))
 origin=obj('control_origin.json');assert len(origin['roles'])==48 and all(z['role']=='train'for z in origin['roles'])
 assert set(origin['products'])==set(a)-science=={'9205938','5609593','11669125','11177676'}
 assert origin['manifest']==obj('sources.json')['external']['ttv/resonance/portable/resonance_manifest.json']['sha256']
 assert origin['allocation']=='e8dfede481d3e9b8030575dbd4af21e41bc3732c7b90cb8f89f49e2fe167da99'
 history=obj('history.json');blocked=set(history['blocked'])
 assert len(blocked)>=262 and not science&blocked
 assert set(itertools.chain.from_iterable([*history['prospective'].values(),*history['exclude_dirs'].values()]))==blocked
 ledger=json.loads(gzip.decompress((root/'ledger.json.gz').read_bytes()));assert set(ledger)==set(a)
 external=json.loads(gzip.decompress((root/'receipt.json.gz').read_bytes()));assert set(external)==set(data)
 roles=rows('roles.csv.gz');assert len(roles)==143==len({(r['KIC'],r['quarter'])for r in roles})
 assert [q for q in roles if q['KIC']not in science]==origin['roles']
 rolekey={(r['KIC'],int(r['quarter'])):r for r in roles}
 old=keyed('pairs.csv')
 for k,r in a.items():
  m=ledger[k];qset=lambda key:set(map(int,r[key].split()))
  assert m['survey']==r['survey']
  if k in science:
   assert m==external[k]and m['survey']==old[k]['survey']
   assert m['train']==list(map(int,old[k]['train'].split()))and m['test']==list(map(int,old[k]['test'].split()))
   assert qset('test')==set(m['test'])and len(qset('test'))==(3 if k=='5080636'else 4)
   assert m['src']in history['sources']and all(str(z['KEPLERID'])==k for z in m['records'])
  else:assert r['test']=='' and r['control'].startswith('Kepler-')
  assert not set(m['train'])&set(m['test'])
  assert qset('train')==set(m['train'])-set(m['missing'])=={x['QUARTER']for x in m['records']}
  assert qset('missing')==set(m['missing'])==set()
  assert float(r['pmin'])<float(r['pmax'])
  for q in qset('train')|qset('test'):
   v=rolekey[k,q]
   if k in science:
    f=inv[k,q]
    assert v['key']==f['key']and v['expected']==f['bytes']and v['etag']==f['etag']and v['tpf_key']==tp[k,q]['key']
   if q in qset('train'):
    original=next(t for t in m['records']if t['QUARTER']==q)
    assert original['bytes']==int(v['expected'])and v['role']=='train'and v['seen_sha']==original['sha256']and len(v['seen_sha'])==64
   else:assert v['role']=='test'and v['seen_sha']==''
 for tag,num,b in [('train',120,51431040),('test',23,10843200)]:
  v=[r for r in roles if r['role']==tag];assert len(v)==num and sum(int(t['expected'])for t in v)==b
 masks=rows('masks.csv');assert len(masks)==14 and all(z['kepid']in a and float(z['halfwidth_days'])>0 for z in masks)
 assert sum(m['kepid']in science and m['source']=='ARCH'for m in masks)==9
 usp=[m for m in masks if m['mode']!='hard']
 assert len(usp)==1 and usp[0]['kepid']=='5080636'and float(usp[0]['period'])==.17689174
 assert float(usp[0]['epoch'])==844.602329 and float(usp[0]['hours'])==.668247 and float(usp[0]['halfwidth_days'])==.042225126666558005
 assert len(rows('arch_match.csv'))==23
 for z in rows('arch_match.csv'):
  ref=next(v for v in masks if v['kepid']==z['KIC']and abs(float(z['period'])/float(v['period'])-int(z['period_multiple']))<.002)
  assert float(z['required_halfwidth_h'])<=float(ref['halfwidth_days'])*24.+1.e-10
 controls=rows('controls.csv');assert len(controls)==4
 for r in controls:
  assert r['koi_disposition']=='CONFIRMED'and a[r['kepid']]['control']==r['kepler_name']
  assert sum(x['label']==r['kepler_name']and x['kepid']==r['kepid']for x in masks)==1
 y=obj('injection_plan.json');assert y['signs']==[1,-1]
 assert len(y['plans'])==18 and {r['KIC']for r in y['plans']}==science
 assert len(set((x['KIC'],x['Rp'])for x in y['plans']))==18
 for x in y['plans']:
  r=a[str(x['KIC'])];assert int(r['science'])==1 and float(r['pmin'])<=x['P']<=float(r['pmax'])
  assert x['training']>=(6 if x['k']else 4)and x['verification']>=2
 assert Counter(x['Rp']for x in y['plans'])=={1.30:6,1.6:6,2.3:6}
def verify(root=D):
 assert __debug__
 q=load(root/'allocation.json');assert set(q['sealed'])==set(SEAL)
 for n,h in q['sealed'].items():assert digest(root/n)==h,n
 h=digest(root/'allocation.json');assert (root/'allocation.sha256').read_text()==h+'  allocation.json\n'
 validate(root);return h
def seal():
 assert not any((D/n).exists()for n in ['allocation.json','allocation.sha256','release.json','derived','tests'])
 if not (D/'catalogs.zip').exists():collect()
 assert len(set(SEAL))==len(SEAL)
 validate(D)
 for n in SEAL:
  assert (D/n).is_file()and (b'/'+b'Users/')not in (D/n).read_bytes(),n
 save(D/'allocation.json',dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),scope='Original Kepler discovery files only. Replay 72 previously spent DR25 training hashes on six science targets plus 48 retrospective training hashes on four confirmed controls after independent remote verification. All 23 listed tests and all pixels, other visits and instruments remain sealed.',sealed={n:digest(D/n)for n in SEAL}))
 with (D/'allocation.sha256').open('x')as f:print(digest(D/'allocation.json')+'  allocation.json',file=f)
if __name__=='__main__':
 if sys.argv[1:]==['seal']:seal()
 print('Verified',verify(),len(SEAL),load(D/'allocation.json')['utc'])
